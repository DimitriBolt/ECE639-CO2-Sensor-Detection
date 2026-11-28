"""English figures for the fixed Stage 3 analysis. Only rendered illustrations leave the data workspace."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, FFMpegWriter, PillowWriter
from matplotlib.lines import Line2D
from scipy.stats import norm

TEAL, INK, CLAY, GRAY = "#087B79", "#172E40", "#A44425", "#647584"
KINDS = ("Reading","Window mean","Window variance")
UNITS = ("ppm","ppm","ppm²")
def finish(fig, path):
    fig.savefig(path,dpi=300,facecolor="white",pil_kwargs={"quality":90})
    plt.close(fig)

def make_figures(out, series, sample, rates, stamp, lambdas, rules):
    root = out/"figures"; root.mkdir(exist_ok=True)
    media = out/"animations"; media.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.labelcolor":INK,"axes.titlecolor":INK,"text.color":INK,
                         "axes.grid":True,"grid.alpha":.15,"axes.axisbelow":True})
    for qq in (False, True):
        fig, axes = plt.subplots(3,3,figsize=(11,8.2))
        fig.subplots_adjust(left=.095,right=.975,bottom=.1,top=.86,hspace=.66,wspace=.34)
        fig.suptitle("Do the reference distributions fit the training data?" if not qq else
                     "Where do empirical quantiles depart from the model?",x=.09,y=.974,ha="left",fontsize=16,weight="bold")
        fig.text(.09,.915,"Non-overlapping windows of 16 readings  ·  1 August–14 September 2026  ·  LEO West",color=GRAY,fontsize=10)
        for i,sid in enumerate((1004,1005,1020)):
            for j,kind in enumerate(KINDS):
                ax=axes[i,j]; vector,ref=series[sid,kind]
                if i == 0: ax.set_title(kind+" ("+UNITS[j]+")",fontsize=11,weight="bold")
                if qq:
                    prob=(np.arange(len(vector))+.5)/len(vector)
                    x,y=ref.ppf(prob),np.sort(vector)
                    if j==2: ax.set_xscale("log"); ax.set_yscale("log")
                    ax.plot(x,y,".",ms=2.1,color=TEAL)
                    lim=(min(x[0],y[0]),max(x[-1],y[-1]))
                    ax.plot(lim,lim,color=CLAY,lw=1.1,ls="--")
                    ax.set_xlabel("Model quantile"); ax.set_ylabel("Observed quantile")
                elif j!=2:
                    low,high = min(np.quantile(vector,.002),ref.ppf(.001)),max(np.quantile(vector,.998),ref.ppf(.999))
                    edges=np.linspace(low,high,39); ax.hist(vector,bins=edges,weights=np.full(len(vector),1/(len(vector)*(edges[1]-edges[0]))),color=TEAL,alpha=.66)
                    x=np.linspace(low,high,500); ax.plot(x,ref.pdf(x),color=CLAY,lw=1.6)
                    if j==1: ax.plot(x,norm.pdf(x,vector.mean(),vector.std()),color=INK,ls=":",lw=1.5)
                    ax.set_xlim(low,high); ax.set_xlabel("Concentration (ppm)"); ax.set_ylabel("Density")
                else:
                    u=np.log10(vector); low=min(u.min(),np.log10(ref.ppf(.001))); high=max(u.max(),np.log10(ref.ppf(.999)))
                    ax.hist(u,bins=np.linspace(low,high,40),density=True,color=TEAL,alpha=.66)
                    x=np.linspace(low,high,500); ax.plot(x,ref.pdf(10**x)*np.log(10)*10**x,color=CLAY,lw=1.6)
                    ax.set_xlabel("log₁₀(variance / 1 ppm²)"); ax.set_ylabel("Density per log unit")
                if j==0: ax.text(-.27,.5,str(sid),transform=ax.transAxes,ha="center",va="center",rotation=90,weight="bold",fontsize=11)
                ax.tick_params(labelsize=8)
        fig.text(.09,.026,"Dashed diagonal = agreement. All order statistics shown. Variance axes are logarithmic." if qq else
                 "Teal = data. Orange = fitted reading model or its i.i.d. window prediction. Dotted = Gaussian fitted to window means. Raw and mean panels zoom on the central range.",fontsize=8)
        finish(fig,root/("20_quantiles.jpg" if qq else "19_distributions.jpg"))

    xs=np.arange(1,len(sample)+1); mean=sample.mean()
    palette=[INK,TEAL,CLAY,"#79619C"]; dashes=["-","--","-.",":"]
    fig,ax=plt.subplots(figsize=(8.1,4.4),layout="constrained")
    for lam,color,style in zip(lambdas,palette,dashes):
        ax.plot(xs,mean+lam*(sample-mean),color=color,ls=style,marker="o",ms=3,lw=2,label=f"λ = {lam:g}")
    ax.axhline(mean,color=GRAY,lw=1);ax.set(xticks=[1,4,8,12,16],xlabel="Reading in the window",ylabel="CO₂ (ppm)",
            title="Reducing variability preserves the window mean")
    ax.legend(ncol=4,loc="upper center",bbox_to_anchor=(.5,-.16),frameon=False)
    fig.suptitle("Sensor 1004  ·  first eligible training window  ·  "+str(stamp)[:10],fontsize=10,color=GRAY)
    finish(fig,root/"21_real_window.jpg")

    fig,(left,right)=plt.subplots(1,2,figsize=(10.2,4.35),layout="constrained",width_ratios=[1.12,1])
    pos=np.arange(4); width=.23
    for j,(rule,co,hatch) in enumerate(zip(rules,[INK,CLAY,TEAL],["","///",""])):
        d=rates[rates.detector.eq(rule)]; left.bar(pos+(j-1)*width,100*d.fraction,width,
            color=co,hatch=hatch,edgecolor="white",linewidth=.4,label=rule)
    left.set(xticks=pos,xticklabels=["1","1/2","1/4","1/10"],ylim=(0,107),xlabel="Fraction of original variability (λ)",
             ylabel="Windows flagged (%)",title="Three rules on the same 136 windows")
    left.legend(loc="upper left",fontsize=8,frameon=False)
    low=rates[rates.detector.eq("Low variance")]; y=100*low.paired_change.to_numpy()
    right.errorbar(pos,y,yerr=[np.maximum(0,y-100*low.change_ci_low.to_numpy()),np.maximum(0,100*low.change_ci_high.to_numpy()-y)],
          fmt="o-",color=TEAL,ms=6,lw=2,capsize=4)
    right.axhline(0,color=INK,ls="--",lw=1.5)
    right.set(xticks=pos,xticklabels=["1","1/2","1/4","1/10"],ylim=(-6,105),xlabel="Fraction of original variability (λ)",
              ylabel="Change from original (percentage points)",title="Paired change for the variance rule")
    fig.suptitle("Controlled loss of variability in real sensor 1004 windows",fontsize=14,weight="bold")
    finish(fig,root/"22_detection_performance.jpg")

    fig,ax=plt.subplots(figsize=(7.2,3.75),layout="constrained")
    ax.plot(xs,sample,color="#9ba8ae",ls="--",label="Original window")
    ax.axhline(mean,color=INK,lw=1,label="Fixed mean")
    line,=ax.plot(xs,sample,"o-",color=TEAL,label="Transformed window",ms=4,lw=2)
    label=ax.text(.025,.08,"",transform=ax.transAxes,fontsize=11,bbox=dict(color="white",alpha=.9))
    ax.set(xlim=(.5,16.5),ylim=(sample.min()-4,sample.max()+4),xticks=[1,4,8,12,16],
           xlabel="Reading in the window",ylabel="CO₂ (ppm)",title="Reducing variability in a real 16-reading window")
    ax.legend(loc="upper center",bbox_to_anchor=(.5,-.15),ncol=3,fontsize=8,frameon=False)
    frames=np.concatenate([np.ones(7),np.linspace(1,.1,37),np.full(9,.1)])
    def draw(lam):
        values=mean+lam*(sample-mean); line.set_ydata(values)
        label.set_text(f"λ = {lam:.2f}    Mean = {mean:.1f} ppm    SD = {values.std():.1f} ppm")
        return line,label
    animation=FuncAnimation(fig,draw,frames=frames,blit=False)
    animation.save(media/"variability_reduction.mp4",writer=FFMpegWriter(fps=8,codec="libx264",extra_args=["-pix_fmt","yuv420p"]),dpi=120)
    animation.save(media/"variability_reduction.gif",writer=PillowWriter(fps=8),dpi=95)
    plt.close(fig)
