"""Make talk-sized figures from accepted raster figures, simulation tables and training summaries."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image, ImageOps
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

HERE=Path(__file__).resolve().parent
REPO=HERE.parent
ASSETS=HERE/"assets"
TEAL,INK,CLAY,GRAY="#087B79","#172E40","#A44425","#647584"
plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"axes.axisbelow":True,
   "font.size":13,"axes.labelcolor":INK,"text.color":INK,"axes.titlecolor":INK,"xtick.color":INK,"ytick.color":INK})
def save(fig,name):
    fig.savefig(ASSETS/name,dpi=210,facecolor="white",bbox_inches="tight",pad_inches=.08,pil_kwargs={"quality":91})
    plt.close(fig)
def normalized_crop(source,box,name,limit=1500):
    with Image.open(source) as image:
        image=image.convert("RGB")
        x,y=image.size
        image=image.crop(tuple(round(v*s) for v,s in zip(box,(x,y,x,y))))
        image.thumbnail((limit,limit))
        image.save(ASSETS/name,quality=91,optimize=True)
def lorenz():
    def rhs(t,u):
        x,y,z=u; return (10*(y-x),x*(28-z)-y,x*y-(8/3)*z)
    times=np.linspace(0,38,3801)
    trajectories=[solve_ivp(rhs,(0,38),[1+d,1,1],method="DOP853",rtol=5e-12,atol=5e-14,t_eval=times).y[0] for d in [0,1e-4]]
    fig,axes=plt.subplots(1,2,figsize=(7.2,3.25),sharey=True,layout="constrained")
    for ax,(start,end),label in zip(axes,[(0,5),(31,36)],["Initially","Later"]):
        ix=(times>=start)&(times<=end)
        for yn,color,ls in zip(trajectories,(INK,CLAY),("-","--")):ax.plot(times[ix],yn[ix],color=color,ls=ls,lw=1.75)
        ax.set(xlabel="Model time",title=label,ylim=(-22,22),yticks=[-20,0,20]);ax.grid(axis="y",alpha=.2)
    axes[0].set_ylabel("Lorenz state x(t)")
    save(fig,"lorenz.jpg")
def roc():
    p=next((REPO/"output/ece639_co2/tables").glob("*/simulation_roc.parquet"));df=pd.read_parquet(p)
    rates=pd.read_csv(next((REPO/"output/ece639_co2/tables").glob("*/simulation_results.csv")))
    fig,ax=plt.subplots(figsize=(5.45,3.75),layout="constrained")
    for rule,color,ls,m in [("Gaussian LRT",TEAL,"-","o"),("Concentration threshold",CLAY,"--","s")]:
        d=df[(df.n==16)&(df.scenario=="B")&(df.detector==rule)]
        # Keep curve corners and endpoints. Constant-vertical and horizontal steps need only their ends.
        xy=d[["p_fa","p_d"]].to_numpy(); steps=np.diff(xy,axis=0)
        keep=np.r_[True,np.any(np.sign(steps[1:])!=np.sign(steps[:-1]),axis=1),True]
        ax.plot(xy[keep,0],xy[keep,1],color=color,ls=ls,lw=2.5,label=rule)
        op=rates[(rates.n==16)&(rates.scenario=="B")&(rates.calibration=="iid calibration")&(rates.detector==rule)].iloc[0]
        ax.scatter(op.p_fa,op.p_d,color=color,marker=m,s=55,zorder=3)
    ax.plot([0,1],[0,1],":",color=GRAY,lw=1)
    ax.set(xlim=(-.035,1.03),ylim=(-.045,1.06),xlabel="False-alarm probability",ylabel="Detection probability")
    ax.legend(loc="lower right",fontsize=10,frameon=False)
    save(fig,"roc_same_mean.jpg")
def controlled():
    d=pd.read_csv(REPO/"stage03/controlled_rates.csv")
    fig,ax=plt.subplots(figsize=(6.6,3.0),layout="constrained");xs=np.arange(4)
    for i,(rule,col,hatch) in enumerate([("Concentration",INK,""),("Gaussian LRT",CLAY,"///"),("Low variance",TEAL,"")]):
        g=d[d.detector==rule]
        ax.bar(xs+(i-1)*.23,100*g.fraction,.23,color=col,edgecolor="white",hatch=hatch,lw=.5,label=rule)
    ax.set(xticks=xs,xticklabels=["Original","1/2","1/4","1/10"],yticks=[0,25,50,75,100],ylim=(0,104),xlabel="Remaining fraction of the within-window SD",ylabel="Flagged (%)")
    ax.grid(axis="y",alpha=.18);ax.legend(loc="upper left",frameon=False,fontsize=10)
    save(fig,"controlled.jpg")
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--exterior",type=Path);ap.add_argument("--slope",type=Path)
    args=ap.parse_args();ASSETS.mkdir(exist_ok=True)
    for source,name,ratio in [(args.exterior,"biosphere.jpg",(.55,.49)),(args.slope,"leo.jpg",(.55,.53))]:
        if source:
            with Image.open(source) as raw:
                Photo=ImageOps.fit(raw.convert("RGB"),(1040,1200),method=Image.Resampling.LANCZOS,centering=ratio)
                Photo.save(ASSETS/name,quality=90,optimize=True)
    f=REPO/"output/ece639_co2/figures";s=REPO/"stage03/figures"
    normalized_crop(next(f.glob("03_*png")),(0,.531,1,1),"ordinary_centered.jpg",2000)
    transition = next((f/"stage02").glob("18_*png"))
    normalized_crop(transition,(.001,.058,1,.279),"historical_trace.jpg",1550)
    normalized_crop(transition,(.001,.725,1,.999),"historical_score.jpg",1550)
    normalized_crop(s/"19_distributions.jpg",(.362,.109,.676,.374),"window_mean_fit.jpg",920)
    normalized_crop(s/"20_quantiles.jpg",(0,0,1,1),"qq.jpg",2400)
    lorenz();roc();controlled()

if __name__=="__main__":main()
