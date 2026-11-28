"""Figures 12–18 and real-data LRT animation, from saved Stage 2 results."""
from pathlib import Path
import json
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.animation import FuncAnimation,PillowWriter,FFMpegWriter
from scipy.stats import norm
from stage02_detector import ROOT,DATA,TABLES,Gaussian,llr_features

FIG=ROOT/'figures/stage02';ANI=ROOT/'animations/stage02'
MEAN='#C87900';LRT='#176D9C';H1='#8C4D9C'
COLORS={'Concentration threshold':MEAN,'Gaussian LRT':LRT}
ONLY=None;MANIFEST=[]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
    'axes.spines.right':False,'axes.grid':True,'grid.alpha':.2,'svg.fonttype':'none',
    'figure.facecolor':'white','savefig.facecolor':'white'})


def save(fig,name,title,data,use):
    if ONLY and name[:2] not in ONLY:plt.close(fig);return
    for ext in ['png','svg']:fig.savefig(FIG/f'{name}.{ext}',dpi=300,bbox_inches='tight')
    plt.close(fig)
    MANIFEST.append(dict(file=name,title=title,data=data,script='scripts/stage02_figures.py',future_use=use))
    print(name,flush=True)


def timeaxis(ax):
    loc=mdates.AutoDateLocator(minticks=4,maxticks=7);ax.xaxis.set_major_locator(loc)
    ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
    ax.set_xlabel('SensorDB local time (America/Phoenix, UTC−07:00)')


def history_animation():
    z=pd.read_csv(ROOT/'tables/stage01_2026-10-29/historical_1006_points.csv',parse_dates=['timestamp'])
    h=pd.read_csv(TABLES/'historical_1006_decisions.csv',parse_dates=['start','end'])
    fig,axs=plt.subplots(4,1,figsize=(11,9),sharex=True,layout='constrained',gridspec_kw={'height_ratios':[1.6,1,1,1.3]})
    fig.suptitle('From a moving observation window to the LRT decision\nHistorical sensor 1006 • 16 samples • fixed model and threshold from 2026',fontsize=13)
    axs[0].plot(z.timestamp,z.concentration,'.-',color='#ADB5BB',lw=.8,ms=3)
    active,=axs[0].plot([],[],'.-',color=LRT,lw=1.5,ms=4)
    shade=axs[0].axvspan(h.start.iloc[0],h.end.iloc[0],color=LRT,alpha=.12)
    meanline,=axs[1].plot([],[],color=MEAN,lw=2)
    varline,=axs[2].plot([],[],color=H1,lw=2)
    llrline,=axs[3].plot([],[],color=LRT,lw=2)
    gamma=h.llr_threshold.iloc[0]/1e6
    axs[3].axhline(gamma,color='#B63435',ls='--',label=f'Threshold γ / 10⁶ = {gamma:.3f}')
    axs[3].legend(loc='lower right',fontsize=9)
    axs[0].set_ylabel('Measured CO₂ (ppm)');axs[1].set_ylabel('Window mean\n(ppm)');axs[2].set_ylabel('Window variance\n(10⁶ ppm²)');axs[3].set_ylabel('Computed log Λ\n(divided by 10⁶)')
    axs[0].set_ylim(200,5400);axs[1].set_ylim(200,5400);axs[2].set_ylim(0,h.variance.max()/1e6*1.15)
    low=min(h.llr.min()/1e6,gamma);high=max(h.llr.max()/1e6,gamma);axs[3].set_ylim(low-.07*(high-low),high+.12*(high-low))
    for ax in axs:ax.set_xlim(z.timestamp.min(),z.timestamp.max())
    axs[-1].xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
    axs[-1].set_xlabel('June 18, 2021 • America/Phoenix (UTC−07:00)')
    text=axs[0].text(.015,.96,'',va='top',transform=axs[0].transAxes,bbox=dict(fc='white',ec='none',alpha=.9),fontsize=10)
    decision=axs[3].text(.015,.96,'',va='top',transform=axs[3].transAxes,bbox=dict(fc='white',ec='none',alpha=.9),fontsize=10)
    def update(i):
        nonlocal shade
        r=h.iloc[i];v=z[(z.timestamp>=r.start)&(z.timestamp<=r.end)&z.valid]
        active.set_data(v.timestamp,v.concentration);shade.remove();shade=axs[0].axvspan(r.start,r.end,color=LRT,alpha=.12)
        meanline.set_data(h.end.iloc[:i+1],h['mean'].iloc[:i+1]);varline.set_data(h.end.iloc[:i+1],h.variance.iloc[:i+1]/1e6)
        llrline.set_data(h.end.iloc[:i+1],h.llr.iloc[:i+1]/1e6)
        text.set_text(f'Window end: {r.end:%H:%M:%S}\nMean = {r["mean"]:.1f} ppm  |  Variance = {r.variance:.1f} ppm²')
        decision.set_text(f'log Λ = {r.llr:,.0f}   |   γ = {r.llr_threshold:,.0f}\nLRT: {"ALARM" if r.alarm_lrt else "no alarm"}   |   Mean threshold: {"ALARM" if r.alarm_concentration else "no alarm"}')
        decision.set_color('#B63435' if r.alarm_lrt else '#176D63')
        return active,meanline,varline,llrline,text,decision,shade
    anim=FuncAnimation(fig,update,frames=len(h),interval=170,blit=False)
    anim.save(ANI/'moving_window_lrt_1006.gif',writer=PillowWriter(fps=6),dpi=100)
    anim.save(ANI/'moving_window_lrt_1006.mp4',writer=FFMpegWriter(fps=6,codec='libx264',extra_args=['-pix_fmt','yuv420p']),dpi=120)
    plt.close(fig)
    MANIFEST.append(dict(file='moving_window_lrt_1006',title='From a moving window to the LRT decision',data='Saved real sensor 1006, June 18, 2021; fixed 2026 model/calibration; illustrative only',script='scripts/stage02_figures.py',future_use='Presentation: measured data versus computed decision'))
    print('animation saved',flush=True)


def main():
    FIG.mkdir(exist_ok=True,parents=True);ANI.mkdir(exist_ok=True,parents=True)
    cfg=json.loads((DATA/'models_and_config.json').read_text());h0=Gaussian(**cfg['h0']);h1=Gaussian(**cfg['h1_A']);hB=Gaussian(**cfg['h1_B'])
    sim=pd.read_csv(TABLES/'simulation_results.csv');iid=sim[sim.rho==0]
    thresholds=pd.read_csv(TABLES/'simulation_thresholds.csv')
    scores=pd.read_parquet(DATA/'simulation_evaluation_scores.parquet')
    # Distinct x-scales in the first two panels show both actual Gaussian widths.
    fig,axs=plt.subplots(1,3,figsize=(14,4.7),layout='constrained')
    for ax,m,label,color in [(axs[0],h0,'Scenario A: H₀',LRT),(axs[1],h1,'Scenario A: H₁',H1)]:
        x=np.linspace(m.mu-4*m.sigma,m.mu+4*m.sigma,600)
        ax.plot(x,norm.pdf(x,m.mu,m.sigma),color=color,lw=2)
        ax.fill_between(x,norm.pdf(x,m.mu,m.sigma),color=color,alpha=.12)
        ax.set_title(f'{label}\nμ = {m.mu:.2f}, σ = {m.sigma:.2f} ppm')
    x=np.linspace(h0.mu-4*h0.sigma,h0.mu+4*h0.sigma,1000)
    for m,label,color in [(h0,'H₀',LRT),(hB,'H₁',H1)]:axs[2].plot(x,norm.pdf(x,m.mu,m.sigma),label=label,color=color,lw=2)
    axs[2].set_title(f'Scenario B: same mean\nμ₀ = μ₁ = {h0.mu:.2f} ppm');axs[2].legend()
    for ax in axs:ax.set_xlabel('CO₂ concentration (ppm)');ax.set_ylabel('Probability density (ppm⁻¹)')
    fig.suptitle('Figure 12. Gaussian probability density models\nTraining-based scales; panels have separate axes; Scenario B is a constructed model',fontsize=14)
    save(fig,'12_gaussian_density_models','Gaussian probability density models','Training MLE from saved 1004/1005 observations','Methods: fixed working hypotheses')
    n=8;cut=float(thresholds.query('scenario=="B" and n==8 and rho==0 and detector=="Gaussian LRT"').threshold.iloc[0])
    fig,axs=plt.subplots(1,2,figsize=(13,5),layout='constrained')
    means=np.linspace(h0.mu-65,h0.mu+65,500);stds=np.linspace(0,60,400);xx,yy=np.meshgrid(means,stds)
    zz=llr_features(xx,yy**2,n,h0,hB)
    axs[0].contourf(xx,yy,zz>cut,levels=[-.5,.5,1.5],colors=['#F5F5F5','#D4E8F3'])
    contour=axs[0].contour(xx,yy,zz,levels=[cut],colors=[LRT],linewidths=2)
    axs[0].clabel(contour,fmt={cut:'log Λ = γ'},inline=True,fontsize=10)
    axs[0].text(h0.mu,7,'Declare H₁',ha='center',color=LRT,weight='bold')
    axs[0].set_xlabel('Window mean (ppm)');axs[0].set_ylabel('Window std (ppm)');axs[0].set_title('Decision region in sufficient features')
    ss=scores.query('scenario=="B" and n==8 and rho==0')
    bins=np.linspace(ss.llr_score.min(),ss.llr_score.max(),100)
    for state,color in [(0,LRT),(1,H1)]:
        v=ss[ss.state==state].llr_score
        axs[1].hist(v,bins=bins,weights=np.ones(len(v))/len(v),alpha=.55,color=color,label=f'H{state} simulated windows')
    axs[1].axvline(cut,color='#B63435',ls='--',label=f'γ = {cut:.2f}')
    axs[1].set_yscale('log');axs[1].set_ylim(.7/20000,1.5)
    axs[1].set_xlabel('Log-likelihood ratio log Λ');axs[1].set_ylabel('Fraction of windows per bin (log scale)');axs[1].set_title('Alarm when log Λ > γ');axs[1].legend(fontsize=9)
    fig.suptitle('Figure 13. Likelihood-ratio decision principle\nScenario B • n = 8 • target α = 0.05 • empirical H₀ calibration',fontsize=14)
    save(fig,'13_lrt_decision_principle','Likelihood-ratio decision principle','Scenario B; fixed model, independent calibration and evaluation simulations','Methods: variance and distance from the common mean')
    roc=pd.read_parquet(TABLES/'simulation_roc.parquet')
    fig,axs=plt.subplots(2,3,figsize=(14,9),sharex=True,sharey=True,layout='constrained')
    for row,scenario in enumerate(['A','B']):
        for col,n in enumerate([4,8,16]):
            ax=axs[row,col]
            ax.plot([0,1],[0,1],color='#999999',ls=':',lw=1)
            for detector,ls,marker in [('Gaussian LRT','-','o'),('Concentration threshold','--','^')]:
                z=roc[(roc.scenario==scenario)&(roc.n==n)&(roc.detector==detector)]
                result=iid[(iid.scenario==scenario)&(iid.n==n)&(iid.detector==detector)].iloc[0]
                ax.plot(z.p_fa,z.p_d,color=COLORS[detector],ls=ls,lw=1.8,label=f'{detector} (AUC {result.auc:.4f})')
                ax.scatter(result.p_fa,result.p_d,s=55,marker=marker,facecolors='none',edgecolors=COLORS[detector],zorder=5)
            ax.set_title(f'Scenario {scenario} • n = {n}');ax.set_xlabel('Probability of false alarm P_FA');ax.set_ylabel('Probability of detection P_D')
            ax.set_xlim(-.025,1.025);ax.set_ylim(-.025,1.025);ax.legend(loc='lower right',fontsize=8)
    fig.suptitle('Figure 14. ROC curves on independent simulated test windows\n20,000 windows per hypothesis; markers use separately calibrated thresholds at target α = 0.05',fontsize=14)
    save(fig,'14_roc_curves','ROC curves','iid independent evaluation simulations; calibration operating points shown separately','Results: equal performance in A, variance information in B')
    fig,axs=plt.subplots(1,2,figsize=(12,4.6),sharey=True,layout='constrained')
    for ax,scenario in zip(axs,['A','B']):
        for j,detector in enumerate(['Concentration threshold','Gaussian LRT']):
            z=iid[(iid.scenario==scenario)&(iid.detector==detector)].sort_values('n')
            ax.errorbar(z.n+(j-.5)*.12,z.p_d,yerr=[z.p_d-z.p_d_low,z.p_d_high-z.p_d],color=COLORS[detector],marker='o' if j else '^',capsize=4,label=detector,ls='-' if j else '--')
        ax.set_title(f'Scenario {scenario}');ax.set_xticks([4,8,16]);ax.set_xlabel('Window size n (15-min nominal cadence)');ax.legend(fontsize=9);ax.set_ylim(-.04,1.04)
    axs[0].set_ylabel('Probability of detection P_D')
    fig.suptitle('Figure 15. Detection probability vs. window length\nSame target α = 0.05; pointwise 95% Wilson intervals (smaller than markers at 0 and 1)',fontsize=14)
    save(fig,'15_detection_vs_window','Detection probability vs. window length','iid simulations; 20,000 evaluation windows per hypothesis','Results: ceiling effect at these training-based scales')
    fig,axs=plt.subplots(2,2,figsize=(12,8),sharex=True,sharey=True,layout='constrained')
    for row,scenario in enumerate(['A','B']):
        for col,detector in enumerate(['Concentration threshold','Gaussian LRT']):
            ax=axs[row,col]
            for mode,color,ls in [('iid calibration','#176D9C','-'),('iid threshold unchanged','#BA4335','--'),('AR1 recalibration','#438153','-.')]:
                z=sim[(sim.scenario==scenario)&(sim.detector==detector)&(sim.calibration==mode)].sort_values('n')
                label={'iid calibration':'iid test / iid calibration','iid threshold unchanged':'AR(1) test / iid calibration','AR1 recalibration':'AR(1) test / AR(1) calibration'}[mode]
                ax.errorbar(z.n,z.p_fa,yerr=[z.p_fa-z.p_fa_low,z.p_fa_high-z.p_fa],color=color,ls=ls,marker='o',ms=4,capsize=3,label=label)
            ax.axhline(.05,color='#555555',ls=':',lw=1.3,label='Target α = 0.05')
            ax.set_title(f'Scenario {scenario} • {detector}');ax.set_xticks([4,8,16]);ax.set_xlabel('Window size n');ax.set_ylabel('Actual simulated P_FA');ax.set_ylim(0,.225);ax.legend(fontsize=8)
    fig.suptitle('Figure 16. Effect of temporal correlation\nAR(1) ρ = 0.61; same iid score; only the calibration distribution changes',fontsize=14)
    save(fig,'16_temporal_correlation_effect','Effect of temporal correlation','Independent Gaussian/AR1 calibration and test samples; pointwise Wilson intervals','Model limitations: calibration is distribution-dependent')
    points=pd.read_parquet(ROOT/'data/stage01_2026-10-29/selected_points.parquet')
    real=pd.read_parquet(TABLES/'real_evaluation_scores.parquet')
    fig,axs=plt.subplots(6,1,figsize=(13,11),sharex=True,layout='constrained',gridspec_kw={'height_ratios':[1.5,.38,1.5,.38,1.5,.38]})
    for k,sid in enumerate([1004,1005,1020]):
        ax,rail=axs[2*k],axs[2*k+1]
        z=points[(points.sensorid==sid)&(points.split=='evaluation')];g=real[(real.sensorid==sid)&(real.n==16)]
        for _,v in z[z.valid].groupby('segment'):ax.plot(v.timestamp,v.concentration,color='#ADB5BB',lw=.7)
        for _,v in g.groupby('segment'):ax.plot(v.end,v['mean'],color=LRT,lw=.9)
        if sid==1004:ax.axhline(g.concentration_threshold.iloc[0],color=MEAN,ls='--',lw=1,label='Mean threshold');ax.legend(loc='lower right',fontsize=9)
        ax.set_title(f'Sensor {sid} • measured CO₂ (gray), window mean (blue)',loc='left');ax.set_ylabel('CO₂ (ppm)')
        for y,flag,color in [(1,'alarm_concentration',MEAN),(0,'alarm_lrt',LRT)]:
            rail.scatter(g.end,np.full(len(g),y),marker='|',s=12,color='#DADADA')
            rail.scatter(g.loc[g[flag],'end'],np.full(int(g[flag].sum()),y),marker='|',s=25,color=color)
        rail.set_yticks([0,1],['LRT','Mean']);rail.set_ylim(-.6,1.6);rail.grid(False)
    timeaxis(axs[-1]);fig.suptitle('Figure 17. Detectors applied to real measurements\nExploratory out-of-time evaluation • n = 16 • marks are alarm-window end times, not confirmed failures',fontsize=14)
    save(fig,'17_real_measurements_and_alarms','Detectors applied to real measurements','Saved evaluation windows October 7–29, 2026; 1004 calibration only','Real-data illustration; alarm fractions are not fault detection probabilities')
    z=pd.read_csv(ROOT/'tables/stage01_2026-10-29/historical_1006_points.csv',parse_dates=['timestamp'])
    h=pd.read_csv(TABLES/'historical_1006_decisions.csv',parse_dates=['start','end'])
    fig,axs=plt.subplots(4,1,figsize=(12,9),sharex=True,layout='constrained')
    axs[0].plot(z.timestamp,z.concentration,'.-',color='#596977',ms=3,lw=1)
    axs[1].plot(h.end,h['mean'],color=MEAN);axs[1].axhline(h.concentration_threshold.iloc[0],color=MEAN,ls='--',label='Mean threshold');axs[1].legend(fontsize=8)
    axs[2].plot(h.end,h.variance/1e6,color=H1)
    axs[3].plot(h.end,h.llr/1e6,color=LRT);axs[3].axhline(h.llr_threshold.iloc[0]/1e6,color='#B63435',ls='--',label='LRT threshold');axs[3].legend(fontsize=8)
    for ax in axs:ax.axvline(pd.Timestamp('2021-06-18 06:45'),color='gray',ls=':',lw=.9)
    for ax,label in zip(axs,['Measured CO₂ (ppm)','Window mean (ppm)','Window variance (10⁶ ppm²)','Log Λ / 10⁶']):ax.set_ylabel(label)
    axs[-1].xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'));axs[-1].set_xlabel('June 18, 2021 • America/Phoenix (UTC−07:00)')
    fig.suptitle('Figure 18. Historical transition with fixed detector parameters\nSensor 1006 • n = 16 • 2026 calibration transferred for illustration; no physical fault label',fontsize=14)
    save(fig,'18_historical_lrt_transition','Historical transition with fixed detector','Saved historical 1006 observations; no fitting on the transition','Presentation: measured signal, features, LRT and threshold')
    if not ONLY:
        history_animation()
        pd.DataFrame(MANIFEST).to_csv(TABLES/'illustration_manifest.csv',index=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--only');parser.add_argument('--animation-only',action='store_true');args=parser.parse_args()
    ONLY=set(args.only.split(',')) if args.only else None
    if args.animation_only:history_animation()
    else:main()
