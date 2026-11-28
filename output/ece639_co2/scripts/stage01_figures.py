"""Reproduce Stage 1 figures from saved observations; no network or detector.

The historical supplement is extracted from the existing lossless archive after
checksum verification. All plotted statistics use stage01_analysis functions.
"""
from pathlib import Path
import argparse
import json
import hashlib
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.patches import FancyBboxPatch
from matplotlib.animation import FuncAnimation, PillowWriter, FFMpegWriter
from stage01_analysis import ROOT, DATA, TABLES, prepare_channel, window_features, digest, dump

FIG=ROOT/'figures';ANI=ROOT/'animations'
IDS=[1004,1005,1020]
COLORS={1004:'#176D9C',1005:'#D17C00',1020:'#8D4E97'}
ROLES={1004:'Ordinary variability candidate',1005:'Persistent plateau candidate',1020:'High plateau with excursions'}
NS={4:'#7CB6C4',8:'#C08339',16:'#263C67'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
    'axes.spines.right':False,'axes.grid':True,'grid.alpha':.2,'svg.fonttype':'none',
    'savefig.facecolor':'white','figure.facecolor':'white'})
MANIFEST=[]
ONLY=None


def save(fig,name,title,source,use):
    if ONLY is not None and name[:2] not in ONLY:
        plt.close(fig)
        return
    fig.savefig(FIG/f'{name}.png',dpi=300,bbox_inches='tight')
    fig.savefig(FIG/f'{name}.svg',bbox_inches='tight')
    plt.close(fig)
    MANIFEST.append(dict(file=name,title=title,data=source,script='scripts/stage01_figures.py',future_use=use))
    print(name,flush=True)


def timeaxis(ax,short=False):
    loc=mdates.AutoDateLocator(minticks=4,maxticks=8)
    ax.xaxis.set_major_locator(loc)
    ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
    ax.set_xlabel('SensorDB local time (America/Phoenix, UTC−07:00)')


def plot_points(ax,z,**kw):
    # Invalid records and real gaps must be visible as breaks, including when
    # an entire timestamp is absent from the original records.
    for _,g in z[z.valid].groupby('segment',sort=False):
        ax.plot(g.timestamp,g.concentration,**kw)


def historical():
    acq=json.loads((DATA/'acquisition.json').read_text());archive=Path(acq['archive'])
    m=json.loads((archive/'manifest.json').read_text())
    start=pd.Timestamp('2021-06-18 00:00');end=pd.Timestamp('2021-06-18 18:00')
    frames=[];parts=[]
    for b in m['blocks']:
        if b['table']!='LEO_WEST.DATAVALUES' or pd.Timestamp(b['end'])<=start or pd.Timestamp(b['start'])>end:continue
        for p in b['parts']:
            path=archive/p['file'];assert digest(path)==p['sha256']
            x=pq.ParquetFile(path).read().to_pandas()
            x=x[(x.sensorid.astype(int)==1006)&(x.localdatetime>=start)&(x.localdatetime<=end)].copy()
            parts.append(dict(path=str(path),sha256=p['sha256']))
            if len(x):
                x['source_part']=str(path);frames.append(x)
    raw=pd.concat(frames,ignore_index=True).sort_values(['localdatetime','valueid'])
    raw.to_parquet(DATA/'historical_1006_2021-06-18_raw.parquet',index=False)
    z=raw.rename(columns={'localdatetime':'timestamp'}).copy()
    z['concentration']=pd.to_numeric(z.datavalue).astype(float)
    z=z.drop(columns='datavalue');z['sensorid']=z.sensorid.astype(int)
    z,dups,conflicts=prepare_channel(z,900)
    assert not dups and not conflicts
    f=window_features(z,16,900)
    z.to_csv(TABLES/'historical_1006_points.csv',index=False)
    f.to_csv(TABLES/'historical_1006_windows.csv',index=False)
    dump(DATA/'historical_1006_provenance.json',dict(sensorid=1006,table='LEO_WEST.DATAVALUES',
         variableid=9,start=start,end_inclusive=end,timezone='America/Phoenix',
         purpose='Illustration of a real historical transition; not part of the 90-day training/evaluation',
         parts=parts,raw_rows=len(raw),script_sha256=digest(__file__)))
    return z,f


def make_animation(z,f):
    fig,axs=plt.subplots(3,1,figsize=(10,7),sharex=True,gridspec_kw={'height_ratios':[2,1,1]},layout='constrained')
    fig.suptitle('Moving observation window: real historical transition\nSensor 1006 • June 18, 2021 • 16 samples (nominal 4 h)',fontsize=13)
    plot_points(axs[0],z,color='#9CA7B0',lw=1,marker='.',ms=4)
    active,=axs[0].plot([],[],color='#176D9C',marker='.',lw=1.5)
    shade=axs[0].axvspan(f.start.iloc[0],f.end.iloc[0],color='#176D9C',alpha=.12)
    meanline,=axs[1].plot([],[],color='#D17C00',lw=2)
    stdline,=axs[2].plot([],[],color='#8D4E97',lw=2)
    axs[0].set_ylabel('CO₂ (ppm)');axs[1].set_ylabel('Window mean\n(ppm)');axs[2].set_ylabel('Window std\n(ppm)')
    axs[0].set_ylim(200,5400);axs[1].set_ylim(200,5400);axs[2].set_ylim(0,f['std'].max()*1.15)
    for ax in axs:ax.set_xlim(z.timestamp.min(),z.timestamp.max())
    axs[-1].xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
    axs[-1].set_xlabel('June 18, 2021 • America/Phoenix (UTC−07:00)')
    label=axs[0].text(.02,.96,'',transform=axs[0].transAxes,va='top',bbox=dict(fc='white',ec='none',alpha=.9))
    def update(i):
        nonlocal shade
        r=f.iloc[i];v=z[(z.timestamp>=r.start)&(z.timestamp<=r.end)&z.valid]
        active.set_data(v.timestamp,v.concentration)
        shade.remove();shade=axs[0].axvspan(r.start,r.end,color='#176D9C',alpha=.12)
        meanline.set_data(f.end.iloc[:i+1],f['mean'].iloc[:i+1]);stdline.set_data(f.end.iloc[:i+1],f['std'].iloc[:i+1])
        label.set_text(f'Window end: {r.end:%H:%M:%S}\nMean = {r["mean"]:.1f} ppm  |  Std = {r["std"]:.1f} ppm')
        return active,meanline,stdline,label,shade
    anim=FuncAnimation(fig,update,frames=len(f),interval=170,blit=False)
    anim.save(ANI/'moving_window_1006.gif',writer=PillowWriter(fps=6),dpi=100)
    anim.save(ANI/'moving_window_1006.mp4',writer=FFMpegWriter(fps=6,codec='libx264',extra_args=['-pix_fmt','yuv420p']),dpi=140)
    plt.close(fig)
    MANIFEST.append(dict(file='moving_window_1006.gif / .mp4',title='Moving observation window and statistical features',data='Historical sensor 1006, June 18, 2021; verified local raw archive',script='scripts/stage01_figures.py',future_use='Presentation: window straddles transition, then settles on plateau'))
    print('animation saved',flush=True)


def main():
    FIG.mkdir(exist_ok=True);ANI.mkdir(exist_ok=True)
    p=pd.read_parquet(DATA/'derived_points.parquet');f=pd.read_parquet(TABLES/'selected_window_features.parquet')
    inv=pd.read_csv(TABLES/'sensor_inventory.csv');d=pd.read_csv(TABLES/'daily_availability.csv',parse_dates=['day'])
    source='SensorDB / saved 90-day snapshot: August 1–October 29, 2026'
    # All channels: environmental channels and gas standards are distinguished.
    groups=[inv[inv.variableid==9],inv[(inv.variableid==56)&(inv.source_role=='air')],inv[inv.source_role=='calibration_reference']]
    titles=['48 basalt channels • GMM222','28 air / vent / test channels • LI-COR','4 gas-standard channels • reference only']
    fig,axs=plt.subplots(1,3,figsize=(16,13),gridspec_kw={'width_ratios':[1.25,1.25,1]},layout='constrained')
    days=pd.date_range('2026-08-01','2026-10-29')
    for ax,g,title in zip(axs,groups,titles):
        mat=d.pivot(index='sensorid',columns='day',values='availability').reindex(index=g.sensorid,columns=days).fillna(0)
        im=ax.imshow(mat.to_numpy(),aspect='auto',vmin=0,vmax=1,cmap='Blues',interpolation='nearest')
        ax.set_yticks(range(len(g)),[f'{int(r.sensorid)} | {r.sensorcode.replace("LEO-W_", "").replace("LEO-G_", "").replace("_GMM222", "").replace("_LI-7000", "")}' for r in g.itertuples()],fontsize=7.5)
        ax.set_xticks([0,31,61,89],['Aug 01','Sep 01','Oct 01','Oct 29'],rotation=35,ha='right')
        ax.set_title(title,fontsize=11);ax.grid(False)
        ax.set_xlabel('2026 • America/Phoenix')
    fig.colorbar(im,ax=axs,shrink=.55,label='Usable observations / expected (capped at 1)')
    fig.suptitle('Figure 1. Sensor availability\nDaily completeness; LI-COR estimates use median cadence, not an operating schedule',fontsize=15)
    save(fig,'01_sensor_availability','Daily sensor availability',source+'; includes 4 channels without recent records','Data / instrumentation')
    # Raw selected traces: all points, independent y-scales clearly noted.
    fig,axs=plt.subplots(3,1,figsize=(12,9),sharex=True,layout='constrained')
    for ax,sid in zip(axs,IDS):
        z=p[p.sensorid==sid];plot_points(ax,z,color=COLORS[sid],lw=.65)
        ax.set_title(f'{sid} — {ROLES[sid]}',loc='left');ax.set_ylabel('CO₂ (ppm)')
        for boundary in ['2026-09-15','2026-10-07']:ax.axvline(pd.Timestamp(boundary),color='#777777',ls='--',lw=.8)
    timeaxis(axs[-1]);fig.suptitle('Figure 2. CO₂ concentration time series\nDifferent y-scales; dashed lines mark prospective split boundaries',fontsize=14)
    save(fig,'02_selected_time_series','Selected sensor measurements',source,'Results: observed regimes and freshness')
    # Fixed training-day comparison; retain absolute levels and a common centered scale.
    fig,axs=plt.subplots(2,2,figsize=(12,7),sharex=True,layout='constrained')
    centered_limit=0
    for col,sid in enumerate(IDS[:2]):
        z=p[(p.sensorid==sid)&(p.timestamp>='2026-08-20')&(p.timestamp<'2026-08-21')&p.valid]
        axs[0,col].plot(z.timestamp,z.concentration,'.-',color=COLORS[sid],ms=3,lw=.8)
        axs[0,col].set_title(f'{sid} — {ROLES[sid]}');axs[0,col].set_ylabel('CO₂ (ppm)')
        axs[1,col].plot(z.timestamp,z.concentration-z.concentration.mean(),'.-',color=COLORS[sid],ms=3,lw=.8)
        centered_limit=max(centered_limit,float((z.concentration-z.concentration.mean()).abs().max()))
        axs[1,col].set_ylabel('Deviation from daily mean (ppm)')
        axs[1,col].xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
        axs[1,col].set_xlabel('Aug 20, 2026 • America/Phoenix (UTC−07:00)')
    for ax in axs[1]:ax.set_ylim(-centered_limit*1.08,centered_limit*1.08)
    fig.suptitle('Figure 3. Ordinary variability vs. suspected plateau\nReal measurements on August 20, 2026; bottom panels use the same scale',fontsize=14)
    save(fig,'03_ordinary_vs_plateau','Ordinary variability vs. suspected plateau',source+'; fixed training day August 20','Results: level and variability are different features')
    for field,ylabel,num,name in [('mean','Window mean (ppm)',4,'moving_mean'),('std','Window std (ppm)',5,'moving_std'),('variance','Window variance (ppm²)',7,'moving_variance')]:
        fig,axs=plt.subplots(3,1,figsize=(12,8),sharex=True,layout='constrained')
        for ax,sid in zip(axs,IDS):
            for n in [4,8,16]:
                z=f[(f.sensorid==sid)&(f.n==n)&(f.end>='2026-08-20')&(f.end<'2026-08-23')]
                ax.plot(z.end,z[field],color=NS[n],label=f'n = {n} ({n/4:g} h nominal)',lw=1)
            ax.set_title(f'{sid} — {ROLES[sid]}',loc='left');ax.set_ylabel(ylabel)
        axs[0].legend(ncol=3,loc='best',fontsize=9);timeaxis(axs[-1])
        fig.suptitle(f'Figure {num}. Moving-window {field}\nAugust 20–22, 2026 • no interpolation • variance denominator n',fontsize=14)
        save(fig,f'{num:02d}_{name}',f'Moving-window {field}',source+'; training zoom August 20–22; complete windows stored in Parquet','Methods / results: effect of window length')
    fig,axs=plt.subplots(1,3,figsize=(15,4.8),sharey=True,layout='constrained')
    for ax,n in zip(axs,[4,8,16]):
        for sid in IDS:
            z=f[(f.sensorid==sid)&(f.n==n)].iloc[::4]
            ax.scatter(z['mean'],z['std'],s=5,alpha=.25,color=COLORS[sid],label=str(sid),rasterized=False)
        ax.set_yscale('log');ax.set_title(f'n = {n} ({n/4:g} h nominal)');ax.set_xlabel('Window mean (ppm)');ax.legend(title='Sensor ID',markerscale=2)
    axs[0].set_ylabel('Window std (ppm, log scale)')
    fig.suptitle('Figure 6. Statistical feature space\nColors identify sensors, not confirmed healthy/faulty states; every 4th window shown',fontsize=14)
    save(fig,'06_statistical_feature_space','Window mean and standard deviation',source+'; every fourth overlapping window for display only','Results: separation and high-variance plateau')
    corr=pd.read_parquet(TABLES/'temporal_correlation_blocks.parquet')
    fig,axs=plt.subplots(1,3,figsize=(13,4.5),sharey=True,layout='constrained')
    for ax,sid in zip(axs,IDS):
        g=corr[corr.sensorid==sid].groupby('lag_hours').rho
        med=g.median();lo=g.quantile(.25);hi=g.quantile(.75)
        ax.fill_between(med.index,lo,hi,color=COLORS[sid],alpha=.18,label='Block IQR')
        ax.plot(med.index,med,color=COLORS[sid],marker='o',ms=4,label='Block median')
        ax.axhline(0,color='gray',lw=.8);ax.set_title(f'Sensor {sid}');ax.set_xlabel('Lag (hours)');ax.legend(fontsize=9)
    axs[0].set_ylabel('Pearson correlation within contiguous blocks');axs[0].set_ylim(-.3,1)
    fig.suptitle('Figure 8. Temporal dependence\nDisjoint blocks of 32–96 valid samples; shading is variability across blocks, not a confidence interval',fontsize=13)
    save(fig,'08_temporal_correlation','Temporal correlation in contiguous blocks',source,'Model assumptions: independence is not automatic')
    fig,ax=plt.subplots(figsize=(16,3.5),layout='constrained');ax.axis('off');ax.set_xlim(0,16);ax.set_ylim(0,3)
    boxes=[('Measurements','CO₂ samples\nC₁, …, Cₙ'),('Observation window','n = 4, 8, 16\nNo gaps / service codes'),('Statistical features','Mean, variance, std\nTemporal dependence'),('Hypothesis test','Gaussian LRT\nThreshold calibration'),('Decision','Suspect / ordinary\nROC, P_D, P_FA')]
    for j,(title,body) in enumerate(boxes):
        x=.1+j*3.2;future=j>=3
        ax.add_patch(FancyBboxPatch((x,.85),2.7,1.35,boxstyle='round,pad=.08',fc='#F5F5F5' if future else '#ECF4FA',ec='#888888' if future else '#176D9C',ls='--' if future else '-',lw=1.5))
        ax.text(x+1.425,1.88,title,ha='center',weight='bold',fontsize=11)
        ax.text(x+1.425,1.36,body,ha='center',va='center',fontsize=10)
        ax.text(x+1.425,.48,'PLANNED: STAGE 2' if future else 'COMPLETED: STAGE 1',ha='center',fontsize=9,color='#666666' if future else '#176D9C')
        if j<4:ax.annotate('',xy=(x+3.09,1.55),xytext=(x+2.81,1.55),arrowprops=dict(arrowstyle='->',lw=1.5))
    ax.set_title('Figure 9. From observations to a statistical decision',fontsize=15,pad=12)
    save(fig,'09_conceptual_workflow','Conceptual statistical decision workflow','Schematic; no measured decision or synthetic performance curve','Methods / presentation overview')
    fig,axs=plt.subplots(1,3,figsize=(14,4.7),layout='constrained')
    for ax,sid in zip(axs,IDS):
        g=f[(f.sensorid==sid)&(f.n==16)]['std'].to_numpy()
        bins=np.geomspace(max(.1,g.min()),g.max()*1.01,45)
        ax.hist(g,bins=bins,weights=np.ones(len(g))/len(g),color=COLORS[sid],alpha=.8)
        ax.set_xscale('log');ax.set_xlabel('4-hour window std (ppm, log scale)');ax.set_ylabel('Fraction of windows per bin');ax.set_title(f'Sensor {sid}')
    fig.suptitle('Figure 10. Distributions of local variability\nOverlapping windows are descriptive observations, not independent repetitions',fontsize=14)
    save(fig,'10_window_std_distributions','Distributions of window standard deviation',source,'Results: broad variability and potential model mismatch')
    if ONLY is not None and '11' not in ONLY:return
    z,h=historical()
    fig,axs=plt.subplots(3,1,figsize=(12,8),sharex=True,layout='constrained')
    plot_points(axs[0],z,color='#176D9C',lw=1,marker='.',ms=4)
    axs[1].plot(h.end,h['mean'],color='#D17C00');axs[2].plot(h.end,h['std'],color='#8D4E97')
    for ax in axs:ax.axvline(pd.Timestamp('2021-06-18 06:45:00'),color='gray',ls='--',lw=1)
    axs[0].set_ylabel('CO₂ (ppm)');axs[1].set_ylabel('Window mean (ppm)');axs[2].set_ylabel('Window std (ppm)');timeaxis(axs[-1])
    fig.suptitle('Figure 11. Historical transition — sensor 1006\nJune 18, 2021 • 16-sample window • supplementary illustration, outside the 90-day study',fontsize=14)
    save(fig,'11_historical_transition','Historical transition to a high plateau','Verified existing raw archive; sensor 1006, June 18, 2021','Methods: window crossing a transition has high variance')
    make_animation(z,h)
    pd.DataFrame(MANIFEST).sort_values('file').to_csv(TABLES/'illustration_manifest.csv',index=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--only',help='Comma-separated figure numbers for a limited layout repair')
    parser.add_argument('--animation-only',action='store_true',help='Render saved historical points and features; no extraction or recalculation')
    args=parser.parse_args()
    ONLY=set(args.only.split(',')) if args.only else None
    if args.animation_only:
        z=pd.read_csv(TABLES/'historical_1006_points.csv',parse_dates=['timestamp'])
        h=pd.read_csv(TABLES/'historical_1006_windows.csv',parse_dates=['start','end'])
        make_animation(z,h)
    else:main()
