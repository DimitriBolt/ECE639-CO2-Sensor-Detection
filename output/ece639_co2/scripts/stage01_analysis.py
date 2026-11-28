"""Stage 1 only: descriptive audit and gap-safe window statistics, no detector.

All source paths/hashes are in acquisition.json. Original raw files are read-only.
Numeric float copies are derived analysis products, never replacement raw data.
"""
from pathlib import Path
from collections import Counter
import json
import hashlib
import platform
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/stage01_2026-10-29'
TABLES=ROOT/'tables/stage01_2026-10-29'
CONFIG=dict(n_windows=[4,8,16],service_max=-9999,
            positive_concentration_required=True,gap_factor=1.5,min_step_factor=.5,
            plateau_mean_min_ppm=3000,plateau_std_max_ppm=10,
            low_variability_std_max_ppm=1,plateau_fraction_for_category=.10,
            normal_min_coverage=.90,normal_min_median_std_ppm=2,
            normal_max_high_fraction=.01,normal_max_low_variability_fraction=.05,
            intermittent_min_coverage=.80,selection_uses='training dates only',
            train_end='2026-09-15',calibration_end='2026-10-07',embargo_hours=4,
            labeling='Exploratory descriptions, not an LRT or validated fault labels')


def digest(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def dump(p,obj):
    p.write_text(json.dumps(obj,ensure_ascii=False,indent=2,default=str)+'\n')


def time_split(t):
    t=pd.to_datetime(t)
    return np.where(t<pd.Timestamp(CONFIG['train_end']),'training',
                    np.where(t<pd.Timestamp(CONFIG['calibration_end']),'calibration','evaluation'))


def prepare_channel(g,step):
    """Keep exact duplicates once; reject conflicting timestamp groups for stats.
    Invalid measurements remain in the derived timeline as explicit barriers.
    """
    g=g.sort_values(['timestamp','valueid']).copy()
    distinct=g.groupby('timestamp')['concentration'].nunique(dropna=False)
    conflicts=set(distinct[distinct>1].index)
    duplicate_count=int(g.timestamp.duplicated().sum())
    g=g.drop_duplicates('timestamp',keep='first').copy()
    g['timestamp_conflict']=g.timestamp.isin(conflicts)
    g['finite']=np.isfinite(g.concentration)
    g['service']=g.finite & (g.concentration<=CONFIG['service_max'])
    g['nonpositive']=g.finite & ~g.service & (g.concentration<=0)
    g['valid']=g.finite & ~g.service & ~g.nonpositive & ~g.timestamp_conflict
    delta=g.timestamp.diff().dt.total_seconds()
    breaks=(~g.valid | ~g.valid.shift(fill_value=False) |
            (delta>CONFIG['gap_factor']*step) | (delta<CONFIG['min_step_factor']*step))
    g['segment']=breaks.cumsum().astype(int)
    g['split']=time_split(g.timestamp)
    return g,duplicate_count,len(conflicts)


def window_features(g,n,step):
    out=[]
    for _,z in g[g.valid].groupby('segment',sort=False):
        if len(z)<n:continue
        x=z.concentration.to_numpy(float)
        w=np.lib.stride_tricks.sliding_window_view(x,n)
        starts=z.timestamp.iloc[:len(z)-n+1].to_numpy()
        ends=z.timestamp.iloc[n-1:].to_numpy()
        mean=w.mean(axis=1);var=w.var(axis=1,ddof=0)
        f=pd.DataFrame(dict(sensorid=int(z.sensorid.iloc[0]),n=n,start=starts,end=ends,
                            mean=mean,variance=var,std=np.sqrt(var),sample_range=np.ptp(w,axis=1),
                            nominal_duration_hours=n*step/3600,
                            sampled_span_hours=(ends-starts)/np.timedelta64(1,'h'),
                            segment=int(z.segment.iloc[0])))
        f['split']=time_split(f.end)
        f['same_partition']=time_split(f.start)==f['split']
        f['embargo']=False
        for b in [CONFIG['train_end'],CONFIG['calibration_end']]:
            boundary=pd.Timestamp(b)
            f['embargo'] |= (f.start>=boundary)&(f.start<boundary+pd.Timedelta(hours=CONFIG['embargo_hours']))
        f['eligible_for_future_split']=f.same_partition & ~f.embargo
        f['high_plateau_candidate']=(f['mean']>CONFIG['plateau_mean_min_ppm'])&(f['std']<=CONFIG['plateau_std_max_ppm'])
        f['low_variability_candidate']=f['std']<=CONFIG['low_variability_std_max_ppm']
        out.append(f)
    return pd.concat(out,ignore_index=True) if out else pd.DataFrame()


def temporal_blocks(g,step):
    rows=[];blocksize=max(32,int(round(86400/step)))
    for seg,z in g[g.valid].groupby('segment',sort=False):
        for off in range(0,len(z),blocksize):
            v=z.iloc[off:off+blocksize]
            if len(v)<32:continue
            x=v.concentration.to_numpy()
            for lag in range(1,13):
                a,b=x[:-lag],x[lag:]
                rho=np.corrcoef(a,b)[0,1] if np.std(a)>1e-10 and np.std(b)>1e-10 else np.nan
                rows.append(dict(sensorid=int(v.sensorid.iloc[0]),start=v.timestamp.iloc[0],end=v.timestamp.iloc[-1],
                                 segment=seg,n=len(v),lag=lag,lag_hours=lag*step/3600,rho=rho,
                                 block_mean=x.mean(),block_std=x.std(ddof=0)))
    return rows


def category(row):
    if row['raw_records']==0:return 'No recent data'
    if row['usable_coverage']<CONFIG['intermittent_min_coverage']:return 'Intermittent measurements'
    if row.get('plateau_fraction_16',0)>=CONFIG['plateau_fraction_for_category']:return 'Suspected plateau'
    if (row['usable_coverage']>=CONFIG['normal_min_coverage'] and row.get('median_std_16',0)>CONFIG['normal_min_median_std_ppm']
        and row.get('high_concentration_fraction',1)<CONFIG['normal_max_high_fraction']
        and row.get('low_variability_fraction_16',1)<CONFIG['normal_max_low_variability_fraction']):return 'Statistically normal'
    return 'Inconclusive'


def main():
    TABLES.mkdir(parents=True,exist_ok=True)
    acq=json.loads((DATA/'acquisition.json').read_text());assert acq['status']=='complete'
    start=pd.Timestamp(acq['start']);end=pd.Timestamp(acq['end_inclusive'])
    frames=[];verified=[]
    for part in acq['source_parts']:
        p=Path(part['path']);assert digest(p)==part['sha256']
        t=pq.ParquetFile(p).read(columns=['valueid','sensorid','variableid','localdatetime','datavalue']).to_pandas()
        t=t[(t.localdatetime>=start)&(t.localdatetime<=end)].copy()
        t['source_table']=part['table'];t['source_part']=str(p)
        for col in ['valueid','sensorid','variableid']:t[col]=t[col].astype('int64')
        t['concentration']=pd.to_numeric(t.datavalue,errors='coerce').astype('float64')
        t=t.rename(columns={'localdatetime':'timestamp'}).drop(columns='datavalue')
        frames.append(t);verified.append(str(p))
    raw=pd.concat(frames,ignore_index=True)
    assert not raw.duplicated(['source_table','valueid']).any(),'Overlapping raw keys'
    count_checks=[]
    for table,counts in acq['database_counts'].items():
        actual=raw[raw.source_table==table].groupby('sensorid').size().to_dict()
        for sid,num in counts.items():
            got=int(actual.get(int(sid),0))
            count_checks.append(dict(table=table,sensorid=int(sid),oracle_count=num,assembled_count=got,match=got==num))
    checks=pd.DataFrame(count_checks);checks.to_csv(TABLES/'source_count_checks.csv',index=False)
    if not checks.match.all():raise ValueError('Source-count mismatch; do not analyze until resolved')
    print('All 90-day row counts match the live read-only query.',len(raw),'rows',flush=True)
    inv=[];prepared=[];features16=[];daily=[];corr=[]
    for c in acq['inventory']:
        sid=int(c['sensorid']);table=c['table'];g=raw[(raw.sensorid==sid)&(raw.source_table==table)].copy()
        g=g.sort_values(['timestamp','valueid'])
        diffs=g.timestamp.drop_duplicates().diff().dt.total_seconds();pos=diffs[diffs>0]
        step=float(pos.median()) if len(pos) else np.nan
        row=dict(c,raw_records=len(g),last_datetime=pd.to_datetime(c['last_datetime']),
                 last_record_age_days=(end-pd.to_datetime(c['last_datetime'])).total_seconds()/86400 if c['last_datetime'] else np.nan,
                 typical_interval_seconds=step,typical_interval_minutes=step/60,
                 first_in_period=g.timestamp.min(),last_in_period=g.timestamp.max())
        if len(g)==0:
            row.update(usable_records=0,raw_coverage=0,usable_coverage=0,missing_fraction_est=1,
                       null_fraction=np.nan,service_fraction=np.nan,nonpositive_fraction=np.nan,
                       duplicate_timestamp_rows=0,conflicting_timestamp_groups=0,classification='No recent data')
            inv.append(row);continue
        z,dups,conflicts=prepare_channel(g,step);prepared.append(z)
        if c['variableid']==9 and abs(step-900)<=60:
            # Native times have seconds of acquisition jitter. Grid is for
            # availability only; statistics use original timestamps/values.
            all_slots=z.timestamp.dt.round('15min');valid_slots=z.loc[z.valid,'timestamp'].dt.round('15min')
            expected=len(pd.date_range(start.ceil('15min'),end.floor('15min'),freq='15min'))
            occupied=all_slots[(all_slots>=start)&(all_slots<=end)].nunique()
            usable=valid_slots[(valid_slots>=start)&(valid_slots<=end)].nunique()
            method='15-minute grid; no interpolation; seconds jitter rounded for coverage only'
        else:
            expected=max(1,int(np.floor((end-start).total_seconds()/step))+1)
            occupied=z.timestamp.nunique();usable=int(z.valid.sum())
            method='Approximate: row count / expected count from median cadence; irregular multiplexing may violate this estimate'
        row.update(expected_records_est=expected,raw_coverage=min(1,occupied/expected),
                   usable_coverage=min(1,usable/expected),missing_fraction_est=max(0,1-occupied/expected),
                   null_fraction=float((~z.finite).sum()/len(g)),service_fraction=float(z.service.sum()/len(g)),
                   nonpositive_fraction=float(z.nonpositive.sum()/len(g)),usable_records=int(z.valid.sum()),
                   duplicate_timestamp_rows=dups,conflicting_timestamp_groups=conflicts,coverage_method=method,
                   median_ppm=float(z.loc[z.valid,'concentration'].median()),
                   high_concentration_fraction=float((z.loc[z.valid,'concentration']>3000).mean()))
        daycounts=z.assign(day=z.timestamp.dt.floor('D')).groupby('day').agg(raw=('timestamp','size'),usable=('valid','sum'),service=('service','sum'))
        for day,r in daycounts.iterrows():
            duration=(min(day+pd.Timedelta(days=1),end+pd.Timedelta(seconds=1))-max(day,start)).total_seconds()
            exp=max(1,round(duration/step))
            daily.append(dict(sensorid=sid,day=day,raw=int(r.raw),usable=int(r.usable),service=int(r.service),expected=exp,
                              availability=min(1,r.usable/exp)))
        if c['variableid']==9:
            f=window_features(z,16,step);features16.append(f)
            train=f[f.split=='training'] if len(f) else f
            row.update(median_std_16=float(f['std'].median()) if len(f) else np.nan,
                       plateau_fraction_16=float(f.high_plateau_candidate.mean()) if len(f) else np.nan,
                       low_variability_fraction_16=float(f.low_variability_candidate.mean()) if len(f) else np.nan,
                       train_median_std_16=float(train['std'].median()) if len(train) else np.nan,
                       train_plateau_fraction_16=float(train.high_plateau_candidate.mean()) if len(train) else np.nan,
                       train_low_variability_fraction_16=float(train.low_variability_candidate.mean()) if len(train) else np.nan,
                       train_median_ppm=float(z.loc[z.valid&(z.split=='training'),'concentration'].median()),
                       train_coverage=float(z.loc[z.valid&(z.split=='training'),'timestamp'].dt.round('15min').nunique()/4320),
                       train_high_fraction=float((z.loc[z.valid&(z.split=='training'),'concentration']>3000).mean()))
            cr=temporal_blocks(z,step);corr.extend(cr)
            lags=[r['rho'] for r in cr if r['lag']==1 and np.isfinite(r['rho'])]
            row['median_lag1_within_daily_blocks']=float(np.median(lags)) if lags else np.nan
            row['classification']=category(row)
            if row['plateau_fraction_16']>.95:row['descriptive_behavior']='Persistent high plateau candidate'
            elif row['high_concentration_fraction']>.99:row['descriptive_behavior']='High level with intermittent excursions; no sustained ordinary regime established'
            elif row['plateau_fraction_16']>.01:row['descriptive_behavior']='Some high low-variability windows; transitions require inspection'
            elif row['low_variability_fraction_16']>.25:row['descriptive_behavior']='Frequent low variability; cause unresolved'
            else:row['descriptive_behavior']='Variable measurements; physical validity unverified'
        else:row['classification']='Inconclusive' if row['usable_coverage']>=.8 else 'Intermittent measurements'
        inv.append(row)
    inventory=pd.DataFrame(inv).sort_values(['variableid','sensorid'])
    points=pd.concat(prepared,ignore_index=True);full16=pd.concat(features16,ignore_index=True)
    # Pick informative basalt channels from TRAINING features only. No sensor
    # is selected because of its calibration/evaluation outcomes.
    basalt=inventory[(inventory.variableid==9)&(inventory.raw_records>0)].copy()
    choices=[]
    ordinary=basalt[(basalt.train_high_fraction<.01)&(basalt.train_median_std_16>2)&(basalt.train_low_variability_fraction_16<.05)]
    if len(ordinary):choices.append((int(ordinary.sort_values('train_median_std_16',ascending=False).iloc[0].sensorid),'Ordinary variability candidate'))
    persistent=basalt[basalt.train_plateau_fraction_16>.95]
    if len(persistent):choices.append((int(persistent.assign(distance=(persistent.train_median_ppm-5000).abs()).sort_values('distance').iloc[0].sensorid),'Persistent plateau candidate'))
    mixed=basalt[(basalt.train_plateau_fraction_16>.05)&(basalt.train_plateau_fraction_16<.95)&(basalt.train_high_fraction>.05)&(basalt.train_high_fraction<.95)]
    if len(mixed):choices.append((int(mixed.assign(balance=(mixed.train_plateau_fraction_16-.5).abs()).sort_values('balance').iloc[0].sensorid),'Possible regime transitions; visual inspection required'))
    else:
        high=basalt[(basalt.train_high_fraction>.99)&(~basalt.sensorid.isin([x[0] for x in choices]))]
        if len(high):choices.append((int(high.sort_values('train_median_std_16',ascending=False).iloc[0].sensorid),'High plateau with intermittent excursions'))
    flat=basalt[(basalt.train_high_fraction<.01)&(basalt.train_low_variability_fraction_16>.25)&(~basalt.sensorid.isin([x[0] for x in choices]))]
    if len(flat):choices.append((int(flat.sort_values('train_low_variability_fraction_16',ascending=False).iloc[0].sensorid),'Low variability within plausible range'))
    dropout=basalt[(basalt.train_coverage<.9)&(~basalt.sensorid.isin([x[0] for x in choices]))]
    if len(dropout) and len(choices)<5:choices.append((int(dropout.sort_values('train_coverage').iloc[0].sensorid),'Intermittent transmission candidate'))
    if len(choices)<3:
        for _,r in ordinary.iterrows():
            if int(r.sensorid) not in [x[0] for x in choices]:choices.append((int(r.sensorid),'Additional variability comparator'))
            if len(choices)>=3:break
    ids=[x[0] for x in choices];print('Selected:',choices,flush=True)
    chosen=inventory[inventory.sensorid.isin(ids)].copy();chosen['selection_role']=chosen.sensorid.map(dict(choices))
    ff=[]
    for sid in ids:
        z=points[points.sensorid==sid];step=float(chosen.loc[chosen.sensorid==sid,'typical_interval_seconds'].iloc[0])
        for n in CONFIG['n_windows']:ff.append(window_features(z,n,step))
    features=pd.concat(ff,ignore_index=True)
    # These are counts of exploratory descriptions, not labeled accuracy.
    feature_summary=features.groupby(['sensorid','n','split']).agg(windows=('mean','size'),
                      eligible_windows=('eligible_for_future_split','sum'),mean_median=('mean','median'),
                      variance_median=('variance','median'),std_median=('std','median'),
                      plateau_candidate_windows=('high_plateau_candidate','sum'),low_variability_windows=('low_variability_candidate','sum')).reset_index()
    inventory.to_csv(TABLES/'sensor_inventory.csv',index=False)
    chosen.to_csv(TABLES/'selected_sensors.csv',index=False)
    pd.DataFrame(daily).to_csv(TABLES/'daily_availability.csv',index=False)
    correlation=pd.DataFrame(corr);correlation.to_parquet(TABLES/'temporal_correlation_blocks.parquet',index=False)
    correlation[correlation.sensorid.isin(ids)].groupby(['sensorid','lag','lag_hours']).rho.agg(['median','min','max','count']).reset_index().to_csv(TABLES/'correlation_summary.csv',index=False)
    feature_summary.to_csv(TABLES/'window_summary.csv',index=False)
    points.to_parquet(DATA/'derived_points.parquet',index=False)
    features.to_parquet(TABLES/'selected_window_features.parquet',index=False)
    full16.to_parquet(TABLES/'all_basalt_16_sample_features.parquet',index=False)
    dump(DATA/'analysis_config.json',CONFIG)
    dump(TABLES/'analysis_summary.json',dict(start=start,end_inclusive=end,all_channels=len(inventory),
         channels_with_recent_data=int((inventory.raw_records>0).sum()),basalt_channels=int((inventory.variableid==9).sum()),
         raw_records=len(raw),downloaded_rows=acq['downloaded_rows'],selected=choices,
         classifications=inventory[inventory.variableid==9].classification.value_counts().to_dict(),
         count_checks_all_passed=bool(checks.match.all()),python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,
         script_sha256=digest(__file__),proposal_sha256=digest(ROOT.parents[1]/'output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.tex')))
    print(chosen[['sensorid','sensorcode','raw_records','usable_coverage','classification','plateau_fraction_16','low_variability_fraction_16','median_lag1_within_daily_blocks']].to_string(index=False),flush=True)


if __name__=='__main__':main()
