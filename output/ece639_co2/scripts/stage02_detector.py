"""Gaussian plug-in LRT, empirical calibration, and Stage 2 experiments.

Only saved Stage 1 inputs are read. All output is separate from Stage 1.
This module does not download, clean, interpolate, or relabel sensor records.
"""
from pathlib import Path
from dataclasses import dataclass, asdict
import json
import hashlib
import math
import platform
import numpy as np
import pandas as pd
import scipy
from scipy.stats import norm, ncx2

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/stage02_2026-10-30'
TABLES=ROOT/'tables/stage02_2026-10-30'
POINTS=ROOT/'data/stage01_2026-10-29/selected_points.parquet'
WINDOWS=ROOT/'tables/stage01_2026-10-29/selected_window_features.parquet'
CONFIG=dict(seed=20261030,alpha=.05,simulation_calibration_windows=20000,
            simulation_evaluation_per_hypothesis=20000,n_values=[4,8,16],rho=.61,
            model_h0_sensor=1004,model_h1_sensor=1005,application_only_sensor=1020,
            threshold_method='np.quantile(1-alpha, method=higher); alarm strictly > threshold',
            real_evaluation_name='exploratory out-of-time evaluation',
            dates=dict(training=['2026-08-01','2026-09-15'],calibration=['2026-09-15','2026-10-07'],evaluation=['2026-10-07','2026-10-29 23:41:12']),
            seed_streams={'calibration_H0':10,'evaluation_H0':20,'evaluation_H1_A':30,'evaluation_H1_B':40},
            seed_key='SeedSequence([20261030, n, dependence_id, role_id]); dependence_id 0=iid, 1=AR1')


def digest(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def dump(path,value):path.write_text(json.dumps(value,ensure_ascii=False,indent=2,default=str)+'\n')


@dataclass(frozen=True)
class Gaussian:
    mu:float
    variance:float

    def __post_init__(self):
        if not np.isfinite(self.mu) or not np.isfinite(self.variance) or self.variance<=0:
            raise ValueError('Finite mean and strictly positive variance required')

    @property
    def sigma(self):return math.sqrt(self.variance)


def fit_gaussian(values):
    values=np.asarray(values,dtype=float)
    if values.ndim!=1 or len(values)<2 or not np.isfinite(values).all():
        raise ValueError('At least two finite training observations required')
    return Gaussian(float(values.mean()),float(values.var(ddof=0)))


def llr_features(mean,variance,n,h0,h1):
    """Exact fixed-parameter iid Gaussian log(p1/p0) via sufficient features."""
    mean=np.asarray(mean,dtype=float);variance=np.asarray(variance,dtype=float)
    if np.any(variance<0) or n<1:raise ValueError('Invalid window moments or n')
    return n*(np.log(h0.sigma/h1.sigma)+.5*((variance+(mean-h0.mu)**2)/h0.variance-(variance+(mean-h1.mu)**2)/h1.variance))


def llr_samples(y,h0,h1):
    """Independent direct sum-of-squares implementation for verification."""
    y=np.asarray(y,dtype=float);n=y.shape[-1]
    return n*np.log(h0.sigma/h1.sigma)+np.sum((y-h0.mu)**2,axis=-1)/(2*h0.variance)-np.sum((y-h1.mu)**2,axis=-1)/(2*h1.variance)


def calibrate(scores,alpha=.05):
    scores=np.asarray(scores,dtype=float)
    if not 0<alpha<1 or not len(scores) or not np.isfinite(scores).all():raise ValueError('Invalid calibration data')
    return float(np.quantile(scores,1-alpha,method='higher'))


def binomial_interval(k,n,confidence=.95):
    """Wilson score interval, valid at zero/all successes (pointwise MC error)."""
    if n<=0 or not 0<=k<=n:raise ValueError('Invalid binomial counts')
    z=norm.ppf(.5+confidence/2);p=k/n;den=1+z*z/n
    center=(p+z*z/(2*n))/den
    half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return max(0.,float(center-half)),min(1.,float(center+half))


def error_rates(scores0,scores1,threshold):
    k0=int(np.count_nonzero(np.asarray(scores0)>threshold));k1=int(np.count_nonzero(np.asarray(scores1)>threshold))
    n0=len(scores0);n1=len(scores1)
    l0,u0=binomial_interval(k0,n0);l1,u1=binomial_interval(k1,n1)
    return dict(false_alarms=k0,h0_windows=n0,detections=k1,h1_windows=n1,p_fa=k0/n0,p_d=k1/n1,
                p_fa_low=l0,p_fa_high=u0,p_d_low=l1,p_d_high=u1)


def empirical_roc(scores0,scores1):
    """All distinct score cutoffs, grouped ties; strict > convention.

    A threshold immediately below each distinct score includes its entire tie
    group. The first point at +inf is (0,0), the last includes all scores.
    """
    a=np.asarray(scores0,float);b=np.asarray(scores1,float)
    values=np.concatenate([a,b]);labels=np.concatenate([np.zeros(len(a),int),np.ones(len(b),int)])
    order=np.argsort(-values,kind='stable');v=values[order];y=labels[order]
    ends=np.r_[np.flatnonzero(v[:-1]!=v[1:]),len(v)-1]
    tp=np.cumsum(y)[ends];fp=(ends+1)-tp
    frame=pd.DataFrame(dict(threshold=np.r_[np.inf,np.nextafter(v[ends],-np.inf)],
                            p_fa=np.r_[0.,fp/len(a)],p_d=np.r_[0.,tp/len(b)]))
    auc=float(np.trapezoid(frame.p_d,frame.p_fa))
    return frame,auc


def gaussian_draw(model,n,m,rho,role):
    dep=int(rho!=0)
    rng=np.random.default_rng(np.random.SeedSequence([CONFIG['seed'],n,dep,role]))
    z=rng.standard_normal((m,n))
    if rho:
        R=rho**np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
        z=z@np.linalg.cholesky(R).T
    return model.mu+model.sigma*z


def theoretical_probability(detector,threshold,n,generating,h0,h1):
    """iid model check, including a noncentral chi-square LRT probability."""
    if detector=='Concentration threshold':return float(norm.sf((threshold-generating.mu)/(generating.sigma/np.sqrt(n))))
    a=.5/h0.variance-.5/h1.variance
    b=h1.mu/h1.variance-h0.mu/h0.variance
    c=np.log(h0.sigma/h1.sigma)+h0.mu*h0.mu/(2*h0.variance)-h1.mu*h1.mu/(2*h1.variance)
    if abs(a)<1e-15:
        if abs(b)<1e-15:return float(0>threshold)
        cut=(threshold/n-c)/b
        return float(norm.sf((cut-generating.mu)/(generating.sigma/np.sqrt(n))) if b>0 else norm.cdf((cut-generating.mu)/(generating.sigma/np.sqrt(n))))
    center=-b/(2*a);r2=(threshold-n*(c-a*center*center))/a
    if r2<=0:return 0. if a<0 else 1.
    noncentrality=n*(generating.mu-center)**2/generating.variance
    return float(ncx2.cdf(r2/generating.variance,n,noncentrality) if a<0 else ncx2.sf(r2/generating.variance,n,noncentrality))


def score_arrays(y,h0,h1):
    return {'Concentration threshold':y.mean(axis=1),'Gaussian LRT':llr_features(y.mean(axis=1),y.var(axis=1,ddof=0),y.shape[1],h0,h1)}


def simulate(h0,h1a):
    scenarios={'A':h1a,'B':Gaussian(h0.mu,h1a.variance)}
    results=[];thresholds=[];rocs=[];scores_saved=[];iid_cuts={}
    for rho in [0.,CONFIG['rho']]:
        for n in CONFIG['n_values']:
            cal=gaussian_draw(h0,n,CONFIG['simulation_calibration_windows'],rho,10)
            e0=gaussian_draw(h0,n,CONFIG['simulation_evaluation_per_hypothesis'],rho,20)
            for scenario,h1 in scenarios.items():
                e1=gaussian_draw(h1,n,CONFIG['simulation_evaluation_per_hypothesis'],rho,30 if scenario=='A' else 40)
                sc=score_arrays(cal,h0,h1);s0=score_arrays(e0,h0,h1);s1=score_arrays(e1,h0,h1)
                for detector in sc:
                    cut=calibrate(sc[detector],CONFIG['alpha'])
                    thresholds.append(dict(scenario=scenario,n=n,rho=rho,detector=detector,threshold=cut,
                        calibration_windows=len(cal),calibration_alarm_count=int((sc[detector]>cut).sum()),
                        calibration_alarm_fraction=float((sc[detector]>cut).mean())))
                    if rho==0:iid_cuts[(scenario,n,detector)]=cut
                    modes=[('iid calibration',cut)] if rho==0 else [('iid threshold unchanged',iid_cuts[(scenario,n,detector)]),('AR1 recalibration',cut)]
                    roc,auc=empirical_roc(s0[detector],s1[detector])
                    if rho==0:
                        roc=roc.assign(scenario=scenario,n=n,detector=detector)
                        rocs.append(roc)
                    for mode,threshold in modes:
                        row=dict(scenario=scenario,n=n,rho=rho,calibration=mode,detector=detector,threshold=threshold,auc=auc,
                            **error_rates(s0[detector],s1[detector],threshold))
                        if rho==0:
                            row['model_p_fa_at_empirical_threshold']=theoretical_probability(detector,threshold,n,h0,h0,h1)
                            row['model_p_d_at_empirical_threshold']=theoretical_probability(detector,threshold,n,h1,h0,h1)
                        results.append(row)
                    # Persist all simulated feature scores for independent rate/ROC checks.
                    for state,ss in [(0,s0),(1,s1)]:
                        if detector=='Gaussian LRT':
                            scores_saved.append(pd.DataFrame(dict(scenario=scenario,n=n,rho=rho,state=state,
                                repeat=np.arange(len(ss[detector])),mean_score=ss['Concentration threshold'],llr_score=ss['Gaussian LRT'])))
    pd.DataFrame(thresholds).to_csv(TABLES/'simulation_thresholds.csv',index=False)
    pd.concat(rocs,ignore_index=True).to_parquet(TABLES/'simulation_roc.parquet',index=False)
    pd.concat(scores_saved,ignore_index=True).to_parquet(DATA/'simulation_evaluation_scores.parquet',index=False)
    result=pd.DataFrame(results);result.to_csv(TABLES/'simulation_results.csv',index=False)
    return result


def alarm_runs(g,flag):
    """Consecutive alarm END times, never bridged over invalid/missing windows.

    Observation support is recorded separately; this does not assert a true
    failure onset/duration. A non-alarm between two alarms ends the run.
    """
    g=g.sort_values('end').copy();on=g[flag].to_numpy(bool)
    delta=g.end.diff().dt.total_seconds().to_numpy()
    new=np.r_[True,(np.diff(g.segment.to_numpy())!=0)|(delta[1:]>1350)|(delta[1:]<450)|(on[1:]!=on[:-1])]
    g['run']=np.cumsum(new)
    rows=[]
    for _,z in g[g[flag]].groupby('run'):
        rows.append(dict(first_alarm_end=z.end.iloc[0],last_alarm_end=z.end.iloc[-1],
            observation_support_start=z.start.min(),observation_support_end=z.end.max(),
            alarm_windows=len(z),alarm_end_span_hours=(z.end.max()-z.end.min()).total_seconds()/3600))
    return rows


def apply_real(features,h0,h1):
    cuts=[];scored=[];rows=[];runs=[]
    # No training or calibration routine accepts an evaluation frame.
    for n in CONFIG['n_values']:
        cal=features[(features.sensorid==1004)&(features.n==n)&(features.split=='calibration')&features.eligible_for_future_split]
        cmean=calibrate(cal['mean']);cllr=calibrate(llr_features(cal['mean'],cal.variance,n,h0,h1))
        for detector,cut,values in [('Concentration threshold',cmean,cal['mean']),('Gaussian LRT',cllr,llr_features(cal['mean'],cal.variance,n,h0,h1))]:
            cuts.append(dict(n=n,detector=detector,threshold=cut,calibration_sensor=1004,calibration_windows=len(cal),
                first_start=cal.start.min(),last_end=cal.end.max(),alarm_count=int((values>cut).sum()),alarm_fraction=float((values>cut).mean())))
        for sid in [1004,1005,1020]:
            g=features[(features.sensorid==sid)&(features.n==n)&(features.split=='evaluation')&features.eligible_for_future_split].copy()
            g['llr']=llr_features(g['mean'],g.variance,n,h0,h1)
            g['concentration_threshold']=cmean;g['llr_threshold']=cllr
            g['alarm_concentration']=g['mean']>cmean;g['alarm_lrt']=g.llr>cllr
            scored.append(g)
            rows.append(dict(sensorid=sid,n=n,windows=len(g),first_window_start=g.start.min(),first_decision_time=g.end.min(),last_decision_time=g.end.max(),
                concentration_alarms=int(g.alarm_concentration.sum()),lrt_alarms=int(g.alarm_lrt.sum()),
                concentration_alarm_fraction=float(g.alarm_concentration.mean()),lrt_alarm_fraction=float(g.alarm_lrt.mean()),
                discordant_windows=int((g.alarm_concentration!=g.alarm_lrt).sum())))
            for detector,flag in [('Concentration threshold','alarm_concentration'),('Gaussian LRT','alarm_lrt')]:
                runs.extend(dict(sensorid=sid,n=n,detector=detector,**r) for r in alarm_runs(g,flag))
    pd.DataFrame(cuts).to_csv(TABLES/'real_calibration_thresholds.csv',index=False)
    pd.concat(scored,ignore_index=True).to_parquet(TABLES/'real_evaluation_scores.parquet',index=False)
    pd.DataFrame(rows).to_csv(TABLES/'real_evaluation_summary.csv',index=False)
    pd.DataFrame(runs).to_csv(TABLES/'real_alarm_intervals.csv',index=False)
    return pd.DataFrame(rows)


def verify_partition_support(points,features):
    rows=[]
    for sid in [1004,1005,1020]:
        z=points[points.sensorid==sid].sort_values('timestamp')
        # Mark all native samples used by each partition, for every window size.
        sets={name:set() for name in ['training','calibration','evaluation']}
        sets['training']=set(z.loc[z.valid&(z.split=='training'),'timestamp'])
        ts=z.timestamp.to_numpy()
        for name in ['calibration','evaluation']:
            f=features[(features.sensorid==sid)&(features.split==name)&features.eligible_for_future_split]
            for w in f.itertuples():
                lo=np.searchsorted(ts,w.start.to_datetime64());hi=np.searchsorted(ts,w.end.to_datetime64(),side='right')
                used=z.iloc[lo:hi]
                assert len(used)==w.n and used.valid.all() and used.segment.nunique()==1
                assert np.isclose(used.concentration.mean(),w.mean,rtol=1e-12,atol=1e-9)
                assert np.isclose(used.concentration.var(ddof=0),w.variance,rtol=1e-10,atol=1e-8)
                sets[name].update(used.timestamp)
        for a,b in [('training','calibration'),('training','evaluation'),('calibration','evaluation')]:
            overlap=len(sets[a]&sets[b]);assert overlap==0
            rows.append(dict(sensorid=sid,partition_a=a,partition_b=b,shared_timestamps=overlap))
    pd.DataFrame(rows).to_csv(TABLES/'partition_overlap_checks.csv',index=False)


def main():
    DATA.mkdir(parents=True,exist_ok=True);TABLES.mkdir(parents=True,exist_ok=True)
    snapshot=json.loads((DATA/'input_preservation_snapshot.json').read_text())
    for path,sha in snapshot['inputs'].items():assert digest(path)==sha,path
    points=pd.read_parquet(POINTS);features=pd.read_parquet(WINDOWS)
    estimates=[];models={}
    train=points[points.valid&(points.split=='training')].copy()
    assert train.timestamp.max()<pd.Timestamp('2026-09-15')
    for sid,g in train.groupby('sensorid'):
        model=fit_gaussian(g.concentration);models[int(sid)]=model
        estimates.append(dict(sensorid=int(sid),observations=len(g),start=g.timestamp.min(),end=g.timestamp.max(),
            mu=model.mu,variance=model.variance,sigma=model.sigma,used_in_detector=int(sid) in [1004,1005]))
    pd.DataFrame(estimates).to_csv(TABLES/'training_parameter_estimates.csv',index=False)
    h0=models[1004];h1=models[1005]
    dump(DATA/'models_and_config.json',dict(config=CONFIG,h0=asdict(h0),h1_A=asdict(h1),h1_B=asdict(Gaussian(h0.mu,h1.variance)),sensor_estimates=estimates))
    verify_partition_support(points,features)
    sim=simulate(h0,h1);real=apply_real(features,h0,h1)
    h=pd.read_csv(ROOT/'tables/stage01_2026-10-29/historical_1006_windows.csv',parse_dates=['start','end'])
    realcuts=pd.read_csv(TABLES/'real_calibration_thresholds.csv').query('n==16').set_index('detector').threshold
    h['llr']=llr_features(h['mean'],h.variance,16,h0,h1)
    h['llr_threshold']=realcuts['Gaussian LRT'];h['concentration_threshold']=realcuts['Concentration threshold']
    h['alarm_lrt']=h.llr>h.llr_threshold;h['alarm_concentration']=h['mean']>h.concentration_threshold
    h.to_csv(TABLES/'historical_1006_decisions.csv',index=False)
    # One deterministic rerun of a stream and formula identity: not a second study.
    first=gaussian_draw(h0,4,20000,0.,20);second=gaussian_draw(h0,4,20000,0.,20)
    assert np.array_equal(first,second)
    assert np.allclose(llr_samples(first,h0,h1),llr_features(first.mean(1),first.var(1),4,h0,h1),rtol=1e-12,atol=1e-8)
    for rel,sha in snapshot['stage01_preserved_files'].items():assert digest(ROOT/rel)==sha,rel
    dump(DATA/'validation_summary.json',dict(stage01_preservation=True,proposal_preserved=True,partition_disjoint=True,
        saved_windows_match_original_points=True,seed_stream_exact_replay=True,direct_and_feature_llr_match=True,
        python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
        script_sha256=digest(__file__),input_sha256=snapshot['inputs']))
    print(sim[sim.rho==0][['scenario','n','detector','p_fa','p_d','auc']].to_string(index=False),flush=True)
    print(real.to_string(index=False),flush=True)


if __name__=='__main__':main()
