"""Read-only replay of the portable review package; no database/full archive.

Verifies packaged input hashes, training MLE, independent seed streams, all
simulation scores/rates/ROC and real calibration/evaluation arithmetic.
Run from any directory: python3 scripts/stage02_portable_replay.py
"""
import json
import numpy as np
import pandas as pd
from stage02_detector import (ROOT,DATA,TABLES,Gaussian,fit_gaussian,calibrate,
    llr_features,gaussian_draw,score_arrays,error_rates,empirical_roc,digest)


def main():
    manifest=DATA/'artifact_checksums.json'
    if manifest.exists():
        for relative,sha in json.loads(manifest.read_text()).items():
            assert digest(ROOT/relative)==sha,relative
    cfg=json.loads((DATA/'models_and_config.json').read_text())
    h0=Gaussian(**cfg['h0']);models={'A':Gaussian(**cfg['h1_A']),'B':Gaussian(**cfg['h1_B'])}
    points=pd.read_parquet(ROOT/'data/stage01_2026-10-29/selected_points.parquet')
    features=pd.read_parquet(ROOT/'tables/stage01_2026-10-29/selected_window_features.parquet')
    estimates=pd.read_csv(TABLES/'training_parameter_estimates.csv')
    for r in estimates.itertuples():
        g=points[(points.sensorid==r.sensorid)&points.valid&(points.split=='training')]
        m=fit_gaussian(g.concentration)
        assert len(g)==r.observations
        np.testing.assert_allclose([m.mu,m.variance],[r.mu,r.variance],rtol=1e-12)
    saved=pd.read_parquet(DATA/'simulation_evaluation_scores.parquet')
    score_cache={}
    for (scenario,n,rho,state),g in saved.groupby(['scenario','n','rho','state']):
        generating=h0 if state==0 else models[scenario]
        role=20 if state==0 else (30 if scenario=='A' else 40)
        y=gaussian_draw(generating,int(n),len(g),float(rho),role)
        ss=score_arrays(y,h0,models[scenario]);g=g.sort_values('repeat')
        np.testing.assert_allclose(g.mean_score,ss['Concentration threshold'],rtol=1e-12,atol=1e-9)
        np.testing.assert_allclose(g.llr_score,ss['Gaussian LRT'],rtol=1e-12,atol=1e-7)
        score_cache[(scenario,n,rho,state)]=ss
    thresholds=pd.read_csv(TABLES/'simulation_thresholds.csv')
    for r in thresholds.itertuples():
        cal=gaussian_draw(h0,r.n,r.calibration_windows,r.rho,10)
        c=calibrate(score_arrays(cal,h0,models[r.scenario])[r.detector])
        np.testing.assert_allclose(c,r.threshold,rtol=1e-12,atol=1e-7)
    results=pd.read_csv(TABLES/'simulation_results.csv')
    for r in results.itertuples():
        s0=score_cache[(r.scenario,r.n,r.rho,0)][r.detector]
        s1=score_cache[(r.scenario,r.n,r.rho,1)][r.detector]
        calc=error_rates(s0,s1,r.threshold)
        for key,value in calc.items():np.testing.assert_allclose(value,getattr(r,key),rtol=1e-12,atol=1e-12)
        tc=thresholds[(thresholds.scenario==r.scenario)&(thresholds.n==r.n)&(thresholds.detector==r.detector)&(thresholds.rho==(0 if r.calibration=='iid threshold unchanged' else r.rho))].threshold.iloc[0]
        np.testing.assert_allclose(r.threshold,tc,rtol=1e-12,atol=1e-7)
    rocs=pd.read_parquet(TABLES/'simulation_roc.parquet')
    for (scenario,n,detector),g in rocs.groupby(['scenario','n','detector']):
        roc,auc=empirical_roc(score_cache[(scenario,n,0.,0)][detector],score_cache[(scenario,n,0.,1)][detector])
        np.testing.assert_array_equal(roc[['p_fa','p_d']],g[['p_fa','p_d']])
        np.testing.assert_allclose(roc.threshold,g.threshold,rtol=1e-12,atol=1e-7)
        expected=results[(results.scenario==scenario)&(results.n==n)&(results.detector==detector)&(results.rho==0)].auc.iloc[0]
        np.testing.assert_allclose(auc,expected,atol=1e-12)
    realcuts=pd.read_csv(TABLES/'real_calibration_thresholds.csv')
    for r in realcuts.itertuples():
        c=features[(features.sensorid==1004)&(features.n==r.n)&(features.split=='calibration')&features.eligible_for_future_split]
        ss=c['mean'] if r.detector=='Concentration threshold' else llr_features(c['mean'],c.variance,r.n,h0,models['A'])
        np.testing.assert_allclose(calibrate(ss),r.threshold,rtol=1e-12,atol=1e-7)
    real=pd.read_parquet(TABLES/'real_evaluation_scores.parquet')
    for (sid,n),g in real.groupby(['sensorid','n']):
        np.testing.assert_allclose(llr_features(g['mean'],g.variance,int(n),h0,models['A']),g.llr,rtol=1e-12,atol=1e-7)
        np.testing.assert_array_equal(g.alarm_lrt,g.llr>g.llr_threshold)
        np.testing.assert_array_equal(g.alarm_concentration,g['mean']>g.concentration_threshold)
    print('PASS: hashes, training MLE, all simulation seed streams, calibration, error rates, ROC and real-data decisions. No files changed.')


if __name__=='__main__':main()
