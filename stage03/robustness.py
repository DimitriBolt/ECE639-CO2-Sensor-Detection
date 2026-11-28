"""Stage 3 offline analysis. Input is the authorized, frozen ECE 639 snapshots."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "output/ece639_co2/scripts"))
from stage02_detector import Gaussian, calibrate, llr_features, llr_samples
from robustness_figures import make_figures

N = 16
LAMBDAS = (1.0, 0.5, 0.25, 0.1)
RULES = ("Concentration", "Gaussian LRT", "Low variance")
BLOCK_DAYS, REPLICATES, SEED = 3, 6000, 63903
POINTS = "data/stage01_2026-10-29/selected_points.parquet"
WINDOWS = "tables/stage01_2026-10-29/selected_window_features.parquet"
MODEL = "data/stage02_2026-10-30/models_and_config.json"
CUTS = "tables/stage02_2026-10-30/real_calibration_thresholds.csv"

def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def disjoint(frame):
    """Greedy chronological windows on one sensor, including both endpoint samples."""
    kept, last = [], pd.Timestamp.min
    for row in frame.sort_values(["start", "end"]).itertuples():
        if row.start > last:
            kept.append(row.Index)
            last = row.end
    result = frame.loc[kept].reset_index(drop=True)
    assert (result.start.iloc[1:].to_numpy() > result.end.iloc[:-1].to_numpy()).all()
    return result

def sample_matrix(points, windows):
    values = points.loc[points.valid].set_index("timestamp").sort_index()
    assert values.index.is_unique
    samples = []
    for row in windows.itertuples():
        block = values.loc[row.start:row.end]
        assert len(block) == N and block.index[0] == row.start and block.index[-1] == row.end
        assert block.segment.eq(row.segment).all() and block.split.eq(row.split).all()
        samples.append(block.concentration.to_numpy(dtype=float))
    result = np.stack(samples)
    np.testing.assert_allclose(result.mean(axis=1), windows["mean"], rtol=0, atol=2e-10)
    np.testing.assert_allclose(result.var(axis=1), windows.variance, rtol=1e-8, atol=3e-6)
    return result

def diagnostic_rows(points, features, model):
    series, rows = {}, []
    for sid in (1004, 1005, 1020):
        obs = points.loc[(points.sensorid == sid) & points.valid & points.split.eq("training"), "concentration"].to_numpy()
        train = disjoint(features.loc[(features.sensorid == sid) & features.split.eq("training")])
        means, variances = train["mean"].to_numpy(), train.variance.to_numpy()
        assert (variances > 0).all()
        params = next(s for s in model["sensor_estimates"] if s["sensorid"] == sid)
        mu, sd = params["mu"], params["sigma"]
        np.testing.assert_allclose([obs.mean(), obs.std()], [mu, sd], rtol=1e-11)
        for kind, vector, reference in (
            ("Reading", obs, stats.norm(mu, sd)),
            ("Window mean", means, stats.norm(mu, sd / np.sqrt(N))),
            ("Window variance", variances, stats.chi2(N-1, scale=sd**2/N)),
        ):
            lower, upper = reference.ppf([0.025, 0.975])
            empirical = np.quantile(vector, [0, .025, .5, .975, 1])
            rows.append(dict(sensor=sid, statistic=kind, count=len(vector), mean=vector.mean(),
                             sd=vector.std(), skew=stats.skew(vector), minimum=empirical[0],
                             q025=empirical[1], median=empirical[2], q975=empirical[3], maximum=empirical[4],
                             model_q025=lower, model_q975=upper,
                             fraction_inside_model_95=np.mean((vector >= lower) & (vector <= upper))))
            series[sid,kind] = (vector,reference)
    return series, pd.DataFrame(rows)

def bootstrap_weights(dates):
    """Resample 3 consecutive calendar dates at a time; all paired conditions share weights."""
    dates = pd.DatetimeIndex(dates).normalize()
    calendar = pd.date_range(dates.min(), dates.max(), freq="D")
    day_index = calendar.get_indexer(dates)
    days = len(calendar)
    rng = np.random.default_rng(SEED)
    starts = rng.integers(days, size=(REPLICATES, int(np.ceil(days / BLOCK_DAYS))))
    sampled = ((starts[:, :, None] + np.arange(BLOCK_DAYS)) % days).reshape(REPLICATES, -1)[:, :days]
    counts = np.zeros((REPLICATES, days), dtype=int)
    np.add.at(counts, (np.arange(REPLICATES)[:,None], sampled), 1)
    weights = counts[:,day_index]
    return weights / weights.sum(axis=1, keepdims=True), days

def compare(samples, end_dates, h0, h1, cuts):
    base = samples.mean(axis=1, keepdims=True)
    variances = samples.var(axis=1)
    alarm_sets, mean_error, var_error = [], 0., 0.
    for lam in LAMBDAS:
        reduced = base + lam * (samples - base)
        observed_mean, observed_var = reduced.mean(axis=1), reduced.var(axis=1)
        mean_error = max(mean_error, float(np.max(np.abs(observed_mean - base[:,0]))))
        var_error = max(var_error, float(np.max(np.abs(observed_var - lam**2 * variances))))
        np.testing.assert_allclose(observed_mean, base[:,0], atol=2e-11, rtol=0)
        np.testing.assert_allclose(observed_var, lam**2 * variances, atol=2e-10, rtol=0)
        score = llr_features(observed_mean, observed_var, N, h0, h1)
        np.testing.assert_allclose(score, llr_samples(reduced,h0,h1), rtol=2e-14)
        alarm_sets.append(np.column_stack([observed_mean > cuts[0], score > cuts[1], observed_var < cuts[2]]))
    decisions = np.stack(alarm_sets).astype(int)
    assert (decisions[:,:,0] == decisions[0,:,0]).all()
    assert (np.diff(decisions[:,:,2], axis=0) >= 0).all()
    weights, days = bootstrap_weights(end_dates)
    rows, pairs = [], []
    for i, lam in enumerate(LAMBDAS):
        for j, rule in enumerate(RULES):
            alarms = decisions[i,:,j]
            change = alarms - decisions[0,:,j]
            ci = np.quantile(weights @ change, [.025, .975])
            rows.append(dict(lambda_value=lam, detector=rule, windows=len(alarms), alarms=alarms.sum(),
                             fraction=alarms.mean(), newly_flagged=(change==1).sum(), cleared=(change==-1).sum(),
                             paired_change=change.mean(), change_ci_low=ci[0], change_ci_high=ci[1]))
        for j,k in [(2,0),(2,1),(1,0)]:
            delta = decisions[i,:,j]-decisions[i,:,k]
            ci = np.quantile(weights @ delta,[.025,.975])
            pairs.append(dict(lambda_value=lam, detector=RULES[j], comparator=RULES[k],
                              paired_difference=delta.mean(), ci_low=ci[0], ci_high=ci[1]))
    return pd.DataFrame(rows), pd.DataFrame(pairs), dict(max_mean_error_ppm=mean_error,
              max_variance_error_ppm2=var_error,calendar_days=days,source_windows=len(samples),
              block_days=BLOCK_DAYS,resamples=REPLICATES,seed=SEED)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Authorized output/ece639_co2 directory")
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    src, out = args.source, args.out
    out.mkdir(exist_ok=True, parents=True)
    source_hashes = {p:sha256(src/p) for p in (POINTS, WINDOWS, MODEL, CUTS)}
    inventory = json.loads((HERE.parent/"provenance/original_files.json").read_text())
    expected = {row["path"].removeprefix("output/ece639_co2/"):row["sha256"] for row in inventory}
    assert all(expected[p] == digest for p,digest in source_hashes.items())
    points = pd.read_parquet(src/POINTS)
    windows = pd.read_parquet(src/WINDOWS)
    windows = windows.loc[(windows.n == N) & windows.eligible_for_future_split].copy()
    assert windows.same_partition.all() and not windows.embargo.any()
    model = json.loads((src/MODEL).read_text())
    h0, h1 = Gaussian(**model["h0"]), Gaussian(**model["h1_A"])
    series, diagnostics = diagnostic_rows(points, windows, model)
    focus = windows[windows.sensorid == 1004]
    cal = focus[focus.split.eq("calibration")]
    ev = disjoint(focus[focus.split.eq("evaluation")])
    train = disjoint(focus[focus.split.eq("training")])
    assert (cal.start.min()-train.end.max() >= pd.Timedelta(hours=4)
            and ev.start.min()-cal.end.max() >= pd.Timedelta(hours=4))
    saved = pd.read_csv(src/CUTS,float_precision="round_trip").query("n == @N").set_index("detector")
    cuts = [saved.loc["Concentration threshold","threshold"], saved.loc["Gaussian LRT","threshold"],
            -calibrate(-cal.variance)]
    scores = [cal["mean"],llr_features(cal["mean"],cal.variance,N,h0,h1),-cal.variance]
    signed_cuts = [cuts[0],cuts[1],-cuts[2]]
    np.testing.assert_allclose([calibrate(v) for v in scores],signed_cuts,rtol=1e-14)
    thresholds = pd.DataFrame([dict(detector=d,cut=cut,alarm_when=op,calibration_windows=len(cal),
            calibration_alarms=int((s>signed).sum())) for d,cut,op,s,signed in
            zip(RULES,cuts,("mean > cut","log LRT > cut","variance < cut"),scores,signed_cuts)])
    assert thresholds.calibration_alarms.iloc[:2].tolist() == saved.loc[
        ["Concentration threshold","Gaussian LRT"],"alarm_count"].tolist()
    sensor_points = points[points.sensorid == 1004]
    samples = sample_matrix(sensor_points,ev)
    rates, pairs, checks = compare(samples,ev.end,h0,h1,cuts)
    checks.update(input_sha256=source_hashes, calibration_windows=len(cal), window_n=N,
                  evaluation_first_start=str(ev.start.min()), evaluation_last_end=str(ev.end.max()),
                  training_windows_by_sensor={str(s):len(series[s,"Window mean"][0]) for s in (1004,1005,1020)},
                  field_score_matches_direct_log_likelihood=True,raw_samples_match_saved_window_statistics=True,
                  mean_threshold_decisions_invariant=True, chronological_partitions_disjoint=True)
    for table,name in [(diagnostics,"diagnostics"),(thresholds,"thresholds"),(rates,"controlled_rates"),(pairs,"paired_detector_differences")]:
        table.to_csv(out/(name+".csv"),index=False,float_format="%.12g")
    (out/"checks.json").write_text(json.dumps(checks,indent=2)+"\n")
    first = sample_matrix(sensor_points,train.iloc[:1])[0]
    make_figures(out,series,first,rates,train.iloc[0].start, LAMBDAS,RULES)
    print(thresholds.to_string(index=False))
    print(rates.to_string(index=False))
    print("Verified",len(samples),"non-overlapping windows on",checks["calendar_days"],"evaluation days")

if __name__ == "__main__":
    main()
