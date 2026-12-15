"""Check the paper against the frozen Stage 1–3 outputs. Read-only and offline."""
import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "output/ece639_co2"
S1, S2 = "stage01_2026-10-29", "stage02_2026-10-30"
T1, T2 = [ARCHIVE / "tables" / s for s in (S1, S2)]
D2 = ARCHIVE / "data" / S2
S3 = ROOT / "stage03"
MODELS = json.loads((D2 / "models_and_config.json").read_text())
H0, HA, HB = [MODELS[key] for key in ("h0", "h1_A", "h1_B")]
MEAN, LRT = "Concentration threshold", "Gaussian LRT"
SENSORS = (1004, 1005, 1020)


def read(directory, name):
    return pd.read_csv(directory / (name + ".csv"), float_precision="round_trip")


def close(a, b, atol=2e-11, rtol=2e-11):
    np.testing.assert_allclose(a, b, atol=atol, rtol=rtol)


def model_alarm(rule, cut, n, alt, law):
    """Appendices A and B, with parameters conditional on the saved fit."""
    mu, q = law["mu"], law["variance"]
    if rule == MEAN:
        return stats.norm.sf((cut - mu) * np.sqrt(n / q))
    q0, q1 = H0["variance"], alt["variance"]
    d = 1 / q1 - 1 / q0
    a = (alt["mu"] / q1 - H0["mu"] / q0) / d
    c = 0.5 * (np.log(q0 / q1) + (alt["mu"] - H0["mu"])**2 / (q0 - q1))
    radius2 = 2 * (n * c - cut) / d
    return stats.ncx2.cdf(radius2 / q, n, n * (mu - a)**2 / q) if radius2 > 0 else 0.


def simulation():
    """Recount saved scores, use rank AUC, check all ROC points and Wilson limits."""
    scores = pd.read_parquet(D2 / "simulation_evaluation_scores.parquet")
    rocs = pd.read_parquet(T2 / "simulation_roc.parquet")
    results = read(T2, "simulation_results")
    cuts = read(T2, "simulation_thresholds").set_index(["scenario", "n", "rho", "detector"])
    assert len(scores) == 480000 and len(results) == 36 and len(cuts) == 24
    assert len(rocs) == 480012 and (cuts.calibration_windows == 20000).all()
    assert (cuts.calibration_alarm_count == 999).all()
    cfg = MODELS["config"]
    assert cfg["alpha"] == .05 and cfg["seed"] == 20261030 and cfg["rho"] == .61
    assert HB == dict(mu=H0["mu"], variance=HA["variance"])
    samples = scores.groupby(["scenario", "n", "rho"])
    curves = rocs.groupby(["scenario", "n", "detector"])
    assert len(curves) == 12
    for row in results.itertuples():
        case, n, rule = row.scenario, row.n, row.detector
        group = samples.get_group((case, n, row.rho))
        key = "mean_score" if rule == MEAN else "llr_score"
        s0, s1 = [np.sort(group.loc[group.state == j, key]) for j in (0, 1)]
        cal_rho = row.rho if row.calibration == "AR1 recalibration" else 0.
        cut = cuts.loc[(case, n, cal_rho, rule), "threshold"]
        assert row.threshold == cut and row.h0_windows == row.h1_windows == 20000
        assert len(s0) == len(s1) == 20000
        for values, k, rate, lo, hi in (
            (s0, row.false_alarms, row.p_fa, row.p_fa_low, row.p_fa_high),
            (s1, row.detections, row.p_d, row.p_d_low, row.p_d_high)
        ):
            assert np.count_nonzero(values > cut) == k and k / len(values) == rate
            close(stats.binomtest(k, len(values)).proportion_ci(method="wilson"), [lo, hi])
        ranks = [np.searchsorted(s0, s1, side=side) for side in ("left", "right")]
        close(np.mean(ranks) / len(s0), row.auc)
        if row.rho == 0:
            curve = curves.get_group((case, n, rule))
            for sample, rates in [(s0, curve.p_fa), (s1, curve.p_d)]:
                close(1 - np.searchsorted(sample, curve.threshold, side="right") / len(sample), rates)
            close(np.trapezoid(curve.p_d, curve.p_fa), row.auc)
            alt = HA if case == "A" else HB
            estimates = [model_alarm(rule, cut, n, alt, h) for h in (H0, alt)]
            close(estimates, [row.model_p_fa_at_empirical_threshold,
                              row.model_p_d_at_empirical_threshold], atol=1e-90, rtol=2e-8)
    print("PASS  480,000 saved score rows, 36 operating points and AUCs, 12 ROC curves,")
    print("      72 Wilson intervals, 24 model probabilities at i.i.d. cutoffs")


def summaries():
    inv = read(T1, "sensor_inventory")
    assert len(inv) == 80 and inv.raw_records.sum() == 442905
    assert (inv.raw_records > 0).sum() == 76
    selected = read(T1, "selected_sensors").set_index("sensorid").loc[list(SENSORS)]
    close(selected[["x", "y", "z"]], [[1, 18, .05], [4, 18, .05], [1, 18, .20]])
    for col, target in [("usable_records", 8632), ("expected_records_est", 8639),
                        ("raw_records", 8638), ("typical_interval_minutes", 15)]:
        assert (selected[col] == target).all()
    close(selected.usable_coverage, 8632 / 8639)
    lag = read(T1, "lag1_summary").set_index("sensorid").loc[1004]
    assert lag.blocks == 91 and round(lag["median"], 3) == .608
    assert read(T2, "partition_overlap_checks").shared_timestamps.sum() == 0
    field = read(T2, "real_evaluation_summary").sort_values(["sensorid", "n"])
    assert field.windows.sum() == 19476 and field.discordant_windows.sum() == 0
    assert field.windows.tolist() == [2180, 2168, 2144] * 3
    assert field.lrt_alarms.tolist() == [93, 74, 61] + [2180, 2168, 2144] * 2
    assert (field.lrt_alarms == field.concentration_alarms).all()
    cut = read(S3, "thresholds")
    assert (cut.calibration_windows == 2049).all() and (cut.calibration_alarms == 102).all()
    close(cut.cut, [624.6666, -10433218.0801, 106.2188], atol=5e-5, rtol=0)
    for fit in MODELS["sensor_estimates"]:
        assert fit["observations"] == 4317
        close(fit["sigma"]**2, fit["variance"])
    paired = read(S3, "controlled_rates")
    assert paired.alarms.tolist() == [3, 3, 6, 3, 3, 122, 3, 3, 135, 3, 3, 136]
    close(paired.fraction, paired.alarms / 136)
    close(paired.paired_change, (paired.newly_flagged - paired.cleared) / 136)
    print("PASS  Inventory, geometry, completeness, lag, splits, section 6 counts and paired summaries")


def printed_tables():
    """Read numeric cells from both editions' common TeX source, at print precision."""
    tex = Path(__file__).with_name("shared.tex").read_text()
    tex = tex.replace(r"\,", "").replace("ppm$^2$", "").replace("AR(1)", "AR")
    tables = []
    for body in re.findall(r"\\midrule(.*?)\\bottomrule", tex, re.S):
        tables.append([[float(v) for v in re.findall(r"[-+]?\d+(?:\.\d+)?", row)]
                       for row in body.strip().splitlines()])
    assert list(map(len, tables)) == [3, 3, 4, 4, 3, 9, 3]
    diag = read(S3, "diagnostics").set_index(["sensor", "statistic"])
    field = read(T2, "real_evaluation_summary").set_index(["sensorid", "n"])
    for index, sid in enumerate(SENSORS):
        fit = MODELS["sensor_estimates"][index]
        close(tables[0][index][:3], [sid, round(fit["mu"], 2), round(fit["sigma"], 2)])
        counts = [sid]
        for n in (4, 8, 16):
            row = field.loc[(sid, n)]
            counts.extend([row.concentration_alarms, row.windows])
        close(tables[4][index], counts)
        m, v = [diag.loc[(sid, k)] for k in ("Window mean", "Window variance")]
        close(tables[6][index], [sid, round(diag.loc[(sid, "Reading"), "skew"], 2),
              round(m.sd, 2), round(fit["sigma"] / 4, 2),
              round(100 * m.fraction_inside_model_95, 1),
              round(100 * v.fraction_inside_model_95, 1)])
    for i, r in enumerate(read(S3, "thresholds").itertuples()):
        close(tables[1][i], [round(r.cut, 4), r.calibration_alarms, r.calibration_windows])
    sim = read(T2, "simulation_results")
    for i, r in enumerate(sim[(sim.n == 16) & (sim.rho == 0)].itertuples()):
        close(tables[2][i], [r.p_fa, r.detections, r.h1_windows, round(r.auc, 4)])
    rates = read(S3, "controlled_rates")
    for i, denom in enumerate([1, 2, 4, 10]):
        group = rates[rates.lambda_value == 1 / denom]
        printed = ([1, denom] if i else [1]) + group.alarms.tolist()
        if i:
            low = group[group.detector == "Low variance"].iloc[0]
            printed.extend(round(100 * x, 1) for x in
                           [low.paired_change, low.change_ci_low, low.change_ci_high])
        close(tables[3][i], printed)
    for i, name in enumerate(["iid calibration", "iid threshold unchanged", "AR1 recalibration"]):
        for j, n in enumerate((4, 8, 16)):
            row = sim[(sim.calibration == name) & (sim.n == n)]
            rates = row.set_index(["scenario", "detector"]).p_fa
            close(tables[5][i * 3 + j], [n, rates["A", MEAN], rates["A", LRT], rates["B", LRT]])
    print("PASS  Numeric entries in all seven shared TeX tables (29 rows)")


def disjoint(windows):
    ordered = windows.sort_values("start").reset_index(drop=True)
    start = ordered.start.values
    keep, i = [], 0
    while i < len(start):
        keep.append(i)
        i = int(start.searchsorted(ordered.end.values[i], side="right"))
    return ordered.iloc[keep]


def compact(m, v, n, alt=HA):
    def penalty(h):
        return (v + (m - h["mu"])**2) / h["variance"]
    return n / 2 * (np.log(H0["variance"] / alt["variance"]) + penalty(H0) - penalty(alt))


def measured(source):
    """Optional checks against the existing authorized, frozen point and window files."""
    checks = json.loads((S3 / "checks.json").read_text())
    for path, expected in checks["input_sha256"].items():
        with (source / path).open("rb") as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == expected, path
    points = pd.read_parquet(source / "data" / S1 / "selected_points.parquet")
    points = points[points.valid].sort_values("timestamp")
    windows = pd.read_parquet(source / "tables" / S1 / "selected_window_features.parquet")
    windows = windows[windows.eligible_for_future_split]
    assert windows.same_partition.all() and not windows.embargo.any()
    for phase, date in (("calibration", "2026-09-15"), ("evaluation", "2026-10-07")):
        assert windows.loc[windows.split == phase, "start"].min() == pd.Timestamp(date + " 04:00")
    train = windows[(windows.split == "training") & (windows.n == 16)]
    diagnostic = read(S3, "diagnostics").set_index(["sensor", "statistic"])
    for fit in MODELS["sensor_estimates"]:
        sid = fit["sensorid"]
        values = points.loc[(points.sensorid == sid) & (points.split == "training"),
                            "concentration"].to_numpy()
        w = disjoint(train[train.sensorid == sid])
        mu, sd = values.mean(), values.std()
        assert len(values) == 4317 and len(w) == 267 and (points.sensorid == sid).sum() == 8632
        close([mu, sd], [fit["mu"], fit["sigma"]])
        for kind, x, dist in [("Reading", values, stats.norm(mu, sd)),
                              ("Window mean", w["mean"].values, stats.norm(mu, sd / 4)),
                              ("Window variance", w.variance.values, stats.chi2(15, scale=sd**2 / 16))]:
            ref = diagnostic.loc[(sid, kind)]
            low, high = dist.interval(.95)
            close([len(x), x.mean(), x.std(), stats.skew(x), low, high,
                   ((x >= low) & (x <= high)).mean()],
                  [ref["count"], ref["mean"], ref.sd, ref["skew"], ref.model_q025,
                   ref.model_q975, ref.fraction_inside_model_95])
    lags = []
    for _, block in points[points.sensorid == 1004].groupby("segment"):
        x = block.concentration.values
        for i in range(0, len(x), 96):
            part = x[i:i + 96]
            if len(part) >= 32:
                lags.append(np.corrcoef(part[:-1], part[1:])[0, 1])
    assert len(lags) == 91
    close(np.median(lags), .6076278112028507)
    print("PASS  Four input hashes, three training fits, lag correlation, nine diagnostic rows")

    cal = windows[(windows.split == "calibration") & (windows.sensorid == 1004)]
    test = windows[windows.split == "evaluation"]
    totals = read(T2, "real_evaluation_summary").set_index(["sensorid", "n"])
    limits = read(T2, "real_calibration_thresholds").set_index(["n", "detector"])
    assert len(test) == 19476
    for n in (4, 8, 16):
        g = cal[cal.n == n]
        scores = [g["mean"], compact(g["mean"], g.variance, n), -g.variance]
        cuts = [np.sort(s)[int(np.ceil((len(s) - 1) * .95))] for s in scores]
        for j, rule in enumerate([MEAN, LRT]):
            a = limits.loc[(n, rule)]
            close(cuts[j], a.threshold)
            assert len(g) == a.calibration_windows and (scores[j] > cuts[j]).sum() == a.alarm_count
        for sid in SENSORS:
            t = test[(test.n == n) & (test.sensorid == sid)]
            above = t["mean"] > cuts[0]
            ratio = compact(t["mean"], t.variance, n) > cuts[1]
            expected = totals.loc[(sid, n)]
            assert (above == ratio).all()
            assert len(t) == expected.windows and above.sum() == expected.lrt_alarms
    assert n == 16 and len(g) == 2049 and (scores[2] > cuts[2]).sum() == 102
    close([cuts[0], cuts[1], -cuts[2]], read(S3, "thresholds").cut)
    x = points.loc[points.sensorid == 1004].set_index("timestamp").concentration
    w = disjoint(test[(test.sensorid == 1004) & (test.n == 16)])
    raw = np.vstack([x.loc[r.start:r.end].values for r in w.itertuples()])
    assert raw.shape == (136, 16)
    close(raw.mean(1), w["mean"])
    close(raw.var(1), w.variance)
    print("PASS  Six Stage 2 cutoffs, low-variance cutoff, 19,476 paired field decisions")
    paired(raw, w.end, cuts)


def paired(raw, ends, cuts):
    by_date = (ends.dt.normalize() - pd.Timestamp("2026-10-07")).dt.days.to_numpy()
    assert by_date.min() == 0 and by_date.max() == 22
    starts = np.random.default_rng(63903).integers(23, size=(6000, 8))
    days = ((starts[:, :, None] + np.arange(3)) % 23).reshape(6000, 24)[:, :23]
    counts = np.bincount(by_date)[days].sum(1)
    expected = read(S3, "controlled_rates").set_index(["lambda_value", "detector"])
    m, v = raw.mean(1), raw.var(1)
    base = compact(m, v, 16)
    for scale in (1., .5, .25, .1):
        scaled = m[:, None] + scale * (raw - m[:, None])
        means, variances = scaled.mean(1), scaled.var(1)
        close(means, m, atol=2e-12, rtol=0)
        close(variances, scale**2 * v, atol=2e-11, rtol=0)
        def logpdf(h):
            return stats.norm.logpdf(scaled, h["mu"], np.sqrt(h["variance"])).sum(1)
        for alt in (HA, HB):
            ratio = compact(means, variances, 16, alt)
            close(logpdf(alt) - logpdf(H0), ratio, atol=2e-10, rtol=5e-14)
            d = 1 / alt["variance"] - 1 / H0["variance"]
            a = (alt["mu"] / alt["variance"] - H0["mu"] / H0["variance"]) / d
            twice_c = (np.log(H0["variance"] / alt["variance"]) +
                       (alt["mu"] - H0["mu"])**2 / (H0["variance"] - alt["variance"]))
            close(8 * (twice_c - d * (variances + (means - a)**2)), ratio, atol=1e-10)
        field = compact(means, variances, 16)
        close(field - base, 8 * (1 - scale**2) * v * (1 / HA["variance"] - 1 / H0["variance"]),
              atol=1e-8)
        flags = (np.column_stack([means, field, -variances]) > cuts).astype(int)
        if scale == 1.:
            original = flags
        assert (flags[:, :2] == original[:, :2]).all()
        for j, rule in enumerate(["Concentration", LRT, "Low variance"]):
            ref = expected.loc[(scale, rule)]
            delta = flags[:, j] - original[:, j]
            totals = np.bincount(by_date, weights=delta)
            ci = np.quantile(totals[days].sum(1) / counts, [.025, .975])
            close([len(raw), flags[:, j].sum(), (delta == 1).sum(), (delta == -1).sum(),
                   delta.mean(), *ci], [ref.windows, ref.alarms, ref.newly_flagged, ref.cleared,
                   ref.paired_change, ref.change_ci_low, ref.change_ci_high])
    print("PASS  544 window/scale pairs, both log ratios, score shift, 12 rows and paired intervals")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O so that checks remain active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Existing course output/ece639_co2 directory")
    args = parser.parse_args()
    summaries()
    printed_tables()
    simulation()
    if args.source:
        measured(args.source)
    else:
        print("Local point/window checks skipped. Supply --source for the full check.")
