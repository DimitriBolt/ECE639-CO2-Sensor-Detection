# Stage 3 · Model robustness

A 50% reduction in within-window SD raised the lower-variance rule's alarm count from 6 to 122 in 136 paired windows. Both frozen field rules flagged three windows throughout. Labels for real faults are unavailable.

[Results notebook](03_robustness.ipynb) · [English report](REPORT_EN.md) · [Русский отчёт](REPORT_RU.md) · [Figures](figures) · [Animation in MP4](animations/variability_reduction.mp4) · [GIF](animations/variability_reduction.gif)

## Reproduce from the frozen local data

Use Python 3 with NumPy, pandas, SciPy, PyArrow, Matplotlib, Pillow and FFmpeg. The checked environment used NumPy 2.3.5, pandas 2.3.3, SciPy 1.16.3, PyArrow 24.0.0 and Matplotlib 3.10.7. From the repository root, run the following with the path to the authorized course extract. A separate output directory allows side-by-side comparison.

```sh
python3 stage03/robustness.py --source "/path/to/course/output/ece639_co2" --out "/tmp/ece639-stage3-replay"
```

The script verifies the frozen input hashes, split boundaries and lack of shared evaluation samples. It reconstructs the 16 observations within each selected window, verifies the two moment identities and compares direct and feature-based likelihoods. All comparisons use the same transformed source windows and the same bootstrap draws. [Checks](checks.json) · [Thresholds](thresholds.csv) · [Data access](../DATA_ACCESS.md)
