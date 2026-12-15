# Stage 4 verification record

**15 December 2026 · Baseline review edition**

The numerical and PDF checks below refer to baseline `71712ebd7aa7711b5aad8fff40567c80db97db37`. Subsequent source-only edits implement the author's agreed R1–R5: clarify the two flagged sensors, explicitly identify the artificial contraction, motivate screening at monitoring scale, distinguish per-window targets from episode-level review, and qualify archive coverage. No analysis input, table, figure, formula or result was changed. The author confirmed AI use is permitted for the project and requested removal of the draft footer and manuscript tool sentence. A fresh build and visual verification of both PDFs remain necessary; this record does not claim that they passed.
[Read the paper](ECE639_Final_Paper_EN.pdf) · [Учебная версия](ECE639_Final_Paper_RU.pdf) · [Evidence by page](CLAIMS.md) · [Rebuild](README.md)

## Scope and course material

- The original ECE_639_syllabus.pdf, page 4, assigns 30% of the course grade to the research paper and specifies approximately 8–12 pages plus references and appendices. The audience knows probability and may be unfamiliar with LEO. Pages 1–2 introduce the application, pages 3–4 develop the rules, and pages 5–10 use the results to test the predictions and interpret their limits.
- Pages 6–7 cover the project schedule, individual contribution, student writing and responsibility for the work. The student confirmed permission to use AI for research. The manuscript discloses assistance with coding, verification, drafting and typesetting. Its footer indicates that author approval is pending. The course manuscript credits Prof. Gabitov's audit and supervision. A future joint article would require its own authorship decision.
- [Proposal source](../output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.tex) and [PDF](../output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.pdf) matched the course copies byte for byte. The scope is three of the proposed three to five sensors on one slope. The work covers window screening, false-alarm control under a model, ROC analysis, window length, temporal dependence and checks on measured data. Diurnal spectral power was optional and remains outside the paper.
- Both original four-page progress reports matched the local course copies. [English](../progress/ECE639_CO2_Progress_Report_EN.pdf) · [Russian](../progress/ECE639_CO2_Progress_Report_RU.pdf). The [presentation](../presentation/ECE639_CO2_Detection.pdf), [English script](../presentation/SPEAKER_EN.md), [Russian notes](../presentation/NOTES_RU.md) and [Stage 3 report](../stage03/REPORT_EN.md) supplied the interpretation and future research plan.
- The original lecture PDFs for weeks 2, 3, 4 and 6 matched the [accepted digest registry](../output/ece639_co2/data/stage02_2026-10-30/source_document_checksums.json). Theorem 3.1 in Week 3 supports the simple-hypothesis optimality claim. Example 3.4 in Week 4 supports the Gaussian sufficient-statistic argument.
- The [research archive](../DATA_ACCESS.md) identifies the original extract and internal audit. No new data acquisition, relabeling, new simulation design, multi-profile analysis or change to accepted stage files was needed.

## Analytic and numerical review

| Check | Outcome |
|---|---|
| Gaussian likelihood | Joint normalization uses the positive standard deviation. Subtracting the null log density gives a positive null quadratic term. The profile derivative changes sign at the residual sum of squares divided by N. |
| Sufficiency and model dependence | Centering cancels the cross term. The factorization result applies to the i.i.d. Gaussian family at fixed n. Appendix A gives a Laplace counterexample and the completed square for A. |
| Degrees of freedom | The known population center in B gives n squares. Estimating the window mean removes one degree of freedom in the diagnostic distribution for variance. |
| Calibration | Higher empirical quantile and strict exceedance. The low-variance cutoff uses the negative of the variance. Its inequality reverses when expressed as positive variance. |
| Simulation | Recounted 480,000 saved score rows, including shared null values across scenarios. All 36 operating points and AUCs, 72 Wilson intervals and 24 i.i.d. model probabilities matched. A rank calculation and the stored ROC coordinates agreed on all 12 curves. |
| Measured data | Verified four [original input hashes](../stage03/checks.json), three training fits, nine diagnostic rows, lag-one correlation, six Stage 2 cutoffs and the Stage 3 lower variance cutoff. Rechecked agreement on 19,476 rolling decisions. |
| Paired experiment | Reconstructed 136 disjoint 16-reading windows from the original measurements. Checked both direct log densities against the moment expressions, the completed squares, mean preservation, variance scaling and Eq. (12) across 544 window/scale pairs. Reproduced 12 rows and their paired intervals by resampling local end dates with the saved seed. |
| Printed numbers | The [offline verifier](verify.py) compares all seven shared LaTeX tables, 29 rows, to archived results at the displayed precision. The [claim map](CLAIMS.md) identifies the filters for the numbers in the prose. |
| Source references | Eleven bibliography entries are cited. The three journal DOIs, Stanford report, official LEO description and project archive have clickable links. The proposal, progress reports, course notes, personal feedback and internal audit are identified separately. |

The numerical checks read frozen records and existing scores. The optional measured-data check needs the original local extract. The repository-only check runs without those row-level files. Example environment used for verification was Python 3.14 with NumPy 2.3.5, pandas 2.3.3, SciPy 1.16.3 and PyArrow 24.0.0.

## Typesetting and visual inspection

- Both PDFs compiled with XeLaTeX from TeX Live 2025 and latexmk 4.87. Each has 15 US Letter pages. References occupy p. 11. Appendices A–D start on pp. 12–15 respectively.
- The [PDF check](check_pdf.py) found matching placement of figures, tables and numbered equations, resolved citations and cross-references, embedded fonts, and clean final logs. Each edition contains ten raster illustrations at 300 ppi or higher and one vector sensor profile. Both use the same English graphics and captions.
- All 30 pages were rendered and inspected, including axes, legends, page breaks and the mathematical appendices. Full-size originals for the denser multipanel figures are linked in the [figure inventory](CLAIMS.md#figure-inventory).
- The verified build uses the system XeLaTeX toolchain. A separate editor preview attempted pdfLaTeX and lacked its format file. Opening the compiled PDFs or running the documented Make targets avoids that preview dependency.

## Pending review

1. Independent scientific review: accepted with minor revisions; source edits agreed by the author.
2. Rebuild both PDFs and rerun the numerical and layout checks; the student remains responsible for the final wording, correctness and any required acknowledgment before submission.
3. Independent physical failure labels remain unavailable. The current results support interval review. They do not estimate a physical failure rate.
