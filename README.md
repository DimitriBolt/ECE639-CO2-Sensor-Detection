# Statistical Detection of Unreliable CO₂ Sensor Records at Biosphere 2

ECE 639 · University of Arizona · Dimitri Bolt · Fall 2026. [По-русски](README_RU.md)

Can a four-hour window of CO₂ readings flag an unusual level or a loss of variability? The pilot uses LEO West observations, window means and variances, and Gaussian likelihood ratios. An alarm sends an interval for review. Its physical cause requires independent evidence.

| Material | Open |
|---|---|
| **Final paper** | [English PDF](final_paper/ECE639_Final_Paper_EN.pdf) · [Русский PDF](final_paper/ECE639_Final_Paper_RU.pdf) · [LaTeX and build instructions](final_paper/README.md) · [Checks](final_paper/CHECKS.md) |
| Project proposal | [PDF](output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.pdf) · [LaTeX](output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.tex) |
| Progress report | [English](progress/ECE639_CO2_Progress_Report_EN.pdf) · [Русский](progress/ECE639_CO2_Progress_Report_RU.pdf) |
| Stage 1 · preparation, availability and time series | [Results notebook](output/ece639_co2/01_data_preparation.ipynb) · [Report](output/ece639_co2/reports/stage01_report_ru.md) |
| Stage 2 · Gaussian detection | [Results notebook](output/ece639_co2/02_gaussian_lrt.ipynb) · [Report](output/ece639_co2/reports/stage02_report_ru.md) · [Derivation](output/ece639_co2/details/02_gaussian_lrt_derivation.md) |
| Stage 3 · robustness on real windows | [English](stage03/REPORT_EN.md) · [Русский](stage03/REPORT_RU.md) · [Results notebook](stage03/03_robustness.ipynb) |
| Presentation | [PDF](presentation/ECE639_CO2_Detection.pdf) · [LaTeX](presentation/main.tex) · [Offline player](presentation/play.html) · [Script, notes and animations](presentation/README.md) |

[Review package and checks](REVIEW.md) · [Data access and reproduction](DATA_ACCESS.md) · [Original file inventory and hashes](provenance/original_files.json) · [Research plan](ROADMAP.md)

Data for this study were provided by the Landscape Evolution Observatory Project, Biosphere 2, University of Arizona.
