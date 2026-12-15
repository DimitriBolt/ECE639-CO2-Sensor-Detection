# Statistical Detection of Unreliable CO₂ Sensor Records at Biosphere 2

**ECE 639 · Fall 2026 · Dimitri Bolt · University of Arizona**

[English manuscript](ECE639_Final_Paper_EN.pdf) · [Русский учебный текст](ECE639_Final_Paper_RU.pdf) · [Claim and figure map](CLAIMS.md) · [Verification record](CHECKS.md)

A high reading and a loss of variation call for different checks. When the standard deviation in 136 measured windows was halved at fixed means, low-variance alarms rose from 6 to 122. The concentration rule and the fixed high-plateau likelihood ratio each kept the same three alarms. No independent failure labels were available.

Both editions have 10 main pages, one page of references and four appendices. The English manuscript is a **review draft**. Independent review and the student's own writing, verification and approval are pending. Nothing in this directory records a course submission.

## Reading guide

| Pages | Content |
|---|---|
| 1–2 | Question, measured traces, sensor geometry, data quality and time splits |
| 3–4 | Neyman–Pearson design, Gaussian estimation, sufficiency, two alternatives and the field thresholds |
| 5–6 | ROC curves, error probabilities, window length and temporal dependence |
| 7–8 | Prof. Wu's question, distribution diagnostics and controlled contractions of measured windows |
| 9–10 | Alarms in unmodified records, interpretation, contribution and the broader Gabitov study |
| 11–15 | References, proofs, operating points, Q–Q plots and paired uncertainty |

The [accepted baseline](https://github.com/DimitriBolt/ECE639-CO2-Sensor-Detection/tree/44fdbcbea2e23041baed8a9e49bcde6931a8bbe8) supplies the analysis. The paper uses the three selected West records from August–October 2026. Fourteen three-depth profiles and the longer observatory record appear only as future work.

## Build the PDFs

Use a complete checkout at the paper revision. The sources read archived illustrations from `../presentation/assets`, `../output/ece639_co2/figures/stage02` and `../stage03/figures`. Building requires no SensorDB connection, local measurement files or Python.

Install XeLaTeX, latexmk, Make, English and Russian Babel support, STIX Two Text, STIX Two Math and Lato. The preamble lists the TeX packages in [layout.tex](layout.tex). XeLaTeX handles the Cyrillic text and Unicode mathematics. From the repository root run

```sh
make -C final_paper
```

Use `make -C final_paper en` or `make -C final_paper ru` for one language. Each target copies its PDF into `final_paper/` and keeps intermediate files in `.build/en` or `.build/ru`. Use a fresh build directory for a clean run, for example `make -C final_paper BUILD=.build/fresh`. The bibliography is part of the LaTeX source.

| Purpose | Source |
|---|---|
| English entry point | [main.tex](main.tex) · [body](paper_en.tex) · [appendices](appendix_en.tex) |
| Русский текст | [ru.tex](ru.tex) · [основная часть](paper_ru.tex) · [приложения](appendix_ru.tex) |
| Common material | [Layout](layout.tex) · [equations, tables and profile](shared.tex) · [graphics and English captions](figures.tex) · [bibliography](references.tex) |

## Recheck the evidence

Use Python 3.11 or newer with NumPy 2, pandas, SciPy and PyArrow. The PDF check also uses Poppler utilities. These commands run offline.

```sh
make -C final_paper verify
make -C final_paper check
```

The first command checks the saved simulation scores, the archived summaries and the numerical entries of all seven LaTeX tables. The second also builds both PDFs and checks the final logs, page layout, embedded fonts, labels and references. The page checks encode this review edition's layout.

For a point-by-point check against the existing frozen course extract, supply the directory containing `data/` and `tables/` as described in [Data access](../DATA_ACCESS.md).

```sh
python3 final_paper/verify.py --source "/path/to/course/output/ece639_co2"
```

This option verifies the four input digests, rechecks training statistics, recalculates decisions on existing windows and reproduces the saved paired intervals. It reads the original files without changing them. No new observations or Monte Carlo draws are needed. The three-day bootstrap uses the original seed.

## Авторская версия

Обе версии используют одни и те же рисунки с английскими подписями. В таблицах десятичная точка сохранена для прямого сопоставления чисел. Русский текст поясняет вывод формул и интерпретацию результатов. Ссылки на исходные расчёты собраны в [карте соответствия](CLAIMS.md).

По syllabus, стр. 7, за текст и корректность отвечает студент. Для сдачи автору предстоит изложить материал в собственной редакции, проверить вклад и описание применения AI на стр. 10, учесть независимую рецензию и утвердить итоговый текст. Только после этого в [main.tex](main.tex) перед `\input{layout}` можно добавить `\def\AuthorEdition{1}` и повторить `make -C final_paper en`. Эта строка меняет колонтитул английской версии. Она сама по себе не подтверждает авторство. Русская версия остаётся учебной.
