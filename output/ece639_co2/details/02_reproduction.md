# Stage 2 — воспроизводимость и независимые проверки

[Полный отчёт](../reports/stage02_report_ru.md) · [Математический вывод](02_gaussian_lrt_derivation.md).

## Протокол

Используются неизменённые входы Stage 1: `selected_points.parquet`, `selected_window_features.parquet`, исходные historical points/windows. Оконная фильтрация не переопределяется. `input_preservation_snapshot.json` хранит hashes входов и всех 92 прежних файлов; `models_and_config.json` — параметры, seed, n, alpha, rho, split. Параметры fit только на valid training observations. Thresholds на реальных данных используют исключительно calibration windows 1004; simulations имеют отдельные calibration/evaluation streams. Evaluation не используется для изменения параметров, порогов или seed.

`real_alarm_intervals.csv` группирует последовательные alarm-window end times, разрывая при non-alarm, смене segment или нетипичном шаге. Observation support записан отдельно. Соседние окна могут перекрываться внутри одной части; между training/calibration/evaluation пересечений нет.

## Аналитическая проверка iid model probabilities

Раскрывая квадраты, запишем $T_B=a\sum_i y_i^2+b\sum_i y_i+nc$, где

$$a=\frac1{2\sigma_0^2}-\frac1{2\sigma_1^2},\quad b=\frac{\mu_1}{\sigma_1^2}-\frac{\mu_0}{\sigma_0^2},\quad c=\log\frac{\sigma_0}{\sigma_1}+\frac{\mu_0^2}{2\sigma_0^2}-\frac{\mu_1^2}{2\sigma_1^2}.$$

При $a\ne0$ и $m=-b/(2a)$:

$$T_B=a\sum_i(y_i-m)^2+n(c-am^2).$$

Под iid generating model $\mathcal N(\mu_j,\sigma_j^2)$ величина $\sum_i(Y_i-m)^2/\sigma_j^2$ имеет noncentral chi-square distribution с n degrees of freedom и noncentrality $n(\mu_j-m)^2/\sigma_j^2$. При a<0 alarm corresponds to нижнему хвосту, при a>0 — верхнему. В коде учтён equal-variance линейный случай. Так проверены теоретические вероятности при конкретных эмпирических порогах, независимо от подсчёта Monte Carlo alarms. Это не отдельная новая модель и не новый covariance detector.

## Проверки

9 unit tests (`test_stage02.py`) проверяют формулы и метрики. Помимо этого, analysis сверяет каждое calibration/evaluation окно с исходными сохранёнными точками Stage 1, проверяет отсутствие shared timestamps, повторяет один 20 000-window поток побайтно и сравнивает direct LRT с feature LRT. Native observations с кодами ошибок не включены в fit или windows; высокие плато сохранены. Неперекрытие разделов не означает независимости соседних окон внутри раздела.

Wilson intervals относятся к Monte Carlo counts независимых тестовых окон, условно на model и threshold. Для перекрывающихся реальных окон независимые биномиальные интервалы намеренно не строятся. Calibration uncertainty и uncertainty real-data fit не включены в Monte Carlo intervals. После просмотра результатов никакой настройки под test не делалось.

## Воспроизведение без SensorDB

Из каталога `output/ece639_co2`:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 scripts/test_stage02.py
PYTHONDONTWRITEBYTECODE=1 python3 scripts/stage02_detector.py
MPLCONFIGDIR=/tmp/ece639-mpl PYTHONDONTWRITEBYTECODE=1 python3 scripts/stage02_figures.py
PYTHONDONTWRITEBYTECODE=1 python3 scripts/stage02_report.py
```

Эти команды обновляют производные результаты Stage 2. Для другого эксперимента сначала сделайте отдельную версию каталога; принятые Stage 1 файлы менять нельзя. Существующие scripts Stage 1 запускать не нужно. Portable ZIP содержит выбранные исходные точки и готовые оконные признаки. Полная проверка сохранности всех 92 прежних файлов и формирование отчёта с проверкой оригинальных документов предназначены для исходного рабочего каталога; автономный скрипт `stage02_portable_replay.py` проверяет переносимый комплект без полного архива CO2Flux и без полного Stage 1.

Python 3.14.4, NumPy 2.3.5, pandas 2.3.3, SciPy 1.16.3, PyArrow, Matplotlib, Pillow; ffmpeg для MP4; пакет markdown для HTML. Для статического MathML использован локальный KaTeX `/usr/share/javascript/katex/katex.js` через Node.js. Сам готовый HTML не требует Node, KaTeX или сети. Для просмотра результатов достаточно HTML, Markdown и рисунков из пакета.

Точные scores всех 20 000 evaluation windows каждой гипотезы/сценария/n/типа зависимости сохранены в `data/stage02_2026-10-30/simulation_evaluation_scores.parquet`; полные ROC cutoffs — в `tables/stage02_2026-10-30/simulation_roc.parquet`. Для проверки нет необходимости повторно генерировать все выборки. Пакет не содержит паролей, исходного полного SensorDB архива или оригинального Proposal, только его контрольную сумму и путь.
