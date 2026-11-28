# Статистическое обнаружение подозрительных измерений CO₂ в Biosphere 2

ECE 639 · Аризонский университет · Dimitri Bolt · осень 2026. [English](README.md)

Можно ли по четырём часам измерений заметить необычный уровень CO₂ или потерю изменчивости? Пилот использует измерения западного склона LEO, среднее и дисперсию окна и гауссовское отношение правдоподобия. Тревога выделяет интервал для проверки. Установить причину можно при наличии независимых сведений о работе датчика.

| Материал | Файлы |
|---|---|
| Proposal | [PDF](output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.pdf) · [LaTeX](output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.tex) |
| Progress Report | [Русский](progress/ECE639_CO2_Progress_Report_RU.pdf) · [English](progress/ECE639_CO2_Progress_Report_EN.pdf) |
| Этап 1. Подготовка и описание данных | [Результаты](output/ece639_co2/01_data_preparation.ipynb) · [Отчёт](output/ece639_co2/reports/stage01_report_ru.md) |
| Этап 2. Гауссовский детектор | [Результаты](output/ece639_co2/02_gaussian_lrt.ipynb) · [Отчёт](output/ece639_co2/reports/stage02_report_ru.md) · [Математический вывод](output/ece639_co2/details/02_gaussian_lrt_derivation.md) |

[Источник данных и воспроизведение](DATA_ACCESS.md) · [Реестр файлов и контрольные суммы](provenance/original_files.json) · [План исследования](ROADMAP.md)
