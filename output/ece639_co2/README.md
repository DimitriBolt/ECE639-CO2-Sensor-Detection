# ECE 639 — CO₂ sensor records

**Stage 1 завершён:** данные, предварительные статистики и иллюстрации. **Stage 2 ожидает проверки результатов.**

Вопрос: можно ли отличить ordinary regime от plateau-type anomaly, контролируя P_FA?

$$\bar C=\frac1n\sum C_i,\qquad s^2=\frac1n\sum(C_i-\bar C)^2.$$

90 календарных дат: 1 августа–29 октября 2026, America/Phoenix. Три выбранных датчика: 1004, 1005, 1020. Важный результат: уровни хорошо разделены уже по mean, а высокий ряд с выбросами не обязательно имеет малую variance. Независимой разметки физических отказов нет.

1. [Краткая глава с результатами](01_data_preparation.ipynb).
2. [Полный отчёт для web-чата — HTML с встроенными рисунками](reports/stage01_report_ru.html) · [Markdown](reports/stage01_report_ru.md).
3. [Методы и происхождение данных](details/01_methods_and_provenance.md).
4. [Инвентаризация всех 80 каналов](reports/sensor_inventory.html) · [CSV](tables/stage01_2026-10-29/sensor_inventory.csv).
5. [Рисунки](figures/) · [Анимация](animations/moving_window_1006.mp4) · [Переносимый пакет](ECE639_CO2_Stage1_review.zip).

Окончательный LRT, ROC, статья и презентация ещё не созданы. На следующем этапе предстоит модельное сравнение с concentration threshold; независимую оценку физических отказов эти данные не обеспечивают.
