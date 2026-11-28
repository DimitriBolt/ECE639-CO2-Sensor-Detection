# ECE 639 — Stage 2: Gaussian LRT

**Завершён; ожидает проверки.** Stage 1 сохранён, окончательная статья и презентация не начаты.

$$\log\Lambda=n\log\frac{\sigma_0}{\sigma_1}+\frac n2\left[\frac{s^2+(\bar y-\mu_0)^2}{\sigma_0^2}-\frac{s^2+(\bar y-\mu_1)^2}{\sigma_1^2}\right].$$

Scenario A: оба метода имеют observed P_D=1; Scenario B: LRT=1, upper mean threshold=0. Target α=0,05; AR(1) dependence нарушает iid calibration. На реальных данных решения методов совпали; это exploratory alarm analysis без независимых физических состояний.

1. [Результаты и основные рисунки](02_gaussian_lrt.ipynb).
2. [Полный отчёт — HTML](reports/stage02_report_ru.html) · [Markdown](reports/stage02_report_ru.md).
3. [Математический вывод](details/02_gaussian_lrt_derivation.md) · [Воспроизводимость](details/02_reproduction.md).
4. [Анимация реального перехода](animations/stage02/moving_window_lrt_1006.mp4).
5. [ZIP для проверки](ECE639_CO2_Stage2_review.zip).
