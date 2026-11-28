"""Russian Stage 2 report, offline math/figure HTML, notebook and review ZIP."""
from pathlib import Path
import json
import re
import base64
import subprocess
import zipfile
import numpy as np
import pandas as pd
import markdown
from stage02_detector import ROOT,DATA,TABLES,digest,dump

REPORTS=ROOT/'reports';DETAILS=ROOT/'details'


def table(frame,precision=5):
    def cell(v):
        if pd.isna(v):return '—'
        if isinstance(v,(float,np.floating)):return f'{v:.{precision}f}'
        return str(v).replace('|',' / ')
    return '| '+' | '.join(map(str,frame.columns))+' |\n| '+' | '.join(['---']*len(frame.columns))+' |\n'+'\n'.join('| '+' | '.join(cell(x) for x in row)+' |' for row in frame.itertuples(index=False,name=None))


def render_math_html(source):
    expressions=[]
    def token(m):
        display=m.group(1) is not None;tex=m.group(1) if display else m.group(2)
        i=len(expressions);expressions.append({'tex':tex.strip(),'display':display})
        return f'MATHPLACEHOLDER{i:04d}'
    plain=re.sub(r'\$\$(.*?)\$\$|\$([^\n$]+)\$',token,source,flags=re.S)
    js="""const fs=require('fs');const k=require('/usr/share/javascript/katex/katex.js');
const xs=JSON.parse(fs.readFileSync(0,'utf8'));
process.stdout.write(JSON.stringify(xs.map(x=>k.renderToString(x.tex,{displayMode:x.display,output:'mathml',throwOnError:true}))));"""
    proc=subprocess.run(['node','-e',js],input=json.dumps(expressions),text=True,capture_output=True,check=True)
    rendered=json.loads(proc.stdout);body=markdown.markdown(plain,extensions=['tables','fenced_code'])
    for i,html in enumerate(rendered):body=body.replace(f'MATHPLACEHOLDER{i:04d}',html)
    def embed(m):
        p=(REPORTS/m.group(1)).resolve();mime='image/gif' if p.suffix=='.gif' else 'image/png'
        return 'src="data:'+mime+';base64,'+base64.b64encode(p.read_bytes()).decode()+'"'
    body=re.sub(r'src="([^\"]+)"',embed,body)
    return '''<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>ECE 639 — Gaussian LRT, Stage 2</title><style>
body{max-width:1160px;margin:32px auto;padding:0 28px;font:17px/1.6 system-ui,Arial,sans-serif;color:#182a38;background:#fff}
h1,h2,h3{line-height:1.25;color:#164b6a}h1{font-size:31px}h2{font-size:25px;margin-top:42px}h3{font-size:20px}
table{border-collapse:collapse;display:block;overflow:auto;font-size:14px;margin:18px 0;width:100%}th,td{padding:8px 10px;border-bottom:1px solid #cbd7df;text-align:left}th{background:#edf4f8}tr:nth-child(even){background:#f8fafc}
img{display:block;max-width:100%;height:auto;margin:24px auto}a{color:#126294}code{overflow-wrap:anywhere;font-size:.86em;background:#f2f4f6;padding:2px 4px}pre{padding:16px;background:#f2f4f6;overflow:auto}pre code{padding:0}
math[display="block"]{display:block;overflow-x:auto;margin:22px 0;font-size:1.15em}blockquote{border-left:4px solid #b87500;margin-left:0;padding:8px 20px;background:#fff7e8}
@media print{body{font-size:11pt;max-width:none;padding:0}h2,h3{break-after:avoid}img,table{break-inside:avoid}a{color:inherit}}
</style></head><body>'''+body+'</body></html>'


MATH=r'''## 2. Математический вывод Gaussian LRT

### 2.1. Простые гипотезы и плотности

Наблюдение — окно $Y=(Y_1,\ldots,Y_n)$, $n\in\{4,8,16\}$. В исходной рабочей модели

$$H_0:\ Y_i\overset{\mathrm{iid}}{\sim}\mathcal N(\mu_0,\sigma_0^2),\qquad H_1:\ Y_i\overset{\mathrm{iid}}{\sim}\mathcal N(\mu_1,\sigma_1^2).$$

Для этой части вывода параметры считаются фиксированными, а дисперсии положительными. Gaussianity и independence — модельные допущения, а не установленные свойства Biosphere 2.

$$p_j(y)=\prod_{i=1}^n\frac{1}{\sqrt{2\pi\sigma_j^2}}\exp\left[-\frac{(y_i-\mu_j)^2}{2\sigma_j^2}\right]=(2\pi\sigma_j^2)^{-n/2}\exp\left[-\frac{1}{2\sigma_j^2}\sum_{i=1}^n(y_i-\mu_j)^2\right].$$

Поэтому отношение плотностей равно

$$\Lambda(y)=\frac{p_1(y)}{p_0(y)}=\left(\frac{\sigma_0}{\sigma_1}\right)^n\exp\left[\frac{\sum_i(y_i-\mu_0)^2}{2\sigma_0^2}-\frac{\sum_i(y_i-\mu_1)^2}{2\sigma_1^2}\right].$$

Берём натуральный логарифм:

$$T_B(y)=\log\Lambda(y)=n\log\frac{\sigma_0}{\sigma_1}+\frac{1}{2\sigma_0^2}\sum_i(y_i-\mu_0)^2-\frac{1}{2\sigma_1^2}\sum_i(y_i-\mu_1)^2.$$

Знаки проверяются непосредственно: в $\log p_1-\log p_0$ квадраты отклонений от $\mu_1$ имеют минус, от $\mu_0$ — плюс. Вычисление $p_1/p_0$ через сами очень малые плотности не используется: log form предотвращает underflow при сильном разделении моделей.

### 2.2. Разложение суммы квадратов

По определению $\bar y=n^{-1}\sum_i y_i$. Для произвольного фиксированного $\mu$:

$$y_i-\mu=(y_i-\bar y)+(\bar y-\mu).$$

Раскрываем квадрат и суммируем все три члена:

$$\sum_i(y_i-\mu)^2=\sum_i(y_i-\bar y)^2+2(\bar y-\mu)\sum_i(y_i-\bar y)+\sum_i(\bar y-\mu)^2.$$

Смешанный член равен нулю, поскольку

$$\sum_i(y_i-\bar y)=\sum_i y_i-n\bar y=n\bar y-n\bar y=0.$$

Последний член постоянен относительно $i$, поэтому

$$\sum_i(\bar y-\mu)^2=n(\bar y-\mu)^2.$$

В результате

$$\sum_i(y_i-\mu)^2=\sum_i(y_i-\bar y)^2+n(\bar y-\mu)^2=n\left[s^2+(\bar y-\mu)^2\right],\qquad s^2=\frac1n\sum_i(y_i-\bar y)^2.$$

Подставляем тождество **в оба** квадратичных члена LRT:

$$\boxed{\log\Lambda(y)=n\log\frac{\sigma_0}{\sigma_1}+\frac n2\left[\frac{s^2+(\bar y-\mu_0)^2}{\sigma_0^2}-\frac{s^2+(\bar y-\mu_1)^2}{\sigma_1^2}\right].}$$

Таким образом, для заданных $n,\mu_0,\mu_1,\sigma_0^2,\sigma_1^2$ весь LRT вычисляется только по **window mean** и **window variance**. Более того, Gaussian density факторизуется через эту пару, поэтому $(\bar Y,\sum_i(Y_i-\bar Y)^2)$ — sufficient statistic для $(\mu,\sigma^2)$ в i.i.d. Gaussian family; при фиксированном $n$ она эквивалентна $(\bar Y,s^2)$. Это прямое применение **Lecture 4, Example 3.4**. Для произвольной временной covariance matrix такая редукция не гарантируется.

### 2.3. Два важных частных случая

Если $\sigma_0^2=\sigma_1^2=\sigma^2$, член с $s^2$ сокращается:

$$\log\Lambda(y)=\frac{n(\mu_1-\mu_0)}{\sigma^2}\bar y+\frac{n(\mu_0^2-\mu_1^2)}{2\sigma^2}.$$

При $\mu_1>\mu_0$ LRT в точности эквивалентен верхнему порогу среднего. Поэтому преимущество LRT над concentration threshold не является универсальным.

Если $\mu_1=\mu_0=\mu$, но $\sigma_1^2<\sigma_0^2$, получаем

$$\log\Lambda(y)=n\log\frac{\sigma_0}{\sigma_1}-\frac12\left(\frac1{\sigma_1^2}-\frac1{\sigma_0^2}\right)\sum_i(y_i-\mu)^2.$$

Коэффициент перед суммой квадратов отрицателен, поэтому LRT предпочитает **малую энергию отклонения от общего среднего**. Эта энергия равна $n[s^2+(\bar y-\mu)^2]$: используется и локальная variance, и близость среднего окна к $\mu$, а не одна лишь variance. Одностороннее правило $\bar Y>c_A$ этой формы информации не использует.

### 2.4. Neyman–Pearson criterion и порог

Для правила $\delta_\gamma(y)=\mathbf1\{T_B(y)>\gamma\}$ определяем

$$P_{\mathrm{FA}}=P_0\{T_B(Y)>\gamma\},\qquad P_{\mathrm D}=P_1\{T_B(Y)>\gamma\}.$$

Задача — $\max P_{\mathrm D}$ при $P_{\mathrm{FA}}\le\alpha$, где **$\alpha=0.05$**. Пусть $F_{0,T}$ — распределение статистики под заданным $H_0$. Для непрерывного невырожденного распределения выбираем

$$\gamma=F_{0,T}^{-1}(1-\alpha),\qquad P_0\{T_B>\gamma\}=\alpha.$$

Если есть масса вероятности на границе, можно выбрать порог с $P_0(T_B>\gamma)\le\alpha\le P_0(T_B\ge\gamma)$ и рандомизировать решение на равенстве. В наших невырожденных Gaussian models это не требуется. Для эмпирических повторяющихся значений используется строгое **>**, без рандомизации, с возможной консервативностью на calibration sample.

Почему это оптимально для простых гипотез? Обозначим $\eta=e^\gamma$ и $\phi^*$ — LRT размера $\alpha$. Для любого конкурирующего $0\le\phi\le1$ с $E_0\phi\le\alpha$ имеем

$$[\phi^*(y)-\phi(y)]\,[p_1(y)-\eta p_0(y)]\ge0.$$

Выше порога оба множителя неотрицательны; ниже — оба неположительны. Интегрируя,

$$E_1\phi^*-E_1\phi\ge\eta(E_0\phi^*-E_0\phi)\ge0.$$

Это **Neyman–Pearson lemma, Lecture 3, Theorem 3.1**. Она относится к указанным известным распределениям. В эксперименте параметры оценены, затем заморожены, а пороги оценены по конечной calibration sample. Поэтому фактический размер теста проверяется отдельно. LRT здесь является **plug-in LRT**, а не GLRT, повторно максимизирующим параметры внутри каждого тестового окна.

Для обоих сравниваемых детекторов применяется одна процедура:

$$T_A(Y)=\bar Y,\qquad T_B(Y)=\log\Lambda(Y),\qquad \delta_k(Y)=\mathbf1\{T_k(Y)>c_k\}.$$

Порог $c_k$ — empirical 0.95-quantile соответствующих scores **на одной и той же H₀ calibration sample**, с `method="higher"`. Указанное $α$ — целевой уровень, не обещание, что любая конечная тестовая выборка даст долю тревог ≤5%. Evaluation не используется для поправки порога.

### 2.5. Gaussian maximum-likelihood estimates

Для обучающих наблюдений $x_1,\ldots,x_N$ положим $v=\sigma^2>0$. Log-likelihood:

$$\ell(\mu,v)=-\frac N2\log(2\pi v)-\frac1{2v}\sum_i(x_i-\mu)^2.$$

Условия стационарности дают

$$\frac{\partial\ell}{\partial\mu}=\frac1v\sum_i(x_i-\mu)=0\quad\Longrightarrow\quad\widehat\mu=\frac1N\sum_i x_i,$$

$$\frac{\partial\ell}{\partial v}=-\frac N{2v}+\frac{\sum_i(x_i-\widehat\mu)^2}{2v^2}=0\quad\Longrightarrow\quad\widehat v=\frac1N\sum_i(x_i-\widehat\mu)^2.$$

При ненулевой сумме квадратов это максимум; обе используемые дисперсии строго положительны. Делитель **N**, не N−1. Это MLE именно при принятой независимой Gaussian model; при зависимости и нестационарности реальные числа остаются полезными описательными масштабами, но стандартные i.i.d. гарантии оценивания не переносятся автоматически.
'''


def main():
    cfg=json.loads((DATA/'models_and_config.json').read_text())
    val=json.loads((DATA/'validation_summary.json').read_text())
    params=pd.read_csv(TABLES/'training_parameter_estimates.csv')
    sim=pd.read_csv(TABLES/'simulation_results.csv');iid=sim[sim.rho==0].copy()
    real=pd.read_csv(TABLES/'real_evaluation_summary.csv');cuts=pd.read_csv(TABLES/'real_calibration_thresholds.csv')
    runs=pd.read_csv(TABLES/'real_alarm_intervals.csv');manifest=pd.read_csv(TABLES/'illustration_manifest.csv')
    iid_table=iid[['scenario','n','detector','p_fa','p_d']].copy();iid_table.columns=['Scenario','Window size','Detector','P_FA','P_D']
    ci=iid[['scenario','n','detector']].copy()
    ci['P_FA, 95% Wilson']=iid.apply(lambda r:f'{r.p_fa:.5f} [{r.p_fa_low:.5f}, {r.p_fa_high:.5f}]',axis=1)
    ci['P_D, 95% Wilson']=iid.apply(lambda r:f'{r.p_d:.5f} [{r.p_d_low:.5f}, {r.p_d_high:.5f}]',axis=1)
    ci['AUC']=iid.auc;ci.columns=['Scenario','n','Detector','P_FA, 95% Wilson','P_D, 95% Wilson','AUC']
    rt=real[['sensorid','n','windows','concentration_alarms','lrt_alarms','concentration_alarm_fraction','lrt_alarm_fraction']].copy()
    rt.columns=['Sensor ID','n','Окон','Mean: тревог','LRT: тревог','Mean: доля','LRT: доля']
    r16=runs[(runs.n==16)&(runs.detector=='Gaussian LRT')][['sensorid','first_alarm_end','last_alarm_end','alarm_windows']].copy()
    r16.columns=['Sensor ID','Первая тревога, конец окна','Последняя тревога, конец окна','Окон']
    corr=sim[sim.rho>0][['scenario','n','detector','calibration','p_fa','p_d']].copy()
    corr.columns=['Scenario','n','Detector','Calibration','P_FA','P_D']
    cuttable=cuts[['n','detector','threshold','calibration_windows','alarm_count','alarm_fraction']].copy()
    cuttable.columns=['n','Detector','Порог','Calibration окон','Тревог calibration','Доля calibration']
    pa=params[['sensorid','observations','mu','variance','sigma','used_in_detector']].copy()
    pa.columns=['Sensor ID','N','MLE mean, ppm','MLE variance, ppm²','MLE std, ppm','Параметры LRT']
    text=r'''# ECE 639 — Задание № 2. Gaussian Likelihood-Ratio Detector

**Statistical Detection of Unreliable CO₂ Sensor Records at Biosphere 2**  
Dimitri Bolt · 30 октября 2026 года · Stage 2 завершён.

## 1. Результат и границы исследования

Gaussian LRT выведен из плотностей и реализован через **window mean** и **window variance**. Параметры оценены только на training Stage 1. При целевом уровне $\alpha=0.05$ проведены два контролируемых эксперимента, небольшая проверка AR(1) dependence и exploratory out-of-time application к реальным датчикам.

**Основные результаты.** В Scenario A с высоким плато оба метода обнаружили 20 000 из 20 000 тестовых окон каждого размера. В Scenario B с тем же средним и значительно меньшей дисперсией LRT обнаружил 20 000/20 000, а односторонний concentration threshold — 0/20 000. Это результаты сильно разделённых выбранных Gaussian models; конечная симуляция не доказывает идеальную эффективность вообще.

При AR(1) correlation $\rho=0.61$ применение прежних i.i.d. порогов увеличило фактический simulated $P_{\mathrm{FA}}$ до 8,1–19,8%, в зависимости от сценария, размера окна и метода. Повторная калибровка на коррелированных окнах снизила его до 4,78–5,435%. **Точная гарантия ≤5% не получена**; некоторые pointwise confidence intervals целиком выше 5%. Порог по evaluation не исправлялся.

На реальных evaluation windows два метода дали **одинаковые решения во всех 19 476 проверенных окнах**. На 1005 и 1020 тревога сработала в каждом пригодном окне. На 1004 доля тревог составила 4,27%, 3,41% и 2,85% для n=4,8,16. Это **alarm fractions**, а не подтверждённые вероятности обнаружения или ложной тревоги физических отказов.

Stage 1 принят и использован без повторной загрузки или подготовки данных. Proposal, исходные данные CO2Flux и все прежние материалы сохранены. Независимого журнала неисправностей нет, что ранее подтверждено пользователем. Предварительные категории Stage 1 не превращались в ground truth.

| Материал ECE 639 | Использование в Stage 2 |
| --- | --- |
| Lecture 2 — Gaussian hypothesis testing | Плотности H₀/H₁, log-likelihood ratio; equal-variance частный случай |
| Lecture 3 — Neyman–Pearson criterion, ROC | Общий целевой α; calibration отдельно от evaluation; P_FA, P_D и ROC |
| Lecture 4 — sufficient statistics, unknown parameters | Редукция LRT к mean/variance; training-based Gaussian MLE; frozen plug-in model |
| Lecture 6 — Gaussian covariance models | Один AR(1) sensitivity experiment; новый covariance-optimal detector не выводился |

{{MATH}}

## 3. Оценивание параметров и фиксированные модели

Обучение: **2026-08-01 00:00 — 2026-09-15 00:00**, правая граница не включена. Для каждого датчика использованы 4317 пригодных исходных точек, каждая **один раз**. Множество перекрывающихся окон не объединялось для повторного взвешивания одних и тех же измерений.

{{PARAMETERS}}

В основном LRT **1004 задаёт H₀, 1005 — H₁**. Оценки 1020 сохранены для описания масштаба его изменчивости; они не включены в H₁ и не используются для настройки. Это отдельное применение уже зафиксированного детектора, показывающее его поведение на другом высоком уровне с выбросами.

Полученные std 40,80 / 3,83 / 125,70 ppm относятся ко **всему training period**. Они не равны медианам локальных 4-часовых std из Stage 1. Например, медленные изменения 1004 увеличивают общую дисперсию. Модель одного стационарного Gaussian режима на 45 датах является упрощением; этот эффект не скрывается нормализацией или удалением тренда.

Дисперсии конечны и положительны; никакой искусственный floor для них не понадобился. Датчики измеряют в разных местах: 1004 и 1005 отличаются горизонтальным положением, 1020 — глубиной относительно 1004. Различия могут включать реальные пространственные различия среды. Параметры характеризуют наблюдавшиеся ряды, а не независимо подтверждённые здоровое и неисправное состояния одного прибора.

**Scenario A — High-concentration plateau:** $\mu_0=571.688902$, $\sigma_0=40.800715$ ppm; $\mu_1=5000.253877$, $\sigma_1=3.831530$ ppm. Все параметры непосредственно взяты из training MLE 1004/1005.

**Scenario B — Plateau without a large mean shift:** $\mu_1=\mu_0=571.688902$ ppm; дисперсии сохранены как в Scenario A. Отношение $\sigma_1^2/\sigma_0^2=0.008819$, то есть примерно 1/113. Это сильное уменьшение дисперсии, обоснованное выбранными training-масштабами. **Реального подтверждённого события с такими состояниями в данных не утверждается.**

![Figure 12. Gaussian probability density models](../figures/stage02/12_gaussian_density_models.png)

Первые две панели имеют отдельные шкалы, чтобы показать обе Gaussian densities при далёких средних. Третья показывает построенный Scenario B.

## 4. Контролируемый эксперимент и честная калибровка

Для каждого n=4,8,16 и типа зависимости генерируются **20 000 H₀ calibration windows**, отдельно **20 000 H₀ evaluation windows** и **20 000 H₁ evaluation windows** для каждого Scenario. H₀ одинаков в A/B, поэтому одна H₀ выборка используется обоими сценариями; оба детектора сравниваются на одних и тех же окнах. Отдельные окна независимы между повторениями; AR(1) зависимость вводится только внутри окна.

Seed — **20261030**. Потоки фиксируются через `SeedSequence([seed,n,dependence_id,role_id])`: roles 10=calibration H₀, 20=evaluation H₀, 30=evaluation H₁ Scenario A, 40=evaluation H₁ Scenario B. Calibration и evaluation используют разные потоки. Размеры n тоже используют разные потоки.

Training MLE заморожены перед моделированием; внутри симуляции они выступают заданными параметрами генерирующих распределений. Поэтому ошибки в симуляциях относятся к этим **известным условным моделям**, а не включают неизвестность истинного распределения реальных датчиков. Аналитическая модель, estimation, calibration и evaluation не смешиваются.

У обоих методов один target $\alpha=0.05$, одна H₀ calibration sample и один quantile algorithm. На 20 000 calibration windows строго выше выбранного порога оказалось 999 окон, то есть 4,995%. Evaluation не участвует в выборе порогов. Значения порогов и calibration counts сохранены в [simulation_thresholds.csv](../tables/stage02_2026-10-30/simulation_thresholds.csv).

![Figure 13. Likelihood-ratio decision principle](../figures/stage02/13_lrt_decision_principle.png)

Левая панель показывает область решения для Scenario B, n=8. Малая variance должна сочетаться с близостью mean к общему $\mu$. Справа показаны scores независимых тестовых симуляций и порог, выбранный по другой выборке.

### 4.1. Вероятности ошибок на независимых тестовых окнах

$$\widehat P_{\mathrm{FA}}=\frac{\#\{H_0\text{ test windows with alarm}\}}{20000},\qquad \widehat P_{\mathrm D}=\frac{\#\{H_1\text{ test windows with alarm}\}}{20000}.$$

Вероятности относятся к **одному окну**. Получена обязательная таблица:

{{SIMULATION}}

### 4.2. Monte Carlo uncertainty

Для каждой биномиальной доли приведён pointwise 95% **Wilson score interval**. Он остаётся ненулевой ширины при 0 или 20 000 успехах:

$$\frac{\widehat p+z^2/(2M)\ \pm\ z\sqrt{\widehat p(1-\widehat p)/M+z^2/(4M^2)}}{1+z^2/M},\qquad M=20000,\quad z=\Phi^{-1}(0.975).$$

{{UNCERTAINTY}}

Это неопределённость независимой evaluation sample **условно на фиксированных параметрах и выбранном пороге**. Она не включает неопределённость исходных training MLE и вариацию порога между возможными calibration samples; интервалы не являются одновременными для всей таблицы. При 20 000/20 000 интервал приблизительно [0,99981; 1]; при 0/20 000 — [0; 0,00019]. Поэтому нельзя заменять наблюдавшуюся долю единица утверждением о доказанной идеальной мощности.

### 4.3. ROC и роль размера окна

ROC строится по **всем различным score cutoffs** тестовых симуляций, с совместной обработкой одинаковых scores и крайними точками (0,0), (1,1). Operating point при α=0,05 отмечен порогом отдельной calibration sample; выбор точки на evaluation ROC для последующей настройки не выполняется. AUC вычислена trapezoidal integration; тест с повторяющимися scores проверен отдельно.

![Figure 14. ROC curves](../figures/stage02/14_roc_curves.png)

В Scenario A концентрации разделены очень сильно: оба метода имеют empirical AUC=1 и одинаковую наблюдавшуюся мощность. В Scenario B LRT использует уменьшение энергии отклонений, тогда как верхний порог среднего почти никогда не превышается более узким распределением около того же mean. Empirical AUC baseline близка к 0,5, но форма ROC не обязана совпадать с диагональю. Выигрыш показан относительно **конкретного одностороннего mean-threshold baseline**, а не относительно всех возможных тестов, использующих среднее.

![Figure 15. Detection probability vs. window length](../figures/stage02/15_detection_vs_window.png)

При данных сильных различиях LRT уже достигает наблюдаемого ceiling на n=4. Поэтому **на этих сценариях увеличение n не даёт измеримого прироста P_D** в 20 000 повторениях. Сценарии не ослаблялись специально ради более выразительной кривой. Для будущих более близких моделей эффект n может быть другим; дополнительных сценариев здесь не добавлено.

Для независимой арифметической проверки у baseline использована известная модель среднего:

$$\bar Y\mid H_j\sim\mathcal N(\mu_j,\sigma_j^2/n),\qquad P_j(\bar Y>c_A)=1-\Phi\!\left(\frac{c_A-\mu_j}{\sigma_j/\sqrt n}\right).$$

Для LRT отдельно вычислены model probabilities через complete-the-square и noncentral chi-square distribution. Эти значения при **эмпирически выбранных** порогах сохранены в `simulation_results.csv`; они не обязаны в точности равняться α. Details содержат формулу проверки. Наблюдённые Monte Carlo доли и аналитические значения не подменяют друг друга.

## 5. Влияние temporal correlation

В одном дополнительном эксперименте использована Gaussian AR(1) covariance с теми же marginal mean/variance:

$$\operatorname{Cov}(Y_r,Y_s\mid H_j)=\sigma_j^2\rho^{|r-s|},\qquad \rho=0.61.$$

Здесь $\rho$ — заранее выбранное округлённое значение из описательной проверки Stage 1, не результат подгонки по Stage 2 evaluation. Correlated normal vectors генерируются через Cholesky factor этой матрицы. Окна между собой независимы; для H₀ и H₁ используется одинаковая форма корреляции. Это контрольная модель зависимости, а не утверждение, что все датчики следуют одному AR(1).

Проверены три режима: iid test с iid calibration; correlated test со **старым** iid threshold; correlated test с порогом от отдельной correlated calibration sample. Score Gaussian LRT во всех случаях остаётся исходным iid score. Новый оптимальный covariance-aware LRT не строился.

{{CORRELATION}}

![Figure 16. Effect of temporal correlation](../figures/stage02/16_temporal_correlation_effect.png)

У concentration threshold дисперсия среднего в действительности равна

$$\operatorname{Var}(\bar Y)=\frac{\sigma^2}{n^2}\left[n+2\sum_{k=1}^{n-1}(n-k)\rho^k\right],$$

что при положительном $\rho$ больше iid значения $\sigma^2/n$. Поэтому прежний верхний порог оказывается слишком низким: observed P_FA возрастает с 14,675% при n=4 до 19,755% при n=16. LRT Scenario A ведёт себя почти так же. LRT Scenario B тоже нарушает исходный target, но иначе: 8,135%, 10,690%, 12,145%.

После correlated recalibration observed P_FA лежит в **[4,78%; 5,435%]**. Это существенное исправление распределительного несоответствия, **но не доказательство точного соблюдения ≤5%**. Например, Scenario A, n=16, LRT даёт 5,435% с Wilson interval [5,129%; 5,758%]; некоторые результаты выше α даже с учётом только test-sample uncertainty. Конечная calibration sample вносит дополнительную вариацию порога. Seed и пороги оставлены без изменений; повторной настройки по этим результатам нет.

P_D в этих сильно разделённых моделях после recalibration осталось на том же наблюдаемом уровне: 1 для LRT в A/B и baseline в A, 0 для baseline в B. Это не обещание отсутствия потери мощности в более трудных задачах.

## 6. Применение к реальным данным

Использованы ранее сохранённые gap-safe окна и те же границы:

| Часть данных | Даты America/Phoenix | Использование |
| --- | --- | --- |
| Training | August 1–September 14 | По одному экземпляру каждой пригодной точки: Gaussian MLE |
| Calibration | September 15–October 6 | Только sensor 1004: настройка двух порогов для каждого n |
| Evaluation | October 7–October 29 | Только описательное сравнение тревог на 1004/1005/1020 |

Сохранены `same_partition`, `eligible_for_future_split` и 4-hour embargo Stage 1. Окна не пересекают границы; начало первого допустимого calibration/evaluation окна — не ранее 04:00 первого дня части. Программно проверено, что множества исходных временных меток training/calibration/evaluation не пересекаются. Все использованные calibration/evaluation окна сверены с их реальными пригодными точками: число n, segment, mean и variance совпадают с Stage 1.

Высокие положительные плато не отсекаются; invalid/service measurements разрывают ряд. Пропуски не заполняются. Calibration windows sensor 1004 используются как предварительно выбранный ordinary-regime reference, без утверждения его доказанной исправности.

### 6.1. Пороги на реальной calibration sample

{{REAL_THRESHOLDS}}

Большие отрицательные LRT thresholds не являются ошибкой. Модель H₁ очень узкая и расположена далеко от обычных значений; в calibration sample log-likelihood ratios крайне отрицательны. Neyman–Pearson threshold задаётся хвостом H₀ scores и **не обязан быть нулём**. Значение score не является вероятностью неисправности.

### 6.2. Exploratory out-of-time evaluation

{{REAL_RESULTS}}

Число несовпадающих решений двух методов — **0** для каждой строки. На 1005 и 1020 все пригодные evaluation windows вызывают тревогу обоих методов. На 1004 доля уменьшается с n, но её нельзя называть подтверждённым P_FA или доказанным уменьшением ложных тревог: обычность состояния не подтверждена независимо, а окна перекрываются.

Ряд 1020 не участвовал в fit H₁. Его тревоги не означают, что Gaussian model около 5000 ppm хорошо описывает концентрации около 7000 ppm. Относительное решение между двумя заданными моделями может сработать и там, где обе модели дают плохую абсолютную аппроксимацию. Полноценный универсальный детектор всех типов плато здесь не заявляется.

Все 90 дней уже просматривались в EDA первого этапа. Правильное название этого применения — **exploratory out-of-time evaluation**. Оно защищено от прямого использования evaluation в fit/calibration на Stage 2, но не является полностью независимым подтверждающим исследованием.

![Figure 17. Detectors applied to real measurements](../figures/stage02/17_real_measurements_and_alarms.png)

Рисунок показывает n=16. Серый ряд — измерения, синий — window mean. Цветные отметки в нижних полосах — времена **окончания окон с тревогой**, светлые — доступные окна без тревоги. Они не обозначают установленную физическую длительность неисправности.

### 6.3. Интервалы основных тревог

Для n=16 все серии последовательных alarm windows приведены ниже; методы дают одинаковые серии. Непрерывность определяется по концам пригодных окон, без соединения через пропуски и служебные записи.

{{INTERVALS}}

У 1005/1020 длинные серии разделены отсутствующим измерением 8 октября и служебным значением 17 октября. Известное высокое поведение не использовалось для заполнения этих промежутков. Для **всех трёх n и обоих методов** полный перечень 104 серий находится в [real_alarm_intervals.csv](../tables/stage02_2026-10-30/real_alarm_intervals.csv); там отдельно указаны first/last alarm end и весь observation support. Это поддержка решения, а не оценка истинного начала отказа.

### 6.4. Анимация реального исторического перехода

Использованы сохранённые в Stage 1 данные **sensor 1006, June 18, 2021**. Модель 1004/1005 и пороги от calibration 2026 года перенесены без подгонки к историческому переходу. Пример помогает видеть последовательность measurement → features → score → decision, но не является независимой валидацией физического отказа.

![Figure 18. Historical transition with fixed detector parameters](../figures/stage02/18_historical_lrt_transition.png)

[Анимация MP4](../animations/stage02/moving_window_lrt_1006.mp4) · [GIF](../animations/stage02/moving_window_lrt_1006.gif).

![From a moving observation window to the LRT decision](../animations/stage02/moving_window_lrt_1006.gif)

Во время перехода variance сначала растёт, потому что окно содержит два уровня; LRT использует одновременно mean и variance. В этой иллюстрации оба метода впервые выдают тревогу в окне, заканчивающемся **06:45:00**. Это время решения по выбранному правилу, не доказанная дата физической неисправности. Окно n=16 имеет номинальную длительность 4 h и фактический размах первой/последней точки около 3 h 45 min.

## 7. Проверки, воспроизводимость и сохранность

Выполнено **9 unit tests**: независимая проверка log-density ratio и знаков; разложение суммы квадратов и нулевой mixed term; совпадение direct/feature LRT; equal-variance reduction; same-mean energy rule и аналитический уровень; MLE с делителем N; строгая калибровка при ties; расчёт ошибок и Wilson intervals; ROC ties/endpoints; независимость и повторяемость seed streams (несколько проверок объединены в один test).

Проверены исходные SHA-256, положительность дисперсий, отсутствие shared observations между частями, совпадение используемых окон с сохранёнными измерениями, воспроизводимость одного полного 20 000-window потока и согласие двух независимых реализаций LRT. Все **92 прежних файла** в снимке Stage 1 сохранены побайтно; Proposal тоже совпадает с исходным SHA-256. Stage 1 не пересчитывался.

Программная реализация: [stage02_detector.py](../scripts/stage02_detector.py); проверки: [test_stage02.py](../scripts/test_stage02.py); визуализация: [stage02_figures.py](../scripts/stage02_figures.py). [Validation summary](../data/stage02_2026-10-30/validation_summary.json) фиксирует проверки и версии библиотек. [Подробности воспроизведения](../details/02_reproduction.md) содержат команды и аналитическую проверку model probabilities.

Новые материалы размещены в `tables/stage02_2026-10-30/`, `data/stage02_2026-10-30/`, `figures/stage02/`, `animations/stage02/`. HTML содержит встроенные рисунки, GIF и статический MathML без сетевых зависимостей. Для web-чата подготовлен отдельный ZIP с кодом, таблицами и компактными сохранёнными входами Stage 1.

{{FIGURE_MANIFEST}}

## 8. Ответы на четыре научных вопроса

**1. Какой детектор выведен?** Frozen-parameter iid Gaussian plug-in LRT, равный разности нормированных сумм квадратов отклонений плюс normalizing term; он точно вычисляется по window mean и variance с делителем n. Для двух известных simple hypotheses он имеет Neyman–Pearson оптимальность при правильном пороге. Для реальных fitted models и эмпирической калибровки эту гарантию нельзя заявлять автоматически.

**2. Когда он эффективнее concentration threshold?** В построенном Scenario B — когда mean одинаков, а variance резко уменьшается: LRT реагирует на концентрацию наблюдений около общего mean, а верхний порог mean практически не срабатывает. В Scenario A с далёким высоким плато оба метода работают одинаково хорошо. Для реальных 1004/1005/1020 в этой evaluation различий решений не найдено. Задача не использовалась для доказательства преимущества любой ценой.

**3. Как влияют n и correlation?** При выбранных масштабах мощность уже находится на наблюдаемом ceiling при n=4, поэтому её рост здесь не измерен. При этом нарушение independence заметно меняет false-alarm rate, а увеличение n может усиливать ошибку iid calibration. Correlated recalibration существенно исправляет её, но конечная выборка не обеспечивает точного ≤5%. Это отдельный результат, а не недостаток, который следует скрыть сменой seed.

**4. Что следует о Biosphere 2?** Высокие уровни 1005/1020 вызывают тревоги обоих фиксированных правил; на 1004 доли тревог составляют 2,85–4,27%. Это воспроизводимое описание статистических решений на реальных данных. Оно не доказывает физический отказ, не устанавливает его причину и не измеряет физические P_D/P_FA без независимых состояний. Различие мест измерения, временная зависимость, модельное упрощение и ранее проведённый EDA ограничивают перенос результатов.

**Stage 2 завершён. Окончательная статья и презентация не начаты. Работа остановлена для проверки отчёта в web-чате ECE 639.**

## Приложение. Источники

{{SOURCES}}
'''
    # Correct aggregate count is calculated rather than inferred from row labels.
    text=text.replace('19 476',f'{int(real.windows.sum()):,}'.replace(',',' '))
    image_rows=[]
    for row in manifest.itertuples():
        links=(f'[PNG](../figures/stage02/{row.file}.png) / [SVG](../figures/stage02/{row.file}.svg)' if row.file[:2].isdigit() else '[MP4](../animations/stage02/moving_window_lrt_1006.mp4) / [GIF](../animations/stage02/moving_window_lrt_1006.gif)')
        image_rows.append([row.title,links,row.data,row.future_use])
    sources=[ROOT.parents[1]/'output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.tex',*[ROOT.parents[1]/f'ECE_639_lecture{n}.pdf' for n in [2,3,4,6]],
        ROOT/'reports/stage01_report_ru.md',ROOT/'data/stage01_2026-10-29/selected_points.parquet',ROOT/'tables/stage01_2026-10-29/selected_window_features.parquet']
    for p in sources:assert p.is_file(),p
    sources_text='\n\n'.join('- `'+str(p)+'`' for p in sources)
    sources_text+='\n\nSensorDB происхождение и raw SQL зафиксированы в Stage 1: `'+str(ROOT/'data/stage01_2026-10-29/acquisition.json')+'`. На Stage 2 новых запросов к SensorDB не было. Фактический период исходных измерений остаётся 1 августа–29 октября 2026, America/Phoenix; даты окончания частей не сдвигались на день подготовки отчёта.'
    replacements={'MATH':MATH,'PARAMETERS':table(pa,6),'SIMULATION':table(iid_table),'UNCERTAINTY':table(ci),'CORRELATION':table(corr),'REAL_THRESHOLDS':table(cuttable,6),'REAL_RESULTS':table(rt),'INTERVALS':table(r16),'FIGURE_MANIFEST':table(pd.DataFrame(image_rows,columns=['Иллюстрация','Файлы','Данные','Назначение'])),'SOURCES':sources_text}
    for key,value in replacements.items():text=text.replace('{{'+key+'}}',value)
    # Avoid hard-coding an animation onset if the saved calculation disagrees.
    hist=pd.read_csv(TABLES/'historical_1006_decisions.csv',parse_dates=['end'])
    assert hist.loc[hist.alarm_lrt,'end'].min()==pd.Timestamp('2021-06-18 06:45:00')
    assert hist.loc[hist.alarm_concentration,'end'].min()==pd.Timestamp('2021-06-18 06:45:00')
    (REPORTS/'stage02_report_ru.md').write_text(text)
    (REPORTS/'stage02_report_ru.html').write_text(render_math_html(text))
    (DETAILS/'02_gaussian_lrt_derivation.md').write_text('# Gaussian LRT — полный вывод\n\n[Отчёт Stage 2](../reports/stage02_report_ru.md)\n\n'+MATH)
    reproduction=r'''# Stage 2 — воспроизводимость и независимые проверки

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

Python {{PYTHON}}, NumPy {{NUMPY}}, pandas {{PANDAS}}, SciPy {{SCIPY}}, PyArrow, Matplotlib, Pillow; ffmpeg для MP4; пакет markdown для HTML. Для статического MathML использован локальный KaTeX `/usr/share/javascript/katex/katex.js` через Node.js. Сам готовый HTML не требует Node, KaTeX или сети. Для просмотра результатов достаточно HTML, Markdown и рисунков из пакета.

Точные scores всех 20 000 evaluation windows каждой гипотезы/сценария/n/типа зависимости сохранены в `data/stage02_2026-10-30/simulation_evaluation_scores.parquet`; полные ROC cutoffs — в `tables/stage02_2026-10-30/simulation_roc.parquet`. Для проверки нет необходимости повторно генерировать все выборки. Пакет не содержит паролей, исходного полного SensorDB архива или оригинального Proposal, только его контрольную сумму и путь.
'''
    for key in ['python','numpy','pandas','scipy']:reproduction=reproduction.replace('{{'+key.upper()+'}}',val[key])
    (DETAILS/'02_reproduction.md').write_text(reproduction)
    readme=r'''# ECE 639 — Stage 2: Gaussian LRT

**Завершён; ожидает проверки.** Stage 1 сохранён, окончательная статья и презентация не начаты.

$$\log\Lambda=n\log\frac{\sigma_0}{\sigma_1}+\frac n2\left[\frac{s^2+(\bar y-\mu_0)^2}{\sigma_0^2}-\frac{s^2+(\bar y-\mu_1)^2}{\sigma_1^2}\right].$$

Scenario A: оба метода имеют observed P_D=1; Scenario B: LRT=1, upper mean threshold=0. Target α=0,05; AR(1) dependence нарушает iid calibration. На реальных данных решения методов совпали; это exploratory alarm analysis без независимых физических состояний.

1. [Результаты и основные рисунки](02_gaussian_lrt.ipynb).
2. [Полный отчёт — HTML](reports/stage02_report_ru.html) · [Markdown](reports/stage02_report_ru.md).
3. [Математический вывод](details/02_gaussian_lrt_derivation.md) · [Воспроизводимость](details/02_reproduction.md).
4. [Анимация реального перехода](animations/stage02/moving_window_lrt_1006.mp4).
5. [ZIP для проверки](ECE639_CO2_Stage2_review.zip).
'''
    (ROOT/'README_stage02.md').write_text(readme)
    cells=[]
    def md(s):cells.append(dict(cell_type='markdown',metadata={},source=s.splitlines(keepends=True)))
    md('# 02. Gaussian Likelihood-Ratio Detector\n\n[Навигация](README_stage02.md) · [Stage 1](01_data_preparation.ipynb) · [Отчёт](reports/stage02_report_ru.md)\n\n**Stage 2 завершён.** Gaussian hypothesis testing, Neyman–Pearson criterion, ROC. Реальные состояния физической исправности неизвестны.')
    md(r'## 1. Статистика решения'+'\n\n'+r'$$\log\Lambda=n\log\frac{\sigma_0}{\sigma_1}+\frac n2\left[\frac{s^2+(\bar y-\mu_0)^2}{\sigma_0^2}-\frac{s^2+(\bar y-\mu_1)^2}{\sigma_1^2}\right].$$'+'\n\n[Полный вывод и sufficiency](details/02_gaussian_lrt_derivation.md). Выбор H₁ при log Λ > γ; target α=0,05. Frozen plug-in model, не GLRT.\n\n'+table(pa,5))
    md('## 2. Контролируемые эксперименты\n\n'+table(iid_table)+'\n\n![ROC](figures/stage02/14_roc_curves.png)\n\nКаждая доля основана на 20 000 независимых тестовых окон. Calibration отдельная. B моделирует variance reduction при том же mean, не подтверждённое реальное событие. Выигрыш показан относительно выбранного одностороннего baseline.')
    md('## 3. Temporal correlation\n\n![AR1](figures/stage02/16_temporal_correlation_effect.png)\n\nρ=0,61 повышает P_FA при прежних iid thresholds. Recalibration даёт 4,78–5,435%; точная гарантия ≤5% не заявляется. Пороги по evaluation не корректировались.')
    md('## 4. Реальные данные\n\n'+table(rt)+'\n\n![Real application](figures/stage02/17_real_measurements_and_alarms.png)\n\nМетоды совпадают. Это alarm fractions, не физические P_D/P_FA. Все 90 дней были просмотрены в Stage 1: exploratory out-of-time evaluation.')
    md('## 5. Историческая иллюстрация и границы вывода\n\n[Анимация](animations/stage02/moving_window_lrt_1006.mp4) показывает measured signal, mean, variance, log Λ и порог. 2021 episode не использован для подгонки.\n\nНельзя заключить физическую неисправность или её причину. LRT полезен в constructed equal-mean/low-variance scenario; на очевидных реальных высоких уровнях простой порог работает так же. **Работа остановлена для проверки Stage 2.**')
    dump(ROOT/'02_gaussian_lrt.ipynb',dict(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},'language_info':{'name':'python','version':val['python']}},nbformat=4,nbformat_minor=4))
    dump(DATA/'source_document_checksums.json',{str(p):digest(p) for p in sources})
    # Include only Stage 2 outputs and compact unchanged Stage 1 inputs.
    outfiles=[ROOT/'README_stage02.md',ROOT/'02_gaussian_lrt.ipynb',REPORTS/'stage02_report_ru.md',REPORTS/'stage02_report_ru.html',DETAILS/'02_gaussian_lrt_derivation.md',DETAILS/'02_reproduction.md']
    for folder in [DATA,TABLES,ROOT/'figures/stage02',ROOT/'animations/stage02']:
        outfiles += [p for p in folder.rglob('*') if p.is_file() and p.name!='artifact_checksums.json']
    outfiles += list((ROOT/'scripts').glob('*stage02*.py'))
    inputs=[ROOT/'data/stage01_2026-10-29/selected_points.parquet',ROOT/'tables/stage01_2026-10-29/selected_window_features.parquet',ROOT/'tables/stage01_2026-10-29/historical_1006_points.csv',ROOT/'tables/stage01_2026-10-29/historical_1006_windows.csv',ROOT/'data/stage01_2026-10-29/analysis_config.json']
    outfiles+=inputs
    dump(DATA/'artifact_checksums.json',{str(p.relative_to(ROOT)):digest(p) for p in sorted(set(outfiles))})
    with zipfile.ZipFile(ROOT/'ECE639_CO2_Stage2_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(set(outfiles+[DATA/'artifact_checksums.json'])):z.write(p,p.relative_to(ROOT))
    print('Stage 2 report, offline HTML, notebook and ZIP ready.',flush=True)


if __name__=='__main__':main()
