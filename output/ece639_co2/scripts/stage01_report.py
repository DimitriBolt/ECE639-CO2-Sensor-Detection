"""Build the Russian Stage 1 report, portable HTML and concise results notebook.

Uses saved measurements/features; does not query SensorDB or fit a detector.
"""
from pathlib import Path
import json
import base64
import re
import hashlib
import zipfile
import numpy as np
import pandas as pd
import markdown
from stage01_analysis import ROOT, DATA, TABLES, digest, dump

REPORTS=ROOT/'reports';DETAILS=ROOT/'details';COURSE=ROOT.parents[1]
REPO=Path('/home/dimitri/PycharmProjects/CO2Flux')
IDS=[1004,1005,1020]


def mdtable(frame):
    def cell(v):
        if pd.isna(v):return '—'
        if isinstance(v,(float,np.floating)):return f'{v:.3f}'
        return str(v).replace('|',' / ')
    return '| '+' | '.join(map(str,frame.columns))+' |\n| '+' | '.join(['---']*len(frame.columns))+' |\n'+'\n'.join('| '+' | '.join(cell(v) for v in row)+' |' for row in frame.itertuples(index=False,name=None))


def html_document(title,body):
    return f'''<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>{title}</title><style>
body{{max-width:1160px;margin:32px auto;padding:0 28px;font:17px/1.6 system-ui,Arial,sans-serif;color:#182a38;background:#fff}}
h1,h2,h3{{line-height:1.25;color:#164b6a}}h1{{font-size:31px}}h2{{font-size:25px;margin-top:44px}}h3{{font-size:20px}}
table{{border-collapse:collapse;display:block;overflow:auto;font-size:14px;margin:18px 0;width:100%}}th,td{{padding:8px 11px;border-bottom:1px solid #ccd7df;text-align:left;white-space:normal}}th{{background:#edf4f8}}tr:nth-child(even){{background:#f8fafc}}
img{{display:block;max-width:100%;height:auto;margin:22px auto}}a{{color:#126294}}code{{overflow-wrap:anywhere;font-size:.86em;background:#f2f4f6;padding:2px 4px}}pre{{padding:16px;background:#f2f4f6;overflow:auto}}pre code{{padding:0}}blockquote{{border-left:4px solid #bc7700;margin-left:0;padding:8px 20px;background:#fff7e8}}.math{{text-align:center;font-family:serif;font-size:21px;margin:20px}}@media print{{body{{font-size:11pt;max-width:none;padding:0}}h2,h3{{break-after:avoid}}img,table{{break-inside:avoid}}a{{color:inherit}}}}
</style></head><body>{body}</body></html>'''


def embed_images(body,base):
    def replace(m):
        path=(base/m.group(1)).resolve()
        if not path.is_file():return m.group(0)
        mime={'.png':'image/png','.gif':'image/gif','.svg':'image/svg+xml'}.get(path.suffix)
        if not mime:return m.group(0)
        return 'src="data:'+mime+';base64,'+base64.b64encode(path.read_bytes()).decode()+'"'
    return re.sub(r'src="([^"]+)"',replace,body)


def summaries():
    p=pd.read_parquet(DATA/'derived_points.parquet')
    f=pd.read_parquet(TABLES/'selected_window_features.parquet')
    a=pd.read_parquet(TABLES/'all_basalt_16_sample_features.parquet')
    overall=f.groupby(['sensorid','n']).agg(windows=('mean','size'),median_mean=('mean','median'),
        median_variance=('variance','median'),median_std=('std','median'),std_q25=('std',lambda x:x.quantile(.25)),std_q75=('std',lambda x:x.quantile(.75))).reset_index()
    overall.to_csv(TABLES/'overall_window_summary.csv',index=False)
    c=pd.read_parquet(TABLES/'temporal_correlation_blocks.parquet')
    c=c[(c.sensorid.isin(IDS))&(c.lag==1)].groupby('sensorid').rho.agg(median='median',q25=lambda x:x.quantile(.25),q75=lambda x:x.quantile(.75),blocks='count').reset_index()
    c.to_csv(TABLES/'lag1_summary.csv',index=False)
    sensitivity=[]
    for limit in [5,10,20]:
        v=a.assign(candidate=(a['mean']>3000)&(a['std']<=limit)).groupby('sensorid').candidate.mean()
        sensitivity.append({'std_limit_ppm':limit,'channels_with_at_least_10pct_candidates':int((v>=.1).sum()),**{f'fraction_{sid}':v.loc[sid] for sid in IDS}})
    sens=pd.DataFrame(sensitivity);sens.to_csv(TABLES/'descriptive_rule_sensitivity.csv',index=False)
    b=p[p.variableid==9];err=b[b.service].groupby(['timestamp','concentration']).sensorid.nunique().reset_index(name='affected_channels')
    err.to_csv(TABLES/'service_code_events.csv',index=False)
    p[p.sensorid.isin(IDS)].to_parquet(DATA/'selected_points.parquet',index=False)
    rows=[]
    for (sid,n,split),g in f[f.eligible_for_future_split].groupby(['sensorid','n','split']):
        last=None;count=0
        for row in g.sort_values('end').itertuples():
            if last is None or row.start>last:count+=1;last=row.end
        rows.append(dict(sensorid=int(sid),n=int(n),split=split,nonoverlapping_windows=count))
    counts=pd.DataFrame(rows);counts.to_csv(TABLES/'nonoverlapping_window_counts.csv',index=False)
    return overall,c,sens,err,counts


def main():
    REPORTS.mkdir(exist_ok=True);DETAILS.mkdir(exist_ok=True)
    overall,corr,sens,err,counts=summaries()
    inv=pd.read_csv(TABLES/'sensor_inventory.csv');sel=pd.read_csv(TABLES/'selected_sensors.csv')
    summary=json.loads((TABLES/'analysis_summary.json').read_text());acq=json.loads((DATA/'acquisition.json').read_text())
    assert summary['proposal_sha256']==digest(COURSE/'output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.tex')
    gt=json.loads((DATA/'ground_truth_status.json').read_text());assert gt['independent_maintenance_calibration_fault_log_available'] is False
    selected=sel[['sensorid','sensorcode','raw_records','usable_records','usable_coverage','classification']].copy()
    selected['usable_coverage']=(selected.usable_coverage*100).map(lambda x:f'{x:.3f}%')
    selected.columns=['Sensor ID','Название','Записей','Пригодных точек','Полнота','Предварительная категория']
    overall_table=overall[['sensorid','n','windows','median_mean','median_variance','median_std']].copy()
    overall_table.columns=['Sensor ID','n','Окон','Median mean, ppm','Median variance, ppm²','Median std, ppm']
    corr_table=corr.rename(columns={'sensorid':'Sensor ID','median':'Median lag-1 correlation','q25':'Q25','q75':'Q75','blocks':'Блоков'})
    windows=pd.read_csv(TABLES/'window_summary.csv')
    split_table=windows[(windows.sensorid==1004)&(windows.n==16)][['split','windows','eligible_windows']].copy()
    split_table=split_table.merge(counts[(counts.sensorid==1004)&(counts.n==16)][['split','nonoverlapping_windows']],on='split')
    split_table=split_table.set_index('split').loc[['training','calibration','evaluation']].reset_index()
    split_table.columns=['Период','Всего окон n=16','Без пересечения границ и embargo','Из них неперекрывающихся']
    inventory_link='../tables/stage01_2026-10-29/sensor_inventory.csv'
    text=r'''# ECE 639 — Задание № 1
## Подготовка данных, первичный анализ и визуализация

**Statistical Detection of Unreliable CO₂ Sensor Records at Biosphere 2**  
Dimitri Bolt · Отчёт подготовлен 30 октября 2026 года · Stage 1 завершён.

**Главный результат.** Получены и проверены данные за 90 календарных дат: **1 августа — 29 октября 2026 года**, до последней фактической записи **23:41:12 America/Phoenix** на момент запроса. Исследованы 80 каналов метаданных LEO West и связанных LI-COR references; записи есть у 76. Для небольшого исследования выбраны три базальтовых датчика: **1004, 1005, 1020**. Обычная изменчивость и высокое устойчивое плато хорошо различаются, однако высокий аномальный уровень может сопровождаться большой дисперсией. Преимущество будущего LRT над concentration-threshold detector пока не установлено.

**Готовность к Stage 2 — условная.** Численных данных достаточно для простого Gaussian model, симуляций с известными состояниями и описательного сравнения методов на реальных записях. Для независимой оценки вероятностей обнаружения **физических отказов** данных недостаточно: пользователь подтвердил отсутствие журнала обслуживания, калибровок и подтверждённых неисправностей. Все 90 дней уже просмотрены в рамках EDA, поэтому последний отрезок нельзя называть полностью нетронутой подтверждающей выборкой.

## 1. Что было сделано раньше и как работа связана с Proposal

В каталоге ECE 639 найдены утверждённый Proposal в `.tex` и `.pdf`, syllabus, лекции и материалы домашних заданий. До этого задания отдельных исследовательских скриптов, notebooks, графиков и численных результатов ECE 639 по CO₂ не было. В CO2Flux уже были средства получения данных, полный архив LEO West, описания датчиков и другие исследовательские результаты. Они использованы как источник и контекст; расчёты по другим вопросам CO2Flux не повторялись.

Proposal прочитан полностью. Его исследовательский вопрос: можно ли по короткому окну измерений отличать обычное поведение от аномального плато при контроле ложных тревог? **H₀** обозначает ordinary operating regime, **H₁** — plateau-type anomaly. Это гипотезы о статистическом режиме записи; причина возможной неисправности из них не следует.

План Proposal: 3–5 датчиков одного склона; Gaussian parameter estimation, Likelihood-Ratio Test, Neyman–Pearson criterion и ROC analysis; сравнение с простым порогом концентрации; известные состояния в симуляциях и раздельные периоды fitting / calibration / evaluation в реальных данных. Цель будущего этапа: maximize P_D subject to P_FA ≤ α, с вероятностями **на окно наблюдения**. Спектральное расширение необязательно и здесь не использовано.

Syllabus, раздел «Final Project: 40%», требует самостоятельного содержательного применения материала курса, а не только обзора литературы: proposal 5%, progress report 5%, final paper 30%. Итоговая статья примерно 8–12 страниц плюс ссылки и приложения; новый публикационный результат не обязателен. Текущий подробный отчёт с приложениями является результатом задания № 1, а не готовой статьёй или оформленным ограниченным по объёму progress report.

| Материал курса | Связь с исследованием |
| --- | --- |
| Lecture 2 — Gaussian hypothesis testing | Будущие модели H₀/H₁ и LRT |
| Lecture 3 — Neyman–Pearson criterion, ROC curves | Будущая калибровка порога при фиксированном α и оценка ошибок |
| Lecture 4 — Gaussian parameter estimation, composite hypotheses | Уже вычислены mean и variance; Example 3.4 показывает sufficiency среднего и суммы квадратов отклонений при i.i.d. Gaussian model |
| Lecture 6 — Gaussian covariance models | Уже проверена временная зависимость; расширение модели потребуется лишь при необходимости |

Отчёт Prof. Ildar Gabitov служит предварительным свидетельством проблемы и мотивирует поиск плато. Он не заменяет независимую истинную разметку. Заявленные в Proposal сотрудничество с Gabitov и интерес Biosphere 2 сохранены как контекст; новых согласований или сообщений от его имени не делалось.

**Выполнено сейчас:** инвентаризация, актуализация недостающих данных, контроль источников, выбор трёх датчиков, оконные характеристики, оценка временной зависимости, графики и историческая анимация. **Осталось по Proposal:** явная Gaussian model, оценивание её параметров на training, вывод и реализация LRT, выбор α, threshold calibration, сравнение с baseline и ROC на честно определённой проверке. Эти действия относятся к Stage 2 и здесь не выполнялись.

## 2. Источник, актуальность и сохранность данных

Основной источник — SensorDB через существующие компоненты CO2Flux. Полная локальная выгрузка от 2 октября 2026 года покрывала только начало выбранного периода. Поэтому повторно скачивать её не требовалось: использованы **10 существующих Parquet частей**, и отдельно получен недостающий хвост для 53 архивных каналов и данные остальных LI-COR каналов. Дополнительно загружено **153 637 записей**. Итоговая выборка содержит **442 905 записей**: 414 624 GMM222 и 28 281 LI-COR.

| Источник | Variable ID / единицы | Фактическая последняя запись в зафиксированном запросе |
| --- | --- | --- |
| `LEO_WEST.DATAVALUES`, 48 GMM222 | 9 / ppm | 2026-10-29 23:30:02 |
| `LEO_WEST.DATAVALUESLICOR`, 28 каналов с новыми записями | 56 / umol/mol | 2026-10-29 23:41:12 |

Единицы umol/mol численно соответствуют ppm молярной доли; LI-COR и GMM222 при этом не объединялись в один временной ряд. Идентификатор канала — **table + sensorid + variableid**, а не Sensor ID в одиночку. LI-COR channels могут быть линиями мультиплексного анализатора и стандартами, поэтому «80 каналов» не означает 80 независимых физических датчиков в базальте.

`LOCALDATETIME` хранится без смещения часового пояса. **America/Phoenix подтверждён пользователем**; никакого сдвига сохранённых временных меток не выполнялось. Период — 90 календарных дат, а не ровно 2160 завершённых часов; последний день ограничен фактическим концом записи. Выгрузка зафиксирована на момент запроса 29 октября по Phoenix, окончательная подготовка отчёта выполнена 30 октября; автоматического расширения периода на новый день не было.

Количество собранных записей каждого активного канала совпало с read-only COUNT в SensorDB для тех же временных границ. Все использованные архивные части проверены по SHA-256. Это проверка полноты сборки и неизменности **локального архива**, но не доказательство отсутствия более поздних исправлений старых значений в самой базе: данные октября добавлены к архиву от 2 октября, а не прочитаны из единого исторического Oracle SCN snapshot.

Исходные Decimal значения, служебные коды и исходные временные метки сохранены. Float64 используется только в производных расчётах. Proposal и исходные файлы CO2Flux не изменялись. Начальные исследовательские таблицы этого задания и два первоначальных макета рисунков сохранены в `drafts/`; текущая версия исправляет описание 1020 и проверяет выбор каналов только по training.

Точные пути, SQL, границы и контрольные суммы: [acquisition.json](../data/stage01_2026-10-29/acquisition.json), [подробные методы и воспроизводимость](../details/01_methods_and_provenance.md). Полный архив и скрипты источника перечислены в конце отчёта.

## 3. Инвентаризация и выбор датчиков

Найдено **48 GMM222** и **32 LI-COR канала**, включая четыре газовых стандарта. Среди последних 26 атмосферных/потоковых каналов и два стандарта имеют новые записи. Для 1299 последняя запись — 14 августа 2024 года, 10:08:31; у 1304, 1305, 1309 запись CO₂ в проверенной таблице не найдена. Отсутствие записи не доказывает, что физический прибор когда-либо был установлен и затем отказал.

Во всех 48 базальтовых рядах — **8638 записей**, из них **8632 пригодных численных измерения** при ожидаемых 8639 временных позициях. Median cadence — 900 s, или 15 min. Один отсутствующий временной слот: **8 октября, 10:15**. Шесть записей −9999 появились одновременно у всех 48 каналов: 12, 19 и 26 августа в 09:30; 16 и 30 сентября в 09:30; 17 октября в 02:30 (секундные отклонения сохранены в таблицах). Это согласованный по времени эпизод, а не 48 независимых подтверждений отказа; его причина неизвестна.

Доля отсутствующих временных позиций — 0,0116%; служебных записей — 0,0695% от полученных строк. Null, конфликтующих и повторных временных меток в этих базальтовых рядах не найдено. Полнота пригодных измерений — **99,919%**. У атмосферных LI-COR median cadence около 2 h; стандарты записываются примерно через 20 h. Их полнота оценена по медианному шагу, а не по подтверждённому расписанию работы. Два неположительных показания Standard B исключены из численного анализа по общему правилу, но не названы доказанными ошибками калибровки.

### Выбранные три датчика

{{SELECTED}}

У всех трёх один период: 2026-08-01 — 2026-10-29 23:30:02 America/Phoenix. Их положение по Oracle: 1004 — X=1 m, Y=18 m, BOXZ=0,05 m; 1005 — X=4 m, Y=18 m, BOXZ=0,05 m; 1020 — X=1 m, Y=18 m, BOXZ=0,20 m. BOXZ передан как в источнике; в CO2Flux глубина относительно поверхности представляется отрицательной координатой, что здесь не смешивается с исходной системой Oracle.

Выбор сделан по первым 45 календарным датам: 1004 — выраженная обычная изменчивость; 1005 — устойчивое плато около 5000 ppm; 1020 — высокий уровень с наиболее выраженной локальной изменчивостью среди подходящих высоких рядов. Последующие периоды не использовались в правилах выбора; сами правила разработаны в ходе текущего EDA, а не предварительно зарегистрированы.

У **1004** наблюдаются колебания и более медленные изменения уровня. У **1005** постоянно передаются близкие значения около 5000 ppm: это не потеря связи. У **1020** преобладает уровень около 7020 ppm с редкими большими отклонениями; все пригодные значения выше 3000 ppm. Изменение его оконной дисперсии не означает перехода к обычному режиму. Убедительного современного примера регулярного «оживания» или прерывистой передачи среди выбранных рядов не найдено; категории не заполнялись искусственно.

### Предварительные категории

Для описательного аудита использовано простое правило: high plateau candidate — 16-точечное окно с mean > 3000 ppm и std ≤ 10 ppm; sensor category «Suspected plateau» — такие окна занимают не менее 10%. Порог 3000 ppm мотивирован аудитом, а ограничения std и доли окон — рабочий выбор этого EDA, **без заданного P_FA**. Остальные правила перечислены в приложении.

Результат среди 48 GMM222: **37 Suspected plateau**, **11 Statistically normal**. Здесь «Statistically normal» — условное название предварительной категории обычной изменчивости; это не результат normality test и не сертификат исправности. 28 активных LI-COR оставлены **Inconclusive** относительно плато: базальтовый критерий не переносился на атмосферные линии и стандарты. Четыре канала — **No recent data**. Категория **Intermittent measurements** по принятой границе полноты 80% ни одному каналу не присвоена.

При изменении std-порога с 10 до 5 ppm число базальтовых «Suspected plateau» уменьшается с 37 до 35; при 20 ppm остаётся 37. Значит, даже число категорий зависит от описательного соглашения. Это не оценка количества сломанных приборов. Полные названия, координаты, свежесть, количества, доли пропусков, служебных значений и категории всех 80 каналов: [sensor_inventory.csv](../tables/stage01_2026-10-29/sensor_inventory.csv) и [читаемая таблица](sensor_inventory.html).

![Figure 1. Sensor availability](../figures/01_sensor_availability.png)

![Figure 2. CO₂ concentration time series](../figures/02_selected_time_series.png)

## 4. Оконные характеристики и временная зависимость

Использованы следующие статистики; дисперсия имеет делитель **n**, как в задании:

$$\bar C=\frac1n\sum_{i=1}^n C_i,\qquad s^2=\frac1n\sum_{i=1}^n(C_i-\bar C)^2,\qquad s=\sqrt{s^2}.$$

Окна 4, 8 и 16 измерений соответствуют **номинальным** длительностям 1, 2 и 4 h при шаге 15 min. Между первой и последней точкой фактически 45, 105 и 225 min, с небольшим секундным jitter. Обе длительности сохранены в таблицах. Оконные характеристики привязаны ко времени последней точки.

Служебные коды ≤ −9999, nonfinite и неположительные концентрации исключаются из статистик и разрывают ряд. Дубли с одинаковым значением были бы схлопнуты только в производной копии; конфликтующие дубли разрывают ряд. Разрывом также считается шаг вне [0,5; 1,5] медианного интервала. **Нет interpolation, forward fill, zero fill или удаления промежутков времени.** Положительные высокие плато сохранены без отсечения. Статистики считаются только внутри непрерывных пригодных сегментов.

### Сводка по всем 90 календарным датам

{{OVERALL}}

В таблице приведены **медианы отдельных оконных mean, variance и std**. Это не mean/variance всего 90-дневного ряда. Окна сдвигаются на одну точку и сильно перекрываются; их количество не является количеством независимых экспериментов.

Для n=16 обычный ряд 1004 имеет median std **15,71 ppm**, устойчивое плато 1005 — **3,46 ppm**, а высокий ряд 1020 с выбросами — **49,19 ppm**. При n=4 у 1020 median std всего **4,99 ppm**: короткие окна чаще не захватывают выброс. Следовательно, критерий «любой плохой ряд должен иметь малую variance» для этих данных слишком узок. Вариативность зависит и от размера окна, и от наличия перехода/выброса внутри него.

![Figure 3. Ordinary variability vs. suspected plateau](../figures/03_ordinary_vs_plateau.png)

Верхние панели показывают абсолютные значения с собственными шкалами; нижние — отклонения от среднего за выбранные сутки на одной шкале. Данные реальные, 20 августа 2026 года; сгенерированных сигналов здесь нет.

![Figure 4. Moving-window mean](../figures/04_moving_mean.png)

![Figure 5. Moving-window standard deviation](../figures/05_moving_std.png)

![Figure 7. Moving-window variance](../figures/07_moving_variance.png)

Для видимости отдельных окон Figure 4/5/7 показывают 20–22 августа из training; полные ряды характеристик за все 90 дней сохранены в `selected_window_features.parquet`. Все размеры окна используют одинаковые правила пригодности. Никакого настроенного порога статистического решения на этих рисунках нет.

### Пространство признаков и распределения

![Figure 6. Statistical feature space](../figures/06_statistical_feature_space.png)

Цвет обозначает Sensor ID, а не подтверждённый физический статус. Для отображения взято каждое четвёртое окно; все расчёты используют полный набор. Ось std логарифмическая. Три группы далеко разделены по mean: около 580, 5000 и 7000 ppm. По std высокий 1020 перекрывается с другими режимами. Поэтому визуальное разделение не доказывает выигрыш LRT: на выбранных примерах concentration threshold уже имеет очевидную информацию об уровне. Сравнение ошибок пока не выполнялось, ground truth отсутствует.

![Figure 10. Distributions of local variability](../figures/10_window_std_distributions.png)

Гистограммы показывают долю перекрывающихся 16-точечных окон в логарифмических интервалах std. Особенно широкое распределение у 1020 указывает, что одна простая Gaussian model может плохо описывать все его режимы. Gaussianity ни измерений, ни признаков пока не подтверждена. Оценка mean/variance сама по себе такого подтверждения не даёт.

### Temporal correlation

Pearson lag-1 correlation оценена внутри неперекрывающихся непрерывных блоков до 96 точек (номинально сутки), минимум 32 точки; короткие остатки не использованы. Для каждого датчика получен 91 блок. Общая корреляция всего нестационарного 90-дневного ряда вместо этого не использовалась.

{{CORR}}

![Figure 8. Temporal dependence](../figures/08_temporal_correlation.png)

У 1004 соседние измерения заметно зависимы (median lag-1 ≈ 0,61), и зависимость сохраняется на больших лагах. У 1005 и 1020 медиана ближе к нулю; это не доказательство независимости или Gaussianity. Закрашенная область — межквартильный диапазон корреляции между блоками, **не confidence interval**.

Таким образом, i.i.d. Gaussian model допустима только как явно обозначенная исходная модель, чьи ограничения предстоит проверить. Для сохранения небольшого масштаба следующий этап можно начать с неё и блочной проверки, а covariance model из Lecture 6 добавлять только при конкретной необходимости.

## 5. Реальный исторический переход и анимация

Дополнительно извлечён из уже существующего проверенного архива датчик **1006, 18 июня 2021 года, 00:00–18:00**. В 06:30:01 он показывает **506,997442 ppm**, а в 06:45:00 — **5003,706741 ppm**; далее виден высокий устойчивый уровень. Это реальная смена режима записи, но её физическая причина без внешних свидетельств неизвестна.

![Figure 11. Historical transition](../figures/11_historical_transition.png)

Когда 16-точечное окно пересекает переход, mean постепенно увеличивается, а std сначала резко растёт; лишь после полного перехода окна на плато std уменьшается. Это ещё одна причина не отождествлять плато с малой variance в любом пересекающем его окне.

[Анимация MP4](../animations/moving_window_1006.mp4) · [Анимация GIF](../animations/moving_window_1006.gif).

![Moving observation window and statistical features](../animations/moving_window_1006.gif)

Исторический пример **не включён** в 90-дневные статистики, не используется как независимая истинная разметка и не участвует в перспективном train/calibration/evaluation split. Он пригоден как иллюстрация для будущей статьи и презентации.

## 6. Разделение данных и готовность к Stage 2

Предложено хронологическое разделение: **training — 1 августа–14 сентября (45 дат); threshold calibration — 15 сентября–6 октября (22 даты); evaluation — 7–29 октября (23 даты, последняя неполная)**. Окна, пересекающие границы, исключены из будущего split. Дополнительно начало окна должно отстоять минимум на 4 h от начала calibration/evaluation. Названия периодов сейчас обозначают резервирование данных, а не уже выполненное обучение или настройку детектора.

Для каждого из трёх датчиков при n=16:

{{SPLITS}}

Неперекрывающиеся окна получены последовательным выбором следующего окна после конца предыдущего; и они тоже не становятся автоматически независимыми из-за медленных изменений ряда. Embargo 4 h предотвращает пересечение используемых наблюдений у границ, но не гарантирует исчезновения более долгой зависимости.

В каждом периоде есть представители трёх выбранных рядов, так что численного материала для учебного сравнения достаточно. Однако 1004 и 1005 всё время представляют разные уровни разных приборов, а не подтверждённые H₀/H₁ одного датчика. Результат может отражать идентичность датчика и его положение. Передача полученного правила новым датчикам пока не проверялась.

**Что можно делать на следующем этапе:** после проверки этого отчёта зафиксировать определение статистической аномалии и простой Gaussian model, оценить параметры только на training, калибровать порог только на calibration, сравнить с concentration threshold; в симуляциях проверять P_D и P_FA относительно известных модельных состояний. На реальных данных следует явно называть результаты согласованностью с предварительными статистическими категориями, если иной разметки нет.

**Чего пока нельзя утверждать:** достижение заданного P_FA для реальных физических отказов, превосходство LRT, доказанную неисправность 37 датчиков или независимость последнего отрезка как совершенно нетронутого теста. Все 90 дней уже участвовали в EDA; исправление выбора каналов на training-only уменьшает алгоритмическую утечку, но не отменяет этого просмотра. Для подтверждающей оценки нужно заранее заморозить протокол и затем получить новый, ещё не просмотренный период либо отдельные исторические эпизоды, заранее отложенные от разработки.

**Дополнительные данные.** Независимого журнала обслуживания/калибровки/неисправностей нет — это подтверждено пользователем. Заново требовать несуществующий журнал для завершения Stage 1 не требуется. Новые исторические переходы нужны прежде всего для нетривиального сравнения алгоритмов: в последних 90 днях выбранные уровни слишком далеко разделены, а подтверждённых переключений исправный/неисправный нет. Пример 1006 показывает доступность реального перехода, но одного эпизода недостаточно для надёжных частот ошибок.

**Ответ о готовности:** да — к небольшому исследованию Gaussian LRT как модельного детектора статистических аномалий, с честными ограничениями и сравнимым baseline; нет — к заявлению о валидированном детекторе физических отказов с независимо измеренными P_D/P_FA на этих данных. Отсутствие журнала не мешает проекту курса, если этот предел выводов явно сохранён.

![Figure 9. Conceptual workflow](../figures/09_conceptual_workflow.png)

## 7. Материалы и проверки

Созданы **11 статических рисунков**, каждый в **PNG 300 dpi и SVG**, и одна реальная анимация в **GIF и MP4**. Схема помечает Hypothesis test и Decision как будущий Stage 2. ROC-кривых и вымышленных показателей качества нет.

{{MANIFEST}}

Все изображения воспроизводит [stage01_figures.py](../scripts/stage01_figures.py); данные/назначение каждого рисунка сохранены также в [illustration_manifest.csv](../tables/stage01_2026-10-29/illustration_manifest.csv). Расчёты — [stage01_analysis.py](../scripts/stage01_analysis.py). Краткое представление результатов — [01_data_preparation.ipynb](../01_data_preparation.ipynb); дополнительные определения и технические инструкции — [01_methods_and_provenance.md](../details/01_methods_and_provenance.md).

Проверено: совпадение чисел строк с SensorDB; SHA-256 использованных исходных частей; отсутствие повторяющихся table/VALUEID; шесть тестов на делитель дисперсии, разрывы, служебные значения, дубли, границы split и сохранение высоких плато; неизменность Proposal. Рисунки визуально проверены. Эти проверки подтверждают корректность реализации заявленных операций, а не физическую достоверность датчиков.

## 8. Точные источники

{{SOURCES}}

Прочие сохранённые результаты: [сводка окон](../tables/stage01_2026-10-29/window_summary.csv), [сводка корреляций](../tables/stage01_2026-10-29/correlation_summary.csv), [сверка строк с базой](../tables/stage01_2026-10-29/source_count_checks.csv), [события −9999](../tables/stage01_2026-10-29/service_code_events.csv), [чувствительность описательного правила](../tables/stage01_2026-10-29/descriptive_rule_sensitivity.csv), [происхождение исторического примера](../data/stage01_2026-10-29/historical_1006_provenance.json).

**Stage 1 завершён. Дальнейшие исследования остановлены до проверки этого отчёта в web-чате ECE 639.**
'''
    manifest=pd.read_csv(TABLES/'illustration_manifest.csv')
    mrows=[]
    for r in manifest.itertuples():
        if r.file.startswith('moving'):
            link='[GIF](../animations/moving_window_1006.gif) / [MP4](../animations/moving_window_1006.mp4)'
        else:link=f'[PNG](../figures/{r.file}.png) / [SVG](../figures/{r.file}.svg)'
        mrows.append([r.title,link,r.data,r.future_use])
    sourcelist=[COURSE/'output/pdf/ECE_639_Project_Proposal_CO2_Dimitri_Bolt.tex',COURSE/'ECE_639_syllabus.pdf',
        *[COURSE/f'ECE_639_lecture{x}.pdf' for x in [2,3,4,6]],
        REPO/'Project_description/Papers/LEO_CO2_sensor_audit_2026-06-30.pdf',
        *[REPO/x for x in ['Project_description/sensorDB/Row_data/README.md','Sensors_Description/workflow_memory.md',
        'Project_description/sensorDB/co2_refresh.py','Project_description/sensorDB/basalt_co2_series.py','Project_description/sensorDB/sensorDB.py','scripts/update_co2_sheet.py']]]
    for p in sourcelist:assert p.is_file(),f'Missing required source: {p}'
    sources='\n\n'.join('- `'+str(p)+'`' for p in sourcelist)+'\n\nПолный архив: `'+acq['archive']+'`. Файл аудита Gabitov назван `...2026-06-30.pdf`, но на титуле отчёта указано **September 14, 2026**; именно эта дата использована в Proposal. Старый путь `/home/dimitri/Documents/Bio2Projects/CO2/LEO_CO2_sensor_audit_2026-06-30.pdf` сейчас не существует. Документ с точным указанным именем найден в `CO2Flux/Project_description/Papers/`; его автор, полное название и дата совпадают с Reference [1] в Proposal. Текст прочитан по этому фактическому пути, он и его SHA-256 зафиксированы как источник.'
    text=text.replace('{{SELECTED}}',mdtable(selected)).replace('{{OVERALL}}',mdtable(overall_table)).replace('{{CORR}}',mdtable(corr_table)).replace('{{SPLITS}}',mdtable(split_table)).replace('{{MANIFEST}}',mdtable(pd.DataFrame(mrows,columns=['Иллюстрация','Файлы','Данные','Будущее применение']))).replace('{{SOURCES}}',sources)
    report=REPORTS/'stage01_report_ru.md';report.write_text(text)
    # HTML has self-contained figures and a native MathML formula: no network.
    htmltext=re.sub(r'\$\$.*?\$\$', '<div class="math">C̄ = (1/n) Σᵢ Cᵢ &nbsp;&nbsp; s² = (1/n) Σᵢ (Cᵢ − C̄)² &nbsp;&nbsp; s = √s²</div>',text,flags=re.S)
    body=markdown.markdown(htmltext,extensions=['tables','fenced_code'])
    body=embed_images(body,REPORTS)
    # Include the complete inventory and method appendix inside portable HTML.
    fullcols=['sensorid','sensorcode','source_role','x','y','z','last_datetime','raw_records','usable_records','typical_interval_minutes','missing_fraction_est','service_fraction','null_fraction','classification']
    itable=inv[fullcols].fillna('—').to_html(index=False,escape=True,border=0)
    inventoryhtml=html_document('LEO West — full channel inventory','<h1>Инвентаризация 80 каналов</h1><p>America/Phoenix. Координаты X/Y/BOXZ — как в Oracle. Доли пропусков LI-COR приблизительные.</p>'+itable)
    (REPORTS/'sensor_inventory.html').write_text(inventoryhtml)
    details=r'''# Stage 1 — определения, источники и воспроизводимость

Основной отчёт: [stage01_report_ru.md](../reports/stage01_report_ru.md).

## Получение данных

`stage01_source_probe.py` использует read-only запросы через существующий CO2Flux Oracle adapter. Данные доступа читаются тем же адаптером из локального окружения; пароли не включены в результаты. Свежесть сначала проверялась по записям с 1 октября 2026 года; для неактивных LI-COR отдельно проверен исторический MAX. `stage01_acquire.py` сохраняет снимок инвентаризации, точный SQL, параметры и контрольные суммы; повторно использует подходящие части архива и получает только недостающее.

Самый ранний пробный полный GROUP BY истории базы превысил ограничение времени; ограниченный свежим периодом запрос и адресные проверки завершились успешно. Диагностический файл ранней неудачи сохранён, но не означает незавершённость итоговой выгрузки. `acquisition.json` имеет status=complete. Первый сетевой запуск из ограниченной среды не установил соединение; последующее разрешённое read-only соединение с существующей конфигурацией успешно использовано. Никаких UPDATE/INSERT/DELETE в SensorDB не выполнялось.

Актуальность относится к замороженному снимку 29 октября; повторный сетевой запрос после смены календарной даты не нужен для воспроизведения этого исследования. При новом периоде создаётся новая версия выходного каталога. Исходные Parquet сохраняют Decimal; при чтении используется каждый файл отдельно, чтобы не смешать разные decimal scales автоматически.

## Подготовка временных рядов

Временные метки сортируются по timestamp, VALUEID. При повторе времени одинаковое значение берётся один раз в производной копии; конфликт делает время непригодным. В текущих GMM222 дублей нет. Пропуск, служебное значение ≤ −9999, nonfinite, неположительная концентрация или шаг вне [0,5; 1,5] median cadence разрывают пригодный сегмент. Статистики не перескакивают этот разрыв. Высокие положительные значения не отсекаются.

Полнота GMM222 считается на 15-минутной сетке: секунды округляются только для этой диагностики. Статистики используют исходные значения и времена. Ожидается 8639 слотов между 1 августа 00:00 и 29 октября 23:30, потому что конец периода 23:41:12. 8638 строк = 8632 пригодных + 6 служебных. Последний полный слот 23:45 в знаменатель не включён. Для LI-COR используются приблизительные row-count/median-cadence оценки; нерегулярное переключение и фаза расписания могут менять их интерпретацию. Доли service/null рассчитаны от полученных строк, missing_fraction — от ожидаемого количества.

## Описательные категории, не оценка эффективности детектора

Приоритет: (1) 0 строк → No recent data; (2) usable coverage < 0,80 → Intermittent measurements; (3) не менее 10% пригодных 16-точечных окон имеют mean > 3000 ppm и std ≤ 10 ppm → Suspected plateau; (4) usable coverage ≥ 0,90, median std > 2 ppm, доля точек >3000 ppm < 0,01, доля окон std ≤1 ppm < 0,05 → Statistically normal; (5) остальное → Inconclusive. Эти численные границы задают только текущие описательные категории и не калиброваны на α. Для активных LI-COR правила плато не применяются: категория Inconclusive, пока не задана подходящая модель этих каналов.

Выбор трёх GMM222 использует training: среди обычных кандидатов максимальная median std → 1004; среди устойчивых высоких плато training median level ближайший к 5000 ppm → 1005; кандидатов с существенными долями и обычных, и высоких уровней не найдено, поэтому выбран высокий ряд с максимальной training median std → 1020. Резервные ветви выбора low-variability / dropout в сохранённом скрипте не сработали. Причина отсутствия разметки: пользователь подтвердил, что независимого журнала нет (`ground_truth_status.json`).

## Окна и зависимости

Для n=4,8,16 используются все последовательные окна каждого пригодного сегмента. Mean и variance вычислены непосредственно по значениям; ddof=0, std=sqrt(variance). Это определение совпадает с заданием и Gaussian MLE при i.i.d. модели, но без её проверки остаётся описательной статистикой. Таблица `selected_window_features.parquet` содержит start/end, nominal duration, actual sampled span, segment, split, same_partition, embargo и eligible_for_future_split.

Блоковая корреляция: блоки до 96 точек внутри сегмента, без перекрытия; хвосты короче 32 не используются. В каждом блоке Pearson corr(C[t], C[t+lag]), lag=1…12. Медиана и IQR по блокам не являются оценкой независимости и не заменяют доверительные интервалы.

Training заканчивается перед 15 сентября; calibration — перед 7 октября. Все наблюдения окна должны лежать в одной части. Для calibration/evaluation начало окна должно быть не раньше boundary+4 h. Дополнительный последовательный выбор неперекрывающихся окон выполнен только для подсчёта, без обучения и проверки качества. Независимая оценка на физической разметке невозможна без такой разметки; просмотренный EDA отрезок нельзя объявлять нетронутым holdout.

## Историческая иллюстрация

Sensor 1006, June 18, 2021, 00:00–18:00; источник — те же проверенные архивные таблицы LEO_WEST.DATAVALUES, variableid 9. SHA-256 частей и границы записаны в `historical_1006_provenance.json`. Анимация использует исходные измерения и последовательные 16-точечные окна. Она не содержит классификатора и не добавляет этот эпизод к основному split.

## Воспроизведение

Проверенное окружение: Python {{PYTHON}}, NumPy {{NUMPY}}, pandas {{PANDAS}}, PyArrow, Matplotlib, Pillow; ffmpeg для MP4. Нужен Python пакет `markdown` для HTML. Для полной повторной обработки должны быть доступны исходные локальные пути из acquisition.json. Полный исходный CO2Flux архив в переносимый пакет не включён; для просмотра отчёта он не нужен.

Из каталога `output/ece639_co2/`:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 scripts/test_stage01.py
PYTHONDONTWRITEBYTECODE=1 python3 scripts/stage01_analysis.py
MPLCONFIGDIR=/tmp/ece639-mpl PYTHONDONTWRITEBYTECODE=1 python3 scripts/stage01_figures.py
PYTHONDONTWRITEBYTECODE=1 python3 scripts/stage01_report.py
```

Эти команды воспроизводят производные файлы текущей версии и могут перезаписать её результаты. Для нового исследования сначала используйте отдельную копию/версию каталога и сохраните старые результаты. Повторная загрузка `source_probe/acquire` для воспроизведения не требуется. Внешние пути нужны только для полного пересчёта и извлечения исторического сырья. В переносимый пакет включены `selected_points.parquet`, все оконные признаки выбранных датчиков и исторические точки/окна; они позволяют независимо проверить арифметику и смотреть результаты без SensorDB.

## Проверки и сохранность

Шесть unittest проверяют: точный результат mean/variance с ddof=0 и длительность окна; барьер invalid/service; отсутствие соединения через временной пропуск; одинаковые/конфликтующие дубли; пересечение границ и embargo; сохранение высоких плато. Проверки выполнены успешно. Кроме того, проверены все COUNT, ключи table/VALUEID и SHA-256 источников. `source_document_checksums.json` фиксирует документы и основные скрипты; `artifact_checksums.json` — готовые результаты. Исходный Proposal сравнивается с SHA-256, записанным при первом численном анализе.

Начальные результаты сохранены в `drafts/initial_audit_before_behavior_review/`: описание 1020 исправлено с ошибочного «Intermittent plateau» на «High plateau with intermittent excursions»; training-only selection теперь использует именно training median. Предыдущие таблицы не удалялись. В `drafts/initial_figure_layout/` сохранены первоначальные макеты Figure 3 и 9 до исправления общего масштаба и стрелок.
'''
    for key in ['python','numpy','pandas']:details=details.replace('{{'+key.upper()+'}}',summary[key])
    (DETAILS/'01_methods_and_provenance.md').write_text(details)
    body+='<h2 id="full-inventory">Приложение A. Полная инвентаризация</h2>'+itable
    body+='<h2 id="methods">Приложение B. Методы и воспроизводимость</h2>'+markdown.markdown(details,extensions=['tables','fenced_code'])
    body=body.replace('href="sensor_inventory.html"','href="#full-inventory"').replace('href="../details/01_methods_and_provenance.md"','href="#methods"')
    (REPORTS/'stage01_report_ru.html').write_text(html_document('ECE 639 — CO₂ Stage 1',body))
    README=r'''# ECE 639 — CO₂ sensor records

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
'''
    (ROOT/'README.md').write_text(README)
    cells=[]
    def md(s):cells.append({'cell_type':'markdown','metadata':{},'source':s.splitlines(keepends=True)})
    md('# 01. Подготовка данных и предварительный статистический эксперимент\n\n[Навигация](README.md) · [Полный отчёт](reports/stage01_report_ru.md) · [Методы](details/01_methods_and_provenance.md)\n\n**Stage 1 завершён.** 1 августа–29 октября 2026, America/Phoenix. 442 905 измерений; 48 GMM222 и 32 LI-COR metadata channels. Численные данные доступны; независимого журнала физических отказов нет.')
    md('## 1. Вопрос и метод\n\nКороткие окна: n=4,8,16; nominal duration 1,2,4 h.\n\n$$\\bar C=\\frac1n\\sum C_i,\\qquad s^2=\\frac1n\\sum(C_i-\\bar C)^2.$$\n\nGap-safe segments; variance ddof=0. Lecture 4, Example 3.4 мотивирует mean и variance как достаточные статистики при i.i.d. Gaussian model; временная независимость должна быть проверена. LRT на этом этапе не реализован.')
    md('## 2. Выбранные данные\n\n'+mdtable(selected)+'\n\n![Time series](figures/02_selected_time_series.png)')
    md('## 3. Оконные характеристики\n\n'+mdtable(overall_table)+'\n\n![Feature space](figures/06_statistical_feature_space.png)\n\n1005 имеет малую std, но у высокого 1020 выбросы резко увеличивают её. Уровни mean далеко разделены, поэтому выигрыш LRT над concentration threshold пока не установлен. Цвет обозначает датчик, а не физическую исправность.')
    md('## 4. Temporal dependence\n\n'+mdtable(corr_table)+'\n\n![Correlation](figures/08_temporal_correlation.png)\n\nУ 1004 median lag-1 около 0,61. Неперекрывающиеся блоки и окна не гарантируют независимости.')
    md('## 5. Исторический переход\n\n![Historical transition](figures/11_historical_transition.png)\n\n[Анимация](animations/moving_window_1006.mp4): 1006, June 18, 2021. Переход виден в реальных данных; причина неизвестна. Исторический эпизод не добавлен к 90-дневному split.')
    md('## 6. Ограничения и следующий этап\n\n'+mdtable(split_table)+'\n\nСуществуют training/calibration/evaluation периоды, но все 90 дней уже просмотрены в EDA. Последний период годится для заранее фиксируемого exploratory benchmark, а новый непросмотренный период нужен для подтверждающей оценки. Журнала неисправностей нет: физические P_D/P_FA оценить нельзя. Допустим небольшой Gaussian model и симуляции с известными состояниями, с описательным сравнением реальных аномалий.\n\n**Stage 2 не начат; результаты ожидают проверки.**')
    dump(ROOT/'01_data_preparation.ipynb',dict(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},'language_info':{'name':'python','version':summary['python']}},nbformat=4,nbformat_minor=4))
    dump(DATA/'source_document_checksums.json',[dict(path=str(p),sha256=digest(p)) for p in sourcelist])
    artifactpaths=[p for sub in ['reports','details','figures','animations','scripts','tables'] for p in (ROOT/sub).rglob('*') if p.is_file()]
    artifactpaths += [ROOT/'README.md',ROOT/'01_data_preparation.ipynb']
    dump(ROOT/'artifact_checksums.json',{str(p.relative_to(ROOT)):digest(p) for p in sorted(artifactpaths)})
    # Portable review includes selected data, provenance, all tables and media.
    # Full raw source archives and drafts remain local and are not duplicated.
    with zipfile.ZipFile(ROOT/'ECE639_CO2_Stage1_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        paths=artifactpaths+[ROOT/'artifact_checksums.json']
        for p in DATA.iterdir():
            if p.suffix=='.json' and 'failure' not in p.name:paths.append(p)
        paths += [DATA/'selected_points.parquet',DATA/'historical_1006_2021-06-18_raw.parquet']
        for p in sorted(set(paths)):z.write(p,p.relative_to(ROOT))
    print('Report, HTML, notebook, manifest and review ZIP ready.',flush=True)


if __name__=='__main__':main()
