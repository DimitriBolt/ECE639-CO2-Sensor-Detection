# Gaussian LRT — полный вывод

[Отчёт Stage 2](../reports/stage02_report_ru.md)

## 2. Математический вывод Gaussian LRT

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
