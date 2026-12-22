# svixr

## English Version

### 1. Overview

`svixr` is an R package for computing option-implied lower-bound volatility / variance measures from option cross-sections. The current package supports:

- `SVIX`
- `LVIX`
- `VIX`-style measure

The workflow is:

1. Group the option panel by `id-date-days`.
2. Interpolate implied volatility against `mnes = K / S` using a monotone spline.
3. Reprice OTM options under standardized spot `S0 = 1` with Black-Scholes.
4. Numerically integrate on a fixed moneyness grid.

Implementation layers:

- R handles data preparation, filtering, grouping, and reshaping.
- C++/Rcpp handles interpolation, pricing, and numerical integration.

#### Bug fixes (2026-12-22)

**Recalculate earlier results if you processed multiple groups together or used a prior date’s rate curve.** Both fixes can change SVIX, LVIX, and VIX.

- **IV extrapolation.** Merging rates could reorder quotes and cause the wrong IV to be used in either tail. Each group now uses the IV at its lowest and highest moneyness. For tied strikes, the default keeps the first input quote. With `drop_duplicate_mnes = FALSE`, interpolation and extrapolation both use the mean IV at that strike.
- **Rate matching.** If the trade date is missing, the calculation now selects the latest prior curve regardless of row order and uses an exact maturity match before interpolating. An existing `option_data$rate` no longer conflicts with the rate from `zerodata`.
- **Output.** Groups with fewer than four distinct strikes after filtering now retain their keys with `NA` measures. If no quotes pass the filter, the result is a zero-row data frame that can still be reshaped. IDs retain their original values and types.
- **Input checks and pricing.** Invalid versions, grids, filters, maturities and volatility inputs now raise errors. Zero volatility is priced using the discounted payoff to avoid division by zero.

### 2. Measures

Let:

- `K` be standardized strike, i.e. `K / S`
- `Q(K)` be the OTM option price
- `r` be the zero-coupon rate
- `T` be time to maturity in years
- `DeltaK` be the discrete strike increment on the integration grid

The package computes:

```text
SVIX       = 2 * exp(rT) / T * sum(DeltaK * Q(K))
LVIX       =     exp(rT) / T * sum(DeltaK * Q(K) / K)
VIX-style  = 2 * exp(rT) / T * sum(DeltaK * Q(K) / K^2)
```

where:

- OTM puts are used when `K < 1`
- OTM calls are used when `K >= 1`

### 3. Literature

#### 3.1 SVIX

The main theoretical source for `SVIX` is:

- Martin, Ian (2017), *What Is the Expected Return on the Market?*, *Quarterly Journal of Economics*, 132(1), 367-433.  
  DOI: <https://doi.org/10.1093/qje/qjw034>

#### 3.2 Stock-level option-implied variance background

For stock-level expected-return applications, the most relevant reference is:

- Martin, Ian W. R. and Christian Wagner (2019), *What Is the Expected Return on a Stock?*, *Journal of Finance*, 74(4), 1887-1929.  
  DOI: <https://doi.org/10.1111/jofi.12778>

#### 3.3 LVIX

In this package, `LVIX` is the `1 / K`-weighted integral of OTM option prices. The closest theoretical and empirical background is:

- Gao, Can and Ian W. R. Martin (2021), *Volatility, Valuation Ratios, and Bubbles: An Empirical Measure of Market Sentiment*, *Journal of Finance*, 76(6), 3211-3254.  
  DOI: <https://doi.org/10.1111/jofi.13068>

#### 3.4 VIX-style measure

The `VIX` column in this package is a research-style single-maturity measure using the `Q(K) / K^2` kernel. It is related in spirit to the Cboe VIX weighting structure, but it is **not** a full replication of the official 30-day Cboe VIX methodology.

Official background:

- Cboe VIX overview: <https://www.cboe.com/products/vix-index-volatility>

### 4. Public Code And Data Sources Consulted

During development, validation, and packaging, the public code and data sources consulted can be grouped as follows.

#### 4.1 Public papers and article pages

- Ian Martin (2017) and its public supplementary/data note, especially the documentation associated with files such as `SVIX2.xls`, `epbound.xls`, and `crashprob.xls`.  
  Public note: <https://personal.lse.ac.uk/martiniw/WIERdata.pdf>

- Martin and Wagner (2019) public article / replication-style materials.  
  Public article page: <https://researchonline.lse.ac.uk/90158/>

- Gao and Martin (2021) public article pages.  
  DOI page: <https://doi.org/10.1111/jofi.13068>  
  Public article page: <https://researchonline.lse.ac.uk/108598/>  
  Journal of Finance issue page: <https://afajof.org/issue/volume-76-issue-6/>

#### 4.2 Public academic code websites

- Grigory Vilkov's public code/data page, which lists option-implied moments resources.  
  <https://www.vilkov.net/data-code.html>

- The public `qmoms` Python package for option-implied moments.  
  <https://github.com/vilkovgr/qmoms>

#### 4.3 Packaged examples and tests

- The distributed package does not ship empirical research slices from proprietary databases.
- The README examples and `testthat` tests use simulated data designed to illustrate the required input structure rather than to provide an empirical benchmark dataset.

### 5. Implementation Basis

This package is an independent R + Rcpp implementation. It does not wrap an external pricing library and it is not a thin interface around another public software package. Instead, it follows the standard workflow commonly used in research implementations of option-implied moments:

1. interpolate implied volatility in `mnes` space,
2. reprice OTM options under Black-Scholes at standardized spot,
3. integrate numerically on a fixed geometric grid.

Interpolation uses:

- `stats::splinefun(..., method = "monoH.FC")`

From a user perspective, this is best understood as a native research-oriented implementation.

### 6. Package Structure

Main files:

```text
svixr/
|-- DESCRIPTION
|-- NAMESPACE
|-- R/
|   |-- SVIX_cal.R
|   |-- SVIX_reshape.R
|   `-- RcppExports.R
|-- src/
|   |-- Model.cpp
|   |-- Model.h
|   `-- RcppExports.cpp
|-- man/
`-- tests/
    `-- testthat/
```

Roles:

- `R/SVIX_cal.R`  
  Main user-facing interface for filtering, date coercion, rate matching, and grouped execution.

- `R/SVIX_reshape.R`  
  Reshapes long-format results into a wide table by `days`.

- `src/Model.cpp`  
  Core engine for interpolation, Black-Scholes pricing, and integration.

- `tests/testthat/`  
  `testthat` tests built on simulated data, useful both for validation and for illustrating the expected input structure.

### 7. Required Inputs

The package is database-agnostic, but it expects a fixed column layout.

#### 7.1 `option_data`

Required columns:

| Column | Meaning | Notes |
|---|---|---|
| `id` | underlying identifier | may be an integer ID |
| `date` | trade date | must be coercible by `as.Date()` |
| `days` | maturity in calendar days | e.g. `30`, `91`, `182`, `365` |
| `mnes` | moneyness | this package uses `K / S` |
| `impl_volatility` | implied volatility | decimal form, e.g. `0.25` |
| `delta` | option delta | used for OTM filtering |

Important notes:

- `mnes` is simple moneyness `K / S`, not log-moneyness.
- The package groups by `id-date-days`, so multiple maturities on the same date produce multiple rows.
- Duplicate `mnes` values within a group are dropped by default; set `drop_duplicate_mnes = FALSE` to disable this.

#### 7.2 `zerodata`

Required columns:

| Column | Meaning | Notes |
|---|---|---|
| `date` | curve date | must be coercible by `as.Date()` |
| `days` | maturity in days | integer |
| `rate` | zero-coupon rate | percentage form, e.g. `5.70` means `5.70%` |

Rate matching logic:

1. exact `date` and exact `days` first
2. if exact maturity is missing, linear interpolation within the same date
3. if the date is missing, fall back to the closest prior date and apply the same maturity logic

### 8. Installation

Install from source:

```r
install.packages("path/to/svixr", repos = NULL, type = "source")
library(svixr)
```

On Windows, if an older version is already loaded, the DLL may be locked. The safest workflow is:

1. restart the R session
2. do not call `library(svixr)` first
3. run the install command

### 9. Minimal Runnable Example

The following example uses **simulated data**. Its purpose is to show the exact data structure expected by the package.

```r
set.seed(123)

ids <- c(108105L, 208205L)
dates <- as.Date(c("2024-01-31", "2024-02-29"))
maturities <- c(30L, 91L)
mnes_template <- c(0.85, 0.90, 0.95, 0.98, 1.02, 1.05, 1.10, 1.15)
delta_template <- c(-45, -38, -30, -22, 22, 30, 38, 45)

groups <- expand.grid(
  id = ids,
  date = dates,
  days = maturities,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

option_data <- do.call(
  rbind,
  lapply(seq_len(nrow(groups)), function(i) {
    g <- groups[i, ]
    smile_level <- runif(1, 0.16, 0.24)
    smile_slope <- runif(1, 0.20, 0.35)
    iv_noise <- rnorm(length(mnes_template), 0, 0.003)

    data.frame(
      id = rep(g$id, length(mnes_template)),
      date = rep(g$date, length(mnes_template)),
      days = rep(g$days, length(mnes_template)),
      mnes = mnes_template,
      impl_volatility = pmax(
        0.05,
        smile_level + smile_slope * abs(mnes_template - 1) + iv_noise
      ),
      delta = delta_template
    )
  })
)

zerodata <- do.call(
  rbind,
  lapply(dates, function(dt) {
    curve_days <- c(7L, 15L, 60L, 120L, 365L)
    date_shift <- as.integer(dt - min(dates)) / 365
    data.frame(
      date = rep(dt, length(curve_days)),
      days = curve_days,
      rate = 4.5 + 0.004 * curve_days + date_shift
    )
  })
)
```

### 10. Running The Calculations

#### 10.1 Long-format output

```r
result_long <- SVIX_cal(
  option_data = option_data,
  zerodata = zerodata,
  filter = c(20, 50),
  grid = c(500L, 2L),
  version = "ALL"
)
```

Here:

- `filter = c(20, 50)` keeps options with `|delta|` between 20 and 50
- `grid = c(500L, 2L)` means `1001` integration points and a moneyness range roughly spanning `1 / (1 + 2)` to `1 + 2`

Allowed `version` values:

- `"SVIX"`
- `"LVIX"`
- `"VIX"`
- `"ALL"`

#### 10.2 Wide-format output

```r
result_wide <- SVIX_reshape(result_long)
```

By default this keeps only the core blocks, e.g.:

```text
id  date  svix_30  lvix_30  vix_30  svix_91  lvix_91  vix_91
```

To retain the full decompositions:

```r
result_wide_full <- SVIX_reshape(result_long, include_components = TRUE)
```

Each maturity then contributes a block such as:

```text
svix_30 svix_put_30 svix_call_30 dsvix_30
lvix_30 lvix_put_30 lvix_call_30 dlvix_30
vix_30  vix_put_30  vix_call_30  dvix_30
```

### 11. Output Format

#### 11.1 `SVIX_cal()`

Returns a long-format data frame with one row per `id-date-days` group.

If `version = "ALL"`, columns include:

- `id`
- `date`
- `days`
- `svix`, `svix_put`, `svix_call`, `dsvix`
- `lvix`, `lvix_put`, `lvix_call`, `dlvix`
- `vix`, `vix_put`, `vix_call`, `dvix`

#### 11.2 `SVIX_reshape()`

Returns a wide-format data frame keyed by `id` and `date`, with one block of columns per `days` value.

### 12. Tests

The package includes `testthat` tests built on simulated data. These tests are intended not only for regression checking, but also for showing users:

- which columns `option_data` must contain
- which columns `zerodata` must contain
- what output shape to expect for multiple `id`, `date`, and `days` groups

### 13. References

1. Martin, Ian (2017), *What Is the Expected Return on the Market?*, *Quarterly Journal of Economics*, 132(1), 367-433.  
   <https://doi.org/10.1093/qje/qjw034>

2. Martin, Ian W. R. and Christian Wagner (2019), *What Is the Expected Return on a Stock?*, *Journal of Finance*, 74(4), 1887-1929.  
   <https://doi.org/10.1111/jofi.12778>

3. Gao, Can and Ian W. R. Martin (2021), *Volatility, Valuation Ratios, and Bubbles: An Empirical Measure of Market Sentiment*, *Journal of Finance*, 76(6), 3211-3254.  
   <https://doi.org/10.1111/jofi.13068>

4. Cboe VIX overview:  
   <https://www.cboe.com/products/vix-index-volatility>

---

## 中文版

### 1. 简介

`svixr` 是一个用于计算基于期权横截面的下界型波动/方差指标的 R 包。当前版本支持三类指标：

- `SVIX`
- `LVIX`
- `VIX`-style measure

包的基本计算流程是：

1. 将输入期权数据按 `id-date-days` 分组。
2. 在每个组内，以 `mnes = K / S` 为横轴对隐含波动率做单调样条插值。
3. 在标准化标的 `S0 = 1` 上用 Black-Scholes 重算 OTM 期权价格。
4. 在固定的 moneyness 网格上做数值积分，得到目标指标。

当前实现是：

- R 层负责数据整理、过滤、分组和结果整形。
- C++/Rcpp 层负责插值、定价和积分。

#### 问题修复（2026-12-22）

**如果之前批量计算过多组期权，或曾回退到历史利率曲线，建议重新计算。** 这两项修复都可能改变 SVIX、LVIX 和 VIX 的结果。

- **隐含波动率外推。** 合并利率时，报价顺序可能改变，导致左右两端使用了错误的 IV。现在按组内最小和最大 `mnes` 选取对应的 IV。相同执行价的报价默认保留输入中的第一条。设置 `drop_duplicate_mnes = FALSE` 时，插值和外推都使用该执行价的平均 IV。
- **利率匹配。** 交易日没有利率曲线时，现在选择最近的历史曲线，不受输入行顺序影响。优先使用期限完全匹配的利率，缺少该期限时再插值。`option_data` 中已有的 `rate` 列也不会再与 `zerodata` 提供的利率冲突。
- **输出结果。** 筛选后若某组剩下的不同执行价不足 4 个，保留分组键，指标填为 `NA`。若整张表没有报价通过筛选，返回带列名且可转为宽表的零行数据框。标的 ID 保留原值和类型。
- **输入检查与定价。** 对无效的版本参数、网格、筛选区间、到期天数和隐含波动率给出明确报错。波动率为零时，直接计算到期收益的折现值，避免除以零。

### 2. 指标定义

记：

- `K` 为标准化执行价，即 `K / S`
- `Q(K)` 为 OTM 期权价格
- `r` 为零息利率
- `T` 为到期时间（按年）
- `DeltaK` 为离散网格上的执行价增量

则本包中的三个核心指标为：

```text
SVIX       = 2 * exp(rT) / T * sum(DeltaK * Q(K))
LVIX       =     exp(rT) / T * sum(DeltaK * Q(K) / K)
VIX-style  = 2 * exp(rT) / T * sum(DeltaK * Q(K) / K^2)
```

其中：

- 当 `K < 1` 时，`Q(K)` 使用 OTM put
- 当 `K >= 1` 时，`Q(K)` 使用 OTM call

### 3. 文献来源

#### 3.1 SVIX

`SVIX` 的主要理论来源是：

- Martin, Ian (2017), *What Is the Expected Return on the Market?*, *Quarterly Journal of Economics*, 132(1), 367-433.  
  DOI: <https://doi.org/10.1093/qje/qjw034>

#### 3.2 股票层面的 option-implied variance 背景

如果将该类指标与个股预期收益、个股风险中性方差联系起来，最直接的背景文献是：

- Martin, Ian W. R. and Christian Wagner (2019), *What Is the Expected Return on a Stock?*, *Journal of Finance*, 74(4), 1887-1929.  
  DOI: <https://doi.org/10.1111/jofi.12778>

#### 3.3 LVIX

本包中的 `LVIX` 是对 OTM 期权价格使用 `1 / K` 权重后的积分指标。其最接近的理论与应用背景是：

- Gao, Can and Ian W. R. Martin (2021), *Volatility, Valuation Ratios, and Bubbles: An Empirical Measure of Market Sentiment*, *Journal of Finance*, 76(6), 3211-3254.  
  DOI: <https://doi.org/10.1111/jofi.13068>

#### 3.4 VIX-style measure

本包中的 `VIX` 列是一个研究型、单一期限的 `VIX`-style 指标，使用 `Q(K) / K^2` 的积分核。它与 Cboe VIX 的权重结构有亲缘关系，但**不是**官方 30 天 Cboe VIX 指数的完整复刻。

官方背景可参考：

- Cboe VIX methodology overview: <https://www.cboe.com/products/vix-index-volatility>

### 4. 公开代码与数据来源整理

在开发、核对和整理本包时，参考过的公开代码与数据来源可以按下面几类理解。

#### 4.1 公开论文与文章页面

- Ian Martin (2017) 论文及其公开补充说明，尤其是 `SVIX2.xls`、`epbound.xls`、`crashprob.xls` 这类市场层面 `SVIX` 相关数据说明。  
  Public note: <https://personal.lse.ac.uk/martiniw/WIERdata.pdf>

- Martin and Wagner (2019) 的公开论文与 replication-style materials。  
  公开文章页：<https://researchonline.lse.ac.uk/90158/>

- Gao and Martin (2021) 的公开文章页面。  
  DOI 页面：<https://doi.org/10.1111/jofi.13068>  
  公开文章页：<https://researchonline.lse.ac.uk/108598/>  
  Journal of Finance issue page: <https://afajof.org/issue/volume-76-issue-6/>

#### 4.2 公开学术代码网站

- Grigory Vilkov 的公开 code/data 页面，其中给出了 option-implied moments 相关代码与数据入口。  
  <https://www.vilkov.net/data-code.html>

- `qmoms` Python package，属于 option-implied moments 的公开实现资源。  
  <https://github.com/vilkovgr/qmoms>

#### 4.3 包内示例与测试

- 本包正式分发版本中不附带专有数据库中的经验研究切片。
- README 示例和 `testthat` 测试使用的是模拟数据，作用是说明输入结构，而不是提供经验样本。

### 5. 代码实现来源

本包是一个独立的 R + Rcpp 实现，不依赖第三方定价库，也不是对某个公开软件包的简单封装。实现思路遵循学术研究中常见的 option-implied moment workflow：

1. 用单调样条在 `mnes` 空间插值隐含波动率；
2. 用 Black-Scholes 在标准化标的上重算 OTM 期权价格；
3. 在固定几何网格上做离散积分。

插值方法使用：

- `stats::splinefun(..., method = "monoH.FC")`

因此，从外部用户的角度，可以把它理解为一个面向研究复现和实证应用的原生实现。

### 6. 包结构

当前包目录中最重要的部分如下：

```text
svixr/
|-- DESCRIPTION
|-- NAMESPACE
|-- R/
|   |-- SVIX_cal.R
|   |-- SVIX_reshape.R
|   `-- RcppExports.R
|-- src/
|   |-- Model.cpp
|   |-- Model.h
|   `-- RcppExports.cpp
|-- man/
`-- tests/
    `-- testthat/
```

各部分作用：

- `R/SVIX_cal.R`  
  主接口。负责数据过滤、日期处理、利率匹配、分组调用。

- `R/SVIX_reshape.R`  
  将 `SVIX_cal()` 的长表结果整理为按 `days` 展开的宽表。

- `src/Model.cpp`  
  核心计算引擎。包含插值、Black-Scholes 定价和积分。

- `tests/testthat/`  
  包含基于模拟数据的 `testthat` 测试，可帮助理解输入数据结构。

### 7. 输入数据要求

本包不强制绑定特定数据库，但要求输入数据满足固定的列结构。

#### 7.1 `option_data`

至少需要以下列：

| 列名 | 含义 | 说明 |
|---|---|---|
| `id` | 标的标识 | 可以是整数 ID |
| `date` | 交易日期 | 必须可被 `as.Date()` 识别 |
| `days` | 到期天数 | 例如 `30`, `91`, `182`, `365` |
| `mnes` | moneyness | 本包使用 `K / S` |
| `impl_volatility` | 隐含波动率 | 小数形式，例如 `0.25` |
| `delta` | 期权 delta | 用于筛选 OTM put / call 区间 |

几点说明：

- `mnes` 不是 log-moneyness，而是简单比值 `K / S`。
- 当前包按 `id-date-days` 分组，所以同一 `id-date` 下有多个期限时会输出多行。
- 组内若有重复 `mnes`，默认会去重；可通过 `drop_duplicate_mnes = FALSE` 关闭。

#### 7.2 `zerodata`

至少需要以下列：

| 列名 | 含义 | 说明 |
|---|---|---|
| `date` | 利率曲线日期 | 必须可被 `as.Date()` 识别 |
| `days` | 曲线期限天数 | 整数 |
| `rate` | 零息利率 | 百分比形式，例如 `5.70` 表示 `5.70%` |

利率匹配逻辑为：

1. 优先匹配完全相同的 `date` 和 `days`
2. 若同一日期没有完全相同的 `days`，则在相邻期限间线性插值
3. 若该日期不存在，则回退到最近的历史日期再做同样匹配

### 8. 安装

从源码安装：

```r
install.packages("path/to/svixr", repos = NULL, type = "source")
library(svixr)
```

在 Windows 下，如果旧版本已经加载，DLL 可能被占用。最稳妥的流程是：

1. 重启 R session
2. 不要先调用 `library(svixr)`
3. 再执行安装命令

### 9. 最小可运行示例

下面的例子使用**模拟数据**，目的是展示用户需要准备怎样的数据结构。

```r
set.seed(123)

ids <- c(108105L, 208205L)
dates <- as.Date(c("2024-01-31", "2024-02-29"))
maturities <- c(30L, 91L)
mnes_template <- c(0.85, 0.90, 0.95, 0.98, 1.02, 1.05, 1.10, 1.15)
delta_template <- c(-45, -38, -30, -22, 22, 30, 38, 45)

groups <- expand.grid(
  id = ids,
  date = dates,
  days = maturities,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

option_data <- do.call(
  rbind,
  lapply(seq_len(nrow(groups)), function(i) {
    g <- groups[i, ]
    smile_level <- runif(1, 0.16, 0.24)
    smile_slope <- runif(1, 0.20, 0.35)
    iv_noise <- rnorm(length(mnes_template), 0, 0.003)

    data.frame(
      id = rep(g$id, length(mnes_template)),
      date = rep(g$date, length(mnes_template)),
      days = rep(g$days, length(mnes_template)),
      mnes = mnes_template,
      impl_volatility = pmax(
        0.05,
        smile_level + smile_slope * abs(mnes_template - 1) + iv_noise
      ),
      delta = delta_template
    )
  })
)

zerodata <- do.call(
  rbind,
  lapply(dates, function(dt) {
    curve_days <- c(7L, 15L, 60L, 120L, 365L)
    date_shift <- as.integer(dt - min(dates)) / 365
    data.frame(
      date = rep(dt, length(curve_days)),
      days = curve_days,
      rate = 4.5 + 0.004 * curve_days + date_shift
    )
  })
)
```

### 10. 如何执行计算

#### 10.1 长表输出

```r
result_long <- SVIX_cal(
  option_data = option_data,
  zerodata = zerodata,
  filter = c(20, 50),
  grid = c(500L, 2L),
  version = "ALL"
)
```

其中：

- `filter = c(20, 50)` 表示保留 `|delta|` 在 20 到 50 之间的期权
- `grid = c(500L, 2L)` 表示使用 `1001` 个积分点，moneyness 网格大致覆盖 `1 / (1 + 2)` 到 `1 + 2`

`version` 可选：

- `"SVIX"`
- `"LVIX"`
- `"VIX"`
- `"ALL"`

#### 10.2 宽表输出

```r
result_wide <- SVIX_reshape(result_long)
```

默认仅保留核心指标块，例如：

```text
id  date  svix_30  lvix_30  vix_30  svix_91  lvix_91  vix_91
```

若要保留完整分解项：

```r
result_wide_full <- SVIX_reshape(result_long, include_components = TRUE)
```

此时每个期限会形成一组列，例如：

```text
svix_30 svix_put_30 svix_call_30 dsvix_30
lvix_30 lvix_put_30 lvix_call_30 dlvix_30
vix_30  vix_put_30  vix_call_30  dvix_30
```

### 11. 输出格式

#### 11.1 `SVIX_cal()`

返回长表，一行对应一个 `id-date-days` 组。

若 `version = "ALL"`，输出列包括：

- `id`
- `date`
- `days`
- `svix`, `svix_put`, `svix_call`, `dsvix`
- `lvix`, `lvix_put`, `lvix_call`, `dlvix`
- `vix`, `vix_put`, `vix_call`, `dvix`

#### 11.2 `SVIX_reshape()`

返回宽表，一行对应一个 `id-date`，不同 `days` 会展开为不同列块。

### 12. 测试

包中提供了基于模拟数据的 `testthat` 测试。这些测试的目的不仅是检查结果稳定性，也可以帮助使用者理解：

- `option_data` 应该有哪些列
- `zerodata` 应该有哪些列
- 多个 `id`、多个 `date`、多个 `days` 时输出应是什么形状

### 13. 参考文献

1. Martin, Ian (2017), *What Is the Expected Return on the Market?*, *Quarterly Journal of Economics*, 132(1), 367-433.  
   <https://doi.org/10.1093/qje/qjw034>

2. Martin, Ian W. R. and Christian Wagner (2019), *What Is the Expected Return on a Stock?*, *Journal of Finance*, 74(4), 1887-1929.  
   <https://doi.org/10.1111/jofi.12778>

3. Gao, Can and Ian W. R. Martin (2021), *Volatility, Valuation Ratios, and Bubbles: An Empirical Measure of Market Sentiment*, *Journal of Finance*, 76(6), 3211-3254.  
   <https://doi.org/10.1111/jofi.13068>

4. Cboe VIX overview:  
   <https://www.cboe.com/products/vix-index-volatility>
