# fffn

**Financial functions for performance measurement in modern Fortran.** This is a translation of
[ffn](https://github.com/pmorissette/ffn) by Philippe Morissette (MIT license), packaged for the
[Fortran Package Manager](https://fpm.fortran-lang.org). It covers:

- **Performance statistics.** ffn's statistics table for one or several price series, with the
  same CSV output, monthly return table and lookback returns.
- **Returns and drawdowns.** Returns, price indexes and drawdowns.
- **Ratios.** CAGR, Sharpe, Sortino, Calmar and information ratios, ulcer and pain indexes.
- **Weights.** Inverse-volatility, mean-variance and risk-parity weights; FTCA clustering.
- **Overfitting statistics.** The deflated Sharpe ratio and the probability of backtest
  overfitting.

It needs no Python. On 10 years of daily prices it computes the full statistics table about 20
times faster than ffn (`fpm run --example xbench --profile release`).

```
fpm build
fpm test
fpm run --example xffn
```

The only dependency is [slsqp](https://github.com/jacobwilliams/slsqp) (BSD-3-Clause), fetched by
fpm, for the mean-variance weights and the SLSQP variant of risk parity. To use fffn from another
fpm project:

```toml
[dependencies]
fffn = { git = "https://github.com/<owner>/fffn" }   # or a path
```

## Example

```fortran
use ffn
character(len=label_len), allocatable :: names(:)
type(tseries), allocatable :: p(:)
type(group_stats) :: gs
type(performance_stats) :: ps

call read_series_table('data/test_data.csv', names, p)   ! dates in the first column
p(1)%name = 'AAPL'; p(2)%name = 'MSFT'; p(3)%name = 'C'
call gs%init(p)                     ! ffn GroupStats
call gs%display()
call gs%to_csv('stats.csv')         ! the same text as ffn's to_csv
call ps%init(p(1), rf=0.02_dp)      ! ffn PerformanceStats, risk-free rate 2%
print *, ps%cagr, ps%daily_sharpe, ps%max_drawdown, ps%stat('yearly_sortino')
call ps%write_return_table()        ! monthly returns, Jan .. Dec, YTD
```

`example/xffn.f90` prints:

```
                                    AAPL          MSFT             C
Start                         2004-03-10    2004-03-10    2004-03-10
End                           2014-03-10    2014-03-10    2014-03-10
Risk-free rate                     0.00%         0.00%         0.00%

Total Return                    3736.13%        49.07%       -89.93%
...
CAGR                              44.02%         4.07%       -20.51%
Max Drawdown                     -60.87%       -59.12%       -98.19%
...
```

## Contents

| Module | Contents |
|---|---|
| `fffn_perf` | `performance_stats` (`init`, `set_riskfree_rate`, `set_date_range`, `stat`, `lookback_returns`, `to_csv`, `write_return_table`, `display`) and `group_stats` (`init`, `set_riskfree_rate`, `set_date_range`, `to_csv`, `display`); `calc_stats` |
| `fffn_core` | `to_returns`, `to_log_returns`, `to_price_index`, `rebase`, `to_drawdown_series`, `calc_max_drawdown`, `drawdown_details`, `calc_cagr`, `calc_total_return`, `year_frac`, `annualize`, `deannualize`, `infer_freq`, `infer_nperiods`, `to_excess_returns`, `calc_sharpe`, `calc_sortino_ratio`, `calc_calmar_ratio`, `calc_risk_return_ratio`, `calc_information_ratio`, `calc_prob_mom`, `to_ulcer_index`, `to_ulcer_performance_index`, `to_pain_index`, `to_pain_ratio`, `asfreq_actual`, `to_monthly`, `winsorize`, `rescale`, `rollapply`, `get_num_days_required` |
| `fffn_weights` | `calc_inv_vol_weights`, `calc_mean_var_weights`, `calc_erc_weights` (CCD or SLSQP), `ledoit_wolf`, `standard_covariance`, `limit_weights`, `random_weights`, `calc_ftca` |
| `fffn_overfit` | `calc_expected_max_sharpe`, `calc_deflated_sharpe_ratio`, `calc_prob_backtest_overfitting`, `resample_returns`, and `mt19937` (numpy's legacy RandomState generator) |
| `fffn_series` | `tseries` (dates, values, name), `tframe`, `merge_series`, `reindex`, `drop_nan` |
| `fffn_io` | `read_series_csv`, `read_series_table`, `write_series_csv` |

`use ffn` gives access to everything.

### Conventions

- **Series.** A `tseries` has `dates(:)`, integer days since 1970-01-01 (the pandas epoch), and
  `values(:)`, with NaN for missing values, plus an optional `name`. Dates come from
  `ymd_to_date` or `parse_date('2020-01-31')`. Functions on several assets, such as the weights,
  FTCA and backtest overfitting, take a matrix `returns(T, n)` of dates by assets.
- **Inputs.** The risk-free rate is an annual number. Dates are daily (no intraday timestamps).
- **Errors.** Errors stop the program with a message, where ffn raises an exception.

### Not translated

- plotting
- data downloads (Yahoo and the providers)
- `calc_clusters`: it uses scikit-learn's MDS and k-means, whose random starts give
  run-dependent results
- risk-free rates given as price series
- the pandas extension methods

`random_weights` uses Fortran's random numbers instead of Python's `random` module.

## Tests

`tools/make_reference.py` runs ffn on the daily prices of AAPL, MSFT and C from ffn's test data
(2004–2014). It writes about 180 results to `test/reference.txt`, and 11 outputs of `to_csv` to
`test/csv/`.

The tests check, against ffn:

- **The statistics of `PerformanceStats`,** for nine cases:
  - each of the three series
  - a risk-free rate, given at creation and later with `set_riskfree_rate`
  - a date range (`set_date_range`)
  - weekly data, monthly data, and a short series
- **Their tables:** the monthly return tables, lookback returns and drawdown episodes.
- **The `to_csv` text output,** line for line, for those nine cases and for `GroupStats` with
  and without a risk-free rate.
- **Every function and weight scheme.**
- **The overfitting statistics,** including the bootstrap of `resample_returns`, which draws the
  same samples as numpy for a given seed.

ffn's literature reference values (Bacon 2008 and four other return series, checked against R's
PerformanceAnalytics) are also tested, at ffn's own tolerance of 1e-9.

All 162 checks pass, in debug and release builds. The CSV outputs are identical to ffn's, and
the numbers agree to 1e-15 or better, except:

- **risk-parity weights by SLSQP:** 3e-8, because SLSQP's stopping rule differs from scipy's
- **the probabilistic momentum:** its t distribution agrees to 1e-9

## Code reused, with thanks

Copied from your MIT-licensed packages, with the module names changed to `fffn_*`:

- From [fquant-ts](https://github.com/Beliavsky/fquant-ts), which took them from
  [fQuantInvestStrats](https://github.com/Beliavsky/fQuantInvestStrats):
  - `fffn_dates`: pandas-compatible calendar and frequency inference
  - `fffn_dist`: the normal and t distributions, skewness and kurtosis
  - `fffn_linalg`, `fffn_kinds`
- From [fPortfolioOpt](https://github.com/Beliavsky/fPortfolioOpt): `fffn_io`, the CSV reader,
  and the scikit-learn Ledoit-Wolf estimator.

The series module was written anew. fquant-ts' own core is derived from Apache-licensed
gs-quant, so it was not reused, and fffn stays purely MIT.

## License

MIT, as ffn. See LICENSE.
