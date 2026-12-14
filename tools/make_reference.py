"""Generate the reference results of ffn for the tests of fffn.

Usage:  python tools/make_reference.py PATH_TO_ffn

Writes test/reference.txt ("name n v1 ... vn" lines; series as name.d with dates
in days since 1970-01-01 and name.v with values) and test/csv/*.csv, the text
output of ffn's to_csv methods. The data files in data/ are written from ffn's
tests/data/test_data.csv (daily prices of AAPL, MSFT and C, 2004-2014).
"""
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd

src = sys.argv[1] if len(sys.argv) > 1 else "../ffn"
sys.path.insert(0, os.path.abspath(src))
warnings.filterwarnings("ignore")
import ffn  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(here, "..")
data = os.path.join(root, "data")
csvdir = os.path.join(root, "test", "csv")
os.makedirs(csvdir, exist_ok=True)
EPOCH = pd.Timestamp("1970-01-01")
lines = []


def put(name, x):
    if isinstance(x, pd.Series) and isinstance(x.index, pd.DatetimeIndex):
        lines.append(f"{name}.d {len(x)} " + " ".join(str((pd.Timestamp(d) - EPOCH).days) for d in x.index))
        lines.append(f"{name}.v {len(x)} " + " ".join(repr(float(v)) for v in x.values))
    else:
        a = np.atleast_1d(np.asarray(x, dtype=float)).ravel()
        lines.append(f"{name} {a.size} " + " ".join(repr(float(v)) for v in a))


def put_csv(name, text):
    with open(os.path.join(csvdir, name + ".csv"), "w", newline="\n") as f:
        f.write(text.replace("\r\n", "\n") + "\n")


df = pd.read_csv(os.path.join(src, "tests", "data", "test_data.csv"), index_col=0, parse_dates=True)
df.index.name = "date"
df.to_csv(os.path.join(data, "test_data.csv"), date_format="%Y-%m-%d")
names = list(df.columns)

STATS = ["start", "end", "rf", "total_return", "cagr", "max_drawdown", "calmar", "mtd", "three_month",
         "six_month", "ytd", "one_year", "three_year", "five_year", "ten_year", "incep", "daily_sharpe",
         "daily_sortino", "daily_mean", "daily_vol", "daily_skew", "daily_kurt", "best_day", "worst_day",
         "monthly_sharpe", "monthly_sortino", "monthly_mean", "monthly_vol", "monthly_skew",
         "monthly_kurt", "best_month", "worst_month", "yearly_sharpe", "yearly_sortino", "yearly_mean",
         "yearly_vol", "yearly_skew", "yearly_kurt", "best_year", "worst_year", "avg_drawdown",
         "avg_drawdown_days", "avg_up_month", "avg_down_month", "win_year_perc",
         "twelve_month_win_perc"]


def put_stats(name, ps):
    vals = []
    for k in STATS:
        v = getattr(ps, k)
        if isinstance(v, pd.Timestamp):
            v = (v - EPOCH).days
        vals.append(v)
    put(name + ".stats", vals)
    put(name + ".lookback", ps.lookback_returns.values)
    put_csv(name, ps.to_csv())
    rt = ps.return_table
    if isinstance(rt, pd.DataFrame) and len(rt):
        put(name + ".table_years", list(rt.index))
        put(name + ".table", rt.values)
    if isinstance(ps.drawdown_details, pd.DataFrame):
        dd = ps.drawdown_details
        put(name + ".dd_start", [(pd.Timestamp(x) - EPOCH).days for x in dd["Start"]])
        put(name + ".dd_end", [(pd.Timestamp(x) - EPOCH).days for x in dd["End"]])
        put(name + ".dd_length", list(dd["Length"]))
        put(name + ".dd_value", list(dd["drawdown"]))


# ------------------------------------------------------------ performance statistics
for c in names:
    s = df[c]
    ps = ffn.PerformanceStats(s)
    put_stats(f"ps.{c}", ps)
    put(f"ps.{c}.monthly_prices", ps.monthly_prices)
    put(f"ps.{c}.yearly_prices", ps.yearly_prices)
ps = ffn.PerformanceStats(df["AAPL"], rf=0.02)
put_stats("ps.AAPL.rf", ps)
ps = ffn.PerformanceStats(df["MSFT"])
ps.set_riskfree_rate(0.03)
put_stats("ps.MSFT.setrf", ps)
ps = ffn.PerformanceStats(df["C"])
ps.set_date_range("2008-03-01", "2011-08-15")
put_stats("ps.C.range", ps)
weekly = df["AAPL"].asfreq_actual("W")
weekly = weekly[~weekly.index.duplicated()]
ps = ffn.PerformanceStats(weekly)
put_stats("ps.AAPL.weekly", ps)
monthly = df["MSFT"].to_monthly()
put("to_monthly.MSFT", monthly)
ps = ffn.PerformanceStats(monthly)
put_stats("ps.MSFT.monthly", ps)
short = df["C"].iloc[:300]
ps = ffn.PerformanceStats(short)
put_stats("ps.C.short", ps)
gs = ffn.GroupStats(df["AAPL"], df["MSFT"], df["C"])
put_csv("group", gs.to_csv())
gs.set_riskfree_rate(0.01)
put_csv("group.rf", gs.to_csv())

# ------------------------------------------------------------ functions
a = df["AAPL"]
b = df["MSFT"]
ra = a.to_returns()
rb = b.to_returns()
put("to_returns", ra)
put("to_log_returns", a.to_log_returns())
put("to_price_index", ra.to_price_index())
put("to_price_index.dropna", ra.dropna().to_price_index(1000))
put("rebase", a.rebase())
put("drawdown", a.to_drawdown_series())
put("max_drawdown", [ffn.calc_max_drawdown(x) for x in (a, b, df["C"])])
put("cagr", [ffn.calc_cagr(x) for x in (a, b, df["C"])])
put("total_return", [ffn.calc_total_return(x) for x in (a, b, df["C"])])
put("sharpe", [ffn.calc_sharpe(ra.dropna(), nperiods=252), ffn.calc_sharpe(ra.dropna(), rf=0.02, nperiods=252),
               ffn.calc_sharpe(ra.dropna(), nperiods=252, annualize=False)])
put("sortino", [ffn.calc_sortino_ratio(ra.dropna(), nperiods=252),
                ffn.calc_sortino_ratio(ra.dropna(), rf=0.02, nperiods=252)])
put("calmar", [ffn.calc_calmar_ratio(x) for x in (a, b, df["C"])])
put("information_ratio", ffn.calc_information_ratio(ra.dropna(), rb.dropna()))
put("prob_mom", ffn.calc_prob_mom(ra.dropna(), rb.dropna()))
put("ulcer", [ffn.to_ulcer_index(x) for x in (a, b)])
put("upi", [ffn.to_ulcer_performance_index(a), ffn.to_ulcer_performance_index(b, rf=0.01)])
put("pain", [ffn.to_pain_index(x) for x in (a, b)])
put("pain_ratio", [ffn.to_pain_ratio(a), ffn.to_pain_ratio(b, rf=0.01)])
put("asfreq.QE", a.asfreq_actual("QE"))
put("winsorize", ffn.winsorize(ra.dropna(), limits=0.05))
put("rescale", ffn.rescale(a, 0.0, 1.0))
put("annualize", ffn.annualize(np.array([0.05, 0.1, -0.02]), np.array([30.0, 91.0, 182.0])))
put("deannualize", ffn.deannualize(np.array([0.05, 0.1, -0.02]), 12))
put("nperiods", [ffn.infer_nperiods(ra.dropna()) or np.nan, ffn.infer_nperiods(monthly) or np.nan,
                 ffn.infer_nperiods(pd.Series(1.0, index=pd.bdate_range("2020-01-01", periods=30))),
                 ffn.infer_nperiods(pd.Series(1.0, index=pd.date_range("2020-01-05", periods=10, freq="W"))),
                 ffn.infer_nperiods(pd.Series(1.0, index=pd.date_range("2020-03-31", periods=10, freq="QE"))),
                 ffn.infer_nperiods(pd.Series(1.0, index=pd.date_range("2020-01-01", periods=10, freq="2D")))])
put("num_days", [ffn.get_num_days_required(pd.DateOffset(days=90)),
                 ffn.get_num_days_required(pd.DateOffset(days=365), "m"),
                 ffn.get_num_days_required(pd.DateOffset(days=730), "y")])
dd = ffn.drawdown_details(a.to_drawdown_series())
put("dd.start", [(x - EPOCH).days for x in dd["Start"]])
put("dd.value", list(dd["drawdown"]))

# ------------------------------------------------------------ weights
rets = df.to_returns().dropna()
put("w.inv_vol", ffn.calc_inv_vol_weights(rets))
put("w.mean_var", ffn.calc_mean_var_weights(rets))
put("w.mean_var.std", ffn.calc_mean_var_weights(rets, covar_method="standard", weight_bounds=(0.1, 0.6)))
put("w.erc", ffn.calc_erc_weights(rets))
put("w.erc.std", ffn.calc_erc_weights(rets, covar_method="standard"))
put("w.erc.rw", ffn.calc_erc_weights(rets, risk_weights=np.array([1.0, 2.0, 3.0])))
put("w.erc.slsqp", ffn.calc_erc_weights(rets, risk_parity_method="slsqp"))
import sklearn.covariance  # noqa: E402
put("lw", sklearn.covariance.ledoit_wolf(rets)[0])
put("w.limit", ffn.limit_weights(pd.Series([0.5, 0.3, 0.1, 0.05, 0.05]), 0.3))
put("w.limit2", ffn.limit_weights(pd.Series([0.7, 0.1, 0.1, 0.05, 0.05]), 0.25))
rng = np.random.default_rng(7)
base = rng.standard_normal((800, 1)) * 0.01
cl = base + rng.standard_normal((800, 8)) * np.array([0.005, 0.006, 0.02, 0.02, 0.007, 0.03, 0.004, 0.02])
cl[:, 2] += rng.standard_normal(800) * 0.01
clf = pd.DataFrame(cl, index=pd.bdate_range("2015-01-01", periods=800), columns=[f"S{i}" for i in range(8)])
clf.to_csv(os.path.join(data, "cluster_returns.csv"), date_format="%Y-%m-%d")
for th in (0.3, 0.5, 0.8):
    res = ffn.calc_ftca(clf, th)
    flat = []
    for k in sorted(res):
        flat += [len(res[k])] + [int(x[1:]) + 1 for x in res[k]]
    put(f"ftca.{th}", flat)

# ------------------------------------------------------------ overfitting
put("expected_max_sharpe", [ffn.core.calc_expected_max_sharpe(n, 0.5) for n in (1, 2, 10, 100)])
trials = [0.5, 0.8, 1.1, 0.3, 0.9, 1.4, 0.2]
put("dsr", [ffn.calc_deflated_sharpe_ratio(ra.dropna(), trials, nperiods=252),
            ffn.calc_deflated_sharpe_ratio(ra.dropna(), [0.02, 0.05, 0.01, 0.03], nperiods=252,
                                           annualized_trials=False)])
tr = pd.DataFrame(rng.standard_normal((640, 10)) * 0.01 + np.linspace(-0.0005, 0.0008, 10),
                  index=pd.bdate_range("2016-01-01", periods=640), columns=[f"T{i}" for i in range(10)])
tr.to_csv(os.path.join(data, "trial_returns.csv"), date_format="%Y-%m-%d")
out = ffn.calc_prob_backtest_overfitting(tr, n_blocks=8, full_output=True)
put("pbo", [out["pbo"], out["mean_oos_rank"]])
put("pbo.logits", out["logits"].values)
put("pbo16", ffn.calc_prob_backtest_overfitting(tr.iloc[:, :6], n_blocks=16))
boot = ffn.resample_returns(ra.dropna(), lambda x: ffn.calc_sharpe(x, nperiods=252), seed=3, num_trials=20)
put("resample", boot.values)
put("randint", np.random.RandomState(5).randint(0, 1000, 10))

# ------------------------------------------------------------ literature reference values
ref = json.loads(open(os.path.join(src, "tests", "data", "reference_values.json")).read())
fixtures = ref["fixtures"]
for fname, fx in fixtures.items():
    r = fx["returns"]
    if fx["periods"] == 12:
        idx = pd.date_range("2000-01-31", periods=len(r), freq=pd.offsets.MonthEnd())
    else:
        idx = pd.bdate_range("2000-01-03", periods=len(r))
    put(f"fixture.{fname}", pd.Series(r, index=idx))
    put(f"fixture.{fname}.periods", fx["periods"])
for metric, spec in ref["metrics"].items():
    for fname, expected in spec["values"].items():
        put(f"metric.{metric}.{fname}", expected)

with open(os.path.join(root, "test", "reference.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", len(lines), "lines")
