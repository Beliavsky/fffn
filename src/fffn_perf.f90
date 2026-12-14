!> Performance statistics of price series: a translation of ffn's PerformanceStats
!> and GroupStats (ffn, Copyright (c) 2015 Philippe Morissette, MIT license), with
!> the same statistics, monthly return table, lookback returns and CSV output.
!> The risk-free rate is an annual rate (a number).
module fffn_perf
use fffn_kinds, only: nan, is_nan, is_finite
use fffn_dates, only: date_to_ymd, ymd_to_date, add_months, date_str, last_bday_of_month, &
   days_in_month, searchsorted_right, searchsorted_left
use fffn_series
use fffn_core
implicit none
private
public :: performance_stats, group_stats, calc_stats, fmtp, fmtn, stat_keys, stat_names, &
   stat_formats, n_stat_rows, group_stat_rows

integer, parameter :: n_stat_rows = 53
!> the rows of the statistics table: key, label and format ('p' percent, 'n'
!> number, 'dt' date); an empty key is a blank row
character(len=24), parameter :: stat_keys(n_stat_rows) = [character(len=24) :: &
   'start', 'end', 'rf', '', 'total_return', 'cagr', 'max_drawdown', 'calmar', '', &
   'mtd', 'three_month', 'six_month', 'ytd', 'one_year', 'three_year', 'five_year', 'ten_year', &
   'incep', '', 'daily_sharpe', 'daily_sortino', 'daily_mean', 'daily_vol', 'daily_skew', &
   'daily_kurt', 'best_day', 'worst_day', '', 'monthly_sharpe', 'monthly_sortino', &
   'monthly_mean', 'monthly_vol', 'monthly_skew', 'monthly_kurt', 'best_month', 'worst_month', &
   '', 'yearly_sharpe', 'yearly_sortino', 'yearly_mean', 'yearly_vol', 'yearly_skew', &
   'yearly_kurt', 'best_year', 'worst_year', '', 'avg_drawdown', 'avg_drawdown_days', &
   'avg_up_month', 'avg_down_month', 'win_year_perc', 'twelve_month_win_perc', '']
character(len=24), parameter :: stat_names(n_stat_rows) = [character(len=24) :: &
   'Start', 'End', 'Risk-free rate', '', 'Total Return', 'CAGR', 'Max Drawdown', 'Calmar Ratio', '', &
   'MTD', '3m', '6m', 'YTD', '1Y', '3Y (ann.)', '5Y (ann.)', '10Y (ann.)', 'Since Incep. (ann.)', '', &
   'Daily Sharpe', 'Daily Sortino', 'Daily Mean (ann.)', 'Daily Vol (ann.)', 'Daily Skew', &
   'Daily Kurt', 'Best Day', 'Worst Day', '', 'Monthly Sharpe', 'Monthly Sortino', &
   'Monthly Mean (ann.)', 'Monthly Vol (ann.)', 'Monthly Skew', 'Monthly Kurt', 'Best Month', &
   'Worst Month', '', 'Yearly Sharpe', 'Yearly Sortino', 'Yearly Mean', 'Yearly Vol', 'Yearly Skew', &
   'Yearly Kurt', 'Best Year', 'Worst Year', '', 'Avg. Drawdown', 'Avg. Drawdown Days', &
   'Avg. Up Month', 'Avg. Down Month', 'Win Year %', 'Win 12m %', '']
character(len=2), parameter :: stat_formats(n_stat_rows) = [character(len=2) :: &
   'dt', 'dt', 'p', '', 'p', 'p', 'p', 'n', '', 'p', 'p', 'p', 'p', 'p', 'p', 'p', 'p', 'p', '', &
   'n', 'n', 'p', 'p', 'n', 'n', 'p', 'p', '', 'n', 'n', 'p', 'p', 'n', 'n', 'p', 'p', '', &
   'n', 'n', 'p', 'p', 'n', 'n', 'p', 'p', '', 'p', 'n', 'p', 'p', 'p', 'p', '']

type :: performance_stats
   character(len=:), allocatable :: name
   type(tseries) :: prices                 !< all the prices
   integer :: start = 0, end = 0           !< first and last date of the range
   integer :: range_start = 0, range_end = 0
   real(kind=dp) :: rf = 0.0_dp
   real(kind=dp) :: annualization_factor = 252
   real(kind=dp) :: annualization_factor_override = 0  !< 0: inferred
   ! series
   type(tseries) :: daily_prices, monthly_prices, yearly_prices, returns, log_returns, &
      drawdown, monthly_returns, yearly_returns
   type(drawdown_episodes) :: drawdown_details
   ! monthly return table: years(k), table(k, 1:12) months, table(k, 13) YTD
   integer, allocatable :: table_years(:)
   real(kind=dp), allocatable :: return_table(:, :)
   ! statistics
   real(kind=dp) :: total_return, cagr, incep, max_drawdown, calmar, mtd, three_month, &
      six_month, ytd, one_year, three_year, five_year, ten_year, daily_sharpe, daily_sortino, &
      daily_mean, daily_vol, daily_skew, daily_kurt, best_day, worst_day, monthly_sharpe, &
      monthly_sortino, monthly_mean, monthly_vol, monthly_skew, monthly_kurt, best_month, &
      worst_month, yearly_sharpe, yearly_sortino, yearly_mean, yearly_vol, yearly_skew, &
      yearly_kurt, best_year, worst_year, avg_drawdown, avg_drawdown_days, avg_up_month, &
      avg_down_month, win_year_perc, twelve_month_win_perc, pos_month_perc
contains
   procedure :: init => ps_init
   procedure :: set_riskfree_rate => ps_set_riskfree_rate
   procedure :: set_date_range => ps_set_date_range
   procedure :: stat => ps_stat
   procedure :: lookback_returns => ps_lookback_returns
   procedure :: to_csv => ps_to_csv
   procedure :: write_return_table => ps_write_return_table
   procedure :: display => ps_display
   procedure, private :: calculate
end type performance_stats

type :: group_stats
   type(performance_stats), allocatable :: stats(:)
   character(len=64), allocatable :: names(:)
   type(tframe) :: prices_full
   real(kind=dp) :: rf = 0.0_dp
contains
   procedure :: init => gs_init
   procedure :: set_riskfree_rate => gs_set_riskfree_rate
   procedure :: set_date_range => gs_set_date_range
   procedure :: to_csv => gs_to_csv
   procedure :: display => gs_display
end type group_stats

contains

!-----------------------------------------------------------------------------
! formatting (ffn.utils fmtp, fmtn)
!-----------------------------------------------------------------------------

!> x with d decimals, as Python's format(x, '.df')
function fixed(x, d) result(s)
real(kind=dp), intent(in) :: x
integer, intent(in) :: d
character(len=:), allocatable :: s
character(len=64) :: buf, fmt
if (is_nan(x)) then
   s = 'nan'
   return
else if (.not. is_finite(x)) then
   if (x > 0) then
      s = 'inf'
   else
      s = '-inf'
   end if
   return
end if
write (fmt, '(a,i0,a)') '(f0.', d, ')'
write (buf, fmt) x
s = trim(adjustl(buf))
if (s(1:1) == '.') s = '0'//s
if (len(s) >= 2) then
   if (s(1:2) == '-.') s = '-0'//s(2:)
end if
end function fixed

!> a percentage with 2 decimals ('-' for NaN)
function fmtp(x) result(s)
real(kind=dp), intent(in) :: x
character(len=:), allocatable :: s
if (is_nan(x)) then
   s = '-'
else
   s = fixed(100.0_dp*x, 2)//'%'
end if
end function fmtp

!> a number with 2 decimals ('-' for NaN)
function fmtn(x) result(s)
real(kind=dp), intent(in) :: x
character(len=:), allocatable :: s
if (is_nan(x)) then
   s = '-'
else
   s = fixed(x, 2)
end if
end function fmtn

!-----------------------------------------------------------------------------
! helpers
!-----------------------------------------------------------------------------

!> median of the spacings of the dates, in days
real(kind=dp) function typical_period(dates) result(t)
integer, intent(in) :: dates(:)
integer, allocatable :: d(:)
integer :: n, i, j, k
n = size(dates) - 1
if (n < 1) then
   t = nan()
   return
end if
d = dates(2:) - dates(1:n)
do i = 2, n ! insertion sort
   k = d(i)
   j = i - 1
   do while (j >= 1)
      if (d(j) <= k) exit
      d(j + 1) = d(j)
      j = j - 1
   end do
   d(j + 1) = k
end do
if (mod(n, 2) == 1) then
   t = d((n + 1)/2)
else
   t = 0.5_dp*(d(n/2) + d(n/2 + 1))
end if
end function typical_period

!> return over the current period: the last price over the last price of the
!> previous period (or the first price, in the first period)
real(kind=dp) function current_period_return(daily, period) result(r)
type(tseries), intent(in) :: daily, period
real(kind=dp) :: prev
type(tseries) :: cur
integer :: np_
np_ = n_obs(period)
if (np_ == 1) then
   r = daily%values(n_obs(daily))/daily%values(1) - 1.0_dp
   return
end if
prev = period%values(np_ - 1)
if (is_nan(prev)) then
   cur = drop_nan(subset(daily, daily%dates > period%dates(np_ - 1)))
   if (n_obs(cur) > 1) prev = cur%values(1)
end if
r = daily%values(n_obs(daily))/prev - 1.0_dp
end function current_period_return

!> the prices up to months before the last date (to the end of that month if the
!> last date ends its month)
function lookback_prices(p, months) result(q)
type(tseries), intent(in) :: p
integer, intent(in) :: months
type(tseries) :: q
integer :: e, y, m, d, i
logical, allocatable :: keep(:)
integer :: yy, mm, dd
e = p%dates(n_obs(p))
call date_to_ymd(e, y, m, d)
allocate (keep(n_obs(p)))
if (d == days_in_month(y, m) .or. e == last_bday_of_month(y, m)) then
   do i = 1, n_obs(p)
      call date_to_ymd(p%dates(i), yy, mm, dd)
      keep(i) = yy*12 + mm <= y*12 + m - months
   end do
else
   keep = p%dates <= add_months(e, -months)
end if
q = subset(p, keep)
end function lookback_prices

!> CAGR over the last years years
real(kind=dp) function lookback_cagr(p, years, typical) result(c)
type(tseries), intent(in) :: p
integer, intent(in) :: years
real(kind=dp), intent(in) :: typical
type(tseries) :: anchor
integer :: k, s
if (typical < 367.0_dp) then
   anchor = lookback_prices(p, 12*years)
   if (n_obs(anchor) == 0) then
      c = nan()
      return
   end if
   k = n_obs(anchor)
   c = calc_cagr(tseries(p%dates(k:), p%values(k:)))
else
   s = add_months(p%dates(n_obs(p)), -12*years)
   if (p%dates(1) > s) then
      c = nan()
      return
   end if
   c = calc_cagr(subset(p, p%dates >= s))
end if
end function lookback_cagr

!-----------------------------------------------------------------------------
! performance_stats
!-----------------------------------------------------------------------------

!> statistics of a price series, with an annual risk-free rate rf (0 by default);
!> annualization_factor fixes the periods per year of the daily statistics
!> (inferred from the dates by default)
subroutine ps_init(self, prices, rf, annualization_factor, name)
class(performance_stats), intent(inout) :: self
type(tseries), intent(in) :: prices
real(kind=dp), intent(in), optional :: rf, annualization_factor
character(len=*), intent(in), optional :: name
integer :: i
do i = 2, n_obs(prices)
   if (prices%dates(i) < prices%dates(i - 1)) call ffn_error('prices index must be monotonic increasing')
end do
if (count(.not. is_nan(prices%values)) == 0) &
   call ffn_error('Input prices must contain at least one usable value.')
self%prices = prices
self%name = series_name(prices)
if (present(name)) self%name = name
self%range_start = prices%dates(1)
self%range_end = prices%dates(n_obs(prices))
self%rf = 0.0_dp
if (present(rf)) self%rf = rf
self%annualization_factor_override = 0.0_dp
if (present(annualization_factor)) self%annualization_factor_override = annualization_factor
call self%calculate(prices)
end subroutine ps_init

!> recompute with another annual risk-free rate
subroutine ps_set_riskfree_rate(self, rf)
class(performance_stats), intent(inout) :: self
real(kind=dp), intent(in) :: rf
self%rf = rf
call self%calculate(subset(self%prices, self%prices%dates >= self%range_start .and. &
   self%prices%dates <= self%range_end))
end subroutine ps_set_riskfree_rate

!> recompute over the dates from start to end (inclusive; the full range by default)
subroutine ps_set_date_range(self, start, end)
class(performance_stats), intent(inout) :: self
integer, intent(in), optional :: start, end
type(tseries) :: p
integer :: s, e
s = self%prices%dates(1)
e = self%prices%dates(n_obs(self%prices))
if (present(start)) s = start
if (present(end)) e = end
p = subset(self%prices, self%prices%dates >= s .and. self%prices%dates <= e)
if (count(.not. is_nan(p%values)) == 0) call ffn_error('The selected date range contains no usable data.')
self%range_start = s
self%range_end = e
call self%calculate(p)
end subroutine ps_set_date_range

subroutine calculate(self, obj)
class(performance_stats), intent(inout) :: self
type(tseries), intent(in) :: obj
type(tseries) :: observed, periodic, dp_, mp, yp, r, mr, yr, er, denom, tw, mp_upto, yp_upto
real(kind=dp) :: typical, inferred, af
real(kind=dp), allocatable :: v(:)
integer :: k, i, j, y, m, d, nt
integer, allocatable :: years(:)
if (self%annualization_factor_override > 0) then
   self%annualization_factor = self%annualization_factor_override
else
   self%annualization_factor = trading_days_per_year
end if
call reset_stats(self)
if (allocated(self%table_years)) deallocate (self%table_years, self%return_table)
allocate (self%table_years(0), self%return_table(0, 13))
if (n_obs(obj) == 0) return
self%start = obj%dates(1)
self%end = obj%dates(n_obs(obj))
observed = drop_nan(obj)
if (n_obs(observed) > 1) then
   self%start = observed%dates(1)
   self%end = observed%dates(n_obs(observed))
   self%total_return = observed%values(n_obs(observed))/observed%values(1) - 1.0_dp
end if
dp_ = observed
self%daily_prices = dp_
k = first_valid(obj)
periodic = tseries(obj%dates(k:), obj%values(k:))
mp = resample_last(periodic, 'ME')
yp = resample_last(periodic, 'YE')
self%monthly_prices = mp
self%yearly_prices = yp
if (n_obs(dp_) == 1) return
mp_upto = subset(mp, mp%dates <= period_end_date(dp_%dates(n_obs(dp_)), 'ME'))
yp_upto = subset(yp, yp%dates <= period_end_date(dp_%dates(n_obs(dp_)), 'YE'))
self%mtd = current_period_return(dp_, mp_upto)
self%ytd = current_period_return(dp_, yp_upto)
r = to_returns(dp_)
self%returns = r
self%log_returns = r
self%log_returns%values = log(1.0_dp + r%values)
if (n_obs(r) < 2) return
typical = typical_period(r%dates)
if (typical >= 2.0_dp .and. infer_freq(r%dates) == 'B') typical = 1.0_dp
if (self%annualization_factor_override <= 0) then
   inferred = infer_nperiods(r%dates)
   if (.not. is_nan(inferred)) self%annualization_factor = inferred
end if
af = self%annualization_factor
if (typical < 2.0_dp) then
   self%daily_mean = nan_mean(r%values)*af
   self%daily_vol = nan_std(r%values)*sqrt(af)
   er = to_excess_returns(r, self%rf, af)
   self%daily_sharpe = sharpe_of(er%values, af)
   self%daily_sortino = sortino_of(er%values, af)
   self%best_day = maxval(r%values, mask=.not. is_nan(r%values))
   self%worst_day = minval(r%values, mask=.not. is_nan(r%values))
end if
self%cagr = calc_cagr(dp_)
self%incep = self%cagr
self%drawdown = to_drawdown_series(dp_)
self%max_drawdown = minval(self%drawdown%values, mask=.not. is_nan(self%drawdown%values))
self%drawdown_details = drawdown_details(self%drawdown)
if (size(self%drawdown_details%start) > 0) then
   self%avg_drawdown = nan_mean(self%drawdown_details%drawdown)
   self%avg_drawdown_days = real(sum(self%drawdown_details%length), dp)/size(self%drawdown_details%length)
end if
self%calmar = self%cagr/abs(self%max_drawdown)
if (typical < 2.0_dp .and. n_obs(r) >= 4) then
   self%daily_skew = nan_skew(r%values)
   if (count(.not. is_nan(r%values) .and. r%values /= 0.0_dp) > 0) self%daily_kurt = nan_kurt(r%values)
end if
mr = to_returns(mp)
self%monthly_returns = mr
if (n_obs(mr) < 2) return
yr = to_returns(yp)
if (typical < 32.0_dp) then
   self%monthly_mean = nan_mean(mr%values)*12
   self%monthly_vol = nan_std(mr%values)*sqrt(12.0_dp)
   er = to_excess_returns(mr, self%rf, 12.0_dp)
   self%monthly_sharpe = sharpe_of(er%values, 12.0_dp)
   self%monthly_sortino = sortino_of(er%values, 12.0_dp)
   self%best_month = maxval(mr%values, mask=.not. is_nan(mr%values))
   self%worst_month = minval(mr%values, mask=.not. is_nan(mr%values))
   if (count(.not. is_nan(mr%values)) > 0) self%pos_month_perc = &
      real(count(mr%values > 0.0_dp), dp)/count(.not. is_nan(mr%values))
   self%avg_up_month = nan_mean(pack(mr%values, mr%values > 0.0_dp))
   self%avg_down_month = nan_mean(pack(mr%values, mr%values <= 0.0_dp))
   ! monthly return table
   allocate (years(0))
   do i = 1, n_obs(mr)
      call date_to_ymd(mr%dates(i), y, m, d)
      if (.not. any(years == y)) years = [years, y]
   end do
   nt = size(years)
   deallocate (self%table_years, self%return_table)
   self%table_years = years
   allocate (self%return_table(nt, 13))
   self%return_table = 0.0_dp
   do i = 1, n_obs(mr)
      call date_to_ymd(mr%dates(i), y, m, d)
      j = findloc(years, y, dim=1)
      self%return_table(j, m) = mr%values(i)
   end do
   call date_to_ymd(mr%dates(1), y, m, d)
   self%return_table(findloc(years, y, dim=1), m) = mp%values(1)/dp_%values(1) - 1.0_dp
   do i = 1, n_obs(yr)
      call date_to_ymd(yr%dates(i), y, m, d)
      j = findloc(years, y, dim=1)
      if (j == 0) cycle
      if (is_nan(yr%values(i)) .and. .not. is_nan(yp%values(i))) then
         self%return_table(j, 13) = current_period_return(subset(dp_, dp_%dates <= yr%dates(i)), &
            tseries(yp%dates(1:i), yp%values(1:i)))
      else
         self%return_table(j, 13) = yr%values(i)
      end if
   end do
end if
if (typical < 93.0_dp) then
   denom = lookback_prices(dp_, 3)
   if (n_obs(denom) > 0) self%three_month = dp_%values(n_obs(dp_))/denom%values(n_obs(denom)) - 1.0_dp
end if
if (typical < 32.0_dp .and. n_obs(mr) >= 4) then
   self%monthly_skew = nan_skew(mr%values)
   if (count(.not. is_nan(mr%values) .and. mr%values /= 0.0_dp) > 0) self%monthly_kurt = nan_kurt(mr%values)
end if
if (typical < 185.0_dp) then
   denom = lookback_prices(dp_, 6)
   if (n_obs(denom) > 0) self%six_month = dp_%values(n_obs(dp_))/denom%values(n_obs(denom)) - 1.0_dp
end if
if (typical < 367.0_dp) then
   self%yearly_returns = yr
   if (n_obs(yr) < 2) return
   denom = lookback_prices(dp_, 12)
   if (n_obs(denom) > 0) self%one_year = dp_%values(n_obs(dp_))/denom%values(n_obs(denom)) - 1.0_dp
   self%yearly_mean = nan_mean(yr%values)
   self%yearly_vol = nan_std(yr%values)
   er = to_excess_returns(yr, self%rf, 1.0_dp)
   self%yearly_sharpe = sharpe_of(er%values, 1.0_dp)
   self%yearly_sortino = sortino_of(er%values, 1.0_dp)
   self%best_year = maxval(yr%values, mask=.not. is_nan(yr%values))
   self%worst_year = minval(yr%values, mask=.not. is_nan(yr%values))
   if (count(.not. is_nan(yr%values)) > 0) self%win_year_perc = &
      real(count(yr%values > 0.0_dp), dp)/count(.not. is_nan(yr%values))
   if (n_obs(mr) > 12) then
      allocate (v(n_obs(mp) - 12))
      v = mp%values(13:)/mp%values(1:n_obs(mp) - 12)
      v = pack(v, .not. is_nan(v))
      if (size(v) > 0) self%twelve_month_win_perc = real(count(v > 1.0_dp), dp)/size(v)
   end if
end if
if (typical < 1097.0_dp) then
   if (n_obs(yr) < 3) return
   self%three_year = lookback_cagr(dp_, 3, typical)
end if
if (typical < 367.0_dp) then
   if (n_obs(yr) < 4) return
   self%yearly_skew = nan_skew(yr%values)
   if (count(.not. is_nan(yr%values) .and. yr%values /= 0.0_dp) > 0) self%yearly_kurt = nan_kurt(yr%values)
end if
if (typical < 1828.0_dp) then
   if (n_obs(yr) < 5) return
   self%five_year = lookback_cagr(dp_, 5, typical)
end if
if (typical < 3654.0_dp) then
   if (n_obs(yr) < 10) return
   self%ten_year = lookback_cagr(dp_, 10, typical)
end if
end subroutine calculate

subroutine reset_stats(s)
type(performance_stats), intent(inout) :: s
s%total_return = nan(); s%cagr = nan(); s%incep = nan(); s%max_drawdown = nan()
s%calmar = nan(); s%mtd = nan(); s%three_month = nan(); s%six_month = nan(); s%ytd = nan()
s%one_year = nan(); s%three_year = nan(); s%five_year = nan(); s%ten_year = nan()
s%daily_sharpe = nan(); s%daily_sortino = nan(); s%daily_mean = nan(); s%daily_vol = nan()
s%daily_skew = nan(); s%daily_kurt = nan(); s%best_day = nan(); s%worst_day = nan()
s%monthly_sharpe = nan(); s%monthly_sortino = nan(); s%monthly_mean = nan(); s%monthly_vol = nan()
s%monthly_skew = nan(); s%monthly_kurt = nan(); s%best_month = nan(); s%worst_month = nan()
s%yearly_sharpe = nan(); s%yearly_sortino = nan(); s%yearly_mean = nan(); s%yearly_vol = nan()
s%yearly_skew = nan(); s%yearly_kurt = nan(); s%best_year = nan(); s%worst_year = nan()
s%avg_drawdown = nan(); s%avg_drawdown_days = nan(); s%avg_up_month = nan()
s%avg_down_month = nan(); s%win_year_perc = nan(); s%twelve_month_win_perc = nan()
s%pos_month_perc = nan()
s%returns = empty_series(); s%monthly_returns = empty_series(); s%yearly_returns = empty_series()
s%drawdown = empty_series()
s%drawdown_details%start = [integer ::]
s%drawdown_details%end = [integer ::]
s%drawdown_details%length = [integer ::]
s%drawdown_details%drawdown = [real(kind=dp) ::]
end subroutine reset_stats

!> the statistic with the given key (as in ffn: 'cagr', 'daily_sharpe', ...)
real(kind=dp) function ps_stat(self, key) result(v)
class(performance_stats), intent(in) :: self
character(len=*), intent(in) :: key
select case (key)
case ('start'); v = self%start
case ('end'); v = self%end
case ('rf'); v = self%rf
case ('total_return'); v = self%total_return
case ('cagr'); v = self%cagr
case ('incep'); v = self%incep
case ('max_drawdown'); v = self%max_drawdown
case ('calmar'); v = self%calmar
case ('mtd'); v = self%mtd
case ('three_month'); v = self%three_month
case ('six_month'); v = self%six_month
case ('ytd'); v = self%ytd
case ('one_year'); v = self%one_year
case ('three_year'); v = self%three_year
case ('five_year'); v = self%five_year
case ('ten_year'); v = self%ten_year
case ('daily_sharpe'); v = self%daily_sharpe
case ('daily_sortino'); v = self%daily_sortino
case ('daily_mean'); v = self%daily_mean
case ('daily_vol'); v = self%daily_vol
case ('daily_skew'); v = self%daily_skew
case ('daily_kurt'); v = self%daily_kurt
case ('best_day'); v = self%best_day
case ('worst_day'); v = self%worst_day
case ('monthly_sharpe'); v = self%monthly_sharpe
case ('monthly_sortino'); v = self%monthly_sortino
case ('monthly_mean'); v = self%monthly_mean
case ('monthly_vol'); v = self%monthly_vol
case ('monthly_skew'); v = self%monthly_skew
case ('monthly_kurt'); v = self%monthly_kurt
case ('best_month'); v = self%best_month
case ('worst_month'); v = self%worst_month
case ('yearly_sharpe'); v = self%yearly_sharpe
case ('yearly_sortino'); v = self%yearly_sortino
case ('yearly_mean'); v = self%yearly_mean
case ('yearly_vol'); v = self%yearly_vol
case ('yearly_skew'); v = self%yearly_skew
case ('yearly_kurt'); v = self%yearly_kurt
case ('best_year'); v = self%best_year
case ('worst_year'); v = self%worst_year
case ('avg_drawdown'); v = self%avg_drawdown
case ('avg_drawdown_days'); v = self%avg_drawdown_days
case ('avg_up_month'); v = self%avg_up_month
case ('avg_down_month'); v = self%avg_down_month
case ('win_year_perc'); v = self%win_year_perc
case ('twelve_month_win_perc'); v = self%twelve_month_win_perc
case ('pos_month_perc'); v = self%pos_month_perc
case default
   call ffn_error('unknown statistic '//key)
end select
end function ps_stat

!> lookback returns: mtd, 3m, 6m, ytd, 1y, 3y, 5y, 10y, incep
function ps_lookback_returns(self) result(v)
class(performance_stats), intent(in) :: self
real(kind=dp) :: v(9)
v = [self%mtd, self%three_month, self%six_month, self%ytd, self%one_year, self%three_year, &
   self%five_year, self%ten_year, self%cagr]
end function ps_lookback_returns

!> the formatted statistic of a table row
function formatted(s, k) result(t)
type(performance_stats), intent(in) :: s
integer, intent(in) :: k
character(len=:), allocatable :: t
select case (trim(stat_formats(k)))
case ('dt')
   t = date_str(nint(s%stat(trim(stat_keys(k)))))
case ('p')
   t = fmtp(s%stat(trim(stat_keys(k))))
case default
   t = fmtn(s%stat(trim(stat_keys(k))))
end select
end function formatted

!> quote a CSV field if it contains the separator, a quote or a newline
function quote(text, sep) result(t)
character(len=*), intent(in) :: text, sep
character(len=:), allocatable :: t
integer :: i
if (index(text, sep) > 0 .or. index(text, '"') > 0) then
   t = '"'
   do i = 1, len(text)
      if (text(i:i) == '"') then
         t = t//'""'
      else
         t = t//text(i:i)
      end if
   end do
   t = t//'"'
else
   t = text
end if
end function quote

!> the statistics table as CSV, as ffn PerformanceStats.to_csv: to the file path,
!> or to unit (standard output by default)
subroutine ps_to_csv(self, path, unit, sep)
class(performance_stats), intent(in) :: self
character(len=*), intent(in), optional :: path, sep
integer, intent(in), optional :: unit
character(len=:), allocatable :: s
integer :: u, k
s = ','
if (present(sep)) s = sep
call open_output(path, unit, u)
write (u, '(a)') 'Stat'//s//quote(self%name, s)
do k = 1, n_stat_rows - 1
   if (len_trim(stat_keys(k)) == 0) then
      write (u, '(a)') s
   else
      write (u, '(a)') trim(stat_names(k))//s//formatted(self, k)
   end if
end do
if (present(path)) close (u)
end subroutine ps_to_csv

subroutine open_output(path, unit, u)
character(len=*), intent(in), optional :: path
integer, intent(in), optional :: unit
integer, intent(out) :: u
u = 6
if (present(unit)) u = unit
if (present(path)) open (newunit=u, file=path, status='replace', action='write')
end subroutine open_output

!> the monthly return table (percent, 2 decimals) as CSV: Year, Jan ... Dec, YTD
subroutine ps_write_return_table(self, path, unit, sep)
class(performance_stats), intent(in) :: self
character(len=*), intent(in), optional :: path, sep
integer, intent(in), optional :: unit
character(len=3), parameter :: months(13) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', &
   'Aug', 'Sep', 'Oct', 'Nov', 'Dec', 'YTD']
character(len=:), allocatable :: s, line
integer :: u, i, j
character(len=12) :: buf
s = ','
if (present(sep)) s = sep
call open_output(path, unit, u)
line = 'Year'
do j = 1, 13
   line = line//s//months(j)
end do
write (u, '(a)') line
do i = 1, size(self%table_years)
   write (buf, '(i0)') self%table_years(i)
   line = trim(buf)
   do j = 1, 13
      if (is_nan(self%return_table(i, j))) then
         line = line//s//'-'
      else
         line = line//s//fixed(100.0_dp*self%return_table(i, j), 2)
      end if
   end do
   write (u, '(a)') line
end do
if (present(path)) close (u)
end subroutine ps_write_return_table

!> print a summary, as ffn display
subroutine ps_display(self, unit)
class(performance_stats), intent(in) :: self
integer, intent(in), optional :: unit
integer :: u, k
u = 6
if (present(unit)) u = unit
write (u, '(a)') 'Stats for '//self%name//' from '//date_str(self%start)//' - '//date_str(self%end)
write (u, '(a)') 'Annual risk-free rate considered: '//fmtp(self%rf)
do k = 4, n_stat_rows - 1
   if (len_trim(stat_keys(k)) == 0) then
      write (u, '(a)') ''
   else
      write (u, '(a24,2x,a)') stat_names(k), formatted(self, k)
   end if
end do
end subroutine ps_display

!-----------------------------------------------------------------------------
! group_stats
!-----------------------------------------------------------------------------

!> statistics of several price series (each on its own dates)
subroutine gs_init(self, prices, annualization_factor)
class(group_stats), intent(inout) :: self
type(tseries), intent(in) :: prices(:)
real(kind=dp), intent(in), optional :: annualization_factor
integer :: k, j
allocate (self%names(size(prices)))
do k = 1, size(prices)
   self%names(k) = series_name(prices(k))
   do j = 1, k - 1
      if (self%names(j) == self%names(k)) call ffn_error('One or more data series provided '// &
         'have same name! Please provide unique names')
   end do
end do
self%prices_full = merge_series(prices)
self%rf = 0.0_dp
if (allocated(self%stats)) deallocate (self%stats)
allocate (self%stats(size(prices)))
do k = 1, size(prices)
   call self%stats(k)%init(drop_nan(frame_column(self%prices_full, k)), self%rf, &
      annualization_factor, trim(self%names(k)))
end do
end subroutine gs_init

subroutine gs_set_riskfree_rate(self, rf)
class(group_stats), intent(inout) :: self
real(kind=dp), intent(in) :: rf
integer :: k
self%rf = rf
do k = 1, size(self%stats)
   call self%stats(k)%set_riskfree_rate(rf)
end do
end subroutine gs_set_riskfree_rate

subroutine gs_set_date_range(self, start, end)
class(group_stats), intent(inout) :: self
integer, intent(in), optional :: start, end
integer :: k
do k = 1, size(self%stats)
   call self%stats(k)%set_date_range(start, end)
end do
end subroutine gs_set_date_range

!> the rows of the group table: the rows of performance_stats with the daily
!> Sharpe and Sortino ratios also inserted after the total return
function group_stat_rows() result(rows)
integer :: rows(n_stat_rows + 1)
integer :: i
rows(1:5) = [(i, i=1, 5)]
rows(6) = 20 ! daily_sharpe
rows(7) = 21 ! daily_sortino
rows(8:) = [(i, i=6, n_stat_rows - 1)]
end function group_stat_rows

!> the statistics of all series as CSV (a column per series), as ffn
!> GroupStats.to_csv
subroutine gs_to_csv(self, path, unit, sep)
class(group_stats), intent(in) :: self
character(len=*), intent(in), optional :: path, sep
integer, intent(in), optional :: unit
character(len=:), allocatable :: s, line
integer, allocatable :: rows(:)
integer :: u, i, k, j
s = ','
if (present(sep)) s = sep
call open_output(path, unit, u)
line = 'Stat'
do j = 1, size(self%stats)
   line = line//s//quote(trim(self%names(j)), s)
end do
write (u, '(a)') line
rows = group_stat_rows()
do i = 1, size(rows)
   k = rows(i)
   if (len_trim(stat_keys(k)) == 0) then
      write (u, '(a)') repeat(s, size(self%stats))
   else
      line = trim(stat_names(k))
      do j = 1, size(self%stats)
         line = line//s//formatted(self%stats(j), k)
      end do
      write (u, '(a)') line
   end if
end do
if (present(path)) close (u)
end subroutine gs_to_csv

subroutine gs_display(self, unit)
class(group_stats), intent(in) :: self
integer, intent(in), optional :: unit
integer :: u, i, k, j
integer, allocatable :: rows(:)
character(len=:), allocatable :: line
u = 6
if (present(unit)) u = unit
line = repeat(' ', 26)
do j = 1, size(self%stats)
   line = line//adjustr(self%names(j)(1:14))
end do
write (u, '(a)') line
rows = group_stat_rows()
do i = 1, size(rows)
   k = rows(i)
   if (len_trim(stat_keys(k)) == 0) then
      write (u, '(a)') ''
   else
      line = stat_names(k)//'  '
      do j = 1, size(self%stats)
         line = line//adjustr(pad(formatted(self%stats(j), k), 14))
      end do
      write (u, '(a)') line
   end if
end do
contains
function pad(t, n) result(p)
character(len=*), intent(in) :: t
integer, intent(in) :: n
character(len=n) :: p
p = t
end function pad
end subroutine gs_display

!> performance statistics of one series (ffn calc_stats)
function calc_stats(prices, annualization_factor) result(s)
type(tseries), intent(in) :: prices
real(kind=dp), intent(in), optional :: annualization_factor
type(performance_stats) :: s
call s%init(prices, annualization_factor=annualization_factor)
end function calc_stats

end module fffn_perf
