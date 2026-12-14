!> PerformanceStats and GroupStats against ffn
program test_perf
use ffn
use fffn_test_utils
implicit none
character(len=24), parameter :: keys(46) = [character(len=24) :: 'start', 'end', 'rf', &
   'total_return', 'cagr', 'max_drawdown', 'calmar', 'mtd', 'three_month', 'six_month', 'ytd', &
   'one_year', 'three_year', 'five_year', 'ten_year', 'incep', 'daily_sharpe', 'daily_sortino', &
   'daily_mean', 'daily_vol', 'daily_skew', 'daily_kurt', 'best_day', 'worst_day', &
   'monthly_sharpe', 'monthly_sortino', 'monthly_mean', 'monthly_vol', 'monthly_skew', &
   'monthly_kurt', 'best_month', 'worst_month', 'yearly_sharpe', 'yearly_sortino', 'yearly_mean', &
   'yearly_vol', 'yearly_skew', 'yearly_kurt', 'best_year', 'worst_year', 'avg_drawdown', &
   'avg_drawdown_days', 'avg_up_month', 'avg_down_month', 'win_year_perc', 'twelve_month_win_perc']
type(performance_stats) :: ps
type(group_stats) :: gs
type(tseries) :: x
character(len=4) :: names(3) = ['AAPL', 'MSFT', 'C   ']
integer :: k

call load_reference()
call load_prices()
do k = 1, 3
   call ps%init(prices(k), name=trim(names(k)))
   call record('ps.'//trim(names(k)))
   call check_series('ps.'//trim(names(k))//'.monthly_prices', ps%monthly_prices)
   call check_series('ps.'//trim(names(k))//'.yearly_prices', ps%yearly_prices)
end do
call ps%init(prices(1), rf=0.02_dp, name='AAPL')
call record('ps.AAPL.rf')
call ps%init(prices(2), name='MSFT')
call ps%set_riskfree_rate(0.03_dp)
call record('ps.MSFT.setrf')
call ps%init(prices(3), name='C')
call ps%set_date_range(parse_date('2008-03-01'), parse_date('2011-08-15'))
call record('ps.C.range')
x = asfreq_actual(prices(1), 'W')
call ps%init(x, name='AAPL')
call record('ps.AAPL.weekly')
x = to_monthly(prices(2))
call check_series('to_monthly.MSFT', x)
call ps%init(x, name='MSFT')
call record('ps.MSFT.monthly')
call ps%init(tseries(prices(3)%dates(1:300), prices(3)%values(1:300)), name='C')
call record('ps.C.short')

call gs%init(prices)
call gs%to_csv('test_group.csv')
call check_text_file('group to_csv', 'test_group.csv', 'test/csv/group.csv')
call gs%set_riskfree_rate(0.01_dp)
call gs%to_csv('test_group.csv')
call check_text_file('group to_csv (rf)', 'test_group.csv', 'test/csv/group.rf.csv')
call delete('test_group.csv')
call finish_tests()

contains

subroutine record(name)
character(len=*), intent(in) :: name
real(kind=dp) :: v(46)
integer :: i
do i = 1, 46
   v(i) = ps%stat(trim(keys(i)))
end do
call check(name//'.stats', v, 1.0e-10_dp, 1.0e-10_dp)
call check(name//'.lookback', ps%lookback_returns(), 1.0e-10_dp, 1.0e-10_dp)
if (has_ref(name//'.table')) then
   call check(name//'.table_years', real(ps%table_years, dp))
   call check(name//'.table', reshape(transpose(ps%return_table), [size(ps%return_table)]), &
      1.0e-10_dp, 1.0e-10_dp)
end if
if (has_ref(name//'.dd_start')) then
   call check(name//'.dd_start', real(ps%drawdown_details%start, dp))
   call check(name//'.dd_end', real(ps%drawdown_details%end, dp))
   call check(name//'.dd_length', real(ps%drawdown_details%length, dp))
   call check(name//'.dd_value', ps%drawdown_details%drawdown)
end if
call ps%to_csv('test_ps.csv')
call check_text_file(name//' to_csv', 'test_ps.csv', 'test/csv/'//name//'.csv')
call delete('test_ps.csv')
end subroutine record

subroutine delete(f)
character(len=*), intent(in) :: f
integer :: u, ios
open (newunit=u, file=f, status='old', iostat=ios)
if (ios == 0) close (u, status='delete')
end subroutine delete

end program test_perf
