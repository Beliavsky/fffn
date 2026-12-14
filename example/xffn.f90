!> A tour of fffn on daily prices of AAPL, MSFT and C (2004-2014)
program xffn
use ffn
implicit none
character(len=label_len), allocatable :: names(:)
type(tseries), allocatable :: p(:)
type(group_stats) :: gs
type(performance_stats) :: ps
type(tframe) :: f
real(kind=dp), allocatable :: rets(:, :), w(:)
type(int_list), allocatable :: clusters(:)
integer :: k, j

call read_series_table('data/test_data.csv', names, p)
do k = 1, size(p)
   p(k)%name = trim(names(k))
end do

! statistics of the three series, as ffn's GroupStats.display / to_csv
call gs%init(p)
call gs%display()
call gs%to_csv('stats.csv')
write (*, '(/,a)') 'statistics written to stats.csv'

! monthly returns of AAPL (percent), as ffn's display_monthly_returns
call ps%init(p(1), name='AAPL')
write (*, '(/,a)') 'AAPL monthly returns (%):'
call ps%write_return_table()

! weights from the daily returns
f = merge_series(p)
rets = f%values(2:, :)/f%values(:size(f%values, 1) - 1, :) - 1.0_dp
write (*, '(/,a,3(2x,a8))') 'weights           ', (trim(names(k)), k=1, 3)
w = calc_inv_vol_weights(rets)
write (*, '(a,3f10.4)') 'inverse volatility', w
w = calc_erc_weights(rets)
write (*, '(a,3f10.4)') 'risk parity       ', w
w = calc_mean_var_weights(rets)
write (*, '(a,3f10.4)') 'maximum Sharpe    ', w
clusters = calc_ftca(rets, 0.4_dp)
write (*, '(/,a,i0,a)') 'FTCA (threshold 0.4): ', size(clusters), ' clusters'
do k = 1, size(clusters)
   write (*, '(a,i0,a,*(1x,a))') '  cluster ', k, ':', (trim(names(clusters(k)%items(j))), &
      j=1, size(clusters(k)%items))
end do

! is the Sharpe ratio of AAPL significant, given 10 strategies tried?
write (*, '(/,a,f6.3)') 'deflated Sharpe ratio of AAPL, 10 trials: ', &
   calc_deflated_sharpe_ratio(drop_nan(to_returns(p(1))), &
   [0.3_dp, 0.5_dp, 0.8_dp, 1.0_dp, 0.2_dp, 0.6_dp, 0.9_dp, 0.4_dp, 0.7_dp, 1.2_dp], nperiods=252.0_dp)
end program xffn
