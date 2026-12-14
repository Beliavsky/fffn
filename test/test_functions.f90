!> ffn functions, weights and overfitting statistics against ffn
module functions_test_helpers
use ffn
implicit none
contains
function sharpe252(x) result(v)
type(tseries), intent(in) :: x
real(kind=dp) :: v
v = calc_sharpe(x, nperiods=252.0_dp)
end function sharpe252
end module functions_test_helpers

program test_functions
use ffn
use fffn_test_utils
use functions_test_helpers
implicit none
type(tseries) :: a, b, c, ra, rb, rad, rbd, x
type(tframe) :: f
type(drawdown_episodes) :: dd
type(int_list), allocatable :: cl(:)
type(pbo_result) :: pbo
type(mt19937) :: g
character(len=label_len), allocatable :: names(:)
type(tseries), allocatable :: cols(:)
real(kind=dp), allocatable :: rets(:, :), flat(:), m(:, :)
real(kind=dp) :: ths(3)
integer :: i, k, n
character(len=8) :: thn(3) = ['0.3     ', '0.5     ', '0.8     ']
integer, allocatable :: idx(:)

call load_reference()
call load_prices()
a = prices(1)
b = prices(2)
c = prices(3)
ra = to_returns(a)
rb = to_returns(b)
rad = drop_nan(ra)
rbd = drop_nan(rb)
call check_series('to_returns', ra)
call check_series('to_log_returns', to_log_returns(a))
call check_series('to_price_index', to_price_index(ra))
call check_series('to_price_index.dropna', to_price_index(rad, 1000.0_dp))
call check_series('rebase', rebase(a))
call check_series('drawdown', to_drawdown_series(a))
call check('max_drawdown', [calc_max_drawdown(a), calc_max_drawdown(b), calc_max_drawdown(c)])
call check('cagr', [calc_cagr(a), calc_cagr(b), calc_cagr(c)])
call check('total_return', [calc_total_return(a), calc_total_return(b), calc_total_return(c)])
call check('sharpe', [calc_sharpe(rad, nperiods=252.0_dp), calc_sharpe(rad, 0.02_dp, 252.0_dp), &
   calc_sharpe(rad, nperiods=252.0_dp, annualize_=.false.)])
call check('sortino', [calc_sortino_ratio(rad, nperiods=252.0_dp), &
   calc_sortino_ratio(rad, 0.02_dp, 252.0_dp)])
call check('calmar', [calc_calmar_ratio(a), calc_calmar_ratio(b), calc_calmar_ratio(c)])
call check('information_ratio', [calc_information_ratio(rad, rbd)])
call check('prob_mom', [calc_prob_mom(rad, rbd)], 1.0e-9_dp, 1.0e-9_dp)
call check('ulcer', [to_ulcer_index(a), to_ulcer_index(b)])
call check('upi', [to_ulcer_performance_index(a), to_ulcer_performance_index(b, 0.01_dp)])
call check('pain', [to_pain_index(a), to_pain_index(b)])
call check('pain_ratio', [to_pain_ratio(a), to_pain_ratio(b, 0.01_dp)])
call check_series('asfreq.QE', asfreq_actual(a, 'QE'))
call check_series('winsorize', winsorize(rad, 0.05_dp))
call check_series('rescale', rescale(a, 0.0_dp, 1.0_dp))
call check('annualize', annualize([0.05_dp, 0.1_dp, -0.02_dp], [30.0_dp, 91.0_dp, 182.0_dp]))
call check('deannualize', deannualize([0.05_dp, 0.1_dp, -0.02_dp], 12.0_dp))
x = to_monthly(b)
call check('nperiods', [infer_nperiods(rad%dates), infer_nperiods(x%dates), &
   infer_nperiods(bdate_range(parse_date('2020-01-01'), parse_date('2020-02-11'))), &
   infer_nperiods([(parse_date('2020-01-05') + 7*i, i=0, 9)]), &
   infer_nperiods(date_range(parse_date('2020-03-31'), parse_date('2022-06-30'), 'QE')), &
   infer_nperiods([(parse_date('2020-01-01') + 2*i, i=0, 9)])])
call check('num_days', [get_num_days_required(90), get_num_days_required(365, 'm'), &
   get_num_days_required(730, 'y')])
dd = drawdown_details(to_drawdown_series(a))
call check('dd.start', real(dd%start, dp))
call check('dd.value', dd%drawdown)

! weights
f = merge_series([a, b, c])
rets = f%values(2:, :)/f%values(:size(f%values, 1) - 1, :) - 1.0_dp
call check('w.inv_vol', calc_inv_vol_weights(rets))
call check('w.mean_var', calc_mean_var_weights(rets), 1.0e-8_dp, 1.0e-8_dp)
call check('w.mean_var.std', calc_mean_var_weights(rets, 0.1_dp, 0.6_dp, covar_method='standard'), &
   1.0e-8_dp, 1.0e-8_dp)
call check('w.erc', calc_erc_weights(rets))
call check('w.erc.std', calc_erc_weights(rets, covar_method='standard'))
call check('w.erc.rw', calc_erc_weights(rets, risk_weights=[1.0_dp, 2.0_dp, 3.0_dp]))
call check('w.erc.slsqp', calc_erc_weights(rets, risk_parity_method='slsqp'), 1.0e-6_dp, 1.0e-6_dp)
m = ledoit_wolf(rets)
call check('lw', reshape(transpose(m), [size(m)]))
call check('w.limit', limit_weights([0.5_dp, 0.3_dp, 0.1_dp, 0.05_dp, 0.05_dp], 0.3_dp))
call check('w.limit2', limit_weights([0.7_dp, 0.1_dp, 0.1_dp, 0.05_dp, 0.05_dp], 0.25_dp))
call read_series_table('data/cluster_returns.csv', names, cols)
deallocate (rets)
allocate (rets(size(cols(1)%values), size(cols)))
do k = 1, size(cols)
   rets(:, k) = cols(k)%values
end do
ths = [0.3_dp, 0.5_dp, 0.8_dp]
do i = 1, 3
   cl = calc_ftca(rets, ths(i))
   allocate (flat(0))
   do k = 1, size(cl)
      flat = [flat, real(size(cl(k)%items), dp), real(cl(k)%items, dp)]
   end do
   call check('ftca.'//trim(thn(i)), flat)
   deallocate (flat)
end do

! overfitting statistics
call check('expected_max_sharpe', [calc_expected_max_sharpe(1, 0.5_dp), calc_expected_max_sharpe(2, 0.5_dp), &
   calc_expected_max_sharpe(10, 0.5_dp), calc_expected_max_sharpe(100, 0.5_dp)], 1.0e-9_dp, 1.0e-9_dp)
call check('dsr', [calc_deflated_sharpe_ratio(rad, [0.5_dp, 0.8_dp, 1.1_dp, 0.3_dp, 0.9_dp, 1.4_dp, 0.2_dp], &
   nperiods=252.0_dp), calc_deflated_sharpe_ratio(rad, [0.02_dp, 0.05_dp, 0.01_dp, 0.03_dp], &
   nperiods=252.0_dp, annualized_trials=.false.)], 1.0e-9_dp, 1.0e-9_dp)
call read_series_table('data/trial_returns.csv', names, cols)
deallocate (rets)
allocate (rets(size(cols(1)%values), size(cols)))
do k = 1, size(cols)
   rets(:, k) = cols(k)%values
end do
pbo = calc_prob_backtest_overfitting(rets, 8)
call check('pbo', [pbo%pbo, pbo%mean_oos_rank])
call check('pbo.logits', pbo%logits)
pbo = calc_prob_backtest_overfitting(rets(:, 1:6), 16)
call check('pbo16', [pbo%pbo])
call check('resample', resample_returns(rad, sharpe252, 3, 20))
call g%seed(5_8)
n = 10
allocate (idx(n))
do i = 1, n
   idx(i) = g%randint(1000)
end do
call check('randint', real(idx, dp))

! literature reference values (Bacon 2008 and others, as in ffn's tests)
call literature('bacon_monthly')
call literature('tiny_sample_n7')
call literature('gaussian_n500')
call literature('student_t3')
call literature('left_skewed')
call finish_tests()

contains

subroutine literature(fx)
character(len=*), intent(in) :: fx
type(tseries) :: r, p
real(kind=dp) :: np_
real(kind=dp), allocatable :: v(:)
integer :: d0
r%dates = nint(ref('fixture.'//fx//'.d'))
r%values = ref('fixture.'//fx//'.v')
v = ref('fixture.'//fx//'.periods')
np_ = v(1)
d0 = parse_date('1999-12-31') ! one month or business day before the first return
p%dates = [d0, r%dates]
p%values = [1.0_dp, [(product(1.0_dp + r%values(1:i)), i=1, n_obs(r))]]
if (has_ref('metric.return_annual.'//fx)) call check('metric.return_annual.'//fx, [calc_cagr(p)], &
   1.0e-12_dp, 1.0e-9_dp)
if (has_ref('metric.sharpe_annual.'//fx)) call check('metric.sharpe_annual.'//fx, &
   [calc_sharpe(r, nperiods=np_)], 1.0e-12_dp, 1.0e-9_dp)
if (has_ref('metric.sortino_annual.'//fx)) call check('metric.sortino_annual.'//fx, &
   [calc_sortino_ratio(r, nperiods=np_)], 1.0e-12_dp, 1.0e-9_dp)
if (has_ref('metric.max_drawdown.'//fx)) call check('metric.max_drawdown.'//fx, &
   [calc_max_drawdown(p)], 1.0e-12_dp, 1.0e-9_dp)
if (has_ref('metric.calmar.'//fx)) call check('metric.calmar.'//fx, [calc_calmar_ratio(p)], &
   1.0e-12_dp, 1.0e-9_dp)
end subroutine literature

end program test_functions
