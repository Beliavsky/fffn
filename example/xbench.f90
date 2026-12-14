!> time 100 computations of the performance statistics of 10 years of daily prices
program xbench
use ffn
implicit none
character(len=label_len), allocatable :: names(:)
type(tseries), allocatable :: p(:)
type(performance_stats) :: ps
integer(kind=8) :: t0, t1, rate
integer :: i
call read_series_table('data/test_data.csv', names, p)
call system_clock(t0, rate)
do i = 1, 100
   call ps%init(p(1), name='AAPL')
end do
call system_clock(t1)
write (*, '(a,f8.3,a)') 'fffn: 100 performance_stats of AAPL in ', real(t1 - t0, 8)/rate, ' s'
end program xbench
