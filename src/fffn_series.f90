!> Time series and frames of series with daily dates.
!>
!> A tseries has integer dates (days since 1970-01-01, the pandas epoch; see
!> fffn_dates) in increasing order and real values, NaN for missing ones. A tframe
!> holds several series on common dates, as columns, like a pandas DataFrame.
module fffn_series
use fffn_kinds, only: dp, nan, is_nan, is_finite
use fffn_dates, only: date_str, searchsorted_right, searchsorted_left
implicit none
private
public :: dp, tseries, tframe, n_obs, empty_series, subset, drop_nan, union_dates, reindex, &
   ffill, bfill, last_valid, first_valid, merge_series, frame_column, ffn_error, ts_print, &
   series_name, frame_from_matrix

type :: tseries
   integer, allocatable :: dates(:)
   real(kind=dp), allocatable :: values(:)
   character(len=:), allocatable :: name
end type tseries

type :: tframe
   integer, allocatable :: dates(:)
   real(kind=dp), allocatable :: values(:, :)  !< (date, column)
   character(len=64), allocatable :: names(:)
end type tframe

contains

!> stop with an error message (Python's ValueError and the like)
subroutine ffn_error(msg)
character(len=*), intent(in) :: msg
write (*, '(a)') 'fffn error: '//trim(msg)
error stop 1
end subroutine ffn_error

pure integer function n_obs(x)
type(tseries), intent(in) :: x
if (allocated(x%dates)) then
   n_obs = size(x%dates)
else
   n_obs = 0
end if
end function n_obs

!> the name of a series ('' if none)
pure function series_name(x) result(s)
type(tseries), intent(in) :: x
character(len=:), allocatable :: s
if (allocated(x%name)) then
   s = x%name
else
   s = ''
end if
end function series_name

pure function empty_series() result(y)
type(tseries) :: y
allocate (y%dates(0), y%values(0))
end function empty_series

!> the observations where mask is true
pure function subset(x, mask) result(y)
type(tseries), intent(in) :: x
logical, intent(in) :: mask(:)
type(tseries) :: y
y%dates = pack(x%dates, mask)
y%values = pack(x%values, mask)
if (allocated(x%name)) y%name = x%name
end function subset

!> the observations with non-NaN values
pure function drop_nan(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = subset(x, .not. is_nan(x%values))
end function drop_nan

!> sorted union of two increasing date vectors
pure function union_dates(a, b) result(u)
integer, intent(in) :: a(:), b(:)
integer, allocatable :: u(:)
integer :: tmp(size(a) + size(b))
integer :: i, j, k
i = 1; j = 1; k = 0
do while (i <= size(a) .or. j <= size(b))
   k = k + 1
   if (j > size(b)) then
      tmp(k) = a(i); i = i + 1
   else if (i > size(a)) then
      tmp(k) = b(j); j = j + 1
   else if (a(i) < b(j)) then
      tmp(k) = a(i); i = i + 1
   else if (b(j) < a(i)) then
      tmp(k) = b(j); j = j + 1
   else
      tmp(k) = a(i); i = i + 1; j = j + 1
   end if
end do
u = tmp(1:k)
end function union_dates

!> values of x on the given dates (fill where a date is not in x)
pure function reindex(x, dates, fill) result(y)
type(tseries), intent(in) :: x
integer, intent(in) :: dates(:)
real(kind=dp), intent(in) :: fill
type(tseries) :: y
integer :: i, j
y%dates = dates
allocate (y%values(size(dates)))
j = 1
do i = 1, size(dates)
   do while (j <= n_obs(x))
      if (x%dates(j) >= dates(i)) exit
      j = j + 1
   end do
   y%values(i) = fill
   if (j <= n_obs(x)) then
      if (x%dates(j) == dates(i)) y%values(i) = x%values(j)
   end if
end do
if (allocated(x%name)) y%name = x%name
end function reindex

!> carry the last non-NaN value forward
pure function ffill(v) result(w)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: w(size(v))
integer :: i
w = v
do i = 2, size(v)
   if (is_nan(w(i))) w(i) = w(i - 1)
end do
end function ffill

!> carry the next non-NaN value backward
pure function bfill(v) result(w)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: w(size(v))
integer :: i
w = v
do i = size(v) - 1, 1, -1
   if (is_nan(w(i))) w(i) = w(i + 1)
end do
end function bfill

pure integer function last_valid(x)
type(tseries), intent(in) :: x
integer :: i
last_valid = 0
do i = n_obs(x), 1, -1
   if (.not. is_nan(x%values(i))) then
      last_valid = i
      return
   end if
end do
end function last_valid

pure integer function first_valid(x)
type(tseries), intent(in) :: x
integer :: i
first_valid = 0
do i = 1, n_obs(x)
   if (.not. is_nan(x%values(i))) then
      first_valid = i
      return
   end if
end do
end function first_valid

!> the series as columns on the union of their dates (ffn merge, an outer join)
function merge_series(series) result(f)
type(tseries), intent(in) :: series(:)
type(tframe) :: f
type(tseries) :: r
integer :: k
allocate (f%dates(0))
do k = 1, size(series)
   f%dates = union_dates(f%dates, series(k)%dates)
end do
allocate (f%values(size(f%dates), size(series)), f%names(size(series)))
do k = 1, size(series)
   r = reindex(series(k), f%dates, nan())
   f%values(:, k) = r%values
   f%names(k) = series_name(series(k))
end do
end function merge_series

!> a frame from a matrix of values (date, column)
function frame_from_matrix(dates, values, names) result(f)
integer, intent(in) :: dates(:)
real(kind=dp), intent(in) :: values(:, :)
character(len=*), intent(in) :: names(:)
type(tframe) :: f
f%dates = dates
f%values = values
allocate (f%names(size(names)))
f%names = names
end function frame_from_matrix

!> column k of a frame as a series
function frame_column(f, k) result(x)
type(tframe), intent(in) :: f
integer, intent(in) :: k
type(tseries) :: x
x%dates = f%dates
x%values = f%values(:, k)
x%name = trim(f%names(k))
end function frame_column

!> print a series as "date value" lines
subroutine ts_print(x, unit)
type(tseries), intent(in) :: x
integer, intent(in), optional :: unit
integer :: u, i
u = 6
if (present(unit)) u = unit
do i = 1, n_obs(x)
   write (u, '(a,1x,g0.12)') date_str(x%dates(i)), x%values(i)
end do
end subroutine ts_print

end module fffn_series
