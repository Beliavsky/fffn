!> fffn: financial functions for performance measurement.
!>
!> A Fortran translation of ffn (https://github.com/pmorissette/ffn, Copyright (c)
!> 2015 Philippe Morissette, MIT license). `use ffn` gives access to everything.
module ffn
use fffn_kinds, only: nan, is_nan, is_finite
use fffn_dates, only: ymd_to_date, date_to_ymd, parse_date, date_str, weekday, add_months, &
   date_range, bdate_range
use fffn_io, only: read_series_csv, read_series_table, write_series_csv, read_csv_table, &
   write_csv_table, label_len
use fffn_series
use fffn_core
use fffn_perf
use fffn_weights
use fffn_overfit
implicit none
public
end module ffn
