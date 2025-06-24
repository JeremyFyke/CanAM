subroutine ctm2sec(cyear,cday,csec,sec)

  !     * sept 27, 2002  - w.g. lee
  !
  !     * ctm2etm converts compact time (year,day,sec) to
  !     * total number of seconds.
  !
  !     * if input values are non-integer, subroutine aborts.
  !
  !     ------------------------------------------------------------------

  implicit none

  integer  :: m !<

  real, intent(in)    :: cyear !<
  real, intent(in)    :: cday !<
  real, intent(in)    :: csec !<
  real(kind=8), intent(out) :: sec !<

  ! * Add the following temporary variables to "intent" specifications in timeck
  real :: cyear_tmp, cday_tmp, csec_tmp

  cyear_tmp = cyear; cday_tmp = cday; csec_tmp = csec
  call timeck(cyear_tmp, cday_tmp, csec_tmp, 1)

  sec = real(csec,kind=8) + &
            (real(cday,kind=8)-1.+(real(cyear,kind=8)-1.)*365.)*86400.

  return
end subroutine ctm2sec
