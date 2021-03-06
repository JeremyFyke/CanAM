!
module mbnds
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     basic arrays for characterization of left and right boundaries
  !     for some data structures.
  !
  !     history:
  !     --------
  !     * aug 10/2006 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  implicit real (a-h,o-z), integer (i-n)
  !
  type bnds
    real :: vl !<
    real :: vr !<
  end type bnds
  type bndsp
    real, pointer :: vl !<
    real, pointer :: vr !<
  end type bndsp
  !
end module mbnds
