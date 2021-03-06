!
module compar
  !
  implicit real (a-h,o-z),integer (i-n)
  !
  !     * basic parameters.
  !
  integer, parameter :: kextt=4 ! number of externally mixed species
  integer, parameter :: kintt=3 ! number of internally mixed species
  integer, parameter :: isaintt=3 !<
  integer, parameter :: nrmfld=2 ! maximum number of fields for
  ! averaging of results
  integer, parameter :: iavgprd=24 ! number of time steps in averaging
  ! time period
  integer, parameter :: iupdatp=12 ! number of time steps between updates
  ! of averaged results
  !
  !     * extra output.
  !
  integer, parameter :: isdnum=30 !<
  integer, parameter :: isdiag=22 !<
  logical :: kxtra1 !<
  logical :: kxtra2 !<
  !
  !     * extra output for mineral dust.
  !
  integer, parameter :: isdust=96 !<
  !
end module compar
