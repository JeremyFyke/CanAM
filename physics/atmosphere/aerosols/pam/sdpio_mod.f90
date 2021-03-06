!
module sdpio
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     arrays for model input/output of basic aerosol properties.
  !
  !     history:
  !     --------
  !     * aug 11/2006 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  implicit real (a-h,o-z), integer (i-n)
  !
  integer, parameter :: ismax=1000 ! maximum number of sections
  integer, parameter :: kmax=1000 ! maximum number of aerosol types
  type texttio
    integer :: isec !<
    real :: radb !<
    real :: dens !<
    real :: molw !<
    real :: nuio !<
    real :: dpst !<
    real :: kappa !<
    real :: stick !<
    character(len=70) :: name !<
    real, dimension(ismax) :: psim !<
  end type texttio
  type textio
    type(texttio), dimension(kmax) :: tp
  end type textio
  type(textio) :: aext
  type tinttio
    integer :: iscb !<
    integer :: isce !<
    real :: dens !<
    real :: molw !<
    real :: nuio !<
    real :: kappa !<
    character(len=70) :: name !<
  end type tinttio
  type tintio
    integer :: isec !<
    real :: radb !<
    real :: dpst !<
    real :: stick !<
    real, dimension(ismax) :: psim !<
    type(tinttio), dimension(kmax) :: tp
  end type tintio
  type(tintio) :: aint
  !
end module sdpio
