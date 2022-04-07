!> Definition of the Physics arrays for the spectral dynamical core
module phys_arrays_mod

  use agcm_types_mod, only : options => phys_options
  use agcm_types_mod, only : dims => phys_dims

  implicit none; private

!> Holds prognostic and diagnostic arrays used in the CCCma physics
  type, public :: phys_arrays_type

#  define PHYPTRDCL
#  include "phys_arrays_gem.inc"

    contains
    procedure, public :: constructor
  end type phys_arrays_type

 contains

!> Sets up the arrays in phys_arrays_vars.
  subroutine constructor(self, fbus, fsiz, vbus, vsiz, igdrrot_fp, isndrot_fp, iseedrow_fp)
! Dimensions that are defined in other modules
    use phybus
    use compar,    only : nrmfld, kextt, isdust, isdiag, isdnum
    use msizes,    only : lonsz
    use psizes_19, only : ictem, ican, ignd, levozc, levwf, levair, nlklm
    use rdmod,     only : nbs, nbl
    use chem_params_mod, only: levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, nwflx
    use phys_parm_defs, only : switch_gas_chem

    implicit none
    class(phys_arrays_type), intent(inout) :: self

    integer, intent(in) :: fsiz !<
    integer, intent(in) :: vsiz !<
    real, target, dimension(fsiz), intent(in) :: fbus !< Physics permanent bus
    real, target, dimension(vsiz), intent(in) :: vbus !< Physics volatile bus
    real, dimension(dims%ilg, dims%ntld, ignd), intent(in) :: isndrot_fp
    real, dimension(dims%ilg, dims%ntld),       intent(in) :: igdrrot_fp
    real, dimension(dims%ilg, 4),               intent(in) :: iseedrow_fp

    integer, pointer :: nrfp, ntld, ilev, ilg, ntrac, levoz, levox, im, levsa

    nrfp => dims%nrfp;    ntld => dims%ntld;     ilev => dims%ilev;     ilg => dims%ilg
    ntrac => dims%ntrac;  levoz => dims%levoz;   levox => dims%levox;
    im => dims%im; levsa => dims%levsa

#  undef PHYPTRDCL
#  include "phys_arrays_gem.inc"

  end subroutine constructor

end module phys_arrays_mod
