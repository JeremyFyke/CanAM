#include "memory_macros.h"
!> phys_mpi contains variables which historically were contained within the 'ROW' common block. The functionality has !!
!! been expanded so that the arrays can be statically or dynamically allocated OR simply be pointer arrays. For brevity
!! and clarity, some of the source code used in this module has been moved to 'included' files. To demonstrate the
!! process of adding a new variable, consider the following example array foo with dimensions ilg and ilev.
!! 1. In declare_phys_mpi_arrays.inc add (note that some of the declaration IS case-sensitive)
!!    real ALLOCABLE_, dimension(ILG_DIM_,ILEV_DIM_) :: foo
!! 2. In allocate_phys_mpi_arrays.inc add
!!    allocate(self%almcrow(ilg,ilev));
!! 3. In deallocate_phys_mpi_arrays.inc add
!!    deallocate(self%almcrow)

module phys_mpi_mod




! Dimensions that are defined in other modules
use compar,    only : nrmfld, isaintt, kextt, isdust, isdiag, isdnum, kintt, isaintt
use msizes,    only : lonsz
use psizes_19, only : ictem, ican, ignd, levozc, levwf, levair, nlklm, levsa
use rdmod,     only : nbs, nbl

implicit none; private

type, public :: phys_mpi_options_type
  logical :: flake
  logical :: cslm
  logical :: transient_aerosol_emissions
  logical :: emists
  logical :: agcm_ctem
  logical :: explvol
  logical :: radforce
  logical :: tprhs
  logical :: qprhs
  logical :: uprhs
  logical :: vprhs
  logical :: qconsav
  logical :: tprhsc
  logical :: qprhsc
  logical :: uprhsc
  logical :: vprhsc
  logical :: xconsav
  logical :: xprhs
  logical :: xprhsc
  logical :: xtraconv
  logical :: xtrachem
  logical :: xtrapla1
  logical :: xtrapla2
  logical :: xtrals
  logical :: aodpth
  logical :: use_cosp
  logical :: xtradust
  logical :: x01
  logical :: x02
  logical :: x03
  logical :: x04
  logical :: x05
  logical :: x06
  logical :: x07
  logical :: x08
  logical :: x09
  logical :: pla
  logical :: pam
  logical :: pfrc
  logical :: rad_flux_profs

  contains

  procedure, private :: initialize => initialize_phys_mpi_options
end type phys_mpi_options_type

!> Contains various dimensions associated with arrays in phys_mpi. Default values should NOT be set here
type, public :: phys_mpi_dims_type

  ! Defined in cppdef_sizes.h
  integer :: nrfp
  integer :: ntld
  integer :: ilev
  integer :: ilg
  integer :: ntrac
  integer :: levoz
  integer :: levox
  integer :: ntlk
  integer :: ntwt

  ! Defined in compar
  integer :: nrmfld
  integer :: kextt
  integer :: isdust
  integer :: isdiag
  integer :: isdnum
  integer :: kintt
  integer :: isaintt

  ! Defined in rdmod_mod
  integer :: nbs
  integer :: nbl

  ! Defined in psizes
  integer :: ictem
  integer :: ican
  integer :: ignd
  integer :: levozc
  integer :: levwf
  integer :: levair
  integer :: nlklm

  ! Derived from other variables
  integer :: im

  ! Defined based on configuration
  integer :: levsa

  contains

  procedure, private :: initialize => initialize_phys_mpi_dims
end type phys_mpi_dims_type

!> Holds prognostic and diagnostic arrays used in the CCCma physics
type, public :: phys_mpi_type

#include 'declare_phys_mpi_arrays.inc'

  contains

  procedure, public :: constructor
  procedure, public :: deconstructor
  procedure, public :: allocate_arrays

end type phys_mpi_type
type, public :: phys_mpi_config_type

  type(phys_mpi_options_type) :: options
  type(phys_mpi_dims_type)    :: dims

  contains

  procedure :: initialize => initialize_phys_mpi_config

end type phys_mpi_config_type


!> Contains various runtime configurable parameters associated with phys_mpi
contains

!> Read in dimensions associated with all arrays in phys_mpi. Currently these are still being set
!! from CPP macros, but will someday be replaced with namelists
subroutine initialize_phys_mpi_dims( self, options, nml_unit )
  class(phys_mpi_dims_type),   intent(inout) :: self     !< phys_mpi_dims type to be initialized
  type(phys_mpi_options_type), intent(in)   :: options !< Initialized configuration type
  integer, optional,           intent(in)    :: nml_unit !< File unit of an already opened namelist

  ! Defined in a namelist, set default values here
  integer :: nrfp  = 1
  integer :: ntld  = 1
  integer :: ilev  = 49
  integer :: ilg   = 131
  integer :: ntrac = 16
  integer :: levoz = 49
  integer :: levox = 19
  integer :: ntlk  = 3
  integer :: ntwt  = 2

  namelist /phys_mpi_dims/ nrfp, ntld, ilev, ilg, ntrac, levoz, levox, ntlk, ntwt

  if (present(nml_unit)) then
    rewind(nml_unit)
    read(nml_unit, phys_mpi_dims)
  endif

  ! All code within this block can be deleted once we move away from cppdef_sizes
# ifdef _PAR_NRFP
  nrfp = _PAR_NRFP
# endif
# ifdef _PAR_NTLD
  ntld = _PAR_NTLD
# endif
# ifdef _PAR_ILEV
  ilev = _PAR_ILEV
# endif
# ifdef _PAR_NTRAC
  ntrac = _PAR_NTRAC
# endif
# ifdef _PAR_LEVOZ
  levoz = _PAR_LEVOZ
# endif
# ifdef _PAR_LEVOX
  levox = _PAR_LEVOX
# endif
# ifdef _PAR_NTLK
  ntlk = _PAR_NTLK
# endif
# ifdef _PAR_NTWT
  ntwt = _PAR_NTWT
# endif
  ! All above code can be deleted once we move away from cppdef_sizes

  ! Set fields from namelist
  self%nrfp = nrfp
  self%ntld = ntld
  self%ilev = ilev
  self%ilg  = ilg
  self%ntrac = ntrac
  self%levoz = levoz
  self%levox = levox
  self%ntlk = ntlk
  self%ntwt = ntwt

  ! Set fields from compar
  self%nrmfld = nrmfld
  self%kextt  = kextt
  self%isdust = isdust
  self%isdiag = isdiag
  self%isdnum = isdnum
  self%kintt  = kintt

  ! Set fields from rdmod
  self%nbs = nbs
  self%nbl = nbl

  ! Set in psizes
  self%ictem = ictem
  self%ican  = ican
  self%ignd  = ignd
  self%levozc = levozc
  self%isaintt = isaintt
  self%levwf   = levwf
  self%levair  = levair
  self%nlklm   = nlklm
  self%levsa = levsa

  ! Derived fom other variables
  self%im = ntld + ntlk + ntwt

  ! Configuration dependent
  if (options%explvol) then
    self%levsa = 70
  else
    self%levsa = 1
  endif

end subroutine initialize_phys_mpi_dims

!> Set runtime configurable parameters affecting phys_mpi. Currently these are being set via CPP keys, but
!! there is hope that they may actually be set from a namelist
subroutine initialize_phys_mpi_options( self, nml_unit )
  class(phys_mpi_options_type), intent(inout) :: self !< Contains all configurable parameters affecting phys_mpi
  integer, optional,           intent(in   ) :: nml_unit !< Handle to the namelist file

  logical :: flake = .false.
  logical :: cslm = .false.
  logical :: transient_aerosol_emissions = .false.
  logical :: emists = .false.
  logical :: agcm_ctem = .false.
  logical :: explvol = .false.
  logical :: radforce = .false.
  logical :: tprhs = .false.
  logical :: qprhs = .false.
  logical :: uprhs = .false.
  logical :: vprhs = .false.
  logical :: qconsav = .false.
  logical :: tprhsc = .false.
  logical :: qprhsc = .false.
  logical :: uprhsc = .false.
  logical :: vprhsc = .false.
  logical :: xconsav = .false.
  logical :: xprhs = .false.
  logical :: xprhsc = .false.
  logical :: xtraconv = .false.
  logical :: xtrachem = .false.
  logical :: xtrapla1 = .false.
  logical :: xtrapla2 = .false.
  logical :: xtrals = .false.
  logical :: aodpth = .false.
  logical :: use_cosp = .false.
  logical :: xtradust = .false.
  logical :: x01 = .false.
  logical :: x02 = .false.
  logical :: x03 = .false.
  logical :: x04 = .false.
  logical :: x05 = .false.
  logical :: x06 = .false.
  logical :: x07 = .false.
  logical :: x08 = .false.
  logical :: x09 = .false.
  logical :: pla = .false.
  logical :: pam = .false.
  logical :: pfrc = .false.
  logical :: rad_flux_profs = .false.

  namelist / phys_mpi_options / &
    flake, cslm, flake, transient_aerosol_emissions, emists, agcm_ctem, explvol, &
    radforce, tprhs, qprhs, uprhs, vprhs, qconsav, tprhsc, qprhsc, uprhsc, vprhsc, xconsav, &
    xprhs, xprhsc, xtraconv, xtrachem, xtrapla1, xtrapla2, xtrals, aodpth, use_cosp, &
    xtradust, x01, x02, x03, x04, x05, x06, x07, x08, x09, pla, pam, pfrc, rad_flux_profs

  if (present(nml_unit)) then
    rewind(nml_unit)
    read(nml_unit,nml=phys_mpi_options)
  endif

  ! -- The following line can be removed once we start using namelists
# include 'config_phys_mpi_from_macros.inc'
  self%flake = flake
  self%cslm = cslm
  self%transient_aerosol_emissions = transient_aerosol_emissions
  self%emists = emists
  self%agcm_ctem = agcm_ctem
  self%explvol = explvol
  self%radforce = radforce
  self%tprhs = tprhs
  self%qprhs = qprhs
  self%uprhs = uprhs
  self%vprhs = vprhs
  self%qconsav = qconsav
  self%tprhsc = tprhsc
  self%qprhsc = qprhsc
  self%uprhsc = uprhsc
  self%vprhsc = vprhsc
  self%xconsav = xconsav
  self%xprhs = xprhs
  self%xprhsc = xprhsc
  self%xtraconv = xtraconv
  self%xtrachem = xtrachem
  self%xtrapla1 = xtrapla1
  self%xtrapla2 = xtrapla2
  self%xtrals = xtrals
  self%aodpth = aodpth
  self%use_cosp = use_cosp
  self%xtradust = xtradust
  self%x01 = x01
  self%x02 = x02
  self%x03 = x03
  self%x04 = x04
  self%x05 = x05
  self%x06 = x06
  self%x07 = x07
  self%x08 = x08
  self%x09 = x09
  self%pla = pla
  self%pam = pam
  self%pfrc = pfrc
  self%rad_flux_profs = rad_flux_profs
end subroutine initialize_phys_mpi_options

!> Main initializer for a new instance of phys_mpi
subroutine initialize_phys_mpi_config(self, nml_unit)
  class(phys_mpi_config_type),         intent(inout) :: self     !< The instance of phys_mpi to be initialized
  integer, optional,                   intent(in   ) :: nml_unit !< File containing phys_mpi related namelists

  call self%options%initialize(nml_unit)
  call self%dims%initialize(self%options,nml_unit)

end subroutine initialize_phys_mpi_config

!> Allocate all arrays within the phys_mpi type if using dynamic allocation
subroutine allocate_arrays( self, config )
  class(phys_mpi_type),               intent(inout) :: self   !< The phys_mpi type to be all allocated
  type(phys_mpi_config_type), target, intent(in   ) :: config !< Contains runtime options and dimensions

  integer, pointer :: nrfp, ntld, ilev, ilg, ntrac, levoz, levox, nrmfld, kextt, isdust, isdiag, isdnum, &
                      kintt, nbs, nbl, ictem, ican, ignd, levozc, isaintt, levwf, levair, nlklm, im, levsa
  integer :: allocate_status

  type(phys_mpi_dims_type),    pointer :: dims
  type(phys_mpi_options_type), pointer :: options

  dims => config%dims
  options => config%options

  nrfp => dims%nrfp;    ntld => dims%ntld;     ilev => dims%ilev;     ilg => dims%ilg
  ntrac => dims%ntrac;  levoz => dims%levoz;   levox => dims%levox;   nrmfld => dims%nrmfld
  kextt  => dims%kextt; isdust => dims%isdust; isdiag => dims%isdiag; isdnum => dims%isdnum
  kintt  => dims%kintt; nbs => dims%nbs;       nbl => dims%nbl;       ictem => dims%ictem;
  ican => dims%ican;    ignd => dims%ignd;     levozc => dims%levozc; isaintt => dims%isaintt;
  levwf => dims%levwf;  levair => dims%levair; nlklm => dims%nlklm;   im => dims%im;
  levsa => dims%levsa

#ifdef _DYNAMIC_ALLOCATION
# include 'allocate_phys_mpi_arrays.inc'
#endif ! DYNAMIC_ALLOCATION

end subroutine allocate_arrays

!> Sets up the arrays in phys_mpi_vars. In the case of dynamically allocated arrays arrays are explicitly allocated.
!! For static allocation, nothing is done.
subroutine constructor( self, config )
  class(phys_mpi_type),               intent(inout) :: self   !< The phys_mpi type to be all allocated
  type(phys_mpi_config_type), target, intent(in   ) :: config !< Contains runtime options and dimensions

  type(phys_mpi_dims_type),    pointer :: dims
  type(phys_mpi_options_type), pointer :: options

  call self%allocate_arrays( config )

end subroutine constructor

!> Deallocate all the arrays used in the phys_mpi type
subroutine deconstructor(self, config)
  class(phys_mpi_type),       target, intent(inout) :: self
  type(phys_mpi_config_type), target, intent(in   ) :: config

  type(phys_mpi_options_type), pointer :: options

  options => config%options

#ifdef _DYNAMIC_ALLOCATION
# include 'deallocate_phys_mpi_arrays.inc'
#endif ! DYNAMIC_ALLOCATION

end subroutine deconstructor

end module phys_mpi_mod
! FILE HISTORY
!     * Mar 16/2019 - J. Cole     - Add  3-hour 2D fields (CF3hr,E3hr)
!     * Nov 29/2018 - J. Cole     - Add/adjust tendencies
!     * Nov 02/2018 - J. Cole     - Add radiative flux profiles
!     * Nov 03/2018 - M.Lazare.   - Added GSNO and FNLA.
!     *                           - Added 3HR save fields.
!     * Oct 01/2018 - S.Kharin.   - Add XTVIROS for sampled burdens.
!     * Aug 23/2018 - Vivek Arora - Remove PFHC and PEXF
!     * Aug 21/2018 - M.Lazare.     Remove {ALSW,ALLW}.
!     * Aug 14/2018 - M.Lazare.     Remove MASKROW,GTROL.
!     * Aug 14/2018 - M.Lazare.     Remove {GTM,SICP,SICM,SICNP,SICM}.
!     * Aug 01/2018 - M.Lazare.     Remove {OBEG,OBWG,RES,GC}.
!     * Jul 30/2018 - M.Lazare.   - Unused FMIROW removed.
!     *                           - Removed non-transient aerosol emission cpp blocks.
!     * Mar 09/2018 - M.Lazare.   - BEG  and BWG  changed from PAK/ROW to
!     *                             PAL/ROL.
!     * Feb 27/2018 - M.Lazare.   - QFSL and BEGL changed from PAK/ROW to
!     *                             PAL/ROL.
!     *                           - Added {BEGK,BWGK,BWGL,QFSO}.
!     * Feb 06/2018 - M.Lazare.    - Add {FTOX,FTOY} and {TDOX,TDOY}. Also PHIEROW.
!     * Nov 01/2017 - J. Cole.     - Add arrays to support CMIP6 stratospheric
!     *                              aerosols.
!     * Aug 10/2017 - M.Lazare.    - Add FNROT.
!     *                            - FLAK->{FLKR,FLKU}.
!     *                            - LICN->GICN.
!     *                            - Add lakes arrays.
!     *                            - WSNOROT dimension changed from
!     *                              to IM to support use over
!     *                              sea/lake ice.
!     * Aug 07/2017 - M.Lazare.    - Initial Git verison.
!     * Mar 26/2015 - M.Lazare.    Final version for gcm18:
!     *                            - Unused {CSTROL,CLTROL} removed.
!     *                            - Add (for NEMO/CICE support):
!     *                              HSEAROL,RAINSROL,SNOWSROL
!     *                              OBEGROL,OBWGROL,BEGOROL,BWGOROL,
!     *                              BEGIROL,HFLIROL,
!     *                              HSEAROL,RAINSROL,SNOWSROL.
!     *                            - Remove: FTILROW.
!     *                            - Add (for harmonization of field
!     *                              capacity and wilting point between
!     *                              CTEM and CLASS): THLWROT.
!     *                            - Add (for soil colour index look-up
!     *                              for land surface albedo):
!     *                              ALGDVROT,ALGDNROT,ALGWVROT,ALGWNROT,
!     *                              SOCIROT.
!     *                            - Add (for fractional land/water/ice):
!     *                              SALBROT,CSALROT,EMISROW,EMISROT,
!     *                              WRKAROL,WRKBROL,SNOROWO.
!     *                            - Add (for PLA):
!     *                              PSVVROW,PDEVROW,PDIVROW,PREVROW,PRIVROW.
!     * Feb 04/2014 - M.Lazare.    Interim version for gcm18:
!     *                            - NTLD_DIM_ used instead of IM for land-only
!     *                              mosaic fields.
!     *                            - FLAKROW,FLNDROW,GTROT,LICNROW added.
!     * Nov 19/2013 - M.Lazare.    Cosmetic: Remove {GFLX,GA,HBL,ILMO,PET,UE,
!     *                                      WTAB,ROFS,ROFB) "ROT" arrays.
!     * Jul 10/2013 - M.Lazare/    Previous version compak11 for gcm17:
!     *               K.Vonsalzen/ - FSF added as prognostic field
!     *               J.Cole/        rather than residual.
!     *                            - Extra diagnostic microphysics
!     *                              fields added:
!     *                              {SEDI,RLIQ,RICE,RLNC,CLIQ,CICE,
!     *                               VSEDI,RELIQ,REICE,CLDLIQ,CLDICE,CTLNC,CLLNC}.
!     *                            - New emission fields:
!     *                              {SBIO,SSHI,OBIO,OSHI,BBIO,BSHI} and
!     *                              required altitude field ALTI.
!     *                            - Many new aerosol diagnostic fields
!     *                              for PAM, including those for cpp options:
!     *                              "pfrc", "xtrapla1" and "xtrapla2".
!     *                            - The following fields were removed
!     *                              from the "aodpth" cpp option:
!     *                              {SAB1,SAB2,SAB3,SAB4,SAB5,SABT} and
!     *                              {SAS1,SAS2,SAS3,SAS4,SAS5,SAST},
!     *                              (both PAK and PAL).
!     *                            - Due to the implementation of the mosaic
!     *                              for CLASS_v3.6, prognostic fields
!     *                              were changed from PAK/ROW to PAT/ROT,
!     *                              with an extra "IM" dimension (for
!     *                              the number of mosaic tiles).
!     *                            - The instantaneous band-mean values for
!     *                              solar fields are now prognostic
!     *                              as well:{FSDB,FSFB,CSDB,CSFB,FSSB,FSSCB}.
!     *                            - Removed "histemi" fields.
!     * NB: The following are intermediate revisions to frozen gcm16 code
!     *     (upwardly compatible) to support the new CLASS version in development:
!     * Oct 19/2011 - M.Lazare.    - Add THR,THM,BI,PSIS,GRKS,THRA,HCPS,TCS,THFC,
!     *                              PSIW,ALGD,ALGW,ZBTW,ISND,IGDR.
!     * Oct 07/2011 - M.Lazare.    - Add GFLX,GA,HBL,PET,ILMO,ROFB,ROFS,UE,WTAB.
!     * Jul 13/2011 - E.Chan.      - For selected variables, add new tile
!     *                              versions (ROT) or convert from ROW to ROT.
!     *                            - Add TPND, ZPND, TAV, QAV, WSNO, TSFS.
!     * MAY 07/2012 - M.LAZARE/    PREVIOUS VERSION COMROW10 FOR GCM16:
!     *               K.VONSALZEN/ - MODIFY FIELDS TO SUPPORT A NEWER
!     *               J.COLE/        VERSION OF COSP WHICH INCLUDES
!     *               Y.PENG.        THE MODIS, MISR AND CERES AND
!     *                              SAVE THE APPROPRIATE OUTPUT.
!     *                            - REMOVE {FSA,FLA,FSTC,FLTC} AND
!     *                              REPLACE BY {FSR,OLR,FSRC,OLRC}.
!     *                            - NEW CONDITIONAL DIAGNOSTIC OUTPUT
!     *                              UNDER CONTROL OF "XTRADUST" AND
!     *                              "AODPTH".
!     *                            - ADDITIONAL MAM RADIATION OUTPUT
!     *                              FIELDS {FSAN,FLAN}.
!     *                            - ADDITIONAL CORRELATED-K OUTPUT
!     *                              FIELDS: "FLG", "FDLC" AND "FLAM".
!     *                            - "FLGROL_R" IS ACTUAL CALCULATED
!     *                              RADIATIVE FORCING TERM INSTEAD
!     *                              OF "FDLROL_R-SIGMA*T**4".
!     *                            - INCLUDE "ISEED" FOR RANDOM NUMBER
!     *                              GENERATOR SEED NOW CALCULATED
!     *                              IN MODEL DRIVER INSTEAD OF PHYSICS.
!     * MAY 02/2010 - M.LAZARE/    PREVIOUS VERSION COMROW9I FOR GCM15I:
!     *               K.VONSALZEN/ - ADD FSOPAL/FSOROL ("FSOL").
!     *               J.COLE.      - ADD FIELDS {RMIX,SMIX,RREF,SREF}
!     *                              FOR COSP INPUT, MANY FIELDS FOR
!     *                              COSP OUTPUT (WITH DIFFERENT OPTIONS)
!     *                              AND REMOVE PREVIOUS DIRECT ISCCP
!     *                              FIELDS.
!     *                            - ADD NEW DIAGNOSTIC FIELDS:
!     *                              SWA (PAK/ROW AND PAL/ROL),SWX,SWXU,
!     *                              SWXV,SRH,SRHN,SRHX,FSDC,FSSC,FDLC
!     *                              AND REMOVE: SWMX.
!     *                            - FOR CONVECTION, ADD: DMCD,DMCU AND
!     *                              REMOVE: ACMT,DCMT,SCMT,PCPS,CLDS,
!     *                              LHRD,LHRS,SHRD,SHRS.
!     *                            - ADD FIELDS FOR CTEM UNDER CONTROL
!     *                              OF NEW CPP DIRECTIVE: "COUPLER_CTEM".
!     *                            - ADD NEW FIELDS FOR COUPLER: OFSG,
!     *                              PHIS,PMSL,XSRF.
!     *                            - PREVIOUS UPDATE DIRECIVE "HISTEMI"
!     *                              CONVERTED TO CPP:
!     *                              "TRANSIENT_AEROSOL_EMISSIONS" WITH
!     *                              FURTHER CHOICE OF CPP DIRECTIVES
!     *                              "HISTEMI" FOR HISTORICAL OR
!     *                              "EMISTS" FOR FUTURE EMISSIONS.
!     *                              THE "HISTEMI" FIELDS ARE THE
!     *                              SAME AS PREVIOUSLY. FOR "EMISTS",
!     *                              THE FOLLOWING ARE ADDED (BOTH PAK/ROW
!     *                              AND PAL/ROL SINCE INTERPOLATED):
!     *                              SAIR,SSFC,SSTK,SFIR,OAIR,OSFC,OSTK,OFIR,
!     *                              BAIR,BSFC,BSTK,BFIR. THE FIRST LETTER
!     *                              INDICATES THE SPECIES ("B" FOR BLACK
!     *                              CARBON, "O" FOR ORGANIC CARBON AND
!     *                              "S" FOR SULFUR), WHILE FOR EACH OF
!     *                              THESE, THERE ARE "AIR" FOR AIRCRAFT,
!     *                              "SFC" FOR SURFACE, "STK" FOR STACK
!     *                              AND "FIR" FOR FIRE, EACH HAVING
!     *                              DIFFERENT EMISSION HEIGHTS.
!     *                            - FOR THE CHEMISTRY, THE FOLLOWING
!     *                              FIELDS HAVE BEEN ADDED:
!     *                              DDD,DDB,DDO,DDS,WDLD,WDLB,WDLO,WDLS,
!     *                              WDDD,WDDB,WDDO,WDDS,WDSD,WDSB,WDSO,
!     *                              WDSS,ESD,ESFS,EAIS,ESTS,EFIS,ESFB,
!     *                              EAIB,ESTB,EFIB,ESFO,EAIO,ESTO,EFIO
!     *                              AND THE FOLLOWING HAVE BEEN REMOVED:
!     *                              ASFS,ASHP,ASO3,AWDS,DAFX,DCFX,DDA,DDC,
!     *                              ESBT,ESFF,EOFF,EBFF,EOBB,EBBB,ESWF,
!     *                              SFD,SFS,WDDA,WDDC,WDLA,WDLC,WDSA,WDSC,
!     *                              CDPH,CLPH,CSPH.
!     *                            - FAIRPAK/FAIRROW AND FAIRPAL/FAIRROL
!     *                              ADDED FOR AIRCRAFT EMISSIONS
!     *                            - O3CPAK/O3CROW AND O3CPAL/O3CROL
!     *                              ADDED FOR CHEMICAL OZONE INTERPOLATION.
!     *                            - UPDATE DIRECTIVES TURNED INTO
!     *                              CPP DIRECTIVES.
!     * FEB 20/2009 - M.LAZARE.    PREVIOUS VERSION COMROW9H FOR GCM15H:
!     *                            - ADD NEW FIELDS FOR EMISSIONS: EOFF,
!     *                              EBFF,EOBB,EBBB.
!     *                            - ADD NEW FIELDS FOR DIAGNOSTICS OF
!     *                              CONSERVATION: QTPT,XTPT.
!     *                            - ADD NEW FIELD FOR CHEMISTRY: SFRC.
!     *                            - ADD NEW DIAGNOSTIC CLOUD FIELDS
!     *                              (USING OPTICAL DEPTH CUTOFF):
!     *                              CLDO (BOTH PAK AND PAL).
!     *                            - REORGANIZE EMISSION FORCING FIELDS
!     *                              DEPENDANT WHETHER ARE UNDER
!     *                              HISTORICAL EMISSIONS (%DF HISTEMI)
!     *                              OR NOT.
!     *                            - ADD FIELDS FOR EXPLOSIVE VOLCANOES:
!     *                              VTAU AND TROP UNDER CONTROL OF
!     *                              "%DF EXPLVOL". EACH HAVE BOTH PAK
!     *                              AND PAL.
!     * APR 21/2008 - L.SOLHEIM/   PREVIOUS VERSION COMROW9G FOR GCM15G:
!     *               M.LAZARE/    -  ADD NEW RADIATIVE FORCING ARRAYS
!     *               K.VONSALZEN/    (UNDER CONTROL OF "%DF RADFORCE").
!     *               X.MA.        - NEW DIAGNOSTIC FIELDS: WDD4,WDS4,EDSL,
!     *                              ESBF,ESFF,ESVC,ESVE,ESWF ALONG WITH
!     *                              TDEM->EDSO (UNDER CONTROL OF
!     *                              "XTRACHEM"), AS WELL AS ALMX,ALMC
!     *                              AND INSTANTANEOUS CLWT,CIDT.
!     *                            - New AEROCOM forcing fields:
!     *                              EBWA,EOWA,ESWA,EOST (each with accumulated
!     *                              and target),ESCV,EHCV,ESEV,EHEV,
!     *                              EBBT,EOBT,EBFT,EOFT,ESDT,ESIT,ESST,
!     *                              ESOT,ESPT,ESRT.
!     *                            - REMOVE UNUSED: QTPN,UTPM,VTPM,TSEM,EBC,
!     *                              EOC,EOCF,ESO2,EVOL,HVOL.
!     * Jan 11/2007 - M.Lazare/    Previous version row9f for gcm15f:
!     *               J.Cole.      - Add isccp simulator fields from
!     *                              Jason.
!     *                            - Two extra new fields ("dmc" and "smc")
!     *                              under control of "%if def,xtraconv".
!     *                            - Remove "buoy" (now in physicff).
!===================================================================
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}

