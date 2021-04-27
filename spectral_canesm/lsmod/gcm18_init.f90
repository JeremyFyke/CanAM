#include "cppdef_config.h"
!! --- NEW: #define with_MPI_

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

program gcm18_init
  !
  !     * aug 18/2018 - m.lazare.     new deck to run model for kount=0 only. copy taken from
  !     *                             gcm18.dk after other "agcm_cleanup" revisions.
  !     *                             further work will follow to remove physics, dynamics etc.
  !     *                             - remove section 1-a.
  !     *                             - removed timers.
  !     *                             - remove coupler code.
  !     *                             - remove "relax" code.
  !     *                             - remove ctem code.
  !     *                             - remove river_routing code.
  !     *                             - remove biogeochem code.
  !     *                             - conditional code with kount<=kstart always done.
  !     *                             - remove parallel i/o code.
  !     *                             - remove radforce code.
  !     *                             - remove saves.
  !     *                             - remove relaxed_co2 code.
  !     *                             - remove use_cosp.
  !     *                             - remove setup for lakes code.
  !
  !     ********************************************************************
  !     * canadian spectral global atmospheric g.c.m. initialization       *
  !     * using a piecewise constant finite element vertical discretization*
  !     * with generalized staggering of variables,                        *
  !     * hybrid vertical coordinate with variable pressure level          *
  !     * at which the upper boundary condition applied,                   *
  !     * and moisture/tracer variables as q, qhyb, sl3d or slqb.          *
  !     ********************************************************************
  !     *
  !     * files...
  !     *
  !     * start  = input initial spectral fields (or restart file).
  !     * phys   = input initial physics fields.
  !     * outgcm = output forecast fields.
  !     * rstart = output restart file.
  !     * ia     = atmosphere to ocean interactive file.
  !     * outend = output multi-level tendency fields (physics/dynamics).
  !     * outinv = output file for invariant fields.
  !     *
  !     * control parameters...
  !     *
  !     * sg, sh = mid layer positions of momentum and thermodynamic variables.
  !     * lay    = definition of layer interfaces position from the mid layers
  !     * coord  = vertical coordinate is sigma or eta.
  !     * ptoit  = (plid) pressure (pa) where upper boundary condition applied.
  !     * moist  = moisture variable may be q, qhyb, sl3d, slqb.
  !     * itrvar = tracer   variable may be q, qhyb, sl3d, slqb.
  !     *
  !     * the main arrays have variable dimensions and the code must be
  !     * preprocessed before compiling **(use parmsub to preprocess)**.
  !     * a program is available to compute the appropriate sizes used in
  !     * the preprocessor **(use gcmparm)**.
  !
  !     * the model can save heating rates and/or physics tendencies
  !     * through specification of appropriate update directives. the
  !     * saving frequency is controlled by the parmsub parameter israd.
  !     *
  !     * only two time levels of spectral fields are available in core.
  !     * precip, sfc fluxes, radiation fluxes and physics tendencies are
  !     * accumulated between save intervals (normalized by save interval).
  !     * physics forcings terms on momentum, temperature and moisture are
  !     * included with forward time step by doing i/o on the grid slices
  !     * of these tendencies.
  !     *
  !     * since the transforms are vectorized across variables boundaries
  !     * care should be exerted when moving or adding members in
  !     * /sp/ and /gr/.
  !     *
  !     * if iocean /=0 , sea surface temperature are produced by an
  !     *                   external ocean model, then
  !     * if icemod /=0 , an internal interactive sea ice scheme is used.
  !     *
  !     * ilg  = first dimension of real (grid) arrays.
  !     * ilh  = first dimension of complex (fourier) arrays,
  !     *        ilh = ilg/2, exactly.
  !     * lonp = number of distinct longitudes.
  !     * lon1 = number of longitudes saved in history file, lon1=lonp+1.
  !=====================================================================
  !     * documentation comdecks.
  !
  !     * emissions data.
  !
#include "emissions_data_doc.h"
  !=====================================================================
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  use psizes_19
#if defined mam
      use mamrad_sizes
#endif
#if (defined(pla) && defined(pam))
      use compar
      use sdparm
#endif
#if defined with_solvar
      use solvar2
#endif
#ifdef with_MPI_
      use mpi
#endif
 ! This implicit declaration might be removeable
  implicit real (a - h,o - z), integer (i - n)

  external ccopy
  !
  !     * get fields.
  !
#include "com15i.h"
  !
  !     * equivilent "LS","LH" arrays for new saved gwd fields.
  !
  real :: lsb(ilev) !<
  real :: lhb(ilev) !<
#include "compak12.h"
  !
  !     * temporary fields for transform for tt,est,pt,ct,pst,press,tract
  !     * arrays to be used as temporary space by the transforms
  !     * (to hold transformed tendencies per task prior to summation).
  !
  complex, allocatable, dimension(:,:) :: sptp !<
  !
  !     * fourier arrays for legendre transform from spectral
  !     * space (physics/dynamics).
  !
  real, target  :: four1d(2, 5 * ilev + levs + ntraca * ilev + 3, nlatd, ilhd) !<

  real, target  :: four1p(2, 5 * ilev + levs + ntraca * ilev + 3, nlat,   ilh) !<
  !
  !     * fourier arrays for legendre transform to spectral
  !     * space (physics and dynamics).
  !
  real, target  :: fourd1(2, 3 * ilev + levs + ntraca * ilev + 2, nlatd, ilhd) !<

  real, target  :: fourd2(2, 3 * ilev + levs + ntraca * ilev,  nlatd, ilhd) !<

  real, target  :: fourd3(2, 2 * ilev + levs + ntraca * ilev,  nlatd, ilhd) !<
  !
  real, target  :: fourp1(2, 3 * ilev + levs + ntraca * ilev,  nlat,   ilh) !<

#ifdef with_MPI_
!
!     * pointers.
!
real, pointer :: four1dj(:,:,:,:) !<
real, pointer :: four1dm(:,:,:,:) !<
real, pointer :: four1pj(:,:,:,:) !<
real, pointer :: four1pm(:,:,:,:) !<
real, pointer :: fourd1j(:,:,:,:) !<
real, pointer :: fourd1m(:,:,:,:) !<
real, pointer :: fourd2j(:,:,:,:) !<
real, pointer :: fourd2m(:,:,:,:) !<
real, pointer :: fourd3j(:,:,:,:) !<
real, pointer :: fourd3m(:,:,:,:) !<
real, pointer :: fourp1j(:,:,:,:) !<
real, pointer :: fourp1m(:,:,:,:) !<
real, pointer , dimension(:) :: sbuf !<
#endif
  !
  !     * dynamic memory pointers for scratch array "SC".
  !
  real, allocatable, dimension(:) :: sc !<

  complex    :: pm    (rl) !<
  complex    :: cm    (rl) !<
  complex    :: tm    (rl) !<
  complex    :: esm   (rs) !<
  complex    :: tracm (rl,ntraca) !<
  complex    :: psm   (la) !<
  complex    :: phi   (rl) !<
  equivalence (pm    ,pt),(cm    ,ct)
  equivalence (tm    ,tt),(esm   ,est)
  equivalence (psm   ,pst)
  equivalence (t     ,phi)
  equivalence (tracm ,tract)

  complex    :: pmb   (rl) !<
  complex    :: cmb   (rl) !<
  complex    :: tmb   (rl) !<
  complex    :: esmb  (rs) !<
  complex    :: tracmb(rl,ntraca) !<
  complex    :: psmb  (la) !<
  complex    :: hoskf(la) !<
  complex    :: unitf(la) !<
  complex :: truncf(la) !<
  complex :: tfwrk(latotal) !<
  !
  !     * implicit arrays and utility arrays.
  !
  real, dimension(la) :: rns2la !<
  real, dimension(ilev,ilev) :: am !<
  real, dimension(ilev,ilev) :: bm !<
  real, dimension(ilev,ilev) :: cmm !<
  real  :: osii(lmtotal,ilev,ilev) !<
  real  :: del2(lmtotal) !<
  real  :: osiila(la,ilev,ilev) !<
  real  :: del2la(la) !<

  real  :: totener(ilev,7) !<
  real  :: totenerj(ilev,7,ntask_p) !<

  real, dimension(ilev,ntrac) :: tracol !<
  real, dimension(ilev,ntrac,ntask_p) :: tracolj !<

  real, dimension(ilev) :: tficql !<
  real, dimension(ilev,ntask_p) :: tficqj !<
  real  :: qmom(ilev) !<
  real  :: qmomj(ilev,ntask_p) !<
  real  :: scal(ilev) !<
  real  :: scalj(ilev,ntask_p) !<

  real :: ttot  (ntrac) !<
  real :: tscm(ntrac) !<
  real, dimension(ntrac) :: tficx !<
  real :: tficxl (ilev,ntrac) !<
  real :: tphsxl(ilev,ntrac) !<
  real :: tficxj (ilev,ntrac,ntask_p) !<
  real :: tphsxj(ilev,ntrac,ntask_p) !<
  real :: tmom (ilev,ntrac) !<
  real :: tmomj (ilev,ntrac,ntask_p) !<
  real :: tscal(ilev,ntrac) !<
  real :: tscalj(ilev,ntrac,ntask_p) !<
  !
  !     * level information for class and ozone.
  !
  integer :: lc(ican + 1) !<
  integer :: lg(ignd) !<
  integer :: lo(levoz) !<
  integer :: lochem(levozc) !<
  integer :: lct(ntld * icanp1) !<
  integer :: lgt(ntld * ignd) !<
  integer :: lctem(ntld * ictemp1) !<
  integer :: lctg(ntld * ignd * ican) !<
  integer :: lctemg(ntld * ignd * ictem) !<
  integer :: lsw(nbs) !<
  integer :: llw(nbl) !<
  integer :: lswt(im * nbs) !<
  integer :: llwt(im * nbl) !<
  integer, dimension(levwf) :: lf !<
  integer, dimension(levair) :: lair !<
  !
  !     * arrays for init12.cdk initialization.
  !
  real :: alswpak(ip0j) !<
  real :: allwpak(ip0j) !<
  !
  !     * level information for stratospheric aerosols
  !
  integer, dimension(levsa) :: lsa !<

  !     * 8 byte variables to hold time in years info used by interpolation
  real*8 :: steps_per_year !<
  real*8 :: steps_this_year !<
  real*8 :: curr_time !<

  !     * logical :: switch used to flag interpolation of ghg time series
  logical :: interp_ghgts = .false. !<

  !     * icom is i/o buffer space only. icomsc is used for scratch (work)
  !     * arrays. this is different for previous versions where sc() was
  !     * part of icom.
  !
  !     * common block to hold index of tracers.
  !
#if (defined(pla) && defined(pam))
      common /itrind/ ilwc,iiwc,idms,iso2,ihpo,ih2o
      common /itrind/ iso4,ibco,ibcy,ioco,iocy,issa,issc,idua,iduc
      common /itrind/ ia01,ia02,ia03,ia04,ia05
      common /itrind/ ia06,ia07,ia08,ia09,ia10
      common /itrind/ ia11,ia12,ia13,ia14,ia15
      common /itrind/ ia16,ia17,ia18,ia19,ia20
      common /itrind/ ia21,ia22,ia23,ia24,ia25
      common /itrind/ ia26,ia27,ia28,ia29,ia30
      common /itrind/ ia31,ia32,ia33,ia34,ia35
      common /itrind/ ia36,ia37,ia38,ia39,ia40
      common /itrind/ ia41,ia42,ia43,ia44,ia45
      common /itrind/ ia46,ia47,ia48,ia49,ia50
      common /itrind/ igs6,igsp
#else
      common /itrind/ ilwc,iiwc,idms,iso2,iso4,ihpo
      common /itrind/ ibco,ibcy,ioco,iocy,issa,issc,idua,iduc
      common /itrind/ ih2o
#endif
  common /itrind/ ico2
  !
  common /istind  / iulak, irlwt, irlic, iowat, iosic
  !
  !     * common block to hold index of tiles.
  !
  integer :: iltnam !<
  integer :: iktnam !<
  integer :: iwtnam !<
  common /iltile/ iltnam (ntld)
  common /iktile/ iktnam (ntlkd)
  common /iwtile/ iwtnam (ntwt)
  !
  common /icom/ ibuf(8), idat(ip0f)
  !
  !     * "WRKS" used to be in the "VHOLD2" common block with size
  !     * determined by gcmparm. it is not used anymore in the i/o
  !     * routines and was mainly required for non-interactive
  !     * clouds many years ago. rather than change all the calls to
  !     * pkgr,upgr,upgg and pkzeros2, we now simply give it a size of
  !     * one and take it out of a common block which impedes effective
  !     * parallelization.

  real, dimension(1) :: wrks !<
  real, dimension(ngll) :: gll !<
  integer :: kfirst(lm + 1) !<
  integer :: klast(lm + 1) !<
  integer :: nfirst(lm + 1) !<

  !     * rsmxsz common block holds the maximum size of all restart input
  !     * records in the gcm, corresponding to ((lonsl+1)*ilat+8).

  common /rsmxsz/ lrec8

  !     * i/o array for saves to ocean interactive file (at end of job).
  !     * note that the size of "JDAT" must be twice that of "OCDATA"
  !     * in order to work properly on 32-bit machines running in 64-bit
  !     * real :: mode.

  common /jcom  / jbuf(8),jdat(8)
  real, dimension(4) :: ocdata !<
  !
  !     * common block for moisture conservation (moist=="   Q").
  !
  common /consql/qsrcratl(ilev)
  !
  !     * common block for tracer conservation (itrvar=="   Q").
  !
  common /constrl/xsrcratl(ilev,ntrac)
  !
  !     * physics zonal average ozone cross-section arrays and workspace.
  !
  real, allocatable :: ozzx(:) !<
  real, allocatable :: ozzxl(:) !<
  !
  !     * common block for absorber mixing ratios
  !     * this is used in the driver to store the mmr value into the
  !     * (0,0) coefficient of spectral co2 for the inverse calculation
  !     * (only) of the carbon cycle.
  !
  real :: rmco2 !<
  real :: rmch4 !<
  real :: rmn2o !<
  real :: rmo2 !<
  real :: rmf11 !<
  real :: rmf12 !<
  real :: rmf113 !<
  real :: rmf114 !<
  common /trace / rmco2, rmch4, rmn2o, rmo2, rmf11, rmf12, rmf113, &
                 rmf114
  !$omp threadprivate (/trace/)
  !
  !     * radiation constants
  !
  real   :: n2o_ppm !<
  common /radcon/ solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, &
                 f12_ppm, f113_ppm, f114_ppm
  !
  !     * common deck to hold size to "SLICE" through transforms.
  !
  common /itrans/ maxlot
  !
  !     * common blocks to hold information pertinent to mpi.
  !     * in particular, this is shared with the i/o routines (for input).
  !     * these variables are defined in section 0.
  !
  integer*4 :: mynode !<
  common /mpinfo/ mynode
  integer*8 :: ilatx !<
  common /mpilat/ ilatx
  !
  !     * common block to hold the number of nodes and communicator.
  !
  integer*4 :: nnode !<
  integer*4 :: agcm_commwrld !<
  integer*4 :: my_cmplx_type !<
  integer*4 :: my_real_type !<
  integer*4 :: my_int_type !<
  common /mpicomm/ nnode, agcm_commwrld, my_cmplx_type,my_real_type, &
                  my_int_type
  !
  !     * integer :: work arrays for internal mpi transfer routines.
  !
  integer*4 :: sz(nnodex) !<
  integer*4 :: soffset(nnodex) !<
  integer*4 :: roffset(nnodex) !<
  !
  !     * on the ibm, the mpi_integer :: is 32 bits.  mpi_int_sz is the number of
  !     * mpi_integers that comprise an integer :: so normally mpi_int_sz
  !     * is 2.  that is there are 232 bit integers in a 64-bit integer.
  !
  integer*4 :: mpi_int_sz !<
  common /mpisize/ mpi_int_sz
  !
  !     * size in bytes for real :: and integer (must be int*4 for ibm mpi).
  !
  integer*4 :: nbyte_real !<
  integer*4 :: nbyte_int !<
  integer*4 :: num !<
  integer*4 :: xfertype !<
  integer*4 :: zero_4 !<
  integer*4 :: one_4 !<
  integer*4 :: three_4 !<
  integer*4 :: counts(0:10) !<
  integer*4 :: addr(0:10) !<
  integer*4 :: mpityp(0:10) !<

  type xfer_t
    sequence
    real, dimension(ilev,ntask_p) :: tficqj !<
    real, dimension(ilev,7,ntask_p) :: totenerj !<
    real, dimension(ilev,ntrac,ntask_p) :: tracolj !<
    real, dimension(ilev,ntrac,ntask_p) :: tficxj !<
    real, dimension(ilev,ntrac,ntask_p) :: tphsxj !<
    real, dimension(ilev,ntask_p) :: qmomj !<
    real, dimension(ilev,ntask_p) :: scalj !<
    real, dimension(ilev,ntrac,ntask_p) :: tmomj !<
    real, dimension(ilev,ntrac,ntask_p) :: tscalj !<
    real, dimension(ntask_p) :: bwgk !<
    real, dimension(ntask_p) :: qfso !<
  end type xfer_t

  type (xfer_t), pointer :: xfer, xf_ptr
    type (xfer_t), pointer :: totxfer(:)
      !
      !     * lvect controls vectorization of transforms across variables.
      !     * envelop indicates whether envelope orography field is to be used
      !     *         (should always be true, since old gravity wave drag
      !     *          scheme has been removed !).
      !     * dophys determines whether physics routine is called or not.
      !     * idiv controls use of t=0 divergence.
      !     * fp,...,fs are time filter coefficients.
      !     * ltf2 is logical :: switch for centred timestep (ltf2=.true.).
      !
      logical :: lvect !<
      logical :: envelop !<
      logical :: dophys !<
      logical :: dodyn !<
      logical :: gspong !<
      logical :: gnogwds !<
      logical :: gnogwdh !<
      logical :: gnogwdm !<
      logical :: lmam !<
      logical :: lssp !<
      logical :: lsgg !<
      logical :: lsrad !<
      logical :: lsbeg !<
      logical :: lsday !<
      logical :: lstr !<
      logical :: lshf !<
      logical :: lcsw !<
      logical :: lclw !<
      logical :: lscosp !<
      logical :: lsinst_extragwd !<
      logical :: idiv !<
      logical :: ltf2 !<
      logical :: ok !<
      !
      !     * all mpi integers must be integer*4.
      !
      logical, parameter :: with_biogeochem = .false. !<
      logical, parameter :: with_agcm_river_routing = .false. !<
      !
      !     * time filter coefficients.
      !
      data fp     /   0.05/
      data fc     /   0.05/
      data ft     /   0.05/
      data fps    /   0.05/
      data fs     /   0.05/
      data fx     /   0.05/

      data scrit  / 0.100 /
      data igwd   /1/
      data idiv   /.true./
      data lvect  /.true./
      data envelop/.true./
#if defined mam

!     * in mam mode gspong=true/false means non-zonal spong on/off
!     * put lmam=.false. with long time step to keep roof drag and
!     * allow longer time step.
!     * "NAZMTH" is the number of azimuths for the hines non-orographic
!     * gwd scheme and "NHAR" is the number of harmonics for the
!     * medvedev-klassen non-orographic gwd scheme.
!
!     * for scinocca non-oro scheme:
!     * ncdim - number of phase speeds used to discretize the spectrum.
!     * nadim - number of azimuthal directions.
!

      data lmam    /.true./
      data gspong  /.true./
      data gnogwds /.true./
      data gnogwdh /.false./
      data gnogwdm /.false./
      data nazmth,nhar /8,15/
      data ncdim,nadim /15,4/
#endif
#ifndef mam

!     * gspong turns on/off old roof drag
!     * and nazmth,nhar,ncdim,nadim are not used.

      data lmam    /.false./
      data gspong  /.true./
      data nazmth,nhar /8,15/
      data ncdim,nadim /15,4/
#endif

      data dophys /.true./
      data alfmod/1.0/
      data ptmin  /  1.e-10/
      data tref   /  300.00/
      data psref  /  80000./
      !
      data rlim   /  0.025/
      data rhow   /  1.0e3/
      data rhoice /0.917e3/
      !
      !     * parameters for additional pla tracers.
      !
      logical :: kcoagd !<
      logical :: kactd !<
      logical :: krad !<
      logical :: pffrc !<
      integer :: ntracp !<
      integer, dimension(ntrac) :: iaindt !<
      integer, allocatable, dimension(:) :: iaind !<
      !
      !     * for random number generation:
      !     * we first prime an array randumb that is nlon*nlat large
      !     * and then put it into the "ISEED" pak array. this is then
      !     * used by the row array to seed the rng in the physics where needed.
      !
      real, dimension(lonsl + 1,nlat) :: randumb !<
      integer, dimension(ip0j) :: iseed !<
      real*8 :: rmax_int !<
      real*8 :: r_one !<
      real*8 :: random_loc !<
      !======================================================================
#include "comopen10.h"
      call cpu_time(secm0)
      open(5,file = 'modl.dat')
      !
      !     * perform consistency checks on "PARMSUB" parameters and calculate
      !     * ipid work space dimensions.
      !
      call inparms_16(ipid)
      !
      !     * 4-byte value of basic integers for mpi_allgather calls.
      !
      zero_4  = 0
      one_4   = 1
      three_4 = 3
      !
      !     * determine what node we are on.
      !
      mynode = 0
      nnode  = 1
#ifdef with_MPI_
      agcm_commwrld = mpi_comm_world
      call mpi_comm_rank(agcm_commwrld, mynode, ierr)
      call mpi_comm_size(agcm_commwrld, nnode,  ierr)
!
!     * must set the real :: and complex :: types used.
!
      my_cmplx_type = mpi_double_complex
      my_real_type  = mpi_double_precision

      if (machine /= intsize) then
        my_cmplx_type = mpi_complex
        my_real_type  = mpi_real
      end if
      my_int_type     = mpi_integer
      call mpi_type_extent(my_real_type, nbyte_real, ierr)
      call mpi_type_extent(mpi_integer,  nbyte_int,  ierr)
      mpi_int_sz = (3 - machine)
      if (intsize /= 1) call xit('GCM', - 1)

!     * mpi type info for tficqj

      num = 0
      counts(num) = ilev * ntask_p
      addr(num)   = 0
      mpityp(num) = my_real_type
      num = num + 1

!     * mpi type info for totenerj

      counts(num) = ilev * 7 * ntask_p
      addr(num)   = addr(num - 1) + counts(num - 1) * nbyte_real
      mpityp(num) = my_real_type
      num = num + 1

!     * mpi type info for tracolj

      counts(num) = ilev * ntrac * ntask_p
      addr(num)   = addr(num - 1) + counts(num - 1) * nbyte_real
      mpityp(num) = my_real_type
      num = num + 1

!     * mpi type info for tficxj

      counts(num) = ilev * ntrac * ntask_p
      addr(num)   = addr(num - 1) + counts(num - 1) * nbyte_real
      mpityp(num) = my_real_type
      num = num + 1

!     * mpi type info for tphsxj

      counts(num) = ilev * ntrac * ntask_p
      addr(num)   = addr(num - 1) + counts(num - 1) * nbyte_real
      mpityp(num) = my_real_type
      num = num + 1

!     * mpi type info for qmomj

      counts(num) = ilev * ntask_p
      addr(num)   = addr(num - 1) + counts(num - 1) * nbyte_real
      mpityp(num) = my_real_type
      num = num + 1

!     * mpi type info for scalj

      counts(num) = ilev * ntask_p
      addr(num)   = addr(num - 1) + counts(num - 1) * nbyte_real
      mpityp(num) = my_real_type
      num = num + 1

!     * mpi type info for tmomj

      counts(num) = ilev * ntrac * ntask_p
      addr(num)   = addr(num - 1) + counts(num - 1) * nbyte_real
      mpityp(num) = my_real_type
      num = num + 1

!     * mpi type info for tscalj

      counts(num) = ilev * ntrac * ntask_p
      addr(num)   = addr(num - 1) + counts(num - 1) * nbyte_real
      mpityp(num) = my_real_type
      num = num + 1

!     * mpi type info for bwgk

      counts(num) = ntask_p
      addr(num)   = addr(num - 1) + counts(num - 1) * nbyte_real
      mpityp(num) = my_real_type
      num = num + 1

!     * mpi type info for qfso

      counts(num) = ntask_p
      addr(num)   = addr(num - 1) + counts(num - 1) * nbyte_real
      mpityp(num) = my_real_type
      num = num + 1
!
      call mpi_type_struct(num, counts, addr, mpityp, xfertype, ierr)
      call mpi_type_commit(xfertype, ierr)

#endif
      !
      !     * open outgcm,outend and outinv logical :: units differently, based on
      !     * whether doing parallel i/o or not.
      !
      open(nupr, file = 'OUTGCM',form = 'UNFORMATTED')
      open(nutd, file = 'OUTEND',form = 'UNFORMATTED')
      open(nuinv,file = 'OUTINV',form = 'UNFORMATTED')
      !
      !     * the following will always allocate at least 1 entry in totxfer
      !     * so the right thing will happen when mpi/no-mpi.
      !
      allocate(totxfer(nnode))
      xfer => totxfer(1)
      if (nnode > 1) allocate(xfer)
      !
      nuvt = 0
      nutp = 0
      iexplvol = 0
#if defined explvol
      iexplvol = 1

!     * read the stratospheric aerosol namelist

      call init_vtau_scenario(irefyrv,irefmnv,mynode,ivtau)

!
!     * open the file containing volcanic optical depth values
!
      nuvt = newunit(70)
      open(nuvt,file = 'VTAU',form = 'UNFORMATTED')
!
!     * open a file containing tropopause pressure climatology
!
      nutp = newunit(70)
      open(nutp,file = 'TROPC',form = 'UNFORMATTED')
#endif
      !---------------------------------------------------------------------
      !     * section 0. read model controls and initialize constants.
      !                  set buffer units and grid slice dimension sizes.
      !
      !     * set parameter which controls the size in which the transforms
      !     * are "SLICED".
      !
      if (nlatj <= 2 .or. nlatjd <= 2) then
        maxlot = 32
      else
        maxlot = 256
      end if

      if (nnodex /= nnode)     call xit('GCM', - 2)

      !
      !     * ensure transform row size is at least as big as that for general
      !     * computations.
      !
      if (ilg > ilg_tp)                   call xit('GCM', - 3)
      !
      !
      !     * ensure transform row size is at least as big as that for general
      !     * computations.
      !
      if (ilgd > ilg_td)                   call xit('GCM', - 4)
      !
      !     * set value for use in "MPILAT" common block, equivilent to ilat.
      !     * this is necessary because ilat is defined in a parameter statement.
      !
      ilatx = ilat
      !
      !     * set itrac to one, since always running with tracers.
      !     * similarily set isulf to one , since always running with sulfur cycle.
      !
      itrac = 1
      isulf = 1
      !
      call ingcm12 (nusp,sg,sh,sec2,kfinal,avgps,levoz,ilev,levs, &
                    ntrac,itrvar,xsrcrat,xsrcrm1, &
                    xpp,xp0,xpm,tficxm,xsrc0,xsrcm,xscl0,xsclm)
      !
      !     * abort if read-in values of lonsl and nlat (in common block "SIZES")
      !     * are not the same as those defined through gcmparm.
      !
      if (lonsl /= lonslx) then
        print * , '0LONSL,LONSLX = ',lonsl,lonslx
        call xit('GCM', - 6)
      end if
      !
      if (nlat /= nlatx) then
        print * , '0NLAT,NLATX = ',nlat,nlatx
        call xit('GCM', - 7)
      end if
      !
      !     * determine if running spectral with advected tracers or not.
      !     * if are, then ensure consistency between gcmparm values ntraca,ntracn
      !     * (specific to spectral option) and definition of tracers in routine
      !     * trinfo8, using this switch.
      !
      isptr = 0
      if (itrvar /= nc4to8("SL3D") .and. itrvar /= nc4to8("SLQB"))isptr = 1
      if (isptr == 1 .and. ntrac /= ntraca + ntracn) call xit ('GCM', - 8)
      if (isptr == 0 .and. ntraca /= 0)            call xit ('GCM', - 9)
      !
      !     * define index of tracers (passed in common block "ITRIND" to
      !     * various routines) and arrays to indicate whether tracer is
      !     * advected or not ("ITRADV") and whether physics is done
      !     * ("ITRPHS").
      !
      call trinfo10(sref,spow,itrvar,itraflx,itrinit,qmin, &
                    ntracp,iaindt)
      !
      !     * allocate and initialize array for aerosol tracer indices.
      !
#if (defined(pla) && defined(pam))
      if ( .not.allocated(iaind) ) allocate(iaind(ntracp))
      do n = 1,ntracp
        iaind(n) = iaindt(n)
      end do
#else
      ntracp = 1
      if ( .not.allocated(iaind) ) allocate(iaind(ntracp))
      iaind(ntracp) = ntrac + 1
#endif
      !
      !     * calculate index arrays for advected/nonadvected species in
      !     * spectral space only, and the respective total numbers.
      !     * abort if total number of advected/non-advected species do not
      !     * match those from gcmparm (for spectral tracers only).
      !
      nnadv = 0
      do n = 1,ntrac
        if (itradv(n) == 0) then
          nnadv = nnadv + 1
          indxna(nnadv) = n
        end if
      end do
      if (nnadv /= ntracn) then
        print * , '0MIS-MATCH BETWEEN GCMPARM VALUES AND MAIN TOTALS'
        print * , ' NNADV,NTRACN = ',nnadv,ntracn
        call xit('GCM', - 10)
      end if
      !
      nadv = 0
      do n = 1,ntrac
        if (itradv(n) /= 0) then
          nadv = nadv + 1
          indxa(nadv) = n
        end if
      end do
      if (nadv /= ntraca) then
        print * , '0MIS-MATCH BETWEEN GCMPARM VALUES AND MAIN TOTALS'
        print * , ' NADV,NTRACA = ',nadv,ntraca
        call xit('GCM', - 11)
      end if
#if defined carbon
      if (itrsrf(ico2) /= 2) then
        write(6, * )'GCM: ITRSRF(ICO2) /= 2 with carbon turned on.'
        call xit("GCM", - 99)
      end if
#endif
      !
      if (lonsl <= 96) then
        disp = 30.e-6
        disc = 30.e-6
        dist = 30.e-6
        dises = 5.e-9
        disx = 5.e-9
      else
        disp = 45.e-6
        disc = 45.e-6
        dist = 45.e-6
        dises = 4.e-9
        disx = 4.e-9
      end if

      lrec8       = (lonsl + 1) * ilat + 8
      ksteps      = ktotal - kstart
      !
      !     * interpolate ghg values to current day.
      !
      steps_per_year = 31536000.0/delt
      if (nint(steps_per_year) /= steps_per_year) then
        write(6, * )'GCM: *** ERROR *** There is not an integer ', &
             'number of time steps in 1 year'
        write(6, * )'                        DELT = ',delt
        write(6, * )'              STEPS_PER_YEAR = ',steps_per_year
        call xit('GCM', - 1)
      end if
      !
      !     * abort if shortwave calculations not done at every full longwave
      !     * calculation (need ozone which is controlled by "ICSW", in longwave).
      !     * also abort if shortwave calculations (and hence cloud
      !     * calculations) are not done at every save step for diagnostic
      !     * fields (for calculation of total cloud cover diagnostic,etc.).
      !
      if (mod(iclw, icsw) /= 0)                     call xit ('GCM', - 12)
      if (mod(israd,icsw) /= 0)                     call xit ('GCM', - 13)

      if (mod(isgg, icsw) /= 0)                     call xit ('GCM', - 14)
      !--- remove this line in order to couple more frequently than 1 day
      !     IF (MOD(KSTEPS, ISRAD)/=0)              CALL XIT ('GCM', -44)
      !
      !     * abort if lm is not a multiple of "NNODEX", since otherwise this will
      !     * result in bad load-balancing for the legendre transform among
      !     * nodes (due to high-low wave number pairing).
      !     * note: use "NNODEX" instead of "NNODE" because "NNODE" is
      !     *       integer*4 :: and code may not compile for "MOD" intrinsic !
      !
      if (mod(lmtotal,2)     /= 0)                 call xit ('GCM', - 15)
      if (mod(lmtotal,nnodex) /= 0)                 call xit ('GCM', - 16)
      !
      !     * calculate general spectral index information.
      !
      call dimgt2(lsrtotal,lmtotal,lsr,la,lm,mindex)
      !
      lr = lmtotal   ! always triangular truncation !! !
      ktr = 2        ! always triangular truncation !! !

      if (mynode == 0) then
        write(6,6005) ntrac,ntraca
        write(6,6015) latotal,lr,lmtotal,ktr,lrlmt
      end if
      !
      call ftsetup (trigs, ifax, lonsl)
      call ftsetup (trigsd,ifaxd,lonsld)
      !
      khem     = 0
      kount    = kstart
      kstartc  = kstart
      nlath    = nlat/2
      lon1     = lonsl + 1
      lev      = ilev + 1
      ltbs     = ilev - levs
      ijpak    = lonsl * ilat + 1
      ijpakz   = lonsz * ilat + 1
      djpak    = lonsld * ilatd + 1
      nlathd   = nlatd/2
      !
      !     * define variables to be passed to subroutines working with spectral
      !     * moisture variable and/or tracers, to handle both spectral and
      !     * semi-lagrangian cases optimally by bypassing redundant calculatons.
      !
      if (moist == nc4to8("SL3D") .or. moist == nc4to8("SLQB")) then
        levspec = 0
      else
        levspec = levs
      end if
      !
      if (ntrac == 0 .or. (itrvar == nc4to8("SL3D") .or. &
          itrvar == nc4to8("SLQB"))) then
        ntrspec = 0
        itrspec = 0
      else
        ntrspec = ntraca
        itrspec = 1
      end if
      !
      if (ifdiff == 1) then
        dt    = delt/2.
        ltf2  = .false.
      else
        dt    = delt
        ltf2  = .true.
      end if

      if (mynode == 0) then
        write(6,6020) fp,fc,ft,fps,fs,fx
        write(6,6021) disp,disc,dist,dises,disx,scrit
      end if
      !
      !    * sizes for transforms.
      !
      nlevi  = 5 * ilev + levs + ntrspec * ilev + 3
      nlevop = 3 * ilev + levs + ntrspec * ilev
      nlevo1 = 3 * ilev + levs + ntrspec * ilev + 2
      nlevo2 = 3 * ilev + levs + ntrspec * ilev
      nlevo3 = 2 * ilev + levs + ntrspec * ilev
#ifdef with_MPI_
!
!    * setup "FOUR" workspace.
!    * for the "M" arrays, these are pointers to the true arrays.
!    * for the "J" arrays, these are allocatable arrays.
!
      four1pm => four1p
      four1dm => four1d

      fourp1m => fourp1
      fourd1m => fourd1
      fourd2m => fourd2
      fourd3m => fourd3

      allocate(four1pj(2, nlevi,  ilat,  ilh))
      allocate(four1dj(2, nlevi,  ilatd, ilhd))

      allocate(fourp1j(2, nlevop, ilat,  ilh))
      allocate(fourd1j(2, nlevo1, ilatd, ilhd))
      allocate(fourd2j(2, nlevo2, ilatd, ilhd))
      allocate(fourd3j(2, nlevo3, ilatd, ilhd))
!
!     * workspace for transfer routines.
!     * note that nlevos does not factor into nlevsbuf calculation
!     * since nlevos=levs and thus smaller than others.
!     * ilatd is used for maximum size, compared to ilat.
!
      nlevsbuf = max(nlevi,nlevop,nlevo1,nlevo2,nlevo3)
      allocate(sbuf(2 * nlevsbuf * ilatd * (lm/2) * nnodex))
#endif

      !     * calculate work space pointers for "SC" work array required
      !     * within gcm itself. the length of the dynamics row is
      !     * passed since the physics work space is not defined here
      !     * and ilg_td is ge. ilg_tp in gcmparm, so that space reserved
      !     * for the transforms will work for both in a double transform
      !     * methodology.

      call scadr15(ir,ie,ixd,ixp,id, &
                   len_ir, len_ie, len_maxd, len_maxp, &
                   nlatjd,ilgsld,ilg_td,ilev,levs,la,ntrspec, &
                   nlatj,ilgsl,ilat,ilg_tp,ntrac,ipid)
      !
      !     * calculate "EPSILON" spectral information used to generate
      !     * legendre polynomials.
      !
      call epscal  (epsi,lsrtotal,lmtotal)
      !
      !     * calculate invariant spectral triangle array of conversion
      !     * factor representing laplacian (used later to convert from
      !     * vorticity/divergence to streamfunction/velocity potential).
      !
      call calcns3(rns2la,lsr,mindex,lm,la)
      !
      !     * get thermodynamic constants.
      !
      call spwcon11(fvort,pii)
      !
      !     * calculate trignometric arrays.
      !     * the "X" variables are working arrays.
      !     * the "A" variables are the re-ordered arrays applicable on the
      !     * complete set of latitudes (for the legendre transform).
      !     * the others apply locally on each node only.

      call gauss  (nlath,slx,wlx,clx,radlx,wocslx)
      call trigml4(nlath,ilat,sl,wl,cl,radl,wocsl, &
                   slx,wlx,clx,radlx,wocslx,pii)
      call trigpak(ilslpak,jlpak,wjpak,radjpak,dlonpak, &
                   wl,radl,ilat,lonsl,ijpak)
      call trigml4a(nlath,nlat,sla,wla,cla,radla,wocsla, &
                    slx,wlx,clx,radlx,wocslx,pii)
      !
      call gauss (nlathd,slda,wlda,clda,radlda,wocslda)
      call triglx2(nlathd,ilatd,sld,wld,cld,radld,wocsld, &
                   slda,wlda,clda,radlda,wocslda,pii)

      call bascalx (sgb,shb,sg,sh, ilev, lay)
      ptoit = max(ptoit,ptmin)
      if (ptoit > ptmin) alfmod = 1.

      call coordab (acg,bcg, ilev,sg ,icoord,ptoit)
      call coordab (ach,bch, ilev,sh ,icoord,ptoit)
      call coordab (ag ,bg , ilev,sgb,icoord,ptoit)
      call coordab (ah ,bh , ilev,shb,icoord,ptoit)
      call coorddb (db ,d2b, bg,bh, ilev)

      call siglab2 (ls,lh,sg,sh,ilev)
      call siglab2 (lsb,lhb,sgb,shb,ilev)

      !     * define number of canopy (c) and soil (g) "LEVELS" and assign
      !     * integer :: label values to aid in reading/writing restart file.
      !     * extra canopy level is for "URBAN" special class - the
      !     * lc array is extended to include this.

      call hydlabt (lc,lg,lct,lgt,lctem,lctg,lctemg, &
                    ican,icanp1,ignd,ictem,ictemp1,ntld)
      call radlabt (lsw,llw,lswt,llwt,nbs,nbl,im)
      !
      !     * define integer :: label values for input ozone to aid in reading/
      !     * writing restart file.
      !
      call ozilab2(lo,levoz,ioztyp)
      !
      !     * define lochem for randel chemistry ozone regardless of
      !     * whether it is being used in physics or not (ie regardless
      !     * of choice for "IOZCHEM" in physics). this is ioztyp=4 and
      !     * has "LEVOZC" levels irrespective of choice for "LEVOZ" which
      !     * applies to radiative ozone.
      !
      ioztyp4 = 4
      call ozilab2(lochem,levozc,ioztyp4)
      !
      !     * define integer :: label values for stratospheric aerosol to
      !     * aid in reading/writing restart file.
      !
      call strat_aerosol_lab(lsa,levsa,ivtau)
      !
      !     * define integer :: label values for input emisiion from wild fire to
      !     * aid in reading/writing restart file.
      !
      call wildflab(lf,levwf)
      !
      !     * define integer :: label values for input emission from aircraft.
      !
      call airlab(lair,levair)
      !
      !     * set index values of trana for present and previous time levels.
      !
      inp = 1
      inm = 2
#if defined (pla)
#if defined (pfrc)
      inquire(file = "PLAFRC",exist = pffrc)
      if ( .not.pffrc) then
        call xit('GCM:PLA', - 5)
      end if
      open(nupf,file = 'PLAFRC',form = 'UNFORMATTED')
#endif
!
!     * set tracer indices for bulk aerosols.
!
      iso4 = 0
      ibco = 0
      ibcy = 0
      ioco = 0
      iocy = 0
      issa = 0
      issc = 0
      idua = 0
      iduc = 0
#if defined (pam)
!
!     * initialize aerosol properties and set up pla calculations.
!
      inquire(file = "COAGDAT",exist = kcoagd)
      if ( .not.kcoagd) then
        call xit('GCM:PLA', - 1)
      end if
      open(nucoa,file = 'COAGDAT')
      inquire(file = "ACTDAT1",exist = kactd)
      if ( .not.kactd) then
        call xit('GCM:PLA', - 2)
      end if
      open(nuact,file = 'ACTDAT1',recl = 4000)
      inquire(file = "SSDAT",exist = krad)
      if ( .not.krad) then
        call xit('GCM:PLA', - 4)
      end if
      open(nurad1,file = 'SSDAT')
      call sdconf(nucoa)
      call sdpemi
      call scconf
      call cnconf(nuact)
      call rdconf(nurad1)
      close(nucoa)
      close(nuact)
      close(nurad1)
#endif
#endif
      !
#if defined explvol
!
!         * get monthly volcanic aerosol optical depth values
!
      if (ivtau == 1) then    ! sato-like
         call getvtau(vtaupak,vtaupal,lon1,nlat, &
                 irefyrv,irefmnv,iday,kount,ijpak,nuvt,gll)
      else if (ivtau == 2) then ! ethz
         call get_strat_aerosol_optics(sw_ext_sa_pak, & ! output
 sw_ext_sa_pal, &
                                  sw_ssa_sa_pak, &
                                  sw_ssa_sa_pal, &
                                  sw_g_sa_pak, &
                                  sw_g_sa_pal, &
                                  lw_ext_sa_pak, &
                                  lw_ext_sa_pal, &
                                  lw_ssa_sa_pak, &
                                  lw_ssa_sa_pal, &
                                  lw_g_sa_pak, &
                                  lw_g_sa_pal, &
                                  w055_ext_sa_pak, &
                                  w055_ext_sa_pal, &
                                  w110_ext_sa_pak, &
                                  w110_ext_sa_pal, &
                                  pressure_sa_pak, &
                                  pressure_sa_pal, &
                                  incd, & ! input
 kount, &
                                  irefyrv, &
                                  irefmnv, &
                                  iday, &
                                  ilat, &
                                  nuvt, &
                                  ijpakz, &
                                  nlat, &
                                  lonsz, &
                                  levsa, &
                                  nbs, &
                                  nbl)
      end if

!
!         * initialize tropopause pressure climatology
!         * troppal gets jan average values
!         * troppak gets dec average values
!
      call getggbx(troppal,nc4to8("TROP"),nutp,lon1,nlat,1,1,gll)
      call getggbx(troppak,nc4to8("TROP"),nutp,lon1,nlat,12,1,gll)
      rewind nutp
#endif
      !
      !     * error inconsistency checks.
      !
#ifndef transient_aerosol_emissions
      call xit('GCM', - 34)
#endif
#ifndef transient_ozone_concentrations
      call xit('GCM', - 35)
#endif
#if defined mam
      call mamrad_init3(xvf, pvf, o2vf, cn2vf, ovf, amuvf, &
                   cpvf, gvf, co2vf, &
                   effh, effsrc, to2, effo2nir, &
                   x1chem, x2chem, dxchem, wchem, k1chem, &
                   wwvs2, wwvs3, wco2s, wco2st, &
                   wwvl3, wch4l, wo3l, k1co2s, k2co2s, &
                   pdr, pcd, idr, icd, &
                   sg,ptoit,co2_ppm,ilev)
#endif
      !---------------------------------------------------------------------
      !     * section 1.   input for initial start of the model, i.e. kount=0.
      !     *              get grid physics from nugg and
      !     *              spectral fields from nusp.

      call getnae(nugg,escvpak,ehcvpak,esevpak,ehevpak, &
                  ijpak,lon1,nlat,gll)
      call getgg14(nugg,tgpat,thlqpat,thicpat,snopak, &
                   luinpak,luimpak,lrinpak,lrimpak, &
                   envpak,gampak,psipak,alphpak,deltpak,sigxpak, &
                   alswpak,allwpak,phispak, &
                   sandpat,claypat,orgmpat,dpthpat,drnpat,socipat, &
                   fcanpat,alvcpat,alicpat,lnz0pat, &
                   lamxpat,lamnpat,cmaspat,rootpat, &
                   hlakpak,llakpak,blakpak, &
                   flkupak,flkrpak,gicnpak,flndpak, &
                   lc,lg,lct,lgt,ican,icanp1,ignd,ntld,ijpak, &
                   lon1,nlat,iday,gll)

      call getdue (nugg,spotpak,st01pak,st02pak, &
                   st03pak,st04pak,st06pak,st13pak, &
                   st14pak,st15pak,st16pak,st17pak, &
                   ijpak,lon1,nlat,gll)
      !
      !     * get lday value.
      !
      call getlday(lday,iday)

      call getspex (nusp,phis,ps, t ,p,c,es,la,lm,ilev,levspec, &
                    ls,lh,idiv,latotal,lmtotal,lsrtotal,gll)
      !
      !     * initialize tracer fields about to be read.
      !     * then read from start file if not using surface input.
      !
      call putzero(trac,la * 2 * ilev * ntraca)
      call putzero(tracna,ip0j * ilev * ntracn * 2)
      if (itrinit /= 0) then
        if (ntraca > 0) then
          call getrac4(nusp,trac,la,lm,ilev,lh,itrac,ntrac,ntraca, &
                       indxa,itrnam,itric, &
                       latotal,lmtotal,lsrtotal,gll)
        end if
        !
        if (ntracn > 0) then
          call getracna3(nusp,tracna,ilev,lh,itrac,ntrac,ntracn, &
                         indxna,itrnam,itric,itrlvs,itrlvf, &
                         ip0j,lon1,nlat,gll)
        end if
      end if
      !
      if (ntracn > 0) then
        !
        !       * copy inp time  level into inm time level
        !
        do ii = 1,ip0j * ilev * ntracn
          tracna(ii,inm) = tracna(ii,inp)
        end do
      end if
      !
      !     * initialize grid fields.
      !
#include "init12.h"
      !
      !     * read specified chemistry forcing from a file at start
      !     * of run.
      !
      call getmdayt(mdayt,mdayt1,iday,mon,mon1)
#include "getemip2.h"
#if defined (pla)
#if defined (pfrc)
      call getfrc (amldfpak,reamfpak,veamfpak,fr1fpak,fr2fpak, &
              ssldfpak,ressfpak,vessfpak,dsldfpak,redsfpak, &
              vedsfpak,bcldfpak,rebcfpak,vebcfpak,ocldfpak, &
              reocfpak,veocfpak,zcdnfpak,bcicfpak,bcdpfpak, &
              amldfpal,reamfpal,veamfpal,fr1fpal,fr2fpal, &
              ssldfpal,ressfpal,vessfpal,dsldfpal,redsfpal, &
              vedsfpal,bcldfpal,rebcfpal,vebcfpal,ocldfpal, &
              reocfpal,veocfpal,zcdnfpal,bcicfpal,bcdpfpal, &
              lon1,nlat,ilev,incd,iday,mdayt,mdayt1, &
              kount,ijpak,nupf,lh,gll)
#endif
#endif
      !
#if defined transient_ozone_concentrations
      call getranoz(ozpak,ozpal,nc4to8("  OZ"),lo,levoz, &
               lon1,nlat,incd,irefyro,iday,kount,ijpak, &
               nuoz_rad,gll)
!
!     call getranoz(o3cpak,o3cpal,nc4to8("  O3"),lochem,levozc,
!    1              lon1,nlat,incd,irefyro,iday,kount,ijpak,
!    2              nuoz_chem,gll)
!
!     * these are zeroed out because using oxidant ozone for "OZCHM".
!
      o3cpak = 0.
      o3cpal = 0.
#endif
      !
      !     * initialize t-1 spectral fields.
      !
      call ccopy (la * ilev,  p ,1,  pm  ,1)
      call ccopy (la * ilev,  c ,1,  cm  ,1)
      call ccopy (la * ilev,  t ,1,  tm  ,1)
      call ccopy (la * levs, es ,1, esm  ,1)
      call ccopy (la     , ps ,1, psm  ,1)
      call ccopy (la * ilev * ntrspec,trac,1,tracm,1)
      !
      !     * calculate land surface fields averaged over mosaic.
      !     * initialize pak output arrays before sum over mosaic.
      !
      tgpak = 0.   ; wglpak = 0.  ; wgfpak = 0.
      zpndpak = 0. ; tbaspak = 0.
      tvpak = 0.   ; wvlpak = 0.  ; wvfpak = 0.
      ttpak = 0.   ; mvpak = 0.   ; wsnopak = 0.
      dpthpak = 0.

      do i = 1,lonsl * ilat
        if (flndpak(i) > 0.) then
          do m = 1,ntld
            facg = farepat(i,m)/flndpak(i)
            dpthpak(i) = dpthpak(i) + dpthpat(i,m) * facg
            zpndpak(i) = zpndpak(i) + zpndpat(i,m) * facg
            tbaspak(i) = tbaspak(i) + tbaspat(i,m) * facg
            tvpak  (i) = tvpak  (i) + tvpat  (i,m) * facg
            wvlpak (i) = wvlpak (i) + wvlpat (i,m) * facg
            wvfpak (i) = wvfpak (i) + wvfpat (i,m) * facg
            ttpak  (i) = ttpak  (i) + ttpat  (i,m) * facg
            mvpak  (i) = mvpak  (i) + mvpat  (i,m) * facg
            wsnopak(i) = wsnopak(i) + wsnopat(i,m) * facg
            !
            do l = 1,ignd
              tgpak (i,l) = tgpak (i,l) + tgpat(i,m,l) * facg
              !
              !             * convert {thlq,thic}->{wgl,wgf} using temporary dzg.
              !
              if (sandpat(i,m,1) == - 4.) then
                dzg = delz(l)
              else if (sandpat(i,m,l) == - 3) then
                dzg = 0.0
              else if (dpthpat(i,m) >= zbot(l)) then
                dzg = delz(l)
              else if (dpthpat(i,m) < (zbot(l) - delz(l) + rlim)) then
                dzg = 0.0
              else
                dzg = max(0.05,(dpthpat(i,m) - (zbot(l) - delz(l))))
              end if
              wglpak(i,l) = wglpak(i,l) + thlqpat(i,m,l) * dzg * rhow * facg
              wgfpak(i,l) = wgfpak(i,l) + thicpat(i,m,l) * dzg * rhoice * facg
            end do
          end do
        end do
      end if
      !----------------------------------------------------------------------
      !     * section 6 - save restart information.
      !                   end of time step loop.
      !

      !     * restart data is saved on file nurs before ending job.

      call rstarth( &
                   - 1,   nusp, &
                   lc,     lg,     lo,    lf, lair,    ls,    lh, &
                   lsw,    llw,    lct,    lgt,  lctem,   lswt,   llwt, lsa, &
                   lev,   ibuf,   idat,  ijpak, &
                   kount,  lrlmt,   khem,     sg,     sh, &
                   delt,   iday,   lday,   mday,  mdayt,  ndays,  nsecs,  avgps, &
                   lay, icoord,  ptoit,  moist, itrvar, &
                   indxa, &
                   indxna, tracna(1,inp), tracna(1,inm), &
                   itrlvs, itrlvf, ivtau, &
                   p,      c,      t,     es, &
                   pm,     cm,     tm,    esm, &
                   ps,    psm,   phis,   trac,   tracm, &
                   gll,lsrtotal, &
                   xsrcrat,xsrcrm1,    xpp,    xp0,    xpm, tficxm, &
                   xsrc0,  xsrcm,  xscl0,  xsclm,   tmin)

      if (mynode == 0) then
        !
        !         * SET THE SWITCH 'G0' IN THE FILE 'Switches' USED TO INDICATE
        !         * successful completion of model run (used at the script level)
        !         * and close output files.
        !
        write(6,6008)
        6008     format('0*** GCM RUN HAS COMPLETED SUCCESSFULLY ***')
        call ofappnd(98,'Switches','FORMATTED',ios)
        write(98,9000) 'g0 0'
        9000     format(a4)
        close (98)
        close (nupr)
        close (nutd)
        close (nuinv)
        close (nutm)
      end if
      !
      call xit ('GCM', 0)
      !-----------------------------------------------------------------------

      6005 format ('NTRAC,NTRACA = ',2i5)
      6015 format (' LA,LR,LM,KTR,LRLMT=',5i6)
      6020 format (' TIM.FILT.(Z,D,T,PS,ES,X)=',1p,6e12.3)
      6021 format (' HOR.DIFU.(Z,D,T,ES,X)=',1p,5e12.3,' S CRIT=',e12.3)
      !
    end
#include "xit2.F"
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

