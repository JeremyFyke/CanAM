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
  ! This implicit declaration may be removeable
  implicit real (a - h,o - z), integer (i - n)

  external ccopy
  !
  !     * get fields.
  !
#include "com15i.h"
  !
  !     * equivilent "LS","LH" arrays for new saved gwd fields.
  !
  real, dimension(ilev) :: lsb !<
  real, dimension(ilev) :: lhb !<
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
  real, dimension(lmtotal,ilev,ilev) :: osii !<
  real, dimension(lmtotal) :: del2 !<
  real, dimension(la,ilev,ilev) :: osiila !<
  real, dimension(la) :: del2la !<

  real, dimension(ilev,7) :: totener !<
  real, dimension(ilev,7,ntask_p) :: totenerj !<

  real, dimension(ilev,ntrac) :: tracol !<
  real, dimension(ilev,ntrac,ntask_p) :: tracolj !<

  real, dimension(ilev) :: tficql !<
  real, dimension(ilev,ntask_p) :: tficqj !<
  real, dimension(ilev) :: qmom !<
  real, dimension(ilev,ntask_p) :: qmomj !<
  real, dimension(ilev) :: scal !<
  real, dimension(ilev,ntask_p) :: scalj !<

  real, dimension(ntrac) :: ttot !<
  real, dimension(ntrac) :: tscm !<
  real, dimension(ntrac) :: tficx !<
  real, dimension(ilev,ntrac) :: tficxl !<
  real, dimension(ilev,ntrac) :: tphsxl !<
  real, dimension(ilev,ntrac,ntask_p) :: tficxj !<
  real, dimension(ilev,ntrac,ntask_p) :: tphsxj !<
  real, dimension(ilev,ntrac) :: tmom !<
  real, dimension(ilev,ntrac,ntask_p) :: tmomj !<
  real, dimension(ilev,ntrac) :: tscal !<
  real, dimension(ilev,ntrac,ntask_p) :: tscalj !<
  !
  !     * level information for class and ozone.
  !
  integer :: lc(ican + 1) !<
  integer, dimension(ignd) :: lg !<
  integer, dimension(levoz) :: lo !<
  integer, dimension(levozc) :: lochem !<
  integer :: lct(ntld * icanp1) !<
  integer :: lgt(ntld * ignd) !<
  integer :: lctem(ntld * ictemp1) !<
  integer :: lctg(ntld * ignd * ican) !<
  integer :: lctemg(ntld * ignd * ictem) !<
  integer, dimension(nbs) :: lsw !<
  integer, dimension(nbl) :: llw !<
  integer :: lswt(im * nbs) !<
  integer :: llwt(im * nbl) !<
  integer, dimension(levwf) :: lf !<
  integer, dimension(levair) :: lair !<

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
  real, allocatable , dimension(:) :: ozzx !<
  real, allocatable , dimension(:) :: ozzxl !<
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
  integer*4 , dimension(nnodex) :: sz !<
  integer*4 , dimension(nnodex) :: soffset !<
  integer*4 , dimension(nnodex) :: roffset !<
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
  integer*4 , dimension(0:10) :: counts !<
  integer*4 , dimension(0:10) :: addr !<
  integer*4 , dimension(0:10) :: mpityp !<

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
        print * , '0MIS - MATCH BETWEEN GCMPARM VALUES AND MAIN TOTALS'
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
        print * , '0MIS - MATCH BETWEEN GCMPARM VALUES AND MAIN TOTALS'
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
      !     *** ensure moisture and tracer variables are consistent ***
      !
      if (moist == nc4to8("SL3D") .or.  moist == nc4to8("SLQB") .or. &
          itrvar == nc4to8("SL3D") .or. itrvar == nc4to8("SLQB")) &
          call xit ('GCM', - 19)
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
      !     * set lower and upper bounds for possible moisture conservation.
      !
      qrefl = 1.0e-3
      qrefu = sref
      !
      !     * calculate lower bound for hole-filling for hybrid moisture
      !     * variable.
      !
      pinv   = 1./spow
      if (sref == 0.) then
        smin = qmin
      else
        smin = sref/((1. + spow * log(sref/qmin)) ** pinv)
      end if
      !
      !
      !     * define switches based on input directives.
      !     * MYRSSTI DEFINES RUNNING WITH MULTI-YEAR SST'S AND SEA-ICE.
      !     * isavdts defines using "YYYYMMDDHH" date-time stamp.
      !
#if defined myrssti
      myrssti = 1
#else
      myrssti = 0
#endif
#if defined isavdts
      isavdts = 1
#else
      isavdts = 0
#endif
      !
      !     * set index values of trana for present and previous time levels.
      !
      inp = 1
      inm = 2
      !
      !        * abort if not correct number of bands for this model version.
      !
      if (nbs /= 4 .or. nbl /= 9)        call xit('GCM', - 21)
      !
      !        * abort if nbs>ican (lc is used for level index for i/o on
      !        * salb in model).
      !
      if (nbs > ican)                   call xit('GCM', - 22)
      !
      !     * obtain hoskins physics filter from file.
      !
      iu = newunit(0)
      open(iu,file = 'SPFILT',form = 'UNFORMATTED')
      call getspn (iu,hoskf,gll,latotal,lmtotal,la,lm,lsrtotal, &
                   nc4to8("SPEC"), - 1, nc4to8("FILT"), - 1, &
                   ok)
      close(iu)
      do i = 1,la
        unitf(i) = (1.,0.)
        ! ccc     write(6,*) "i,hoskf,unitf ",i,hoskf(i),unitf(i)
      end do
#include "zeroacc4.h"
      !--------------------------------------------------------------------------
      !     * this block defines all the time-invariant constants for the physics.
      !     * (from here to end of section 0).
      !     * **** also note that the call to "SDET3" operates in the same manner,
      !     *      except that it varies with time !! !! ! ****
      !
      !     * set all of the physical parameters that should be defined in the
      !     * phys_parm namelist via the basefile.

      call init_phys_parm(mynode)

      !     * define level which serves as interface between full l/w radiation
      !     * and more simplified code above ("LEV1").
      !
      call toplw(shb,ptoit,ilev)
      !
      !     * define radiation constants and data here. note that for time-
      !     * varying constants, one can use these as values at kount=0, then
      !     * modify in time at start of section 2, based on values of kount,delt.
      !
      call radcons4
      call ckdsw4
      call ckdlw4
      call datcldop3
      call aeromx3data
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
#endif
      !
      !     * call subroutines that fills look-up table for new gwd and
      !     * define land-surface parameters.
      !
      call gwlooku3
      call hydcon5(delt)
      !
#if defined use_mcica
      ! jnsc add call to read xcw
      call xcw2_data(idist)
#endif
      iscosp = 0
      if (mod(iscosp, icsw) /= 0)                   call xit ('GCM', - 17)
      !
      !     * consistency check for annual cycle co2 in lowest level cpp directive.
      !
      !     * initialize surface albedo parameters
      !     * ksalb = 0...surface albedo is calculated in class_
      !     * ksalb = 1...surface albedo is calculated from a lookup table
      !     * ksalb = 2...surface albedo is calculated from a formula
      !
      ksalb = 0
#if defined salbtable
#if defined salbform1
      write(6, * )'GCM: BOTH SALBTABLE AND SALBFORM1 ARE DEFINED.'
      call xit('GCM', - 28)
#endif
      ksalb = 1
#endif
#if defined salbform1
#if defined salbtable
      write(6, * )'GCM: BOTH SALBTABLE AND SALBFORM1 ARE DEFINED.'
      call xit('GCM', - 29)
#endif
      ksalb = 2
#endif
      call init_surface_albedo2 (ksalb)
      call init_snow_rt_lut()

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
      call init_ghg_scenario2(interp_ghgts, mynode)
      call init_aerosol_scenario(irefyra,mynode)
      call init_ozone_scenario(irefyro,mynode)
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
#if defined with_solvar

      !.........read time series for variability of solar contstant
      !         there is one time series for each radiation band

      inquire(file = 'SOLVAR',exist = found)
      if (found) then
        nusv = newunit(70)
        open(nusv,file = 'SOLVAR',form = 'UNFORMATTED')
      else
        write(6, * )'FILE SOLVAR IS MISSING.'
        call xit('GCM:SOLV', - 1)
      end if

      do i = 1,9
        write(sv_ib3,'(A,I2.2)')'B1',i
        sv_wrk(:) = 0.0
        call getfld2(nusv,sv_wrk,nc4to8("TIME"), - 1, &
                     nc4to8(sv_ib3(1:4)), - 1,ibuf,2 * sv_nts_max,ok)
        if (.not.ok) call xit('GCM:SOLV', - 2)
        if (ibuf(5) > sv_nts_max) then
          write(6, * ) &
         'INCREASE THE VALUE OF SV_NTS_MAX IN MODULE SOLVAR', &
         ' TO AT LEAST ',ibuf(5)
          call xit('GCM:SOLV', - 3)
        end if
        sv_ibuf2 = ibuf(2)
        sv_ibuf7 = ibuf(7)
        solvts(i,2:ibuf(5) + 1) = sv_wrk(1:ibuf(5))
        solvts(i,1) = solvts(i,2)
        solvts(i,ibuf(5) + 2) = solvts(i,ibuf(5) + 1)
      end do

      sv_wrk(:) = 0.0
      call getfld2(nusv,sv_wrk,nc4to8("TIME"), - 1,nc4to8("BND2"), &
                   - 1,ibuf,2 * sv_nts_max,ok)
      if (.not.ok) call xit('GCM:SOLV', - 4)
      solvts(10,2:ibuf(5) + 1) = sv_wrk(1:ibuf(5))
      solvts(10,1) = solvts(10,2)
      solvts(10,ibuf(5) + 2) = solvts(10,ibuf(5) + 1)

      sv_wrk(:) = 0.0
      call getfld2(nusv,sv_wrk,nc4to8("TIME"), - 1,nc4to8("BND3"), &
                   - 1,ibuf,2 * sv_nts_max,ok)
      if (.not.ok) call xit('GCM:SOLV', - 5)
      solvts(11,2:ibuf(5) + 1) = sv_wrk(1:ibuf(5))
      solvts(11,1) = solvts(11,2)
      solvts(11,ibuf(5) + 2) = solvts(11,ibuf(5) + 1)

      sv_wrk(:) = 0.0
      call getfld2(nusv,sv_wrk,nc4to8("TIME"), - 1,nc4to8("BND4"), &
                   - 1,ibuf,2 * sv_nts_max,ok)
      if (.not.ok) call xit('GCM:SOLV', - 6)
      solvts(12,2:ibuf(5) + 1) = sv_wrk(1:ibuf(5))
      solvts(12,1) = solvts(12,2)
      solvts(12,ibuf(5) + 2) = solvts(12,ibuf(5) + 1)
      close(nusv)

      !--- the starting yyyymm of the time series is encoded in ibuf(2)
      sv_start_year = ibuf(2)/100
      sv_start_month = ibuf(2) - 100 * sv_start_year
      !--- the stopping yyyymm of the time series is encoded in ibuf(7)
      sv_stop_year = ibuf(7)/100
      sv_stop_month = ibuf(7) - 100 * sv_stop_year

      !--- fill an array with times corresponding to values in solvts
      !--- these times are in seconds since 00h, jan 1 of sv_start_year
      !--- the first element of solvtimes will be 0. the second element
      !--- will be the starting mid month of the time series. this is done
      !--- so that interpolation between 00h, jan 1 of sv_start_year and
      !--- the first mid month value of the time series is valid.
      solvtimes(:) = 0.0
      sv_nts = 1
      solvtimes(1) = 0.0
      do i = sv_start_year,sv_stop_year
        mon1 = 1
        mon2 = 12
        if (i == sv_start_year) mon1 = sv_start_month
        if (i == sv_stop_year)  mon2 = sv_stop_month
        do j = mon1,mon2
          sv_days = sv_mm_days(j) + (i - sv_start_year) * 365
          sv_nts = sv_nts + 1
          if (sv_nts > sv_nts_max) then
            write(6, * ) &
           'YOU NEED TO INCREASE THE VALUE OF SV_NTS_MAX'
            call xit('GCM:SOLV', - 7)
          end if
          solvtimes(sv_nts) = 86400.0 * sv_days
        end do
      end do

      !--- add an end point to the solvtimes array that correponds to
      !--- 24h, dec 31 of sv_stop_year. this is done so that interpolation
      !--- between that last mid month value of the time series and the end
      !--- of sv_stop_year is valid.
      sv_nts = sv_nts + 1
      if (sv_nts > sv_nts_max) then
        write(6, * )'YOU NEED TO INCREASE THE VALUE OF SV_NTS_MAX'
        call xit('GCM:SOLV', - 8)
      end if
      solvtimes(sv_nts) = solvtimes(sv_nts - 1) + &
                          86400.0 * (365.0 - sv_mm_days(sv_stop_month))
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
#endif
      !

      if (itraflx /= 0) then
        !
        !       * read specified tracer surface flux from a file at start
        !       * of run. otherwise, the initialized-to-zero values from
        !       * init_ are unchanged.
        !
        !       * note also that "ITRNAM" is used to select the fluxes so
        !       * the fields in the monthly averaged flux file "NUXSFX"
        !       * (set in comopen3) must have the same name as the tracer
        !       * itrnam.
        !       * note finally that the surface fluxes are written to the
        !       * restart file with the name xs01 etc.
        !
        do n = 1,ntrac
          if (itrsrf(n) == 1) then
            call getxfxx(nuxsfx,xsfxpak(1,n),xsfxpal(1,n), &
                         lon1,nlat,incd,iday,mdaytp,kount,gll, &
                         itrnam(n))
          end if
        end do
      end if
      !----------------------------------------------------------------------
      !     * section 2. begin timestep.
      !     *            gmt = greenwich time of day (sec).
      !     *            get new physics fields as required.

200   continue
      if (incd /= 0 .and. iday == lday) then
        !
        !         * get new lday value.
        !
        call getlday(lday,iday)
      end if

      if (incd /= 0 .and. iday == mdayt) then
        call getmdayt(mdayt,mdayt1,iday,mon,mon1)
#include "getemip2.h"
        !
#if defined transient_ozone_concentrations
        call getranoz(ozpak,ozpal,nc4to8("  OZ"),lo,levoz, &
                      lon1,nlat,incd,irefyro,iday,kount,ijpak, &
                      nuoz_rad,gll)
        !
        call getranoz(o3cpak,o3cpal,nc4to8("  O3"),lochem,levozc, &
                      lon1,nlat,incd,irefyro,iday,kount,ijpak, &
                      nuoz_chem,gll)
#endif
        !
#if defined explvol
        !
        !         * get monthly volcanic aerosol optical depth values
        !
        if (ivtau == 1) then ! sato-like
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
        !         * get tropopause pressure for next month
        !
        mon_next = iday/30 + 2
        if (mon_next > 12) mon_next = 1
        if (mon_next == 1) rewind nutp
        call getggbx(troppal,nc4to8("TROP"),nutp,lon1,nlat, &
                     mon_next,1,gll)
#endif
        !
        if (itraflx /= 0) then
          !
          !           * read specified tracer surface flux from a file as run is
          !           * progressing.
          !
          do n = 1,ntrac
            if (itrsrf(n) == 1) then
              call getxfxx(nuxsfx,xsfxpak(1,n),xsfxpal(1,n), &
                           lon1,nlat,incd,iday,mdaytp,kount,gll, &
                           itrnam(n))
            end if
          end do
        end if
      end if

      gmt = float(nsecs)
      day = float(iday) + gmt/86400.
      call sdet4(month,day)
#if defined with_solvar
      !
      !     * interpolate solar constant variability to current time step.
      !
      sv_curr_time = (iyear - sv_start_year) * 3.1536e7 &
                     + (day - 1.0) * 86400
      call tsint(solv,sv_curr_time,solvtimes,solvts,12,12,sv_nts)
#endif
      !
      call saving9 (lssp,lsgg,lsrad,lsbeg,lstr,lshf,lcsw,lclw,lscosp, &
                    issp,isgg,israd,isbeg,istr,ishf,icsw,iclw,iscosp, &
                    lsday,delt,ndays,nsecs)
      !
      !     * calculate monthly saving frequency for current timestep.
      !
      call monsav(ismon,iday,delt)
      if (.not. dophys) lsday = .false.
      !
      if (interp_ghgts) then

        !--- curr_time is years since 1850
        !--- this assumes kount=0 corresponds to 00z jan 1, of iyear
        !--- where iyear is the value of iyear on initial start up
        steps_this_year = mod(kount,nint(steps_per_year))
        curr_time = iyear + steps_this_year/steps_per_year

        !--- interpolate ghg scenario values to the current time
        call interp_ghg_scenario2(curr_time, kount, mynode)

      end if
      !
      ! create the random number seed for the rng
      !
      if (kount >= 0) then
        iseed(:) = 2 * kount + 2
      else if (kount < 0) then
        write(6, * ) 'Negative KOUNT is bad for random number generator'
        write(6, * ) 'Using absolute value of KOUNT'
        iseed(:) = abs(kount) * 2 + 2
      end if
      !
      call random_seed(size = n_iseed)
      call random_seed(put = iseed(1:n_iseed))
      !
      !     * prime the rng.
      !
      do ix = 1,10
        call random_number(randumb)
      end do
      !
      !     * fill in the seeds.
      !
      rmax_int = (2d0 ** 30)
      r_one = 1d0
      do l = 1, 4

        call random_number(randumb)
        randompak(ip0j) = 0.0
        call rgtocg2(randompak,randumb,lonsl,nlat,ilat)

        do i = 1, ip0j
          random_loc     = randompak(i) * rmax_int
          random_loc     = max(random_loc, r_one)
          iseedpak(i,l)  = min(random_loc, rmax_int)
        end do ! i
      end do  ! l

      !
      !     * ensure calculating shortwave radiation if this is a full
      !     * longwave radiation step, since the full longwave radiation
      !     * calculation requires ozone which is calculated at each
      !     * shortwave radiation step.
      !
      if (lclw) lcsw = .true.
      !
      !     * initialize t-1 fields and write-out t fields
      !     * at first (forward) timestep.
      !
      if (ifdiff == 1) then
        call ccopy (la * ilev,  p ,1,  pm  ,1)
        call ccopy (la * ilev,  c ,1,  cm  ,1)
        call ccopy (la * ilev,  t ,1,  tm  ,1)
        call ccopy (la * levs, es ,1, esm  ,1)
        call ccopy (la     , ps ,1, psm  ,1)
        call ccopy (la * ilev * ntrspec,trac,1,tracm,1)
        !
        call sptemp( + 1,p,  c,  t,  es,  ps,  trac, &
                    pmb,cmb,tmb,esmb,psmb,tracmb, &
                    itrspec,ntrspec,ilev,levspec,la)
      end if
      !
      !        * permute time level indices of tracna.
      !
      inx = inm
      inm = inp
      inp = inx
      !
      !     * save input spectral/grid fields.
      !
      !     * before saving, calculate land surface fields averaged over
      !     * mosaic.
      !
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

      !     * calculate alp/dalp/delalp for all latitudes for both physics
      !     * and dynamics transform grids (forward transform).
      !     * also calculate the versions used for the transform back to
      !     * spectral space ("X" values).
      !     *** these need to be calculated for all nodes in the usual  ***
      !     *** triangular order for each node, due to the incrementing ***
      !     *** of "A" and "B" in alpst3x. the proper starting address  ***
      !     *** into these arrays is passed in the legendre transform   ***
      !     *** loops.                                                  ***

      call alpst3x (alpd,lsrtotal,lmtotal,slda,epsi,nlatd,iram)
      call alpdy3x (dalpd,alpd,lsrtotal,lmtotal,epsi,nlatd,iram)
      call alpdl3x (delalpd,alpd,lsrtotal,lmtotal,nlatd,iram)
      call alpwei3x(alpdx,dalpdx,delalpdx,alpd,dalpd,delalpd, &
                    wlda,wocslda,lsrtotal,lmtotal,nlatd,iram)

      call alpst3x (alp,lsrtotal,lmtotal,sla,epsi,nlat,iram)
      call alpdy3x (dalp,alp,lsrtotal,lmtotal,epsi,nlat,iram)
      call alpdl3x (delalp,alp,lsrtotal,lmtotal,nlat,iram)
      call alpwei3x(alpx,dalpx,delalpx,alp,dalp,delalp, &
                    wla,wocsla,lsrtotal,lmtotal,nlat,iram)

      !     * calculate invariant matrices to be used in spectral linear
      !     * terms and in timestepping.

      allocate(sc(len_maxd))

      call matcal3( &
                   osiila,del2la,osii,del2,am,bm,cmm,ilev, &
                   lmtotal,lm,la, &
                   ag,bg,ah,bh,lsr,mindex,ptoit, &
                   sc(id(6)),sc(id(7)), &
                   sc(id(8)),sc(id(9)),sc(id(10)), &
                   sc(id(11)),sc(id(12)), &
                   a,tref,psref,rgas,rgocp,dt,alfmod &
                   )

      deallocate(sc)

      !     * add linear terms to t-1 values.
      !     * "SEMI-IMPLICIT" trick used to add l(x0) terms to both this
      !     * routine and to dyncalh.
      !     * CALCULATE COMPLEX RHS'S FOR T,PS FROM RESULTING REAL WORK
      !     * arrays calculated in lincal.

      allocate(sc(len_maxd))

      call lincal3    ( &
                       pm , cm , sc(id(13)), esm , sc(id(14)), tracm, &
                       la, lm, lsr, ilev, levs, lmtotal, &
                       pm , cm , tm , esm , psm , tracm , &
                       p, c, t, es, ps, trac, itrspec, ntrspec, &
                       sc(id(15)), sc(id(15)), &
                       del2la, am, bm, cmm, &
                       rgas, tref, 1./(2. * dt) &
                       )

      do mnk = 1,ilev * la
        tm (mnk) = cmplx(sc( id(13) + (2 * mnk - 2) ) , &
                   sc(id(13) + (2 * mnk - 1) ) )
      end do ! loop 227

      do mn = 1,la
        psm (mn) = cmplx(sc( id(14) + (2 * mn - 2) ) , &
                   sc(id(14) + (2 * mn - 1) ) )
      end do ! loop 228

      deallocate(sc)

      !     * calculate psi,chi from,vort,div.

      call qdtfpc3 (p,c,p,c,rns2la,la,ilev, - 1)
      call scof2  (press,la,1,0)
      !---------------------------------------------------------------------
      !     * section 3 - latitude loop(s) (from south to north).
      !
      !     * loop 295 does non-linear dynamics part.
      !     * loop 395 does physics part.
      !
      !     * initialize convective counters, global amount of fixer and
      !     * the so-called energetics. this is done in 2 steps.
      !
      !     * initialization of the private (for each latitude
      !     * set (task)) accumulators.
      !
      do j = 1,ntask_p
        bwgk(j)  = 0.
        qfso(j)  = 0.
        !
        do l = 1,ilev
          tficqj  (l,j)  = 0.
          totenerj(l,1,j) = 0.
          totenerj(l,2,j) = 0.
          totenerj(l,3,j) = 0.
          totenerj(l,4,j) = 0.
          totenerj(l,5,j) = 0.
          totenerj(l,6,j) = 0.
          totenerj(l,7,j) = 0.
          qmomj(l,j)     = 0.
          scalj(l,j)     = 0.
        end do ! loop 234
        !
        do n = 1,ntrac
          do l = 1,ilev
            tficxj(l,n,j) = 0.
            tphsxj(l,n,j) = 0.
            tracolj(l,n,j) = 0.
            tmomj  (l,n,j) = 0.
            tscalj (l,n,j) = 0.
          end do ! loop 235
        end do ! loop 236
        !
      end do ! loop 237
      !
      !     * initialization of the total accumulators in which
      !     * each latitude set (task) will participate through
      !     * their private contribution.
      !
      bwgkt = 0.
      qfsot = 0.
      tficq = 0.
      !
      do l = 1,ilev
        totener(l,1) = 0.
        totener(l,2) = 0.
        totener(l,3) = 0.
        totener(l,4) = 0.
        totener(l,5) = 0.
        totener(l,6) = 0.
        totener(l,7) = 0.
        tficql(l)    = 0.
        qmom(l)      = 0.
        scal(l)      = 0.
      end do ! loop 238
      !
      do n = 1,ntrac
        tficx(n) = 0.
        do l = 1,ilev
          tracol(l,n) = 0.
          tmom  (l,n) = 0.
          tscal (l,n) = 0.
          tficxl(l,n) = 0.
          tphsxl(l,n) = 0.
        end do ! loop 239
      end do ! loop 240
      !
      !     * swap prognostic spectral data to format more suitable for
      !     * transforms. the result is stored in work arrays "SPEC1"/"SPEC2".
      !
      call swapf(spec1,spec2, &
                 ps,p,c,t,es,trac,fvort, &
                 la,ilev,levs,ntrspec,wrkt,unitf)
      !======================================================================
      !     * legendre transform from spectral space, distributed in parallel
      !     * over m-space.
      !     * note that "STATIC" scheduling is used to ensure work is divided
      !     * equally among the openmp processors.
      !
      !$omp parallel do schedule(static),private(mm,m,na,nl,nr,ntot)
      do mm = 1, lm
        m   = mindex(mm)
        na  = lsrtotal(2,m)
        nl  = lsr(1,mm)
        nr  = lsr(1,mm + 1) - 1
        ntot = nr - nl + 1
#ifdef with_MPI_
        !
        !       * fourier output array should be local to each node and in
        !       * 1,lm,2,lm-1,... order, for spec_xfer routine.
        !
        call legf2(four1dm(1,1,1,mm),spec1(1,nl),spec2(1,nl), &
                   ilev,levs, &
                   alpd(1,na),dalpd(1,na),delalpd(1,na), &
                   nlatd,itrspec,ntrspec, &
                   m,ntot)
#endif
#ifndef with_MPI_
        !
        !       * fourier output array should be over whole triangle in
        !       * usual 1,2,,,,lm order.
        !
        call legf2(four1d(1,1,1,m),spec1(1,nl),spec2(1,nl), &
                   ilev,levs, &
                   alpd(1,na),dalpd(1,na),delalpd(1,na), &
                   nlatd,itrspec,ntrspec, &
                   m,ntot)
#endif

      end do
      !$omp end parallel do
      !
#ifdef with_MPI_
      !
      !     * convert from all latitudes, some m => some latitudes, all m.
      !
      nl2 = 2 * nlevi
      call spec_fwd_xfer2(nl2,ilatd,nlatd,lm,lmtotal,four1dm,four1dj, &
                          sbuf,sz,soffset,roffset)
#endif
      !
      !     * at this point, the fourier arrays contain all the m-space
      !     * information for the subset of latitudes (ilatd) on each node.
      !     * we can then proceed with the grid calculations in the ensuing
      !     * "CORE" dynamics loop.
      !
      !     * abort if running with sublatitudes.
      !
      if (lond < lonsld)   call xit('GCM', - 25)

      !$omp parallel do schedule(dynamic,1),private(j,ioff,joff)
      do j = 1, ntask_d
        ioff = (j - 1) * lond
        joff = (j - 1) * nlatjd

        call core15di (j,   joff, &
#ifdef with_MPI_
                       four1dj,   nlevi,

#endif
#ifndef with_MPI_
        four1d,    nlevi, &
#endif
  itrspec,  ntrspec, &
   alfmod,     sref,    spow,    smin,    qmin, &
#ifdef with_MPI_
  fourd1j,  fourd2j, fourd3j,  nlevo1,  nlevo2,  nlevo3) &
#endif
#ifndef with_MPI_
  fourd1,   fourd2,  fourd3,   nlevo1,  nlevo2,  nlevo3)
#endif

      end do
      !$omp end parallel do
      !
#ifdef with_MPI_
      !
      !     * convert from some latitudes, all m => all latitudes, some m.
      !
      nl2 = 2 * nlevo1
      call spec_bwd_xfer2(nl2,ilatd,nlatd,lm,lmtotal,fourd1j,fourd1m, &
                          sbuf,sz,soffset,roffset)
      nl2 = 2 * nlevo2
      call spec_bwd_xfer2(nl2,ilatd,nlatd,lm,lmtotal,fourd2j,fourd2m, &
                          sbuf,sz,soffset,roffset)
      nl2 = 2 * nlevo3
      call spec_bwd_xfer2(nl2,ilatd,nlatd,lm,lmtotal,fourd3j,fourd3m, &
                          sbuf,sz,soffset,roffset)
#endif
      !
      !     * at this point, the fourier arrays contain all the latitude
      !     * information for the subset of m-space (lm) on each node.
      !     * we can then proceed with the legendre transformation back to
      !     * spectral space.
      !
      !     * get the memory dynamically for the local array sptp.
      !     * the release of the memory will be done after the swapping.
      !
      nlev = 3 * ilev + levs + ntrspec * ilev + 2
      allocate(sptp(nlev,la))
      !
      !     * legendre transform to spectral space, distributed in parallel
      !     * over m-space.
      !     * note that "STATIC" scheduling is used to ensure work is divided
      !     * equally among the openmp processors.
      !
      !$omp parallel do schedule(static),private(mm,m,na,nl,nr,ntot)
      do mm = 1, lm
        m   = mindex(mm)
        na  = lsrtotal(2,m)
        nl  = lsr(1,mm)
        nr  = lsr(1,mm + 1) - 1
        ntot = nr - nl + 1
#ifdef with_MPI_
        !
        !       * fourier output array should be local to each node and in
        !       * 1,lm,2,lm-1,... order, for spec_xfer routine.
        !
        call legbd2(sptp(1,nl), &
                    fourd1m(1,1,1,mm),fourd2m(1,1,1,mm),fourd3m(1,1,1,mm), &
                    alpdx(1,na),dalpdx(1,na),delalpdx(1,na), &
                    wlda,wocslda,ilev,levs,nlatd, &
                    itrspec,ntrspec, &
                    m,ntot)
#endif
#ifndef with_MPI_
        !
        !       * fourier output array should be over whole triangle in
        !       * usual 1,2,,,,lm order.
        !
        call legbd2(sptp(1,nl), &
                    fourd1(1,1,1,m),fourd2(1,1,1,m),fourd3(1,1,1,m), &
                    alpdx(1,na),dalpdx(1,na),delalpdx(1,na), &
                    wlda,wocslda,ilev,levs,nlatd, &
                    itrspec,ntrspec, &
                    m,ntot)
#endif

      end do
      !$omp end parallel do
      !
      call swaptf(tt,sptp,wrkt,la,nlev,unitf)
      deallocate(sptp)
      !=====================================================================
      !     * perform an implicit timestep minus the physics
      !     * tendencies. these will be added explicitly later just
      !     * before the horizontal diffusion.

      allocate(sc(len_maxd))

      call nouval3( &
                   p, c, t, es, ps, trac, itrspec, ntrspec, &
                   lr, la, lm, lsr, ilev, levspec, lmtotal, &
                   pt, ct, tt, est, pst, tract, &
                   sc(id(15)), sc(id(15)), &
                   osiila, del2la, &
                   am, bm, cmm, &
                   phis,tref,rgas,dt &
                   )

      deallocate(sc)

      !     * initialized tendencies based on above new values so that
      !     * these added to physics tendencies and multiplied by
      !     * 2.*delt will give new predicted values.

      twodti = 1./(2. * dt)
      do mnk = 1,ilev * la
        tt(mnk) = t(mnk) * twodti
        pt(mnk) = p(mnk) * twodti
        ct(mnk) = c(mnk) * twodti
      end do ! loop 296

      do mnk = 1,levs * la
        est(mnk) = es(mnk) * twodti
      end do ! loop 297

      do n = 1,ntrspec
        do mnk = 1,ilev * la
          tract(mnk,n) = trac(mnk,n) * twodti
        end do
      end do ! loop 298
      !
      !     * calculate psi,chi from,vort,div for upcoming physics
      !     * loop.

      call qdtfpc3 (p,c,p,c,rns2la,la,ilev, - 1)
      !
      !     * swap prognostic spectral data to format more suitable for
      !     * transforms. the result is stored in work arrays "SPEC1"/"SPEC2".
      !
      call swapf(spec1,spec2, &
                 ps,p,c,t,es,trac,fvort, &
                 la,ilev,levs,ntrspec,wrkt,hoskf)
      !==================================================================
      !
      !     * legendre transform from spectral space, distributed in parallel
      !     * over m-space.
      !     * note that "STATIC" scheduling is used to ensure work is divided
      !     * equally among the openmp processors.
      !
      !$omp parallel do schedule(static),private(mm,m,na,nl,nr,ntot)
      do mm = 1, lm
        m   = mindex(mm)
        na  = lsrtotal(2,m)
        nl  = lsr(1,mm)
        nr  = lsr(1,mm + 1) - 1
        ntot = nr - nl + 1
#ifdef with_MPI_
        !
        !       * fourier output array should be local to each node and in
        !       * 1,lm,2,lm-1,... order, for spec_xfer routine.
        !
        call legf2(four1pm(1,1,1,mm),spec1(1,nl),spec2(1,nl), &
                   ilev,levs, &
                   alp(1,na),dalp(1,na),delalp(1,na), &
                   nlat,itrspec,ntrspec, &
                   m,ntot)
#endif
#ifndef with_MPI_
        !
        !       * fourier output array should be over whole triangle in
        !       * usual 1,2,,,,lm order.
        !
        call legf2(four1p(1,1,1,m),spec1(1,nl),spec2(1,nl), &
                   ilev,levs, &
                   alp(1,na),dalp(1,na),delalp(1,na), &
                   nlat,itrspec,ntrspec, &
                   m,ntot)
#endif

      end do
      !$omp end parallel do
      !
#ifdef with_MPI_
      !
      !     * convert from all latitudes, some m => some latitudes, all m.
      !
      nl2 = 2 * nlevi
      call spec_fwd_xfer2(nl2,ilat,nlat,lm,lmtotal,four1pm,four1pj, &
                          sbuf,sz,soffset,roffset)
#endif
      !
      !     * at this point, the fourier arrays contain all the m-space
      !     * information for the subset of latitudes (ilat) on each node.
      !     * we can then proceed with the grid calculations in the ensuing
      !     * "CORE" physics loop.
      !
      !     * abort if running with sublatitudes.
      !
      if (lonp < lonsl)   call xit('GCM', - 27)
      !
      !$omp parallel do schedule(dynamic,1),private(j,ioff,joff,ioffz,joffz)
      do j = 1, ntask_p
        ioff = (j - 1) * lonp
        joff = (j - 1) * nlatj
        il1 = 1
        il2 = lonp
        ioffz = (j - 1) * lonsz
        joffz = (j - 1) * nlatj
        il1z = 1
        il2z = lonsz

        call core18p (j, ioff,     joff, ioffz, joffz, &
#ifdef with_MPI_
                      four1pj,   nlevi, &
#endif
#ifndef with_MPI_
                      four1p,    nlevi, &
#endif
                      envelop, gspong, gnogwds, gnogwdh, gnogwdm, ncdim, nadim, lmam, &
                      lcsw,   lclw,  lscosp, alfmod,

        il1,    il2,     il1z, il2z, lev, &
   itrvar,itraflx, ntrspec,     inp,  isulf,  iexplvol, ivtau, &
   ntracp, iaind, &
     igwd, nazmth,    nhar, &
    kount,    gmt,     day,     dt, &
    qrefl,  qrefu,    sref,    spow,   smin,   qmin, &
  totenerj,  qmomj,  tficqj, tracolj,  tmomj, tficxj, tphsxj, &
  tscalj, scalj, &
#ifdef with_MPI_
  fourp1j,  nlevop) &
#endif
#ifndef with_MPI_
  fourp1,   nlevop)
#endif

      end do
      !$omp end parallel do
      !
#ifdef with_MPI_
      !
      !     * convert from all latitudes, some m => some latitudes, all m.
      !
      nl2 = 2 * nlevop
      call spec_bwd_xfer2(nl2,ilat,nlat,lm,lmtotal,fourp1j,fourp1m, &
                          sbuf,sz,soffset,roffset)
#endif
      !
      !     * at this point, the fourier arrays contain all the latitude
      !     * information for the subset of m-space (lm) on each node.
      !     * we can then proceed with the legendre transformation back to
      !     * spectral space.
      !
      !     * get the memory dynamically for the local array sptp.
      !     * the release of the memory will be done after the swapping.
      !
      nlev = 3 * ilev + levs + ntrspec * ilev
      allocate(sptp(nlev,la))
      !
      !     * legendre transform to spectral space, distributed in parallel
      !     * over m-space.
      !     * note that "STATIC" scheduling is used to ensure work is divided
      !     * equally among the openmp processors.
      !
      !$omp parallel do schedule(static),private(mm,m,na,nl,nr,ntot)
      do mm = 1, lm
        m   = mindex(mm)
        na  = lsrtotal(2,m)
        nl  = lsr(1,mm)
        nr  = lsr(1,mm + 1) - 1
        ntot = nr - nl + 1
#ifdef with_MPI_
        !
        !       * fourier output array should be local to each node and in
        !       * 1,lm,2,lm-1,... order, for spec_xfer routine.
        !
        call legbp2(sptp(1,nl), &
                    fourp1m(1,1,1,mm), &
                    alpx(1,na),dalpx(1,na), &
                    wla,wocsla,ilev,levs,nlat, &
                    itrspec,ntrspec, &
                    m,ntot)
#endif
#ifndef with_MPI_
        !
        !       * fourier output array should be over whole triangle in
        !       * usual 1,2,,,,lm order.
        !
        call legbp2(sptp(1,nl), &
                    fourp1(1,1,1,m), &
                    alpx(1,na),dalpx(1,na), &
                    wla,wocsla,ilev,levs,nlat, &
                    itrspec,ntrspec, &
                    m,ntot)
#endif

      end do
      !$omp end parallel do
      !
      call swaptf(tt,sptp,wrkt,la,nlev,hoskf)
      deallocate(sptp)
      !
      !     * finalization of the contribution of each latitude set (task)
      !     * to the total accumulators for energetics, fixers ect..
      !     * they were all initialized to zero at the begin of section 3
      !     * just before the s-l latitude loop.
      !
      !     * using mpi_allgather to perform the same calculation on all nodes
      !     * in the same order.
      !
      do j = 1, ntask_p
        xfer % bwgk(j)  = bwgk(j)
        xfer % qfso(j)  = qfso(j)
        !
        do l = 1,ilev
          xfer % totenerj(l,1,j) = totenerj(l,1,j)
          xfer % totenerj(l,2,j) = totenerj(l,2,j)
          xfer % totenerj(l,3,j) = totenerj(l,3,j)
          xfer % totenerj(l,4,j) = totenerj(l,4,j)
          xfer % totenerj(l,5,j) = totenerj(l,5,j)
          xfer % totenerj(l,6,j) = totenerj(l,6,j)
          xfer % totenerj(l,7,j) = totenerj(l,7,j)
          xfer % tficqj  (l,j)   = tficqj  (l,j)
          xfer % qmomj   (l,j)   = qmomj   (l,j)
          xfer % scalj   (l,j)   = scalj   (l,j)
        end do
        !
        do n = 1,ntrac
          do l = 1,ilev
            xfer % tracolj(l,n,j) = tracolj(l,n,j)
            xfer % tmomj  (l,n,j) = tmomj  (l,n,j)
            xfer % tscalj (l,n,j) = tscalj (l,n,j)
            xfer % tficxj (l,n,j) = tficxj (l,n,j)
            xfer % tphsxj (l,n,j) = tphsxj (l,n,j)
          end do
        end do
      end do

#ifdef with_MPI_
      call mpi_allgather(xfer,    one_4, xfertype, &
                         totxfer, one_4, xfertype, &
                         agcm_commwrld, ierr)
#endif
      !
      do inode = 1, nnode
        xf_ptr       => totxfer(inode)
        !
        do j = 1,ntask_p
          bwgkt = bwgkt + xf_ptr % bwgk(j)
          qfsot = qfsot + xf_ptr % qfso(j)
          !
          do  l = 1,ilev
            totener(l,1) = xf_ptr % totenerj(l,1,j) + totener(l,1)
            totener(l,2) = xf_ptr % totenerj(l,2,j) + totener(l,2)
            totener(l,3) = xf_ptr % totenerj(l,3,j) + totener(l,3)
            if (moist /= nc4to8("SL3D") .and. &
                moist /= nc4to8("SLQB") ) then
              totener(l,4) = xf_ptr % totenerj(l,4,j) + totener(l,4)
              qmom   (l)   = xf_ptr % qmomj   (l,j)   + qmom   (l)
              scal   (l)   = xf_ptr % scalj   (l,j)   + scal   (l)
            end if
            totener(l,5) = xf_ptr % totenerj(l,5,j) + totener(l,5)
            totener(l,6) = xf_ptr % totenerj(l,6,j) + totener(l,6)
            totener(l,7) = xf_ptr % totenerj(l,7,j) + totener(l,7)
            tficql(l) = xf_ptr % tficqj(l,j) + tficql(l)
          end do
          !
          do  n = 1,ntrac
            if (itrvar /= nc4to8("SL3D") .and. &
                itrvar /= nc4to8("SLQB") ) then
              do l = 1,ilev
                tracol(l,n) = xf_ptr % tracolj(l,n,j) + tracol(l,n)
                tmom  (l,n) = xf_ptr % tmomj  (l,n,j) + tmom  (l,n)
                tscal (l,n) = xf_ptr % tscalj (l,n,j) + tscal (l,n)
              end do
            end if
            do l = 1,ilev
              tficxl(l,n) = tficxl(l,n)  + xf_ptr % tficxj(l,n,j)
              tphsxl(l,n) = tphsxl(l,n)  + xf_ptr % tphsxj(l,n,j)
            end do
          end do
          !
        end do
      end do
      !--------------------------------------------------------------------
      !     * section 4- end of latitude loops.

      !     * calculation of total energy diagnostics.

      allocate(sc(len_ie))

      call enersvb (totener,tracol,t,es,trac,phis,ps,press, &
                    sc(ie(1)),sc(ie(2)),sc(ie(3)),sc(ie(4)), &
                    qsrcratl,tficql,tficq, &
                    xsrcratl,tficxl,tficx,tficxm,tphsxl, &
                    xsrcrat,xsrcrm1,itradv,xref,xpp,xp0,xpm, &
                    qmom,scal,tmom,tscal,ttot,tscm, &
                    xsrc0,xsrcm,xscl0,xsclm, &
                    delt,moist,itrvar,la,ilev,levs, &
                    iepr,kount,fs,fx, &
                    ntrac,ntraca,dofiltr)

      deallocate(sc)
      !--------------------------------------------------------------------
      !     * section 5 - remaining spectral calculations, including
      !     *             horizontal diffusion and timefilter.
      !     *             also mass conservation for s/l.
      !
      !     * perform an explicit timestep from the current timestep
      !     * physics tendencies.
      !
      call nouvalp( &
                   p, c, t, es, trac, &
                   la, ilev, levspec, dt, itrspec, ntrspec, &
                   pt, ct, tt, est, tract)

      call hdifus6 (p,c,t,es,trac,la,ilev,levspec, &
                    lm,mindex,lmtotal,lsr, &
                    dt,ktr,sg,sh,itrspec,ntrspec, &
                    disp,disc,dist,dises,disx,scrit, &
                    kfirst,klast,nfirst)
      !
      !     * READ-BACK X'(T), I.E. VALUES BEFORE NOUVAL.
      !
      call sptemp( - 1,pm, cm, tm, esm, psm, tracm, &
                  pmb,cmb,tmb,esmb,psmb,tracmb, &
                  itrspec,ntrspec,ilev,levspec,la)
      !
      !     * for the following section, the conservation on the (0.0)
      !     * coefficient only applies in a multi-mode world when mynode=0,
      !     * ie the first row of the spectral triangle.
      !
      if (mynode == 0) then
        !
        !      * adjust lnps as to conserve mass exactly.
        !      * correction must be done here, since must apply on "TIME T" ps
        !      * for consistency with "TIME T" press, yet previous ps is
        !      * OVERWRITTEN IN NOUVAL IN MEMORY. IN ADDITION, DON'T WANT TO DO
        !      * correction between filtering and unfiltering.

        ratio = log(real(press(1)) * (1./(sqrt(2.) * avgps)))

        psm(1) = psm(1) - cmplx(sqrt(2.) * ratio,0.)
      end if

      if (moist == nc4to8("   Q")) then
        !
        !        * adjust moisture as to eliminate artificial source created in
        !        * "HOLE-FILLING".
        !
        do l = 1,levs
          do i = 1,la
            mnk = (l - 1) * la + i
            esm(mnk) = esm(mnk) * (1. - qsrcratl(l))
          end do
        end do ! loop 515
      end if

      if (itrvar /= nc4to8("SL3D") .and. itrvar /= nc4to8("SLQB")) then
        !
        !        * adjust tracer as to eliminate artificial source created in
        !        * "HOLE-FILLING".
        !
        do na = 1,ntrspec
          n = indxa(na)
          if (itrvar == nc4to8("   Q") .or. &
              (itrvar == nc4to8("QHYB") .and. xref(n) == 0.) ) then
            do l = 1,ilev
              do i = 1,la
                mnk = (l - 1) * la + i
                tracm(mnk,na) = tracm(mnk,na) * (1. - xsrcratl(l,n))
              end do
            end do

          end if
        end do
      end if

      !     * apply time filter in two parts:
      !     * X (T+1) BECOMES X' (T+1) IN ARRAYS X AND
      !     * X'(T) BECOMES X''(T) IN ARRAYS XMA.

      if (ifdiff /= 1) then
        call tfiltre (p,c,t,es,ps, pm ,cm ,tm ,esm ,psm , &
                      fp,fc,ft,fs,fps, ilev,levspec,la, ltf2)
        if (ltf2)   call tf2(trac,tracm,fx,la * ilev * ntrspec)
        call tf1(trac,tracm,fx,la * ilev * ntrspec)
        ltf2 = .true.
      end if
      !
      !     * WRITE-OUT PARTLY FILTERED NEW FIELDS, X'.
      !
      call sptemp( + 1,p,  c,  t,  es,  ps,  trac, &
                  pmb,cmb,tmb,esmb,psmb,tracmb, &
                  itrspec,ntrspec,ilev,levspec,la)

      !     * RESTORE X FROM PARTLY FILTERED FIELD X' IN ARRAYS X.

      if (ifdiff /= 1) then
        call ufiltre (p,c,t,es,ps, pm ,cm ,tm ,esm ,psm , &
                      fp,fc,ft,fs,fps, ilev,levspec,la)
        call undotf1(trac,tracm,fx,la * ilev * ntrspec)
      end if
      !
      !     * increment kount,ndays and nsecs.
      !
      dt     = delt
      ifdiff = 0
      k      = kount
      !
      !     * set flag before kount is incremented so that the extra gwd qts
      !     * are saved at same timesteps as spectral fields when israd=issp.
      !
      kount_inst_extragwd = kount
      lsinst_extragwd = lsrad
      !
      !
      !     * save previous value of "IYMDH" for use in saving
      !     * accumulated fields at end of a day in "YYMMDD24"
      !     * format if running with "ISAVDTS".
      !     * this is also used generally for ctem output and restart data.
      !
      iyearo = iyear
      imdho = imdh
      call gcmtym2x(iday,kount,ndays,nsecs,kfinal,ktotal, &
                    delt,incd,lday,sec2)
      !
      !     * save accumulated fields if requested.
      !     * first call saving settings routine again to ensure proper
      !     * logical :: switches set for these fields.
      !
      call saving9 (lssp,lsgg,lsrad,lsbeg,lstr,lshf,lcsw,lclw,lscosp, &
                    issp,isgg,israd,isbeg,istr,ishf,icsw,iclw,iscosp, &
                    lsday,delt,ndays,nsecs)
      !
      if (lsday .and. mynode == 0) then
        !
        !       * write ghg constants to history file.
        !       * use gll temporary workspace.
        !
        call setlab(ibuf,nc4to8("GRID"),kount,nc4to8("XXXX"),0,1,1,10,1)
#ifndef carbon
        ibuf(3) = nc4to8(" CO2")
        gll(1) = co2_ppm
        call putfld2(nupr,gll,ibuf,ngll)
#endif
        !
        ibuf(3) = nc4to8(" CH4")
        gll(1) = ch4_ppm
        call putfld2(nupr,gll,ibuf,ngll)
        !
        ibuf(3) = nc4to8(" N2O")
        gll(1) = n2o_ppm
        call putfld2(nupr,gll,ibuf,ngll)
        !
        ibuf(3) = nc4to8(" F11")
        gll(1) = f11_ppm
        call putfld2(nupr,gll,ibuf,ngll)
        !
        ibuf(3) = nc4to8(" F12")
        gll(1) = f12_ppm
        call putfld2(nupr,gll,ibuf,ngll)
        !
        ibuf(3) = nc4to8("F113")
        gll(1) = f113_ppm
        call putfld2(nupr,gll,ibuf,ngll)
        !
        ibuf(3) = nc4to8("F114")
        gll(1) = f114_ppm
        call putfld2(nupr,gll,ibuf,ngll)
      end if
      !
      !     * check if this is the last job step.
      !
      if (kount < ktotal) goto 200
      !----------------------------------------------------------------------
      !     * section 6 - save restart information.
      !                   end of time step loop.
      !
      !     * READ-BACK X'(T) INTO ARRAYS X BEFORE WRITING RESTART FILE.

      call sptemp( - 1,p, c, t, es, ps, trac, &
                  pmb,cmb,tmb,esmb,psmb,tracmb, &
                  itrspec,ntrspec,ilev,levspec,la)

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
        6008     format('0 *** GCM RUN HAS COMPLETED SUCCESSFULLY *** ')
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
      6015 format (' LA,LR,LM,KTR,LRLMT = ',5i6)
      6020 format (' TIM.FILT.(Z,D,T,PS,ES,X) = ',1p,6e12.3)
      6021 format (' HOR.DIFU.(Z,D,T,ES,X) = ',1p,5e12.3,' S CRIT = ',e12.3)
      6026 format (' ',60x,a4,i10,2x,a4,5i6)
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

