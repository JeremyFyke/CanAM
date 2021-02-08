#include "cppdef_config.h"
#include "cppdef_sizes.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module msizes

#ifdef use_spectral
    ! number of smp nodes ...use MPI for NNODE>1
    integer, parameter :: NNODEX = _PAR_NNODE_A
#endif

    !==================
    ! number of tracers
    !==================
    integer, parameter :: NTRAC  = _PAR_NTRAC
    integer, parameter :: NTRACA = _PAR_NTRACA
#ifdef use_spectral
    integer, parameter :: NTRACN = _PAR_NTRACN
#elif defined use_gem
    integer, parameter :: NTRACNA = _PAR_NTRACNA
#endif
    !=========================================
    ! number of mosaic tiles per grid cell and
    ! total number of tiles.
    !=========================================
    integer, parameter :: NTLD=_PAR_NTLD
    integer, parameter :: NTLK=_PAR_NTLK
    integer, parameter :: NTWT=_PAR_NTWT
    integer, parameter :: IM = NTLD+NTLK+NTWT
    integer, parameter :: NTLKD = MAX(NTLK,1) 

    !===========================
    ! Physical dimension sizes
    !===========================

    ! physics "chained latitude" dimension
    !   Spectral Model -> according to jobstring, gets set to the same as
    !       ILG = LONP+1        for sublatitude case
    !       ILG = ILGSL*NLATJ+1 for chained latitude case
    !   GEM Model -> gets set via set_sizes to Grd_ni from GEM's 'grid' namelist
    integer, parameter :: ILG = _PAR_ILG

    ! physics tile gathered array dimensions
    integer, parameter :: ILGL = ILG*NTLD
    integer, parameter :: ILGK = ILG*NTLK
    integer, parameter :: ILGW = ILG*NTWT
    integer, parameter :: ILGM = MAX(ILGL,ILGK,ILGW)

    ! number of model levels
    integer, parameter :: ILEV = _PAR_ILEV

#ifdef use_gem
    integer :: LONSL, NLATJ, LEVS, ICOORD, LAY, ILEVP1, PTOIT
    common /ISIZES/ LONSL, NLATJ, LEVS, ICOORD, LAY, ILEVP1, PTOIT

#if defined (agcm_ctem)
    integer, parameter :: LNDCVRMOD=_PAR_LNDCVRMOD
    integer, parameter :: LNDCVR_OFFSET=_PAR_LNDCVR_OFFSET
#endif

#else if defined use_spectral
    integer, parameter :: ILEVP1 = ILEV + 1

    ! number of moisture levels
    integer, parameter :: LEVS = _PAR_LEVS

    ! number of longitudes on the physics grid
    integer, parameter :: LONSL   = _PAR_LONSL
    integer, parameter :: ILGSL    = LONSL + 2

    ! number of longitudes on the zonal gird (obviously 1)
    integer, parameter :: LONSZ   = 1

    ! number of longitudes on the dynamics grid
    integer, parameter :: LONSLD = _PAR_LONSLD
    integer, parameter :: ILGSLD = LONSLD + 2

    ! number of gaussian latitudes on physics grid
    integer, parameter :: NLAT = _PAR_NLAT
    integer, parameter :: ILAT  = NLAT/NNODEX

    ! number of gaussian latitudes on dymanics grid
    integer, parameter :: NLATD = _PAR_NLATD
    integer, parameter :: ILATD = NLATD/NNODEX

    !-- Parameters related to using multi- or sub- latitudes
    ! nts per slice in physics
    integer, parameter :: LONP = _PAR_LON

    ! nts per slice in dynamics
    integer, parameter :: LOND = _PAR_LOND

    ! number of chained physics latitudes or 1 for sublatitude cases
    integer, parameter :: NLATJ = MAX(LONP/LONSL,1)

    ! number of chained dymanics latitudes or 1 for sublatitude cases
    integer, parameter :: NLATJD = MAX(LOND/LONSLD,1)

    integer, parameter :: NLATJM = MAX(NLATJ,NLATJD)

    ! Zonal mean latitude dimension
    integer, parameter :: ILGZ = LONSZ+1

    ! dynamics "chained latitude" dimension
    ! ILGD = LOND+1          for sublatitude case
    ! ILGD = ILGSLD*NLATJD+1 for chained latitude case
    integer, parameter :: ILGD = _PAR_ILGD

    ! physics "chained latitude" dimension
    integer, parameter :: ILG_TP = ILGSL*NLATJ+1

    ! dynamics "chained latitude" dimension
    integer, parameter :: ILG_TD = ILGSLD*NLATJD+1

    ! used to dimension arrays in "GR1" common
    integer, parameter :: IDLM = MAX(ILG*ILEV,ILGD*ILEV,ILG_TP*ILEV)

    ! first dimension of physics "pak" arrays
    integer, parameter :: IP0J = LONSL*ILAT+1

    ! first dimension of zonal "pak" arrays
    integer, parameter :: IP0JZ = LONSZ*ILAT+1

    ! first dimension of dynamics "pak" arrays 
    integer, parameter :: DP0J = LONSLD*ILATD+1

    integer, parameter :: LON_TP = LONSL*NLATJ

    integer, parameter :: LON_TD = LONSLD*NLATJD

    ! number of itterations in physics lattitude loop
    integer, parameter :: NTASK_P = LONSL*ILAT/LONP

    ! number of itterations in dynamics lattitude loop
    integer, parameter :: NTASK_D = LONSLD*ILATD/LOND

    integer, parameter :: NTASK_M = MAX(NTASK_P,NTASK_D)

    ! number of itterations in physics lattitude loop for sublatitude case
    integer, parameter :: NTASK_TP = ILAT/NLATJ

    ! number of itterations in dynamics lattitude loop for sublatitude case
    integer, parameter :: NTASK_TD = ILATD/NLATJD


    !=====================
    ! Spectral parameters
    !=====================

    ! first dimension of complex (fourier) arrays
    integer, parameter :: ILH  = ILGSL/2
    integer, parameter :: ILHD = ILGSLD/2

    ! total spectral triangle sizes
    integer, parameter :: LMTOTAL = _PAR_LMTOTAL
    integer, parameter :: LATOTAL = (LMTOTAL+1)*LMTOTAL/2
    integer, parameter :: IRAM    = LATOTAL+LMTOTAL

    ! local (to each node) spectral sizes
    integer, parameter :: LM   = LMTOTAL/NNODEX
    integer, parameter :: LMP1 = LM + 1
    integer, parameter :: LA   = LATOTAL/NNODEX

    ! complex work space dimensions (local to each node)
    integer, parameter :: RL = LA*ILEV
    integer, parameter :: RS = LA*LEVS

    ! length of idat data buffer in common/ICOM/
    integer, parameter :: &
        IP0F = MAX(MAX(ILGSLD*NLATD,2*LATOTAL),20000) + 8

    ! size of GLL work array
    integer, parameter :: &
        NGLL = MAX(ILGSLD*NLATD,((ILEV+2)**2)*NLATD)

    !=================================
    ! ctem parameters from base file.
    !=================================
    !
    !     LNDCVRMOD = 12345 means continuously update land cover
    !                   from 1850 to 2100
    !               = 1990 or any other year means use land cover
    !                 for July of that year all the time.
    !
    !     LNDCVR_OFFSET = offset to add to model year to get calendar
    !                     year to use for land cover when LNDCVRMOD = 12345
    !
    !     INITPOOL  = -ve means, initialize pools from coupler restart file
    !               = +ve means, initialize pools as below even if there are
    !                   values in the restart file.
    !               = 0 means, initialize pools from zero
    !               = 1850 or any other value means initialize pools from that year.
    !                 Of course, the relevant file must be present.

    integer, parameter :: INITPOOL=_PAR_INITPOOL
    integer, parameter :: LNDCVRMOD=_PAR_LNDCVRMOD
    integer, parameter :: LNDCVR_OFFSET=_PAR_LNDCVR_OFFSET
#endif

end module msizes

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
