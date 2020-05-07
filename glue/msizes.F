#include "cppdef_config.h"
#include "cppdef_sizes.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      MODULE MSIZES
C=======================================================================
C     * Aug 14,2018 - M. Lazare. - Remove unused IFLM. 
C     * NOV 1,2017  - J. COLE.   - ADD VARIABLES TO HANDLE ZONAL FIELDS
C     * APR 18,2015 - F. MAJAESS.- ADD "NTLKD" DEFINITION TO BETTER
C     *                            HANDLE NO LAKE TILES IN TRINFO10
C     *                            NAMELISTS.
C     * FEB 12,2015 - M. LAZARE. - ADD TILING DIMENSIONS BASED ON
C                                  NAMELIST OUTPUT (FOR GCM18+).
C     *                          - REMOVE ILEVP2 (UNUSED), BACKSTITCHED.
C     * DEC 15,2003 - M. LAZARE. - PARMS13B SPLIT INTO MSIZES,PSIZES.
C     * DEC 10,2003 - M. LAZARE. - NINTSW NOW HARD-CODED.    
C     *                          - $NNODE$ -> $NNODE_A$.
C     *                          - NTRACN,NTRACA ADDED.
C     *                          - NTRACA USED INSTEAD OF NTRAC IN NLEV1E.
C     * DEC 03,2003 - L. SOLHEIM - CONSOLODATION OF "PARMSUB" PARAMETERS
C                                  INTO A SINGLE MODULE
C=======================================================================
C
C     * number of smp nodes ...use MPI for NNODE>1
      INTEGER, PARAMETER :: NNODEX = _PAR_NNODE_A

C     * number of tracers
      INTEGER, PARAMETER :: NTRAC  = _PAR_NTRAC
      INTEGER, PARAMETER :: NTRACA = _PAR_NTRACA
      INTEGER, PARAMETER :: NTRACN = _PAR_NTRACN
C
C     * number of mosaic tiles per grid cell and
C     * total number of tiles.
C
      INTEGER, PARAMETER :: NTLD=_PAR_NTLD
      INTEGER, PARAMETER :: NTLK=_PAR_NTLK
      INTEGER, PARAMETER :: NTWT=_PAR_NTWT
      INTEGER, PARAMETER :: IM = NTLD+NTLK+NTWT
      INTEGER, PARAMETER :: NTLKD = MAX(NTLK,1) 

C.....Physical dimension sizes

C     * number of model levels
      INTEGER, PARAMETER :: ILEV = _PAR_ILEV
      INTEGER, PARAMETER :: ILEVP1 = ILEV + 1

C     * number of moisture levels
      INTEGER, PARAMETER :: LEVS = _PAR_LEVS

C     * number of longitudes on the physics grid
      INTEGER, PARAMETER :: LONSL   = _PAR_LONSL
      INTEGER, PARAMETER :: ILGSL    = LONSL + 2

C     * number of longitudes on the zonal gird (obviously 1)
      INTEGER, PARAMETER :: LONSZ   = 1

C     * number of longitudes on the dynamics grid
      INTEGER, PARAMETER :: LONSLD = _PAR_LONSLD
      INTEGER, PARAMETER :: ILGSLD = LONSLD + 2

C     * number of gaussian latitudes on physics grid
      INTEGER, PARAMETER :: NLAT = _PAR_NLAT
      INTEGER, PARAMETER :: ILAT  = NLAT/NNODEX

C     * number of gaussian latitudes on dymanics grid
      INTEGER, PARAMETER :: NLATD = _PAR_NLATD
      INTEGER, PARAMETER :: ILATD = NLATD/NNODEX

C.....Parameters related to using multi- or sub- latitudes

C     * grid points per slice in physics
      INTEGER, PARAMETER :: LONP = _PAR_LON

C     * grid points per slice in dynamics
      INTEGER, PARAMETER :: LOND = _PAR_LOND

C     * number of chained physics latitudes or 1 for sublatitude cases
      INTEGER, PARAMETER :: NLATJ = MAX(LONP/LONSL,1)

C     * number of chained dymanics latitudes or 1 for sublatitude cases
      INTEGER, PARAMETER :: NLATJD = MAX(LOND/LONSLD,1)

      INTEGER, PARAMETER :: NLATJM = MAX(NLATJ,NLATJD)

C     * physics "chained latitude" dimension
C     * ILG = LONP+1        for sublatitude case
C     * ILG = ILGSL*NLATJ+1 for chained latitude case
      INTEGER, PARAMETER :: ILG = _PAR_ILG

C     * Zonal mean latitude dimension
       INTEGER, PARAMETER :: ILGZ = LONSZ+1

C
C     * physics tile gathered array dimension
C
      INTEGER, PARAMETER :: ILGL = ILG*NTLD
      INTEGER, PARAMETER :: ILGK = ILG*NTLK
      INTEGER, PARAMETER :: ILGW = ILG*NTWT
      INTEGER, PARAMETER :: ILGM = MAX(ILGL,ILGK,ILGW)

C     * dynamics "chained latitude" dimension
C     * ILGD = LOND+1          for sublatitude case
C     * ILGD = ILGSLD*NLATJD+1 for chained latitude case
      INTEGER, PARAMETER :: ILGD = _PAR_ILGD

C     * physics "chained latitude" dimension
      INTEGER, PARAMETER :: ILG_TP = ILGSL*NLATJ+1

C     * dynamics "chained latitude" dimension
      INTEGER, PARAMETER :: ILG_TD = ILGSLD*NLATJD+1

C     * used to dimension arrays in "GR1" common
      INTEGER, PARAMETER :: IDLM = MAX(ILG*ILEV,ILGD*ILEV,ILG_TP*ILEV)

C     * first dimension of physics "pak" arrays
      INTEGER, PARAMETER :: IP0J = LONSL*ILAT+1

C     * first dimension of zonal "pak" arrays
      INTEGER, PARAMETER :: IP0JZ = LONSZ*ILAT+1

C     * first dimension of dynamics "pak" arrays 
      INTEGER, PARAMETER :: DP0J = LONSLD*ILATD+1

      INTEGER, PARAMETER :: LON_TP = LONSL*NLATJ

      INTEGER, PARAMETER :: LON_TD = LONSLD*NLATJD

C     * number of itterations in physics lattitude loop
      INTEGER, PARAMETER :: NTASK_P = LONSL*ILAT/LONP

C     * number of itterations in dynamics lattitude loop
      INTEGER, PARAMETER :: NTASK_D = LONSLD*ILATD/LOND

      INTEGER, PARAMETER :: NTASK_M = MAX(NTASK_P,NTASK_D)

C     * number of itterations in physics lattitude loop for sublatitude case
      INTEGER, PARAMETER :: NTASK_TP = ILAT/NLATJ

C     * number of itterations in dynamics lattitude loop for sublatitude case
      INTEGER, PARAMETER :: NTASK_TD = ILATD/NLATJD

C.....Spectral parameters

C     * first dimension of complex (fourier) arrays
      INTEGER, PARAMETER :: ILH  = ILGSL/2
      INTEGER, PARAMETER :: ILHD = ILGSLD/2

C     * total spectral triangle sizes
      INTEGER, PARAMETER :: LMTOTAL = _PAR_LMTOTAL
      INTEGER, PARAMETER :: LATOTAL = (LMTOTAL+1)*LMTOTAL/2
      INTEGER, PARAMETER :: IRAM    = LATOTAL+LMTOTAL

C     * local (to each node) spectral sizes
      INTEGER, PARAMETER :: LM   = LMTOTAL/NNODEX
      INTEGER, PARAMETER :: LMP1 = LM + 1
      INTEGER, PARAMETER :: LA   = LATOTAL/NNODEX

C     * complex work space dimensions (local to each node)
      INTEGER, PARAMETER :: RL = LA*ILEV
      INTEGER, PARAMETER :: RS = LA*LEVS

C     * length of idat data buffer in common/ICOM/
      INTEGER, PARAMETER :: 
     &  IP0F = MAX(MAX(ILGSLD*NLATD,2*LATOTAL),20000) + 8

C     * size of GLL work array
      INTEGER, PARAMETER :: 
     &  NGLL = MAX(ILGSLD*NLATD,((ILEV+2)**2)*NLATD)
C
C     * ctem parameters from base file.
C
C
C     LNDCVRMOD ! = 12345 means continuously update land cover
C                   from 1850 to 2100
C               ! = 1990 or any other year means use land cover
C               !   for July of that year all the time.
C
C     LNDCVR_OFFSET ! = offset to add to model year to get calendar
C                   !   year to use for land cover when LNDCVRMOD = 12345
C
C     INITPOOL  ! = -ve means, initialize pools from coupler restart file
C               ! = +ve means, initialize pools as below even if there are
C                   values in the restart file.
C               ! = 0 means, initialize pools from zero
C               ! = 1850 or any other value means initialize pools from that year.
C               !   Of course, the relevant file must be present.
C
      INTEGER, PARAMETER :: INITPOOL=_PAR_INITPOOL
      INTEGER, PARAMETER :: LNDCVRMOD=_PAR_LNDCVRMOD
      INTEGER, PARAMETER :: LNDCVR_OFFSET=_PAR_LNDCVR_OFFSET

      END MODULE MSIZES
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
