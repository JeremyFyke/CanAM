#include "cppdef_config.h"
#include "cppdef_sizes.h"
!!--- NEW: #define _PAR_IOZTYP 
!!--- NEW: #define _PAR_LEVOZ 
!!--- NEW: #define _PAR_NRFP
!!--- NEW: #define _PAR_IOXTYP 
!!--- NEW: #define _PAR_LEVOX      

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      MODULE PSIZES_19
C=======================================================================
c     * Feb 18/2018 - M.Lazare.    New support for IOZTYP=6 for CMIP6.
C     * Aug 11,2017 - M.Lazare.    Add size definitions for CSLM.
C     * Aug 07,2017 - M.Lazare.    Initial GIT version.
C     * Mar 04,2016 - M.Lazare.    New working version for gcm19:
C     *                            - Add sizes related to ICTEM+1.
C     *                            - LON replaced by LONP.
C     * Feb 12,2015 - M.Lazare.    Previous version for gcm18:
C     *                            - Remove definition of IM and ILGM.
C     *                              These are now calculated in new
C     *                              MSIZES, consistantly with new
C     *                              generalized tiling.
C     * Jul 13,2013 - M.Lazare/    New version for gcm17:
C     * Jul 13,2013 - E. Chan/     - Added parameters for CLASS mosaic tiles.
C     *               K.Vonsalzen. - Moved soil layer definitions from
C     *                              CLASS driver.
C     *                            - Added new sizes for PAM (MSGT,MSGP1,MSGP2). 
C     * MAY 08/2012 - J.COLE.      Previous version psizes_16 for gcm16:
C     *                            - Define value for MAX_SAM, the 
C     *                              maximum number of samples that will
C     *                              be taken in the McICA computations.
C     * MAY 05/2010 - J.COLE/      Previous version psizes_15i for gcm15i:
C     *               K.VONSALZEN/ - "USE_MCICA" and/or "USE_COSP" cpp
C     *               V.ARORA.       directives replace ISCCPSIM" update
C     *                              directive.
C     *                            - Define ICTEM and NOL2PFTS parameters
C     *                              for CTEM.
C     *                            - Define parameter LEVAIR, the number 
C     *                              of aircraft emissions levels.
C     *                            - Define parameter LEVOZC, the number
C     *                              of levels in the Randel historical
C     *                              ozone dataset.
C     *                            - RADFORCE update directive changed
C     *                              to cpp.
C     *                            - USE_MCICA and USE_COSP cpp directives
C     *                              changed to lower case.
C     * FEB 22/2009 - J.COLE.      PREVIOUS VERSION PSIZES_15H FOR GCM15H:
C     *                            - NOW USING DECORRELATION LENGTHS
C     *                              FOR CLOUD OVERLAP (IOVERLAP=2). 
C     * APR 21/2008 - L.SOLHEIM.   PREVIOUS VERSION PSIZES_15G FOR GCM15G:
C     * APR 10/2008 - M.LAZARE/    - ADD "RADFORCE" SECTION.
C     *               J.COLE.      - MODIFY EXPRESSION FOR ILENPHS.
C     *                            - ADD LEVWF PARAMETER STATEMENT FOR
C     *                              AEROCOM EMISSIONS.
C     *                            - REVISED MCICA/ISCCPSIM PARAMATER
C     *                              STATEMENTS.
C     *                            - CLEANED-UP WORKSPACE IN NEW INPARMS_15G.  
C     * FEB 07/2007 - M.LAZARE/    PREVIOUS VERSION PSIZES_15F FOR GCM15F:
C     *               J.COLE.      - MODIFY ABORT CONDITION TO ALLOW IOZTYP=3.
C     *                            - ADD SIZES FOR ISCCP SIMULATOR.
C     * MAY 31/2006 - M.LAZARE.    - REMOVE CALCULATION OF IWRKPH AND IVA,
C     *                              SINCE ARE NO LONGER NEEDED WITH ALL
C     *                              ASSOCIATED WORKSPACE REMOVED FOR THIS
C     *                              NEW VERSION.
C     * DEC 15/2005 - K.VONSALZEN. PREVIOUS VERSION PSIZES_15D FOR GCM15D/E:
C     *                            - NTRACNC AUGMENTED BY TWO (FOR TWO
C     *                              MOMENTUM COMPONENTS).
C     *                            - IWRKC AUGMENTED BY ONE GRID SLICE
C     *                              FOR ADDED CONVECTION INTERNAL
C     *                              WORK ARRAY.
C     * MAY 15/2004 - L.SOLHEIM. PREVIOUS VERSION PSIZES_15B FOR GCM15B/C. 
C=======================================================================
C
      USE MSIZES

C.....Work space requirements
C     IPID is calculated in inparms_16

C.....Land surface (CLASS)
C
C     * number of distinct canopy types in class
C
      INTEGER, PARAMETER :: ICAN   = 4
      INTEGER, PARAMETER :: ICANP1 = ICAN + 1
C
C     * number of soil layers in class
C
      INTEGER, PARAMETER :: IGND = 3
      REAL, PARAMETER :: DELZ(IGND)=(/0.10,0.25,3.75/),
     1                   ZBOT(IGND)=(/0.10,0.35,4.10/)
C
C     * number of vegetation types
C
      INTEGER, PARAMETER :: ICTEM = 9
      INTEGER, PARAMETER :: ICTEMP1 = ICTEM + 1

      INTEGER, DIMENSION(4), PARAMETER :: NOL2PFTS = (/ 2, 3, 2, 2 /)
      INTEGER, PARAMETER :: L2MAX = 3
C
C     * maximum number of lake levels in CSLM.
C
      INTEGER, PARAMETER :: NLKLM = 200, IGL=1

C.....Ozone

C     * switch for input ozone distribution
      INTEGER, PARAMETER :: IOZTYP = _PAR_IOZTYP

C     * number of ozone levels 
      INTEGER, PARAMETER :: LEVOZ = _PAR_LEVOZ

C     * number of levels in Randel ozone dataset
      INTEGER, PARAMETER :: LEVOZC = 24

C.....Oxidants

C     * switch for input oxidants distribution
      INTEGER, PARAMETER :: IOXTYP = _PAR_IOXTYP

C     * number of oxidants levels 
      INTEGER, PARAMETER :: LEVOX = _PAR_LEVOX
      
C.....Stratospheric aerosols
C     * number of levels in ETHZ stratospheric aerosols dataset
#if defined explvol
      INTEGER, PARAMETER :: LEVSA = 70
#else
      INTEGER, PARAMETER :: LEVSA = 1
#endif

C.....Radiation

C     * number of spectral intervals in shortwave radiation code
      INTEGER, PARAMETER :: NBS = 4

C     * number of spectral intervals in longwave radiation code
      INTEGER, PARAMETER :: NBL = 9


C     * number of windfires and open burning levels
      INTEGER, PARAMETER :: LEVWF = 6
C     * number of aircraft emission levels
      INTEGER, PARAMETER :: LEVAIR = 25


#if defined use_mcica
      INTEGER, PARAMETER :: MCICA = 1
#else
      INTEGER, PARAMETER :: MCICA = 0
#endif

! NXLOC => NUMBER OF SUBCOLUMNS TO USE FOR MCICA
#if (defined(use_mcica) || defined(use_cosp))
      INTEGER, PARAMETER :: NXLOC=150
#else
      INTEGER, PARAMETER :: NXLOC=1
#endif

#if defined(use_mcica)
! Potential maximum number of samples that will be taken
! in the McICA computations
#if defined(radforce)
      INTEGER, PARAMETER :: MAX_SAM = 600
#else
      INTEGER, PARAMETER :: MAX_SAM = 1
#endif
#else
      INTEGER, PARAMETER :: MAX_SAM = 1
#endif 

#if (defined(use_mcica) || defined(use_cosp))
! Define the PDF to use for the horizontal variability of cloud condensate
! IDIST = 1 Use beta distribution
! IDIST = 2 Use gamma distribution
      INTEGER, PARAMETER :: IDIST = 2

! IOVERLAP = 0 => MAXIMUM-RANDOM OVERLAP OF CLOUDS (CCCMA)
! IOVERLAP = 1 => MAXIMUM-RANDOM OVERLAP OF CLOUDS (Geleyn and Hollingsworth)
! IOVERLAP = 2 => SET OVERLAP USING DECORRELATION LENGTHS
      INTEGER, PARAMETER :: IOVERLAP = 2

! HORIZONTAL VARIABILITY FLAG FOR CLOUD GENERATOR
! IPPH = 0 => HOMOGENEOUS CLOUDS
! IPPH = 1 => INHOMOGENEOUS CLOUDS
      INTEGER, PARAMETER :: IPPH = 1

! IPPH_RE = 0 => HOMOGENEOUS EFFECTIVE RADIUS IN CLOUDS
! IPPH_RE = 1 => INHOMOGENEOUS EFFECTIVE RADIUS IN CLOUDS
! IVERS = 1, 2 OR 3 => SETS THE LEVEL OF MCICA NOISE (1 CLDS (MOST NOISE), 2 SPEC, 3 REF (LEAST NOISE))
      INTEGER, PARAMETER :: IPPH_RE = 0
      INTEGER, PARAMETER :: IVERS = 1
#endif
C 
#if defined radforce
C
C     * number of radiative forcing perturbations employed
      INTEGER, PARAMETER :: NRFP=_PAR_NRFP
#endif
#if (defined(radforce) || defined(rad_flux_profs))
C
C     * number of levels in diagnostic output fields for
C     * radiative forcing.
      INTEGER, PARAMETER :: LEVRF=ILEV+2
#endif
#if (defined(pla) && defined(pam))
C     * array dimensions for PLA aerosol calculations

      INTEGER, PARAMETER :: MSGT =ILEV-LEVS
      INTEGER, PARAMETER :: MSGP1=MSGT+1
      INTEGER, PARAMETER :: MSGP2=MSGT+2
#endif

      CONTAINS

      SUBROUTINE INPARMS_16(IPID)
c=======================================================================
c     * Feb 18/2018 - M.Lazare.  New support for IOZTYP=6 for CMIP6.
c     * May 08/2012 - M.LAZARE.  New version for gcm16:
c     *                          - Support IOZTYP=5.
c     * Dec 21/2007 - M.LAZARE.  New version for gcm15g/h/i:
c     *                          - code cleaned up in conjunction with
c     *                            new scadr15; only used pointers kept.
c     * JUN 01/2006 - M.LAZARE.  Previous version for gcm15f:
c     *                          - iwrkph and iva no longer calculated since
c     *                            since physics workspace using pointers
c     *                            replaced by internal work arrays
c     *                            for this version.
c     * NOV 27/2003 - L.SOLHEIM. Previous version inparms_15d for
c     *                          gcm15b/c/d/e. 
c     *                          - Perform consistency checks on parmsub
c     *                            parameters and calculate iwrkph, iva 
c     *                            and ipid work space dimensions
c=======================================================================

c.......Perform consistency checks on parmsub parameters

        IF (NNODEX.LT.1)                 CALL XIT("INPARMS", -1)
#if defined transient_ozone_concentrations
C
C       * ONLY RANDEL AND CMIP6 OZONE HAVE TRANSIENT DATA!
C
        IF (IOZTYP.NE.4.AND.IOZTYP.NE.6) CALL XIT("INPARMS", -2)
#endif
        IF (IOZTYP.LT.1.OR.IOZTYP.GT.6)  CALL XIT("INPARMS", -3)
C
C       * PERMITTED CHOICES FOR OXIDANTS.
C
        IF (IOXTYP.LT.0.OR.IOXTYP.GT.1)  CALL XIT("INPARMS", -4)
        
        IF (LONP.GE.LONSL) THEN
          IF (MOD(LONP,LONSL).NE.0)      CALL XIT("INPARMS", -5)
        ELSE
          IF (MOD(LONSL,LONP).NE.0)      CALL XIT("INPARMS", -6)
        ENDIF

        IF (LOND.GE.LONSLD) THEN
          IF (MOD(LOND,LONSLD).NE.0)     CALL XIT("INPARMS", -7)
        ELSE
          IF (MOD(LONSLD,LOND).NE.0)     CALL XIT("INPARMS", -8)
        ENDIF
        IF (MOD(NLAT, NNODEX).NE.0)      CALL XIT("INPARMS", -9)
        IF (MOD(NLATD,NNODEX).NE.0)      CALL XIT("INPARMS",-10)
        IF (MOD(ILAT, NLATJ ).NE.0)      CALL XIT("INPARMS",-11)
        IF (MOD(ILATD,NLATJD).NE.0)      CALL XIT("INPARMS",-12)
        IF (MOD(LMTOTAL,NNODEX).NE.0)    CALL XIT("INPARMS",-13)
        IF (MOD(LMTOTAL,2     ).NE.0)    CALL XIT("INPARMS",-14)
        IF (MOD(LATOTAL,NNODEX).NE.0)    CALL XIT("INPARMS",-15)
        IF (MOD(LATOTAL,2     ).NE.0)    CALL XIT("INPARMS",-16)

c-----------------------------------------------------------------------
c       * IPID work space calculation
c-----------------------------------------------------------------------
c       * the work space of size "ipid" is used in several areas of the
c       * model: dynamics (ilendyn), mhexp_ (ilenmhe),
c       * mhanl_ (ilenmha), restart (ilenrst) and energetics.

        ILENDYN=ILGD*(6*ILEV+3)+ILEV*(4*LA+2*ILEV+5)+2*LA

c       * for multiple-latitudes, work space is required for swapping
c       * data for maximum efficiency.
c       * the factor of four in the expression for "ivaltr" stems from
c       * the fact that the work space internal to these routines
c       * reflects operations on complex variables and there are 2 arrays.

        NLEV1E=3*ILEV+LEVS+NTRACA*ILEV+1
        NLEV2E=2*ILEV+1
        NLEV3E=2*ILEV
        NLEVE=NLEV1E+NLEV2E+1
        IVALTR=4*MAX( ILHD*NLATJD*NLEVE, ILH*NLATJ*NLEVE )

C       * space for rstart

        ILENRST=ILEV*2

C       * resulting total space

        IPIDTMP=MAX(ILENDYN,ILENRST,IVALTR)
        IPID=IPIDTMP + 1

C       write(6,*)'ILENDYN: ',ILENDYN
C       write(6,*)'NLEV1E,NLEV2E,NLEV3E,NLEVE,IVALTR: ',
C    &             NLEV1E,NLEV2E,NLEV3E,NLEVE,IVALTR
C       write(6,*)'ILHD,NLATJD,NLEVE,ILH,NLATJ,NLEVE: ',
C    &             ILHD,NLATJD,NLEVE,ILH,NLATJ,NLEVE
C       write(6,*)'ILENRST: ',ILENRST

c       * MAXLEN is an arbitrary limit on work space components
c       * It should be increased if and when required

        MAXLEN=999999999

c       * error exits

        IF (IPID  .GT.MAXLEN)            CALL XIT("INPARMS",-18)
C
      RETURN

      END SUBROUTINE INPARMS_16

      END MODULE PSIZES_19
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
