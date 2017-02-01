      SUBROUTINE STRANUP3(REFL, DP, DT, O3, O2, IB, IG, LEV1, 
     1                    IL1, IL2, ILG, LAY, LEV)
C
C     * FEB 09,2009 - J.LI.     NEW VERSION FOR GCM15H:
C     *                         - O2 PASSED DIRECTLY, THUS NO NEED
C     *                           FOR "TRACE" COMMON BLOCK.
C     * APR 21,2008 - L.SOLHEIM/ PREVIOUS VERSION STRANUP2 FOR GCM15G:
C     *               J.LI.      - COSMETIC CHANGE TO ADD THREADPRIVATE
C     *                            FOR COMMON BLOCK "TRACE", IN SUPPORT
C     *                            OF "RADFORCE" MODEL OPTION. 
C     *                          - MORE ACCUATE TREATMENT OF O3 .
C     * APR 25,2003 - J.LI. PREVIOUS VERSION STRANUP FOR GCM15E/F.
C
C----------------------------------------------------------------------C
C     CALCULATION OF THE UPWARD SOLAR FLUX ABOVE 1 MB, NO SCATTERING   C
C     EFFECT IS CONSIDERED                                             C
C                                                                      C
C     REFL:  REFLECTIVITY                                              C
C     TAU:   OPTICAL DEPTH                                             C
C     DTR:   DIRECT TRANSMISSION FUNCTION                              C
C     1.6487213 DIFFUSIVITY FACTOR (LI, 2000 JAS P753)                 C
C----------------------------------------------------------------------C
C
      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)
C
      REAL REFL(ILG,2,LEV), DP(ILG,LAY), DT(ILG,LAY), O3(ILG,LAY), 
     1     O2(ILG,LAY)
C
      COMMON /BANDS1/ GWS1(6), CS1O3(3,6), CS1O21
C=======================================================================
C
      LEV1M1 =  LEV1 - 1
C
      IF (IB .EQ. 1)                                                THEN
C
        IF (IG .EQ. 1)                                              THEN
          DO 105 K = LEV1M1, 1, - 1
            KP1 = K + 1
            DO 100 I = IL1, IL2
              DTO3        =  DT(I,K) + 23.13
              TAU         = ((CS1O3(1,IG) + DTO3 * (CS1O3(2,IG) +
     1                       DTO3 * CS1O3(3,IG))) * O3(I,K) + 
     2                       CS1O21 * O2(I,K)) * DP(I,K)
              DTR         =  EXP( - 1.6487213 * TAU)
              REFL(I,1,K) =  REFL(I,1,KP1) * DTR
              REFL(I,2,K) =  REFL(I,2,KP1) * DTR
  100       CONTINUE
  105     CONTINUE
C
        ELSE
          DO 115 K = LEV1M1, 1, - 1
            KP1 = K + 1
            DO 110 I = IL1, IL2
              DTO3        =  DT(I,K) + 23.13
              TAU         = (CS1O3(1,IG) + DTO3 * (CS1O3(2,IG) +
     1                       DTO3 * CS1O3(3,IG))) * O3(I,K) * DP(I,K)
              DTR         =  EXP( - 1.6487213 * TAU)
              REFL(I,1,K) =  REFL(I,1,KP1) * DTR
              REFL(I,2,K) =  REFL(I,2,KP1) * DTR
  110       CONTINUE
  115     CONTINUE
C
        ENDIF
C
      ELSE
C
        DO 250 K = LEV1M1, 1, - 1
          KP1 = K + 1
          DO 200 I = IL1, IL2
            REFL(I,1,K)   =  REFL(I,1,KP1)
            REFL(I,2,K)   =  REFL(I,2,KP1)
  200     CONTINUE
  250   CONTINUE
C
      ENDIF
C
      RETURN
      END
