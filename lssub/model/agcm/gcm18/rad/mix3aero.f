!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      SUBROUTINE MIX3AERO (EXTA, EXOMA, EXOMGA, FA, ABSA, EXTA055,
     1                     EXTA086, SSA055, RHIN, ALOAD, RE, VE,
     2                     FR1, FR2, IL1, IL2, ILG, LAY)
C
C     * FEB 07/2015 - K.VONSALZEN. Revised version for GCM18:
C     *                            - Expanded sizes for RHNODE,RENODE,
C     *                              VENODE,FR2NODE.
C     *                            - Changes to max/min bounds for
C     *                              VE and RH.
C     MARCH. 2012, J. LI & K. VONSALZEN
C----------------------------------------------------------------------C
C     INTERNAL MIXING OF SULFATE (NH4)2SO4, BC AND OC                  C
C                                                                      C
C     EXTA:    EXTINCTION COEFFICIENT * ALOAD                          C
C     EXOMA:   EXTA TIMES SINGLE SCATTERING ALBEDO                     C
C     EXOMGA:  EXOMA TIMES ASYMMETRY FACTOR                            C
C     FA:      SQUARE OF ASYMMETRY FACTOR                              C
C     ABSA:    ABSORPTION COEFFICIENT * ALBEDO                         C
C                                                                      C
C     EXTA055: EXTINCTION COEFFICIENT AT 0.55 UM * ALOAD               C
C     EXTA086: EXTINCTION COEFFICIENT AT 0.865 UM * ALOAD              C
C     SSA055:  SINGLE SCATTERING ALBEDO AT 0.55 UM                     C
C     GA055:   ASYMMETRY FACTOR AT 0.55 UM                             C
C                                                                      C
C     RHIN:    INPUT RELATIVE HUMIDITY                                 C
C     ALOAD:   AEROSOL CONCENTRATION FOR EACH LAYER (KG/KG)            C
C     FR1,FR2: MASS FRACTIONS FOR SULFATE AND BC                       C
C              FR1+FR2+(FRACTION OF OC) = 1                            C
C     RE:      EFFECTIVE RADIUS                                        C
C     VE:      EFFECTIVE VARIANCE                                      C
C     RH:      RELATIVE HUMIDITY                                       C
C                                                                      C
C     SEXT:    FIRST 4 ARE RESULTS FOR 4 SOLAR BANDS, THE FIFTH IS     C
C              FOR 0.55 UM, THE LAST IS FOR 0.865 UM                   C
C     SOMG/SG: FOR 4 ARE FOR 4 SOLAR BANDS, THE LAST FOR 0.55 UM       C
C     SABS:    FIRST 9 ARE RESULTS FOR 9 LW BANDS, THE LAST ONE IS     C
C              RESULT FOR 10 UM                                        C
C----------------------------------------------------------------------C
C
      USE RDMOD
C
      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)
C
      REAL, DIMENSION(ILG,LAY,NBS):: EXTA       !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY,NBS):: EXOMA      !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY,NBS):: EXOMGA     !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY,NBS):: FA         !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY,NBL):: ABSA       !<Variable description\f$[units]\f$
      REAL, DIMENSION(NBS):: SEXTA, SOMGA, SGA
      REAL SEXT(6), SOMG(5), SG(5), SABS(9)
      REAL, DIMENSION(NBL):: SABSA
      REAL, DIMENSION(ILG,LAY):: EXTA055!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY):: EXTA086!<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY):: SSA055 !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY):: GA055, RH
      REAL, DIMENSION(ILG,LAY):: RE     !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY):: VE     !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY):: FR1    !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY):: FR2    !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY):: ALOAD  !<Variable description\f$[units]\f$
      REAL, DIMENSION(ILG,LAY):: RHIN   !<Variable description\f$[units]\f$
C==================================================================
C PHYSICAL (ADJUSTABLE) PARAMETERS
C
C Define and document here any adjustable parameters.
C This should be variable described using the Doxygen format above as
C well as a description of its minimum/default/maximum.
C
C Here is an example,
C
C REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
C           !! It is compute differently when using bulk or PAM aerosols.
C           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
C==================================================================

      REAL, DIMENSION(ILG,LAY):: SLOAD
      REAL  RHNODE(NH), RENODE(NR), VENODE(NV), FR1NODE(NF1),
     &      FR2NODE(NF2)
      REAL, DIMENSION(2):: TH, TR, TV, TF1, TF2
C
      DATA RHNODE  /0.1, 0.6, 0.8, 0.9, 0.94, 0.97, 0.99/
      DATA RENODE  /0.05, 0.1, 0.18, 0.28, 0.4, 0.54, 0.7, 0.98, 1.2,
     &              1.5, 2.0/
      DATA VENODE  /0.2, 0.7, 1.2, 1.7, 2.2/
      DATA FR1NODE /1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1,
     &              0.0/
      DATA FR2NODE /0.0, 0.03, 0.06, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7,
     &              0.8, 0.9, 1.0/ 
C
C----------------------------------------------------------------------C
C     FACTOR 10000, BECAUSE THE UNIT OF SPECIFIC EXTINCTION FOR AEROSOLC
C     IS M^2/GRAM, WHILE FOR GAS IS CM^2/GRAM, IN RADDRIV THE SAME DP  C
C     (AIR DENSITY * LAYER THICKNESS) IS USED FOR BOTH GAS AND AEROSOL.C
C     ALOAD IS DRY LOADING IN UNIT G (AEROSOL) / G(AIR).               C
C----------------------------------------------------------------------C
C
      DO 200 K = 1, LAY
      DO 200 I = IL1, IL2
        IF (ALOAD(I,K) .GT. 1.E-12)                                 THEN
C
        SLOAD(I,K)      =  10000. * ALOAD(I,K)
        RH(I,K)         =  MAX(MIN (RHIN(I,K), 0.95), 0.1)
C        RH(I,K)         =  MAX(MIN (RHIN(I,K), 0.99), 0.1)
        RE(I,K)         =  MAX(MIN (RE(I,K), 2.0), 0.05)
        VE(I,K)         =  MAX(MIN (VE(I,K), 2.2), 0.2)
        FR1(I,K)        =  MAX(MIN (FR1(I,K), 1.0), 0.0)
        FR2(I,K)        =  MAX(MIN (FR2(I,K), 1.0), 0.0) 
C
        IH              =  MVIDX(RHNODE, NH, RH(I,K))
        IR              =  MVIDX(RENODE, NR, RE(I,K))
        IV              =  MVIDX(VENODE, NV, VE(I,K))
        IF1             =  MVIDX(FR1NODE, NF1, FR1(I,K))
        IF2             =  MVIDX(FR2NODE, NF2, FR2(I,K))
C
        TH(2)           = (RH(I,K) - RHNODE(IH)) /
     1                                       (RHNODE(IH+1) - RHNODE(IH))
        TH(1)           =  1.0 - TH(2)
        TR(2)           = (RE(I,K) - RENODE(IR)) /
     1                                       (RENODE(IR+1) - RENODE(IR))
        TR(1)           =  1.0 - TR(2)
        TV(2)           = (VE(I,K) - VENODE(IV)) /
     1                                       (VENODE(IV+1) - VENODE(IV))
        TV(1)           =  1.0 - TV(2)
        TF1(2)          = (FR1(I,K) - FR1NODE(IF1)) /
     1                                   (FR1NODE(IF1+1) - FR1NODE(IF1))
        TF1(1)          =  1.0 - TF1(2)
        TF2(2)          = (FR2(I,K) - FR2NODE(IF2)) /
     1                                   (FR2NODE(IF2+1) - FR2NODE(IF2))
        TF2(1)          =  1.0 - TF2(2)
C
        DO J = 1, NBS
          SEXTA(J)      =  0.0
          SOMGA(J)      =  0.0
          SGA(J)        =  0.0
        ENDDO
        SEXTA055        =  0.0
        SEXTA086        =  0.0
        SOMGA055        =  0.0
        SGA055          =  0.0
C
        DO J = 1, NBL
          SABSA(J)      =  0.0
        ENDDO
C
        DO 100 IHH      =  IH, IH + 1
        DO 100 IRR      =  IR, IR + 1
        DO 100 IVV      =  IV, IV + 1
        DO 100 IFF1     =  IF1, IF1 + 1
        DO 100 IFF2     =  IF2, IF2 + 1
C
          IREC          = (IHH - 1) * NR * NV * NF1 * NF2 +
     1                    (IRR - 1) * NV * NF1 * NF2 +
     2                    (IVV - 1) * NF1 * NF2 +
     3                    (IFF1 - 1) * NF2 + IFF2
C
          SEXT=SEXTT1(IREC,:)
          SOMG=SOMGT1(IREC,:)
          SG=SGT1(IREC,:)
          SABS=SABST1(IREC,:)
C
          WTT           =  TH(IHH - IH + 1) * TR(IRR - IR + 1) *
     1                     TV(IVV - IV + 1) * TF1(IFF1 - IF1 + 1) *
     2                     TF2(IFF2 - IF2 + 1)
C
          DO J = 1, NBS
            SEXTA(J)    =  SEXTA(J) + SEXT(J) * WTT
            SOMGA(J)    =  SOMGA(J) + SOMG(J) * WTT
            SGA(J)      =  SGA(J) + SG(J) * WTT
          ENDDO
            SEXTA055    =  SEXTA055 + SEXT(5) * WTT
            SEXTA086    =  SEXTA086 + SEXT(6) * WTT
            SOMGA055    =  SOMGA055 + SOMG(5) * WTT
            SGA055      =  SGA055   + SG(5) * WTT
C
          DO J = 1, NBL
            SABSA(J)    =  SABSA(J) + SABS(J) * WTT
          ENDDO
C
  100   CONTINUE
C
C----------------------------------------------------------------------C
C     THE RESULTS OF EXTA, EXOMA, EXOMGA, FA, ABSA ARE ACCUMULATED     C
C     WITH DUST & SSALT CALCULATED IN OTHER SUBROUTINES                C
C----------------------------------------------------------------------C
C
        DO J = 1, NBS
          EXTLOAD       =  SEXTA(J) * SLOAD(I,K)
          EXTA(I,K,J)   =  EXTA(I,K,J) + EXTLOAD
          EXTOMLOAD     =  EXTLOAD * SOMGA(J)
          EXOMA(I,K,J)  =  EXOMA(I,K,J) + EXTOMLOAD
          EXTOMGLOAD    =  EXTOMLOAD * SGA(J)
          EXOMGA(I,K,J) =  EXOMGA(I,K,J) + EXTOMGLOAD
          FA(I,K,J)     =  FA(I,K,J) + EXTOMGLOAD * SGA(J)
        ENDDO
          EXTA055(I,K)  =  SEXTA055
          SSA055(I,K)   =  SOMGA055
          GA055(I,K)    =  SGA055
          EXTA086(I,K)  =  SEXTA086
C
        DO J = 1, NBL
          ABSA(I,K,J)   =  ABSA(I,K,J) + SABSA(J) * SLOAD(I,K)
        ENDDO
C
        ELSE
          EXTA055(I,K)  =  0.0
          SSA055(I,K)   =  0.0
          GA055(I,K)    =  0.0
          EXTA086(I,K)  =  0.0
        ENDIF
  200 CONTINUE

      RETURN
      END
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
