      SUBROUTINE VSRAD(RADW,RADD,STICK,T,P,RHOA,FLND,FCAN,
     1                 FCS,FGS,FC,FG,ZSPD,CDML,CDMNL,
     2                 VDP,GRAV,ILGA,LEVA,ISEC,ICAN)
C-----------------------------------------------------------------------
C     PURPOSE:
C
C             1
C     * Vs=--------
C           Ra+Rs
C     -------
C     HISTORY:
C     --------
C     * FEB 05/2015 - M.LAZARE/     NEW VERSION FOR GCM18:
C     *               K.VONSALZEN.  - {FLND,CDML,CDMNL} PASSED IN 
C     *                               INSTEAD OF {GC,CDM}, FOR FRACTIONAL
C     *                               LAND MASK SUPPORT.
C     *                             - CALCULATIONS ARE DONE SEPARATELY
C     *                               OVER LAND/NON-LAND, THEN MERGED
C     *                               TOGETHER AT END.
C     * JUN 21/2007 - X.MA
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE FPDEF
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      INTEGER*4 :: LENG

      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: T,RHOA,P
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: RADW,RADD,STICK
C
      REAL, INTENT(IN), DIMENSION(ILGA) :: FCS,FGS,FC,FG
      REAL, INTENT(IN), DIMENSION(ILGA) :: FLND,ZSPD,CDML,CDMNL
      REAL, INTENT(IN), DIMENSION(ILGA,ICAN+1) :: FCAN
C
      REAL, INTENT(OUT), DIMENSION(ILGA,ISEC) :: VDP
C
      REAL, ALLOCATABLE, DIMENSION(:,:) :: AMU,AMFP,TERM1,ANU
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: WDN,DDN
C
C-----------------------------------------------------------------------
C     * ALLOCATE WORK ARRAYS.
C
      ALLOCATE(AMU  (ILGA,LEVA))
      ALLOCATE(AMFP (ILGA,LEVA))
      ALLOCATE(TERM1(ILGA,LEVA))
      ALLOCATE(ANU  (ILGA,LEVA))
C
      ALLOCATE(WDN  (ILGA,LEVA,ISEC))
      ALLOCATE(DDN  (ILGA,LEVA,ISEC))
C
C-----------------------------------------------------------------------
C     * SURFACE RESISTENCE (RSS)
C
C     * DYNAMIC VISCOSITY OF AIR.
C
      LENG=ILGA*LEVA
      IF ( KDBL ) THEN
        CALL VSQRT(TERM1,T,LENG)
      ELSE
        CALL VSSQRT(TERM1,T,LENG)
      ENDIF
      TERM1=TERM1*T
      AMU=145.8*1.E-8*TERM1/(T+110.4)
C
C     * KINEMATIS VISCOSITY OF AIR
C
      ANU=AMU/RHOA
C
C     * MEAN FREE PATH (K.V. BEARD, 1976) AND CUNNINGHAM SLIP
C     * CORRECTION FACTOR.
C
      IF ( KDBL ) THEN
        CALL VSQRT(TERM1,T/293.15,LENG)
      ELSE
        CALL VSSQRT(TERM1,T/293.15,LENG)
      ENDIF
      AMFP=6.54E-8*(AMU/1.818E-5)*(1.013E5/P)*TERM1
C
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        DDN(IL,L,IS)=DRYDN0
        FGR=RADW(IL,L,IS)/RADD(IL,L,IS)
        ALFGR=LOG(FGR)
        FGR3I=1./FGR**3
        WDN(IL,L,IS)=DNH2O*(1.-FGR3I)+DDN(IL,L,IS)*FGR3I
      ENDDO
      ENDDO
      ENDDO
C
      VDP=0.
C------------------------------------------------------------------
      A1 = 2.0*1E-3                    !! canopy over snow
      A2 = 0.6*1E-3                    !! snow covered ground
      A3 = 5.0*1E-3                    !! canopy
      A4 = 8.0*1E-3                    !! ground
C
C    CANOPY 1: TALL CONIFEROUS.
C    CANOPY 2: TALL BROADLEAF.
C    CANOPY 3: ARABLE AND CROPS.
C    CANOPY 4: GRASS, SWAMP AND TUNDRA (I.E. OTHER).
C
      C1 = 2.6*1E-3                    !! TALL CONIFEROUS
      C2 = 6.0*1E-3                    !! TALL BROADLEAF
      C3 = 3.2*1E-3                    !! ARABLE AND CROPS
      C4 = 6.6*1E-3                    !! GRASS, SWAMP AND TUNDRA (I.E. OTHER)
C
      AL1 = 0.5                    !! canopy over snow
      AL2 = 0.5                    !! snow covered ground
      AL3 = 999.9                  !! canopy
      AL4 = 15.0                   !! ground
C
      CL1 = 1.1                    !! TALL CONIFEROUS
      CL2 = 0.7                    !! TALL BROADLEAF
      CL3 = 1.2                    !! ARABLE AND CROPS
      CL4 = 10.0                   !! GRASS, SWAMP AND TUNDRA (I.E. OTHER)
C
      L=LEVA
      DO IS=1,ISEC
      DO IL=1,ILGA
C
C       * CUNNINGHAN FACTOR
C
        CFAC=1.+AMFP(IL,L)/RADW(IL,L,IS)*(1.257+0.4*
     1                 EXP(-1.1*RADW(IL,L,IS)/AMFP(IL,L)))
C
C       * STOKES FRICTION AND DIFFUSION COEFFICIENTS.
C
        AMOB=6.*YPI*AMU(IL,L)*RADW(IL,L,IS)/CFAC
        PDIFF=AKB*T(IL,L)/AMOB
        Sc   =ANU(IL,L)/PDIFF
C
C       * SURFACE RESISTANCE (ZHANG ET AL., 2001,ATMOSPHERIC ENVIRONEMENT)
C
C       * PDEPV: GRAVATATIONAL SETTLING VELOCITIES
C       * EB   : COLLECTION EFFICIENCY FROM BROWNIAN DIFFUTION
C       * EIM  : COLLECTION EFFICIENCY FROM IMPACTION
C       * EIN  : COLLECTION EFFICIENCY FROM INTERCEPTION
C
        PDEPV=2.0*WDN(IL,L,IS)*RADW(IL,L,IS)**2*GRAV*CFAC
     1                                                 /(9.0*AMU(IL,L))
        VDPL=0.
        VDPNL=0.
        IF(FLND(IL).GT.0.) THEN
          USTAL  = SQRT(CDML(IL))*ZSPD(IL)
          RAAL   = 1.0/(CDML(IL)*ZSPD(IL))
          A3     = FCAN(IL,1)*C1+FCAN(IL,2)*C2+FCAN(IL,3)*C3
     1                                        +FCAN(IL,4)*C4
          AL3    = FCAN(IL,1)*CL1+FCAN(IL,2)*CL2+FCAN(IL,3)*CL3
     1                                          +FCAN(IL,4)*CL4
          AA     = FCS(IL)*A1 +FGS(IL)*A2 +FC(IL)*A3 +FG(IL)*A4
          ALFAL  = FCS(IL)*AL1+FGS(IL)*AL2+FC(IL)*AL3+FG(IL)*AL4
          StL    = PDEPV*USTAL/(GRAV*AA)
C         ALFAL  = 0.8
          REBL   = Sc**(-2.0/3.0)
          REIML  = ( StL/(StL+ALFAL))**2
          REIML  = MIN(REIML,0.8)
          REINL  = 0.5*(2.0*RADW(IL,L,IS)/AA)**2
          REINL  = MIN(REINL,0.6)
          R1L    = MAX(STICK(IL,L,IS)*MAX(0.5,  EXP(-StL**0.5)),0.001)
          RSSL   = 1.0/(3.*USTAL*(REBL+REIML+REINL)*R1L)
          VDPL   = 1.0/(RAAL+RSSL)
        ENDIF
        IF(FLND(IL).LT.1.) THEN
          USTANL = SQRT(CDMNL(IL))*ZSPD(IL)
          RAANL  = 1.0/(CDMNL(IL)*ZSPD(IL))
          StNL   = PDEPV*USTANL**2/(GRAV*ANU(IL,L))
          ALFANL = 100.0
          REBNL  = Sc**(-0.50)
          REIMNL = ( StNL/(StNL+ALFANL))**2
          REIMNL = MIN(REIMNL,0.8)
          REINNL = 0.
          R1NL   = MAX(STICK(IL,L,IS)*MAX(0.5,EXP(-StNL**0.5)),0.001)
          RSSNL  = 1.0/(3.*USTANL*(REBNL+REIMNL+REINNL)*R1NL)
          VDPNL  = 1.0/(RAANL+RSSNL)
        END IF
C
        VDP(IL,IS) = FLND(IL)*VDPL + (1.-FLND(IL))*VDPNL
      ENDDO
      ENDDO
C------------------------------------------------------------------
C     * DEALLOCATE WORK ARRAYS.
C
      DEALLOCATE(AMU  )
      DEALLOCATE(AMFP )
      DEALLOCATE(TERM1)
      DEALLOCATE(ANU  )
C
      DEALLOCATE(WDN )
      DEALLOCATE(DDN )
C
      END SUBROUTINE VSRAD
