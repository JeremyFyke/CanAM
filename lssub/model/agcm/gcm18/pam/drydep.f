      SUBROUTINE DRYDEP(ILGA,LEVA,ZSPD,FCAN,CDML,CDMNL,FLND,ICAN,
     1                  FCS,FGS,FC,FG,T,P,DP,DT,RHOA,GRAV,
     2                  ANUM,AMAS,DRYDN,STICK,WETRC,DRYRC,
     3                  PHI0,PHIS0,DPHI0,PSI,ISEC,
     4                  ADNDT,ADMDT,FLXN,FLXM,VDN,VDM)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     DRY DEPOSITION VELOCITIES FOR AEROSOL NUMBER AND MASS
C     CONCENTRATIONS. THE PARAMETERIZATION SCHME OF ZHANG ET AL.
C     REFERENCE: ZHANG L. (2001), ATMOSPHERIC ENVIORMENT,35,549-560
C
C     HISTORY:
C     --------
C     * FEB 05/2015 - M.LAZARE.     NEW VERSION FOR GCM18:
C     *                             - {FLND,CDML,CDMNL} PASSED IN AND
C     *                               USED IN CALL TO VSRAD INSTEAD OF
C     *                               {GC,CDM}, FOR FRACTIONAL LAND MASK
C     *                               SUPPORT.
C     * FEB 12/2010 - K.VONSALZEN   REMOVED ZLN AND SIM
C     * JAN 20/2008 - X.MA:         EXTRACT NECESSARY FIELDS FROM CLASS
C     * JUN 21/2007 - X.MA:
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE SDCODE
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(IN), DIMENSION(ILGA) :: CDML,CDMNL,FLND,ZSPD,
     1                                     FCS,FGS,FC,FG
      REAL, INTENT(IN), DIMENSION(ILGA,ICAN+1) :: FCAN
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: T,RHOA,DP,P
C
      REAL, INTENT(IN), DIMENSION(ISEC) :: DRYRC
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) ::DRYDN,WETRC,
     1                                   PHI0,PHIS0,DPHI0,PSI,
     3                                   ANUM,AMAS,STICK
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: ADNDT,ADMDT
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: FLXN,FLXM
      REAL, INTENT(OUT), DIMENSION(ILGA,ISEC) :: VDN,VDM
      REAL, DIMENSION(ILGA,LEVA,ISEC) :: AM0,AM1,AM2,AM3,AM4,AM5,PHI0W,
     1                                   PHIS0W,WETDN
      REAL, DIMENSION(ILGA) :: VCFL
      REAL, DIMENSION(ILGA,LEVA,ISEC) :: RAWL,RADL,RAWR,RADR,ASCN,ASCM,
     1                                   ASC
      REAL, DIMENSION(ILGA,ISEC) :: VDL,VDR
C
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEFN,PEFM,DVDN,DVDM
      REAL, ALLOCATABLE, DIMENSION(:,:) :: PESFN,PESFM
C
C-----------------------------------------------------------------------
C
      ALLOCATE(PEFN   (ILGA,LEVA,ISEC))
      ALLOCATE(PEFM   (ILGA,LEVA,ISEC))
      ALLOCATE(PESFN  (ILGA,ISEC))
      ALLOCATE(PESFM  (ILGA,ISEC))
      ALLOCATE(DVDN   (ILGA,LEVA,ISEC))
      ALLOCATE(DVDM   (ILGA,LEVA,ISEC))
C
C     * SIZE-RELATED PARAMETERS.
C
      PHI0W =PHI0
      PHIS0W=PHIS0
      WETDN=DRYDN
      DO IS=1,ISEC
      DO L=1,LEVA
      DO IL=1,ILGA
        IF ( ANUM(IL,L,IS) > YTINY .AND. AMAS(IL,L,IS) > YTINY
     1                       .AND. ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
          FGR=WETRC(IL,L,IS)/DRYRC(IS)
          ALFGR=LOG(FGR)
          PHI0W (IL,L,IS)=PHI0W (IL,L,IS)+ALFGR
          PHIS0W(IL,L,IS)=PHIS0W(IL,L,IS)+ALFGR
          FGR3I=1./FGR**3
          WETDN(IL,L,IS)=DNH2O*(1.-FGR3I)+DRYDN(IL,L,IS)*FGR3I
        ENDIF
      ENDDO
      ENDDO
      ENDDO
C
      AM0=SDINT0(PHI0W,PSI,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=1.
      AM1=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=2.
      AM2=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=3.
      AM3=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=4.
      AM4=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
      RMOM=5.
      AM5=SDINT (PHI0W,PSI,RMOM,PHIS0W,DPHI0,ILGA,LEVA,ISEC)
C
C-----------------------------------------------------------------------
C    * DRY DEPOSITION VELOCITY.
C
      DO IS=1,ISEC
        RAWL(:,:,IS)=R0*EXP(PHIS0W(:,:,IS))
        RADL(:,:,IS)=R0*EXP(PHIS0 (:,:,IS))
      ENDDO
      CALL VSRAD(RAWL,RADL,STICK,T,P,RHOA,FLND,FCAN,
     1           FCS,FGS,FC,FG,ZSPD,CDML,CDMNL,
     2           VDL,GRAV,ILGA,LEVA,ISEC,ICAN)
C
      DO IS=1,ISEC
        RAWR(:,:,IS)=R0*EXP(PHIS0W(:,:,IS)+DPHI0(:,:,IS))
        RADR(:,:,IS)=R0*EXP(PHIS0 (:,:,IS)+DPHI0(:,:,IS))
      ENDDO
      CALL VSRAD(RAWR,RADR,STICK,T,P,RHOA,FLND,FCAN,
     1           FCS,FGS,FC,FG,ZSPD,CDML,CDMNL,
     2           VDR,GRAV,ILGA,LEVA,ISEC,ICAN)
C
      DVDM=0.
      DVDN=0.
      FLXN=0.
      FLXM=0.
      ADNDT=0.
      ADMDT=0.
C
      L=LEVA
      DO IS=1,ISEC
      DO IL=1,ILGA
        IF ( AM0(IL,L,IS) > YTINY .AND. AM3(IL,L,IS) > YTINY
     1                       .AND. ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
          DVDP=VDR(IL,IS)-VDL(IL,IS)
          DEPHI=EXP(PHIS0W(IL,L,IS)+DPHI0(IL,L,IS))
     1         -EXP(PHIS0W(IL,L,IS))
          DVDN(IL,L,IS)=VDL(IL,IS)
     1           +DVDP/DEPHI*AM1(IL,L,IS)/R0/AM0(IL,L,IS)
     2           -DVDP/DEPHI*EXP(PHIS0W(IL,L,IS))
          DVDM(IL,L,IS)=VDL(IL,IS)
     1           +DVDP/DEPHI*AM4(IL,L,IS)/R0/AM3(IL,L,IS)
     2           -DVDP/DEPHI*EXP(PHIS0W(IL,L,IS))
        ENDIF
      ENDDO
      ENDDO
C
C     * MAXIMUM FALL VELOCITY ACCORDING TO CFL CRITERION.
C
      VCFL=.999*DP(:,LEVA)/(RHOA(:,LEVA)*GRAV*DT)
      ASCM=1.
      ASCN=1.
      DO IS=1,ISEC
      DO IL=1,ILGA
        IF ( DVDM(IL,LEVA,IS) > MAX(VCFL(IL)/YLARGE,YTINY) ) THEN
          ASCM(IL,LEVA,IS)=VCFL(IL)/DVDM(IL,LEVA,IS)
        END IF
        IF ( DVDN(IL,LEVA,IS) > MAX(VCFL(IL)/YLARGE,YTINY) ) THEN
          ASCN(IL,LEVA,IS)=VCFL(IL)/DVDN(IL,LEVA,IS)
        END IF
      ENDDO
      ENDDO
      ASC=MIN(1.,ASCM,ASCN)
      DVDM=MAX(DVDM*ASC,0.)
      DVDN=MAX(DVDN*ASC,0.)
C
C-----------------------------------------------------------------------
C     * SURFACE REMOVAL.
C
      L=LEVA
      DO IS=1,ISEC
        ADNDT(:,L,IS)=-ANUM(:,L,IS)*DVDN(:,L,IS)*RHOA(:,L)*GRAV/DP(:,L)
        ADMDT(:,L,IS)=-AMAS(:,L,IS)*DVDM(:,L,IS)*RHOA(:,L)*GRAV/DP(:,L)
      ENDDO
C
C     * DRY DEPOSITION FLUX in KG/M3 s.
C
      DO IS=1,ISEC
        FLXN(:,L,IS)=ANUM(:,L,IS)*RHOA(:,L)*DVDN(:,L,IS)
        FLXM(:,L,IS)=AMAS(:,L,IS)*RHOA(:,L)*DVDM(:,L,IS)
      ENDDO
C
C     * DRY DEPOSITION VELOCY (M/S).
C
      DO IS=1,ISEC
        VDN(:,IS)=DVDN(:,L,IS)
        VDM(:,IS)=DVDM(:,L,IS)
      ENDDO
C
      DEALLOCATE(PESFN  )
      DEALLOCATE(PESFM  )
      DEALLOCATE(PEFN   )
      DEALLOCATE(PEFM   )
      DEALLOCATE(DVDN   )
      DEALLOCATE(DVDM   )
C
      END SUBROUTINE DRYDEP
