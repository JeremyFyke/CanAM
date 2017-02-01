      SUBROUTINE INTSD(FVOLO,FPHIS0,FDPHI0,PNUM,PMAS,PN0,PHI0,
     1                 PSI,PHIS0,DPHI0,WETRC,DRYRC,
     2                 ISDIAG,NFILT,ILGA,LEVA,ISEC)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     INTEGRATION OF AEROSOL SIZE DISTRIBUTION FOR DIAGNOSTIC PURPOSES.
C     A FILTER IS AVAILABLE FOR REMOVING UNRESOLVED/UNREALISTIC FEATURES
C     OF THE SIZE DISTRIBUTION.
C
C     HISTORY:
C     --------
C     * FEB 10/2010 - K.VONSALZEN   NEWLY INSTALLED.
C
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE SDCODE
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) ::  PHIS0,DPHI0,PNUM,
     1                                                PMAS,PN0,PSI,
     2                                                PHI0,WETRC
      REAL, INTENT(IN), DIMENSION(ISEC)              :: DRYRC
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISDIAG)  :: FPHIS0,FDPHI0
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISDIAG) :: FVOLO
      REAL, DIMENSION(ILGA,LEVA,ISDIAG) :: FMOM3
C
C-----------------------------------------------------------------------
C     * INTEGRATE PLA SIZE DISTRIBUTION OVER GIVEN SUB-SECTIONS.
C
      RMOM3=3.
      FMOM3=0.
      IF ( ISEC > 0 ) THEN
        DO IS=1,ISEC
        DO ISD=1,ISDIAG
        DO L=1,LEVA
        DO IL=1,ILGA
          FPH1=PHIS0(IL,L,IS)
          FPH2=PHIS0(IL,L,IS)+DPHI0(IL,L,IS)
          IF ( PNUM(IL,L,IS) > YTINY .AND. PMAS(IL,L,IS) > YTINY
     1                       .AND. ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
            FGR=WETRC(IL,L,IS)/DRYRC(IS)
            ALFGR=LOG(FGR)
            FPH1=FPH1+ALFGR
            FPH2=FPH2+ALFGR
          ELSE
            ALFGR=0.
          ENDIF
          IF (    ( FPHIS0(IL,L,ISD) >= FPH1
     1        .AND. FPHIS0(IL,L,ISD) <= FPH2 )
     2      .OR. ( (FPHIS0(IL,L,ISD)+FDPHI0(IL,L,ISD)) >= FPH1
     3       .AND. (FPHIS0(IL,L,ISD)+FDPHI0(IL,L,ISD)) <= FPH2 ) ) THEN
C
C           * FOR FIRST PART OF THE SECTION.
C
            FPHIS1=MAX(FPHIS0(IL,L,ISD),FPH1)
            FPHIE1=MIN(FPHIS0(IL,L,ISD)+FDPHI0(IL,L,ISD),FPH2)
            FDPHI1=MAX(FPHIE1-FPHIS1,0.)
            PHI0T=PHI0(IL,L,IS)+ALFGR
            IF ( ABS(PSI(IL,L,IS)-YNA) > YTINY ) THEN
              FMOM3(IL,L,ISD)=FMOM3(IL,L,ISD)+YCNST*PN0(IL,L,IS)
     1                *SDINTB(PHI0T,PSI(IL,L,IS),RMOM3,FPHIS1,FDPHI1)
            ENDIF
          ENDIF
        ENDDO
        ENDDO
        ENDDO
        ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C     * FILTER THE VOLUME SIZE DISTRIBUTION. THE NUMBER OF SUB-SECTIONS
C     * OVER THE WHICH THE FILTER IS APPLIED IS 2*NFILT+1.
C
      FRAC=1./REAL(2*NFILT+1)
      FVOLO=FMOM3
      DO ISX=1,ISDIAG
        DO ISC=1,NFILT
          IST=ISX+ISC
          IF ( IST <= ISDIAG ) THEN
            FVOLO(:,:,ISX)=FVOLO(:,:,ISX)+FMOM3(:,:,IST)
          ENDIF
        ENDDO
        DO ISC=1,NFILT
          IST=ISX-ISC
          IF ( IST >= 1 ) THEN
            FVOLO(:,:,ISX)=FVOLO(:,:,ISX)+FMOM3(:,:,IST)
          ENDIF
        ENDDO
        FVOLO(:,:,ISX)=FVOLO(:,:,ISX)*FRAC
      ENDDO
C
      END SUBROUTINE INTSD
