      SUBROUTINE VINTSD (VVOL,PEN0,PEPHI0,PEPSI,PEDPHI0,PEPHIS0,
     1                   PEWETRC,PENUM,PEMAS,PIN0,PIPHI0,PIPSI,
     2                   PIDPHI0,PIPHIS0,PIWETRC,PINUM,PIMAS,VITRM,
     3                   RADS,RADE,ISDIAG,ILGA,LEVA)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     VOLUME AEROSOL SIZE DISTRIBUTION USING BIN SCHEME - FOR DIAGNOSTIC
C     PURPOSES.
C
C     HISTORY:
C     --------
C     * FEB 10/2010 - K.VONSALZEN   NEWLY INSTALLED.
C
C-----------------------------------------------------------------------
C
      USE SDPARM
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: VITRM
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) ::
     1                                             PEN0,PEPHI0,PEPSI,
     2                                             PEDPHI0,PEPHIS0,
     3                                             PEWETRC,PENUM,PEMAS
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) ::
     1                                             PIN0,PIPHI0,PIPSI,
     2                                             PIDPHI0,PIPHIS0,
     3                                             PIWETRC,PINUM,PIMAS
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDIAG) :: VVOL
      REAL, DIMENSION(ILGA,LEVA,ISDIAG) :: FVOLO,FIVOL,FEVOL,FPHIS0,
     1                                     FDPHI0
C
C-----------------------------------------------------------------------
C     * WIDTH OF DIAGNOSTIC SECTIONS.
C
      FPHIS=LOG(RADS/R0)
      FPHIE=LOG(RADE/R0)
      FDPHI0S=(FPHIE-FPHIS)/REAL(ISDIAG)
      FDPHI0=FDPHI0S
C
C     * PARTICLE SIZES CORRESPONDING TO SECTION BOUNDARIES.
C
      FPHIS0(:,:,1)=FPHIS
      DO IS=2,ISDIAG
        FPHIS0(:,:,IS)=FPHIS0(:,:,1)+REAL(IS-1)*FDPHI0(:,:,IS-1)
      ENDDO
C
C-----------------------------------------------------------------------
C     * STRENGTH OF FILTER. NO FILTER, IF ZERO. THE PARTICLE SIZE
C     * RANGE OF THE FILTER IS ALWAYS SMALLER THAN THE SMALLEST
C     * SECTION WIDTH.
C
      IF ( ISAINT > 0 ) THEN
        NSUB=INT(AINTF%DPSTAR/FDPHI0S)
      ENDIF
      IF ( ISAEXT > 0 ) THEN
        DO KX=1,KEXT
          NSUB=MIN(NSUB,INT(AEXTF%TP(KX)%DPSTAR/FDPHI0S))
        ENDDO
      ENDIF
      NFILT=INT(0.5*(REAL(NSUB)-1.))
C
C-----------------------------------------------------------------------
C     * INTEGRATE CONCENTRATIONS OVER SUB-SECTIONS AND FILTER.
C
      FVOLO=0.
      IF ( ISAINT > 0 ) THEN
        CALL INTSD(FIVOL,FPHIS0,FDPHI0,PINUM,PIMAS,PIN0,PIPHI0,
     1             PIPSI,PIPHIS0,PIDPHI0,PIWETRC,PIDRYRC,
     2             ISDIAG,NFILT,ILGA,LEVA,ISAINT)
        FVOLO=FVOLO+FIVOL
      ENDIF
      IF ( ISAEXT > 0 ) THEN
        CALL INTSD(FEVOL,FPHIS0,FDPHI0,PENUM,PEMAS,PEN0,PEPHI0,
     1             PEPSI,PEPHIS0,PEDPHI0,PEWETRC,PEDRYRC,
     2             ISDIAG,NFILT,ILGA,LEVA,ISAEXT)
        FVOLO=FVOLO+FEVOL
      ENDIF
C
C     * VERTICALLY INTEGRATED VOLUME SIZE DISTRIBUTION.
C
      DO IL=1,ILGA
        VVOL(IL,:)=0.
        DO L=1,LEVA
          VVOL(IL,:)=VVOL(IL,:)+FVOLO(IL,L,:)*VITRM(IL,L)
        ENDDO
      ENDDO
C
      END SUBROUTINE VINTSD
