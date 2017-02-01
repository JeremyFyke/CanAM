      SUBROUTINE AVGTND(SCF,PIDNDT,PIDMDT,PIDFDT,PNVB,PSVB,PNCB,
     1                  PSCB,PNMB,PSMB,PINUM,PIMAS,PIFRC,DT,
     2                  KOUNT,ICFRQ,IAVGPRD,IUPDATP,NRMFLD,ILGA,LEVA)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     TIME-AVERAGED TENDENCIES FOR INTERNALLY MIXED AEROSOL SPECIES.
C     INSTANTANEOUSLY CALCULATED TENDENCIES ARE AVERAGED AND SAVED.
C     RESULTS ARE SUBSEQUENTLY SCALED TO ALLOW UPDATES TO PAM TRACERS
C     ON A PER-TIME-STEP BASIS.
C
C     HISTORY:
C     --------
C     * DEC 29/2010 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE SDPARM
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA) :: SCF
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT) ::
     1                                             PIDNDT,PIDMDT
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT) ::
     1                                             PIDFDT
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT) :: PNVB
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,NRMFLD) ::
     1                                                    PNMB
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PSVB
      REAL, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT,NRMFLD) ::
     1                                                    PSMB
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,NRMFLD) ::
     1                                                    PNCB
      INTEGER, INTENT(INOUT), DIMENSION(ILGA,LEVA,ISAINT,KINT,NRMFLD)::
     1                                                    PSCB
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PINUM,PIMAS
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) ::
     1                                             PIFRC
C
      REAL, DIMENSION(ILGA,LEVA,ISAINT) :: PNVM
      REAL, DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PSVM
      REAL, DIMENSION(ILGA,LEVA,ISAINT,NRMFLD) :: PNMM
      REAL, DIMENSION(ILGA,LEVA,ISAINT,KINT,NRMFLD) :: PSMM
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PIMAST
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PIFRCT,PIDSDT,PISAST
      INTEGER, DIMENSION(ILGA,LEVA,ISAINT,NRMFLD) :: PNCM
      INTEGER, DIMENSION(ILGA,LEVA,ISAINT,KINT,NRMFLD) :: PSCM
C
C-----------------------------------------------------------------------
C
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PIMAST (ILGA,LEVA,ISAINT))
        ALLOCATE(PIFRCT (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PIDSDT (ILGA,LEVA,ISAINT,KINT))
        ALLOCATE(PISAST (ILGA,LEVA,ISAINT,KINT))
      ENDIF
C
      IF ( MOD(KOUNT,ICFRQ) == 0 ) THEN
C
C       * AEROSOL MASS TENDENCIES FOR INDIVIDUAL SPECIES.
C
        PIMAST=MAX(PIMAS+DT*PIDMDT,0.)
        PIFRCT=MAX(PIFRC+DT*PIDFDT,0.)
        DO K=1,KINT
          WHERE ( ABS(PIMAS(:,:,:)-YNA) > YTINY )
            PIDSDT(:,:,:,K)=(PIFRCT(:,:,:,K)*PIMAST(:,:,:)
     1                      -PIFRC (:,:,:,K)*PIMAS (:,:,:))/DT
          ELSEWHERE
            PIDSDT(:,:,:,K)=YNA
          ENDWHERE
        ENDDO
      ELSE
        PIDNDT=YNA
        PIDSDT=YNA
      ENDIF
C
C     * RETRIEVE MEAN AND ACCUMULATED RESULT AND COUNTER FROM
C     * PREVIOUS TIME STEP.
C
      PNVM=PNVB
      PSVM=PSVB
C
      PNCM=PNCB
      PSCM=PSCB
C
      PNMM=PNMB
      PSMM=PSMB
C
C     * LOOP OVER ALL FIELDS INVOLVED IN CALCULATION OF RUNNING
C     * MEAN RESULTS.
C
      NRMFLDL=CEILING(REAL(IAVGPRD)/REAL(IUPDATP))
      DO IND=1,NRMFLDL
        IOFF=(KOUNT+IAVGPRD-1)-(IND-1)*IUPDATP
        IF ( IOFF >= 1 .AND. MOD(IOFF,IAVGPRD)==0 ) THEN
C
C         * RUNNING MEAN TENDENCIES.
C
          WHERE ( PNCM(:,:,:,IND) > 0 )
            PNVM(:,:,:)=PNMM(:,:,:,IND)/REAL(PNCM(:,:,:,IND))
          ELSEWHERE
            PNVM(:,:,:)=YNA
          ENDWHERE
C
          WHERE ( PSCM(:,:,:,:,IND) > 0 )
            PSVM(:,:,:,:)=PSMM(:,:,:,:,IND)/REAL(PSCM(:,:,:,:,IND))
          ELSEWHERE
            PSVM(:,:,:,:)=YNA
          ENDWHERE
C
C         * RESET ACCUMULATED RESULT AND COUNTER.
C
          PNMM(:,:,:,  IND)=0.
          PSMM(:,:,:,:,IND)=0.
C
          PNCM(:,:,:,  IND)=0
          PSCM(:,:,:,:,IND)=0
        ENDIF
C
C       * ACCUMULATE INSTANTANEOUS RESULT AND ADVANCE COUNTER.
C
        WHERE ( ABS(PIDNDT(:,:,:)-YNA) > YTINY )
          PNMM(:,:,:,IND)=PNMM(:,:,:,IND)+PIDNDT(:,:,:)
          PNCM(:,:,:,IND)=PNCM(:,:,:,IND)+1
        ENDWHERE
C
        WHERE ( ABS(PIDSDT(:,:,:,:)-YNA) > YTINY )
          PSMM(:,:,:,:,IND)=PSMM(:,:,:,:,IND)+PIDSDT(:,:,:,:)
          PSCM(:,:,:,:,IND)=PSCM(:,:,:,:,IND)+1
        ENDWHERE
      ENDDO
C
C     * SAVE MEAN AND ACCUMULATED RESULTS AND COUNTER.
C
      PNVB=PNVM
      PSVB=PSVM
C
      PNCB=PNCM
      PSCB=PSCM
C
      PNMB=PNMM
      PSMB=PSMM
C
C     * RESTORE TENDENCIES TO MEAN VALUES.
C
      PIDNDT=PNVM
      PIDSDT=PSVM
C
C     * SCALE TENDENCIES TO AVOID NEGATIVE CONCENTRATIONS,
C     * IF NECESSARY
C
      DO IS=1,ISAINT
        DO K=1,KINT
          WHERE ( ABS(PIMAS(:,:,IS)-YNA) > YTINY
     1                               .AND. PIDSDT(:,:,IS,K) < -YSMALL )
            SCF(:,:)=MIN(SCF(:,:),MAX(0.,
     1           -PIFRC(:,:,IS,K)*PIMAS(:,:,IS)/(DT*PIDSDT(:,:,IS,K))))
          ENDWHERE
        ENDDO
        WHERE ( ABS(PINUM(:,:,IS)-YNA) > YTINY
     1                                 .AND. PIDNDT(:,:,IS) < -YSMALL )
          SCF(:,:)=MIN(SCF(:,:),
     1                      MAX(0.,-PINUM(:,:,IS)/(DT*PIDNDT(:,:,IS))))
        ENDWHERE
      ENDDO
      DO IS=1,ISAINT
        DO K=1,KINT
          WHERE ( ABS(PIMAS(:,:,IS)-YNA) > YTINY )
            PIDSDT(:,:,IS,K)=SCF(:,:)*PIDSDT(:,:,IS,K)
            PISAST(:,:,IS,K)=MAX(PIFRC(:,:,IS,K)*PIMAS(:,:,IS)
     1                                         +PIDSDT(:,:,IS,K)*DT,0.)
          ENDWHERE
        ENDDO
        WHERE ( ABS(PINUM(:,:,IS)-YNA) > YTINY )
          PIDNDT(:,:,IS)=SCF(:,:)*PIDNDT(:,:,IS)
        ELSEWHERE
          PIDNDT(:,:,IS)=0.
        ENDWHERE
      ENDDO
      WHERE ( ABS(PIMAS(:,:,:)-YNA) > YTINY  )
        PIMAST(:,:,:)=SUM(PISAST(:,:,:,:),DIM=4)
        PIDMDT(:,:,:)=(PIMAST(:,:,:)-PIMAS(:,:,:))/DT
      ELSEWHERE
        PIDMDT(:,:,:)=0.
      ENDWHERE
      DO K=1,KINT
        WHERE ( ABS(PIMAS(:,:,:)-YNA) > YTINY
     1                              .AND. ABS(PIMAST(:,:,:)) > YSMALL )
          PIDFDT(:,:,:,K)=(PISAST(:,:,:,K)/PIMAST(:,:,:)
     1                                              -PIFRC(:,:,:,K))/DT
        ELSEWHERE
          PIDFDT(:,:,:,K)=0.
        ENDWHERE
      ENDDO
C
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE(PIMAST)
        DEALLOCATE(PIFRCT)
        DEALLOCATE(PIDSDT)
        DEALLOCATE(PISAST)
      ENDIF
C
      END SUBROUTINE AVGTND
