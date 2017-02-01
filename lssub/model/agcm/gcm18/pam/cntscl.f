      SUBROUTINE CNTSCL(TSCL,DVP,TKP,WETRB,DVX,TKX,ESW,TEMP,DV,TK,
     1                  ILGA,LEVA,ISEC)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     PARAMETERS RELEVANT TO DROPLET GROWTH, I.E. DROPLET GROWTH TIME
C     SCALE, DIFFUSIVITY, AND THERMAL CONDUCTIVITY.
C
C     HISTORY:
C     --------
C     * AUG 11/2006 - K.VONSALZEN   NEW.
C
C-----------------------------------------------------------------------
C
      USE SDPHYS
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      INTEGER, INTENT(IN) :: ILGA,LEVA,ISEC
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: ESW,TEMP,DV,DVX,TK,TKX
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISEC) :: WETRB
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISEC) :: TSCL,DVP,TKP
      REAL, ALLOCATABLE, DIMENSION(:,:) :: TERM1,TERM2
C
C-----------------------------------------------------------------------
C
C     * ALLOCATE WORK ARRAYS.
C
      ALLOCATE(TERM1(ILGA,LEVA))
      ALLOCATE(TERM2(ILGA,LEVA))
C
C-----------------------------------------------------------------------
      DO IS=1,ISEC
C
C       * MODIFIED DIFFUSIVITY AND THERMAL CONDUCTIVITY.
C
        DVP(:,:,IS)=DV(:,:)/(1.+DVX(:,:)/WETRB(:,:,IS))
        TKP(:,:,IS)=TK(:,:)/(1.+TKX(:,:)/WETRB(:,:,IS))
C
C       * GROWTH TIME SCALE PARAMETER (SV-SP)/(R*DR/DT).
C
        TERM1=RHOH2O*RGASM*TEMP(:,:)/(ESW(:,:)*DVP(:,:,IS)*WH2O)
        TERM2=(RL*RHOH2O/(TKP(:,:,IS)*TEMP(:,:)))
     1                                   *(RL*WA/(RGASM*TEMP(:,:))-1.)
        TSCL(:,:,IS)=TERM1+TERM2
      ENDDO
C
C-----------------------------------------------------------------------
C     * DEALLOCATE WORK ARRAYS.
C
      DEALLOCATE(TERM1)
      DEALLOCATE(TERM2)
C
      END SUBROUTINE CNTSCL
