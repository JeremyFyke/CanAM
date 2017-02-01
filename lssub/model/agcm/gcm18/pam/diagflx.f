      SUBROUTINE DIAGFLX(VOA,VBC,VSU,VMD,VSS,
     1                   PEDMDT,PIDMDT,PIDFDT,PEMAS,PIMAS,PIFRC,
     2                   VITRM,DT,ILGA,LEVA)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     DIAGNOSIS OF VERICALLY INTEGRATED SOURCES AND SINKS OF AEROSOL
C     (OC, BC, SULPHATE, MINERAL DUST, AND SEA SALT) BASED ON 3D
C     TENDENCIES.
C
C     HISTORY:
C     --------
C     * FEB 11/2010 - K.VONSALZEN   NEW
C
C-----------------------------------------------------------------------
C
      USE SDPARM
C
      IMPLICIT REAL (A-H,O-Z),INTEGER (I-N)
C
      REAL, INTENT(INOUT), DIMENSION(ILGA) :: VOA,VBC,VSU,VMD,VSS
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) :: VITRM
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAEXT) :: PEDMDT,PEMAS
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT) :: PIDMDT,PIMAS
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISAINT,KINT) :: PIDFDT,
     1                                                      PIFRC
      REAL, DIMENSION(ILGA) :: TMP
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PEMAST
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: PIMAST
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: PIFRCT
C
C-----------------------------------------------------------------------
C     * ALLOCATE WORK SPACE.
C
      IF ( ISAEXT > 0 ) THEN
        ALLOCATE(PEMAST(ILGA,LEVA,ISAEXT))
      ENDIF
      IF ( ISAINT > 0 ) THEN
        ALLOCATE(PIMAST(ILGA,LEVA,ISAINT))
        ALLOCATE(PIFRCT(ILGA,LEVA,ISAINT,KINT))
      ENDIF
C
C     * UPDATE AEROSOL NUMBER AND MASS.
C
      IF ( ISAEXT > 0 ) THEN
        PEMAST=MAX(PEMAS+DT*PEDMDT,0.)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        PIMAST=MAX(PIMAS+DT*PIDMDT,0.)
        PIFRCT=MAX(PIFRC+DT*PIDFDT,0.)
      ENDIF
      VOA=0.
      VBC=0.
      VSU=0.
      VMD=0.
      VSS=0.
C
C     * DIAGNOSE COLUMN-INTEGRATED SOURCES AND SINKS FOR EXTERNALLY
C     * MIXED TYPES OF AEROSOL.
C
      IF ( ISEXTOC > 0 ) THEN
        DO IS=1,ISEXTOC
          ISX=IEXOC(IS)
          DO L=1,LEVA
            VOA(:)=VOA(:)+VITRM(:,L)*(PEMAST(:,L,ISX)-PEMAS(:,L,ISX))/DT
          ENDDO
        ENDDO
      ENDIF
      IF ( ISEXTBC > 0 ) THEN
        DO IS=1,ISEXTBC
          ISX=IEXBC(IS)
          DO L=1,LEVA
            VBC(:)=VBC(:)+VITRM(:,L)*(PEMAST(:,L,ISX)-PEMAS(:,L,ISX))/DT
          ENDDO
        ENDDO
      ENDIF
      IF ( ISEXTSO4 > 0 ) THEN
        DO IS=1,ISEXTSO4
          ISX=IEXSO4(IS)
          DO L=1,LEVA
            VSU(:)=VSU(:)+VITRM(:,L)*(PEMAST(:,L,ISX)-PEMAS(:,L,ISX))/DT
          ENDDO
        ENDDO
      ENDIF
      IF ( ISEXTMD > 0 ) THEN
        DO IS=1,ISEXTMD
          ISX=IEXMD(IS)
          DO L=1,LEVA
            VMD(:)=VMD(:)+VITRM(:,L)*(PEMAST(:,L,ISX)-PEMAS(:,L,ISX))/DT
          ENDDO
        ENDDO
      ENDIF
      IF ( ISEXTSS > 0 ) THEN
        DO IS=1,ISEXTSS
          ISX=IEXSS(IS)
          DO L=1,LEVA
            VSS(:)=VSS(:)+VITRM(:,L)*(PEMAST(:,L,ISX)-PEMAS(:,L,ISX))/DT
          ENDDO
        ENDDO
      ENDIF
C
C     * THE SAME AS ABOVE FOR INTERNALLY MIXED AEROSOL.
C
      IF ( ISINTOC > 0 ) THEN
        DO IS=1,ISINTOC
          ISX=IINOC(IS)
          DO L=1,LEVA
            TMP=(PIMAST(:,L,ISX)*PIFRCT(:,L,ISX,KINTOC)
     1          -PIMAS (:,L,ISX)*PIFRC (:,L,ISX,KINTOC))/DT
            VOA(:)=VOA(:)+VITRM(:,L)*TMP(:)
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTBC > 0 ) THEN
        DO IS=1,ISINTBC
          ISX=IINBC(IS)
          DO L=1,LEVA
            TMP=(PIMAST(:,L,ISX)*PIFRCT(:,L,ISX,KINTBC)
     1          -PIMAS (:,L,ISX)*PIFRC (:,L,ISX,KINTBC))/DT
            VBC(:)=VBC(:)+VITRM(:,L)*TMP(:)
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTSO4 > 0 ) THEN
        DO IS=1,ISINTSO4
          ISX=IINSO4(IS)
          DO L=1,LEVA
            TMP=(PIMAST(:,L,ISX)*PIFRCT(:,L,ISX,KINTSO4)
     1          -PIMAS (:,L,ISX)*PIFRC (:,L,ISX,KINTSO4))/DT
            VSU(:)=VSU(:)+VITRM(:,L)*TMP(:)
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTMD > 0 ) THEN
        DO IS=1,ISINTMD
          ISX=IINMD(IS)
          DO L=1,LEVA
            TMP=(PIMAST(:,L,ISX)*PIFRCT(:,L,ISX,KINTMD)
     1          -PIMAS (:,L,ISX)*PIFRC (:,L,ISX,KINTMD))/DT
            VMD(:)=VMD(:)+VITRM(:,L)*TMP(:)
          ENDDO
        ENDDO
      ENDIF
      IF ( ISINTSS > 0 ) THEN
        DO IS=1,ISINTSS
          ISX=IINSS(IS)
          DO L=1,LEVA
            TMP=(PIMAST(:,L,ISX)*PIFRCT(:,L,ISX,KINTSS)
     1          -PIMAS (:,L,ISX)*PIFRC (:,L,ISX,KINTSS))/DT
            VSS(:)=VSS(:)+VITRM(:,L)*TMP(:)
          ENDDO
        ENDDO
      ENDIF
C
C     * DEALLOCATION.
C
      IF ( ISAEXT > 0 ) THEN
        DEALLOCATE(PEMAST)
      ENDIF
      IF ( ISAINT > 0 ) THEN
        DEALLOCATE(PIMAST)
        DEALLOCATE(PIFRCT)
      ENDIF
C
      END SUBROUTINE DIAGFLX
