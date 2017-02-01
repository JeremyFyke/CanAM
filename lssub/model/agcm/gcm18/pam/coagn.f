      SUBROUTINE COAGN(DNDTS,KERN,FMOM0,FMOM3,FMOM0I,FMOM0D,ILGA,LEVA)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     VARIOUS TERMS IN COAGULATION EQUATION FOR AEROSOL NUMBER.
C
C     HISTORY:
C     --------
C     * FEB 10/2010 - K.VONSALZEN   NEWLY INSTALLED.
C
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE FPDEF
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISFINT,ISAINT) :: DNDTS
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISFINT) :: FMOM0,FMOM3
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISFTRIM) ::
     1                                                  FMOM0I,FMOM0D
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISFTRI) ::  KERN
      REAL(R8), DIMENSION(ILGA,LEVA) ::                 DNDTT
C
C-----------------------------------------------------------------------
C
      DNDTS=0.
C
C-----------------------------------------------------------------------
C     * FIRST, THIRD AND FIFTH TERM IN NUMBER TENDENCY EQUATION.
C
      DO IS=2,ISFINT
        IR1=IS-1
        IR2=IR1
        ITS=ITR(IR1,IR2)
        DNDTT=.5*KERN(:,:,ITS)*FMOM0(:,:,IR1)**2
        IRX=IRO(IR1,IR2)
        DNDTS(:,:,IS-1,IRX)=DNDTS(:,:,IS-1,IRX)-2.*DNDTT
        DNDTS(:,:,IS  ,IRX)=DNDTS(:,:,IS  ,IRX)+DNDTT
      ENDDO
      IS=ISFINT+1
      IR1=IS-1
      IR2=IR1
      ITS=ITR(IR1,IR2)
      DNDTT=.5*KERN(:,:,ITS)*FMOM0(:,:,IR1)**2
      IRX=IRO(IR1,IR2)
      DNDTS(:,:,IS-1,IRX)=DNDTS(:,:,IS-1,IRX)-2.*DNDTT
C
C     * SECOND AND FOURTH TERM IN NUMBER TENDENCY EQUATION.
C
      DO IS=3,ISFINT
        IR1=IS-1
        DO IK=1,IS-2
          IR2=IK
          ITS=ITR(IR1,IR2)
          ITSM=ITRM(IR1,IR2)
          DNDTT=FMOM0(:,:,IR2)*KERN(:,:,ITS)*FMOM0I(:,:,ITSM)
     1         +FMOM3(:,:,IR2)*KERN(:,:,ITS)*FMOM0D(:,:,ITSM)
          IRX=IRO(IR1,IR2)
          DNDTS(:,:,IS-1,IRX)=DNDTS(:,:,IS-1,IRX)-DNDTT
          DNDTS(:,:,IS  ,IRX)=DNDTS(:,:,IS  ,IRX)+DNDTT
        ENDDO
      ENDDO
      IS=ISFINT+1
      IR1=IS-1
      DO IK=1,IS-2
        IR2=IK
        ITS=ITR(IR1,IR2)
        ITSM=ITRM(IR1,IR2)
        DNDTT=FMOM0(:,:,IR2)*KERN(:,:,ITS)*FMOM0I(:,:,ITSM)
     1       +FMOM3(:,:,IR2)*KERN(:,:,ITS)*FMOM0D(:,:,ITSM)
        IRX=IRO(IR1,IR2)
        DNDTS(:,:,IS-1,IRX)=DNDTS(:,:,IS-1,IRX)-DNDTT
      ENDDO
C
C     * SIXTH TERM IN NUMBER TENDENCY EQUATION.
C
      DO IS=1,ISFINT
        IR1=IS
        DO IK=1,IS-1
          IR2=IK
          ITS=ITR(IR1,IR2)
          DNDTT=-KERN(:,:,ITS)*FMOM0(:,:,IR1)*FMOM0(:,:,IR2)
          IRX=IRO(IR1,IR2)
          DNDTS(:,:,IK,IRX)=DNDTS(:,:,IK,IRX)+DNDTT
        ENDDO
      ENDDO
C
      END SUBROUTINE COAGN
