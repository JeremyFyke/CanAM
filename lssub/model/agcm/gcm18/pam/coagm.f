      SUBROUTINE COAGM(DMDTS,CTM,KERN,FIFRCS,FIDDN,FMOM0,FMOM3,FMOM6,
     1                 FMOM0I,FMOM0D,FMOM3I,FMOM3D,VOLGF,ILGA,LEVA)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     VARIOUS TERMS IN COAGULATION EQUATION FOR AEROSOL MASS.
C
C     HISTORY:
C     --------
C     * FEB 10/2010 - K.VONSALZEN   NEWLY INSTALLED.
C
C-----------------------------------------------------------------------

      USE SDPARM
      USE FPDEF
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(OUT), DIMENSION(ILGA,LEVA,ISFINT,ISAINT) :: DMDTS
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISFINT) :: FMOM0,FMOM3,
     1                                                     FMOM6
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISFINT) ::  FIFRCS,FIDDN
      REAL(R8), INTENT(IN), DIMENSION(ILGA,LEVA,ISFTRIM) ::
     1                                                  FMOM0I,FMOM0D,
     2                                                  FMOM3I,FMOM3D
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA,ISFTRI) :: KERN,CTM
      REAL, INTENT(IN), DIMENSION(ILGA,LEVA) ::  VOLGF
      REAL(R8), DIMENSION(ILGA,LEVA) ::          DMDTT
C
C-----------------------------------------------------------------------
C
      DMDTS=0.
C
C     * FIRST AND THIRD TERM IN MASS TENDENCY EQUATION.
C
      DO IS=2,ISFINT
        IR1=IS-1
        IR2=IR1
        ITS=ITR(IR1,IR2)
        DMDTT=FIFRCS(:,:,IR1)*CTM(:,:,ITS)
        IRX=IRO(IR1,IR2)
        DMDTS(:,:,IS-1,IRX)=DMDTS(:,:,IS-1,IRX)-DMDTT
        DMDTS(:,:,IS  ,IRX)=DMDTS(:,:,IS  ,IRX)+DMDTT
      ENDDO
      IS=ISFINT+1
      IR1=IS-1
      IR2=IR1
      ITS=ITR(IR1,IR2)
      DMDTT=FIFRCS(:,:,IR1)*CTM(:,:,ITS)
      IRX=IRO(IR1,IR2)
      DMDTS(:,:,IS-1,IRX)=DMDTS(:,:,IS-1,IRX)-DMDTT
C
C     * SECOND AND FOURTH TERM IN MASS TENDENCY EQUATION.
C
      DO IS=3,ISFINT
        IR1=IS-1
        DO IK=1,IS-2
          IR2=IK
          ITS=ITR(IR1,IR2)
          ITSM=ITRM(IR1,IR2)
          DMDTT= FIFRCS(:,:,IS-1)
     1           *(FMOM0(:,:,IK)*KERN(:,:,ITS)*FMOM3I(:,:,ITSM)
     2            +FMOM3(:,:,IK)*KERN(:,:,ITS)*FMOM3D(:,:,ITSM))
     3          +FIFRCS(:,:,IK)
     4           *(FMOM3(:,:,IK)*KERN(:,:,ITS)*FMOM0I(:,:,ITSM)
     5            +FMOM6(:,:,IK)*KERN(:,:,ITS)*FMOM0D(:,:,ITSM))
          IRX=IRO(IR1,IR2)
          DMDTS(:,:,IS-1,IRX)=DMDTS(:,:,IS-1,IRX)-DMDTT
          DMDTS(:,:,IS  ,IRX)=DMDTS(:,:,IS  ,IRX)+DMDTT
        ENDDO
      ENDDO
      IS=ISFINT+1
      IR1=IS-1
      DO IK=1,IS-2
        IR2=IK
        ITS=ITR(IR1,IR2)
        ITSM=ITRM(IR1,IR2)
        DMDTT= FIFRCS(:,:,IS-1)
     1           *(FMOM0(:,:,IK)*KERN(:,:,ITS)*FMOM3I(:,:,ITSM)
     2            +FMOM3(:,:,IK)*KERN(:,:,ITS)*FMOM3D(:,:,ITSM))
     3          +FIFRCS(:,:,IK)
     4           *(FMOM3(:,:,IK)*KERN(:,:,ITS)*FMOM0I(:,:,ITSM)
     5            +FMOM6(:,:,IK)*KERN(:,:,ITS)*FMOM0D(:,:,ITSM))
        IRX=IRO(IR1,IR2)
        DMDTS(:,:,IS-1,IRX)=DMDTS(:,:,IS-1,IRX)-DMDTT
      ENDDO
C
C     * FIFTH AND SIXTH TERM IN MASS TENDENCY EQUATION.
C
      IS=1
      IR1=IS
      DO IK=1,IS-1
        IR2=IK
        ITS=ITR(IR1,IR2)
        DMDTT=-FIFRCS(:,:,IR2)*CTM(:,:,ITS)
        IRX=IRO(IR1,IR2)
        DMDTS(:,:,IS,IRX)=DMDTS(:,:,IS,IRX)+DMDTT
      ENDDO
      DO IRX=1,ISAINT
      DO IS=1,ISFINT
        DMDTS(:,:,IS,IRX)=DMDTS(:,:,IS,IRX)
     1                                  *YCNST*FIDDN(:,:,IS)/VOLGF(:,:)
      ENDDO
      ENDDO
C
      END SUBROUTINE COAGM
