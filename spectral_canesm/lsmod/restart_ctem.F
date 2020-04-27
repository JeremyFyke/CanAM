#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      SUBROUTINE RESTART_CTEM(IN, LU,
     1                       LCT, LGT, LCTEM, LCTG, LCTEMG,
     2                       LEV, IBUF, IDAT, KOUNT, KHEM, GLL)
C
C     * May 21/2016 - M.Lazare.    FCANCPAT removed (not used).
C     * Feb 14/2016 - M.Lazare.    New version for gcm19, based on
C     *                            combination of RSTARTH, CTEM_INIT and
C     *                            CTEM_WRITE_TS to make generalized
C     *                            for CTEM now in CLASS.
C     ==================================================================
C     * READ/WRITE TS FILE
C     ==================================================================

C     * READ OR WRITE RE-START CTEM FILE FOR THE CCRN GCM.
C     * IN = +1, READ-IN
C     * IN = -1, WRITE-OUT
C
      USE PSIZES_19
#if (defined(pla) && defined(pam))
      USE COMPAR
#endif
C
      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)
C
#include "compak12.h"
C     * COMMON BLOCK TO HOLD INFORMATION PERTINENT TO MPI.
C     * IN PARTICULAR, THIS IS SHARED WITH THE I/O ROUTINES (FOR INPUT).
C     * THESE VARIABLES ARE DEFINED IN SECTION 0.
C
      INTEGER*4 MYNODE
      COMMON /MPINFO/ MYNODE

      INTEGER JBUF(8)
      INTEGER LCT(NTLD*ICANP1)		!<Variable description\f$[units]\f$
      INTEGER LGT(NTLD*IGND)		!<Variable description\f$[units]\f$
      INTEGER LCTEM(NTLD*ICTEMP1)	!<Variable description\f$[units]\f$
      INTEGER LCTG(NTLD*IGND*ICAN)	!<Variable description\f$[units]\f$
      INTEGER LCTEMG(NTLD*IGND*ICTEM)	!<Variable description\f$[units]\f$
C
C     * WORK FIELD FOR I/O.
C
      REAL GLL(*)			!<Variable description\f$[units]\f$
C
C     * INPUT/OUTPUT WORK ARRAYS (MUST BE CONTIGUOUS).
C
      INTEGER IBUF(8)	!<Variable description\f$[units]\f$
      INTEGER IDAT(1)	!<Variable description\f$[units]\f$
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
C
      LOGICAL OK
C-----------------------------------------------------------------------------------
      IF (IN.EQ.+1)                                              THEN

C.........Read the label at the current file pointer then reposition the
C         pointer at the start of this label
C
          CALL FBUFFIN (-LU,JBUF,-8,KK,KLEN)
          IF(KK.GE.0) THEN
            IBUFBAD=JBUF(3)
            GO TO 500
          ENDIF
          ITIME=JBUF(2)
          BACKSPACE (LU)

C         *************************************************************
C         * READ THE PACKED CTEM FIELDS *******************************
C         *************************************************************

       CALL SETLAB(IBUF,NC4TO8("GRID"),ITIME,-1,-1,LONSL+1,NLAT,KHEM,0)

          NTLC1=NTLD*ICTEMP1
          IBUF(3) = NC4TO8("CSOC")
          CALL RPKPHS4(LU,SOILCPAT, NTLC1,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CLTR")
          CALL RPKPHS4(LU,LITRCPAT, NTLC1,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          NTLC=NTLD*ICTEM
          IBUF(3) = NC4TO8("CRTM")
          CALL RPKPHS4(LU,ROOTCPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CSTM")
          CALL RPKPHS4(LU,STEMCPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CGLF")
          CALL RPKPHS4(LU,GLEAFCPAT, NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("CBLF")
          CALL RPKPHS4(LU,BLEAFCPAT, NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("HFHL")
          CALL RPKPHS4(LU,FALLHPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("HPAD")
          CALL RPKPHS4(LU,POSPHPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("HLST")
          CALL RPKPHS4(LU,LEAFSPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("HGEF")
          CALL RPKPHS4(LU,GROWTPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("HCST")
          CALL RPKPHS4(LU,LASTSPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("HCRT")
          CALL RPKPHS4(LU,LASTRPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          IBUF(3) = NC4TO8("HLAI")
          CALL RPKPHS4(LU,THISYLPAT, NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
C
C         * THE FOLLOWING TWO SETS ARE FOR BARE-SOIL PFT'S (6,7) ONLY.
C
          STEMHPAT=0.
          NTLC=NTLD*2
          LCTEMX=NTLD*5+1
          IBUF(3) = NC4TO8("HSHL")
          CALL RPKPHS4(LU,STEMHPAT(1,1,6),NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM(LCTEMX),GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          ROOTHPAT=0.
          IBUF(3) = NC4TO8("HRHL")
          CALL RPKPHS4(LU,ROOTHPAT(1,1,6),NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM(LCTEMX),GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF
C
C         * THE FOLLOWING SET IS FOR TWO COLD DAYS ONLY (1,2).
C
          TEMPCPAT=0.
          IBUF(3) = NC4TO8("HTMP")
          CALL RPKPHS4(LU,TEMPCPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                 LCTEM,GLL,OK)
          IF (.NOT.OK )  THEN
            IBUFBAD=IBUF(3)
            GO TO 500
          ENDIF

          NTLC=NTLD*ICTEM
C
C         * Initialize seven CTEM extra fields which may not be in the restart.
C
          CFLUXCSPAT= 0.
          CFLUXCGPAT= 0.
          CO2CG1PAT = 0.
          CO2CG2PAT = 0.
          CO2CS1PAT = 0.
          CO2CS2PAT = 0.
          FCOLPAT   = 0.
C
C         * Read the label at the current file pointer then reposition the
C         * pointer at the start of this label.
C
          CALL FBUFFIN (-LU,JBUF,-8,KK,KLEN)
          IF(KK.GE.0) GO TO 500
          BACKSPACE (LU)
          IF (JBUF(3).NE.NC4TO8("ARCS")) THEN
            GO TO 410
          ELSE

            IBUF(3) = NC4TO8("ARCS")
            CALL RPKPHS4(LU,CFLUXCSPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,
     1                   LCT,GLL,OK)
C
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("ARCG")
            CALL RPKPHS4(LU,CFLUXCGPAT,NTLD,IBUF,LONSL,NLAT,ILAT,LEV,
     1                   LCT,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            NTLC=NTLD*ICTEM
            IBUF(3) = NC4TO8("CCG1")
            CALL RPKPHS4(LU,CO2CG1PAT,NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                   LCTEM,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("CCG2")
            CALL RPKPHS4(LU,CO2CG2PAT,NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                   LCTEM,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("CCS1")
            CALL RPKPHS4(LU,CO2CS1PAT,NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                   LCTEM,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("CCS2")
            CALL RPKPHS4(LU,CO2CS2PAT,NTLC,IBUF,LONSL,NLAT,ILAT,LEV,
     1                   LCTEM,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

            IBUF(3) = NC4TO8("FCOL")
            CALL RPKPHS4(LU,FCOLPAT,   NTLD,IBUF,LONSL,NLAT,ILAT,LEV,
     1                   LCT,GLL,OK)
            IF (.NOT.OK )  THEN
              IBUFBAD=IBUF(3)
              GO TO 500
            ENDIF

          ENDIF
  410     CONTINUE

  500     IF(.NOT.OK)                                 THEN
            PRINT *, '0BAD RESTART ORDER FOR FIELD: ',IBUFBAD
            CALL XIT('RESTART_CTEM',-50)
          ENDIF

          CLOSE(LU)
C----------------------------------------------------------------------
      ELSE IF (IN.EQ.-1)                                         THEN

C                         ========================
C                         ========================
C                         **** END OF THE JOB ****
C                         ========================
C                         ========================

          OPEN(LU,FILE='NEWTS',FORM='UNFORMATTED')
          REWIND LU

C         *************************************************************
C         * WRITE THE PACKED PHYSICS **********************************
C         *************************************************************

       CALL SETLAB(IBUF,NC4TO8("GRID"),KOUNT,-1,-1,LONSL+1,NLAT,KHEM,0)

          NTLC1=NTLD*ICTEMP1
          IBUF(3) = NC4TO8("CSOC")
          CALL WPKPHS4(LU,SOILCPAT, NTLC1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("CLTR")
          CALL WPKPHS4(LU,LITRCPAT, NTLC1,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          NTLC=NTLD*ICTEM
          IBUF(3) = NC4TO8("CRTM")
          CALL WPKPHS4(LU,ROOTCPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("CSTM")
          CALL WPKPHS4(LU,STEMCPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("CGLF")
          CALL WPKPHS4(LU,GLEAFCPAT, NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("CBLF")
          CALL WPKPHS4(LU,BLEAFCPAT, NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("HFHL")
          CALL WPKPHS4(LU,FALLHPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("HPAD")
          CALL WPKPHS4(LU,POSPHPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("HLST")
          CALL WPKPHS4(LU,LEAFSPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("HGEF")
          CALL WPKPHS4(LU,GROWTPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("HCST")
          CALL WPKPHS4(LU,LASTSPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("HCRT")
          CALL WPKPHS4(LU,LASTRPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          IBUF(3) = NC4TO8("HLAI")
          CALL WPKPHS4(LU,THISYLPAT, NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)
C
C         * THE FOLLOWING TWO SETS ARE FOR BARE-SOIL PFT'S (6,7) ONLY.
C
          NTLC=NTLD*2
          LCTEMX=NTLD*5+1
          IBUF(3) = NC4TO8("HSHL")
          CALL WPKPHS4(LU,STEMHPAT(1,1,6),NTLC,IBUF,LONSL,NLAT,ILAT,
     1                 ILEV,LEV,LCTEM(LCTEMX))

          IBUF(3) = NC4TO8("HRHL")
          CALL WPKPHS4(LU,ROOTHPAT(1,1,6),NTLC,IBUF,LONSL,NLAT,ILAT,
     1                 ILEV,LEV,LCTEM(LCTEMX))
C
C         * THE FOLLOWING SET IS FOR TWO COLD DAYS ONLY (1,2).
C
          IBUF(3) = NC4TO8("HTMP")
          CALL WPKPHS4(LU,TEMPCPAT,  NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCTEM)

          NTLC=NTLD*ICTEM
          IBUF(3) = NC4TO8("ARCS")
          CALL WPKPHS4(LU,CFLUXCSPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          IBUF(3) = NC4TO8("ARCG")
          CALL WPKPHS4(LU,CFLUXCGPAT,NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCT)

          NTLC=NTLD*ICTEM
          IBUF(3) = NC4TO8("CCG1")
          CALL WPKPHS4(LU,CO2CG1PAT,NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCTEM)

          IBUF(3) = NC4TO8("CCG2")
          CALL WPKPHS4(LU,CO2CG2PAT,NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCTEM)

          IBUF(3) = NC4TO8("CCS1")
          CALL WPKPHS4(LU,CO2CS1PAT,NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCTEM)

          IBUF(3) = NC4TO8("CCS2")
          CALL WPKPHS4(LU,CO2CS2PAT,NTLC,IBUF,LONSL,NLAT,ILAT,ILEV,
     1                 LEV,LCTEM)

          IBUF(3) = NC4TO8("FCOL")
          CALL WPKPHS4(LU,FCOLPAT,   NTLD,IBUF,LONSL,NLAT,ILAT,ILEV,LEV,
     1                 LCT)

        CLOSE(LU)

      ENDIF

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

