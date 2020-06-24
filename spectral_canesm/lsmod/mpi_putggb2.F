#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      SUBROUTINE MPI_PUTGGB2(GGPAK,ILG1,ILAT,KHEM,NPGG,KOUNT,
     1                       NF,NAME,LEV,GLL,WRKS,tag)
C
C     * APR 26/10 - M.LAZARE.     New version for GCM15I:
C     *                           - Remove unnecessary call
C     *                             to TAGINFO_H.
C     * JAN 09/04 - D.ROBITAILLE. Original version MPI_PUTGGB:
C     *                           Added MPI calls for coupler 
C     *                           to PUTGGB
C
C     * UNPACKS A GAUSSIAN GRID IN GGPAK ROW BY ROW FROM THE GCM. 
C     * THE UNPACKED GRID IS SAVED ON FILE NF.
C     * THE FIRST POINT IN EACH ROW IS COPIED INTO THE LAST POINT.
C 
C     * LEVEL 2,GGPAK,GLL 
#ifdef use_cancpl
      use com_cpl, only: Send_fld
#endif

      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)

      include 'mpif.h'
      INTEGER tag(3)	!<Variable description\f$[units]\f$

#include "coupling_h.h"
#if defined use_canam_32bit
      INTEGER*4 ILAT,LONSL,NLAT,ILEV,LEVS,LRLMT,ICOORD,LAY,MOIST
      REAL*4 PTOIT
#endif
      COMMON /SIZES/  LONSL,NLAT,ILEV,LEVS,LRLMT,ICOORD,LAY,PTOIT,MOIST

      INTEGER*4 MYNODE 
      COMMON /MPINFO/ MYNODE 

C     * COMMON BLOCK to hold the number of nodes and communicator. 

      INTEGER*4 NNODE, AGCM_COMMWRLD, MY_CMPLX_TYPE, MY_REAL_TYPE
      INTEGER*4 MY_INT_TYPE
      COMMON /MPICOMM/ NNODE, AGCM_COMMWRLD, MY_CMPLX_TYPE,MY_REAL_TYPE,
     1                 MY_INT_TYPE

      REAL GGPAK(ILAT*(ILG1-1))		!<Variable description\f$[units]\f$
      REAL WRKS(1)			!<Variable description\f$[units]\f$
      INTEGER IBUF(8)

      REAL, TARGET  :: GLL(ILG1*ILAT) 	!<Variable description\f$[units]\f$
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
C     REAL, TARGET  :: XPAK(NLAT*ILG1)
 
C     * HARD CODE "XPAK" DIMENSION DUE TO PROBLEM WITH "NANS" INITIALIZATION
C     * UNDER AIX. IT'S SET TO HANDLE UP TO 641X320 (T213 GRID).
 
      REAL, TARGET  :: XPAK(205120)
      REAL, POINTER :: GBUF(:)

      REAL GG(205120)

      INTEGER*4 SZ, MASTER
C---------------------------------------------------------------------
      IF(ILG1*NLAT.GT.205120) CALL                XIT('MPI_PUTGGB2',-1)
      MASTER = 0
      SZ     = ILAT*ILG1
      IGRID=NC4TO8("GRID")
C 
C     * STORE VALUES OF GGPAK INTO GLL, ADDING CYCLIC LONGITUDE.
C
      ILG=ILG1-1
      DO 210 J=1,ILAT 
          IJ   = (J-1)*ILG1
          IOFF = (J-1)*ILG
          DO 200 I=1,ILG
            GLL(IJ+I)=GGPAK(IOFF+I)
  200     CONTINUE
          GLL(IJ+ILG1)=GLL(IJ+1)
  210 CONTINUE
C
C     * GATHER GLL into GBUF (=>XBUF) FROM ALL NBR NODES.
C
      IF (NNODE  > 1) THEN
        GBUF => XPAK(1:ILG1*NLAT)
#if defined use_canam_32bit
          CALL WRAP_GATHER(GLL   , SZ,            MPI_DOUBLE_PRECISION,
     1                     GBUF  , SZ,            MPI_DOUBLE_PRECISION,
     2                     MASTER, AGCM_COMMWRLD, IERR)
#else
          CALL WRAP_GATHER(GLL   , SZ,            MY_REAL_TYPE,
     1                     GBUF  , SZ,            MY_REAL_TYPE,
     2                     MASTER, AGCM_COMMWRLD, IERR)
#endif
      ELSE
        GBUF => GLL
      ENDIF
C 
      KFLD=IGRID
      NPACK=0 
      IF (MYNODE == 0) THEN
       NLATX=NLAT
       CALL CGTORG_CPL(GG,GBUF,ILG1,NLATX)

       CALL SETLAB(IBUF,KFLD,KOUNT,tag(2),LEV,ILG1,NLAT,KHEM,0)
       call Send_fld (GG, IBUF, coupler, tag)

      ENDIF
      RETURN
C---------------------------------------------------------------------
      END 

      SUBROUTINE CGTORG_CPL(PAKO,PAKI,LON1,ILAT)

C     * APRIL 08, 2003 - M.LAZARE.
C
C     * THIS ROUTINE TAKES AN ORDERED S-N PAIR GRID FIELD, "PAKI"
C     * AND CONVERTS IT INTO A NORMAL GRID, "PAKO",
C     * WHICH IS SUBSEQUENTLY WRITTEN TO OUTPUT.
C     * THIS ROUTINE IS THE OPPOSITE OPERATION OF "RGTOCG".
C
      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)
C
      REAL PAKO(LON1,ILAT), PAKI(LON1*ILAT)
C==================================================================
      NI=0
      IF(MOD(ILAT,4).NE.0) CALL                    XIT('CGTORG_CPL',-1)
      ILATH=ILAT/2
      ILATQ=ILAT/4
C
      DO J=1,ILATQ
          JSP=J
          DO I=1,LON1
            NI=NI+1
            PAKO(I,JSP) = PAKI(NI)
          ENDDO
C
          JNP=ILAT-J+1
          DO I=1,LON1
            NI=NI+1
            PAKO(I,JNP) = PAKI(NI)
          ENDDO
C
          JSE=ILATH-J+1
          DO I=1,LON1
            NI=NI+1
            PAKO(I,JSE) = PAKI(NI)
          ENDDO
C
          JNE=ILATH+J
          DO I=1,LON1
            NI=NI+1
            PAKO(I,JNE) = PAKI(NI)
          ENDDO
      ENDDO
C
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
