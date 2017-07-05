%DECK CTEM_MPI_PUTFLD
      SUBROUTINE CTEM_MPI_PUTFLD(GGFLD,GGPAK,ILG1,ILAT,NLAT,GLL)
C
C     * OCT 18/2015 - M.LAZARE.   New version for GCM19:
C     *                           Puts individual node fields GGPAK
C     *                           into full grid of GGFLD. 
C     *                           This is based on "mpi_putggb2"
C     *                           except that no write is done.
C
C     * Puts individual node fields GGPAK into full grid of GGFLD. 
C 
      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)

      include 'mpif.h'

%CALL COUPLING_H

      INTEGER*4 MYNODE 
      COMMON /MPINFO/ MYNODE 

C     * COMMON BLOCK to hold the number of nodes and communicator. 

      INTEGER*4 NNODE, AGCM_COMMWRLD, MY_CMPLX_TYPE, MY_REAL_TYPE
      INTEGER*4 MY_INT_TYPE
      COMMON /MPICOMM/ NNODE, AGCM_COMMWRLD, MY_CMPLX_TYPE,MY_REAL_TYPE,
     1                 MY_INT_TYPE

      REAL GGPAK(ILAT*(ILG1-1))
      REAL GGFLD(ILG1*NLAT)

      REAL, TARGET  :: GLL(ILG1*ILAT) 
C     REAL, TARGET  :: XPAK(NLAT*ILG1)
 
C     * HARD CODE "XPAK" DIMENSION DUE TO PROBLEM WITH "NANS" INITIALIZATION
C     * UNDER AIX. IT'S SET TO HANDLE UP TO 641X320 (T213 GRID).
 
      REAL, TARGET  :: XPAK(205120)
      REAL, POINTER :: GBUF(:)

      INTEGER*4 SZ, MASTER
C---------------------------------------------------------------------
      IF(ILG1*NLAT.GT.205120) CALL           XIT('CTEM_MPI_GETFLD',-1)
      MASTER = 0
      SZ     = ILAT*ILG1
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
        CALL WRAP_GATHER(GLL   , SZ,            MY_REAL_TYPE, 
     1                   GBUF  , SZ,            MY_REAL_TYPE,  
     2                   MASTER, AGCM_COMMWRLD, IERR)
      ELSE
        GBUF => GLL
      ENDIF
C 
      IF (MYNODE == 0) THEN
        CALL CGTORG(GGFLD,GBUF,ILG1,NLAT)
      ENDIF

      RETURN
C---------------------------------------------------------------------
C6010 FORMAT(' ',71X,A4,I6,2X,A4,5I5,'  TO FILE',I3)
      END 
