      SUBROUTINE HYDLABT(LC,LG,LCT,LGT,LCTEM,ICANP1,IGND,ICTEM,NTLD)

C     * Jan 26/14 - M.Lazare. New version for gcm18:
C     *                       - ICTEM passed in and used to dimension LCTEM.
C     *                       - IM->NTLD for land-only tiles. 
C     *                       - Now IMPLICT NONE. 
C     * NOV 08/11 - M.LAZARE. PREVIOUS VERSION HYDLABT FOR GCM15J+ USING
C     *                       CLASS_V3.5 AND TILES.  
C     * AUG 13/91 - M.LAZARE. PREVIOUS VERSION HYDLAB FOR GCM7 IHYD=2 (ICAN=4). 
C 
C     * DEFINES LEVEL INDEX VALUES FOR CANOPY AND SUB-SURFACE LAND- 
C     * SURFACE SCHEME (IHYD=2) ARRAYS. 
C     * CANOPY ARRAY IS EXTENDED TO INCLUDE "URBAN" CLASS.
C 
      IMPLICIT NONE

      INTEGER ICANP1,IGND,ICTEM,NTLD,L,M,MLC,MLG,MLCT

      INTEGER LC(ICANP1),LG(IGND)
      INTEGER LCT(NTLD*ICANP1),LGT(NTLD*IGND),LCTEM(NTLD*ICTEM)
C-----------------------------------------------------------------------
C     * NON-TILED USUAL INPUT/OUTPUT.
C
      DO 10 L=1,ICANP1 
        LC(L)=L 
  10  CONTINUE
  
      DO 20 L=1,IGND 
        LG(L)=L 
  20  CONTINUE
C
C     * TILED INPUT/OUTPUT.
C
      MLC=0
      DO 100 L=1,ICANP1 
      DO 100 M=1,NTLD
        MLC      = MLC+1
        LCT(MLC) = 1000*L + M 
  100 CONTINUE
C
      MLG=0   
      DO 200 L=1,IGND 
      DO 200 M=1,NTLD
        MLG      = MLG+1
        LGT(MLG) = 1000*L + M 
  200 CONTINUE
C
      MLCT=0   
      DO 300 L=1,ICTEM
      DO 300 M=1,NTLD
        MLCT        = MLCT+1
        LCTEM(MLCT) = 1000*L + M 
  300 CONTINUE
  
      RETURN
      END 
