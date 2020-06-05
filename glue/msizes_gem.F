!     original CCCma version for gcm15f - July/2007.
!     New version for gcm18 physics: add nlatj so available to physics.
      MODULE MSIZES_GEM

      INTEGER, PARAMETER :: ILG=$ILG$
      INTEGER, PARAMETER :: ILEV=$ILEV$

C     * number of tracers
      INTEGER, PARAMETER :: NTRAC   = $NTRAC$
      INTEGER, PARAMETER :: NTRACA  = $NTRACA$
      INTEGER, PARAMETER :: NTRACNA = $NTRACNA$
C
C     * number of mosaic tiles per grid cell and
C     * total number of tiles.
C
      INTEGER, PARAMETER :: NTLD = $NTLD$
      INTEGER, PARAMETER :: NTLK = $NTLK$
      INTEGER, PARAMETER :: NTWT = $NTWT$
      INTEGER, PARAMETER :: IM = NTLD+NTLK+NTWT
      INTEGER, PARAMETER :: NTLKD = MAX(NTLK,1)
C
C     * physics tile gathered array dimension
C
      INTEGER, PARAMETER :: ILGL = ILG*NTLD                                                  
      INTEGER, PARAMETER :: ILGK = ILG*NTLK
      INTEGER, PARAMETER :: ILGW = ILG*NTWT
      INTEGER, PARAMETER :: ILGM = MAX(ILGL,ILGK,ILGW)

      INTEGER LONSL,NLATJ,LEVS,ICOORD,LAY,ILEVP1  
      COMMON /ISIZES/LONSL,NLATJ,LEVS,ICOORD,LAY,ILEVP1   

      REAL PTOIT
      COMMON /ISIZES/PTOIT

      END MODULE MSIZES_GEM
