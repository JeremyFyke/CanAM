#include "cppdef_config.h"
#include "cppdef_sizes.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

!     original CCCma version for gcm15f - July/2007.
!     New version for gcm18 physics: add nlatj so available to physics.
      MODULE MSIZES_GEM

      INTEGER, PARAMETER :: ILG     = _PAR_ILG
      INTEGER, PARAMETER :: ILEV    = _PAR_ILEV

C     * number of tracers
      INTEGER, PARAMETER :: NTRAC   = _PAR_NTRAC
      INTEGER, PARAMETER :: NTRACA  = _PAR_NTRACA
      INTEGER, PARAMETER :: NTRACNA = _PAR_NTRACN
C
C     * number of mosaic tiles per grid cell and
C     * total number of tiles.
C
      INTEGER, PARAMETER :: NTLD = _PAR_NTLD
      INTEGER, PARAMETER :: NTLK = _PAR_NTLK
      INTEGER, PARAMETER :: NTWT = _PAR_NTWT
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
