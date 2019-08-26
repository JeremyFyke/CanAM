#include "cppdef_config.h"
!!--- NEW: #define with_MPI_
C
      SUBROUTINE WRAP_GATHER(A_IN,   SZ_IN,  TYPE_IN, 
     1                       A_OUT,  SZ_OUT, TYPE_OUT, 
     2                       MASTER, COMM,   IERR)
C
C     * OCT 05/2003 - R.MCLAY.
C
C     * COMMON FORTRAN CODE FOR MPI CALLS IN CRB OUTPUT ROUTINES.
C
      INTEGER*4 :: SZ_IN, TYPE_IN, SZ_OUT, TYPE_OUT, COMM, IERR, MASTER
      REAL      :: A_IN(SZ_IN),   A_OUT(SZ_OUT)

#ifdef with_MPI_
      CALL MPI_GATHER( A_IN,   SZ_IN,  TYPE_IN, 
     1                 A_OUT,  SZ_OUT, TYPE_OUT, 
     2                 MASTER, COMM,   IERR)
#endif
C
      RETURN
      END
