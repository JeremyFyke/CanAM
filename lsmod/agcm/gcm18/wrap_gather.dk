%DECK WRAP_GATHER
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

%IF DEF,MPI
      CALL MPI_GATHER( A_IN,   SZ_IN,  TYPE_IN, 
     1                 A_OUT,  SZ_OUT, TYPE_OUT, 
     2                 MASTER, COMM,   IERR)
%ENDIF
C
      RETURN
      END
