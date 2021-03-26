#include "cppdef_config.h"
!!--- NEW: #define with_COUPLED_
!!--- NEW: #define with_MPI_

!>\file
!>\brief Append termination message when program has completed.
!!
!! @author Routine author name(s)
!

      subroutine xit (name, nerr)
C
C     * JUL 03/12 - F.MAJAESS.- ADDED CLOSURE OF I/O UNITS.
C     * JUL 02/09 - F.MAJAESS.- IN THE "MPI" CASE, ALLOW SOME 
C     *                         TIME DELAY BEFORE TERMINATING.
C     * DEC 23/08 - F.MAJAESS.- CALL "MPI_ABORT" IN THE "MPI" 
C     *                         MODE ANORMAL TERMINATION CASE.
C     * APR 24/06 - F.MAJAESS.- LIMIT "MPI_FINALIZE" CALL 
C                               UNDER "MPI" MODE TO JUST THE 
C                               NORMAL TERMINATION CASE.
C     * JAN 07/05 - M.LAZARE. - ADD "COUPLED" TO CONDITIONAL
C     *                         DIRECTIVES ALONG WITH "MPI".
C     * JAN 24/04 - F.MAJAESS. PREVIOUS VERSION XIT.
C 
!     * Terminates a program by printing the program name and
!     * a line across the page followed by an exit code N, where: 
!     *           N >= 0 IS FOR A NORMAL END. THE LINE IS DASHED. 
!     *           NORMAL ENDS TERMINATE WITH   STOP.
! 
!     *           N < 0 IS FOR AN ABNORMAL END. THE LINE IS DOTTED.
!
!     * IF N IS LESS THAN -100 THE PROGRAM SIMPLY TERMINATES. In tears.
!     * Then it goes for the chocolate, the wine, and the fuzzy blanket.
!     * OTHERWISE IF N IS LESS THAN ZERO THE PROGRAM ABORTS.
!     * Cleans out the bank account and hits the road.
 
#if defined with_MPI_ || defined with_COUPLED_
      use mpi
#endif

      implicit none

! Input:
      character (len=*) :: name   !< In: name of routine that called xit
      integer           :: nerr   !< In: error code associated with the call

! Local, plus the inevitable common blocks:
      character (len=80) :: dash, star !< Local: decorative flourishes
      integer            :: lename     !< Local: length of character NAME

!     * Common block to hold the number of nodes and communicator.
      integer(4) :: ierr               !< Local: error code
      integer(4) :: iou, io5, io6      !< Local: unit numbers
      integer(4) :: mynode             !< Kinda not really local: node 0
      common /mpinfo/ mynode

#if defined with_MPI_ || defined with_COUPLED_
      integer(4) :: nnode, agcm_commwrld, my_cmplx_type, my_real_type
      integer(4) :: my_int_type, n4
      common /mpicomm/ nnode, agcm_commwrld, my_cmplx_type,
     &                 my_real_type, my_int_type
#endif

! Gonna request creative use of emojis here.
      data dash( 1:40)/'----------------------------------------'/
      data dash(41:80)/'----------------------------------------'/
      data star( 1:40)/'****************************************'/
      data star(41:80)/'****************************************'/

!---------------------------------------------------------------------
!     * In the normal termination case, avoid duplicate output
!     * and limit it only to node=0.

      if (mynode == 0 .or. (nerr < 0 .and. nerr >= -100) ) then
        lename = len_trim(name)
        if (lename < 1) lename = 1
  
        if(nerr >= 0) write(6,6010) dash(1:8), name(1:lename),
     &                           dash(1:51-lename), nerr
        if(nerr < 0) write(6,6010) star(1:8),name(1:lename),
     &                           star(1:51-lename), nerr
      endif

      if (mynode == 0) then
        io5 = 5
        io6 = 6
        print *, 'xit2.F: Closing data I/O units'
        do iou = 1, 100
         if (iou /= io5 .and. iou /= io6) close (iou)
        enddo
      endif
      call flush(6)
 
      if ( nerr >= 0 .or. nerr < -100 ) then

#if defined with_MPI_ || defined with_COUPLED_
        call system('sleep 3')
        print *, 'xit2.F: got to before mpi_finalize'
        call flush(6)
        call mpi_finalize(ierr)
        print *, 'xit2.F: got to after mpi_finalize'
        call flush(6)
#endif
        stop

      else
#if defined with_MPI_ || defined with_COUPLED_
        n4 = nerr
        call system('sleep 3')
        call mpi_abort(agcm_commwrld,n4,ierr)
#endif
        call abort
      endif

! ---------------------------------------------------------------------
 6010 format('0',a,'  END  ',a,1x,a,i4)

      end subroutine xit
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
