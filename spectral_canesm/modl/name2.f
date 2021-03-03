!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      subroutine name2 (nam, ic, integ)

!     * APR 17/15 - M.LAZARE/   NEW VERSION FOR GCM18+:
!     *             J.COLE/     - RENAME "INT" AS "INTEG"
!     *             F.MAJAESS.    TO AVOID CONFLICT WITH INTRINSIC
!     *                           OF SAME NAME. THIS IS A PURELY
!     *                           COSMETIC MODIFICATION SO THE SAME
!     *                           NAME IS KEPT.    
!     * AUG 25/06 - F.MAJAESS - NEW VERSION FOR GCM15F: 
!     *                         MAKE IT WORK IN 32-BITS MODE AS WELL.
!     * NOV 04/97 - M.HOLZER,R.HARVEY. PREVIOUS VERSION NAME.
!     *                                LIKE "NOM" EXCEPT WRITES OUT IN
!     *                                FORMAT "XM01". 
!     * APRIL 26/90 - J. DE GRANDPRE (U.Q.A.M.)
!
!     * Sousroutine qui définit le nom des champs associés aux différents
!     * traceurs en fonction du nombre de traceurs.
!     * Subroutine that establishes tracer names, based on the tracer number.
! -----------------------------------------------------------------------------
      implicit none

      integer :: integ, mynode, n1, n2, nam, nc4to8
      character (len=4) :: cnam   !< four-character variable name
      character (len=1) :: ic(2)  !< first two characters of cnam
!==================================================================
! PHYSICAL (ADJUSTABLE) PARAMETERS
!
! Define and document here any adjustable parameters.
! This should be variable described using the Doxygen format above as
! well as a description of its minimum/default/maximum.
!==================================================================

      n2 = integ / 10
      n1 = integ - n2*10
      if (integ > 99) call xit('name2',-1)
      if (ic(2) == ' ') ic(2) = '0'
      write(cnam,"(2a1,2i1)") ic, n2, n1
      nam = nc4to8(cnam)
!      if (mynode==0) write(6,*) "MARKER name2 cnam ", cnam

      return
      end subroutine name2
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
