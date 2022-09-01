!> \file
!> \brief Open and close input FST file.
!!
!! @author Routine author name(s)
!
 subroutine open_close_fstfile(funit, fst_filename, mode)
   implicit none

   integer,          intent(inout) :: funit         !> File unit to open (if fst_filename is present) or close
   character(len=*), intent(in)    :: fst_filename  !> FST file to open or close
   character(len=1), intent(in)    :: mode          !> 'O' (open) or 'C' (close)

   integer :: ier
   integer, external :: fnom, fstouv, fstfrm, fclos

   if (mode(1:1) == 'O') then
    !.... Get an available unit number
      funit = 0

      ier = fnom(funit, trim(fst_filename), 'STD+RND+R/O', 0 )
      if (ier >= 0) then
         ier = fstouv(funit, 'RND' )
         if (ier<0) then
            write(6, *) 'GEM:FST_OPEN: fstouv ,', ier, &
                 'Error accessing ', trim(fst_filename)
            call xit('GEM:FST_OPEN:',-1)
         end if
      else
         write(6, *) 'GEM:FST_READ_FILE: fnom,', 'Error opening input file'
         call xit('GEM:FST_OPEN:',-1)
      end if

   else
      ! Close the opened fst file
      ier = fstfrm(funit)
      ier = fclos(funit)
   end if

   return
 end subroutine open_close_fstfile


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
