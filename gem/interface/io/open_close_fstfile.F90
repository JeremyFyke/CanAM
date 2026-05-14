!> \file
!> \brief Open and close input FST file.
!!
!! @author Routine author name(s)
!
 module canam_phys_fst_io
   use agcm_types_mod, only : phys_options
   use comopen,        only : nualb, nughg, nusv, nusno, nuxsfx

   public  :: open_phys_inputfiles
   public  :: close_phys_inputfiles
   private :: open_fstfile

   contains

   subroutine open_phys_inputfiles(inputdir)
    implicit none

    character(len=*), intent(in) :: inputdir  !> Input file(s) directory

    integer :: iun
    character(len=512) :: fstfile

    fstfile = trim(inputdir) // '/MODEL_INPUT/albtab.fst'
    call open_fstfile(iun, fstfile)
    nualb = iun
    nughg = iun
    nusno = iun

    if (phys_options%with_solvar) then
       fstfile = trim(inputdir) // '/MODEL_INPUT/varsolar.fst'
       call open_fstfile(iun, fstfile)
       nusv = iun
    end if

    if (.not. phys_options%specified_co2) then
       fstfile = trim(inputdir) // '/ANALYSIS'
       call open_fstfile(iun, fstfile)
       nuxsfx = iun
    end if

    return
   end subroutine open_phys_inputfiles


   subroutine open_fstfile(funit, fst_filename)
    implicit none

    character(len=*), intent(in)  :: fst_filename  !> Path to FST file to open
    integer,          intent(out) :: funit

    integer :: ier
    integer, external :: fnom, fstouv

    funit = 0
    ier = fnom(funit, trim(fst_filename), 'STD+RND+R/O', 0 )
    if (ier >= 0) then
       ier = fstouv(funit, 'RND' )
       if (ier < 0) then
          write(6, *) 'GEM:FST_OPEN: fstouv ,', ier, &
                      'Error accessing ', trim(fst_filename)
          call xit('GEM:FST_OPEN:',-1)
       end if
    else
       write(6, *) 'GEM:FST_READ_FILE: fnom,', 'Error opening input file'
       call xit('GEM:FST_OPEN:', -1)
    end if

    return
   end subroutine open_fstfile

   subroutine close_phys_inputfiles()
    implicit none

    integer :: ier
    integer, external :: fstfrm, fclos

    ! Close the opened fst file
    ier = fstfrm(nualb)
    ier = fclos(nualb)

    if (phys_options%with_solvar) then
       ier = fstfrm(nusv)
       ier = fclos(nusv)
    end if

    if (.not. phys_options%specified_co2) then
       ier = fstfrm(nuxsfx)
       ier = fclos(nuxsfx)
    end if

    return
   end subroutine close_phys_inputfiles

 end module canam_phys_fst_io
