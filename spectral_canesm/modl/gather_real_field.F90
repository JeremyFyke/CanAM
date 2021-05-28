!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine gather_real_field(infieldpak,ilg1,ilat, & ! input
                                   outfieldpak) ! output

  ! subroutine based on putggb3 to gather up the variable

  implicit none

  !
  ! input data
  !

  integer, intent(in) :: ilg1 !< Variable description\f$[units]\f$
  integer, intent(in) :: ilat !< Variable description\f$[units]\f$

  real, intent(in) :: infieldpak(ilat*(ilg1-1)) !< Variable description\f$[units]\f$

  !
  ! output data
  !

  real, intent(inout), dimension(205120) :: outfieldpak !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================


  !
  ! local data
  !

  integer :: i !<
  integer :: ioff !<
  integer :: ilg !<
  integer :: j !<
  integer :: ij !<
  integer :: maxx !<

  real :: ptoit !<
  real :: moist !<
  integer :: lonsl !<
  integer :: nlat !<
  integer :: ilev !<
  integer :: levs !<
  integer :: lrlmt !<
  integer :: icoord !<
  integer :: lay !<
  integer :: ipio_loc !<

  common /sizes/  lonsl,nlat,ilev,levs,lrlmt,icoord,lay,ptoit,moist

  integer*4 :: mynode !<
  common /mpinfo/ mynode

  !     * common block to hold the number of nodes and communicator.

  integer*4 :: nnode !<
  integer*4 :: agcm_commwrld !<
  integer*4 :: my_cmplx_type !<
  integer*4 :: my_real_type !<
  integer*4 :: my_int_type !<
  common /mpicomm/ nnode, agcm_commwrld, my_cmplx_type,my_real_type, &
                  my_int_type

  real, target  :: gll(ilg1*ilat) !<

  !     * hard code "XPAK" dimension due to problem with "NANS" initialization
  !     * UNDER AIX. IT'S SET TO HANDLE UP TO 641X320 (T213 GRID).

  real, target  , dimension(205120) :: xpak !<
  real, pointer , dimension(:) :: gbuf !<

  integer*4 :: sz !<
  integer*4 :: master !<
  integer*4 :: ierr !<
  !
  !     * common block to hold switch for doing parallel i/o or not.
  !
  integer :: ipio !<
  common /ipario/ ipio
  !
  !     * common block to hold logical :: switch for rcm.
  !
  logical :: lrcm !<
  common /model/  lrcm

  !     * icom is a shared i/o area. it must be large enough
  !     * for an 8 word label followed by a packed gaussian grid.
  !
  integer :: ibuf !<
  integer :: idat !<
  common /icom/ ibuf(8),idat(1)

  !---------------------------------------------------------------------
  if (ilg1*nlat>205120)            call xit('GATHER_REAL',-1)

  !     * store values of ggpak into gll, adding cyclic longitude.
  !     * note that this is not done for the rcm !
  !
  ilg=ilg1-1
  if (.not.lrcm) then
    do j=1,ilat
      ij   = (j-1)*ilg1
      ioff = (j-1)*ilg
      do i=1,ilg
        gll(ij+i)=infieldpak(ioff+i)
      end do ! loop 200
      gll(ij+ilg1)=gll(ij+1)
    end do ! loop 210
  end if

  !     * for this routine we always need the "SERIAL" i/o.
  ipio_loc=0
  if (nnode>1 .and. ipio_loc==0) then
    !
    !       * abort if trying to run the rcm with mpi - not supported.
    !
    if (lrcm)      call xit('GATHER_REAL',-2)
    !
    !       * gather gll into gbuf (=>xbuf) from all nbr nodes.
    !
    master = 0
    sz     = ilat*ilg1
    gbuf => xpak(1:ilg1*nlat)
    call wrap_gather(gll   , sz,            my_real_type, &
                         gbuf  , sz,            my_real_type, &
                         master, agcm_commwrld, ierr)
    !
    outfieldpak(1:ilg1*nlat) = gbuf(1:ilg1*nlat)
  else

    if (lrcm) then
      maxx=ilg*ilat
      outfieldpak(1:maxx) = infieldpak(1:maxx)
    else
      maxx=ilg1*ilat
      outfieldpak(1:maxx) = gll(1:maxx)
    end if

  end if
  return
end subroutine gather_real_field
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
