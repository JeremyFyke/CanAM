!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine ctem_mpi_putfld(ggfld,ggpak,ilg1,ilat,nlat,gll)
  !
  !     * oct 18/2015 - m.lazare.   new version for gcm19:
  !     *                           puts individual node fields ggpak
  !     *                           into full grid of ggfld.
  !     *                           this is based on "mpi_putggb2"
  !     *                           except that no write is done.
  !
  !     * puts individual node fields ggpak into full grid of ggfld.
  !
  implicit none
  integer :: i
  integer :: ij
  integer, intent(in) :: ilat
  integer :: ilg
  integer, intent(in) :: ilg1
  integer :: ioff
  integer :: j
  integer, intent(in) :: nlat
  include 'mpif.h'

#include "coupling_h.h"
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

  real, intent(inout) :: ggpak(ilat*(ilg1-1)) !< Variable description\f$[units]\f$
  real, intent(in) :: ggfld(ilg1*nlat) !< Variable description\f$[units]\f$

  real, intent(inout), target  :: gll(ilg1*ilat) !< Variable description\f$[units]\f$
  !     real, target  :: xpak(nlat*ilg1)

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
  !     * hard code "XPAK" dimension due to problem with "NANS" initialization
  !     * UNDER AIX. IT'S SET TO HANDLE UP TO 641X320 (T213 GRID).

  real, target  , dimension(205120) :: xpak !<
  real, pointer , dimension(:) :: gbuf !<

  integer*4 :: sz !<
  integer*4 :: master !<
  !---------------------------------------------------------------------
  if (ilg1*nlat>205120) call           xit('CTEM_MPI_GETFLD',-1)
  master = 0
  sz     = ilat*ilg1
  !
  !     * store values of ggpak into gll, adding cyclic longitude.
  !
  ilg=ilg1-1
  do j=1,ilat
    ij   = (j-1)*ilg1
    ioff = (j-1)*ilg
    do i=1,ilg
      gll(ij+i)=ggpak(ioff+i)
    end do ! loop 200
    gll(ij+ilg1)=gll(ij+1)
  end do ! loop 210
  !
  !     * gather gll into gbuf (=>xbuf) from all nbr nodes.
  !
  if (nnode  > 1) then
    gbuf => xpak(1:ilg1*nlat)
    call wrap_gather(gll   , sz,            my_real_type, &
                         gbuf  , sz,            my_real_type, &
                         master, agcm_commwrld, ierr)
  else
    gbuf => gll
  end if
  !
  if (mynode == 0) then
    call cgtorg(ggfld,gbuf,ilg1,nlat)
  end if

  return
  !---------------------------------------------------------------------
  ! 6010 FORMAT(' ',71X,A4,I6,2X,A4,5I5,'  TO FILE',I3)
end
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
