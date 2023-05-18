!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getranoz(ozpak,ozpal,name,lo,levoz,nlon,nlat, &
                    incd,irefyr,kount,ijpak,nuan)
  !
  !     * april 17, 2015 - m.lazare.     cosmetic revision (same name kept)
  !     *                                to have "keeptim" common block
  !     *                                definition line in upper case,
  !     *                                so that "myrssti" does not conflict
  !     *                                with the cpp directive (compiler
  !     *                                warnings generated).
  !     * mike lazare - jul 31,2009. new routine for gcm15i to read in
  !     *                            transient ozone. based on routine
  !     *                            getch developed by knut.
  !
  use msizes, only: ilat
  implicit none
  integer, intent(in) :: ijpak
  integer, intent(in) :: incd
  integer, intent(in) :: irefyr
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: levoz  !< Number of vertical layers for ozone input data (other than chemistry) \f$[unitless]\f$
  integer, intent(in) :: name
  integer, intent(in) :: nlat
  integer, intent(in) :: nlon
  integer, intent(in) :: nuan
  !
  !     * surface emissions/concentrations.
  !
  real, intent(inout), dimension(ijpak,levoz) :: ozpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak,levoz) :: ozpal !< Variable description\f$[units]\f$
  !
  !     * integer :: level index array for ozone.
  !
  integer, intent(in), dimension(levoz) :: lo !< Variable description\f$[units]\f$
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

  !--- mynode used to control i/o to stdout
  integer*4 :: mynode
  common /mpinfo/ mynode

  !--- local
  integer :: ib2p
  integer :: ib2n
  integer :: ijpakx
  integer :: ll
  integer, external :: nc4to8
  real :: w1
  real :: w2
  real, dimension((nlon - 1) * ilat) :: array1d

  !----------------------------------------------------------------------
  !
  if (mynode == 0) then
    write(6, * )'    GETRANOZ: NEW OZONE REQUIRED'
  end if

  ijpakx = (nlon - 1) * ilat

  call transients_io_params(irefyr, 0, ib2n, ib2p, w1, w2, "GETRANOZ", .false.)

  !
  !     * get new boundary fields for next mid-month day.
  !
  if (incd == 0) then
    !
    !       * model is stationary.
    !
    if (kount == 0) then
      !
      !         * start-up time. read-in fields for average of month.
      !         * initialize target fields as well, although not used.
      !
      rewind nuan
      do ll = 1,levoz
        call getggbx(array1d, name, nuan, nlon, nlat, ib2n, lo(ll))
        ozpak(1:ijpakx, ll) = array1d(1:ijpakx)
      end do
      !
      do ll = 1,levoz
        ozpal(1:ijpakx, ll) = ozpak(1:ijpakx, ll)
      end do

    end if
    !
  else
    !
    !       * the model is moving.
    !
    if (kount == 0) then
      !
      !         * start-up time. get fields for previous and target mid-month days.
      !
      rewind nuan
      do ll = 1,levoz
        call getggbx(array1d, name, nuan, nlon, nlat, ib2p, lo(ll))
        ozpak(1:ijpakx, ll) = array1d(1:ijpakx)
      end do
      !
      !--- get field for next mid-month day
      rewind nuan
      do ll = 1,levoz
        call getggbx(array1d, name, nuan, nlon, nlat, ib2n, lo(ll))
        ozpal(1:ijpakx, ll) = array1d(1:ijpakx)
      end do
      !
      !
      ijpakx = (nlon - 1) * ilat
      do ll = 1,levoz
         ozpak(1:ijpakx,ll) = w1 * ozpal(1:ijpakx,ll) + w2 * ozpak(1:ijpakx,ll)
      end do
    else
      !
      !         * this is in the middle of a run.
      !
      !--- get field for next mid-month day
      rewind nuan
      do ll = 1,levoz
        call getggbx(array1d, name, nuan, nlon, nlat, ib2n, lo(ll))
        ozpal(1:ijpakx, ll) = array1d(1:ijpakx)
      end do
    end if
  end if
  !
  return
end subroutine getranoz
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
