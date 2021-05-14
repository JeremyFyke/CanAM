!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine radlabt(lsw,llw,lswt,llwt,nbs,nbl,im)

  !     * jan 26/14 - m.lazare. new routine for gcm18.
  !
  !     * defines level index values for solar and longwave radiation.
  !
  implicit none

  integer, intent(in) :: nbs   !< Number of wavelength intervals for solar radiative transfer \f$[unitless]\f$
  integer, intent(in) :: nbl   !< Number of wavelength intervals for thermal radiative transfer \f$[unitless]\f$
  integer, intent(in) :: im !< Variable description\f$[units]\f$
  integer :: l
  integer :: m
  integer :: msw
  integer :: mlw

  integer, intent(inout), dimension(nbs) :: lsw !< Variable description\f$[units]\f$
  integer, intent(inout), dimension(nbl) :: llw !< Variable description\f$[units]\f$
  integer, intent(inout) :: lswt(im * nbs) !< Variable description\f$[units]\f$
  integer, intent(inout) :: llwt(im * nbl) !< Variable description\f$[units]\f$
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
  !-----------------------------------------------------------------------
  !     * non-tiled usual input/output.
  !
  do l = 1,nbs
    lsw(l) = l
  end do ! loop 10

  do l = 1,nbl
    llw(l) = l
  end do ! loop 20
  !
  !     * tiled input/output.
  !
  if (im == 1) then
    do l = 1,nbs
      lswt(l) = l
    end do ! loop 100

    do l = 1,nbl
      llwt(l) = l
    end do ! loop 200

  else

    msw = 0
    do l = 1,nbs
      do m = 1,im
        msw      = msw + 1
        lswt(msw) = 1000 * l + m
      end do
    end do ! loop 300
    !
    mlw = 0
    do l = 1,nbl
      do m = 1,im
        mlw      = mlw + 1
        llwt(mlw) = 1000 * l + m
      end do
    end do ! loop 400

  end if

  return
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
