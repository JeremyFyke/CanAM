!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine trigpak(ilslpak,jlpak,wjpak,radjpak,dlonpak,latupak, &
                         latdpak,wl,radl,radbu,radbd,ilat,lonsl,ijpak)
  !
  !     * mar 22/19 - j. cole   add code to compute boundaries.
  !     * apr 10/03 - m.lazare. new version which creates fully 2-d
  !     *                       trig fields in new chained s-n pairs,
  !     *                       from zonal values.
  !
  !     * gets pak fields of selected trig fields from zonal values.
  !
  implicit none
  integer :: i
  integer :: icoord
  integer, intent(inout) :: ijpak
  integer, intent(inout) :: ilat
  integer :: ilev
  integer :: ilg
  integer :: j
  integer :: jend
  integer :: jne
  integer :: jnp
  integer :: jq
  integer :: jse
  integer :: jsp
  integer :: jstart
  integer :: lay
  integer :: levs
  integer, intent(inout) :: lonsl
  integer :: lrlmt
  integer :: moist
  integer :: ni
  integer :: nlat
  integer :: nlath
  integer :: nlatq
  real :: ptoit
  !
  !     * output pak fields.
  !
  real*8, intent(inout) , dimension(ijpak) :: wjpak !< Variable description\f$[units]\f$
  real*8, intent(inout) , dimension(ijpak) :: radjpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: dlonpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: ilslpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: jlpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: latupak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: latdpak !< Variable description\f$[units]\f$
  !
  !     * input zonal arrays.
  !
  real*8, intent(in) , dimension(ilat) :: wl !< Variable description\f$[units]\f$
  real*8, intent(in) , dimension(ilat) :: radl !< Variable description\f$[units]\f$
  real*8, intent(in) , dimension(ilat) :: radbu !< Variable description\f$[units]\f$
  real*8, intent(in) , dimension(ilat) :: radbd !< Variable description\f$[units]\f$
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
  integer*4 :: mynode !<
  !
  common /sizes/  ilg,nlat,ilev,levs,lrlmt,icoord,lay,ptoit,moist
  common /mpinfo/ mynode
  !---------------------------------------------------------------------
  !     * mpi hook.
  !
  jstart=mynode*ilat+1
  jend  =mynode*ilat+ilat
  !
  !     * first calculate "TRUE" latitude index array.
  !
  if (mod(nlat,4)/=0)          call xit('TRIGPAK',-1)
  nlath=nlat/2
  nlatq=nlat/4
  ni=0
  j=0
  do jq=1,nlatq
    !
    jsp = jq
    j=j+1
    if (j>=jstart .and. j<=jend) then
      do i=1,lonsl
        ni=ni+1
        jlpak(ni)=real(jsp)
      end do
    end if
    !
    jnp = nlat-jq+1
    j=j+1
    if (j>=jstart .and. j<=jend) then
      do i=1,lonsl
        ni=ni+1
        jlpak(ni)=real(jnp)
      end do
    end if
    !
    jse = nlath-jq+1
    j=j+1
    if (j>=jstart .and. j<=jend) then
      do i=1,lonsl
        ni=ni+1
        jlpak(ni)=real(jse)
      end do
    end if
    !
    jne = nlath+jq
    j=j+1
    if (j>=jstart .and. j<=jend) then
      do i=1,lonsl
        ni=ni+1
        jlpak(ni)=real(jne)
      end do
    end if
  end do
  !
  !     * now the remaining arrays.
  !
  ni=0
  do j=1,ilat
    do i=1,lonsl
      ni=ni+1
      radjpak(ni) = radl (j)
      wjpak  (ni) = wl   (j)
      ilslpak(ni) = real(i)
      dlonpak(ni) = 360.*((ilslpak(ni)-1.)/real(lonsl))
      latupak(ni) = radbu(j)
      latdpak(ni) = radbd(j)
    end do
  end do
  !---------------------------------------------------------------------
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
