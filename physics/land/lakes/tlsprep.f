!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine tlsprep(gcoeffs,gconsts,cphchs,tcsnow,hcpsno,iwater, &
                         zrsldm,zrsldh,zrslfm,zrslfh,zdslm,zdslh, &
                         zosclm,zosclh,zomlns,zoelns,zom,zoh, &
                         tvirta,tpota,crib,drags,cevap,ievap,isand, &
                         fls,zsnow,tsnow,rhosno,wsnow,zrefm,zrefh, &
                         zdiagm,zdiagh,ta,qa,va,izref,ilg,il1,il2,ig,jl)
  !
  !     * may 13/15 - d.verseghy. preparation for lake snow temperature
  !     *                         calculations (based on class
  !     *                         subroutines classt, tprep and tsprep).
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer :: izref !< Variable description\f$[units]\f$
  integer :: ilg !< Variable description\f$[units]\f$
  integer :: il1 !< Variable description\f$[units]\f$
  integer :: il2 !< Variable description\f$[units]\f$
  integer :: ig !< Variable description\f$[units]\f$
  integer :: jl !< Variable description\f$[units]\f$
  integer :: i !< Variable description\f$[units]\f$
  integer :: j !< Variable description\f$[units]\f$
  !
  !     * output arrays.
  !
  real, dimension(ilg) :: gcoeffs !< Variable description\f$[units]\f$
  real, dimension(ilg) :: gconsts !< Variable description\f$[units]\f$
  real, dimension(ilg) :: cphchs !< Variable description\f$[units]\f$
  real, dimension(ilg) :: tcsnow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zrsldm !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zrsldh !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zrslfm !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zrslfh !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zdslm !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zdslh !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zosclm !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zosclh !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zomlns !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zoelns !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zom !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zoh !< Variable description\f$[units]\f$
  real, dimension(ilg) :: tvirta !< Variable description\f$[units]\f$
  real, dimension(ilg) :: tpota !< Variable description\f$[units]\f$
  real, dimension(ilg) :: crib !< Variable description\f$[units]\f$
  real, dimension(ilg) :: drags !< Variable description\f$[units]\f$
  real, dimension(ilg) :: cevap !< Variable description\f$[units]\f$
  real, dimension(ilg) :: hcpsno !< Variable description\f$[units]\f$
  !
  integer, dimension(ilg) :: iwater !< Variable description\f$[units]\f$
  integer, dimension(ilg) :: ievap !< Variable description\f$[units]\f$
  integer, dimension(ilg,ig) :: isand !< Variable description\f$[units]\f$
  !
  !     * input arrays.
  !
  real, dimension(ilg) :: fls !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zsnow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: tsnow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: rhosno !< Variable description\f$[units]\f$
  real, dimension(ilg) :: wsnow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zrefm !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zrefh !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zdiagm !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zdiagh !< Variable description\f$[units]\f$
  real, dimension(ilg) :: ta !< Variable description\f$[units]\f$
  real, dimension(ilg) :: qa !< Variable description\f$[units]\f$
  real, dimension(ilg) :: va !< Variable description\f$[units]\f$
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
  !     * common block parameters.
  !
  real :: tcw
  real :: tcice
  real :: tcsand
  real :: tcclay
  real :: tcom
  real :: tcdrys
  real :: rhosol
  real :: rhoom
  real :: hcpw
  real :: hcpice
  real :: hcpsol
  real :: hcpom
  real :: hcpsnd
  real :: hcpcly
  real :: sphw
  real :: sphice
  real :: sphveg
  real :: sphair
  real :: rhow
  real :: rhoice
  real :: tcglac
  real :: clhmlt
  real :: clhvap
  real :: delta
  real :: cgrav
  real :: ckarm
  real :: cpd
  !
  common /class3/ tcw,tcice,tcsand,tcclay,tcom,tcdrys, &
                 rhosol,rhoom
  common /class4/ hcpw,hcpice,hcpsol,hcpom,hcpsnd,hcpcly, &
                 sphw,sphice,sphveg,sphair,rhow,rhoice, &
                 tcglac,clhmlt,clhvap
  common /phycon/ delta,cgrav,ckarm,cpd
  !-----------------------------------------------------------------------
  !     * calculations for snow-covered ground.
  !
  do i = il1,il2
    if (fls(i) > 0.) then
      zom(i) = 0.001
      zomlns(i) = log(zom(i))
      zoh(i) = 0.0003
      zoelns(i) = log(zoh(i))
      if (izref == 1) then
        zrsldm(i) = zrefm(i)
        zrsldh(i) = zrefh(i)
        zrslfm(i) = zrefm(i) - zom(i)
        zrslfh(i) = zrefh(i) - zom(i)
        zdslm(i) = zdiagm(i) - zom(i)
        zdslh(i) = zdiagh(i) - zom(i)
        tpota(i) = ta(i) + zrslfh(i) * cgrav/cpd
      else
        zrsldm(i) = zrefm(i) + zom(i)
        zrsldh(i) = zrefh(i) + zom(i)
        zrslfm(i) = zrefm(i)
        zrslfh(i) = zrefh(i)
        zdslm(i) = zdiagm(i)
        zdslh(i) = zdiagh(i)
        tpota(i) = ta(i)
      end if
      zosclm(i) = zom(i)/zrsldm(i)
      zosclh(i) = zoh(i)/zrsldh(i)
      tvirta(i) = tpota(i) * (1.0 + 0.61 * qa(i))
      crib(i) = - cgrav * zrsldm(i)/(tvirta(i) * va(i) ** 2)
      drags(i) = (ckarm/(log(zrsldm(i)) - zomlns(i))) ** 2
    end if
  end do ! loop 100
  !
  !     * thermal properties of snow.
  !
  do i = il1,il2
    if (zsnow(i) > 0.) then
      hcpsno(i) = hcpice * rhosno(i)/rhoice + hcpw * wsnow(i)/ &
                          (rhow * zsnow(i))
      !             tcsnow(i)=2.576e-6*rhosno(i)*rhosno(i)+0.074
      if (rhosno(i) < 156.0) then
        tcsnow(i) = 0.234e-3 * rhosno(i) + 0.023
      else
        tcsnow(i) = 3.233e-6 * rhosno(i) * rhosno(i) - 1.01e-3 * &
                              rhosno(i) + 0.138
      end if
    end if
  end do ! loop 200
  !
  !     * calculate coefficients.
  !
  do i = il1,il2
    if (fls(i) > 0.) then
      gcoeffs(i) = 3.0 * tcsnow(i)/zsnow(i)
      gconsts(i) = - 3.0 * tcsnow(i) * tsnow(i)/zsnow(i)
      cphchs(i) = clhvap + clhmlt
      iwater(i) = 2
    else
      iwater(i) = 1
    end if
    cevap(i) = 1.0
    ievap(i) = 1
    do j = 1,ig
      isand(i,j) = - 4
    end do ! loop 250
  end do ! loop 300
  !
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

