!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine xtewfp(xemis,ebwarow,eowarow,eswarow,dshj,pressg,zf, &
                  doc, dbc, dsu, psuef, &
                  levwf, ntrac, ztmst, ilev, il1, il2, ilg, iso2)
  !
  implicit none
  real :: a
  real :: asq
  real :: cpres
  real :: cpresv
  real :: dul
  real :: fact
  real :: grav
  integer :: il
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: iso2  !< Tracer index for sulfur dioxide \f$[unitless]\f$
  integer :: jt
  integer :: k
  integer :: l
  integer, intent(in) :: levwf      !< Number of vertical layers for wildfire emissions input data \f$[unitless]\f$
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  real :: pom2oc
  real, intent(in) :: psuef
  real :: rgas
  real :: rgasv
  real :: rgoasq
  real :: rgocp
  real :: rlh
  real :: ruh
  real :: tw
  real :: wgt
  real :: ww
  real, intent(in) :: ztmst
  !
  !     * input fields
  !
  real, intent(in), dimension(ilg,levwf) :: ebwarow
  real, intent(in), dimension(ilg,levwf) :: eowarow
  real, intent(in), dimension(ilg,levwf) :: eswarow
  !
  !     * i/o fields.
  !
  real, intent(in), dimension(ilg,ilev) :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in), dimension(ilg) :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg,ilev) :: zf !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xemis !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: doc !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: dbc !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: dsu !< Variable description\f$[units]\f$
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
  !     * internal work fields.
  !
  real  , dimension(ilg,levwf)  :: eowa
  real  ,  dimension(ilg) :: t_ebwa
  real  ,  dimension(ilg) :: t_bwa
  real  ,  dimension(ilg) :: t_eowa
  real  ,  dimension(ilg) :: t_owa
  real  ,  dimension(ilg) :: t_eswa
  real  ,  dimension(ilg) :: t_swa
  integer, dimension(ilg) :: lso2
  integer, dimension(ilg) :: hso2
  real, parameter :: wso2 = 64.059
  real, parameter :: wh2so4 = 98.073
  real, parameter :: wnh3 = 17.030
  real, parameter :: wamsul = wh2so4 + 2. * wnh3
  real, parameter :: wrat = wamsul/wso2
  !
  common /params/ ww,     tw,    a,     asq,  grav, rgas,  rgocp, &
                 rgoasq, cpres, rgasv, cpresv
  !
  !     * local array...
  !
  real, dimension(6) :: zref
  !
  !     * height levels of input field used for interpolation.
  !
  data zref /100., 500., 1000., 2000., 3000., 6000./
  !----------------------------------------------------------------------
  pom2oc = 1.4
  do k = 1,levwf
    do il = il1,il2
      eowa(il,k) = eowarow(il,k)/pom2oc
    end do
  end do
  !
  ! * for diagnostic purpose: to make sure the total emissions
  !        after interpolation are same as before.
  ! * t_e*wa: total from values before interpolation
  ! * t_*wa:  total from values after  interpolation
  !
  do il = il1, il2
    t_ebwa(il) = 0.
    t_eowa(il) = 0.
    t_eswa(il) = 0.
    t_bwa (il) = 0.
    t_owa (il) = 0.
    t_swa (il) = 0.
  end do ! loop 90
  !
  do k = 1, levwf

    ruh = zref(k)
    if (k == 1) then
      rlh = 0.
    else
      rlh = zref(k - 1)
    end if
    dul = ruh - rlh
    !
    !     * determine layer corresponding to so2 emissions.
    !
    do il = il1, il2
      lso2(il) = 0
      hso2(il) = 0
    end do ! loop 100

    do l = ilev, 1, - 1
      do il = il1, il2
        if (zf(il,l) <= rlh)   lso2(il) = l
        if (zf(il,l) <= ruh)   hso2(il) = l
        if (rlh <= 0.)           lso2(il) = ilev
      end do
    end do ! loop 105
    !
    !   * ebwa
    !
    do il = il1, il2
      t_ebwa(il) = t_ebwa(il) + ebwarow(il,k)
      t_eowa(il) = t_eowa(il) + eowa(il,k)
      t_eswa(il) = t_eswa(il) + eswarow(il,k)
    end do ! loop 108
    !
    do l = 1, ilev
      do il = il1, il2
        fact                   = ztmst * grav/(dshj(il,l) * pressg(il))
        if (l == lso2(il) .and. l == hso2(il) ) then
          wgt = 1.
        else if (l == hso2(il) ) then
          wgt = ( ruh - zf(il,l) )/dul
        else if (l > hso2(il) .and. l < lso2(l) ) then
          wgt = (zf(il,l - 1) - zf(il,l))/dul
        else if (l == lso2(il) ) then
          wgt = ( zf(il,l - 1) - rlh)/dul
        else
          wgt = 0.
        end if
        t_bwa(il) = t_bwa(il) + wgt * ebwarow(il,k)
        dbc(il,l) = dbc(il,l) + wgt * ebwarow(il,k) * fact/ztmst
      end do
    end do ! loop 110
    !
    !   * eowa
    !
    do l = 1, ilev
      do il = il1, il2
        fact                 = ztmst * grav/(dshj(il,l) * pressg(il))
        if (l == lso2(il) .and. l == hso2(il) ) then
          wgt = 1.
        else if (l == hso2(il) ) then
          wgt = ( ruh - zf(il,l) )/dul
        else if (l > hso2(il) .and. l < lso2(l) ) then
          wgt = (zf(il,l - 1) - zf(il,l))/dul
        else if (l == lso2(il) ) then
          wgt = ( zf(il,l - 1) - rlh)/dul
        else
          wgt = 0.
        end if
        t_owa(il) = t_owa(il) + wgt * eowa(il,k)
        doc(il,l) = doc(il,l) + wgt * eowa(il,k) * fact/ztmst/pom2oc
      end do
    end do ! loop 120
    !
    !   * eswa
    !
    jt = iso2
    !
    do l = 1, ilev
      do il = il1, il2
        fact                 = ztmst * grav/(dshj(il,l) * pressg(il))
        if (l == lso2(il) .and. l == hso2(il) ) then
          wgt = 1.
        else if (l == hso2(il) ) then
          wgt = ( ruh - zf(il,l) )/dul
        else if (l > hso2(il) .and. l < lso2(l) ) then
          wgt = (zf(il,l - 1) - zf(il,l))/dul
        else if (l == lso2(il) ) then
          wgt = ( zf(il,l - 1) - rlh)/dul
        else
          wgt = 0.
        end if
        t_swa(il) = t_swa(il) + wgt * eswarow(il,k)
        xemis(il,l,jt) = xemis(il,l,jt) + wgt * eswarow(il,k) * fact &
                         * 32.064/64.059 * (1. - psuef)
        dsu(il,l) = dsu(il,l) + wgt * eswarow(il,k) * fact * wrat * psuef/ztmst
      end do
    end do ! loop 130
  end do ! loop 180
  !
  !   --------------------------------------------------------------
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
