!> \file
!>\brief Compute parameters related to cloud overlap needed for radiative transfer
!!
!! @author Jiangnan Li
!
subroutine cldifm5(cldmin, cldmax, cld, a1, ncd, ncu, nblk, nct, &
                   ncum, ncdm, levc, cut, maxc, &
                   il1, il2, ilg, lay, lev)
  !
  !     * dec 05/07 - k.vonsalzen/ new version for gcm15g:
  !     *             m.lazare.    - calculation of "anu" moved out to
  !     *                            physics driver.
  !     * jan 13/07 - k.vonsalzen/ previous version cldifm4 for gcm15f.
  !     *             m.lazare.
  !
  implicit none
  real :: alf
  real, intent(in) :: cut
  integer :: i
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: k
  integer :: km1
  integer :: l
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: lev  !< Level of the highest cloud level over longitude loop \f$[1]\f$
  integer :: lp1
  integer, intent(inout) :: maxc
  real :: x
  real :: y
  real :: z
  !
  real, intent(inout), dimension(ilg,lay) :: cldmin !< Minimum cloud fraction for each cloud block \f$[1]\f$
  real, intent(inout), dimension(ilg,lay) :: cldmax !< Maximum cloud fraction for each cloud block \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: cld !< Cloud layer fraction \f$[1]\f$
  real, intent(inout), dimension(ilg,10) :: a1 !< Parameters for cloud overlap \f$[1]\f$
  !
  integer, intent(inout), dimension(ilg,lay) :: ncd !< Maximum number ncd in longitude loop \f$[1]\f$
  integer, intent(inout), dimension(ilg,lay) :: ncu !< Maximum number ncu in longitude loop \f$[1]\f$
  integer, intent(inout), dimension(ilg,lay) :: nblk   !< Number of cloud blocks accounted from the surface \f$[1]\f$
  integer, intent(inout), dimension(ilg) :: nct !< Level of the highest cloud level at local column \f$[1]\f$
  integer, intent(inout), dimension(lay) :: ncum !< Maximum number ncu in longitude loop \f$[1]\f$
  integer, intent(inout), dimension(lay) :: ncdm !< Maximum number ncd in longitude loop \f$[1]\f$
  integer, intent(inout), dimension(ilg,lay) :: levc   !< Level of the highest cloud level over longitude loop \f$[1]\f$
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
  !     * internal work arrasy.
  !
  integer, dimension(ilg) :: intg1
  integer, dimension(ilg) :: intg2
  parameter (alf = - 3.e-05)
  !
  !----------------------------------------------------------------------c
  !     this subroutine determines the info for cloud and level info     c
  !     for gaseous calculation                                          c
  !----------------------------------------------------------------------c
  !
  do i = il1, il2
    intg1(i)                =  0
    intg2(i)                =  0
    nct(i)                  =  lev
  end do ! loop 10
  !
  !----------------------------------------------------------------------c
  !     determine the highest cloud location. nct is the upper level of  c
  !     the highest cloud,                                               c
  !----------------------------------------------------------------------c
  !
  maxc = lev
  !
  do k = 1, lay
    km1 = k - 1
    do i = il1, il2
      !
      !----------------------------------------------------------------------c
      !     cldmax the maximum cloud fraction for each cloud block.          c
      !     cldmin the minimum cloud fraction for each cloud block.          c
      !----------------------------------------------------------------------c
      !
      if (cld(i,k) < cut) then
        cldmax(i,k)         =  0.0
      else
        if (k == 1) then
          cldmax(i,k)       =  cld(i,k)
        else
          cldmax(i,k)       =  max (cldmax(i,km1), cld(i,k))
        end if
        !
        intg2(i)            =  intg2(i) + 1
        if (intg2(i) == 1) nct(i) = k
      end if
      !
    end do ! loop 20
  end do ! loop 25
  !
  do i = il1, il2
    maxc                    =  min (nct(i), maxc)
    levc(i,1)               =  0
    levc(i,2)               =  0
    a1(i,1)                 =  0.
    a1(i,2)                 =  0.
    a1(i,3)                 =  0.
  end do ! loop 40
  !
  !----------------------------------------------------------------------c
  !     determine the layer order for each cloud block through down and  c
  !     up paths, ncd and ncu.                                           c
  !     determine the total cloud fractions looking from top and surface c
  !     for one cloud block (a cloud occupy several layers, choose the   c
  !     minimum value of nu for the block.                               c
  !     nct is the top level number for the highest cloud                c
  !----------------------------------------------------------------------c
  !
  do k = 2, lev
    km1 = k - 1
    l = lev - k + 1
    lp1 = l + 1
    do i = il1, il2
      if (cld(i,km1) < cut) then
        levc(i,1)           =  0
        ncd(i,km1)          =  0
      else
        levc(i,1)           =  levc(i,1) + 1
        ncd(i,km1)          =  levc(i,1)
      end if
      !
      if (cld(i,l) >= cut .and. l < lay) then
        cldmax(i,l)         =  max (cldmax(i,lp1), cldmax(i,l))
      end if
    end do ! loop 60
  end do ! loop 65
  !
  do l = lay, 1, - 1
    lp1 = l + 1
    do i = il1, il2
      if (cld(i,l) < cut) then
        levc(i,2)           =  0
        ncu(i,l)            =  0
        nblk(i,l)           =  0
        cldmin(i,l)         =  1.
      else
        levc(i,2)           =  levc(i,2) + 1
        ncu(i,l)            =  levc(i,2)
        if (ncu(i,l) == 1) then
          intg1(i)          =  intg1(i) + 1
          nblk(i,l)         =  intg1(i)
          if (nblk(i,l) > 3)  nblk(i,l) =  3
          if (nblk(i,l) == 1)  a1(i,1)   =  cldmax(i,l)
          if (nblk(i,l) == 2)  a1(i,2)   =  cldmax(i,l)
          if (nblk(i,l) == 3)  a1(i,3)   = &
              max (a1(i,3), cldmax(i,l))
        else
          nblk(i,l)         =  nblk(i,lp1)
        end if
        !
        if (ncu(i,l) == 1) then
          cldmin(i,l)       =  cld(i,l)
        else
          cldmin(i,l)       =  min (cldmin(i,lp1), cld(i,l))
        end if
      end if
    end do ! loop 70
  end do ! loop 75
  !
  do i = il1, il2
    x                       =  a1(i,3) * (1.0 - a1(i,1)) * &
                              (1.0 - a1(i,2))
    a1(i,4)                 =  a1(i,1) * a1(i,2)
    a1(i,1)                 =  a1(i,1) * (1.0 - a1(i,2))
    if (a1(i,3) >= x + a1(i,2)) then
      y                     =  a1(i,2)
      z                     =  a1(i,3) - x - a1(i,2)
    else
      y                     =  a1(i,3) - x
      z                     =  0.
    end if
    !
    if (a1(i,3) >= x + a1(i,1)) then
      a1(i,6)               =  a1(i,1)
      a1(i,5)               =  a1(i,3) - x - a1(i,6)
    else
      a1(i,6)               =  a1(i,3) - x
      a1(i,5)               =  0.
    end if
    a1(i,3)                 =  x
    a1(i,5)                 =  0.5 * (a1(i,5) + y)
    a1(i,6)                 =  0.5 * (a1(i,6) + z)
  end do ! loop 80
  !
  !----------------------------------------------------------------------c
  !     determine the maximum portion in a cloud block                   c
  !     determine the maximum number for ncd and ncu, for iteration in   c
  !     longwave                                                         c
  !----------------------------------------------------------------------c
  !
  do k = 1, lay
    km1 = k - 1
    ncum(k)                 =  0
    ncdm(k)                 =  0
    do i = il1, il2
      if (ncd(i,k) > 1) then
        cldmin(i,k)         =  min (cldmin(i,km1), cldmin(i,k))
      end if
      !
      ncum(k)               =  max (ncu(i,k), ncum(k))
      ncdm(k)               =  max (ncd(i,k), ncdm(k))
    end do ! loop 100
  end do ! loop 105
  !
  return
end
!> \file
!> Determing the cloud overlap information, this code is is used for 
!! the system of three cloud blocks, representing high, middle and
!! low clouds. The maximum/minimum cloud fractions, the layer number 
!! in a cloud block are calculated. For cloud overlap, we used the
!! maximum overlap scheme by solving the cloud mutual relation
!! between four sub-columns, the physics is shown in \cite Li2005.
!!\n
!! When switched to McICA, most of the cloud info are not used
!! anymore.     