subroutine pgrwthn (tmas,resm,frc,i0l,i0r,dp3l,dp3r, &
                    dp3s,pn0,drydn,ilga,leva,itrs,isec)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     particle growth from condensation of aerosol mass for passive
  !     aerosol species without change in species mass.
  !
  !     it is assumed that sections initially have the same size and that
  !     growth leads to a an equal or smaller width of each section.
  !     the subroutine treats growth in particle size space based on
  !     a lagrangian approach.
  !
  !     history:
  !     --------
  !     * feb 20/2005 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  use fpdef
  !
  implicit none
  real :: c0
  integer :: il
  integer :: is
  integer :: isi
  integer :: it
  integer, intent(in) :: itrs
  integer :: l
  !
  real(r8), intent(out), dimension(ilga,leva,isec,itrs) :: tmas !<
  real, intent(inout), dimension(ilga,leva,itrs) :: resm !<
  real, intent(in), dimension(ilga,leva,isec,itrs) :: frc !<
  real, intent(in), dimension(ilga,leva,isec) :: pn0 !<
  real, intent(in), dimension(ilga,leva,isec) :: drydn !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp3l !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp3r !<
  real(r8), intent(in), dimension(ilga,leva,isec) :: dp3s !<
  integer, intent(in) :: ilga !<
  integer, intent(in) :: leva !<
  integer, intent(in) :: isec !<
  integer, intent(in), dimension(ilga,leva,isec) :: i0l !<
  integer, intent(in), dimension(ilga,leva,isec) :: i0r !<
  !
  !-----------------------------------------------------------------------
  !     * initialization.
  !
  tmas = 0.
  !
  !-----------------------------------------------------------------------
  !     * calculate number and mass in each section.
  !
  do it = 1,itrs
    do isi = 1,isec
      do l = 1,leva
        do il = 1,ilga
          !
          !          * calculate contribution in each section from the left-hand
          !          * side part of the modified section.
          !
          is = i0l(il,l,isi)
          if (is >= 1 .and. is <= isec .and. pn0(il,l,isi) > ytiny &
              ) then
            !
            !            * mass size distribution from
            !            * m(phi(t))=f*(r(t=0))**3*n(phi(t=0))
            !
            c0 = pn0(il,l,isi) * drydn(il,l,isi) * frc(il,l,isi,it) * ycnst
            tmas(il,l,is,it) = tmas(il,l,is,it) + c0 * dp3l(il,l,isi)
          end if
          !
          !          * calculate contribution in each section from the right-hand
          !          * side part of the modified section.
          !
          is = i0r(il,l,isi)
          if (is >= 1 .and. is <= isec .and. pn0(il,l,isi) > ytiny &
              .and. i0l(il,l,isi) /= is) then
            !
            !            * mass size distribution from
            !            * m(phi(t))=f*(r(t=0))**3*n(phi(t=0))
            !
            c0 = pn0(il,l,isi) * drydn(il,l,isi) * frc(il,l,isi,it) * ycnst
            tmas(il,l,is,it) = tmas(il,l,is,it) + c0 * dp3r(il,l,isi)
          end if
        end do
      end do
    end do
    !
    !-----------------------------------------------------------------------
    !       * residuum due to particles growing to sizes larger than
    !       * the spectrum cutoff.
    !
    do isi = 1,isec
      do l = 1,leva
        do il = 1,ilga
          if ( (i0r(il,l,isi) == (isec + 1) .or. i0l(il,l,isi) == 0) &
              .and. pn0(il,l,isi) > ytiny) then
            !
            !            * mass size distribution from
            !            * m(phi(t))=f*(r(t=0))**3*n(phi(t=0))
            !
            c0 = pn0(il,l,isi) * drydn(il,l,isi) * frc(il,l,isi,it) * ycnst
            resm(il,l,it) = resm(il,l,it) + c0 * dp3s(il,l,isi)
          end if
        end do
      end do
    end do
  end do
  !
end subroutine pgrwthn
