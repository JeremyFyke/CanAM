subroutine avgtndd(dadt,pgvb,pgcb,pgmb, &
                   kount,icfrq,iavgprd,iupdatp,nrmfld,ilga,leva)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     time-averaged tendencies for aerosol diagnostic sources/sinks.
  !     instantaneously calculated tendencies are averaged and saved.
  !     results are subsequently scaled to allow updates to pam tracers
  !     on a per-time-step basis.
  !
  !     history:
  !     --------
  !     * dec 29/2010 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  integer, intent(in) :: iavgprd
  integer, intent(in) :: icfrq
  integer, intent(in) :: ilga
  integer :: ind
  integer :: ioff
  integer, intent(in) :: iupdatp
  integer, intent(in) :: kount
  integer, intent(in) :: leva
  integer, intent(in) :: nrmfld
  integer :: nrmfldl
  !
  real, intent(inout), dimension(ilga,leva) :: dadt !<
  real, intent(inout), dimension(ilga,leva) :: pgvb !<
  real, intent(inout), dimension(ilga,leva,nrmfld) :: pgmb !<
  integer, intent(inout), dimension(ilga,leva,nrmfld) :: pgcb !<
  !
  real, dimension(ilga,leva) :: pgvm !<
  real, dimension(ilga,leva,nrmfld) :: pgmm !<
  integer, dimension(ilga,leva,nrmfld) :: pgcm !<
  !
  !-----------------------------------------------------------------------
  !
  if (mod(kount,icfrq) /= 0) then
    dadt = yna
  end if
  !
  !     * retrieve mean and accumulated result and counter from
  !     * previous time step.
  !
  pgvm = pgvb
  pgcm = pgcb
  pgmm = pgmb
  !
  !     * loop over all fields involved in calculation of running
  !     * mean results.
  !
  nrmfldl = ceiling(real(iavgprd)/real(iupdatp))
  do ind = 1,nrmfldl
    ioff = (kount + iavgprd - 1) - (ind - 1) * iupdatp
    if (ioff >= 1 .and. mod(ioff,iavgprd) == 0) then
      !
      !         * running mean tendencies.
      !
      where (pgcm(:,:,ind) > 0)
        pgvm(:,:) = pgmm(:,:,ind)/real(pgcm(:,:,ind))
      else where
        pgvm(:,:) = yna
      end where
      !
      !         * reset accumulated result and counter.
      !
      pgmm(:,:,ind) = 0.
      pgcm(:,:,ind) = 0
    end if
    !
    !       * accumulate instantaneous result and advance counter.
    !
    where (abs(dadt(:,:) - yna) > ytiny)
      pgmm(:,:,ind) = pgmm(:,:,ind) + dadt(:,:)
      pgcm(:,:,ind) = pgcm(:,:,ind) + 1
    end where
  end do
  !
  !     * save mean and accumulated results and counter.
  !
  pgvb = pgvm
  pgcb = pgcm
  pgmb = pgmm
  !
  !     * restore tendencies to mean values.
  !
  dadt = pgvm
  !
end subroutine avgtndd
