subroutine avgtndg(scf,dgdt,sgpr,pgvb,pgcb,pgmb,gcnc,dt, &
                   kount,icfrq,iavgprd,iupdatp,nrmfld,ilga,leva)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     time-averaged tendencies for aerosol uptake of gas-phase species.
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
  real, intent(in) :: dt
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
  real, intent(inout), dimension(ilga,leva) :: scf !<
  real, intent(inout), dimension(ilga,leva) :: dgdt !<
  real, intent(inout), dimension(ilga,leva) :: pgvb !<
  real, intent(inout), dimension(ilga,leva,nrmfld) :: pgmb !<
  real, intent(in), dimension(ilga,leva) :: sgpr !<
  real, intent(in), dimension(ilga,leva) :: gcnc !<
  integer, intent(inout), dimension(ilga,leva,nrmfld) :: pgcb !<
  !
  real, dimension(ilga,leva) :: pgvm !<
  real, dimension(ilga,leva,nrmfld) :: pgmm !<
  integer, dimension(ilga,leva,nrmfld) :: pgcm !<
  !
  !-----------------------------------------------------------------------
  !
  if (mod(kount,icfrq) /= 0) then
    dgdt = yna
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
    where (abs(dgdt(:,:) - yna) > ytiny)
      pgmm(:,:,ind) = pgmm(:,:,ind) + (dgdt(:,:) - sgpr(:,:))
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
  dgdt = pgvm + sgpr
  !
  !     * scale aerosol uptake tendencies to avoid negative
  !     * concentrations, if necessary.
  !
  where (dgdt(:,:) < - ysmall)
    scf(:,:) = min(scf(:,:),max(0., &
               - (gcnc(:,:) + sgpr(:,:) * dt)/(dt * pgvm(:,:))))
  end where
  !
end subroutine avgtndg
