!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module partition_mod

implicit none; private

public :: partition_pre, partition_post

contains

! ------------------------------------------------------------------------------
  subroutine partition_pre(il1, il2, ihymrg, dp, dtadv, ph, qrow, xrow, dzth)

  ! This subroutine deals with treatments of basic chemical tracers.
  ! First, tropospheric and stratospheric tracers are partitioned when the
  ! gas-phase chemistry is active in the MAM configuration (new with MR!118). 
  ! Then, specific humidity is used as a proxy for methane oxidation (used to be
  ! in-lined in physici.F90 after the call to layer_rh and a calculation of
  ! ph and dp fields).

  use psizes_19
  use phys_consts,      only: daylnt, eps1, grav
  use agcm_types_mod,   only: phys_options
  use tracers_info_mod, only: itta, ittb, itn5, itnx

  implicit none

  integer, intent(in) :: il1    !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2    !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ihymrg !< Level index where the tropospheric hybrid tracers merge with the stratospheric mixing ratio tracers
  real, intent(in) :: dtadv     !< Advective timestep for atmospheric model \f$[seconds]\f$
  real, dimension(ilg,ilev), intent(in) :: dp !< pressure

  real, dimension(ilg,ilev), intent(inout)       :: ph
  real, dimension(ilg,ilev), intent(inout)       :: qrow
  real, dimension(ilg,ilev,ntrac), intent(inout) :: xrow

  real, dimension(ilg,ilev), intent(out) :: dzth !<

  ! Local variables
  integer :: il, l

  ! Local variables for methane oxidation proxy
  real :: fact1, fact2, pbot1, pbot2, ptop1, ptop2, qmr, qmra, qreff
  real :: tauscal, x

  ! Local variables for trop-strat partitioning when gas-phase chemistry is on
  real :: ctx1, dx1, dx2, prx1, xlv1, xlv2
  real, dimension(ilg,ilev,2) :: trprtw

  ! -------------------------------------------------------------------------
  ! * Modify partitioning of tropospheric and stratospheric tracers to maintain
  ! * the desired separation. Currently there are two tracer indices for NOx
  ! * (itnx and itta) and for HNO3 (itn5 and ittb).
  ! * The level of merging between the two domains is given by the variable
  ! * IHYMRG set in core18p.F90.
  ! * Tracers in the wrong domain are decayed to zero with a time constant of
  ! * 10 days at the interface, decreasing to two days at the surface.
  
  if (phys_options%gas_chem .and. phys_options%mam) then

    !do l = 2, ihymrg+1
    do l = 1, ihymrg
      xlv1 = real(l)
      !xlv2 = real(ihymrg+1)
      xlv2 = real(ihymrg)
      ctx1 = 8.208e+05*(xlv1/xlv2)**3 + 4.32e+04
      prx1 = 1.0 - exp(-1.0*dtadv/ctx1)

      do il = il1, il2
        dx1 = (xrow(il,l,itta) - 1.0e-20)*prx1
        xrow(il,l,itnx) = xrow(il,l,itnx) + dx1
        xrow(il,l,itta) = xrow(il,l,itta) - dx1

        dx2 = (xrow(il,l,ittb) - 1.0e-20)*prx1
        xrow(il,l,itn5) = xrow(il,l,itn5) + dx2
        xrow(il,l,ittb) = xrow(il,l,ittb) - dx2
      enddo
    enddo

    !do l = ihymrg+2, ilev+1
    do l = ihymrg+1, ilev
      xlv1 = real(ilev-l)
      xlv2 = real(ilev-ihymrg-1)
      ctx1 = 8.568e+5*(xlv1/xlv2)**3 + 7.2e+03
      prx1 = 1.0 - exp(-1.0*dtadv/ctx1)

      do il = il1, il2
        dx1 = (xrow(il,l,itnx) - 1.0e-20)*prx1
        xrow(il,l,itnx) = xrow(il,l,itnx) - dx1
        xrow(il,l,itta) = xrow(il,l,itta) + dx1

        dx2 = (xrow(il,l,itn5) - 1.0e-20)*prx1
        xrow(il,l,itn5) = xrow(il,l,itn5) - dx2
        xrow(il,l,ittb) = xrow(il,l,ittb) + dx2
      enddo
    enddo

    ! Save the partitioning between the two separate NOx and HNO3 tracers
    ! to be used later.
    !do l = 2, ilev+1
    do l = 1, ilev
      do il = il1, il2
        trprtw(il,l,1) = xrow(il,l,itnx)/(xrow(il,l,itnx) + xrow(il,l,itta))
        trprtw(il,l,2) = xrow(il,l,itn5)/(xrow(il,l,itn5) + xrow(il,l,ittb))
      enddo
    enddo

    ! Combine the two NOx and HNO3 tracers for physics and chemistry
    !do l = 2, ilev+1
    do l = 1, ilev
      do il = il1, il2
        xrow(il,l,itnx) = xrow(il,l,itnx) + xrow(il,l,itta)
        xrow(il,l,itn5) = xrow(il,l,itn5) + xrow(il,l,ittb)
      enddo
    enddo
  endif  ! end conditional on gas-phase chemistry in MAM mode
  !
  ! * The following is calculated whenever gas-phase chemistry is off,
  ! * regardless of whether the model is run in high- or low-top mode.
  !
  ! * Modify the specific humidity to use as a proxy for methane oxidation.
  ! * Note that below pref=50 hPa, there is no change.
  ! * Relaxation time corresponds to (1/100) day.
  !
  ! * This parametrization comes from the observation that the sum of twice
  ! * the methane mixing ratio plus the water vapour mixing ratio is a
  ! * constant, approximately 6.8 ppmv.

  if (.not. phys_options%gas_chem) then
    qreff   = 6.8e-6*eps1
    tauscal = 100.   ! days
    pbot1   = 5000.
    ptop1   = 150.
    pbot2   = 20.
    ptop2   = 0.1

    do l = 1, ilev
      do il = il1, il2

        dzth(il,l) = dp(il,l) / grav

        if (ph(il,l) <= pbot1) then
          qmr = qrow(il,l) / (1. - qrow(il,l))
          x = ((max(ph(il,l), ptop1)) / ptop1)**1.50
          fact1 = 1. / (tauscal*daylnt*x)
          !
          fact2 = 0.0
          if (ph(il,l) < pbot2) then
            x = 6000.0*(ph(il,l) / pbot2)**4 + &
                    0.4*(max(ph(il,l), ptop2) / ptop2)**1.5 + 2.6
            fact2 = 1./(x*daylnt)
          end if
          !
          qmra = (qmr+fact1*dtadv*qreff) / (1.+(fact1+fact2)*dtadv)
          qrow(il,l) = qmra / (1.+qmra)
        endif

      enddo
    enddo
  endif  ! end conditional on .not.gas_chem

  end subroutine partition_pre

!-------------------------------------------------------------------------------

  subroutine partition_post (il1, il2, ihyfrc, xrow)

  ! This subroutine repartitions NOx and HNO3 at the end of physics. All NOx is
  ! forced to the stratospheric tracer from the mid-troposphere and up.

  use psizes_19
  use tracers_info_mod, only: itta, ittb, itn5, itnx

  implicit none

  integer, intent(in) :: il1    !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2    !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ihyfrc !< level index where the hybrid tracer is forced to zero

  real, dimension(ilg,ilev,ntrac), intent(inout) :: xrow

  ! Local variables
  integer :: il, l
  real, dimension(ilg,ilev+1,2) :: trprtw

! ------------------------------------------------------------------------------

  if (ihyfrc > 0) then
    !do l = 2, ihyfrc+1
    do l = 1, ihyfrc
      do il = il1, il2
        xrow(il,l,itnx) = xrow(il,l,itnx) - 1.0e-20
        xrow(il,l,itta) = 1.0e-20
        xrow(il,l,itn5) = xrow(il,l,itn5) - 1.0e-20
        xrow(il,l,ittb) = 1.0e-20
      enddo
    enddo
  endif

  !do l = ihyfrc+2, ilev+1
  do l = ihyfrc+1, ilev
    do il = il1, il2
      xrow(il,l,itta) = (1.0 - trprtw(il,l,1))*xrow(il,l,itnx)
      xrow(il,l,ittb) = (1.0 - trprtw(il,l,2))*xrow(il,l,itn5)
    enddo
  enddo

  !do l = ihyfrc+2, ilev+1
  do l = ihyfrc+1, ilev
    do il = il1, il2
      xrow(il,l,itnx) = trprtw(il,l,1)*xrow(il,l,itnx)
      xrow(il,l,itn5) = trprtw(il,l,2)*xrow(il,l,itn5)
    enddo
  enddo

  end subroutine partition_post

! ------------------------------------------------------------------------------

end module partition_mod
