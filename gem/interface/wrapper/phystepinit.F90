!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine phystepinit(phys_arrays, ni, trnch)
  use psizes_19
  use clip_boundary_values
  use times_mod,      only : kstart, kount, iday, gmt, lndcvr_mid_month_days
  use agcm_types_mod, only : phys_arrays_type
  use agcm_types_mod, only : options => phys_options
  use agcm_types_mod, only : diag_options => phys_diag
  use phy_options,    only : cplocn_l, cpl_init_mode_l
  use tileinfo_mod,   only : iulak, irlwt, irlic, iowat, iosic
  use em_scenarios_defs, only : ivtau
  use ctem_time,      only : month
  use phys_consts,    only : grav, tfrez, gtfsw, sicmin
  use intervals,      only : lsday_prev, lsbeg
  use phybus

  use phymem,         only : phymem_getptr1d, phymem_getptr2d, phymem_getptr3d, &
                             phymem_find 
  use, intrinsic :: iso_fortran_env, only: INT64
  use, intrinsic :: ieee_arithmetic

  implicit none

  integer,                intent(in)    :: ni     !< Number of grid point (along x)
  integer,                intent(in)    :: trnch  !< Latitude slice index
  type(phys_arrays_type), intent(inout) :: phys_arrays

  integer :: i !<
  integer :: j !<
  integer :: k !<
  integer :: l !<

  real :: fveg !<
  real :: fwat !<
  real :: sandx !<
  real :: depthx !<
  real :: largex
  real :: hlakmax
  integer :: ier !<
  integer :: m !<
  integer :: n !<
  !
  real, parameter :: rhow = 1.0e3    !< Water density, kg/m3
  real, parameter :: rlim = 0.025    !<
  real, parameter :: tzeroc = 273.16 !< Zero-point temperature, K
  real, parameter :: log2 = log(2.0)
  !

  real, dimension(ni) :: flno
  real, dimension(ni) :: gtano !<
  real, dimension(ni) :: sno_entry
  real, dimension(ni) :: wrk_array_1d
  !
#include <rmnlib_basics.hf>
  include "phyinput.inc"

  ! Evaluate the combined grid fraction for land and lake fractions
  do i = 1, ni
     flno(i) = phys_arrays%flndrow(i) + phys_arrays%flkrrow(i) + phys_arrays%flkurow(i)
  end do

  if (cplocn_l .and. (kount /= 0)) then
     ! Load the Snow water over sea ice  received from the coupler
     wrk_array_1d = read_phybus_1d('CPL_SNO', 'P', ni, trnch)
     do i = 1, ni
        if (phys_arrays%farerot(i, iosic) > 0.0) then
           phys_arrays%snorot(i, iosic) = wrk_array_1d(i)
        end if
     end do

     if (options%cpl_gtio_l) then
       ! Load the GT over sea ice  received from the coupler
       wrk_array_1d = read_phybus_1d('CPL_GTI', 'P', ni, trnch)
       do i = 1, ni
          if (phys_arrays%farerot(i, iosic) > 0.0) then
             phys_arrays%gtrot(i, iosic) = wrk_array_1d(i)
          end if
       end do
     end if
  end if

  if (kount == 0) then
     if (options%phys_init_mode .or. cpl_init_mode_l) then
       ! Load GTROW, sicrow and sicnrow from the entry bus at initial time
        phys_arrays%sicrow(1:ni) = read_phybus_1d('SIC_ENT', 'E', ni, trnch)
        phys_arrays%sicnrow(1:ni) = read_phybus_1d('SICN_ENT', 'E', ni, trnch)
        phys_arrays%sstrow(1:ni) = read_phybus_1d('GT_ENT', 'E', ni, trnch)

        do n = 1,ntld
           do i = 1, ni
              phys_arrays%farerot(i, n) = phys_arrays%flndrow(i)
           end do
        end do

        if (iulak > 0) then
           do i = 1, ni
              phys_arrays%farerot(i, iulak) = phys_arrays%flkurow(i)
           end do
        end if
        if (irlwt > 0) then
           do i = 1, ni
              phys_arrays%farerot(i, irlwt) = (1. - phys_arrays%lrinrow(i)) * phys_arrays%flkrrow(i)
           end do
        end if
        if (irlic > 0) then
           do i = 1, ni
              phys_arrays%farerot(i, irlic) = phys_arrays%lrinrow(i) * phys_arrays%flkrrow(i)
           end do
        end if
        if (iowat > 0) then
           do i = 1, ni
              phys_arrays%farerot(i, iowat) = (1.0 - phys_arrays%sicnrow(i)) * &
                                              (1.0 - flno(i))
           end do
        end if
        if (iosic > 0) then
           do i = 1, ni
              phys_arrays%farerot(i, iosic) = phys_arrays%sicnrow(i) * (1.0 - flno(i))
           end do
        end if
        if ((iowat + iosic) <= 0) then
           call xit('PHYSTEPINIT', -3)
        end if

        ! Read initial snow mass from the geophysical file on the entry bus
        sno_entry(1:ni) = read_phybus_1d('SNO_ENT', 'E', ni, trnch)
        do i = 1, ni
           if (phys_arrays%sandrot(i, 1, 1) <= -3.5 .and. &
               sno_entry(i) > 60.0) sno_entry(i)=60.
        end do
     end if

     if (options%phys_init_mode) then
        ! Initialize gtrot over all tiles
        phys_arrays%gtrow(1:ni) = phys_arrays%sstrow(1:ni)
        do m = 1, im
           phys_arrays%gtrot(1:ni, m) = phys_arrays%gtrow(1:ni)
        end do
     end if
     if (cpl_init_mode_l) then
        where (phys_arrays%gtrot(1:ni, iosic) == 0.0)
           phys_arrays%gtrot(1:ni, iosic) = gtfsw
        end where
     else if (cplocn_l) then
        phys_arrays%sstrow(1:ni) = phys_arrays%gtrot(1:ni, iowat) ! For backward compatibility with older restarts
     end if
  end if

  if (kount == 0 .and. cplocn_l) then
     gtano = options%amip_bc_gtano
     call apply_clipping_gt_sic_sicn(phys_arrays%sstrow, gtano, phys_arrays%sicrow, phys_arrays%sicnrow, &
                                     flno, ni, 1, ni, sicmin, gtfsw)
  end if

  ! Apply clipping to SIC and SICN for AMIP mode
  if ((.not. cplocn_l) .and. lsbeg) then
     do i = 1, ni
         ! Case 1: over land (note: force sea-ice concentrations to zero)
        if (flno(i) > 0.999) then
           phys_arrays%sicnrow(i) = 0.
           phys_arrays%sicrow(i)  = 0.
        else
           ! Clip SST at freezing point and add anomaly
           phys_arrays%sstrow(i) = max(phys_arrays%sstrow(i), gtfsw) + options%amip_bc_gtano

           ! clip at (0...1)
           phys_arrays%sicnrow(i) = max(0., min(phys_arrays%sicnrow(i), 1.))

           ! Restrict from below when sicn>0.15
           if (phys_arrays%sicnrow(i) > 0.15) then
              phys_arrays%sicrow(i) = max(phys_arrays%sicrow(i), sicmin)
           else ! Define sic when sicn<=0.15
              phys_arrays%sicrow(i) = (sicmin / 0.15) * phys_arrays%sicnrow(i)
           end if
       end if
     end do
  end if

  ! initializations of some land surface fields, if/when the AGCM initialization mode is on;
  ! or if the coupler' initialization mode is on (in which case the different surface tiles distribution might have changed)
  ! The tiled canopy temperature tvrot is used to check if the land mask has changed in cpl_init_mode (if tvrot < 100.0)
  if (kount == 0 .and. (options%phys_init_mode .or. cpl_init_mode_l)) then
     do i = 1, ni
        if (phys_arrays%flndrow(i) > 0. .and. phys_arrays%tvrot(i, 1) < 100.0) then
           if (phys_arrays%gtrow(i) > tzeroc) then
              do n = 1, ntld
                phys_arrays%ttrot(i, n) = 1.0
              end do
           else
              do n = 1, ntld
                 phys_arrays%ttrot(i, n) = 0.0
              end do
           end if
           do n = 1, ntld
              phys_arrays%tvrot(i, n) = phys_arrays%gtrow(i)
           end do
           ! If the first land tile soil layer temperature is not set, set all layers to gtrow
           if (options%phys_init_mode) then
              if (phys_arrays%tgrot(i, 1, 1) < 100.0) &
              phys_arrays%tgrot(i, :, :) = phys_arrays%gtrow(i)
           else
              phys_arrays%tgrot(i, :, :) = phys_arrays%gtrow(i)
           end if

           do n = 1, ntld
              phys_arrays%tbasrot(i, n) = phys_arrays%tgrot(i, n, ignd)
              phys_arrays%tavrot (i, n) = phys_arrays%tvrot(i, n)
              phys_arrays%qavrot (i, n) = 0.5e-4
              phys_arrays%mvrot  (i, n) = 0.

              phys_arrays%tsfsrot(i, n, 1) = tzeroc
              phys_arrays%tsfsrot(i, n, 2) = tzeroc
              phys_arrays%tsfsrot(i, n, 3) = phys_arrays%tgrot(i, n, 1)
              phys_arrays%tsfsrot(i, n, 4) = phys_arrays%tgrot(i, n, 1)
           end do

           do n = 1, ntld
              if (phys_arrays%sandrot(i, n, 1) <= -3.5) then
                 phys_arrays%ttrot(i, n) = -2.
                 phys_arrays%thlqrot(i, n, :) = 0.
                 phys_arrays%thicrot(i, n, :) = 1.
                 phys_arrays%tgrot  (i, n, :) = min(phys_arrays%tgrot(i, n, :),tzeroc)
              else
                 do l = 1, ignd
                    sandx = phys_arrays%sandrot(i, n, l)
                    depthx = zbot(l) - delz(l) + rlim
                    if (sandx /= -3. .and. phys_arrays%dpthrot(i, n) < depthx) then
                       phys_arrays%thlqrot(i, n, l) = 0.
                       phys_arrays%thicrot(i, n, l) = 0.
                    end if
                 end do
              end if
           end do
        end if

        if (phys_arrays%flndrow(i) <= 0.) then
           do n = 1, ntld
              phys_arrays%ttrot(i, n) = 2.0
              phys_arrays%tvrot(i, n) = 0.
           end do
        end if
     end do
  end if

  ! We're currently not using the randel ozone climatology
  ! i.e. ioztyp /= 4 .and. iozchem == 0)
  phys_arrays%o3crol = 0.0
  
  if (kount == 0 .and. options%phys_init_mode) then
     ! Initialize time-interpolated emissions forcings
     phys_arrays%h2o2row(1:ni, 1:levox) = phys_arrays%h2o2rol(1:ni, 1:levox)
     phys_arrays%hno3row(1:ni, 1:levox) = phys_arrays%hno3rol(1:ni, 1:levox)
     phys_arrays%nh3row(1:ni, 1:levox) = phys_arrays%nh3rol(1:ni, 1:levox)
     phys_arrays%nh4row(1:ni, 1:levox) = phys_arrays%nh4rol(1:ni, 1:levox)
     phys_arrays%no3row(1:ni, 1:levox) = phys_arrays%no3rol(1:ni, 1:levox)
     phys_arrays%o3row(1:ni, 1:levox) = phys_arrays%o3rol(1:ni, 1:levox)
     phys_arrays%ohrow(1:ni, 1:levox) = phys_arrays%ohrol(1:ni, 1:levox)

     !if (options%transient_ozone_concentrations) then
        phys_arrays%o3crow(1:ni, 1:levozc) = phys_arrays%o3crol(1:ni, 1:levozc)
        phys_arrays%ozrow(1:ni, 1:levoz) = phys_arrays%ozrol(1:ni, 1:levoz)
     !end if

     phys_arrays%dmsorow(1:ni) = phys_arrays%dmsorol(1:ni)
     phys_arrays%edmsrow(1:ni) = phys_arrays%edmsrol(1:ni)
     phys_arrays%eostrow(1:ni) = phys_arrays%eostrol(1:ni)

     phys_arrays%pdsfrow(1:ni) = phys_arrays%pdsfrol(1:ni)
     phys_arrays%suz0row(1:ni) = phys_arrays%suz0rol(1:ni)

     if (options%transient_aerosol_emissions) then
        phys_arrays%fbbcrow(1:ni, 1:levwf) = phys_arrays%fbbcrol(1:ni, 1:levwf)

        phys_arrays%fairrow(1:ni, 1:levair) = phys_arrays%fairrol(1:ni, 1:levair)
     end if

     if (options%explvol) then
        if (ivtau == 1) phys_arrays%vtaurow(:) = phys_arrays%vtaurol(:)
        phys_arrays%troprow(:) = phys_arrays%troprol(:)

        phys_arrays%sw_ext_sa_row(:, :, :) = phys_arrays%sw_ext_sa_rol(:, :, :)
        phys_arrays%sw_ssa_sa_row(:, :, :) = phys_arrays%sw_ssa_sa_rol(:, :, :)
        phys_arrays%sw_g_sa_row(:, :, :) = phys_arrays%sw_g_sa_rol(:, :, :)

        phys_arrays%lw_ext_sa_row(:, :, :) = phys_arrays%lw_ext_sa_rol(:, :, :)
        phys_arrays%lw_ssa_sa_row(:, :, :) = phys_arrays%lw_ssa_sa_rol(:, :, :)

        phys_arrays%w055_ext_sa_row(1:ni, 1:levsa) = phys_arrays%w055_ext_sa_rol(1:ni, 1:levsa)
        phys_arrays%w110_ext_sa_row(1:ni, 1:levsa) = phys_arrays%w110_ext_sa_rol(1:ni, 1:levsa)
        phys_arrays%pressure_sa_row(1:ni, 1:levsa) = phys_arrays%pressure_sa_rol(1:ni, 1:levsa)
     end if

     if (options%emists) then
        phys_arrays%bairrow(1:ni) = phys_arrays%bairrol(1:ni)
        phys_arrays%bsffrow(1:ni) = phys_arrays%bsffrol(1:ni)
        phys_arrays%babbrow(1:ni) = phys_arrays%babbrol(1:ni)
        phys_arrays%bshirow(1:ni) = phys_arrays%bshirol(1:ni)
        phys_arrays%bstkrow(1:ni) = phys_arrays%bstkrol(1:ni)
        phys_arrays%bsavrow(1:ni) = phys_arrays%bsavrol(1:ni)
        phys_arrays%bfirrow(1:ni) = phys_arrays%bfirrol(1:ni)
        phys_arrays%oairrow(1:ni) = phys_arrays%oairrol(1:ni)
        phys_arrays%osffrow(1:ni) = phys_arrays%osffrol(1:ni)
        phys_arrays%oabbrow(1:ni) = phys_arrays%oabbrol(1:ni)
        phys_arrays%oshirow(1:ni) = phys_arrays%oshirol(1:ni)
        phys_arrays%ostkrow(1:ni) = phys_arrays%ostkrol(1:ni)
        phys_arrays%osavrow(1:ni) = phys_arrays%osavrol(1:ni)
        phys_arrays%ofirrow(1:ni) = phys_arrays%ofirrol(1:ni)        
        phys_arrays%sairrow(1:ni) = phys_arrays%sairrol(1:ni)
        phys_arrays%ssffrow(1:ni) = phys_arrays%ssffrol(1:ni)
        phys_arrays%sabbrow(1:ni) = phys_arrays%sabbrol(1:ni)
        phys_arrays%sshirow(1:ni) = phys_arrays%sshirol(1:ni)
        phys_arrays%sstkrow(1:ni) = phys_arrays%sstkrol(1:ni)
        phys_arrays%ssavrow(1:ni) = phys_arrays%ssavrol(1:ni)
        phys_arrays%sfirrow(1:ni) = phys_arrays%sfirrol(1:ni)
        if (options%prognostic_ch4) then
           phys_arrays%cairrow(1:ni) = phys_arrays%cairrol(1:ni)
           phys_arrays%cshirow(1:ni) = phys_arrays%cshirol(1:ni)
           phys_arrays%cstkrow(1:ni) = phys_arrays%cstkrol(1:ni)
           phys_arrays%cfirrow(1:ni) = phys_arrays%cfirrol(1:ni)
           phys_arrays%csffrow(1:ni) = phys_arrays%csffrol(1:ni)
           phys_arrays%cabbrow(1:ni) = phys_arrays%cabbrol(1:ni)
           phys_arrays%csavrow(1:ni) = phys_arrays%csavrol(1:ni)
           phys_arrays%cterrow(1:ni) = phys_arrays%cterrol(1:ni)
           phys_arrays%cothrow(1:ni) = phys_arrays%cothrol(1:ni)
           phys_arrays%csuprow(1:ni) = phys_arrays%csuprol(1:ni)
        end if
     end if

     if (.not. options%specified_co2) then
        phys_arrays%eco2row(1:ni) = phys_arrays%eco2rol(1:ni)
     end if
!
     do i = 1, ni
        if (phys_arrays%flkurow(i) /= 0.0) then
           phys_arrays%lzicrow(i) = phys_arrays%luimrow(i) / 913.
        end if
     end do
     if (options%cslm) then
        do i = 1, ni
           if (phys_arrays%flkurow(i) /= 0.0) then
              phys_arrays%delurow(i) = 0.
              phys_arrays%t0lkrow(i) = max(phys_arrays%gtrow(i), 277.16)
              phys_arrays%tkelrow(i) = 1.0e-12                ! tkemin=1.0e-12
              phys_arrays%dtmprow(i) = 0.
              if (options%reduced_lake_levels) then
                 hlakmax = min(0.5*2**(nlklm-1), phys_arrays%hlakrow(i)) ! limit lake depth to maximum nlklm level

                 phys_arrays%nlklrow(i) = real(nint(log(hlakmax)/log2)+2)    ! closest level index defined from levels 0.5*2**(nlkpak-1)
              else
                 phys_arrays%nlklrow(i) = real(nint(phys_arrays%hlakrow(i) / 0.50))    ! delzlk=0.5
              end if
              phys_arrays%ldmxrow(i) = 0.5*nint(phys_arrays%nlklrow(i)) - 1

              if (options%relax_lake > 0) then
                 phys_arrays%ldmxrow(i) = 0.5
              end if
!
!             * initial mixed layer temp (celsius), density, expansivity,
!             * and reduced gravity.
!
              phys_arrays%rhomrow(i) = 999.975* &
                       (1. - 8.2545e-6 * ((phys_arrays%t0lkrow(i) - tfrez) - 3.9816) * &
                       ((phys_arrays%t0lkrow(i) - tfrez) - 3.9816))
              phys_arrays%expwrow(i) = -1.0 * (-2. * 999.975 * 8.2545e-6 * &
                       ((phys_arrays%t0lkrow(i) - tfrez) - 3.9816)) / phys_arrays%rhomrow(i)
              phys_arrays%gredrow(i) = grav*abs(rhow-phys_arrays%rhomrow(i)) / rhow
!
!             * ABORT CONDITIONS FOR CSLM.
!
              if (phys_arrays%nlklrow(i) > real(nlklm)) then
                 call xit('PHYSTEPINIT', -1)
              end if
!
              if (phys_arrays%gredrow(i) <= 0.) then
                 call xit('PHYSTEPINIT', -2)
              end if
!
              do l = 1, nint(phys_arrays%nlklrow(i))
                 phys_arrays%tlakrow(i, l) = max(phys_arrays%gtrow(i), 277.16)
              end do
            end if
        end do
     end if
!
!      * initialization of grid-average (untiled) albedoes.
!
     do i = 1, ni
        if (phys_arrays%sicnrow(i) >= 0.15 .or. sno_entry(i) > 0.) then
           phys_arrays%csalrol(i, 1) = 0.778
           phys_arrays%salbrol(i, 1) = 0.778
           phys_arrays%csalrol(i, 2) = 0.443
           phys_arrays%salbrol(i, 2) = 0.443
           phys_arrays%csalrol(i, 3) = 0.055
           phys_arrays%salbrol(i, 3) = 0.055
           phys_arrays%csalrol(i, 4) = 0.036
           phys_arrays%salbrol(i, 4) = 0.036
        else
           phys_arrays%csalrol(i, 1) = 0.15
           phys_arrays%salbrol(i, 1) = 0.15
           phys_arrays%csalrol(i, 2) = 0.15
           phys_arrays%salbrol(i, 2) = 0.15
           phys_arrays%csalrol(i, 3) = 0.15
           phys_arrays%salbrol(i, 3) = 0.15
           phys_arrays%csalrol(i, 4) = 0.15
           phys_arrays%salbrol(i, 4) = 0.15
        endif
     end do
!
!      * other tiled fields which exist over all tiles.
!
!      * first, general initialization for all tiles to start.
!
     do i = 1, ni
        do m = 1, im
           phys_arrays%emisrot(i, m) = 0.
           phys_arrays%csalrot(i, m, 1) = 0.
           phys_arrays%salbrot(i, m, 1) = 0.
           phys_arrays%csalrot(i, m, 2) = 0.
           phys_arrays%salbrot(i, m, 2) = 0.
           phys_arrays%csalrot(i, m, 3) = 0.
           phys_arrays%salbrot(i, m, 3) = 0.
           phys_arrays%csalrot(i, m, 4) = 0.
           phys_arrays%salbrot(i, m, 4) = 0.
!
           phys_arrays%snorot (i, m) = 0.
           phys_arrays%anrot  (i, m) = 0.
           phys_arrays%fnrot  (i, m) = 0.
           phys_arrays%tnrot  (i, m) = 0.
           phys_arrays%rhonrot(i, m) = 0.
           phys_arrays%refrot (i, m) = 0.
           phys_arrays%bcsnrot(i, m) = 0.
        end do
!
!        * land tiles.
!
        if (phys_arrays%flndrow(i) > 0.) then
!
!            * set rot fields from initialized read-in row fields
!
           do m = 1, ntld
              phys_arrays%emisrot(i, m) = 1.
              phys_arrays%csalrot(i, m, 1) = 0.25
              phys_arrays%salbrot(i, m, 1) = 0.25
              phys_arrays%csalrot(i, m, 2) = 0.25
              phys_arrays%salbrot(i, m, 2) = 0.25
              phys_arrays%csalrot(i, m, 3) = 0.25
              phys_arrays%salbrot(i, m, 3) = 0.25
              phys_arrays%csalrot(i, m, 4) = 0.25
              phys_arrays%salbrot(i, m, 4) = 0.25
!
              if (sno_entry(i) > 0.) then
                 phys_arrays%snorot (i, m) = sno_entry(i)
                 phys_arrays%anrot  (i, m) = 0.84
                 phys_arrays%fnrot  (i, m) = 1.0
                 phys_arrays%tnrot  (i, m) = min(phys_arrays%gtrow(i), tzeroc)
                 phys_arrays%rhonrot(i, m) = 300.0
                 phys_arrays%refrot (i, m) = 5.45256270447e-05
                 phys_arrays%bcsnrot(i, m) = 0.0
              else
                 phys_arrays%snorot (i, m) = 0.
                 phys_arrays%anrot  (i, m) = 0.
                 phys_arrays%fnrot  (i, m) = 0.
                 phys_arrays%tnrot  (i, m) = 0.
                 phys_arrays%rhonrot(i, m) = 0.
                 phys_arrays%refrot (i, m) = 0.
                 phys_arrays%bcsnrot(i, m) = 0.
              end if
           end do
        end if
!
!        * unresolved lakes.
!
        if (phys_arrays%flkurow(i) > 0.) then
           if (phys_arrays%luinrow(i) > 0.) then
              phys_arrays%gtrot  (i, iulak) = 273.15
              phys_arrays%emisrot(i, iulak) = 1.
              phys_arrays%csalrot(i, iulak, 1) = 0.778
              phys_arrays%salbrot(i, iulak, 1) = 0.778
              phys_arrays%csalrot(i, iulak, 2) = 0.443
              phys_arrays%salbrot(i, iulak, 2) = 0.443
              phys_arrays%csalrot(i, iulak, 3) = 0.055
              phys_arrays%salbrot(i, iulak, 3) = 0.055
              phys_arrays%csalrot(i, iulak, 4) = 0.036
              phys_arrays%salbrot(i, iulak, 4) = 0.036
           else
              phys_arrays%gtrot  (i, iulak) = phys_arrays%gtrow(i)
              phys_arrays%emisrot(i, iulak) = 0.97   !emsw
              phys_arrays%csalrot(i, iulak, 1) = 0.05
              phys_arrays%salbrot(i, iulak, 1) = 0.05
              phys_arrays%csalrot(i, iulak, 2) = 0.05
              phys_arrays%salbrot(i, iulak, 2) = 0.05
              phys_arrays%csalrot(i, iulak, 3) = 0.05
              phys_arrays%salbrot(i, iulak, 3) = 0.05
              phys_arrays%csalrot(i, iulak, 4) = 0.05
              phys_arrays%salbrot(i, iulak, 4) = 0.05
           end if
        end if
!
!        * resolved lakes (assumed no initial snow and all ice-covered).
!
        if (phys_arrays%flkrrow(i) > 0.) then
           if (phys_arrays%lrinrow(i) > 0.) then
               phys_arrays%gtrot  (i, irlic) = 273.15
               phys_arrays%emisrot(i, irlic) = 1.
               phys_arrays%csalrot(i, irlic, 1) = 0.778
               phys_arrays%salbrot(i, irlic, 1) = 0.778
               phys_arrays%csalrot(i, irlic, 2) = 0.443
               phys_arrays%salbrot(i, irlic, 2) = 0.443
               phys_arrays%csalrot(i, irlic, 3) = 0.055
               phys_arrays%salbrot(i, irlic, 3) = 0.055
               phys_arrays%csalrot(i, irlic, 4) = 0.036
               phys_arrays%salbrot(i, irlic, 4) = 0.036
           end if
           if (phys_arrays%lrinrow(i) < 1.) then
              phys_arrays%gtrot  (i, irlwt) = phys_arrays%gtrow(i)
              phys_arrays%emisrot(i, irlwt) = 0.97   !emsw
              phys_arrays%csalrot(i, irlwt, 1) = 0.05
              phys_arrays%salbrot(i, irlwt, 1) = 0.05
              phys_arrays%csalrot(i, irlwt, 2) = 0.05
              phys_arrays%salbrot(i, irlwt, 2) = 0.05
              phys_arrays%csalrot(i, irlwt, 3) = 0.05
              phys_arrays%salbrot(i, irlwt, 3) = 0.05
              phys_arrays%csalrot(i, irlwt, 4) = 0.05
              phys_arrays%salbrot(i, irlwt, 4) = 0.05
           end if
        end if
!
!        * ocean tiles (assume no snow and ice-covered).
!
        fwat = 1.0 - flno(i)
        if (fwat > 0.) then
           phys_arrays%sstrow(i) = max(gtfsw, phys_arrays%sstrow(i))
           if (phys_arrays%sicnrow(i) > 0.) then
              phys_arrays%gtrot  (i, iosic) = gtfsw
              phys_arrays%emisrot(i, iosic) = 1.
              phys_arrays%csalrot(i, iosic, 1) = 0.778
              phys_arrays%salbrot(i, iosic, 1) = 0.778
              phys_arrays%csalrot(i, iosic, 2) = 0.443
              phys_arrays%salbrot(i, iosic, 2) = 0.443
              phys_arrays%csalrot(i, iosic, 3) = 0.055
              phys_arrays%salbrot(i, iosic, 3) = 0.055
              phys_arrays%csalrot(i, iosic, 4) = 0.036
              phys_arrays%salbrot(i, iosic, 4) = 0.036
           end if
           if (phys_arrays%sicnrow(i) < 1.) then
              phys_arrays%emisrot(i, iowat) = 0.97   !emsw
              phys_arrays%csalrot(i, iowat, 1) = 0.05
              phys_arrays%salbrot(i, iowat, 1) = 0.05
              phys_arrays%csalrot(i, iowat, 2) = 0.05
              phys_arrays%salbrot(i, iowat, 2) = 0.05
              phys_arrays%csalrot(i, iowat, 3) = 0.05
              phys_arrays%salbrot(i, iowat, 3) = 0.05
              phys_arrays%csalrot(i, iowat, 4) = 0.05
              phys_arrays%salbrot(i, iowat, 4) = 0.05
           end if
        end if
     end do

     do i = 1, ni
        phys_arrays%pbltrow(i) = real(ilev)
        phys_arrays%gtarow (i) = phys_arrays%gtrow(i)
        phys_arrays%stmxrow(i) = phys_arrays%gtrow(i)
        phys_arrays%stmnrow(i) = phys_arrays%gtrow(i)
        phys_arrays%zdetrow(i, 1:ilev) = 0.0
     enddo

     phys_arrays%sfrcrol(1:ni, 1:ilev, 1:ntrac) = 1.0
  !
  !     * initialize angle to due e-w for gwd launching to zero for agcm.
  !     * this will **not** be true for rcm wrapper !
  !
     phys_arrays%phierow(1:ni) = 0.0
  !
     if (diag_options%radforce) then
  !     * initialize radiative forcing tropopause index
  !
        phys_arrays%kthrol(:) = diag_options%radforce_trop_idx
     end if

     if (options%use_tke) phys_arrays%xlmrot(:, :, :) = 0.0

     if (.not. options%agcm_classic) then
        ! TODO: This fcanrot modification is only valid for CLASS-CTEM, and the loop below
        !       should be moved to the offline initialization program to avoid future
        !       modification of fcanrot here
        do i = 1, ni
           do n = 1, ntld
              fveg=0.
              do l = 1, icanp1
                 fveg=fveg+phys_arrays%fcanrot(i, n, l)
              end do
              if (fveg > 1.0) then
                 do l = 1, icanp1
                    phys_arrays%fcanrot(i, n, l) = phys_arrays%fcanrot(i, n , l) / fveg
                 end do
              end if
           end do
        end do
     end if

  end if !kount

  ! Load the SST array into the (ocean) water tile of the surface temperature tiled array.
  do i = 1, ni
     if (phys_arrays%farerot(i, iowat) > 0.0) then
        phys_arrays%gtrot(i, iowat) = phys_arrays%sstrow(i)
     end if
  end do

  if (kstart == kount) then
!
! Surface initializations
!
     phys_arrays%fsnowrtl = 0.
        phys_arrays%tartl = 0.
      phys_arrays%tbarrtl = 0.
     if (.not. options%agcm_classic) then
          phys_arrays%tcanortl = 0.
          phys_arrays%tcansrtl = 0.
           phys_arrays%ancgrtl = 0.
           phys_arrays%ancsrtl = 0.
          phys_arrays%rmlcgrtl = 0.
          phys_arrays%rmlcsrtl = 0.
          phys_arrays%tbarcrtl = 0.
         phys_arrays%tbarcsrtl = 0.
          phys_arrays%tbargrtl = 0.
         phys_arrays%tbargsrtl = 0.
         phys_arrays%thliqcrtl = 0.
         phys_arrays%thliqgrtl = 0.
         phys_arrays%thicecrtl = 0.
         if (lndcvrmod == 12345 .and. options%phys_init_mode) then
           ! Load initial PREFROT and NEWFROT from the entry bus at initial time
            phys_arrays%newfrot = read_phybus_3d('FRAC_ENT', 'E', ni, ntld, ictem, trnch)
         else
            phys_arrays%newfrot(:, :, :) = phys_arrays%prefrot(:, :, :)
         end if
     end if
  !
     ! Initial tracers' surface flux injection array
     phys_arrays%xsfxrow = 0.0
     
     ! Aggregate the invariant dpthrot over land tiles
     phys_arrays%dpthrow = 0.0
     do i = 1, ni
        if (phys_arrays%flndrow(i) > 0.0) then
           do n = 1, ntld
              if (phys_arrays%sandrot(i, n, 1) <= -3.5) then
                 depthx = -4.0  ! glacier mask
              else if (phys_arrays%sandrot(i, n, 1) <= -2.5) then
                 depthx = -3.0  ! bedrock mask
              else
                 depthx = phys_arrays%dpthrot(i,n)
              end if
              phys_arrays%dpthrow(i) = phys_arrays%dpthrow(i) + depthx * &
                                       (phys_arrays%farerot(i,n) / phys_arrays%flndrow(i))
           end do
        end if
     end do

  else

     if (.not. options%agcm_classic) then
        if (gmt == 0. .and. lndcvrmod == 12345 .and. &
           iday == lndcvr_mid_month_days(month)) then
           phys_arrays%prefrot(:, :, :) = phys_arrays%newfrot(:, :, :)
           phys_arrays%newfrot = read_phybus_3d('FRAC_ENT', 'E', ni, ntld, ictem, trnch)
        end if
     end if

  end if

  ! Reset Daily minimum/maximum diagnostic fields
  if (lsday_prev) then
     largex = huge(largex)
     phys_arrays%srhnrow(:) = largex
     phys_arrays%srhxrow(:) = -largex
     phys_arrays%stmxrow(:) = -largex
     phys_arrays%stmnrow(:) = largex
     phys_arrays%swxrow(:)  = -largex
     phys_arrays%pblhminrow(:) = largex

     if (diag_options%switch_human_surface_index_cmip) then 
       phys_arrays%srfcindex01row(:) = ieee_value(0.0, ieee_quiet_nan)
       phys_arrays%srfcindex03row(:) = -largex
     end if 
     if (diag_options%switch_human_surface_index_eccc) then 
       phys_arrays%srfcindex04row(:) = ieee_value(0.0, ieee_quiet_nan)
       phys_arrays%srfcindex05row(:) = ieee_value(0.0, ieee_quiet_nan)
     end if 

  end if

 return

 contains

 function read_phybus_1d(fieldname, wbpath, ni, jlat) result(array1d)
    implicit none

    integer,          intent(in) :: ni
    integer,          intent(in) :: jlat
    character(len=1), intent(in) :: wbpath
    character(len=*), intent(in) :: fieldname

    real, dimension(ni) :: array1d
    real, pointer, contiguous, dimension(:) :: wrk_ptr1d
    integer, dimension(1) :: phy_idxvlist  !# List of indices in pvarlist for var matching provided params

    ier = phymem_find(phy_idxvlist, trim(fieldname), F_npath='V', F_bpath=wbpath, &
                      F_quiet=.true., F_shortmatch=.false.)
    if (ier < 0) then
       call xit('READ_PHYBUS_1D', -1)
    end if
    ier = phymem_getptr1d(wrk_ptr1d, phy_idxvlist(1), jlat)
    array1d(1:ni) = wrk_ptr1d(:)

 end function read_phybus_1d

 function read_phybus_2d(fieldname, wbpath, ni, nlev, jlat) result(array2d)
    implicit none

    integer,          intent(in) :: ni
    integer,          intent(in) :: nlev
    integer,          intent(in) :: jlat
    character(len=1), intent(in) :: wbpath
    character(len=*), intent(in) :: fieldname

    real, dimension(ni, nlev) :: array2d
    real, pointer, contiguous, dimension(:, :) :: wrk_ptr2d
    integer, dimension(1) :: phy_idxvlist  !# List of indices in pvarlist for var matching provided params

    ier = phymem_find(phy_idxvlist, trim(fieldname), F_npath='V', F_bpath=wbpath, &
                      F_quiet=.true., F_shortmatch=.false.)
    if (ier < 0) then
       call xit('READ_PHYBUS_2D', -1)
    end if
    ier = phymem_getptr2d(wrk_ptr2d, phy_idxvlist(1), jlat)
    array2d(1:ni, 1:nlev) = wrk_ptr2d(:, :)

 end function read_phybus_2d

 function read_phybus_3d(fieldname, wbpath, ni, ndim1, ndim2, jlat) result(array3d)
    implicit none

    integer,          intent(in) :: ni
    integer,          intent(in) :: ndim1
    integer,          intent(in) :: ndim2
    integer,          intent(in) :: jlat
    character(len=1), intent(in) :: wbpath
    character(len=*), intent(in) :: fieldname

    real, dimension(ni, ndim1, ndim2) :: array3d
    real, pointer, contiguous, dimension(:, :, :) :: wrk_ptr3d
    integer, dimension(1) :: phy_idxvlist  !# List of indices in pvarlist for var matching provided params

    ier = phymem_find(phy_idxvlist, trim(fieldname), F_npath='V', F_bpath=wbpath, &
                      F_quiet=.true., F_shortmatch=.false.)
    if (ier < 0) then
       call xit('READ_PHYBUS_3D', -1)
    end if
    ier = phymem_getptr3d(wrk_ptr3d, phy_idxvlist(1), jlat)
    array3d(1:ni, 1:ndim1, 1:ndim2) = wrk_ptr3d(:, :, :)

 end function read_phybus_3d

end subroutine phystepinit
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
