!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module cpl_step_mod

 contains

 subroutine cpl_step(kount, lctl_step)

  use cpl_mod
  use tdpack_const, only : pi_8
  implicit none

  integer, intent(in) :: kount, lctl_step
!
! Local variables
!
  real(kind=8), pointer, dimension(:, :) :: ufsopal8
  real(kind=8), pointer, dimension(:, :) :: vfsopal8
  real(kind=8), pointer, dimension(:, :) :: ufsipal8
  real(kind=8), pointer, dimension(:, :) :: vfsipal8
  real(kind=8), pointer, dimension(:, :) :: fsgopal8
  real(kind=8), pointer, dimension(:, :) :: fsgipal8
  real(kind=8), pointer, dimension(:, :) :: begopal8
  real(kind=8), pointer, dimension(:, :) :: begipal8
  real(kind=8), pointer, dimension(:, :) :: rainspal8
  real(kind=8), pointer, dimension(:, :) :: snowspal8
  real(kind=8), pointer, dimension(:, :) :: bwgopal8
  real(kind=8), pointer, dimension(:, :) :: bwgipal8
  real(kind=8), pointer, dimension(:, :) :: slimpal8
  real(kind=8), pointer, dimension(:, :) :: swapal8
  real(kind=8), pointer, dimension(:, :) :: pmslpal8
  real(kind=8), pointer, dimension(:, :) :: xsrfco2pal8

  real(kind=8), dimension(cpl_drv_lni * cpl_drv_lnj) :: sicnpak8
  real(kind=8), dimension(cpl_drv_lni * cpl_drv_lnj) :: sicpak8
  real(kind=8), dimension(cpl_drv_lni * cpl_drv_lnj) :: snopat8
  real(kind=8), dimension(cpl_drv_lni * cpl_drv_lnj) :: gtpat8
  real(kind=8), dimension(cpl_drv_lni * cpl_drv_lnj) :: fcoopak8

  real(kind=8), dimension(cpl_drv_lni * cpl_drv_lnj) :: flndpak8
  real(kind=8), dimension(cpl_drv_lni * cpl_drv_lnj) :: cell_area
  real(kind=8), dimension(cpl_drv_lni) :: lon_coord
  real(kind=8), dimension(cpl_drv_lnj) :: lat_coord
  real(kind=8), dimension(cpl_drv_lnj) :: gauss_wgt
  real(kind=8), parameter :: earth_radius = 6.37122e6

  real, dimension(cpl_drv_lni, cpl_drv_lnj) :: fld
  real, allocatable, dimension(:, :, :) :: cpl_var_glb
  integer :: ivar
  integer :: ier
  integer :: ii
  integer :: jj
  integer :: ij

   if (.not. cpl_init_l) then
     call cpl_bus_io("I")
     flndpak8 = 0.0d0
     ij = 0
     do jj = 1 ,cpl_drv_lnj
        do ii = 1, cpl_drv_lni
           ij = ij + 1
           flndpak8(ij) = dble(cpl_init_vars(ii, jj, ind_flnd) + &
                               cpl_init_vars(ii, jj, ind_flku))
           cell_area(ij) = dble(cpl_init_vars(ii, jj, ind_dxdy))
           lon_coord(ii) = dble(cpl_init_vars(ii, 1, ind_dlon))
           lat_coord(jj) = dble(cpl_init_vars(1, jj, ind_dlat))
       end do
    end do

     !--- define agcm coordinates and grid cell area for use in the coupler
!     call coupler_atm_coords(lon_coord, lat_coord, gauss_wgt, cell_area, &
!                             int(cpl_drv_lni, kind=8), int(cpl_drv_lnjnlat,kind=8), &
!                             pi_8, earth_radius)

     cpl_init_l = .true.
   end if

   if (lctl_step == 0) return
!
!  Save coupler_out fields to the Physics bus(es)
!    call coupler_in(gtpat8, sicpak8, sicnpak8, snopat8, fcoopak8, &
!                    int(drv_lnij, kind=8), int(cpl_drv_lni, kind=8), &
!                    int(cpl_drv_lni, kind=8), int(cpl_drv_lnj, kind=8))
!    ij = 0
!    do jj = 1 ,cpl_drv_lnj
!       do ii = 1, cpl_drv_lni
!          ij = ij + 1
!          cpl_out_vars(ii, jj, ind_sicn) = sicnpak8(ij)
!          cpl_out_vars(ii, jj, ind_sic)  = sicpak8(ij)
!          cpl_out_vars(ii, jj, ind_snot) = snopat8(ij)
!          cpl_out_vars(ii, jj, ind_gtt)  = gtpat8(ij)
!          cpl_out_vars(ii, jj, ind_fco2) = fcoopak8(ij)
!       end do
!    end do
!
!   call cpl_bus_io("W")
!
!  Retrieve the coupling fields from the PHYS. buses
   call cpl_bus_io("R")

!  Perform global gather
   if (cpl_myproc == 0) then
      allocate(cpl_var_glb(cpl_drv_gni, cpl_drv_gnj, 1))
   else
      allocate(cpl_var_glb(1, 1, 1))
   end if
   do ivar = 1, cpl_in_nvars
      fld(1:cpl_drv_lni, 1:cpl_drv_lnj) = cpl_in_vars(1:cpl_drv_lni, 1:cpl_drv_lnj, ivar)

      call RPN_COMM_coll(cpl_var_glb,                    &
                         1, cpl_drv_gni, 1, cpl_drv_gnj, &
                         cpl_drv_gni, cpl_drv_gnj, 1,    &
                         0, 0, 1, fld,                   &
                         cpl_minx, cpl_maxx, cpl_miny, cpl_maxy, 0, 0, ier)
      if (ier /= 0)  then
         write(*, *) 'cpl_step global gather: RPN_COMM_coll error'
         ier = -1
         exit
      end if
!       call coupler_out(ufspal8, vfspal8, ufsopal8, vfsopal8, ufsipal8, vfsipal8,  &
!                        rofopal8, rivogrd8, gtpat8, sicpak8, sicnpak8, snopat8,    &
!                        ofsgpal8, fsgopal8, fsgipal8, pmslpal8, swapal8, xsrfpal8, &
!                        slimpal8, slimplw8, slimpsh8, slimplh8, gtpax8, hseapal8,  &
!                        begopal8, begipal8, rainspal8, snowspal8, bwgopal8,        &
!                        bwgipal8, int(cpl_ntrac, kind=8), int(drv_lnij, kind=8),   &
!                        int(lon1,kind=8), int(ilat,kind=8), int(nlat,kind=8), cpl_myproc, &
!                        int(luia,kind=8), int(khem,kind=8), int(npgg,kind=8), &
!                        int(k,kind=8), int(ngll,kind=8), int(ico2,kind=8))


   end do

   deallocate(cpl_var_glb)

   return
 end subroutine cpl_step

 end module cpl_step_mod
