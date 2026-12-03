
 module regrid_canamg_mod
  use, intrinsic :: iso_fortran_env, only: stdout => output_unit, real32, int32, real64
  use vGrid_Descriptors,  only: vgrid_descriptor, vgd_new, vgd_get, &
                                VGD_OK, vgd_free
  use mpi
  use nc_helpher
  use ccc_helpher
  use ESMF
  use canam_regrid_weights_mod, only: regrid_weights_t, regrid_weights_read, regrid_weights_write, &
                                      regrid_weights_fold_yinyang, regrid_weights_set_src_coords, &
                                      regrid_weights_set_dst_grid, regrid_weights_set_wind_rotation, &
                                      regrid_weights_row_sum_error, regrid_weights_n_uncovered, &
                                      regrid_weights_free, regrid_apply, regrid_rotate_winds
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan

  implicit none
  private
  public :: esmf_regrid_canamg, ni_g, nj_g

  ! Common Physics grid attributes/values
  integer :: nip, njp, ip1_surf, njpo2
  integer :: datyp, ig1, ig2, ig3, ig4, swa, lng, dltf, ubc, ex1, ex2, ex3
  character(len=12) :: etiket
  ! Dynamical core grid sizes
  integer :: nid, njd

  ! Staggered levels ip1 lists and vertical coordinates
  integer                        :: nkM, nkT, nkW, ip1vM_diag, ip1vT_diag, ip1vG_diag
  integer, dimension(:), pointer :: ip1vM, ip1vT, ip1vW
  real, dimension(:), pointer    :: hybm, hybt, hybg
  real(real64), dimension(:), pointer    :: coeff_a_m, coeff_a_t, coeff_b_m, coeff_b_t
  type(vgrid_descriptor)         :: vgd

  real, dimension(:,:), pointer :: grid_mask_sub, lat_out, lon_out
  real(kind=ESMF_KIND_R8), dimension(:,:), allocatable :: grid_mask_corr
  integer :: gdgem, gdgauss, nsubgrids
  integer, dimension(:),  allocatable :: subgridids
  character(len=1), dimension(:),  allocatable :: vert_dim_type
  integer :: exp_offset_hrs

  ! Target global uniform Gaussian grid (for Yin-Yang grid)
  integer :: ni_g = 360, nj_g = 180
  real, dimension(:,:), allocatable :: grid_mask_corr_r4

  ! Output grid sizes
  integer :: ni_out, nj_out

  logical :: write_netcdf_output = .false.
  logical :: write_cccma_output = .false.
  logical :: write_fst_output = .false.
  logical :: goddard_weighting
  logical :: goddard_weighting_corr
  character(len=6) :: regrid_type

  logical :: yinyang_grd_l, pres_levels_L

  ! Common ESMF grid and field definitions used for the ESMF regridding procedure
  type(ESMF_grid) :: esmf_yygrid1, esmf_yygrid2, esmf_gu   ! ESMF grid object
  type(ESMF_field) :: fld_fyin, fld_fyan, fld_fgu
  type(ESMF_routeHandle) :: erh_yin_to_gu, erh_yan_to_gu
  integer, dimension(2) :: grid_out_shape

  ! Precomputed-weights ("SMM") regridding: weights read from a file (regrid_method = 'SMM').
  ! The Goddard weights are folded into these weights, so fields are not pre-multiplied by them.
  type(regrid_weights_t) :: smm_weights
  ! Value given to lat-lon cells that no source point covers (NaN, as the ESMF path produces)
  real :: smm_fill_value

  ! Arrays to hold the ccc-formatted vertical pressure coordinate (with 99
  ! levelling information and exponent truncation in leading negative numbers)
  integer, dimension(:), allocatable :: ccc_therm_lev, ccc_mom_lev

  integer, parameter :: pres_nlevs = 26
  real, dimension(pres_nlevs), target :: pLevs = &
                [   1.00,   5.00,  10.00,  20.00,  30.00, 50.00,  70.00,  100.00, 150.00, &
                  175.00, 200.00, 225.00, 250.00, 300.00, 400.00, 500.00, 550.00, 600.00, &
                  700.00, 750.00, 800.00, 850.00, 900.00, 925.00, 950.00, 1000.000]
!  integer, parameter :: pres_nlevs = 39
!  real, dimension(pres_nlevs), target :: pLevs = &
!                [   0.03,   0.05,   0.07,   0.10,   0.15,   0.20,   0.30,   0.40,   0.50,   0.70, &
!                    1.00,   1.50,   2.00,   3.00,   5.00,   7.00,  10.00,  15.00,  20.00,  30.00, &
!                   50.00,  70.00,  80.00,  90.00, 100.00, 115.00, 130.00, 150.00, 170.00, 200.00, &
!                  250.00, 300.00, 400.00, 500.00, 600.00, 700.00, 850.00, 925.00, 1000.000]
!
  integer, parameter :: cmam_plevs=63, cmam_modlev=80
  real, dimension(cmam_plevs), target :: CMAMplevs = &
               [0.0007, 0.001, 0.0015, 0.002, 0.003, 0.004, 0.005, 0.007,  &
                0.01  , 0.015, 0.02  , 0.03 , 0.04 , 0.05 , 0.07 , 0.1  ,  &
                0.15  , 0.2  , 0.3   , 0.4  , 0.5  , 0.7  , 1.0  , 1.5  ,  &
                2.0   , 3.0  , 4.0   , 5.0  , 7.0  , 10.0 , 15.0 , 20.0 ,  &
                25.0  , 30.0 , 35.0  , 40.0 , 50.0 , 60.0 , 70.0 , 80.0 ,  &
                90.0  , 100.0, 115.0 , 130.0, 150.0, 170.0, 200.0, 250.0,  &
                285.0 , 300.0, 350.0 , 400.0, 450.0, 500.0, 600.0, 650.0,  &
                700.0 , 750.0, 780.0 , 800.0, 850.0, 925.0, 1000.0 ]
!
  integer, parameter :: cosp_nlevs = 40
  integer, dimension(cosp_nlevs), parameter :: cosplevs = &
               [240  , 720  , 1200 , 1680 , 2160 , 2640 , 3120 , 3600 ,  &
                4080 , 4560 , 5040 , 5520 , 6000 , 6480 , 6960 , 7440 ,  &
                7920 , 8400 , 8880 , 9360 , 9840 , 10320, 10800, 11280,  &
                11760, 12240, 12720, 13200, 13680, 14160, 14640, 15120,  &
                15600, 16080, 16560, 17040, 17520, 18000, 18480, 18960]
  integer, parameter :: soil_nlevs = 20
  real, dimension(soil_nlevs), target :: soillevs = &
               [0.1, 0.2, 0.3, 0.4, 0.5, 0.6,  0.7,  0.8,  0.9,  1.0, &
                1.2, 1.6, 2.2, 3.0, 4.0, 7.0, 12.0, 22.0, 42.0, 62.0]
  integer, parameter :: num_pfts = 9
  integer, parameter :: len_land_pft = 30
  character(len=len_land_pft), dimension(num_pfts) :: land_pfts = &
                   ["Needleleaf evergreen trees    ", "Needleleaf deciduous trees    ", &
                    "Broadleaf evergreen trees     ", "Broadleaf deciduous cold trees", &
                    "Broadleaf deciduous dry trees ", "C3 crops                      ", &
                    "C4 crops                      ", "C3 grasses                    ", &
                    "C4 grasses                    " ]

 contains

  ! Extract and regrid all the fields for every file in Path_workdir_S/model/
 subroutine esmf_regrid_canamg(Path_workdir_S, segment_date, runStartDate, exp_Date,  &
                               indx, total_days, out_file_format, level_type,         &
                               nc_deflate_L, regrid_method, weights_file,             &
                               write_weights, weights_only, weights_src_file)
  use read_outcfg_vars, only: Outd_var_S, Outp_var_S, &
                              Outd_allvar_max, Outp_allvar_max, &
                              invariant_output_hour => hour_int

  implicit none

  character(len=*),  intent(in) :: Path_workdir_S
  character(len=10), intent(in) :: segment_date
  character(len=10), intent(in) :: runStartDate
  character(len=10), intent(in) :: exp_Date
  integer,           intent(in) :: indx
  integer,           intent(in) :: total_days
  character(len=3),  intent(in) :: out_file_format
  character(len=5),  intent(in) :: level_type
  logical,           intent(in) :: nc_deflate_L
  character(len=*),  intent(in) :: regrid_method    !< 'ESMF' (default) or 'SMM' (precomputed weights from weights_file)
  character(len=*),  intent(in) :: weights_file     !< Weight file: read with 'SMM', written with write_weights
  logical,           intent(in) :: write_weights    !< Also write the ESMF regridding as a weight file (ESMF mode only)
  logical,           intent(in) :: weights_only     !< Stop after writing the weight file
  character(len=*),  intent(in) :: weights_src_file !< With weights_only: the model output file (with GMSK)
                                                    !! that defines the grid

  ! Local parameters
  integer, parameter :: LONG_CHAR = 1024
  ! Days in a month
  integer, dimension(12), parameter :: month_days = &
                          [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]

  ! Local variables
  integer :: irank, isize, isub, hour_int
  integer :: err, fdin, nrec, nix, njx, nk, ip1, ip2
  integer :: xoffset, yoffset
  integer :: maxlevs

  integer, dimension(:), allocatable :: cccLevs
  real, dimension(:, :, :), pointer :: fld3D
  real, dimension(:, :),  allocatable, target :: lat_sub1, lon_sub1, lat_sub2, lon_sub2
  real, dimension(:, :),  allocatable :: x_bounds, y_bounds, lat_bounds, lon_bounds
  real, dimension(:, :),  allocatable, target :: ones, grid_mask
  real, dimension(ni_g, nj_g), target :: lat_g, lon_g
  real, dimension(ni_g, nj_g) :: area_g, grid_mask_int_yan, grid_mask_int_yin
  real, dimension(:), pointer :: vert_cord, lev_bnds
  real(real64), dimension(:), pointer :: hyb_a_ptr, hyb_b_ptr
  character(len=4) :: nomvar, itc_S
  character(len=2) :: isub_s
  character(len=2) :: level_s
  character(len=LONG_CHAR) :: infile, nc_outdir, outputdir, file_prefix

  integer :: itc, iv, ncidx, wcount, rc, ii, jj
  integer :: nlevs, fkey
  integer :: therm_nlevs, mom_nlevs
  integer :: last_hr, start_hr, each_mpi_length, nsteps, offset_hrs, imnt
  real    :: ntime

  logical :: do_datetime, file_exists
!  character(len=15) :: datetime_c

  integer, parameter :: num_phy_wind_flds = 36
  integer, parameter :: num_dyn_wind_flds = 2
  integer, parameter :: num_invariant_flds = 7
  integer, dimension(num_phy_wind_flds) :: wncidp
  integer, dimension(num_dyn_wind_flds) :: wncidd
  character(len=4), dimension(num_phy_wind_flds) :: phy_wind_flds
  character(len=4), dimension(num_dyn_wind_flds) :: dyn_wind_flds
  character(len=4), dimension(num_invariant_flds) :: invariant_flds
  integer :: total_output_vars

  ! External functions
  integer, external :: fstinf, fstinl, fstlir, fstprm
  integer, external :: ezqkdef, ezdefset, ezget_nsubgrids, ezget_subgridids, &
                       ezsint, ezsetopt, ezsetval, gdll, gdrls, gdllfxy

  pres_levels_L = (level_type(1:4) == "pres")

  select case (out_file_format)
     case ("ncf")
        write_netcdf_output = .true.
     case ("fst")
        write_fst_output = .true.
     case ("ccc")
        write_cccma_output = .true.
     case default
        write_netcdf_output = .true.
  end select
  goddard_weighting = .true.
  goddard_weighting_corr = .true.
  regrid_type = "ESMF"
  select case (trim(regrid_method))
     case ("ESMF")
        regrid_type = "ESMF"
     case ("SMM")
        regrid_type = "SMM"
        if (len_trim(weights_file) == 0) then
           write(stdout, *) "regrid_canamg_mod.F90: regrid_method = 'SMM' needs weights_file"
           stop 1
        end if
     case default
        write(stdout, *) "regrid_canamg_mod.F90: unknown regrid_method '", trim(regrid_method), &
                         "' (expected 'ESMF' or 'SMM')"
        stop 1
  end select
  if ((write_weights .or. weights_only) .and. regrid_type /= "ESMF") then
     write(stdout, *) "regrid_canamg_mod.F90: write_weights and weights_only need regrid_method = 'ESMF'"
     stop 1
  end if
  if ((write_weights .or. weights_only) .and. len_trim(weights_file) == 0) then
     write(stdout, *) "regrid_canamg_mod.F90: write_weights and weights_only need weights_file"
     stop 1
  end if
  if (weights_only .and. len_trim(weights_src_file) == 0) then
     write(stdout, *) "regrid_canamg_mod.F90: weights_only needs weights_src_file (a model output file with GMSK)"
     stop 1
  end if
  smm_fill_value = ieee_value(smm_fill_value, ieee_quiet_nan)

  call MPI_Comm_rank(MPI_COMM_WORLD, irank, err)
  call MPI_Comm_size(MPI_COMM_WORLD, isize, err)

  call Ignore_LeapYear()

  ! Open the first model output file to
  if (weights_only) then
     infile = weights_src_file
  else
     write(itc_S, "(i4.4)") invariant_output_hour
     infile = trim(Path_workdir_S) // "/input/model/" // runStartDate // "_0000" // itc_S
  end if
  call open_fstfile(fdin, nrec, infile, 'RND+OLD+R/O', 'RND')

  ! Model (Physics) grid parameters
  call define_model_yygrid_parameters(fdin, irank, offset_hrs, regrid_type, exp_Date, segment_date, imnt)
  if ((write_weights .or. weights_only) .and. .not. yinyang_grd_l) then
     write(stdout, *) "regrid_canamg_mod.F90: weight files can only be made for Yin-Yang ('U') grids"
     stop 1
  end if

  ! The following segment converts the vertical level information into the
  ! ccc-formatted output information for the vertical grid
  therm_nlevs = size(hybt) - 1
  mom_nlevs = size(hybm) - 1
  if (.not. pres_levels_L) then
     if (write_netcdf_output) then
        allocate(ccc_therm_lev(nkM), ccc_mom_lev(nkM))
        ccc_therm_lev(1:nkM) = 1
        ccc_mom_lev(1:nkM) = 1
     else
        ccc_therm_lev = convert_hybrid_to_cccma(hybt(1:therm_nlevs))
        ccc_mom_lev = convert_hybrid_to_cccma(hybm(1:mom_nlevs))
     end if
  end if

  hour_int = 1
  if (indx < 1 .or. indx > 12) then
     each_mpi_length = total_days / isize
     start_hr = (irank * each_mpi_length * 24) + hour_int
     last_hr = start_hr + (each_mpi_length * 24) - hour_int !8760
     if (irank == (isize - 1)) last_hr = total_days * 24
     isub = irank
  else
     start_hr = hour_int + offset_hrs
     last_hr = offset_hrs + (month_days(imnt) * 24)
     isub = indx
  end if

  if (yinyang_grd_l) then
     ni_out = ni_g ; nj_out = nj_g
  else
     ni_out = nip ; nj_out = njp
  end if

  ! Estimate the lat/lon bounds coordinates for the output grid
  !if (regrid_type(1:4) == "ESMF" .or. write_netcdf_output) then
     allocate(x_bounds(ni_out+1,nj_out+1), y_bounds(ni_out+1,nj_out+1))
     allocate(lon_bounds(ni_out+1,nj_out+1), lat_bounds(ni_out+1,nj_out+1))
     ! Define boundary points (in units of grid cells)
     do jj = 1, nj_out+1
        do ii = 1, ni_out+1
           x_bounds(ii, jj) = ii - 0.5
           y_bounds(ii, jj) = jj - 0.5
        end do
     end do
  !end if

  if (yinyang_grd_l) then
     ! Setup the target GU - global uniform (gaussian) grid
     gdgauss = ezqkdef(ni_g, nj_g, 'A', 0, 0, 0, 0, 0)
     err = gdll(gdgauss, lat_g, lon_g)
     lon_g = lon_g + 0.5 ! Add 0.5 degree offset
     lat_out => lat_g
     lon_out => lon_g

     ! Get lat/lon at the boundaries.
     err = gdllfxy(gdgauss, lat_bounds, lon_bounds, x_bounds, y_bounds, (ni_out+1)*(nj_out+1))
     lon_bounds = lon_bounds + 0.5 ! Add 0.5 degree offset
     if (regrid_type(1:4) == "ESMF") then
        ! Estimate the grid cell area for the global uniform grid, for ESMF grid setup
        grid_out_shape = [ni_g, nj_g]

        call calc_glb_uniform_grid_area(lon_g, lat_g, area_g, ni_g, nj_g)
        call define_esmf_grid("1peri", "gu grid", esmf_gu, ni_g, nj_g, lon_g, lat_g, area_g, &
                              lon_bounds, lat_bounds)

     else if (regrid_type(1:3) /= "SMM") then

        ! Set interpolation and extrapolation options for ezscint
        err = ezsetopt('INTERP_DEGREE', 'LINEAR')
        err = ezsetval('EXTRAP_VALUE', 0.0)
        err = ezsetopt('EXTRAP_DEGREE', 'VALUE')
     end if

     ! Setup the Yin-Yang individual sub-grid
     ! Useful for ESMF regridding each sub-grid to target grid, as well as for wind rotation purposes
     allocate(lon_sub1(nip, njpo2), lat_sub1(nip, njpo2))
     allocate(lon_sub2(nip, njpo2), lat_sub2(nip, njpo2))
     err = gdll(subgridids(1), lat_sub1, lon_sub1)
     err = gdll(subgridids(2), lat_sub2, lon_sub2)

     ! Read the grid mask (the "Goddard weight") from the model output file
     allocate(grid_mask(nip, njp), stat=err)
     err = fstlir(grid_mask, fdin, nix, njx, nk, -1, ' ', -1, -1, -1, ' ', 'GMSK')
     if (goddard_weighting) then
        grid_mask_sub(1:nix, 1:njx/2) => grid_mask(1:nix, 1:njx/2)
     else
        allocate(ones(nix, njx/2))
        ones = 1.0
        grid_mask_sub => ones
     end if

     if (.not. goddard_weighting) then
        goddard_weighting_corr = .false.
     end if

     if (regrid_type(1:4) == "ESMF") then
        ! Define ESMF fields and setup Goddard weight correction field (based on the Physics grid),
        ! returning the route routehandles
        allocate(grid_mask_corr(ni_g, nj_g), stat=err)
        call yyg_esmf_fields_definition(grid_mask_sub, goddard_weighting_corr, &
                                        erh_yan_to_gu, erh_yin_to_gu)

        ! Optionally save this regridding as a weight file (before the land masks are added
        ! to the grids, so the weights are computed exactly as the route handles were)
        if (write_weights .or. weights_only) then
           call generate_regrid_weights(weights_file, infile, grid_mask_sub, &
                                        lat_sub1, lon_sub1, lat_sub2, lon_sub2, &
                                        lon_g, lat_g, lon_bounds, lat_bounds, area_g)
        end if
        if (weights_only) then
           call close_fstfile(fdin)
           call ESMF_FieldRegridRelease(erh_yan_to_gu, rc=rc)
           call ESMF_FieldRegridRelease(erh_yin_to_gu, rc=rc)
           call ESMF_Finalize(endflag=ESMF_END_KEEPMPI, rc=rc)
           err = gdrls(gdgem)
           err = gdrls(gdgauss)
           write(stdout, *) "regrid_canamg_mod.F90: weight file written: ", trim(weights_file)
           write(isub_s, "(i2.2)") isub
           call system("rm -f error_status_" // trim(level_type) // "_" // isub_s)
           return
        end if

        ! Update the Yin-Yang ESMF grids with land masks
        call yyg_esmf_add_land_mask(fdin, nip, njp)

       ! call yyg_esmf_fields_definition(grid_mask_sub, goddard_weighting_corr, &
       !                                 erh_yan_masked, erh_yin_masked)
     else if (regrid_type(1:3) == "SMM") then
        ! Precomputed weights. The Goddard weights are folded into them, so the fields must
        ! not be multiplied by GMSK when they are read.
        call regrid_weights_read(smm_weights, weights_file)
        call check_smm_weights(smm_weights, grid_mask, lat_sub1, lon_sub1, lat_sub2, lon_sub2)
        if (.not. allocated(ones)) then
           allocate(ones(nip, njpo2))
           ones = 1.0
        end if
        grid_mask_sub => ones
        write(stdout, *) "regrid_canamg_mod.F90: regridding with precomputed weights from ", trim(weights_file)
     else
        allocate(grid_mask_corr_r4(ni_g, nj_g))
        if (goddard_weighting_corr) then
           err = ezdefset(gdgauss, subgridids(1))
           err = ezsint(grid_mask_int_yin, grid_mask_sub)
           err = ezdefset(gdgauss, subgridids(2))
           err = ezsint(grid_mask_int_yan, grid_mask_sub)
           grid_mask_corr_r4 = grid_mask_int_yin + grid_mask_int_yan
        else if (goddard_weighting) then
           err = ezdefset(gdgauss, gdgem)
           grid_mask_corr_r4 = 1.0
        end if
     end if

  else
     ! For LAM grids
     allocate(lon_sub1(nip, njp), lat_sub1(nip, njp))
     err = gdll(gdgem, lat_sub1, lon_sub1)
     lat_out => lat_sub1
     lon_out => lon_sub1
     ! Get lat/lon at the boundaries.
     err = gdllfxy(gdgem, lat_bounds, lon_bounds, x_bounds, y_bounds, (ni_out+1)*(nj_out+1))
  end if
  if (allocated(x_bounds)) deallocate(x_bounds, y_bounds)

  ! Setup the netCDF/ccc/FST output properties
  total_output_vars = Outp_allvar_max + Outd_allvar_max + num_invariant_flds
  write(stdout, *) 'regrid_canamg_mod.F90: total number of vars:', total_output_vars
  allocate(vert_dim_type(total_output_vars))
  !
  nsteps = int((last_hr - start_hr) / hour_int) + 1
  outputdir = trim(Path_workdir_S) // "/output/" // trim(level_type)
  if (write_netcdf_output) then
     outputdir = trim(outputdir) // "/ncdir/"// runStartDate
     call ncf_alloc(total_output_vars, isub, outputdir, exp_Date, nsteps, pres_levels_L, &
                    nc_deflate_L)
  else
     outputdir = trim(outputdir) // "/gsdir/"// runStartDate
     call ccc_alloc(total_output_vars, isub, outputdir)
  end if

  ! Model dynamical core grid dimensions nid and njd, using the model orography 'ME' data
  nomvar = "ME  "
  fkey = fstinf(fdin, nid, njd, nk, -1, ' ', -1, -1, -1, ' ', nomvar)

  do_datetime = .true.

  maxlevs = nkM * 2
  allocate(fld3D(nip, njp, maxlevs), stat=err)
  allocate(cccLevs(maxlevs))

  if (pres_levels_L) then
     file_prefix = trim(Path_workdir_S) // "/input/pres/" // runStartDate // "_0000"

  else
     file_prefix = trim(Path_workdir_S) // "/input/model/" // runStartDate // "_0000"

     ! Read the needed model invariant fields from the step 0 model output
     invariant_flds = ['DPTH', 'DZG ', 'PORG', 'FLND', 'FLKR', 'FLKU', 'PORF']
     xoffset = 0 ; yoffset = 0
     do iv = 1, num_invariant_flds
        nomvar = invariant_flds(iv)

        call read_field(nomvar, fld3D, cccLevs, nlevs, fdin, nip, njp, &
                        maxlevs, xoffset, yoffset, do_datetime, ntime, iv)
        call write_field(nomvar, fld3D, cccLevs, maxlevs, nlevs, ntime, iv)
     end do
  end if
  write(stdout, *) "regrid_canamg_mod.F90: file_prefix: ", trim(file_prefix)

  call close_fstfile(fdin)

  ! Main body of the program that loops through all the specified model output
  ! files to perform regridding of all output fields from YYG to global uniform
  ! grid
  phy_wind_flds = ['SU  ', 'SV  ', 'UFS ', 'VFS ', 'OUFS', 'OVFS', &
                   'UFSI', 'VFSI', 'UFSO', 'VFSO', 'UFII', 'VFII', &
                   'SUL ', 'SVL ', 'UAI ', 'VAI ', '3H22', '3H23', &
                   '3H35', '3H36', 'SWXU', 'SWXV', '6H07', '6H08', &
                   '6I02', '6I03', '1I02', '1I03', '1I04', '1I05', &
                   'IT01', 'IT02', 'IT03', 'IT04', '6I07', '6I08' ]
  dyn_wind_flds = ['UU  ', 'VV  ']

  write(6, *) 'regrid_canamg_mod.F90: start_hr, last_hr   :', start_hr, last_hr
  write(6, *) 'regrid_canamg_mod.F90: hour_int, offset_hrs:',hour_int,offset_hrs
  do itc = start_hr, last_hr, hour_int
     ! Open input and output files
     write(itc_S, "(i4.4)") itc
     infile = trim(file_prefix) // itc_S
     inquire(file=infile, exist=file_exists)
     if (.not. file_exists) cycle

     call open_fstfile(fdin, nrec, infile, 'RND+OLD+R/O', 'RND')

     do_datetime = .true.

     ! Loop over all Physics fields
     xoffset = 0 ; yoffset = 0
     wncidp = -1
     do iv = 1, Outp_allvar_max
        nomvar = Outp_var_S(iv)

        ncidx = iv + num_invariant_flds
        if (any(nomvar == phy_wind_flds)) then
           wcount = findloc(phy_wind_flds, value=nomvar, dim=1)
           wncidp(wcount) = ncidx
           cycle
        end if

        call read_field(nomvar, fld3D, cccLevs, nlevs, fdin, nip, njp, &
                        maxlevs, xoffset, yoffset, do_datetime, ntime, ncidx)
        call write_field(nomvar, fld3D, cccLevs, maxlevs, nlevs, ntime, ncidx)

     end do
     ! Read, regrid and write out the regridded wind (vector) fields separately
     call read_wind_fields(phy_wind_flds, num_phy_wind_flds, subgridids, nsubgrids, &
                           lat_sub1, lon_sub1, lat_sub2, lon_sub2, &
                           fdin, nip, njp, xoffset, yoffset, wncidp, do_datetime)

     ! Loop over all dynamics fields
     xoffset = 2 ; yoffset = 2
     wncidd = -1
     do iv = 1, Outd_allvar_max

        nomvar = Outd_var_S(iv)
        ncidx = iv + Outp_allvar_max + num_invariant_flds
        if (any(nomvar == dyn_wind_flds)) then
           wcount = findloc(dyn_wind_flds, value=nomvar, dim=1)
           wncidd(wcount) = ncidx
           cycle
        end if

        call read_field(nomvar, fld3D, cccLevs, nlevs, fdin, nid, njd, &
                        maxlevs, xoffset, yoffset, do_datetime, ntime, ncidx)
        call write_field(nomvar, fld3D, cccLevs, maxlevs, nlevs, ntime, ncidx)

     end do
     call read_wind_fields(dyn_wind_flds, num_dyn_wind_flds, subgridids, nsubgrids, &
                           lat_sub1, lon_sub1, lat_sub2, lon_sub2, &
                           fdin, nid, njd, xoffset, yoffset, wncidd, do_datetime)

     do_datetime = .true.
     write(stdout,*) 'regrid_canamg_mod.F90: End of step: ',itc !,' ',datetime_c

     ! Close input and output files
     call close_fstfile(fdin)
  end do

  ! Release the route handle
  if (yinyang_grd_l .and. regrid_type(1:4) == "ESMF") then
     call ESMF_FieldRegridRelease(erh_yan_to_gu, rc=rc)
     call ESMF_FieldRegridRelease(erh_yin_to_gu, rc=rc)
  end if

  if (write_netcdf_output) then
     ! Write the various dimensions metadata to the netCDF file attributes
     nullify(vert_cord, hyb_a_ptr, hyb_b_ptr)
     do iv = 1, total_output_vars
         level_s = vert_dim_type(iv)
         lev_bnds => null()
         select case(level_s)
           case('P') ! Field on pressure level
             nlevs = pres_nlevs
             vert_cord(1:nlevs) => pLevs(1:nlevs)
           case('C') ! Field on pressure levels for CMAM (high top model)
             nlevs = cmam_plevs
             vert_cord(1:nlevs) => CMAMplevs(1:nlevs)
           case('G') ! Field on both thermodynamic and momentum levels
             nlevs = (therm_nlevs - 1) + (mom_nlevs - 1)
             vert_cord(1:nlevs) => hybg(1:nlevs)
           case('T', 'E') ! Field on thermodynamic level
             nlevs = therm_nlevs - 1
             vert_cord(1:nlevs) => hybt(1:nlevs)
             lev_bnds(1:nlevs) => hybm(1:nlevs)
             hyb_a_ptr(1:nlevs) => coeff_a_t(1:nlevs)
             hyb_b_ptr(1:nlevs) => coeff_b_t(1:nlevs)
           case('M') ! Field on momentum level
             nlevs = mom_nlevs - 1
             vert_cord(1:nlevs) => hybm(1:nlevs)
             lev_bnds(1:nlevs) => hybt(1:nlevs)
             hyb_a_ptr(1:nlevs) => coeff_a_m(1:nlevs)
             hyb_b_ptr(1:nlevs) => coeff_b_m(1:nlevs)
           case('S') ! Field on soil level
             nlevs = soil_nlevs
             vert_cord(1:nlevs) => soillevs(1:nlevs)
           case('V') ! Field on soil level
             nlevs = num_pfts
             vert_cord(1:nlevs) => null()
           case default
             nlevs = 0
             vert_cord => null()
         end select

         if (level_s == "V") then
            call ncf_close(iv, ni_out, nj_out, nlevs, lon_out, lat_out,  &
                           lon_bounds, lat_bounds, level_s, vert_cord, lev_bnds, &
                           hyb_a_ptr, hyb_b_ptr, len_land_pft, land_pfts)
         else
            call ncf_close(iv, ni_out, nj_out, nlevs, lon_out, lat_out,  &
                           lon_bounds, lat_bounds, level_s, vert_cord, lev_bnds, &
                           hyb_a_ptr, hyb_b_ptr, len_land_pft)
         end if
     end do
  else
     do iv = 1, ncidx
        call ccc_close(iv)
     end do
  end if

  if (yinyang_grd_l) then
     deallocate (grid_mask, stat=err)
     deallocate(subgridids, lat_sub1, lon_sub1, lat_sub2, lon_sub2, stat=err)
     if (allocated(ones)) deallocate(ones, stat=err)
  else
     deallocate(lon_sub1, lat_sub1, stat=err)
  end if
  deallocate(lon_bounds, lat_bounds)
  deallocate(fld3D, stat=err)
  deallocate(cccLevs)
  if (.not. pres_levels_L) deallocate(ccc_mom_lev, ccc_therm_lev)

  if (regrid_type(1:4) == "ESMF") then
     call ESMF_Finalize(endflag=ESMF_END_KEEPMPI, rc=rc)
  else if (regrid_type(1:3) == "SMM") then
     call regrid_weights_free(smm_weights)
  else if (yinyang_grd_l) then
     if (allocated(grid_mask_corr_r4)) deallocate(grid_mask_corr_r4)
  end if

  !  Release ezscint grid
  err = gdrls(gdgem)
  err = gdrls(gdgauss)

  ! Remove the error status file to signifiy that the program successfully ran till completion
  write(isub_s, "(i2.2)") isub
  call system("rm -f error_status_" // trim(level_type) // "_" // isub_s)

  return
 end subroutine esmf_regrid_canamg

!!============================================================================
 subroutine define_model_yygrid_parameters(fdin, irank, offset_hours, regrid_type, &
                                           exp_start_date, segmentStart_S, imonth)
   implicit none
!
    integer,          intent(in)    :: fdin
    integer,          intent(in)    :: irank
    integer,          intent(out)   :: offset_hours
    integer,          intent(out)   :: imonth
    character(len=6), intent(inout) :: regrid_type  ! default is "ESMF"
    character(len=10), intent(in)   :: segmentStart_S
    character(len=10), intent(in)   :: exp_start_date
!
    ! Local variables
    integer :: err, fkey, dateo, deet, npas, nbits, nx, ny, nk, ip1, ip2, ip3
    integer :: ii, jj
    integer :: esmfComm, rc
    real(kind=8) :: nhours
    integer :: cmcdate, dat1, dat2, iyear

    character(len=1) :: typvar, grtyp
    character(len=4) :: nomvar
    character(len=4) :: rank_S
!
    real, dimension(:, :),  allocatable, target :: lat, lon, cell_area
    real, dimension(:, :),  allocatable :: x_bounds, y_bounds, lat_bounds, lon_bounds
    real, dimension(:, :),  pointer :: lat_sub1, lon_sub1, lat_sub2, lon_sub2, &
                                       area_sub1, area_sub2

    ! External functions
    integer, external :: fstinf, fstlir, fstprm, fstluk, newdate
    integer, external :: ezqkdef, ezget_nsubgrids, ezget_subgridids, gdll, gdllfxy
!
    ! Model Staggered 3D Vertical level attributes
    err = vgd_new(vgd, unit=fdin, format='fst')
    if (err /= VGD_OK) then
       print*, 'regrid_canamg error: cannot access the coordinate descriptor'
       stop
    end if
    ! Read in hybrid vertical level information
    if (vgd_get(vgd, 'VCDM - vertical coordinate (m)', hybm) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'VCDT - vertical coordinate (t)', hybt) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'CA_M - vertical A coefficient (m)', coeff_a_m) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'CB_M - vertical B coefficient (m)', coeff_b_m) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'CA_T - vertical A coefficient (t)', coeff_a_t) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'CB_T - vertical B coefficient (t)', coeff_b_t) /= VGD_OK) err = -1

    if (vgd_get(vgd, 'VIPM - level ip1 list (m)', ip1vM) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'VIPT - level ip1 list (t)', ip1vT) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'VIPW - level ip1 list (w)', ip1vW) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'DIPM - IP1 of diagnostic level (m)', ip1vM_diag) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'DIPT - IP1 of diagnostic level (t)', ip1vT_diag) /= VGD_OK) err = -1
  ! if (vgd_get(vgd, 'DIPW - IP1 of diagnostic level (w)', ip1vW_diag) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'NL_M - number of momentum levels', nkM) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'NL_T - number of thermodynamic levels', nkT) /= VGD_OK) err = -1
    if (vgd_get(vgd, 'NL_W - number of thermodynamic levels', nkW) /= VGD_OK) err = -1
    ip1vG_diag = ip1vM(nkM - 1)
    allocate(hybg(nkM + nkT))

    nomvar = "DX  "
    fkey = fstinf(fdin, nip, njp, nk, -1, ' ', -1, -1, -1, ' ', nomvar)
    err = fstprm(fkey, dateo, deet, npas, nip, njp, nk, nbits, datyp, &
                 ip1, ip2, ip3, typvar, nomvar, etiket, grtyp,        &
                 ig1, ig2, ig3, ig4, swa, lng, dltf, ubc, ex1, ex2, ex3)
    ip1_surf = ip1

    gdgem = ezqkdef(nip, njp, grtyp, ig1, ig2, ig3, ig4, fdin)

    read(exp_start_date, fmt='(I8.8, I2.2)') dat1, dat2
    dat2 = dat2 * 1000000
    err = newdate(cmcdate, dat1, dat2, 3)
    call difdatr(dateo, cmcdate, nhours)  ! Number of hours since Jan 1st of iyear
    exp_offset_hrs = nint(nhours)
    write(stdout, *) ' Experiment start date: ', exp_start_date, dat1, dat2, cmcdate, exp_offset_hrs

    read(segmentStart_S, fmt='(I8.8, I2.2)') dat1, dat2
    dat2 = dat2 * 1000000
    err = newdate(cmcdate, dat1, dat2, 3)
    call difdatr(cmcdate, dateo, nhours)  ! Number of hours since start of run
    offset_hours = nint(nhours)
    write(stdout, *) 'Segment start date: ', segmentStart_S, dat1, dat2, cmcdate, offset_hours
    read(segmentStart_S(5:6), fmt='(I2.2)') imonth

    if (grtyp /= "U") then
       yinyang_grd_l = .false.
       regrid_type = "NONE"
       njpo2 = njp

       return
    else
       yinyang_grd_l = .true.
       njpo2 = njp/2

       nsubgrids = ezget_nsubgrids(gdgem)
       allocate(subgridids(nsubgrids))
       err = ezget_subgridids(gdgem, subgridids)
    end if

    if (regrid_type(1:4) == "ESMF") then
       ! Initialize the ESMF subsystem, while nesting ESMF on a single subset of
       ! each MPI rank to avoid ESM splitting data
       write(rank_S, "(i4.4)") irank
       call MPI_Comm_split(MPI_COMM_WORLD, irank, 0, esmfComm, err)
       call ESMF_Initialize(mpiCommunicator=esmfComm, &
                            defaultlogfilename="regrid_esmf_log_"//rank_S//".log", &
                            logkindflag=ESMF_LOGKIND_Multi_On_Error, rc=rc)
       if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)

       allocate(lon(nip, njp), lat(nip, njp), cell_area(nip, njp), stat=err)

       err = fstluk(cell_area, fkey, nx, ny, nk)
       !err = fstlir(lat, fdin, nx, ny, nk, -1, ' ', -1, -1, -1, ' ', 'LA')
       !err = fstlir(lon, fdin, nx, ny, nk, -1, ' ', -1, -1, -1, ' ', 'LO')
       err = gdll(gdgem, lat, lon)

       lon_sub1(1:nip, 1:njpo2) => lon(1:nip, 1:njpo2)
       lat_sub1(1:nip, 1:njpo2) => lat(1:nip, 1:njpo2)
       lon_sub2(1:nip, 1:njpo2) => lon(1:nip, (njpo2+1):njp)
       lat_sub2(1:nip, 1:njpo2) => lat(1:nip, (njpo2+1):njp)
       area_sub1(1:nip, 1:njpo2) => cell_area(1:nip, 1:njpo2)
       area_sub2(1:nip, 1:njpo2) => cell_area(1:nip, (njpo2+1):njp)

       allocate(x_bounds(nip+1,njpo2+1), y_bounds(nip+1,njpo2+1))
       allocate(lon_bounds(nip+1,njpo2+1), lat_bounds(nip+1,njpo2+1))
       ! Define boundary points (in units of grid cells)
       do jj = 1, njpo2+1
          do ii = 1, nip+1
             x_bounds(ii, jj) = ii - 0.5
             y_bounds(ii, jj) = jj - 0.5
          end do
       end do
       ! Get lat/lon at the boundaries.
       err = gdllfxy(subgridids(1), lat_bounds, lon_bounds, x_bounds, y_bounds, (nip+1)*(njpo2+1))
       call define_esmf_grid("noperi", "yin grid", esmf_yygrid1, nip, njpo2, lon_sub1, lat_sub1, &
                             area_sub1, lon_bounds, lat_bounds)

       err = gdllfxy(subgridids(2), lat_bounds, lon_bounds, x_bounds, y_bounds, (nip+1)*(njpo2+1))
       call define_esmf_grid("noperi", "yan grid", esmf_yygrid2, nip, njpo2, lon_sub2, lat_sub2, &
                             area_sub2, lon_bounds, lat_bounds)

       deallocate(lat, lon, cell_area)
       deallocate(x_bounds, y_bounds, lon_bounds, lat_bounds)
    end if

    return
 end subroutine define_model_yygrid_parameters

!============================================================================
 subroutine read_wind_fields(wind_flds, num_wind_flds, gridids, ngrids, &
                             lat1, lon1, lat2, lon2, &
                             iunit, ni, nj, xoff, yoff, wncid, calc_datetime_l)
  implicit none

  integer, intent(in) :: num_wind_flds
  integer, intent(in) :: ngrids
  integer, intent(in) :: ni, nj
  integer, intent(in) :: iunit
  integer, intent(in) :: xoff, yoff
  integer, dimension(num_wind_flds), intent(in) :: wncid
  real, dimension(nip, njpo2), intent(in) :: lat1, lon1, lat2, lon2
  integer, dimension(ngrids), intent(in) :: gridids
  character(len=4), dimension(num_wind_flds) :: wind_flds
  logical, intent(inout) :: calc_datetime_l
 ! character(len=15), intent(inout) :: date_time_c

  character(len=4) :: var1, var2
  real, dimension(nip, njpo2) :: zwnd, mwnd
  real, dimension(nip, njpo2) :: zwndrot, mwndrot
  real, dimension(nip, njp, nkM) :: field1, field2
  integer :: nlevs, npts
  integer :: ncidx1, ncidx2
  integer :: ik, nw, ier
  integer, dimension(nkM) :: cccLevs
  real :: nseconds

  integer, external :: gdlluvfuv

  npts = nip * njpo2
  do nw = 1, num_wind_flds, 2
     ! First check if this wind field is available in the list of output variables
     if (wncid(nw) < 1 .or. wncid(nw+1) < 1) cycle

     var1 = wind_flds(nw)
     ncidx1 = wncid(nw)
     call read_field(var1, field1, cccLevs, nlevs, iunit, ni, nj, nkM, &
                     xoff, yoff, calc_datetime_l, nseconds, ncidx1)
     ! No point in continuing if the first field of the pair is not found
     if (nlevs == 0) cycle

     var2 = wind_flds(nw + 1)
     ncidx2 = wncid(nw + 1)
     call read_field(var2, field2, cccLevs, nlevs, iunit, ni, nj, nkM, &
                     xoff, yoff, calc_datetime_l, nseconds, ncidx2)
     if (nlevs == 0) cycle
     ! Rotate the wind fields, sub-grid by sub-grid, level by level

     if (yinyang_grd_l) then
        do ik = 1, nlevs
           ! First sub (Yin) grid
           zwnd(1:nip, 1:njpo2) = field1(1:nip, 1:njpo2, ik)
           mwnd(1:nip, 1:njpo2) = field2(1:nip, 1:njpo2, ik)
           ier = gdlluvfuv(gridids(1), zwndrot, mwndrot, zwnd, mwnd, lat1, lon1, npts)
           field1(1:nip, 1:njpo2, ik) = zwndrot(1:nip, 1:njpo2)
           field2(1:nip, 1:njpo2, ik) = mwndrot(1:nip, 1:njpo2)
           ! Second sub (Yang) grid
           zwnd(1:nip, 1:njpo2) = field1(1:nip, (njpo2+1):njp, ik)
           mwnd(1:nip, 1:njpo2) = field2(1:nip, (njpo2+1):njp, ik)
           ier = gdlluvfuv(gridids(2), zwndrot, mwndrot, zwnd, mwnd, lat2, lon2, npts)
           field1(1:nip, (njpo2+1):njp, ik) = zwndrot(1:nip, 1:njpo2)
           field2(1:nip, (njpo2+1):njp, ik) = mwndrot(1:nip, 1:njpo2)
        end do
     else
        ! Single LAM ("Z") grid
        do ik = 1, nlevs
           zwnd(1:nip, 1:njpo2) = field1(1:nip, 1:njpo2, ik)
           mwnd(1:nip, 1:njpo2) = field2(1:nip, 1:njpo2, ik)
           ier = gdlluvfuv(gdgem, zwndrot, mwndrot, zwnd, mwnd, lat1, lon1, npts)
           field1(1:nip, 1:njpo2, ik) = zwndrot(1:nip, 1:njpo2)
           field2(1:nip, 1:njpo2, ik) = mwndrot(1:nip, 1:njpo2)
        end do
     end if

     call write_field(var1, field1, cccLevs, nkM, nlevs, nseconds, ncidx1)
     call write_field(var2, field2, cccLevs, nkM, nlevs, nseconds, ncidx2)
  end do

  return
 end subroutine read_wind_fields

!============================================================================
 subroutine read_field(flabel, fvar, ccclevels, nlevs, iun, ni, nj, &
                       nvk, xoffset, yoffset, calc_datetime, ntime, ncidx)
   implicit none

   integer, intent(in)  :: iun, ni, nj, nvk
   integer, intent(in)  :: xoffset, yoffset
   integer, intent(in)  :: ncidx
   integer, intent(out) :: nlevs
   integer, dimension(nvk), intent(out) :: ccclevels  ! 5-digit ccc level codes
   real, dimension(nip, njp, nvk), intent(out) :: fvar
   character(len=4), intent(in)  :: flabel
   logical, intent(inout) :: calc_datetime
  ! character(len=15), intent(out) :: datetime_s
   real, intent(out) :: ntime

   character(len=1) :: typvarx, grtyp
   character(len=4) :: nomvar
   character(len=12) :: etiketx
   integer :: dateox, deetx, npasx, nbitsx, datypx, nx, ny, nz, ip1, ip2x, ip3x, &
              ig1x, ig2x, ig3x, ig4x, swax, lngx, dltfx, ubcx, ex1x, ex2x, ex3x
   integer :: nkeys, idatev, datev, hhmmss00
   integer :: err, ik, jk
   integer :: istart, iend, jstart, jend, jstart2, jend2
   integer :: testIP1_M, testIP1_T
   logical :: is_thermo, is_mom, is_vwind, is_GZ_diag, is_CMAM
   integer, dimension(nvk) :: keys
   integer, dimension(nvk) :: ip1s
   integer, dimension(nvk) :: ip1_indx
   real, dimension(ni, nj) :: fvar2D
   real :: jdat
   real(kind=real64) :: nhours
   character(len=15) :: datetime_s
   integer, external :: fstinl, fstluk, fstprm, fstlir, fstlis, newdate

   ! Physics thermodynamic fields on flux interface ("alevhalf" vertical coordinate)
   character(len=4), dimension(4) :: alevhalf_vars = ['DMC ', 'DMCD', 'DMCU', 'SMC ']

   nlevs = 0

   vert_dim_type(ncidx) = '$'
   err = fstinl(iun, nx, ny, nz, -1, '', -1, -1, -1, '', flabel, keys, nkeys, nvk)
   if (err < 0) then
      write(*, *) 'fstinl error;', err, nkeys, nvk, flabel
      stop 1
   end if
   if (nkeys < 1) return

   if (trim(flabel) == 'WW' .and. (.not. pres_levels_L)) then
      is_vwind = .true.
   else
      is_vwind = .false.
   end if
   is_thermo = .false.
   is_mom = .false.
   is_GZ_diag = .false.
   is_CMAM = .false.
   ip1s = -999

   istart = 1 + xoffset ; iend = ni - xoffset
   if (yinyang_grd_l) then
      jstart = 1 + yoffset ; jend = nj/2 - yoffset
      jstart2 = nj / 2 + 1 + yoffset ; jend2 = nj - yoffset
      if ((iend - istart + 1) /= nip .or. (jend - jstart + 1) /= njpo2 .or. &
          (jend2 - jstart2 + 1) /= njpo2 ) then
         write(stdout, *) 'Expected output field dimensions do not match the Physics grid ', nomvar
         write(stdout, *) istart, iend, jstart, jend, jstart2, jend2, xoffset, yoffset
         write(stdout, *) nx, ny, ni, nj, nip, njp
         stop
      end if
   else
     jstart = 1 + yoffset ; jend = nj - yoffset
   end if
   jk = 0
   do ik = 1, nkeys
      err = fstprm(keys(ik), dateox, deetx, npasx, nx, ny, nz, nbitsx, datypx, &
                   ip1, ip2x, ip3x, typvarx, nomvar, etiketx, grtyp,           &
                   ig1x, ig2x, ig3x, ig4x, swax, lngx, dltfx, ubcx, ex1x, ex2x, ex3x)

      ip1s(ik) = ip1
      ! Determine if thermodynamic or momentum diagnostic level exist
!!      if (ip1 == ip1vT(1) .and. nkeys >= (nKT - 2)) then
!      if (ip1 == ip1vT_diag) then
!         is_thermo = .true.
!         cycle
!      end if
!!      if (ip1 == ip1vM(1) .and. nkeys >= (nKM - 2)) then
!      if (ip1 == ip1vM_diag) then
!         is_mom = .true.
!         cycle
!      end if
      if (pres_levels_L) then
         vert_dim_type(ncidx) = 'P'

      else !if (.not. pres_levels_L) then
         testIP1_T = findloc(ip1vT, value=ip1, dim=1)
         testIP1_M = findloc(ip1vM, value=ip1, dim=1)

         if (ip1 == ip1vT_diag .or. testIP1_T > 0) then
            is_thermo = .true.
            if (ip1 == ip1vT_diag) cycle
         end if
         if (ip1 == ip1vM_diag .or. testIP1_M > 0) then
            is_mom = .true.
            if (ip1 == ip1vM_diag) cycle
         end if
      end if

      if (ip1 == ip1vG_diag .and. nkeys >= (nkT - 2)) then
         is_GZ_diag = .true.
         cycle
      end if

      jk = jk + 1

   end do  ! end loop over all keys

   nhours = dble(npasx * deetx) / 3600.0d0
   if (write_cccma_output) then
      ntime = real(npasx)
   else
      ntime = nint(nhours) + exp_offset_hrs
   end if
   if (.not. calc_datetime) then
      call incdatr(idatev, dateox, nhours)
      err = newdate(idatev, datev, hhmmss00, -3)

      write(datetime_s, "(i8.8, a1, i6.6)") datev, ".", hhmmss00/100
      calc_datetime = .true.
   end if

   if (is_GZ_diag) then
      is_mom = .false. ; is_thermo = .false.
      ! Extract only the thermodynamic levels from GZ
      if (trim(flabel) == 'GZ') then
         is_thermo = .true.
         is_GZ_diag = .false.
      end if
   end if

   if (jk == 0) return

   if (jk == 1) then
      ip1_indx(1) = 1
      ccclevels(1) = 1
   else
      call reorder_keys(ip1s, ip1_indx, ccclevels, nkeys, nvk, &
                        is_mom, is_thermo, is_vwind, is_GZ_diag)

   end if

   ! Re-arrange the data on the vertical axis based on the sorted levels
   nlevs = 0
   do ik = 1, nkeys
      jk = ip1_indx(ik)
      if (jk < 1) cycle

      nlevs = nlevs + 1
      err = fstluk(fvar2D, keys(ik), nx, ny, nz)

      if (yinyang_grd_l) then
         fvar(1:nip, 1:njpo2, jk) = fvar2D(istart:iend, jstart:jend) * grid_mask_sub(1:nip, 1:njpo2)
         fvar(1:nip, (njpo2+1):njp, jk) = fvar2D(istart:iend, jstart2:jend2) * grid_mask_sub(1:nip, 1:njpo2)
      else
         fvar(1:nip, 1:njpo2, jk) = fvar2D(istart:iend, jstart:jend)
      end if
   end do

   if (nlevs == soil_nlevs) vert_dim_type(ncidx) = 'S' ! Assumes a land scheme field with soil levels
   if (nlevs == num_pfts) vert_dim_type(ncidx) = 'V' ! Assumes a land scheme field with PFTS

   ! For CMAM input (80 model levels), want CMAM-worthy pressure level output
   ! (on 63 p-levs). Here I assume only CMAM is written to 63 pressure levels;
   ! may need revisiting if anyone else goes crazy with tons of levels.
   if ( pres_levels_L .and. nlevs==cmam_plevs ) vert_dim_type(ncidx) = 'C'

   ! Reset "is_mom" and "is_thermo" for fields that we want to produce on both set of levels
   if (is_GZ_diag ) vert_dim_type(ncidx) = 'G'
   if (is_thermo) vert_dim_type(ncidx) = 'T'
   if (is_mom) vert_dim_type(ncidx) = 'M'
   if (any(flabel == alevhalf_vars)) vert_dim_type(ncidx) = 'E'
   if (nlevs > 1 .and. vert_dim_type(ncidx) == '$') vert_dim_type(ncidx) = 'L'

   return
 end subroutine read_field

!============================================================================
 subroutine open_fstfile(file_unit, nrecords, file_name, file_type, options)
   implicit none

!  Arguments
   integer, intent(out) :: file_unit
   integer, intent(out) :: nrecords
   character(len=*), intent(in) :: file_name
   character(len=*), intent(in) :: file_type
   character(len=*), intent(in) :: options

!  External functions
   integer, external :: fnom, fstouv

   file_unit = 0
   if (fnom (file_unit, trim(file_name), trim(file_type), 0) < 0) then
      write(stdout, *) '### Error in open_fstfile ###'
      write(stdout, *) '# fnom failed for:', trim(file_name)
      write(stdout, *) '###           ABORT          ###'
      call qqexit(1)
   end if
   nrecords = fstouv(file_unit, trim(options))
   if (nrecords < 0) then
      write(stdout, *) '### Error in open_fstfile ###'
      write(stdout, *) '# fstouv failed for:', trim(file_name)
      write(stdout, *) '###           ABORT          ###'
      call qqexit(1)
   end if

   return
 end subroutine open_fstfile

!============================================================================
 subroutine close_fstfile(file_unit)
   implicit none

   integer, intent(in) :: file_unit
   integer err

   integer, external :: fclos, fstfrm

   err = 0
   err = min(err, fstfrm(file_unit))
   err = min(err, fclos(file_unit))

   return
 end subroutine close_fstfile

!============================================================================
 subroutine write_field(flabel, fvar, ccclevels, nvk, nlevs, ntime, ncid)
   implicit none

   integer, intent(in)  :: nlevs, nvk, ncid
   integer, dimension(nvk), intent(in) :: ccclevels
   real, dimension(nip, njp, nvk), intent(in), target :: fvar
   character(len=4),  intent(in) :: flabel
   real, intent(in) :: ntime

   ! Diagnostic tracer fields to be split by levels into different labels
   character(len=4), dimension(6) :: tracer_diags = ['VIXX', 'VMXX', 'VSXX', &
                                                     'XFXX', 'XKXX', 'XLXX']
   ! Diagnostic COSP fields on set cosp_nlevs
   character(len=4), dimension(6) :: cosp_diags = ['CLPP', 'CLPM', 'CLCP', &
                                                   'CLCM', 'CIPP', 'CIPM']
   integer :: err, ik, jk
   real, dimension(ni_out, nj_out) :: outfld, outfld_yin, outfld_yan
   real, dimension(ni_out, nj_out, nlevs), target :: fvar_g
   real, dimension(:, :), pointer :: fvar2D
   real, dimension(nip, njpo2) :: fvar2D_yin, fvar2D_yan

   integer, dimension(nlevs) :: levels_enc
   character(len=4) :: olabl
   character(len=2) :: zz
   logical :: split_levels
   logical :: is_cosp_l

   real, parameter :: tnams = 273.16
   real, parameter :: knots2ms = 0.514444
   real, parameter :: grav = 9.8
   integer, external :: ezdefset, ezsint

   if (nlevs < 1) return

   split_levels = any(flabel == tracer_diags)
   is_cosp_l = any(flabel == cosp_diags)

   if (yinyang_grd_l) then
      do ik = 1, nlevs
         fvar2D_yin(1:nip, 1:njpo2) = fvar(1:nip, 1:njpo2, ik)
         fvar2D_yan(1:nip, 1:njpo2) = fvar(1:nip, (njpo2+1):njp, ik)

         if (regrid_type(1:4) == "ESMF") then
            ! Do the "operational" full remap and correction
            call regrid_yg_field_esmf(fvar2D_yin, fvar2D_yan, outfld, ni_g, nj_g)
         else if (regrid_type(1:3) == "SMM") then
            ! Precomputed weights over the full Yin-Yang array (Goddard weighting included)
            call regrid_apply(smm_weights, fvar(1:nip, 1:njp, ik), outfld, smm_fill_value)
         else
            err = ezdefset(gdgauss, subgridids(1))
            err = ezsint(outfld_yin, fvar2D_yin)
            err = ezdefset(gdgauss, subgridids(2))
            err = ezsint(outfld_yan, fvar2D_yan)
            outfld = (outfld_yin + outfld_yan) / grid_mask_corr_r4
         end if

         fvar_g(1:ni_out, 1:nj_out, ik) = outfld(1:ni_out, 1:nj_out)
      end do
   else
      do ik = 1, nlevs
         fvar_g(1:ni_out, 1:nj_out, jk) = fvar(1:nip, 1:njpo2, ik)
      end do
   end if

   ! Unit conversions
   select case (flabel)
      case ("TT")
        fvar_g = fvar_g + tnams    ! converts from deg. C to K
      case ("UU", "VV")
        fvar_g = fvar_g * knots2ms ! converts from knots to m/s2
      case ("GZ")
        fvar_g = fvar_g * 10.0     ! converts from dam to meters
   end select

   if (write_netcdf_output) then
      call ncf_def(flabel, ni_out, nj_out, nlevs, vert_dim_type(ncid), len_land_pft, ncid)
      call ncf_write(fvar_g, ni_out, nj_out, nlevs, ntime, ncid)
   else
      !if (split_levels) then
      !   do jk = 1, nlevs
      !      write(zz, '(i2.2)') jk
      !      olabl = flabel(1:2) // zz
      !      levels_enc(jk) = 1
      !      call ccc_write(fvar_g(:, :, jk:jk), ni_out, nj_out, 1, olabl, levels_enc(jk:jk), ntime, ncid)
      !   end do
      !else
         levels_enc(1:nlevs) = ccclevels(1:nlevs)
         if (is_cosp_l .and. (nlevs == cosp_nlevs)) then
            levels_enc(1:nlevs) = cosplevs(1:nlevs)
         end if

         ! Additionally unit conversion for ccc-format writes
         if (flabel(1:2) == "GZ") then
            fvar_g = fvar_g * grav     ! converts from meters to m2/s2
         else if (flabel(1:2) == "P0") then
            fvar_g = log(fvar_g)
         end if

         call ccc_write(fvar_g, ni_out, nj_out, nlevs, flabel, levels_enc, ntime, ncid)
      !end if
   end if

   return
 end subroutine write_field

!============================================================================
 subroutine reorder_keys(F_ip1s, F_ip1_ind, F_clevs, F_nkeys, nvk, &
                         is_mom, is_thermo, is_vwind, is_GZ_diag)
   implicit none

   integer, intent(in) :: F_nkeys, nvk
   logical, intent(in) :: is_mom, is_thermo, is_vwind, is_GZ_diag
   integer, dimension(nvk), intent(in)  :: F_ip1s    ! rpn level codes
   integer, dimension(nvk), intent(out) :: F_ip1_ind ! array of true ip1 indices
   integer, dimension(nvk), intent(out) :: F_clevs   ! ccc level codes

   character(len=12) :: dummy_S
   integer :: ip1_kind, jk, k, new_indx, nm
   real :: zp1

   if (F_nkeys == 1) return

   F_ip1_ind(:) = -1
   F_clevs(:) = -1
   if (pres_levels_L) then
      ip1_kind = 2
      do k = 1, F_nkeys
         ! cf /CanAM/gem/RPN_GEM/src/rpn-si/rmn/src/fstd98/convip_plus.f90
         call convip_plus(F_ip1s(k), zp1, ip1_kind, -1, dummy_S, .false.)

         if (F_nkeys == cmam_plevs) then ! use CMAM pressure levels
           if (F_ip1s(k) == 0) then      ! bad code for highest CMAM level
             new_indx = 1
           else
             new_indx = findloc(CMAMplevs, value=zp1, dim=1)
           endif
           F_clevs(new_indx) = CMAMplevs(new_indx)

         else   ! regular low-top pressure levels
           new_indx = findloc(pLevs, value=zp1, dim=1)
           F_clevs(new_indx) = pLevs(new_indx)
         endif
         F_ip1_ind(k) = new_indx
      end do
   else

      if (is_GZ_diag) then
         do k = 1, F_nkeys
            nm = findloc(ip1vM, value=F_ip1s(k), dim=1)
            if (nm < 1) cycle
            new_indx = (nm * 2) - 1
            F_ip1_ind(k) = new_indx
            F_clevs(new_indx) = ccc_mom_lev(nm)
            hybg(new_indx) = hybm(nm)
         end do
         do k = 1, F_nkeys
            nm = findloc(ip1vT, value=F_ip1s(k), dim=1)
            if (nm < 1) cycle
            new_indx = nm * 2
            F_ip1_ind(k) = new_indx
            F_clevs(new_indx) = ccc_therm_lev(nm)
            hybg(new_indx) = hybt(nm)
         end do
      else if (is_mom) then
         do k = 1, F_nkeys
            new_indx = findloc(ip1vM, value=F_ip1s(k), dim=1)
            if (new_indx < 1 .or. F_ip1s(k) == ip1vM_diag .or. hybm(new_indx) == 1.0) cycle
            F_ip1_ind(k) = new_indx
            F_clevs(new_indx) = ccc_mom_lev(new_indx)
         end do
      else if (is_thermo) then
         do k = 1, F_nkeys
            new_indx = findloc(ip1vT, value=F_ip1s(k), dim=1)
            if (new_indx < 1 .or. F_ip1s(k) == ip1vT_diag .or. hybt(new_indx) == 1.0) cycle
            F_ip1_ind(k) = new_indx
            F_clevs(new_indx) = ccc_therm_lev(new_indx)
         end do
      else if (is_vwind) then
         do k = 1, F_nkeys
            new_indx = findloc(ip1vW, value=F_ip1s(k), dim=1)
            if (new_indx < 1 .or. F_ip1s(k) == ip1vT_diag) cycle
            F_ip1_ind(k) = new_indx
            F_clevs(new_indx) = ccc_therm_lev(new_indx)
         end do
      else
         ip1_kind = 3
         call convip_plus(F_ip1s(1), zp1, ip1_kind, -1, dummy_S, .false.)
         if (ip1_kind /= 3) then
            ! Matching level encodings, or any level type that is not KIND_ARBITRARY return
            do k = 1, F_nkeys
               F_ip1_ind(k) = k
               F_clevs(k) = k
            end do
         else
            ! Non-matching level encodings, recorder the keys
            new_indx = nint(zp1)
            F_ip1_ind(1) = new_indx
            F_clevs(1) = 1
            do k = 2, F_nkeys
               call convip_plus(F_ip1s(k), zp1, ip1_kind, -1, dummy_S, .false.)
               new_indx = nint(zp1)
               F_ip1_ind(k) = new_indx
               F_clevs(k) = k
            end do
         end if
      end if
   end if

   return
 end subroutine reorder_keys

!============================================================================
 subroutine calc_glb_uniform_grid_area(lon, lat, area, nx, ny)
   implicit none

   integer, intent(in)  :: nx, ny
   real, dimension(nx, ny), intent(in)  :: lat, lon
   real, dimension(nx, ny), intent(out) :: area

   real, dimension(nx, ny) :: dx
   real, dimension(ny) :: dy
   real, parameter :: re = 6371220.0   !Earth radius
   real, parameter :: rad = 4.0*atan(1.0)/180.0
   real :: rr, dlon
   integer :: ii, jj

   rr     = re * rad
   dlon   = abs(lon(2,1) - lon(1,1)) * rr
   dx     = dlon * cos(lat(:,:) * rad)    !lat can have variable spacing
   dy(1)  = abs(lat(1,2)-lat(1,1))*rr
   do jj = 2, ny-1
      dy(jj) = abs(lat(1,jj+1) - lat(1,jj-1)) * rr * 0.5
   end do
   dy(ny) = abs(lat(1,ny) - lat(1,ny-1))*rr
   ! cell area function of latitude only
   do jj = 1, ny
      do ii = 1, nx
         area(ii, jj) = dx(ii, jj) * dy(jj)
      end do
   end do

   return
 end subroutine calc_glb_uniform_grid_area

!============================================================================
 subroutine define_esmf_grid(gridtype, gridname, my_esmf_grid, nx, ny, lons, lats, area, &
                             lon_bnds, lat_bnds)
   implicit none
   integer, parameter :: sp = real32
   character(*), intent(in) :: gridtype         ! Type ESM grid: either '1peri' or 'noperi'
   character(*), intent(in) :: gridname          ! Name of the grid in the ESMF object
   type(ESMF_Grid), intent(out) :: my_esmf_grid   ! ESMF grid object
   integer, intent(in) :: nx, ny
   real(sp), intent(in), dimension(nx,ny) :: lons  ! incoming lon at grid center
   real(sp), intent(in), dimension(nx,ny) :: lats  ! incoming lats at grid center
   real(sp), intent(in), dimension(nx,ny), optional :: area  ! optional incoming area

   real(sp), intent(in), dimension(nx+1,ny+1) :: lon_bnds  ! lon at grid corners
   real(sp), intent(in), dimension(nx+1,ny+1) :: lat_bnds  ! lats at grid corners
   real(ESMF_KIND_R8), pointer :: ptr_grid_mid_lon(:,:) => null()
   real(ESMF_KIND_R8), pointer :: ptr_grid_mid_lat(:,:) => null()
   real(ESMF_KIND_R8), pointer :: ptr_grid_corn_lon(:,:) => null()
   real(ESMF_KIND_R8), pointer :: ptr_grid_corn_lat(:,:) => null()
   real(ESMF_KIND_R8), pointer :: ptr_grid_area(:,:) => null()
   integer :: rc, ii, jj
   integer :: gdims(2)

   gdims = [nx, ny]
   select case(gridtype)
       case('noperi')
           ! Create a non-periodic grid object
           my_esmf_grid = ESMF_GridCreateNoPeriDim(maxIndex=gdims, &
                   coordSys=ESMF_COORDSYS_SPH_DEG, name=gridname, &
                   rc=rc)
           if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
       case('1peri')
           my_esmf_grid = ESMF_GridCreate1PeriDim(maxIndex=gdims, &
               coordSys=ESMF_COORDSYS_SPH_DEG, &
               indexflag=ESMF_INDEX_GLOBAL,    &
               name=gridname, rc=rc)
           if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
       case Default
           write(6, *) "define_esmf_grid: gridtype must be one of '1peri' or 'noperi'"
           stop
   end select
   ! Add center and corner coordinate references
   ! Add grid centers

   ! Add center storage
   call ESMF_GridAddCoord(my_esmf_grid, staggerloc=ESMF_STAGGERLOC_CENTER, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   ! Get a pointer array for cell center lons
   call ESMF_GridGetCoord(my_esmf_grid, coordDim=1, localDE=0, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, &
                           farrayPtr=ptr_grid_mid_lon, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   ptr_grid_mid_lon = real(lons(:,:), kind = ESMF_KIND_R8)

   !Get a pointer array for cell center lat
   call ESMF_GridGetCoord(my_esmf_grid, coordDim=2, localDE=0, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, &
                           farrayPtr=ptr_grid_mid_lat, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   ptr_grid_mid_lon = real(lats(:,:), kind = ESMF_KIND_R8)


   ! Add corner storage
   call ESMF_GridAddCoord(my_esmf_grid, staggerloc=ESMF_STAGGERLOC_CORNER, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   !--- Retrieve a pointer to the cell corner lon (dim 1) coordinate values
   !--- add assign these values using input data
   call ESMF_GridGetCoord(my_esmf_grid, coordDim=1, localDE=0, &
                          staggerloc=ESMF_STAGGERLOC_CORNER, &
                          farrayPtr=ptr_grid_corn_lon, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   ptr_grid_corn_lon = real(lon_bnds(:,:), kind = ESMF_KIND_R8)

   !--- Retrieve a pointer to the cell corner lat (dim 2) coordinate values
   !--- add assign these values using data read from the file
   call ESMF_GridGetCoord(my_esmf_grid, coordDim=2, localDE=0, &
                           staggerloc=ESMF_STAGGERLOC_CORNER, &
                           farrayPtr=ptr_grid_corn_lat, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   ptr_grid_corn_lat = real(lat_bnds(:,:), kind = ESMF_KIND_R8)

   ! Add an area reference, if it was passed
   if (present(area)) then
       call ESMF_GridAddItem(my_esmf_grid, itemflag=ESMF_GRIDITEM_AREA, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, rc=rc)
       call ESMF_GridGetItem(my_esmf_grid, &
                               staggerloc=ESMF_STAGGERLOC_CENTER, &
                               itemflag=ESMF_GRIDITEM_AREA, &
                               farrayPtr=ptr_grid_area, rc=rc)
       ptr_grid_area = real(area(:,:), kind = ESMF_KIND_R8)
   end if

   return
 end subroutine define_esmf_grid

!============================================================================
 subroutine define_esmf_field(grid, inarray, field)
   implicit none
   type(ESMF_grid), intent(in) :: grid
   type(ESMF_field), intent(out) :: field
   real(ESMF_KIND_R4), dimension(:,:), intent(in), optional :: inarray
   real(ESMF_KIND_R8), pointer :: ptr_esmf_var(:,:) => null()
   integer rc

   field = ESMF_FieldCreate(grid,              &
           staggerloc=ESMF_STAGGERLOC_CENTER,  &
           typekind=ESMF_TYPEKIND_R8,          &
           rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   if (present(inarray)) then
       call ESMF_FieldGet(field=field, farrayPtr=ptr_esmf_var, &
                         rc=rc)
       if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
       ptr_esmf_var(:,:) = real(inarray(:,:), kind=ESMF_KIND_R8)
   end if

   return
 end subroutine define_esmf_field

!============================================================================
 subroutine yyg_esmf_fields_definition(gweights, apply_goddard_correction, erh_yan_grid, erh_yin_grid)
   implicit none

   real(ESMF_KIND_R4), dimension(nip, njp/2), intent(in) :: gweights ! Goddard weights (same on the Yin and Yang grids)
   logical, intent(in)                                   :: apply_goddard_correction
   type(ESMF_routeHandle), intent(out) :: erh_yin_grid, erh_yan_grid

   type(ESMF_field) :: fld_gweights_yin, fld_gweights_yan, fld_correction
   type(ESMF_field) :: fgu_yan, fgu_yin

   real(ESMF_KIND_R8), dimension(:, :), allocatable :: tmp_correction
  ! Common pointer and array used for Goddard weighting correction
   real(ESMF_KIND_R8), dimension(:, :), pointer :: ptr_correction
   integer :: rc

   ! Yin field
   call define_esmf_field(esmf_yygrid1, gweights, fld_gweights_yin)
   call define_esmf_field(esmf_yygrid1, field=fld_fyin)

   ! Yang field
   call define_esmf_field(esmf_yygrid2, gweights, fld_gweights_yan)
   call define_esmf_field(esmf_yygrid2, field=fld_fyan)

   ! Yin field on global uniform (GU) grid
   call define_esmf_field(esmf_gu, field=fgu_yin)

   ! Yang field on global uniform (GU) grid
   call define_esmf_field(esmf_gu, field=fgu_yan)

   ! Global field
   ! Goddard weight correction
   call define_esmf_field(esmf_gu, field=fld_correction)
   ! summed Yin+Yang
   call define_esmf_field(esmf_gu, field=fld_fgu)

   ! Setup routehandles
   ! Yin to GU
   call ESMF_FieldRegridStore(srcField=fld_fyin, &
                              dstField=fgu_yin,  &
                             ! dstMaskValues=(/0/), &
                             ! srcMaskValues=(/1/), &
                              regridmethod=ESMF_REGRIDMETHOD_CONSERVE, &
                              normType=ESMF_NORMTYPE_FRACAREA, &
                              unmappedaction=ESMF_UNMAPPEDACTION_IGNORE, &
                              routeHandle=erh_yin_grid,   &
                              rc=rc)

   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)

   ! Yang to GU
   call ESMF_FieldRegridStore(srcField=fld_fyan, &
                              dstField=fgu_yan,  &
                            !   srcMaskValues=(/1/), &
                            !   dstMaskValues=(/0/), &
                              regridmethod=ESMF_REGRIDMETHOD_CONSERVE, &
                              normType=ESMF_NORMTYPE_FRACAREA, &
                              unmappedaction=ESMF_UNMAPPEDACTION_IGNORE, &
                              routeHandle=erh_yan_grid,   &
                              rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)

   ! Define a correction / rescaling of a YG->global remap. This correction term
   ! is used to rescale the sum of a Yin->global and Yang->global remap (on the global grid).
   ! The correction is defined on the target grid, and is made up of the
   ! sum of the Goddard weights, remapped from the Yin and Yang grids.
   !
   ! Allocate tmp storage based on the shape on the correction data
   allocate(tmp_correction(grid_out_shape(1), grid_out_shape(2)), stat=rc)

   if (apply_goddard_correction) then
      ! Get the pointer to the correction data
      call ESMF_FieldGet(field=fld_correction, farrayPtr=ptr_correction, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)

      ! Do the Yin regrid
      call ESMF_FieldRegrid(fld_gweights_yin, fld_correction, &
                            routeHandle=erh_yin_grid, zeroregion=ESMF_REGION_TOTAL,rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call ESMF_FieldGet(field=fld_correction, farrayPtr=ptr_correction, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
      tmp_correction(:,:) = ptr_correction(:,:)

      ! Do the Yang regrid
      call ESMF_FieldRegrid(fld_gweights_yan, fld_correction, &
                            routeHandle=erh_yan_grid, zeroregion=ESMF_REGION_TOTAL,rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call ESMF_FieldGet(field=fld_correction, farrayPtr=ptr_correction, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)

      ! Sum corrections on the global grid. This is what is ultimately returned for later use in the correction field.
      ptr_correction(:,:) =  ptr_correction(:,:) + tmp_correction(:,:)
      grid_mask_corr(:, :) = ptr_correction(:,:)
   else
      grid_mask_corr(:, :) = 1.0d0
   end if

   deallocate(tmp_correction)
   return
 end subroutine yyg_esmf_fields_definition

 subroutine yyg_esmf_add_land_mask(fdin, nip, njp)
   implicit none
!
    integer,  intent(in)  :: fdin
    integer,  intent(in)  :: nip, njp
!
    ! Local variables
    integer :: err, nx, ny, nk
    integer :: njpo2
    integer :: esmfComm, rc

 !
    real, dimension(nip, njp) :: fland
    integer, dimension(nip, njp), target :: flnd_int_mask
    integer, dimension(:, :), pointer :: flnd_yin, flnd_yan
    integer, dimension(:, :), pointer :: ptr_mask_data => null()

    ! External functions
    integer, external :: fstlir
!
    err = fstlir(fland, fdin, nx, ny, nk, -1, ' ', -1, -1, -1, ' ', 'FLND')
    ! Create land binary mask, baseddon FLND fraction
    flnd_int_mask = merge(0, 1, fland > 1.0e-6)

    njpo2 = njp * 0.5
    flnd_yin(1:nip, 1:njpo2) => flnd_int_mask(1:nip, 1:njpo2)
    flnd_yan(1:nip, 1:njpo2) => flnd_int_mask(1:nip, (njpo2+1):njp)

    ! Update the Yin and Yang ESMF grids with fland masks
    call ESMF_GridAddItem(esmf_yygrid1, itemflag=ESMF_GRIDITEM_MASK, &
                          staggerloc=ESMF_STAGGERLOC_CENTER, rc=rc)
    call ESMF_GridGetItem(esmf_yygrid1, itemflag=ESMF_GRIDITEM_MASK, &
                          staggerloc=ESMF_STAGGERLOC_CENTER, farrayPtr=ptr_mask_data, rc=rc)
    ptr_mask_data = flnd_yin(:,:)
    !
    call ESMF_GridAddItem(esmf_yygrid2, itemflag=ESMF_GRIDITEM_MASK, &
                          staggerloc=ESMF_STAGGERLOC_CENTER, rc=rc)
    call ESMF_GridGetItem(esmf_yygrid2, itemflag=ESMF_GRIDITEM_MASK, &
                          staggerloc=ESMF_STAGGERLOC_CENTER, farrayPtr=ptr_mask_data, rc=rc)
    ptr_mask_data = flnd_yan(:,:)

    return
 end subroutine yyg_esmf_add_land_mask

!============================================================================
 subroutine regrid_yg_field_esmf(inarray_yin, inarray_yan, out_array, nig, njg)
   ! Produce a corrected global field, remapped from Yin and Yang input fields to outfield, and corrected
   ! with a correction defined by "yg_remap_correction" (remapped Goddard weights)
   ! The result of this routine is a valid field on the global uniform grid.
   implicit none
   integer, intent(in) :: nig, njg
   real(ESMF_KIND_R4), dimension(nip,njp/2), intent(in)  :: inarray_yan, inarray_yin
   real(ESMF_KIND_R4), dimension(nig,njg), intent(out) :: out_array

   real(ESMF_KIND_R8), dimension(:,:), pointer :: ptr_esmf_var_yan => null()
   real(ESMF_KIND_R8), dimension(:,:), pointer :: ptr_esmf_var_yin => null()
   real(ESMF_KIND_R8), dimension(:,:), pointer :: ptr_outfield
   real(ESMF_KIND_R8), dimension(nig, njg) :: tmp_outfield
   integer :: rc

   ! Get the pointer to the input data
   call ESMF_FieldGet(field=fld_fyin, farrayPtr=ptr_esmf_var_yin, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   ptr_esmf_var_yin(:,:) = real(inarray_yin(:,:), kind=ESMF_KIND_R8)

   call ESMF_FieldGet(field=fld_fyan, farrayPtr=ptr_esmf_var_yan, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   ptr_esmf_var_yan(:,:) = real(inarray_yan(:,:), kind=ESMF_KIND_R8)

   ! Remap Yin to global and capture result
   call ESMF_FieldRegrid(fld_fyin, fld_fgu, &
                         routeHandle=erh_yin_to_gu, zeroregion=ESMF_REGION_TOTAL,rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   call ESMF_FieldGet(field=fld_fgu, farrayPtr=ptr_outfield, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   tmp_outfield(:,:) = ptr_outfield(:,:)   ! Store this result, as the pointer will get overwritten below.

   ! Remap Yang to global
   call ESMF_FieldRegrid(fld_fyan, fld_fgu, &
                         routeHandle=erh_yan_to_gu, zeroregion=ESMF_REGION_TOTAL,rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   call ESMF_FieldGet(field=fld_fgu, farrayPtr=ptr_outfield, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)

   ! Sum the result from both regrids, and apply the correction
   ptr_outfield(:,:) = (ptr_outfield(:,:) + tmp_outfield(:,:)) / grid_mask_corr(:,:)

   out_array(:, :) = real(ptr_outfield(:,:), kind=ESMF_KIND_R4)

   return
 end subroutine regrid_yg_field_esmf

!============================================================================
 !> Save the ESMF Yin-Yang -> lat-lon regridding, including the Goddard weighting and
 !! correction, as one precomputed weight matrix (with wind-rotation coefficients).
 !! The weights are checked against the route-handle result before they are written;
 !! the program stops if a check fails. See
 !! docs/source/development_plans/inline_netcdf_output.md, Phase 2.
 subroutine generate_regrid_weights(weights_path, source_file, gweights, lat1, lon1, lat2, lon2, &
                                    lon_gu, lat_gu, lon_bnds, lat_bnds, area_gu)
   implicit none

   character(len=*),                 intent(in) :: weights_path !< Weight file to write
   character(len=*),                 intent(in) :: source_file  !< Model output file that defines the grid
   real, dimension(nip, njpo2),      intent(in) :: gweights     !< Goddard weights (same on both panels)
   real, dimension(nip, njpo2),      intent(in) :: lat1         !< Yin-panel latitudes (degrees)
   real, dimension(nip, njpo2),      intent(in) :: lon1         !< Yin-panel longitudes (degrees)
   real, dimension(nip, njpo2),      intent(in) :: lat2         !< Yang-panel latitudes (degrees)
   real, dimension(nip, njpo2),      intent(in) :: lon2         !< Yang-panel longitudes (degrees)
   real, dimension(ni_g, nj_g),      intent(in) :: lon_gu       !< Lat-lon grid longitudes (degrees)
   real, dimension(ni_g, nj_g),      intent(in) :: lat_gu       !< Lat-lon grid latitudes (degrees)
   real, dimension(ni_g+1, nj_g+1),  intent(in) :: lon_bnds     !< Lat-lon grid vertex longitudes (degrees)
   real, dimension(ni_g+1, nj_g+1),  intent(in) :: lat_bnds     !< Lat-lon grid vertex latitudes (degrees)
   real, dimension(ni_g, nj_g),      intent(in) :: area_gu      !< Lat-lon grid cell areas (m2)

   ! Tolerances of the self-checks
   real(real64), parameter :: tol_row_sum = 1.0d-10   ! |sum_j S_ij - 1|
   real(real64), parameter :: tol_correction = 1.0d-9 ! Goddard correction vs ESMF, relative
   real(real64), parameter :: tol_field = 1.0d-5      ! Test field vs ESMF route handles, relative (float32)
   real(real64), parameter :: tol_wind = 1.0d-5       ! Rotated test winds vs gdlluvfuv, relative
   real(real64), parameter :: deg2rad = 3.14159265358979323846d0 / 180.0d0

   real(ESMF_KIND_R8),    dimension(:),   pointer :: yin_factors, yang_factors
   integer(ESMF_KIND_I4), dimension(:,:), pointer :: yin_index, yang_index
   type(regrid_weights_t) :: weights
   integer :: rc, ier, n_uncovered, npts, ipanel, j0, n_mismatch
   real(real64) :: row_err, corr_err, field_err, wind_err, max_ref, max_wind
   real(real64), dimension(:,:), allocatable :: lon_full, lat_full, r11, r12, r21, r22
   real, dimension(:,:), allocatable :: test_field, u_test, v_test, u_lib, v_lib, u_ref, v_ref
   real, dimension(:,:), allocatable :: f_yin, f_yan, uu, vv, ur, vr, lat_p, lon_p
   real, dimension(:,:), allocatable :: out_esmf, out_smm
   real :: nan_value
   logical :: failed
   character(len=256) :: check_summary

   integer, external :: gdlluvfuv

   nullify(yin_factors, yang_factors, yin_index, yang_index)
   nan_value = ieee_value(nan_value, ieee_quiet_nan)
   npts = nip * njpo2

   ! 1. The per-panel conservative weights, from the same ESMF call (same arguments) that
   !    built the route handles in yyg_esmf_fields_definition
   call ESMF_FieldRegridStore(srcField=fld_fyin, dstField=fld_fgu, &
                              regridmethod=ESMF_REGRIDMETHOD_CONSERVE, &
                              normType=ESMF_NORMTYPE_FRACAREA, &
                              unmappedaction=ESMF_UNMAPPEDACTION_IGNORE, &
                              factorList=yin_factors, factorIndexList=yin_index, &
                              rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)
   call ESMF_FieldRegridStore(srcField=fld_fyan, dstField=fld_fgu, &
                              regridmethod=ESMF_REGRIDMETHOD_CONSERVE, &
                              normType=ESMF_NORMTYPE_FRACAREA, &
                              unmappedaction=ESMF_UNMAPPEDACTION_IGNORE, &
                              factorList=yang_factors, factorIndexList=yang_index, &
                              rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(endflag=ESMF_END_ABORT)

   ! 2. Fold in the Goddard weights g and the correction c: S_ij = w_ij g_j / c_i
   call regrid_weights_fold_yinyang(weights, nip, njp, [ni_g, nj_g], yin_factors, yin_index, &
                                    yang_factors, yang_index, real(gweights, real64), n_uncovered)
   deallocate(yin_factors, yin_index, yang_factors, yang_index)

   ! 3. Grid metadata
   allocate(lon_full(nip, njp), lat_full(nip, njp))
   lon_full(:, 1:njpo2) = real(lon1, real64)
   lon_full(:, njpo2+1:njp) = real(lon2, real64)
   lat_full(:, 1:njpo2) = real(lat1, real64)
   lat_full(:, njpo2+1:njp) = real(lat2, real64)
   call regrid_weights_set_src_coords(weights, lon_full, lat_full)
   call regrid_weights_set_dst_grid(weights, real(lon_gu, real64), real(lat_gu, real64), &
                                    real(lon_bnds, real64), real(lat_bnds, real64), real(area_gu, real64))

   ! 4. Wind rotation: gdlluvfuv is linear at each point, so rotating the unit vectors
   !    gives its 2x2 matrix
   allocate(r11(nip, njp), r12(nip, njp), r21(nip, njp), r22(nip, njp))
   allocate(uu(nip, njpo2), vv(nip, njpo2), ur(nip, njpo2), vr(nip, njpo2))
   allocate(lat_p(nip, njpo2), lon_p(nip, njpo2))
   do ipanel = 1, 2
      call panel_coordinates(ipanel)
      j0 = (ipanel - 1) * njpo2
      uu = 1.0
      vv = 0.0
      ier = gdlluvfuv(subgridids(ipanel), ur, vr, uu, vv, lat_p, lon_p, npts)
      call check_gdlluvfuv(ier)
      r11(:, j0+1:j0+njpo2) = real(ur, real64)
      r21(:, j0+1:j0+njpo2) = real(vr, real64)
      uu = 0.0
      vv = 1.0
      ier = gdlluvfuv(subgridids(ipanel), ur, vr, uu, vv, lat_p, lon_p, npts)
      call check_gdlluvfuv(ier)
      r12(:, j0+1:j0+njpo2) = real(ur, real64)
      r22(:, j0+1:j0+njpo2) = real(vr, real64)
   end do
   call regrid_weights_set_wind_rotation(weights, r11, r12, r21, r22)
   deallocate(r11, r12, r21, r22)

   ! 5. Self-checks
   failed = .false.

   ! 5a. Rows sum to one, so a constant field is reproduced
   row_err = regrid_weights_row_sum_error(weights)
   if (row_err > tol_row_sum) failed = .true.

   ! 5b. The Goddard correction matches the one ESMF computed with the route handles
   !     (this also checks the source and destination index conventions)
   corr_err = maxval(abs(weights%goddard_corr_dst - reshape(grid_mask_corr, [ni_g * nj_g]))) / &
              max(maxval(abs(grid_mask_corr)), tiny(1.0d0))
   if (corr_err > tol_correction) failed = .true.

   ! 5c. An analytic field regridded with the weights matches the route-handle result
   allocate(test_field(nip, njp), f_yin(nip, njpo2), f_yan(nip, njpo2))
   allocate(out_esmf(ni_g, nj_g), out_smm(ni_g, nj_g))
   test_field = real(250.0d0 + 30.0d0 * cos(lat_full * deg2rad) * cos(2.0d0 * lon_full * deg2rad) &
                     + 15.0d0 * sin(lat_full * deg2rad) + 5.0d0 * sin(3.0d0 * lon_full * deg2rad))
   ! As read_field does: the ESMF path regrids fields already multiplied by the Goddard weights
   f_yin = test_field(:, 1:njpo2) * gweights
   f_yan = test_field(:, njpo2+1:njp) * gweights
   call regrid_yg_field_esmf(f_yin, f_yan, out_esmf, ni_g, nj_g)
   call regrid_apply(weights, test_field, out_smm, nan_value)
   n_mismatch = count(ieee_is_nan(out_esmf) .neqv. ieee_is_nan(out_smm))
   max_ref = maxval(abs(real(out_esmf, real64)), mask=.not. ieee_is_nan(out_esmf))
   field_err = maxval(abs(real(out_esmf, real64) - real(out_smm, real64)), &
                      mask=.not. (ieee_is_nan(out_esmf) .or. ieee_is_nan(out_smm))) / max(max_ref, tiny(1.0d0))
   if (n_mismatch > 0 .or. field_err > tol_field) failed = .true.

   ! 5d. The stored rotation reproduces gdlluvfuv on test winds
   allocate(u_test(nip, njp), v_test(nip, njp), u_lib(nip, njp), v_lib(nip, njp))
   allocate(u_ref(nip, njp), v_ref(nip, njp))
   u_test = real(10.0d0 * cos(lat_full * deg2rad) + 2.0d0 * sin(lon_full * deg2rad))
   v_test = real(5.0d0 * sin(2.0d0 * lat_full * deg2rad) - 3.0d0 * cos(lon_full * deg2rad))
   do ipanel = 1, 2
      call panel_coordinates(ipanel)
      j0 = (ipanel - 1) * njpo2
      uu = u_test(:, j0+1:j0+njpo2)
      vv = v_test(:, j0+1:j0+njpo2)
      ier = gdlluvfuv(subgridids(ipanel), ur, vr, uu, vv, lat_p, lon_p, npts)
      call check_gdlluvfuv(ier)
      u_ref(:, j0+1:j0+njpo2) = ur
      v_ref(:, j0+1:j0+njpo2) = vr
   end do
   u_lib = u_test
   v_lib = v_test
   call regrid_rotate_winds(weights, u_lib, v_lib)
   max_wind = maxval(sqrt(real(u_test, real64)**2 + real(v_test, real64)**2))
   wind_err = max(maxval(abs(real(u_lib, real64) - real(u_ref, real64))), &
                  maxval(abs(real(v_lib, real64) - real(v_ref, real64)))) / max(max_wind, tiny(1.0d0))
   if (wind_err > tol_wind) failed = .true.

   write(stdout, '(a)') ' regrid_canamg_mod.F90: weight-file self-checks'
   write(stdout, '(a, i0, a, i0)') '   source points: ', weights%n_src, ', destination points: ', weights%n_dst
   write(stdout, '(a, i0)') '   non-zero weights: ', weights%n_s
   write(stdout, '(a, i0)') '   destination cells covered by neither panel: ', n_uncovered
   write(stdout, '(a, es10.3, a, es8.1, a)') '   max |row sum - 1|                  : ', row_err, &
                                             ' (tolerance ', tol_row_sum, ')'
   write(stdout, '(a, es10.3, a, es8.1, a)') '   Goddard correction vs ESMF (rel.)  : ', corr_err, &
                                             ' (tolerance ', tol_correction, ')'
   write(stdout, '(a, es10.3, a, es8.1, a)') '   test field vs ESMF (rel.)          : ', field_err, &
                                             ' (tolerance ', tol_field, ')'
   write(stdout, '(a, i0)') '   cells undefined in one result only : ', n_mismatch
   write(stdout, '(a, es10.3, a, es8.1, a)') '   test winds vs gdlluvfuv (rel.)     : ', wind_err, &
                                             ' (tolerance ', tol_wind, ')'
   if (failed) then
      write(stdout, '(a)') ' regrid_canamg_mod.F90: weight-file self-checks FAILED; no file written'
      stop 1
   end if

   write(check_summary, '(a, es9.2, a, es9.2, a, es9.2, a, es9.2, a, i0)') &
        'max|row sum-1| = ', row_err, '; correction vs ESMF = ', corr_err, &
        '; test field vs ESMF = ', field_err, '; winds vs gdlluvfuv = ', wind_err, &
        '; uncovered cells = ', n_uncovered
   call regrid_weights_write(weights, weights_path, &
        [character(len=256) :: 'source_file', 'created_by', 'dst_grid', 'self_checks'], &
        [character(len=256) :: trim(source_file), 'canam_fst2nc (write_weights = .true.)', &
                               'global uniform grid from ezqkdef(ni, nj, ''A'', 0, 0, 0, 0), ' // &
                               'longitudes shifted by +0.5 degree', trim(check_summary)])
   call regrid_weights_free(weights)

   deallocate(lon_full, lat_full, test_field, f_yin, f_yan, out_esmf, out_smm)
   deallocate(u_test, v_test, u_lib, v_lib, u_ref, v_ref, uu, vv, ur, vr, lat_p, lon_p)

 contains

   !> Copy the coordinates of one panel into lat_p and lon_p.
   subroutine panel_coordinates(panel)
     integer, intent(in) :: panel !< 1 = Yin, 2 = Yang

     if (panel == 1) then
        lat_p = lat1
        lon_p = lon1
     else
        lat_p = lat2
        lon_p = lon2
     end if
   end subroutine panel_coordinates

   !> Stop if gdlluvfuv failed.
   subroutine check_gdlluvfuv(status)
     integer, intent(in) :: status !< Return code of gdlluvfuv

     if (status < 0) then
        write(stdout, *) 'regrid_canamg_mod.F90: gdlluvfuv failed while computing wind-rotation weights'
        stop 1
     end if
   end subroutine check_gdlluvfuv

 end subroutine generate_regrid_weights

!============================================================================
 !> Stop unless precomputed weights fit the grid of the model output being converted.
 subroutine check_smm_weights(weights, gmsk, lat1, lon1, lat2, lon2)
   implicit none

   type(regrid_weights_t),      intent(in) :: weights !< Weights read from weights_file
   real, dimension(nip, njp),   intent(in) :: gmsk    !< Goddard weights (GMSK) of the model output
   real, dimension(nip, njpo2), intent(in) :: lat1    !< Yin-panel latitudes (degrees)
   real, dimension(nip, njpo2), intent(in) :: lon1    !< Yin-panel longitudes (degrees)
   real, dimension(nip, njpo2), intent(in) :: lat2    !< Yang-panel latitudes (degrees)
   real, dimension(nip, njpo2), intent(in) :: lon2    !< Yang-panel longitudes (degrees)

   real(real64), parameter :: tol_goddard = 1.0d-6 ! Goddard weights are stored from float32 values
   real(real64), parameter :: tol_degrees = 1.0d-3 ! Coordinates are stored from float32 values
   integer :: npanel
   real(real64) :: err_g, err_lat, err_lon
   real(real64), dimension(:), allocatable :: lat_now, lon_now

   if (any(weights%src_dims /= [nip, njp]) .or. any(weights%dst_dims /= [ni_g, nj_g])) then
      write(stdout, '(a, 4(1x, i0))') ' regrid_canamg_mod.F90: weight file grids (src, dst):', &
                                      weights%src_dims, weights%dst_dims
      write(stdout, '(a, 4(1x, i0))') ' regrid_canamg_mod.F90: model and output grids:      ', &
                                      nip, njp, ni_g, nj_g
      write(stdout, *) 'regrid_canamg_mod.F90: the weight file was made for different grids'
      stop 1
   end if

   npanel = nip * njpo2
   if (allocated(weights%goddard_src)) then
      ! The converter uses the Yin-panel GMSK values on both panels
      err_g = maxval(abs(weights%goddard_src(1:npanel) - reshape(real(gmsk(:, 1:njpo2), real64), [npanel])))
      err_g = max(err_g, maxval(abs(weights%goddard_src(npanel+1:2*npanel) - &
                                    reshape(real(gmsk(:, 1:njpo2), real64), [npanel]))))
      if (err_g > tol_goddard) then
         write(stdout, *) 'regrid_canamg_mod.F90: weight-file Goddard weights differ from GMSK by ', err_g
         write(stdout, *) 'regrid_canamg_mod.F90: the weight file was made for a different grid'
         stop 1
      end if
   end if

   if (allocated(weights%src_lat) .and. allocated(weights%src_lon)) then
      allocate(lat_now(2 * npanel), lon_now(2 * npanel))
      lat_now(1:npanel) = reshape(real(lat1, real64), [npanel])
      lat_now(npanel+1:2*npanel) = reshape(real(lat2, real64), [npanel])
      lon_now(1:npanel) = reshape(real(lon1, real64), [npanel])
      lon_now(npanel+1:2*npanel) = reshape(real(lon2, real64), [npanel])
      err_lat = maxval(abs(weights%src_lat - lat_now))
      ! Longitude differences modulo 360 degrees; meaningless at the poles, so weight by cos(lat)
      err_lon = maxval(abs(modulo(weights%src_lon - lon_now + 180.0d0, 360.0d0) - 180.0d0) * &
                       cos(lat_now * 3.14159265358979323846d0 / 180.0d0))
      deallocate(lat_now, lon_now)
      if (err_lat > tol_degrees .or. err_lon > tol_degrees) then
         write(stdout, *) 'regrid_canamg_mod.F90: weight-file source coordinates differ by ', err_lat, err_lon
         write(stdout, *) 'regrid_canamg_mod.F90: the weight file was made for a different grid'
         stop 1
      end if
   end if

   if (regrid_weights_n_uncovered(weights) > 0) then
      write(stdout, *) 'regrid_canamg_mod.F90: warning: ', regrid_weights_n_uncovered(weights), &
                       ' output cells are not covered by the model grid and will be NaN'
   end if
 end subroutine check_smm_weights

 pure function convert_hybrid_to_cccma(hyb_levels) result(new_levels)
     ! Function to convert into old CCCma format
     implicit none
     real,    intent(in)  :: hyb_levels(:)
     integer, allocatable :: new_levels(:)

     integer :: nk, kk

     ! Variables required for lvcode_ep code snippet
     character (len=9) :: string
     integer :: iaaa, id3, ixp1
     real :: vc

     ! Size of input array
     nk = size(hyb_levels)

     ! Allocate internal arrays
     allocate(new_levels(nk))

     do kk = nk, 1, -1
       if (hyb_levels(kk) >= 0.1) then
           new_levels(kk) = nint(hyb_levels(kk) * 1.0e3)

       else if (hyb_levels(kk) < 0.1 .and. hyb_levels(kk) >= 0.01) then
         if (nk == cmam_modlev) then
           ! In-line a section of subroutine lvcode_ep.F90. It can't be called
           ! as a subroutine because it is not "pure"
           vc = 1000.0 * hyb_levels(kk)
           write (string, "(e9.3)") vc
           read  (string, "(4x,i1,4x)") id3

           if (id3 == 0) then
             new_levels(kk) = int(vc + 0.5e0)
           else
             read (string, "(2x,i3,1x,i3)") iaaa, ixp1
             new_levels(kk) = 99000 + iaaa
           endif

         else  ! regular CanAM
 !          new_levels(kk) = 99000 + nint(hyb_levels(kk) * 1.0e4) !99-level encoding
           new_levels(kk) = nint(hyb_levels(kk) * 1.0e3)
         endif

       elseif (hyb_levels(kk) < 0.01 .and. hyb_levels(kk) >= 0.001) then
          new_levels(kk) = 0 - nint(hyb_levels(kk) * 1.0e5)
       elseif (hyb_levels(kk) < 0.001 .and. hyb_levels(kk) >= 0.0001) then
          new_levels(kk) = -1000 - nint(hyb_levels(kk) * 1.0e6)
       elseif (hyb_levels(kk) < 0.0001 .and. hyb_levels(kk) >= 0.00001) then
          new_levels(kk) = -2000 - nint(hyb_levels(kk) * 1.0e7)
       elseif (hyb_levels(kk) < 0.00001 .and. hyb_levels(kk) >= 0.000001) then
          new_levels(kk) = -3000 - nint(hyb_levels(kk) * 1.0e8)
       elseif (hyb_levels(kk) < 0.000001 .and. hyb_levels(kk) >= 0.0000001) then
          new_levels(kk) = -4000 - nint(hyb_levels(kk) * 1.0e9)
       else
          new_levels(kk) = -5000 - nint(hyb_levels(kk) * 1.0e10)
       end if
     end do

 end function convert_hybrid_to_cccma

 end module regrid_canamg_mod
