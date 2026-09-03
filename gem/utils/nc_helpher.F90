 module nc_helpher
  use netcdf
  use, intrinsic :: iso_fortran_env, only: stdout => output_unit, real64

  integer, dimension(:), allocatable :: file_id
  integer, dimension(:), allocatable :: var_id
  integer, dimension(:), allocatable :: write_count
  real, dimension(:, :), allocatable, target :: time_array

  integer :: lon_var_id, lat_var_id, time_var_id, lon_bnds_id, lat_bnds_id
  integer :: plev_var_id, vlev_var_id, tlev_var_id, glev_var_id, alev_var_id, &
             slev_var_id, mlev_var_id, elev_var_id, hyb_a_id, hyb_b_id, lev_bnds_id
  character(len=19)   :: ncf_start_time
  character(len=1024) :: ncf_outdir
  logical :: is_pressure_L
  logical :: switch_nc_deflate
  integer, parameter :: nbnds2 = 2
  integer, parameter :: nbnds4 = 4
  logical :: grid_def_2d = .false.
  logical :: include_a_zfactor = .false.

  contains

  ! Check netCDF call error status
  subroutine nc_check(istatus)
   implicit none

   integer, intent(in) :: istatus

   !- If there is no error then simply return
   if (istatus /= NF90_NOERR) then
      !--- See what the netcdf libs have to say about this error
      write(stdout, '(a)') trim(adjustl(nf90_strerror(istatus)))
      stop
   end if

   return
  end subroutine nc_check

  subroutine ncf_alloc(num_allvars, rank, outdir, start_time, nsteps, pres_levels_L, nc_deflate_L)
   implicit none

   integer, intent(in) :: num_allvars
   integer, intent(in) :: rank
   integer, intent(in) :: nsteps
   logical, intent(in) :: pres_levels_L
   logical, intent(in) :: nc_deflate_L
   character(len=10),   intent(in) :: start_time  ! in YYYYMMDDHH
   character(len=1024), intent(in) :: outdir

   character(len=2) :: rank_s

   allocate(file_id(num_allvars))
   allocate(var_id(num_allvars))
   allocate(write_count(num_allvars))
   allocate(time_array(num_allvars, nsteps))

   file_id = -999
   write_count = 0

   write(rank_s, "(i2.2)") rank
   ncf_outdir = trim(outdir) // "_" // rank_s
   ! Time attribute in "YYYY-MM-DD HH:MM:SS" format
   ncf_start_time = start_time(1:4) // "-" // start_time(5:6) // "-" // start_time(7:8) &
                    & // " " // start_time(9:10) // ":00:00"
   !! Find better ways to avoid these next 2 lines
   call system("rm -rf " // trim(ncf_outdir))
   call system("mkdir -p " // trim(ncf_outdir))
   !!
   is_pressure_L = pres_levels_L
   switch_nc_deflate = nc_deflate_L

   return
  end subroutine ncf_alloc

  ! Create the netCDF file and define dimensions
  subroutine ncf_def(flabel, ni, nj, nlev, vert_typ, veg_type_len, fidx)
   implicit none

   integer, intent(in) :: ni, nj, nlev
   integer, intent(in) :: veg_type_len
   integer, intent(in) :: fidx
   character(len=1), intent(in) :: vert_typ
   character(len=4), intent(in) :: flabel

   character(len=1024) :: filename
   integer :: fid, vid, lev_var_id
   integer :: xdim_id, ydim_id, zdim_id, tdim_id, vdim_id, nbdim_id, zbdim_id, hyb_coeff_id
   integer, dimension(3) :: arr3d_dims
   integer, dimension(4) :: arr4d_dims
   character(len=40) :: lng_name
   character(len=50) :: std_name
   character(len=3)  :: unit_str
   character(len=8)  :: lev_dim_name
   logical :: file_exist

   filename = trim(ncf_outdir) // "/" // trim(flabel) // ".nc"
   inquire(file=trim(filename), exist=file_exist)

   ! if the file doesn't exist yet, create it and define the dimensions
   if (.not. file_exist) then

      ! Create the netCDF file
      call nc_check(nf90_create(filename, ior(NF90_NETCDF4,NF90_CLOBBER), fid))
      file_id(fidx) = fid

      ! Define the dimensions
      call nc_check(nf90_def_dim(fid, "lon", ni, xdim_id))
      call nc_check(nf90_def_dim(fid, "lat", nj, ydim_id))
      call nc_check(nf90_def_dim(fid, "time", nf90_unlimited, tdim_id))

      ! Define the horizontal coordinate variables
      if (grid_def_2d) then
         call nc_check(nf90_def_dim(fid, "bnds", nbnds4, nbdim_id))
         call nc_check(nf90_def_var(fid, "lon", NF90_FLOAT, [xdim_id, ydim_id], lon_var_id))
         call nc_check(nf90_def_var(fid, "lat", NF90_FLOAT, [xdim_id, ydim_id], lat_var_id))
         call nc_check(nf90_def_var(fid, "lon_bnds", NF90_FLOAT, [xdim_id, ydim_id, nbdim_id], &
                                    lon_bnds_id))
         call nc_check(nf90_def_var(fid, "lat_bnds", NF90_FLOAT, [xdim_id, ydim_id, nbdim_id], &
                                    lat_bnds_id))
      else
         call nc_check(nf90_def_dim(fid, "bnds", nbnds2, nbdim_id))
         call nc_check(nf90_def_var(fid, "lon", NF90_FLOAT, xdim_id, lon_var_id))
         call nc_check(nf90_def_var(fid, "lat", NF90_FLOAT, ydim_id, lat_var_id))
         call nc_check(nf90_def_var(fid, "lon_bnds", NF90_FLOAT, [xdim_id, nbdim_id], &
                                    lon_bnds_id))
         call nc_check(nf90_def_var(fid, "lat_bnds", NF90_FLOAT, [ydim_id, nbdim_id], &
                                    lat_bnds_id))
      end if
      ! Define the time coordinate variable
      call nc_check(nf90_def_var(fid, "time", NF90_FLOAT, tdim_id, time_var_id))
      call nc_check(nf90_put_att(fid, time_var_id, "units", "hours since " // ncf_start_time))
      call nc_check(nf90_put_att(fid, time_var_id, "calendar", "noleap"))

      ! Link the bounds variables to the lat/lon variables ---
      call nc_check(nf90_put_att(fid, lon_var_id, 'bounds', 'lon_bnds'))
      call nc_check(nf90_put_att(fid, lat_var_id, 'bounds', 'lat_bnds'))

      ! Define various model/pressure level dimensions and their respective attributes (if applicable)
      if (nlev > 1) then
         std_name = " "
         select case(vert_typ)
           case('P', 'C')    ! C indicates CMAM pressure levels
             unit_str = "hPa"
             lng_name = "Pressure Levels"
             lev_dim_name = "plev"
           case('S')
             unit_str = "m"
             lng_name = "Soil Depths"
             lev_dim_name = "sdepth"
           case('V')
             unit_str = ""
             lng_name = "Vegetation or Land Cover Type"
             lev_dim_name = "vegtype"
           case('T', 'M', 'G', 'E')
             unit_str = "1"
             std_name = "atmosphere_hybrid_sigma_ln_pressure_coordinate"
             lng_name = "hybrid sigma log-pressure coordinate"
             lev_dim_name = "alevel"
!           case('M')
!             unit_str = "unitless"
!             lng_name = "Momentum Model Hybrid Levels"
!             lev_dim_name = "alevel"
!           case('G')
!             unit_str = "unitless"
!             lng_name = "Mom+Therm Model Hybrid Levels"
!             lev_dim_name = "alevel"
           case default
             unit_str = "1"
             lng_name = "Model multi-levels"
             lev_dim_name = "level"
         end select

         if (vert_typ == 'E') lev_dim_name = "alevhalf"

         call nc_check(nf90_def_dim(fid, trim(lev_dim_name), nlev, zdim_id))
         if (vert_typ == 'V') then
            call nc_check(nf90_def_dim(fid, "vegtype_len", veg_type_len, vdim_id))
            call nc_check(nf90_def_var(fid, trim(lev_dim_name), NF90_CHAR, [vdim_id, zdim_id], lev_var_id))
         else
            call nc_check(nf90_def_var(fid, trim(lev_dim_name), NF90_FLOAT, zdim_id, lev_var_id))
         end if
         call nc_check(nf90_put_att(fid, lev_var_id, "units", trim(unit_str)))
         call nc_check(nf90_put_att(fid, lev_var_id, "long_name", trim(lng_name)))
         !if (std_name(1:1) /= " ") then
         if (vert_typ == "T" .or. vert_typ == "M" .or. vert_typ == "E") then !# Field on either therm. or mom. levels
            call nc_check(nf90_put_att(fid, lev_var_id, "standard_name", trim(std_name)))
            if (vert_typ == 'E') then
               call nc_check(nf90_put_att(fid, lev_var_id, "CMIP7_coordinate", "hybrid_sigma_ln_pressure_half"))
            else
               call nc_check(nf90_put_att(fid, lev_var_id, "CMIP7_coordinate", "hybrid_sigma_ln_pressure"))
            end if
            if (include_a_zfactor) then
               call nc_check(nf90_put_att(fid, lev_var_id, "formula", "ln(p) = ap + b*ln(ps)"))
               call nc_check(nf90_put_att(fid, lev_var_id, "formula_terms", "ap: ap b: b ps: ps"))
               call nc_check(nf90_def_var(fid, "ap", NF90_DOUBLE, zdim_id, hyb_a_id))
            else
               call nc_check(nf90_put_att(fid, lev_var_id, "formula", "p = p0*lev*(ps/p0)**b"))
               call nc_check(nf90_put_att(fid, lev_var_id, "formula_terms", "p0: p0 b: b ps: ps"))
            end if
            call nc_check(nf90_def_var(fid, "b",  NF90_DOUBLE, zdim_id, hyb_b_id))
!            call nc_check(nf90_put_att(fid, hyb_a_id, "long_name", "hybrid_ap_coefficient"))
!            call nc_check(nf90_put_att(fid, hyb_b_id, "long_name", "hybrid_b_coefficient"))

             ! Link the hybrid coefficient variables to the alevel variable ---
!            call nc_check(nf90_put_att(fid, lev_var_id, "z_factors_ap", "ap"))
!            call nc_check(nf90_put_att(fid, lev_var_id, "z_factors_b", "b"))

            call nc_check(nf90_def_dim(fid, "alevelp1", nlev+1, zbdim_id))
            call nc_check(nf90_def_var(fid, "alevel_bnd", NF90_FLOAT, zbdim_id, lev_bnds_id))
             ! Link the level bounds variable to the alevel variable ---
            call nc_check(nf90_put_att(fid, lev_var_id, "bounds", "alevel_bnd"))
         end if

         arr4d_dims = [xdim_id, ydim_id, zdim_id, tdim_id]
         call nc_check(nf90_def_var(fid, flabel, NF90_FLOAT, arr4d_dims, vid))

         select case(vert_typ)
           case('P', 'C')
             plev_var_id = lev_var_id
           case('S')
             slev_var_id = lev_var_id
           case('V')
             vlev_var_id = lev_var_id
           case('T')
             tlev_var_id = lev_var_id
           case('M')
             mlev_var_id = lev_var_id
           case('G')
             glev_var_id = lev_var_id
           case('E')
             elev_var_id = lev_var_id
           case default
             alev_var_id = lev_var_id
         end select

      else

         arr3d_dims = [xdim_id, ydim_id, tdim_id]
         call nc_check(nf90_def_var(fid, flabel, NF90_FLOAT, arr3d_dims, vid))
      end if

      var_id(fidx) = vid

      if (switch_nc_deflate) then
         ! Enable compression (Deflate)
         ! shuffle: 1 to enable byte shuffling (improves compression), 0 to disable
         ! deflate: 1 to enable compression, 0 to disable
         ! deflate_level: 1 (fastest) to 9 (best compression)
         call nc_check(nf90_def_var_deflate(fid, vid, shuffle = 1, deflate = 1, deflate_level = 2))
         ! Or,  set Zstandard compression settings (Level 3 is default)
         !call nc_check(nf90_def_var_zstandard(fid, vid, zstandard_level = 3))
      end if

      call nc_check(nf90_enddef(fid))
   end if

   return
  end subroutine ncf_def

  subroutine ncf_write(fvar, ni, nj, nlev, nsecs, fidx)
   implicit none

   integer, intent(in) :: ni, nj, nlev
   integer, intent(in) :: fidx
   real,    intent(in) :: nsecs
   real, dimension(ni, nj, nlev), intent(in) :: fvar

   integer :: fid, vid, wct

   write_count(fidx) = write_count(fidx) + 1
   fid = file_id(fidx)
   wct = write_count(fidx)
   time_array(fidx, wct) = nsecs
   if (fid < -990) return

   vid = var_id(fidx)
   if (nlev > 1) then
      call nc_check(nf90_put_var(fid, vid, fvar, start=[1, 1, 1, wct], count=[ni,nj,nlev,1]))
   else
      call nc_check(nf90_put_var(fid, vid, fvar, start=[1, 1, wct], count=[ni,nj,1]))
   end if

   return
  end subroutine ncf_write

!  subroutine ncf_open
!   implicit none
!
!   return
!  end subroutine ncf_open

  ! Close the netCDF file
  subroutine ncf_close(fidx, ni, nj, num_levs, lon, lat, lon_bnds, lat_bnds, &
                       vert_typ, vert_levs, lev_bnds, hyb_ap_arr, hyb_b_arr, &
                       veg_type_len, pfts)
   implicit none

   integer, intent(in) :: ni, nj
   integer, intent(in) :: num_levs
   integer, intent(in) :: fidx
   real, dimension(ni, nj), intent(in) :: lat, lon
   real, dimension(ni+1, nj+1), intent(in) :: lat_bnds, lon_bnds
   real, dimension(:), pointer :: vert_levs
   real, dimension(:), pointer :: lev_bnds
   real(real64), dimension(:), pointer :: hyb_ap_arr
   real(real64), dimension(:), pointer :: hyb_b_arr
   character(len=1), intent(in) :: vert_typ
   integer, intent(in) :: veg_type_len
   character(len=veg_type_len), dimension(num_levs), optional :: pfts

   integer :: fid, wct, lev_var_id
   real, dimension(ni) :: lon1d
   real, dimension(nj) :: lat1d
   real, dimension(ni, nbnds2) :: lon_bnds1d
   real, dimension(nj, nbnds2) :: lat_bnds1d
   real, dimension(ni, nj, nbnds4) :: lon_bnds2d
   real, dimension(ni, nj, nbnds4) :: lat_bnds2d
   real, dimension(num_levs + 1) :: stagg_lev_bnds
   real, pointer, dimension(:) :: times

   fid = file_id(fidx)
   if (fid < -990) return

   ! Write out the lat/lon values
   if (grid_def_2d) then
      call nc_check(nf90_put_var(fid, lon_var_id, lon))
      call nc_check(nf90_put_var(fid, lat_var_id, lat))

      lon_bnds2d(1:ni, 1:nj, 1) = lon_bnds(1:ni, 1:nj)
      lon_bnds2d(1:ni, 1:nj, 2) = lon_bnds(2:ni+1, 1:nj)
      lon_bnds2d(1:ni, 1:nj, 3) = lon_bnds(2:ni+1, 2:nj+1)
      lon_bnds2d(1:ni, 1:nj, 4) = lon_bnds(1:ni, 2:nj+1)
      lat_bnds2d(1:ni, 1:nj, 1) = lat_bnds(1:ni, 1:nj)
      lat_bnds2d(1:ni, 1:nj, 2) = lat_bnds(2:ni+1, 1:nj)
      lat_bnds2d(1:ni, 1:nj, 3) = lat_bnds(2:ni+1, 2:nj+1)
      lat_bnds2d(1:ni, 1:nj, 4) = lat_bnds(1:ni, 2:nj+1)
      call nc_check(nf90_put_var(fid, lon_bnds_id, lon_bnds2d))
      call nc_check(nf90_put_var(fid, lat_bnds_id, lat_bnds2d))
   else
      lon1d(1:ni) = lon(1:ni, 1)
      call nc_check(nf90_put_var(fid, lon_var_id, lon1d))
      lat1d(1:nj) = lat(1, 1:nj)
      call nc_check(nf90_put_var(fid, lat_var_id, lat1d))

      lon_bnds1d(1:ni, 1) = lon_bnds(1:ni, 1)
      lon_bnds1d(1:ni, 2) = lon_bnds(2:ni+1, 1)
      call nc_check(nf90_put_var(fid, lon_bnds_id, lon_bnds1d))
      lat_bnds1d(1:nj, 1) = lat_bnds(1, 1:nj)
      lat_bnds1d(1:nj, 2) = lat_bnds(1, 2:nj+1)
      call nc_check(nf90_put_var(fid, lat_bnds_id, lat_bnds1d))
   end if

   wct = write_count(fidx)
   times(1:wct) => time_array(fidx, 1:wct)
   call nc_check(nf90_put_var(fid, time_var_id, times))

   if (associated(vert_levs) .or. present(pfts)) then
      select case(vert_typ)
        case('P', 'C')
          lev_var_id = plev_var_id
        case('S')
          lev_var_id = slev_var_id
        case('V')
          lev_var_id = vlev_var_id
        case('T')
          lev_var_id = tlev_var_id
        case('M')
          lev_var_id = mlev_var_id
        case('G')
          lev_var_id = glev_var_id
        case('E')
          lev_var_id = elev_var_id
        case default
          lev_var_id = alev_var_id
      end select
      if (present(pfts)) then
         call nc_check(nf90_put_var(fid, lev_var_id, pfts))
      else
         call nc_check(nf90_put_var(fid, lev_var_id, vert_levs))
      end if

      if (vert_typ == "T" .or. vert_typ == "M" .or. vert_typ == "E") then !# Field on either therm. or mom. levels
        if (include_a_zfactor) call nc_check(nf90_put_var(fid, hyb_a_id, hyb_ap_arr))
        call nc_check(nf90_put_var(fid, hyb_b_id, hyb_b_arr))
        if (vert_typ == "T" .or. vert_typ == "E") then
           stagg_lev_bnds(1:num_levs) = lev_bnds(1:num_levs)
           stagg_lev_bnds(num_levs + 1) = 1.0
        else ! vert_typ == "M"
           stagg_lev_bnds(2:num_levs+1) = lev_bnds(1:num_levs)
           stagg_lev_bnds(1) = vert_levs(1) - (lev_bnds(1) - vert_levs(1))
        end if
        call nc_check(nf90_put_var(fid, lev_bnds_id, stagg_lev_bnds))
      end if
   end if

   call nc_check(nf90_close(fid))

   file_id(fidx) = -999
   write_count(fidx) = 0
   return
  end subroutine ncf_close

 end module nc_helpher
