!> \file phy_get_field_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module phy_get_field_mod
  use, intrinsic :: iso_fortran_env, only: output_unit

  public  :: phy_get_field
  private :: phy_read_gridded_field

  contains

  subroutine phy_get_field (F_basedir_S, F_basename_S, F_field_lbls, F_bus_names, F_nvars, F_status)
    use, intrinsic :: iso_fortran_env, only: output_unit
    use clib_itf_mod, only: clib_isfile
    use cpl_gem_vars, only: cpl_ptopo_color, cpl_myproc
    implicit none
!
    integer, intent(in)  :: F_nvars
    character(len=*), intent(in) :: F_basedir_S      !- base path for input data file
    character(len=*), intent(in) :: F_basename_S     !- name of geophys file
    character(len=4), dimension(F_nvars), intent(in) :: F_field_lbls  ! List of field labels to read
    character(len=7), dimension(F_nvars), intent(in) :: F_bus_names   ! List of field names on the bus

    integer, intent(out) :: F_status

    character(len=512) :: F_filename_S

    integer, external :: fnom, fstouv, fstfrm, fclos

    integer :: unf, err

!---------------------------------------------------------------------
!
    F_status = -1

    unf = -1
    ! The reading of the global field is to be done by the single leading processor;
    if (cpl_ptopo_color == 0 .and. cpl_myproc == 0) then
       F_filename_S = trim(F_basedir_S) // F_basename_S

       err = clib_isfile(trim(F_filename_S))
       if (err < 0) then
          write (output_unit, 9001) trim(F_filename_S)
          return
       end if

       unf = 0
       err = fnom(unf, trim(F_filename_S), 'RND+OLD+R/O', 0)
       if (err < 0) then
          write (output_unit, 9002) trim(F_filename_S), 'RND+OLD+R/O'
          return
       end if

       err = fstouv(unf, 'RND')
       if (err < 0) then
          write (output_unit, 9003) trim(F_filename_S), 'RND'
          return
       end if

       write (output_unit, 1000) trim(F_filename_S), unf
    end if

    call phy_read_gridded_field(unf, F_bus_names, F_field_lbls, F_nvars, F_status)

    if (F_status < 0) return

    if (unf >= 0) then
       err = fstfrm (unf)
       err = fclos  (unf)

       if (err < 0) then
          write (output_unit, 9004)
          return
       end if
    end if

    F_status = 0

 1000 format (/' PHY_GET_FIELD:  file ',a,' open on unit: ',i7)
 9001 format ( ' PHY_GET_FIELD: FILE ',a,' NOT AVAILABLE'/)
 9002 format ( ' PHY_GET_FIELD: PROBLEM WITH fnom on file: ',a,' with attributes: ',a/)
 9003 format ( ' PHY_GET_FIELD: PROBLEM WITH fstouv on file: ',a,' with attributes: ',a/)
 9004 format ( ' PHY_GET_FIELD: PROBLEM WITH fclos'/)
!
!-----------------------------------------------------------------------
!
    return
  end subroutine phy_get_field

  subroutine phy_read_gridded_field(unf, field_bus_names, field_labls, field_nvars, F_status)
    use cpl_gem_mod,  only: scatter_global_fld
    use cpl_gem_vars, only: lni => cpl_phy_lni, lnj => cpl_phy_lnj, &
                            gni => cpl_phy_gni, gnj => cpl_phy_gnj, &
                            l_minx => cpl_lcl_i0, l_miny => cpl_lcl_j0
    use phy_put_mod,  only: phy_put
    implicit none

    integer, intent(in)  :: unf
    integer, intent(in)  :: field_nvars
    integer, intent(out) :: F_status
    character(len=4), dimension(field_nvars), intent(in) :: field_labls
    character(len=7), dimension(field_nvars), intent(in) :: field_bus_names

    integer :: ivar
    character(len=4)   :: nomvar_S
    character(len=7)   :: var_bus_name
    real, allocatable, dimension(:,:) :: global_fld
    real, dimension(lni, lnj), target :: lcl_fld
    real, dimension(:, :), pointer    :: field

    integer, external :: fstinf, fstluk

    integer :: l_maxx
    integer :: l_maxy
    integer :: key, ni1, nj1, nk1, ierr
    integer :: nis, njs

    F_status = -1

    l_maxx = l_minx + lni - 1
    l_maxy = l_miny + lnj - 1
    do ivar = 1, field_nvars
       var_bus_name = trim(field_bus_names(ivar))
       if (unf >= 0) then
          nomvar_S = field_labls(ivar)

          if (.not. allocated(global_fld)) allocate(global_fld(gni, gnj*2))

          key = fstinf (unf, nis, njs, nk1, -1, " ", -1, -1, -1, " ", nomvar_S)

          if (key < 0) then
             write (output_unit, 9005) nomvar_S
             return
          else
             write (output_unit, 9006) nomvar_S
          end if

          if (nis /= gni .or. njs /= (gnj*2)) then
             write(output_unit, 9007) nis, njs, gni, gnj*2
             return
          end if

          ierr = fstluk (global_fld, key, ni1, nj1, nk1)
       end if
       call scatter_global_fld(global_fld, lcl_fld)

       nullify(field)
       field(l_minx:l_maxx, l_miny:l_maxy) => lcl_fld(:, :)
       ierr = phy_put(field, trim(var_bus_name), F_npath='V', F_bpath='P', &
                     F_quiet=.true.)
    end do

    F_status = 0

 9005 format ( ' PHY_GET_FIELD: Variable ',a,' NOT AVAILABLE')
 9006 format ( ' PHY_GET_FIELD: Reading field label ', a)
 9007 format ( ' PHY_GET_FIELD: Dimension mis-match: found, ',i0, i0, ' expected: ', i0, i0/)

    return
  end subroutine phy_read_gridded_field
!

 end module phy_get_field_mod
