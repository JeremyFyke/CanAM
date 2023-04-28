!---------------------------------- LICENCE BEGIN -------------------------------
! GEM - Library of kernel routines for the GEM numerical atmospheric model
! Copyright (C) 1990-2010 - Division de Recherche en Prevision Numerique
!                       Environnement Canada
! This library is free software; you can redistribute it and/or modify it
! under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, version 2.1 of the License. This library is
! distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
! without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
! PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
! You should have received a copy of the GNU Lesser General Public License
! along with this library; if not, write to the Free Software Foundation, Inc.,
! 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
!---------------------------------- LICENCE END ---------------------------------

 module phy_get_land_masks

  public  :: phy_get_flno
  private :: phy_get_field

  contains

  subroutine phy_get_flno(F_basedir_S, F_geoname_S)
    use cpl_gem_mod,  only: cpl_scatter_gem_fld_byindex
    use cpl_gem_vars, only: cpl_init_nvars, cpl_init_vars !, &
!                            cpl_init_xch_names, cpl_init_bus_names
    use cpl_gem_vars, only: lni => cpl_phy_lni, lnj => cpl_phy_lnj, &
                            gni => cpl_phy_gni, gnj => cpl_phy_gnj, &
                            l_minx => cpl_lcl_i0, l_miny => cpl_lcl_j0
    use phy_put_mod,  only: phy_put
    implicit none

    character(len=*) :: F_basedir_S  !- base path for input data file
    character(len=*) :: F_geoname_S  !- name of geophys file

    integer :: l_maxx
    integer :: l_maxy
    integer :: ier
    integer :: ivar
    integer :: F_status
    integer :: nvars_tmp
    character(len=512) :: F_filename_S
    character(len=4)   :: F_nomvar_S
    real, allocatable, dimension(:,:) :: global_fld
    real, dimension(:, :, :), pointer :: field

    !* Temporary
    integer, parameter :: geophy_nvars = 8
    character(len=4), dimension(geophy_nvars) :: geophy_labls
    character(len=7), dimension(geophy_nvars) :: phys_bus_names
    !*

    nvars_tmp = cpl_init_nvars  ! Save the copy of cpl_init_nvars ffrom the coupler interface setup
    cpl_init_nvars = geophy_nvars
    F_filename_S = trim(F_basedir_S) // F_geoname_S
    allocate(cpl_init_vars(lni, lnj, geophy_nvars))

    geophy_labls = ["FLND", "FLKU", "FLKR", "LUIM", "LUIN", "LLAK", "BLAK", "LDEP"]
    phys_bus_names = ["FLNDROW", "FLKUROW", "FLKRROW", "LUIMROW", "LUINROW", "LLAKROW", "BLAKROW", "HLAKROW"]

    l_maxx = l_minx + lni - 1
    l_maxy = l_miny + lnj - 1

    do ivar = 1, geophy_nvars
       F_nomvar_S = geophy_labls(ivar)
       call phy_get_field(global_fld, gni, gnj*2, F_nomvar_S, F_filename_S, F_status)
       if (F_status < 0) call xit('PHY_GET_FIELD', -1)

       call cpl_scatter_gem_fld_byindex(global_fld, var_index = ivar, ftype = "INIT")

       nullify(field)
       field(l_minx:l_maxx, l_miny:l_maxy, 1:1) => cpl_init_vars(1:lni, 1:lnj, ivar:ivar)
       ier = phy_put(field, trim(phys_bus_names(ivar)), F_npath='V', F_bpath='P', &
                     F_quiet=.true.)
    end do

    if (allocated(global_fld)) deallocate(global_fld)
    deallocate(cpl_init_vars)
    cpl_init_nvars = nvars_tmp

    return
  end subroutine phy_get_flno

!**s/r phy_get_field - Read field F_nomvar_S from file F_filename_S

  subroutine phy_get_field (F_dest, ni, nj, F_nomvar_S, F_filename_S, F_status)
    use, intrinsic :: iso_fortran_env, only: output_unit
    use clib_itf_mod, only: clib_isfile
    use cpl_gem_vars, only: cpl_myproc, cpl_ptopo_color
    implicit none
!
    character(len=*), intent(in) :: F_nomvar_S, F_filename_S
    integer, intent(in)  :: ni, nj
    integer, intent(out) :: F_status
    real, dimension(:,:), allocatable, intent(out) :: F_dest

    integer, external :: fnom, fstouv, fstinf, fstprm, fstluk, fstfrm, fclos

    character(len=1) :: typ, grd_me, grd_pos
    character(len=2) :: var
    character(len=8) :: lab
    integer dte, det, ipas, p1, p2, p3, g1, g2, g3, g4, bit, &
            dty, swa, lng, dlf, ubc, ex1, ex2, ex3
    integer unf,key,ni1,nj1,nk1,err,ierr
    integer nis,njs

!---------------------------------------------------------------------
!
    F_status = -1

    ! The reading of the global field is to be done by the single leading processor;
    ! return immediately if not the leading CPU tile
    if (cpl_myproc > 0 .or. cpl_ptopo_color > 0) then
       F_status = 1
       return
    else
       if (.not. allocated(F_dest)) allocate(F_dest(ni, nj))
    end if

    err = clib_isfile(trim(F_filename_S))
    if ( err < 0 ) then
       write (output_unit, 9001) trim(F_filename_S)
       return
    end if

    unf = 0
    err = fnom(unf, trim(F_filename_S),'RND+OLD+R/O',0)
    if ( err < 0 ) then
       write (output_unit, 9002) trim(F_filename_S),'RND+OLD+R/O'
       return
    end if

    err = fstouv(unf, 'RND')
    if ( err < 0 ) then
       write (output_unit, 9003) trim(F_filename_S),'RND'
       return
    end if

    write (output_unit, 1000) trim(F_filename_S),unf

    key = fstinf (unf, nis, njs, nk1, -1, " ", -1, -1, -1, " ", F_nomvar_S)
    if (key < 0) then
       write (output_unit, 9004) F_nomvar_S
       return
    end if

    if (nis /= ni .or. njs /= nj) then
       write(output_unit, 9006) nis, njs, ni, nj
       return
    end if

    err = fstluk (F_dest, key, ni1, nj1, nk1)

    err = fstprm (key, dte,det,ipas,ni1,nj1,nk1,bit,dty,&
                     p1, p2, p3, typ, var, lab, grd_ME, &
                     g1,g2,g3,g4, swa, &
                     lng, dlf, ubc, ex1, ex2, ex3)

    err = fstfrm (unf)
    err = fclos  (unf)

    if (err < 0) then
       write (output_unit, 9005)
       return
    end if

    F_status = 0

 1000 format (/' PHY_GET_FIELD:  file ',a,' open on unit: ',i7)
 9001 format ( ' PHY_GET_FIELD: FILE ',a,' NOT AVAILABLE'/)
 9002 format ( ' PHY_GET_FIELD: PROBLEM WITH fnom on file: ',a,' with attributes: ',a/)
 9003 format ( ' PHY_GET_FIELD: PROBLEM WITH fstouv on file: ',a,' with attributes: ',a/)
 9004 format ( ' PHY_GET_FIELD: Variable ',a,' NOT AVAILABLE')
 9005 format ( ' PHY_GET_FIELD: PROBLEM WITH fclos'/)
 9006 format ( ' PHY_GET_FIELD: Dimension mis-match: found, ',i0, i0, 'expected: ', i0, i0/)
!
!-----------------------------------------------------------------------
!
    return
  end subroutine phy_get_field
!

 end module phy_get_land_masks

