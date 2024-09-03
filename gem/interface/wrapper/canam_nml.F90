!>\file
!>\brief Read CanAM-GEM specific namelists from the gem_settings.nml.
!!
!! @author Deji Akingunola
!
  function canam_nml(unf, myrank) result(istat)
    use agcm_types_mod,   only : phys_config_type
    use phy_options,      only : canam_gem_cfgs
    use comopen,          only : read_phys_namelists
    use mpi_info_mod,     only : mynode

    implicit none

    integer, intent(in) :: unf
    integer, intent(in) :: myrank

    integer :: istat
    type(phys_config_type) :: phys_config

    mynode = myrank
    ! Initialize (read from the namelist) the Physics' sizes and configuration options
    call phys_config%initialize(unf)

    ! Read input namelists (via the comopen module).
    call read_phys_namelists(unf, unf)

    !  Read the canam_gem_cfgs input namelist
    rewind(unf)
    read(unf, nml = canam_gem_cfgs, iostat = istat)
    if (canam_nml_check('&canam_gem_cfgs', istat, unf, mynode) < 0) then
       istat = -1
       return
    end if

    if (mynode == 0) then
       write(6, *) 'Final read for canam_gem_cfgs namelist:'
       write(6, nml = canam_gem_cfgs)
    end if

    return

 contains

   integer function canam_nml_check(nml_S, read_status, funit, mynode)
      implicit none
      integer,          intent(in) :: funit  !
      integer,          intent(in) :: read_status
      integer,          intent(in) :: mynode
      character(len=*), intent(in) :: nml_S

      character(len=512)  :: name_S

      name_S = '(canam_nml)'

      canam_nml_check = 1

      if (read_status > 0) then
         if (mynode == 0) then
            backspace(funit)
            read(funit, '(a)') name_S
            write(6, '(a,a,a,a)') '(canam_nml): Error in reading namelist ', &
                                  trim(nml_S), 'Invalid line is: ', trim(name_S)
         end if
         canam_nml_check = -1
         return
      else if (read_status < 0) then
         if (mynode == 0) write(6, '(a,a,a,a)') trim(name_S), trim(nml_S), ' not available in input namelist file '
         canam_nml_check = -1
         return
      end if

      return
   end function canam_nml_check

  end function canam_nml
!> \file
