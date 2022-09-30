!>\file
!>\brief Read CanAM-GEM specific namelists from the gem_settings.nml.
!!
!! @author Deji Akingunola
!
  function canam_nml(unf, mynode) result(istat)
    use agcm_types_mod, only : phys_config_type, phys_options
    use phy_options,    only : canam_gem_cfgs, tracer_config
    use tileinfo_mod,   only : sfc_tileinfo
    use times_mod, only : incd
    use intervals, only : icsw, iclw, isbeg, isgg, ishf, israd, issp, istr

    implicit none

    integer, intent(in) :: unf
    integer, intent(in) :: mynode

    integer :: istat
    type(phys_config_type) :: phys_config

    ! Initialize (read from the namelist) the Physics' sizes and configuration options
    call phys_config%initialize(unf, mynode)

     !# Read CanAM's PHYS_PARM namelists
    call init_phys_parm(unf, mynode)

    ! * read CAnAM's aerosol, co2, ghg, ozone, and stratospheric aerosol scenarios namelists
    call init_em_scenarios(unf, mynode)

    !# Read CanAM's surface tile info from the Namelist
    call sfc_tileinfo(unf, mynode)

    !  Read the tracer_config input namelist
    rewind(unf)
    read(unf, nml = tracer_config, iostat = istat)
    if (canam_nml_check('&tracer_config', istat, unf, mynode) < 0) then
       istat = -1
       return
    end if

    !
    ! * Read CSLM (Lake) nudging parameters
    call init_relax_cslm_param(phys_parm_iu, mynode)

    ! Initialize various interval parameters
    incd = 1
    icsw = 3600
    iclw = 3600
    isbeg = 86400
    isgg = 43200
    ishf = 0
    israd = 86400
    issp = 43200
    istr = 86400
    !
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

    !# Read PLA/PAM namelist settings
    if (phys_options%pam) then
       rewind(unf)
       call sdread(unf)
    end if

    !  Read COSP namelist settings
    if (phys_options%use_cosp) then
       rewind(unf)
       call read_cosp_namelist(mynode, unf)
    end if

    return

 contains

   integer function canam_nml_check(nml_S, read_status, funit, onode)
      implicit none
      integer,          intent(in) :: funit, onode  !
      integer,          intent(in) :: read_status
      character(len=*), intent(in) :: nml_S

      character(len=512)  :: name_S

      name_S = '(canam_nml)'

      canam_nml_check = 1

      if (read_status > 0) then
         if (onode == 0) then
            backspace(funit)
            read(funit, '(a)') name_S
            write(6, '(a,a,a,a)') '(canam_nml): Error in reading namelist ', &
                                  trim(nml_S), 'Invalid line is: ', trim(name_S)
         end if
         canam_nml_check = -1
         return
      else if (read_status < 0) then
         if (onode == 0) write(6, '(a,a,a,a)') trim(name_S), trim(nml_S), ' not available in input namelist file '
         canam_nml_check = -1
         return
      end if

      return
   end function canam_nml_check

  end function canam_nml
!> \file
