!> \file comopen10.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
! * apr 9/2024 - K. Dube     Add new variable nuods and new unit number 82 for
!                            file of transient ODS used with gas-phase chemistry
! * aug 17/2021 - B. Winter   Add new units 28:33 for gas-phase chemistry input
! * mar 22/2019 - j. cole      add new unit numer 18 for site output (nusite).
! * nov 03/2018 - m.lazare.    add new unit number 17 for 3-hr saving (nu3hr).
! * jul 27/2018 - m.lazare.    remove {com,csp,csn} parmsub variables.
! * jun 12/2018 - m.lazare.    - add new unit number 25 (nuch) for chem
! *                              and new unit number 26 (nuox) for oxi.
! * jul 13/2013 - k.vonsalzen. new version for gcm17:
! *                            - additional unit numbers for pam.
! * may 08/2012 - j.scinocca.  previous version comopen9 for gcm16:
! *                            - add irelax unit number and open for
! *                              relaxation cpp option.
! * may 05/2010 - k.vonsalzen/ previous version comopen8 for gcm15i:
! *               m.lazare.    - "HISTEMI" update directive
! *                              replaced by
! *                              "transient_aerosol_emissions" cpp
! *                              directive.
! *                            - add new "transient_ozone_emissions"
! *                              cpp directive option.
! *                            - other update directives replaced
! *                              by cpp directives.
! * feb 23/2007 - k.vonsalzen. previous version comopen7 for gcm15h:
! *                            - define and open new unit for
! *                              transient aerosol emissions
! *                              under control of "%DF HISTEMI".
! * jan 10/2004 - m.lazare. previous version comopen6 for
! *                         gcm13c/gcm15b to gcm15g:
! *                         - opening of outgcm,outinv,outend logical
! *                           units moved to gcm driver and done
! *                           differently depending on whether doing
! *                           parallel i/o or not.
! *                         - "FIZ" removed.
! *                         - define "IPARIO" common block and
! *                           initialize its variable "IPIO" based
! *                           on update directive "PARALLEL_IO".
! *                         - value for npgg now hardcoated to zero.
! * may 30/2003 - m.lazare. new version for ibm (comopen5):
! *                         - "FIZTRAC" removed.
! *                         - npps,npsf,npvg removed.
! * dec 12/2001 - m.lazare. previous version comopen4:
! *                         add nuinv/luinv/outinv unit for
! *                         invariant fields. based on comopen3.
!
 module comopen
  implicit none

  ! * Logical units.
  ! * Note that LUIA must not change because its value is used in
  ! * putggb3 to use kount in ibuf(2) even when running with multi-year
  ! * date-time stamp (ie when running with interactive ocean).
  !
  integer            :: canam_settings_iu = 0   !< canam_settings unit number
  integer            :: classic_settings_iu = 0 !< classic_settings unit number

  ! if defined gas_chem
  integer, parameter :: nujtab1  = 28
  integer, parameter :: nujtab2  = 29
  integer, parameter :: nusfcem  = 30
  integer, parameter :: nuacftem = 31
  integer, parameter :: nussad   = 32
  integer, parameter :: nuso4    = 33
  integer, parameter :: nuods    = 82

  integer, parameter :: lugc  = 50
  integer, parameter :: lugt  = 51
  integer, parameter :: lusic = 52
!
  integer :: nugc  = 0
  integer :: nugt  = 0
  integer :: nusic = 0
!
  integer, parameter :: luxsfx = 53
  integer :: nuxsfx = 0
!
  !if (defined(pla) && defined(pam))
  integer, parameter :: nucoa  = 55
  integer, parameter :: nuact  = 56
  integer, parameter :: nurad1 = 57
  integer, parameter :: nurad2 = 58

  !if defined (pla)
  integer, parameter :: nupf   = 59

  integer :: nualb = 0
  integer :: nusv  = 0
  integer :: nughg = 0
  integer :: nusno =  0
  !
  integer :: tracers_info_ou = 0

  ! Spectral model I/O units
  integer, parameter :: modl_dat_iu = 5         !< modl.dat unit number

  integer, parameter :: npgg   = 0
  integer, parameter :: nusp   = 11
  integer, parameter :: nugg   = 12
  integer, parameter :: nupr   = 13
  integer, parameter :: nurs   = 14
  integer, parameter :: nuia   = 15
  integer, parameter :: nu3hr  = 17
  integer, parameter :: nusite = 18
  integer, parameter :: luia   = 19
  integer, parameter :: nutd   = 20
  integer, parameter :: nuinv  = 21

  !if defined transient_aerosol_emissions
  integer, parameter :: nutr   = 22

  ! if defined transient_ozone_concentrations
  integer, parameter :: nuoz_chem = 23
  integer, parameter :: nuoz_rad  = 24

  integer, parameter :: nuch      = 25
  integer, parameter :: nuox      = 26
  integer, parameter :: nutm      = 27

  ! if defined relax
  integer, parameter :: iorelax_spc  =  35   ! spectral p/c/t/es/ps reference
  integer, parameter :: iorelax_tspc =  36   ! spectral bias-corrections
  integer, parameter :: iorelax_tg1  =  37   ! land tg1 reference
  integer, parameter :: iorelax_wg1  =  38   ! land wg1 reference
  integer, parameter :: iorelax_tgrd =  39   ! gridded bias-corrections
  integer, parameter :: iorelax_sst  =  40   ! sst reference
  integer, parameter :: iorelax_sicn =  41   ! sicn reference
  integer, parameter :: iorelax_sic  =  42   ! sic reference
  integer, parameter :: iorelax_sss  =  43   ! sss reference

  ! Lake nudging
  integer :: iorelax_cslm_tref      ! unit number of lake temp reference
  integer :: iorelax_cslm_iref      ! unit number of lake ice reference
  integer :: iorelax_cslm_sbc        ! unit number of skin layer lake bias correction
  integer :: iorelax_cslm_amsk      ! unit number of weight applied to lake nudging
  integer :: iorelax_cslm_param     ! unit number of scaled LLAK

  integer :: luts = 0
  integer :: nuem = 0
  integer :: nuvt = 0
  integer :: nutp = 0
  integer :: nucteman = 0
  integer :: nuluc    = 0
  integer :: nupopd   = 0
  integer :: nunfer   = 0
  integer :: nundep   = 0
  integer :: nuts     = 0
  integer :: nurt     = 0

  !Prognostic CH4
  integer :: nucp = 0

  contains

  subroutine open_modl_namelists()

   use agcm_types_mod,    only : phys_options
   implicit none

   integer, external :: newunit
   logical :: ok

   open(modl_dat_iu, file='modl.dat')

   ! Namelists for physical parameters for the AGCM including branching
   ! switches for physics, adjustable parameters
   inquire(file='canam_settings', exist=ok)
   canam_settings_iu=newunit(modl_dat_iu)
   write(6, *) 'CanAM namelist settings file unit: ', canam_settings_iu
   if (ok) then
     open(canam_settings_iu, file='canam_settings', form='formatted', action='READ')
   else
     write(6, *)'Namelist file canam_settings is missing.'
     call xit("COMOPEN", -1)
   end if

   ! Namelists for CLASSIC: classic_settings is a concatenation of
   ! CLASSIC namelists from the job options and run parameters files.
   ! Note: When CLASS/CTEM is no longer needed, should xit if file is missing.
   inquire(file='classic_settings', exist=ok)
   classic_settings_iu=newunit(canam_settings_iu)
   if (ok) then
     open(classic_settings_iu,file='classic_settings',form='formatted', action='READ')
   else
     write(6,*)'Namelist file classic_settings is missing.'
     !call xit("COMOPEN", -2)
   end if

   return
  end subroutine open_modl_namelists

  subroutine read_phys_namelists(phys_nml_iu, classic_nml_iu)
   use agcm_types_mod,    only : phys_options
   use agcm_types_mod,    only : phys_diag
   use tracers_defs_mod,  only : tracers_nml_input
   use tileinfo_mod,      only : sfc_tileinfo
   use intervals,         only : intervals_nml_input
   use mpi_info_mod,      only : mynode
   implicit none

   integer, intent(in)  :: phys_nml_iu
   integer, intent(in)  :: classic_nml_iu

   integer :: err
  !
  ! * Set all of the physical parameters that should be defined in the
  ! * canam_settings namelist in the canam_settings file.
   call init_phys_parm(phys_nml_iu, mynode)
  !
   if (phys_options%agcm_classic) then
     ! * Set land-surface parameters and options for CLASSIC via the classic_settings namelist.
     call init_classic_parm(classic_nml_iu)
   end if
   
  ! * read the aerosol, co2, ghg, ozone, and stratospheric aerosol scenarios namelist
   call init_em_scenarios(phys_nml_iu, mynode)

  !  Read the tracer-config input namelist
   err = tracers_nml_input (phys_nml_iu, mynode)
   if (err < 0) call xit('COMOPEN', -2)
  !
  ! * Define surface tile indices.
   call sfc_tileinfo(phys_nml_iu, mynode)
  !
  ! * Set the various computational and output frequencies.
   call intervals_nml_input(phys_nml_iu, mynode)
  !
  ! * Read PLA/PAM namelist settings.
   if (phys_options%pam) then
      rewind(phys_nml_iu)
      call sdread(phys_nml_iu)
   end if

  ! * Read CSLM (Lake) nudging parameters
   if (phys_options%relax_lake > 0) then
      call init_relax_cslm_param(phys_nml_iu, mynode)
   end if
   !
   !  Read COSP namelist settings
   if (phys_diag%switch_cosp_diag) then
      rewind(phys_nml_iu)
      call read_cosp_namelist(mynode, phys_nml_iu)
   end if

   return
  end subroutine read_phys_namelists

  subroutine open_io_files(agcm_relax_option, agcm_myrssti_option, &
                           agcm_river_routing_option)
   use agcm_types_mod,    only : phys_options
   use em_scenarios_defs, only : interp_ghgts, ods_mode
   use ghgts_defs,        only : ghgts_fn, odsts_fn
   use mpi_info_mod,      only : mynode
   use relax_cslm_param_defs, only : lake_param

   implicit none

   logical, intent(in) :: agcm_relax_option
   logical, intent(in) :: agcm_myrssti_option
   logical, intent(in) :: agcm_river_routing_option

   logical :: ok
   integer, external :: newunit

  ! Create the 'TRACERS_INFO' output file
   if (mynode == 0) then
      tracers_info_ou=newunit(0)
      write(6,*) 'AGCM TRACERS_INFO_OU:', tracers_info_ou
      open(tracers_info_ou, file='TRACERS_INFO', form='formatted', action='WRITE')
   else
      tracers_info_ou = -1
   end if

   open(nusp, file = 'OLDRS', form = 'UNFORMATTED')
   open(nugg, file = 'AN',    form = 'UNFORMATTED')
   open(nuch, file = 'CHEM',  form = 'UNFORMATTED')
   open(nuox, file = 'OXI',   form = 'UNFORMATTED')

   if (phys_options%transient_aerosol_emissions) then
     open(nutr, file = 'TRANS', form = 'UNFORMATTED')
   end if
   if (phys_options%transient_ozone_concentrations) then
     open(nuoz_chem, file = 'HISTOZ_CHEM', form = 'UNFORMATTED')
     open(nuoz_rad,  file = 'HISTOZ_RAD',  form = 'UNFORMATTED')
   end if

   if (phys_options%gas_chem) then
     open(nujtab1,  file='JTAB1',    form='unformatted')
     open(nujtab2,  file='JTAB2',    form='unformatted')
     open(nusfcem,  file='SFCEMIS',  form='unformatted')
     open(nuacftem, file='ACFTEMIS', form='unformatted')
     open(nussad,   file='SSADF',    form='unformatted')
     open(nuso4,    file='SULPHATE', form='unformatted')

     if (ods_mode /= 0) then
       ! open the ODS file
       inquire (file=odsts_fn, exist=ok)

       if (ok) then
         open (nuods, file=odsts_fn, form='unformatted')
       else
         write(6,*) "comopen10: file ODS_TRANSIENT_FILE is missing."
         call xit ('COMOPEN:ODS_TRANSIENT_FILE', -3)
       endif
     endif
   end if
   !
   if (agcm_relax_option) then
     open(iorelax_spc,  file = 'SPCFILE',  form = 'UNFORMATTED')
     open(iorelax_tspc, file = 'TSPCCLIM', form = 'UNFORMATTED')
     open(iorelax_tgrd, file = 'TGRDCLIM', form = 'UNFORMATTED')

     open(iorelax_sst,  file = 'SSTFILE',  form = 'UNFORMATTED')
     open(iorelax_sicn, file = 'SICNFILE', form = 'UNFORMATTED')
     open(iorelax_sic,  file = 'SICFILE',  form = 'UNFORMATTED')
     open(iorelax_sss,  file = 'SSSFILE',  form = 'UNFORMATTED')

     open(iorelax_tg1,  file = 'TG1FILE',  form = 'UNFORMATTED')
     open(iorelax_wg1,  file = 'WG1FILE',  form = 'UNFORMATTED')
   end if
   !
   !     * define units for multi-year sst/ice input files and set
   !     * myrssti switch and "AN" access units accordingly.
   !
   if (agcm_myrssti_option) then
   !
      open(lugc,  file = 'NUGC',  form = 'UNFORMATTED')
      open(lugt,  file = 'NUGT',  form = 'UNFORMATTED')
      open(lusic, file = 'NUSIC', form = 'UNFORMATTED')
   !
      nugc = lugc
      nugt = lugt
      nusic = lusic
   else
      nugc = nugg
      nugt = nugg
      nusic = nugg
   end if

   open(luxsfx, file = 'NUXSFX', form = 'UNFORMATTED')
   nuxsfx = luxsfx

   if (phys_options%explvol) then
!
!     * open the file containing volcanic optical depth values
!
      nuvt=newunit(70)
      open(nuvt, file='VTAU', form='UNFORMATTED')
!
!     * open a file containing tropopause pressure climatology
!
      nutp=newunit(70)
      open(nutp, file='TROPC', form='UNFORMATTED')
   end if
!
!     * open the input ctem restart file.
!
   luts=newunit(70)
   open(luts, file='OLDTS', form='UNFORMATTED')
!
!     * open the ctem an file.
!
   nucteman=newunit(70)
   open(nucteman, file='CTEM_AN_FILE', form='UNFORMATTED')
!
!     * open the ctem land-use-change input file.
!
   nuluc=newunit(70)
   open(nuluc, file='LNDCVR18502100', form='UNFORMATTED')
!
!     * open the classic population density input file.
!
   nupopd=newunit(70)
   open(nupopd, file='POPULATION_DENSITY', form='UNFORMATTED')
!
!     * open the classic nitrogen fertilizer input file.
!
   nunfer=newunit(70)
   open(nunfer, file='N_FERTILIZER', form='UNFORMATTED')
!
!     * open the classic nitrogen deposition input file.
!
   nundep=newunit(70)
   open(nundep, file='N_DEPOSITION', form='UNFORMATTED')
!
!     * assign the output ctem restart file unit number,
!     * for "OUTTS", ie "..._ts".
!
   nuts=newunit(70)

   if (agcm_river_routing_option) then
!
!     * open the file containing river-routing target info.
!
      nurt=newunit(80)
      open(nurt, file='TARGET', form='UNFORMATTED')
   end if

   if (.not. phys_options%specified_co2) then
!
!     * open the file containing surface anthropogenic emissions values
!
      nuem=newunit(80)
      open(nuem, file='EMCO2S', form='UNFORMATTED')
   end if

   if (.not. phys_options%prognostic_ch4) then
!
!     * open the file containing surface methane emissions data
!
      nucp=newunit(80)
      open(nucp, file='EMCH4S', form='UNFORMATTED')
   end if

   if (interp_ghgts) then
  ! Open the file
      inquire(file=ghgts_fn, exist=ok)

      if (ok) then
         nughg=newunit(70)
         open(nughg, file=ghgts_fn, form='UNFORMATTED')
      else
         write(6,*)'FILE GHGTS IS MISSING.'
         call xit('COMOPEN:GHGTS', -4)
      end if
   end if

   ! open the solar variability file.
   if (phys_options%with_solvar) then
      inquire(file='SOLVAR', exist=ok)
      if (ok) then
        nusv=newunit(70)
        open(nusv, file='SOLVAR', form='unformatted')
      else
        write(6,*)'file SOLVAR is missing.'
        call xit('COMOPEN:SOLVAR', -5)
      endif
   end if
  !
   if (phys_options%salbtable) then
      !.........get an available unit number
      nualb = newunit(60)

      !.........open the file containing the albedo lookup table
      inquire(file = "ALBTABLE", exist = ok)
      if (.not. ok) then
        write(6, * )'COMOPEN module - open_io_files: ', &
                     'Error accessing nasa_albedo_lookup_table2'
        call xit('COMOPEN:INIT_SURFACE_ALBEDO', - 6)
      end if
      open(nualb, file = 'ALBTABLE', form = 'UNFORMATTED')
   end if

   !.........get an available unit number
   nusno = newunit(80)

   !.........open the file containing the lookup tables
   inquire(file = "SNOWRTLUT", exist = ok)
   if (.not. ok) then
      write(6, * )'INIT_SNOW_RT_LUT: ', 'Error accessing SNOW_ALB_TRAN_LUT'
      call xit('COMOPEN:INIT_SNOW_RT_LUT', - 6)
   end if
   open(nusno, file = 'SNOWRTLUT', form = 'UNFORMATTED')

   if (phys_options%relax_lake == 1) then
      iorelax_cslm_tref=newunit(80) ! lake temp reference
      open(iorelax_cslm_tref,file = 'CSLMTREFFILE',form = 'UNFORMATTED')
      iorelax_cslm_iref=newunit(80) ! lake ice reference
      open(iorelax_cslm_iref,file = 'CSLMIREFFILE',form = 'UNFORMATTED')
      iorelax_cslm_amsk=newunit(80) ! weight applied to lake nudging
      open(iorelax_cslm_amsk,file = 'CSLMAMSKFILE',form = 'UNFORMATTED')
   else if(phys_options%relax_lake == 2) then
      iorelax_cslm_sbc=newunit(80) ! lake skin-layer bias correction
      open(iorelax_cslm_sbc,file = 'CSLMSBCFILE',form = 'UNFORMATTED')
   end if
   if (lake_param /= 0) then
      iorelax_cslm_param=newunit(80)
      open(iorelax_cslm_param,file = 'LAKEPARAMFILE',form = 'UNFORMATTED')
   end if

   return
  end subroutine open_io_files

  subroutine open_monthly_io_files(iyear, imm, mynode, ipio, cf_sites_l)
   implicit none

   integer, intent(in) :: iyear
   integer, intent(in) :: imm
   integer, intent(in) :: mynode
   integer, intent(in) :: ipio
   logical, intent(in) :: cf_sites_l

   ! * string arrays for defining outgcm,outend,outinv,outtm unit names.
   !
   character(len=128) :: oname !<
   character(len=128) :: tname !<
   character(len=128) :: iname !<
   character(len=128) :: cname !<
   character(len=128) :: hname !<
   character(len=128) :: sname !<
   integer :: nlngth
   !
   ! * Open OUTGCM, OUTEND, OUTINV and OUT3HR logical units differently,
   ! * based on * whether doing parallel i/o or not.
   !
   oname(1:6) = 'OUTGCM'
   tname(1:6) = 'OUTEND'
   iname(1:6) = 'OUTINV'
   hname(1:6) = 'OUT3HR'
   cname(1:6) = 'OUTCTM'
   sname(1:6) = 'OUTSIT'
   nlngth=6
!
!     * append yyyymm
!
   write(oname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)') iyear, imm
   write(tname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)') iyear, imm
   write(iname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)') iyear, imm
   write(hname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)') iyear, imm
   write(cname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)') iyear, imm
   write(sname((nlngth+1):(nlngth+6)),'(I0.4,I0.2)') iyear, imm
   nlngth=nlngth+6

   if (cf_sites_l) then
      write(6,*) 'SNAME=', sname(1:nlngth)
      open(nusite, file=sname(1:nlngth), form='UNFORMATTED')
   end if

   if (ipio == 1) then
!
!     * append mynode
!
      write(oname((nlngth+1):(nlngth+3)), '(A1,I0.2)') '_', mynode
      write(tname((nlngth+1):(nlngth+3)), '(A1,I0.2)') '_', mynode
      write(iname((nlngth+1):(nlngth+3)), '(A1,I0.2)') '_', mynode
      write(hname((nlngth+1):(nlngth+3)), '(A1,I0.2)') '_', mynode
      write(cname((nlngth+1):(nlngth+3)), '(A1,I0.2)') '_', mynode
      nlngth=nlngth+3
   end if
   write(6,*) 'ONAME=', oname(1:nlngth)
   write(6,*) 'TNAME=', tname(1:nlngth)
   write(6,*) 'INAME=', iname(1:nlngth)
   write(6,*) 'HNAME=', hname(1:nlngth)
   write(6,*) 'CNAME=', cname(1:nlngth)
   open(nupr, file=oname(1:nlngth), form='UNFORMATTED')
   open(nutd, file=tname(1:nlngth), form='UNFORMATTED')
   open(nuinv,file=iname(1:nlngth), form='UNFORMATTED')
   open(nu3hr,file=hname(1:nlngth), form='UNFORMATTED')
   open(nutm, file=cname(1:nlngth), form='UNFORMATTED')

   return
  end subroutine open_monthly_io_files

 end module comopen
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

