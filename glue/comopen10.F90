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

  contains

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

