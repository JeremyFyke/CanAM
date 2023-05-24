!>\file
!>\brief Read and process input files and namelist configurations for PLA/PAM
!!
!! @author D. Akingunola (Spring, 2022)
!
 subroutine init_pla_pam(nucoa, nuact, nurad, input_dir, mynode)
   use compar,         only : kxtra1, kxtra2
   use duparm1,        only : cuscpla
   use agcm_types_mod, only : phys_options
   use agcm_types_mod, only : phys_diag
   use phys_parm_defs, only : ap_aero_cuscale

   implicit none

   integer, intent(in) :: nucoa
   integer, intent(in) :: nuact
   integer, intent(in) :: nurad
   integer, intent(in) :: mynode
   character(len=*), intent(in) :: input_dir
  !
  !     * parameters for additional pla tracers.
  !
   logical :: kcoagd
   logical :: kactd
   logical :: krad
!
!     * initialize aerosol properties and set up pla calculations.
!
   inquire(file=trim(input_dir)//"/SSDAT", exist=krad)
   if (.not. krad) then
      call xit('GCM:PLA_INIT',-3)
   end if
   open(nurad, file=trim(input_dir)//'/SSDAT')
   call rdconf(nurad)
   close(nurad)

   if (phys_options%pam) then
      inquire(file=trim(input_dir)//"/COAGDAT", exist=kcoagd)
      if (.not. kcoagd) then
         call xit('GCM:PLA_INIT',-4)
      end if
      open(nucoa, file=trim(input_dir)//'/COAGDAT')
      !
      inquire(file=trim(input_dir)//"/ACTDAT1", exist=kactd)
      if (.not. kactd) then
         call xit('GCM:PLA_INIT',-5)
      end if
      open(nuact, file=trim(input_dir)//'/ACTDAT1')
      !
      ! * Re-set the cuscpla tuning parameter for pla dust with the adjustable_parameters setting
      cuscpla = ap_aero_cuscale

      call sdconf(nucoa, mynode)
      call sdpemi
      call scconf
      call cnconf(nuact)
      close(nucoa)
      close(nuact)

      kxtra1 = phys_diag%xtrapla1
      kxtra2 = phys_diag%xtrapla2

   end if

   if ((.not. phys_options%pam) .and. (.not. phys_diag%pfrc)) then
      call xit('GCM:PLA_INIT', -6)
   end if

   return

 end subroutine init_pla_pam
