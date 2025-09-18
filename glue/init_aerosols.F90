!>\file
!>\brief Initialize common parameters for the Physics aerosol schemes, including
!>       reading and processing input files and namelist configurations for PLA/PAM
!!
!! @author D. Akingunola (Spring, 2022)
!
 subroutine init_aerosols(nucoa, nuact, nurad, input_dir, mynode)
   use compar,         only : icfrq, pamfq, kintt
   use compar,         only : kxtra1, kxtra2
   use duparm,         only : cuscpla, w0
   use sdparm,         only : cdnc_fac, cdnc_exp
   use agcm_types_mod, only : phys_options
   use agcm_types_mod, only : phys_diag
   use phys_parm_defs, only : ap_dust_cuscale, ap_dust_soil_moisture_threshold, &
                              ap_cdnc_fac, ap_cdnc_exp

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
   ! * Re-set the cuscpla tuning parameter for dust scheme with the adjustable_parameters setting
   cuscpla = ap_dust_cuscale
   w0 = ap_dust_soil_moisture_threshold

   ! Calculate inputs for dust emission
   call duinit()

   ! * Re-set the parameters for diagnostic empirical CDNC calculation with the adjustable_parameters setting
   cdnc_fac = ap_cdnc_fac
   cdnc_exp = ap_cdnc_exp

   if (.not. phys_options%pla) return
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
      ! set the PAM timing parameters based on pam_step_factor
      icfrq   = icfrq * phys_options%pam_step_factor
      pamfq   = phys_options%pam_step_factor
      
      if (phys_options%pam_knitrate) then
        kintt = 5
      else
        kintt = 3
      end if

      inquire(file=trim(input_dir)//"/COAGDAT", exist=kcoagd)
      if (.not. kcoagd) then
         call xit('GCM:PLA_INIT',-1)
      end if
      open(nucoa, file=trim(input_dir)//'/COAGDAT')
      !
      inquire(file=trim(input_dir)//"/ACTDAT1", exist=kactd)
      if (.not. kactd) then
         call xit('GCM:PLA_INIT',-2)
      end if
      open(nuact, file=trim(input_dir)//'/ACTDAT1')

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
      call xit('GCM:PLA_INIT', -3)
   end if

   return

 end subroutine init_aerosols
