!>\file
!>\brief Set default CLASSIC run parameters.
!!
!! @author E. Chan
!

subroutine init_classic_parm(mynode,phys_parm_iu)
  !***********************************************************************
  ! Set default CLASSIC run parameters. 
  ! Read in values from a file, assume from PHYS_PARM for now.
  !
  ! Input
  !   integer*4 mynode  ...mpi node (used to restrict I/O to node 0)
  !
  !***********************************************************************

  ! To avoid conflicts between psizes_19 and classicParams, variables
  ! defined in both routines are referenced locally from psizes_19 with
  ! an underscore appended to the name.

  use psizes_19, only : ican_ => ican, l2max_ => l2max, ictem, &
                        !nol2pfts_ => nol2pfts, 
                        icanp1, ictemp1, ignd_ => ignd, &
                        ilg_ => ilg, ntld, ilgm
  use classicParams

  implicit none

  !--- Input
  integer*4, intent(in) :: mynode !<Variable description\f$[units]\f$
  integer, intent(in)   :: phys_parm_iu

  !==================================================================
  ! CLASSIC Parameters and Options
  !
  ! Define and document parameters here.
  ! This should be variable described using the Doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! Here is an example,
  !
  ! REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  !--- Local
  !common/physparmiu/ phys_parm_iu !FLAG: why not pass via call?
  logical :: ok
  !integer, parameter :: verbose = 2
  !integer :: phys_parm_err = 0

  !-----------------------------------------------------------------------
  !--- Get the CLASSIC PFT parameters.
  !
  !    FLAG: These are already set in psizes_19.F90, so remap them to 
  !          the ones defined in classicParams. 
  !
  !          When class_ctem.F90 is no longer required, consider removing them 
  !          from psizes_19 and read them in here.
  !          *** NB: ican/ictem are used outside CLASSIC (via psizes_19), so 
  !                  these will have to be made available to those routines ...

  ! The basic numbers of PFTs is listed. Below this are the parameters for each PFT.

  ! Number of PFTs considered by the physics subroutines. 
  !ican = 4 
  
  ! Number of CTEM level PFTs.
  !icc = 9 
  
  ! Maximum number of level 2 CTEM PFTs. This is the maximum number of CTEM PFTs associated with a single CLASS PFT.
  !l2max = 3 

  ican = ican_
  icc = ictem 
  l2max = l2max_

  !--- Read ican, icc, l2max from namelist (commented out for now -- see above).
  !inquire(file='PHYS_PARM',exist=ok)
  !if (ok) then
  !  rewind(phys_parm_iu)
  !  call readInPFTNums(phys_parm_iu)
  !end if

  ! Map CLASSIC parameters to equivalent CanAM parameters from PSIZES_19.

  icp1 = icanp1
  iccp1 = ictemp1
  iccp2 = icc + 2
  ignd  = ignd_
  nlat = ilg_
  nmos = ntld
  ilg = ilgm
  !delt = delt_ ! Read by ingcm12 via namelist and passed elsewhere via common block times or via call
                ! - so consider passing it in via the call here rather than in classic_interface.

  ! FLAG: NBS is currently set as a parameter in classicParams (to 4, same as in PSIZES_19),
  !       Should probably use the one in psizes to be consistent with rest of physics.

  !> Allocate the arrays that store the CLASSIC parameter values.
  !! NB: l2max/ican are used in allocateParamsCLASSIC (via classicParams), so must be set prior to call.

  call allocateParamsCLASSIC

  !--- Read CLASSIC parameters and job options from a namelist
  inquire(file='PHYS_PARM',exist=ok)
  if (ok) then
    rewind(phys_parm_iu)
    call readInParams(phys_parm_iu)
    rewind(phys_parm_iu)
    call readOptions(phys_parm_iu)
  end if

end subroutine init_classic_parm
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
