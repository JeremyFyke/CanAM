!>\file
!>\brief Get CLASSIC run parameters and options.
!!
!! @author E. Chan
!

subroutine init_classic_parm(classic_parm_iu)
  !***********************************************************************
  ! Read CLASSIC parameters from namelists.
  !
  ! Input
  !   integer   classic_parm_iu ...CLASSIC_PARM file unit number 
  !
  !***********************************************************************

  ! To avoid name conflicts between CanAM and CLASSIC modules, variables
  ! with the same name are referenced locally from CanAM modules with
  ! an underscore appended to the name.

  use classicParams, only : readInParams
  use readJobOpts,   only : readOptions

  implicit none

  !--- Input
  integer,   intent(in) :: classic_parm_iu !<CLASSIC_PARM file unit number\f$[unit-less]\f$
  !integer*4, intent(in) :: mynode !<Variable description\f$[units]\f$
  !
  !==================================================================
  ! CLASSIC Parameters and Options
  !==================================================================
  !
  !--- Read CLASSIC parameters from namelists.
  !    Note that nol2pfts is defined in psizes_19, but CLASSIC will use the definition in readInParams.

  rewind(classic_parm_iu)
  call readInParams(classic_parm_iu)
  rewind(classic_parm_iu)
  call readOptions(classic_parm_iu)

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
