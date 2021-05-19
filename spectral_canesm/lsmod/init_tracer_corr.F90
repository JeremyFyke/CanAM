!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine init_tracer_corr(mynode)
  !***********************************************************************
  ! read parameter values from a file named phys_parm
  !
  ! input
  !   integer*4 :: mynode  ...mpi node (used to restrict i/o to node 0)
  !
  ! slava kharin ...30 jul 2019
  !***********************************************************************

  use tracer_corr_defs

  implicit none

  !--- input
  integer*4, intent(in) :: mynode !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  !--- local
  integer :: phys_parm_iu !<
  common/physparmiu/ phys_parm_iu
  logical :: ok !<
  integer, parameter :: verbose=2 !<

  !-----------------------------------------------------------------------
  !--- set the tracer correction parameter defaults
  reset_tracer_at_kount = 0 ! kount value at which tracer corrections are reset
  ! (typically the kount value in the 1st restart file of the run)
  reset_tracer_corr = 0     ! reset all tracer corrections computed in enersvb if set to 1
  reset_xsfx_corr = 0       ! reset xsfx tracer corrections xsfxcorr in gcm18 if set to 1

  !--- read physical parameter set in parmsub from a namelist

  inquire(file='PHYS_PARM',exist=ok)
  if (ok) then
    write(6,*) 'initi_tracer_corr PHYS_PARM_IU: ',phys_parm_iu
    rewind(phys_parm_iu)
    read(phys_parm_iu,nml=tracer_corr,end=100) ! use defaults if the tracer_corr namelist does not exist in phys_parm
    !        close(iu)
100 continue
    if (mynode==0) then
      write(6,*)' '
      write(6,tracer_corr)
      write(6,*)' '
      call flush(6)
    end if
  else
    write(6,*)'Namelist file PHYS_PARM is missing.'
    call xit("INIT_TRACER_CORR",-1)
  end if

end subroutine init_tracer_corr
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
