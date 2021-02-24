!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine init_aerosol_scenario(irefyra,mynode)
  !***********************************************************************
  ! read aerosol scenario value from a file named aerosol_scenario
  !
  ! input
  !   integer*4 :: mynode  ...mpi node (used to restrict i/o to node 0)
  !
  ! output
  !   integer   :: irefyra ...reference year to be used in aerosol emission
  !                        scenario (if zero, aerocomm used).
  !
  ! mike lazare ...sep 16,2009
  !***********************************************************************
  use aerosol_defs

  implicit none

  !--- input
  integer*4, intent(in) :: mynode !< Variable description\f$[units]\f$

  !--- output
  integer, intent(inout) :: irefyra !< Variable description\f$[units]\f$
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
  integer :: iu !<
  integer :: newunit !<
  logical :: ok !<
  integer, parameter :: verbose=2 !<
  !-----------------------------------------------------------------------
  !--- read aerosol control parmsub parameters from a namelist
  inquire(file='AEROSOL_CONFIG',exist=ok)
  if (ok) then
    iu=newunit(0)
    open(iu,file='AEROSOL_CONFIG',form='formatted')
    read(iu,nml=aerosol_config)
    close(iu)
    if (mynode==0) then
      write(6,*)' '
      write(6,aerosol_config)
      write(6,*)' '
      call flush(6)
    end if
  else
    write(6,*)'Namelist file AEROSOL_CONFIG is missing.'
    call xit("INIT_AEROSOL_SCENARIO",-1)
  end if

  !--- determine irefyra from value in namelist.
  irefyra=0
  if (aerosol_scn_mode<0) then
    irefyra=(abs(aerosol_scn_mode))/100
  end if

  if (mynode==0 .and. verbose>1) then
    write(6,*)' '
    write(6,*)' aerosol_scn_mode,irefyra=', &
               aerosol_scn_mode,irefyra
  end if

end subroutine init_aerosol_scenario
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
