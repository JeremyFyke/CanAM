#include "cppdef_config.h"

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine init_vtau_scenario(irefyrv,irefmnv,mynode,ivtau, &
                                    ioffyrv)
  !***********************************************************************
  ! read stratospheric aerosol scenario value from a file named vtau_scenario
  !
  ! input
  !   integer*4 :: mynode  ...mpi node (used to restrict i/o to node 0)
  !
  ! output
  !   integer   :: irefyrv ...reference year to be used in stratospheric aerosol
  !                        scenario.
  !   integer   :: irefmnv ...reference month to be used in stratospheric aerosol
  !                        scenario.
  !
  ! slava kharin 13 june 2019 - added vtau_offset_year
  ! jason cole 21 january 2018 - added vtau file type
  ! jason cole 14 december 2016 - initial version
  !***********************************************************************
  use vtau_defs

  implicit none

  !--- input
  integer*4, intent(in) :: mynode !< Variable description\f$[units]\f$

  !--- output
  integer, intent(inout) :: irefyrv !< Variable description\f$[units]\f$
  integer, intent(inout) :: irefmnv !< Variable description\f$[units]\f$
  integer, intent(inout) :: ivtau   !< Switch for type of stratospheric aerosol \f$[unitless]\f$
  integer, intent(inout) :: ioffyrv !< Variable description\f$[units]\f$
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
  !--- read stratospheric aerosol control parmsub parameters from a namelist
  print *, "boo"
  inquire(file='VTAU_CONFIG',exist=ok)
  print *, "foo"
  if (ok) then
    iu=newunit(0)
    open(iu,file='VTAU_CONFIG',form='formatted')
    read(iu,nml=vtau_config)
    close(iu)
    if (mynode==0) then
      write(6,*)' '
      write(6,vtau_config)
      write(6,*)' '
      call flush(6)
    end if
  else
    write(6,*)'Namelist file VTAU_CONFIG is missing.'
    call xit("INIT_VTAU_SCENARIO",-1)
  end if

  !--- set "ivtau" based on vtaufile_type
  ivtau = vtaufile_type

  !--- determine irefyrv from value in namelist.
  irefyrv=0
  if (vtau_scn_mode<0) then
    irefyrv=(abs(vtau_scn_mode))/100
    irefmnv=-1
  else if (vtau_scn_mode>0) then
    irefyrv=(abs(vtau_scn_mode))/100
    irefmnv=abs(mod(vtau_scn_mode,100))
  end if

  !--- set "ioffyrv"  based on vtau_offset_year
  ioffyrv = vtau_offset_year

  if (mynode==0 .and. verbose>1) then
    write(6,*)' '
    write(6,*)' vtau_scn_mode,irefyrv=', &
               vtau_scn_mode,irefyrv
    write(6,*)' vtau_scn_mode,irefmnv=', &
               vtau_scn_mode,irefmnv
    write(6,*)' vtau_scn_mode,ioffyrv=', &
               vtau_scn_mode,ioffyrv
  end if

end subroutine init_vtau_scenario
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
