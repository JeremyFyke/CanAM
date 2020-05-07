!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      subroutine INIT_EM_CO2_SCENARIO(irefyre,irefmne,mynode)
c***********************************************************************
c Read surface anthropogenic co2 emission scenario value from a file named EM_SCENARIO
c Based on deck init_vtau_scenario.
c
c Input
c   integer*4 mynode  ...mpi node (used to restrict I/O to node 0)
c
c Output
c   integer   irefyre ...Reference year to be used in surface co2 emissions
c                        scenario.
c   integer   irefmne ...Reference month to be used in surface co2 emissions
c                        scenario.
c
c Jason Cole 21 January 2018 - Added vtau file type
c Jason Cole 14 December 2016 - Initial version
c***********************************************************************
      use em_defs

      implicit none

      !--- Input
      integer*4 :: mynode	!<Variable description\f$[units]\f$

      !--- Output
      integer :: irefyre	!<Variable description\f$[units]\f$
      integer :: irefmne	!<Variable description\f$[units]\f$
C==================================================================
C PHYSICAL (ADJUSTABLE) PARAMETERS
C
C Define and document here any adjustable parameters.
C This should be variable described using the Doxygen format above as
C well as a description of its minimum/default/maximum.
C
C Here is an example,
C
C REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
C           !! It is compute differently when using bulk or PAM aerosols.
C           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
C==================================================================

      !--- Local
      integer :: iu, newunit
      logical :: ok
      integer, parameter :: verbose=2

c-----------------------------------------------------------------------
      !--- Read surface co2 emissions control parmsub parameters from a namelist
      inquire(file='EM_CONFIG',exist=ok)
      if (ok) then
        iu=newunit(0)
        open(iu,file='EM_CONFIG',form='formatted')
        read(iu,nml=em_config)
        close(iu)
        if (mynode.eq.0) then
          write(6,*)' '
          write(6,em_config)
          write(6,*)' '
          call flush(6)
        endif
      else
        write(6,*)'Namelist file EM_CONFIG is missing.'
        call xit("INIT_EM_CO2_SCENARIO",-1)
      endif

      !--- determine irefyre from value in namelist.
      irefyre=0
      if(em_scn_mode.lt.0)  then
        irefyre=(abs(em_scn_mode))/100
        irefmne=-1
      elseif (em_scn_mode.gt.0)  then
        irefyre=(abs(em_scn_mode))/100
        irefmne=abs(mod(em_scn_mode,100))
      endif

      if (mynode.eq.0 .and. verbose.gt.1) then
        write(6,*)' '
        write(6,*)' em_scn_mode,irefyre=',
     &              em_scn_mode,irefyre
        write(6,*)' em_scn_mode,irefmne=',
     &              em_scn_mode,irefmne
      endif

      end subroutine init_em_co2_scenario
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
