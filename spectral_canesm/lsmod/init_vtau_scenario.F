#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      subroutine INIT_VTAU_SCENARIO(irefyrv,irefmnv,mynode,ivtau,
     &     ioffyrv)
c***********************************************************************
c Read stratospheric aerosol scenario value from a file named VTAU_SCENARIO
c
c Input
c   integer*4 mynode  ...mpi node (used to restrict I/O to node 0)
c
c Output
c   integer   irefyrv ...Reference year to be used in stratospheric aerosol
c                        scenario.
c   integer   irefmnv ...Reference month to be used in stratospheric aerosol
c                        scenario.
c
c Slava Kharin 13 June 2019 - Added vtau_offset_year
c Jason Cole 21 January 2018 - Added vtau file type
c Jason Cole 14 December 2016 - Initial version
c***********************************************************************
      use vtau_defs

      implicit none

      !--- Input
      integer*4 :: mynode	!<Variable description\f$[units]\f$

      !--- Output
      integer :: irefyrv	!<Variable description\f$[units]\f$
      integer :: irefmnv	!<Variable description\f$[units]\f$
      integer :: ivtau		!<Variable description\f$[units]\f$
      integer :: ioffyrv	!<Variable description\f$[units]\f$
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
      !--- Read stratospheric aerosol control parmsub parameters from a namelist
      print *, "boo"
      inquire(file='VTAU_CONFIG',exist=ok)
      print *, "foo"
      if (ok) then
        iu=newunit(0)
        open(iu,file='VTAU_CONFIG',form='formatted')
        read(iu,nml=vtau_config)
        close(iu)
        if (mynode.eq.0) then
          write(6,*)' '
          write(6,vtau_config)
          write(6,*)' '
          call flush(6)
        endif
      else
        write(6,*)'Namelist file VTAU_CONFIG is missing.'
        call xit("INIT_VTAU_SCENARIO",-1)
      endif

      !--- Set "ivtau" based on vtaufile_type
      ivtau = vtaufile_type

      !--- determine irefyrv from value in namelist.
      irefyrv=0
      if(vtau_scn_mode.lt.0)  then
        irefyrv=(abs(vtau_scn_mode))/100
        irefmnv=-1
      elseif (vtau_scn_mode.gt.0)  then
        irefyrv=(abs(vtau_scn_mode))/100
        irefmnv=abs(mod(vtau_scn_mode,100))
      endif

      !--- Set "ioffyrv"  based on vtau_offset_year
      ioffyrv = vtau_offset_year

      if (mynode.eq.0 .and. verbose.gt.1) then
        write(6,*)' '
        write(6,*)' vtau_scn_mode,irefyrv=',
     &              vtau_scn_mode,irefyrv
        write(6,*)' vtau_scn_mode,irefmnv=',
     &              vtau_scn_mode,irefmnv
        write(6,*)' vtau_scn_mode,ioffyrv=',
     &              vtau_scn_mode,ioffyrv
      endif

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
