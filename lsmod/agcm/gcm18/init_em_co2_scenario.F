%DECK INIT_EM_CO2_SCENARIO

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
      integer*4 :: mynode

      !--- Output
      integer :: irefyre, irefmne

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
