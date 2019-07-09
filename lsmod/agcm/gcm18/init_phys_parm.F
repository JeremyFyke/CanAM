%DECK INIT_PHYS_PARM
      subroutine INIT_PHYS_PARM(mynode)
c***********************************************************************
c Read physical parameter values from a file named PHYS_PARM
c
c Input
c   integer*4 mynode  ...mpi node (used to restrict I/O to node 0)
c
c Jason Cole ...8 Dec 2017
c***********************************************************************

      use phys_parm_defs

      implicit none

      !--- Input
      integer*4 :: mynode

      !--- Local
      integer :: iu, newunit
      logical :: ok
      integer, parameter :: verbose=2

c-----------------------------------------------------------------------
      !--- Set the physical parameter defaults
      pp_solar_const = 1361.0 ! Units => W/m^2
      pp_rdm_num_pert = 0     ! Unitless

      !--- Read physical parameter set in parmsub from a namelist

      inquire(file='PHYS_PARM',exist=ok)
      if (ok) then
        iu=newunit(0)
        open(iu,file='PHYS_PARM',form='formatted')
        read(iu,nml=phys_parm)
        close(iu)
        if (mynode.eq.0) then
          write(6,*)' '
          write(6,phys_parm)
          write(6,*)' '
          call flush(6)
        endif
      else
        write(6,*)'Namelist file PHYS_PARM is missing.'
        call xit("INIT_PHYS_PARM",-1)
      endif

      end subroutine init_phys_parm
