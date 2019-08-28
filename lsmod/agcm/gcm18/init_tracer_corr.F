C DECK INIT_TRACER_CORR
      subroutine INIT_TRACER_CORR(mynode)
c***********************************************************************
c Read parameter values from a file named PHYS_PARM
c
c Input
c   integer*4 mynode  ...mpi node (used to restrict I/O to node 0)
c
c Slava Kharin ...30 Jul 2019
c***********************************************************************

      use tracer_corr_defs

      implicit none

      !--- Input
      integer*4 :: mynode

      !--- Local
      integer :: iu, newunit
      logical :: ok
      integer, parameter :: verbose=2

c-----------------------------------------------------------------------
      !--- Set the tracer correction parameter defaults
      reset_tracer_at_kount = 0 ! kount value at which tracer corrections are reset
                                ! (typically the kount value in the 1st restart file of the run)
      reset_tracer_corr = 0     ! reset all tracer corrections computed in ENERSVB if set to 1
      reset_xsfx_corr = 0       ! reset XSFX tracer corrections XSFXCORR in GCM18 if set to 1

      !--- Read physical parameter set in parmsub from a namelist

      inquire(file='PHYS_PARM',exist=ok)
      if (ok) then
        iu=newunit(0)
        open(iu,file='PHYS_PARM',form='formatted')
        read(iu,nml=tracer_corr,END=100) ! use defaults if the tracer_corr namelist does not exist in PHYS_PARM
        close(iu)
 100    continue
        if (mynode.eq.0) then
          write(6,*)' '
          write(6,tracer_corr)
          write(6,*)' '
          call flush(6)
        endif
      else
        write(6,*)'Namelist file PHYS_PARM is missing.'
        call xit("INIT_TRACER_CORR",-1)
      endif

      end subroutine init_tracer_corr
