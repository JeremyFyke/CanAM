!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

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
      integer*4 :: mynode	!<Variable description\f$[units]\f$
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
      integer :: PHYS_PARM_IU
      COMMON/PHYSPARMIU/ PHYS_PARM_IU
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
        write(6,*) 'initi_tracer_corr PHYS_PARM_IU: ',PHYS_PARM_IU 
        rewind(PHYS_PARM_IU)
        read(PHYS_PARM_IU,nml=tracer_corr,END=100) ! use defaults if the tracer_corr namelist does not exist in PHYS_PARM
!        close(iu)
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
