!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module cpl_itf

 use cpl_init_mod, only: cpl_init
 use cpl_step_mod, only: cpl_step

 implicit none

 integer, parameter :: CPL_COMPATIBILITY_LVL = 1

 contains
      integer function cpl_nml (F_namelistf_S, F_unout)
      implicit none
      character(len=*), intent(in) :: F_namelistf_S
      integer, intent(in)          :: F_unout
      cpl_nml= 0
      if (F_namelistf_S == '' .and. F_unout >=0) print *,'cpl_nml (stub)',F_namelistf_S
      return
      end function cpl_nml

      subroutine cpl_update (F_f2u, F_name_S, F_pos, F_ni, rho, u, v, vmod, cmu, cplu)
      implicit none
!!!#include <arch_specific.hf>

      character(len=*), intent(in) :: F_name_S
      integer, intent(in)          :: F_ni
      integer, dimension(2,F_ni),           intent(in)    :: F_pos
      real   , dimension  (F_ni),           intent(inout) :: F_f2u
      real   , dimension  (F_ni), optional, target,&
                                            intent(in)    :: rho, u, v, vmod
      real   , dimension  (F_ni), optional, target,&
                                            intent(inout) :: cmu
      logical, optional, intent(out) :: cplu

      cplu = .false.
      if (CPL_COMPATIBILITY_LVL == 0) print *,'cpl_update (stub)', F_f2u, F_name_S, F_pos, F_ni, rho, u, v, vmod, cmu
      return
      end subroutine cpl_update

      subroutine cpl_restart (F_WorR_S)
      implicit none
      character(len=*),intent(in) :: F_WorR_S
      if (CPL_COMPATIBILITY_LVL == 0) print *,'cpl_restart (stub)', F_WorR_S
      return
      end subroutine cpl_restart

      subroutine cpl_terminate (F_pcomm_L)
      implicit none
      logical, intent(in) :: F_pcomm_L
      if (CPL_COMPATIBILITY_LVL == 0) print *,'cpl_terminate (stub)', F_pcomm_L
      return
      end subroutine cpl_terminate

      subroutine cpl_snapshot (F_mode)
      implicit none
      character(len=*), intent(in) :: F_mode
      if (CPL_COMPATIBILITY_LVL == 0) print *,'cpl_snapshot (stub)', F_mode
      return
      end subroutine cpl_snapshot

end module cpl_itf
