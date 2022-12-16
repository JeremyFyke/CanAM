!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module cpl_itf

 use cpl_init_mod, only: cpl_init
 use cpl_gem_mod,  only: cpl_init_fields, cpl_recv_fields
 use cpl_gem_mod,  only: cpl_send_fields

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

      subroutine cpl_step(F_stepcount, F_stepdriver)
        implicit none

        integer, intent(in) :: F_stepcount, F_stepdriver

        call cpl_init_fields(F_stepcount)

        call cpl_recv_fields(F_stepcount)

        return
      end subroutine cpl_step

      subroutine cpl_update (F_stepcount)
       implicit none

       integer, intent(in) :: F_stepcount

       call cpl_send_fields(F_stepcount)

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
