!-------------------------------------- LICENCE BEGIN ------------------------
!Environment Canada - Atmospheric Science and Technology License/Disclaimer,
!                     version 3; Last Modified: May 7, 2008.
!This is free but copyrighted software; you can use/redistribute/modify it under the terms
!of the Environment Canada - Atmospheric Science and Technology License/Disclaimer
!version 3 or (at your option) any later version that should be found at:
!http://collaboration.cmc.ec.gc.ca/science/rpn.comm/license.html
!
!This software is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
!without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!See the above mentioned License/Disclaimer for more details.
!You should have received a copy of the License/Disclaimer along with this software;
!if not, you can write to: EC-RPN COMM Group, 2121 TransCanada, suite 500, Dorval (Quebec),
!CANADA, H9P 1J3; or send e-mail to service.rpn@ec.gc.ca
!-------------------------------------- LICENCE END --------------------------

module phy_nml_mod
   use clib_itf_mod, only: clib_isreadok, clib_toupper
   use debug_mod, only: init2nan_L
   use str_mod, only: str_concat, str_toreal
   use phy_status, only: PHY_ERROR, PHY_NONE, PHY_OK, PHY_CTRL_NML_OK, phy_init_ctrl
   use phy_options
   use rpn_comm_itf_mod, only: RPN_COMM_GRID
  private
   public :: phy_nml

!!!#include <arch_specific.hf>
#include <msg.h>
#include <rmnlib_basics.hf>

   include "cccmaphy_version.inc"

contains

   !/@*
   function phy_nml(F_namelist) result(F_status)
      implicit none
      !@object Set defaults values and read physics namelists to initialize physics configuration
      !@authors Desgagne, Chamberland, McTaggart-Cowan, Spacek -- Spring 2014
      !@revision

      !@Arguments
      ! F_namelist    File name containing the namelists to read
      character(len=*), intent(in) :: F_namelist

      !@return
      integer :: F_status
      !*@/

      integer :: err
      character(len=1024) :: msg_S
      !-------------------------------------------------------------------
      F_status      = PHY_ERROR
      phy_init_ctrl = PHY_ERROR

      !# Print Banner
      call msg(MSG_INFO, '   ************************************************************')
      write(msg_S, "(3x,'Package: ',a,5x,'version: ',a)") &
           trim(CCCMAPHY_NAME_S), trim(CCCMAPHY_VERSION_S)
      call msg(MSG_INFO, msg_S)
      write(msg_S, "(3x,'Release of: ',a,5x,'COMPILER: ',a)") &
           trim(CCCMAPHY_DSTP_S), trim(CCCMAPHY_EC_ARCH_S)
      call msg(MSG_INFO, msg_S)
      call msg(MSG_INFO, '   ************************************************************')

      !# Reading namelists physics_cfgs from file F_namelist
      !# Return code F_status will be set to 0 or 1 if no error occurs.

      err = phy_options_init()
      if (.not.RMN_IS_OK(err)) return
      err = phy_nml_read(F_namelist)
      if (.not.RMN_IS_OK(err)) return
      if (err == RMN_OK) then
         F_status = PHY_NONE
         return
      endif

      !#
      err = phy_nml_post_init()
      if (.not.RMN_IS_OK(err)) return
      call phy_nml_print()

      phy_init_ctrl = PHY_CTRL_NML_OK
      F_status = PHY_OK
      !-------------------------------------------------------------------
      return
   end function phy_nml


   function phy_nml_read(m_namelist) result(m_istat)
      implicit none
      character(len=*), intent(in) :: m_namelist
      integer :: m_istat
      character(len=1024) :: msg_S, namelist_S, name_S
      integer :: istat, unf
      integer :: mynode
      !----------------------------------------------------------------
      m_istat = RMN_ERR
      name_S = '(phy_nml)'
      namelist_S = '&physics_cfgs'

      unf = 0
      istat = clib_isreadok(m_namelist)
      if (RMN_IS_OK(istat)) istat = fnom(unf, m_namelist, 'SEQ+OLD', 0)
      if (.not.RMN_IS_OK(istat)) then
!!$         write(msg_S,'(a,a,a,a)') trim(name_S), &
!!$              ' Using default config, ', &
!!$              'Namelist file Not found/readable: ', trim(m_namelist)
         write(msg_S,'(a,a,a,a)') trim(name_S), &
              ' Running without Physics, ', &
              'Namelist file Not found/readable: ', trim(m_namelist)
         call msg(MSG_INFO, msg_S)
         m_istat = RMN_OK
         return
      endif

      read(unf, nml=physics_cfgs, iostat=istat)
      if (istat == 0) then     !# Read ok
         m_istat = RMN_OK + 1
      else if (istat < 0) then !# EOF, nml not found
!!$         write(msg_S,'(a,a,a,a,a)') trim(name_S), &
!!$              ' Using default config, Namelist ',&
!!$              trim(namelist_S), ' not available in file: ', trim(m_namelist)
         write(msg_S,'(a,a,a,a,a)') trim(name_S), &
              ' Running without Physics, Namelist ',&
              trim(namelist_S), ' not available in file: ', trim(m_namelist)
         call msg(MSG_INFO, msg_S)
         m_istat = RMN_OK
      else !# Error
         backspace(unf)
         read(unf, '(a)') name_S
         write(msg_S,'(a,a,a,a,a,a)') '(phy_nml): Namelist', trim(namelist_S), &
              ' invalid line is ', trim(name_S), '; in file: ', trim(m_namelist)
         call msg(MSG_ERROR, msg_S)
      endif

      call rpn_comm_rank(RPN_COMM_GRID, mynode, istat)

       !# Read CanAM's PHYS_PARM namelists
      call init_phys_parm(unf, mynode)

      ! * read CAnAM's aerosol, co2, ghg, ozone, and stratospheric aerosol scenarios namelists
      call init_em_scenarios(unf, mynode)

       !# Read CanAM's surface tile info from the Namelist
      call sfc_tileinfo(unf, mynode)

      !  Read the tracer_config input namelist
      rewind(unf)
      read(unf, nml = tracer_config, iostat = istat)
      namelist_S = ' &tracer_config'
      if (istat > 0) then
         backspace(unf)
         read(unf, '(a)') name_S
         write(msg_S, '(a,a,a,a)') '(phy_nml): Error in reading namelist ', &
                                    trim(namelist_S), &
                                    'Invalid line is: ', trim(name_S)
         call msg(MSG_ERROR, msg_S)
      else if (istat < 0) then
         write(msg_S,'(a,a,a,a)') trim(name_S), &
              trim(namelist_S), ' not available in file: ', trim(m_namelist)
         call msg(MSG_ERROR, msg_S)
      end if

      istat = fclos(unf)
      !----------------------------------------------------------------
      return
   end function phy_nml_read


   subroutine phy_nml_print()
      implicit none
      integer, external :: msg_getUnit
      integer :: unout, nrec
      !----------------------------------------------------------------
      unout = msg_getUnit(MSG_INFO)
      if (unout > 0) then
         write(unout, nml=physics_cfgs_p)
         do nrec = 1, size(indiag_list_s)
            if (indiag_list_s(nrec) == ' ') exit
         enddo
         write(unout, *) 'indiag_list_s = ',indiag_list_s(1:max(1,nrec-1))
      endif
      !----------------------------------------------------------------
      return
   end subroutine phy_nml_print


   function phy_nml_check() result(m_istat)
      implicit none
      integer :: m_istat

      integer :: istat
      character(len=1024) :: msg_S
      !----------------------------------------------------------------
      m_istat = RMN_ERR

      !#TODO: indiag_list_s?
      istat = clib_toupper(input_type)

      if (.not.any(input_type == INPUT_TYPE_OPT)) then
         call str_concat(msg_S, INPUT_TYPE_OPT, ', ')
         call msg(MSG_ERROR,'(phy_nml_check) input_type = '//trim(input_type)//' : Should be one of: '//trim(msg_S))
         return
      endif

      m_istat = RMN_OK
      !----------------------------------------------------------------
      return
   end function phy_nml_check


   function phy_nml_post_init() result(m_istat)
      implicit none
      integer :: m_istat

      integer :: istat, iverb
      !----------------------------------------------------------------
      m_istat = RMN_ERR

      !# Set flags for memory debugging
      if (debug_mem_L) init2nan_L = .true.

      m_istat = RMN_OK
      !----------------------------------------------------------------
      return
   end function phy_nml_post_init

end module phy_nml_mod
