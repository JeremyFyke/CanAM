!-------------------------------------- LICENCE BEGIN ------------------------------------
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
!-------------------------------------- LICENCE END --------------------------------------

module phy_nml_mod
   use str_mod, only: str_concat
   use phy_typedef
   use phy_options
!QMW   use cnv_options
   private
   public :: phy_nml

#include <arch_specific.hf>
#include <msg.h>
#include <rmnlib_basics.hf>
#include <clib_interface_mu.hf>
#include <WhiteBoard.hf>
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

     ! integer, external :: ser_nml2, chm_nml, sfc_nml2, cnv_nml2, check_options2, msg_getUnit
      integer, external :: canam_nml, msg_getUnit

      integer :: err, unout
      character(len=512) :: str512
      !-------------------------------------------------------------------
      F_status      = PHY_ERROR
      phy_init_ctrl = PHY_ERROR
      unout         = msg_getUnit(MSG_INFO)

      !# Print Banner
      call msg(MSG_INFO, '   ************************************************************')
      write(str512, "(3x,'Package: ',a,5x,'version: ',a)") &
           trim(CCCMAPHY_NAME_S), trim(CCCMAPHY_VERSION_S)
      call msg(MSG_INFO, str512)
      write(str512, "(3x,'Release of: ',a,5x,'COMPILER: ',a)") &
           trim(CCCMAPHY_DSTP_S), trim(CCCMAPHY_EC_ARCH_S)
      call msg(MSG_INFO, str512)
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

!QMW>>>
          call phyopt_postdata
!QMW<<<
!QMW      err = phy_nml_check()
!QMW      if (.not.RMN_IS_OK(err)) return

      !# Read surface namelist
!QMW      err = sfc_nml2(F_namelist)
!QMW      if (.not.RMN_IS_OK(err)) return

      !# Read convection namelist
!QMW      err = cnv_nml2(F_namelist)
!QMW      if (.not.RMN_IS_OK(err)) return

      !# Read series namelists
!QMW      err = ser_nml2(F_namelist)
!QMW      if (.not.RMN_IS_OK(err)) return

      !# Read chemistry namelists and initialize chemistry configuration
!QMW      err = chm_nml(F_namelist, unout)
!QMW      if (err <= 0) then
!QMW         call msg(MSG_ERROR, '(phy_nml) Problem reading chemestry namelist')
!QMW         return
!QMW      endif

       !# Read CanAM namelists
      err = canam_nml(F_namelist, unout)
      if (err <= 0) then
         call msg(MSG_ERROR, '(phy_nml) Problem reading CanAM namelists')
         return
      endif

      !#
!QMW      err = phy_nml_post_init()
      if (.not.RMN_IS_OK(err)) return
      call phy_nml_print()

!QMW      err = check_options2()
!QMW      if (.not.RMN_IS_OK(err)) then
!QMW         call msg(MSG_ERROR, '(phy_nml) invalid options values in check_options')
!QMW         return
!QMW      endif

      phy_init_ctrl = PHY_CTRL_NML_OK
      F_status = PHY_OK
      !-------------------------------------------------------------------
      return
   end function phy_nml


   function phy_nml_read(m_namelist) result(m_istat)
      implicit none
      character(len=*), intent(in) :: m_namelist
      integer :: m_istat
      character(len=256) :: msg_S, namelist_S, name_S
      integer :: istat, unf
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
         write(msg_S,'(a,a,a,a,a)') trim(name_S), &
              ' Namelist', trim(namelist_S), &
              ' invalid in file: ', trim(m_namelist)
         call msg(MSG_ERROR, msg_S)
      endif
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
      character(len=512) :: str512
      !----------------------------------------------------------------
      m_istat = RMN_ERR

!QMW      istat = clib_toupper(fluvert)
!QMW      istat = clib_toupper(gwdrag)
!QMW      istat = clib_toupper(kntrad_S)
!QMW      istat = clib_toupper(longmel)
!QMW      istat = clib_toupper(pbl_diss)
!QMW      istat = clib_toupper(pbl_shal)
!QMW      istat = clib_toupper(pcptype)
!QMW      istat = clib_toupper(radfiles)
!QMW      istat = clib_toupper(radia)
!QMW      istat = clib_toupper(stcond)

!QMW      if (.not.any(fluvert == FLUVERT_OPT)) then
!QMW         call str_concat(str512,FLUVERT_OPT,', ')
!QMW         call msg(MSG_ERROR,'(phy_nml_check) fluvert = '//trim(fluvert)//' : Should be one of: '//trim(str512))
!QMW         return
!QMW      end if

!QMW      if (.not.any(gwdrag == GWDRAG_OPT)) then
!QMW         call str_concat(str512,GWDRAG_OPT,', ')
!QMW         call msg(MSG_ERROR,'(phy_nml_check) gwdrag = '//trim(gwdrag)//' : Should be one of: '//trim(str512))
!QMW         return
!QMW      endif

!QMW      if (.not.any(longmel == LONGMEL_OPT)) then
!QMW         call str_concat(str512,LONGMEL_OPT,', ')
!QMW         call msg(MSG_ERROR,'(phy_nml_check) longmel = '//trim(longmel)//' : Should be one of: '//trim(str512))
!QMW         return
!QMW      endif

!QMW      if (.not.any(pbl_diss == PBL_DISS_OPT)) then
!QMW         call str_concat(str512,PBL_DISS_OPT,', ')
!QMW         call msg(MSG_ERROR,'(phy_nml_check) pbl_diss = '//trim(pbl_diss)//' : Should be one of: '//trim(str512))
!QMW         return
!QMW      endif

!QMW      if (.not.any(pbl_shal == PBL_SHAL_OPT)) then
!QMW         call str_concat(str512,PBL_SHAL_OPT,', ')
!QMW         call msg(MSG_ERROR,'(phy_nml_check) pbl_shal = '//trim(pbl_shal)//' : Should be one of: '//trim(str512))
!QMW         return
!QMW      endif

!QMW      if (.not.any(pcptype == PCPTYPE_OPT)) then
!QMW         call str_concat(str512,PCPTYPE_OPT,', ')
!QMW         call msg(MSG_ERROR,'(phy_nml_check) pcptype = '//trim(pcptype)//' : Should be one of: '//trim(str512))
!QMW         return
!QMW      endif

!QMW      if (.not.any(radia == RADIA_OPT)) then
!QMW         call str_concat(str512,RADIA_OPT,', ')
!QMW         call msg(MSG_ERROR,'(phy_nml_check) radia = '//trim(radia)//' : Should be one of: '//trim(str512))
!QMW         return
!QMW      endif

!QMW      if (.not.any(stcond == STCOND_OPT)) then
!QMW         call str_concat(str512,STCOND_OPT,', ')
!QMW         call msg(MSG_ERROR,'(phy_nml_check) stcond = '//trim(stcond)//' : Should be one of: '//trim(str512))
!QMW         return
!QMW      endif

      m_istat = RMN_OK
      !----------------------------------------------------------------
      return
   end function phy_nml_check


   function phy_nml_post_init() result(m_istat)
      implicit none
      integer :: m_istat

      integer :: istat, iverb
      character(len=512) :: str512
      !----------------------------------------------------------------
      m_istat = RMN_ERR

      !# Copy cnv_options var to phy_options var
!QMW      convec = deep
!QMW      conv_shal = shal

      !# Offline special case
      !#TODO: already done in sfc_nml? Move to
      iverb = wb_verbosity(WB_MSG_FATAL)
      istat = wb_get('itf_phy/OFFLINE',offline)
      if (istat /= WB_OK) offline = .false.
      istat = wb_verbosity(iverb)
!QMW      if (OFFLINE) then
!QMW         FLUVERT = 'SURFACE'
!QMW         call msg(MSG_INFO,'(check_options) Offline - forcing FLUVERT = "SURFACE"')
!QMW      endif

      !# Operating mode for cldoptx regarding cloud water
!QMW      if ( any(trim(stcond) == (/'CONDS','NIL  '/)) ) then
!QMW         !# no cloud water is provided to cldoptx
!QMW         cw_rad = 0
!QMW      else if ( any(trim(stcond) == (/'NEWSUND','CONSUN '/)) ) then
         !# total cloud water only is provided to cldoptx
!QMW         cw_rad = 1
!QMW      else if (stcond(1:2) == 'MP') then
         !# both liquid and ice water are provided to cldoptx
!QMW         cw_rad = 2
!QMW      endif

!QMW      if (STCOND(1:2) /= 'MP') then
!QMW         IOPTIX = OPT_OPTIX_OLD
!QMW      else
!QMW         IOPTIX = OPT_OPTIX_NEW
!QMW      endif

      !# Climat special case
!QMW      if ((CLIMAT .or. STRATOS) .and. RADFIX) then
!QMW         !# LES MODES CLIMAT ET STRATOS DOIVENT UTILISER RADFIX=FAUX
!QMW         RADFIX = .false.
!QMW         call msg(MSG_INFO,'(phy_nml) RADFIX SET TO .FALSE. FOR CLIMATE OR STRATOS MODE')
!QMW      endif

      m_istat = RMN_OK
      !----------------------------------------------------------------
      return
   end function phy_nml_post_init

end module phy_nml_mod
