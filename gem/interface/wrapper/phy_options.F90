!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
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

#include "cppdef_config.h"

module phy_options
   use phy_typedef, only: PHY_ERROR
   implicit none
   public
   save
   
   real,    parameter :: FACTDT            = 1.

   integer, parameter :: LEVMAX            = 200 !# NOMBRE MAXIMUM DE NIVEAUX POUR LA PHYSIQUE

   integer, parameter :: PHY_CTRL_NML_OK   = 1001
   integer, parameter :: PHY_CTRL_INI_OK   = 1003

   integer, parameter :: OPT_OPTIX_OLD     = 1
   integer, parameter :: OPT_OPTIX_NEW     = 2


   logical           :: chemistry    = .false.
   logical           :: climat       = .false.
   integer           :: date(14)     = 0
   real              :: delt         = 0.
   character(len=4),  pointer :: dyninread_list_s(:) => NULL()
   logical           :: dynout       = .false.
   logical           :: impflx       = .false.
   logical           :: inincr       = .false.
   integer           :: ioptix       = OPT_OPTIX_OLD
   logical           :: offline      = .false.
   integer           :: phy_init_ctrl = PHY_ERROR
   integer           :: tlift        = 0
   logical           :: vstag        = .false.

   integer, parameter, public :: nadv_MAXTR3D     = 25
   integer, parameter, public :: adv_MAXTR3D      = 25
   integer, parameter, public :: tile_MAX         = 10

      logical, save, public           :: lcsw
      logical, save, public           :: lclw
      logical, save, public           :: lsbeg
      logical, save, public           :: lsgg
      logical, save, public           :: lshf
      logical, save, public           :: lsrad
      logical, save, public           :: lssp
      logical, save, public           :: lscosp
      logical, save, public           :: lstr
      logical, save, public           :: lsst
      logical, save, public           :: interp_ghgts

      integer, save, public           :: moist
      integer, save, public           :: itrvar
      integer, save, public           :: leftbot_i0
      integer, save, public           :: leftbot_j0


   integer, save, public           :: p_runlgt     = -1
   namelist /physics_cfgs/ p_runlgt
   namelist /physics_cfgs_p/ p_runlgt
   character(len=32), save, public :: indiag_list_s(128) = ' '
   namelist /physics_cfgs/ indiag_list_s
   namelist /physics_cfgs_p/ indiag_list_s

   integer, save, public           :: ninblocx     = 1
   namelist /physics_cfgs/ ninblocx
   namelist /physics_cfgs_p/ ninblocx

   integer, save, public           :: ninblocy     = 1
   namelist /physics_cfgs/ ninblocy
   namelist /physics_cfgs_p/ ninblocy

   character(len=16) :: phystat_freq_S = '0h'
   namelist /physics_cfgs/ phystat_freq_S
   namelist /physics_cfgs_p/ phystat_freq_S

   character(len=32) :: phystat_list_s(64) = ' '
   namelist /physics_cfgs/ phystat_list_s
   namelist /physics_cfgs_p/ phystat_list_s

   logical           :: phystat_dble_l = .false.
   namelist /physics_cfgs/ phystat_dble_l
   namelist /physics_cfgs_p/ phystat_dble_l

   logical           :: phystat_2d_l = .false.
   namelist /physics_cfgs/ phystat_2d_l
   namelist /physics_cfgs_p/ phystat_2d_l


   !# physics nml vars
      integer, save, public           :: icsw = 3600
      namelist /physics_cfgs/ icsw
      namelist /physics_cfgs_p/ icsw
      integer, save, public           :: iclw = 3600
      namelist /physics_cfgs/ iclw
      namelist /physics_cfgs_p/ iclw
      integer, save, public           :: incd = 1
      namelist /physics_cfgs/ incd
      namelist /physics_cfgs_p/ incd
      integer, save, public           :: isbeg = 86400
      namelist /physics_cfgs/ isbeg
      namelist /physics_cfgs_p/ isbeg
      integer, save, public           :: isgg = 43200
      namelist /physics_cfgs/ isgg
      namelist /physics_cfgs_p/ isgg
      integer, save, public           :: ishf = 0
      namelist /physics_cfgs/ ishf
      namelist /physics_cfgs_p/ ishf
      integer, save, public           :: israd = 86400
      namelist /physics_cfgs/ israd
      namelist /physics_cfgs_p/ israd
      integer, save, public           :: issp = 43200
      namelist /physics_cfgs/ issp
      namelist /physics_cfgs_p/ issp
      integer, save, public           :: iscosp = 0
      namelist /physics_cfgs/ iscosp
      namelist /physics_cfgs_p/ iscosp
      integer, save, public           :: isulf = 1
      namelist /physics_cfgs/ isulf
      namelist /physics_cfgs_p/ isulf
      integer, save, public           :: istr = 86400
      namelist /physics_cfgs/ istr
      namelist /physics_cfgs_p/ istr
      integer, save, public           :: isst = 7200
      namelist /physics_cfgs/ isst
      namelist /physics_cfgs_p/ isst
      integer, save, public           :: igwd = 1
      namelist /physics_cfgs/ igwd
      namelist /physics_cfgs_p/ igwd
      integer, save, public           :: jlatpr = 0
      namelist /physics_cfgs/ jlatpr
      namelist /physics_cfgs_p/ jlatpr
      integer, save, public           :: nadim = 4
      namelist /physics_cfgs/ nadim
      namelist /physics_cfgs_p/ nadim
      integer, save, public           :: nazmth = 8
      namelist /physics_cfgs/ nazmth
      namelist /physics_cfgs_p/ nazmth
      integer, save, public           :: ncdim = 15
      namelist /physics_cfgs/ ncdim
      namelist /physics_cfgs_p/ ncdim
      integer, save, public           :: nhar = 15
      namelist /physics_cfgs/ nhar
      namelist /physics_cfgs_p/ nhar
      integer, save, public           :: iocean = 0
      namelist /physics_cfgs/ iocean
      namelist /physics_cfgs_p/ iocean
      integer, save, public           :: icemod = 0
      namelist /physics_cfgs/ icemod
      namelist /physics_cfgs_p/ icemod
      integer, save, public           :: itrac = 1
      namelist /physics_cfgs/ itrac
      namelist /physics_cfgs_p/ itrac
      character*8, save, public       :: moist_version = "   Q"
      namelist /physics_cfgs/ moist_version
      namelist /physics_cfgs_p/ moist_version
      character*8, save, public       :: tracer_variable_type = "   Q"
      namelist /physics_cfgs/ tracer_variable_type
      namelist /physics_cfgs_p/ tracer_variable_type
!
      logical, save, public           :: envelop = .true.
      namelist /physics_cfgs/ envelop
      namelist /physics_cfgs_p/ envelop
      logical, save, public           :: gspong = .false.
      namelist /physics_cfgs/ gspong
      namelist /physics_cfgs_p/ gspong
#if defined (mam)
      logical, save, public           :: gnogwds = .true.
      namelist /physics_cfgs/ gnogwds
      namelist /physics_cfgs_p/ gnogwds
      logical, save, public           :: gnogwdh = .false.
      namelist /physics_cfgs/ gnogwdh
      namelist /physics_cfgs_p/ gnogwdh
      logical, save, public           :: gnogwdm = .false.
      namelist /physics_cfgs/ gnogwdm
      namelist /physics_cfgs_p/ gnogwdm
      logical, save, public           :: lmam = .true.
      namelist /physics_cfgs/ lmam
      namelist /physics_cfgs_p/ lmam
#else
      logical, save, public           :: gnogwds = .false.
      namelist /physics_cfgs/ gnogwds
      namelist /physics_cfgs_p/ gnogwds
      logical, save, public           :: gnogwdh = .false.
      namelist /physics_cfgs/ gnogwdh
      namelist /physics_cfgs_p/ gnogwdh
      logical, save, public           :: gnogwdm = .false.
      namelist /physics_cfgs/ gnogwdm
      namelist /physics_cfgs_p/ gnogwdm
      logical, save, public           :: lmam = .false.
      namelist /physics_cfgs/ lmam
      namelist /physics_cfgs_p/ lmam
#endif
!
      real,    save, public           :: qmin = 1.0e-10
      namelist /physics_cfgs/ qmin
      namelist /physics_cfgs_p/ qmin

        integer, save, public           :: em_aerosols = -1
        namelist /physics_cfgs/ em_aerosols
        namelist /physics_cfgs_p/ em_aerosols
        integer, save, public           :: conc_ozone = -1
        namelist /physics_cfgs/ conc_ozone
        namelist /physics_cfgs_p/ conc_ozone
        integer, save, public           :: ghg_internal_init = 2
        namelist /physics_cfgs/ ghg_internal_init
        namelist /physics_cfgs_p/ ghg_internal_init
        integer, save, public           :: ghg_co2 = -1
        namelist /physics_cfgs/ ghg_co2
        namelist /physics_cfgs_p/ ghg_co2
        integer, save, public           :: ghg_ch4 = -1
        namelist /physics_cfgs/ ghg_ch4
        namelist /physics_cfgs_p/ ghg_ch4
        integer, save, public           :: ghg_n2o = -1
        namelist /physics_cfgs/ ghg_n2o
        namelist /physics_cfgs_p/ ghg_n2o
        integer, save, public           :: ghg_cfc11 = -1
        namelist /physics_cfgs/ ghg_cfc11
        namelist /physics_cfgs_p/ ghg_cfc11
        integer, save, public           :: ghg_cfc12 = -1
        namelist /physics_cfgs/ ghg_cfc12
        namelist /physics_cfgs_p/ ghg_cfc12
        integer, save, public           :: ghg_cfc113 = -1
        namelist /physics_cfgs/ ghg_cfc113
        namelist /physics_cfgs_p/ ghg_cfc113
        integer, save, public           :: ghg_cfc114 = -1
        namelist /physics_cfgs/ ghg_cfc114
        namelist /physics_cfgs_p/ ghg_cfc114
        integer, save, public           :: em_co2 = 0
        namelist /physics_cfgs/ em_co2
        namelist /physics_cfgs_p/ em_co2
        integer, save, public           :: ghg_co2_offset = 0
        namelist /physics_cfgs/ ghg_co2_offset
        namelist /physics_cfgs_p/ ghg_co2_offset
        integer, save, public           :: ghg_ch4_offset = 0
        namelist /physics_cfgs/ ghg_ch4_offset
        namelist /physics_cfgs_p/ ghg_ch4_offset
        integer, save, public           :: ghg_n2o_offset = 0
        namelist /physics_cfgs/ ghg_n2o_offset
        namelist /physics_cfgs_p/ ghg_n2o_offset
        integer, save, public           :: ghg_cfc11_offset = 0
        namelist /physics_cfgs/ ghg_cfc11_offset
        namelist /physics_cfgs_p/ ghg_cfc11_offset
        integer, save, public           :: ghg_cfc12_offset = 0
        namelist /physics_cfgs/ ghg_cfc12_offset
        namelist /physics_cfgs_p/ ghg_cfc12_offset
        integer, save, public           :: ghg_cfc113_offset = 0
        namelist /physics_cfgs/ ghg_cfc113_offset
        namelist /physics_cfgs_p/ ghg_cfc113_offset
        integer, save, public           :: ghg_cfc114_offset = 0
        namelist /physics_cfgs/ ghg_cfc114_offset
        namelist /physics_cfgs_p/ ghg_cfc114_offset

      integer, save, public               :: nadv_Tr3d_ntr

      character*4, save, public           :: nadv_Tr3d_name_S(nadv_MAXTR3D) = ''
      namelist /physics_cfgs/ nadv_Tr3d_name_S
      namelist /physics_cfgs_p/ nadv_Tr3d_name_S

      character*8, save, public           :: nadv_trmw(nadv_MAXTR3D)
      namelist /physics_cfgs/ nadv_trmw
      namelist /physics_cfgs_p/ nadv_trmw
      real, save, public                  :: nadv_itrmw(nadv_MAXTR3D)

      character*2, save, public           :: nadv_trphs(nadv_MAXTR3D)
      namelist /physics_cfgs/ nadv_trphs
      namelist /physics_cfgs_p/ nadv_trphs
      integer, save, public               :: nadv_itrphs(nadv_MAXTR3D)

      character*2, save, public           :: nadv_trwet(nadv_MAXTR3D)
      namelist /physics_cfgs/ nadv_trwet
      namelist /physics_cfgs_p/ nadv_trwet
      integer, save, public               :: nadv_itrwet(nadv_MAXTR3D)

      character*2, save, public           :: nadv_trdry(nadv_MAXTR3D)
      namelist /physics_cfgs/ nadv_trdry
      namelist /physics_cfgs_p/ nadv_trdry
      integer, save, public               :: nadv_itrdry(nadv_MAXTR3D)

      character*2, save, public           :: nadv_trcch(nadv_MAXTR3D)
      namelist /physics_cfgs/ nadv_trcch
      namelist /physics_cfgs_p/ nadv_trcch
      integer, save, public               :: nadv_itrcch(nadv_MAXTR3D)

      integer, save, public               :: adv_Tr3d_ntr
      character*4, save, public           :: adv_Tr3d_name_S(adv_MAXTR3D) = ''
      namelist /physics_cfgs/ adv_Tr3d_name_S
      namelist /physics_cfgs_p/ adv_Tr3d_name_S

      character*8, save, public           :: adv_trmw(adv_MAXTR3D)
      namelist /physics_cfgs/ adv_trmw
      namelist /physics_cfgs_p/ adv_trmw
      real, save, public                  :: adv_itrmw(adv_MAXTR3D)

      character*2, save, public           :: adv_trphs(adv_MAXTR3D)
      namelist /physics_cfgs/ adv_trphs
      namelist /physics_cfgs_p/ adv_trphs
      integer, save, public               :: adv_itrphs(adv_MAXTR3D)

      character*2, save, public           :: adv_trwet(adv_MAXTR3D)
      namelist /physics_cfgs/ adv_trwet
      namelist /physics_cfgs_p/ adv_trwet
      integer, save, public               :: adv_itrwet(adv_MAXTR3D)

      character*2, save, public           :: adv_trdry(adv_MAXTR3D)
      namelist /physics_cfgs/ adv_trdry
      namelist /physics_cfgs_p/ adv_trdry
      integer, save, public               :: adv_itrdry(adv_MAXTR3D)

      character*2, save, public           :: adv_trcch(adv_MAXTR3D)
      namelist /physics_cfgs/ adv_trcch
      namelist /physics_cfgs_p/ adv_trcch
      integer, save, public               :: adv_itrcch(adv_MAXTR3D)

      character*4, save, public           :: tile_iwt_S(tile_MAX) = ''
      namelist /physics_cfgs/ tile_iwt_S
      namelist /physics_cfgs_p/ tile_iwt_S

      character*4, save, public           :: tile_ikt_S(tile_MAX) = ''
      namelist /physics_cfgs/ tile_ikt_S
      namelist /physics_cfgs_p/ tile_ikt_S

      character*4, save, public           :: tile_ilt_S(tile_MAX) = ''
      namelist /physics_cfgs/ tile_ilt_S
      namelist /physics_cfgs_p/ tile_ilt_S

      integer, save, public           :: iflm = 0
      namelist /physics_cfgs/ iflm
      namelist /physics_cfgs_p/ iflm


contains
!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
   function phy_options_init() result(F_istat)
      implicit none 
      integer :: F_istat
#include <rmnlib_basics.hf>
      logical, save :: init_L = .false.
      F_istat = RMN_OK
      if (init_L) return
      init_L = .true.
      indiag_list_s(1) = 'DEFAULT LIST'
      return
   end function phy_options_init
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
end module phy_options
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
