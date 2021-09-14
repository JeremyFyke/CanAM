!-------------------------------------- LICENCE BEGIN -------------------------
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
!-------------------------------------- LICENCE END ---------------------------

module phy_options
   use, intrinsic :: iso_fortran_env, only: INT64
   implicit none
   public
   save

   integer, parameter :: LEVMAX            = 200 !# NOMBRE MAXIMUM DE NIVEAUX POUR LA PHYSIQUE

   integer(INT64), parameter :: MU_JDATE_HALFDAY = 43200 !#TODO: move to mu_jdate
   logical           :: climat       = .false.
   integer(INT64)  :: jdateo       = 0
   real              :: delt         = 0.
   character(len=4),  pointer :: dyninread_list_s(:) => NULL()
   logical           :: dynout       = .false.
   integer           :: tlift        = 0
   logical           :: slt_winds    = .false.
   integer           :: nphyoutlist  = 0
   character(len=32), pointer :: phyoutlist_S(:) => NULL()

   !# Clip tracers negative values
   logical           :: clip_tr_L      = .true.
   namelist /physics_cfgs/ clip_tr_L
   namelist /physics_cfgs_p/ clip_tr_L

   !# Activate Debug memory mode
   logical           :: debug_mem_L      = .false.
   namelist /physics_cfgs/ debug_mem_L
   namelist /physics_cfgs_p/ debug_mem_L

   !# Print a trace of the phy functions (MSG verbosity = debug)
   logical           :: debug_trace_L      = .false.
   namelist /physics_cfgs/ debug_trace_L
   namelist /physics_cfgs_p/ debug_trace_L

   !# Comma-separated list of diagnostic level inputs to read.
   !# Default: indiag_list_s(1) = 'DEFAULT LIST',
   !# expanded to: UU, VV, TT, HU + all dynamic Tracers
   character(len=32) :: indiag_list_s(128) = ' '
   namelist /physics_cfgs/ indiag_list_s

   !# Type of input system used
   !# * 'DIST   ' : GEM 5.0 input system, RPN_COMM_IO/RPN_COMM_ezshuf_dist based
   !# * 'BLOC   ' : GEM 5.0 input system, RPN_COMM_bloc based
   !# * 'GEM_4.8' : GEM 4.8 input system, RPN_COMM_bloc based
   character(len=16) :: input_type = 'DIST'
   namelist /physics_cfgs/ input_type
   namelist /physics_cfgs_p/ input_type
   character(len=*), parameter :: INPUT_TYPE_OPT(3) = (/ &
        'DIST   ', &
        'BLOC   ', &
        'GEM_4.8'  &
        /)

   !# Physics input blocking along X
   integer           :: ninblocx     = 1
   namelist /physics_cfgs/ ninblocx
   namelist /physics_cfgs_p/ ninblocx

   !# Physics input blocking along Y
   integer           :: ninblocy     = 1
   namelist /physics_cfgs/ ninblocy
   namelist /physics_cfgs_p/ ninblocy

   !# Vectoc lenght physics memory space folding for openMP
   integer           :: p_runlgt     = -1
   namelist /physics_cfgs/ p_runlgt
   namelist /physics_cfgs_p/ p_runlgt

   !# Print stats for phy_input read var
   logical           :: phystat_input_l = .false.
   namelist /physics_cfgs/ phystat_input_l
   namelist /physics_cfgs_p/ phystat_input_l

   !# Use double presision for physic statistics output
   logical           :: phystat_dble_l = .false.
   namelist /physics_cfgs/ phystat_dble_l
   namelist /physics_cfgs_p/ phystat_dble_l

   !# Physic statistics output for 3d varables:
   !# * .false. : mean, var, min and max for the whole 3d fiels
   !# * .true.  : mean, var, min and max are done for each levels independently
   logical           :: phystat_2d_l = .false.
   namelist /physics_cfgs/ phystat_2d_l
   namelist /physics_cfgs_p/ phystat_2d_l

   !# Physic statistics output Frequency
   character(len=16) :: phystat_freq_S = '0h'
   namelist /physics_cfgs/ phystat_freq_S
   namelist /physics_cfgs_p/ phystat_freq_S

   !# Physic statistics output: bus variable list that should be included in physics
   !# "block" stats. Possible values:
   !# * Long varnames
   !# * Short varnames
   !# * 'ALLVARS=EDPV': all variables from E, D, P, V buses (any combination of the 4 letters);
   character(len=32) :: phystat_list_s(1024) = ' '
   namelist /physics_cfgs/ phystat_list_s
!!$   namelist /physics_cfgs_p/ phystat_list_s


   !# Run the physics in test harness mode
   logical           :: test_phy     = .false.
   namelist /physics_cfgs/ test_phy
   namelist /physics_cfgs_p/ test_phy

   !# Print runtime timings
   logical           :: timings_L    = .false.
   namelist /physics_cfgs/ timings_L
   namelist /physics_cfgs_p/ timings_L
   !
   ! * CanAM options  and settings
   !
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

   integer, save, public           :: moist
   integer, save, public           :: itrvar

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
   integer, save, public           :: igwd = 1
   namelist /physics_cfgs/ igwd
   namelist /physics_cfgs_p/ igwd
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

end module phy_options
