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
#include "cppdef_config.h"

module phy_options
   use, intrinsic :: iso_fortran_env, only: INT64
   implicit none
   public
   save

   integer, parameter :: LEVMAX            = 200 !# NOMBRE MAXIMUM DE NIVEAUX POUR LA PHYSIQUE

   integer(INT64), parameter :: MU_JDATE_HALFDAY = 0 !#TODO: move to mu_jdate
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


   !# Print runtime timings
   logical           :: timings_L    = .false.
   namelist /physics_cfgs/ timings_L
   namelist /physics_cfgs_p/ timings_L
   !
   ! * CanAM options  and settings
   !
   logical, save, public           :: lcsw
   logical, save, public           :: lclw
   logical, save, public           :: lsbeg
   logical, save, public           :: lsgg
   logical, save, public           :: lshf
   logical, save, public           :: lsrad
   logical, save, public           :: lssp
   logical, save, public           :: lscosp
   logical, save, public           :: lstr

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

     !--- Maximum number of user-defined tracers' attributes
   integer, parameter :: max_ntrac_nml = 512

   !--- Strings of user-defined tracers' attributes
! Each tracer attribute line is specified as a string of a comma-separated list of key-value pair,
! with the following key names;
   ! --- Name     ! 4-Character Tracer short name
   ! --- ADV      ! Integer flag to indicate if tracer is advected (1/0)
   ! --- PHS      ! Integer flag to indicate if physics is applied to the tracer (1/0)
   ! --- SRF      ! Integer flag to indicate availability of surface fluxes; chem tracers have special flags -1 and -2
   ! --- WET      ! Integer flag to indicate if tracer undergoes wet deposition
   ! --- DRY      ! Integer flag to indicate if tracer undergoes dry deposition
   ! --- CCH      ! Integer flag for convective chemistry
   ! --- ICFLAG   ! Integer flag to indicate if initial conditions are available for the tracer
   ! --- XREF     ! Real-valued ...
   ! --- XPOW     ! Real-valued ...
   ! --- MW       ! Real-valued tracer's molecular weight
   character(len=128), dimension(max_ntrac_nml) :: tracers_inp_list = ""
   ! Functional forms of moisture and tracers hybrid variables as q, qhyb, sl3d or slqb.
   character(len=4) :: moistc  = "   Q"
   character(len=4) :: itrvarc = "   Q"
   !  Monotonicity option for tracers dynamical advection
   character(len=4) :: tr_monot = "CLIP"
   !  Mass conservation option for tracers dynamical advection
   character(len=4) :: tr_massc = "NIL "
   !  Horizontal advection option for tracers dynamical advection
   logical :: tr_hzd = .true.
   !  Minimum concentration for all tracers
   real :: tr_min = 1.0e-30
   !-------------------------------------------------------------
   !--- Set up namelists to hold tracers list and correction parameters
   !-------------------------------------------------------------
   namelist /tracer_config/ tracers_inp_list, moistc, itrvarc, tr_monot, tr_massc, tr_hzd, tr_min

   !-------------------------------------------------------------
   !--- Set up namelists to hold general CanAM-GEM settings
   !-------------------------------------------------------------
   ! Logical to control CanAM-GEM-MACH
   logical           :: canam_mach_l = .false.
   ! Logical to indicate if model execution is an initialization run
   logical           :: canam_init_run_l = .true.
   ! CanAM run starting date (YYYYMMDD.HHMMSS)
   character(len=15) :: run_start_s      = "YYYYMMDD.HHMMSS"
!
   !# Height at which to compute screen-level temperature (m)
   real              :: zt = 2.0
   !# Height at which to compute anemomenter-level winds (m)
   real              :: zu = 10.0

   namelist /canam_gem_cfgs/ run_start_s, canam_init_run_l, canam_mach_l, zt, zu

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
