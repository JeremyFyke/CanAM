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

   integer, parameter :: LEVMAX      = 200 !# NOMBRE MAXIMUM DE NIVEAUX POUR LA PHYSIQUE

   integer(INT64), parameter :: MU_JDATE_HALFDAY = 0 !#TODO: move to mu_jdate
   logical           :: climat       = .false.
   integer(INT64)    :: jdateo       = 0
   real              :: delt         = 0.
   character(len=4),  pointer :: dyninread_list_s(:) => NULL()
   logical           :: dynout       = .false.
   integer           :: tlift        = 0
   logical           :: slt_winds    = .false.
   integer           :: nphyoutlist  = 0
   character(len=32), pointer :: phyoutlist_S(:) => NULL()
   character(len=32) :: vgrid_M_S = 'ref-m'
   character(len=32) :: vgrid_T_S = 'ref-t'


   !# Clip tracers negative values
   logical           :: clip_tr_L      = .true.
   namelist /physics_cfgs/ clip_tr_L
   namelist /physics_cfgs_p/ clip_tr_L

   !# Activate computing of all diags, requested for output or not.
   logical           :: debug_alldiag_L     = .false.
   namelist /physics_cfgs/ debug_alldiag_L
   namelist /physics_cfgs_p/ debug_alldiag_L

   !# Run only the physics nml+init (skip input and step)
   logical           :: debug_initonly_L     = .false.
   namelist /physics_cfgs/ debug_initonly_L
   namelist /physics_cfgs_p/ debug_initonly_L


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
   character(len=32) :: phystat_list_s(2048) = ' '
   namelist /physics_cfgs/ phystat_list_s
!!$   namelist /physics_cfgs_p/ phystat_list_s


   !# Print runtime timings
   logical           :: timings_L    = .false.
   namelist /physics_cfgs/ timings_L
   namelist /physics_cfgs_p/ timings_L
   !
   ! * CanAM options  and settings
   !
   !-------------------------------------------------------------
   !--- Set up namelists to hold general CanAM-GEM settings
   !-------------------------------------------------------------
   ! CanAM run starting date (YYYYMMDD.HHMMSS)
   character(len=15) :: run_start_s      = "YYYYMMDD.HHMMSS"
!
   !# Height at which to compute screen-level temperature (m)
   real              :: zt = 2.0
   !# Height at which to compute anemomenter-level winds (m)
   real              :: zu = 10.0

   ! Logical to indicate if to save Physics restart in standard RPN file
   logical           :: phy_fst_restart_l = .false.

   ! * Ocean coupling options
   ! Logical to indicate if ocean coupling is enabled
   logical           :: cplocn_l = .true.
   ! Logical to indicate if the ocean bio-geochemistry option is enabled or not
   logical           :: biogeochem_l = .true.
   ! Logical to indicate if the river routing option is enabled or not
   logical           :: river_routing_l = .false.
   ! Logical to indicate if the GT over the ice from the coupler (e.i. SI3) is used
   logical           :: cpl_gtio_l = .true.
   namelist /canam_gem_cfgs/ run_start_s, zt, zu, &
                             phy_fst_restart_l, &
                             cplocn_l, biogeochem_l, river_routing_l, cpl_gtio_l

 contains

   function phy_options_init() result(F_istat)
      implicit none
      integer :: F_istat
#include <rmnlib_basics.hf>
      logical, save :: init_L = .false.
      F_istat = RMN_OK
      if (init_L) return
      init_L = .true.
!      indiag_list_s(1) = 'DEFAULT LIST'
      return
   end function phy_options_init

end module phy_options
