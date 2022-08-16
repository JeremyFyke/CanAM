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
!/@*
function phydebu2(p_ni, p_nj, p_nk, F_path_S) result(F_istat)
   use iso_c_binding
   use rpn_comm_itf_mod, only: RPN_COMM_GRID
   use wb_itf_mod, only: wb_get
   use phy_status, only: PHY_ERROR, PHY_OK, phy_error_L
   use phy_options, only: delt, jdateo, canam_mach_l, icsw, iscosp
   use phybus, only: entbus, perbus, dynbus, volbus
   use phybusalloc, only: phybusalloc1
   use ezgrid_mod, only: ezgrid_find_ij0
   use phygridmap, only: phy_lcl_gid, drv_glb_gid
   use gem_wrapper_mod, only: lcl_i0, lcl_j0, ptoit, mynode
   use agcm_types_mod, only : phys_dims, phys_options
   use msizes,    only : im, ntld, ntlk, ntwt, ntrac, lonsz, &
                         ilev, ilevp1, levs, lonsl, lonp, nlatj, &
                         ilg, ilgz, ilgl, ilgk, ilgw, ilgm
   use psizes_19, only : idist, ican, ilglc, ilgim, levrf, nxloc
   use em_scenarios_defs, only : irefyra, irefyro, interp_ghgts
   use xcw_data, only: calc_xcw_data
   use radcons_mod, only : co2_ppm, set_mmr
   use cosp_defs, only : use_vgrid
   use phys_cosp_itf, only : llidar, lradar
   use phys_parm_defs, only : switch_mam, gnogwds, gnogwdh, gnogwdm

   implicit none
!!!#include <arch_specific.hf>
   !@Object Init physics at the beginning of each execution of the model
   !@Arguments
   character(len=*), intent(in) :: F_path_S !# data/tables dir
   integer, intent(in) :: p_ni, p_nj, p_nk  !# horiz and vert dimensions
   !@return
   integer :: F_istat
   !@Author B. Bilodeau (Spring 1994)
   !@Revisions
   ! 001      M. Gagnon   (Jul 95) - Added validation code for radniv
   ! 002      M. Desgagne (Nov 95) - Unified physics interface
   ! 003      L. Lefaivre (Nov 95/Feb 96) - Initialize ETRMIN and Z0MIN
   !                                 with values passed from dynamicsa
   ! 004      B. Dugas (Sep 96) - Coherence check between CLIMAT, RADFIX
   ! 005      G. Pellerin (Nov 95) - Added switches for deep convection
   !                                 KUOSTD,KUOSYM,KUOSUN with CONSUN
   ! 006      G. Pellerin (Nov 96) - Insert common tables for RAS option
   ! 007      B. Bilodeau (Apr 97) - Insert comdeck for CLASS
   ! 008      M. Desgagne (Spring 97) - Microphysics
   ! 009      B. Bilodeau (Jan 98) - Connect FCP and KFC with CONSUN
   ! 010      Y. Delage (Feb 98) - Addition of HMIN in "surfcon.cdk"
   ! 011      B. Bilodeau (Jun 98) - RADFILES and FOMICHEV
   ! 012      M. Desgagne (Oct 98) - call back to rdradf_d (from dynamics)
   ! 013      B. Bilodeau (Dec 98) - New "entry" bus
   ! 014      M. Desgagne (Dec 98) - Correct bug in calculation of moyhr
   ! 015      B. Bilodeau (Oct 99) - CW_RAD
   ! 016      B. Bilodeau (Oct 2000) - Move consistency tests at the end
   !                         of the subroutine to correct FOMIC-REDUC bug
   ! 017      B. Bilodeau (Nov 2000) - Replace call to radini, turbini,
   !                                   gwdini and convini by call to phy_ini.
   !                                   Eliminate call to ptcalc.
   ! 018      S. Belair and B. Bilodeau (May 2001)
   !                                 - New density for fresh snow.
   ! 019      B. Bilodeau (Mar 2001) - OPTIX
   ! 020      B. Dugas (Jan 2002) - FOMIC and REDUC are now compatible
   ! 021      B. Bilodeau (Mar 2002) - Correct bug in calculation of nspliti
   !                                   and add dzsedi.cdk
   ! 022      A-M. Leduc (Jan 2003)  - SHLCVT becomes SHLCVT(1) or SHLCVT(2)
   ! 023      B. Dugas (Feb 2003)    - share small_sedimentation_dt and
   !                                   cldopt_mode comdecks with SAVE_OPTIONS
   ! 024      B. Bilodeau (Feb 2003) - AS2, BETA2 and KKL2 parameters
   !                                   Remove ALAT and BLAT
   ! 025      B. Dugas (Mar 2003)    - Add STRATOS parametre
   ! 026      A. Plante (June 2003)  - Add VARMTN (mountains.cdk)
   ! 027      B. Dugas (July 2003)   - Add CRITLAC parametre
   ! 028      A. Plante (sep 2003)   - Add key pcptype rule
   ! 029      Y. Delage (Apr 2004)   - Reactivate land surface module CLASS
   !                                 - Default values of parameters in common SURFCON
   !                                    now defined in surfcon_ini.cdk
   ! 030      B. Bilodeau (Jul 2004) - Add Z0TLAT
   ! 031      L. Spacek (Aug 2004)   - cloud clean-up
   !                                   elimination of ISTCOND=2,6,7,8 ICONVEC=4
   ! 032      B. Bilodeau (Oct 2004) - Add protective code for dzsedi
   !
   ! 033      S. Valcke (Apr 2005)   - COUPLING and IMPFLX incompatible
   ! 034      B. Dugas (Aug 2005)    - Initialize commons in Block DATA PHYDEBU4_DATA
   ! 035      D. Talbot (may 2006)   - Add option cccmarad
   ! 036      J. Cole  (May 2006)    - Implement the ISCCP cloud simulator
   ! 037      B. Dugas (Dec 2006)    - Remove all reference to DEBUT
   ! 038      J. Milbrandt (Dec 2006) - Added options for 5 versions of Milbrandt-Yau scheme
   ! 039      M. Desgagne (July 2006) - Revised interface. Change name to phy_debu.
   ! 039      B. Bilodeau (Feb 2007) - Cleanup and creation of check_options
   ! 040      M. Desgagne (Mar 2008) - optional ozone file
   ! 041      A-M. Leduc  (Feb 2009) - add TRIGLAT
   ! 042      A. Plante (Sept. 2011) - allocate standard Pressure profil std_p_prof for non_oro gwd.
   ! 043      J. Milbrandt (Mar 2015) - add call to P3_INIT, for initialization for P3 microphysics
   !@Notes
   !          phy_debu does the following :
   !          1) it initializes a few constants necessary
   !             for the execution of the physics package.
   !          2) it reads the radiation files if necessary.
   !          3) it constructs the 3 main buses dictionaries.
   !*@/
#include <msg.h>
#include <rmnlib_basics.hf>
   character(len=512) :: fstfile
   integer :: rad_iu, sv_iu
   integer :: lcl_lni, lcl_lnj
   integer :: ksalb
   real    :: pinv
   real*8  :: ptoit_8

   integer :: ier, ii
   integer :: nlevs
   real, dimension(p_nk+1) :: hybm
   !
   ! Unit number for PLA input files
   integer :: nucoa
   integer :: nuact
   integer :: nurad
   integer :: nupf

   integer, parameter :: bitness = bit_size(0_C_INTPTR_T)
   integer :: machine
   integer :: intsize
   common /machtyp/ machine,intsize !
   !---------------------------------------------------------------------
   F_istat = PHY_ERROR

   intsize = 1
   if (bitness == 64) then
      machine = 1
   else
      machine = 2
   end if

   if (jdateo == 0 .or. delt == 0.) then
      call msg(MSG_ERROR,'(phydebu) VARIABLES: jdateo,delt NOT INITIALIZED')
      return
   endif

   call rpn_comm_rank(RPN_COMM_GRID, mynode, ier)

   ier = wb_get('model/Vgrid/ptop', ptoit_8)
   ier = wb_get('model/Vgrid/hybm', hybm, nlevs)
   ptoit = ptoit_8

! --------------------------------------------------------
   ! Set 'msizes' fields
   ilg = p_ni
  !     * number of longitudes on the physics grid
   lonsl = p_ni
  !     * grid points per slice in physics
   lonp = p_ni
  !     * zonal mean latitude dimension
   ilgz = lonsz + 1
  !     * number of chained physics latitudes or 1 for sublatitude cases
   nlatj = max(lonp / lonsl, 1)
  !
  !     * physics tile gathered array dimension
  !
   ilgl = ilg * ntld
   ilgk = ilg * ntlk
   ilgw = ilg * ntwt
   ilgm = max(ilgl, ilgk, ilgw)
!
!       * number of model levels
   ilev  = p_nk - 1
   ilevp1 = ilev + 1
   levs = ilev
!
!     * number of levels in diagnostic output fields for radiative forcing.
   levrf = ilev + 2
!
   ! Set land surface (class) gathered array sizes.
   ilglc = ilgl * ican !<
   ilgim = ilg * im !<
!--
   ! Set dimension over-rides
   phys_dims%ilg = p_ni
   phys_dims%ilev = p_nk -1
  !
  !* define whether running with CanAM-MACH or not.
  ! (Set here until phys_options is fully configurable via input namelist
   phys_options%canam_mach = canam_mach_l
!
!   * Set up the model tracers (sets ntrac, ntraca, and ntracn)
!
   call trinfo_gem(mynode)
!
!     * define level which serves as interface between full l/w radiation
!     * and more simplified code above ("lev1").
!
   call toplw(hybm, ptoit, p_nk-1)
!
!     * define radiation constants and data here.
!
   call ckdsw4
   call ckdlw4
   call datcldop3
   call aeromx3data
!
!     * initialize aerosol properties and set up pla calculations.
!
   if (phys_options%pla) then
      ! Set unit numbers for PLA/PAM input files
      if (mynode == 0) then
         nucoa = 77 ; nuact = 78 ; nurad = 79 ; nupf = 81
      else
         nucoa = -1 ; nuact = -1 ; nurad = -1 ; nupf = -1
      end if
      call init_pla_pam(nucoa, nuact, nurad, nupf, &
                        trim(F_path_S)//'/MODEL_INPUT', mynode)
   end if
!
!     * call subroutines that fills look-up table for new gwd and
!     * define land-surface parameters.
!
   call gwlooku3
!
   if (phys_options%use_cosp) then
! If use_vgrid=.true. then grid defined in cosp_sim_driver
! If not, need to put "flipped" levels in lh into llidar and lradar
      if (.not. use_vgrid) then
         do ii = 1, p_nk - 1
            llidar(ii) = nint(hybm(ilev - ii + 1) * 1000.0)
            lradar(ii) = llidar(ii)
         end do
      end if
!
! Initialize COSP
      iscosp = icsw
      call init_cosp(p_ni*p_nj, ilev, nxloc)
   end if
   if (mod(iscosp, icsw) /= 0) &
      call msg(MSG_ERROR,'(phydebu) Model interval for COSP not set properly !')

   if (phys_options%use_mcica .or. phys_options%use_cosp) then
! jnsc add call to read xcw
      call calc_xcw_data
   end if
!
!
! Open the input file containing the surface albedo forcing fields.
   fstfile = trim(F_path_S)//'/MODEL_INPUT/albtab.fst'
   call open_close_fstfile(rad_iu, fstfile, 'O')

!     * initialize surface albedo parameters
!     * ksalb = 0 ...surface albedo is calculated in class_
!     * ksalb = 1 ...surface albedo is calculated from a lookup table
!     * ksalb = 2 ...surface albedo is calculated from a formula
   if (phys_options%salbform1 .and. phys_options%salbtable) then
      call msg(MSG_ERROR,'(phydebu) both salbtable and salbform1 are defined.')
   else if (phys_options%salbtable) then
      ksalb=1
   else if (phys_options%salbform1) then
      ksalb=2
   else
      ksalb=0
   end if

   call init_surface_albedo_gem(ksalb, rad_iu, mynode)
   call init_snow_rt_lut_gem(rad_iu, mynode)

   if (interp_ghgts) then
      !--- Initialize GHG time series arrays
      !--- NOTE: If interp_ghgts (in em_scenarios_defs module) is set to .False. then
      !--- GHG time series arrays are initializated to zero
      call read_ghg_timeseries_gem(rad_iu, mynode)
      call init_ghg_scenario2(mynode)
   else
      !-- Use default trace gas species' concentrations
      call set_mmr()
   end if

   if (switch_mam) then

     ! GNOGWDS, GNOGWDH and GNOGWDM are three options for the non-orographic
     ! gravity-wave drag scheme. The selection is made on PHYS_PARM and comes
     ! into the model via "use phys_parm_defs". The final letter in each case
     ! gives the scheme: S-> Scinocca, H-> Hines, M-> Medvedev-Klassen
     !
     ! One of them, and only one, must be true; this is checked below.
     !
     ! This is in flux. The plan is to replace the three true/false options
     ! with a single variable (eg scheme_gwd =) on PHYS_PARM, and the user
     ! will set the desired scheme by name.

     if (gnogwdh) write(6,*) "phydebu: using Hines non-oro GWD scheme"
     if (gnogwdm)write(6,*) "phydebu: using Medvedev-Klassen non-oro GWD scheme"
     if (gnogwds) write(6,*) "phydebu: using Scinocca non-oro GWD scheme"

     if (.not.gnogwdh .and. .not.gnogwdm .and. .not.gnogwds) then
       write(6,*) "phydebu: You must select one non-oro gwd scheme on PHYS_PARM"
       write(6,*) "         Bailing."
       call xit('phydebu',-39)
     endif

     if ((gnogwdh .and. gnogwdm) .or. (gnogwdh .and. gnogwds) .or. &
         (gnogwds .and. gnogwdm)) then
      write(6,*) "phydebu: TOO MANY NON-OROGRAPHIC GWD SCHEMES ARE TURNED ON!"
      write(6,*) "         The model will not function - bailing"
      call xit('phydebu',-39)
     end if
      !
     call mamrad_init3(hybm, ptoit, co2_ppm)
   end if

   if (phys_options%transient_aerosol_emissions) then
      ! Reset the model namelist input value
      irefyra=0
   end if

   if (phys_options%transient_ozone_concentrations) then
      ! Reset the model namelist input value
      irefyro=0
   end if

! Close the input file containing the radiation forcing fields.
   call open_close_fstfile(rad_iu, fstfile, 'C')

   if (phys_options%with_solvar) then
!.........READ TIME SERIES FOR VARIABILITY OF SOLAR CONTSTANT
!         THERE IS ONE TIME SERIES FOR EACH RADIATION BAND
    ! Open the input file containing the radiation forcing fields.
      fstfile = trim(F_path_S)//'/MODEL_INPUT/varsolar.fst'
      call open_close_fstfile(sv_iu, fstfile, 'O')
      call read_solar_variability_gem(sv_iu, mynode)
      call open_close_fstfile(sv_iu, fstfile, 'C')
   end if

   ! Set PE (MPI tile) grid indices
   ier = ezgrid_find_ij0(phy_lcl_gid, drv_glb_gid, lcl_i0, lcl_j0, lcl_lni, lcl_lnj)

   ! CONSTRUCTION OF THE 4 MAIN BUSES DICTIONARIES:
   ! BUSENT, BUSDYN, BUSPER and BUSVOL
   ! - - - - - - - - - - - - - - - - -
   call phybusinit(p_ni, p_nk)
   if (phy_error_L) then
      call msg(MSG_ERROR,'(phydebu) Problem in phybusinit')
      return
   endif

   nullify(entbus, perbus, dynbus, volbus)
   ier = phybusalloc1(p_nj, entbus, perbus, dynbus, volbus)
   if (phy_error_L .or. .not. RMN_IS_OK(ier)) return

   F_istat = PHY_OK
   !----------------------------------------------------------------------
   return
end function phydebu2
