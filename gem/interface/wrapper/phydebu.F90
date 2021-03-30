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

!/@*

#include "cppdef_config.h"

function phydebu2(p_ni, p_nj, p_nk, F_path_S) result(F_istat)
   use iso_c_binding
   use phy_typedef, only: PHY_ERROR, PHY_OK
   use phy_options
   use phybus, only: entbus, perbus, dynbus, volbus
   use phybusalloc_mod
   use ezgrid_mod, only: ezgrid_find_ij0
   use solvar2
   use debaexe
   use psizes_19
   use phys_parm_defs
#if defined (mam)
      USE MAMRAD_SIZES
#endif
!QMW   use mp_p3, only: p3_init
   implicit none
#include <arch_specific.hf>
   !@Object Init physics at the beginning of each execution of the model
   !@Arguments
   character(len=*), intent(in) :: F_path_S !# data/tables dir
   integer, intent(in) :: p_ni,p_nj,p_nk    !# horiz and vert dimensions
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
#include <WhiteBoard.hf>
!QMW>>>
#include <gmm.hf>
#include "var_gmm.cdk"
#include "cccma_seed.cdk"
   include "phygrd.cdk"

      logical :: exist, ok
      integer :: n, nc4to8, irefyra, irefyro, lcl_lni, lcl_lnj
      external :: nc4to8
      integer :: init_ghg_mode, ksalb
      real :: pinv, fvort, pii
      integer ::  mynode,err

      real*8 :: ptoit_8
      integer :: gmmstat
      type(gmm_metadata) :: meta_1d
      real, pointer, dimension (:) :: phy_param => null()

      real :: solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm,  &
              f12_ppm, f113_ppm, f114_ppm
      common /radcon/ solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm,  &
                      f12_ppm, f113_ppm, f114_ppm
!QMW<<<
      REAL :: RMCO2, RMCH4, RMN2O, RMO2, RMF11, RMF12, RMF113, RMF114
      COMMON /TRACE / RMCO2, RMCH4, RMN2O, RMO2, RMF11, RMF12, RMF113, &
                      RMF114
!$OMP THREADPRIVATE (/TRACE/)

   logical, save :: okinit = .false.

   character(len=1024) :: fichier, path
   integer :: i, nv, myproc, ier, type, sizeof, ntr, options
   real    :: dt0, dti0
   !---------------------------------------------------------------------
   integer, parameter :: maxhlev=200
   real, dimension (maxhlev) :: hyb
   real  sg(p_nk-1)
   common /hyb_r/hyb

	do n=1,p_nk-1
	sg(n)=hyb(n)
	enddo

   F_istat = PHY_ERROR

   if (date(14) == 0 .or. delt == 0.) then
      call msg(MSG_ERROR,'(phydebu) VARIABLES: date,delt NOT INITIALIZED')
      return
   endif

!QMW>>>
      mynode = 0
      err= wb_get('model/Vgrid/ptop'   ,ptoit_8)
      ptoit=ptoit_8

!QMW      ilev  = p_nk-1
      ilevp1=ilev+1
      lonsl = p_ni
!QMW      ilg   = lonsl
      nlatj = 1
!
!     "fudge" to define namelist information to get working
!     (later integrate with RPN environment).
!     -----------------------------------------------------
!
      levs=ilev
!
      moist =nc4to8( moist_version(1:4) )
      itrvar=nc4to8( tracer_variable_type(1:4) )
!
!     tracer defaults.
!     ---------------
!
      itrlvs (1:ntrac) = 1  ; itrlvf (1:ntrac) = p_nk
      contrac(1:ntrac) = 0. ; itric  (1:ntrac) = 0
      itrsrf (1:ntrac) = 0

!
!     * SUM UP TO DETERMINE WHETHER THERE ARE ANY TRACERS WITH
!     * PRESCRIBED SURFACE FLUXES OR INITIAL CONDITIONS. IF NOT,
!     * CERTAIN PARTS OF THE CODE CAN BE SKIPPED TO IMPROVE PERFORMANCE.
!
      ITRINIT=0
      ITRAFLX=0
      DO N=1,NTRAC
        IF(ITRIC (N).NE.0) ITRINIT=ITRINIT+1
        IF(ITRSRF(N).EQ.1) ITRAFLX=ITRAFLX+1
      ENDDO

!
!   * integer switches for physics, passed through "debaexe" to physics.
!
     ibfb=0
     ibfb_froot=0
     itke=0

   !--- Set the physical parameter defaults
   pp_solar_const = 1361.0                   ! Units => W/m^2
   pp_rdm_num_pert = 0                       ! Unitless
   pp_mam_damp_gw_time = 1209600.0           ! Units => Seconds
   pp_vtau_background = 1.0E-4               ! Unitless (pre-CMIP6 value)
   pp_ext_sa_background = 14.0E-5            ! Units => m^-1
   pp_e_folding_strat_aerosol = 31536000.0   ! Units => seconds

   !--- Set the default switches
   switch_decay_strat_aerosol = .false. ! Default is .false., no decay.

   !--- Set the adjustable parameter defaults
   ap_uicefac = 4200.0
!  ap_facaut = 0.1203704
   ap_facaut = 1.3E+09/1.08E+10
   ap_facacc = 15.0
   ap_cdnc_fac = 100.0
   ap_cdnc_exp = 0.2
   ap_cdnc_scale = 0.6
   ap_ct = 1.00E-3
   ap_scale_scmbf = 0.03
   ap_weight = 0.75
   ap_fmax = 0.0002
   ap_alf = 5.0E8
   ap_taus1 = 21600.0
   ap_c0fac = 0.02
   ap_rkxmin = 0.1
   ap_rkmn = 0.1
   ap_rkhmin = 0.1
   ap_rkqmin = 0.1
   ap_xlmin = 10.0
   ap_almc_min = 600.0
   ap_csigma = 0.2
   ap_scale_cvsg = 3.0E-3
   ap_drngat = 0.1

!
!     * PHYSICAL CONSTANTS.
!
      CALL SPWCON11(FVORT,PII)
!
!     * DEFINE LEVEL WHICH SERVES AS INTERFACE BETWEEN FULL L/W RADIATION
!     * AND MORE SIMPLIFIED CODE ABOVE ("LEV1").
!     * !!!!!!! NOTE THIS HARD-CODES LEV1=2 FOR NOW AS A WORKAROUND,
!     *         BECAUSE "SHB(ILEV)" NOT AVAILABLE IN GEM ENVIRONMENT !!!!
!
!      CALL TOPLW_GEM
      CALL TOPLW(SG,PTOIT,p_nk-1)
!
!     * DEFINE RADIATION CONSTANTS AND DATA HERE. NOTE THAT FOR TIME-
!     * VARYING CONSTANTS, ONE CAN USE THESE AS VALUES AT KOUNT=0, THEN
!     * MODIFY IN TIME AT START OF SECTION 2, BASED ON VALUES OF KOUNT,DELT.
!
      CALL RADCONS4
      CALL CKDSW4
      CALL CKDLW4
      CALL DATCLDOP3
      CALL AEROMX3DATA
!
!     * CALL SUBROUTINES THAT FILLS LOOK-UP TABLE FOR NEW GWD AND
!     * DEFINE LAND-SURFACE PARAMETERS.
!
      CALL GWLOOKU3
      CALL HYDCON5(DELT)
!
!     * transfer namelist parameters from RPN namelists to those
!     * used in CCCma code.
      call cccma_nml
!
#if defined (use_mcica)
! JNSC ADD CALL TO READ XCW
      CALL XCW2_DATA(IDIST)
#endif
!
!
!     * Initialize surface albedo parameters
!     * KSALB = 0 ...surface albedo is calculated in CLASS_
!     * KSALB = 1 ...surface albedo is calculated from a lookup table
!     * KSALB = 2 ...surface albedo is calculated from a formula
      KSALB=0
#if defined (salbtable)
#if defined (salbform1)
      WRITE(6,*)'GCM: BOTH SALBTABLE AND SALBFORM1 ARE DEFINED.'
      CALL XIT('GCM',-28)
#endif
      KSALB=1
#endif
#if defined (salbform1)
#if defined (salbtable)
      WRITE(6,*)'GCM: BOTH SALBTABLE AND SALBFORM1 ARE DEFINED.'
      CALL XIT('GCM',-29)
#endif
      KSALB=2
#endif
      CALL INIT_SURFACE_ALBEDO2 (KSALB,F_path_S)
      CALL INIT_SNOW_RT_LUT(F_path_S)
#if defined (mam)
!      CALL MAMRAD_INIT2(SG,SH,PTOIT,ILEV,ILEV+1)
      call mamrad_init3(xvf, pvf, o2vf, cn2vf, ovf, amuvf,     &
                        cpvf, gvf, co2vf,                      &
                        effh, effsrc, to2, effo2nir,           &
                        x1chem, x2chem, dxchem, wchem, k1chem, &
                        wwvs2, wwvs3, wco2s, wco2st,           &
                        wwvl3, wch4l, wo3l, k1co2s, k2co2s,    &
                        pdr, pcd, idr, icd,                    &
                        sg,ptoit,co2_ppm,p_nk-1)
#endif
#if defined (with_solvar)
!.........READ TIME SERIES FOR VARIABILITY OF SOLAR CONTSTANT
!         THERE IS ONE TIME SERIES FOR EACH RADIATION BAND
          INQUIRE(FILE='../varsolar',EXIST=FOUND)
          IF (FOUND) THEN
            NUSV=NEWUNIT(70)
            OPEN(NUSV,FILE='../varsolar',FORM='FORMATTED')
          ELSE
            WRITE(6,*)'FILE SOLVAR IS MISSING.'
            CALL XIT('GCM15G:SOLV',-1)
          ENDIF

          DO I=1,9
            WRITE(SV_IB3,'(A,I2.2)')'B1',I
            SV_WRK(:) = 0.0
            CALL GETSOLVAR(NUSV,SV_WRK,"TIME",-1, &
                         SV_IB3(1:4),-1,IBUF,2*SV_NTS_MAX,OK)
            IF (.NOT.OK) CALL XIT('GCM15G:SOLV',-2)
            IF (IBUF(5).GT.SV_NTS_MAX) THEN
              WRITE(6,*) &
              'INCREASE THE VALUE OF SV_NTS_MAX IN MODULE SOLVAR', &
              ' TO AT LEAST ',IBUF(5)
              CALL XIT('GCM15G:SOLV',-3)
            ENDIF
            SV_IBUF2=IBUF(2)
            SV_IBUF7=IBUF(7)
            SOLVTS(I,2:IBUF(5)+1) = SV_WRK(1:IBUF(5))
            SOLVTS(I,1) = SOLVTS(I,2)
            SOLVTS(I,IBUF(5)+2) = SOLVTS(I,IBUF(5)+1)
          ENDDO

          SV_WRK(:) = 0.0
          CALL GETSOLVAR(NUSV,SV_WRK,"TIME",-1,"BND2", &
                       -1,IBUF,2*SV_NTS_MAX,OK)
          IF (.NOT.OK) CALL XIT('GCM15G:SOLV',-4)
          SOLVTS(10,2:IBUF(5)+1) = SV_WRK(1:IBUF(5))
          SOLVTS(10,1) = SOLVTS(10,2)
          SOLVTS(10,IBUF(5)+2) = SOLVTS(10,IBUF(5)+1)

          SV_WRK(:) = 0.0
          CALL GETSOLVAR(NUSV,SV_WRK,"TIME",-1,"BND3", &
                       -1,IBUF,2*SV_NTS_MAX,OK)
          IF (.NOT.OK) CALL XIT('GCM15G:SOLV',-5)
          SOLVTS(11,2:IBUF(5)+1) = SV_WRK(1:IBUF(5))
          SOLVTS(11,1) = SOLVTS(11,2)
          SOLVTS(11,IBUF(5)+2) = SOLVTS(11,IBUF(5)+1)

          SV_WRK(:) = 0.0
          CALL GETSOLVAR(NUSV,SV_WRK,"TIME",-1,"BND4", &
                       -1,IBUF,2*SV_NTS_MAX,OK)
          IF (.NOT.OK) CALL XIT('GCM15G:SOLV',-6)
          SOLVTS(12,2:IBUF(5)+1) = SV_WRK(1:IBUF(5))
          SOLVTS(12,1) = SOLVTS(12,2)
          SOLVTS(12,IBUF(5)+2) = SOLVTS(12,IBUF(5)+1)
!cryj      CLOSE(NUSV)

          !--- THE STARTING YYYYMM OF THE TIME SERIES IS ENCODED IN IBUF(2)
          SV_START_YEAR=IBUF(2)/100
          SV_START_MONTH=IBUF(2)-100*SV_START_YEAR
          !--- THE STOPPING YYYYMM OF THE TIME SERIES IS ENCODED IN IBUF(7)
          SV_STOP_YEAR=IBUF(7)/100
          SV_STOP_MONTH=IBUF(7)-100*SV_STOP_YEAR

          !--- FILL AN ARRAY WITH TIMES CORRESPONDING TO VALUES IN SOLVTS
          !--- THESE TIMES ARE IN SECONDS SINCE 00H, JAN 1 OF SV_START_YEAR
          !--- THE FIRST ELEMENT OF SOLVTIMES WILL BE 0. THE SECOND ELEMENT
          !--- WILL BE THE STARTING MID MONTH OF THE TIME SERIES. THIS IS DONE
          !--- SO THAT INTERPOLATION BETWEEN 00H, JAN 1 OF SV_START_YEAR AND
          !--- THE FIRST MID MONTH VALUE OF THE TIME SERIES IS VALID.
          SOLVTIMES(:)=0.0
          SV_NTS=1
          SOLVTIMES(1)=0.0
          DO I=SV_START_YEAR,SV_STOP_YEAR
            MON1=1
            MON2=12
            IF (I.EQ.SV_START_YEAR) MON1=SV_START_MONTH
            IF (I.EQ.SV_STOP_YEAR)  MON2=SV_STOP_MONTH
            DO J=MON1,MON2
              SV_DAYS=SV_MM_DAYS(J) + (I-SV_START_YEAR)*365
              SV_NTS=SV_NTS+1
              IF (SV_NTS.GT.SV_NTS_MAX) THEN
                WRITE(6,*) &
                'YOU NEED TO INCREASE THE VALUE OF SV_NTS_MAX'
                CALL XIT('GCM15G:SOLV',-7)
              ENDIF
              SOLVTIMES(SV_NTS) = 86400.0*SV_DAYS
            ENDDO
          ENDDO

          !--- ADD AN END POINT TO THE SOLVTIMES ARRAY THAT CORREPONDS TO
          !--- 24H, DEC 31 OF SV_STOP_YEAR. THIS IS DONE SO THAT INTERPOLATION
          !--- BETWEEN THAT LAST MID MONTH VALUE OF THE TIME SERIES AND THE END
          !--- OF SV_STOP_YEAR IS VALID.
          SV_NTS=SV_NTS+1
          IF (SV_NTS.GT.SV_NTS_MAX) THEN
            WRITE(6,*)'YOU NEED TO INCREASE THE VALUE OF SV_NTS_MAX'
            CALL XIT('GCM15G:SOLV',-8)
          ENDIF
          SOLVTIMES(SV_NTS) = SOLVTIMES(SV_NTS-1) + &
                               86400.0*(365.0-SV_MM_DAYS(SV_STOP_MONTH))
#endif

      !--- Initialize GHG time series arrays
      inquire(file='GHG_SCENARIO',exist=ok)
      if (ok) then
        !--- Read GHG time series from the file GHG_SCENARIO
        init_ghg_mode=1
      else
        !--- Assign GHG time series from internal data
        init_ghg_mode=2
      endif
      !--- NOTE: If interp_ghgts is returned .False. then
      !--- GHG time series arrays are initializated to zero
!      call init_ghg_scenario2(interp_ghgts, init_ghg_mode, mynode)
      call init_ghg_scenario2(interp_ghgts, mynode,F_path_S)

#if defined (transient_aerosol_emissions)
      call init_aerosol_scenario(irefyra,mynode)
#else
      irefyra=0
#endif

#if defined (transient_ozone_concentrations)
      call init_ozone_scenario(irefyro,mynode)
#else
      irefyro=0
#endif

   ! Set PE (MPI tile) grid indices
   ier = ezgrid_find_ij0(phy_lcl_gid, drv_glb_gid, lcl_i0, lcl_j0, lcl_lni, lcl_lnj)

!QMW<<<
   ! CONSTRUCTION OF THE 4 MAIN BUSES DICTIONARIES:
   ! BUSENT, BUSDYN, BUSPER and BUSVOL
   ! - - - - - - - - - - - - - - - - -
   call phybusinit(p_ni,p_nk)

   call gmm_build_meta2D ( meta_1d, 1,8,0,0,8, 0,0,0,0,0,0,GMM_NULL_FLAGS )
   gmmstat= gmm_create ('PHY_PARAM_1d', phy_param ,meta_1d,GMM_FLAG_RSTR+GMM_FLAG_IZER)

   gmmk_seed1_s = 'RSEED1'
   gmmk_seed2_s = 'RSEED2'
   gmmk_seed3_s = 'RSEED3'
   gmmk_seed4_s = 'RSEED4'
   ier = gmm_create(gmmk_seed1_s,iseed1,meta2d,GMM_FLAG_RSTR+GMM_FLAG_IZER)
   ier = gmm_create(gmmk_seed2_s,iseed2,meta2d,GMM_FLAG_RSTR+GMM_FLAG_IZER)
   ier = gmm_create(gmmk_seed3_s,iseed3,meta2d,GMM_FLAG_RSTR+GMM_FLAG_IZER)
   ier = gmm_create(gmmk_seed4_s,iseed4,meta2d,GMM_FLAG_RSTR+GMM_FLAG_IZER)


   nullify(entbus, perbus, dynbus, volbus)
   call phybusalloc(p_nj, entbus, perbus, dynbus, volbus)

   if (.not.(associated(entbus).and.associated(perbus).and.associated(dynbus).and.associated(volbus))) then
      call msg(MSG_ERROR,'(phydebu) Problem getting physics bus pointers')
      return
   endif

   dynbus = 0.
   entbus = 0.

   F_istat = PHY_OK
!!$   phy_init_ctrl = PHY_CTRL_INI_OK
   !----------------------------------------------------------------------
   return
end function phydebu2
