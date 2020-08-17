#include "cppdef_config.h"

!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

#ifdef use_spectral
      subroutine INIT_GHG_SCENARIO2(interp_ghgts,mynode)
#elif defined use_gem
      subroutine INIT_GHG_SCENARIO2(interp_ghgts,mynode,F_path_S)
#endif
c***********************************************************************
c Read GHG scenario values from a file named GHG_SCENARIO
c
c Input
c   integer*4 mynode  ...mpi node (used to restrict I/O to node 0)
c
c Output
c   logical interp_ghgts ...Flags interpolation of GHG time series in
c                           the GCM driver.
c
c Jason Cole....... Jan 11 2016. Removed initialization from internal
c                                data statements.  Always from file.
c                                Removed stuff that seemed unnecessary.
c Larry Solheim ... Jun 23,2013. Add interpolation of RCP6 and use
c                                revised module "ghgts2_defs".
c Larry Solheim  ...Jul 15,2009. Original version init_ghg_scenario.
c
c***********************************************************************
      use ghgts2_defs

      implicit none

#ifdef use_gem
      character*(*) F_path_S
#endif
      !--- Input
      integer :: init_mode	
      integer*4 :: mynode	!<Variable description\f$[units]\f$

      !--- Output
      logical :: interp_ghgts	!<Variable description\f$[units]\f$
C==================================================================
C PHYSICAL (ADJUSTABLE) PARAMETERS
C
C Define and document here any adjustable parameters.
C This should be variable described using the Doxygen format above as
C well as a description of its minimum/default/maximum.
C
C Here is an example,
C
C REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
C           !! It is compute differently when using bulk or PAM aerosols.
C           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
C==================================================================

      !--- Local
      integer, parameter :: verbose=1

      integer :: iu, newunit

      logical :: ok

      !--- GHG constants used by the radiation

      real :: solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm,
     &        f12_ppm, f113_ppm, f114_ppm

      common /radcon/ solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm,
     &                f12_ppm, f113_ppm, f114_ppm
c-----------------------------------------------------------------------

      !--- Set default GHG values to use when parameters
      !--- co2_scn_mode, ch4_scn_mode, ... are set to zero
      !--- These will be the values set in radcons2
      co2_scn_default  = co2_ppm
      ch4_scn_default  = ch4_ppm
      n2o_scn_default  = n2o_ppm
      f11_scn_default  = f11_ppm
      f12_scn_default  = f12_ppm
      f113_scn_default = f113_ppm
      f114_scn_default = f114_ppm

      if (mynode.eq.0 .and. verbose.gt.1) then
        write(6,*)' co2_scn_default=',co2_scn_default
        write(6,*)' ch4_scn_default=',ch4_scn_default
        write(6,*)' n2o_scn_default=',n2o_scn_default
        write(6,*)' f11_scn_default=',f11_scn_default
        write(6,*)' f12_scn_default=',f12_scn_default
        write(6,*)'f113_scn_default=',f113_scn_default
        write(6,*)'f114_scn_default=',f114_scn_default
      endif

      !--- Read ghg_*, ghg_*_offset, ... parmsub parameters from a namelist

      inquire(file='GHG_CONFIG',exist=ok)
      if (ok) then
        iu=newunit(0)
        open(iu,file='GHG_CONFIG',form='formatted')
        read(iu,nml=ghg_config)
        close(iu)
        if (mynode.eq.0) then
          write(6,*)' '
          write(6,ghg_config)
          write(6,*)' '
          call flush(6)
        endif
      else
        write(6,*)'Namelist file GHG_CONFIG is missing.'
        call xit("INIT_GHG_SCENARIO",-1)
      endif

      if (mynode.eq.0 .and. verbose.gt.1) then
        write(6,*)' '
        write(6,*)' co2_scn_offset=',co2_scn_offset
        write(6,*)' ch4_scn_offset=',ch4_scn_offset
        write(6,*)' n2o_scn_offset=',n2o_scn_offset
        write(6,*)' f11_scn_offset=',f11_scn_offset
        write(6,*)' f12_scn_offset=',f12_scn_offset
        write(6,*)'f113_scn_offset=',f113_scn_offset
        write(6,*)'f114_scn_offset=',f114_scn_offset

        write(6,*)' '
        write(6,*)' co2_scn_mode=',co2_scn_mode
        write(6,*)' ch4_scn_mode=',ch4_scn_mode
        write(6,*)' n2o_scn_mode=',n2o_scn_mode
        write(6,*)' f11_scn_mode=',f11_scn_mode
        write(6,*)' f12_scn_mode=',f12_scn_mode
        write(6,*)'f113_scn_mode=',f113_scn_mode
        write(6,*)'f114_scn_mode=',f114_scn_mode
      endif

      !--- Initialize all arrays to zero

      n_co2_scn = 0
      co2_scn(:)      = 0.0
      co2_scn_time(:) = 0.0

      n_ch4_scn = 0
      ch4_scn(:)      = 0.0
      ch4_scn_time(:) = 0.0

      n_n2o_scn = 0
      n2o_scn(:)      = 0.0
      n2o_scn_time(:) = 0.0

      n_f11_scn = 0
      f11_scn(:)      = 0.0
      f11_scn_time(:) = 0.0

      n_f12_scn = 0
      f12_scn(:)      = 0.0
      f12_scn_time(:) = 0.0

      n_f113_scn = 0
      f113_scn(:)      = 0.0
      f113_scn_time(:) = 0.0

      n_f114_scn = 0
      f114_scn(:)      = 0.0
      f114_scn_time(:) = 0.0

      !--- If any of the "*_scn_mode" parameters are non zero then
      !--- interpolation is required, and data must be read from a file
      !--- otherwise do not interpolate and it not necessary to read from
      !--- a file.

      interp_ghgts = .false.

      if ( co2_scn_mode.ne.0) interp_ghgts = .true.
      if ( ch4_scn_mode.ne.0) interp_ghgts = .true.
      if ( n2o_scn_mode.ne.0) interp_ghgts = .true.
      if ( f11_scn_mode.ne.0) interp_ghgts = .true.
      if ( f12_scn_mode.ne.0) interp_ghgts = .true.
      if (f113_scn_mode.ne.0) interp_ghgts = .true.
      if (f114_scn_mode.ne.0) interp_ghgts = .true.

      !--- If there is interpolation then we need to read the information
      !--- from file GHG_SCENARIO" and assign as appropriate.

      if (interp_ghgts) THEN

      !--- Read GHG values from a file

         if (mynode.eq.0) then
            write(6,*)' '
            write(6,*)
     &      'INIT_GHG_SCENARIO: Initializing GHG time series from file.'
            write(6,*)' '
         endif
     
#ifdef use_spectral
         CALL read_ghg_timeseries()
#elif defined use_gem
         CALL read_ghg_timeseries(F_path_S)
#endif

      !--- Put the data just read into the appropriate array

          if (mynode.eq.0) then
            write(6,*)'INIT_GHG_SCENARIO: Using SRES A1B scenario.'
          endif
          
          co2_scn(1:n_co2_scn)      = ghgts_co2(1:n_co2_scn)
          co2_scn_time(1:n_co2_scn) = ghgts_time(1:n_co2_scn) 
     &                              + co2_scn_offset

          ch4_scn(1:n_ch4_scn)      = ghgts_ch4(1:n_ch4_scn)
          ch4_scn_time(1:n_ch4_scn) = ghgts_time(1:n_ch4_scn) 
     &                              + ch4_scn_offset

          n2o_scn(1:n_n2o_scn)      = ghgts_n2o(1:n_n2o_scn)
          n2o_scn_time(1:n_n2o_scn) = ghgts_time(1:n_n2o_scn) 
     &                              + n2o_scn_offset

! For CFC-11 there is an option to use it directly or to use
! an "effective" CFC-11 that rolls in the effective of many
! trace gases not explicitly treated in the radiative transfer.
! Controlled by a switch in the basefile.

#ifdef cfc11_effective
          f11_scn(1:n_f11_scn)      = ghgts_e11(1:n_f11_scn)
          f11_scn_time(1:n_f11_scn) = ghgts_time(1:n_f11_scn) 
     &                              + f11_scn_offset
#else
          f11_scn(1:n_f11_scn)      = ghgts_f11(1:n_f11_scn)
          f11_scn_time(1:n_f11_scn) = ghgts_time(1:n_f11_scn) 
     &                              + f11_scn_offset
#endif

          f12_scn(1:n_f12_scn)      = ghgts_f12(1:n_f12_scn)
          f12_scn_time(1:n_f12_scn) = ghgts_time(1:n_f12_scn) 
     &                              + f12_scn_offset

      !--- Note: f113 or f114 are initialized non-zero here but the
      !--- default mode is "0", that is, by default they will be fixed
      !--- at a prescribed value, namely the value set in radcons2.

          f113_scn(1:n_f113_scn)      = ghgts_f113(1:n_f113_scn)
          f113_scn_time(1:n_f113_scn) = ghgts_time(1:n_f113_scn)
     &                                + f113_scn_offset

          f114_scn(1:n_f114_scn)      = ghgts_f113(1:n_f114_scn)
          f114_scn_time(1:n_f114_scn) = ghgts_time(1:n_f114_scn)
     &                                + f114_scn_offset

      else ! interp_ghgts
      !--- Do nothing.  The GHG time-series arrays will be returned
      !--- with all zeros.
      endif

      if (verbose.gt.2 .and. mynode.eq.0) then
         write(6,*)'CO2 time: n=',n_co2_scn
         write(6,'(1p10e12.4)')co2_scn_time(1:n_co2_scn)
         
         write(6,*)'CO2: n=',n_co2_scn
         write(6,'(1p10e12.4)')co2_scn(1:n_co2_scn)
         
         write(6,*)'CH4: n=',n_ch4_scn
         write(6,'(1p10e12.4)')ch4_scn(1:n_ch4_scn)
         
         write(6,*)'N2O: n=',n_n2o_scn
         write(6,'(1p10e12.4)')n2o_scn(1:n_n2o_scn)
         
         write(6,*)'F11: n=',n_f11_scn
         write(6,'(1p10e12.4)')f11_scn(1:n_f11_scn)
         
         write(6,*)'F12: n=',n_f12_scn
         write(6,'(1p10e12.4)')f12_scn(1:n_f12_scn)
         
         write(6,*)'F113: n=',n_f113_scn
         write(6,'(1p10e12.4)')f113_scn(1:n_f113_scn)
         
         write(6,*)'F114: n=',n_f114_scn
         write(6,'(1p10e12.4)')f114_scn(1:n_f114_scn)
      endif

      return

      end subroutine init_ghg_scenario2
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
