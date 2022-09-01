!>\file
!>\brief Tracer Specification and (physics) bus initialization for CanAM-GEM.
!!
!! @author Routine author name(s)
!

 subroutine trinfo_gem(mynode)
!
!     * TRACER SPECIFICATION ROUTINE.
!
   use msizes,           only: ntrac, ntraca, ntracn
   use phy_options,      only: tracers_inp_list, max_ntrac_nml, tr_min, moistc, itrvarc
   use agcm_types_mod,   only: phys_dims
   use tracers_info_mod, only: init_agcm_tracers, modl_tracers,     &
                               num_agcm_tracers, num_phys_tracers,  &
                               tracers_indx_last, itrinit, itraflx, &
                               tracer_properties
   use gem_wrapper_mod,  only: indxa, indxna
   use strings,          only: upperc

   implicit none

!--------------------------------------------------------------------
   integer, intent(in) :: mynode

   ! -- Local variables
   integer :: err
   integer :: ind, nn, nt, ntt, nn1, nn2
   integer :: phs, adv, srf, wet, dry, cch, ic
   integer :: out_funit !< Output file's (for tracers info) file unit
   real    :: xref, xpow, mw_lcl, bndc
   real    :: sref, spow
   real, dimension(max_ntrac_nml) :: tr_tmin
   character(len=2)   :: ia_indx
   character(len=4)   :: trname
   character(len=128) :: attributes

   integer, external  :: phys_tracers_init, nc4to8

!  Initialize model-defined tracers
   allocate(init_agcm_tracers(max_ntrac_nml))

   tracers_indx_last = 0
   num_phys_tracers = phys_tracers_init()
!
!  * SET DEFAULTS.
!
!   err = tracer_properties('DEFAULT,'//trim(tracers_defaults_s), &
!                            adv, phs, srf, wet, dry, cch, ic, xref, xpow, mw_lcl, bndc)
!
!  * Merge the user-defined tracers list (if any) with the pre-defined Physics tracers list
   num_agcm_tracers = num_phys_tracers

   ! Reset default xrefs and xpows in CanAM-GEM to 0 and 1 respectively
   init_agcm_tracers(1:num_phys_tracers) % xref = 0.0
   init_agcm_tracers(1:num_phys_tracers) % xpow = 1.0
   !
   do nt = 1, max_ntrac_nml
      if (tracers_inp_list(nt) == '') exit
      ind = index(tracers_inp_list(nt), ",")
      if (ind == 0) then
         trname = upperc(tracers_inp_list(nt))
         attributes = ''
      else
         trname = upperc(tracers_inp_list(nt)(1:ind-1))
         attributes = upperc(tracers_inp_list(nt)(ind+1: ))
      end if
      err = tracer_properties(attributes, adv, phs, srf, wet, dry, cch, ic, &
                              xref, xpow, mw_lcl, bndc)
      if (err < 0) then
         call xit('TRINFO', -1)
      end if

      ntt = 0
      do nn = 1, num_phys_tracers
         if (trim(init_agcm_tracers(nn) % name) == trim(trname)) then
            ntt = nn
            exit
         end if
      end do
      if (ntt == 0) then
         write(6, *) 'ERROR: New tracer ', trim(trname), ' is detected'
         write(6, *) 'ERROR: New (passive) tracers cannot be defined in the "tracer_config" '
         write(6, *) ' namelist section of gem_settings for the GEM wrapper'
         write(*, *) 'Use the "Tr3d_list_S" in the "gem_cfgs" namelist section to add passive tracers for GEM '
         call xit('TRINFO', -2)
      end if
      ! Override model-define tracer attribute(s) with user-defined ones if set
      if (adv > -1)    init_agcm_tracers(ntt) % adv  = adv
      if (phs > -1)    init_agcm_tracers(ntt) % phs  = phs
      if (srf > -1)    init_agcm_tracers(ntt) % srf  = srf
      if (wet > -1)    init_agcm_tracers(ntt) % wet  = wet
      if (dry > -1)    init_agcm_tracers(ntt) % dry  = dry
      if (cch > -1)    init_agcm_tracers(ntt) % cch  = cch
      if (ic > -1)     init_agcm_tracers(ntt) % ic   = ic
      if (xref >= 0.0) init_agcm_tracers(ntt) % xref = xref
      if (xpow > 0.0)  init_agcm_tracers(ntt) % xpow = xpow
      if (mw_lcl > -1.0)   init_agcm_tracers(ntt) % mw   = mw_lcl
      if (bndc >= 0.0) init_agcm_tracers(ntt) % bndc = bndc

   end do

   ! * Set ntrac
   ntrac = num_agcm_tracers
   phys_dims%ntrac = ntrac

   ntraca = 0
   ntracn = 0
!
!     * Redefine xref,xpow in case species not advected or is pure S/L,
!     * so that hybrid variable will always be mixing ratio.
!     * calculate lower bound for hole-filling for hybrid tracer variable.
!
   itrinit = 0
   itraflx = 0
!
   ! Allow setting minimum concentrations for individual tracers through the XREF attributes in the
   ! tracer_config inout namelist; otherwise set the minimum concentration for all tracers to 'tr_min',
   ! which is also configurable through the tracer_config namelist.
   do nn = 1, num_agcm_tracers
      if (init_agcm_tracers(nn) % xref == 0.0) then
         tr_tmin(nn) = tr_min
      else
         tr_tmin(nn) = init_agcm_tracers(nn) % xref * (10.**(-16))
      end if
!
!     * Sum up to determine whether there are any tracers with
!     * prescribed surface fluxes or initial conditions. if not,
!     * certain parts of the code can be skipped to improve performance.
      if (init_agcm_tracers(nn) % ic > 0) itrinit = itrinit + 1
      if (init_agcm_tracers(nn) % srf == 1) itraflx = itraflx + 1
!
!     * Check to make sure itrsrf is set consist with contrac
!     * and set its value if contrac is nonzero (???)
      if ((init_agcm_tracers(nn) % bndc > 0.0) .and. &
          (init_agcm_tracers(nn) % srf >= 1)) call xit('TRINFO', -4)
!
!     * Evaluate the total number of advected and non-advected tracers
      if (init_agcm_tracers(nn) % adv == 1) then
         ntraca = ntraca + 1
      else
         ntracn = ntracn + 1
      end if
   end do

!  * Evaluate the index arrays for advected/non-advected tracers
   allocate(indxa(ntraca))
   allocate(indxna(ntracn))
   nn1 = 0 ; nn2 = 0
   do nn = 1, num_agcm_tracers
      if (init_agcm_tracers(nn) % adv == 1) then
         nn1 = nn1 + 1
         indxa(nn1) = nn
      else
         nn2 = nn2 + 1
         indxna(nn2) = nn
      end if
   end do

!     * Print all the defined tracers and their set attributes out to log file, and
!       also write to the 'TRACERS_INFO output file for postprocessing (master node only).
   sref = 0.0
   spow = 1.0
   if (mynode == 0) then
      out_funit=15
      open(out_funit, file='TRACERS_INFO', form='formatted', action='WRITE')

      write(6, 1001) "Final List of All Model Tracers:"
      do nn = 1, num_agcm_tracers
         write(6, 1002) init_agcm_tracers(nn) % name, init_agcm_tracers(nn) % adv,  &
                        init_agcm_tracers(nn) % phs, init_agcm_tracers(nn) % srf,   &
                        init_agcm_tracers(nn) % ic, init_agcm_tracers(nn) % cch,    &
                        init_agcm_tracers(nn) % dry, init_agcm_tracers(nn) % wet,   &
                        tr_tmin(nn), init_agcm_tracers(nn) % mw

         write(ia_indx, '(i2.2)') nn
         write(out_funit, 1003) "  it"//ia_indx//"="//adjustl(init_agcm_tracers(nn) % name), "; ", &
                                " adv"//ia_indx//"=",init_agcm_tracers(nn) % adv, "; "      , &
                                " phs"//ia_indx//"=",init_agcm_tracers(nn) % phs, "; "      , &
                                " srf"//ia_indx//"=",init_agcm_tracers(nn) % srf, "; "      , &
                                " cch"//ia_indx//"=",init_agcm_tracers(nn) % cch, "; "      , &
                                " dry"//ia_indx//"=",init_agcm_tracers(nn) % dry, "; "      , &
                                " wet"//ia_indx//"=",init_agcm_tracers(nn) % wet, "; "      , &
                                "xref"//ia_indx//"=",init_agcm_tracers(nn) % xref, "; "    , &
                                "xpow"//ia_indx//"=",init_agcm_tracers(nn) % xpow, "; "    , &
                                "  mw"//ia_indx//"=",init_agcm_tracers(nn) % mw, "; "
      end do
      ! Set dummy sref, spow, moistc, and itrvarc values to go into TRACERS_INFO for CanDIAG decks
      write(out_funit, 1004) sref, spow
      write(out_funit, 1005) num_agcm_tracers, moistc, itrvarc
      close(out_funit)
   end if
!
   allocate(modl_tracers(num_phys_tracers))
   ! Save the tracers attributes needed by CanAM into phys_tracers_info
   ! structure in modl_tracers
   do nn = 1, num_phys_tracers
      modl_tracers(nn) % name = init_agcm_tracers(nn) % name
      modl_tracers(nn) % phs  = init_agcm_tracers(nn) % phs
      modl_tracers(nn) % srf  = init_agcm_tracers(nn) % srf
      modl_tracers(nn) % wet  = init_agcm_tracers(nn) % wet
      modl_tracers(nn) % dry  = init_agcm_tracers(nn) % dry
      modl_tracers(nn) % cch  = init_agcm_tracers(nn) % cch
      modl_tracers(nn) % ic   = init_agcm_tracers(nn) % ic
      modl_tracers(nn) % mw   = init_agcm_tracers(nn) % mw
      modl_tracers(nn) % bndc = init_agcm_tracers(nn) % bndc
      modl_tracers(nn) % tmin = tr_tmin(nn)
   end do

 1001 format(/A35, /2x,' Name ADV PHS SRF  IC CCH DRY WET    TMIN       MW')
 1002 format(3x, a4, 7(2x, i2), 1x, e12.3, 1x, F7.3)
 1003 format(a11, a2, 6(a7, i0, a2), a7, e9.3, a2, 2(a7, F0.3, a2))
 1004 format('sref="', e10.3, '" ; spow="', F10.2, '";')
 1005 format('ntrac="', i5, '" ; moist=" ', a4, '" ; itrvar="', a4, '";')
   return
 end subroutine trinfo_gem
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
