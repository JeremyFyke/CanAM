!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

  subroutine trinfo(mynode, out_funit)
!
!     * Aug 12/2021 - D.Akingunola. Refactor for new tracer-config input
!     *                           namelist structure and write out TRACERS_INFO.
!     * Mar 05/2021 - B.Winter    Add support for chemistry tracers in trinfo10.
!     * Apr 03/2015 - M.Lazare.   New version for gcm18:
!     *                           - ITCO2 always part of namelist.
!     *                           - Add support for tiles with namelists.
!     * JUL 13/2013 - K.VONSALZEN. Previous version TRINFO9 for gcm17:
!     *                           - Add support for PAM (different
!     *                             number of tracers).
!     *                            - Uses PSIZES_17 instead of PSIZES_16.
!     * MAY 08/2012 - M.LAZARE.    PREVIOUS VERSION TRINFO8 FOR GCM16:
!     *                            - USES PSIZES_16 INSTEAD OF PSIZES_15I.
!     * APR 26/2010 - M.LAZARE.    PREVIOUS VERSION TRINFO7 FOR GCM15I:
!     *                            - ADD CO2 TO LIST OF TRACERS.
!     *                            - ADD SUPPORT FOR ITSRF=2 (SURFACE
!     *                              FLUX FROM COUPLER).
!     *                            - ADD NEW NAMELIST FOR MOLECULAR WEIGHTS.
!     *                            - USES NEW PSIZES_15I MODULE.
!     * FEB 23/2009 - M.LAZARE.    PREVIOUS VERSION TRINFO6 FOR GCM15H:
!     *                            - REMOVAL OF QCTOFF (NO LONGER USED).
!     *                            - USES NEW PSIZES_15H INSTEAD OF
!     *                              PREVIOUS PSIZES_15G.
!     *                            - BUGFIX TO SPECIFICATION OF XMIN,
!     *                              QMIN AND TMIN.
!     * DEC 19/2007 - M.LAZARE.    PREVIOUS VERSION TRINFO5 FOR GCM15G:
!     *                            - QCTOFF SAME LARGE VALUE REGARDLESS OF
!     *                              32/64 BIT TO AVOID INACCURACY AT 32
!     *                              BITS.
!     *                            - CALLS NEW PSIZES_15G.
!     * SEP 12/2006 - M.LAZARE.    PREVIOUS VERSION TRINFO4 FOR GCM15F:
!     *                            MODIFIED TO SUPPORT 32-BIT MODE FOR
!     *                            MODEL DRIVER:
!     *                            - QCTOFF DEFINED AND PASSED OUT
!     *                              INSTEAD OF IN GCM15F, SO CAN USE
!     *                              SAME METHODOLOGY AS QMIN,TMIN.
!     *                            - INCLUDE DEFINITION OF COMMON BLOCK
!     *                              CONTAINING "MACHINE" AND USE THIS
!     *                              TO INCREASE VALUE OF POWER FOR
!     *                              QMIN,TMIN,QCTOFF IN CASE OF 32-BIT
!     *                              MODE.
!     *                            - USES NEW PSIZES_15I MODULE.
!     * JUN 13/2006 - M.LAZARE.    - "USES" PSIZES_15F INSTEAD OF
!     *                              PSIZES_15D.
!     *                            - DEFINE QMIN HERE INSTEAD OF SPWCON.
!     * DEC 15/2005 - M.LAZARE.    PREVIOUS VERSION TRINFO3 FOR GCM15D/E:
!     *                            "USES" PSIZES_15D INSTEAD OF PSIZES_15B.
!     * APR 06, 2004 - M.LAZARE.   PREVIOUS VERSION TRINFO2 FOR GCM15C.
!
!     * TRACER SPECIFICATION ROUTINE.
!
  use msizes,           only: ntrac, ntraca, ntracn
  use agcm_types_mod,   only: phys_options
  use tracers_defs_mod, only: tracers_inp_list, max_ntrac_nml, &
                              sref, spow, smin, qmin, moistc, itrvarc, tr_min, tr_massc, tr_monot
  use tracers_info_mod, only: spc_tracers, modl_tracers, init_agcm_tracers, &
                              num_agcm_tracers, num_phys_tracers, indxa, indxna, &
                              itrinit, itraflx, tracer_properties, ico2, &
                              xsrcrat, xsrcrm1, xpp, xp0, xpm, tficxm, &
                              xsrc0,  xsrcm, xscl0, xsclm
  use strings,          only: upperc

  implicit none

  integer, intent(in)  :: mynode
  integer, intent(in)  :: out_funit

  ! -- Local variables
  integer :: err
  integer :: nn1, nn2
  integer :: ind, nn, nt, ntt, i, n
  integer :: phs, adv, srf, wet, dry, cch, ic
  logical :: tr_hyb_l
  real    :: xref, xpow, mw_lcl, bndc
  real    :: pinv
  character(len=2)   :: ia_indx
  character(len=4)   :: trname
  character(len=128) :: attributes
  real, dimension(max_ntrac_nml) :: tr_tmin

  integer, external  :: phys_tracers_init

  !-----------------------------------------------------------------------------

  ! Initialize model-defined tracers
  allocate(init_agcm_tracers(max_ntrac_nml))
  num_phys_tracers = phys_tracers_init()
  !
  ! * SET DEFAULTS.
  !
 !err = tracer_properties('DEFAULT,'//trim(tracers_defaults_s), adv, phs, &
  !                        srf, wet, dry, cch, ic, xref, xpow, mw_lcl, bndc)
  !
  !* Merge the user-defined tracer list (if any) with the pre-defined physics
  !  tracer list
  num_agcm_tracers = num_phys_tracers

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

    if (err < 0) call xit('TRINFO', -1)

    ntt = 0
    do nn = 1, num_phys_tracers
      if (trim(init_agcm_tracers(nn) % name) == trim(trname)) then
        ntt = nn
        exit
      end if
    end do

    if (ntt == 0) then
       if (phys_options%use_gem) then
          write(6, *) 'ERROR: New tracer ', trim(trname), ' is detected'
          write(6, *) 'ERROR: New (passive) tracers cannot be defined in the "tracer_config" '
          write(6, *) ' namelist section of gem_settings for the GEM wrapper'
          write(*, *) 'Use the "Tr3d_list_S" in the "gem_cfgs" namelist section to add passive tracers for GEM '
          call xit('TRINFO', -2)
       else
          num_agcm_tracers = num_agcm_tracers + 1
          ntt = num_agcm_tracers
          init_agcm_tracers(ntt) % name = trim(trname)
       end if
    end if

    ! Override model-defined tracer attribute(s) with user-defined ones if set
    if (adv > -1)    init_agcm_tracers(ntt) % adv  = adv
    if (phs > -1)    init_agcm_tracers(ntt) % phs  = phs
    if (srf > -1)    init_agcm_tracers(ntt) % srf  = srf
    if (wet > -1)    init_agcm_tracers(ntt) % wet  = wet
    if (dry > -1)    init_agcm_tracers(ntt) % dry  = dry
    if (cch > -1)    init_agcm_tracers(ntt) % cch  = cch
    if (ic > -1)     init_agcm_tracers(ntt) % ic   = ic
    if (xref >= 0.0) init_agcm_tracers(ntt) % xref = xref
    if (xpow > 0.0)  init_agcm_tracers(ntt) % xpow = xpow
    if (mw_lcl > -1.0)   init_agcm_tracers(ntt) % mw = mw_lcl
    if (bndc >= 0.0) init_agcm_tracers(ntt) % bndc = bndc

  end do

  ! Reset the CO2 surface flux attribute if specified_co2 is set
  if (phys_options%specified_co2) then
     init_agcm_tracers(ico2) % srf = 0
  else if (phys_options%carbon) then
     if (init_agcm_tracers(ico2)%srf /= 2) then
        write(6,*)'TRINFO: modl_tracers(ico2)%srf /= 2 with carbon turned on.'
        call xit("TRINFO", -4)
     end if
  end if
  
  ntrac = num_agcm_tracers

  ntraca = 0
  ntracn = 0
  !
  ! * Sum up to determine whether there are any tracers with prescribed
  ! * surface fluxes or initial conditions. If not, certain parts of the code
  ! * can be skipped to improve performance.
  if (any(init_agcm_tracers(1:num_agcm_tracers) % srf < 0)) then
     itraflx = minval(init_agcm_tracers(1:num_agcm_tracers) % srf)
  else if (any(init_agcm_tracers(1:num_agcm_tracers) % srf > 0)) then
     itraflx = maxval(init_agcm_tracers(1:num_agcm_tracers) % srf)
  else
     itraflx = 0
  end if
  itrinit = 0
  do nn = 1, num_agcm_tracers
     if (init_agcm_tracers(nn) % ic > 0) itrinit = itrinit + 1
    !
    ! * Check that ITRSRF is consistent with CONTRAC,
    ! * and set its value if CONTRAC is nonzero.
     if ((init_agcm_tracers(nn) % bndc > 0.0) .and. &
         (init_agcm_tracers(nn) % srf >= 1)) call xit('TRINFO', -5)
  end do
  !
  ! * Redefine xref,xpow in case species is not advected or is pure S/L, so
  ! * that the hybrid variable will always be mixing ratio. Calculate the lower
  ! * bound for hole-filling for the hybrid tracer variable.
  !
  tr_hyb_l = (itrvarc(1:4) == "QHYB" .and. itrvarc(1:4) == "SLQB")
  do nn = 1, num_agcm_tracers
     if (init_agcm_tracers(nn) % adv <= 0 .or. tr_hyb_l) then
       init_agcm_tracers(nn) % xref = 0.0
       init_agcm_tracers(nn) % xpow = 1.0
     end if

     if (phys_options%use_gem .and. init_agcm_tracers(nn) % xref == 0.0) then
   ! Allow setting minimum concentrations for individual tracers through the XREF attributes in the
   ! tracer_config inout namelist; otherwise set the minimum concentration for all tracers to 'tr_min',
   ! which is also configurable through the tracer_config namelist.
        tr_tmin(nn) = tr_min
     else if ( phys_options%gas_chem .and. init_agcm_tracers(nn) % xref <= 0.0 ) then
     ! Applying hole-filling to gas-phase tracers does not work with tr_min=0.0.
       tr_tmin(nn) = 1e-20
     else
       tr_tmin(nn) = init_agcm_tracers(nn) % xref * 1.0E-8
     endif
!
!     * Evaluate the total number of advected and non-advected tracers
     if (init_agcm_tracers(nn) % adv == 1) then
        ntraca = ntraca + 1
     else
        ntracn = ntracn + 1
     end if
  end do
  !
  ! * Print all the defined tracers and their set attributes out to log file,
  ! * and also write to the TRACERS_INFO output file for postprocessing
  ! * (master node only).
  if (mynode == 0) then
    write(6, 1006) sref, spow, moistc, itrvarc
    if (phys_options%use_gem) &
    write(6, *) 'tr_massc = ', tr_massc, 'and tr_monot = ', tr_monot
    write(6, 1001) "  TRINFO: Final list of all model tracers:"
    do nn = 1, num_agcm_tracers
      write(6,1002) nn, init_agcm_tracers(nn)%name, init_agcm_tracers(nn) % adv, &
                    init_agcm_tracers(nn)% phs, init_agcm_tracers(nn) % srf,   &
                    init_agcm_tracers(nn)% ic, init_agcm_tracers(nn) % cch,    &
                    init_agcm_tracers(nn)% dry, init_agcm_tracers(nn) % wet,   &
                    init_agcm_tracers(nn) % xref, init_agcm_tracers(nn) % xpow, &
                    init_agcm_tracers(nn)% mw

      write(ia_indx, '(i2.2)') nn
      write(out_funit, 1003) "  it"//ia_indx//"="//adjustl(init_agcm_tracers(nn) % name), "; ", &
                             " adv"//ia_indx//"=",init_agcm_tracers(nn) % adv, "; ", &
                             " phs"//ia_indx//"=",init_agcm_tracers(nn) % phs, "; ", &
                             " srf"//ia_indx//"=",init_agcm_tracers(nn) % srf, "; ", &
                             " cch"//ia_indx//"=",init_agcm_tracers(nn) % cch, "; ", &
                             " dry"//ia_indx//"=",init_agcm_tracers(nn) % dry, "; ", &
                             " wet"//ia_indx//"=",init_agcm_tracers(nn) % wet, "; ", &
                             "xref"//ia_indx//"=",init_agcm_tracers(nn) % xref, "; ", &
                             "xpow"//ia_indx//"=",init_agcm_tracers(nn) % xpow, "; ", &
                             "  mw"//ia_indx//"=",init_agcm_tracers(nn) % mw, "; "
    end do
    write(out_funit, 1004) sref, spow
    write(out_funit, 1005) num_agcm_tracers, ntraca, moistc, itrvarc
    close(out_funit)
  end if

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

  if (.not. phys_options%use_gem) then
     allocate(spc_tracers(num_phys_tracers))
     spc_tracers(:) % adv = 0
     do nn = 1, num_agcm_tracers
        spc_tracers(nn) % adv  = init_agcm_tracers(nn) % adv
        spc_tracers(nn) % xpow = init_agcm_tracers(nn) % xpow
        spc_tracers(nn) % xref = init_agcm_tracers(nn) % xref
        if (spc_tracers(nn) % xref <= 0.0) then
          spc_tracers(nn) % xmin = tr_tmin(nn)
        else
          pinv = 1.0 / spc_tracers(nn) % xpow
          spc_tracers(nn) % xmin = spc_tracers(nn) % xref / ((1.0 + spc_tracers(nn) % xpow * &
                       log(spc_tracers(nn) % xref / tr_tmin(nn)))**pinv)
        end if
     end do
     allocate(xsrcrat(ntrac), xsrcrm1(ntrac), &
              xpp(ntrac), xp0(ntrac), xpm(ntrac), tficxm(ntrac), &
              xsrc0(ntrac), xsrcm(ntrac), xscl0(ntrac), xsclm(ntrac))
  end if

  allocate(modl_tracers(num_phys_tracers))
  ! Save the tracer attributes needed by CanAM into phys_tracers_info
  ! structure in modl_tracers
  do nn = 1, num_phys_tracers
    modl_tracers(nn) % lng_name = init_agcm_tracers(nn) % lng_name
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

  ! Free init_agcm_tracers
  deallocate(init_agcm_tracers)

 1001 format(/A46, /'Index Name ADV PHS SRF  IC CCH DRY WET      XREF      XPOW    MW')
 1002 format(i2, 3x, a4, 7(2x, i2), 1x, e12.3, 2(1x, F7.3))
 1003 format(a11, a2, 6(a7, i0, a2), a7, e9.3, a2, 2(a7, F0.3, a2))
 1004 format('sref="', e10.3, '" ; spow="', F10.2, '";')
 1005 format('ntrac="', i5, '" ; ntraca=" ', i5, '" ; moist=" ', a4, '" ; itrvar="', a4, '";')
 1006 format(' trinfo.F90: Moisture variables: ', /2x, 'SREF=', e10.3, ', SPOW=',F0.3, &
              ', MOIST=',a4,', ITRVAR=',a4)

  return
end subroutine trinfo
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
