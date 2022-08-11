!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

  subroutine trinfo(nml_funit, out_funit, mynode, machine, tr_adv, &
                    tr_xref, tr_xpow, tr_xmin, tr_tmin)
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
  use psizes_19, only : ntrac
  use phys_parm_defs,   only: switch_gas_chem
  use agcm_types_mod,   only: phys_dims
  use tracers_defs_mod, only: tracers_nml_input, tracers_inp_list,  &
                              max_ntrac_nml, &
                              sref, spow, smin, qmin, moistc, itrvarc, itrvar
  use tracers_info_mod, only: init_agcm_tracers, modl_tracers,     &
                              num_agcm_tracers, num_phys_tracers, &
                              tracers_indx_last, itrinit, itraflx, &
                              tracer_properties
  use strings,          only: upperc

  implicit none

  integer, intent(in)  :: nml_funit
  integer, intent(in)  :: out_funit
  integer, intent(in)  :: mynode
  integer, intent(in)  :: machine
  integer, intent(out) :: tr_adv (ntrac)
  real,    intent(out) :: tr_xref(ntrac)
  real,    intent(out) :: tr_xpow(ntrac)
  real,    intent(out) :: tr_tmin(ntrac)
  real,    intent(out) :: tr_xmin(ntrac)

  ! -- Local variables
  integer :: err
  integer :: ind, nn, nt, ntt, i, n
  integer :: phs, adv, srf, wet, dry, cch, ic
  logical :: tr_hyb_l
  real    :: xref, xpow, mw_lcl, bndc
  real    :: pinv
  character(len=2)   :: ia_indx
  character(len=4)   :: trname
  character(len=128) :: attributes

  integer, external  :: phys_tracers_init, nc4to8

  !-----------------------------------------------------------------------------

  if (mynode == 0) then
    write(6,*) " "
    write(6,*) "trinfo.F90: total number of tracers as on cppdef:", ntrac
    write(6,*) " "
  endif

  !  Read the tracer-config input namelist
  err = tracers_nml_input (nml_funit, mynode, machine)
  if (err < 0) call xit('TRINFO', -1)

  ! TODO: Rather than depend on the total number of tracers NTRAC to be set
  ! through one of the CPP directives, this setup can be tweaked in the future
  ! to determine and make use of ntrac at model runtime
  allocate(init_agcm_tracers(ntrac))

  ! Initialize model-defined tracers
  tracers_indx_last = 0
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

    if (err < 0) call xit('TRINFO', -2)

    ntt = 0
    do nn = 1, num_phys_tracers
      if (trim(init_agcm_tracers(nn) % name) == trim(trname)) then
        ntt = nn
        exit
      end if
    end do

    if (ntt == 0) then
      num_agcm_tracers = num_agcm_tracers + 1
      ntt = num_agcm_tracers
      init_agcm_tracers(ntt) % name = trim(trname)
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
    if (mw_lcl > -1.0)   init_agcm_tracers(ntt) % mw   = mw_lcl
    if (bndc >= 0.0) init_agcm_tracers(ntt) % bndc = bndc

  end do

  ! TODO: The following can be removed once NTRAC is no longer set in the CPP
  ! directives
  if (num_agcm_tracers > ntrac) then
    write(6, *) "trinfo: Total number of unique model-defined and user-defined"
    write(6, *) "        tracers is greater than ntrac:", num_agcm_tracers,ntrac
    write(6, *) "        STOPPING"
    call xit('TRINFO', -3)
  end if
  phys_dims%ntrac = num_agcm_tracers

  ! * Print all the defined tracers and their set attributes out to log file,
  ! * and also write to the TRACERS_INFO output file for postprocessing
  ! * (master node only).
  if (mynode == 0) then
    write(6, 1006) sref, spow, moistc, itrvarc
    write(6, 1001) "  trinfo.F90: Final list of all model tracers:"
    do nn = 1, num_agcm_tracers
      write(6,1002) nn, init_agcm_tracers(nn)%name, init_agcm_tracers(nn)%adv, &
                    init_agcm_tracers(nn)% phs, init_agcm_tracers(nn) % srf,   &
                    init_agcm_tracers(nn)% ic, init_agcm_tracers(nn) % cch,    &
                    init_agcm_tracers(nn)% dry, init_agcm_tracers(nn) % wet,   &
                    init_agcm_tracers(nn)% xref, init_agcm_tracers(nn) % xpow, &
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
    write(out_funit, 1005) num_agcm_tracers, moistc, itrvarc
  end if
  !
  ! * Redefine xref,xpow in case species is not advected or is pure S/L, so
  ! * that the hybrid variable will always be mixing ratio. Calculate the lower
  ! * bound for hole-filling for the hybrid tracer variable.
  !
  itrinit = 0
  itraflx = 0
  tr_xmin = 0.0

  tr_adv = 0
  tr_xref = 0.0
  tr_xpow = 1.0
  tr_tmin = 0.0

  tr_hyb_l = (itrvar /= nc4to8("QHYB") .and. itrvar /= nc4to8("SLQB"))
  do nn = 1, num_agcm_tracers
    if (init_agcm_tracers(nn) % adv <= 0 .or. tr_hyb_l) then
      init_agcm_tracers(nn) % xref = 0.0
      init_agcm_tracers(nn) % xpow = 1.0
    end if
    tr_adv(nn)  = init_agcm_tracers(nn) % adv
    tr_xpow(nn) = init_agcm_tracers(nn) % xpow
    tr_xref(nn) = init_agcm_tracers(nn) % xref

    ! Applying hole-filling to gas-phase tracers does not work with tr_min=0.0.
    if ( switch_gas_chem .and. tr_xref(nn)<=0.0 ) then
      tr_tmin(nn) = 1e-20
    else
      tr_tmin(nn) = tr_xref(nn) * (10.0**(-16.0 / real(machine)))
    endif

    if (tr_xref(nn) <= 0.0) then
      tr_xmin(nn) = tr_tmin(nn)
    else
      pinv = 1.0 / tr_xpow(nn)
      tr_xmin(nn) = tr_xref(nn) / ((1.0 + tr_xpow(nn) * &
                    log(tr_xref(nn) / tr_tmin(nn)))**pinv)
    end if
    !
    ! * Sum up to determine whether there are any tracers with prescribed
    ! * surface fluxes or initial conditions. If not, certain parts of the code
    ! * can be skipped to improve performance.
    if (init_agcm_tracers(nn) % ic > 0) itrinit = itrinit + 1
    if (init_agcm_tracers(nn) % srf == 1) itraflx = itraflx + 1
    !
    ! * Check that ITRSRF is consistent with CONTRAC,
    ! * and set its value if CONTRAC is nonzero.
    if ((init_agcm_tracers(nn) % bndc > 0.0) .and. &
        (init_agcm_tracers(nn) % srf >= 1)) call xit('TRINFO', -4)
  end do

  allocate(modl_tracers(num_phys_tracers))
  ! Save the tracer attributes needed by CanAM into phys_tracers_info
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

  ! Free init_agcm_tracers
  deallocate(init_agcm_tracers)

 1001 format(/A46, /'Index Name ADV PHS SRF  IC CCH DRY WET      XREF      XPOW    MW')
 1002 format(i2, 3x, a4, 7(2x, i2), 1x, e12.3, 2(1x, F7.3))
 1003 format(a11, a2, 6(a7, i0, a2), a7, e9.3, a2, 2(a7, F0.3, a2))
 1004 format('sref="', e10.3, '" ; spow="', F10.2, '";')
 1005 format('ntrac="', i5, '" ; moist=" ', a4, '" ; itrvar="', a4, '";')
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
