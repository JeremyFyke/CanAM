!> \file pam_driver.F90
!> \brief CanAM interface to the PLA/PAM aerosol scheme.
!!
!! @author Routine author name(s)
!
 module pam_driver_mod

 implicit none

 public :: pam_driver

 contains
 subroutine pam_driver(pa, xrow, throw, qrow, hrow, pressg, rhc,           &
                       cdml, cdmnl, fc, fg, fcs, fgs, bsfrac, smfrac,      &
                       fwatrow, fcanrow, fnrol, gtrowbs, ustarbs,          &
                       zspd, zspdso, zspdsbs, zh, zf, ph, pf, dp,          &
                       qtn, hmn, depbrol, wg, wsub, zmratep, zmlwc,        &
                       zfsnow, zfrain, zclf, clrfr, clrfs, zfevap, zfsubl, &
                       atau, sgpp, ogpp, docem1, docem2, docem3, docem4,   &
                       dbcem1, dbcem2, dbcem3, dbcem4, dsuem1, dsuem2,     &
                       dsuem3, dsuem4, o3phs, hno3phs, nh3phs, nh4phs,     &
                       il1, il2, ilg, kount, dtadv, saverad, sicn_crt)
!
  use agcm_types_mod,   only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use agcm_types_mod,   only: phys_diag
  use psizes_19,        only: ilev, ntrac, ican, im
  use phys_consts,      only: grav, rgas, sbc
  use tracers_info_mod, only: modl_tracers, iso2, ihpo, igs6, igsp, ntracp, iaindt
  use radcons_mod,      only: co2_ppm
  use compar,           only: isdiag, isdust, isdnum

  use pamdiag_mod,      only: pamdiag
  use pamdriv_mod,      only: pamdriv
  implicit none

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  real,    intent(in) :: dtadv   !< Advective timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: saverad !<
  real,    intent(in) :: sicn_crt !<

  type(phys_arrays_type), intent(inout), target    :: pa

  real, intent(inout),   dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev) :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
  real, intent(in),    dimension(ilg,ilev) :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(in),    dimension(ilg)      :: pressg !< Surface pressure \f$[Pa]\f$
  !
  real, intent(in),    dimension(ilg)      :: cdml   !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)      :: cdmnl  !< Variable description\f$[units]\f$

  real, intent(in),   dimension(ilg,ican+1) :: fcanrow !<
  real, intent(in),   dimension(ilg)        :: fc !<
  real, intent(in),   dimension(ilg)        :: fg !<
  real, intent(in),   dimension(ilg)        :: fcs !<
  real, intent(in),   dimension(ilg)        :: fgs !<
  real, intent(in),   dimension(ilg)        :: fwatrow !<
  real, intent(in),   dimension(ilg)        :: bsfrac !<
  real, intent(in),   dimension(ilg)        :: smfrac !<
  real, intent(in),   dimension(ilg)        :: gtrowbs !<
  real, intent(in),   dimension(ilg)        :: ustarbs !<
  real, intent(in),   dimension(ilg)        :: fnrol !<
  real, intent(in),   dimension(ilg)        :: zspdso !<
  real, intent(in),   dimension(ilg)        :: zspdsbs !<
  real, intent(in),   dimension(ilg)        :: zspd   !< Variable description\f$[units]\f$

  real, intent(in),   dimension(ilg,ilev)   :: pf !<
  real, intent(in),   dimension(ilg,ilev)   :: zf !<
  real, intent(in),   dimension(ilg,ilev)   :: ph !<
  real, intent(in),   dimension(ilg,ilev)   :: zh !<
  real, intent(in),   dimension(ilg,ilev)   :: dp !<
  real, intent(in),   dimension(ilg,ilev)   :: qtn !<
  real, intent(in),   dimension(ilg,ilev)   :: hmn !<
  real, intent(in),   dimension(ilg,ilev)   :: rhc !<
  real, intent(in),   dimension(ilg,ilev)   :: clrfr !<
  real, intent(in),   dimension(ilg,ilev)   :: clrfs !<
  real, intent(in),   dimension(ilg,ilev)   :: zfrain !<
  real, intent(in),   dimension(ilg,ilev)   :: zfsubl !<
  real, intent(in),   dimension(ilg,ilev)   :: zfevap !<
  real, intent(in),   dimension(ilg,ilev)   :: zclf !<
  real, intent(in),   dimension(ilg,ilev)   :: zmratep !<
  real, intent(in),   dimension(ilg,ilev)   :: zfsnow !<
  real, intent(in),   dimension(ilg,ilev)   :: zmlwc !<
  real, intent(inout),dimension(ilg)        :: depbrol !<
  real, intent(in),   dimension(ilg,ilev)   :: wg !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg,ilev)   :: wsub !< Variable description\f$[units]\f$
  real, intent(in),   dimension(ilg,ilev)   :: hrow !<
  real, intent(in),   dimension(ilg)        :: atau !< Aging time scale of hydrophobic black carbon \f$[s]\f$
  real, intent(in),   dimension(ilg,ilev)   :: ogpp !<
  real, intent(in),   dimension(ilg,ilev)   :: sgpp !< sulphuric acid (gas) chemical production or emission rate \f$[kg of sulphur/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: docem1 !< Organic aerosol emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: docem2 !< Organic aerosol emission rate for fossil fuel burning \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: docem3 !< Organic aerosol emission rate for aircraft \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: docem4 !< Organic aerosol emission rate for shipping \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: dbcem1 !< Black carbon emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: dbcem2 !< Black carbon emission rate for fossil fuel burning \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: dbcem3 !< Black carbon emission rate for aircraft \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: dbcem4 !< Black carbon emission rate for shipping \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: dsuem1 !< Ammonium sulphate emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: dsuem2 !<
  real, intent(in),   dimension(ilg,ilev)   :: dsuem3 !< Ammonium git sulphate emission rate for aircraft \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: dsuem4 !< Ammonium sulphate emission rate for shipping \f$[kg/kg/sec]\f$
  real, intent(in),   dimension(ilg,ilev)   :: o3phs
  real, intent(in),   dimension(ilg,ilev)   :: hno3phs
  real, intent(in),   dimension(ilg,ilev)   :: nh3phs
  real, intent(in),   dimension(ilg,ilev)   :: nh4phs

  logical :: rtstep
  logical :: radfrc

  integer :: ilga
  integer :: leva
  !     * processor ID
  integer*4 :: mynode

  real,   dimension(ilg)   :: zfsh !< height of surface (bottom of atmosphere) (m)
  real,   dimension(ntrac) :: tmin !< Minimum tracers concentration \f$[s]\f$
  !
  common /mpinfo/ mynode
  !
  ! pamdriv extrals
  real, dimension(ilg,ilev) :: cornrox
  real, dimension(ilg,ilev) :: cormrox
  real, dimension(ilg,ilev) :: rsn1rox
  real, dimension(ilg,ilev) :: rsm1rox
  real, dimension(ilg,ilev) :: rsn2rox
  real, dimension(ilg,ilev) :: rsm2rox
  real, dimension(ilg,ilev) :: rsn3rox
  real, dimension(ilg,ilev) :: rsm3rox
  real, dimension(ilg)      :: vrn1rox
  real, dimension(ilg)      :: vrm1rox
  real, dimension(ilg)      :: vrn2rox
  real, dimension(ilg)      :: vrm2rox
  real, dimension(ilg)      :: vrn3rox
  real, dimension(ilg)      :: vrm3rox
  real, dimension(ilg)      :: vncnrox
  real, dimension(ilg)      :: vasnrox
  real, dimension(ilg)      :: vscdrox
  real, dimension(ilg)      :: vgsprox
  real, dimension(ilg,ilev) :: sncnrox
  real, dimension(ilg,ilev) :: ssunrox
  real, dimension(ilg,ilev) :: scndrox
  real, dimension(ilg,ilev) :: sgsprox
  real, dimension(ilg,ilev) :: ccnrox
  real, dimension(ilg,ilev) :: ccnerox
  real, dimension(ilg,ilev) :: cc02rox
  real, dimension(ilg,ilev) :: cc04rox
  real, dimension(ilg,ilev) :: cc08rox
  real, dimension(ilg,ilev) :: cc16rox
  real, dimension(ilg,ilev) :: rcrirox
  real, dimension(ilg,ilev) :: supsrox
  real, dimension(ilg,ilev) :: henrrox
  real, dimension(ilg,ilev) :: o3frox
  real, dimension(ilg,ilev) :: wparrox
  real, dimension(ilg,ilev) :: ntrox
  real, dimension(ilg,ilev) :: n20rox
  real, dimension(ilg,ilev) :: n50rox
  real, dimension(ilg,ilev) :: n100rox
  real, dimension(ilg,ilev) :: n200rox
  real, dimension(ilg,ilev) :: wtrox
  real, dimension(ilg,ilev) :: w20rox
  real, dimension(ilg,ilev) :: w50rox
  real, dimension(ilg,ilev) :: w100rox
  real, dimension(ilg,ilev) :: w200rox
  real, dimension(ilg,ilev) :: acasrox
  real, dimension(ilg,ilev) :: acoarox
  real, dimension(ilg,ilev) :: acbcrox
  real, dimension(ilg,ilev) :: acssrox
  real, dimension(ilg,ilev) :: acmdrox
  real, dimension(ilg,ilev) :: h2o2frox
  real, dimension(ilg,isdiag) :: defxrox
  real, dimension(ilg,isdiag) :: defnrox
  real, dimension(ilg)        :: voaerox
  real, dimension(ilg)        :: vbcerox
  real, dimension(ilg)        :: vaserox
  real, dimension(ilg)        :: vmderox
  real, dimension(ilg)        :: vsserox
  real, dimension(ilg)        :: voawrox
  real, dimension(ilg)        :: vbcwrox
  real, dimension(ilg)        :: vaswrox
  real, dimension(ilg)        :: vmdwrox
  real, dimension(ilg)        :: vsswrox
  real, dimension(ilg)        :: voadrox
  real, dimension(ilg)        :: vbcdrox
  real, dimension(ilg)        :: vasdrox
  real, dimension(ilg)        :: vmddrox
  real, dimension(ilg)        :: vssdrox
  real, dimension(ilg)        :: voagrox
  real, dimension(ilg)        :: vbcgrox
  real, dimension(ilg)        :: vasgrox
  real, dimension(ilg)        :: vmdgrox
  real, dimension(ilg)        :: vssgrox
  real, dimension(ilg)        :: vasirox
  real, dimension(ilg)        :: vas1rox
  real, dimension(ilg)        :: vas2rox
  real, dimension(ilg)        :: vas3rox
  real, dimension(ilg)        :: vccnrox
  real, dimension(ilg)        :: vcnerox
  real, dimension(ilg,isdust) :: dmacrox
  real, dimension(ilg,isdust) :: dmcorox
  real, dimension(ilg,isdust) :: dnacrox
  real, dimension(ilg,isdust) :: dncorox
  real, dimension(ilg)        :: duwdrox
  real, dimension(ilg)        :: dustrox
  real, dimension(ilg)        :: duthrox
  real, dimension(ilg)        :: fallrox
  real, dimension(ilg)        :: fa10rox
  real, dimension(ilg)        :: fa2rox
  real, dimension(ilg)        :: fa1rox
  real, dimension(ilg)        :: usmkrox
  real, dimension(ilg)        :: defarox
  real, dimension(ilg)        :: defcrox
  !
  ! pamdiag extrals
  real, dimension(ilg,isdiag) :: sdvlrox
  real, dimension(ilg,isdnum) :: snssrox
  real, dimension(ilg,isdnum) :: snmdrox
  real, dimension(ilg,isdnum) :: sniarox
  real, dimension(ilg,isdnum) :: smssrox
  real, dimension(ilg,isdnum) :: smmdrox
  real, dimension(ilg,isdnum) :: smocrox
  real, dimension(ilg,isdnum) :: smbcrox
  real, dimension(ilg,isdnum) :: smsprox
  real, dimension(ilg,isdnum) :: siwhrox
  real, dimension(ilg,isdnum) :: sewhrox
  real, dimension(ilg,ilev,isdnum) :: sdnurox
  real, dimension(ilg,ilev,isdnum) :: sdmarox
  real, dimension(ilg,ilev,isdnum) :: sdacrox
  real, dimension(ilg,ilev,isdnum) :: sdcorox
  real, dimension(ilg,ilev,isdnum) :: sssnrox
  real, dimension(ilg,ilev,isdnum) :: smdnrox
  real, dimension(ilg,ilev,isdnum) :: sianrox
  real, dimension(ilg,ilev,isdnum) :: sssmrox
  real, dimension(ilg,ilev,isdnum) :: smdmrox
  real, dimension(ilg,ilev,isdnum) :: sewmrox
  real, dimension(ilg,ilev,isdnum) :: ssumrox
  real, dimension(ilg,ilev,isdnum) :: socmrox
  real, dimension(ilg,ilev,isdnum) :: sbcmrox
  real, dimension(ilg,ilev,isdnum) :: siwmrox
  real, dimension(ilg)             :: tnssrox
  real, dimension(ilg)             :: tnmdrox
  real, dimension(ilg)             :: tniarox
  real, dimension(ilg)             :: tmssrox
  real, dimension(ilg)             :: tmmdrox
  real, dimension(ilg)             :: tmocrox
  real, dimension(ilg)             :: tmbcrox
  real, dimension(ilg)             :: tmsprox
  real, dimension(ilg,ilev)        :: pm25rox
  real, dimension(ilg,ilev)        :: pm10rox
  real, dimension(ilg,ilev)        :: dm25rox
  real, dimension(ilg,ilev)        :: dm10rox

  zfsh(il1:il2) = 0.
  leva = 22
  ilga = il2 - il1 + 1
  tmin(:) = modl_tracers(:) % tmin

  call pamdriv(pa%oednrow, pa%oercrow, pa%oidnrow, &
               pa%oircrow, pa%svvbrow, &
               pa%psvvrow, pa%svmbrow, pa%svcbrow, &
               pa%devbrow, pa%pdevrow, pa%dembrow, pa%decbrow, &
               pa%divbrow, pa%pdivrow, pa%dimbrow, &
               pa%dicbrow, pa%revbrow, &
               pa%prevrow, pa%rembrow, pa%recbrow, &
               pa%rivbrow, pa%privrow, pa%rimbrow, pa%ricbrow, &
               xrow, pa%sfrcrol, iaindt, ilg, ntrac, &
               il1, il2, iso2, ihpo, igs6, igsp, ntracp, &
               ilev, ican, zh, zf, ph, pf, dp, throw, qrow, &
               qtn, hmn, rhc, hrow, wg, wsub, zmratep, zmlwc, zfsnow, &
               zfrain, zclf, clrfr, clrfs, zfevap, zfsubl, &
               pa%pbltrow, smfrac, fcs, fgs, fc, fg, &
               zspd, zspdso, zspdsbs, cdml, cdmnl, ustarbs, &
               pa%flndrow, fwatrow, pa%sicnrow, gtrowbs, fnrol, fcanrow, &
               pa%spotrow, pa%st02row, pa%st03row, pa%st04row, &
               pa%st06row, pa%st13row, pa%st14row, pa%st15row, &
               pa%st16row, pa%st17row, pa%suz0row, bsfrac, &
               pa%pdsfrow, atau, zfsh, pressg, &
               sgpp, ogpp, docem1, docem2, docem3, docem4, dbcem1, dbcem2, dbcem3, dbcem4, &
               dsuem1, dsuem2, dsuem3, dsuem4, o3phs, hno3phs, nh3phs, nh4phs, dtadv, &
               co2_ppm, kount, tmin, pa%zcdnrow, pa%bcicrow, depbrol, &
               cornrox, cormrox, rsn1rox, rsm1rox, vrn1rox, vrm1rox, rsn2rox, rsm2rox, vrn2rox, &
               vrm2rox, rsn3rox, rsm3rox, vrn3rox, vrm3rox, vncnrox, vasnrox, vscdrox, vgsprox, &
               sncnrox, ssunrox, scndrox, sgsprox, defxrox, defnrox, acasrox, acoarox, acbcrox, &
               acssrox, acmdrox, ntrox, n20rox, n50rox, n100rox, n200rox, &
               wtrox, w20rox, w50rox, w100rox, w200rox, &
               ccnrox, ccnerox, cc02rox, cc04rox, cc08rox, cc16rox, rcrirox, supsrox, &
               voaerox, vbcerox, vaserox, vmderox, vsserox, voawrox, vbcwrox, vaswrox, &
               vmdwrox, vsswrox, voadrox, vbcdrox, vasdrox, vmddrox, vssdrox, voagrox, &
               vbcgrox, vasgrox, vmdgrox, vssgrox, vasirox, vas1rox, vas2rox, vas3rox, &
               henrrox, o3frox, h2o2frox, wparrox, vccnrox, vcnerox, dmacrox, dmcorox, &
               dnacrox, dncorox, duwdrox, dustrox, duthrox, fallrox, fa10rox, fa2rox,  &
               fa1rox ,usmkrox, defarox, defcrox, &
               sicn_crt, phys_diag%xtradust, leva, ilga, mynode)

  if (phys_diag%xtrapla1) then
     pa%vncnrow    = pa%vncnrow   +   vncnrox * saverad
     pa%vasnrow    = pa%vasnrow   +   vasnrox * saverad
     pa%vscdrow    = pa%vscdrow   +   vscdrox * saverad
     pa%vgsprow    = pa%vgsprow   +   vgsprox * saverad
     pa%sncnrow    = sncnrox
     pa%ssunrow    = pa%ssunrow   +   ssunrox * saverad
     pa%scndrow    = scndrox
     pa%sgsprow    = sgsprox
     pa%acasrow    = pa%acasrow   +   acasrox * saverad
     pa%acoarow    = pa%acoarow   +   acoarox * saverad
     pa%acbcrow    = pa%acbcrow   +   acbcrox * saverad
     pa%acssrow    = pa%acssrow   +   acssrox * saverad
     pa%acmdrow    = pa%acmdrow   +   acmdrox * saverad
     pa%ntrow      = pa%ntrow     +     ntrox * saverad
     pa%n20row     = pa%n20row    +    n20rox * saverad
     pa%n50row     = pa%n50row    +    n50rox * saverad
     pa%n100row    = pa%n100row   +   n100rox * saverad
     pa%n200row    = pa%n200row   +   n200rox * saverad
     pa%wtrow      = pa%wtrow     +     wtrox * saverad
     pa%w20row     = pa%w20row    +    w20rox * saverad
     pa%w50row     = pa%w50row    +    w50rox * saverad
     pa%w100row    = pa%w100row   +   w100rox * saverad
     pa%w200row    = pa%w200row   +   w200rox * saverad
     pa%ccnrow     = ccnrox
     pa%ccnerow    = ccnerox
     pa%cc02row    = pa%cc02row   +   cc02rox * saverad
     pa%cc04row    = pa%cc04row   +   cc04rox * saverad
     pa%cc08row    = pa%cc08row   +   cc08rox * saverad
     pa%cc16row    = pa%cc16row   +   cc16rox * saverad
     pa%rcrirow    = rcrirox
     pa%supsrow    = supsrox
     pa%voaerow    = pa%voaerow   +   voaerox * saverad
     pa%vbcerow    = pa%vbcerow   +   vbcerox * saverad
     pa%vaserow    = pa%vaserow   +   vaserox * saverad
     pa%vmderow    = pa%vmderow   +   vmderox * saverad
     pa%vsserow    = pa%vsserow   +   vsserox * saverad
     pa%voawrow    = pa%voawrow   +   voawrox * saverad
     pa%vbcwrow    = pa%vbcwrow   +   vbcwrox * saverad
     pa%vaswrow    = pa%vaswrow   +   vaswrox * saverad
     pa%vmdwrow    = pa%vmdwrow   +   vmdwrox * saverad
     pa%vsswrow    = pa%vsswrow   +   vsswrox * saverad
     pa%voadrow    = pa%voadrow   +   voadrox * saverad
     pa%vbcdrow    = pa%vbcdrow   +   vbcdrox * saverad
     pa%vasdrow    = pa%vasdrow   +   vasdrox * saverad
     pa%vmddrow    = pa%vmddrow   +   vmddrox * saverad
     pa%vssdrow    = pa%vssdrow   +   vssdrox * saverad
     pa%voagrow    = pa%voagrow   +   voagrox * saverad
     pa%vbcgrow    = pa%vbcgrow   +   vbcgrox * saverad
     pa%vasgrow    = pa%vasgrow   +   vasgrox * saverad
     pa%vmdgrow    = pa%vmdgrow   +   vmdgrox * saverad
     pa%vssgrow    = pa%vssgrow   +   vssgrox * saverad
     pa%vasirow    = pa%vasirow   +   vasirox * saverad
     pa%vas1row    = pa%vas1row   +   vas1rox * saverad
     pa%vas2row    = pa%vas2row   +   vas2rox * saverad
     pa%vas3row    = pa%vas3row   +   vas3rox * saverad
     pa%henrrow    = henrrox
     pa%o3frrow    = o3frox
     pa%h2o2frrow  = h2o2frox
     pa%wparrow    = wparrox
     pa%vccnrow    = vccnrox
     pa%vcnerow    = vcnerox
  end if
  if (phys_diag%xtrapla2) then
     pa%cornrow = pa%cornrow + cornrox * saverad
     pa%cormrow = pa%cormrow + cormrox * saverad
     pa%rsn1row = pa%rsn1row + rsn1rox * saverad
     pa%rsm1row = pa%rsm1row + rsm1rox * saverad
     pa%vrn1row = pa%vrn1row + vrn1rox * saverad
     pa%vrm1row = pa%vrm1row + vrm1rox * saverad
     pa%rsn2row = pa%rsn2row + rsn2rox * saverad
     pa%rsm2row = pa%rsm2row + rsm2rox * saverad
     pa%vrn2row = pa%vrn2row + vrn2rox * saverad
     pa%vrm2row = pa%vrm2row + vrm2rox * saverad
     pa%rsn3row = pa%rsn3row + rsn3rox * saverad
     pa%rsm3row = pa%rsm3row + rsm3rox * saverad
     pa%vrn3row = pa%vrn3row + vrn3rox * saverad
     pa%vrm3row = pa%vrm3row + vrm3rox * saverad
  end if

  if (phys_diag%xtradust) then
     pa%dmacrow = pa%dmacrow + dmacrox * saverad
     pa%dmcorow = pa%dmcorow + dmcorox * saverad
     pa%dnacrow = pa%dnacrow + dnacrox * saverad
     pa%dncorow = pa%dncorow + dncorox * saverad
     pa%defxrow = pa%defxrow + defxrox * saverad
     pa%defnrow = pa%defnrow + defnrox * saverad

     pa%duwdrow = pa%duwdrow + duwdrox * saverad
     pa%dustrow = pa%dustrow + dustrox * saverad
     pa%duthrow = pa%duthrow + duthrox * saverad
     pa%fallrow = pa%fallrow + fallrox * saverad
     pa%fa10row = pa%fa10row + fa10rox * saverad
     pa%fa2row  = pa%fa2row  +  fa2rox * saverad
     pa%fa1row  = pa%fa1row  +  fa1rox * saverad
     pa%usmkrow = pa%usmkrow + usmkrox * saverad
     pa%defarow = pa%defarow + defarox * saverad
     pa%defcrow = pa%defcrow + defcrox * saverad
  end if
!
!     * diagnostic calculations for aerosol optical and other
!     * properties.
!
  rtstep = .true. !(.not. (lcsw .or. lclw))
  radfrc = (phys_diag%radforce .and. rtstep)

  ! * pamdiag calculations for full vertical domain.
  leva = ilev
  call pamdiag(xrow, ilg, ntrac, iaindt, il1, il2, ilev, leva, ilga, dp, throw, rhc, ph, &
               pa%cldtrol, pa%cszrol, &
               pa%ssldrow, pa%ressrow, pa%vessrow, pa%dsldrow, &
               pa%redsrow, pa%vedsrow, pa%bcldrow, pa%rebcrow, &
               pa%vebcrow, pa%ocldrow, pa%reocrow, pa%veocrow, &
               pa%amldrow, pa%reamrow, pa%veamrow, pa%fr1row,  &
               pa%fr2row,  pa%sulirow, pa%rsuirow, pa%vsuirow, &
               pa%f1surow, pa%f2surow, pa%bclirow, pa%rbcirow, &
               pa%vbcirow, pa%f1bcrow, pa%f2bcrow, pa%oclirow, &
               pa%rocirow, pa%vocirow, pa%f1ocrow, pa%f2ocrow, &
               sdvlrox, sdnurox, sdmarox, sdacrox, sdcorox, sssnrox, smdnrox, sianrox, &
               sssmrox, smdmrox, sewmrox, ssumrox, socmrox, sbcmrox, siwmrox, tnssrox, &
               tnmdrox, tniarox, tmssrox, tmmdrox, tmocrox, tmbcrox, tmsprox, snssrox, &
               snmdrox, sniarox, smssrox, smmdrox, smocrox, smbcrox, smsprox, siwhrox, &
               sewhrox, pm25rox, pm10rox, dm25rox, dm10rox, &
               rtstep, radfrc)

  if (phys_diag%xtrapla1) then
     pa%pm25row = pa%pm25row + pm25rox * saverad
     pa%pm10row = pa%pm10row + pm10rox * saverad
     pa%dm25row = pa%dm25row + dm25rox * saverad
     pa%dm10row = pa%dm10row + dm10rox * saverad
  end if

  if (phys_diag%xtrapla2) then
     pa%sdnurow = pa%sdnurow + sdnurox * saverad
     pa%sdmarow = pa%sdmarow + sdmarox * saverad
     pa%sdacrow = pa%sdacrow + sdacrox * saverad
     pa%sdcorow = pa%sdcorow + sdcorox * saverad
     pa%sssnrow = pa%sssnrow + sssnrox * saverad
     pa%smdnrow = pa%smdnrow + smdnrox * saverad
     pa%sianrow = pa%sianrow + sianrox * saverad
     pa%sssmrow = pa%sssmrow + sssmrox * saverad
     pa%smdmrow = pa%smdmrow + smdmrox * saverad
     pa%sewmrow = pa%sewmrow + sewmrox * saverad
     pa%ssumrow = pa%ssumrow + ssumrox * saverad
     pa%socmrow = pa%socmrow + socmrox * saverad
     pa%sbcmrow = pa%sbcmrow + sbcmrox * saverad
     pa%siwmrow = pa%siwmrow + siwmrox * saverad

     pa%sdvlrow = sdvlrox

     pa%tnssrow = pa%tnssrow + tnssrox * saverad
     pa%tnmdrow = pa%tnmdrow + tnmdrox * saverad
     pa%tniarow = pa%tniarow + tniarox * saverad
     pa%tmssrow = pa%tmssrow + tmssrox * saverad
     pa%tmmdrow = pa%tmmdrow + tmmdrox * saverad
     pa%tmocrow = pa%tmocrow + tmocrox * saverad
     pa%tmbcrow = pa%tmbcrow + tmbcrox * saverad
     pa%tmsprow = pa%tmsprow + tmsprox * saverad
     pa%snssrow = pa%snssrow + snssrox * saverad
     pa%snmdrow = pa%snmdrow + snmdrox * saverad
     pa%sniarow = pa%sniarow + sniarox * saverad
     pa%smssrow = pa%smssrow + smssrox * saverad
     pa%smmdrow = pa%smmdrow + smmdrox * saverad
     pa%smocrow = pa%smocrow + smocrox * saverad
     pa%smbcrow = pa%smbcrow + smbcrox * saverad
     pa%smsprow = pa%smsprow + smsprox * saverad
     pa%siwhrow = pa%siwhrow + siwhrox * saverad
     pa%sewhrow = pa%sewhrow + sewhrox * saverad
  end if

  return
  end subroutine pam_driver

 end module pam_driver_mod
