!> \file pam_driver.F90
!> \brief CanAM interface to the PLA/PAM aerosol scheme.
!!
!! @author Routine author name(s)
!
 module pam_driver_mod

 implicit none

 public :: pam_driver

 contains
 subroutine pam_driver(pa, xrow, throw, qrow, hrow, pressg, rhc,            &
                       cdml, cdmnl, fc, fg, fcs, fgs, fwatrow, fcanrow,     &
                       zspd, zspdso, zh, zf, ph, pf, dp,                    &
                       qtn, hmn, depbrol, wg, wsub, zmratep, zmlwc, zfsnow, &
                       zfrain, zclf, clrfr, clrfs, zfevap, zfsubl, fluxmas, &
                       atau, sgpp, ogpp, docem1, docem2, docem3, docem4,    &
                       dbcem1, dbcem2, dbcem3, dbcem4, dsuem1, dsuem2,      &
                       dsuem3, dsuem4, o3phs, hno3phs, nh3phs, nh4phs,      &
                       il1, il2, ilg, kount, dtadv, saverad)
!
  use agcm_types_mod,   only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use agcm_types_mod,   only: phys_diag
  use mpi_info_mod,     only: mynode
  use psizes_19,        only: ilev, klev, ntrac, ican, im
  use phys_consts,      only: grav, rgas, sbc
  use tracers_info_mod, only: modl_tracers, iso2, ihpo, igs6, igsp, ihno3, inh3, ntracp, iaindt
  use radcons_mod,      only: co2_ppm
  use compar,           only: isaintt, isdiag, isdust, isdnum
  use sdparm,           only: isaint, kints
  use duparm,           only: nbins

  use pamdiag_mod,      only: pamdiag
  use pamdriv_mod,      only: pamdriv
  implicit none

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  real,    intent(in) :: dtadv   !< Advective timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: saverad !<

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
  real, intent(in),   dimension(ilg)        :: zspdso !<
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
  real, intent(in),   dimension(ilg,nbins)  :: fluxmas !< size-resolved dust flux \f$[g/cm2/s]\f$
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

  real :: savepam

  real,   dimension(ilg)   :: zfsh !< height of surface (bottom of atmosphere) (m)
  real,   dimension(ntrac) :: tmin !< Minimum tracers concentration \f$[s]\f$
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
  real, dimension(ilg,ilev) :: acno3rox
  real, dimension(ilg,ilev) :: acnh4rox
  real, dimension(ilg,ilev,kints) :: acsltrox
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
  real, dimension(ilg)        :: defarox
  real, dimension(ilg)        :: defcrox
  real, dimension(ilg)        :: defzrox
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
  real, dimension(ilg,ilev)        :: mr25rox
  real, dimension(ilg,ilev)        :: mr10rox
  real, dimension(ilg,ilev)        :: dr25rox
  real, dimension(ilg,ilev)        :: dr10rox
  real, dimension(ilg,ilev)        :: pm25rox
  real, dimension(ilg,ilev)        :: pm10rox
  real, dimension(ilg,ilev)        :: dm25rox
  real, dimension(ilg,ilev)        :: dm10rox
  real, dimension(ilg,ilev,3)      :: xfrcrox

  !TODO: Needs to be passed in
  real, dimension(ilg,ilev,isaintt) :: ghhso4phs !< pla internal array
  real, dimension(ilg,ilev,isaintt) :: gh2so4phs !< pla internal array
  real, dimension(ilg,ilev,isaintt) :: ghno3phs !< pla internal array
  real, dimension(ilg,ilev,isaintt) :: gnh4no3phs !< pla internal array
  ghhso4phs   = 0.0
  gh2so4phs = 0.0
  ghno3phs   = 0.0
  gnh4no3phs = 0.0
  !**
  !
  zfsh(il1:il2) = 0.
  leva = phys_options%pam_levels
  ilga = il2 - il1 + 1
  tmin(:) = modl_tracers(:) % tmin
  savepam = saverad * real(phys_options%pam_step_factor)

  call pamdriv(pa%oednrow, pa%oercrow, pa%oidnrow, pa%oircrow, &
               pa%svvbrow, pa%svmbrow, pa%svcbrow, &
               pa%devbrow, pa%dembrow, pa%decbrow, &
               pa%divbrow, pa%dimbrow, pa%dicbrow, &
               pa%revbrow, pa%rembrow, pa%recbrow, &
               pa%rivbrow, pa%rimbrow, pa%ricbrow, &
               xrow, pa%sfrcrol, iaindt, ilg, ntrac, &
               il1, il2, iso2, ihpo, igs6, igsp, ihno3, inh3, ntracp, &
               ilev, klev, ican, zh, zf, ph, pf, dp, throw, qrow, &
               qtn, hmn, rhc, hrow, wg, wsub, zmratep, zmlwc, zfsnow, &
               zfrain, zclf, clrfr, clrfs, zfevap, zfsubl, &
               pa%pbltrow, fcs, fgs, fc, fg, zspd, zspdso, cdml, cdmnl, &
               pa%flndrow, fwatrow, fcanrow, atau, zfsh, pressg, &
               sgpp, ogpp, docem1, docem2, docem3, docem4, dbcem1, dbcem2, dbcem3, dbcem4, &
               dsuem1, dsuem2, dsuem3, dsuem4, o3phs, hno3phs, nh3phs, nh4phs, dtadv, &
               ghhso4phs, gh2so4phs, ghno3phs, gnh4no3phs, &
               co2_ppm, kount, tmin, pa%zcdnrow, pa%bcicrow, depbrol, fluxmas, &
               cornrox, cormrox, rsn1rox, rsm1rox, vrn1rox, vrm1rox, rsn2rox, rsm2rox, vrn2rox, &
               vrm2rox, rsn3rox, rsm3rox, vrn3rox, vrm3rox, vncnrox, vasnrox, vscdrox, vgsprox, &
               sncnrox, ssunrox, scndrox, sgsprox, defxrox, defnrox, acasrox, acoarox, acbcrox, &
               acssrox, acmdrox, acno3rox, acnh4rox, acsltrox, ntrox, n20rox, n50rox, n100rox, &
               n200rox, wtrox, w20rox, w50rox, w100rox, w200rox, &
               ccnrox, ccnerox, cc02rox, cc04rox, cc08rox, cc16rox, rcrirox, supsrox, &
               voaerox, vbcerox, vaserox, vmderox, vsserox, voawrox, vbcwrox, vaswrox, &
               vmdwrox, vsswrox, voadrox, vbcdrox, vasdrox, vmddrox, vssdrox, voagrox, &
               vbcgrox, vasgrox, vmdgrox, vssgrox, vasirox, vas1rox, vas2rox, vas3rox, &
               henrrox, o3frox, h2o2frox, wparrox, vccnrox, vcnerox, dmacrox, dmcorox, &
               dnacrox, dncorox, defarox, defcrox, defzrox, &
               phys_diag%xtradust, phys_options%pam_knitrate, leva, ilga, mynode)

  if (phys_diag%xtrapla1) then
     pa%vncnrow(il1:il2)    = pa%vncnrow(il1:il2)   +   vncnrox(il1:il2) * savepam
     pa%vasnrow(il1:il2)    = pa%vasnrow(il1:il2)   +   vasnrox(il1:il2) * savepam
     pa%vscdrow(il1:il2)    = pa%vscdrow(il1:il2)   +   vscdrox(il1:il2) * savepam
     pa%vgsprow(il1:il2)    = pa%vgsprow(il1:il2)   +   vgsprox(il1:il2) * savepam
     pa%sncnrow(il1:il2, 1:ilev) = sncnrox(il1:il2, 1:ilev)
     pa%ssunrow(il1:il2, 1:ilev) = pa%ssunrow(il1:il2, 1:ilev)   +   ssunrox(il1:il2, 1:ilev) * savepam
     pa%scndrow(il1:il2, 1:ilev) = scndrox(il1:il2, 1:ilev)
     pa%sgsprow(il1:il2, 1:ilev) = sgsprox(il1:il2, 1:ilev)
     pa%acasrow(il1:il2, 1:ilev) = pa%acasrow(il1:il2, 1:ilev)   +   acasrox(il1:il2, 1:ilev) * savepam
     pa%acoarow(il1:il2, 1:ilev) = pa%acoarow(il1:il2, 1:ilev)   +   acoarox(il1:il2, 1:ilev) * savepam
     pa%acbcrow(il1:il2, 1:ilev) = pa%acbcrow(il1:il2, 1:ilev)   +   acbcrox(il1:il2, 1:ilev) * savepam
     pa%acssrow(il1:il2, 1:ilev) = pa%acssrow(il1:il2, 1:ilev)   +   acssrox(il1:il2, 1:ilev) * savepam
     pa%acmdrow(il1:il2, 1:ilev) = pa%acmdrow(il1:il2, 1:ilev)   +   acmdrox(il1:il2, 1:ilev) * savepam
     if (phys_options%pam_knitrate) then
        pa%acno3row(il1:il2, 1:ilev) = pa%acno3row(il1:il2, 1:ilev) +   acno3rox(il1:il2, 1:ilev) * savepam
        pa%acnh4row(il1:il2, 1:ilev) = pa%acnh4row(il1:il2, 1:ilev) +   acnh4rox(il1:il2, 1:ilev) * savepam
        pa%acsltrow(il1:il2, 1:ilev, :) = pa%acsltrow(il1:il2, 1:ilev, :) + acsltrox(il1:il2, 1:ilev, :) * savepam
     end if
     pa%ntrow  (il1:il2, 1:ilev) = pa%ntrow  (il1:il2, 1:ilev)   +     ntrox(il1:il2, 1:ilev) * savepam
     pa%n20row (il1:il2, 1:ilev) = pa%n20row (il1:il2, 1:ilev)   +    n20rox(il1:il2, 1:ilev) * savepam
     pa%n50row (il1:il2, 1:ilev) = pa%n50row (il1:il2, 1:ilev)   +    n50rox(il1:il2, 1:ilev) * savepam
     pa%n100row(il1:il2, 1:ilev) = pa%n100row(il1:il2, 1:ilev)   +   n100rox(il1:il2, 1:ilev) * savepam
     pa%n200row(il1:il2, 1:ilev) = pa%n200row(il1:il2, 1:ilev)   +   n200rox(il1:il2, 1:ilev) * savepam
     pa%wtrow  (il1:il2, 1:ilev) = pa%wtrow  (il1:il2, 1:ilev)   +     wtrox(il1:il2, 1:ilev) * savepam
     pa%w20row (il1:il2, 1:ilev) = pa%w20row (il1:il2, 1:ilev)   +    w20rox(il1:il2, 1:ilev) * savepam
     pa%w50row (il1:il2, 1:ilev) = pa%w50row (il1:il2, 1:ilev)   +    w50rox(il1:il2, 1:ilev) * savepam
     pa%w100row(il1:il2, 1:ilev) = pa%w100row(il1:il2, 1:ilev)   +   w100rox(il1:il2, 1:ilev) * savepam
     pa%w200row(il1:il2, 1:ilev) = pa%w200row(il1:il2, 1:ilev)   +   w200rox(il1:il2, 1:ilev) * savepam
     pa%ccnrow (il1:il2, 1:ilev) = ccnrox    (il1:il2, 1:ilev)
     pa%ccnerow(il1:il2, 1:ilev) = ccnerox   (il1:il2, 1:ilev)
     pa%cc02row(il1:il2, 1:ilev) = pa%cc02row(il1:il2, 1:ilev)   +   cc02rox(il1:il2, 1:ilev) * savepam
     pa%cc04row(il1:il2, 1:ilev) = pa%cc04row(il1:il2, 1:ilev)   +   cc04rox(il1:il2, 1:ilev) * savepam
     pa%cc08row(il1:il2, 1:ilev) = pa%cc08row(il1:il2, 1:ilev)   +   cc08rox(il1:il2, 1:ilev) * savepam
     pa%cc16row(il1:il2, 1:ilev) = pa%cc16row(il1:il2, 1:ilev)   +   cc16rox(il1:il2, 1:ilev) * savepam
     pa%rcrirow(il1:il2, 1:ilev) = rcrirox   (il1:il2, 1:ilev)
     pa%supsrow(il1:il2, 1:ilev) = supsrox   (il1:il2, 1:ilev)
     pa%voaerow(il1:il2)    = pa%voaerow(il1:il2)   +   voaerox(il1:il2) * savepam
     pa%vbcerow(il1:il2)    = pa%vbcerow(il1:il2)   +   vbcerox(il1:il2) * savepam
     pa%vaserow(il1:il2)    = pa%vaserow(il1:il2)   +   vaserox(il1:il2) * savepam
     pa%vmderow(il1:il2)    = pa%vmderow(il1:il2)   +   vmderox(il1:il2) * savepam
     pa%vsserow(il1:il2)    = pa%vsserow(il1:il2)   +   vsserox(il1:il2) * savepam
     pa%voawrow(il1:il2)    = pa%voawrow(il1:il2)   +   voawrox(il1:il2) * savepam
     pa%vbcwrow(il1:il2)    = pa%vbcwrow(il1:il2)   +   vbcwrox(il1:il2) * savepam
     pa%vaswrow(il1:il2)    = pa%vaswrow(il1:il2)   +   vaswrox(il1:il2) * savepam
     pa%vmdwrow(il1:il2)    = pa%vmdwrow(il1:il2)   +   vmdwrox(il1:il2) * savepam
     pa%vsswrow(il1:il2)    = pa%vsswrow(il1:il2)   +   vsswrox(il1:il2) * savepam
     pa%voadrow(il1:il2)    = pa%voadrow(il1:il2)   +   voadrox(il1:il2) * savepam
     pa%vbcdrow(il1:il2)    = pa%vbcdrow(il1:il2)   +   vbcdrox(il1:il2) * savepam
     pa%vasdrow(il1:il2)    = pa%vasdrow(il1:il2)   +   vasdrox(il1:il2) * savepam
     pa%vmddrow(il1:il2)    = pa%vmddrow(il1:il2)   +   vmddrox(il1:il2) * savepam
     pa%vssdrow(il1:il2)    = pa%vssdrow(il1:il2)   +   vssdrox(il1:il2) * savepam
     pa%voagrow(il1:il2)    = pa%voagrow(il1:il2)   +   voagrox(il1:il2) * savepam
     pa%vbcgrow(il1:il2)    = pa%vbcgrow(il1:il2)   +   vbcgrox(il1:il2) * savepam
     pa%vasgrow(il1:il2)    = pa%vasgrow(il1:il2)   +   vasgrox(il1:il2) * savepam
     pa%vmdgrow(il1:il2)    = pa%vmdgrow(il1:il2)   +   vmdgrox(il1:il2) * savepam
     pa%vssgrow(il1:il2)    = pa%vssgrow(il1:il2)   +   vssgrox(il1:il2) * savepam
     pa%vasirow(il1:il2)    = pa%vasirow(il1:il2)   +   vasirox(il1:il2) * savepam
     pa%vas1row(il1:il2)    = pa%vas1row(il1:il2)   +   vas1rox(il1:il2) * savepam
     pa%vas2row(il1:il2)    = pa%vas2row(il1:il2)   +   vas2rox(il1:il2) * savepam
     pa%vas3row(il1:il2)    = pa%vas3row(il1:il2)   +   vas3rox(il1:il2) * savepam
     pa%henrrow(il1:il2, 1:ilev) = henrrox(il1:il2, 1:ilev)
     pa%o3frrow(il1:il2, 1:ilev) = o3frox (il1:il2, 1:ilev)
     pa%h2o2frrow(il1:il2, 1:ilev)  = h2o2frox(il1:il2, 1:ilev)
     pa%wparrow(il1:il2, 1:ilev) = wparrox(il1:il2, 1:ilev)
     pa%vccnrow(il1:il2)    = vccnrox(il1:il2)
     pa%vcnerow(il1:il2)    = vcnerox(il1:il2)
  end if
  if (phys_diag%xtrapla2) then
     pa%cornrow(il1:il2, 1:ilev) = pa%cornrow(il1:il2, 1:ilev) + cornrox(il1:il2, 1:ilev) * savepam
     pa%cormrow(il1:il2, 1:ilev) = pa%cormrow(il1:il2, 1:ilev) + cormrox(il1:il2, 1:ilev) * savepam
     pa%rsn1row(il1:il2, 1:ilev) = pa%rsn1row(il1:il2, 1:ilev) + rsn1rox(il1:il2, 1:ilev) * savepam
     pa%rsm1row(il1:il2, 1:ilev) = pa%rsm1row(il1:il2, 1:ilev) + rsm1rox(il1:il2, 1:ilev) * savepam
     pa%rsn2row(il1:il2, 1:ilev) = pa%rsn2row(il1:il2, 1:ilev) + rsn2rox(il1:il2, 1:ilev) * savepam
     pa%rsm2row(il1:il2, 1:ilev) = pa%rsm2row(il1:il2, 1:ilev) + rsm2rox(il1:il2, 1:ilev) * savepam
     pa%rsn3row(il1:il2, 1:ilev) = pa%rsn3row(il1:il2, 1:ilev) + rsn3rox(il1:il2, 1:ilev) * savepam
     pa%rsm3row(il1:il2, 1:ilev) = pa%rsm3row(il1:il2, 1:ilev) + rsm3rox(il1:il2, 1:ilev) * savepam
     pa%vrn1row(il1:il2)    = pa%vrn1row(il1:il2)    + vrn1rox(il1:il2) * savepam
     pa%vrm1row(il1:il2)    = pa%vrm1row(il1:il2)    + vrm1rox(il1:il2) * savepam
     pa%vrn2row(il1:il2)    = pa%vrn2row(il1:il2)    + vrn2rox(il1:il2) * savepam
     pa%vrm2row(il1:il2)    = pa%vrm2row(il1:il2)    + vrm2rox(il1:il2) * savepam
     pa%vrn3row(il1:il2)    = pa%vrn3row(il1:il2)    + vrn3rox(il1:il2) * savepam
     pa%vrm3row(il1:il2)    = pa%vrm3row(il1:il2)    + vrm3rox(il1:il2) * savepam
  end if

  if (phys_diag%xtradust) then
     pa%dmacrow(il1:il2, :) = pa%dmacrow(il1:il2, :) + dmacrox(il1:il2, :) * savepam
     pa%dmcorow(il1:il2, :) = pa%dmcorow(il1:il2, :) + dmcorox(il1:il2, :) * savepam
     pa%dnacrow(il1:il2, :) = pa%dnacrow(il1:il2, :) + dnacrox(il1:il2, :) * savepam
     pa%dncorow(il1:il2, :) = pa%dncorow(il1:il2, :) + dncorox(il1:il2, :) * savepam
     pa%defxrow(il1:il2, :) = pa%defxrow(il1:il2, :) + defxrox(il1:il2, :) * savepam
     pa%defnrow(il1:il2, :) = pa%defnrow(il1:il2, :) + defnrox(il1:il2, :) * savepam
     pa%defarow(il1:il2)    = pa%defarow(il1:il2) + defarox(il1:il2) * savepam
     pa%defcrow(il1:il2)    = pa%defcrow(il1:il2) + defcrox(il1:il2) * savepam
     pa%defzrow(il1:il2)    = pa%defzrow(il1:il2) + defzrox(il1:il2) * savepam
  end if
!
!     * diagnostic calculations for aerosol optical and other
!     * properties.
!
  rtstep = .true. !(.not. (lcsw .or. lclw))
  radfrc = (phys_diag%radforce .and. rtstep)

  ! * pamdiag calculations for full vertical domain.
  leva = ilev
  call pamdiag(xrow, ilg, ntrac, iaindt, il1, il2, ilev, klev, leva, ilga, &
               dp, throw, rhc, ph, pa%cldtrol, pa%cszrol, &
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
               snmdrox, sniarox, smssrox, smmdrox, smocrox, smbcrox, smsprox, siwhrox, sewhrox, &
               mr25rox, mr10rox, dr25rox, dr10rox, pm25rox, pm10rox, dm25rox, dm10rox, &
               xfrcrox, dtadv, rtstep, radfrc)

  if (phys_diag%xtrapla1) then
     ! wet PM mass mixing ratios
     pa%mr25row(il1:il2, 1:ilev) = pa%mr25row(il1:il2, 1:ilev) + mr25rox(il1:il2, 1:ilev) * savepam
     pa%mr10row(il1:il2, 1:ilev) = pa%mr10row(il1:il2, 1:ilev) + mr10rox(il1:il2, 1:ilev) * savepam
     ! dry PM mass mixing ratios
     pa%dr25row(il1:il2, 1:ilev) = pa%dr25row(il1:il2, 1:ilev) + dr25rox(il1:il2, 1:ilev) * savepam
     pa%dr10row(il1:il2, 1:ilev) = pa%dr10row(il1:il2, 1:ilev) + dr10rox(il1:il2, 1:ilev) * savepam
     ! wet PM mass concentrations
     pa%pm25row(il1:il2, 1:ilev) = pa%pm25row(il1:il2, 1:ilev) + pm25rox(il1:il2, 1:ilev) * savepam
     pa%pm10row(il1:il2, 1:ilev) = pa%pm10row(il1:il2, 1:ilev) + pm10rox(il1:il2, 1:ilev) * savepam
     ! dry PM mass concentrations
     pa%dm25row(il1:il2, 1:ilev) = pa%dm25row(il1:il2, 1:ilev) + dm25rox(il1:il2, 1:ilev) * savepam
     pa%dm10row(il1:il2, 1:ilev) = pa%dm10row(il1:il2, 1:ilev) + dm10rox(il1:il2, 1:ilev) * savepam
     if (isaint >= 3) then
        pa%xfrcrow(il1:il2, 1:ilev, :) = pa%xfrcrow(il1:il2, 1:ilev, :) + xfrcrox(il1:il2, 1:ilev, :) * savepam
     end if
  end if

  if (phys_diag%xtrapla2) then
     pa%sdnurow(il1:il2, 1:ilev, :) = pa%sdnurow(il1:il2, 1:ilev, :) + sdnurox(il1:il2, 1:ilev, :) * savepam
     pa%sdmarow(il1:il2, 1:ilev, :) = pa%sdmarow(il1:il2, 1:ilev, :) + sdmarox(il1:il2, 1:ilev, :) * savepam
     pa%sdacrow(il1:il2, 1:ilev, :) = pa%sdacrow(il1:il2, 1:ilev, :) + sdacrox(il1:il2, 1:ilev, :) * savepam
     pa%sdcorow(il1:il2, 1:ilev, :) = pa%sdcorow(il1:il2, 1:ilev, :) + sdcorox(il1:il2, 1:ilev, :) * savepam
     pa%sssnrow(il1:il2, 1:ilev, :) = pa%sssnrow(il1:il2, 1:ilev, :) + sssnrox(il1:il2, 1:ilev, :) * savepam
     pa%smdnrow(il1:il2, 1:ilev, :) = pa%smdnrow(il1:il2, 1:ilev, :) + smdnrox(il1:il2, 1:ilev, :) * savepam
     pa%sianrow(il1:il2, 1:ilev, :) = pa%sianrow(il1:il2, 1:ilev, :) + sianrox(il1:il2, 1:ilev, :) * savepam
     pa%sssmrow(il1:il2, 1:ilev, :) = pa%sssmrow(il1:il2, 1:ilev, :) + sssmrox(il1:il2, 1:ilev, :) * savepam
     pa%smdmrow(il1:il2, 1:ilev, :) = pa%smdmrow(il1:il2, 1:ilev, :) + smdmrox(il1:il2, 1:ilev, :) * savepam
     pa%sewmrow(il1:il2, 1:ilev, :) = pa%sewmrow(il1:il2, 1:ilev, :) + sewmrox(il1:il2, 1:ilev, :) * savepam
     pa%ssumrow(il1:il2, 1:ilev, :) = pa%ssumrow(il1:il2, 1:ilev, :) + ssumrox(il1:il2, 1:ilev, :) * savepam
     pa%socmrow(il1:il2, 1:ilev, :) = pa%socmrow(il1:il2, 1:ilev, :) + socmrox(il1:il2, 1:ilev, :) * savepam
     pa%sbcmrow(il1:il2, 1:ilev, :) = pa%sbcmrow(il1:il2, 1:ilev, :) + sbcmrox(il1:il2, 1:ilev, :) * savepam
     pa%siwmrow(il1:il2, 1:ilev, :) = pa%siwmrow(il1:il2, 1:ilev, :) + siwmrox(il1:il2, 1:ilev, :) * savepam

     pa%sdvlrow(il1:il2, :) = sdvlrox(il1:il2, :)

     pa%tnssrow(il1:il2)    = pa%tnssrow(il1:il2) + tnssrox(il1:il2) * savepam
     pa%tnmdrow(il1:il2)    = pa%tnmdrow(il1:il2) + tnmdrox(il1:il2) * savepam
     pa%tniarow(il1:il2)    = pa%tniarow(il1:il2) + tniarox(il1:il2) * savepam
     pa%tmssrow(il1:il2)    = pa%tmssrow(il1:il2) + tmssrox(il1:il2) * savepam
     pa%tmmdrow(il1:il2)    = pa%tmmdrow(il1:il2) + tmmdrox(il1:il2) * savepam
     pa%tmocrow(il1:il2)    = pa%tmocrow(il1:il2) + tmocrox(il1:il2) * savepam
     pa%tmbcrow(il1:il2)    = pa%tmbcrow(il1:il2) + tmbcrox(il1:il2) * savepam
     pa%tmsprow(il1:il2)    = pa%tmsprow(il1:il2) + tmsprox(il1:il2) * savepam
     pa%snssrow(il1:il2, :) = pa%snssrow(il1:il2, :) + snssrox(il1:il2, :) * savepam
     pa%snmdrow(il1:il2, :) = pa%snmdrow(il1:il2, :) + snmdrox(il1:il2, :) * savepam
     pa%sniarow(il1:il2, :) = pa%sniarow(il1:il2, :) + sniarox(il1:il2, :) * savepam
     pa%smssrow(il1:il2, :) = pa%smssrow(il1:il2, :) + smssrox(il1:il2, :) * savepam
     pa%smmdrow(il1:il2, :) = pa%smmdrow(il1:il2, :) + smmdrox(il1:il2, :) * savepam
     pa%smocrow(il1:il2, :) = pa%smocrow(il1:il2, :) + smocrox(il1:il2, :) * savepam
     pa%smbcrow(il1:il2, :) = pa%smbcrow(il1:il2, :) + smbcrox(il1:il2, :) * savepam
     pa%smsprow(il1:il2, :) = pa%smsprow(il1:il2, :) + smsprox(il1:il2, :) * savepam
     pa%siwhrow(il1:il2, :) = pa%siwhrow(il1:il2, :) + siwhrox(il1:il2, :) * savepam
     pa%sewhrow(il1:il2, :) = pa%sewhrow(il1:il2, :) + sewhrox(il1:il2, :) * savepam
  end if

  return
  end subroutine pam_driver

 end module pam_driver_mod
