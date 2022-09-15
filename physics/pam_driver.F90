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
  use psizes_19,        only: ilev, ntrac, ican, im
  use phys_consts,      only: grav, rgas, sbc
  use tracers_info_mod, only: modl_tracers, iso2, ihpo, igs6, igsp, ntracp, iaindt
  use radcons_mod,      only: co2_ppm
  implicit none

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  real,    intent(in) :: dtadv   !< Advective timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: saverad !<
  real,    intent(in) :: sicn_crt !<

  type(phys_arrays_type), intent(inout)    :: pa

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


  integer :: iradforce
  integer :: isvdust
  integer :: leva
  !     * processor ID
  integer*4 :: mynode

  real,   dimension(ilg)   :: zfsh !< height of surface (bottom of atmosphere) (m)
  real,   dimension(ntrac) :: tmin !< Minimum tracers concentration \f$[s]\f$
  !
  common /mpinfo/ mynode
  !
  if (phys_options%xtradust) then
     isvdust = 1
  else
     isvdust = 0
  end if

  zfsh(il1:il2) = 0.
  leva = 22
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
               pa%cornrow, pa%cormrow, pa%rsn1row, pa%rsm1row, &
               pa%vrn1row, pa%vrm1row, pa%rsn2row, pa%rsm2row, &
               pa%vrn2row, pa%vrm2row, pa%rsn3row, pa%rsm3row, &
               pa%vrn3row, pa%vrm3row, pa%vncnrow, pa%vasnrow, &
               pa%vscdrow, pa%vgsprow, pa%sncnrow, pa%ssunrow, &
               pa%scndrow, pa%sgsprow, pa%defxrow, pa%defnrow, &
               pa%acasrow, pa%acoarow, pa%acbcrow, pa%acssrow, &
               pa%acmdrow, pa%ntrow,   pa%n20row,  pa%n50row,  &
               pa%n100row, pa%n200row, pa%wtrow,   pa%w20row,  &
               pa%w50row,  pa%w100row, pa%w200row, pa%ccnrow,  &
               pa%ccnerow, pa%cc02row, pa%cc04row, pa%cc08row, &
               pa%cc16row, pa%rcrirow, pa%supsrow, pa%voaerow, &
               pa%vbcerow, pa%vaserow, pa%vmderow, pa%vsserow, &
               pa%voawrow, pa%vbcwrow, pa%vaswrow, pa%vmdwrow, &
               pa%vsswrow, pa%voadrow, pa%vbcdrow, pa%vasdrow, &
               pa%vmddrow, pa%vssdrow, pa%voagrow, pa%vbcgrow, &
               pa%vasgrow, pa%vmdgrow, pa%vssgrow, pa%vasirow, &
               pa%vas1row, pa%vas2row, pa%vas3row, pa%henrrow, &
               pa%o3frrow, pa%h2o2frrow, pa%wparrow, pa%vccnrow, &
               pa%vcnerow, pa%dmacrow, pa%dmcorow, pa%dnacrow, &
               pa%dncorow, pa%duwdrow, pa%dustrow, pa%duthrow, &
               pa%fallrow, pa%fa10row, pa%fa2row , pa%fa1row,  &
               pa%usmkrow, pa%defarow, pa%defcrow, &
               sicn_crt, saverad, isvdust, leva, mynode)
!
!     * diagnostic calculations for aerosol optical and other
!     * properties.
!
  if (phys_options%radforce) then
     iradforce = 1
  else
     iradforce = 0
  end if
  call pamdiag(xrow, ilg, ntrac, iaindt, il1, il2, ilev, dp, throw, rhc, ph, &
              pa%cldtrol, pa%cszrol, &
              pa%ssldrow, pa%ressrow, pa%vessrow, pa%dsldrow, &
              pa%redsrow, pa%vedsrow, pa%bcldrow, pa%rebcrow, &
              pa%vebcrow, pa%ocldrow, pa%reocrow, pa%veocrow, &
              pa%amldrow, pa%reamrow, pa%veamrow, pa%fr1row,  &
              pa%fr2row,  pa%sulirow, pa%rsuirow, pa%vsuirow, &
              pa%f1surow, pa%f2surow, pa%bclirow, pa%rbcirow, &
              pa%vbcirow, pa%f1bcrow, pa%f2bcrow, pa%oclirow, &
              pa%rocirow, pa%vocirow, pa%f1ocrow, pa%f2ocrow, &
              pa%sdvlrow, pa%sdnurow, pa%sdmarow, pa%sdacrow, &
              pa%sdcorow, pa%sssnrow, pa%smdnrow, pa%sianrow, &
              pa%sssmrow, pa%smdmrow, pa%sewmrow, pa%ssumrow, &
              pa%socmrow, pa%sbcmrow, pa%siwmrow, pa%tnssrow, &
              pa%tnmdrow, pa%tniarow, pa%tmssrow, pa%tmmdrow, &
              pa%tmocrow, pa%tmbcrow, pa%tmsprow, pa%snssrow, &
              pa%snmdrow, pa%sniarow, pa%smssrow, pa%smmdrow, &
              pa%smocrow, pa%smbcrow, pa%smsprow, pa%siwhrow, &
              pa%sewhrow, pa%pm25row, pa%pm10row, pa%dm25row, &
              pa%dm10row, saverad, iradforce)


  return
  end subroutine pam_driver

 end module pam_driver_mod
