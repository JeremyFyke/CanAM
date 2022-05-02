!> \file pam_driver_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module pam_driver_mod

 implicit none

 public :: pam_driver

 contains
 subroutine pam_driver(phys_arrays, xrow, throw, qrow, hrow, pressg, rhc, &
                       cdml, cdmnl, fc, fg, fcs, fgs, bsfrac, smfrac, &
                       fwatrow, fcanrow, fnrol, gtrowbs, ustarbs, &
                       zspd, zspdso, zspdsbs, zh, zf, ph, pf, dp, &
                       qtn, hmn, depbrol, wg, wsub, zmratep, zmlwc, zfsnow, &
                       zfrain, zclf, clrfr, clrfs, zfevap, zfsubl, &
                       atau, sgpp, ogpp, docem1, docem2, docem3, docem4, &
                       dbcem1, dbcem2, dbcem3, dbcem4, dsuem1, dsuem2,  &
                       dsuem3, dsuem4, o3phs, hno3phs, nh3phs, nh4phs, &
                       il1, il2, ilg, kount, dtadv, saverad, sicn_crt)
!
  use phys_arrays_mod,  only: phys_arrays_type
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

  class(phys_arrays_type), intent(inout) :: phys_arrays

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
  call pamdriv(phys_arrays%oednrow, phys_arrays%oercrow, phys_arrays%oidnrow, &
               phys_arrays%oircrow, phys_arrays%svvbrow, &
               phys_arrays%psvvrow, phys_arrays%svmbrow, phys_arrays%svcbrow, &
               phys_arrays%devbrow, phys_arrays%pdevrow, phys_arrays%dembrow, phys_arrays%decbrow, &
               phys_arrays%divbrow, phys_arrays%pdivrow, phys_arrays%dimbrow, &
               phys_arrays%dicbrow, phys_arrays%revbrow, &
               phys_arrays%prevrow, phys_arrays%rembrow, phys_arrays%recbrow, &
               phys_arrays%rivbrow, phys_arrays%privrow, phys_arrays%rimbrow, phys_arrays%ricbrow, &
               xrow, phys_arrays%sfrcrol, iaindt, ilg, ntrac, &
               il1, il2, iso2, ihpo, igs6, igsp, ntracp, &
               ilev, ican, zh, zf, ph, pf, dp, throw, qrow, &
               qtn, hmn, rhc, hrow, wg, wsub, zmratep, zmlwc, zfsnow, &
               zfrain, zclf, clrfr, clrfs, zfevap, zfsubl, &
               phys_arrays%pbltrow, smfrac, fcs, fgs, fc, fg, &
               zspd, zspdso, zspdsbs, cdml, cdmnl, ustarbs, &
               phys_arrays%flndrow, fwatrow, phys_arrays%sicnrow, gtrowbs, fnrol, fcanrow, &
               phys_arrays%spotrow, phys_arrays%st02row, phys_arrays%st03row, phys_arrays%st04row, &
               phys_arrays%st06row, phys_arrays%st13row, phys_arrays%st14row, phys_arrays%st15row, &
               phys_arrays%st16row, phys_arrays%st17row, phys_arrays%suz0row, bsfrac, &
               phys_arrays%pdsfrow, atau, zfsh, pressg, &
               sgpp, ogpp, docem1, docem2, docem3, docem4, dbcem1, dbcem2, dbcem3, dbcem4, &
               dsuem1, dsuem2, dsuem3, dsuem4, o3phs, hno3phs, nh3phs, nh4phs, dtadv, &
               co2_ppm, kount, tmin, phys_arrays%zcdnrow, phys_arrays%bcicrow, depbrol, &
               phys_arrays%cornrow, phys_arrays%cormrow, phys_arrays%rsn1row, phys_arrays%rsm1row, &
               phys_arrays%vrn1row, phys_arrays%vrm1row, phys_arrays%rsn2row, phys_arrays%rsm2row, &
               phys_arrays%vrn2row, phys_arrays%vrm2row, phys_arrays%rsn3row, phys_arrays%rsm3row, &
               phys_arrays%vrn3row, phys_arrays%vrm3row, phys_arrays%vncnrow, phys_arrays%vasnrow, &
               phys_arrays%vscdrow, phys_arrays%vgsprow, phys_arrays%sncnrow, phys_arrays%ssunrow, &
               phys_arrays%scndrow, phys_arrays%sgsprow, phys_arrays%defxrow, phys_arrays%defnrow, &
               phys_arrays%acasrow, phys_arrays%acoarow, phys_arrays%acbcrow, phys_arrays%acssrow, &
               phys_arrays%acmdrow, phys_arrays%ntrow,   phys_arrays%n20row,  phys_arrays%n50row,  &
               phys_arrays%n100row, phys_arrays%n200row, phys_arrays%wtrow,   phys_arrays%w20row,  &
               phys_arrays%w50row,  phys_arrays%w100row, phys_arrays%w200row, phys_arrays%ccnrow,  &
               phys_arrays%ccnerow, phys_arrays%cc02row, phys_arrays%cc04row, phys_arrays%cc08row, &
               phys_arrays%cc16row, phys_arrays%rcrirow, phys_arrays%supsrow, phys_arrays%voaerow, &
               phys_arrays%vbcerow, phys_arrays%vaserow, phys_arrays%vmderow, phys_arrays%vsserow, &
               phys_arrays%voawrow, phys_arrays%vbcwrow, phys_arrays%vaswrow, phys_arrays%vmdwrow, &
               phys_arrays%vsswrow, phys_arrays%voadrow, phys_arrays%vbcdrow, phys_arrays%vasdrow, &
               phys_arrays%vmddrow, phys_arrays%vssdrow, phys_arrays%voagrow, phys_arrays%vbcgrow, &
               phys_arrays%vasgrow, phys_arrays%vmdgrow, phys_arrays%vssgrow, phys_arrays%vasirow, &
               phys_arrays%vas1row, phys_arrays%vas2row, phys_arrays%vas3row, phys_arrays%henrrow, &
               phys_arrays%o3frrow, phys_arrays%h2o2frrow, phys_arrays%wparrow, phys_arrays%vccnrow, &
               phys_arrays%vcnerow, phys_arrays%dmacrow, phys_arrays%dmcorow, phys_arrays%dnacrow, &
               phys_arrays%dncorow, phys_arrays%duwdrow, phys_arrays%dustrow, phys_arrays%duthrow, &
               phys_arrays%fallrow, phys_arrays%fa10row, phys_arrays%fa2row , phys_arrays%fa1row,  &
               phys_arrays%usmkrow, phys_arrays%defarow, phys_arrays%defcrow, &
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
              phys_arrays%cldtrol, phys_arrays%cszrol, &
              phys_arrays%ssldrow, phys_arrays%ressrow, phys_arrays%vessrow, phys_arrays%dsldrow, &
              phys_arrays%redsrow, phys_arrays%vedsrow, phys_arrays%bcldrow, phys_arrays%rebcrow, &
              phys_arrays%vebcrow, phys_arrays%ocldrow, phys_arrays%reocrow, phys_arrays%veocrow, &
              phys_arrays%amldrow, phys_arrays%reamrow, phys_arrays%veamrow, phys_arrays%fr1row,  &
              phys_arrays%fr2row,  phys_arrays%sulirow, phys_arrays%rsuirow, phys_arrays%vsuirow, &
              phys_arrays%f1surow, phys_arrays%f2surow, phys_arrays%bclirow, phys_arrays%rbcirow, &
              phys_arrays%vbcirow, phys_arrays%f1bcrow, phys_arrays%f2bcrow, phys_arrays%oclirow, &
              phys_arrays%rocirow, phys_arrays%vocirow, phys_arrays%f1ocrow, phys_arrays%f2ocrow, &
              phys_arrays%sdvlrow, phys_arrays%sdnurow, phys_arrays%sdmarow, phys_arrays%sdacrow, &
              phys_arrays%sdcorow, phys_arrays%sssnrow, phys_arrays%smdnrow, phys_arrays%sianrow, &
              phys_arrays%sssmrow, phys_arrays%smdmrow, phys_arrays%sewmrow, phys_arrays%ssumrow, &
              phys_arrays%socmrow, phys_arrays%sbcmrow, phys_arrays%siwmrow, phys_arrays%tnssrow, &
              phys_arrays%tnmdrow, phys_arrays%tniarow, phys_arrays%tmssrow, phys_arrays%tmmdrow, &
              phys_arrays%tmocrow, phys_arrays%tmbcrow, phys_arrays%tmsprow, phys_arrays%snssrow, &
              phys_arrays%snmdrow, phys_arrays%sniarow, phys_arrays%smssrow, phys_arrays%smmdrow, &
              phys_arrays%smocrow, phys_arrays%smbcrow, phys_arrays%smsprow, phys_arrays%siwhrow, &
              phys_arrays%sewhrow, phys_arrays%pm25row, phys_arrays%pm10row, phys_arrays%dm25row, &
              phys_arrays%dm10row, saverad, iradforce)


  return
  end subroutine pam_driver

 end module pam_driver_mod
