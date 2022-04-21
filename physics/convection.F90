!>\file convection_mod.F90
!>\brief Mass flux convergence penetrative deep scheme
!!
!! @author
!
 module convection_mod

 implicit none

 public :: convection

 contains
 subroutine convection(phys_arrays, throw, qrow, urow, vrow, xrow, pressg, tfrow, prerow,  &
                       dzth, dshj, shj, sgj, shtj, sgbj, rain, snow, rainls, wflxrox,      &
                       depbrol, gustrol, utendcv, vtendcv, ozchm, hno3phs, nh3phs, nh4phs, &
                       il1, il2, delt, dtadv, jlat, kount, itrac, ipam, lstag,             &
                       isvchem, saverad, save3hr, ishf, msg)
  use phys_arrays_mod,  only : phys_arrays_type
  use agcm_types_mod,   only : phys_options
  use psizes_19,        only : ilg, ilev, ntrac
  use tracers_info_mod, only : iaindt, ico2
  use chem_params_mod,  only : nwflx
  use phys_consts,      only : daylnt
  use radcons_mod,      only : co2_ppm

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ipam  !< Switch to use PAM or bulk aerosol scheme (0=bulk. 1=PAM) \f$[unitless]\f$
  integer, intent(in) :: ishf  !< Timestep interval to save high frequency output \f$[unitless]\f$
  integer, intent(in) :: isvchem  !< Switch to save extra chemistry diagnostics (0 = don't save, 1 = save) \f$[unitless]\f$
  integer, intent(in) :: itrac  !< Switch to indicate use of tracers in CanAM (0 = no, 1 = yes) \f$[unitless]\f$
  integer, intent(in) :: jlat
  integer, intent(in) :: kount !< Current model timestep \f$[unitless]\f$
  logical, intent(in) :: lstag !< Loogical switch to defining whether run is staggered or unstaggered
  integer, intent(in) :: msg
  real, intent(in) :: delt  !< Timestep for atmospheric model \f$[seconds]\f$
  real, intent(in) :: dtadv  !< Timestep for atmospheric model \f$[seconds]\f$
  real, intent(in) :: save3hr  !< Reciprocal of timestep interval to save 3-hour output \f$[unitless]\f$
  real, intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$

  class(phys_arrays_type), intent(inout)         :: phys_arrays

  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow    !< Tracers concentration
  real, intent(in)   , dimension(ilg)            :: pressg  !< Surface pressure \f$[Pa]\f$
  real, intent(inout), dimension(ilg,ilev)       :: utendcv !< u-wind tendency (real).
  real, intent(inout), dimension(ilg,ilev)       :: vtendcv !< v-wind tendency (real).
  real, intent(inout), dimension(ilg,ilev)       :: throw !< Temperature at mid-layer.
  real, intent(inout), dimension(ilg,ilev)       :: qrow !< Specific humidity
  real, intent(inout), dimension(ilg,ilev)       :: urow !< u-wind (real).
  real, intent(inout), dimension(ilg,ilev)       :: vrow !< v-wind (real).
  real, intent(in)   , dimension(ilg,ilev+1)     :: tfrow !< Temperature at interface.
  real, intent(inout), dimension(ilg)            :: depbrol !<
  real, intent(out)  , dimension(ilg)            :: gustrol !<
  real, intent(out)  , dimension(ilg)            :: prerow !<
  real, intent(out)  , dimension(ilg)            :: rain !<
  real, intent(out)  , dimension(ilg)            :: snow !<
  real, intent(inout), dimension(ilg)            :: rainls !<
  real, intent(in)   , dimension(ilg,ilev)       :: ozchm !<
  real, intent(in)   , dimension(ilg,ilev)       :: hno3phs !<
  real, intent(in)   , dimension(ilg,ilev)       :: nh3phs !<
  real, intent(in)   , dimension(ilg,ilev)       :: nh4phs !<
  !
  ! Fields required for wet deposition of gas-phase chemical species:
  real, intent(out)  , dimension(ilg,nwflx)      :: wflxrox
  !
  !     * vertical levelling information.
  !
  real, intent(in),    dimension(ilg,ilev+1)     :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)       :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)       :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)       :: sgbj   !< Eta-level for base of momentum layers \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)       :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)       :: dzth !<
  !
  !
  real,   dimension(ilg)            :: raindc !<
  real,   dimension(ilg)            :: rainsc !<
  real,   dimension(ilg)            :: wstrol !<
  real,   dimension(ilg,ilev)       :: dqldt !<
  !
  !     * CO2 concentration in ppv.
  real,   dimension(ilg,ilev)       :: co2chm !<

  !
  real,   dimension(ilg,ilev)       :: tprow !<
  real,   dimension(ilg,ilev)       :: tcrow !<
  real,   dimension(ilg,ilev)       :: qprow !<
  real,   dimension(ilg,ilev)       :: qcrow !<
  real,   dimension(ilg,ilev,ntrac) :: xcrow !<
  real,   dimension(ilg,ilev,ntrac) :: xprow !<
  real,   dimension(ilg,ilev)       :: ucrow !<
  real,   dimension(ilg,ilev)       :: vcrow !<

  real,   dimension(ilg)            :: voabrd1 !< Load of organic aerosol mass before convection \f$[kg/m^2]\f$
  real,   dimension(ilg)            :: vbcbrd1 !< Load of black carbon aerosol mass before convection \f$[kg/m^2]\f$
  real,   dimension(ilg)            :: vasbrd1 !< Load of ammonium sulphate aerosol mass before convection \f$[kg/m^2]\f$
  real,   dimension(ilg)            :: vmdbrd1 !< Load of mineral dust aerosol mass before convection \f$[kg/m^2]\f$
  real,   dimension(ilg)            :: vssbrd1 !< Load of seai salt aerosol mass before convection \f$[kg/m^2]\f$
  real,   dimension(ilg)            :: voabrd2 !< Load of organic aerosol mass after convection \f$[kg/m^2]\f$
  real,   dimension(ilg)            :: vbcbrd2 !< Load of black carbon aerosol mass after convection \f$[kg/m^2]\f$
  real,   dimension(ilg)            :: vasbrd2 !< Load of ammonium sulphate aerosol mass after convection \f$[kg/m^2]\f$
  real,   dimension(ilg)            :: vmdbrd2 !< Load of mineral dust aerosol mass after convection \f$[kg/m^2]\f$
  real,   dimension(ilg)            :: vssbrd2 !< Load of seai salt aerosol mass after convection \f$[kg/m^2]\f$
  integer :: ifizcon
  !
  real :: beta
  real :: duodt
  real :: dvodt
  real :: gust1
  real :: gust2
  real :: gustfac
  real :: pcptmp
  real :: rcdt
  real :: savehf
  real :: ufac
  integer :: il
  integer :: jk
  integer :: nn
  integer :: isvconv  !< Switch to save extra convection diagnostics (0 = don't save, 1 = save) \f$[unitless]\f$

  real, parameter :: air_mwg = 28.970
  real, parameter :: co2_mwg = 44.011
  real, parameter :: zero = 0.0
  !
  !     * set switches to control whether saving extra convection
  if (phys_options%xtraconv) then
     isvconv = 1
  else
     isvconv = 0
  end if
  !
  !     * first set appropriate co2 value in ppv for chemistry in
  !     * convection.
  !
  if (phys_options%carbon) then
     if (phys_options%specified_co2) then
        co2chm(:,:) = co2_ppm
     else
        co2chm(:,:) = (air_mwg / co2_mwg) * xrow(:,:,ico2)
     end if
  else
     co2chm(:,:) = co2_ppm
  end if
  !
  if (phys_options%uprhsc) then
      ucrow(il1:il2, 1:ilev) = urow(il1:il2, 1:ilev)
  end if
  if (phys_options%vprhsc) then
      vcrow(il1:il2, 1:ilev) = vrow(il1:il2, 1:ilev)
  endif
  !
  !     * set switch to control whether calculting component tendencies
  !     * in conv routine.
  !
  ifizcon = 0
  if (phys_options%tprhsc .or. phys_options%qprhsc .or. phys_options%xprhsc) then
      ifizcon = 1
  end if
  !
  if (phys_options%pla .and. phys_options%pam) then
!
!     * save aerosol burdens before convection.
!
     call trburd (voabrd1,vbcbrd1,vasbrd1,vmdbrd1,vssbrd1,xrow, &
                  dzth,ntrac,iaindt,il1,il2,ilg,ilev,msg)
  end if
  !
  !     * deep and shallow convection driver.
  !
  call conv17(throw,qrow,urow,vrow,raindc,                                                     &
              rainsc,pressg,phys_arrays%tcvrow,phys_arrays%pbltrow,dshj,shj,                   &
              sgj,shtj,sgbj,tfrow,wstrol,utendcv,vtendcv,xrow,                                 &
              dqldt,hno3phs,nh3phs,nh4phs,                                                     &
              co2chm,ozchm,phys_arrays%sso3row,phys_arrays%sshprow,                            &
              phys_arrays%sdo3row,phys_arrays%sdhprow, phys_arrays%phsrow, phys_arrays%phdrow, &
              phys_arrays%caperow, phys_arrays%bcdrow, phys_arrays%bcsrow, phys_arrays%tcdrow, &
              phys_arrays%tcsrow,phys_arrays%cdcbrow,                                          &
              phys_arrays%cscbrow,depbrol, phys_arrays%bcdrol, phys_arrays%tcdrol, &
              phys_arrays%wdd4row,phys_arrays%wdd6row,phys_arrays%wds4row,phys_arrays%wds6row, &
              phys_arrays%clcvrow,phys_arrays%qfxrow,phys_arrays%tfxrow,phys_arrays%wdddrow,   &
              phys_arrays%wddbrow,phys_arrays%wddorow,phys_arrays%wddsrow,phys_arrays%wdsdrow, &
              phys_arrays%wdsbrow,phys_arrays%wdsorow,phys_arrays%wdssrow,                     &
              phys_arrays%cbmfrol,phys_arrays%cqfxrow,phys_arrays%chfxrow,phys_arrays%sclfrow, &
              phys_arrays%scdnrow,phys_arrays%slwcrow,phys_arrays%cvmcrow,phys_arrays%dmcrow,  &
              phys_arrays%smcrow,phys_arrays%dmcurow,phys_arrays%dmcdrow,phys_arrays%cinhrow,  &
              tprow,tcrow,qprow,qcrow,xprow,xcrow,                                             &
              phys_arrays%cscbrol, phys_arrays%cdcbrol, phys_arrays%dmcrol,                    &
              ilev,ilev-1,ilg,il1,il2,                                                         &
              delt,dtadv,jlat,kount,                                                           &
              isvchem,isvconv,saverad,ifizcon,                                                 &
              ntrac,itrac,ipam,lstag,                                                          &
              ! Optional variable for gas-phase chemistry
              wflxrox)

  if (phys_options%pla .and. phys_options%pam) then
!
! * Save aerosol burdens after convection.
!
     call trburd (voabrd2,vbcbrd2,vasbrd2,vmdbrd2,vssbrd2,xrow, &
                  dzth,ntrac,iaindt,il1,il2,ilg,ilev,msg)
!
!     * diagnose vertical integral of convective aerosol sources/sinks.
!
     voabrd2(il1:il2)=(voabrd2(il1:il2)-voabrd1(il1:il2))/(2.*delt)
     vbcbrd2(il1:il2)=(vbcbrd2(il1:il2)-vbcbrd1(il1:il2))/(2.*delt)
     vasbrd2(il1:il2)=(vasbrd2(il1:il2)-vasbrd1(il1:il2))/(2.*delt)
     vmdbrd2(il1:il2)=(vmdbrd2(il1:il2)-vmdbrd1(il1:il2))/(2.*delt)
     vssbrd2(il1:il2)=(vssbrd2(il1:il2)-vssbrd1(il1:il2))/(2.*delt)
!
!     * deposition of black carbon.
!
     depbrol(il1:il2)=max(-vbcbrd2(il1:il2),0.)
     if (phys_options%xtrapla1) then
        do il=il1,il2
           phys_arrays%voacrow(il)=phys_arrays%voacrow(il)+min(voabrd2(il),0.)*saverad
           phys_arrays%vbccrow(il)=phys_arrays%vbccrow(il)+min(vbcbrd2(il),0.)*saverad
           phys_arrays%vascrow(il)=phys_arrays%vascrow(il)+min(vasbrd2(il),0.)*saverad
           phys_arrays%vmdcrow(il)=phys_arrays%vmdcrow(il)+min(vmdbrd2(il),0.)*saverad
           phys_arrays%vsscrow(il)=phys_arrays%vsscrow(il)+min(vssbrd2(il),0.)*saverad
        end do
     end if
  end if
  !
  ! * Store detrained water in this timestep.
  !
  phys_arrays%zdetrow(il1:il2, 1:ilev) = dtadv * dqldt(il1:il2, 1:ilev)

  rcdt    = 1./dtadv
  do jk=1,ilev
    do il=il1,il2
       if (phys_options%tprhsc) then
          phys_arrays%ttpmrow(il,jk) = phys_arrays%ttpmrow(il,jk) + tprow(il,jk)*saverad
          phys_arrays%ttpcrow(il,jk) = phys_arrays%ttpcrow(il,jk) + tcrow(il,jk)*saverad
       end if
       if (phys_options%qprhsc) then
          phys_arrays%qtpmrow(il,jk) = phys_arrays%qtpmrow(il,jk) + qprow(il,jk)*saverad
          phys_arrays%qtpcrow(il,jk) = phys_arrays%qtpcrow(il,jk) + qcrow(il,jk)*saverad
       end if
       if (phys_options%uprhsc) then
          duodt         = ( urow(il,jk)-ucrow(il,jk))*rcdt
          phys_arrays%utpcrow(il,jk) = phys_arrays%utpcrow(il,jk) + duodt*saverad
       end if
       if (phys_options%vprhsc) then
          dvodt         = ( vrow(il,jk)-vcrow(il,jk))*rcdt
          phys_arrays%vtpcrow(il,jk) = phys_arrays%vtpcrow(il,jk) + dvodt*saverad
       end if
       phys_arrays%ttpmrol(il,jk) = tprow(il,jk)
       phys_arrays%ttpcrol(il,jk) = tcrow(il,jk)
       phys_arrays%qtpmrol(il,jk) = qprow(il,jk)
       phys_arrays%qtpcrol(il,jk) = qcrow(il,jk)
    end do
  end do
  !
  if (phys_options%xprhsc) then
      do nn=1,ntrac
        do jk=1,ilev
          do il=il1,il2
            phys_arrays%xtpmrow(il,jk,nn) = phys_arrays%xtpmrow(il,jk,nn) + xprow(il,jk,nn)*saverad
            phys_arrays%xtpcrow(il,jk,nn) = phys_arrays%xtpcrow(il,jk,nn) + xcrow(il,jk,nn)*saverad
          end do
        end do
      end do
  end if
  !=======================================================================
  !     * accumulate the latest precipitation rates (mm s-1 = kg m-2 s-1).
  !
  beta=0.55
  ufac=0.1*daylnt   ! to convert from mm/sec to cm/day
  do il=il1,il2
    raindc (il) = max (zero, raindc(il)*1000./dtadv)
    rainsc (il) = max (zero, rainsc(il)*1000./dtadv)
    rainls (il) = max (zero, rainls(il))
    rain   (il) = rainls(il) + raindc(il) + rainsc(il)
    snow   (il) = max (zero, snow(il))
    prerow (il) = rain(il) + snow(il)
    phys_arrays%pcprow (il) = phys_arrays%pcprow (il) + prerow(il)*saverad
    phys_arrays%pcpcrow(il) = phys_arrays%pcpcrow(il) + raindc(il)*saverad
    phys_arrays%pcpsrow(il) = phys_arrays%pcpsrow(il) + rainsc(il)*saverad
    !
    phys_arrays%pcp3hrow (il) = phys_arrays%pcp3hrow (il) + prerow(il)*save3hr
    phys_arrays%pcpc3hrow(il) = phys_arrays%pcpc3hrow(il) + raindc(il)*save3hr
    phys_arrays%pcpl3hrow(il) = phys_arrays%pcpl3hrow(il) + rainls(il)*save3hr
    phys_arrays%pcps3hrow(il) = phys_arrays%pcps3hrow(il) + rainsc(il)*save3hr

    !         * sample the precipitation

    phys_arrays%pcprol(il)  = prerow(il)
    phys_arrays%pcpcrol(il) = raindc(il)
    !
    !         * surface wind speed with gustiness factor (now only
    !         * done once and used else where consistently).
    !
    gust1=beta*wstrol(il)
    pcptmp=min( (raindc(il)+rainsc(il))*ufac , 6.)
    gust2=log(1.+6.69*pcptmp-0.476*pcptmp**2)
    gustfac=gust1**2+gust2**2
    gustrol(il)=sqrt(gustfac)
  end do
  !
  if (ishf/=0) then
    savehf         = 1./real(ishf)
    do il=il1,il2
      phys_arrays%pchfrow(il)    = phys_arrays%pchfrow(il) + raindc(il)*savehf
      phys_arrays%plhfrow(il)    = phys_arrays%plhfrow(il) + rainls(il)*savehf
      phys_arrays%pshfrow(il)    = phys_arrays%pshfrow(il) + rainsc(il)*savehf
    end do
  end if

  return

  end subroutine convection
 end module convection_mod
