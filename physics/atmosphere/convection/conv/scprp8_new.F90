!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Norman McFarlane, John Scinocca, Carsten Abraham
!
subroutine scprp8(mc,hmnc,qc,xc,hmnf,qf,xf,zf,tg,hmng,qg,xg, &
                  zg,pg,dg,ilev,ilevm,ilg,ilgg,msg,ntrac,adef, &
                  ntraca,inh3,ihno3,io3,ico2,itrac,lcl,lmag,ltm, &
                  lnb,fct,qstc,pf,cond,auto,ru,rua, &
                  rrl,grav,cpres,eps1,eps2,a,b, &
                  buoy,tdry,tfe,wc,tstar, &
                  tauc,dz,tc,dc,ec,pe,pd,alpha,alphm,hct,qct,qlct, &
                  xct,neqp,xcta,xga,sc,rhoa,amhval, &
                  rgas,tvfa,ap_vmasfc,dadzf,wrk,afmax, &
                  iskip,phsrow,ishall,lsvchem, &
                  dct,dzo,dto,qlwc,scdn,switch_pla,  &
  ! Optional; used when gas-phase chemistry is active:
                  aqfrac, chnrya, chnryb, switch_gas_chem)

  !-----------------------------------------------------------------------
  !     * calculates cloud properties and fluxes in transient shallow
  !     * cumulus clouds.
  !-----------------------------------------------------------------------

  use tracers_info_mod, only: modl_tracers, iso2, iso4, ihpo, issa, issc
  use chem_params_mod, only : jpwetr
  use phys_parm_defs, only: ap_amu, &
                            ap_aphi, & 
                            ap_cdnc_fac, & 
                            ap_cdnc_exp

  implicit none
  real, intent(in) :: a
  real, intent(in) :: adef
  real, intent(in) :: b
  real, intent(in) :: cpres  !< Heat capacity of dry air \f$[J kg^{-1} K^{-1}]\f$
  real, intent(in) :: dto
  real, intent(in) :: eps1
  real, intent(in) :: eps2
  real, intent(in) :: ap_vmasfc
  real, intent(in) :: grav  !< Gravity on Earth \f$[m s^{-2}]\f$
  integer, intent(in) :: ico2  !< Tracer index for carbon dioxide \f$[unitless]\f$
  integer, intent(in) :: ihno3
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilevm  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ilgg    !< Total number of gathered atmospheric columns with shallow convection \f$[unitless]\f$
  integer, intent(in) :: inh3
  integer, intent(in) :: io3
  integer, intent(in) :: itrac  !< Switch to indicate use of tracers in CanAM (0 = no, 1 = yes) \f$[unitless]\f$
  integer, intent(in) :: msg
  integer, intent(in) :: neqp
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: ntraca    !< Total number of tracers in convection (sulfur cycle, convective momentum drag plus prognostic tracers) \f$[unitless]\f$
  logical, intent(in) :: lsvchem  !< Switch to save extra chemistry diagnostics \f$[unitless]\f$
  logical, intent(in) :: switch_pla !< Switch to use PAM or bulk aerosol scheme \f$[unitless]\f$
  logical, intent(in) :: switch_gas_chem  !< Switch for gas-phase chemistry \f$[unitless]\f$
  real, intent(in) :: rgas  !< Ideal gas constant for dry air \f$[J kg^{-1} K^{-1}]\f$
  real, intent(in) :: rrl
  real, intent(in) :: tvfa
  !
  !     * work fields (first set are promoted for consistency
  !     * with rest of shallow).
  !
  real*8, intent(inout),  dimension(ilg,ilev)         :: buoy !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: qf !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: pf !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: qc !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: qstc !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: tc !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: hmnf !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: dz   !< Layer thickness for thermodynamic layers \f$[m]\f$
  real*8, intent(in),     dimension(ilg,ilev)         :: zg !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: zf !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: tdry !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: hmnc !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: qct !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: hct !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: dg !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: pe !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: pd !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: alpha !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: wc !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg,ilev)         :: tstar !< Variable description\f$[units]\f$


  real*8, intent(inout),  dimension(ilg)              :: fct !< Variable description\f$[units]\f$
  real*8, intent(inout),  dimension(ilg)              :: tauc !< Variable description\f$[units]\f$

  !
  real, intent(inout),   dimension(ilg,ilev)         :: auto !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: tfe !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: ec !< Variable description\f$[units]\f$
  real, intent(in),      dimension(ilg,ilev)         :: tg !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: rhoa !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: mc !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: dadzf !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: wrk !< Variable description\f$[units]\f$
  real, intent(in),      dimension(ilg,ilev)         :: qg !< Variable description\f$[units]\f$
  real, intent(in),      dimension(ilg,ilev)         :: pg !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: alphm !< Variable description\f$[units]\f$
  real, intent(in),      dimension(ilg,ilev)         :: hmng !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: cond !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: qlct !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: afmax !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: dct !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: dzo   !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: qlwc !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: scdn !< Variable description\f$[units]\f$
  real, intent(out),     dimension(ilg,ilev)         :: phsrow !< Variable description\f$[units]\f$
  real, intent(inout),   dimension(ilg,ilev)         :: dc !< Variable description\f$[units]\f$

  real, intent(inout),    dimension(ilg,ilev,ntrac)   :: xc !< Variable description\f$[units]\f$
  real, intent(inout),    dimension(ilg,ilev,ntrac)   :: xf !< Variable description\f$[units]\f$
  real, intent(inout),    dimension(ilg,ilev,ntrac)   :: xct !< Variable description\f$[units]\f$
  real, intent(in),       dimension(ilg,ilev,ntrac)   :: xg !< Variable description\f$[units]\f$
  real, intent(inout),    dimension(ilg,ilev,ntrac)   :: sc !< Variable description\f$[units]\f$
  real, intent(inout),    dimension(ilg,ilev,ntrac)   :: ru !< Variable description\f$[units]\f$
  !
  !
  ! * Default chemistry-related fields. Gas-phase fields follow.
  !
  real, intent(in),       dimension(ilg,ilev,ntraca)  :: xga !< Variable description\f$[units]\f$
  real, intent(inout),    dimension(ilg,ilev,ntraca)  :: xcta !< Variable description\f$[units]\f$
  real, intent(inout),    dimension(ilg,ilev,ntraca)  :: rua !< Variable description\f$[units]\f$
  !
  ! Optional variables required by gas-phase chemistry for wet deposition.
  real, dimension(jpwetr), intent(in) :: chnrya, chnryb
  real, intent(out), dimension(ilg,ilev,jpwetr) :: aqfrac
  ! Local variables used for gas-phase chemistry:
  real :: chenry, rgcnst, tinv1
  !
  !     * single-level work fields.
  !
  real, intent(inout), dimension(ilg) :: amhval !< Variable description\f$[units]\f$
  !
  integer, intent(in), dimension(ilg) :: lcl !< Variable description\f$[units]\f$
  integer, intent(inout), dimension(ilg) :: ltm !< Variable description\f$[units]\f$
  integer, intent(inout), dimension(ilg) :: lnb !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg) :: lmag !< Variable description\f$[units]\f$
  integer, intent(inout), dimension(ilg) :: iskip !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg) :: ishall !< Variable description\f$[units]\f$

  !
  real :: aco2
  real :: actmp
  real :: adelta
  real :: adfun
  real :: af1
  real :: af2
  real :: af2c
  real :: afc
  real :: afcl
  real :: afco3
  real :: afhso
  real :: afnh4
  real :: afno3
  real :: afoh
  real :: afrah
  real :: afras
  real :: afun
  real :: agtco2
  real :: agthcl
  real :: agthno3
  real :: agtnh3
  real :: agtso2
  real :: agtso4
  real :: ahno3
  real :: alphar
  real :: alwcvmr
  real :: amcl
  real :: amh
  real :: amna
  real :: amnh4
  real :: amno3
  real :: amr2m
  real :: amso3
  real :: amso4
  real :: anh3
  real :: ap1
  real :: ap2
  real :: ap3
  real :: ap4
  real :: ap5
  real :: ap6
  real :: apa0
  real :: apb
  real :: apc
  real :: apdmax
  real :: arat
  real :: asrhno
  real :: asrhpo
  real :: asrnh3
  real :: asro3
  real :: asrso2
  real :: atc
  real :: atmp
  real :: atqc
  real :: atqsc
  real :: atval
  real :: atvo3
  real :: autcf
  real :: cso4
  real :: css
  real :: dbcdz
  real :: dgn
  real :: dgt
  real :: dhdz
  real :: dl
  real :: dpdz
  real :: dpldg
  real :: dqsdp
  real :: dredz
  real :: drpdz
  real :: drtdz
  real :: dt
  real :: dtedz
  real :: dtpdz
  real :: hpot
  integer :: il
  integer :: l
  integer :: ldef
  integer :: n
  real :: pcdnc
  real :: plyh
  real :: plyl
  real :: rufac
  real :: so2t
  real :: so4mass
  real :: so4t
  real :: ssamass
  real :: sscmass
  real :: suraer
  real :: tpv
  real :: tv
  real :: tvfap1
  real :: zrho0

  real*8   :: atl
  real*8   :: ath
  real*8   :: wthres
  real*8   :: dhdf
  real*8   :: dtdf
  real*8   :: dqdf
  real*8   :: dqsdt

  real :: mfrat
  real :: fentmin   

  !
  real, dimension(ilg,ilev,neqp) :: achpa !< CHEMICAL PARAMETERS, I.E. HENRY'S LAW CONSTANTS ETC.\f$[units]\f$
  !
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  !
  !     * other fields and parameters.
  !
  logical :: kchem
  logical :: krit1
  logical :: krit2
  !
  !     * local constants.
  !
  !real, parameter :: amu    = 4.5         ! determines lateral mixing
  !real, parameter :: aphi   = 4.e-04      ! determines cloud-top mixing

  real :: amu    ! determines lateral mixing
  real :: aphi   ! determines cloud-top mixing

  real, parameter :: aeps   = 0.
  logical, parameter :: kctdet = .false.     ! switch for cloud-top detrainmen
  logical, parameter :: keqprob = .false.    ! switch for version eqprob
  real, parameter :: ycom3l = 1.e+03
  real, parameter :: yeps   = 1.e-20
  real, parameter :: ysmall = 1.e-03
  real, parameter :: yrhowat = 1.e+03
  real, parameter :: ysmass = 32.06e-03
  real, parameter :: yna    = 6.022045e+23
  real, parameter :: beta   = .5
  real, parameter :: zcraut = 1.
  real, parameter :: yautex = 4.7
  real, parameter :: yapn   = 0.02
  real, parameter :: asrso4 = 0.90
  real, parameter :: asrco2 = 0.
  real, parameter :: asrphob = 0.
  real, parameter :: ycutl  = - 3.05e-02  ! accuracy 3% for exponential
  real, parameter :: ycuth  =  2.96e-02   ! accuracy 3% for exponential
  real, parameter :: zcdnmin = 1.e6
  !
  real*8, parameter :: yfpa = - 2.1066
  real*8, parameter :: yfpb = 1.0443
  real*8, parameter :: yfpc = - 0.87296
  !
  real, parameter :: zero   =  0.
  real, parameter :: one    =  1.
  real, parameter :: opem1  = 1.e-1
  !!dec15  real, parameter :: opem2  = 1.e-2
  real, parameter :: opem2  = 0. !1.e-4 ! new lower limit on lateral entrainment
  real, parameter :: opem10 = 1.e-10
  real, parameter :: tfhun  = 2400.
  !
  real*8 :: zinte
  real*8 :: arg1
  real*8 :: arg2
  real*8 :: yefpa
  real*8 :: apa
  real*8 :: aexpf
  real*8 :: app
  real*8 :: ag
  real*8 :: apdf0
  real*8 :: atempo
  real*8 :: aetmp
  real*8 :: smallzinte
  !
  !     * internal functions.
  !
  zinte(arg1,arg2) = (1./arg2) * (arg1 - 5. * (1./arg2) * (arg1 - &
                     4. * (1./arg2) * (arg1 - 3. * (1./arg2) * (arg1 - &
                     2. * (1./arg2) * (arg1 + (1./arg2) * (1 - arg1))))))
  !
  !-----------------------------------------------------------------------
  ! Initialize from adjustable parameters  
  !
  amu = ap_amu
  aphi = ap_aphi

  !     * initializations.
  !

  yefpa = exp(yfpa)
  apa0 = yfpb * zinte(yefpa,yfpa) - yfpc/6.
  tvfap1 = tvfa + 1.
  do il = 1,ilgg
    tauc(il) = adef
  end do ! loop 10
  do l = ilev,msg + 2, - 1
    do il = 1,ilgg
      afmax(il,l) = 0.
      alpha(il,l) = 0.
      alphm(il,l) = 0.
      dadzf(il,l) = 0.
      pe   (il,l) = 0.
      pd   (il,l) = 0.
      dg   (il,l) = 1.
      wrk  (il,l) = 0.
      cond (il,l) = 0.
      auto (il,l) = 0.
      qlct (il,l) = 0.
      qlwc (il,l) = 0.
    end do
  end do ! loop 20
  if (itrac /= 0) then
    do n = 1,ntrac
      do l = msg + 1,ilev
        do il = 1,ilgg
          sc(il,l,n) = 0.
          ru(il,l,n) = 0.
        end do
      end do
    end do ! loop 30
    do n = 1,ntraca
      do l = msg + 1,ilev
        do il = 1,ilgg
          rua(il,l,n) = 0.
        end do
      end do
    end do ! loop 40
  end if
  !
  if (lsvchem) phsrow = 0.0
  !
  !     * fractional entrainment rate e=amu*dbu/dz for lateral
  !     * entrainment and pd for lateral detrainment. all cloud
  !     * properties refer to the undiluted (or weakly diluted)  parcel ascending from
  !     * cloud base.
  !
  do il = 1,ilgg
    if (iskip(il) == 0) then
      l = lcl(il) + 1
      tv = tfe(il,l) * (1. + tvfa * qf(il,l))
      tpv = tc(il,l) * (1. - qc(il,l) + tvfap1 * qstc(il,l))
      if (zf(il,l) <= zg(il,l - 1) ) then
        dtedz = (tg(il,l - 1) - tg(il,l))/(zg(il,l - 1) - zg(il,l))
        dredz = (qg(il,l - 1) - qg(il,l))/(zg(il,l - 1) - zg(il,l))
        dpdz = (pg(il,l - 1) - pg(il,l))/(zg(il,l - 1) - zg(il,l))
      else
        dtedz = (tg(il,l - 2) - tg(il,l - 1))/(zg(il,l - 2) - zg(il,l - 1))
        dredz = (qg(il,l - 2) - qg(il,l - 1))/(zg(il,l - 2) - zg(il,l - 1))
        dpdz = (pg(il,l - 2) - pg(il,l - 1))/(zg(il,l - 2) - zg(il,l - 1))
      end if
      dhdz = 0.
      drtdz = 0.
      dqsdp = - qstc(il,l)/(pf(il,l) - exp(a - b/tc(il,l)))
      dqsdt = b * qstc(il,l) * (qstc(il,l) + eps1)/(eps1 * tc(il,l) ** 2)
      dtpdz = - (grav + rrl * dqsdp * dpdz - dhdz)/(cpres + rrl * dqsdt)
      drpdz = dqsdp * dpdz + dqsdt * dtpdz
      dbcdz = (tpv/tv) * ((tvfap1 * drpdz - drtdz) &
              /(1. - qc(il,l) + tvfap1 * qstc(il,l)) &
              + dtpdz/tc(il,l) - (tvfa * dredz/(1. + tvfa * qf(il,l)) &
              + dtedz/tfe(il,l))) * grav
      !
      !         *** put bounds on pe and pd.
      !
      mfrat=(max(zf(il,l)/zf(il,l+1),1.))**(1./3.)
      fentmin=log(mfrat)/dz(il,l)
      fentmin=0.
      pe(il,l) = min(max( amu * dbcdz,fentmin),opem2)
      pd(il,l) = min(max( - amu * dbcdz,zero),opem2)
      !
      !         *** set lateral detrainment to zero.
      !
      !            pd(il,l)=0.
    end if
  end do ! loop 50
  do l = ilev,msg + 2, - 1
    do il = 1,ilgg
      if (l < (lcl(il) + 1) .and. l >= ltm(il) &
          .and. iskip(il) == 0) then
        tv = tfe(il,l) * (1. + tvfa * qf(il,l))
        tpv = tc(il,l) * (1. - qc(il,l) + tvfap1 * qstc(il,l))
        dtedz = ( tg(il,l - 1) - tfe(il,l) )/( zg(il,l - 1) - zf(il,l) )
        dredz = ( qg(il,l - 1) - qf(il,l) )/( zg(il,l - 1) - zf(il,l) )
        dpdz = ( pg(il,l - 1) - pf(il,l) )/( zg(il,l - 1) - zf(il,l) )
        dhdz = 0.
        drtdz = 0.
        dqsdp = - qstc(il,l)/(pf(il,l) - exp(a - b/tc(il,l)))
        dqsdt = b * qstc(il,l) * (qstc(il,l) + eps1)/(eps1 * tc(il,l) ** 2)
        dtpdz = - (grav + rrl * dqsdp * dpdz - dhdz)/(cpres + rrl * dqsdt)
        drpdz = dqsdp * dpdz + dqsdt * dtpdz
        dbcdz = (tpv/tv) * ((tvfap1 * drpdz - drtdz) &
                /(1. - qc(il,l) + tvfap1 * qstc(il,l)) &
                + dtpdz/tc(il,l) - (tvfa * dredz/(1. + tvfa * qf(il,l)) &
                + dtedz/tfe(il,l))) * grav
        !
        !         *** put bounds on pe and pd.
        !
        mfrat=(max(zf(il,l)/zf(il,l+1),1.))**(1./3.)
        fentmin=log(mfrat)/dz(il,l)
        fentmin=0.
        pe(il,l) = min(max( amu * dbcdz,fentmin),opem2)
        pd(il,l) = min(max( - amu * dbcdz,zero),opem2)

        !
        !         *** set lateral detrainment to zero.
        !
        !            pd(il,l)=0.
      end if
    end do
  end do ! loop 70
  !
  !     * probability density function and alpha for cloud
  !     * inhomogeneities, expressed in terms of undilute parcel
  !     * properties.
  !
  do l = ilev,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. iskip(il) == 0) then
        !
        !         *** mixing fraction at the edge of the cloud.
        !
        dhdf = hmnf(il,l) - hmnc(il,l)
        dqdf = qf(il,l) - qc(il,l)
        !
        dqsdt = b * qstc(il,l) * (qstc(il,l) + eps1)/(eps1 * tc(il,l) ** 2)
        dtdf = dhdf/(cpres + rrl * dqsdt)
        afmax(il,l) = (qc(il,l) - qstc(il,l))/(dqsdt * dtdf - dqdf)
        afmax(il,l) = max(min(afmax(il,l),one),zero)
        !
        !         *** cloud-top entrainment parameter and horizontally averaged
        !         *** buoyancy in the cloud for an exponentially decaying pdf.
        !
        afc = 0.
        af2c = 0.
        if ( .not.keqprob) then
          if (aphi > 0. ) then
            if (tstar(il,l) /= adef .and. tstar(il,l) > ysmall &
                .and. afmax(il,l) > 0. ) then
              ag = exp( - aphi * tstar(il,l))
              app = ag/(1. - ag)
              aexpf = exp( - app * afmax(il,l))
              if (aexpf == 0. ) then
                afc = 0.
                af2c = 0.
              else if (aexpf == 1. ) then
                afc = .5 * afmax(il,l)
                af2c = (afmax(il,l) ** 2)/3.
              else
                afc = 1./app - afmax(il,l) * aexpf/(1. - aexpf)
                afc = max(min(afc,.5 * afmax(il,l)),zero)
                af2c = 2./app ** 2 - (2. * afmax(il,l)/app &
                       + afmax(il,l) ** 2) * aexpf/(1. - aexpf)
                af2c = max(min(af2c,(afmax(il,l) ** 2)/3.),zero)
              end if
            else if (tstar(il,l) == adef) then
              afc = .5 * afmax(il,l)
              af2c = (afmax(il,l) ** 2)/3.
            else
              afc = 0.
              af2c = 0.
            end if
          end if
        else
          afc = .5 * afmax(il,l)
          af2c = (afmax(il,l) ** 2)/3.
        end if
        if (afc /= 1. ) then
          wrk(il,l) = af2c
          alpha(il,l) = afc/(1. - afc)
        else
          afc = 0.999999
          wrk(il,l) = 0.999999 ** 2
          alpha(il,l) = afc/(1. - afc)
        end if
      end if
    end do
  end do ! loop 80
  !
  !     * cloud core properties of total water and moist static energy.
  !
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. iskip(il) == 0) then
        atl = pe(il,l + 1) - (alpha(il,l + 1)/(1. + alpha(il,l + 1))) &
              * pd(il,l + 1)
        ath = pe(il,l) - (alpha(il,l)/(1. + alpha(il,l))) &
              * pd(il,l)
        if (atl * ath > 0. ) then
          !
          !            *** maximum value of pd. this is based on the assumption
          !            *** that lateral detrainment cannot increase the values
          !            *** of the properties in the cloud core to values above
          !            *** those of the iniitiating parcel of air or decrease
          !            *** the values below zero.
          !
          actmp = qct(il,l + 1) - qg(il,l)
          if (alpha(il,l) /= 0. .and. pd(il,l) /= 0. &
              .and. actmp < 0. ) then
            arat = - actmp/(qg(il,l) * 0.99)
            apdmax = (atl - 2. * log(arat)/dz(il,l) + pe(il,l)) &
                     * ((alpha(il,l) + 1.)/alpha(il,l))
            if (pd(il,l) > apdmax) then
              pd(il,l) = apdmax
              ath = pe(il,l) - (alpha(il,l)/(1. + alpha(il,l))) &
                    * pd(il,l)
            end if
          end if
          if (atl * ath > 0. ) then
            dg(il,l) = exp( - .5 * dz(il,l) * (ath + atl))
            qct(il,l) = qg  (il,l) + (qct(il,l + 1) -  qg(il,l)) &
                        * dg(il,l)
            hct(il,l) = hmng(il,l) + (hct(il,l + 1) - hmng(il,l)) &
                        * dg(il,l)
          else
            qct(il,l) = qct(il,l + 1)
            hct(il,l) = hct(il,l + 1)
          end if
        else
          qct(il,l) = qct(il,l + 1)
          hct(il,l) = hct(il,l + 1)
        end if
      end if
    end do
  end do ! loop 140
  !
  !     * obtain temperature of cloud core from moist static energy.
  !
  do il = 1,ilgg
    ltm(il) = lcl(il) + 1
  end do ! loop 160
  call tincld3(tc,ilg,ilev,msg,1,ilgg,ltm,tdry,hct,qct,qstc,zf, &
               pf,rrl,grav,cpres,eps1,eps2,a,b,iskip)
  !
  !     * cloud core dry static energy.
  !
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. iskip(il) == 0) then
        dct(il,l) = hct(il,l) - rrl * qstc(il,l)
      end if
    end do
  end do ! loop 180
  !
  !     * derived cloud properties.
  !
  do l = ilev,msg + 2, - 1
    do il = 1,ilgg
      if (l <= (lcl(il) + 1) .and. iskip(il) == 0) then
        !
        !         *** mixing fraction at the edge of the cloud.
        !
        dhdf = hmnf(il,l) - hct(il,l)
        dqdf = qf(il,l) - qct(il,l)
        if (tc(il,l) > 0. ) then
          dqsdt = b * qstc(il,l) * (qstc(il,l) + eps1)/(eps1 * tc(il,l) ** 2)
        else
          dqsdt = 0.
        end if
        dtdf = dhdf/(cpres + rrl * dqsdt)
        afmax(il,l) = (qct(il,l) - qstc(il,l))/(dqsdt * dtdf - dqdf)
        afmax(il,l) = max(min(afmax(il,l),one),zero)
        !
        !         *** put an upper bound on alpha if fc exceeds afmax.
        !
        alphar = alpha(il,l)/(1. + alpha(il,l))
        afc = max(min(alphar,afmax(il,l)),zero)
        af2c = max(min(wrk(il,l),afmax(il,l) ** 2),zero)
        alpha(il,l) = afc/(1. - afc)
        !
        !         *** mean buoyancy in the cloud.
        !
        atc = tc(il,l) + dtdf * afc
        atqc = tc(il,l) * qct (il,l) + (dtdf * qct (il,l) &
               + dqdf      * tc(il,l)) * afc + dtdf   * dqdf * af2c
        atqsc = tc(il,l) * qstc(il,l) + (dtdf * qstc(il,l) &
                + dqsdt * dtdf * tc(il,l)) * afc + dtdf ** 2 * dqsdt * af2c
        tpv = atc - atqc + tvfap1 * atqsc
        tv = tfe(il,l) * (1. + tvfa * qf(il,l))
        buoy(il,l) = grav * ( tpv - tv)/( tv * (1. + ap_vmasfc) )
        !
        !         *** liquid water content (without precipitation).
        !
        qlct(il,l) = max(qct(il,l) - qstc(il,l),0. * qct(il,l))
      end if
    end do
  end do ! loop 220
  !
  !     * mean and vertical gradient of cloud-top entrainment parameter.
  !
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. iskip(il) == 0) then
        alphm(il,l) = .5 * ( alpha(il,l) + alpha(il,l + 1) )
      end if
    end do
  end do ! loop 280
  do il = 1,ilgg
    if (iskip(il) == 0) then
      l = lcl(il) + 1
      dadzf(il,l) = ( alpha(il,l - 1) - alpha(il,l) ) &
                    /(zf(il,l - 1) -   zf(il,l) )
    end if
  end do ! loop 300
  do l = ilev,msg + 3, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. iskip(il) == 0) then
        dadzf(il,l) = 2. * ( alphm(il,l - 1) - alphm(il,l) ) &
                      /(zf(il,l - 1) - zf(il,l + 1) )
      end if
    end do
  end do ! loop 320
  do il = 1,ilgg
    if (iskip(il) == 0) then
      l = msg + 2
      dadzf(il,l) = ( alpha(il,l) - alpha(il,l + 1) ) &
                    /(zf(il,l) -   zf(il,l + 1) )
    end if
  end do ! loop 330
  !
  !     * horizontally averaged vertical velocity.
  !
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. iskip(il) == 0) then
        atl = pe(il,l + 1) - (alpha(il,l + 1)/(1. + alpha(il,l + 1))) &
              * pd(il,l + 1)
        ath = pe(il,l) - (alpha(il,l)/(1. + alpha(il,l))) &
              * pd(il,l)
        ath = ath + dadzf(il,l)/(1. + alpha(il,l))
        atl = atl + dadzf(il,l + 1)/(1. + alpha(il,l + 1))
        if (wc(il,l + 1) < 0. ) then
          atmp = adef
        else if (atl * ath <= 0. ) then
          atmp = .5 * dz(il,l) * (buoy(il,l) + buoy(il,l + 1))
          atmp = wc(il,l + 1) ** 2 + 2. * atmp/(1. + alphm(il,l))
        else
          dgt = dz(il,l) * (ath + atl)
          plyh = buoy(il,l)/(ath * (1. + alpha(il,l)))
          plyl = buoy(il,l + 1)/(atl * (1. + alpha(il,l + 1)))
          dpldg = ( plyh - plyl)/dgt
          atmp = plyh - dpldg + (dpldg + wc(il,l + 1) ** 2 - plyl)/exp(dgt)
        end if
        wc(il,l) = sign(sqrt(abs(atmp)),atmp)
      end if
    end do
  end do ! loop 340
  !
  !     * skip pathological :: case.
  !
  do il = 1,ilgg
    l = lcl(il)
    wthres = dzo(il,l - 1)/max(dto,tfhun)
    if (wc(il,l) <= wthres .and. iskip(il) == 0) iskip(il) = 2
  end do ! loop 350
  !
  !     * assign top of cloud layer to level of neutral buoyancy (lnb).
  !     * the lnb is defined as the first level at which the cloudy air
  !     * is neutrally buoyant below that level at which the mean vertical
  !     * velocity in the cloud drops to zero.
  !
  ldef = ilev
  do il = 1,ilgg
    lnb(il) = ldef
    ltm(il) = ldef
    fct(il) = 0.
  end do ! loop 360
  do l = ilevm - 1,msg + 2, - 1
    do il = 1,ilgg
      if (l < lcl(il) .and. ltm(il) == ldef &
          .and. iskip(il) == 0) then
        wthres = dzo(il,l - 1)/max(dto,tfhun)
        if (wc(il,l) <= wthres .and. wc(il,l + 1) > wthres) then
          ltm(il) = l + 1
          fct(il) = (wthres - wc(il,l))/(wc(il,l + 1) - wc(il,l))
        else if (wc(il,l + 1) <= wthres .and. (l + 1) < lcl(il)) then
          ltm(il) = l + 2
          fct(il) = 0.
        end if
      end if
    end do
  end do ! loop 370
  do il = 1,ilgg
    if (lnb(il) == ldef .and. iskip(il) == 0) then
      if (ltm(il) /= ldef) then
        lnb(il) = ltm(il)
      else
        iskip(il) = 4
      end if
    end if
  end do ! loop 380
  !
  !     * calculate properties at top of the cloud.
  !
  do il = 1,ilgg
    if (iskip(il) == 0) then
      l = lnb(il) - 1
      buoy (il,l) = fct(il) * buoy (il,l + 1) + (1. - fct(il)) * buoy (il,l)
      pf   (il,l) = fct(il) * pf   (il,l + 1) + (1. - fct(il)) * pf   (il,l)
      zf   (il,l) = fct(il) * zf   (il,l + 1) + (1. - fct(il)) * zf   (il,l)
      dz   (il,l) = zf(il,l) - zf(il,l + 1)
      wc   (il,l) = fct(il) * wc   (il,l + 1) + (1. - fct(il)) * wc   (il,l)
      wc   (il,l) = max(wc(il,l),0. * wc(il,l))
      qstc (il,l) = fct(il) * qstc (il,l + 1) + (1. - fct(il)) * qstc (il,l)
      qlct (il,l) = fct(il) * qlct (il,l + 1) + (1. - fct(il)) * qlct (il,l)
      qf   (il,l) = fct(il) * qf   (il,l + 1) + (1. - fct(il)) * qf   (il,l)
      hmnf (il,l) = fct(il) * hmnf (il,l + 1) + (1. - fct(il)) * hmnf (il,l)
      tc   (il,l) = fct(il) * tc   (il,l + 1) + (1. - fct(il)) * tc   (il,l)
      tfe  (il,l) = fct(il) * tfe  (il,l + 1) + (1. - fct(il)) * tfe  (il,l)
      rhoa (il,l) = fct(il) * rhoa (il,l + 1) + (1. - fct(il)) * rhoa (il,l)
      alpha(il,l) = fct(il) * alpha(il,l + 1) + (1. - fct(il)) * alpha(il,l)
      pe   (il,l) = fct(il) * pe   (il,l + 1) + (1. - fct(il)) * pe   (il,l)
      pd   (il,l) = fct(il) * pd   (il,l + 1) + (1. - fct(il)) * pd   (il,l)
      atl = pe(il,l + 1) - (alpha(il,l + 1)/(1. + alpha(il,l + 1))) &
            * pd(il,l + 1)
      ath = pe(il,l) - (alpha(il,l)/(1. + alpha(il,l))) &
            * pd(il,l)
      if (atl * ath > 0. ) then
        dg(il,l) = exp( - .5 * dz(il,l) * (ath + atl))
      else
        dg(il,l) = 1.
      end if
    end if
  end do ! loop 385
  if (itrac /= 0) then
    do n = 1,ntrac
      do il = 1,ilgg
        if (iskip(il) == 0) then
          l = lnb(il) - 1
          xf (il,l,n) =    fct(il) * xf (il,l + 1,n) &
                        + (1. - fct(il)) * xf (il,l,n)
        end if
      end do
    end do ! loop 390
  end if
  !
  !     * condensation rate.
  !
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. l >= (lnb(il) - 1) &
          .and. iskip(il) == 0) then
        atl = pe(il,l + 1) - (alpha(il,l + 1)/(1. + alpha(il,l + 1))) &
              * pd(il,l + 1)
        ath = pe(il,l) - (alpha(il,l)/(1. + alpha(il,l))) &
              * pd(il,l)
        if (atl * ath > 0. .and. dg(il,l) /= 1.) then
          apa = .5 * (wc(il,l + 1) * atl + wc(il,l) * ath)
          cond(il,l) = - apa * ((qstc(il,l) - dg(il,l) * qstc(il,l + 1)) &
                       /(1. - dg(il,l)) - qg(il,l))
        else
          dt = 2. * dz(il,l)/(wc(il,l + 1) + wc(il,l))
          cond(il,l) = - (qstc(il,l) - qstc(il,l + 1))/dt
        end if
      end if
    end do
  end do ! loop 395
  !
  !     * preliminary concentrations for calculation of
  !     * droplet number concentration in autoconversion.
  !
  do n = 1,ntrac
    if ( ((n == iso4) .or. (n == issa) .or. (n == issc)) &
        .and. modl_tracers(n)%phs > 0) then
      do l = ilevm,msg + 2, - 1
        do il = 1,ilgg
          if (l <= lcl(il) .and. l >= (lnb(il) - 1) &
              .and. iskip(il) == 0) then
            atl = pe(il,l + 1) - (alpha(il,l + 1)/(1. + alpha(il,l + 1))) &
                  * pd(il,l + 1)
            ath = pe(il,l) - (alpha(il,l)/(1. + alpha(il,l))) &
                  * pd(il,l)
            if (atl * ath > 0. .and. dg(il,l) /= 1.) then
              apa = .5 * (wc(il,l + 1) * atl + wc(il,l) * ath)
              apb = 1. - dg(il,l)
              xct(il,l,n) = apa * (xg(il,l,n) + (xct(il,l + 1,n) &
                            - xg(il,l,n)) * dg(il,l)) &
                            /(apa + apb * ru(il,l,n))
              xct(il,l,n) = max(xct(il,l,n),zero)
            else
              dt = 2. * dz(il,l)/(wc(il,l + 1) + wc(il,l))
              xct(il,l,n) = xct(il,l + 1,n)/(1. + dt * ru(il,l,n))
            end if
          end if
        end do
      end do ! loop 397
    end if
  end do ! loop 396
  !
  !     * mass scaling factor. assume that all sulphate aerosol
  !     * is in the form of so4.
  !
  so4mass = 96.058/32.064
  ssamass = 22.990/58.443
  sscmass = 22.990/58.443
  !
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. l >= (lnb(il) - 1) &
          .and. qlct(il,l) > 0. .and. iskip(il) == 0) then
        atl = pe(il,l + 1) - (alpha(il,l + 1)/(1. + alpha(il,l + 1))) &
              * pd(il,l + 1)
        ath = pe(il,l) - (alpha(il,l)/(1. + alpha(il,l))) &
              * pd(il,l)
        !
        if (.not. switch_pla) then
          zrho0 = 100. * pf(il,l)/(rgas * tfe(il,l))
          cso4 = xct(il,l,iso4) * so4mass * zrho0 * 1.e+09
          css = xct(il,l,issa) * ssamass * zrho0 * 1.e+09 &
                + xct(il,l,issc) * sscmass * zrho0 * 1.e+09
          suraer = cso4 + 0.27 * css
          pcdnc = ap_cdnc_fac * cso4 ** ap_cdnc_exp
          pcdnc = max(1.e+06 * pcdnc,zcdnmin)
        else
          pcdnc = 1.e+08
        end if
        scdn(ishall(il),l) = pcdnc
        autcf = (zcraut * 6.e+28 * yapn * (pcdnc &
                * 1.e-06) ** ( - 3.3) * (1.e-03 * rhoa(il,l)) ** yautex) &
                /rhoa(il,l)
        !
        !           * account for cloud inhomogeneity. this is based
        !           * ON BEHENG'S FORMULATION OF THE AUTOCONVERSION RATE.

        if ( .not.keqprob) then
          apa = 1.
          if (aphi > 0. ) then
            if (tstar(il,l) /= adef .and. tstar(il,l) > ysmall &
                .and. afmax(il,l) > 0. ) then
              ag = exp( - aphi * tstar(il,l))
              if (ag > 23.1/(23.1 + afmax(il,l)) ) then
                aexpf = 1.e-10
              else
                app = ag/(1. - ag)
                aexpf = exp( - app * afmax(il,l))
              end if
              if (abs(aexpf) <= 1.e-10) then
                apa = 1.
              else if (aexpf == 1. ) then
                apa = apa0
              else
                apdf0 = app/(1. - aexpf)
                atempo = yfpa + app * afmax(il,l)
                aetmp = yefpa/aexpf
                if (atempo < ycuth .and. atempo > ycutl &
                    ) then
                  apa = yfpb/6.
                else
                  apa = yfpb * zinte(aetmp,atempo)
                end if
                atempo = app * afmax(il,l)
                aetmp = 1./aexpf
                if (atempo < ycuth .and. atempo > ycutl &
                    ) then
                  apa = apa - yfpc/6.
                else
                  apa = apa - yfpc * zinte(aetmp,atempo)
                end if
                apa = apa * aexpf * afmax(il,l) * apdf0
              end if
            else if (tstar(il,l) == adef) then
              apa = apa0
            else
              apa = 1.
            end if
          end if
        else
          apa = apa0
        end if
        if (apa < 0.) then
          print * , '0apa = ',apa
          call abort
        end if
        autcf = autcf * apa
        !
        if (atl * ath > 0. .and. dg(il,l) /= 1.) then
          apa = .5 * (wc(il,l + 1) * atl + wc(il,l) * ath)
          apb = (1. - dg(il,l))/apa
          apc = - (1. - dg(il,l)) * cond(il,l)/apa - dg(il,l) * qlct(il,l + 1)
          qlct(il,l) = (1. - dg(il,l)) * cond(il,l)/apa &
                       + dg(il,l) * qlct(il,l + 1)
          qlct(il,l) = min(qlct(il,l) &
                       ,(max( - apc/(apb * autcf),zero)) ** (1/yautex))
          !
          !            *** first iteration.
          !
          auto(il,l) = sign(autcf * abs(qlct(il,l)) ** yautex,qlct(il,l))
          afun = qlct(il,l) + apc + apb * auto(il,l)
          if (qlct(il,l) > (1./(apb * autcf)) ** (1./(yautex - 1.)) &
              ) then
            adfun = autcf/(yautex * auto(il,l)/qlct(il,l)) + apb * autcf
            qlct(il,l) = (auto(il,l)/autcf - afun/adfun) ** (1./yautex)
          else if (qlct(il,l) /= 0. ) then
            adfun = 1. + yautex * apb * auto(il,l)/qlct(il,l)
            qlct(il,l) = qlct(il,l) - afun/adfun
          else
            qlct(il,l) = qlct(il,l) - afun
          end if
          qlct(il,l) = min(qlct(il,l) &
                       ,(max( - apc/(apb * autcf),zero)) ** (1/yautex))
          !
          !            *** second iteration.
          !
          auto(il,l) = sign(autcf * abs(qlct(il,l)) ** yautex,qlct(il,l))
          afun = qlct(il,l) + apc + apb * auto(il,l)
          if (qlct(il,l) > (1./(apb * autcf)) ** (1./(yautex - 1.)) &
              ) then
            adfun = autcf/(yautex * auto(il,l)/qlct(il,l)) + apb * autcf
            qlct(il,l) = (auto(il,l)/autcf - afun/adfun) ** (1./yautex)
          else if (qlct(il,l) /= 0. ) then
            adfun = 1. + yautex * apb * auto(il,l)/qlct(il,l)
            qlct(il,l) = qlct(il,l) - afun/adfun
          else
            qlct(il,l) = qlct(il,l) - afun
          end if
          qlct(il,l) = min(qlct(il,l) &
                       ,(max( - apc/(apb * autcf),zero)) ** (1/yautex))
          !
          !            *** third iteration.
          !
          auto(il,l) = sign(autcf * abs(qlct(il,l)) ** yautex,qlct(il,l))
          afun = qlct(il,l) + apc + apb * auto(il,l)
          if (qlct(il,l) > (1./(apb * autcf)) ** (1./(yautex - 1.)) &
              ) then
            adfun = autcf/(yautex * auto(il,l)/qlct(il,l)) + apb * autcf
            qlct(il,l) = (auto(il,l)/autcf - afun/adfun) ** (1./yautex)
          else if (qlct(il,l) /= 0. ) then
            adfun = 1. + yautex * apb * auto(il,l)/qlct(il,l)
            qlct(il,l) = qlct(il,l) - afun/adfun
          else
            qlct(il,l) = qlct(il,l) - afun
          end if
          qlct(il,l) = min(qlct(il,l) &
                       ,(max( - apc/(apb * autcf),zero)) ** (1/yautex))
        else
          dt = 2. * dz(il,l)/(wc(il,l) + wc(il,l + 1))
          qlct(il,l) = qlct(il,l + 1) + dt * cond(il,l)
          qlct(il,l) = min(qlct(il,l),(max((qlct(il,l + 1) &
                       + dt * cond(il,l))/(dt * autcf),zero)) ** (1/yautex))
          !
          !            *** first iteration.
          !
          auto(il,l) = sign(autcf * abs(qlct(il,l)) ** yautex,qlct(il,l))
          afun = qlct(il,l) - qlct(il,l + 1) + dt * (auto(il,l) - cond(il,l))
          if (qlct(il,l) > (1./(dt * autcf)) ** (1./(yautex - 1.)) &
              ) then
            adfun = autcf/(yautex * auto(il,l)/qlct(il,l)) + dt * autcf
            qlct(il,l) = (auto(il,l)/autcf - afun/adfun) ** (1./yautex)
          else if (qlct(il,l) /= 0. ) then
            adfun = 1. + yautex * dt * auto(il,l)/qlct(il,l)
            qlct(il,l) = qlct(il,l) - afun/adfun
          else
            qlct(il,l) = qlct(il,l) - afun
          end if
          qlct(il,l) = min(qlct(il,l),(max((qlct(il,l + 1) &
                       + dt * cond(il,l))/(dt * autcf),zero)) ** (1/yautex))
          !
          !            *** second iteration.
          !
          auto(il,l) = sign(autcf * abs(qlct(il,l)) ** yautex,qlct(il,l))
          afun = qlct(il,l) - qlct(il,l + 1) + dt * (auto(il,l) - cond(il,l))
          if (qlct(il,l) > (1./(dt * autcf)) ** (1./(yautex - 1.)) &
              ) then
            adfun = autcf/(yautex * auto(il,l)/qlct(il,l)) + dt * autcf
            qlct(il,l) = (auto(il,l)/autcf - afun/adfun) ** (1./yautex)
          else if (qlct(il,l) /= 0. ) then
            adfun = 1. + yautex * dt * auto(il,l)/qlct(il,l)
            qlct(il,l) = qlct(il,l) - afun/adfun
          else
            qlct(il,l) = qlct(il,l) - afun
          end if
          qlct(il,l) = min(qlct(il,l),(max((qlct(il,l + 1) &
                       + dt * cond(il,l))/(dt * autcf),zero)) ** (1/yautex))
          !
          !            *** third iteration.
          !
          auto(il,l) = sign(autcf * abs(qlct(il,l)) ** yautex,qlct(il,l))
          afun = qlct(il,l) - qlct(il,l + 1) + dt * (auto(il,l) - cond(il,l))
          if (qlct(il,l) > (1./(dt * autcf)) ** (1./(yautex - 1.)) &
              ) then
            adfun = autcf/(yautex * auto(il,l)/qlct(il,l)) + dt * autcf
            qlct(il,l) = (auto(il,l)/autcf - afun/adfun) ** (1./yautex)
          else if (qlct(il,l) /= 0. ) then
            adfun = 1. + yautex * dt * auto(il,l)/qlct(il,l)
            qlct(il,l) = qlct(il,l) - afun/adfun
          else
            qlct(il,l) = qlct(il,l) - afun
          end if
          qlct(il,l) = min(qlct(il,l),(max((qlct(il,l + 1) &
                       + dt * cond(il,l))/(dt * autcf),zero)) ** (1/yautex))
        end if
        qlct(il,l) = max(qlct(il,l),zero)
        auto(il,l) = max(auto(il,l),zero)
      end if
    end do
  end do ! loop 400
  !
  !     * allow only non-zero liquid water below top of the cloud.
  !
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l < lcl(il) .and. l >= lnb(il) .and. iskip(il) == 0 &
          .and. qlct(il,l) == 0.  ) then
        lnb(il) = l + 1
        fct(il) = 0.
      end if
    end do
  end do ! loop 405
  !
  !     * total cloud water content after precipitation has been
  !     * accounted for.
  !
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. l >= (lnb(il) - 1) &
          .and. iskip(il) == 0) then
        qct(il,l) = qstc(il,l) + qlct(il,l)
      end if
    end do
  end do ! loop 410
  !
  !     * horizonally averaged cloud properties.
  !
  do l = ilev,msg + 2, - 1
    do il = 1,ilgg
      if (l <= (lcl(il) + 1) .and. l >= (lnb(il) - 1) &
          .and. iskip(il) == 0) then
        dhdf = hmnf(il,l) - hct(il,l)
        dqdf = qf(il,l) - qct(il,l)
        if (tc(il,l) > 0. ) then
          dqsdt = b * qstc(il,l) * (qstc(il,l) + eps1)/(eps1 * tc(il,l) ** 2)
        else
          dqsdt = 0.
        end if
        dtdf = dhdf/(cpres + rrl * dqsdt)
        afc = alpha(il,l)/(1. + alpha(il,l))
        qlwc(il,l) = max(qct(il,l) - qstc(il,l) + (dqdf - dqsdt * dtdf) * afc &
                     ,0. * qct(il,l))
      end if
    end do
  end do
  !
  do l = ilev,msg + 2, - 1
    do il = 1,ilgg
      if (l <= (lcl(il) + 1) .and. l >= (lnb(il) - 1) &
          .and. iskip(il) == 0) then
        qc  (il,l) = ( qct(il,l) + alpha(il,l) * qf(il,l) ) &
                     /(1. + alpha(il,l) )
        hmnc(il,l) = ( hct(il,l) + alpha(il,l) * hmnf(il,l) ) &
                     /(1. + alpha(il,l) )
      end if
    end do
  end do ! loop 415
  !
  !     * in-cloud mixing ratios of chemical tracers.
  !
  kchem = .false.
  if (itrac /= 0) then
    kchem = .true.
    !
    !      *** non-reactive tracers.
    !
    do n = 1,ntrac
      if (.not. switch_pla) then
        krit1 = modl_tracers(n)%phs > 0 &
                .and. ( (n /= iso2 .and. n /= iso4 .and. n /= ihpo) &
                .or. .not.kchem)
      else
        krit1 = modl_tracers(n)%phs > 0
      end if
      if (krit1) then
        do l = ilevm,msg + 2, - 1
          do il = 1,ilgg
            if (l <= lcl(il) .and. l >= (lnb(il) - 1) &
                .and. iskip(il) == 0) then
              atl = pe(il,l + 1) - (alpha(il,l + 1)/(1. + alpha(il,l + 1))) &
                    * pd(il,l + 1)
              ath = pe(il,l) - (alpha(il,l)/(1. + alpha(il,l))) &
                    * pd(il,l)
              !
              !                    *** preliminary scavenging rates in 1/s.
              !
              alwcvmr = (     beta * qlct(il,l + 1) * rhoa(il,l + 1) &
                        + (1. - beta) * qlct(il,l) * rhoa(il,l)) &
                        /yrhowat
              if (l < lcl(il) .and. wc(il,l) > 0. &
                  .and. alwcvmr > yeps) then
                apa = beta * qlct(il,l + 1) + (1. - beta) * qlct(il,l)
                apb = beta * auto(il,l + 1) + (1. - beta) * auto(il,l)
                !
                if (.not. switch_pla) then
                  krit2 = modl_tracers(n)%cch == - 1
                else
                  krit2 = modl_tracers(n)%cch == - 1 .or. n == ihpo
                end if
                if (krit2) then
                  rufac = asrphob
                else if (modl_tracers(n)%cch == 1) then
                  rufac = asrso4
                else
                  rufac = 0.
                end if
                ru (il,l,n) = rufac * apb/apa
              end if
              if (atl * ath > 0. .and. dg(il,l) /= 1.) then
                apa = .5 * (wc(il,l + 1) * atl + wc(il,l) * ath)
                apb = 1. - dg(il,l)
                xct(il,l,n) = apa * (xg(il,l,n) + (xct(il,l + 1,n) &
                              - xg(il,l,n)) * dg(il,l)) &
                              /(apa + apb * ru(il,l,n))
                xct(il,l,n) = max(xct(il,l,n),zero)
              else
                dt = 2. * dz(il,l)/(wc(il,l + 1) + wc(il,l))
                xct(il,l,n) = xct(il,l + 1,n)/(1. + dt * ru(il,l,n))
              end if
              ru (il,l,n) = ru(il,l,n) * xct(il,l,n)
            end if
          end do
        end do ! loop 430
      end if
    end do ! loop 420

    if (switch_gas_chem) then
!   Calculate the fraction of each soluble species in the aqueous phase
!   for the gas-phase chemistry chemical species.
!   NB: The cloud liquid water (alwcvmr) is unitless or L H2O/L air.
!   Gas constant in units suitable for use in the aqueous phase:
!   0.082057 atm. L /(mole K)

      aqfrac(:,:,:) = 0.0
      rgcnst = 0.082057
      tinv1 = 1.0/298.0

      do n = 1, jpwetr
        do l = ilevm, msg+2, -1
          do il = 1, ilgg
            if (l <= lcl(il) .and. l >= (lnb(il)-1) .and. iskip(il) == 0 ) then
              atl=pe(il,l+1)-(alpha(il,l+1)/(1.+alpha(il,l+1))) *pd(il,l+1)
              ath=pe(il,l  )-(alpha(il,l  )/(1.+alpha(il,l  ))) *pd(il,l  )

  !           Preliminary scavenging rates in 1/S.
              alwcvmr = ( beta * qlct(il,l+1) * rhoa(il,l+1)  &
                      + (1.0 - beta) * qlct(il,l) * rhoa(il,l)) / yrhowat

              if (l < lcl(il) .and. wc(il,l) > 0.0 .and. alwcvmr > yeps) then
                apa = beta * qlct(il,l+1) + (1.-beta) * qlct(il,l)
                apb = beta * auto(il,l+1) + (1.-beta) * auto(il,l)

                if (chnrya(n) > 0.0) then
                  chenry = chnrya(n) *  &
                           exp( chnryb(n)*(1.0/tfe(il,l) - tinv1) )
                  aqfrac(il,l,n) = 1.0 - 1.0/  &
                                   (alwcvmr*chenry*rgcnst*tfe(il,l) + 1.0)
                else
                  aqfrac(il,l,n) = 0.99
                endif
                ru(il,l,n) = aqfrac(il,l,n) * apb / apa
              endif

              if (atl*ath > 0.0 .and. dg(il,l) /= 1.0) then
                apa = 0.5 * (wc(il,l+1)*atl + wc(il,l)*ath)
                apb= 1.0 - dg(il,l)
                xct(il,l,n) = apa * ( xg(il,l,n) + (xct(il,l+1,n) &
                            - xg(il,l,n))*dg(il,l) ) / (apa+apb*ru(il,l,n))
                xct(il,l,n) = max(xct(il,l,n),zero)
              else
                dt = 2.0 * dz(il,l) / (wc(il,l+1) + wc(il,l))
                xct(il,l,n) = xct(il,l+1,n) / (1.+dt*ru(il,l,n))
              endif
              ru(il,l,n) = ru(il,l,n) * xct(il,l,n)
            endif

          enddo
        enddo
      enddo
    endif  ! end conditional on switch_gas_chem

    if (.not. switch_pla) then
      !
      !        * s(iv) oxidation. chemical sources/sinks are considered
      !        * for sulphur dioxide, hydrogen peroxide, ozone. they
      !        * are only applied if all of these three tracers plus
      !        * sulphate are available. the corresponding sulphate
      !        * production rate is given by af1*[o3]*[so2]+af2*[h2o2]*[so2]
      !        * (in kg-sulphur/kg-air/sec), where the concentrations
      !        * refer to the total (gas phase + dissolved) species (in
      !        * kg-sulphur/kg-air).
      !
      if (kchem) then
        !
        !         *** HENRY'S LAW CONSTANTS AT AMBIENT TEMPERATURES.
        !
        call oequip2(ilg,ilev,neqp,msg + 2,1,ilgg,achpa,tfe)
        !
        !         *** mixing ratios of chemical species at next level above.
        !
        do l = ilevm,msg + 2, - 1
          do il = 1,ilgg
            !
            !              * initialize work fields.
            !
            amhval(il) = 0.
            !
            if (l <= lcl(il) .and. l >= (lnb(il) - 1) &
                .and. iskip(il) == 0) then
              atl = pe(il,l + 1) - (alpha(il,l + 1)/(1. + alpha(il,l + 1))) &
                    * pd(il,l + 1)
              ath = pe(il,l) - (alpha(il,l)/(1. + alpha(il,l))) &
                    * pd(il,l)
              af1 = 0.
              af2 = 0.
              dgn = dg(il,l)
              so2t = max(xg(il,l,iso2) &
                     + (xct(il,l + 1,iso2) - xg(il,l,iso2)) * dgn,zero)
              hpot = max(xg(il,l,ihpo) &
                     + (xct(il,l + 1,ihpo) - xg(il,l,ihpo)) * dgn,zero)
              so4t = max(xg(il,l,iso4) &
                     + (xct(il,l + 1,iso4) - xg(il,l,iso4)) * dgn,zero)
              !
              !               *** volume fraction of cloud liquid water (in m^3/m^3).
              !
              alwcvmr = (     beta * qlct(il,l + 1) * rhoa(il,l + 1) &
                        + (1. - beta) * qlct(il,l) * rhoa(il,l)) &
                        /yrhowat
              if (l < lcl(il) .and. wc(il,l) > 0. &
                  .and. alwcvmr > yeps) then
                !
                !                  *** reaction rates af1 and af2 (in litre/mol/sec).
                !                  *** the ph and concentrations relevant to af1 and af2
                !                  *** are obtained from linear inerpolation of the
                !                  *** results at the level below and at the actual
                !                  *** level under the assumption that in-cloud oxidatio
                !                  *** can be omitted in the calculation of the values a
                !                  *** the actual level.
                !
                !                    total (gas + aq. phase) concentrations.
                !                    conversion kg-s/kg -> mol/l.
                !
                amr2m = (beta * rhoa(il,l + 1) + (1. - beta) * rhoa(il,l)) &
                        /(ysmass * ycom3l)
                agtso2 = amr2m * (    beta * xct(il,l + 1,iso2) &
                         + (1. - beta) * so2t)
                agtso4 = amr2m * (  beta * xct (il,l + 1,iso4) &
                         + (1. - beta) * so4t)
                ahno3 = max(zero,xga(il,l,ihno3) &
                        + (xcta(il,l + 1,ihno3) - xga(il,l,ihno3)) * dgn)
                agthno3 = amr2m * (  beta * xcta(il,l + 1,ihno3) &
                          + (1. - beta) * ahno3)
                anh3 = max(zero,xga(il,l,inh3) &
                       + (xcta(il,l + 1,inh3) - xga(il,l,inh3)) * dgn)
                agtnh3 = amr2m * (  beta * xcta(il,l + 1,inh3) &
                         + (1. - beta) * anh3)
                aco2 = max(zero,xga(il,l,ico2) &
                       + (xcta(il,l + 1,ico2) - xga(il,l,ico2)) * dgn)
                agtco2 = amr2m * (  beta * xcta(il,l + 1,ico2) &
                         + (1. - beta) * aco2)
                !
                !                    sodium molarity (mol/l-water).
                !
                amna = 0./alwcvmr
                !
                !                    chlorine molarity (mol/l-water).
                !
                amcl  = max(amna - 2.e-06,zero)
                agthcl = amcl * alwcvmr
                !
                !                  *** initial guess for ph.
                !
                !                    initial molarities in cloud water.
                !
                amso3 = 0.                  ! so3(2-)
                amnh4 = agtnh3 /alwcvmr      ! nh4(+)
                amno3 = agthno3/alwcvmr      ! no3(-)
                amso4 = agtso4 /alwcvmr      ! so4(2-)
                !
                !                    initial guess h+ molarity from initial ion
                !                    molarities.
                !
                adelta = amno3 + 2. * (amso4 + amso3) + amcl - amnh4 - amna
                afoh = 1.e-14
                amh = 0.5 * ( adelta + sqrt(adelta ** 2 + 4. * (afoh &
                      + achpa(il,l,2) * agtso2 + achpa(il,l,5) * agtco2)) )
                amh = max(min(amh,opem1),opem10)
                !
                !                    equilibrium parameters for soluble species.
                !
                atval = achpa(il,l,1) + achpa(il,l,2)/amh &
                        + achpa(il,l,3)/amh ** 2
                afras = 1./( 1. + alwcvmr * atval)
                afnh4 = 1./( 1. + agtnh3/(1./achpa(il,l,9) &
                        + alwcvmr * amh) )
                afno3 = agthno3/( 1./achpa(il,l,8) + alwcvmr/amh)
                !
                !                    first iteration h+ molarity calculation.
                !
                afcl = agthcl/( 1./achpa(il,l,10) + alwcvmr/amh)
                afhso = agtso2 * afras * achpa(il,l,2)
                afco3 = agtco2 * achpa(il,l,5)
                amso3 = ( agtso2 * afras * achpa(il,l,3) )/amh ** 2
                adelta = afnh4 * ( 2. * (amso4 + amso3) - amna)
                amh = 0.5 * ( adelta + sqrt(adelta ** 2 + 4. * afnh4 * (afoh &
                      + afco3 + afhso + afno3 + afcl)) )
                amh = max(min(amh,opem1),opem10)
                atval = achpa(il,l,1) + achpa(il,l,2)/amh &
                        + achpa(il,l,3)/amh ** 2
                afras = 1./( 1. + alwcvmr * atval)
                afnh4 = 1./( 1. + agtnh3/(1./achpa(il,l,9) &
                        + alwcvmr * amh) )
                afno3 = agthno3/( 1./achpa(il,l,8) + alwcvmr/amh)
                !
                !                    second iteration h+ molarity calculation.
                !
                afcl = agthcl/( 1./achpa(il,l,10) + alwcvmr/amh)
                afhso = agtso2 * afras * achpa(il,l,2)
                afco3 = agtco2 * achpa(il,l,5)
                amso3 = ( agtso2 * afras * achpa(il,l,3) )/amh ** 2
                adelta = afnh4 * ( 2. * (amso4 + amso3) - amna)
                amh = 0.5 * ( adelta + sqrt(adelta ** 2 + 4. * afnh4 * (afoh &
                      + afco3 + afhso + afno3 + afcl)) )
                amh = max(min(amh,opem1),opem10)
                atval = achpa(il,l,1) + achpa(il,l,2)/amh &
                        + achpa(il,l,3)/amh ** 2
                afras = 1./( 1. + alwcvmr * atval)
                !
                amhval(il) = amh
                !
                !                    ozone oxidation parameter (in litre-air/mol/sec).
                !
                atvo3 = 1./( 1. + alwcvmr * achpa(il,l,7) )
                af1 = ( achpa(il,l,11) + achpa(il,l,12)/amh) * afras &
                      * atval * atvo3 * achpa(il,l,7) * alwcvmr
                !
                !                    hydrogen peroxide oxidation parameter
                !                    (in litre-air/mol/sec).
                !
                afrah = 1./( 1. + alwcvmr * achpa(il,l,6) )
                af2 = ( achpa(il,l,13)/(0.1 + amh) ) * afras &
                      * achpa(il,l,1) * afrah * achpa(il,l,6) * alwcvmr
                !
                !                  *** conversion from litre/mol/sec to
                !                  *** kg-air/kg-sulphur/sec.
                !
                af1 = af1 * amr2m
                af2 = af2 * amr2m
                !
                !                  *** scavenging ratios.
                !
                asrso2 = max( 1. - afras, zero)
                asrhpo = max( 1. - afrah, zero)
                asro3 = max( 1. - atvo3, zero)
                asrnh3 = max( alwcvmr * amh * (1./afnh4 - 1.) &
                         /max(agtnh3,yeps), zero)
                asrhno = max( alwcvmr * afno3 &
                         /(max(agthno3,yeps) * amh), zero)
                !
                !                  *** preliminary scavenging rates in 1/s.
                !
                apa = beta * qlct(il,l + 1) + (1. - beta) * qlct(il,l)
                apb = beta * auto(il,l + 1) + (1. - beta) * auto(il,l)
                !
                ru (il,l,iso4) = asrso4 * apb/apa
                ru (il,l,iso2) = asrso2 * apb/apa
                ru (il,l,ihpo) = asrhpo * apb/apa
                rua(il,l,inh3) = asrnh3 * apb/apa
                rua(il,l,ihno3) = asrhno * apb/apa
                rua(il,l,ico2) = asrco2 * apb/apa
                rua(il,l,io3)  = asro3 * apb/apa
              end if
              apa = .5 * (wc(il,l + 1) * atl + wc(il,l) * ath)
              apb = 1. - dg(il,l)
              dt = 2. * dz(il,l)/(wc(il,l + 1) + wc(il,l))
              if (atl * ath > 0. .and. dg(il,l) /= 1.) then
                xcta(il,l,inh3) = apa * max(zero,xga(il,l,inh3) &
                                  + (xcta(il,l + 1,inh3) - xga(il,l,inh3)) * dgn) &
                                  /(apa + apb * rua(il,l,inh3))
                xcta(il,l,ihno3) = apa * max(zero,xga(il,l,ihno3) &
                                   + (xcta(il,l + 1,ihno3) - xga(il,l,ihno3)) * dgn) &
                                   /(apa + apb * rua(il,l,ihno3))
                xcta(il,l,ico2) = apa * max(zero,xga(il,l,ico2) &
                                  + (xcta(il,l + 1,ico2) - xga(il,l,ico2)) * dgn) &
                                  /(apa + apb * rua(il,l,ico2))
                xcta(il,l,io3) = apa * max(zero,xga(il,l,io3) &
                                 + (xcta(il,l + 1,io3) - xga(il,l,io3)) * dgn) &
                                 /(apa + apb * rua(il,l,io3))
              else
                xcta(il,l,inh3) = xcta(il,l + 1,inh3) &
                                  /(1. + dt * rua(il,l,inh3))
                xcta(il,l,ihno3) = xcta(il,l + 1,ihno3) &
                                   /(1. + dt * rua(il,l,ihno3))
                xcta(il,l,ico2) = xcta(il,l + 1,ico2) &
                                  /(1. + dt * rua(il,l,ico2))
                xcta(il,l,io3) = xcta(il,l + 1,io3) &
                                 /(1. + dt * rua(il,l,io3))
              end if
              !
              !               *** semi-implicit solution of full in-cloud budget for
              !               *** given af1 and af2. it is assumed that ozone
              !               *** concentrations do not change due to chemical
              !               *** reactions owing to the relatively low magnitude of
              !               *** in-cloud s(iv) oxidation.
              !
              if ( (af1 * xcta(il,l,io3) * so2t + af2 * hpot * so2t) > 0. &
                  ) then
                if (atl * ath > 0. .and. dg(il,l) /= 1.) then
                  ap1 = apb * (af1 * xcta(il,l,io3) + ru(il,l,iso2)) + apa
                  ap2 = apb * af2
                  ap3 = ap1 + ap2 * (hpot - so2t)
                  ap4 = 4. * so2t * ap1 * ap2
                  ap5 = apa/(2. * ap1 * ap2)
                  ap6 = (apa + apb * (af1 * xcta(il,l,io3) + ru(il,l,iso2) &
                        + af2 * (hpot - so2t))) * ap5
                  xct(il,l,iso2) = - ap6 + abs(ap5) * sqrt(ap3 ** 2 + ap4)
                  xct(il,l,iso2) = max(xct(il,l,iso2),zero)
                  xct(il,l,ihpo) = apa * hpot/(apa &
                                   + apb * (af2 * xct(il,l,iso2) + ru(il,l,ihpo)))
                  xct(il,l,ihpo) = max(xct(il,l,ihpo),zero)
                  xct(il,l,iso4) = ( apb * ( xg(il,l,iso4) &
                                   + (af1 * xcta(il,l,io3) + af2 * xct(il,l,ihpo) &
                                   ) * xct(il,l,iso2)/apa) &
                                   + dg(il,l) * xct(il,l + 1,iso4) ) &
                                   /(1. + apb * ru(il,l,iso4)/apa)
                  xct(il,l,iso4) = max(xct(il,l,iso4),zero)
                else
                  ap1 = 0.5 * ( 1. + dt * (ru(il,l,iso2) &
                        + af1 * xcta(il,l,io3) + af2 * (xct(il,l + 1,ihpo) &
                        - xct(il,l + 1,iso2))) ) &
                        /(dt * af2 * (dt * (ru(il,l,iso2) &
                        + af1 * xcta(il,l,io3)) + 1.))
                  ap2 = - xct(il,l + 1,iso2) &
                        /(dt * af2 * (dt * (ru(il,l,iso2) &
                        + af1 * xcta(il,l,io3)) + 1.))
                  xct(il,l,iso2) = - ap1 + sqrt(ap1 ** 2 - ap2)
                  xct(il,l,iso2) = max(xct(il,l,iso2),zero)
                  xct(il,l,ihpo) = xct(il,l + 1,ihpo) &
                                   /(1. + dt * (ru(il,l,ihpo) &
                                   + af2 * xct(il,l,iso2)))
                  xct(il,l,ihpo) = max(xct(il,l,ihpo),zero)
                  xct(il,l,iso4) = ( xct(il,l + 1,iso4) &
                                   + dt * ((af1 * xcta(il,l,io3) + af2 * xct(il,l,ihpo)) &
                                   * xct(il,l,iso2)) ) &
                                   /(1. + dt * ru(il,l,iso4) )
                  xct(il,l,iso4) = max(xct(il,l,iso4),zero)
                end if
                !
                !                  *** final mean chemcial sinks and sources in the clou
                !                  *** (in kg/kg/sec).
                !
                sc(il,l,iso2) = - ( af1 * xcta(il,l,io3) &
                                + af2 * xct (il,l,ihpo) ) &
                                * xct(il,l,iso2)
                sc(il,l,ihpo) = - af2 * xct(il,l,ihpo) * xct(il,l,iso2)
                sc(il,l,iso4) = - sc(il,l,iso2)
              else
                if (atl * ath > 0. .and. dg(il,l) /= 1.) then
                  xct(il,l,iso2) = apa * so2t/(apa + apb * ru(il,l,iso2))
                  xct(il,l,ihpo) = apa * hpot/(apa + apb * ru(il,l,ihpo))
                  xct(il,l,iso4) = apa * so4t/(apa + apb * ru(il,l,iso4))
                else
                  xct(il,l,iso2) = xct(il,l + 1,iso2) &
                                   /(1. + dt * ru(il,l,iso2))
                  xct(il,l,ihpo) = xct(il,l + 1,ihpo) &
                                   /(1. + dt * ru(il,l,ihpo))
                  xct(il,l,iso4) = xct(il,l + 1,iso4) &
                                   /(1. + dt * ru(il,l,iso4))
                end if
              end if
              ru (il,l,iso2) = ru(il,l,iso2) * xct(il,l,iso2)
              ru (il,l,ihpo) = ru(il,l,ihpo) * xct(il,l,ihpo)
              ru (il,l,iso4) = ru(il,l,iso4) * xct(il,l,iso4)
            end if
          end do ! loop 440
          !
          if (lsvchem) then
            do il = 1,ilgg
              if (amhval(il) > 1.e-20) then
                phsrow(ishall(il),l) = - log10(amhval(il))
              else
                phsrow(ishall(il),l) = 0.
              end if
            end do ! loop 445
          end if
        end do ! loop 450
      end if
    end if
    do n = 1,ntrac
      if (modl_tracers(n)%phs > 0) then
        do l = ilev,msg + 2, - 1
          do il = 1,ilgg
            if (l <= (lcl(il) + 1) .and. l >= (lnb(il) - 1) &
                .and. iskip(il) == 0) then
              xc(il,l,n) = ( xct(il,l,n) + alpha(il,l) * xf(il,l,n) ) &
                           /(1. + alpha(il,l) )
            end if
          end do
        end do ! loop 460
      end if
    end do ! loop 465
  end if
  !
  !     * reset if the top of the cloud is above the freezing level.
  !
  do il = 1,ilgg
    if (iskip(il) == 0) then
      if (tfe(il,lnb(il) - 1) < 273.  )     iskip(il) = 5
    end if
  end do ! loop 600
  !
  !     * time at which the cloud top reaches a certain level.
  !
  do l = msg + 1,ilev
    do il = 1,ilgg
      tstar(il,l) = 0.
    end do
  end do ! loop 620
  if (kctdet) then
    do l = ilevm,msg + 2, - 1
      do il = 1,ilgg
        if (l <= lcl(il) .and. l >= (lnb(il) - 1) &
            .and. iskip(il) == 0) then
          tstar(il,l) = tstar(il,l + 1) + 2. * dz(il,l) &
                        /(wc(il,l) + wc(il,l + 1) )
        end if
      end do
    end do ! loop 640
  else
    do l = ilevm,msg + 2, - 1
      do il = 1,ilgg
        if (l <= lcl(il) .and. l >= (lnb(il) - 1) &
            .and. iskip(il) == 0) then
          tstar(il,l) = tstar(il,l + 1) + 2. * dz(il,l) &
                        /(wc(il,l) * (1. + alpha(il,l)) &
                        + wc(il,l + 1) * (1. + alpha(il,l + 1)) )
        end if
      end do
    end do ! loop 660
  end if
  !
  !     * cloud life time.
  !
  do il = 1,ilgg
    if (iskip(il) == 0) then
      l = lnb(il) - 1
      tauc(il) = tstar(il,l)
    end if
  end do ! loop 700
  !
  !     * dimensionless updraft mass flux.
  !
  do l = msg + 1,ilev
    do il = 1,ilgg
      mc (il,l) = 0.
      wrk(il,l) = 0.
    end do
  end do ! loop 710
  do l = msg + 2,ilev
    do il = 1,ilgg
      if (iskip(il) == 0 .and. l <= lmag(il) &
          .and. l > lcl(il)                 ) then
!        mc(il,l) = 1.
!        wrk(il,l) = 1.
        mc(il,l)=(zf(il,l)/zf(il,lcl(il)))**(1./3.)
        wrk(il,l)=mc(il,l)
      end if
    end do
  end do ! loop 720
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. l >= lnb(il) &
          .and. iskip(il) == 0 .and. wc(il,l) > 0. ) then
        atl = pe(il,l + 1) - pd(il,l + 1)
        ath = pe(il,l) - pd(il,l)
        dl = ath - atl
        dgt = ( atl * dz(il,l) - dl * zf(il,l + 1) ) &
              + .5 * dl * (zf(il,l) ** 2 - zf(il,l + 1) ** 2)/dz(il,l)
        wrk(il,l) = wrk(il,l + 1) * exp(dgt)
        mc(il,l) = wrk(il,l) * ( 1. - tstar(il,l)/tauc(il) )
      end if
    end do
  end do ! loop 740
  do il = 1,ilgg
    l = lnb(il) - 1
    if (l <= lcl(il) .and. iskip(il) == 0 &
        .and. wc(il,l) > 0. ) then
      atl = pe(il,l + 1) - pd(il,l + 1)
      ath = pe(il,l) - pd(il,l)
      dl = ath - atl
      dgt = ( atl * dz(il,l) - dl * zf(il,l + 1) ) &
            + .5 * dl * (zf(il,l) ** 2 - zf(il,l + 1) ** 2)/dz(il,l)
      wrk(il,l) = wrk(il,l + 1) * exp(dgt)
    end if
  end do ! loop 760
  !
  !     * detrainment and entrainment rates (for diagnostic purposes).
  !
  do l = msg + 1,ilev
    do il = 1,ilgg
      ec(il,l) = 0.
      dc(il,l) = 0.
    end do
  end do ! loop 780
  if (kctdet) then
    do l = msg + 2,ilev
      do il = 1,ilgg
        if (l <= (lcl(il) + 1) .and. l >= (lnb(il) - 1) &
            .and. iskip(il) == 0 .and. wc(il,l) > 0. ) then
          dc(il,l) = wrk(il,l) * ( 1. + alpha(il,l) ) &
                     /(wc(il,l) * tauc(il) )  + mc(il,l) * pd(il,l)
          ec(il,l) = wrk(il,l) * ( alpha(il,l) &
                     /(wc(il,l) * tauc(il) ) ) + mc(il,l) * pe(il,l)
        end if
      end do
    end do ! loop 800
  else
    do l = msg + 2,ilev
      do il = 1,ilgg
        if (l <= (lcl(il) + 1) .and. l >= (lnb(il) - 1) &
            .and. iskip(il) == 0 .and. wc(il,l) > 0. ) then
          dc(il,l) = wrk(il,l)/( wc(il,l) * tauc(il) ) &
                     + mc(il,l) * pd(il,l)
          ec(il,l) = wrk(il,l) * ( alpha(il,l)/( wc(il,l) * tauc(il) &
                     * (1. + alpha(il,l)) ) ) + mc(il,l) * pe(il,l)
        end if
      end do
    end do ! loop 820
  end if
  !
  return
end subroutine scprp8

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
!!
!! Changes made before git 2018 and git version control can be found \ref scprp8_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="scprp8_change_log">Changelog for scprp8</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>                   <th>User</th>                      	       <th><b>Comments</b></th>		 					   	</tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 10/2015 </td>          <td>M. Lazare <br> K.von Salzen</td>              <td>New routine for gcm18:						   	<br>
!!										    <ul><li>GCROW removed (wasn't being used). 	        				<li>
!! 										       	    Scavenging now allowed for so2.    	   					<li>
!!											    Bugfix to possible accuracy issue in zinte, especially at 32-bit.        	</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>June 16/2013 </td>          <td>K.von Salzen</td>              		<td>Previous version scprp7 for gcm17:						<br>
!!										    <ul><li>Add in pla option (through "IPAM"). 	        			</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 23/2010 </td>          <td>K.von Salzen</td>              		<td>Previous version scprp6 for gcm15i+:				   	<br>
!!										    <ul><li>Modified diagnostic fields. 	        				<li>
!! 										       	    Asrso4 increased from 0.75 to 0.90.    	   				<li>
!!											    Slightly less indirect effect (pcdnc).        			 	</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 16/2009 </td>          <td>K.von Salzen</td>              		<td>Previous version scprp5 for gcm15h:						<br>
!!										    <ul><li>Revised cloud droplet density (pcdnc) calculation,		    		</br>
!!											    consistent with largescale.							</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 25/2006 </td>          <td>M. Lazare</td>              			<td>Previous version scprp4 for gcm15g.						<br>
!!										    <ul><li>Selected promotion of variables to 64bit and revised expressions,  		</br>
!!											    to work in 32-bit mode.							</li>
!!											<li>Calls new oequip2 and tincld3.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 04/2006 </td>          <td>M. Lazare <br> K.von Salzen</td>		<td>Previous version scprp3 for gcm15e:						<br>
!!										    <ul><li>Calls new tincld2.  							<br>
!!											    This requires passing in eps2.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 13/2005 </td>          <td>K.von Salzen</td>                 	       <td> Previous version scprp2 for gcm15d.						</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
