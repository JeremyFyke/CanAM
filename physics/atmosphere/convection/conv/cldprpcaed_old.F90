!> \file
!> \brief The purpose of this subroutine is to evaluate the vertical profiles
!! of the mass flux, entrainment, detrainment, and associated updraft
!! and downdraft properties for the Zhang-McFarlane (ZM) deep convection
!! parameterization as implemented in CanAM. The output profiles of
!! mass flux, entrainment, and detrainment are all per unit cloud-base
!! mass flux.
!!
!! @author Norm McFarlane, John Scinocca, Carsten Abraham
!
subroutine cldprpcaed(q,t,p,z,s,mu,eu,du,md,ed,sd,qd,mc,qu,su,zf,qst, &
                   hmn,hsat,alpha,shat,ql, &
                   euo,edo,dzo,duo,mdo,eps0o, &
                   jb,lel,jt,mx,j0,jd,wrk, &
                   ilev,ilg,il1g,il2g,c0fac,msg, &
                   sdet,sdhat,qdet,qdhat,qld,qicd, &
                   sent,qent,wtail,tincrll,qincrll,lcl)
  
  use phys_consts, only : grav, rgas, cpres, eps1, eps2, t1s, hv, hs, rw1, rw2, rw3, tfrez, pi
  use phys_parm_defs, only : ap_weight,   &
                             ap_fmax,     & 
                             ap_deep_conv_vmasfc,   &     ! virtual mass parameter
                             ap_deep_conv_dragfac,  &     ! momentum drag factor caused by the vertical motions of the deep convection cells
                             ap_deep_conv_c0sund,   &     ! inverse length scale to obtain conversion rates of water vapour to liquid
                             ap_deep_conv_qlthres         ! condensate mixing ratio threshold for precipitation production

  implicit none
  real, intent(in) :: c0fac
  integer, intent(in) :: il1g  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2g  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: msg
  !
  !     * i/o fields:
  !
  real, intent(in)  , dimension(ilg,ilev) :: q !< Large-scale mean water vapor mixing ratio at layer mid-levels \f$[g/g]\f$
  real, intent(in)  , dimension(ilg,ilev) :: t !< Large-scale mean temperature at layer mid-levels \f$[K]\f$
  real, intent(in)  , dimension(ilg,ilev) :: p !< Large-scale pressure at layer mid-levels \f$[hPa]\f$
  real, intent(in)  , dimension(ilg,ilev) :: z !< Height above the local column surface of the layer mid-levels \f$[m]\f$
  real, intent(in)  , dimension(ilg,ilev) :: s !< Ratio of the large-scale dry static energy to the specific heat at constant pressure \f$[K]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: mu !< Updraft mass flux per unit base mass flux \f$[1]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: eu !< Updraft entrainment rate per unit base mass flux \f$[m^{-1}]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: du !< Updraft detrainment rate per unit base mass flux \f$[m^{-1}]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: md !< Downdraft mass flux per unit base mass flux \f$[1]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: ed !< Downdraft entrainment rate per unit base mass flux\f$[m^{-1}]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: sd !< Ratio of the downdraft dry static energy to the specific heat at constant pressure \f$[K]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: qd !< Downdraft water vapor mixing ratio \f$[g/g]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: mc !< Sum of the updraft and downdraft mass flux per unit base mass flux \f$[1]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: qu !< Updraft water vapor mixing ratio \f$[g/g]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: su !< Ratio of the updraft dry static energy to the specific heat at constant pressure \f$[K]\f$
  real, intent(in)  , dimension(ilg,ilev) :: zf !< Height of model interface levels above the local surface \f$[m]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: qst !< Saturation value of the water vapor mixing ratio corresponding to the large-scale temperature \f$[g/g]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: hmn !< Large-scale moist static energy \f$[J/kg]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: hsat !< Large-scale moist static energy at saturation \f$[J/kg]\f$
  real, intent(in)  , dimension(ilg,ilev) :: alpha !< Work array not currently used in subroutine \f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev) :: shat !< S interpolated to model interface levels \f$[K]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: ql !< Updraft liquid water mixing ratio \f$[g/g]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: euo !< Updraft entrainment rate used in scalar chemical tracer convective effects calculations \f$[m^{-1}]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: edo !< Downdraft entrainment rate used in scalar chemical tracer convective effects calculations \f$[m^{-1}]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: dzo   !< Layer depths used in scalar chemical tracer convective effects calculations \f$[m]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: duo !< Updraft detrainment rate used in scalar chemical tracer convective effects calculations \f$[m^{-1}]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: mdo !< Downdraft mass flux used in scalar chemical tracer convective effects calculations \f$[m^{-1}]\f$

  real, intent(inout)  , dimension(ilg) :: eps0o !< Maximum updraft entrainment rate for the column \f$[m^{-1}]\f$
  real, intent(inout)  , dimension(ilg) :: wrk !< Downdraft weighting function \f${[}\mu/(1+\mu PCP/EVP)]\f$ (note OUT) \f$[units]\f$

  integer, intent(in),dimension(ilg) :: jb !< Index for the base level of the convective region for the column \f$[1]\f$
  integer, intent(in),dimension(ilg) :: lel !< Level of neutral buoyancy for an undiluted parcel ascending from the base level\f$[1]\f$
  integer, intent(inout),dimension(ilg) :: jt !< Top level of deep convection (initially set to LEL and subsequently re-evaluated (note INOUT) \f$[1]\f$
  integer, intent(in),dimension(ilg) :: mx !< Lowest level for initiation of moist convection \f$[1]\f$
  integer, intent(inout),dimension(ilg) :: j0 !< Level of minimum saturated moist static energy (note OUT) \f$[1]\f$
  integer, intent(inout),dimension(ilg) :: jd !< Level of the base of the updraft detrainment layer (note OUT) \f$[1]\f$

  ! ################################################################
  ! CA: new in/out fields of the new convection scheme
  real, intent(inout)  , dimension(ilg,ilev) :: sdet !< \f$[]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: sdhat !< \f$[]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: qdet !< \f$[]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: qdhat !< \f$[]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: qld !< \f$[]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: qicd !< \f$[]\f$
  integer, intent(inout)  , dimension(ilg) :: lcl !< \f$[]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: sent !< \f$[]\f$
  real, intent(inout)  , dimension(ilg,ilev) :: qent !< \f$[]\f$
  real, intent(in), dimension(ilg)      :: wtail
  real, intent(in), dimension(ilg)      :: tincrll
  real, intent(in), dimension(ilg)      :: qincrll

  ! ###############################################################
  !
  !     * internal work fields:
  !
  real :: beta
  real :: c0
  real :: ddrat
  real :: epslim
  real :: estref
  real :: estu
  real :: etmp
  real :: fac
  real :: facerfc
  integer :: il
  integer :: j
  integer :: k
  real :: qstu
  real :: ratio
  real :: weight
  real :: zeps
  real :: r
  real :: tinynum
  real :: epsrat
  real :: deltqs
  real :: afipterm
  real :: tqinf
  real :: t1
  real :: t2
  real :: friw
  real :: dfriw

  real :: eswp
  real :: esip 

  real :: qsip
  real :: qswp
  real :: gamwp
  real :: gamip
  real :: afacwp
  real :: afwpterm
  real :: afacip
  real :: anum
  real :: denomx
  real :: anum1
  real :: frmnum
  real :: ttst  
  real :: denmse
  real :: fmexp  
  real :: dbfac    
  real :: wxrat
  real :: fac1 
  real :: fac2 
  real :: fac3 
  real :: anumse
  real :: anumqt
  real :: hueff
  real :: stest
  real :: qtest
  real :: epsmax
  real :: tbase
  real :: dtvbuoy
  real :: pcpinc
  real :: fafcn  
  real :: famult
  real :: befscal
  real :: wexfac  
  real :: qlfac
  real :: buoybar  
  real :: fmbar
  real :: dreff    
  real :: dbuoy
  real :: vvsqtst
  real :: vvfac
  real :: dfafc
  real :: dfafcth
  real :: deltfm       
  real :: fmtest  
  real :: eutst  
  real :: huinc
  real :: ddentinc
  !aug23***
  real :: hdens
  real :: ddragf
  real :: rmfac
  logical :: dyndrag
  logical :: dynent
!***
  logical :: switch_saturated_downdraft
  
  !     *** the following must be promoted for accuracy 
  real*8, dimension(ilg,ilev) :: iprm
  real*8, dimension(ilg,ilev) :: i1
  real*8, dimension(ilg,ilev) :: i2
  real*8, dimension(ilg,ilev) :: ihat
  real*8, dimension(ilg,ilev) :: i3
  real*8, dimension(ilg,ilev) :: idag
  real*8, dimension(ilg,ilev) :: i4
  real*8, dimension(ilg,ilev) :: f
  real*8, dimension(ilg,ilev) :: eps
  real*8, dimension(ilg)      :: hmin
  real*8, dimension(ilg)      :: expdif
  real*8, dimension(ilg)      :: expnum
  real*8, dimension(ilg)      :: ftemp
  real*8, dimension(ilg)      :: hmax
  real*8, dimension(ilg)      :: zuef
  real*8  :: fmax

  !     ************************************************************
  !
  real, dimension(ilg,ilev) :: dfarea
  real, dimension(ilg,ilev) :: vvsq
  real, dimension(ilg,ilev) :: hent	 
  real, dimension(ilg,ilev) :: hbhat	 
  real, dimension(ilg,ilev) :: buoyan	 
  real, dimension(ilg,ilev) :: qtot	 
  real, dimension(ilg,ilev) :: tincr	 
  real, dimension(ilg,ilev) :: qincr	 
  real, dimension(ilg)      :: rnumb
  real, dimension(ilg,ilev) :: frmxfac	
  real, dimension(ilg,ilev) :: adens  
  real, dimension(ilg,ilev) :: hbuoy	 
  real, dimension(ilg,ilev) :: qbuoy	 
  real, dimension(ilg,ilev) :: sbuoy	 
  real, dimension(ilg,ilev) :: hbcfc	 
  real, dimension(ilg,ilev) :: qhat	 
  real, dimension(ilg) :: hsum   
  real, dimension(ilg) :: summf            
  real, dimension(ilg) :: sumdet
  real, dimension(ilg) :: sument
  real, dimension(ilg) :: mfint 
  real, dimension(ilg) :: entcb          
  real, dimension(ilg) :: buoysum
  real, dimension(ilg) :: sumdsv 
!oct20
  real, dimension(ilg) :: cwv
  real, dimension(ilg) :: cwvs
  real, dimension(ilg) :: crh
!oct20
  integer, dimension(ilg) :: jlfc
  real, dimension(ilg) :: zbref  
  real, dimension(ilg) :: vvel   
  real, dimension(ilg) :: entd   
  real, dimension(ilg,ilev) :: qbhat	 
  real, dimension(ilg,ilev) :: sbhat	 
  real, dimension(ilg,ilev) :: hbcfhat	   
  real, dimension(ilg,ilev) :: that	 
  real, dimension(ilg,ilev) :: phat	 
  real, dimension(ilg,ilev) :: rhorat	 
  real, dimension(ilg) :: mfb    
  real, dimension(ilg,ilev) :: gamma
  real, dimension(ilg,ilev) :: dz
  real, dimension(ilg,ilev) :: hu
  real, dimension(ilg,ilev) :: hd
  real, dimension(ilg,ilev) :: qsthat
  real, dimension(ilg,ilev) :: hsthat
  real, dimension(ilg,ilev) :: gamhat
  real, dimension(ilg,ilev) :: cu
  real, dimension(ilg,ilev) :: qds
!oct3_2024
  real, dimension(ilg,ilev) :: fdet
!oct3_2024
  real, dimension(ilg)      :: eps0
  real, dimension(ilg)      :: rmue
  real, dimension(ilg)      :: zdef
  real, dimension(ilg)      :: fact
  real, dimension(ilg)      :: tu
  real, dimension(ilg)      :: rl
  real, dimension(ilg)      :: est
  real, dimension(ilg)      :: totpcp
  real, dimension(ilg)      :: totevp
  real, dimension(ilg)      :: alfa
  real, dimension(ilg)      :: zfd
  real, dimension(ilg)      :: zfb
  real, dimension(ilg)      :: denom
  real, dimension(ilg)      :: hub
  real, dimension(ilg)      :: ireset
  real, dimension(ilg)      :: fdetmin 
  integer, dimension(ilg)      :: jlcl

! static energy and humidity profiles for a saturated constant MSE downdraft profile 
! passing through the wet bulb temperature at the LCL
  real, dimension(ilg,ilev) :: sdw
  real, dimension(ilg,ilev) :: qdw
  real :: satpres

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

  real*8, parameter :: zero = 0.
  real  , parameter :: one = 1.

  real, parameter :: rmf = 3.
  real :: vmasfc 
  real :: dragfac = 0.0001
  real, parameter :: vvsqmin = 0.0001
  real, parameter :: fmmin = 0.00001 
  real, parameter :: entfac=0.25
  real :: qlthres  
  real :: c0Sund 
  !aug23* 
  real :: ddragfc
  real :: befscaldy
  real :: buoyfac
  real :: vvsqtst2
  real :: vvsqtst1
!aug23*
  ! Variables to include new precipitation rates
  real :: alphamp
  real :: qltmp
  real :: bffac
  !
  !     * statement function to calculate saturation vapour pressure
  !     * over water.
  !
  real :: esw
  real :: esi   
  real :: esteff
  real :: uuu
  real :: ttt

! CA: These should be defined inthe centralized funciton section
  esw(ttt) = 6.11*exp(19.843*(1.-273.16/ttt))  
  esi(ttt) = 6.11*exp(22.493*(1.-273.16/ttt))
  esteff(ttt,uuu) = uuu*esw(ttt) + (1.-uuu)*esi(ttt) 
! CA: End of inclusion into centralized functions 

  ! Set adjustable parameters
  c0Sund  = ap_deep_conv_c0sund
  dragfac = ap_deep_conv_dragfac
  qlthres = ap_deep_conv_qlthres
  vmasfc  = ap_deep_conv_vmasfc
!  vmasfc=0.75
!aug29_2024  ddragfc=0.5+vmasfc
  ddragfc = 1.0
!**

  !! Switch for saturated downdrafts
!
  switch_saturated_downdraft = .false.
  !
  fmax = ap_fmax
  weight = ap_weight
  satpres=25.
  fmax = 0.005
  tinynum=tiny(r)
  call random_number(rnumb)

  !----------------------------------------------------------------------
  zeps = 1.e-33
  epslim = 0.001
  do k = msg + 1,ilev - 1
    do il = il1g,il2g
      dz(il,k) = zf(il,k) - zf(il,k + 1)
    end do
  end do ! loop 10
  !

  do k = msg + 1,ilev
    do il = il1g,il2g
      dfarea(il,k)=1.0
      vvsq(il,k)=0.
      buoyan(il,k)=0.
      mu(il,k) = 0.
      eu(il,k) = 0.
      du(il,k) = 0.
      ql(il,k) = 0.
      qld(il,k)=0.
      qicd(il,k)=0. 
      cu(il,k) = 0.
      qds(il,k) = q(il,k)
      md(il,k) = 0.
      ed(il,k) = 0.
      sd(il,k) = s(il,k)
      qd(il,k) = q(il,k)
      mc(il,k) = 0.
      hd(il,k) = 0.
      cwv(il)=0.
      cwvs(il)=0.
      crh(il)=0.
      qu(il,k)=q(il,k)
      qtot(il,k)=q(il,k) 
      su(il,k)=s(il,k)
      sdet(il,k)=s(il,k)
      qdet(il,k)=q(il,k)
      tqinf=(zf(il,ilev)/zf(il,k))**(1./3.)
      tincr(il,k)=max(tincrll(il),0.0)*tqinf
      qincr(il,k)=max(qincrll(il),0.0)*tqinf

      frmxfac(il,k)=0.
      adens(il,k)=100.*p(il,k)/(rgas*t(il,k))
      t1=235.16
      t2=273.16
      friw=0.
      dfriw=0.
      if(t(il,k) < t2 .and. t(il,k) > t1) then
         friw=(t2-t(il,k))/(t2-t1) 
         dfriw=1./(t2-t1)
      else 
         if(t(il,k) <= t1) then
            friw=1.
         end if
      end if
      etmp=esteff(t(il,k),1.-friw)   
      estref = p(il,k) * (1. - epslim)/(1. - epslim * eps2)
      if (etmp < estref) then
        est(il) = etmp
      else
        est(il) = estref
      end if
      if (k >= lel(il)) then
        qst(il,k) = eps1 * est(il)/(p(il,k) - est(il))
      else
        qst(il,k) = q(il,k)
      end if
      eswp=min(esw(t(il,k)),estref)
      esip=min(esi(t(il,k)),estref)
      esip=min(esip,eswp)
      if(k >= lel(il)) then
         qswp=eps1*eswp/(p(il,k)-eswp)
         qsip=eps1*esip/(p(il,k)-esip)
      else
         qswp=q(il,k)
         qsip=q(il,k)
      end if
      gamwp=qswp*(1.+qswp/eps1)*eps1*hv &
           /(rgas*t(il,k)**2)*hv/cpres
      gamip=qsip*(1.+qsip/eps1)*eps1*hs &
           /(rgas*t(il,k)**2)*hv/cpres
      if(t(il,k) >= t2) then
         gamma(il,k)=gamwp
      end if
      if(t(il,k) <= t1) then
         gamma(il,k)=gamip
      end if
      if(t(il,k) > t1 .and. t(il,k) < t2) then
         afacwp=(1.-friw)*eps1*hv/(rgas*t(il,k)**2) +dfriw
         afwpterm=afacwp*qswp*(1.+qswp/eps1)
         afacip=friw*eps1*hs/(rgas*t(il,k)**2) -dfriw
         afipterm=afacip*qsip*(1.+qsip/eps1)
         gamma(il,k)=(afwpterm+afipterm)*hv/cpres
      endif
      
      hmn (il,k)=cpres*t(il,k)+grav*z(il,k)+hv*q  (il,k)
      hsat(il,k)=cpres*t(il,k)+grav*z(il,k)+hv*qst(il,k)
      hu(il,k)=hmn(il,k)
      hbhat(il,k)=hmn(il,k)
      hent(il,k)= hmn(il,k)
      qent(il,k)= q(il,k)
      sent(il,k)= s(il,k)
      
      deltqs=max(qst(il,k)-q(il,k),0.)
      epsrat=cpres*t(il,k)/hv
      anum=0.608*(1.+gamma(il,k))*hv*epsrat
      denomx=1.+0.608*gamma(il,k)*epsrat
      hbuoy(il,k)=hsat(il,k)-anum*deltqs/denomx
      anum1=0.608*epsrat/denomx
      frmnum=epsrat*(1.+gamma(il,k))*hv
      frmxfac(il,k)=(denomx+gamma(il,k)*epsrat)/(1.+gamma(il,k)) 
      hbuoy(il,k)=max(hbuoy(il,k),hmn(il,k))
      qbuoy(il,k)=q(il,k)+deltqs-anum1*gamma(il,k)*deltqs
      sbuoy(il,k)=(hbuoy(il,k)-hv*qbuoy(il,k))/cpres
      hbcfc(il,k)=0.608*grav*denomx/anum
    end do
  end do ! loop 50
  
  do il = il1g,il2g
     hsthat(il,msg+1)=hsat(il,msg+1)
     qsthat(il,msg+1)=qst(il,msg+1)
     gamhat(il,msg+1)=gamma(il,msg+1)
     qhat(il,msg+1)=q(il,msg+1)
     hsum(il)=0.
     totpcp(il)  =0.
     totevp(il)  =0.
     summf(il)=0.
     sumdet(il)=0.
     sument(il)=0.
     sumdsv(il) = 0.
     dz(il,ilev) =zf(il,ilev)
     rl(il)=hv
     jt(il)=max(lel(il),msg+2)
     eps0(il)=0.
     buoysum(il)=0.
     hub(il)=hu(il,ilev)
     j0(il)=ilev
     jd(il)=ilev
     jlcl(il)=max(lel(il),msg+2)
     jlfc(il)=max(lel(il),msg+2)
     zbref(il)=zf(il,jlcl(il))
     hmin(il)=1.e6
     vvel(il)=wtail(il)
     mu(il,mx(il))=1.0
     qu(il,mx(il))=qu(il,mx(il))+qincr(il,mx(il))
     qtot(il,mx(il))=qu(il,mx(il))
     hu(il,mx(il))=hmn(il,mx(il))+cpres*tincr(il,mx(il))+ &
          hv*qincr(il,mx(il))
     zfb(il)=zf(il,jb(il))
     ireset(il)=0.
     entd(il)=1.
  end do ! loop 75

  do k = msg + 2,ilev
    do il = il1g,il2g
       qsthat(il,k)=qst(il,k)
       gamhat(il,k)=gamma(il,k)
       qhat(il,k)=q(il,k)
       if(k >= lel(il)) then
          if(qst(il,k-1) /= qst(il,k))  then
             qsthat(il,k)=log(qst(il,k-1)/qst(il,k))*qst(il,k-1)*qst(il,k) &
                  /(qst(il,k-1)-qst(il,k))
          end if
          
          if(q(il,k-1) /= q(il,k))  then
             qhat(il,k)=log(q(il,k-1)/q(il,k))*q(il,k-1)*q(il,k) &
                  /(q(il,k-1)-q(il,k))
          end if
          
          if(gamma(il,k-1) /= gamma(il,k))  then
             gamhat(il,k)=log(gamma(il,k-1)/gamma(il,k)) &
                  *gamma(il,k-1)*gamma(il,k)/(gamma(il,k-1)-gamma(il,k))
          end if
       end if
       hsthat(il,k)=cpres*shat(il,k)+hv*qsthat(il,k)
       
       if(qbuoy(il,k-1) /= qbuoy(il,k)) then
          qbhat(il,k)=log(qbuoy(il,k-1)/ qbuoy(il,k)) &
               *qbuoy(il,k-1)*qbuoy(il,k) /(qbuoy(il,k-1)-qbuoy(il,k))
       else
          qbhat(il,k)=0.5*(qbuoy(il,k-1)+qbuoy(il,k))
       end if
       sbhat(il,k)=0.5*(sbuoy(il,k-1)+sbuoy(il,k))
       hbhat(il,k)=cpres*sbhat(il,k)+hv*qbhat(il,k)
       sdhat(il,k)=sbuoy(il,k)
       qdhat(il,k)=qbuoy(il,k)
       hbcfhat(il,k)=0.5*(hbcfc(il,k-1)+hbcfc(il,k))
       that(il,k)=2.*t(il,k)*t(il,k-1)/(t(il,k)+t(il,k-1))
       phat(il,k)=2.*p(il,k)*p(il,k-1)/(p(il,k)+p(il,k-1))
       rhorat(il,k)=phat(il,k)*t(il,jb(il))/(p(il,jb(il))*that(il,k))
    end do
  end do ! loop 100

  !
  ! cc   **********************************************************
  ! cc   find the level of minimum hsat, where detrainment starts.
  ! cc   initialize certain arrays inside the cloud plume.
  ! cc   **********************************************************
  !

  do j = msg + 2,ilev
    do il = il1g,il2g
      if (hsat(il,j) <= hmin(il) .and. (j >= jt(il) .and. j < jb(il))) then
        hmin(il) = hsat(il,j)
        j0(il)  = j
      end if
    end do
  end do ! loop 150

!
!
! First find cloud base and reference levels and column water values
!
  do j=ilev,msg+2,-1
     do il=il1g,il2g
         if((j < mx(il)) .and. (zf(il,j) <= zbref(il))) then
            mu(il,j)=mu(il,j+1)*(zf(il,j)/zf(il,j+1))**(1./rmf) 
            eu(il,j)=(mu(il,j)-mu(il,j+1))/dz(il,j)
            anumse=mu(il,j+1)*hu(il,j+1) &
                   +dz(il,j)*eu(il,j)*hent(il,j)
            hu(il,j)=anumse/mu(il,j) 
            anumqt=mu(il,j+1)*qu(il,j+1) &
                   +dz(il,j)*eu(il,j)*qent(il,j)           
            qu(il,j)=anumqt/mu(il,j) 
            if(j < jb(il)) then
               hueff=hu(il,j)+(hs-hv)*qicd(il,j+1)
            else
               hueff=hu(il,j)
            end if
            stest = shat(il,j) &
                 +(hueff-hsthat(il,j))/ &
                 (cpres    *(1.+gamhat(il,j)))
            qtest = qsthat(il,j) &
                 + gamhat(il,j)*(hueff-hsthat(il,j))/ &
                 (hv*(1.+gamhat(il,j)))
            if(qu(il,j) >= qtest) then
               jlcl(il)=max(jlcl(il),j)
            end if
            zbref(il)=max(zf(il,jlcl(il)),zf(il,jb(il)))

        end if
     end do
!oct20_2024
!column water and saturated value
    if(p(il,j)>=100.) then
     cwv(il)=cwv(il) + q(il, j)*adens(il, j)*dz(il, j)
     cwvs(il)=cwvs(il)+ max(qst(il, j),q(il, j))*adens(il, j)*dz(il, j)
    end if
!oct20_2024
  end do ! loop 200


  do il = il1g,il2g
!c*
!c*    set updraft launch level conditions
!c*
     vvsq(il,jb(il))=max(vvel(il)**2,vvsqmin)
     !aug28
!!sep20_2024     rmfac=(2.*rmf/max(rmf-1,0.001))**(rmf/(1.+rmf))
!!sep20_2024     zbref(il)=min(zbref(il),rmfac*zf(il,jb(il)))
!oct3_2024     mfb(il)= (zf(il,jb(il))/zbref(il))**1./rmf
!oct3_2024     epsmax=(1.+rmf)*mfb(il)/ &
!oct3_2024            (rmf*zbref(il)*(rmf-1.+2.*(mfb(il)**(1.+rmf))))
!oct3_2024     eps0(il)=epsmax
!oct20_2024
     crh(il) = min(cwv(il) / cwvs(il),1.0)
!oct20_2024
     mfb(il)=1.0
     eps0(il)= (mfb(il)/(rmf*zbref(il)))*(zbref(il)/zf(il,jb(il))**1./rmf)
     entcb(il)=mfb(il)/(rmf*zbref(il))
!oct24_2024     fac=1.-exp(-15.*(1.-crh(il)))
     fdetmin(il)=0.5*entcb(il)
     eu (il,jb(il)) =0.
     du (il,jb(il)) =0.
     mu(il,jb(il))=mfb(il) 
     dfarea(il,jb(il))=1.
     qtot(il,jb(il))=qu(il,jb(il))
     su(il,jb(il))=s(il,jb(il))+tincr(il,jb(il))
     hu(il,jb(il))=cpres*su(il,jb(il))+hv*qtot(il,jb(il))
!
!  * test and adjust for supersaturation at launch level (interface betwen the lowest
!  * two layers. assume that there is no liquid water in the updraft at the launch level
!
     stest=shat(il,jb(il))+ (hu(il,jb(il))-hsthat(il,jb(il)))/ &
          (cpres*(1.+gamhat(il,jb(il))))
     qtest = qsthat(il,jb(il)) &
          + gamhat(il,jb(il))*(hu(il,jb(il))-hsthat(il,jb(il)))/ &
          (hv*(1.+gamhat(il,jb(il))))
     if(qtot(il,jb(il)) > qtest) then
        qu(il,jb(il))=qtest
        su(il,jb(il))=stest
        qtot(il,jb(il))=qtest
     end if
     tbase=su(il,jb(il))-grav*zf(il,jb(il))/cpres
     dtvbuoy=tbase-that(il,jb(il)) &
             +0.608*that(il,jb(il))*(qu(il,jb(il))-qhat(il,jb(il)))
     buoyan(il,jb(il))=max(grav*dtvbuoy/that(il,jb(il)),0.)
!****
!!oct3_2024     summf(il)=(rmf/(1.+rmf))*(zbref(il)/mfb(il))* &
!!oct3_2023                 (1.-mfb(il)**(1.+rmf))
!!oct3_2024     mfint(il)=1.+ 2.*eps0(il)*summf(il)

  end do ! loop 475

!
!  * updraft calculations. no precipitation generation below the lfc.
!  * in these calculations hu and su are substituted for total water
!  * quasi-conserved variables where needed. two steps are
!  * used to get a final vertical velocity at the upper layer interface. initial 
!  *  guess for the vertical velocity is based on an estimated starting buoyancy.
!
  do j=ilev-1,msg+2,-1
     do il=il1g,il2g
        pcpinc=0. 
        fafcn=0.
        befscal=2.*dz(il,j)/(1.+vmasfc)
        hdens = rgas * t(il,j) / grav ! Calculation of local density scale height of atmosphere
!
        dyndrag =.false.
        dynent = .false. 
        dfafc=1.0
!
!   initial updraft calculations
!
        if((j >= jt(il) .and. j < jb(il)) .and. &
             (mu(il,j+1) > fmmin)) then                          !if #1 
           if(zf(il,j) <= zbref(il)) then                        !if #2
              dfarea(il, j)=(zf(il,j)/zf(il,j+1))**(1./rmf)
              mu(il,j)=mu(il,j+1)*dfarea(il, j)
              eu(il,j)=(mu(il,j)-mu(il,j+1))/dz(il,j)
              du(il,j)=0.
           else
!oct3_2024
!  *switch on the variable entrainment above the LCL with detrainment above LFC 
!oct3_2024
!!******
              fdet(il, j)=0.0
              if(j<jlfc(il)) then                                 !if #3
              fdet(il,j) =fdetmin(il)
              end if                                              !end if #3
              fac1 = rmf-exp(-sument(il))
              sument(il)=sument(il)+(rmf-1.)*entcb(il)*dz(il,j)
              fac2 = rmf-exp(-sument(il)) 
              dbfac = exp(-fdet(il, j)*dz(il,j))
              dfarea(il,j)= max(fac2/fac1,1.0)
              mu(il,j) = mu(il, j+1)*dfarea(il,j)*dbfac
              eu(il,j)= mu(il,j+1)*(dfarea(il,j)-1.0)/dz(il,j)
              du(il, j)= mu(il,j+1)*dfarea(il,j)*max(1.-dbfac,0.0)/dz(il,j)
              dfafcth =fac1/(fac2*dbfac)
              sumdet(il)=sumdet(il)+fdet(il,j)*dz(il,j)

!!*****
           end if                                                !end if #2
           
           denmse=mu(il,j+1)+eu(il,j)*dz(il,j)
           anumse=mu(il,j+1)*hu(il,j+1) &
                +dz(il,j)*eu(il,j)*hent(il,j)
           hu(il,j)=anumse/denmse 
           anumqt=mu(il,j+1)*qtot(il,j+1) &
                +dz(il,j)*eu(il,j)*qent(il,j)           
           qtot(il,j)=anumqt/denmse 
!      
!     *  check for condensation
!     
           if(j < jb(il)) then                                    !if #4
              hueff=hu(il,j)+(hs-hv)*qicd(il,j+1)
           else
              hueff=hu(il,j)
           end if                                                 !end if #4
           stest = shat(il,j) &
                 + (hueff-hsthat(il,j))/ &
                   (cpres    *(1.+gamhat(il,j)))
           qtest = qsthat(il,j) &
                 + gamhat(il,j)*(hueff-hsthat(il,j))/ &
                   (hv*(1.+gamhat(il,j)))
           
           if(qtot(il,j) >= qtest)    then                        !if #5
              su(il,j)=stest
              qu(il,j)=qtest
              qdet(il,j)=qtest
              sdet(il,j)=stest
!
!             * rain production above the lcl for the updraft
!
              ttst=su(il,j)-grav*zf(il,j)/cpres
!!Dec14_2023
                    t1=235.16
                    t2=273.16
                    friw=0.
              if(ttst < t2 .and. ttst > t1) then                 !if #6
                       friw=(t2-ttst)/(t2-t1)  
                    else 
                 if(ttst <= t1) then                             !if #7
                          friw=1.
                 end if                                          !end if #7
              end if                                             !end if #6
!!dec14_2023
              if(j < jlcl(il)) then                              !if #8
                 !!dec14_2023
            !Precipitation formation and fallout similar to D'Andrea et al. (2014) 
            ! except applied only to the liquid water component in mixed phase cloud. 
            ! "softened" conversion/fallout rate based on a specified threshold condensed water content (qlthres).
                 alphamp=1.-friw
                 qltmp=(1.-friw)*max(qtot(il,j)-qu(il,j),0.)
                                  bffac = 1.0
                 facerfc=qlthres/(bffac*max(qltmp,qlthres/1000.)) 
                 fac=bffac*(1.+facerfc)*exp(-2.*facerfc)
                 c0=alphamp*fac*c0Sund/sqrt(max(vvsq(il, j+1),vvsqmin))                   
              else 
                 c0=0.
              end if                                            !end if #8
              
              qlfac=c0*mu(il,j)*dz(il,j)/denmse
              qtest=(qtot(il,j)+qlfac*qu(il,j))/(1.+qlfac)
              qtot(il,j)=max(qtest, qu(il,j))
              ql(il,j)=qtot(il,j)-qu(il,j)
              !!dec14
              qld(il,j)=(1.-friw)*ql(il,j)
              qicd(il,j)=friw*ql(il,j)
              !
              !*  first guess precip. increment
              !
              pcpinc=c0*mu(il,j)*dz(il,j)*(qtot(il,j)-qu(il,j)) 
           else
              qu(il,j)=qtot(il,j)
              su(il,j)=(hu(il,j)-hv*qtot(il,j))/cpres
              ql(il,j)=0.
              sdet(il,j)=su(il,j)
              qdet(il,j)=qtot(il,j)
              qld(il,j)=0.
              qicd(il,j)=0.
           end if                                             !end if #5
           
           ttst=su(il,j)-grav*zf(il,j)/cpres
           dtvbuoy=ttst-that(il,j) &
                +.608*that(il,j)*(qu(il,j)-qhat(il,j))
           buoyan(il,j)=grav*(dtvbuoy/that(il,j)-ql(il,j))
           
           if(ql(il,j) > 0.) then                             !if #9
              jlcl(il)=max(jlcl(il),j)
              if(buoyan(il,j) > 0.) then                      !if #10
                 jlfc(il)=max(jlfc(il),j)
              end if                                          !end if #10
           end if                                             !end if #9
           
           buoybar=0.5*(buoyan(il,j)+buoyan(il,j+1))
           fmbar=0.5*(mu(il,j)+mu(il,j+1))
!
!oct26_2024
! To implement dynamical entrainment/detrainment drag effects, test all options and
!! choose the one that gives the smallest vertical velocity at the upper interface. 
!
!! Background entrainment drag version. Only background entrainment drag below the lfc.   
!
           if (zf(il,j) <= max(zbref(il), zf(il,jlfc(il)))) then   !if#11   
               wexfac = (dfarea(il, j))**(2./(1.+vmasfc))
               vvsqtst = vvsq(il,j+1)/wexfac + &
               (dz(il,j)/(1.+vmasfc))*(buoyan(il,j)+buoyan(il,j+1)/wexfac)
            vvsq(il,j)=max(vvsqtst,vvsqmin)
           else
               wexfac = (dfarea(il, j))**(2./(1.+vmasfc))
               vvsqtst1 = vvsq(il,j+1)/wexfac + &
                    (dz(il,j)/(1.+vmasfc))*(buoyan(il,j)+buoyan(il,j+1)/wexfac)
 
!
!! Dynamical entrainment drag version
!
            wexfac=((rhorat(il,j)/rhorat(il,j+1))*dfarea(il,j))**(2./(2.+vmasfc))
            vvsqtst2=vvsq(il,j+1)/wexfac &
                  +(dz(il,j)/(2.+vmasfc))*(buoyan(il, j)+buoyan(il,j+1)/wexfac)
              vvsqtst=min(vvsqtst1,vvsqtst2)
!
!! Background detrainment drag version
            vvsqtst1=vvsqtst
            wexfac = (1./dbfac)**(2./(1.+vmasfc))
            vvsqtst2 = vvsq(il,j+1)/wexfac + &
                (dz(il,j)/(1.+vmasfc))*(buoyan(il,j)+buoyan(il,j+1)/wexfac)
!
            vvsqtst=min(vvsqtst1,vvsqtst2)
!
!! Dynamical detrainment drag version 
!
            vvsqtst1=vvsqtst
            wexfac=(rhorat(il,j+1)/(rhorat(il, j)*dbfac))**(2./vmasfc)
            vvsqtst2 = vvsq(il,j+1)/wexfac + &
               (dz(il, j)/vmasfc)*(buoyan(il, j)+buoyan(il,j+1)/wexfac)
!!
            vvsqtst=max(min(vvsqtst1,vvsqtst2),vvsqmin)
           vvsq(il,j)=max(vvsqtst,vvsqmin)
            vvfac=sqrt(vvsqtst/vvsq(il,j+1))
           dfafc=vvfac*rhorat(il,j)/rhorat(il,j+1)
!!!!
            if (dfafc>dfafcth) then                                  !if #12
                dynent=.true.
            else         
!!!!
            dyndrag=.true 
           end if                                                    !end if #12
!!
           end if                                                    !end if #11
!oct10
! 
!! Effective entrainment and detrainment adjustments 
! 
!!oct15
           if (dyndrag.or.dynent) then                               !if #13
             vvsq(il,j)=max(vvsqtst,vvsqmin)
             vvfac=sqrt(vvsq(il, j)/vvsq(il,j+1))
             dfafc=vvfac*rhorat(il,j)/rhorat(il,j+1)
                  else 
             dfafc=1.0
           end if                                                    !end if #13
            mu(il,j) = mu(il, j+1)*dfarea(il,j)*dbfac*dfafc
            eu(il,j)= mu(il,j+1)*max(dfarea(il,j)-1.0,0.0)/dz(il,j)&
                      +mu(il,j+1)*dfarea(il,j)*dbfac*max(dfafc-1.0,0.0)/dz(il,j)
            du(il,j)= mu(il,j+1)*dfarea(il,j)*max(1.0-dbfac,0.0)/dz(il,j)&
                      +mu(il,j+1)*dfarea(il,j)*dbfac*max(1.0-dfafc,0.0)/dz(il,j)
!!oct15
!
!oct3**adjusted temperature and humidity
!
            if(dyndrag.or.dynent) then                               !if #14
                 denmse=mu(il,j+1)+eu(il,j)*dz(il,j)
                 anumse=mu(il,j+1)*hu(il,j+1) &
                      +dz(il,j)*eu(il,j)*hent(il,j) 
                 hu(il,j)=anumse/denmse
                 anumqt=mu(il,j+1)*qtot(il,j+1) &
                      +dz(il,j)*eu(il,j)*qent(il,j)           
                 qtot(il,j)=anumqt/denmse 
!* 
!*  check for condensation and rain water production
!*
               if(j < jb(il)) then                                   !if #15
                    hueff=hu(il,j)+(hs-hv)*qicd(il,j+1)
                 else
                    hueff=hu(il,j)
               end if                                                !end if #15
                 stest = shat(il,j) &
                       + (hueff-hsthat(il,j))/ &
                         (cpres * (1.+gamhat(il,j)))
                 qtest = qsthat(il,j) &
                       + gamhat(il,j)*(hueff-hsthat(il,j))/ &
                         (hv*(1.+gamhat(il,j)))
                 
               if(qtot(il,j) >= qtest)   then                        !if #16
                    su(il,j)=stest
                    qu(il,j)=qtest
                    qdet(il,j)=qtest
                    sdet(il,j)=stest
!*
!* rain production above the lcl
!*
                    ttst=su(il,j)-grav*zf(il,j)/cpres
!!Dec14_2023
                    t1=235.16
                    t2=273.16
                    friw=0.
                  if(ttst < t2 .and. ttst > t1) then                 !if #17
                       friw = (t2-ttst)/(t2-t1)  
                    else 
                     if(ttst <= t1) then                             !if #18
                          friw=1.
                     end if                                          !end if #18
                  end if                                             !end if #17
!!dec13_2023
                  if(j < jlcl(il)) then                              !if #19
                    !
                    ! Precipitation formation and fallout for the correction step 
                    ! 
                        alphamp=1.-friw 
                        qltmp=(1.-friw)*max(qtot(il,j)-qu(il,j),0.)
                        bffac = 1.0
                        facerfc=qlthres/(bffac*max(qltmp,qlthres/1000.)) 
                        fac=bffac*(1.+facerfc)*exp(-2.*facerfc)       
                        c0=alphamp*fac*c0Sund/sqrt(max(vvsq(il, j),vvsqmin))  
                    else
                         c0=0.
                  end if                                             !end if #19
                    qlfac=c0*mu(il,j)*dz(il,j)/denmse
                    qtest=(qtot(il,j)+qlfac*qu(il,j))/(1.+qlfac)
                    qtot(il,j)=max(qtest, qu(il,j))
                    ql(il,j)=qtot(il,j)-qu(il,j)
!!dec14
                    qld(il,j)=(1.-friw)*ql(il,j)
                    qicd(il,j)=friw*ql(il,j)
                    
!
! correct updraft temperature and humidity
!
                  if(j < jb(il)) then                                !if #20
                       hueff=hu(il,j)+(hs-hv)*qicd(il,j)
                    else
                       hueff=hu(il,j)
                  end if                                             !end if #20
                    stest = shat(il,j) &
                          + (hueff-hsthat(il,j))/ &
                            (cpres*(1.+gamhat(il,j)))
                    qtest = qsthat(il,j) &
                          + gamhat(il,j)*(hueff-hsthat(il,j))/ &
                            (hv*(1.+gamhat(il,j)))
                    su(il,j)=stest
                    qu(il,j)=qtest
                    qdet(il,j)=qtest
                    sdet(il,j)=stest
!*
!* increment precip. at this stage
!*
                    pcpinc=c0*mu(il,j)*dz(il,j)*(qtot(il,j)-qu(il,j)) 
                 else
                    qu(il,j)=qtot(il,j)
                    su(il,j)=(hu(il,j)-hv*qtot(il,j))/cpres
                    ql(il,j)=0.
                    sdet(il,j)=su(il,j)
                    qdet(il,j)=qtot(il,j)
                    qld(il,j)=0.
               end if                                                  !end if #16
!*
!* reevaluate buoyancy at the upper interface
!*
                 ttst=su(il,j)-grav*zf(il,j)/cpres
                 dtvbuoy=ttst-that(il,j) &
                      +.608*that(il,j)*(qu(il,j)-qhat(il,j))
                 buoyan(il,j)=grav*(dtvbuoy/that(il,j)-ql(il,j))
!
!* reevaluate vertical velocity at the upper interface
!
               if(dynent) then                                         !if #21

               wexfac=((rhorat(il,j)/rhorat(il,j+1))*dfarea(il,j))**(2./(2.+vmasfc))
               vvsqtst=vvsq(il,j+1)/wexfac &
                          +(dz(il,j)/(2.+vmasfc))*(buoyan(il, j)+buoyan(il,j+1)/wexfac)
               end if                                                  !end if #21
!
               if(dyndrag) then                                        !if #22
                wexfac = (1./dbfac)**(2./(1.+vmasfc))
                vvsqtst = vvsq(il,j+1)/wexfac + &
                  (dz(il,j)/(1.+vmasfc))*(buoyan(il,j)+buoyan(il,j+1)/wexfac)
                vvfac=sqrt(max(vvsqtst,vvsqmin)/vvsq(il,j+1))
                dfafc=vvfac*rhorat(il,j)/rhorat(il,j+1) 
!
              if(dfafc<1.0) then                                       !if #23
!
                wexfac=(rhorat(il,j+1)/(rhorat(il, j)*dbfac))**(2/vmasfc)
                vvsqtst = vvsq(il,j+1)/wexfac + &
!                      (dz(il, j)/vmasfc)*(buoyan(il, j)+buoyan(il,j+1)/wexfac)
               end if                                                 ! end if #23
!
                 vvsq(il,j)=max(vvsqtst,vvsqmin)
!
             end if                                                   !end if#22
!oct3
               
               if(qld(il,j) > 0.) then                                !if #24
                 jlcl(il)=max(jlcl(il),j)
                  if(buoyan(il,j) > 0.) then                          !if #25
                    jlfc(il)=max(jlfc(il),j)
                  end if                                              !end if#25
               end if                                                 !end if #24
            end if                                                    !end if #14
!*
!*mse/se buoyancy correction
!*
           buoybar=0.5*(buoyan(il,j)+buoyan(il,j+1))
           fmbar=0.5*(mu(il,j)+mu(il,j+1))
           huinc=-dz(il,j)*fmbar*buoybar/(3.*denmse)
           hu(il,j)=hu(il,j)+huinc
           su(il,j)=su(il,j)+huinc/cpres
           sdet(il,j)=sdet(il,j)+huinc/cpres
!*
!* reset jt at this stage if the mass flux is small or  
!* the vertical velocity has diminished to the minimum value
!*
           if(mu(il,j) <= fmmin &
                .or. vvsq(il,j) == vvsqmin) then                      !if#26
              jt(il)=j
           end if                                                     !end if#26
        end if                                                        !end if #1

        totpcp(il)=totpcp(il)+pcpinc
!sep26
        if(zf(il, j)>zbref(il)) then                                  !if #27
             fmbar=0.5*(mu(il,j)+mu(il,j+1))
!oct3_2024             summf(il)=summf(il)+dz(il,j)*max(fmbar,0.) 
        end if                                                        !end if#27
!sep26      
     end do
  end do ! loop 476
  
!c*
!c* final detrainment at the top of the convective region
!c*
  do j=ilev-1,msg+2,-1
     do il=il1g,il2g
        if(j == jt(il) .and. mu(il,j) > 0.) then
           mu(il,j)=0.
           eu(il,j)=0.
           du(il,j)=mu(il,j+1)/dz(il,j)
           sdet(il,j)=su(il,j)
           qdet(il,j)=qu(il,j)
           qld(il,j)=ql(il,j)
        end if
        if (j < jt(il)) then
           eu(il,j)=0.
           du(il,j)=0.
           mu(il,j)=0.
           dfarea(il,j)=0.
           hu(il,j)=hbhat(il,j)
           sdhat(il,j)=sbhat(il,j)
           qdhat(il,j)=qbhat(il,j)
           sdet(il,j)=sbuoy(il,j)
           qdet(il,j)=qbuoy(il,j)
           qld(il,j)=0.
        else
           sdhat(il,j)=su(il,j)
           qdhat(il,j)=qu(il,j)
        end if
     end do
  end do ! loop 480


  do il=il1g,il2g
     fact(il)=0.
     if(jt(il) < j0(il) .and. jlcl(il) > j0(il)+1) then
        jd(il)=jlcl(il)      
        if(jd(il) < jb(il)-1) then
          fact(il)=1.
          md(il,jd(il))=-1.
        end if
        hd(il,jd(il))=cpres*shat(il,jd(il))+hv*qhat(il,jd(il))         
     end if
  end do ! loop 625
	
  do j=msg+2,ilev
     do il=il1g,il2g
        if((j > jd(il) .and. j <= jb(il)) .and. (fact(il) > 0.)) then
           ddentinc=0.0
           md(il,j)=md(il,j-1)-ddentinc*dz(il,j-1)
           ed(il,j-1)=(md(il,j-1)-md(il,j))/dz(il,j-1)
           hd(il,j)=md(il,j-1)/md(il,j)*hd(il,j-1) &
                -dz(il,j-1)/md(il,j)*ed(il,j-1)*hmn(il,j-1)
        end if
     end do
  end do ! loop 650

  !
  ! cc   *********************************************************
  ! cc   calculate updraft and downdraft effects on q and s.
  ! cc   *********************************************************
  !

  do k=msg+1,ilev
     do il=il1g,il2g
!
       if((k >= jd(il).and.k <= jb(il)).and. fact(il) > 0.) then
!! Saturated downdraft
!
         if(switch_saturated_downdraft) then
           sd(il,k)=shat(il,k) + (hd(il,k)-hsthat(il,k))/ &
                (cpres*(1.+gamhat(il,k)))
           qd(il,k) = qsthat(il,k) &
                +(gamhat(il,k)*(hd(il,k)-hsthat(il,k)))/ &
                (hv*(1.+gamhat(il,k)))
         else
!! Unsaturated downdraft with fixed pressure scale (adapted from Betts & Silva Dias , 1979 )
            sdw(il,k) = shat(il,k) + (hd(il,k)-hsthat(il,k))/ &
                (cpres*(1.+gamhat(il,k)))
            qdw(il,k) = qsthat(il,k) &
                +(gamhat(il,k)*(hd(il,k)-hsthat(il,k)))/ &
                (hv*(1.+gamhat(il,k)))
            if (k==jd(il)) then
               qd(il,k)=qhat(il,k)
               sd(il,k)=shat(il,k)
            else
               ratio=max(phat(il,k)-phat(il,k-1),0.)/max(satpres,0.1)
               qd(il,k) = (qd(il,k-1)+ratio*qdw(il,k))/(1.+ratio)
               sd(il,k) = sdw(il,k)+(hv/cpres)*(qdw(il,k)-qd(il,k))
            end if             
         end if 
       end if
     end do
  end do ! loop 670 

  !
  !     * save certain fields to be used in subroutine contra3 for
  !     * sulfur cycle, rather than having to recompute them.
  !
  do j = msg + 1,ilev
    do il = il1g,il2g
      dzo(il,j) = dz(il,j)
      euo(il,j) = eu(il,j)
      edo(il,j) = ed(il,j)
      duo(il,j) = du(il,j)
      mdo(il,j) = md(il,j)
    end do
  end do ! loop 923
  !
  do il = il1g,il2g
    eps0o(il) = eps0(il)
    if(fact(il) > 0.) then

      totevp(il) = totevp(il) + md(il,jd(il)) * qhat(il,jd(il)) &
                   - md(il,jb(il)) * qd(il,jb(il))
    else
      !
      !         * reset indices to ilev to that mb will be zero for rest of code.
      !
      j0(il) = ilev
      jd(il) = ilev
      jt(il) = ilev
    end if

     totpcp(il)=max(totpcp(il),0.)
     totevp(il)=max(totevp(il),0.)


  end do ! loop 925

  ratio=0.
  do j=msg+2,ilev
     do il=il1g,il2g
        if(fact(il) > 0..and. totevp(il) > 0.)  then
           ratio = totpcp(il)/totevp(il)
           md(il,j)=md(il,j)*weight*ratio/(1.+ratio)
           ed(il,j)=ed(il,j)*weight*ratio/(1.+ratio)
        else
           md(il,j) = 0.
           ed(il,j) = 0.
        end if
     end do
  end do ! loop 950

  !
  !     * save fraction of rain which evaporates in the downdrafts.
  !
  do il=il1g,il2g
     wrk(il)=0.
     if (eps0(il) > 0. .and. totevp(il) > 0.) then
        wrk(il)=min(one, weight*totevp(il) &
             /(totevp(il)+totpcp(il)))
     end if
  end do ! loop 960
!
  do j=msg+2,ilev
     do il=il1g,il2g

        if(fact(il) > 0.) then
           if(j >= jt(il) .and. j <= jb(il)) then
               mc(il,j)=mu(il,j)+md(il,j)
           end if
        end if
     end do
  end do ! loop 975
  return
end


!> \file
!! \section sec_theory Theoretical basis
!! \subsection ssec_updrafts Updrafts
!! This routine is based on the deep convection parameterization formulation
!! developed by \cite Zhang1995, henceforth referred to as ZM. The formulation is based on a bulk updraft
!! profile that is comprised of an ensemble of deep convective entraining
!! plumes, all of which have the same cloud-base mass flux. Individual
!! plumes within the ensemble have fixed unique fractional entrainment
!! rates. For a given representative sub-ensemble plume the entrainment
!! rate is determined by specifying the height above cloud-base where
!! the plume buoyancy becomes negative while being positive between this
!! level and the level of of free convection (LFC) for the plume. This
!! level of neutral buoyancy (LNB) is approximated as the level at which
!! the plume temperature is equal to that of the large-scale environment,
!! assumed to be identical to the mean state defined by the model prognostic
!! variables. The detrainment rate of the representative plume is assumed
!! to be zero below the LNB but all of the plume mass is detrained at
!! the LNB.
!! \n
!! \n
!! The bulk mass flux profile consistent with this conceptual framework
!! is given by
!! \n
!! \n
!! \f{equation}{
!! \frac{M_{u}(\lambda_{D}(z),z)}{M_{b}}=\frac{1}{\lambda_{0}(z-z_{b})}\left[exp\lambda_{D}(z)(z-z_{b})-1\right]\tag{1}
!! \f}
!! where \f$z_{b}\f$ is the specified height above the surface of the base
!! of the plume ensemble, \f$\lambda_{D}(z)\f$ is the fractional entrainment
!! profile and \f$M_{b}\f$ is the (independently evaluated) updraft mass
!! flux at the base level. The base updraft mass flux ( \f$M_{b}\f$ ) is
!! evaluated through the closure formulation that is implemented in the
!! subroutine closur10.f.
!! \n
!! \n
!! The fractional entrainment profile function is determined from the
!! following equations
!! \n
!! \f{equation}{
!! h_{b}-\overline{h}_{*}(z)=\lambda_{D}(z)\int_{z_{b}}^{z}[h_{b}-\bar{h}(z')]exp[\lambda_{D}(z)(z'-z))]dz'\tag{2}
!! \f}
!! This follows from application of the following entraining plume moist
!! static energy equation:
!! \n
!! \f{equation}{
!! \frac{\partial h_{p}}{\partial z'}=-\lambda_{D}(z)\left[h_{p}(z')-\bar{h}(z')\right]dz'; z_{b}\leq z'\leq z\tag{3}
!! \f}
!! where the left-hand side of equation (2) is the difference between
!! the boundary values of the plume moist static energy at the base and
!! detrainment levels.
!! \n
!! \n
!! The general definition of the moist static energy for a given temperature
!! (\f$T\f$) and water vapor mixing ratio (\f$r\f$) is \f$h=c_{p}T+L_{v}r+gz\f$
!! where \f$L_{v}\f$ is the latent heat of vaporization and \f$g\f$ is the
!! acceleration due to gravity. Here \f$h_{b}=\bar{h}(z_{b})\f$ where \f$\bar{h}\f$
!! is the large-scale environmental value of the moist static energy,
!! with a corresponding saturation value given by \f$\bar{h}_{*}=c_{p}\bar{T}+L_{v}r_{*}(\bar{T},p)+gz\f$
!! where \f$r_{*}\f$ is the saturation value at the given temperature and
!! pressure. Since it is within the cloudy updraft, the plume is assumed
!! to be saturated with respect to water vapor at the detrainment level.
!! \n
!! \n
!! Equation (2) is implicitly nonlinear in \f$\lambda_{D}\f$ because of
!! the dependence of \f$h_{p}\f$ on that quantity through equation (3).
!! An extended Newton-Raphson scheme, using a three-term Taylor expansion
!! about an initial guess value is used to evaluate this quantity. The
!! method of <em> reversion of series </em> employed to extract an accurate
!! approximation in a single iteration using an initial guess of zero
!! (corresponding to an undiluted plume).The formulation of this procedure
!! is discussed in the appendix of ZM, Limitations on the maximum
!! value of \f$\lambda_{D}\f$ are imposed it two ways: (1) an absolute limit
!! is set through specification of the FMAX variable (units \f$m^{-1})\f$
!! ; (2) the lowest level of detrainment is required to be at or above
!! the level of minimum \f$\bar{h}_{*}\f$ .The above procedure for determining
!! the \f$\lambda_{D}\f$ profile is carried out from this level upward until
!! the LNB for a non-entraining plume is reached.
!! \n
!! \n
!! A further constraint is that \f$\lambda_{D}\f$ must not increase with
!! height. This is consistent with the underlying plume ensemble framework
!! proposed by \cite Arakawa1974, and adapted in the ZM bulk
!! formulation, wherein individual plumes are distinguished by their
!! fractional entrainment rates with large entrainment rates being associated
!! with shallower plumes. However, local non-monotonic variations in
!! the \f$\bar{h}_{*}\f$ profile can in some cases cause the procedure outlined
!! above to produce a value of \f$\lambda_{D}\f$ at a given level that is
!! larger than the value at the level below it. This implies the existence
!! of a narrow layer with locally reduced buoyancy for the plume that
!! would otherwise detrain at the upper level. It is reasonable to assume
!! that this plume would have sufficient upward momentum to penetrate
!! the small region of negative buoyancy without undergoing substantial
!! detrainment. Therefore in these circumstances the value at the lower
!! level is reset to the larger of the two.
!! \n
!! \n
!! Once the \f$\lambda_{D}\f$ profile is evaluated the mass flux profile
!! and corresponding entrainment and detrainment profiles mare evaluated.
!! These are formally defined as stated in equations (5) of ZM. In practice,
!! for the discretized formulation used in the model, the mass flux is
!! defined at layer interfaces while entrainment and detrainment are
!! evaluated at the center points of the layers. This is done, for the
!! layer (\f$j\f$) between interface levels (\f$j,j+1\f$) (indexed from the
!! top downward) by evaluating the mass flux at the upper interface as
!! \f$M_{u}(\lambda_{D}(z_{j}),z_{j})\f$ and also a ``non-detraining''
!! mass flux \f$M_{u}^{ND}=M_{u}(\lambda_{D}(z_{j+1}),z_{j})\f$. The the
!! layer updraft entrainment and detrainment rates \f$\left(E_{j,j+1},D_{j,j+1}\right)\f$
!! are defined as
!! \n
!! \f{equation}{
!! E_{j,j+1}=\frac{M_{u}^{ND}-M_{u}(\lambda_{D}(z_{j+1}),z_{j+1})}{z_{j}-z_{j+1}}\tag{4}
!! \f}
!! \f{equation}{
!! D_{j,j+1}=\frac{M_{u}^{ND}-M_{u}(\lambda_{D}(z_{j}),z_{j})}{z_{j}-z_{j+1}}\tag{5}
!! \f}
!! Since, by construction, \f$\lambda_{D}\f$ does not increase with height,
!! these quantities will be non-negative. The expression for the detrainment
!! rate is a discrete approximation to equation (5a) of ZM.
!! \n
!! \n
!! Using the above determined mass flux, entrainment and detrainment
!! profiles, discretized versions of equations (6) in ZM are solved for
!! the bulk updraft properties. These equations are first combined into
!! a budget equation for the bulk updraft moist static energy (\f$h_{u})\f$
!! which is discretized and used to evaluate this quantity starting from
!! from the specified base level. The top of the convective layer is
!! determined as the highest level (\f$z_{t})\f$ such that \f$h_{u}\geq\bar{h}_{*}\f$
!! for \f$z_{b}\leq z\leq z_{t}\f$ . The bulk mass flux, entrainment and
!! detrainment are set to zero above this level.
!! \n
!! \n
!! The base level is typically below the lifting condensation level (LCL)
!! of the bulk updraft. The bulk updraft is assumed to be unsaturated
!! with respect to water vapor below the LCL. Accordingly the budget
!! equations for the dry static energy (\f$S_{u}=c_{p}T_{u}+gz)\f$ and the
!! water vapor mixing ratio (\f$q_{u})\f$ are solved separately starting
!! from the base level assuming that there is no condensation. Using
!! the corresponding bulk updraft temperature and ambient pressure the
!! saturation value of the water vapor pressure and the corresponding
!! water vapor mixing ratio are evaluated. The LCL is set as the lowest
!! level where this saturation mixing ratio is less that the bulk updraft
!! mixing ratio calculated assuming no condensation. Above this level
!! the bulk updraft is assumed to be saturated with respect to water
!! vapor, i.e. \f$q_{u}=q_{*}(T_{u},p)\f$. In this case, given the bulk
!! updraft moist static energy, pressure and height above the surface,
!! the corresponding temperature is a the solution of the equation
!! \n
!! \f{equation}{
!! c_{p}T_{u}+L_{v}q_{*}(T_{u},p)+gz=h_{u}\tag{6}
!! \f}
!! The left-hand side of this expression can be approximated with a
!! two-term Taylor expansion about \f$\bar{h}_{*}\f$ to give the following
!! approximate expressions for the updraft dry static energy and water
!! vapor mixing ratio:
!! \n
!! \f{equation}{
!! q_{u}\sim q_{*}(\bar{\bar{T},p)+\frac{\gamma}{L_{v}(1+\gamma)}\left(h_{u}-\bar{h}_{*}\right)}\tag{7}
!! \f}
!! \f{equation}{
!! S_{u}=\bar{S}+\frac{(h_{u}-\bar{h}_{*})}{1+\gamma}\tag{8}
!! \f}
!! where \f$\gamma=1+(L_{v}/c_{p})(\partial q_{*}/\partial\bar{T)}\f$ .
!! These approximations are used to evaluate the effective condensation
!! rate for layer (\f$j,j+1\f$) in accord with a discretized representation
!! of equation (6a) of ZM where the updraft dry static energy, water
!! vapor and liquid water mixing ratios are evaluated at layer interfaces
!! while the dry static energy and water vapor mixing ratio for the environment
!! are evaluated at the mid-points of the layers in terms of the large-scale
!! mean (prognostic) variables and interpolated to layer interfaces.
!! \n
!! \n
!! <em> Note that mixed phase and ice-phase effects are ignored in the
!! operational version of the ZM scheme. </em>
!! \n
!! \n
!! The liquid water mixing ratio of the bulk updraft is evaluated at
!! layer interfaces using a discretized version of equation (6c) in ZM.
!! The layer-mean liquid water detrainment is assumed to be a weighted
!! average of the values at the upper and lower interfaces with a specified
!! weight parameter (\f$BETA\leq1\f$) for the upper interface contribution.
!! The form of the precipitation flux term shown in equation 7 of ZM
!! has been retained but the constant conversion factor (\f$C_{0})\f$ has
!! been replaced by a specified vertical profile function that allows
!! for the efficiency of precipitation formation to be reduced below
!! the environmental freezing level and enhanced above it.
!! \n
!! \subsection ssec_downdrafts Downdrafts
!! A saturated, evaporatively driven bulk downdraft is included. The
!! basic formulation for this bulk downdraft is similar to that outlined
!! in ZM but simplified in CanAM implementation by setting the downdraft
!! entrainment to zero. The downdraft is initiated at the base
!! of the lowest detrainment level with the downdraft moist static energy
!! set equal to the large-scale environmental value. Between this level
!! and the base level of the convective layer the mass flux and moist
!! static energy of the downdraft are assumed to be independent of height.
!! The downdraft detrains in the layer immediately below the base level.
!! Since it is assumed to be saturated with respect to water vapor, the
!! downdraft dry static energy and water vapor mixing ratio are evaluated
!! in that layer using similar approximations to those used to evaluate
!! updraft properties where the updraft is saturated. The magnitude of
!! the downdraft mass flux, relative the that of the updraft at the base
!! of the convective layer is determined in terms of the precipitation
!! production in the updraft and the evaporation in the downdraft as
!! \n
!! \f{equation}{
!! \frac{M_{d}}{M_{b}}=-\left(\frac{\mu PCP}{\mu PCP+EVP}\right)\tag{9}
!! \f}
!! where \f$PCP\f$,\f$EVP\f$ are, respectively the precipitation production per
!! unit updraft base mass flux and the evaporation of rainwater in the
!! downdraft per unit downdraft mass flux. The weighting parameter \f$\mu\f$ is
!! specified to be 0.75 in the CanAM implementation. This parameter
!! sets the maximum fraction of the precipitation produced in the updraft
!! that can be evaporated in the downdraft if the downdraft maximum evaporation
!! rate is large relative to it.
!! \n
!! \subsection ssec_down_entrainment Downdraft entrainment
!!
!! Downdraft entrainment effects can be included as in ZM by replacing
!! this code
!> \code
!!      DO 630 J=MSG+1,ILEV
!!      DO 630 IL=IL1G,IL2G
!!        IF (EPS0(IL)>0.)                                        THEN
!!          ZDEF(IL)=ZFD(IL)-ZF(IL,J)
!!          IF ((J==JD(IL)) .AND. FACT(IL)>0.)                  THEN
!!            MD(IL,J)=-1.
!!          END IF
!!          IF ((J==JB(IL)) .AND. FACT(IL)>0.)                  THEN
!!            MD(IL,J)=-1.
!!          END IF
!!          IF ((J<JB(IL)) .AND. ZDEF(IL)>0.)                  THEN
!!            MD(IL,J)=-1.
!!          END IF
!!        END IF
!!  630 CONTINUE
!! \endcode
!! with this code
!> \code
!!      DO 630 J=MSG+1,ILEV
!!      DO 630 IL=IL1G,IL2G
!!          ZDEF(IL)=ZFD(IL)-ZF(IL,J)
!!          IF ((J==JD(IL)) .AND. FACT(IL)>0.) THEN
!!             MD(IL,J)=-ALFA(IL)
!!          END IF
!!
!!          IF ((J==JB(IL)) .AND. FACT(IL)>0.) THEN
!!              MD(IL,J)=-1.
!!          END IF
!!
!!          IF ((J<JB(IL)) .AND. ZDEF(IL)>0. .AND. EPS0(IL)>0.) THEN
!!            MD(IL,J)=-ALFA(IL)/(2.*EPS0(IL))*(EXP(2.*EPS0(IL)*ZDEF(IL))-1.)/ZDEF(IL)
!!          END IF
!!      630 CONTINUE
!! \endcode
