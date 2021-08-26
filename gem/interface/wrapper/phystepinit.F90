!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
#include "cppdef_config.h"

subroutine phystepinit(f, fsiz, d, dsiz, ni, nk, kount, trnch)
  use debaexe
  use phy_options
  use phybus
  use psizes_19
  use clip_boundary_values
  implicit none

  integer,               intent(in)    :: ni     !< Number of grid point (along x)
  integer,               intent(in)    :: nk     !< Number of model vertical levels
  integer,               intent(in)    :: kount  !< Current time step count (from start of model integration)
  integer,               intent(in)    :: trnch  !< Latitude slice index
  integer,               intent(in)    :: dsiz   !< Size of the Physics dynamic bus
  integer,               intent(in)    :: fsiz   !< Size of the Physics permanent bus
  real, dimension(dsiz), intent(inout) :: d      !<  Physics dynamic bus
  real, dimension(fsiz), intent(inout), target :: f  !<  Physics permanent bus

  integer :: i !<
  integer :: j !<
  integer :: k !<
  integer :: l !<
  integer :: kmax !<
  integer :: ik !<
  integer :: ikl !<

  ik(i,k) = (k-1)*ni + i
  ikl(i,k,l,kmax) =(k-1)*ni +i +(l-1)*ni*kmax
  integer :: indx !<
  integer :: lght !<
  integer :: soit !<

  real :: fveg !<
  real :: fwat !<
  real :: sandij !<
  real :: thlqij !<
  real :: dzgij !<
  real :: thicij !<
  real :: sandx !<
  real :: depthx !<
  integer :: nurb !<
  integer :: n !<
  integer :: nt !<
  integer, external :: nc4to8 !<
  !
  real, parameter :: rhow = 1.0e3    !< Water density, kg/m3
  real, parameter :: rlim = 0.025    !<
  real, parameter :: tzeroc = 273.16 !< Zero-point temperature, K
  !
  ! sic_min and t_freeze could be set in the gem_setting in the future (part of adjustable parameters?)
  real, parameter :: sic_min  = 45.0    !<
  real, parameter :: t_freeze = 271.2   !< Zero-point temperature, K

  real :: ww !<
  real :: tw !<
  real :: a !<
  real :: asq !<
  real :: grav !<
  real :: rgas !<
  real :: rgocp !<
  real :: rgoasq !<
  real :: cpres !<
  real :: rgasv !<
  real :: cpresv !<
  common /params/ ww,     tw,    a,     asq,  grav, rgas,  rgocp, &
                     rgoasq, cpres, rgasv, cpresv

  real :: pi !<
  real :: rvord !<
  real :: tfrez !<
  real :: hs !<
  real :: hv !<
  real :: daylnt !<
  common /param1/ pi,     rvord, tfrez, hs,   hv,   daylnt

  integer :: m !<
  integer :: n_gtrot_wat

  real, dimension(ni) :: gtano !<
  real, pointer, dimension(:) :: gtrot_wat
  real, pointer, dimension(:) :: sicnrow
  real, pointer, dimension(:) :: sicrow
  real, pointer, dimension(:) :: flndrow

#define MKPTR1DN(PNAME,PIDX,NI,PBUS) nullify(PNAME); if (PIDX>0) PNAME(1:NI) => PBUS(PIDX:)

  if (kount == 0) then

     do n = 2,ntraca
        call phybusindx ('TR/'//trim(adv_Tr3d_name_S(n))//':P','D', indx,lght,soit)
        do k = 1,nk
           do i = 0,ni-1
              d(indx + ik(i,k))=1.e-20
           end do
        end do
     end do

     do n = 1,ntracna
        call phybusindx (trim(nadv_Tr3d_name_S(n)),'P',indx,lght,soit)
        do k = 1,nk
           do i = 0,ni-1
              f(indx + ik(i,k))=1.e-20
           end do
        end do
     end do

     do k=1,levox
        do i=0, ni-1
           f(n_h2o2row+ik(i,k))=f(n_h2o2rol+ik(i,k))
           f(n_hno3row+ik(i,k))=f(n_hno3rol+ik(i,k))
           f(n_nh3row+ik(i,k))=f(n_nh3rol+ik(i,k))
           f(n_nh4row+ik(i,k))=f(n_nh4rol+ik(i,k))
           f(n_no3row+ik(i,k))=f(n_no3rol+ik(i,k))
           f(n_o3row+ik(i,k))=f(n_o3rol+ik(i,k))
           f(n_ohrow+ik(i,k))=f(n_ohrol+ik(i,k))
        end do
     end do

     do k=1,levoz
        do i=0, ni-1
           f(n_ozrow+ik(i,k))=f(n_ozrol+ik(i,k))
        end do
     end do

     do k=1,levozc
        do i=0, ni-1
           f(n_o3crow+ik(i,k))=f(n_o3crol+ik(i,k))
        end do
     end do

     do i=0,ni-1
        f(n_dmsorow+i)=f(n_dmsorol+i)
        f(n_edmsrow+i)=f(n_edmsrol+i)
        f(n_eostrow+i)=f(n_eostrol+i)
     end do

#if defined transient_aerosol_emissions
     do k=1,levwf
        do i=0, ni-1
           f(n_fbbcrow+ik(i,k))=f(n_fbbcrol+ik(i,k))
        end do
     end do

     do k=1,levair
        do i=0, ni-1
           f(n_fairrow+ik(i,k))=f(n_fairrol+ik(i,k))
        end do
     end do
#if defined emists
     do i=0, ni-1
        f(n_sairrow+i)=f(n_sairrol+i)
        f(n_ssfcrow+i)=f(n_ssfcrol+i)
        f(n_sbiorow+i)=f(n_sbiorol+i)
        f(n_sshirow+i)=f(n_sshirol+i)
        f(n_sstkrow+i)=f(n_sstkrol+i)
        f(n_sfirrow+i)=f(n_sfirrol+i)
        f(n_oairrow+i)=f(n_oairrol+i)
        f(n_osfcrow+i)=f(n_osfcrol+i)
        f(n_obiorow+i)=f(n_obiorol+i)
        f(n_oshirow+i)=f(n_oshirol+i)
        f(n_ostkrow+i)=f(n_ostkrol+i)
        f(n_ofirrow+i)=f(n_ofirrol+i)
        f(n_bairrow+i)=f(n_bairrol+i)
        f(n_bsfcrow+i)=f(n_bsfcrol+i)
        f(n_bbiorow+i)=f(n_bbiorol+i)
        f(n_bshirow+i)=f(n_bshirol+i)
        f(n_bstkrow+i)=f(n_bstkrol+i)
        f(n_bfirrow+i)=f(n_bfirrol+i)
     end do
#endif
#endif

#if defined (explvol)
     do i=0, ni-1
        f(n_vtaurow+i)=f(n_vtaurol+i)
        f(n_troprow+i)=f(n_troprol+i)
     end do

     do k=1,levsa*nbs
        do i=0, ni-1
           f(n_sw_ext_sa_row+ik(i,k))=f(n_sw_ext_sa_rol+ik(i,k))
           f(n_sw_ssa_sa_row+ik(i,k))=f(n_sw_ssa_sa_rol+ik(i,k))
           f(n_sw_g_sa_row+ik(i,k))=f(n_sw_g_sa_rol+ik(i,k))
        end do
     end do

     do k=1,levsa*nbl
        do i=0, ni-1
           f(n_lw_ext_sa_row+ik(i,k))=f(n_lw_ext_sa_rol+ik(i,k))
           f(n_lw_ssa_sa_row+ik(i,k))=f(n_lw_ssa_sa_rol+ik(i,k))
           f(n_lw_g_sa_row+ik(i,k))=f(n_lw_g_sa_rol+ik(i,k))
        end do
     end do

     do k=1,levsa
        do i=0, ni-1
           f(n_w055ext_sa_row+ik(i,k))=f(n_w055ext_sa_rol+ik(i,k))
           f(n_w110ext_sa_row+ik(i,k))=f(n_w110ext_sa_rol+ik(i,k))
           f(n_presure_sa_row+ik(i,k))=f(n_presure_sa_rol+ik(i,k))
        end do
     end do
#endif

     do i=0, ni-1
        f(n_pdsfrow+i)=f(n_pdsfrol+i)
        f(n_suz0row+i)=f(n_suz0rol+i)
     end do

!
     do n=1,ntld
        do i=0,ni-1
           f(n_farerot + ik(i,n)) = f(n_flndrow + i)
        end do
     end do

     do nt=1,ntlk
        n=ntld+nt
        if (iktnam(nt) == nc4to8(" ULK")) then
           do i=0,ni-1
              f(n_farerot + ik(i,n)) = f(n_flkurow + i)
           end do
        else if(iktnam(nt) == nc4to8(" RWT")) then
           do i=0,ni-1
              f(n_farerot + ik(i,n) ) = (1. - f(n_lrinrow + i)) * f(n_flkrrow + i)
           end do
        else if(iktnam(nt) == nc4to8(" RIC")) then
           do i=0,ni-1
              f(n_farerot + ik(i,n) ) = f(n_lrinrow + i) * f(n_flkrrow + i)
           end do
        else
           call xit('INIT12',-4)
        end if
     end do

     do i=0,ni-1
        if (f(n_flkurow + i).ne.0.) then
           f(n_lzicrow + i) = f(n_luimrow + i)/913.
#if defined (cslm)
           f(n_nlklrow + i) = real(nint(f(n_hlakrow + i)/0.50))    ! delzlk=0.5
           f(n_delurow + i) = 0.
           f(n_t0lkrow + i) = max(f(n_gtrow + i),277.16)
           f(n_tkelrow + i) = 1.0e-12                ! tkemin=1.0e-12
           f(n_ldmxrow + i) = 0.5*nint(f(n_nlklrow + i))-1
           f(n_dtmprow + i) = 0.
!
!          * initial mixed layer temp (celsius), density, expansivity,
!          * and reduced gravity.
!
           f(n_rhomrow + i) = 999.975* &
                    (1.-8.2545e-6*((f(n_t0lkrow + i)-tfrez)-3.9816)* &
                    ((f(n_t0lkrow + i)-tfrez)-3.9816))
           f(n_expwrow + i) = -1.0*(-2.*999.975*8.2545e-6* &
                    ((f(n_t0lkrow + i)-tfrez)-3.9816))/f(n_rhomrow + i)
           f(n_gredrow + i) = grav*abs(rhow-f(n_rhomrow + i))/rhow
!
!          * ABORT CONDITIONS FOR CSLM.
!
           if (f(n_nlklrow + i)  >  real(nlklm)) then
              call xit('INIT12',-12)
           end if
!
           if (f(n_gredrow + i) <= 0.) then
              call xit('INIT12',-14)
           end if
!
           do l=1,f(n_nlklrow + i)
              f(n_tlakrow + ik(i,l))=max(f(n_gtrow + i),277.16)
           end do
#endif
#if defined (flake)
           f(n_hlakrow + i) = min( f(n_hlakrow + i),60. )
           f(n_ldmxrow + i) = min( 0.25*f(n_hlakrow + i),10. )
           f(n_lshprow + i) = 0.5             ! the value used for c_t_min in flake.
           f(n_ltavrow + i) = 283.15
           f(n_lticrow + i) = 273.15
           f(n_ltmxrow + i) = 283.15
           f(n_ltsnrow + i) = 273.15
           f(n_ltwbrow + i) = 283.15
#endif
        end if
     end do

     do nt=1,ntwt
        n=ntld+ntlk+nt
        if (iwtnam(nt) == nc4to8(" WAT")) then
           do i=0,ni-1
              f(n_farerot + ik(i,n) ) = (1. - f(n_sicnrow + i )) * &
               (1. - f(n_flndrow + i ) - f(n_flkrrow + i) -        &
                   f(n_flkurow + i ) )
           end do
        else if(iwtnam(nt) == nc4to8(" SIC")) then
           do i=0,ni-1
              f(n_farerot + ik(i,n) ) = f(n_sicnrow + i ) * &
              (1. - f(n_flndrow + i ) - f(n_flkrrow + i) - f(n_flkurow + i ) )
           end do
        else
           call xit('INIT12',-1)
        end if
     end do

     do i=0,ni-1
        if (f(n_sandrot + ikl(i,1,1,ntld)) == -4.0 .and. &
            f(n_snorow + i) > 60.0) f(n_snorow + i)=60.
     end do

     do i=0,ni-1
        if (f(n_snorow + i) > 1.0e-3) then
           f(n_rhonrow +i ) = 300.
           f(n_anrow   +i ) = 0.84
           f(n_fnrow   +i ) = 1.
           f(n_refrow  +i ) = 5.45256270447e-05
           f(n_bcsnrow +i ) = 0.
        else
           f(n_snorow  +i ) = 0.
           f(n_rhonrow +i ) = 0.
           f(n_anrow   +i ) = 0.
           f(n_fnrow   +i ) = 0.
           f(n_refrow  +i ) = 0.
           f(n_bcsnrow +i ) = 0.
        end if
     end do

     do i=0,ni-1
        f(n_emisrow + i ) = 1.
     end do

     do i=0,ni-1
        f(n_tnrow + i ) = min(f(n_gtrow + i ), tzeroc)
     end do

     do i=0,ni-1
        if (f(n_flndrow + i) > 0.) then
           if (f(n_gtrow + i) > tzeroc) then
              do n=1,ntld
                f(n_ttrot + ik(i,n)) = 1.0
              end do
           else
              do n=1,ntld
                 f(n_ttrot + ik(i,n)) = 0.0
              end do
           end if
           do n=1,ntld
              f(n_tvrot + ik(i,n)) = f(n_gtrow +i)
           end do
        else
           do n=1,ntld
              f(n_ttrot + ik(i,n)) = 2.0
              f(n_tvrot + ik(i,n)) = 0.
           end do
        end if

        do n=1,ntld
           fveg=0.
           do l=1,icanp1
              fveg=fveg+f(n_fcanrot + ikl(i,n,l,ntld))
           end do
           if (fveg > 1.0) then
              do l=1,icanp1
                 f(n_fcanrot + ikl(i,n,l,ntld))=f(n_fcanrot + &
                   ikl(i,n,l,ntld))/fveg
              end do
           end if
        end do

        do n=1,ntld
           do l=1,ignd
              sandx=f(n_sandrot + ikl(i,n,l,ntld))
              depthx=zbot(l)-delz(l)+rlim
              if (f(n_sandrot +ikl(i,n,1,ntld)) == -4) then
                 f(n_sandrot + ikl(i,n,l,ntld))=-4.
                 f(n_thlqrot + ikl(i,n,l,ntld))=0.
                 f(n_thicrot + ikl(i,n,l,ntld))=1.
                 f(n_tgrot   + ikl(i,n,l,ntld))= &
                   min(f(n_tgrot + ikl(i,n,l,ntld)),tzeroc)
              else if(sandx /= -3. .and. f(n_dpthrot + ik(i,n)) < depthx) then
                 f(n_sandrot + ikl(i,n,l,ntld))=-3.
                 f(n_thlqrot + ikl(i,n,l,ntld))=0.
                 f(n_thicrot + ikl(i,n,l,ntld))=0.
              end if
           end do
        end do
     end do
!
!      * initialization of grid-average (untiled) albedoes.
!
     do i=0,ni-1
        if (f(n_sicnrow + i) >= 0.15 .or. f(n_snorow + i) > 0.) then
           f(n_csalrol + ik(i,1))=0.778
           f(n_salbrol + ik(i,1))=0.778
           f(n_csalrol + ik(i,2))=0.443
           f(n_salbrol + ik(i,2))=0.443
           f(n_csalrol + ik(i,3))=0.055
           f(n_salbrol + ik(i,3))=0.055
           f(n_csalrol + ik(i,4))=0.036
           f(n_salbrol + ik(i,4))=0.036
        else
           f(n_csalrol + ik(i,1))=0.15
           f(n_salbrol + ik(i,1))=0.15
           f(n_csalrol + ik(i,2))=0.15
           f(n_salbrol + ik(i,2))=0.15
           f(n_csalrol + ik(i,3))=0.15
           f(n_salbrol + ik(i,3))=0.15
           f(n_csalrol + ik(i,4))=0.15
           f(n_salbrol + ik(i,4))=0.15
        endif
     end do
!
!      * other tiled fields which exist over all tiles.
!
!      * first, general initialization for all tiles to start.
!
     do i=0,ni-1
        do m=1,im
           f(n_emisrot + ik(i,m))=0.
           f(n_csalrot + ikl(i,m,1,im))=0.
           f(n_salbrot + ikl(i,m,1,im))=0.
           f(n_csalrot + ikl(i,m,2,im))=0.
           f(n_salbrot + ikl(i,m,2,im))=0.
           f(n_csalrot + ikl(i,m,3,im))=0.
           f(n_salbrot + ikl(i,m,3,im))=0.
           f(n_csalrot + ikl(i,m,4,im))=0.
           f(n_salbrot + ikl(i,m,4,im))=0.
!
           f(n_gtrot   + ik(i,m)) = f(n_gtrow + i)
           f(n_snorot  + ik(i,m)) = 0.
           f(n_anrot   + ik(i,m)) = 0.
           f(n_fnrot   + ik(i,m)) = 0.
           f(n_tnrot   + ik(i,m)) = 0.
           f(n_rhonrot + ik(i,m)) = 0.
           f(n_refrot  + ik(i,m)) = 0.
           f(n_bcsnrot + ik(i,m)) = 0.
        end do
!
!        * land tiles.
!
        do m=1,ntld
           if (f(n_flndrow + i) > 0.) then
!
!            * set rot fields from initialized read-in row fields (getgg14)
!            * and above.
!
              f(n_emisrot + ik(i,m))=1.
              f(n_csalrot + ikl(i,m,1,im))=0.25
              f(n_salbrot + ikl(i,m,1,im))=0.25
              f(n_csalrot + ikl(i,m,2,im))=0.25
              f(n_salbrot + ikl(i,m,2,im))=0.25
              f(n_csalrot + ikl(i,m,3,im))=0.25
              f(n_salbrot + ikl(i,m,3,im))=0.25
              f(n_csalrot + ikl(i,m,4,im))=0.25
              f(n_salbrot + ikl(i,m,4,im))=0.25
!
              if (f(n_snorow + i) > 0.) then
                 f(n_snorot  + ik(i,m)) = f(n_snorow  + i)
                 f(n_anrot   + ik(i,m)) = f(n_anrow   + i)
                 f(n_fnrot   + ik(i,m)) = f(n_fnrow   + i)
                 f(n_tnrot   + ik(i,m)) = f(n_tnrow   + i)
                 f(n_rhonrot + ik(i,m)) = f(n_rhonrow + i)
                 f(n_refrot  + ik(i,m)) = f(n_refrow  + i)
                 f(n_bcsnrot + ik(i,m)) = f(n_bcsnrow + i)
              else
                 f(n_snorot  + ik(i,m)) = 0.
                 f(n_anrot   + ik(i,m)) = 0.
                 f(n_fnrot   + ik(i,m)) = 0.
                 f(n_tnrot   + ik(i,m)) = 0.
                 f(n_rhonrot + ik(i,m)) = 0.
                 f(n_refrot  + ik(i,m)) = 0.
                 f(n_bcsnrot + ik(i,m)) = 0.
              end if
           end if
        end do
!
!        * unresolved lakes.
!
        if (f(n_flkurow + i) > 0.) then
           if (f(n_luinrow + i) > 0.) then
              f(n_gtrot   + ik(i,iulak))=273.15
              f(n_emisrot + ik(i,iulak))=1.
              f(n_csalrot + ikl(i,iulak,1,im))=0.778
              f(n_salbrot + ikl(i,iulak,1,im))=0.778
              f(n_csalrot + ikl(i,iulak,2,im))=0.443
              f(n_salbrot + ikl(i,iulak,2,im))=0.443
              f(n_csalrot + ikl(i,iulak,3,im))=0.055
              f(n_salbrot + ikl(i,iulak,3,im))=0.055
              f(n_csalrot + ikl(i,iulak,4,im))=0.036
              f(n_salbrot + ikl(i,iulak,4,im))=0.036
           else
              f(n_gtrot   + ik(i,iulak))=f(n_gtrow + i)
              f(n_emisrot + ik(i,iulak))=0.97   !emsw
              f(n_csalrot + ikl(i,iulak,1,im))=0.05
              f(n_salbrot + ikl(i,iulak,1,im))=0.05
              f(n_csalrot + ikl(i,iulak,2,im))=0.05
              f(n_salbrot + ikl(i,iulak,2,im))=0.05
              f(n_csalrot + ikl(i,iulak,3,im))=0.05
              f(n_salbrot + ikl(i,iulak,3,im))=0.05
              f(n_csalrot + ikl(i,iulak,4,im))=0.05
              f(n_salbrot + ikl(i,iulak,4,im))=0.05
           end if
        end if
!
!        * resolved lakes (assumed no initial snow and all ice-covered).
!
        if (f(n_flkrrow + i) > 0.) then
           if (f(n_lrinrow + i) > 0.) then
               f(n_gtrot   + ik(i,irlic))=273.15
               f(n_emisrot + ik(i,irlic))=1.
               f(n_csalrot + ikl(i,irlic,1,im))=0.778
               f(n_salbrot + ikl(i,irlic,1,im))=0.778
               f(n_csalrot + ikl(i,irlic,2,im))=0.443
               f(n_salbrot + ikl(i,irlic,2,im))=0.443
               f(n_csalrot + ikl(i,irlic,3,im))=0.055
               f(n_salbrot + ikl(i,irlic,3,im))=0.055
               f(n_csalrot + ikl(i,irlic,4,im))=0.036
               f(n_salbrot + ikl(i,irlic,4,im))=0.036
           end if
           if (f(n_lrinrow + i) < 1.) then
              f(n_gtrot   + ik(i,irlwt))=f(n_gtrow + i)
              f(n_emisrot + ik(i,irlwt))=0.97   !emsw
              f(n_csalrot + ikl(i,irlwt,1,im))=0.05
              f(n_salbrot + ikl(i,irlwt,1,im))=0.05
              f(n_csalrot + ikl(i,irlwt,2,im))=0.05
              f(n_salbrot + ikl(i,irlwt,2,im))=0.05
              f(n_csalrot + ikl(i,irlwt,3,im))=0.05
              f(n_salbrot + ikl(i,irlwt,3,im))=0.05
              f(n_csalrot + ikl(i,irlwt,4,im))=0.05
              f(n_salbrot + ikl(i,irlwt,4,im))=0.05
           end if
        end if
!
!        * ocean tiles (assume no snow and ice-covered).
!
        fwat=1. - f(n_flndrow + i) - f(n_flkurow + i) - f(n_flkrrow + i)
        if (fwat > 0.) then
           if (f(n_sicnrow + i) > 0.) then
              f(n_gtrot   + ik(i,iosic))=273.15
              f(n_emisrot + ik(i,iosic))=1.
              f(n_csalrot + ikl(i,iosic,1,im))=0.778
              f(n_salbrot + ikl(i,iosic,1,im))=0.778
              f(n_csalrot + ikl(i,iosic,2,im))=0.443
              f(n_salbrot + ikl(i,iosic,2,im))=0.443
              f(n_csalrot + ikl(i,iosic,3,im))=0.055
              f(n_salbrot + ikl(i,iosic,3,im))=0.055
              f(n_csalrot + ikl(i,iosic,4,im))=0.036
              f(n_salbrot + ikl(i,iosic,4,im))=0.036
           end if
           if (f(n_sicnrow + i) < 1.) then
              f(n_gtrot   + ik(i,iowat))=f(n_gtrow + i)
              f(n_emisrot + ik(i,iowat))=0.97   !emsw
              f(n_csalrot + ikl(i,iowat,1,im))=0.05
              f(n_salbrot + ikl(i,iowat,1,im))=0.05
              f(n_csalrot + ikl(i,iowat,2,im))=0.05
              f(n_salbrot + ikl(i,iowat,2,im))=0.05
              f(n_csalrot + ikl(i,iowat,3,im))=0.05
              f(n_salbrot + ikl(i,iowat,3,im))=0.05
              f(n_csalrot + ikl(i,iowat,4,im))=0.05
              f(n_salbrot + ikl(i,iowat,4,im))=0.05
           end if
        end if
     end do

     do i=0,ni-1
        do n=1,ntld
           if (f(n_sandrot + ikl(i,n,1,ntld)) == -4.) &
              f(n_ttrot + ik(i,n))=-2.
        end do
     end do

     do i=0,ni-1
        do n=1,ntld
           f(n_tbasrot + ik(i,n)) = f(n_tgrot + ikl(i,n,ignd,ntld))
           f(n_tavrot  + ik(i,n)) = f(n_tvrot + ik(i,n))
           f(n_qavrot  + ik(i,n)) = 0.5e-4
           f(n_mvrot   + ik(i,n)) = 0.
     end do
        end do

     do i=0,ni-1
        do n=1,ntld
           f(n_tsfsrot + ikl(i,n,1,ntld)) = tzeroc
           f(n_tsfsrot + ikl(i,n,2,ntld)) = tzeroc
           f(n_tsfsrot + ikl(i,n,3,ntld)) = f(n_tgrot + ikl(i,n,1,ntld))
           f(n_tsfsrot + ikl(i,n,4,ntld)) = f(n_tgrot + ikl(i,n,1,ntld))
        end do
     end do

     do i=0,ni-1
        f(n_pbltrow + i) = real(ilev)
        f(n_tcvrow  + i) = real(ilev)
        f(n_gtarow  + i) = f(n_gtrow + i)
        f(n_stmxrow + i) = f(n_gtrow + i)
        f(n_stmnrow + i) = f(n_gtrow + i)
     enddo

     do n=1,ntrac
        do k=1,nk
           do i=0,ni-1
              f(n_sfrcrol + (n-1)*nk*ni + ik(i,k)) = 1.
           end do
        end do
     end do
  !
  !     * initialize angle to due e-w for gwd launching to zero for agcm.
  !     * this will **not** be true for rcm wrapper !
  !
     do i=0, ni-1
        f(n_phierow +i) = 0.0
     end do

  else

     do i=0, ni-1
        if (f(n_farerot + ik(i,iowat)) > 0.0) then
           f(n_gtrot +ik(i,iowat))=f(wrk_sst +i)
        end if
     end do

     do i=0, ni-1
        f(n_sicrow +i) =f(wrk_sic +i)
        f(n_sicnrow +i)=f(wrk_sicn +i)
     end do

  end if !kount

  n_gtrot_wat = n_gtrot + (iowat - 1) * ni
  MKPTR1DN(gtrot_wat, n_gtrot_wat, ni, f)
  MKPTR1DN(sicnrow,   n_sicnrow,   ni, f)
  MKPTR1DN(sicrow ,   n_sicrow,    ni, f)
  MKPTR1DN(flndrow,   n_flndrow,   ni, f)

  gtano=0.
  call apply_clipping_gt_sic_sicn(gtrot_wat, gtano, sicrow, sicnrow, flndrow, &
                                  ni, 1, ni, sic_min, t_freeze)

#if defined (agcm_ctem)
  if (kstart == kount) then
!
!ctem - initialize intercellular co2 concentrations to zero
!
     indx = 0
     do n = 1, ntld
        do i = 1, ni
           f(n_fsnowrtl + indx) = 0.
           f(n_tcanortl + indx) = 0.
           f(n_tcansrtl + indx) = 0.
              f(n_tartl + indx) = 0.
              indx = indx + 1
        end do
     end do

     indx = 0
     do k = 1, ictem
        do n = 1, ntld
           do i = 1, ni
               f(n_ancgrtl + indx) = 0.
               f(n_ancsrtl + indx) = 0.
              f(n_rmlcgrtl + indx) = 0.
              f(n_rmlcsrtl + indx) = 0.
              indx = indx + 1
           end do
        end do
     end do

     indx = 0
     do k = 1, ignd
        do n = 1, ntld
           do i = 1, ni
                f(n_tbarrtl + indx) = 0.
               f(n_tbarcrtl + indx) = 0.
              f(n_tbarcsrtl + indx) = 0.
               f(n_tbargrtl + indx) = 0.
              f(n_tbargsrtl + indx) = 0.
              f(n_thliqcrtl + indx) = 0.
              f(n_thliqgrtl + indx) = 0.
              f(n_thicecrtl + indx) = 0.
              indx = indx + 1
           end do
        end do
     end do
  end if
#endif

  return
end subroutine phystepinit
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
