!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!	
#include "cppdef_config.h"

	subroutine ent2per (e,esiz,f,fsiz,d,dsiz,ni,nk,kount,trnch)
        use debaexe
        use phy_options
	use phybus
        use psizes_19
        implicit none
#include <arch_specific.hf>
        integer :: ni, nk, kount, trnch
        integer :: esiz, fsiz,dsiz
        integer :: i, j, k, l,kmax,ik, ikl
        real    :: e(esiz), f(fsiz), d(dsiz)

        ik(i,k) = (k-1)*ni + i 
	ikl(i,k,l,kmax) =(k-1)*ni +i +(l-1)*ni*kmax
        integer indx,lght,soit

#include "comrow12.cdk"

      real fveg,fwat,sandij,thlqij,dzgij,thicij,sandx,depthx
      integer nurb,n,nt
      integer nc4to8
!      
      real rhow, rhoice, rlim, tzeroc, dzthird
! 
      data rhow   /1.0e3/
      data rhoice /0.917e3/
      data rlim   /0.025/
      data tzeroc /273.16/
      data dzthird/3.75/
!
      save rhow, rhoice, rlim, tzeroc, dzthird

      real ww,tw,a,asq,grav,rgas,rgocp,rgoasq,cpres,rgasv,cpresv
      common /params/ ww,     tw,    a,     asq,  grav, rgas,  rgocp,
     +                    rgoasq, cpres, rgasv, cpresv

      real pi,rvord,tfrez,hs,hv,daylnt
      common /param1/ pi,     rvord, tfrez, hs,   hv,   daylnt

      integer m
!       ilgl=ilg*ntld
!       ilgk=ilg*ntlk
!       ilgw=ilg*ntwt
!       ilgm=max(ilgl,ilgk,ilgw)
!       ilglc=ilgl*ican

!Check physics_input_table for the number of levels

        do i=0, ni-1
        f(N_ISEEDROW +ik(i,1))=d(seed1+i)
        f(N_ISEEDROW +ik(i,2))=d(seed2+i)
        f(N_ISEEDROW +ik(i,3))=d(seed3+i)
        f(N_ISEEDROW +ik(i,4))=d(seed4+i)
        enddo

!Check physics_input_table for the number of levels

      if(kount.eq.0) then

        do i=0, ni-1
        f(N_GTROW +i)=f(WRK_SST+i)
        enddo

        do n = 2,ntraca
        call phybusindx ('TR/'//trim(adv_Tr3d_name_S(n))//':P','D',
     +  indx,lght,soit)
        do k = 1,nk
        do i = 1,ni
           d(indx + ik(i,k))=1.e-20
        end do
        end do
        end do

        do n = 1,ntracna
        call phybusindx (trim(nadv_Tr3d_name_S(n)),'P',indx,lght,soit)
        do k = 1,nk-1
        do i = 1,ni
         f(indx + ik(i,k))=1.e-20
        enddo
        enddo
        enddo

        do k=1,levox
        do i=0, ni-1
        f(N_H2O2ROW+ik(i,k))=f(N_H2O2ROL+ik(i,k))
        f(N_HNO3ROW+ik(i,k))=f(N_HNO3ROL+ik(i,k))
        f(N_NH3ROW+ik(i,k))=f(N_NH3ROL+ik(i,k))
        f(N_NH4ROW+ik(i,k))=f(N_NH4ROL+ik(i,k))
        f(N_NO3ROW+ik(i,k))=f(N_NO3ROL+ik(i,k))
        f(N_O3ROW+ik(i,k))=f(N_O3ROL+ik(i,k))
        f(N_OHROW+ik(i,k))=f(N_OHROL+ik(i,k))
        enddo
        enddo

        do k=1,levoz
        do i=0, ni-1
        f(N_OZROW+ik(i,k))=f(N_OZROL+ik(i,k))
        enddo
        enddo

        do k=1,levozc
        do i=0, ni-1
        f(N_O3CROW+ik(i,k))=f(N_O3CROL+ik(i,k))
        enddo
        enddo

        do i=0,ni-1
        f(N_DMSOROW+i)=f(N_DMSOROL+i)
        f(N_EDMSROW+i)=f(N_EDMSROL+i)
        f(N_EOSTROW+i)=f(N_EOSTROL+i)
	enddo

#if defined transient_aerosol_emissions
        do k=1,levwf
        do i=0, ni-1
        f(N_FBBCROW+ik(i,k))=f(N_FBBCROL+ik(i,k))
        enddo
        enddo

        do k=1,levair
        do i=0, ni-1
        f(N_FAIRROW+ik(i,k))=f(N_FAIRROL+ik(i,k))
        enddo
        enddo
#if defined emists
        do i=0, ni-1
        f(N_SAIRROW+i)=f(N_SAIRROL+i)
        f(N_SSFCROW+i)=f(N_SSFCROL+i)
        f(N_SBIOROW+i)=f(N_SBIOROL+i)
        f(N_SSHIROW+i)=f(N_SSHIROL+i)
        f(N_SSTKROW+i)=f(N_SSTKROL+i)
        f(N_SFIRROW+i)=f(N_SFIRROL+i)
        f(N_OAIRROW+i)=f(N_OAIRROL+i)
        f(N_OSFCROW+i)=f(N_OSFCROL+i)
        f(N_OBIOROW+i)=f(N_OBIOROL+i)
        f(N_OSHIROW+i)=f(N_OSHIROL+i)
        f(N_OSTKROW+i)=f(N_OSTKROL+i)
        f(N_OFIRROW+i)=f(N_OFIRROL+i)
        f(N_BAIRROW+i)=f(N_BAIRROL+i)
        f(N_BSFCROW+i)=f(N_BSFCROL+i)
        f(N_BBIOROW+i)=f(N_BBIOROL+i)
        f(N_BSHIROW+i)=f(N_BSHIROL+i)
        f(N_BSTKROW+i)=f(N_BSTKROL+i)
        f(N_BFIRROW+i)=f(N_BFIRROL+i)
	enddo
#endif
#endif

#if defined (explvol)
        do i=0, ni-1
        f(N_VTAUROW+i)=f(N_VTAUROL+i)
	f(N_TROPROW+i)=f(N_TROPROL+i)
	enddo

        do k=1,LEVSA*NBS
        do i=0, ni-1
        f(N_SW_EXT_SA_ROW+ik(i,k))=f(N_SW_EXT_SA_ROL+ik(i,k))
	f(N_SW_SSA_SA_ROW+ik(i,k))=f(N_SW_SSA_SA_ROL+ik(i,k))
	f(N_SW_G_SA_ROW+ik(i,k))=f(N_SW_G_SA_ROL+ik(i,k))
        enddo
        enddo	

        do k=1,LEVSA*NBL
        do i=0, ni-1
        f(N_LW_EXT_SA_ROW+ik(i,k))=f(N_LW_EXT_SA_ROL+ik(i,k))
        f(N_LW_SSA_SA_ROW+ik(i,k))=f(N_LW_SSA_SA_ROL+ik(i,k))
        f(N_LW_G_SA_ROW+ik(i,k))=f(N_LW_G_SA_ROL+ik(i,k))
        enddo
        enddo

        do k=1,LEVSA
        do i=0, ni-1
        f(N_W055EXT_SA_ROW+ik(i,k))=f(N_W055EXT_SA_ROL+ik(i,k))
        f(N_W110EXT_SA_ROW+ik(i,k))=f(N_W110EXT_SA_ROL+ik(i,k))
        f(N_PRESURE_SA_ROW+ik(i,k))=f(N_PRESURE_SA_ROL+ik(i,k))
        enddo
        enddo
#endif

        do i=0, ni-1
	f(N_PDSFROW+i)=f(N_PDSFROL+i)
	f(N_SUZ0ROW+i)=f(N_SUZ0ROL+i)
	enddo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        if(ntld.gt.0) then
	  do n=1,ntld
	  do i=0,ni-1
            f(N_FAREROT + ik(i,n) ) = f(N_FLNDROW + i )
	  enddo
	  enddo
        endif

        do nt=1,ntlk
          n=ntld+nt
	  if(iktnam(nt).eq.nc4to8(" ULK")) then	
	    do i=0,ni-1
	      f(N_FAREROT + ik(i,n) ) = f(N_FLKUROW + i )
	    enddo
          elseif(iktnam(nt).eq.nc4to8(" RWT")) then	  
	    do i=0,ni-1
	      f(N_FAREROT + ik(i,n) ) = (1. - f(N_LRINROW + i ))*
     +        f(N_FLKRROW + i )
            enddo
	  elseif(iktnam(nt).eq.nc4to8(" RIC")) then
	    do i=0,ni-1
              f(N_FAREROT + ik(i,n) ) = f(N_LRINROW + i )*
     +        f(N_FLKRROW + i )
            enddo
	  else
            CALL XIT('INIT12',-4)	
          endif
        enddo

        do i=0,ni-1
          if(f(N_FLKUROW + i).ne.0.) then
            f(N_LZICROW + i) = f(N_LUIMROW + i)/913.
#if defined (cslm)
            f(N_NLKLROW + i) = real(nint(f(N_HLAKROW + i)/0.50))    ! DELZLK=0.5
            f(N_DELUROW + i) = 0.
            f(N_T0LKROW + i) = max(f(N_GTROW + i),277.16)
            f(N_TKELROW + i) = 1.0E-12                ! TKEMIN=1.0E-12
            f(N_LDMXROW + i) = 0.5*nint(f(N_NLKLROW + i))-1
            f(N_DTMPROW + i) = 0.
C
c           * Initial mixed layer temp (celsius), density, expansivity,
c           * and reduced gravity.
C
            f(N_RHOMROW + i) = 999.975*
     1               (1.-8.2545E-6*((f(N_T0LKROW + i)-tfrez)-3.9816)*
     2               ((f(N_T0LKROW + i)-tfrez)-3.9816))
            f(N_EXPWROW + i) = -1.0*(-2.*999.975*8.2545E-6*
     1               ((f(N_T0LKROW + i)-tfrez)-3.9816))/f(N_RHOMROW + i)
            f(N_GREDROW + i) = grav*abs(RHOW-f(N_RHOMROW + i))/rhow
C
C           * ABORT CONDITIONS FOR CSLM.
C
            if(f(N_NLKLROW + i) .gt. real(NLKLM)) then    
              CALL XIT('INIT12',-12)
            endif
C
            if(f(N_GREDROW + i).LE.0.)  THEN
              CALL XIT('INIT12',-14)
            endif
C
            do l=1,f(N_NLKLROW + i)
              f(N_TLAKROW + ik(i,l))=max(f(N_GTROW + i),277.16)
            enddo
#endif
#if defined (flake)
            f(N_HLAKROW + i) = MIN( f(N_HLAKROW + i),60. )
            f(N_LDMXROW + i) = MIN( 0.25*f(N_HLAKROW + i),10. )
            f(N_LSHPROW + i) = 0.5             ! the value used for C_T_min in Flake.
            f(N_LTAVROW + i) = 283.15
            f(N_LTICROW + i) = 273.15
            f(N_LTMXROW + i) = 283.15
            f(N_LTSNROW + i) = 273.15
            f(N_LTWBROW + i) = 283.15
#endif
          endif  
        enddo

        do nt=1,ntwt
	  n=ntld+ntlk+nt
	  if(iwtnam(nt).eq.nc4to8(" WAT")) then
	    do i=0,ni-1
	      f(N_FAREROT + ik(i,n) ) = (1. - f(N_SICNROW + i ))*
     +        (1. - f(N_FLNDROW + i ) - f(N_FLKRROW + i) - 
     +        f(N_FLKUROW + i ) )
            enddo
	  elseif(iwtnam(nt).eq.nc4to8(" SIC")) then
	    do i=0,ni-1
              f(N_FAREROT + ik(i,n) ) = f(N_SICNROW + i )*
     +        (1. - f(N_FLNDROW + i ) - f(N_FLKRROW + i) - 
     +        f(N_FLKUROW + i ) )
            enddo
	  else
            CALL XIT('INIT12',-1)
          endif
        enddo

        do i=0,ni-1
	  if(f(N_SANDROT + ikl(i,1,1,ntld)) .eq.-4.0 .and. 
     +    f(N_SNOROW + i).gt.60.0) f(N_SNOROW + i)=60.
        enddo

        do i=0,ni-1
	  if(f(N_SNOROW + i).gt.1.0e-3) then
            f(N_RHONROW +i ) = 300.
            f(N_ANROW   +i ) = 0.84
	    f(N_FNROW   +i ) = 1.
            f(N_REFROW  +i ) = 5.45256270447e-05
            f(N_BCSNROW +i ) = 0.
	  else
	    f(N_SNOROW  +i ) = 0.
	    f(N_RHONROW +i ) = 0.
            f(N_ANROW   +i ) = 0.
	    f(N_FNROW   +i ) = 0.
            f(N_REFROW  +i ) = 0.
            f(N_BCSNROW +i ) = 0.
	  endif
        enddo

        do i=0,ni-1
          f(N_EMISROW + i ) = 1.
        enddo

        do i=0,ni-1
          f(N_TNROW + i ) = min(f(N_GTROW + i ), tzeroc)
        enddo

        do i=0,ni-1
          if(f(N_FLNDROW + i).gt.0.) then
            if(f(N_GTROW + i).gt.tzeroc) then
              do n=1,ntld
                f(N_TTROT + ik(i,n)) = 1.0
              enddo
            else
              do n=1,ntld
                f(N_TTROT + ik(i,n)) = 0.0
              enddo
	    endif
            do n=1,ntld
              f(N_TVROT + ik(i,n)) = f(N_GTROW +i)
            enddo
	  else
	    do n=1,ntld
	      f(N_TTROT + ik(i,n)) = 2.0
	      f(N_TVROT + ik(i,n)) = 0.
	    enddo
	  endif
  
          do n=1,ntld
    	    fveg=0.
  	    do l=1,icanp1
	      fveg=fveg+f(N_FCANROT + ikl(i,n,l,ntld))
	    enddo
	    if(fveg.gt.1.0) then
	      do l=1,icanp1
                f(N_FCANROT + ikl(i,n,l,ntld))=f(N_FCANROT + 
     +          ikl(i,n,l,ntld))/fveg
	      enddo
	    endif
          enddo

          do n=1,ntld
	    do l=1,ignd
              sandx=f(N_SANDROT + ikl(i,n,l,ntld))
              depthx=zbot(l)-delz(l)+rlim
	      if(f(N_SANDROT +ikl(i,n,1,ntld)).eq.-4) then
	        f(N_SANDROT + ikl(i,n,l,ntld))=-4.
	        f(N_THLQROT + ikl(i,n,l,ntld))=0.
	        f(N_THICROT + ikl(i,n,l,ntld))=1.
	        f(N_TGROT   + ikl(i,n,l,ntld))=
     +          min(f(N_TGROT + ikl(i,n,l,ntld)),tzeroc)
              elseif(sandx.NE.-3. AND. f(N_DPTHROT + ik(i,n))
     +        .lt.depthx) then
                f(N_SANDROT + ikl(i,n,l,ntld))=-3.
                f(N_THLQROT + ikl(i,n,l,ntld))=0.
                f(N_THICROT + ikl(i,n,l,ntld))=0.
	      endif
            enddo
          enddo
        enddo
C
C       * Initialization of grid-average (untiled) albedoes.
C 
        do i=0,ni-1
          if(f(N_SICNROW + i).ge.0.15 .or. f(N_snorow + i).gt.0.) then
            f(N_CSALROL + ik(i,1))=0.778
            f(N_SALBROL + ik(i,1))=0.778
            f(N_CSALROL + ik(i,2))=0.443
            f(N_SALBROL + ik(i,2))=0.443
            f(N_CSALROL + ik(i,3))=0.055
            f(N_SALBROL + ik(i,3))=0.055
            f(N_CSALROL + ik(i,4))=0.036
            f(N_SALBROL + ik(i,4))=0.036
          else
            f(N_CSALROL + ik(i,1))=0.15
            f(N_SALBROL + ik(i,1))=0.15
            f(N_CSALROL + ik(i,2))=0.15
            f(N_SALBROL + ik(i,2))=0.15
            f(N_CSALROL + ik(i,3))=0.15
            f(N_SALBROL + ik(i,3))=0.15
            f(N_CSALROL + ik(i,4))=0.15
            f(N_SALBROL + ik(i,4))=0.15
          endif
        enddo   
C
C       * Other tiled fields which exist over ALL tiles.
C
C       * First, general initialization for all tiles to start.
C
        do i=0,ni-1
          do m=1,im
            f(N_EMISROT + ik(i,m))=0.
            f(N_CSALROT + ikl(i,m,1,im))=0.
            f(N_SALBROT + ikl(i,m,1,im))=0.
            f(N_CSALROT + ikl(i,m,2,im))=0.
            f(N_SALBROT + ikl(i,m,2,im))=0.
            f(N_CSALROT + ikl(i,m,3,im))=0.
            f(N_SALBROT + ikl(i,m,3,im))=0.
            f(N_CSALROT + ikl(i,m,4,im))=0.
            f(N_SALBROT + ikl(i,m,4,im))=0.
C
            f(N_GTROT   + ik(i,m)) = f(N_GTROW + i)
            f(N_SNOROT  + ik(i,m)) = 0.
            f(N_ANROT   + ik(i,m)) = 0.
            f(N_FNROT   + ik(i,m)) = 0.
            f(N_TNROT   + ik(i,m)) = 0.
            f(N_RHONROT + ik(i,m)) = 0.
            f(N_REFROT  + ik(i,m)) = 0.
            f(N_BCSNROT + ik(i,m)) = 0.
          enddo
C
C         * LAND TILES.
C
          do m=1,ntld
            if(f(N_FLNDROW + i).gt.0.) then
C
C             * Set ROT fields from initialized read-in ROW fields (getgg14)
C             * and above.
C
              f(N_EMISROT + ik(i,m))=1.
              f(N_CSALROT + ikl(i,m,1,im))=0.25
              f(N_SALBROT + ikl(i,m,1,im))=0.25
              f(N_CSALROT + ikl(i,m,2,im))=0.25
              f(N_SALBROT + ikl(i,m,2,im))=0.25
              f(N_CSALROT + ikl(i,m,3,im))=0.25
              f(N_SALBROT + ikl(i,m,3,im))=0.25
              f(N_CSALROT + ikl(i,m,4,im))=0.25
              f(N_SALBROT + ikl(i,m,4,im))=0.25
C
              if(f(N_SNOROW + i).gt.0.) then
                f(N_SNOROT  + ik(i,m)) = f(N_SNOROW  + i)
                f(N_ANROT   + ik(i,m)) = f(N_ANROW   + i)
                f(N_FNROT   + ik(i,m)) = f(N_FNROW   + i)
                f(N_TNROT   + ik(i,m)) = f(N_TNROW   + i)
                f(N_RHONROT + ik(i,m)) = f(N_RHONROW + i)
                f(N_REFROT  + ik(i,m)) = f(N_REFROW  + i)
                f(N_BCSNROT + ik(i,m)) = f(N_BCSNROW + i)
              else
                f(N_SNOROT  + ik(i,m)) = 0.
                f(N_ANROT   + ik(i,m)) = 0.
	        f(N_FNROT   + ik(i,m)) = 0.
                f(N_TNROT   + ik(i,m)) = 0.
                f(N_RHONROT + ik(i,m)) = 0.
                f(N_REFROT  + ik(i,m)) = 0.
                f(N_BCSNROT + ik(i,m)) = 0.
              endif
            endif
          enddo
C
C         * UNRESOLVED LAKES.
C
          if(f(N_FLKUROW + i).gt.0.) then
            if(f(N_LUINROW + i).gt.0.) then
	      f(N_GTROT   + ik(i,iulak))=273.15
              f(N_EMISROT + ik(i,iulak))=1.
              f(N_CSALROT + ikl(i,iulak,1,im))=0.778
              f(N_SALBROT + ikl(i,iulak,1,im))=0.778
              f(N_CSALROT + ikl(i,iulak,2,im))=0.443
              f(N_SALBROT + ikl(i,iulak,2,im))=0.443
              f(N_CSALROT + ikl(i,iulak,3,im))=0.055
              f(N_SALBROT + ikl(i,iulak,3,im))=0.055
              f(N_CSALROT + ikl(i,iulak,4,im))=0.036
              f(N_SALBROT + ikl(i,iulak,4,im))=0.036	  
            else
	      f(N_GTROT   + ik(i,iulak))=f(N_GTROW + i)
              f(N_EMISROT + ik(i,iulak))=0.97   !EMSW
              f(N_CSALROT + ikl(i,iulak,1,im))=0.05
              f(N_SALBROT + ikl(i,iulak,1,im))=0.05
              f(N_CSALROT + ikl(i,iulak,2,im))=0.05
              f(N_SALBROT + ikl(i,iulak,2,im))=0.05
              f(N_CSALROT + ikl(i,iulak,3,im))=0.05
              f(N_SALBROT + ikl(i,iulak,3,im))=0.05
              f(N_CSALROT + ikl(i,iulak,4,im))=0.05
              f(N_SALBROT + ikl(i,iulak,4,im))=0.05
            endif
          endif
C
C         * RESOLVED LAKES (ASSUMED NO INITIAL SNOW AND ALL ICE-COVERED).
C
          if(f(N_FLKRROW + i).gt.0.) then
            if(f(N_LRINROW + i).gt.0.) then
	      f(N_GTROT   + ik(i,irlic))=273.15
              f(N_EMISROT + ik(i,irlic))=1.
              f(N_CSALROT + ikl(i,irlic,1,im))=0.778
              f(N_SALBROT + ikl(i,irlic,1,im))=0.778
              f(N_CSALROT + ikl(i,irlic,2,im))=0.443
              f(N_SALBROT + ikl(i,irlic,2,im))=0.443
              f(N_CSALROT + ikl(i,irlic,3,im))=0.055
              f(N_SALBROT + ikl(i,irlic,3,im))=0.055
              f(N_CSALROT + ikl(i,irlic,4,im))=0.036
              f(N_SALBROT + ikl(i,irlic,4,im))=0.036	  	  
            endif
            if(f(N_LRINROW + i).LT.1.) then
	      f(N_GTROT   + ik(i,irlwt))=f(N_GTROW + i)
              f(N_EMISROT + ik(i,irlwt))=0.97   !EMSW
              f(N_CSALROT + ikl(i,irlwt,1,im))=0.05
              f(N_SALBROT + ikl(i,irlwt,1,im))=0.05
              f(N_CSALROT + ikl(i,irlwt,2,im))=0.05
              f(N_SALBROT + ikl(i,irlwt,2,im))=0.05
              f(N_CSALROT + ikl(i,irlwt,3,im))=0.05
              f(N_SALBROT + ikl(i,irlwt,3,im))=0.05
              f(N_CSALROT + ikl(i,irlwt,4,im))=0.05
              f(N_SALBROT + ikl(i,irlwt,4,im))=0.05
            endif
          endif
C 
C         * OCEAN TILES (ASSUME NO SNOW AND ICE-COVERED).
C
          fwat=1. - f(N_FLNDROW + i) - f(N_FLKUROW + i) - 
     +         f(N_FLKRROW + i)
          if(fwat.gt.0.) then
            if(f(N_SICNROW + i).gt.0.) then
	      f(N_GTROT   + ik(i,iosic))=273.15
              f(N_EMISROT + ik(i,iosic))=1.
              f(N_CSALROT + ikl(i,iosic,1,im))=0.778
              f(N_SALBROT + ikl(i,iosic,1,im))=0.778
              f(N_CSALROT + ikl(i,iosic,2,im))=0.443
              f(N_SALBROT + ikl(i,iosic,2,im))=0.443
              f(N_CSALROT + ikl(i,iosic,3,im))=0.055
              f(N_SALBROT + ikl(i,iosic,3,im))=0.055
              f(N_CSALROT + ikl(i,iosic,4,im))=0.036
              f(N_SALBROT + ikl(i,iosic,4,im))=0.036	  	  
            endif
            if(f(N_SICNROW + i).LT.1.) then
	      f(N_GTROT   + ik(i,iowat))=f(N_GTROW + i)
              f(N_EMISROT + ik(i,iowat))=0.97   !EMSW
              f(N_CSALROT + ikl(i,iowat,1,im))=0.05
              f(N_SALBROT + ikl(i,iowat,1,im))=0.05
              f(N_CSALROT + ikl(i,iowat,2,im))=0.05
              f(N_SALBROT + ikl(i,iowat,2,im))=0.05
              f(N_CSALROT + ikl(i,iowat,3,im))=0.05
              f(N_SALBROT + ikl(i,iowat,3,im))=0.05
              f(N_CSALROT + ikl(i,iowat,4,im))=0.05
              f(N_SALBROT + ikl(i,iowat,4,im))=0.05
            endif
          endif
        enddo

        do i=0,ni-1
	do n=1,ntld
	  if(f(N_SANDROT + ikl(i,n,1,ntld)).eq.-4.) 
     +    f(N_TTROT + ik(i,n))=-2.
	enddo
        enddo

        do i=0,ni-1
	do n=1,ntld
	  f(N_TBASROT + ik(i,n)) = f(N_TGROT + ikl(i,n,ignd,ntld))
	  f(N_TAVROT  + ik(i,n)) = f(N_TVROT + ik(i,n))
	  f(N_QAVROT  + ik(i,n)) = 0.5e-4
	  f(N_MVROT   + ik(i,n)) = 0.
	enddo
        enddo

        do i=0,ni-1
        do n=1,ntld
	  f(N_TSFSROT + ikl(i,n,1,ntld)) = tzeroc
          f(N_TSFSROT + ikl(i,n,2,ntld)) = tzeroc
          f(N_TSFSROT + ikl(i,n,3,ntld)) = f(N_TGROT + ikl(i,n,1,ntld))
          f(N_TSFSROT + ikl(i,n,4,ntld)) = f(N_TGROT + ikl(i,n,1,ntld))
        enddo
        enddo

        do i=0,ni-1
	  f(N_PBLTROW + i) = real(ILEV)
          f(N_TCVROW  + i) = real(ILEV)
	  f(N_GTAROW  + i) = f(N_GTROW + i)
          f(N_STMXROW + i) = f(N_GTROW + i)
          f(N_STMNROW + i) = f(N_GTROW + i)
        enddo

        do n=1,ntrac
	do k=1,nk
	do i=0,ni-1
	  f(N_SFRCROL + (n-1)*nk*ni + ik(i,k)) = 1.
	enddo
	enddo
        enddo

      endif !kount

        do i=0, ni-1
        if(f(N_FAREROT + ik(i,IOWAT)).gt.0.0) then
        f(N_GTROT +ik(i,IOWAT))=f(WRK_SST+i)
        endif
        enddo

      return
      end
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
