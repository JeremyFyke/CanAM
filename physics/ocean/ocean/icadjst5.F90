!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine icadjst5(sic,sicn,sno,ogt,gc,bwgo,fmi,ilsl,jl, &
                          delt,ilg,il1,il2)
  !
  !     * jun 20/2013 - m.lazare. new version for gcm17 (no change in answer):
  !     *                         - initialize fmi to zero.
  !     *                         - set sicn=0. if all snow/ice melted.
  !     * apr 23/2010 - m.lazare. previous version icadjst4 for gcm15i,gcm16:
  !     *                         - mixed layer depth now 10m
  !     *                           instead of 50 m.
  !     * may 29/2006 - m.lazare. previous version icadjst3 for gcm15f/g/h
  !     *                         which now has gcinit as an internal work
  !     *                         array.
  !     * jan 04/2005 - m.lazare/ previous version icadjst2:
  !     *           d.robitaille. - vectorized version which has a
  !     *                           a 1-day timescale for icemelt/growth
  !     *                           instead of 10 days.
  !     * jul 27/99 - s.tinis.    previous version icadjst.
  !     *
  !     * subroutine to do initial ice adjustment in agcm when coupled
  !     * to mom ocean model. if ocean target temperature is less than
  !     * freezing, ice is grown and negative fresh water flux is
  !     * calculated. if ocean target temperature is greater than
  !     * freezing, ice is melted and positive fresh water flux is
  !     * calculated
  !
  !********************************************************************
  !
  !     * dictionary of variables used in this subroutine
  !
  !     *  1. array elements:
  !
  !     bwgo  - contribution to net freshwater flux into ocean upper
  !             due to initial ice growth or melt
  !     fmi   - that portion of heat flux from ocean to ice which is used
  !             to melt ice, calculated for diagnostic purposes (w m-2)
  !     gc    - ground cover type (1.=pack ice, 0.=open water, -1.=land)
  !     gcinit- initial ground cover type before adjustment (internal)
  !     ilsl  - longitude index array for gathered points
  !     jl    - latitude index array for gathered points
  !     ogt   - ocean upper-layer temperature, initially passed from
  !             ocean model and modified here (k)
  !     sic   - sea ice amount (kg m-2)
  !     sicn  - sea ice concentration (0-1)
  !     sno   - snow amount (kg m-2)
  !
  !     *  2. parameters
  !
  !     cp    - heat capacity of upper-layer sea water (j m-2 k-1)
  !     cpw   - heat capacity of sea water (j kg k-1)
  !     dep   - depth of ocean upper-layer (m)
  !     dnsw  - density of sea water (kg m-3)
  !     delt  - model time step (s)
  !     gtfsw - freezing temperature of sea water (k)
  !     hf    - latent heat of fusion (=hs-hv) (j kg-1)
  !     hs    - latent heat of sublimation (j kg-1)
  !     hv    - latent heat of vaporization (j kg-1)
  !     ilg   - number of longitude points
  !     il1   - starting latitude index
  !     il2   - ending   latitude index
  !     sicmin- minimum sea ice amount, below which grid cell is
  !             considered open water (kg m-2)
  !
  !*******************************************************************
  !
  !     i/o arrays:
  !
  real, intent(inout),dimension(ilg) :: sic !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: sicn !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: sno !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: ogt !< Variable description\f$[units]\f$
  real, intent(inout),dimension(ilg) :: gc !< Variable description\f$[units]\f$
  real, intent(out),  dimension(ilg) :: bwgo !< Variable description\f$[units]\f$
  real, intent(out),  dimension(ilg) :: fmi !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg) :: ilsl !< Variable description\f$[units]\f$
  integer, intent(in),dimension(ilg) :: jl !< Variable description\f$[units]\f$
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
  !     * internal work array:
  !
  real,   dimension(ilg) :: gcinit !<
  !
  common /param1/ pi,rvord,tfrez,hs,hv,daylnt
  common /param3/ csno,cpack,gtfsw,rkhi,sbc,snomax
  common /param5/ coni,deni,sicmin,dfsic,conf
  !
  !     * specify ocean properties (cpw and dnsw are values at freezing
  !     * temp and 35 ppt salinity)
  !
  data     cpw,     dep,      dnsw/ &
        3.990e+3,   10.,      1025./
  !=======================================================================
  !     * calculate heat capacity per unit area of upper-ocean layer
  !
  cp=dnsw*cpw*dep
  hf=hs-hv
  !
  !     * initialize fmi,bwgo to zero
  !     * note initial ground cover type
  !
  do il=il1,il2
    fmi   (il)=0.
    bwgo  (il)=0.
    gcinit(il)=gc(il)
  end do
  !
  nptschg=0
  do il=il1,il2
    if (gc(il)>-0.5) then
      !
      !       * test ocean upper-layer temperature: if less than freezing point,
      !       * grow more ice
      !
      if (ogt(il)<gtfsw) then
        dsic    =cp*(gtfsw-ogt(il))/hf            ! calculate increase in ice mass
        fmi (il)=-dsic*hf/delt                    ! calc. ocean->ice heat flux
        ogt (il)=gtfsw                            ! reset ocean temp. to freezing
        sic (il)=sic(il)+dsic                     ! increase ice mass
        bwgo(il)=bwgo(il)-dsic/delt               ! calc. implied fresh water flux
        !
        !         * reset ground cover type if it has changed; set sicn=0.15 if this is
        !         * new ice forming.
        !
        if (sic(il)>=sicmin) then
          gc(il)=1.
          if (gcinit(il) < 0.5) sicn(il)=0.15
        end if
        !
      else
        !
        dmass=cp*(ogt(il)-gtfsw)/hf               ! snow/ice mass that can be melted
        !                                                   ! in a one-day time-scale
        !
        if (sno(il)+sic(il)<=dmass) then
          !
          !           * more heat is available than snow and ice together, so melt both
          !
          tmass   =sno(il)+sic(il)                ! calc. total mass available
          ogt (il)=ogt(il)-tmass*hf/cp            ! calc. new ocean temperature
          fmi (il)=tmass*hf/delt                  ! calc. ocean->ice heat flux
          bwgo(il)=bwgo(il)+tmass/delt            ! calc. implied fresh water flux
          sic (il)=0.                             ! reset ice mass to zero
          sno (il)=0.                             ! reset snow mass to zero
          gc  (il)=0.                             ! set ground cover type to ocean
          sicn(il)=0.                             ! reset ice fraction to zero
          !
        else if (sic(il)>=dmass) then
          !
          !           * there is more ice than available heat, so only melt ice
          !
          ogt (il)=ogt(il)-dmass*hf/cp            ! calc. new ocean temperature
          fmi (il)=dmass*hf/delt                  ! calc. ocean -> ice heat flux
          bwgo(il)=bwgo(il)+dmass/delt            ! calc. implied fresh water flux
          sic (il)=sic(il)-dmass                  ! reduce ice mass by melt amount
          !
          if (sic(il)+sno(il)<sicmin) then
            sic(il)=sic(il)+sno(il)
            sno(il)=0.
          else if (sic(il)<sicmin) then
            sno(il)=sno(il)-(sicmin-sic(il))
            sic(il)=sicmin
          end if
          !
          !           * reset ground cover type if it has changed
          !
          if (sic(il)<sicmin) then
            gc  (il)=0.
            sicn(il)=0.
          end if
          !
        else if (sic(il)<dmass .and. sno(il)+sic(il)>dmass) then
          !
          !           * there is more heat available than ice, but less than ice plus snow,
          !           * so melt all of the ice plus some snow
          !
          ogt (il)=ogt(il)-dmass*hf/cp            ! calc. new ocean temperature
          fmi (il)=dmass*hf/delt                  ! calc. ocean -> ice heat flux
          bwgo(il)=bwgo(il)+dmass/delt            ! calc. implied fresh water flux
          sno (il)=sno(il)+sic(il)-dmass          ! calc. remaining snow mass
          !
          if (sno(il)>sicmin) then
            sno(il)=sno(il)-sicmin
            sic(il)=sicmin
          else
            sic(il)=sno(il)
            sno(il)=0.
          end if
          !
          !           * reset ground cover type if it has changed
          !
          if (sic(il)<sicmin) then
            gc  (il)=0.
            sicn(il)=0.
          end if
        end if
      end if
      !
      !       * keep track of number of points changing ground cover. this
      !       * is used to minimize activation of following loop.
      !
      if ( (gcinit(il)==0. .and. gc(il)==1.) .or. &
          (gcinit(il)==1. .and. gc(il)==0.) ) nptschg=nptschg+1

    end if
  end do
  !
  !     * write out message if ground cover has changed for any point
  !
  if (nptschg/=0) then
    do il=il1,il2
      if (gcinit(il)==0. .and. gc(il)==1.) then
        i=ilsl(il)
        j=jl  (il)
        write(6,6000) i,j
      end if
      if (gcinit(il)==1. .and. gc(il)==0.) then
        i=ilsl(il)
        j=jl  (il)
        write(6,6001) i,j
      end if
    end do
  end if
  !
  6000 format('0 IN ICADJST, SEA ICE APPEARS AT I=',i5,', J=',i5)
  6001 format('0 IN ICADJST, SEA ICE DISAPPEARS AT I=',i5,', J=',i5)
  !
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
