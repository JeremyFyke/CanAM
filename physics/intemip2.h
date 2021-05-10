!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

!
!     * nov 19, 2012 - k.vonsalzen.  new version for gcm17+:
!     *                              clean-up and merging with pla code.
!     * apr 27, 2010 - k.vonsalzen.  previous version intemi up to gcm16.
!     * interpolate tracer emission.
!---------------------------------------------------------------------
!     * interpolate basic tracer emission arrays.
!
call intcac(pm%eostrow,pm%eostrol, &
                  il1,il2,ilg,ilev,delt,gmt,iday,mdayt)
!
#if defined transient_aerosol_emissions
      call intprf(pm%fbbcrow,pm%fbbcrol,pm%fairrow,pm%fairrol, &
             ilg,il1,il2,levwf,levair,delt,gmt,iday,mdayt)
#endif
!---------------------------------------------------------------------
#if defined emists
#ifndef pla
!     * initialize 2d tracer emission arrays.
!
      x2demisa(il1:il2,:)=0.
      x2demiss(il1:il2,:)=0.
      x2demisk(il1:il2,:)=0.
      x2demisf(il1:il2,:)=0.
!
#endif
#endif
#if defined emists
!     * interpolate emissions.
!
      call inttemi2(pm%sairrow,pm%sairrol,pm%ssfcrow,pm%ssfcrol,pm%sbiorow, &
               pm%sbiorol,pm%sshirow,pm%sshirol,pm%sstkrow,pm%sstkrol, &
               pm%sfirrow,pm%sfirrol,pm%oairrow,pm%oairrol,pm%osfcrow, &
               pm%osfcrol,pm%obiorow,pm%obiorol,pm%oshirow,pm%oshirol, &
               pm%ostkrow,pm%ostkrol,pm%ofirrow,pm%ofirrol,pm%bairrow, &
               pm%bairrol,pm%bsfcrow,pm%bsfcrol,pm%bbiorow,pm%bbiorol, &
               pm%bshirow,pm%bshirol,pm%bstkrow,pm%bstkrol,pm%bfirrow, &
               pm%bfirrol,ilg,il1,il2,delt,gmt,iday,mdayt)
#endif
#if defined emists
#ifndef pla
!
!---------------------------------------------------------------------
!     * fill 2d tracer emisssion arrays with interpolated results.
!
      x2demisa(il1:il2,iso2)=pm%sairrow(il1:il2)
      x2demiss(il1:il2,iso2)=pm%ssfcrow(il1:il2)
      x2demisk(il1:il2,iso2)=pm%sstkrow(il1:il2)
      x2demisf(il1:il2,iso2)=pm%sfirrow(il1:il2)
!
      x2demisa(il1:il2,ioco)=.5*pm%oairrow(il1:il2)
      x2demiss(il1:il2,ioco)=.5*pm%osfcrow(il1:il2)
      x2demisk(il1:il2,ioco)=.5*pm%ostkrow(il1:il2)
      x2demisf(il1:il2,ioco)=.5*pm%ofirrow(il1:il2)
      x2demisa(il1:il2,iocy)=.5*pm%oairrow(il1:il2)
      x2demiss(il1:il2,iocy)=.5*pm%osfcrow(il1:il2)
      x2demisk(il1:il2,iocy)=.5*pm%ostkrow(il1:il2)
      x2demisf(il1:il2,iocy)=.5*pm%ofirrow(il1:il2)
!
      x2demisa(il1:il2,ibco)=.8*pm%bairrow(il1:il2)
      x2demiss(il1:il2,ibco)=.8*pm%bsfcrow(il1:il2)
      x2demisk(il1:il2,ibco)=.8*pm%bstkrow(il1:il2)
      x2demisf(il1:il2,ibco)=.8*pm%bfirrow(il1:il2)
      x2demisa(il1:il2,ibcy)=.2*pm%bairrow(il1:il2)
      x2demiss(il1:il2,ibcy)=.2*pm%bsfcrow(il1:il2)
      x2demisk(il1:il2,ibcy)=.2*pm%bstkrow(il1:il2)
      x2demisf(il1:il2,ibcy)=.2*pm%bfirrow(il1:il2)
#endif
#endif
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
