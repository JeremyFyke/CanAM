#include "cppdef_config.h"

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

#if ((defined(pla) && defined(pam)) || ! defined(pla))
!
!     * jul 30, 2018 - m.lazare.     remove non-transient cpp if blocks.
!     * aug 10, 2017 - m.lazare.     no maskrow passed in call to xtemiss10.
!     * aug 07, 2017 - m.lazare.     initial git version.
!     * feb 12, 2015 - k.vonsalzen/  new version for gcm18:
!     *                m.lazare.     - modified call to new subroutine
!     *                                xtemiss10.
!     * jun 03, 2013 - k.vonsalzen/  previous version insemip2 for gcm17:
!     *                m.lazare.     - clean-up and merging with pla code.
!     *                              - revised calls to new xtemiss9,
!     *                                xtevolc4,xteob4,xteant4,xteaero4,
!     *                                xtewf5,xteob4,xtesoa3.
!     *                              - add diagnostic calculation of "ALTI".
!     *                              - removed "HISTEMI" fields.
!     * apr 28, 2012 - k.vonsalzen/  previous version insemip for gcm16.
!     *                y.peng/       - revised calls to new xtemiss8,
!     *                m.lazare.       xtevolc3,xteob3,xteant3,xteaero3,
!     *                                xttemi2,xtewf4.
!     * apr 27, 2010 - k.vonsalzen.  previous version insemi for gcm15i.
!     * apply tracer emissions.
!---------------------------------------------------------------------
!     * initialization.
!
      xemis(il1:il2,:,:)=0.
!
!---------------------------------------------------------------------
!     * calculate height and pressure.
!
      call pahgt2(pf,ph,zf,zh,throw,tfrow,shj,shtj,pressg,rgas, &
             grav,ilg,ilev,lev,il1,il2,ilevp1)
      do l=1,ilev
        dp(il1:il2,l)=pressg(il1:il2)*dshj(il1:il2,l)
      end do
      do l=1,ilev
        zfs(il1:il2,l)=zf(il1:il2,l)+pm%phisrow(il1:il2)/grav
      end do
      zfs(il1:il2,ilev+1)=0.
!
!     * save altitude.
!
      do l=2,ilev
        pm%altirow(il1:il2,l)=pm%altirow(il1:il2,l) + &
                      0.5*(zfs(il1:il2,l)+zfs(il1:il2,l-1))*saverad
      end do
      l=1
      pm%altirow(il1:il2,l)=pm%altirow(il1:il2,l) + (zfs(il1:il2,l) + &
                    0.5*(zfs(il1:il2,l)-zfs(il1:il2,l+1)))*saverad
!
!---------------------------------------------------------------------
!     * natural emissions.
!
      call xtevolc4(xemis,pressg,dshj,zf, &
               pm%escvrow,pm%ehcvrow,pm%esevrow,pm%ehevrow,pm%esvcrow, &
               pm%esverow,dsuem2,psuef2,iso2,saverad,isvchem,ipam, &
               ilg,il1,il2,ilev,lev,ntrac,dtadv)
      call xtesoa3(xemis,pressg,dshj,pm%eostrow,ipam,ogpp, &
              ioco,iocy,ilg,il1,il2,ilev,lev,ntrac,dtadv)
      call xtemiss10(xemis,xrow,ilg,il1,il2,ilev,lev,ntrac,dtadv,kount, &
                jl,lnz0row,fcanrow,icanp1,throw(1,2),gtrowbs, &
                ustarbs,pm%gtrot(1,iowat),pressg,dshj,pm%dmsorow,pm%edmsrow, &
                shj,pm%sicnrow,pm%edsorow,pm%edslrow,zspdso,zspdsbs, &
                pm%flndrow,fwatrow,fnrol, &
                pm%spotrow,pm%st01row, &
                pm%st02row,pm%st03row,pm%st04row,pm%st06row, &
                pm%st13row,pm%st14row,pm%st15row,pm%st16row, &
                pm%st17row,pm%suz0row,pm%pdsfrow,isvdust, &
                pm%fallrow,pm%fa10row,pm%fa2row,pm%fa1row, &
                pm%duwdrow,pm%dustrow,pm%duthrow,pm%usmkrow, &
                clayrow,sandrow,orgmrow,bsfrac,smfrac, &
                pm%esdrow,ignd,ipam,sicn_crt, &
                issa,issc,idua,iduc,idms,iso2,saverad,isvchem)
!
!     * anthropogenic and anthropogenically influenced emissions.
!
#if defined emists
#ifndef pla
      call xttemi2(xemis,x2demisa,x2demiss,x2demisk,x2demisf, &
              pm%fbbcrow,pm%fairrow,pressg,dshj,zf,zfs,dtadv,levwf, &
              levair,il1,il2,lev,ilg,ilev,ntrac)
#else
      call xttemip(xemis,docem1,docem2,docem3,docem4,dbcem1, &
              dbcem2,dbcem3,dbcem4,dsuem1,dsuem2,dsuem3, &
              dsuem4,psuef1,psuef2,psuef3,psuef4, &
              pm%sairrow,pm%ssfcrow,pm%sbiorow,pm%sshirow, &
              pm%sstkrow,pm%sfirrow,pm%bairrow,pm%bsfcrow,pm%bbiorow, &
              pm%bshirow,pm%bstkrow,pm%bfirrow,pm%oairrow,pm%osfcrow, &
              pm%obiorow,pm%oshirow,pm%ostkrow,pm%ofirrow,pm%fbbcrow, &
              pm%fairrow,pressg,dshj,zf,zfs,dtadv,levwf, &
              levair,iso2,il1,il2,lev,ilg,ilev,ntrac)
#endif
#endif
!
!     * adjust tracer mixing ratios to account for emissions.
!
      xrow(il1:il2,2:lev,:)=xrow(il1:il2,2:lev,:) &
                                          +xemis(il1:il2,1:ilev,:)
!
!     * diagnose emissions.
!
#if defined xtrachem
#if defined emists
        pm%eaisrow(il1:il2)=pm%eaisrow(il1:il2)+pm%sairrow(il1:il2)*saverad
        pm%esfsrow(il1:il2)=pm%esfsrow(il1:il2)+pm%ssfcrow(il1:il2)*saverad
        pm%estsrow(il1:il2)=pm%estsrow(il1:il2)+pm%sstkrow(il1:il2)*saverad
        pm%efisrow(il1:il2)=pm%efisrow(il1:il2)+pm%sfirrow(il1:il2)*saverad
        pm%eaibrow(il1:il2)=pm%eaibrow(il1:il2)+pm%bairrow(il1:il2)*saverad
        pm%esfbrow(il1:il2)=pm%esfbrow(il1:il2)+pm%bsfcrow(il1:il2)*saverad
        pm%estbrow(il1:il2)=pm%estbrow(il1:il2)+pm%bstkrow(il1:il2)*saverad
        pm%efibrow(il1:il2)=pm%efibrow(il1:il2)+pm%bfirrow(il1:il2)*saverad
        pm%eaiorow(il1:il2)=pm%eaiorow(il1:il2)+pm%oairrow(il1:il2)*saverad
        pm%esforow(il1:il2)=pm%esforow(il1:il2)+pm%osfcrow(il1:il2)*saverad
        pm%estorow(il1:il2)=pm%estorow(il1:il2)+pm%ostkrow(il1:il2)*saverad
        pm%efiorow(il1:il2)=pm%efiorow(il1:il2)+pm%ofirrow(il1:il2)*saverad
#endif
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
