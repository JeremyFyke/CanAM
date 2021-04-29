#include "cppdef_config.h"

!>\file
!>\brief brief description of the routine purpose.
!!
!! @author routine author name(s)
!

!     * section 1.   input for initial start of the model, i.e. kount=0.
!     *              get grid physics from nugg and
!     *              spectral fields from nusp.

      call getgg14(nugg,tgpat,thlqpat,thicpat, &
                  sicnpak,sicpak,gtpak,snopak, &
                  luinpak,luimpak,lrinpak,lrimpak, &
                  envpak,gampak,psipak,alphpak,deltpak,sigxpak, &
                  phispak, &
                  sandpat,claypat,orgmpat,dpthpat,drnpat,socipat, &
                  fcanpat,alvcpat,alicpat,lnz0pat, &
                  lamxpat,lamnpat,cmaspat,rootpat, &
                  hlakpak,llakpak,blakpak, &
                  flkupak,flkrpak,gicnpak,flndpak, &
                  lc,lg,lct,lgt,ican,icanp1,ignd,ntld,ijpak, &
                  lon1,nlat,iday,gll)
!
      call getnae (nuch,escvpak,ehcvpak,esevpak,ehevpak, &
                   ijpak,lon1,nlat,gll)
      call getdue (nuch,spotpak,st01pak,st02pak, &
                   st03pak,st04pak,st06pak,st13pak, &
                   st14pak,st15pak,st16pak,st17pak, &
                   ijpak,lon1,nlat,gll)
!
!     * get lday value.
!
      call getlday(lday,iday)

      call getspex (nusp,phis,ps, t ,p,c,es,la,lm,ilev,levspec, &
                    ls,lh,idiv,latotal,lmtotal,lsrtotal,gll)
!
!     * initialize tracer fields about to be read.
!     * then read from start file if not using surface input.
!
      call putzero(trac,la*2*ilev*ntraca)
      call putzero(tracna,ip0j*ilev*ntracn*2)
      if(itrinit.ne.0)                                         then
        if(ntraca.gt.0)                                        then
          call getrac4(nusp,trac,la,lm,ilev,lh,itrac,ntrac,ntraca, &
                       indxa,itrnam,itric, &
                       latotal,lmtotal,lsrtotal,gll)
        endif
!
        if(ntracn.gt.0)                                        then
          call getracna3(nusp,tracna,ilev,lh,itrac,ntrac,ntracn, &
                          indxna,itrnam,itric,itrlvs,itrlvf, &
                          ip0j,lon1,nlat,gll)
        endif
      endif
!
      if(ntracn.gt.0)                                          then
!
!       * copy inp time  level into inm time level
!
        do ii=1,ip0j*ilev*ntracn
          tracna(ii,inm)=tracna(ii,inp)
        enddo
      endif
!
!     * initialize grid fields.
!
#include "init12.h"
!
!     * read specified chemistry forcing from a file at start
!     * of run.
!
        call getmdayt(mdayt,mdayt1,iday,mon,mon1)
#include "getemip2.h"
#if defined (pla)
#if defined (pfrc)
      call getfrc (amldfpak,reamfpak,veamfpak,fr1fpak,fr2fpak, &
                   ssldfpak,ressfpak,vessfpak,dsldfpak,redsfpak, &
                   vedsfpak,bcldfpak,rebcfpak,vebcfpak,ocldfpak, &
                   reocfpak,veocfpak,zcdnfpak,bcicfpak,bcdpfpak, &
                   amldfpal,reamfpal,veamfpal,fr1fpal,fr2fpal, &
                   ssldfpal,ressfpal,vessfpal,dsldfpal,redsfpal, &
                   vedsfpal,bcldfpal,rebcfpal,vebcfpal,ocldfpal, &
                   reocfpal,veocfpal,zcdnfpal,bcicfpal,bcdpfpal, &
                   lon1,nlat,ilev,incd,iday,mdayt,mdayt1, &
                   kount,ijpak,nupf,lh,gll)
#endif
#endif
!
#if defined transient_ozone_concentrations
      call getranoz(ozpak,ozpal,nc4to8("  oz"),lo,levoz, &
                    lon1,nlat,incd,irefyro,iday,kount,ijpak, &
                    nuoz_rad,gll)
!
!     call getranoz(o3cpak,o3cpal,nc4to8("  o3"),lochem,levozc, &
!                  lon1,nlat,incd,irefyro,iday,kount,ijpak, &
!                  nuoz_chem,gll)
!
!     * these are zeroed out because using oxidant ozone for "ozchm".
!
      o3cpak=0.
      o3cpal=0.
#endif
!
!     * initialize t-1 spectral fields.
!
      call ccopy (la*ilev,  p ,1,  pm  ,1)
      call ccopy (la*ilev,  c ,1,  cm  ,1)
      call ccopy (la*ilev,  t ,1,  tm  ,1)
      call ccopy (la*levs, es ,1, esm  ,1)
      call ccopy (la     , ps ,1, psm  ,1)
      call ccopy (la*ilev*ntrspec,trac,1,tracm,1)
!> \file
!> this is an example of adding text at the end of the routine.
!! your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! doxygen should be able to translate latex and it is possible to include
!! references using "\cite", for example, \cite vonsalzen2013.
!! equations can be included as well, as inline equations \f$ f=ma \f$,
!! or in the equation environment \n
!! (note that html will not number the equation but it will in latex),
!! \f{equation}{
!!  f_1=ma_1
!! \f}
