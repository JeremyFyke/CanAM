	MODULE debaexe
        use msizes_gem
      integer ntrac_bigsize
      integer tile_bigsize

      parameter (ntrac_bigsize=100)
      parameter (tile_bigsize=10)
!
!     new common block for variables not already existing in one.
!
      integer itrinit,itraflx,nups,nsups
      common /ini1/ itrinit,itraflx,nups,nsups
!
!     cccma common blocks from ingcm11 or trinfo4.
!
!#include "isizes.cdk"
!     integer lev
!     common /lsize/lev
!
      integer ilwc,iiwc,idms,iso2,iso4,ihpo
      integer ibco,ibcy,ioco,iocy,issa,issc,idua,iduc
      integer ih2o,irhu
      integer itrn,itpb
      common /itrind/ ilwc,iiwc,idms,iso2,iso4,ihpo
      common /itrind/ ibco,ibcy,ioco,iocy,issa,issc,idua,iduc
      common /itrind/ ih2o
      common /itrind/ itrn,itpb
#if defined (carbon)
      integer ico2
      common /itrind/ ico2
#endif
      common /itrind/ irhu
!
      integer iltnam, iktnam, iwtnam
      common /iltile/ iltnam (tile_bigsize)
      common /iktile/ iktnam (tile_bigsize)
      common /iwtile/ iwtnam (tile_bigsize)

      integer IOWAT, IOSIC
      common /ISTIND  / IOWAT, IOSIC

      integer itrnam,itradv,itrphs,itrsrf,itric,itrwet,itrcch,itrdry
      integer itrlvs,itrlvf
      real contrac
      common /ixcont/ itrnam(ntrac_bigsize), itradv(ntrac_bigsize)
      common /ixcont/itrphs(ntrac_bigsize), itrsrf(ntrac_bigsize)
      common /ixcont/itric (ntrac_bigsize), itrwet(ntrac_bigsize)
      common /ixcont/itrcch(ntrac_bigsize), itrdry(ntrac_bigsize)
      common /ixcont/itrlvs(ntrac_bigsize), itrlvf(ntrac_bigsize)
      common /ixcont/contrac(ntrac_bigsize)

      real tmin
      common /constr/tmin(ntrac_bigsize)
!
	END MODULE debaexe
