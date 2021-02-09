!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

#include "cppdef_config.h"

	MODULE debaexe
        use msizes
      integer ntrac_bigsize
      integer tile_bigsize

      parameter (ntrac_bigsize=100)
      parameter (tile_bigsize=10)

!
!     * common block to hold switches controlling bit-for-bit for development                                                                                               
!     * testing against CMIP6. A value of unity means use code that should give                                                                                             
!     * bit-for-bit compared to CMIP6 (needs to be verified before testing new code!).                                                                                      
!     * Ultimately, this will be replaced by a namelist, and discarded once a new                                                                                           
!     * development version is ready for prime-time.                                                                                                                        
!                                                                                                                                                                           
      integer :: ibfb, ibfb_froot, itke
      common /ibfb0/ ibfb
      common /ibfb1/ ibfb_froot
      common /ivrt / itke
!
!     new common block for variables not already existing in one.
!
      integer itrinit,itraflx
      common /ini1/ itrinit,itraflx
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
      common /itrind/ ilwc,iiwc,idms,iso2,iso4,ihpo
      common /itrind/ ibco,ibcy,ioco,iocy,issa,issc,idua,iduc
      common /itrind/ ih2o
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

      integer IULAK, IRLWT, IRLIC, IOWAT, IOSIC
      COMMON /ISTIND  / IULAK, IRLWT, IRLIC, IOWAT, IOSIC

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
