!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

#include "cppdef_config.h"

 module debaexe
  implicit none

  integer, parameter :: ntrac_bigsize = 100
  integer, parameter :: tile_bigsize = 10
  integer, save  :: lcl_i0
  integer, save  :: lcl_j0
!
! Tracers and surface tiles information
!
  integer :: itrinit
  integer :: itraflx
!
  ! Variable names for default tracer index numbers
  integer :: ilwc
  integer :: iiwc
  integer :: ibco
  integer :: ibcy
  integer :: ioco
  integer :: iocy
  integer :: issa
  integer :: issc
  integer :: idua
  integer :: iduc
  integer :: idms
  integer :: iso2
  integer :: iso4
  integer :: ihpo
  integer :: ih2o
  integer :: ico2
#if (defined(pla) && defined(pam))
  integer :: igs6,
  integer :: igsp
  integer :: ia01
  integer :: ia02
  integer :: ia03
  integer :: ia04
  integer :: ia05
  integer :: ia06
  integer :: ia07
  integer :: ia08
  integer :: ia09
  integer :: ia10
  integer :: ia11
  integer :: ia12
  integer :: ia13
  integer :: ia14
  integer :: ia15
  integer :: ia16
  integer :: ia17
  integer :: ia18
  integer :: ia19
  integer :: ia20
  integer :: ia21
  integer :: ia22
  integer :: ia23
  integer :: ia24
  integer :: ia25
  integer :: ia26
  integer :: ia27
  integer :: ia28
  integer :: ia29
  integer :: ia30
  integer :: ia31
  integer :: ia32
  integer :: ia33
  integer :: ia34
  integer :: ia35
  integer :: ia36
  integer :: ia37
  integer :: ia38
  integer :: ia39
  integer :: ia40
  integer :: ia41
  integer :: ia42
  integer :: ia43
  integer :: ia44
  integer :: ia45
  integer :: ia46
  integer :: ia47
  integer :: ia48
  integer :: ia49
  integer :: ia50
  common /itrind/ ilwc,iiwc,idms,iso2,ihpo,ih2o
  common /itrind/ iso4,ibco,ibcy,ioco,iocy,issa,issc,idua,iduc
  common /itrind/ ia01,ia02,ia03,ia04,ia05
  common /itrind/ ia06,ia07,ia08,ia09,ia10
  common /itrind/ ia11,ia12,ia13,ia14,ia15
  common /itrind/ ia16,ia17,ia18,ia19,ia20
  common /itrind/ ia21,ia22,ia23,ia24,ia25
  common /itrind/ ia26,ia27,ia28,ia29,ia30
  common /itrind/ ia31,ia32,ia33,ia34,ia35
  common /itrind/ ia36,ia37,ia38,ia39,ia40
  common /itrind/ ia41,ia42,ia43,ia44,ia45
  common /itrind/ ia46,ia47,ia48,ia49,ia50
  common /itrind/ igs6,igsp,ico2
#elif defined (gaschem)
  ! Additional tracer index values for gas-phase chemistry tracers
  integer :: itox,itnx,itc9,itbx,itn5,ithx,itn7,itt5,ithb
  integer :: itmm,itco,itha,itmh,ithd,itc7,itc4,itf1,itf2
  integer :: itf3,itf4,itf5,itf6,itcb,itbf,itdb,itny,itcy
  integer :: itcz,itbz,itta,ittb,itx1,itx2,itx3,ito1,itoo
  integer :: ito3,itn1,itn2,itn3,itn4,itc1,itc6,itoc,itc3
  integer :: itc5,itbr,itbo,itob,itbc,itbn,itt6,ith0,ithh
  integer :: ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o
  common /itrind/ ilwc,iiwc,ibco,ibcy,ioco,iocy,issa,issc
  common /itrind/ idua,iduc,idms,iso2,iso4,ihpo,ih2o,ico2
  common /itrind/ itox,itnx,itc9,itbx,itn5,ithx,itn7,itt5,ithb,  &
                  itmm,itco,itha,itmh,ithd,itc7,itc4,itf1,itf2,  &
                  itf3,itf4,itf5,itf6,itcb,itbf,itdb,itny,itcy,  &
                  itcz,itbz,itta,ittb,itx1,itx2,itx3,ito1,itoo,  &
                  ito3,itn1,itn2,itn3,itn4,itc1,itc6,itoc,itc3,  &
                  itc5,itbr,itbo,itob,itbc,itbn,itt6,ith0,ithh,  &
                  ith1,ith2,itm2,itc2,itbga1,itshno,itsh2o
#else
  common /itrind/ ilwc,iiwc,ibco,ibcy,ioco,iocy,issa,issc
  common /itrind/ idua,iduc,idms,iso2,iso4,ihpo,ih2o,ico2
#endif
!
  integer :: iltnam, iktnam, iwtnam
  common /iltile/ iltnam (tile_bigsize)
  common /iktile/ iktnam (tile_bigsize)
  common /iwtile/ iwtnam (tile_bigsize)

  integer :: iulak, irlwt, irlic, iowat, iosic
  common /istind  / iulak, irlwt, irlic, iowat, iosic

  integer, dimension(ntrac_bigsize) :: itrnam
  integer, dimension(ntrac_bigsize) :: itradv
  integer, dimension(ntrac_bigsize) :: itrphs
  integer, dimension(ntrac_bigsize) :: itrsrf
  integer, dimension(ntrac_bigsize) :: itric
  integer, dimension(ntrac_bigsize) :: itrwet
  integer, dimension(ntrac_bigsize) :: itrcch
  integer, dimension(ntrac_bigsize) :: itrdry
  integer, dimension(ntrac_bigsize) :: itrlvf
  integer, dimension(ntrac_bigsize) :: itrlvs
  real, dimension(ntrac_bigsize) :: contrac
  real, dimension(ntrac_bigsize) :: tmin
!
!  Other miscellaneous module variables
!
  integer :: kstart
!
  real :: ptoit
 end module debaexe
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
