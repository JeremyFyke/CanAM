#include "cppdef_config.h"
!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine sfc_tileinfo(nml_funit, mynode)
  !
  !     * aug 10/2017 - m.lazare.    add support for lakes.
  !     * aug 07/2017 - m.lazare.    initial git version.
  !
  use psizes_19

  implicit none

  integer, intent(in) :: nml_funit  !< Namelist input file unit
  integer, intent(in) :: mynode     !<

  integer :: i
  integer :: iktric
  integer :: iktrwt
  integer :: iktulk
  integer :: iltgen
  integer :: iosic
  integer :: iowat
  integer :: irlic
  integer :: irlwt

  integer :: iulak
  integer :: iwtsic
  integer :: iwtwat
  integer :: n
  integer :: nc4to8

  character*4 :: ltilnam(ntld) !<
  character*4 :: ktilnam(ntlkd) !<
  character*4 :: wtilnam(ntwt) !<
  !
  !     * Namelist information for surface tiling:
  !     *    1) namelist for tile numbers
  !     *    2) namelist for tile names
  !     *    3) common block to hold indices of tiles

  namelist /iltlist/ iltgen
  namelist /namltilist/ ltilnam
  common /iltilind/ iltgen
  !
  namelist /iktlist/ iktulk,iktrwt,iktric
  namelist /namktilist/ ktilnam
  common /iktilind/ iktulk,iktrwt,iktric
  !
  namelist /iwtlist/ iwtwat,iwtsic
  namelist /namwtilist/wtilnam
  common /iwtilind/ iwtwat,iwtsic
  common /istind  / iulak, irlwt, irlic, iowat, iosic

  !    * Tile arrays in namelists passed in/out through common blocks.
  integer :: iltnam !<
  integer :: iktnam !<
  integer :: iwtnam !<
  common /iltile/ iltnam (ntld)
  common /iktile/ iktnam (ntlkd)
  common /iwtile/ iwtnam (ntwt)
  !
  !--------------------------------------------------------------------
  !
  !     * tiles.
  !
  !     * first, set defaults.
  !
  do i=1,ntld
    ltilnam(i)="    "
  end do

  if (ntlk>0) then
    do i=1,ntlk
      ktilnam(i)="    "
    end do
  end if

  do i=1,ntwt
    wtilnam(i)="    "
  end do
  !
  !     * read namelists.
  !
  rewind(nml_funit)
  read(nml_funit,iltlist,end=1001)
  read(nml_funit,namltilist,end=1002)
  read(nml_funit,iktlist,end=1003)
  if (ntlk>0)  read(nml_funit,namktilist,end=1004)
  read(nml_funit,iwtlist,end=1005)
  read(nml_funit,namwtilist,end=1006)
  !
  !     * write namelists out to log file (master node only).
  !
  if (mynode==0) then
    write(6,iltlist)
    write(6,namltilist)
    write(6,iktlist)
    if (ntlk>0)  write(6,namktilist)
    write(6,iwtlist)
    write(6,namwtilist)
  end if
  !
  !     * ensure that all tracer names have been set in namelist
  !     * and assign these to the integer :: arrays {iltnam,iktnam,itwnam}.
  !
  do i=1,ntld
    if (ltilnam(i)=="    ") call xit('SFC_TILEINFO',-1)
    iltnam(i)=nc4to8(ltilnam(i))
  end do
  if (ntlk>0) then
    do i=1,ntlk
      if (ktilnam(i)=="    ") call xit('SFC_TILEINFO',-2)
      iktnam(i)=nc4to8(ktilnam(i))
    end do
  end if
  do i=1,ntwt
    if (wtilnam(i)=="    ") call xit('SFC_TILEINFO',-3)
    iwtnam(i)=nc4to8(wtilnam(i))
  end do
  !
  !     * calculate tile index locations for both unresolved and
  !     * resolved lake water/ice tiles referenced by the pat/rot
  !     * arrays like farepat/farerot.
  !
  !     * these are stored in the "ISTIND" common block
  !     * which is used in the physics.
  !
  if (iktulk>0) then
    iulak=ntld+iktulk
  else
    iulak=0
  end if
  !
  if (iktrwt>0) then
    irlwt=ntld+iktrwt
  else
    irlwt=0
  end if
  !
  if (iktric>0) then
    irlic=ntld+iktric
  else
    irlic=0
  end if
  !
  !     * calculate tile index locations for ocean
  !     * water/ice tiles referenced by the pat/rot
  !     * arrays like farepat/farerot.
  !
  !     * these are stored in the "ISTIND" common block
  !     * which is used in the physics.
  !
  iowat=ntld+ntlk+iwtwat
  iosic=ntld+ntlk+iwtsic
  !
  return
  !=======================================================================
  1001 call xit('SFC_TILEINFO ILTILIST',-4)
  1002 call xit('SFC_TILEINFO NAMLTILIST',-5)
  1003 call xit('SFC_TILEINFO IKTILIST',-6)
  1004 call xit('SFC_TILEINFO NAMKTILIST',-7)
  1005 call xit('SFC_TILEINFO IWTILIST',-8)
  1006 call xit('SFC_TILEINFO NAMWTILIST',-9)

end subroutine sfc_tileinfo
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
