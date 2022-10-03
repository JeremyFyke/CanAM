!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine core15di(j, joff, &
                    four1d,   nlevi, &
                    itrspec, ntrspec, alfmod, len_maxd, &
                    ag, ah, bg, bh, db, d2b, &
                    fourd1,  fourd2,  fourd3,  nlevo1, nlevo2,  nlevo3, cld)
  !
  !     * jul 27/2019 - m.lazare. remove {com,csp,csn} parmsub variables.
  !     * may 04/2010 - m.lazare. new version for gcm15i:
  !     *                         - call to new com15i.
  !     * feb 23/2009 - m.lazare. previous version core15dh for gcm15h:
  !     *                         - call to new com15h.
  !     * dec 21/2007 - m.lazare. previous version core15dg for gcm15g:
  !     *                         - revised call to new hscala5.
  !     *                         - remove code related to s/l.
  !     *                         - call to new com15g.
  !     * jun 13/2006 - m.lazare. previous version core15df for gcm15f:
  !     *                         - qmin passed in as well.
  !     *                         - calls "COM15F" instead of "COM13C".
  !     *                         - calls new hscala4 with no ah,bh,
  !     *                           tgd,pressgd.
  !     * may 07/2006 - m.lazare. previous version core15dc for gcm15e:
  !     *                         - based on core15db except calls
  !     *                           hscala3 instead of hscala2.
  !     * feb 21/2004 - m.lazare. previous version core15db for gcm15d.
  !
  !     * this routine does the spectral transform (sp->gg) component
  !     * of the non-linear dynamics core. it is executed in parallel.
  !     * work arrays had to be made private for each processor.
  !     * the use of dynamic memory allocation for these arrays provides
  !     * that and also a better use of the memory. some work arrays are
  !     * still declared by common blocks but the use of "THREADPRIVATE"
  !     * makes them private too.
  !
  !     * dictionary for the arguments of this routine
  !     * --------------------------------------------
  !
  !            ***  input arguments ***
  !                 ---------------
  !
  !     -------------------------------------------------------------------
  !
  !         name       type    signification
  !     * ---------  -------   -------------
  !     * j        : integer  : current latitude set index.
  !     *
  !     * four1d   : real     : fourier components of prognostic variables
  !     *                       for this node latitude set (size
  !     *                       (2,nlevi,ilatd,ilhd)
  !     * joff     : integer  : offset into node latitude space for a
  !     *                       given task.
  !     * itrspec  : integer  : switch for spectral tracers.
  !     * ntrspec  : integer  : number of spectrally-advected tracers.
  !     * alfmod   : real     : weight use in vertical discretization.
  !     * sref     : real     : reference moisture value for qhyb.
  !     * spow     : real     : reference power    value for qhyb.
  !     * smin     : real     : minimum   moisture value for qhyb.

  !            ***  output  arguments ***
  !                 -----------------

  !     * fourd1   : real     : fourier components of variable set #1
  !     *                       for this node latitude set (size
  !     *                       (2,nlevo1,ilatd,ilhd)
  !     * fourd2   : real     : fourier components of variable set #2
  !     *                       for this node latitude set (size
  !     *                       (2,nlevo2,ilatd,ilhd)
  !     * fourd3   : real     : fourier components of variable set #3
  !     *                       for this node latitude set (size
  !     *                       (2,nlevo3,ilatd,ilhd)
  !
  !     -------------------------------------------------------------------
  !
  use msizes
  use phys_consts, only : rgas, rgasv, cpres, cpresv, grav, rayon
  use tracers_defs_mod, only: sref, spow, smin, qmin, moist
  !
  implicit none
  real, intent(in) :: alfmod
  integer, intent(in) :: itrspec
  integer, intent(in) :: j
  integer, intent(in) :: joff
  integer, intent(in) :: len_maxd
  integer, intent(in) :: nlevi
  integer, intent(in) :: nlevo1
  integer, intent(in) :: nlevo2
  integer, intent(in) :: nlevo3
  integer, intent(in) :: ntrspec
  !
  !     * output fourier arrays (passed and used as real).
  !
  real, intent(in), dimension(2,nlevo1,ilatd,ilhd) :: fourd1 !<
  real, intent(in), dimension(2,nlevo2,ilatd,ilhd) :: fourd2 !<
  real, intent(in), dimension(2,nlevo3,ilatd,ilhd) :: fourd3 !<
  !
  !     * input fourier array (passed and used as real).
  !
  real, intent(in), dimension(2,nlevi, ilatd,ilhd) :: four1d !< Variable description\f$[units]\f$
  !
  real*8, intent(in), dimension(nlatjd,ntask_td) :: cld
  !
  real, intent(in), dimension(ilev) :: ag
  real, intent(in), dimension(ilev) :: ah
  real, intent(in), dimension(ilev) :: bg
  real, intent(in), dimension(ilev) :: bh
  real, intent(in), dimension(ilev) :: d2b
  real, intent(in), dimension(ilev) :: db

  real :: disc
  real :: dises
  real :: disp
  real :: dist
  real :: disx
  integer :: i
  integer :: icemod
  integer :: icoord
  integer :: id
  integer :: idiv
  integer :: ie
  integer :: ifax
  integer :: ifaxd
  integer :: ilevx
  integer :: imdh
  integer :: iocean
  integer :: ir
  integer :: isavdts
  integer :: itrac
  integer :: ixd
  integer :: ixp
  integer :: iyear
  integer :: jlatpr
  integer :: l
  integer :: lay
  integer :: levsx
  integer :: lonslx
  integer :: lrlmt
  integer :: myrssti
  integer :: n
  integer :: ni
  integer :: nj
  integer :: nlatx
  real :: ptoit
  real :: scrit
  real :: trigs
  real :: trigsd

  real, dimension(idlm) :: a1sgj
  real, dimension(idlm) :: a2sgj
  real, dimension(idlm) :: b1sgj
  real, dimension(idlm) :: b2sgj
  real, dimension(idlm) :: d1sgj
  real, dimension(idlm) :: d2sgj
  real, dimension(idlm) :: dlnsgj
  real, dimension(idlm) :: dsgj
  real, dimension(idlm) :: dshj

  !     * scratch array "SC".
  real, dimension(len_maxd) :: sc !<
  !
  !     * associated "ROW" vectors for multi-latitude formulation.
  !
  real*8 , dimension(ilg_td) :: cosjd !<

  !======================================================================
  !     * grid slice fields.

  !     * the following fields are mapped into the "FOUR2" work array.
  type grd_t
     sequence
     real, dimension(ilg_td,ilev) :: tvtg
     real, dimension(ilg_td,levs) :: svtg
     real, dimension(ilg_td,ilev,ntraca) :: xvtg
     real, dimension(ilg_td,ilev) :: utmp
     real, dimension(ilg_td,ilev) :: vtmp

  !     * the following fields are mapped into the "FOUR3" work array.

     real, dimension(ilg_td,ilev) :: tutg
     real, dimension(ilg_td,levs) :: sutg
     real, dimension(ilg_td,ilev,ntraca) :: xutg
     real, dimension(ilg_td,ilev) :: eg

  !     * the following fields are mapped into the "FOUR1" work array.

     real, dimension(ilg_td,ilev)        :: ttgd
     real, dimension(ilg_td,levs)        :: estgd
     real, dimension(ilg_td,ilev,ntraca) :: tractgd
     real, dimension(ilg_td,ilev)        :: vtgd
     real, dimension(ilg_td,ilev)        :: utgd
     real, dimension(ilg_td)             :: pstgd
     !
     real, dimension(ilg_td)             :: pressgd
     real, dimension(ilg_td,ilev)        :: pgd
     real, dimension(ilg_td,ilev)        :: cgd
     real, dimension(ilg_td,ilev)        :: tgd
     real, dimension(ilg_td,levs)        :: esgd
     real, dimension(ilg_td,ilev,ntraca) :: tracgd
     real, dimension(ilg_td)             :: psdpgd
     real, dimension(ilg_td,ilev)        :: ugd
     real, dimension(ilg_td,ilev)        :: vgd
     real, dimension(ilg_td)             :: psdlgd
  end type grd_t
  type(grd_t) :: dyna
  !
#include "com15i.h"
  !---------------------------------------------------------------------
  !
  !     * calculate cosjd for each point in a multi-latitude formulation.
  !     * this is used for conversion from model <-> real :: winds.
  !     * *** note !! ! *** NO CHAINING DONE FOR DYNAMICS !! !
  !
  ni = 0
  do nj = 1,nlatjd
    do i = 1,lonsld
      ni = ni + 1
      cosjd(ni) = cld(nj,j)
    end do ! loop 100
  end do ! loop 110
  !
  !     * zero out tendencies before starting to accumulate.
  !
  do l = 1,ilev
    do i = 1,ilgd
      dyna%ttgd(i,l) = 0.
      dyna%utgd(i,l) = 0.
      dyna%vtgd(i,l) = 0.
    end do
  end do ! loop 260

  do l = 1,levs
    do i = 1,ilgd
      dyna%estgd(i,l) = 0.
    end do
  end do ! loop 265

  do n = 1,ntrspec
    do l = 1,ilev
      do i = 1,ilgd
        dyna%tractgd(i,l,n) = 0.
      end do
    end do
  end do ! loop 270
  !
  !     * compute grid point values from spectral coeff.
  !     * convert wind images to real :: winds for non-linear dynamics.
  !
  call fourf(dyna%pressgd,four1d,nlevi, &
                 ilhd,lonsld,lmtotal, &
                 ifaxd,trigsd,nlatjd,ilatd,joff, &
                 sc(ixd(1)),sc(ixd(2))          )
  call imvrai2 (dyna%ugd, dyna%vgd, dyna%psdlgd, dyna%psdpgd, &
                cosjd, ilgd, lond, ilev, rayon)
  !
  do i = 1,lond
    dyna%pressgd(i) = exp(dyna%pressgd(i))
  end do ! loop 320
  !
  !     * main calculations.
  !
  call sigcalh (dsgj, dshj, dlnsgj, d1sgj, a1sgj, b1sgj, &
                d2sgj, a2sgj, b2sgj, ilgd, lond, ilev,   &
                ptoit, dyna%pressgd, ag, bg, ah, bh, alfmod)
  !
  call hscala5 (sc(id(16)), dyna%esgd, 1, lond, ilgd, ilev, levs, &
                moist, .true., sref, spow, qmin, smin)

  call dyncal4d(dyna%utgd, dyna%vtgd, dyna%ttgd, dyna%estgd,  dyna%pstgd, dyna%tractgd, &
                dyna%xutg, dyna%xvtg, dyna%eg, dyna%tutg, dyna%tvtg, dyna%sutg, dyna%svtg, &
                ilgd, lond, ilev, levs, itrspec, ntrspec, &
                dyna%pgd, dyna%cgd, dyna%ugd, dyna%vgd, dyna%tgd, dyna%esgd, &
                dyna%pressgd, dyna%psdlgd, dyna%psdpgd, dyna%tracgd, &
                sc(id(1)), sc(id(2)), sc(id(3)), sc(id(4)), sc(id(5)), &
                sc(id(16)), sc(id(17)), sc(id(18)), sc(id(19)), &
                dsgj, dshj, dlnsgj, d1sgj, a1sgj, b1sgj, d2sgj, a2sgj, b2sgj, &
                db, d2b, 0., rgas, rgasv, cpres, cpresv, grav, j)
  !
  !     * rescale tendency terms in old tradition.
  !
  call vraima3(dyna%vtgd, dyna%utgd, dyna%tutg, dyna%tvtg, dyna%eg,   &
               dyna%ttgd, dyna%sutg, dyna%svtg, dyna%xutg, dyna%xvtg, &
               itrspec, ntrspec, ilgd, lond, ilev, levs, cosjd, rayon)
  !
  !     * fourier transform of dynamics grid tendencies.
  !
  call fourb(fourd1, dyna%ttgd, nlevo1, &
             ilhd, nlatjd, ilatd, joff, lmtotal, lonsld, ifaxd, trigsd, &
             sc(ixd(1)), sc(ixd(2)))
  call fourb(fourd2, dyna%tvtg, nlevo2, &
             ilhd, nlatjd, ilatd, joff, lmtotal, lonsld, ifaxd, trigsd, &
             sc(ixd(1)), sc(ixd(2)))
  call fourb(fourd3, dyna%tutg, nlevo3, &
             ilhd, nlatjd, ilatd, joff, lmtotal, lonsld, ifaxd, trigsd, &
             sc(ixd(1)), sc(ixd(2)))

  return
end subroutine core15di
!> \file
