!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine core15di(j, joff, &
                    four1d,   nlevi, &
                    itrspec, ntrspec, alfmod, len_maxd, &
                    ag, ah, bg, bh, db, d2b, ifaxd, trigsd, ptoit, &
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
  use core_arrays_mod !, only : ixd, id
  use phys_consts,      only : rgas, rgasv, cpres, cpresv, grav, rayon
  use tracers_defs_mod, only : sref, spow, smin, qmin, moist
  !
  implicit none
  real, intent(in) :: alfmod
  real, intent(in) :: ptoit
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
  !
  integer, intent(in), dimension(10)     :: ifaxd
  real,    intent(in), dimension(ilgsld) :: trigsd

  integer :: i
  integer :: jlatpr
  integer :: l
  integer :: n
  integer :: ni
  integer :: nj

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
  !     * the following fields are mapped into the "FOUR2" work array
  real, pointer, dimension(:,:)   :: tvtg
  real, pointer, dimension(:,:)   :: svtg
  real, pointer, dimension(:,:,:) :: xvtg
  !     * the following fields are mapped into the "FOUR3" work array.
  real, pointer, dimension(:,:)   :: tutg
  real, pointer, dimension(:,:)   :: sutg
  real, pointer, dimension(:,:,:) :: xutg
  real, pointer, dimension(:,:)   :: eg
  !     * the following fields are mapped into the "FOUR1" work array.
  real, pointer, dimension(:,:)   :: ttgd
  real, pointer, dimension(:,:)   :: estgd
  real, pointer, dimension(:,:,:) :: tractgd
  real, pointer, dimension(:,:)   :: vtgd
  real, pointer, dimension(:,:)   :: utgd
  real, pointer, dimension(:)     :: pstgd
  !
  real, pointer, dimension(:)     :: pressgd
  real, pointer, dimension(:,:)   :: pgd
  real, pointer, dimension(:,:)   :: cgd
  real, pointer, dimension(:,:)   :: tgd
  real, pointer, dimension(:,:)   :: esgd
  real, pointer, dimension(:,:,:) :: tracgd
  real, pointer, dimension(:)     :: psdpgd
  real, pointer, dimension(:,:)   :: ugd
  real, pointer, dimension(:,:)   :: vgd
  real, pointer, dimension(:)     :: psdlgd

  real, pointer, dimension(:) :: cored_arr
  !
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
  allocate(cored_arr(psdlgd_ind + ilg_td))
  cored_arr = 0

  tvtg   (1:ilg_td,1:ilev)          => cored_arr(tvtg_ind   :)
  svtg   (1:ilg_td,1:levs)          => cored_arr(svtg_ind   :)
  xvtg   (1:ilg_td,1:ilev,1:ntraca) => cored_arr(xvtg_ind   :)
  tutg   (1:ilg_td,1:ilev)          => cored_arr(tutg_ind   :)
  sutg   (1:ilg_td,1:levs)          => cored_arr(sutg_ind   :)
  xutg   (1:ilg_td,1:ilev,1:ntraca) => cored_arr(xutg_ind   :)
  eg     (1:ilg_td,1:ilev)          => cored_arr(eg_ind     :)
  ttgd   (1:ilg_td,1:ilev)          => cored_arr(ttgd_ind   :)
  estgd  (1:ilg_td,1:levs)          => cored_arr(estgd_ind  :)
  tractgd(1:ilg_td,1:ilev,1:ntraca) => cored_arr(tractgd_ind:)
  vtgd   (1:ilg_td,1:ilev)          => cored_arr(vtgd_ind   :)
  utgd   (1:ilg_td,1:ilev)          => cored_arr(utgd_ind   :)
  pstgd  (1:ilg_td)                 => cored_arr(pstgd_ind  :)
  pressgd(1:ilg_td)                 => cored_arr(pressgd_ind:)
  pgd    (1:ilg_td,1:ilev)          => cored_arr(pgd_ind    :)
  cgd    (1:ilg_td,1:ilev)          => cored_arr(cgd_ind    :)
  tgd    (1:ilg_td,1:ilev)          => cored_arr(tgd_ind    :)
  esgd   (1:ilg_td,1:levs)          => cored_arr(esgd_ind   :)
  tracgd (1:ilg_td,1:ilev,1:ntraca) => cored_arr(tracgd_ind :)
  psdpgd (1:ilg_td)                 => cored_arr(psdpgd_ind :)
  ugd    (1:ilg_td,1:ilev)          => cored_arr(ugd_ind    :)
  vgd    (1:ilg_td,1:ilev)          => cored_arr(vgd_ind    :)
  psdlgd (1:ilg_td)                 => cored_arr(psdlgd_ind :)
  !
  !     * compute grid point values from spectral coeff.
  !     * convert wind images to real :: winds for non-linear dynamics.
  !
  call fourf(pressgd,four1d,nlevi, &
                 ilhd,lonsld,lmtotal, &
                 ifaxd,trigsd,nlatjd,ilatd,joff, &
                 sc(ixd(1)),sc(ixd(2))          )
  call imvrai2 (ugd, vgd, psdlgd, psdpgd, &
                cosjd, ilgd, lond, ilev, rayon)
  !
  do i = 1,lond
    pressgd(i) = exp(pressgd(i))
  end do ! loop 320
  !
  !     * main calculations.
  !
  call sigcalh (dsgj, dshj, dlnsgj, d1sgj, a1sgj, b1sgj, &
                d2sgj, a2sgj, b2sgj, ilgd, lond, ilev,   &
                ptoit, pressgd, ag, bg, ah, bh, alfmod)
  !
  call hscala5 (sc(id(16)), esgd, 1, lond, ilgd, ilev, levs, &
                moist, .true., sref, spow, qmin, smin)

  call dyncal4d(utgd, vtgd, ttgd, estgd,  pstgd, tractgd, &
                xutg, xvtg, eg, tutg, tvtg, sutg, svtg, &
                ilgd, lond, ilev, levs, itrspec, ntrspec, &
                pgd, cgd, ugd, vgd, tgd, esgd, &
                pressgd, psdlgd, psdpgd, tracgd, &
                sc(id(1)), sc(id(2)), sc(id(3)), sc(id(4)), sc(id(5)), &
                sc(id(16)), sc(id(17)), sc(id(18)), sc(id(19)), &
                dsgj, dshj, dlnsgj, d1sgj, a1sgj, b1sgj, d2sgj, a2sgj, b2sgj, &
                db, d2b, 0., rgas, rgasv, cpres, cpresv, grav, j)
  !
  !     * rescale tendency terms in old tradition.
  !
  call vraima3(vtgd, utgd, tutg, tvtg, eg,   &
               ttgd, sutg, svtg, xutg, xvtg, &
               itrspec, ntrspec, ilgd, lond, ilev, levs, cosjd, rayon)
  !
  !     * fourier transform of dynamics grid tendencies.
  !
  call fourb(fourd1, ttgd, nlevo1, &
             ilhd, nlatjd, ilatd, joff, lmtotal, lonsld, ifaxd, trigsd, &
             sc(ixd(1)), sc(ixd(2)))
  call fourb(fourd2, tvtg, nlevo2, &
             ilhd, nlatjd, ilatd, joff, lmtotal, lonsld, ifaxd, trigsd, &
             sc(ixd(1)), sc(ixd(2)))
  call fourb(fourd3, tutg, nlevo3, &
             ilhd, nlatjd, ilatd, joff, lmtotal, lonsld, ifaxd, trigsd, &
             sc(ixd(1)), sc(ixd(2)))

  deallocate(cored_arr)

  return
end subroutine core15di
!> \file
