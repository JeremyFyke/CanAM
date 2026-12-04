! fst_bitcmp FILE_A FILE_B: decode every record of two FST files, in file order, and
! compare all metadata (fstprm) and the decoded values bit for bit.
program fst_bitcmp
   implicit none
   integer, external :: fnom, fstouv, fstfrm, fstinl, fstprm, fstluk
   character(len=1024) :: fa, fb
   integer :: ua, ub, ier, na, nb, k, nd, ndiff
   integer, parameter :: MAXREC = 200000
   integer, allocatable :: la(:), lb(:)
   integer :: ni, nj, nk
   integer :: prm_a(20), prm_b(20)
   character(len=12) :: eti_a, eti_b
   character(len=4) :: nv_a, nv_b
   character(len=2) :: tv_a, tv_b
   character(len=1) :: g_a, g_b
   integer, allocatable :: wa(:), wb(:)
   integer :: nw, nbits_a, datyp_a

   call get_command_argument(1, fa); call get_command_argument(2, fb)
   ua = 0; ub = 0
   ier = fnom(ua, trim(fa), 'STD+RND+OLD+R/O', 0); if (ier < 0) stop 'fnom a'
   ier = fnom(ub, trim(fb), 'STD+RND+OLD+R/O', 0); if (ier < 0) stop 'fnom b'
   ier = fstouv(ua, 'RND'); ier = fstouv(ub, 'RND')
   allocate(la(MAXREC), lb(MAXREC))
   ier = fstinl(ua, ni, nj, nk, -1, ' ', -1, -1, -1, ' ', ' ', la, na, MAXREC)
   ier = fstinl(ub, ni, nj, nk, -1, ' ', -1, -1, -1, ' ', ' ', lb, nb, MAXREC)
   ndiff = 0
   if (na /= nb) then
      print '(a,i0,a,i0)', 'DIFF record count ', na, ' vs ', nb
      ndiff = ndiff + 1
   end if
   do k = 1, min(na, nb)
      call prm(la(k), prm_a, nv_a, tv_a, eti_a, g_a)
      call prm(lb(k), prm_b, nv_b, tv_b, eti_b, g_b)
      if (any(prm_a /= prm_b) .or. nv_a /= nv_b .or. tv_a /= tv_b .or. eti_a /= eti_b .or. g_a /= g_b) then
         print '(a,i0,1x,a,1x,a)', 'DIFF metadata of record ', k, nv_a, nv_b
         ndiff = ndiff + 1
         cycle
      end if
      ! values: decode as stored words (64-bit types take two words per value)
      nw = prm_a(1) * prm_a(2) * prm_a(3)
      nbits_a = prm_a(7); datyp_a = prm_a(8)
      if (nbits_a > 32) nw = 2 * nw
      allocate(wa(nw + 8), wb(nw + 8)); wa = 0; wb = 0
      ier = fstluk(wa, la(k), ni, nj, nk); if (ier < 0) stop 'fstluk a'
      ier = fstluk(wb, lb(k), ni, nj, nk); if (ier < 0) stop 'fstluk b'
      nd = count(wa(1:nw) /= wb(1:nw))
      if (nd > 0) then
         print '(a,i0,1x,a,a,i0,a)', 'DIFF values of record ', k, nv_a, ': ', nd, ' words differ'
         ndiff = ndiff + 1
      end if
      deallocate(wa, wb)
   end do
   print '(i0,a,i0,a)', min(na, nb), ' records compared, ', ndiff, ' differences'
   ier = fstfrm(ua); ier = fstfrm(ub)
   if (ndiff > 0) call exit(1)
contains
   subroutine prm(h, p, nomvar, typvar, etiket, grtyp)
      implicit none
      integer, intent(in) :: h
      integer, intent(out) :: p(20)
      character(len=*), intent(out) :: nomvar, typvar, etiket, grtyp
      integer :: dateo, deet, npas, ni, nj, nk, nbits, datyp, ip1, ip2, ip3, ig1, ig2, ig3, ig4, &
                 swa, lng, dltf, ubc, extra1, extra2, extra3, ier
      ier = fstprm(h, dateo, deet, npas, ni, nj, nk, nbits, datyp, ip1, ip2, ip3, typvar, nomvar, &
                   etiket, grtyp, ig1, ig2, ig3, ig4, swa, lng, dltf, ubc, extra1, extra2, extra3)
      p = [ni, nj, nk, dateo, deet, npas, nbits, datyp, ip1, ip2, ip3, ig1, ig2, ig3, ig4, dltf, ubc, &
           extra1, extra2, extra3]
   end subroutine prm
end program fst_bitcmp
