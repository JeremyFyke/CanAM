! fst_dump FST_FILE OUT_FILE [--winds]: write every real 2-D record (not ^>, !!) as a stream:
!   nomvar(4) typvar(2) etiket(12) then int32 [ni, nj, ip1, ip2, ip3, npas, deet, dateo, kind]
!   then real32 level, then ni*nj real32 values (Fortran order, i fastest)
! With --winds, also write, in the same format:
!   - records 'LAT' and 'LON' (once, from the first UU record's grid): the latitude and
!     longitude of every point, from librmn (ezqkdef and gdll on the record's grid);
!   - for each UU record with a matching VV record (same ip1, ip2, ip3, npas), records 'UE'
!     and 'VN': the pair turned to east and north components by librmn's gdlluvfuv (on
!     Yin-Yang 'U' grids, panel by panel on the two subgrids).
! fst_dump FST_FILE OUT_FILE --meta: the format read by CanAM/gem/utils/compare_ncout_fst.py
! (its --dump option, for testing it without rpnpy): the 8 bytes 'FSTDUMP2', then per record
!   nomvar(4) typvar(2) etiket(12), int32 [ni, nj, ip1, ip2, ip3, npas, deet, dateo, kind,
!   nbits, datyp, yyyymmdd, hhmmss] (date and time of dateo), real32 level, ni*nj real32 values;
! and, before the first record of each grid (ni, nj, grtyp, ig1-ig4), the records 'LAT', 'LON'
! and 'R11', 'R12', 'R21', 'R22' (all metadata 0): the latitude, longitude and the matrix that
! turns grid-relative wind components to east and north (gdlluvfuv applied to unit vectors,
! panel by panel on Yin-Yang grids).
! Development check of the inline netCDF output (README.md); needs librmn.
program fst_dump
   implicit none
   integer, external :: fnom, fstouv, fstfrm, fstinl, fstprm, fstluk, fstinf, ezqkdef, gdll, gdlluvfuv, &
                        ezget_nsubgrids, ezget_subgridids
   integer :: sub(2), h
   character(len=1024) :: fin, fout, opt
   integer :: u, ier, n, k, ni, nj, nk, ou, kind, hv, gid, npt
   integer, allocatable :: l(:)
   integer :: dateo, deet, npas, nbits, datyp, ip1, ip2, ip3, ig1, ig2, ig3, ig4, swa, lng, dltf, ubc, e1, e2, e3
   character(len=12) :: etiket
   character(len=4) :: nomvar
   character(len=2) :: typvar
   character(len=1) :: grtyp
   character(len=16) :: str
   real :: p
   integer :: q(22)
   character(len=12) :: qs(4)
   real, allocatable :: f(:), v(:), lat(:), lon(:), ue(:), vn(:)
   logical :: winds, have_ll, meta
   integer :: ngrid, ig, yyyymmdd, hhmmss
   integer, dimension(8, 64) :: grids
   integer, external :: newdate

   call get_command_argument(1, fin)
   call get_command_argument(2, fout)
   call get_command_argument(3, opt)
   winds = trim(opt) == '--winds'
   meta = trim(opt) == '--meta'
   ngrid = 0
   have_ll = .false.
   u = 0
   ier = fnom(u, trim(fin), 'STD+RND+OLD+R/O', 0)
   if (ier < 0) stop 'fst_dump: cannot open the FST file'
   ier = fstouv(u, 'RND')
   allocate(l(200000))
   ier = fstinl(u, ni, nj, nk, -1, ' ', -1, -1, -1, ' ', ' ', l, n, size(l))
   open(newunit=ou, file=trim(fout), access='stream', form='unformatted', status='replace')
   if (meta) write(ou) 'FSTDUMP2'
   do k = 1, n
      ier = fstprm(l(k), dateo, deet, npas, ni, nj, nk, nbits, datyp, ip1, ip2, ip3, typvar, nomvar, etiket, &
                   grtyp, ig1, ig2, ig3, ig4, swa, lng, dltf, ubc, e1, e2, e3)
      if (nomvar == '^>' .or. nomvar == '!!' .or. nomvar == '>>' .or. nomvar == '^^' .or. nk /= 1) cycle
      if (mod(datyp, 64) /= 1 .and. mod(datyp, 64) /= 5 .and. mod(datyp, 64) /= 6) cycle
      allocate(f(ni * nj))
      ier = fstluk(f, l(k), ni, nj, nk)
      call convip_plus(ip1, p, kind, -1, str, .false.)
      if (meta) then
         ig = 0
         do h = 1, ngrid
            if (all(grids(:, h) == [ni, nj, ichar(grtyp), ig1, ig2, ig3, ig4, 0])) ig = h
         end do
         if (ig == 0) then
            if (ngrid == size(grids, 2)) stop 'fst_dump: too many grids'
            ngrid = ngrid + 1
            grids(:, ngrid) = [ni, nj, ichar(grtyp), ig1, ig2, ig3, ig4, 0]
            call write_geometry()
         end if
         ier = newdate(dateo, yyyymmdd, hhmmss, -3)
         if (ier /= 0) stop 'fst_dump: newdate failed'
         hhmmss = hhmmss / 100
         write(ou) nomvar, typvar, etiket, ni, nj, ip1, ip2, ip3, npas, deet, dateo, kind, nbits, &
                   mod(datyp, 64), yyyymmdd, hhmmss, p, f
         deallocate(f)
         cycle
      end if
      write(ou) nomvar, typvar, etiket, ni, nj, ip1, ip2, ip3, npas, deet, dateo, kind, p, f
      if (winds .and. nomvar == 'UU') then
         npt = ni * nj
         gid = ezqkdef(ni, nj, grtyp, ig1, ig2, ig3, ig4, u)
         if (.not. have_ll) then
            allocate(lat(npt), lon(npt))
            ier = gdll(gid, lat, lon)
            if (ier < 0) stop 'fst_dump: gdll failed'
            write(ou) 'LAT ', typvar, etiket, ni, nj, 0, 0, 0, 0, 0, 0, 0, 0.0, lat
            write(ou) 'LON ', typvar, etiket, ni, nj, 0, 0, 0, 0, 0, 0, 0, 0.0, lon
            have_ll = .true.
         end if
         hv = fstinf(u, ni, nj, nk, -1, etiket, ip1, ip2, ip3, typvar, 'VV')
         if (hv >= 0) then
            ier = fstprm(hv, q(1), q(2), q(3), q(4), q(5), q(6), q(7), q(8), q(9), q(10), q(11), qs(1)(1:2), &
                         qs(2)(1:4), qs(3), qs(4)(1:1), q(12), q(13), q(14), q(15), q(16), q(17), q(18), &
                         q(19), q(20), q(21), q(22))
            if (q(3) /= npas) stop 'fst_dump: the VV found for a UU record is at another time step'
         end if
         if (hv >= 0) then
            allocate(v(npt), ue(npt), vn(npt))
            ier = fstluk(v, hv, ni, nj, nk)
            ! gdlluvfuv does not take 'U' grids: turn each panel (Yin rows first) on its subgrid
            if (ezget_nsubgrids(gid) == 2) then
               ier = ezget_subgridids(gid, sub)
               h = npt / 2
               ier = gdlluvfuv(sub(1), ue(1:h), vn(1:h), f(1:h), v(1:h), lat(1:h), lon(1:h), h)
               if (ier < 0) stop 'fst_dump: gdlluvfuv failed (Yin)'
               ier = gdlluvfuv(sub(2), ue(h+1:), vn(h+1:), f(h+1:), v(h+1:), lat(h+1:), lon(h+1:), npt - h)
               if (ier < 0) stop 'fst_dump: gdlluvfuv failed (Yang)'
            else
               ier = gdlluvfuv(gid, ue, vn, f, v, lat, lon, npt)
               if (ier < 0) stop 'fst_dump: gdlluvfuv failed'
            end if
            write(ou) 'UE  ', typvar, etiket, ni, nj, ip1, ip2, ip3, npas, deet, dateo, kind, p, ue
            write(ou) 'VN  ', typvar, etiket, ni, nj, ip1, ip2, ip3, npas, deet, dateo, kind, p, vn
            deallocate(v, ue, vn)
         end if
      end if
      deallocate(f)
   end do
   close(ou)
   ier = fstfrm(u)

contains

   !> LAT, LON and the east/north rotation matrix of the current record's grid.
   subroutine write_geometry()
      real, allocatable :: glat(:), glon(:), one(:), zero(:), r(:, :)
      integer :: m, c, sid(2)
      m = ni * nj
      allocate(glat(m), glon(m), one(m), zero(m), r(m, 4))
      gid = ezqkdef(ni, nj, grtyp, ig1, ig2, ig3, ig4, u)
      ier = gdll(gid, glat, glon)
      if (ier < 0) stop 'fst_dump: gdll failed'
      one = 1.0
      zero = 0.0
      do c = 0, 1
         if (ezget_nsubgrids(gid) == 2) then
            ier = ezget_subgridids(gid, sid)
            h = m / 2
            if (c == 0) then
               ier = min(gdlluvfuv(sid(1), r(1:h, 1), r(1:h, 3), one(1:h), zero(1:h), glat(1:h), glon(1:h), h), &
                         gdlluvfuv(sid(2), r(h+1:, 1), r(h+1:, 3), one(h+1:), zero(h+1:), glat(h+1:), glon(h+1:), m - h))
            else
               ier = min(gdlluvfuv(sid(1), r(1:h, 2), r(1:h, 4), zero(1:h), one(1:h), glat(1:h), glon(1:h), h), &
                         gdlluvfuv(sid(2), r(h+1:, 2), r(h+1:, 4), zero(h+1:), one(h+1:), glat(h+1:), glon(h+1:), m - h))
            end if
         else if (c == 0) then
            ier = gdlluvfuv(gid, r(:, 1), r(:, 3), one, zero, glat, glon, m)
         else
            ier = gdlluvfuv(gid, r(:, 2), r(:, 4), zero, one, glat, glon, m)
         end if
         if (ier < 0) stop 'fst_dump: gdlluvfuv failed'
      end do
      write(ou) 'LAT ', '  ', '            ', ni, nj, (0, c = 1, 11), 0.0, glat
      write(ou) 'LON ', '  ', '            ', ni, nj, (0, c = 1, 11), 0.0, glon
      write(ou) 'R11 ', '  ', '            ', ni, nj, (0, c = 1, 11), 0.0, r(:, 1)
      write(ou) 'R12 ', '  ', '            ', ni, nj, (0, c = 1, 11), 0.0, r(:, 2)
      write(ou) 'R21 ', '  ', '            ', ni, nj, (0, c = 1, 11), 0.0, r(:, 3)
      write(ou) 'R22 ', '  ', '            ', ni, nj, (0, c = 1, 11), 0.0, r(:, 4)
   end subroutine write_geometry
end program fst_dump
