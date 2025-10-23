 module ccc_helpher
  use netcdf
  use, intrinsic :: iso_fortran_env, only: stdout => output_unit

  integer, dimension(:), allocatable :: file_iunit
  character(len=1024) :: ccc_outdir

  contains

  subroutine ccc_alloc(num_allvars, rank, outdir)
   implicit none

   integer, intent(in) :: num_allvars
   integer, intent(in) :: rank
   character(len=1024), intent(in) :: outdir

   character(len=2) :: rank_s
   integer :: idummy
   integer :: intsize
   integer :: machine
   integer, external :: inteflt, me32o64
   !
   ! * machine constants for packing routines.
   !     * "MACHINE" has a value of 1 for 64-bit machines (integer size)
   !     * and a value of 2 for 32-bit machines (integer size).
   !     * "INTSIZE" is the ratio of the floating-point word size to
   !     * integer size (i.e. is unity unless running real*8 on a 32-bit
   !     * machine).
   !
   common /machtyp/ machine, intsize
   !
   !     * define machine constants (passed to i/o routines via common
   !     * block machtyp.
   !
   machine = me32o64(idummy)
   intsize = inteflt(idummy)

   allocate(file_iunit(num_allvars))

   file_iunit = -999

   write(rank_s, "(i2.2)") rank
   ccc_outdir = trim(outdir) // "_" // rank_s
   !! Find better ways to avoid these next 2 lines
   call system("rm -rf " // trim(ccc_outdir))
   call system("mkdir -p " // trim(ccc_outdir))
   !!

   return
  end subroutine ccc_alloc

  subroutine ccc_write(fvar, ni, nj, nlev, flabel, vert_enc, npass_r4, fidx)
   implicit none

   integer, intent(in) :: ni, nj, nlev
   integer, intent(in) :: fidx
   real, intent(in) :: npass_r4
   real, dimension(ni, nj, nlev), intent(in) :: fvar
   integer, dimension(nlev), intent(in) :: vert_enc
   character(len=4), intent(in) :: flabel

   real, dimension(ni, nj) :: fvar2D
   character(len=1024) :: filename
   character(len=4)    :: cclabel
   logical :: file_exist
   integer :: kk
   integer :: fid
   integer :: igrid, npack, maxx, name, ibuf2, khem, lev
   integer, dimension(8+(ni*nj*2)) :: ibuf !< Buffer containing integer :: switches for word labels

   integer, external :: nc4to8, newunit

   ! Rename selected dyn fields to their popular CanDIAG labels
   select case (flabel)
      case ("TT")
        cclabel = "TEMP"
      case ("UU")
        cclabel = "U"
      case ("VV")
        cclabel = "V"
      case ("GZ")
        cclabel = "PHI"
      case ("P0")
        cclabel = "LNSP"
      case default
        cclabel = flabel
   end select

   filename = trim(ccc_outdir) // "/" // trim(cclabel)
   inquire(file=trim(filename), exist=file_exist)

   ! if the file doesn't exist yet, create/open it
   if (.not. file_exist) then

      ! Create the ccc file
      fid = newunit(20)
      open(fid, file=filename, form='UNFORMATTED')
      file_iunit(fidx) = fid
   else
      fid = file_iunit(fidx)
   end if

   if (fid < -990) return

   igrid = nc4to8("GRID")
   ibuf2 = nint(npass_r4)
   khem = 0
   name = nc4to8(adjustr(cclabel))
   npack = 2
   maxx = 8+(ni * nj * 2)

   do kk = 1, nlev
      lev = vert_enc(kk)
      call setlab(ibuf(1:8), igrid, ibuf2, name, lev, ni, nj, khem, npack)
      fvar2D(1:ni, 1:nj) = fvar(1:ni, 1:nj, kk)
      call putfld2(fid, fvar2D, ibuf, maxx)
   end do

   return
  end subroutine ccc_write

  ! Close the ccc file
  subroutine ccc_close(fidx)
   implicit none

   integer, intent(in) :: fidx

   integer :: fid

   fid = file_iunit(fidx)
   if (fid < -990) return

   close(fid)

   return
  end subroutine ccc_close

 end module ccc_helpher
