!> \putgg.f90
!> \If desired, unpack packed gaussian grid array from the gcm row by row, and write it to the given file unit.
!> \Also capable of writing out the packed array directly.
!!
!> @author
!> Originally written by Fouad Majaess, Mike Lazare and others. Updated
!> to free form, modern fortran syntax by Clint Seinen
!
subroutine putgg(ggpak,ilg1,ilat,khem,npgg,kount, &
                 nf,name,lev,gll,wrks)

  ! oct 11/06 - f.majaess (replace direct binary "DATA" record
  !                       writes by "PUTFLD2" calls).
  ! dec 19/03 - m.lazare. hard code "XPAK" local array dimension
  !                       due to encountered problem with "NANS"
  !                       initialization under aix.
  ! dec 05/03 - r.mclay/  support for mpi i/o added, as an option
  !             m.lazare. based on switch "IPIO" passed through
  !                        common block.
  ! may 29/95 - m.lazare. previous version putggb2.

  !==================================================================
  ! doxygen example
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  implicit none

  !========
  ! inputs
  !========
  ! css : do we want to assign a kind for these?
  integer, intent(in) :: ilg1 !< Variable description\f$[units]\f$
  integer, intent(in) :: ilat !< Number of latitudes to write out
  integer, intent(in) :: khem !< Switch for domain associated with array to write out - 0: global, 1: N. Hem., 2: S. Hem.
  integer, intent(in) :: npgg !< Internal packing density (generally 0) CSS: Doesn't look used.
  integer, intent(in) :: kount   !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: nf !< File unit
  integer, intent(in) :: name !< Integer name identifier (see nc4to8) CSS: Documentation needs to be improved for this..
  integer, intent(in) :: lev   !< Number of vertical levels plus 1 \f$[unitless]\f$

  real, dimension(ilat * (ilg1 - 1)), intent(in) :: ggpak !< Packed gaussian grid array to be output in gridded format

  !=================
  ! modified inputs
  !=================
  real, dimension(ilg1 * ilat), intent(inout) :: gll !< Work array to contain the unpacked input array
  real, dimension(1),         intent(inout) :: wrks !< Unused work arrray (SHOULD BE DELETED)

  !=====================
  ! common block vars
  !=====================
  ! sizes
  integer :: lonsl
  integer :: nlat
  integer :: ilev
  integer :: levs
  integer :: lrlmt
  integer :: icoord
  integer :: lay
  integer :: moist
  real    :: ptoit
  common /sizes/  lonsl,nlat,ilev,levs,lrlmt,icoord,lay,ptoit,moist

  ! mpi/communicator vars
  integer*4 :: mynode
  integer*4 :: nnode
  integer*4 :: agcm_commwrld
  integer*4 :: my_cmplx_type
  integer*4 :: my_real_type
  integer*4 :: my_int_type
  common /mpinfo/ mynode
  common /mpicomm/ nnode, agcm_commwrld, my_cmplx_type,my_real_type, &
                       my_int_type

  ! time vars
  integer :: iyear
  integer :: imdh
  integer :: myrssti
  integer :: isavdts
  common /keeptim/ iyear,imdh,myrssti,isavdts

  ! parallel io
  integer :: ipio !< Switch determining parallel I/O is used. 0: Off, Any other value: On
  common /ipario/ ipio

  ! rcm params
  logical :: lrcm !< True: the RCM is being used. False: Global model
  common /model/  lrcm

  ! general i/o vars
  integer, dimension(8) :: ibuf !< Buffer containing integer :: switches for word labels
  integer, dimension(1) :: idat !< Not used ! Can be deleted?
  common /icom/ ibuf,idat

  !====================
  ! internal variables
  !====================
  integer :: i
  integer :: j
  integer :: ij
  integer :: ilg
  integer :: ioff
  integer :: igrid !< Integer identifier for "GRID" string
  integer :: npack
  integer :: ibuf2
  integer :: maxx
  integer :: nc4to8 !< external function to translate string to integers

  ! used in parallel i/o off
  !     real, target  :: xpak(nlat*ilg1)
  !     * hard code "XPAK" dimension due to problem with "NANS" initialization
  !     * UNDER AIX. IT'S SET TO HANDLE UP TO 641X320 (T213 GRID).
  real, target  , dimension(205120) :: xpak !< (if parallel i/o off) container to receive global field
  real, pointer , dimension(:) :: gbuf        !< (if parallel i/o off) pointer to buffer that will recieve the global field
  integer*4 :: sz !< (if parallel i/o off) Size of array to be received
  integer*4 :: master !< (if parallel i/o off) Rank of receiving process if gather is required
  integer*4 :: ierr !< (if parallel i/o off) Integer container for MPI error

  !---------------------------------------------------------------------
  if (ilg1 * nlat > 205120) then
    call xit('putgg', - 1)
  end if
  igrid = nc4to8("GRID")
  npack = 0

  ! determine proper ibuf(2) to use for saved fields, based on
  ! value of option switch "ISAVDTS".
  ! note that the value of "NF" is checked to see if we are
  ! writing to the interactive file; if so kount is used in
  ! ibuf(2) regardless of whether we are running with the
  ! date-time stamp or not.
  ! this enables us to just use putggb3 and not require a separate
  ! subroutine putggbx to write to the interactive file.

  if ((isavdts /= 0) .and. (nf /= 19)) then
    ! in 32-bit, this only works until iyear=2147 !
    ibuf2 = 1000000 * iyear + imdh
  else
    ibuf2 = kount
  end if

  ! store values of ggpak into gll, adding cyclic longitude.
  ! note that this is not done for the rcm !

  ilg = ilg1 - 1
  if ( .not. lrcm) then
    do j = 1,ilat
      ij   = (j - 1) * ilg1
      ioff = (j - 1) * ilg
      do i = 1,ilg
        gll(ij + i) = ggpak(ioff + i)
      end do
      gll(ij + ilg1) = gll(ij + 1)
    end do
  end if

  ! if running over multiple nodes, and parallel io is turned off,
  ! we only write while on the main process
  if ((nnode > 1) .and. (ipio == 0)) then

    ! abort if trying to run the rcm with mpi - not supported.
    if (lrcm) then
      call xit('putgg', - 2)
    end if

    ! gather gll into gbuf (=>xbuf) from all nbr nodes.
    master = 0
    sz     = ilat * ilg1
    gbuf => xpak(1:ilg1 * nlat)
    call wrap_gather(gll , sz, my_real_type, &
                     gbuf, sz, my_real_type, &
                     master, agcm_commwrld, ierr)

    ! write out global gathered field
    if (mynode == 0) then
      call setlab(ibuf,igrid,ibuf2,name,lev,ilg1,nlat,khem,npack)
      maxx = ilg1 * nlat
      call putfld2(nf,gbuf,ibuf,maxx)
    end if
  else

    if (lrcm) then
      call setlab(ibuf,igrid,ibuf2,name,lev,ilg,ilat,khem,npack)
      maxx = ilg * ilat
      call putfld2(nf,ggpak,ibuf,maxx)
    else
      call setlab(ibuf,igrid,ibuf2,name,lev,ilg1,ilat,khem,npack)
      maxx = ilg1 * ilat
      call putfld2(nf,gll,ibuf,maxx)
    end if

  end if
  return
end subroutine putgg
!> \file putgg.f90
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

