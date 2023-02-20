!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getbndx(gtpak,  gtpal,  gtpam, &
                   sicpak, sicpal, sicpam, &
                   sicnpak,sicnpal,sicnpam, &
                   maskpak,nlon,nlat,incd,iday,mday, &
                   kount,nugc,nugt,nusic,gg)
  !
  !     * sep 27/03 - m.lazare. incorporates necessary mpi revisiions.
  !     * may 28/03 - m.lazare. row/rol fields removed (not used) and
  !     *                       npps,nppg removed from call.
  !     * apr 30/03 - m.lazare. {getagb,getggb} -> {getagbx,getggbx}.
  !     * jul 27/00 - m.lazare. cosmetic change to optimize i/o
  !     *                       after initsp, iff myrssti=0.
  !     * oct  7/97 - m.lazare. combine prevous getgt6/getsic6 into
  !     *                       one routine where sea-ice concentration
  !     *                       has been added and sea-ice fields are
  !     *                       defined at mid-month. also, land-mask
  !     *                       field used instead of "GCPAK" and
  !     *                       previous mid-month fields stored in
  !     *                       respective "PAM" arrays.
  !     *                       since all are combined in one subroutine
  !     *                       now, the 3 possibly distinct unit numbers
  !     *                       are passed in and used.
  !     * jun 15/95 - m.lazare. previous versions getgt6/getsic6.
  !     * oct 11/87 - m.lazare. previous version getgt5.
  !
  !     * read in ground temperature, sea-ice mass and sea-ice
  !     * concentration field(s).
  !
  !     * previous mid-month values are stored in "PAM" arrays.
  !
  !     * time label is the julian date of the first of the month
  !     * (nfdm) for which the sst are the monthly average.
  !
  !     * when the model is moving through the year (incd/=0),
  !     * then new fields are read on every mid month day (mmd),
  !     * and interpolation will be done between the two adjacent
  !     * mid month days. "PAK" is the precedent, "PAL" is the target.

  implicit none
  integer, intent(in) :: iday  !< Julian calendar day of year \f$[day]\f$
  integer, intent(in) :: incd
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(inout) :: mday  !< Julian calendar day of next mid-month \f$[day]\f$
  integer, intent(in) :: nlat
  integer, intent(in) :: nlon
  integer, intent(in) :: nugc
  integer, intent(in) :: nugt
  integer, intent(in) :: nusic

  real, intent(inout) :: gtpak( * ) !< Variable description\f$[units]\f$
  real, intent(inout) :: gtpal( * ) !< Variable description\f$[units]\f$
  real, intent(inout) :: gtpam( * ) !< Variable description\f$[units]\f$
  real, intent(inout) :: sicpak( * ) !< Variable description\f$[units]\f$
  real, intent(inout) :: sicpal( * ) !< Variable description\f$[units]\f$
  real, intent(inout) :: sicpam( * ) !< Variable description\f$[units]\f$
  real, intent(inout) :: sicnpak( * ) !< Variable description\f$[units]\f$
  real, intent(inout) :: sicnpal( * ) !< Variable description\f$[units]\f$
  real, intent(inout) :: sicnpam( * ) !< Variable description\f$[units]\f$
  real, intent(inout) :: maskpak( * ) !< Variable description\f$[units]\f$
  real, intent(in)    :: gg( * ) !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  integer :: imdh
  integer :: imo
  integer :: imot
  integer :: isavdts
  integer :: iyear
  integer :: iymdh
  integer :: iyrmo
  integer :: iyrmot
  integer :: jour
  integer :: jour1
  integer :: m
  integer :: m1
  integer :: mbuf1
  integer :: mbuf2
  integer :: mday1
  integer :: myrssti
  integer :: n

  integer :: nuan
  integer, external :: nc4to8

  integer, dimension(12), parameter :: nfdm = [1, 32, 60, 91,121,152,182,213,244,274,305,335]
  integer, dimension(12), parameter :: mmd = [16, 46, 75,106,136,167,197,228,259,289,320,350]
  integer*4 :: mynode
  !
  common /keeptim/ iyear,imdh,myrssti,isavdts
  common /mpinfo/ mynode
  !
  !----------------------------------------------------------------------
  !     * determine next mid-month indicator.
  !
  if (mynode == 0) write(6,6010)
  !
  !     * time to get new boundary fields for next mid-month day.
  !
  m = 0
  do n = 1,12
    if (iday >= mmd(n)) m = n + 1
  end do ! loop 250
  if (m == 0 .or. m == 13) m = 1
  mday = mmd(m)
  jour = mmd(m)
  m1 = m - 1
  if (m1 == 0) m1 = 12
  jour1 = mmd(m1)
  mday1 = mmd(m1)
  if (mynode == 0) write(6,6020) mday

  !     * value to search for in ibuf(2) is dependant on whether run
  !     * is using standard boundary forcing or multi-year conditions.
  !
  if (myrssti == 0) then
    mbuf1 = jour1
    mbuf2 = jour
  else
    !       * in 32-bit, this only works until iyear=2147 !
    iymdh = 1000000 * iyear + imdh
    imo = (iymdh - (1000000 * iyear))/10000
    if (imo /= 12) then
      imot = imo + 1
      iyrmot = 1000000 * iyear + 10000 * imot + 100
    else
      imot = 1
      iyrmot = (iyear + 1) * 1000000 + 10000 * imot + 100
    end if
    iyrmo = 1000000 * iyear + 10000 * imo + 100
    !
    mbuf1 = iyrmo
    mbuf2 = iyrmot
  end if
  !
  if (incd == 0) then
    !
    !       * model is stationary.
    !       * abort if running amip-like experiment.
    !
    if (myrssti /= 0)           call xit('GETBNDX', - 2)
    if (kount == 0) then
      !
      !         * start-up time. read-in fields for average of month.
      !         * initialize target fields as well, although not used.
      !
      call getagbx(gtpak,nc4to8("  GT"), nugt,nlon,nlat,iday,gg)
      call getagbx(gtpal,nc4to8("  GT"), nugt,nlon,nlat,iday,gg)
      call getagbx(gtpam,nc4to8("  GT"), nugt,nlon,nlat,iday,gg)
      call getagbx(sicpak,nc4to8(" SIC"),nusic,nlon,nlat,iday,gg)
      call getagbx(sicpal,nc4to8(" SIC"),nusic,nlon,nlat,iday,gg)
      call getagbx(sicpam,nc4to8(" SIC"),nusic,nlon,nlat,iday,gg)
      call getagbx(sicnpak,nc4to8("SICN"), nugc,nlon,nlat,iday,gg)
      call getagbx(sicnpal,nc4to8("SICN"), nugc,nlon,nlat,iday,gg)
      call getagbx(sicnpam,nc4to8("SICN"), nugc,nlon,nlat,iday,gg)

    else
      !
      !         * not a new integration. no new fields required.
      !
    end if

  else
    !
    !       * the model is moving.
    !
    if (kount == 0) then
      !
      !         * start-up time. get fields for previous and target mid-month days.
      !         * note that for multi-year sst/ice runs, no "PREVIOUS" conditions
      !         * exist so that start conditions held constant through first
      !         * half-month.
      !
      if (myrssti == 0) then
        !
        call getagbx(gtpam,nc4to8("  GT"),nugt,nlon,nlat,jour1,gg)
        call getagbx(gtpal,nc4to8("  GT"),nugt,nlon,nlat,jour ,gg)
        call getagbx(gtpak,nc4to8("  GT"),nugt,nlon,nlat,iday ,gg)
        !
        call getagbx(sicnpam,nc4to8("SICN"),nugc,nlon,nlat,jour1,gg)
        call getagbx(sicnpal,nc4to8("SICN"),nugc,nlon,nlat,jour ,gg)
        call getagbx(sicnpak,nc4to8("SICN"),nugc,nlon,nlat,iday ,gg)
        !
        call getagbx(sicpam,nc4to8(" SIC"),nusic,nlon,nlat,jour1,gg)
        call getagbx(sicpal,nc4to8(" SIC"),nusic,nlon,nlat,jour ,gg)
        call getagbx(sicpak,nc4to8(" SIC"),nusic,nlon,nlat,iday ,gg)
      else
        call getagbx(gtpak,nc4to8("  GT"), nugt,nlon,nlat, &
                     iymdh,gg)
        call getagbx(gtpal,nc4to8("  GT"), nugt,nlon,nlat, &
                     iymdh,gg)
        call getagbx(gtpam,nc4to8("  GT"), nugt,nlon,nlat, &
                     iymdh,gg)
        call getagbx(sicnpak,nc4to8("SICN"), nugc,nlon,nlat, &
                     iymdh,gg)
        call getagbx(sicnpal,nc4to8("SICN"), nugc,nlon,nlat, &
                     iymdh,gg)
        call getagbx(sicnpam,nc4to8("SICN"), nugc,nlon,nlat, &
                     iymdh,gg)
        call getagbx(sicpak,nc4to8(" SIC"),nusic,nlon,nlat, &
                     iymdh,gg)
        call getagbx(sicpal,nc4to8(" SIC"),nusic,nlon,nlat, &
                     iymdh,gg)
        call getagbx(sicpam,nc4to8(" SIC"),nusic,nlon,nlat, &
                     iymdh,gg)
      end if

    else
      !
      !         * this is in the middle of a run.
      !
      if (myrssti == 0) then
        !
        !           * all data is on one file, and read in optimal order
        !           * for maximum i/o.
        !
        if (nugt /= nugc .or. nugt /= nusic .or. nugc /= nusic) then
          call xit ('GETBNDX', - 3)
        end if
        !
        nuan = nugc
        rewind nuan
        !
        !           * note that the logic is maintained for optimal i/o even
        !           * though there is a rewind between the two sets in the
        !           * following. this is because currently only "GT" undergoes
        !           * the conservation of monthly means. if in the future all
        !           * 3 fields did, the rewinds could be removed !
        !
        if (iday == mmd(1) .or. iday == mmd(12)) then
          call getggbx(sicnpal,nc4to8("SICN"),nuan,nlon,nlat, &
                       mbuf2,1,gg)
          call getggbx(sicpal,nc4to8(" SIC"),nuan,nlon,nlat, &
                       mbuf2,1,gg)
          call getggbx(gtpal,nc4to8("  GT"),nuan,nlon,nlat, &
                       mbuf2,1,gg)
          rewind nuan
          call getggbx(sicnpam,nc4to8("SICN"),nuan,nlon,nlat, &
                       mbuf1,1,gg)
          call getggbx(sicpam,nc4to8(" SIC"),nuan,nlon,nlat, &
                       mbuf1,1,gg)
          call getggbx(gtpam,nc4to8("  GT"),nuan,nlon,nlat, &
                       mbuf1,1,gg)
        else
          call getggbx(sicnpam,nc4to8("SICN"),nuan,nlon,nlat, &
                       mbuf1,1,gg)
          call getggbx(sicpam,nc4to8(" SIC"),nuan,nlon,nlat, &
                       mbuf1,1,gg)
          call getggbx(gtpam,nc4to8("  GT"),nuan,nlon,nlat, &
                       mbuf1,1,gg)
          rewind nuan
          call getggbx(sicnpal,nc4to8("SICN"),nuan,nlon,nlat, &
                       mbuf2,1,gg)
          call getggbx(sicpal,nc4to8(" SIC"),nuan,nlon,nlat, &
                       mbuf2,1,gg)
          call getggbx(gtpal,nc4to8("  GT"),nuan,nlon,nlat, &
                       mbuf2,1,gg)
        end if

      else

        call getagbx(gtpal,nc4to8("  GT"), nugt,nlon,nlat, &
                     mbuf2,gg)
        call getagbx(sicnpal,nc4to8("SICN"), nugc,nlon,nlat, &
                     mbuf2,gg)
        call getagbx(sicpal,nc4to8(" SIC"),nusic,nlon,nlat, &
                     mbuf2,gg)
        call getagbx(gtpam,nc4to8("  GT"), nugt,nlon,nlat, &
                     mbuf1,gg)
        call getagbx(sicnpam,nc4to8("SICN"), nugc,nlon,nlat, &
                     mbuf1,gg)
        call getagbx(sicpam,nc4to8(" SIC"),nusic,nlon,nlat, &
                     mbuf1,gg)

      end if

    end if

  end if
  return
  !---------------------------------------------------------------------
6010 format('0    NEW BOUNDARY CONDITIONS REQUIRED')
6020 format('0    MDAY RESET TO',i6)
end subroutine getbndx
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


