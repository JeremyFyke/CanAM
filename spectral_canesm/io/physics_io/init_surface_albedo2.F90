!> !> !! !! !
  subroutine init_surface_albedo2(iu, ksalb_in, mynode)
    !***********************************************************************
    !     * apr 30/12 - l.solheim. new version for gcm16:
    !     *                        remove checksum since more than one choice.
    !     *                        original version init_surface_albedo:
    !     * feb 05/07 - f.majaess  adjusted in support of 32-bits mode.
    !     * mar 17/04 - l.solheim. modified dec 08/04 to remove threadprivate.
    !
    !***********************************************************************
    !     * read a cccma format file containing a lookup table for surface
    !     * albedo that has dependence on optical depth, zenith angle,
    !     * windspeed and ocean chlorophyl for each of 4 solar bands.
    !
    !     * input:
    !     *   ksalb - flags the type of surface albedo calculation to be done
    !     *           if ksalb /= 1 then simply return without filling
    !     *           the table in salbtab common
    !***********************************************************************
    use surface_albedo_data, only: nsbnd, nchlp, nwnds, nsza, naopt, &
                                   init_table, albedo_table, ksalb
    implicit none

    integer, intent(in) :: iu
    integer, intent(in) :: ksalb_in !<
    integer, intent(in) :: mynode


    integer :: i
    integer :: ibuf
    integer :: ichksum
    integer :: idat
    integer :: lrec
    integer :: nc4to8
    !==================================================================
    ! physical (adjustable) parameters
    !
    ! define and document here any adjustable parameters.
    ! this should be variable described using the doxygen format above as
    ! well as a description of its minimum/default/maximum.
    !
    ! here is an example,
    !
    ! real :: beta !< !           !! !           !! !==================================================================
    logical :: ok
    common /icom/ ibuf(8), idat(1)
    integer :: machine
    integer :: intsize
    common /machtyp/ machine,intsize

    !-----------------------------------------------------------------
    !.......assign this flag to common
    ksalb = ksalb_in

    if (ksalb == 1) then
      if (mynode == 0) then
        write(6, * )'INIT_SURFACE_ALBEDO2: Initializing albedo' &
                  ,' lookup table with data from a file.'
      end if

      !.........read the albedo lookup table
      lrec = nsbnd * nchlp * nwnds * nsza * machine
      do i = 1, naopt
        call getfld2(iu,albedo_table(1,1,1,1,i), &
                     nc4to8("GRID"),i,nc4to8(" ALB"),1,ibuf,lrec,ok)
        if (.not. ok) call xit('INIT_SURFACE_ALBEDO2', - 2)
      end do
      close(iu)
      ichksum = nint(sum(albedo_table))
      !          if (ichksum/=4853) then ! checksum for old table
      init_table = 1
    end if

    if (ksalb == 2) then
      if (mynode == 0) then
        write(6, * )'INIT_SURFACE_ALBEDO2: Surface albedo' &
                  ,' calculation from formula'
      end if
    end if

    return
  end subroutine init_surface_albedo2

!> !> !! !! ! !! ! !! ! !! ! !! ! !! !
