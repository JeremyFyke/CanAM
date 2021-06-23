!> !> !! !! !
  subroutine init_surface_albedo_gem (ksalb_in,F_iu,mynode)
    !***********************************************************************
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
    !     *           if ksalb .ne. 1 then simply return without filling
    !     *           the table in salbtab common
    !***********************************************************************
    implicit none
    integer, intent(in) :: F_iu
    integer, intent(in) :: ksalb_in
    integer, intent(in) :: mynode

    real :: albedo_table
    integer :: i
    integer :: ichksum

    !--- table dimensions
    ! nb ...number of bands
    !       4 currently 0.20-0.69, 0.69-1.19, 1.19-2.38, 2.38-4.00 um
    ! nt ...number of aerosol/cloud optical depths
    ! ns ...number of solar zenith angles
    ! nw ...number of wind speeds
    ! nc ...number of chlorophyll concentration values
    integer, parameter :: nb = 4,  &
                          nt = 16, &
                          ns = 15, &
                          nw = 7,  &
                          nc = 5
    integer :: init_table
    integer :: ksalb
    integer :: lrec

    !* SALBCOM communicates info about the type of surface albedo
    !* calculation to be used. Currently
    !* KSALB = 0 ...surface albedo is calculated in CLASS_
    !* KSALB = 1 ...surface albedo is calculated from a lookup table
    !* KSALB = 2 ...surface albedo is calculated from a formula
    common /salbcom/ ksalb

    integer :: ier,ni,nj,nk
    integer, external :: fstlir, fstopc
   !* Surface albedo lookup table used when KSALB=1
   common /salbtab/ albedo_table(nb,nc,nw,ns,nt), init_table

   init_table = 0  ! Initialize

   ! Assign this flag to common
   ksalb=ksalb_in

   if (ksalb==1) then

     if (mynode==0) then
       WRITE(6,*)'INIT_SURFACE_ALBEDO: Initializing albedo' &
                ,' lookup table with data from a file.'
     endif

     ier = fstopc('MSGLVL', 'WARNIN', 0)

     ! Read the albedo lookup table
     lrec=nb*nc*nw*ns
     do i=1,nt
        ier = fstlir( albedo_table(1,1,1,1,i), &
                      F_iu,ni,nj,nk,-1,'NASA_ALBEDO', &
                      -1,-1,i,' ','ALB' )
        if (ier<0 .or. ni*nj*nk/=lrec) &
           call xit('INIT_SURFACE_ALBEDO',-2)
     enddo
     ! ichksum=nint(sum(albedo_table))
     ! if (ichksum.ne.4853) then ! checksum for old table
      init_table=1
    endif

    if (ksalb==2) then
      if (mynode==0) then
        write(6,*)'INIT_SURFACE_ALBEDO: Surface albedo' &
                 ,' calculation from formula'
      endif
    endif

    return
  end subroutine init_surface_albedo_gem
!> !> !! !! ! !! ! !! ! !! ! !! ! !! !
