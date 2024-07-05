!> !> !! !! !
  subroutine init_surface_albedo2 (F_iu, ksalb_in, mynode)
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
    use surface_albedo_data, only: nsbnd, nchlp, nwnds, nsza, naopt, &
                                   init_table, albedo_table, ksalb
    implicit none
    integer, intent(in) :: F_iu
    integer, intent(in) :: ksalb_in
    integer, intent(in) :: mynode

    integer :: i
    integer :: ichksum

    integer :: lrec

 
    integer :: ier,ni,nj,nk
    integer, external :: fstlir, fstopc

   ! Assign this flag to common
   ksalb=ksalb_in

   if (ksalb==1) then

     if (mynode == 0) then
        write(6,*)'INIT_SURFACE_ALBEDO: Initializing albedo' &
                ,' lookup table with data from a file.'
     endif

     ier = fstopc('MSGLVL', 'WARNIN', 0)

     ! Read the albedo lookup table
     lrec = nsbnd * nchlp * nwnds * nsza
     do i = 1, naopt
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
  end subroutine init_surface_albedo2
!> !> !! !! ! !! ! !! ! !! ! !! ! !! !
