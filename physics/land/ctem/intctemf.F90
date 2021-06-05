subroutine intctemf (curfrac,todfrac,fcanmx, &
                           newfrac,prefrac,sandarry,soildpth,nol2pfts, &
                           c_clim_time,month,iday,gmt,lndcvryr2, &
                           ic,ig,icc,ilg,il1,il2)
  !
  !     * feb 29, 2016 - m.lazare. new routine based on middle part of ctem_interpol_land_cover.dk
  !     *                          to interpolate to get current and next-day ctem vegetation
  !     *                          fraction fields, from previous and next mid-month values.
  !
  implicit none
  !
  !     * output fields:
  !
  real, intent(inout) :: curfrac(ilg,icc) !<
  real, intent(inout) :: todfrac(ilg,icc) !<
  real, intent(inout), dimension(ilg,ic) :: fcanmx !<
  !
  !     * i/o fields:
  !
  real, intent(inout) :: newfrac(ilg,icc) !<
  real, intent(inout) :: prefrac(ilg,icc) !<
  real, intent(in), dimension(ilg,ig) :: sandarry !<
  real, intent(in), dimension(ilg) :: soildpth !<
  integer, intent(in), dimension(4) :: nol2pfts !<
  !
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: il !<
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer :: i !<
  integer :: j !<
  integer :: m !<
  integer :: k !<
  integer :: k1 !<
  integer :: k2 !<
  integer, intent(in) :: ic !<
  integer, intent(in) :: ig !<
  integer, intent(in) :: icc !<
  integer, intent(in) :: iday   !< Julian calendar day of year \f$[day]\f$

  integer, intent(in) :: month ! extended time month     (1, 2, 3...  12)
  real, intent(in) :: gmt   !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  !
  integer, intent(in) :: lndcvryr2 !<
  real, intent(in), dimension(3,2) :: c_clim_time !<
  !
  !     * local work arrays.
  !     * these are dimensioned only with the size of the actual size of
  !     * the compute grid, to work properly with the interpolation
  !     * routine "CMINTR", which was designed to work on the "LON*LAT"
  !     * gathered grid in the old ctem version.
  !
  real :: usefrac(il2,2) !<
  real :: ctemp1(il2) !<
  !
  !     * local data.
  !
  real, dimension(3) :: c_tmp_time !<
  !
  integer :: monthp1 !<
  integer :: tmestmp1 !<
  integer :: tmestmp2 !<
  integer :: nint !<
  !-----------------------------------------------------------------------------
  !     * we have new and previous land cover we find the land
  !     * cover for the given day which we call curfrac (this is infact
  !     * land cover at the start of the day). plus we also find land
  !     * cover for the end of this day/beginning of next day for use
  !     * the land use change subroutine.
  !
  do k = 1, icc
    do il=il1,il2
      usefrac(il,1)=prefrac(il,k)
      usefrac(il,2)=newfrac(il,k)
    end do
    !
    !       * TIME STAMPS FOR INTERPOLATION USING WARREN'S SUBROUTINE. THESE
    !       * are for the current day
    !
    c_tmp_time(1)=real(lndcvryr2)
    c_tmp_time(2)=real(iday)
    c_tmp_time(3)=gmt
    !
    call ctmintr(usefrac,c_clim_time,2,ctemp1,c_tmp_time,1, &
                     il2,1)
    do il=il1,il2
      curfrac(il,k)=ctemp1(il)
    end do
    !
    !       * time stamps for the next day
    !
    if (iday<365) then
      c_tmp_time(2)=real(iday+1)
    else if (iday==365) then
      c_tmp_time(1)=real(lndcvryr2 + 1)
      c_tmp_time(2)=1.
    end if
    !
    call ctmintr(usefrac,c_clim_time,2,ctemp1,c_tmp_time,1, &
                     il2,1)
    do il=il1,il2
      todfrac(il,k)=ctemp1(il)
    end do
    !
    !       * some glacial cells (tagged with sand equal to -4) may have some
    !       * VEGETATION ACCORDING TO DAVID PRICE'S LAND COVER DATA SETS. FORCE
    !       * the fractional coverage of all pfts equal to zero over glacial cells.
    !
    do i = il1, il2
      if (nint(sandarry(i,1))==-4 .or. &
          soildpth(i)<1.e-05) then
        curfrac(i,k)=0.0
        todfrac(i,k)=0.0
        newfrac(i,k)=0.0
        prefrac(i,k)=0.0
      end if
    end do

  end do
  !
  !     * convert fractional coverage of ctem 9 pfts to fractional
  !     * coverage of class 4 pfts
  !
  do j = 1, ic
    do i = il1, il2
      fcanmx(i,j)=0.0
    end do
  end do
  !
  k1=0
  do j = 1, ic
    if (j==1) then
      k1 = k1 + 1
    else
      k1 = k1 + nol2pfts(j-1)
    end if
    k2 = k1 + nol2pfts(j) - 1
    do m = k1, k2
      do i = il1, il2
        fcanmx(i,j)=fcanmx(i,j)+curfrac(i,m)
      end do
    end do
  end do

  return
end
