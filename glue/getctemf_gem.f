      subroutine getctemf_gem (c_clim_time,lndcvryr1,month,iday,
     &lndcvryr2)

      implicit none
c
c     * output fields.
c      
      real c_clim_time(3,2)
      integer lndcvryr1
c
c     * input variables.
c      
      integer iday           ! compressed time day     (1, 2, 3 ...   364, 365)
      integer month          ! extended time month     (1, 2, 3 ...  12)
      integer lndcvryr2
c
c     * internal.
c
      integer start_days_of_months(12), mid_month_days(12)
      integer monthp1
c
      data start_days_of_months /1,32,60,91,121,152,182,213,244,274,
     &305,335/
      data mid_month_days /15,46,74,105,135,166,196,227,258,288,319,
     +349/
c-----------------------------------------------------------------------------
c     * find the land cover for the current day using values
c     * previously extracted.
c
      lndcvryr1 = lndcvryr2*10000 + month * 100 + iday - 
     &            start_days_of_months(month) + 1 ! for use in writecs
c
c     * at this time i do not have land cover beyond 2100 so the time stamp
c     * used in saving land cover in the cm file in writecs subroutine cannot 
c     * be greater than the last day of 2100.
c
      if(lndcvryr1.gt.21001231) then
        lndcvryr1 = 21001231
      endif
c
      c_clim_time(1,1)=lndcvryr2
      c_clim_time(2,1)=mid_month_days(month)
      c_clim_time(3,1)=0.0
c
      monthp1 = month + 1
      if (monthp1.ne.13)then
        c_clim_time(1,2)=lndcvryr2
        c_clim_time(2,2)=mid_month_days(month+1)
        c_clim_time(3,2)=0.0
      else if( monthp1.eq.13)then
        c_clim_time(1,2)=lndcvryr2+1
        c_clim_time(2,2)=mid_month_days(1)
        c_clim_time(3,2)=0.0
      endif
c
      return
      end
