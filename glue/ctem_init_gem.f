      subroutine ctem_init_gem(c_clim_time,lndcvryr2,
     1                         month,iyear,iday,
     2                         lndcvrmod,lndcvr_offset)
c
      implicit none
c
c     * output fields:
c
      real c_clim_time(3,2)
      integer lndcvryr2
c
c     * input variables.
c
      integer month          ! extended time month     (1, 2, 3 ...  12)      
      integer iyear          ! compressed time year    (... -2, -1, 0, 1, 2 ....)
      integer iday           ! compressed time day     (1, 2, 3 ...   364, 365)
c
      integer lndcvrmod,lndcvr_offset
c
c     * internal.
c      
      integer day1,day2,i
      integer monthl1,monthl2
      integer mid_month_days(12)      
c
c      data mid_month_days /15,46,74,105,135,166,196,227,258,288,319,
c     +349/
      data mid_month_days /16,46,75,106,136,167,197,228,259,289,320,350/
c-----------------------------------------------------------------------------
      if(lndcvrmod.eq.12345)then
         lndcvryr2 = iyear + lndcvr_offset ! year for which we want to get the land cover
         
         monthl1=0
         monthl2=0
         do i=1,12
         if(mid_month_days(i).gt.iday) then
                 monthl2=i
                 monthl1=i-1
                 goto 5
         endif
         enddo
5        continue
         if(monthl2.eq.0) then
                 monthl1=12
                 monthl2=1
                 c_clim_time(1,1)=real(lndcvryr2)
                 c_clim_time(2,1)=real(mid_month_days(monthl1))
                 c_clim_time(3,1)=0.0
                 c_clim_time(1,2)=real(lndcvryr2+1)
                 c_clim_time(2,2)=real(mid_month_days(monthl2))
                 c_clim_time(3,2)=0.0
         else if(monthl2.eq.1) then
           monthl1=12
           c_clim_time(1,1)=real(lndcvryr2-1)
           c_clim_time(2,1)=real(mid_month_days(monthl1))
           c_clim_time(3,1)=0.0
           c_clim_time(1,2)=real(lndcvryr2)
           c_clim_time(2,2)=real(mid_month_days(monthl2))
           c_clim_time(3,2)=0.0
         else
           c_clim_time(1,1)=real(lndcvryr2)
           c_clim_time(2,1)=real(mid_month_days(monthl1))
           c_clim_time(3,1)=0.0
           c_clim_time(1,2)=real(lndcvryr2)
           c_clim_time(2,2)=real(mid_month_days(monthl2))
           c_clim_time(3,2)=0.
         endif 

c
      else
c
c        *  get land cover for the particular year, lndcvrmod. since land
c        *  cover data are at monthly resolution we get the values for the
c        *  1st of july for this year
c
         lndcvryr2 = lndcvrmod 
c
c        * however, for interpolation using warren's subroutine i do need 
c        * c_clim_time so lets set them as the start and end of the given
c        * year
c          
         c_clim_time(1,1)=real(lndcvryr2)
         c_clim_time(2,1)=1.0
         c_clim_time(3,1)=0.0
c
         c_clim_time(1,2)=real(lndcvryr2+1)
         c_clim_time(2,2)=1.0
         c_clim_time(3,2)=0.0

      endif

      return
      end
