      subroutine ctm2sec(cyear,cday,csec,sec)

c     * Jan 19, 2021  - S.Kharin - promote sec to real*8
c     * Sep 27, 2002  - W.G. Lee
c
c     * ctm2etm converts compact time (cyear,cday,csec) to
c     * total number of seconds (sec).                            
c
c     * If input values are non-integer, subroutine aborts.
c
c     ------------------------------------------------------------------

      implicit none 
  
      integer  m

      real     cyear, cday, csec
      real*8   sec
 
      call timeck(cyear,cday,csec,1)

      sec = csec + (cday-1.0)*86400 + (cyear-1.0)*365.0*86400.0
      write(6,*)'csec,cday,cyear,sec=',csec,cday,cyear,sec

      return
      end  
