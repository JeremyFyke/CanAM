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

      sec = real(csec,kind=8) +
     &     (real(cday,kind=8)-1.+(real(cyear,kind=8)-1.)*365.)*86400.

      return
      end  
