!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

C
C     * NOV 04/2015 - M. Lazare.    New version for CanESM4.3:
C     *                             - Add "a_fcol" and "a_rivo".
C     * JUL 14/2013 - M.LAZARE/     Previous version taginfo_h4 for 
C     *                             gcm17 and gcm18:
C     *               V.ARORA.      - Add "paic" and "slaic" tags for
C     *                               CTEM coupling to new CLASS_v3.6.
C     * APR 26/2010 - M.LAZARE.     Previous version taginfo_h3 for
C     *                             gcm15i and gcm16:
C     *                             - Add tags for CTEM.
C     * NOV 10/2005 - D.ROBITAILLE. Previous version taginfo_h2 up to gcm15h.
C     *                             correct bug for nx_d (=8 instead of =10).
C     * FEB 10/2005 - D.ROBITAILLE/ removed ocean quantitities
C     *               M.LAZARE      and use gcmparm values to define
C     *                             nx_a and ny_a instead of hard-coding.
C     * NOV 14/2003 - D.ROBITAILLE. previous and original version. 

C     Define information table for variables exchanged via MPI.

      INTEGER, PARAMETER ::
     1      nx_a=lonsl+1,  ny_a=nlat,  nwds_a = nx_a*ny_a,
     2      nx_l=80,       ny_l=1,     nwds_l = nx_l*ny_l,
     3      nx_d=8,        ny_d=1,     nwds_d = nx_d*ny_d

      INTEGER, PARAMETER, DIMENSION(3) ::
     1  a_data = (/ 100, 100, nwds_a /),
     2  a_obeg = (/ 101, 101, nwds_a /),
     3  a_gc   = (/ 102, 102, nwds_a /),
     4  a_ogt  = (/ 103, 103, nwds_a /),
     5  a_sic  = (/ 104, 104, nwds_a /),
     6  a_oufs = (/ 105, 105, nwds_a /),
     7  a_ovfs = (/ 106, 106, nwds_a /),
     8  a_obwg = (/ 107, 107, nwds_a /),
     9  a_sno  = (/ 108, 108, nwds_a /),
     A  a_res  = (/ 109, 109, nwds_a /),
     B  a_uoc  = (/ 110, 110, nwds_a /),
     C  a_voc  = (/ 111, 111, nwds_a /),
     D  a_uice = (/ 112, 112, nwds_a /),
     E  a_vice = (/ 113, 113, nwds_a /),
     F  a_gtx  = (/ 114, 114, nwds_a /),
     G  a_sltx = (/ 115, 115, nwds_a /),
     H  a_hadp = (/ 116, 116, nwds_a /),
     I  a_madp = (/ 117, 117, nwds_a /),
     J  a_ygwo = (/ 118, 118, nwds_a /),
     K  a_ygws = (/ 119, 119, nwds_a /),
     L  a_yswo = (/ 120, 120, nwds_a /),
     M  a_ysws = (/ 121, 121, nwds_a /),
     N  a_yswi = (/ 122, 122, nwds_a /),
     O  a_ydep = (/ 123, 123, nwds_a /),
     P  a_rofo = (/ 124, 124, nwds_a /),
     Q  a_sicn = (/ 125, 125, nwds_a /),
     R  a_obei   = (/ 126, 126, nwds_a /),
     S  a_ofsg   = (/ 127, 127, nwds_a /),
     T  a_pmsl   = (/ 128, 128, nwds_a /),
     U  a_swmx   = (/ 129, 129, nwds_a /),
     V  a_xsrf   = (/ 130, 130, nwds_a /),
     W  a_xsfx   = (/ 131, 131, nwds_a /),
     X  a_tbar   = (/ 132, 132, nwds_a /),
     Y  a_fsnow  = (/ 133, 133, nwds_a /),
     Z  a_tcano  = (/ 134, 134, nwds_a /),
     +  a_tcans  = (/ 135, 135, nwds_a /),
     +  a_tbarc  = (/ 136, 136, nwds_a /),
     +  a_tbarcs = (/ 137, 137, nwds_a /),
     +  a_tbarg  = (/ 138, 138, nwds_a /),
     +  a_tbargs = (/ 139, 139, nwds_a /),
     +  a_thliqc = (/ 140, 140, nwds_a /),
     +  a_thliqg = (/ 141, 141, nwds_a /),
     +  a_ancs   = (/ 142, 142, nwds_a /),
     +  a_ancg   = (/ 143, 143, nwds_a /),
     +  a_rmlcs  = (/ 144, 144, nwds_a /),
     +  a_rmlcg  = (/ 145, 145, nwds_a /),
     +  a_fcanm  = (/ 146, 146, nwds_a /),
     +  a_zoln   = (/ 147, 147, nwds_a /),
     +  a_ail    = (/ 148, 148, nwds_a /),
     +  a_cmasv  = (/ 149, 149, nwds_a /),
     +  a_alvis  = (/ 150, 150, nwds_a /),
     +  a_alnir  = (/ 151, 151, nwds_a /),
     +  a_curf   = (/ 152, 152, nwds_a /),
     +  a_ailc   = (/ 153, 153, nwds_a /),
     +  a_slai   = (/ 154, 154, nwds_a /),
     +  a_rmat   = (/ 155, 155, nwds_a /),
     +  a_rmatct = (/ 156, 156, nwds_a /),
     +  a_ta     = (/ 157, 157, nwds_a /),
     +  a_thicec = (/ 158, 158, nwds_a /),
     +  a_naod   = (/ 159, 159, nwds_a /),
     +  a_paic   = (/ 160, 160, nwds_a /),
     +  a_slaic  = (/ 161, 161, nwds_a /),
     +  a_fcol   = (/ 162, 162, nwds_a /),
     +  a_rivo   = (/ 163, 163, nwds_a /)

       INTEGER, PARAMETER, DIMENSION(3) ::
     1  l_labl = (/ 800, 800, nwds_l /),
     2  d_data = (/ 900, 900, nwds_d /),
     3  d_msg  = (/ 900, 900, nwds_d /)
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
