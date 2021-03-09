!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

!
!     * nov 04/2015 - m. lazare.    new version for canesm4.3:
!     *                             - add "a_fcol" and "a_rivo".
!     * jul 14/2013 - m.lazare/     previous version taginfo_h4 for
!     *                             gcm17 and gcm18:
!     *               v.arora.      - add "paic" and "slaic" tags for
!     *                               ctem coupling to new class_v3.6.
!     * apr 26/2010 - m.lazare.     previous version taginfo_h3 for
!     *                             gcm15i and gcm16:
!     *                             - add tags for ctem.
!     * nov 10/2005 - d.robitaille. previous version taginfo_h2 up to gcm15h.
!     *                             correct bug for nx_d (=8 instead of =10).
!     * feb 10/2005 - d.robitaille/ removed ocean quantitities
!     *               m.lazare      and use gcmparm values to define
!     *                             nx_a and ny_a instead of hard-coding.
!     * nov 14/2003 - d.robitaille. previous and original version.

!     define information table for variables exchanged via mpi.

integer, parameter :: nx_a=lonsl+1 !<
integer, parameter :: ny_a=nlat !<
integer, parameter :: nwds_a = nx_a*ny_a !<
integer, parameter :: nx_l=80 !<
integer, parameter :: ny_l=1 !<
integer, parameter :: nwds_l = nx_l*ny_l !<
integer, parameter :: nx_d=8 !<
integer, parameter :: ny_d=1 !<
integer, parameter :: nwds_d = nx_d*ny_d !<

integer, parameter, dimension(3) :: a_data = (/ 100, 100, nwds_a /) !<
integer, parameter, dimension(3) :: a_obeg = (/ 101, 101, nwds_a /) !<
integer, parameter, dimension(3) :: a_gc   = (/ 102, 102, nwds_a /) !<
integer, parameter, dimension(3) :: a_ogt  = (/ 103, 103, nwds_a /) !<
integer, parameter, dimension(3) :: a_sic  = (/ 104, 104, nwds_a /) !<
integer, parameter, dimension(3) :: a_oufs = (/ 105, 105, nwds_a /) !<
integer, parameter, dimension(3) :: a_ovfs = (/ 106, 106, nwds_a /) !<
integer, parameter, dimension(3) :: a_obwg = (/ 107, 107, nwds_a /) !<
integer, parameter, dimension(3) :: a_sno  = (/ 108, 108, nwds_a /) !<
integer, parameter, dimension(3) :: a_res  = (/ 109, 109, nwds_a /) !<
integer, parameter, dimension(3) :: a_uoc  = (/ 110, 110, nwds_a /) !<
integer, parameter, dimension(3) :: a_voc  = (/ 111, 111, nwds_a /) !<
integer, parameter, dimension(3) :: a_uice = (/ 112, 112, nwds_a /) !<
integer, parameter, dimension(3) :: a_vice = (/ 113, 113, nwds_a /) !<
integer, parameter, dimension(3) :: a_gtx  = (/ 114, 114, nwds_a /) !<
integer, parameter, dimension(3) :: a_sltx = (/ 115, 115, nwds_a /) !<
integer, parameter, dimension(3) :: a_hadp = (/ 116, 116, nwds_a /) !<
integer, parameter, dimension(3) :: a_madp = (/ 117, 117, nwds_a /) !<
integer, parameter, dimension(3) :: a_ygwo = (/ 118, 118, nwds_a /) !<
integer, parameter, dimension(3) :: a_ygws = (/ 119, 119, nwds_a /) !<
integer, parameter, dimension(3) :: a_yswo = (/ 120, 120, nwds_a /) !<
integer, parameter, dimension(3) :: a_ysws = (/ 121, 121, nwds_a /) !<
integer, parameter, dimension(3) :: a_yswi = (/ 122, 122, nwds_a /) !<
integer, parameter, dimension(3) :: a_ydep = (/ 123, 123, nwds_a /) !<
integer, parameter, dimension(3) :: a_rofo = (/ 124, 124, nwds_a /) !<
integer, parameter, dimension(3) :: a_sicn = (/ 125, 125, nwds_a /) !<
integer, parameter, dimension(3) :: a_obei   = (/ 126, 126, nwds_a /) !<
integer, parameter, dimension(3) :: a_ofsg   = (/ 127, 127, nwds_a /) !<
integer, parameter, dimension(3) :: a_pmsl   = (/ 128, 128, nwds_a /) !<
integer, parameter, dimension(3) :: a_swmx   = (/ 129, 129, nwds_a /) !<
integer, parameter, dimension(3) :: a_xsrf   = (/ 130, 130, nwds_a /) !<
integer, parameter, dimension(3) :: a_xsfx   = (/ 131, 131, nwds_a /) !<
integer, parameter, dimension(3) :: a_tbar   = (/ 132, 132, nwds_a /) !<
integer, parameter, dimension(3) :: a_fsnow  = (/ 133, 133, nwds_a /) !<
integer, parameter, dimension(3) :: a_tcano  = (/ 134, 134, nwds_a /) !<
integer, parameter, dimension(3) :: a_tcans  = (/ 135, 135, nwds_a /) !<
integer, parameter, dimension(3) :: a_tbarc  = (/ 136, 136, nwds_a /) !<
integer, parameter, dimension(3) :: a_tbarcs = (/ 137, 137, nwds_a /) !<
integer, parameter, dimension(3) :: a_tbarg  = (/ 138, 138, nwds_a /) !<
integer, parameter, dimension(3) :: a_tbargs = (/ 139, 139, nwds_a /) !<
integer, parameter, dimension(3) :: a_thliqc = (/ 140, 140, nwds_a /) !<
integer, parameter, dimension(3) :: a_thliqg = (/ 141, 141, nwds_a /) !<
integer, parameter, dimension(3) :: a_ancs   = (/ 142, 142, nwds_a /) !<
integer, parameter, dimension(3) :: a_ancg   = (/ 143, 143, nwds_a /) !<
integer, parameter, dimension(3) :: a_rmlcs  = (/ 144, 144, nwds_a /) !<
integer, parameter, dimension(3) :: a_rmlcg  = (/ 145, 145, nwds_a /) !<
integer, parameter, dimension(3) :: a_fcanm  = (/ 146, 146, nwds_a /) !<
integer, parameter, dimension(3) :: a_zoln   = (/ 147, 147, nwds_a /) !<
integer, parameter, dimension(3) :: a_ail    = (/ 148, 148, nwds_a /) !<
integer, parameter, dimension(3) :: a_cmasv  = (/ 149, 149, nwds_a /) !<
integer, parameter, dimension(3) :: a_alvis  = (/ 150, 150, nwds_a /) !<
integer, parameter, dimension(3) :: a_alnir  = (/ 151, 151, nwds_a /) !<
integer, parameter, dimension(3) :: a_curf   = (/ 152, 152, nwds_a /) !<
integer, parameter, dimension(3) :: a_ailc   = (/ 153, 153, nwds_a /) !<
integer, parameter, dimension(3) :: a_slai   = (/ 154, 154, nwds_a /) !<
integer, parameter, dimension(3) :: a_rmat   = (/ 155, 155, nwds_a /) !<
integer, parameter, dimension(3) :: a_rmatct = (/ 156, 156, nwds_a /) !<
integer, parameter, dimension(3) :: a_ta     = (/ 157, 157, nwds_a /) !<
integer, parameter, dimension(3) :: a_thicec = (/ 158, 158, nwds_a /) !<
integer, parameter, dimension(3) :: a_naod   = (/ 159, 159, nwds_a /) !<
integer, parameter, dimension(3) :: a_paic   = (/ 160, 160, nwds_a /) !<
integer, parameter, dimension(3) :: a_slaic  = (/ 161, 161, nwds_a /) !<
integer, parameter, dimension(3) :: a_fcol   = (/ 162, 162, nwds_a /) !<
integer, parameter, dimension(3) :: a_rivo   = (/ 163, 163, nwds_a /) !<

integer, parameter, dimension(3) :: l_labl = (/ 800, 800, nwds_l /) !<
integer, parameter, dimension(3) :: d_data = (/ 900, 900, nwds_d /) !<
integer, parameter, dimension(3) :: d_msg  = (/ 900, 900, nwds_d /) !<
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
