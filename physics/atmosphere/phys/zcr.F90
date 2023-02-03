!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
function zcr(q1,imod)
  !
  !     * called by statcld5.
  !
  !     * ratio of moments of cloud liquid water content. the ratio
  !     * <qlwc**coeff>/<qlwc>**coeff is calculated by integrating
  !     * over a gaussian distribution using the statistical cloud
  !     * scheme by mellor (1977). for imod=0 -> coeff=2.47 and
  !     * for imod=1 -> coeff=3.
  !
  implicit none
  integer, intent(inout) :: imod
  integer :: ind
  real, intent(inout) :: q1
  real :: q1v
  real :: wgt
  !
  real :: zcr
  real, parameter :: q1min = - 2.
  real, parameter :: q1max = 2.
  integer, parameter :: inum = 61
  real, parameter :: q1delt = (q1max - q1min)/real(inum - 1)
  real, dimension(inum,2) :: zcrrr
  data zcrrr / &
!==================================================================
! physical (adjustable) parameters
!
! define and document here any adjustable parameters.
! this should be variable described using the doxygen format above as
! well as a description of its minimum/default/maximum.
!
! here is an example,
!
! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
!           !! It is compute differently when using bulk or PAM aerosols.
!           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
!==================================================================
!     imod=0
               708.636,  560.461,  445.761,  356.524,  286.721, &
               231.848,  188.502,  154.094,  126.637,  104.629, &
                86.902,   72.556,   60.895,   51.368,   43.552, &
                37.112,   31.781,   27.350,   23.650,   20.549, &
                17.939,   15.733,   13.862,   12.269,   10.908, &
                 9.739,    8.733,    7.864,    7.111,    6.456, &
                 5.885,    5.385,    4.946,    4.559,    4.218, &
                 3.916,    3.649,    3.410,    3.198,    3.008, &
                 2.838,    2.685,    2.548,    2.424,    2.312, &
                 2.211,    2.119,    2.036,    1.961,    1.892, &
                 1.829,    1.772,    1.720,    1.672,    1.628, &
                 1.588,    1.551,    1.517,    1.485,    1.457, &
                 1.430, &
!     imod=1
              8889.942, 6454.475, 4721.926, 3480.747, 2584.975, &
              1934.007, 1457.707, 1106.815,  846.462,  652.041, &
               505.868,  395.250,  311.001,  246.407,  196.574, &
               157.888,  127.668,  103.925,   85.150,   70.220, &
                58.278,   48.672,   40.903,   34.586,   29.420, &
                25.173,   21.665,   18.752,   16.322,   14.284, &
                12.568,   11.117,    9.883,    8.830,    7.928, &
                 7.152,    6.482,    5.900,    5.395,    4.953, &
                 4.567,    4.227,    3.927,    3.662,    3.427, &
                 3.218,    3.032,    2.866,    2.716,    2.582, &
                 2.462,    2.353,    2.254,    2.165,    2.084, &
                 2.011,    1.944,    1.883,    1.827,    1.776, &
                 1.729 /
  !
  if (q1 <= q1min) then
    zcr = zcrrr(1,imod + 1)
  else if (q1 >= q1max) then
    zcr = zcrrr(inum,imod + 1)
  else
    q1v = (q1 - q1min)/q1delt + 1.
    ind = int(q1v)
    wgt = q1v - real(ind)
    zcr = wgt * zcrrr(ind + 1,imod + 1) + (1. - wgt) * zcrrr(ind,imod + 1)
  end if
  !
end function zcr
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
!!
!! Changes made before git 2018 and git version control can be found \ref zcr_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="zcr_change_log">Changelog for zcr</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 25/2018</td>		<td>S. Kharin <br> K. Von Salzen</td>	<td>Adjusted code so it handles case of q1=q1min or q1=q1max						</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 26/2013</td>		<td>K. Von Salzen</td>			<td>Initial commit											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
