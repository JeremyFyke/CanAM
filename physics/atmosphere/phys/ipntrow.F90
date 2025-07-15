!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine ipntrow (ifld,name,loc,nlev,loff,ilg,il1,il2,jlat)
  !
  !     * prints out row values (between il1 and il2) of integer :: array
  !     * ifld, for each of nlev levels at "JLAT" latitude row inside
  !     * routine.
  !     *
  !     *      ifld = integer :: array to be printed out.
  !     *      name = name of array to be included in printout,
  !     *             i.e. "TH" for throw.
  !     *      loc  = location where printout is occurring, i.e.
  !     *             "AFTER VRTDFS".
  !     *             being displayed.
  !     *      nlev = number of levels for variable.
  !     *      loff = number of levels (including moon layer) before
  !     *             variable has values, i.e. loff=msg+1 for estg,
  !     *             loff=0 for throw, loff=1 for urow. for single-
  !     *             level fields, some level indicator (i.e. could be
  !     *             done in a vertical level loop).
  !     *             moon layer referenced to as level "0" in printout.
  !     *      ilg  = number of equally-spaced longitudes to be printed out.
  !     *      il1  = starting longitude number for printout.
  !     *      il2  = finishing longitude number for printout.
  !     *      jlat = current latitude row for printout.
  !
  implicit none
  integer, intent(inout) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(inout) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(inout) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(inout) :: jlat
  integer, intent(inout) :: loff
  integer, intent(inout) :: nlev
  integer, intent(in), dimension(ilg,nlev) :: ifld !< Variable description\f$[units]\f$

  integer :: il
  integer :: l
  integer :: lind
  character(len=14), intent(inout) :: loc          !< Variable description\f$[units]\f$
  character(len=7), intent(inout) :: name          !< Variable description\f$[units]\f$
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
  !-----------------------------------------------------------------------
  !
  !     * distinguish between single-level and multi-level fields.
  !
  if (nlev == 1) then
    write(6,6100) loc,loff,name,jlat,(ifld(il,1),il = il1,il2)
6100 format ('0',a14,', LEVEL',i3,' FOR VARIABLE ', &
                a7,' AT LATITUDE ROW',i3,' :',/,(10(1x,i12)))
  else
    lind = loff - 1
    write(6,6200)
6200 format ('1')
    do l = 1,nlev
      write(6,6300) loc,l + lind,name,jlat,(ifld(il,l),il = il1,il2)
6300  format ('0',a14,', LEVEL',i3,' FOR VARIABLE ', &
                a7,' AT LATITUDE ROW',i3,' :',/,(10(1x,i12)))
    end do ! loop 200
  end if
  !
  return
end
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
!! Changes made before git 2018 and git version control can be found \ref ipntrow_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="ipntrow_change_log">Changelog for ipntrow</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 03/1990</td>		<td>M.Lazare.</td>			<td>Like "prntrow", except for integers.								</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
