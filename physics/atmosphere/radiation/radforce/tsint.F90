!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine tsint(rval,curr_time,times,ts,ld,nin,nt)
  implicit none
  !
  integer, intent(in) :: ld !< leading dim of TS\f$[units]\f$
  integer, intent(in) :: nin !< number of values to interpolate\f$[units]\f$
  integer, intent(in) :: nt !< number of temporal nodes\f$[units]\f$
  real, intent(inout), dimension(nin) :: rval !< space for return values\f$[units]\f$
  real(kind=8), intent(in) :: curr_time !< current time\f$[units]\f$
  real(kind=8), intent(in) , dimension(nt) :: times !< times corresponding to 2nd dim of TS\f$[units]\f$
  real, intent(in), dimension(ld,nt) :: ts !< nodal values\f$[units]\f$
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

  !--- local
  real(kind=8) :: den
  real :: w1
  real :: w2
  integer :: i
  integer :: n1
  integer :: n2
  integer :: nn
  integer, parameter :: verbose = 0
  !=====================================================================
  !--- do some checks
  if (nin <= 0) then
    write(6, * )'tsint: *** warning *** no interpolation done for', &
             ' nin = ',nin
    return
  end if
  if (ld < nin) call xit("tsint", - 1)

  !--- find indicies in times array that bound the current time
  n1 = 0
  n2 = 0
  do i = 1,nt - 1
    if (curr_time >= times(i) .and. curr_time <= times(i + 1)) then
      n1 = i
      n2 = i + 1
      exit
    end if
  end do
  if (n1 == 0 .or. n2 == 0) then
    write(6, * )'tsint: curr_time is out of range. '
    write(6, * )'        curr_time = ',curr_time
    write(6, * )'        times = ',times
    call xit("tsint", - 2)
  end if

  !--- linearly interpolate nin elements to the current time
  den = times(n2) - times(n1)
  if (den == 0.0) then
    write(6, * )'tsint: adjacent nodal values in the times array ', &
             'are identical at nodes ',n1,' and ',n2
    write(6, * )'       times(',n1,') = ',times(n1), &
             '  times(',n2,') = ',times(n2)
    call xit("tsint", - 3)
  end if
  w2 = (curr_time - times(n1))/den
  w1 = 1.0 - w2
  do i = 1,nin
    rval(i) = w1 * ts(i,n1) + w2 * ts(i,n2)
  end do
  if (verbose > 0) then
    nn = min(5,nin)
    write(6,'(a,i6,a,1pe16.8,a)')'node ',n1,' :: time ', &
                                  times(n1),' :: '
    write(6,'(1p6e16.8)')ts(1:nn,n1)
    write(6,'(a,1pe16.8,a)')'   int val :: time ',curr_time,' :: '
    write(6,'(1p6e16.8)')rval(1:nn)
    write(6,'(a,i6,a,1pe16.8,a)')'node ',n2,' :: time ', &
                                  times(n2),' :: '
    write(6,'(1p6e16.8)')ts(1:nn,n2)
    write(6, * )'===================================================='
  end if

  return
  !-----------------------------------------------------------------------
end subroutine tsint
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
!! Changes made before git 2018 and git version control can be found \ref tsint_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="tsint_change_log">Changelog for tsint</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Mar. 24,2004</td>		<td>L.  Solheim</td>			<td>Interpolate an array from a time series of arrays.							</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
