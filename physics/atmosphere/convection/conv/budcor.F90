!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine budcor(xsrc1,xsrc2,xsnk,xnet,il1,il2,ilg,ntrac)
  !-----------------------------------------------------------------------
  !     * updates chemical source (xsrc) and sink (xsnk) terms diagnosed
  !     * in the convection to correct numerical errors in the diagnosed
  !     * terms. the idea is to correct the terms so that the diagnosed
  !     * sources and sinks are consistent with the expected net
  !     * source/sink (xnet). the correction is achieved by solving
  !     * xnet=fsrc*xsrc-fsnk*xsnk where the factors fsrc and fsnk are
  !     * determined by minimizing f=(1.-fsrc)**2+(1.-fsnk)**2. the
  !     * updated sink/source terms are therefore fsrc*xsrc resp.
  !     * fsnk*xsnk.
  !-----------------------------------------------------------------------
  !
  implicit none
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  !
  real, intent(inout), dimension(ilg,ntrac) :: xsrc1 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntrac) :: xsrc2 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntrac) :: xsnk !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ntrac) :: xnet !< Variable description\f$[units]\f$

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

  real, dimension(ilg,ntrac) :: xsrc
  real, dimension(ilg,ntrac) :: fsrc
  real, dimension(ilg,ntrac) :: fsnk
  real, dimension(ilg,ntrac) :: atmp
  real, parameter :: ysmall = 1.e-30
  !-----------------------------------------------------------------------
  !
  xsrc(il1:il2,:) = xsrc1(il1:il2,:) + xsrc2(il1:il2,:)
  where (xsrc(il1:il2,:) > ysmall)
    atmp(il1:il2,:) = - xsnk(il1:il2,:)/xsrc(il1:il2,:)
    fsnk(il1:il2,:) = (1. + xnet(il1:il2,:) * atmp(il1:il2,:) &
                      /xsrc(il1:il2,:) - atmp(il1:il2,:)) &
                      /(1. + atmp(il1:il2,:) ** 2)
  else where
    where (xsnk(il1:il2,:) > ysmall)
      fsnk(il1:il2,:) = - xnet(il1:il2,:)/xsnk(il1:il2,:)
    else where
      fsnk(il1:il2,:) = 0.
    end where
  end where
  where (xsrc(il1:il2,:) > ysmall)
    fsrc(il1:il2,:) = (xnet(il1:il2,:) &
                      + fsnk(il1:il2,:) * xsnk(il1:il2,:))/xsrc(il1:il2,:)
  else where
    fsrc(il1:il2,:) = 0.
  end where
  xsrc1(il1:il2,:) = xsrc1(il1:il2,:) * fsrc(il1:il2,:)
  xsrc2(il1:il2,:) = xsrc2(il1:il2,:) * fsrc(il1:il2,:)
  xsnk (il1:il2,:) = xsnk (il1:il2,:) * fsnk(il1:il2,:)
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
!! Changes made before git 2018 and git version control can be found \ref budcor_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="budcor_change_log">Changelog for budcor</caption>
!!<!-------------------------------------------------------------------------------------------------------->
!!<tr> <th>Date</th>		<th>User</th>			<th><b>Comments</b></th>	</tr>
!!<!-------------------------------------------------------------------------------------------------------->
!!<tr> <td>Sept. 18/2009</td>   <td>K.von Salzen</td>     	<td> New subroutine. 			    		</td></tr>
!!<!-------------------------------------------------------------------------------------------------------->                               
!!</table>

