!> \file radlabt.F90
!>\brief Create levels for radiative transfer wavelentgh intervals
!!
!! @author Mike Lazare
!
subroutine radlabt(lsw,llw,lswt,llwt,nbs,nbl,im)

  !
  ! Defines level index values for solar and longwave radiation.
  !

  implicit none

  integer, intent(in) :: nbs   !< Number of solar wavelength intervals \f$[1]\f$
  integer, intent(in) :: nbl   !< Number of thermal wavelength intervals \f$[1]\f$
  integer, intent(in) :: im !< Number of surface tiles \f$[1]\f$
  integer :: l
  integer :: m
  integer :: msw
  integer :: mlw

  integer, intent(inout), dimension(nbs) :: lsw !< Levels for solar (wavelength intervals and surface tiles) \f$[1]\f$
  integer, intent(inout), dimension(nbl) :: llw !< Levels for thermal (wavelength intervals and surface tiles) \f$[1]\f$
  integer, intent(inout) :: lswt(im * nbs) !< Levels for solar (wavelength intervals and surface tiles) \f$[1]\f$
  integer, intent(inout) :: llwt(im * nbl) !< Levels for thermal (wavelength intervals and surface tiles) \f$[1]\f$
  !==================================================================
  !      Defines level index values for solar and longwave radiation      
  !==================================================================
  !-----------------------------------------------------------------------
  !     * non-tiled usual input/output.
  !
  do l = 1,nbs
    lsw(l) = l
  end do ! loop 10

  do l = 1,nbl
    llw(l) = l
  end do ! loop 20
  !
  !     * tiled input/output.
  !
  if (im == 1) then
    do l = 1,nbs
      lswt(l) = l
    end do ! loop 100

    do l = 1,nbl
      llwt(l) = l
    end do ! loop 200

  else

    msw = 0
    do l = 1,nbs
      do m = 1,im
        msw      = msw + 1
        lswt(msw) = 1000 * l + m
      end do
    end do ! loop 300
    !
    mlw = 0
    do l = 1,nbl
      do m = 1,im
        mlw      = mlw + 1
        llwt(mlw) = 1000 * l + m
      end do
    end do ! loop 400

  end if

  return
end
!> \file
!> Compute levels for the solar and thermal wavelength intervals that can be used
!! with output.  Also create levels that account for surface tiling as well.
!!
!! Changes made before git 2018 and git version control can be found \ref radlabt_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="radlabt_change_log">Changelog for radlabt</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 26/14</td>		<td>M. Lazare</td>			<td>New routine for gcm18. 										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
