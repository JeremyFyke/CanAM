!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine cloud_props_3d(reliq,reice,cldliq, & ! output
                          cldice,liq_nc, &
                          clw_sub, cic_sub, rel_sub, & ! input
                          rei_sub, cdd, &
                          cldwatmin,ilg,il1,il2,ilev,klev,nxloc)

  ! this subroutine computes the 3d effective radius for liquid and ice as
  ! well as the particle number concentrations.

  implicit none

  real, intent(in)                            :: cldwatmin   !< Minimum threshold for cloud water content \f$[kg/kg]\f$
  integer, intent(in)                         :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in)                         :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)                         :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)                         :: ilev   !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in)                         :: klev   !< Number of vertical levels in the Physics driver \f$[unitless]\f$
  integer, intent(in)                         :: nxloc   !< Number of cloud subcolumns in an atmospheric column \f$[unitless]\f$

  !
  ! input data
  !

  real, intent(in), dimension(ilg,ilev,nxloc) :: clw_sub !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,nxloc) :: cic_sub !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,nxloc) :: rel_sub !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,nxloc) :: rei_sub !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg,ilev)       :: cdd !< Variable description\f$[units]\f$

  !
  ! output data
  !

  real, intent(out), dimension(ilg,klev) :: reliq !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,klev) :: reice !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,klev) :: cldliq !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,klev) :: cldice !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,klev) :: liq_nc !< Variable description\f$[units]\f$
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



  !
  ! local data
  !

  integer :: il
  integer :: l
  integer :: icol
  real    :: cwt
  real    :: r_nxloc

  !
  ! units
  !

  r_nxloc = 1.0/real(nxloc)

  ! initialize fields

  do l = 1, ilev
    do il = il1, il2
      reliq(il,l)  = 0.0
      reice(il,l)  = 0.0
      cldliq(il,l) = 0.0
      cldice(il,l) = 0.0
      liq_nc(il,l) = 0.0
    end do ! il
  end do ! l

  ! loop over the subcolumn and assign to each gridbox a phase of
  ! liquid or ice based on the mass of water in a particular phase.
  ! once phase is decided accumulate physical properties.

  do icol = 1, nxloc
    do l = 1,ilev
      do il = il1, il2
        cwt = clw_sub(il,l,icol) + cic_sub(il,l,icol)
        if (cwt > cldwatmin) then
          if ((cic_sub(il,l,icol) <= 0.0) .or. &
              (clw_sub(il,l,icol) >= cic_sub(il,l,icol))) then ! liquid
            reliq(il,l)  = reliq(il,l) + rel_sub(il,l,icol)
            liq_nc(il,l) = liq_nc(il,l) + cdd(il,l)
            cldliq(il,l) = cldliq(il,l) + 1.0
          else if ((clw_sub(il,l,icol) <= 0.0) .or. &
                                          (cic_sub(il,l,icol) > clw_sub(il,l,icol))) then ! ice
            reice(il,l)  = reice(il,l) + rei_sub(il,l,icol)
            cldice(il,l) = cldice(il,l) + 1.0
          end if
        end if
      end do ! il
    end do ! l
  end do ! icol

  ! compute the appropriate means (radius is cloud-mean, cloud-fraction is grid-mean)

  do l = 1, ilev
    do il = il1, il2
      if (cldliq(il,l) > 0.0) then
        reliq(il,l)  = reliq(il,l)/cldliq(il,l)
        liq_nc(il,l) = liq_nc(il,l)/cldliq(il,l)
        cldliq(il,l) = cldliq(il,l) * r_nxloc
      else
        reliq(il,l)  = 0.0
        liq_nc(il,l) = 0.0
        cldliq(il,l) = 0.0
      end if
      if (cldice(il,l) > 0.0) then
        reice(il,l)  = reice(il,l)/cldice(il,l)
        cldice(il,l) = cldice(il,l) * r_nxloc
      else
        reice(il,l)  = 0.0
        cldice(il,l) = 0.0
      end if
    end do ! il
  end do ! l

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
!! Changes made before git 2018 and git version control can be found \ref cloud_props_3d_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="cloud_props_3d_change_log">Changelog for cloud_props_3d</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>June. 02, 2013</td>		<td>J. Cole</td>			<td>Initial commit.											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
