!> \file
!>\brief Compute cloud optical properties at thermal wavelengths
!!
!! @author Jiangnan Li
!
subroutine lw_cld_props3(tauci, omci, gci, f2, & ! output
                         cld, wclw, wcli, radeqvw, radeqvi, & ! input
                         cut, il1, il2, ilg, lay, ib)         ! control

  use datcldop4, only :  awl => awl_2str, bwl => bwl_2str, cwl => cwl_2str, &
                         ail, bil, cil
  implicit none
  !
  !     * output data.
  !
  real, intent(out) , dimension(ilg,lay) :: tauci !< Cloud optical depth \f$[1]\f$
  real, intent(out) , dimension(ilg,lay) :: omci !< Cloud single scattering albedo \f$[1]\f$
  real, intent(out) , dimension(ilg,lay) :: gci !< Cloud asymmetry factor \f$[1]\f$
  real, intent(out) , dimension(ilg,lay) :: f2 !< Delta-Edington scaling factor, GCI\f$^2\f$ \f$[1]\f$
  !
  !     * input data.
  !
  real, intent(in) , dimension(ilg,lay) :: cld !< Input cloud fraction \f$[1]\f
  real, intent(in) , dimension(ilg,lay) :: wclw !< Cloud liquid water path \f$[gram/m^2]\f$
  real, intent(in) , dimension(ilg,lay) :: wcli !< Cloud ice water path \f$[gram/m^2]\f$
  real, intent(in) , dimension(ilg,lay) :: radeqvw !< Liquid cloud effective radius \f$[um]\f$
  real, intent(in) , dimension(ilg,lay) :: radeqvi !< Ice cloud effective radius \f$[um]\f$

  real, intent(in) :: cut !< Minimum threshold for input cloud to be considered for radaitive transfer \f$[1]\f$

  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: lay   !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: ib !< Longwave band number \f$[1]\f$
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
  !     * local data (scalar)
  real, parameter :: uu3 = 1.1036383  !< Factor for perturbation method in longwave radiative transfer solution \f$[1]\f$
  !
  real  :: rew1
  real  :: rew2
  real  :: rew3
  real  :: dg
  real  :: dg2
  real  :: dg3
  real  :: taulw
  real  :: omlw
  real  :: glw
  real  :: tauli
  real  :: omli
  real  :: gli
  real  :: taucl
  real  :: omcl
  real  :: gcl
  real  :: y1
  real  :: y2
  real  :: absli
  integer :: i
  integer :: k
  !
  !----------------------------------------------------------------------
  !     cloud radiative properties for radiation.
  !     taucs, omcs, gcs (taucl, omcl, gcl): optical depth, single
  !     scattering albedo, asymmetry factor for solar (infrared).
  !     radeqvw: effective radius(in micrometer) for water cloud
  !     radeqvi: effective radius(in micrometer) for ice cloud
  !     dg: geometry length for ice cloud
  !     wcdw (wcdi): liquid water (ice) content (in gram / m^3)
  !     wclw (wcli): liquid water (ice) path length (in gram / m^2)
  !     ccld: cloud fraction
  !     parameterization for water cloud:
  !     dobbie, etc. 1999, jgr, 104, 2067-2079
  !     lindner, t. h. and j. li., 2000, j. clim., 13, 1797-1805.
  !     parameterization for ice cloud:
  !     ice cloud optical property based on yang et al. (2012) jas
  !     and a serirs papers by group of u a &m and u wisconsin
  !     dg is the effective diameter

  !----------------------------------------------------------------------
  !
  do k = 1, lay
    do i = il1, il2
      if (cld(i,k) <= cut) then
        tauci(i,k) =  0.0
        omci(i,k)  =  0.0
        gci(i,k)   =  0.0
        f2(i,k)    =  0.0
      else
        rew1 = radeqvw(i,k)
        rew2 = rew1 * rew1
        rew3 = rew2 * rew1
        dg   = 2.0 * min (max (radeqvi(i,k), 5.0), 60.0)
        dg2  = dg  * dg
        dg3  = dg2 * dg
        !
        taulw =  wclw(i,k) * (awl(1,ib) + awl(2,ib) * rew1 + &
                awl(3,ib) / rew1 + awl(4,ib) / rew2  + &
                awl(5,ib) / rew3)
        omlw  =  1.0 - (bwl(1,ib) + bwl(2,ib) / rew1 + &
                bwl(3,ib) * rew1 + bwl(4,ib) * rew2)
        glw   =  cwl(1,ib) + cwl(2,ib) / rew1 + &
                cwl(3,ib) * rew1 + cwl(4,ib) * rew2
        !
        !----------------------------------------------------------------------
        !     since in yang, it is a param for absorptance depth
        !----------------------------------------------------------------------
        !
        absli =  ail(1,ib) + ail(2,ib) / dg + ail(3,ib) / dg2
        omli  =  1.0 - (bil(1,ib) + bil(2,ib) * dg + &
                bil(3,ib) * dg2 + bil(4,ib) * dg3)
        tauli =  wcli(i,k) * (absli / (1.0 - omli))
        gli   =  cil(1,ib,1) + cil(2,ib,1) * dg + cil(3,ib,1) * dg2 + &
                cil(4,ib,1) * dg3
        !
        taucl    =  taulw + tauli
        if (taucl > 0.) then
          y1    =  omlw * taulw
          y2    =  omli * tauli
          omcl  = (y1 + y2) / taucl
          gcl   = (glw * y1 + gli * y2) / (y1 + y2)
        else
          omcl =  0.
          gcl  =  0.
        end if
        !
        tauci(i,k) =  taucl
        omci(i,k)  =  omcl * tauci(i,k)
        f2(i,k)    =  gcl * gcl
        gci(i,k)   = (gcl - f2(i,k)) / (1.0 - f2(i,k))
        gci(i,k)   =  - 0.5 * (1.0 - uu3 * gci(i,k))
      end if
    end do
  end do

  return
end subroutine lw_cld_props3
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
!! Changes made before git 2018 and git version control can be found \ref lw_cld_props3_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="lw_cld_props3_change_log">Changelog for lw_cld_props3</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>					<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 10/2015</td>		<td>J. Li</td>					<td>New version for gcm18+:									<br>
!!										    <ul><li>Revised ice cloud optical properties from yang et al (2012).				</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 10/2009</td>		<td>M. Lazare</td>				<td>Previous version lw_cld_props2 for gcm15h:							<br>
!!										    <ul><li>Calculate optical properties regardless of cloud layer water content,			<br>
!!											    it no cutoff to zero below certain threshold.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Oct. 22/2007</td>		<td>J. Cole <br> M. Lazare</td>			<td>Previous version lw_cld_props for gcm15g:							<br>
!!											    Compute cloud l/w optical properties required for radiation. it is composed of three parts:	<br>
!!											    1. Assigns "cld" to "cldg".									<br>
!!											    2. Calculation of {taucl,omcl,gcl} migrated from clouds15 routines in 			</br>
!!											       physics (separated into s/w and l/w separate components).				<br>
!!											    3. Calculation of resulting optical properties arrays required for radiation.		<br>
!!											       Note that this means {taucl,omcl,gcl} merely become scalars.				</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
