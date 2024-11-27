!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine evalsc3(t, q, z,  p, dz, mb, qfxrow, tfxrow, maxi, lpbl,   &
                   ishall, ilg, ilgg, il1, il2, ilev, msg, wst, mscb, &
                   scheme_deep_conv, switch_shallow_convection)
  !-------------------------------------------------------------------------
  !     * calculates cloud-base mass flux in shallow cumulus cloud
  !     * ensemble and other parameters needed in subroutine transc.
  !     * parameterization of cloud-base mass flux according to
  !     * grant (2001) from pbl instability.
  !-------------------------------------------------------------------------
  use phys_consts, only : grav, rgas, rgasv, rgocp, eps1, tvfa
  use phys_parm_defs, only : ap_scale_scmbf
  implicit none
  integer, intent(in)  :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)  :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)  :: ilev !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in)  :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(out) :: ilgg !< Total number of gathered atmospheric columns with shallow convection \f$[unitless]\f$
  integer, intent(in)  :: msg
  !
  !     * multi-level i/o fields.
  !
  real, intent(in)  , dimension(ilg,ilev)  :: t !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)  :: z !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)  :: q !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)  :: p !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(ilg,ilev)  :: dz   !< Layer thickness for thermodynamic layers \f$[m]\f$
  !
  !     * single-level i/o fields.
  !
  real, intent(out),    dimension(ilg)  :: mb !< Variable description\f$[units]\f$
  real, intent(in),     dimension(ilg)  :: qfxrow !< Variable description\f$[units]\f$
  real, intent(in),     dimension(ilg)  :: tfxrow !< Variable description\f$[units]\f$
  real, intent(out),    dimension(ilg)  :: wst !< Variable description\f$[units]\f$

  integer, intent(out), dimension(ilg) :: maxi !< Variable description\f$[units]\f$
  integer, intent(in),  dimension(ilg) :: lpbl !< Variable description\f$[units]\f$
  integer, intent(out), dimension(ilg) :: ishall !< Variable description\f$[units]\f$

  real,    intent(in),  dimension(ilg) :: mscb
  
  ! Setting the deep convection scheme
  character(len=*), intent(in) :: scheme_deep_conv  !< String to switch the deep-convection scheme
  !
  ! * logical inputs
  !
  logical, intent(in) :: switch_shallow_convection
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
  !     * internal workspace.
  !
  real :: drdqv
  integer :: il
  integer :: jno
  integer :: jyes
  integer :: l
  real :: rfx
  real :: tpot
  real :: tvp
  real :: vptflx
  real :: zrho

  real  ,  dimension(ilg)  :: tvppbl
  real  ,  dimension(ilg)  :: dpbl
  integer, dimension(ilg)  :: lptmp
  integer, dimension(ilg)  :: iclos !< Variable description\f$[units]\f$
  
  real, parameter :: zero = 0.
  !-------------------------------------------------------------------------
  !
  !     * initializations.
  !
  mb(:) = 0.0
  do il = il1,il2
    maxi(il)  = ilev
    lptmp(il) = ilev
    tvppbl(il) = 0.
    dpbl(il)  = 0.
    if (switch_shallow_convection) then 
      iclos(il) = 1
    else
      ! To turn off shallow convection it is simply forced 
      ! that every grid cell had shallow convection occurrences
      iclos(il) = 0
    end if 
  end do ! loop 20
  !
  !     * put upper bound on pbl height.
  !
  do l = ilev,msg + 1, - 1
    do il = il1,il2
      if (z(il,l) < 2000. ) then
        lptmp(il) = l
      end if
    end do
  end do ! loop 70
  do il = il1,il2
    lptmp(il) = max(lpbl(il),lptmp(il))
  end do ! loop 80
  !
  !     * mean virtual potential temperature in pbl.
  !
  do l = ilev,msg + 1, - 1
    do il = il1,il2
      if (l >= lptmp(il) ) then
        tvp = t(il,l) * (1. + tvfa * q(il,l)) * (1000./p(il,l)) ** rgocp
        tvppbl(il) = tvppbl(il) + tvp * dz(il,l)
        dpbl(il) = dpbl(il) + dz(il,l)
      end if
    end do
  end do ! loop 140
  do il = il1,il2
    tvppbl(il) = tvppbl(il)/dpbl(il)
  end do ! loop 150
  !
  !     * calculate w* from buoyancy flux at surface and
  !     * use this to get the cloud base mass flux mb.
  !
  do il = il1,il2
    drdqv = (1. + q(il,ilev)) ** 2
    rfx = qfxrow(il) * drdqv
    tpot = t(il,ilev) * (1000./p(il,ilev)) ** rgocp
    vptflx = - tfxrow(il) * (1. + tvfa * q(il,ilev)) - tvfa * rfx * tpot
    wst(il) = max(grav * vptflx * dpbl(il)/tvppbl(il),zero) ** (1./3.)
  end do ! loop 160
  
  ! Return if shallow convection treatment is disabled
  if (.not. switch_shallow_convection) then
     ilgg = 0
     ishall(:) = 1
     return
  end if
  
if (trim(scheme_deep_conv) == "ZM") then 
    do il = il1,il2
       l = lptmp(il)
       zrho = 100. * p(il,l)/(rgas * t(il,l))
       mb(il) = ap_scale_scmbf * zrho * wst(il)
    end do
    where (mb == 0.) iclos = 0
else
!!sep20_2024    do il = il1,il2
!!sep20_2024       l = lptmp(il)
!!sep20_2024       zrho = 100. * p(il,l)/(rgas * t(il,l))
!!sep20_2024       mb(il) = ap_scale_scmbf * zrho * wst(il)
!!sep20_2024    end do

    mb(il1:il2) = mscb(il1:il2)
where (mb <= tiny(ap_scale_scmbf)) iclos = 0
end if  
  !
  !     * determine grid points at which the situation permits
  !     * shallow convection to occur.
  !
  jyes = 0
  jno = il2 - il1 + 2
  do il = il1,il2
    if (iclos(il) == 1) then
      jyes        = jyes + 1
      ishall(jyes) = il
    else
      jno         = jno - 1
      ishall(jno) = il
    end if
  end do ! loop 200
  ilgg = jyes
  !
  return
end subroutine evalsc3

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
!! Changes made before git 2018 and git version control can be found \ref evalsc3_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="evalsc3_change_log">Changelog for evalsc3</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>                  <th>User</th>                      	       <th><b>Comments</b></th>		 					   </tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 27/2006 </td>          <td>M. Lazare</td>                 	       <td> New version for gcm15f:							   </br>
!!                    		   						       <ul><li>Now uses internal work arrays instead of passed workspace.		   </li><br>
!!                    		   							       "ZERO" data constant added and used in call to intrinsics.		   </li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 12/2005 </td>          <td>K.von Salzen</td>                 	       <td> Previous version evalsc2 for gcm15d/gcm15e:							   <br>
!!                    		   						       <ul><li>wstar passed out to physics (as wst, becoming wstar in physics, for use in		   </br>
!!                    		   							       gustiness parameterization in physics driver.		   		    </li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 05/2003 </td>          <td>K.von Salzen</td>                 	       <td> Final frozen version evalsc for gcm15b/c.					   <br>
!!											    Correct problems with moisture and energy conservation (i.e. air density).	   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sept. 09/2002 </td>        <td>K.von Salzen</td>                 	       <td> Cloud-base mass flux uses 0.03 instead of 0.045.				   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>June 13/2001 </td>         <td>K.von Salzen</td>                 	       <td> Tuned version for gcm15.							   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 16/2001 </td>          <td>K.von Salzen</td>                 	       <td> Expression for mb now uses 0.045*... instead of 0.03*...			   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Oct. 03/2000 </td>          <td>K.von Salzen</td>                 	       <td> Revised and adapted for gcm.						   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 24/1999 </td>          <td>K.von Salzen <br> N. Mcfarlane</td>          <td> Test version for bomex.							   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>

  
