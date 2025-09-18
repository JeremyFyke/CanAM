!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine parprp4(buoy,tc,qstc,hmnc,hmnm,qc,qm,qf,ilev,ilevm, &
                   ilgg,msg,lmag,lcl,fcb,tdry,zf,tstar, &
                   wc,dz,pf,tfe,iskip,rrl,grav,cpres,eps1,eps2, &
                   A,b,rgas,rgasv,tvfa,adef,ltm,mb,pg,vvcbg,wfconvg,  &
                   hmng,qg, ap_vmasfc,scheme_shallow_conv)
  !-------------------------------------------------------------------------
  !     * calculates properties of undiluted air parcel ascending
  !     * from the pbl to its level of neutral buoyancy.
  !-------------------------------------------------------------------------
  implicit none
  real,    intent(in) :: a
  real,    intent(in) :: adef
  real,    intent(in) :: b
  real,    intent(in) :: cpres  !< Heat capacity of dry air \f$[J kg^{-1} K^{-1}]\f$
  real,    intent(in) :: eps1
  real,    intent(in) :: eps2
  real,    intent(in) :: grav  !< Gravity on Earth \f$[m s^{-2}]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilevm  !< Number of vertical levels minus 1 \f$[unitless]\f$
  integer, intent(in) :: ilgg    !< Total number of gathered atmospheric columns with shallow convection \f$[unitless]\f$
  integer, intent(in) :: msg
  real,    intent(in) :: rgas  !< Ideal gas constant for dry air \f$[J kg^{-1} K^{-1}]\f$
  real,    intent(in) :: rgasv  !< Ideal gas constant for moist air \f$[J kg^{-1} K^{-1}]\f$
  real,    intent(in) :: rrl
  real,    intent(in) :: tvfa
  character(len=*),intent(in) :: scheme_shallow_conv  !< String to switch the shallow-convection scheme
  !
  !     * work fields (first set are promoted for consistency
  !     * with rest of shallow).
  !
  real(kind=8), intent(out),    dimension(ilgg,ilev) :: buoy !< Variable description\f$[units]\f$
  real(kind=8), intent(in),     dimension(ilgg,ilev) :: qf !< Variable description\f$[units]\f$
  real(kind=8), intent(in),     dimension(ilgg,ilev) :: pf !< Variable description\f$[units]\f$
  real(kind=8), intent(out),    dimension(ilgg,ilev) :: qc !< Variable description\f$[units]\f$
  real(kind=8), intent(inout),  dimension(ilgg,ilev) :: qstc !< Variable description\f$[units]\f$
  real(kind=8), intent(inout),  dimension(ilgg,ilev) :: tc !< Variable description\f$[units]\f$
  real(kind=8), intent(inout),  dimension(ilgg,ilev) :: dz   !< Layer thickness for thermodynamic layers \f$[m]\f$
  real(kind=8), intent(inout),  dimension(ilgg,ilev) :: zf !< Variable description\f$[units]\f$
  real(kind=8), intent(inout),  dimension(ilgg,ilev) :: tdry !< Variable description\f$[units]\f$
  real(kind=8), intent(inout),  dimension(ilgg,ilev) :: hmnc !< Variable description\f$[units]\f$
  real(kind=8), intent(inout),  dimension(ilgg,ilev) :: wc !< Variable description\f$[units]\f$
  real(kind=8), intent(inout),  dimension(ilgg,ilev) :: tstar !< Variable description\f$[units]\f$


  real(kind=8), intent(out),  dimension(ilgg)      :: fcb !< Variable description\f$[units]\f$

  real, intent(in),     dimension(ilgg,ilev) :: tfe !< Variable description\f$[units]\f$
  real, intent(in),     dimension(ilgg,ilev) :: pg !< Variable description\f$[units]\f$

  real, intent(in),     dimension(ilgg)      :: hmnm !< Variable description\f$[units]\f$
  real, intent(in),     dimension(ilgg)      :: qm !< Variable description\f$[units]\f$
  real, intent(inout),  dimension(ilgg)      :: mb !< Variable description\f$[units]\f$

  integer, intent(in),  dimension(ilgg)      :: lmag !< Variable description\f$[units]\f$
  integer, intent(out), dimension(ilgg)      :: lcl !< Variable description\f$[units]\f$
  integer, intent(out), dimension(ilgg)      :: iskip !< Variable description\f$[units]\f$
  integer, intent(out), dimension(ilgg)      :: ltm !< Variable description\f$[units]\f$

  real, intent(in),     dimension(ilgg,ilev) :: hmng
  real, intent(in),     dimension(ilgg,ilev) :: qg
  real, intent(in),     dimension(ilgg)      :: vvcbg
  real, intent(in),     dimension(ilgg)      :: wfconvg
  real, intent(in) :: ap_vmasfc 

  real, dimension(ilgg,ilev) :: mu
  real, dimension(ilgg,ilev) :: zratio
  real, dimension(ilgg) :: vmodll
 
  real :: eu 

  real :: anumse
  real :: anumqt
  real :: buoy_scaling
  real :: expfac 
  real :: expfac1
  
  integer :: j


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
  real(kind=8), parameter  :: zero = 0.0_8
  real(kind=8), parameter  :: p999999 = 0.999999_8
  real(kind=8), parameter  :: tstarmax = 1.0e5_8
  !
  !-----------------------------------------------------------------------
  real :: atmp
  real :: dxdg
  integer :: il
  integer :: l
  integer :: ltop
  real :: tpv
  real :: tv
  real, dimension(ilgg,ilev) :: fact
  !
  !    * calculate temperature of undiluted air parcel.
  !
  !-----------------------------------------------------------------------
  ! set core updraft properties at and below the launch level
  !
  do il = 1,ilgg
    iskip(il) = 0
  end do ! loop 100
  
  if (trim(scheme_shallow_conv) == "VSM") then 
    do l = msg + 2,ilev
      do il = 1,ilgg
        qc  (il,l) = qm(il)
        hmnc(il,l) = hmnm(il)
      end do
    end do ! loop 140
  else if (trim(scheme_shallow_conv) == "AM") then
    !
    ! Initialize core updraft mass flux to zero
    !
    do l = msg + 2,ilev
      do il = 1,ilgg
        mu(il,l) = 0.0
      end do
    end do
    !
    do il = 1,ilgg
      ltop = max(msg + 2, lmag(il))
      do l = ltop,ilev
          qc  (il,l) = qm(il)
          hmnc(il,l) = hmnm(il)
          mu(il,l) = 1.0
      end do
    end do
!!
! Evaluate properties of  weakly diluted core updraft parcel with fr. entrainment rate = 1/(3z)
!!
    do l = ilev,msg +2,-1
      do il = 1,ilgg
        if (l < lmag(il)) then
           mu(il,l)=mu(il,l+1)*(zf(il,l)/zf(il,l+1))**(1./3.) 
           eu=(mu(il,l)-mu(il,l+1))/dz(il,l)
  
           anumse=mu(il,l+1)*hmnc(il,l+1)+dz(il,l)*eu*hmng(il,l)
           hmnc(il,l)=anumse/mu(il,l) 
           anumqt=mu(il,l+1)*qc(il,l+1) +dz(il,l)*eu*qg(il,l)           
           qc(il,l)=anumqt/mu(il,l) 
        end if 
      end do
    end do 

  end if 

  call tincld3(tc,ilgg,ilev,msg,1,ilgg,lmag,tdry,hmnc,qc,qstc,zf, &
               pf,rrl,grav,cpres,eps1,eps2,a,b,iskip)
  !
  !    * buoyancy of air parcel.
  !
  if (trim(scheme_shallow_conv) == "VSM") then
     buoy_scaling = 1.0
  else if (trim(scheme_shallow_conv) == "AM") then
     buoy_scaling = 1.0 / (1.+ ap_vmasfc)
  end if

  buoy(:, :) = -1.e-10
  do l = msg + 2,ilev
    do il = 1,ilgg
      if (l <= lmag(il) ) then
        tv = tfe(il,l) * (1. + tvfa * qf(il,l))
        tpv = tc(il,l) * (1. + tvfa * qc(il,l) &
              - (1. + tvfa) * max(qc(il,l) - qstc(il,l),zero))
        buoy(il,l) = grav * buoy_scaling * ( tpv - tv) / tv
        fact(il,l) = rgas * buoy(il,l) * tfe(il,l) &
                     * log(pg(il,l)/pg(il,l - 1))/grav
      end if
    end do
  end do ! loop 210
  !
  !    * determine cloud base as lifting condensation level (lcl).
  !
  do il = 1,ilgg
    lcl(il) = msg + 2
    ltm(il) = 0
    fcb(il) = 0.
  end do ! loop 240
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l < lmag(il) .and. ltm(il) == 0) then
        if (qc(il,l) > qstc(il,l) &
            .and. qc(il,l + 1) <= qstc(il,l + 1)) then
          ltm(il) = 1
          lcl(il) = l
          fcb(il) = (qc(il,l) - qstc(il,l)) &
                    /( (qc(il,l) - qstc(il,l)) &
                    - (qc(il,l + 1) - qstc(il,l + 1)) )
          fcb(il) = max(min(fcb(il),p999999),zero)
        else if (qc(il,l) == qstc(il,l)) then
          ltm(il) = 1
          lcl(il) = l + 1
          fcb(il) = 1.
        end if
      end if
    end do
  end do ! loop 250

  do il = 1,ilgg
    if (ltm(il) == 0 .or. lcl(il) >= ilev) then
      iskip(il) = 1
    end if
  end do ! loop 260
  do il = 1,ilgg
    if (iskip(il) == 0) then
      l = lcl(il)
      buoy(il,l + 1) = fcb(il) * buoy(il,l + 1) + (1. - fcb(il)) * buoy(il,l)
      zf  (il,l + 1) = fcb(il) * zf  (il,l + 1) + (1. - fcb(il)) * zf  (il,l)
      dz  (il,l) = zf(il,l) - zf(il,l + 1)
    end if
  end do ! loop 270
  !
  !     * vertical velocity of parcel.
  !
  wc(:, :) = adef
  zratio(:, :) = 1.0
  if (trim(scheme_shallow_conv) == "VSM") then 
    do il = 1,ilgg
      if (iskip(il) == 0) then
        l = lcl(il)
        !
        !           *** set cloud-base velocity to 0.25 m/s.
        !
        wc(il,l + 1) = 0.25
      end if
    end do ! loop 300
  else if (trim(scheme_shallow_conv) == "AM") then 
    atmp = 2.*max(2.-ap_vmasfc,0.) / (3. * (1. + ap_vmasfc))
    do il = 1,ilgg
      if (iskip(il) == 0) then
        l = lmag(il)-1
        wc(il,l + 1) = max(vvcbg(il), 0.)
        do l = ilevm,msg + 2, - 1
           if (l < lmag(il)) then
              zratio(il, l) = (zf(il,l+1) / zf(il,l))**atmp
           end if
        end do
      end if
    end do
  end if
  
  if (trim(scheme_shallow_conv) == "VSM") then
    do l = ilevm,msg + 2, - 1
      do il = 1,ilgg
          if (l <= lcl(il) .and. iskip(il) == 0 .and. wc(il,l + 1) >= 0.) then
            dxdg = ( buoy(il,l) - buoy(il,l + 1) )/dz(il,l)
            atmp = (buoy(il,l + 1) - dxdg * zf(il,l + 1)) * dz(il,l) &
                   + .5 * dxdg * (zf(il,l) ** 2 - zf(il,l + 1) ** 2)
            atmp = (wc(il,l + 1) ** 2) * zratio(il, l) + atmp * (1.0 + zratio(il, l))
            wc(il,l) = sign(sqrt(abs(atmp)),atmp)
          end if
      end do
    end do
  else if (trim(scheme_shallow_conv) == "AM" ) then
    do l = ilevm,msg + 2, - 1
      do il = 1,ilgg
       if (l < lmag(il) .and. iskip(il) == 0) then
        if (l>=lcl(il)) then
          atmp = ((wc(il,l + 1) ** 2)+buoy(il,l+1)*dz(il,l)) * zratio(il, l) &
                                     + buoy(il,l)*dz(il,l)
          wc(il,l) = sign(sqrt(abs(atmp)),atmp)

          if (l==lcl(il)) then
           atmp = 2. / (3. * (1. + ap_vmasfc))
           expfac1=max(1.0_8-(wc(il,l)/0.5_8)**2, 0.0_8)
           expfac=(0.25)*expfac1*(zf(il,lcl(il))/zf(il,lmag(il)))**atmp
           expfac1=sqrt(vvcbg(il)**2+expfac)
           vmodll(il)=expfac1-(2./3.14159)*(wfconvg(il)**2)/expfac1
           atmp=vvcbg(il)-(2./3.14159)*(wfconvg(il)**2)/vvcbg(il)
           expfac=max(vmodll(il)**2-atmp**2,0.)/(wfconvg(il)**2)
           mb(il)=mb(il)*exp(-0.5*expfac)
           wc(il,l)=max(wc(il,l),0.5_8)
          end if
        else
          if (wc(il,l+1)>=0) then
            atmp = ((wc(il,l + 1) ** 2)+buoy(il,l+1)*dz(il,l)) * zratio(il, l) &
                                     + buoy(il,l)*dz(il,l)
            wc(il,l) = sign(sqrt(abs(atmp)),atmp)
          end if
        end if
       end if
      end do
    end do ! loop 310
  end if
 !
  do il = 1,ilgg
    ltm(il) = msg + 2
  end do ! loop 330
  
  if (trim(scheme_shallow_conv) == "AM") then 
    do il = 1,ilgg
       mb(il) = mb(il) * mu(il,lcl(il))
    end do ! loop 330
  end if 
  
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. iskip(il) == 0 .and. wc(il,l) /= adef) then
        ltm(il) = l
      end if
    end do
  end do ! loop 350
  !
  !     * time at which parcel reaches a certain level above the LCL.
  !
  tstar(:, :) = adef
  do il = 1,ilgg
    if (iskip(il) == 0) then
      l = lcl(il) + 1
      tstar(il,l) = 0.
    end if
  end do ! loop 400
  do l = ilevm,msg + 2, - 1
    do il = 1,ilgg
      if (l <= lcl(il) .and. iskip(il) == 0 .and. l >= (ltm(il) + 1)) then
         if (wc(il,l) /= -1.* wc(il,l+1)) then
            tstar(il,l) = tstar(il,l + 1) + 2. * dz(il,l) &
                          /(wc(il,l) + wc(il,l + 1))
         else
            tstar(il,l) = max(tstar(il,l + 1) , tstarmax)
         end if
      end if
    end do
  end do ! loop 410
  !
  return
end subroutine parprp4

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
!!
!! Changes made before git 2018 and git version control can be found \ref parprp4_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="parprp4_change_log">Changelog for parprp4</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>                   <th>User</th>                      	       <th><b>Comments</b></th>		 					   </tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 02/2017 </td>          <td>M. Lazare</td>                 	       <td> Remove (unused) capen.						   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 01/2015</td>           <td>K.von Salzen</td>     	       		       <td>New version for gcm18+:			  			   	   <br>
!!										   <ul><li>Loops 250/260 modified to handle pathalogical :: case where lcl is 	   	   </br>
!! 										       	   exactly at the same height as a model level base    	   			   <br>
!!											   (just happened for the first time in almost 10 years).		  	   </br>
!!											   The modifications give bit-for-bit otherwise.         			   </li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 25/2006</td>           <td>M. Lazare</td>     	       		       <td>Previous version parprp3 for gcm15f->gcm17.			  			   <br>
!!										   <ul><li>Calls new tincld3 instead of tincld2.					   </li><br>
!!										       <li>Selective promotion of variables to real(8) :: to support 32-bit mode.	   </li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>June 14/2006</td>           <td>M. Lazare</td>     	       		       <td>New version for gcm15f:			  			   	   <br>
!!										   <ul><li>"ZERO","P999999" data constants added and used in call to intrinsics.   	   </li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 04/2006</td>           <td>M. Lazare <br> K.von Salzen</td>     	        <td>Previous version parprp2 for gcm15e:				   	   <br>
!!										   <ul><li>Calls new tincld2. This requires passing in eps2.  	   </li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 05/2001</td>           <td>K.von Salzen <br> N. Mcfarlane</td>     	<td>Previous version parprp for gcm15d.			  			   </td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
