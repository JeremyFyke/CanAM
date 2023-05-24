!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine hines_intgrl2 (i_alpha,v_alpha,m_alpha,bvfb, &
                          drag,do_alpha,m_min,slope,naz,lev, &
                          il1,il2,nlons,nlevs,nazmth)
  !
  !  this routine calculates the vertical wavenumber integral
  !  for a single vertical level at each azimuth on a longitude grid
  !  for the Hines' Doppler spread GWD parameterization scheme.
  !  note: the integral is written in terms of the product qm
  !        which by definition is always less than 1. series
  !        solutions are used for small |qm| and analytical solutions
  !        for remaining values.
  !
  !  output arguements:
  !  ------------------
  !
  !     * I_ALPHA  = Hines' integral.
  !     * drag     = logical :: flag indicating longitudes where calculations
  !     *            to be performed.
  !     * do_alpha = logical :: flag indicating azimuths and longitudes
  !     *            where calculations to be performed (for slope=1).
  !
  !  input arguements:
  !  -----------------
  !
  !     * v_alpha  = azimuthal wind component (m/s) at this level.
  !     * m_alpha  = azimuthal cutoff vertical wavenumber (1/m).
  !     * bvfb     = background brunt vassala frequency at model bottom.
  !     * do_alpha = logical :: flag indicating azimuths and longitudes
  !     *            where calculations to be performed.
  !     * m_min    = minimum allowable cutoff vertical wavenumber.
  !     * slope    = slope of initial vertical wavenumber spectrum.
  !     * naz      = number of horizontal azimuths used.
  !     * lev      = altitude level to process.
  !     * il1      = first longitudinal index to use (il1 >= 1).
  !     * il2      = last longitudinal index to use (il1 <= il2 <= nlons).
  !     * nlons    = number of longitudes.
  !     * nlevs    = number of vertical levels.
  !     * nazmth   = azimuthal array dimension (nazmth >= naz).
  !
  !  constants in data statements:
  !  ----------------------------
  !
  !     * qmin = minimum value of q_alpha (avoids indeterminant form of integral)
  !     * qm_min = minimum value of q_alpha * m_alpha (used to avoid numerical
  !     *          problems).
  !
  implicit none
  integer, intent(in)  :: lev   !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in)  :: naz !< Variable description\f$[units]\f$
  integer, intent(in)  :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)  :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)  :: nlons !< Variable description\f$[units]\f$
  integer, intent(in)  :: nlevs !< Variable description\f$[units]\f$
  integer, intent(in)  :: nazmth !< Variable description\f$[units]\f$
  ! ccc      logical  :: drag(nlons), do_alpha(nlons,nazmth)
  integer, intent(inout), dimension(nlons) :: drag !< Variable description\f$[units]\f$
  integer, intent(inout), dimension(nlons,nazmth) :: do_alpha !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlons,nazmth) :: i_alpha !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons,nazmth) :: v_alpha !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons,nlevs,nazmth) :: m_alpha !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons) :: bvfb !< Variable description\f$[units]\f$
  real, intent(in)    :: m_min !< Variable description\f$[units]\f$
  real, intent(in)    :: slope !< Variable description\f$[units]\f$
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
  !  internal variables.
  !  -------------------
  !
  integer  :: i
  integer  :: n
  real    :: q_alpha
  real    :: qm
  real    :: qmm
  real    :: sqrtqm
  real    :: q_min
  real    :: qm_min
  real    :: ival
  real    :: zero
  real    :: sqrtqmm
  !
  data  q_min / 1.0 /, qm_min / 0.01 /, zero / 0. /
  !-----------------------------------------------------------------------
  !
  !  initialize drag array.
  !
  do i = il1,il2
    drag(i) = 0
  end do ! loop 5
  !
  !  for integer :: value slope = 1.
  !
  if (slope == 1.) then
    !
    do n = 1,naz
      do i = il1,il2
        !
        !  calculate integral only in regions where cutoff wavenumber
        !  is greater than minimum allowable value, otherwise set integral
        !  to zero and turn off flag to calculate this azimuth.
        !
        if (m_alpha(i,lev,n) > m_min) then
          !
          drag(i) = 1
          q_alpha = v_alpha(i,n) / bvfb(i)
          qm      = q_alpha * m_alpha(i,lev,n)
          qmm     = q_alpha * m_min
          !
          !  if |qm| is small then use first 4 terms in the taylor series
          !  expansion of integral in order to avoid indeterminate form of integral,
          !  otherwise use analytical form of integral.
          !
          if (abs(q_alpha) < q_min .or. abs(qm) < qm_min) then
            if (q_alpha == zero) then
              ival = ( m_alpha(i,lev,n) ** 2 - m_min ** 2) / 2.
            else
              ival = ( qm ** 2/2.  + qm ** 3/3.  + qm ** 4/4.  + qm ** 5/5. &
                     - qmm ** 2/2. - qmm ** 3/3. - qmm ** 4/4. - qmm ** 5/5. ) &
                     / q_alpha ** 2
            end if
          else
            ival = - ( log((1. - qm)/(1. - qmm)) + qm - qmm) &
                   / q_alpha ** 2
          end if
          !
          !  if i_alpha negative (due to round off error) then set it to zero.
          !
          i_alpha(i,n) = max ( ival, zero)
          !
        else
          !
          i_alpha(i,n)  = zero
          do_alpha(i,n) = 0
          !
        end if
        !
      end do
    end do ! loop 10
    !
  end if
  !
  !  for integer :: value slope = 2.
  !
  if (slope == 2.) then
    !
    do n = 1,naz
      do i = il1,il2
        !
        if (m_alpha(i,lev,n) > m_min) then
          !
          drag(i) = 1
          q_alpha = v_alpha(i,n) / bvfb(i)
          qm      = q_alpha * m_alpha(i,lev,n)
          qmm     = q_alpha * m_min
          !
          !  if |qm| is small then use first 4 terms in the taylor series
          !  expansion of integral in order to avoid indeterminate form of integral,
          !  otherwise use analytical form of integral.
          !
          if (abs(q_alpha) < q_min .or. abs(qm) < qm_min) then
            if (q_alpha == zero) then
              ival = ( m_alpha(i,lev,n) ** 3 - m_min ** 3) / 3.
            else
              ival = ( qm ** 3/3.  + qm ** 4/4.  + qm ** 5/5.  + qm ** 6/6. &
                     - qmm ** 3/3. - qmm ** 4/4. - qmm ** 5/5. - qmm ** 6/6. ) &
                     / q_alpha ** 3
            end if
          else
            ival = - ( log((1. - qm)/(1. - qmm)) + qm - qmm &
                   + qm ** 2/2. - qmm ** 2/2. ) / q_alpha ** 3
          end if
          !
          !  if i_alpha negative (due to round off error) then set it to zero.
          !
          i_alpha(i,n) = max ( ival, zero)
          !
        else
          !
          i_alpha(i,n) = zero
          do_alpha(i,n) = 0
          !
        end if
        !
      end do
    end do ! loop 20
    !
  end if
  !
  !  for integer :: value slope = 3.
  !
  if (slope == 3.) then
    !
    do n = 1,naz
      do i = il1,il2
        !
        if (m_alpha(i,lev,n) > m_min) then
          !
          drag(i) = 1
          q_alpha = v_alpha(i,n) / bvfb(i)
          qm      = q_alpha * m_alpha(i,lev,n)
          qmm     = q_alpha * m_min
          !
          !  if |qm| is small then use first 4 terms in the taylor series
          !  expansion of integral in order to avoid indeterminate form of integral,
          !  otherwise use analytical form of integral.
          !
          if (abs(q_alpha) < q_min .or. abs(qm) < qm_min) then
            if (q_alpha == zero) then
              ival = ( m_alpha(i,lev,n) ** 4 - m_min ** 4) / 4.
            else
              ival = ( qm ** 4/4.  + qm ** 5/5.  + qm ** 6/6.  + qm ** 7/7. &
                     - qmm ** 4/4. - qmm ** 5/5. - qmm ** 6/6. - qmm ** 7/7. ) &
                     / q_alpha ** 4
            end if
          else
            ival = - ( log((1. - qm)/(1. - qmm)) + qm - qmm &
                   + qm ** 2/2. - qmm ** 2/2. + qm ** 3/3. - qmm ** 3/3. ) &
                   / q_alpha ** 4
          end if
          !
          !  if i_alpha negative (due to round off error) then set it to zero.
          !
          i_alpha(i,n) = max ( ival, zero)
          !
        else
          !
          i_alpha(i,n) = zero
          do_alpha(i,n) = 0
          !
        end if
        !
      end do
    end do ! loop 25
    !
  end if
  !
  !  for real :: value slope = 1.5.
  !
  if (slope == 1.5) then
    !
    do n = 1,naz
      do i = il1,il2
        !
        if (m_alpha(i,lev,n) > m_min) then
          !
          drag(i) = 1
          q_alpha = v_alpha(i,n) / bvfb(i)
          qm      = q_alpha * m_alpha(i,lev,n)
          qmm     = q_alpha * m_min
          !
          !  if |qm| is small then use first 4 terms in the taylor series
          !  expansion of integral in order to avoid indeterminate form of integral,
          !  otherwise use analytical form of integral.
          !
          if (abs(q_alpha) < q_min .or. abs(qm) < qm_min) then
            if (q_alpha == zero) then
              ival = ( m_alpha(i,lev,n) ** 2.5 - m_min ** 2.5) / 2.5
            else
              ival = ( ( qm/2.5  + qm ** 2/3.5 + qm ** 3/4.5 + qm ** 4/5.5) &
                     * m_alpha(i,lev,n) ** 1.5 &
                     - (qmm/2.5 + qmm ** 2/3.5 + qmm ** 3/4.5 + qmm ** 4/5.5) &
                     * m_min ** 1.5) / q_alpha
            end if
          else
            qm      = abs(qm)
            qmm     = abs(qmm)
            sqrtqm  = sqrt(qm)
            sqrtqmm = sqrt(qmm)
            if (q_alpha >= zero) then
              ival = ( log( (1. + sqrtqm)/(1. - sqrtqm) ) &
                     - log( (1. + sqrtqmm)/(1. - sqrtqmm) ) &
                     - 2. * sqrtqm * (1. + qm/3.) &
                     + 2. * sqrtqmm * (1. + qmm/3.) ) / q_alpha ** 2.5
            else
              ival = 2. * ( atan(sqrtqm) - atan(sqrtqmm) &
                     + sqrtqm * (qm/3. - 1.) - sqrtqmm * (qmm/3. - 1.) ) &
                     / abs(q_alpha) ** 2.5
            end if
          end if
          !
          !  if i_alpha negative (due to round off error) then set it to zero.
          !
          i_alpha(i,n) = max ( ival, zero)
          !
        else
          !
          i_alpha(i,n) = zero
          do_alpha(i,n) = 0
          !
        end if
        !
      end do
    end do ! loop 30
    !
  end if
  !
  return
  !-----------------------------------------------------------------------
end subroutine hines_intgrl2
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
!! Changes made before git 2018 and git version control can be found \ref hines_intgrl2_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="hines_intgrl2_change_log">Changelog for hines_intgrl2</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Aug. 8/99</td>		<td>C. Mclandress</td>			<td>(nonzero m_min for all other values of slope code for slope=3 added)				</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 2/96</td>		<td>C. Mclandress</td>			<td>(added minimum cutoff wavenumber m_min and logical :: flags; i_alpha < 0 disallowed)		</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Aug. 8/95</td>		<td>C. Mclandress</td>			<td>Empty comment											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
