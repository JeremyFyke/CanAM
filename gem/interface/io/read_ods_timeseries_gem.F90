!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Kimberlee Dube, Barbara Winter
!
  subroutine read_ods_timeseries(F_iu, mynode)

  ! Purpose:
  !
  ! Read a time-series file of ozone-depleting substances (ODS). This is only
  ! done when gas-phase chemistry is switched on, and when it is set to run
  ! with transient ODS forcing. In this case, CFC-11 and CFC-12 are read into
  ! the model twice, from two different files (GHG and ODS), into two different
  ! variables:
  ! The radiation routines will use the default CF11 and CF12 variables.
  ! The gas-phase chemistry routines will use the XF1 and XF2 variables instead.
  !
  ! The data are expected to be in the file in the following given order, with
  ! the following given variable names.
  !
  ! It is also assumed that the time-series are "padded" with an extra point
  ! at both the beginning and the end, so the values can be interpolated.
  !
  ! YRFR - years associated with each time-series as year fractions
  !        e.g., 1990.5
  !
  !  ODS variables:
  !  XF1 - CFC-11 for gas-phase chemistry
  !  XF2 - CFC-12 for gas-phase chemistry
  !  XF3 - CCl4
  !  XF4 - CH3CCl3
  !  XF5 - HCFC-22
  !  XF6 - CH3Cl
  !  XCB - CH3Br
  ! ---------------------------------------------------------------------------

  use ghgts_defs

  implicit none

  integer, intent(in) :: F_iu     !> ODS input file unit\f$[unit-less]\f$
  integer, intent(in) :: mynode

  integer :: ier,ni,nj,nk
  integer, external :: fstlir, fstopc

  ! ----------------------------------------------------------------------------
  ! Read ODS values from a file

  if (mynode==0) then
    write(6,*)' '
    write(6,*) &
    'GEM: READ_ODS_TIMESERIES: Initializing ODS timeseries for gas-phase chemistry'
    write(6,*)' '
  endif

  ier = fstopc('MSGLVL', 'WARNIN', 0)

  ! Read in the time
  odsts_time(:) = 0.0
  ier = fstlir(odsts_time,F_iu,ni,nj,nk,-1,'ODS',-1,-1,-1,' ','YRFR')
  if (ier<0 ) call xit('GEM:ODSTS',-2)
  if (ni > max_ghg_scn) then
    write(6,*) 'Increase the value of MAX_GHG_SCN in module ODSTS2_DEFS', &
               ' to at least ', ni
    call xit('GEM:ODSTS',-3)
  endif

  ! Set the number of timesteps to ibuf(5) for all gases
  n_f1_ods  = nj
  n_f2_ods  = nj
  n_f3_ods  = nj
  n_f4_ods  = nj
  n_f5_ods  = nj
  n_f6_ods  = nj
  n_cb_ods  = nj


  ! Read in the ODS gases from the file

  ! F1
  odsts_f1(:) = 0.0
  ier = fstlir(odsts_f1, F_iu,ni,nj,nk,-1,'ODS',-1,-1,-1,' ','F1')
  if (ier < 0) call xit('GEM:ODSTS',-5)

  ! F2
  odsts_f2(:) = 0.0
  ier = fstlir(odsts_f2, F_iu,ni,nj,nk,-1,'ODS',-1,-1,-1,' ','F2')
  if (ier < 0) call xit('GEM:ODSTS',-6)

  ! F3
  odsts_f3(:) = 0.0
  ier = fstlir(odsts_f3, F_iu,ni,nj,nk,-1,'ODS',-1,-1,-1,' ','F3')
  if (ier < 0) call xit('GEM:ODSTS',-7)

  ! F4
  odsts_f4(:) = 0.0
  ier = fstlir(odsts_f4, F_iu,ni,nj,nk,-1,'ODS',-1,-1,-1,' ','F4')
  if (ier < 0) call xit('GEM:ODSTS',-8)

  ! F5
  odsts_f5(:) = 0.0
  ier = fstlir(odsts_f5, F_iu,ni,nj,nk,-1,'ODS',-1,-1,-1,' ','F5')
  if (ier < 0) call xit('GEM:ODSTS',-9)

  ! F6
  odsts_f6(:) = 0.0
  ier = fstlir(odsts_f6, F_iu,ni,nj,nk,-1,'ODS',-1,-1,-1,' ','F6')
  if (ier < 0) call xit('GEM:ODSTS',-10)

  ! CB
  odsts_cb(:) = 0.0
  ier = fstlir(odsts_cb, F_iu,ni,nj,nk,-1,'ODS',-1,-1,-1,' ','CB')
  if (ier < 0) call xit('GEM:ODSTS',-11)

  return

  end subroutine read_ods_timeseries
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
