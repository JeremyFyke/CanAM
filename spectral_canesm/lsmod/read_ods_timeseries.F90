!> \file
!> \brief Read transient ODS forcing data for gas-phase chemistry
!!
!! @author Kimberlee Dube (Spring 2024)
!
subroutine read_ods_timeseries(nuods, mynode)

  ! ----------------------------------------------------------------------------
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
  
  ! input
  integer, intent(in) :: nuods !< ODS input file unit\f$[unit-less]\f$
  integer, intent(in) :: mynode
  
  ! output
  
  ! local
  
  ! array
  real, dimension(max_ghg_scn) :: wrk !<
  integer :: ibuf(8) !<
  integer :: idat(2*max_ghg_scn) !<
  common /icom/ ibuf,idat
  
  ! scalar
  integer :: nc4to8 !<
  
  logical :: ok !<
  
  ! ----------------------------------------------------------------------------
  ! Read ODS values from a file

  if (mynode==0) then
    write(6,*)' '
    write(6,*) &
    'READ_ODS_TIMESERIES: Initializing ODS timeseries for gas-phase chemistry'
    write(6,*)' '
  endif

  ! Read in the time
  odsts_time(:) = 0.0
  call getfld2 (nuods, odsts_time, nc4to8("TIME"), -1, nc4to8("YRFR"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not. ok) call xit('READ_ODS_TIMESERIES', -1)

  if (ibuf(5) > max_ghg_scn) then
    write(6,*) 'Increase the value of MAX_GHG_SCN in module GHGTS2_DEFS', &
               ' to at least ',ibuf(5)
    call xit('READ_GHG_TIMESERIES', -2)
  endif

  ! Set the number of timesteps to ibuf(5) for all gases
  n_f1_ods  = ibuf(5)
  n_f2_ods  = ibuf(5)
  n_f3_ods  = ibuf(5)
  n_f4_ods  = ibuf(5)
  n_f5_ods  = ibuf(5)
  n_f6_ods  = ibuf(5)
  n_cb_ods  = ibuf(5)

  ! Read in the ODS gases from the file

  ! F1
  odsts_f1(:) = 0.0
  call getfld2 (nuods, odsts_f1, nc4to8("TIME"), -1, nc4to8(" XF1"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('read_ods_timeseries', -3)

  ! F2
  odsts_f2(:) = 0.0
  call getfld2 (nuods, odsts_f2, nc4to8("TIME"), -1, nc4to8(" XF2"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('read_ods_timeseries', -4)

  ! F3
  odsts_f3(:) = 0.0
  call getfld2 (nuods,odsts_f3, nc4to8("TIME"), -1, nc4to8(" XF3"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('read_ods_timeseries', -5)

  ! F4
  odsts_f4(:) = 0.0
  call getfld2 (nuods, odsts_f4, nc4to8("TIME"), -1, nc4to8(" XF4"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('read_ods_timeseries', -6)

  ! F5
  odsts_f5(:) = 0.0
  call getfld2 (nuods, odsts_f5, nc4to8("TIME"), -1, nc4to8(" XF5"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('read_ods_timeseries', -7)

  ! F6
  odsts_f6(:) = 0.0
  call getfld2 (nuods, odsts_f6, nc4to8("TIME"), -1, nc4to8(" XF6"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('read_ods_timeseries', -8)

  ! CB
  odsts_cb(:) = 0.0
  call getfld2 (nuods, odsts_cb, nc4to8("TIME"), -1, nc4to8(" XCB"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('read_ods_timeseries', -9)

  return
  
end subroutine read_ods_timeseries
  !> \file
