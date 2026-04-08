!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine read_ghg_timeseries(nughg, mynode)

  ! Purpose:
  !
  !-----------------------------------------------------------
  ! Read in the selected greenhouse gas time-series file.
  !-----------------------------------------------------------
  ! Method:
  !
  !-----------------------------------------------------------------------
  ! Read in all data from the specified file(s). The data are expected to
  ! be in the file in the following given order, with the following given
  ! variable names.
  !
  ! It is also assumed that the time-series are "padded" with an extra point
  ! at both the beginning and the end, so the values can be interpolated.
  !
  ! YRFR - years associated with each time-series as year fractions
  !        e.g., 1990.5
  !
  ! Greenhouse gas variables:
  !  CO2 - carbon dioxide
  !  CH4 - methane
  !  N2O - nitrous oxide
  ! CE11 - effective cfc-11
  ! CF11 - cfc-11
  ! CF12 - cfc-12
  ! F113 - cfc-113
  ! F114 - cfc-114
  !-----------------------------------------------------------------------------

  use ghgts_defs

  implicit none

  ! input
  integer, intent(in) :: nughg !< GHG input file unit\f$[unit-less]\f$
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
  ! Read GHG values from a file

  if (mynode==0) then
     write(6,*)' '
     write(6,*) &
       'READ_GHG_TIMESERIES: Initializing GHG time series from file.'
     write(6,*)' '
  end if

  ! Read in the time
  ghgts_time(:) = 0.0
  call getfld2 (nughg, ghgts_time, nc4to8("TIME"), -1, nc4to8("YRFR"), &
                -1, ibuf, 2*max_ghg_scn, ok)

  if (.not. ok) call xit('READ_GHG_TIMESERIES',-2)

  if (ibuf(5) > max_ghg_scn) then
    write(6,*) &
      'Increase the value of MAX_GHG_SCN in module GHGTS2_DEFS', &
      ' to at least ',ibuf(5)
    call xit('READ_GHG_TIMESERIES',-3)
  end if

  ! Set the number of timesteps to ibuf(5) for all gases.
  ! Note that "f11" will cover cfc-11 and effective cfc-11
  n_co2_scn  = ibuf(5)
  n_ch4_scn  = ibuf(5)
  n_n2o_scn  = ibuf(5)
  n_f11_scn  = ibuf(5)
  n_f12_scn  = ibuf(5)
  n_f113_scn = ibuf(5)
  n_f114_scn = ibuf(5)

  ! Now read in the gases from the file

  ! CO2
  ghgts_co2(:) = 0.0
  call getfld2 (nughg, ghgts_co2, nc4to8("TIME"), -1, nc4to8(" CO2"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('READ_GHG_TIMESERIES',-4)

  ! CH4
  ghgts_ch4(:) = 0.0
  call getfld2 (nughg, ghgts_ch4, nc4to8("TIME"), -1, nc4to8(" CH4"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('READ_GHG_TIMESERIES',-5)

  ! N2O
  ghgts_n2o(:) = 0.0
  call getfld2 (nughg, ghgts_n2o, nc4to8("TIME"), -1, nc4to8(" N2O"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('READ_GHG_TIMESERIES',-6)

  ! CE11
  ghgts_e11(:) = 0.0
  call getfld2 (nughg, ghgts_e11, nc4to8("TIME"), -1, nc4to8("CE11"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('READ_GHG_TIMESERIES',-7)

  ! CF11
  ghgts_f11(:) = 0.0
  call getfld2 (nughg, ghgts_f11, nc4to8("TIME"), -1, nc4to8("CF11"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('READ_GHG_TIMESERIES',-8)

  ! CF12
  ghgts_f12(:) = 0.0
  call getfld2 (nughg, ghgts_f12, nc4to8("TIME"), -1, nc4to8("CF12"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('READ_GHG_TIMESERIES',-9)

  ! F113
  ghgts_f113(:) = 0.0
  call getfld2 (nughg, ghgts_f113, nc4to8("TIME"), -1, nc4to8("F113"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('READ_GHG_TIMESERIES',-10)

  ! F114
  ghgts_f114(:) = 0.0
  call getfld2 (nughg, ghgts_f114, nc4to8("TIME"), -1, nc4to8("F114"), &
                -1, ibuf, 2*max_ghg_scn, ok)
  if (.not.ok) call xit('READ_GHG_TIMESERIES',-11)

  return

end subroutine read_ghg_timeseries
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
