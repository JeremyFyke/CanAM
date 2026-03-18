!> \file
!> \brief Read CO2 flux from restart for free CO2 model runs.
!!
!! @author Deji Akingunola
!
  subroutine read_co2_flux_restart(mynode)

! Purpose:
!
!-----------------------------------------------------------
! Read in the cumulative CO2 flux and burden from Physics restart file for the GEM wrapper.
!-----------------------------------------------------------
  use agcm_types_mod,   only: phys_options
  use tracers_info_mod, only: xsfxtc, xtvit0, offset_co2_mmr_lowlev, offset_co2_mmr_lowlevp
  use comopen,          only: nuxsfx

  implicit none

  integer, intent(in) :: mynode

  real, dimension(1) :: wrk
  integer :: ierr, nrec, ni, nj, nk
  integer, external :: fstinf, fstlir, fstopc

  if (phys_options%specified_co2) return

  ierr = fstopc('MSGLVL', 'WARNIN', 0)

  nrec = -1
  if (.not. phys_options%specified_anncycle_co2_lowlev) then

     ierr = fstinf(nuxsfx, nrec, ni, nj, -1, ' ', -1, -1, -1, ' ', 'XSFX')
     if (nrec > 0 .and. ierr > 0) then
        ierr = fstlir(wrk, nuxsfx, ni, nj, nk, -1, ' ', -1, -1, -1, ' ', 'XSFX')
        xsfxtc = wrk(1)
        ierr = fstlir(wrk, nuxsfx, ni, nj, nk, -1, ' ', -1, -1, -1, ' ', 'XTVI')
        xtvit0 = wrk(1)
     end if

     if (mynode == 0) then
        write(6, *)'CanAMg: Read cumulative CO2 flux and burden from Physics restart file '
        write(6, *) 'xsfxtc = ', xsfxtc, ' and xtvit0 = ', xtvit0
     end if

  else !for specified_anncycle_co2_lowlev

     ierr = fstinf(nuxsfx, nrec, ni, nj, -1, ' ', -1, -1, -1, ' ', 'C2XM')
     if (nrec > 0 .and. ierr > 0) then
        ierr = fstlir(wrk, nuxsfx, ni, nj, nk, -1, ' ', -1, -1, -1, ' ', 'C2XM')
        offset_co2_mmr_lowlev = wrk(1)
        ierr = fstlir(wrk, nuxsfx, ni, nj, nk, -1, ' ', -1, -1, -1, ' ', 'C2XP')
        offset_co2_mmr_lowlevp = wrk(1)
     end if

     if (mynode == 0) then
        write(6, *)'CanAMg: Read specified low-level CO2 offset from Physics restart file '
        write(6, *) 'offset_co2_mmr_lowlev = ', offset_co2_mmr_lowlev, &
                    & ' and offset_co2_mmr_lowlevp = ', offset_co2_mmr_lowlevp
     end if

  end if

  return

 end subroutine read_co2_flux_restart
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
