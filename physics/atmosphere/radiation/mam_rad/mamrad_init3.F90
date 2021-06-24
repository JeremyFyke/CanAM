!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine mamrad_init3(sg, ptoit, co2_ppm)
  !
  !     * apr 30/2011 - m.lazare. new version for gcm15j, based
  !     *                         on mamrad_init:
  !     *                         - modified to interface with
  !     *                           CK SCHEME AND VICTOR'S MODIFIED
  !     *                           middle atmosphere code.
  !
  !     * this routine is called in section 0 of the model and
  !     * calculates the 1-d, invariant data for radiative cooling/
  !     * heating in the middle atmosphere.
  !
  !     * input data for mamrad2 (determined in thermdat2,vmrco2 and precl2).
  !
  use mamrad_sizes
  use msizes, only: ilev
  !
  implicit none
  !
  !     * input fields.
  !
  real, intent(in), dimension(ilev) :: sg !< Variable description\f$[units]\f$
  real, intent(in) :: ptoit   !< Variable description\f$[units]\f$
  real, intent(in) :: co2_ppm !< Variable description\f$[units]\f$
  !
  !     * output fields (saved in mamrad_sizes module):
  !
!   real, dimension(3,ilev) :: pcd !< Variable description\f$[units]\f$
!   real, dimension(3,67)  :: pdr !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: xvf !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: pvf !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: o2vf !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: cn2vf !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: ovf !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: amuvf !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: cpvf !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: gvf !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: co2vf !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: effh !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: effsrc !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: to2 !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: effo2nir !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: wwvs2 !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: wwvs3 !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: wco2s !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: wco2st !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: wwvl3 !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: wch4l !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: wo3l !< Variable description\f$[units]\f$
!   real, dimension(ilev)  :: wchem !< Variable description\f$[units]\f$
!   integer, dimension(ilev)  :: icd !< Variable description\f$[units]\f$
!   integer, dimension(67)    :: idr !< Variable description\f$[units]\f$
!   real :: x1chem !< Variable description\f$[units]\f$
!   real :: x2chem !< Variable description\f$[units]\f$
!   real :: dxchem !< Variable description\f$[units]\f$
!   integer :: k1chem !< Variable description\f$[units]\f$
!   integer :: k1co2s !< Variable description\f$[units]\f$
!   integer  :: k2co2s !< Variable description\f$[units]\f$
!==================================================================
  if (.not. allocated(xvf)) then
     allocate(pcd  (3, ilev))
     allocate(xvf     (ilev))
     allocate(pvf     (ilev))
     allocate(o2vf    (ilev))
     allocate(cn2vf   (ilev))
     allocate(ovf     (ilev))
     allocate(amuvf   (ilev))
     allocate(cpvf    (ilev))
     allocate(gvf     (ilev))
     allocate(co2vf   (ilev))
     allocate(effh    (ilev))
     allocate(effsrc  (ilev))
     allocate(to2     (ilev))
     allocate(effo2nir(ilev))
     allocate(wwvs2   (ilev))
     allocate(wwvs3   (ilev))
     allocate(wco2s   (ilev))
     allocate(wco2st  (ilev))
     allocate(wwvl3   (ilev))
     allocate(wch4l   (ilev))
     allocate(wo3l    (ilev))
     allocate(wchem   (ilev))
     allocate(icd     (ilev))
  end if
!========================================================================

  !========================================================================
  !     * determine atmospheric composition used to calculate the radiative
  !     * heating/cooling in the middle atmosphere. note that 1-d fields
  !     * are used because at high enough altitudes, model surfaces are
  !     * essentially constant-pressure independant of location.
  !
  call thermdat2(xvf, pvf, o2vf, cn2vf, ovf, amuvf, &
                 cpvf, gvf, &
                 effh, effsrc, to2, effo2nir, &
                 x1chem, x2chem, dxchem, wchem, k1chem, &
                 wwvs2, wwvs3, wco2s, wco2st, &
                 wwvl3, wch4l, wo3l, k1co2s, k2co2s, &
                 sg, ilev)
  call dpmco2
  call pco2nir
  call precl2(pdr, pcd, idr, icd, xvf, ilev)
  call vmrco2(co2vf,xvf,co2_ppm,ilev)
  call cco2gr(co2_ppm)
  !
  return
end subroutine mamrad_init3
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
