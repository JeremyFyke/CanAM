!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

module mamrad_sizes
  !=======================================================================
  !     * apr 29,2011 - m. lazare. - new module for use in gcm16.
  !=======================================================================

  use msizes
  implicit none
  real, dimension(ilev) :: amuvf
  real, dimension(ilev) :: cn2vf
  real, dimension(ilev) :: co2vf
  real, dimension(ilev) :: cpvf
  real :: dxchem
  real, dimension(ilev) :: effh
  real, dimension(ilev) :: effo2nir
  real, dimension(ilev) :: effsrc
  real, dimension(ilev) :: gvf
  integer :: icd
  integer :: idr
  integer :: k1chem
  integer :: k1co2s
  integer :: k2co2s
  real, dimension(ilev) :: o2vf
  real, dimension(ilev) :: ovf
  real :: pcd
  real :: pdr
  real, dimension(ilev) :: pvf
  real, dimension(ilev) :: to2
  real, dimension(ilev) :: wch4l
  real, dimension(ilev) :: wchem
  real, dimension(ilev) :: wco2s
  real, dimension(ilev) :: wco2st
  real, dimension(ilev) :: wo3l
  real, dimension(ilev) :: wwvl3
  real, dimension(ilev) :: wwvs2
  real, dimension(ilev) :: wwvs3
  real :: x1chem
  real :: x2chem
  real, dimension(ilev) :: xvf
  !
  !     * from thermdat2:
  !
  common /therdat/ xvf, pvf, o2vf, cn2vf, &
                  ovf, amuvf, cpvf, gvf, &
                  co2vf
  common /thersh/ effh, effsrc, to2, &
                 effo2nir
  common /chhdat/ x1chem, x2chem, dxchem, wchem, k1chem
  common /radidx/ wwvs2, wwvs3, &
                 wco2s, wco2st, &
                 wwvl3, wch4l, wo3l, &
                 k1co2s, k2co2s
  !
  !     * from precl:
  !
  common /vfclpr/ pdr(3,67),pcd(3,ilev),idr(67),icd(ilev)

end module mamrad_sizes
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
