!>\file generate_random_seed.F90
!>\brief Generate random seeds.
!!
!! @author Minwei QIAN Summer (2017) and  Deji Akingunola (2021)
!
!
 subroutine generate_random_seed(kount)
   use phy_put_mod,    only: phy_put
   use phygridmap,     only: l_minx => phy_lcl_i0, l_maxx => phy_lcl_in, &
                             l_miny => phy_lcl_j0, l_maxy => phy_lcl_jn
   use phys_parm_defs, only: pp_rdm_num_pert
   implicit none

    integer, intent(in) :: kount

   integer :: i, j, k, istat
   integer :: n_size
   real, parameter :: R_MAX = 2.0**30, R_ONE = 1.0
   integer, dimension(:),     allocatable :: iseed
   real,    dimension(:,:,:), pointer     :: F_ran

   call random_seed (SIZE = n_size)
   allocate (iseed(n_size))

   iseed(:) = abs(kount) * 2 + 2 + pp_rdm_num_pert
   call random_seed(PUT = iseed(1:n_size))

   allocate(F_ran(l_minx:l_maxx, l_miny:l_maxy, 4))
   call random_number(F_ran(:, :, :))

   F_ran(l_minx:l_maxx, l_miny:l_maxy, :) = F_ran(l_minx:l_maxx, l_miny:l_maxy, :) * R_MAX

   F_ran(:, :, :) = max(F_ran(:, :, :), R_ONE)
   F_ran(:, :, :) = max(F_ran(:, :, :), R_ONE)

   istat = phy_put(F_ran, 'RSEEDROW', F_npath='V', F_bpath='P', F_quiet=.false.)

   return
 end subroutine generate_random_seed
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
