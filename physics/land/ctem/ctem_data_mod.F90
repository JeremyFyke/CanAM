 module ctem_data
   implicit none

  !     ---------------------------------------------------------------
  !                     constants and parameters
  !
  !     note the structure of vectors which clearly shows the class
  !     pfts (along rows) and ctem sub-pfts (along columns)
  !
  !     needle leaf |  evg       dcd       ---
  !     broad leaf  |  evg   dcd-cld   dcd-dry
  !     crops       |   c3        c4       ---
  !     grasses     |   c3        c4       ---
  !
   ! product of class pfts and l2max (4 x 3 = 12)
   integer, parameter :: kk = 12

  !
  !     eta and kappa, parameters for estimating min. stem+root biomass
  !     required to support green leaf biomass. kappa is 1.6 for trees
  !     and crops, and 1.2 for grasses.
   real, dimension(kk), parameter :: eta = [10.0, 30.8, 0.00, &
                                            31.0, 50.0, 30.0, &
                                             7.0,  7.0, 0.00, &
                                             3.0,  3.0, 0.00]

   real, dimension(kk), parameter :: kappa = [1.6, 1.6, 0.0, &
                                              1.6, 1.6, 1.6, &
                                              1.6, 1.6, 0.0, &
                                              1.2, 1.2, 0.0]
  !     canopy light/nitrogen extinction coefficient
   real, dimension(kk), parameter :: kn = [0.50, 0.50, 0.00, &
                                           0.50, 0.50, 0.50, &
                                           0.40, 0.48, 0.00, &
                                           0.46, 0.44, 0.00]
  !
  !     LEAF LIFE SPAN (IN YEARS) FOR CTEM's 9 PFTs
   real, dimension(kk), parameter :: lfespany = [5.0, 1.00, 0.00, &
                                                1.75, 1.00, 1.00, &
                                                1.75, 1.75, 0.00, &
                                                1.00, 1.00, 0.00]
  !
  !     ctem can use user-specified specific leaf areas (sla) if the
  !     following specified values are greater than zero
  !
   real, dimension(kk), parameter :: specsla = [11.0, 0.0, 0.0, &
                                                 0.0, 0.0, 0.0, &
                                                 0.0, 0.0, 0.0, &
                                                 0.0, 0.0, 0.0]
  !
  !     fracbofg, parameter used to estimate lai of brown leaves. we
  !     assume that sla of brown leaves is this fraction of sla of
  !     green leaves
   real, parameter :: fracbofg = 0.55

  !     growth respiration coefficient
   real, dimension(kk), parameter :: grescoef = [0.15, 0.15, 0.00, &
                                                 0.15, 0.15, 0.15, &
                                                 0.15, 0.15, 0.00, &
                                                 0.15, 0.15, 0.00]
  !
  !     humification factor - used for transferring carbon from litter into
  !     soil c pool
  !     data humicfac/0.42, 0.42, 0.00,
  !    &              0.53, 0.48, 0.48,
  !    &              0.10, 0.10, 0.00,
  !    &              0.42, 0.42, 0.00/
  !
  !     values for cmip6 canesm5-rc1. increase humicfac by 0.04 to increase soil
  !     carbon pool a little bit
   real, dimension(kk), parameter :: humicfac = [0.46, 0.46, 0.00, &
                                                 0.57, 0.52, 0.48, &
                         !    &     0.42, 0.42, 0.00, these were the original values for crops
                                                 0.10, 0.10, 0.00, &
                                                 0.45, 0.45, 0.00]

 end module ctem_data
