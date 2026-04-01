
module phybus
   public
   save

#define PHYBUSINDDCL
#include "array_operations.inc"
#include "phys_arrays.inc"
#include "phyvars_gem_extras.inc"

   integer, dimension(:), allocatable :: tr_bus_offset
   integer, dimension(:), allocatable :: sfrc_offset
   integer, dimension(:), allocatable :: xlm_offset

end module phybus

