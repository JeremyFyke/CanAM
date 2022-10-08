
module phybus
   public
   save

#define PHYBUSINDDCL
#include "array_operations.inc"
#include "phys_arrays.inc"
#include "phyvars_gem_extras.inc"

   integer, dimension(:), allocatable :: tr_bus_offset

   real, pointer :: entbus(:,:) => null()
   real, pointer :: dynbus(:,:) => null()
   real, pointer :: perbus(:,:) => null()
   real, pointer :: volbus(:,:) => null()

end module phybus

