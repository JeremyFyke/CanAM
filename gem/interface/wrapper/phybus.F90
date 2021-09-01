
module phybus
   public
   save

#define PHYVARSDCL
#include "phyvars.inc"

   real, pointer :: entbus(:,:) => null()
   real, pointer :: dynbus(:,:) => null()
   real, pointer :: perbus(:,:) => null()
   real, pointer :: volbus(:,:) => null()

end module phybus

