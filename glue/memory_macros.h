! Define default values for macros here
#if defined(_DYNAMIC_ALLOCATION) || defined(_POINTER_ASSIGNMENT)
#  define FOUR_DIM_ 4
#  define TWO_DIM_  2
#  define PLUS_TWO
#  define PLUS_ONE
#  define ILEV_DIM_   ilev
#  define ILG_DIM_    ilg
#  define ILEV_DIM_PLUS_TWO   ilev+2
#  define ILGZ_DIM_   ilgz
#  define IM_DIM_     im
#  define NRMFLD_DIM_ nrmfld
#  define LEVSA_DIM_  levsa
#  define NBS_DIM_    nbs
#  define NTRAC_DIM_  ntrac
#  define NTLD_DIM_   ntld
#  define ICTEM_DIM_  ictem
#  define ICTEM_DIM_PLUS_ONE  ictem+1
#  define ICAN_DIM_   ican
#  define ICAN_DIM_PLUS_ONE ican+1
#  define IGND_DIM_   ignd
#  define ISAINTT_DIM_ isaintt
#  define KEXTT_DIM_  kextt
#  define ISDUST_DIM_ isdust
#  define ISDIAG_DIM_ isdiag
#  define ISDNUM_DIM_ isdnum
#  define KINTT_DIM_  kintt
#  define LEVOZ_DIM_  levoz
#  define LEVOZC_DIM_ levozc
#  define LEVWF_DIM_  levwf
#  define LEVAIR_DIM_ levair
#  define NLKLM_DIM_  nlklm
#  define NRFP_DIM_   nrfp
#  define NBL_DIM_    nbl
#  define LEVOX_DIM_  levox
!  Define the correct attribute for arrays
#  ifdef _DYNAMIC_ALLOCATION
#    define ALLOCABLE_ allocatable
#  endif
#  ifdef _POINTER_ASSIGNMENT
#    define ALLOCABLE_ pointer
#    define POINT_
#  endif

#else
#  define ALLOCABLE_
#  define ASSIGN_
#  include "cppdef_sizes.h"
#  define FOUR_DIM_ 4
#  define TWO_DIM_ 2
#  define PLUS_TWO +2
#  define PLUS_ONE +1
!   Defined in cppdef_sizes
#  define NRFP_DIM_  _PAR_NRFP
#  define ILEV_DIM_  _PAR_ILEV
#  define ILG_DIM_   _PAR_ILG
#  define ILEV_DIM_PLUS_TWO _PAR_ILEV+2
#  define LEVOZ_DIM_ _PAR_LEVOZ
#  define NTRAC_DIM_ _PAR_NTRAC
#  define NTLD_DIM_ _PAR_NTLD
#  define IM_DIM_    _PAR_NTLD+_PAR_NTLK+_PAR_NTWT
#  define NRFP_DIM_ _PAR_NRFP
#  define LEVOX_DIM_ _PAR_LEVOX
!   This is defined in msizes.F90
#  define ILGZ_DIM_  1+1
!   Defined in compar_mod
#  define NRMFLD_DIM_ 2
!   Defined in psizes_19
#  define LEVSA_DIM_ 70
!      #if defined explvol
!      # define LEVSA_DIM_ 70
!      #else
!      # define LEVSA_DIM_ 1
!      #endif
!   Defined in rdmod_mod.F
#  define NBS_DIM_ 4
#  define NBL_DIM_ 9
!   Defined in psizes_19
#  define ICTEM_DIM_ 9
#  define ICTEM_DIM_PLUS_ONE ICTEM_DIM_+1
#  define ICAN_DIM_ 4
#  define ICAN_DIM_PLUS_ONE ICAN_DIM_+1
#  define IGND_DIM_ 3
#  define LEVOZC_DIM_ 24
#  define LEVWF_DIM_ 6
#  define LEVAIR_DIM_ 25
#  define NLKLM_DIM_ 200
!   Defined in compar_mod
#  define ISAINTT_DIM_ 3
#  define KEXTT_DIM_ 4
#  define ISDUST_DIM_ 96
#  define ISDIAG_DIM_ 22
#  define ISDNUM_DIM_ 30
#  define KINTT_DIM_ 3
#endif


#undef MKARR1DN
#undef MKARR2DN
#undef MKARR3DN
#undef MKARR4DN
#undef MKARR5DN
#undef MKSARR2DN
#undef MKSARR3DN
#undef MKINTARR
#undef MKINTARR3D

#if defined(PHYARRDCL)

#  if defined(_DYNAMIC_ALLOCATION) || defined(_POINTER_ASSIGNMENT)
#    define MKARR1DN(PNAME,PTAR,NI) real, dimension(:), ALLOCABLE_ :: PNAME
#    define MKARR2DN(PNAME,PTAR,NI,NK) real, dimension(:,:), ALLOCABLE_ :: PNAME
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) real, dimension(:,:,:), ALLOCABLE_ :: PNAME
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) real, dimension(:,:,:,:), ALLOCABLE_ :: PNAME
#    define MKARR5DN(PNAME,PTAR,NI,NK,NN,NM,NP) real, dimension(:,:,:,:,:), ALLOCABLE_ :: PNAME
#    define MKSARR2DN(PNAME,PTAR,NI,NK) real, dimension(:,:), ALLOCABLE_ :: PNAME
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) real, dimension(:,:,:), ALLOCABLE_ :: PNAME
#    define MKINTARR(PNAME, PNAMEFP,NI,NK) integer, dimension(:,:), ALLOCABLE_ :: PNAME
#    define MKINTARR3D(PNAME, PNAMEFP,NI,NK,NN) integer, dimension(:,:,:), ALLOCABLE_ :: PNAME

#    define MKARR1DN_OPT(PNAME,PTAR,NI,OPTN) real, dimension(:), ALLOCABLE_ :: PNAME
#    define MKARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) real, dimension(:,:), ALLOCABLE_ :: PNAME
#    define MKARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) real, dimension(:,:,:), ALLOCABLE_ :: PNAME
#    define MKARR4DN_OPT(PNAME,PTAR,NI,NK,NN,NM,OPTN) real, dimension(:,:,:,:), ALLOCABLE_ :: PNAME
#    define MKARR5DN_OPT(PNAME,PTAR,NI,NK,NN,NM,NP,OPTN) real, dimension(:,:,:,:,:), ALLOCABLE_ :: PNAME
#    define MKSARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) real, dimension(:,:), ALLOCABLE_ :: PNAME
#    define MKSARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) real, dimension(:,:,:), ALLOCABLE_ :: PNAME
#    define MKINTARR_OPT(PNAME, PNAMEFP,NI,NK,OPTN) integer, dimension(:,:), ALLOCABLE_ :: PNAME
#    define MKINTARR3D_OPT(PNAME, PNAMEFP,NI,NK,NN,OPTN) integer, dimension(:,:,:), ALLOCABLE_ :: PNAME


#  else
#    define MKARR1DN(PNAME,PTAR,NI) real, dimension(NI) :: PNAME
#    define MKARR2DN(PNAME,PTAR,NI,NK) real, dimension(NI,NK) :: PNAME
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) real, dimension(NI,NK,NN) :: PNAME
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) real, dimension(NI,NK,NN,NM) :: PNAME
#    define MKARR5DN(PNAME,PTAR,NI,NK,NN,NM,NP) real, dimension(NI,NK,NN,NM,NP) :: PNAME
#    define MKSARR2DN(PNAME,PTAR,NI,NK) real, dimension(NI,NK) :: PNAME
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) real, dimension(NI,NK,NN) :: PNAME
#    define MKINTARR(PNAME, PNAMEFP,NI,NK) integer, dimension(NI,NK) :: PNAME
#    define MKINTARR3D(PNAME, PNAMEFP,NI,NK,NN) integer, dimension(NI,NK,NN) :: PNAME

#    define MKARR1DN_OPT(PNAME,PTAR,NI,OPTN) real, dimension(NI) :: PNAME
#    define MKARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) real, dimension(NI,NK) :: PNAME
#    define MKARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) real, dimension(NI,NK,NN) :: PNAME
#    define MKARR4DN_OPT(PNAME,PTAR,NI,NK,NN,NM,OPTN) real, dimension(NI,NK,NN,NM) :: PNAME
#    define MKARR5DN_OPT(PNAME,PTAR,NI,NK,NN,NM,NP,OPTN) real, dimension(NI,NK,NN,NM,NP) :: PNAME
#    define MKSARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) real, dimension(NI,NK) :: PNAME
#    define MKSARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) real, dimension(NI,NK,NN) :: PNAME
#    define MKINTARR_OPT(PNAME, PNAMEFP,NI,NK,OPTN) integer, dimension(NI,NK) :: PNAME
#    define MKINTARR3D_OPT(PNAME, PNAMEFP,NI,NK,NN,OPTN) integer, dimension(NI,NK,NN) :: PNAME
#  endif

#else

#  if defined(POINT_)
#    define MKARR1DN(PNAME,PTAR,NI) nullify(PNAME);  self%PNAME(1:NI) => PTAR(ioff+1:(ioff+lonp+2))
#    define MKARR2DN(PNAME,PTAR,NI,NK) nullify(PNAME);  self%PNAME(1:NI,1:NK) => PTAR(ioff+1:(ioff+lonp+2),:)
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) nullify(PNAME);  self%PNAME(1:NI,1:NK,1:NN) => PTAR(ioff+1:(ioff+lonp+2),:,:)
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) nullify(PNAME);  self%PNAME(1:NI,1:NK,1:NN,1:NM) => PTAR(ioff+1:(ioff+lonp+2),:,:,:)
#    define MKARR5DN(PNAME,PTAR,NI,NK,NN,NM,NP) nullify(PNAME);  self%PNAME(1:NI,1:NK,1:NN,1:NM,1:NP) => PTAR(ioff+1:(ioff+lonp+2),:,:,:,:)
#    define MKSARR2DN(PNAME,PTAR,NI,NK) nullify(PNAME);  self%PNAME(il1:il2,1:NK) => SPREAD(PTAR(ioffz+il1z,:),1,nil)
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) nullify(PNAME);  self%PNAME(il1:il2,1:NK,1:NN) => SPREAD(PTAR(ioffz+il1z,:,:),1,nil)
#    define MKINTARR(PNAME,PTAR,NI,NK) nullify(PNAME);  self%PNAME(1:NI,1:NK) => PTAR(ioff+1:(ioff+lonp+2),:)
#    define MKINTARR3D(PNAME,PTAR,NI,NK,NN) nullify(PNAME);  self%PNAME(1:NI,1:NK,1:NN) => PTAR(ioff+1:(ioff+lonp+2),:,:)

#    define MKARR1DN_OPT(PNAME,PTAR,NI,OPTN) nullify(PNAME); if (OPTN) self%PNAME(1:NI) => PTAR(ioff+1:(ioff+lonp+2))
#    define MKARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) nullify(PNAME); if (OPTN) self%PNAME(1:NI,1:NK) => PTAR(ioff+1:(ioff+lonp+2),:)
#    define MKARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) nullify(PNAME); if (OPTN) self%PNAME(1:NI,1:NK,1:NN) => PTAR(ioff+1:(ioff+lonp+2),:,:)
#    define MKARR4DN_OPT(PNAME,PTAR,NI,NK,NN,NM,OPTN) nullify(PNAME); if (OPTN) self%PNAME(1:NI,1:NK,1:NN,1:NM) => PTAR(ioff+1:(ioff+lonp+2),:,:,:)
#    define MKARR5DN_OPT(PNAME,PTAR,NI,NK,NN,NM,NP,OPTN) nullify(PNAME); if (OPTN) self%PNAME(1:NI,1:NK,1:NN,1:NM,1:NP) => PTAR(ioff+1:(ioff+lonp+2),:,:,:,:)
#    define MKSARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) nullify(PNAME); if (OPTN) self%PNAME(il1:il2,1:NK) => SPREAD(PTAR(ioffz+il1z,:),1,nil)
#    define MKSARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) nullify(PNAME); if (OPTN) self%PNAME(il1:il2,1:NK,1:NN) => SPREAD(PTAR(ioffz+il1z,:,:),1,nil)
#    define MKINTARR_OPT(PNAME,PTAR,NI,NK,OPTN) nullify(PNAME); if (OPTN) self%PNAME(1:NI,1:NK) => PTAR(ioff+1:(ioff+lonp+2),:)
#    define MKINTARR3D_OPT(PNAME,PTAR,NI,NK,NN,OPTN) nullify(PNAME); if (OPTN) self%PNAME(1:NI,1:NK,1:NN) => PTAR(ioff+1:(ioff+lonp+2),:,:)

#  elif defined(ASSIGN_)
#    define MKARR1DN(PNAME,PTAR,NI)  self%PNAME(il1:il2) = PTAR(ioff+il1:ioff+il2)
#    define MKARR2DN(PNAME,PTAR,NI,NK)  self%PNAME(il1:il2,1:NK) = PTAR(ioff+il1:ioff+il2,:)
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN)  self%PNAME(il1:il2,1:NK,1:NN) = PTAR(ioff+il1:ioff+il2,:,:)
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM)  self%PNAME(il1:il2,1:NK,1:NN,1:NM) = PTAR(ioff+il1:ioff+il2,:,:,:)
#    define MKARR5DN(PNAME,PTAR,NI,NK,NN,NM,NP)  self%PNAME(il1:il2,1:NK,1:NN,1:NM,1:NP) = PTAR(ioff+il1:ioff+il2,:,:,:,:)
#    define MKSARR2DN(PNAME,PTAR,NI,NK)  self%PNAME(il1:il2,1:NK) = SPREAD(PTAR(ioffz+il1z,:),1,nil)
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN)  self%PNAME(il1:il2,1:NK,1:NN) = SPREAD(PTAR(ioffz+il1z,:,:),1,nil)
#    define MKINTARR(PNAME,PTAR,NI,NK)  self%PNAME(il1:il2,1:NK) = PTAR(ioff+il1:ioff+il2,:)
#    define MKINTARR3D(PNAME,PTAR,NI,NK,NN)  self%PNAME(il1:il2,1:NK,1:NN) = PTAR(ioff+il1:ioff+il2,:,:)

#    define MKARR1DN_OPT(PNAME,PTAR,NI,OPTN) if (OPTN) self%PNAME(il1:il2) = PTAR(ioff+il1:ioff+il2)
#    define MKARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) if (OPTN) self%PNAME(il1:il2,1:NK) = PTAR(ioff+il1:ioff+il2,:)
#    define MKARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) if (OPTN) self%PNAME(il1:il2,1:NK,1:NN) = PTAR(ioff+il1:ioff+il2,:,:)
#    define MKARR4DN_OPT(PNAME,PTAR,NI,NK,NN,NM,OPTN) if (OPTN) self%PNAME(il1:il2,1:NK,1:NN,1:NM) = PTAR(ioff+il1:ioff+il2,:,:,:)
#    define MKARR5DN_OPT(PNAME,PTAR,NI,NK,NN,NM,NP,OPTN) if (OPTN) self%PNAME(il1:il2,1:NK,1:NN,1:NM,1:NP) = PTAR(ioff+il1:ioff+il2,:,:,:,:)
#    define MKSARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) if (OPTN) self%PNAME(il1:il2,1:NK) = SPREAD(PTAR(ioffz+il1z,:),1,nil)
#    define MKSARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) if (OPTN) self%PNAME(il1:il2,1:NK,1:NN) = SPREAD(PTAR(ioffz+il1z,:,:),1,nil)
#    define MKINTARR_OPT(PNAME,PTAR,NI,NK,OPTN) if (OPTN) self%PNAME(il1:il2,1:NK) = PTAR(ioff+il1:ioff+il2,:)
#    define MKINTARR3D_OPT(PNAME,PTAR,NI,NK,NN,OPTN) if (OPTN) self%PNAME(il1:il2,1:NK,1:NN) = PTAR(ioff+il1:ioff+il2,:,:)

#  elif defined(ALLOC_)
#    define MKARR1DN(PNAME,PTAR,NI)  allocate(self%PNAME(NI))
#    define MKARR2DN(PNAME,PTAR,NI,NK)  allocate(self%PNAME(NI,NK))
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN)  allocate(self%PNAME(NI,NK,NN))
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM)  allocate(self%PNAME(NI,NK,NN,NM))
#    define MKARR5DN(PNAME,PTAR,NI,NK,NN,NM,NP)  allocate(self%PNAME(NI,NK,NN,NM,NP))
#    define MKSARR2DN(PNAME,PTAR,NI,NK)  allocate(self%PNAME(NI,NK))
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN)  allocate(self%PNAME(NI,NK,NN))
#    define MKINTARR(PNAME,PTAR,NI,NK)  allocate(self%PNAME(NI,NK))
#    define MKINTARR3D(PNAME,PTAR,NI,NK,NN)  allocate(self%PNAME(NI,NK,NN))

#    define MKARR1DN_OPT(PNAME,PTAR,NI,OPTN) if (OPTN) allocate(self%PNAME(NI))
#    define MKARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) if (OPTN) allocate(self%PNAME(NI,NK))
#    define MKARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) if (OPTN) allocate(self%PNAME(NI,NK,NN))
#    define MKARR4DN_OPT(PNAME,PTAR,NI,NK,NN,NM,OPTN) if (OPTN) allocate(self%PNAME(NI,NK,NN,NM))
#    define MKARR5DN_OPT(PNAME,PTAR,NI,NK,NN,NM,NP,OPTN) if (OPTN) allocate(self%PNAME(NI,NK,NN,NM,NP))
#    define MKSARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) if (OPTN) allocate(self%PNAME(NI,NK))
#    define MKSARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) if (OPTN) allocate(self%PNAME(NI,NK,NN))
#    define MKINTARR_OPT(PNAME,PTAR,NI,NK,OPTN) if (OPTN) allocate(self%PNAME(NI,NK))
#    define MKINTARR3D_OPT(PNAME,PTAR,NI,NK,NN,OPTN) if (OPTN) allocate(self%PNAME(NI,NK,NN))

#  elif defined(DEALLOC_)
#    define MKARR1DN(PNAME,PTAR,NI)  deallocate(self%PNAME)
#    define MKARR2DN(PNAME,PTAR,NI,NK)  deallocate(self%PNAME)
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN)  deallocate(self%PNAME)
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM)  deallocate(self%PNAME)
#    define MKARR5DN(PNAME,PTAR,NI,NK,NN,NM,NP)  deallocate(self%PNAME)
#    define MKSARR2DN(PNAME,PTAR,NI,NK)  deallocate(self%PNAME)
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN)  deallocate(self%PNAME)
#    define MKINTARR(PNAME,PTAR,NI,NK)  deallocate(self%PNAME)
#    define MKINTARR3D(PNAME,PTAR,NI,NK,NN)  deallocate(self%PNAME)

#    define MKARR1DN_OPT(PNAME,PTAR,NI,OPTN) if (OPTN) deallocate(self%PNAME)
#    define MKARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) if (OPTN) deallocate(self%PNAME)
#    define MKARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) if (OPTN) deallocate(self%PNAME)
#    define MKARR4DN_OPT(PNAME,PTAR,NI,NK,NN,NM,OPTN) if (OPTN) deallocate(self%PNAME)
#    define MKARR5DN_OPT(PNAME,PTAR,NI,NK,NN,NM,NP,OPTN) if (OPTN) deallocate(self%PNAME)
#    define MKSARR2DN_OPT(PNAME,PTAR,NI,NK,OPTN) if (OPTN) deallocate(self%PNAME)
#    define MKSARR3DN_OPT(PNAME,PTAR,NI,NK,NN,OPTN) if (OPTN) deallocate(self%PNAME)
#    define MKINTARR_OPT(PNAME,PTAR,NI,NK,OPTN) if (OPTN) deallocate(self%PNAME)
#    define MKINTARR3D_OPT(PNAME,PTAR,NI,NK,NN,OPTN) if (OPTN) deallocate(self%PNAME)
#  endif

#endif
