! Macros used to define a number of array operations

#undef MKARR1DN
#undef MKARR2DN
#undef MKARR3DN
#undef MKARR4DN
#undef MKSARR2DN
#undef MKSARR3DN
#undef MKINTARR
#undef MKINTARR3D

#undef IF_BLOCK
#undef IF_BLOCK_END

#if defined(PHYARRDCL)

#  define IF_BLOCK(OPTION)
#  define IF_BLOCK_END(OPTION)

#  if defined(_DYNAMIC_ALLOCATION) || defined(_POINTER_ASSIGNMENT) || defined(ECCCGEM)
#    define MKARR1DN(PNAME,PTAR,NI) real, dimension(:), ALLOCABLE_ :: PNAME
#    define MKARR2DN(PNAME,PTAR,NI,NK) real, dimension(:,:), ALLOCABLE_ :: PNAME
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) real, dimension(:,:,:), ALLOCABLE_ :: PNAME
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) real, dimension(:,:,:,:), ALLOCABLE_ :: PNAME
#    define MKINTARR(PNAME, PTAR,NI,NK) integer, dimension(:,:), ALLOCABLE_ :: PNAME
#    define MKINTARR3D(PNAME, PTAR,NI,NK,NN) integer, dimension(:,:,:), ALLOCABLE_ :: PNAME

#    define MKSARR2DN(PNAME,PTAR,NI,NK) real, dimension(:,:), ALLOCABLE_ :: PNAME
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) real, dimension(:,:,:), ALLOCABLE_ :: PNAME

#  else
#    define MKARR1DN(PNAME,PTAR,NI) real, dimension(NI) :: PNAME
#    define MKARR2DN(PNAME,PTAR,NI,NK) real, dimension(NI,NK) :: PNAME
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) real, dimension(NI,NK,NN) :: PNAME
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) real, dimension(NI,NK,NN,NM) :: PNAME
#    define MKINTARR(PNAME, PTAR,NI,NK) integer, dimension(NI,NK) :: PNAME
#    define MKINTARR3D(PNAME, PTAR,NI,NK,NN) integer, dimension(NI,NK,NN) :: PNAME

#    define MKSARR2DN(PNAME,PTAR,NI,NK) real, dimension(NI,NK) :: PNAME
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) real, dimension(NI,NK,NN) :: PNAME

#  endif

#elif defined(PAKARRDCL)

#  define IF_BLOCK(OPTION)
#  define IF_BLOCK_END(OPTION)

#  define MKARR1DN(PNAME,PTAR,NI) real, dimension(:), allocatable, target :: PTAR
#  define MKARR2DN(PNAME,PTAR,NI,NK) real, dimension(:,:), allocatable, target :: PTAR
#  define MKARR3DN(PNAME,PTAR,NI,NK,NN) real, dimension(:,:,:), allocatable, target :: PTAR
#  define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) real, dimension(:,:,:,:), allocatable, target :: PTAR
#  define MKINTARR(PNAME, PTAR,NI,NK) integer, dimension(:,:), allocatable, target :: PTAR
#  define MKINTARR3D(PNAME, PTAR,NI,NK,NN) integer, dimension(:,:,:), allocatable, target :: PTAR

#  define MKSARR2DN(PNAME,PTAR,NI,NK) real, dimension(:,:), allocatable, target :: PTAR
#  define MKSARR3DN(PNAME,PTAR,NI,NK,NN) real, dimension(:,:,:), allocatable, target :: PTAR

#else

#  define IF_BLOCK(OPTION) if ( OPTION ) then
#  define IF_BLOCK_END(OPTION) endif

#  if defined(POINT_)

#    define MKARR1DN(PNAME,PTAR,NI) nullify(pa%PNAME); pa%PNAME(il1:il2) => PTAR(ioff1:ioff2)
#    define MKARR2DN(PNAME,PTAR,NI,NK) nullify(pa%PNAME); pa%PNAME(il1:il2,1:NK) => PTAR(ioff1:ioff2,:)
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) nullify(pa%PNAME); pa%PNAME(il1:il2,1:NK,1:NN) => PTAR(ioff1:ioff2,:,:)
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) nullify(pa%PNAME); pa%PNAME(il1:il2,1:NK,1:NN,1:NM) => PTAR(ioff1:ioff2,:,:,:)
#    define MKINTARR(PNAME,PTAR,NI,NK) nullify(pa%PNAME); pa%PNAME(il1:il2,1:NK) => PTAR(ioff1:ioff2,:)
#    define MKINTARR3D(PNAME,PTAR,NI,NK,NN) nullify(pa%PNAME); pa%PNAME(il1:il2,1:NK,1:NN) => PTAR(ioff1:ioff2,:,:)

#    define MKSARR2DN(PNAME,PTAR,NI,NK) allocate(pa%PNAME(NI,NK)) ; pa%PNAME(il1:il2,1:NK) = SPREAD(PTAR(ioffz+il1z,:),1,nil)
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) allocate(pa%PNAME(NI,NK,NN)) ; pa%PNAME(il1:il2,1:NK,1:NN) = SPREAD(PTAR(ioffz+il1z,:,:),1,nil)

#  elif defined(ASSIGN_)
#    define MKARR1DN(PNAME,PTAR,NI) pa%PNAME(il1:il2) = PTAR(ioff1:ioff2)
#    define MKARR2DN(PNAME,PTAR,NI,NK) pa%PNAME(il1:il2,1:NK) = PTAR(ioff1:ioff2,:)
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) pa%PNAME(il1:il2,1:NK,1:NN) = PTAR(ioff1:ioff2,:,:)
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) pa%PNAME(il1:il2,1:NK,1:NN,1:NM) = PTAR(ioff+il1:ioff+il2,:,:,:)
#    define MKSARR2DN(PNAME,PTAR,NI,NK) pa%PNAME(il1:il2,1:NK) = SPREAD(PTAR(ioffz+il1z,:),1,nil)
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) pa%PNAME(il1:il2,1:NK,1:NN) = SPREAD(PTAR(ioffz+il1z,:,:),1,nil)
#    define MKINTARR(PNAME,PTAR,NI,NK) pa%PNAME(il1:il2,1:NK) = PTAR(ioff1:ioff2,:)
#    define MKINTARR3D(PNAME,PTAR,NI,NK,NN) pa%PNAME(il1:il2,1:NK,1:NN) = PTAR(ioff1:ioff2,:,:)

#  elif defined(PACK_)
#    define MKARR1DN(PNAME,PTAR,NI) PTAR(ioff1:ioff2) = pa%PNAME(il1:il2)
#    define MKARR2DN(PNAME,PTAR,NI,NK) PTAR(ioff1:ioff2,:) = pa%PNAME(il1:il2,1:NK)
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) PTAR(ioff1:ioff2,:,:) = pa%PNAME(il1:il2,1:NK,1:NN)
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) PTAR(ioff1:ioff2,:,:,:) = pa%PNAME(il1:il2,1:NK,1:NN,1:NM)
#    define MKSARR2DN(PNAME,PTAR,NI,NK) PTAR(ioffz+il1z,:) = pa%PNAME(il1,1:NK)
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) PTAR(ioffz+il1z,:,:) = pa%PNAME(il1,1:NK,1:NN)
#    define MKINTARR(PNAME,PTAR,NI,NK) PTAR(ioff1:ioff2,:) = pa%PNAME(il1:il2,1:NK)
#    define MKINTARR3D(PNAME,PTAR,NI,NK,NN) PTAR(ioff1:ioff2,:,:) = pa%PNAME(il1:il2,1:NK,1:NN)

#  elif defined(ALLOC_)
#    define MKARR1DN(PNAME,PTAR,NI) allocate(pa%PNAME(NI))
#    define MKARR2DN(PNAME,PTAR,NI,NK) allocate(pa%PNAME(NI,NK))
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) allocate(pa%PNAME(NI,NK,NN))
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) allocate(pa%PNAME(NI,NK,NN,NM))
#    define MKSARR2DN(PNAME,PTAR,NI,NK) allocate(pa%PNAME(NI,NK))
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) allocate(pa%PNAME(NI,NK,NN))
#    define MKINTARR(PNAME,PTAR,NI,NK) allocate(pa%PNAME(NI,NK))
#    define MKINTARR3D(PNAME,PTAR,NI,NK,NN) allocate(pa%PNAME(NI,NK,NN))

#  elif defined(DEALLOC_)
#    define MKARR1DN(PNAME,PTAR,NI) deallocate(pa%PNAME)
#    define MKARR2DN(PNAME,PTAR,NI,NK) deallocate(pa%PNAME)
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) deallocate(pa%PNAME)
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) deallocate(pa%PNAME)
#    define MKSARR2DN(PNAME,PTAR,NI,NK) deallocate(pa%PNAME)
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) deallocate(pa%PNAME)
#    define MKINTARR(PNAME,PTAR,NI,NK) deallocate(pa%PNAME)
#    define MKINTARR3D(PNAME,PTAR,NI,NK,NN) deallocate(pa%PNAME)

#  elif defined(PAKALLOC_)
#    define MKARR1DN(PNAME,PTAR,NI) allocate(PTAR(ip0j))
#    define MKARR2DN(PNAME,PTAR,NI,NK) allocate(PTAR(ip0j,NK))
#    define MKARR3DN(PNAME,PTAR,NI,NK,NN) allocate(PTAR(ip0j,NK,NN))
#    define MKARR4DN(PNAME,PTAR,NI,NK,NN,NM) allocate(PTAR(ip0j,NK,NN,NM))
#    define MKSARR2DN(PNAME,PTAR,NI,NK) allocate(PTAR(ip0jz,NK))
#    define MKSARR3DN(PNAME,PTAR,NI,NK,NN) allocate(PTAR(ip0jz,NK,NN))
#    define MKINTARR(PNAME,PTAR,NI,NK) allocate(PTAR(ip0j,NK))
#    define MKINTARR3D(PNAME,PTAR,NI,NK,NN) allocate(PTAR(ip0j,NK,NN))

#  endif

#endif
