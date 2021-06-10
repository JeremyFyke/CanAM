! Define default values for macros here
#define IS_DYNAMIC .false.
#define IS_POINTER .false.
#define IS_STATIC  .false.

#if defined(_DYNAMIC_ALLOCATION) || defined(_POINTER_ASSIGNMENT)
#  define FOUR_DIM_ :
#  define TWO_DIM_  :
#  define PLUS_TWO
#  define PLUS_ONE
#  define NRFP_DIM_    :
#  define ILEV_DIM_   :
#  define ILG_DIM_    :
#  define ILEV_DIM_PLUS_TWO   :
#  define ILGZ_DIM_   :
#  define IM_DIM_     :
#  define NRMFLD_DIM_ :
#  define LEVSA_DIM_  :
#  define NBS_DIM_    :
#  define NTRAC_DIM_  :
#  define NTLD_DIM_   :
#  define ICTEM_DIM_  :
#  define ICTEM_DIM_PLUS_ONE  :
#  define ICAN_DIM_   :
#  define ICAN_DIM_PLUS_ONE :
#  define IGND_DIM_   :
#  define ISAINTT_DIM_ :
#  define KEXTT_DIM_  :
#  define ISDUST_DIM_ :
#  define ISDIAG_DIM_ :
#  define ISDNUM_DIM_ :
#  define KINTT_DIM_  :
#  define LEVOZ_DIM_  :
#  define LEVOZC_DIM_ :
#  define LEVWF_DIM_  :
#  define LEVAIR_DIM_ :
#  define NLKLM_DIM_  :
#  define NRFP_DIM_   :
#  define NBL_DIM_    :
#  define LEVOX_DIM_  :
!  Define the correct attribute for arrays
#  ifdef _DYNAMIC_ALLOCATION
#    define ALLOCABLE_ ,allocatable
#    define IS_DYNAMIC .true.
#  endif
#  ifdef _POINTER_ASSIGNMENT
#    define ALLOCABLE_ ,pointer
#    define IS_POINTER .true.
#  endif

#else
#  define IS_STATIC .true.
#  include "cppdef_sizes.h"
#  define FOUR_DIM_ 4
#  define TWO_DIM_ 2
#  define ALLOC_ !
#  define ALLOCABLE_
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

