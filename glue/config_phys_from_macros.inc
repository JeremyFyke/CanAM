# include "cppdef_config.h"
# define ENABLE(A) A=.true.
# ifdef carbon
  ENABLE(CARBON)
# endif
# ifdef mam
  ENABLE(MAM)
# endif
# ifdef cslm
  ENABLE(CSLM)
# endif
# ifdef transient_aerosol_emissions
  ENABLE(TRANSIENT_AEROSOL_EMISSIONS)
# endif
# ifdef emists
  ENABLE(EMISTS)
# endif
# ifdef explvol
  ENABLE(EXPLVOL)
# endif
# ifdef radforce
  ENABLE(RADFORCE)
# endif
# ifdef tprhs
  ENABLE(TPRHS)
# endif
# ifdef qprhs
  ENABLE(QPRHS)
# endif
# ifdef uprhs
  ENABLE(UPRHS)
# endif
# ifdef vprhs
  ENABLE(VPRHS)
# endif
# ifdef qconsave
  ENABLE(QCONSAV)
# endif
# ifdef tprhsc
  ENABLE(TPRHSC)
# endif
# ifdef qprhsc
  ENABLE(QPRHSC)
# endif
# ifdef uprhsc
  ENABLE(UPRHSC)
# endif
# ifdef vprhsc
  ENABLE(VPRHSC)
# endif
# ifdef xconsav
  ENABLE(XCONSAV)
# endif
# ifdef xprhs
  ENABLE(XPRHS)
# endif
# ifdef xprhsc
  ENABLE(XPRHSC)
# endif
# ifdef xtraconv
  ENABLE(XTRACONV)
# endif
# ifdef xtrachem
  ENABLE(XTRACHEM)
# endif
# ifdef xtrapla1
  ENABLE(XTRAPLA1)
# endif
# ifdef xtrapla2
  ENABLE(XTRAPLA2)
# endif
# ifdef xtrals
  ENABLE(XTRALS)
# endif
# ifdef aodpth
  ENABLE(AODPTH)
# endif
# ifdef use_cosp
  ENABLE(USE_COSP)
# endif
# ifdef xtradust
  ENABLE(XTRADUST)
# endif
# ifdef x01
  ENABLE(X01)
# endif
# ifdef x02
  ENABLE(X02)
# endif
# ifdef x03
  ENABLE(X03)
# endif
# ifdef x04
  ENABLE(X04)
# endif
# ifdef x05
  ENABLE(X05)
# endif
# ifdef x06
  ENABLE(X06)
# endif
# ifdef x07
  ENABLE(X07)
# endif
# ifdef x08
  ENABLE(X08)
# endif
# ifdef x09
  ENABLE(X09)
# endif
# ifdef pla
  ENABLE(PLA)
# endif
# ifdef pam
  ENABLE(PAM)
# endif
# ifdef pfrc
  ENABLE(PFRC)
# endif
# ifdef cdncfrc
  ENABLE(CDNCFRC)
# endif
# ifdef rad_flux_profs
  ENABLE(RAD_FLUX_PROFS)
# endif
# ifdef specified_co2
  ENABLE(SPECIFIED_CO2)
# endif
# ifdef with_solvar
  ENABLE(WITH_SOLVAR)
# endif
# ifdef use_mcica
  ENABLE(USE_MCICA)
# endif
# ifdef transient_ozone_concentrations
  ENABLE(TRANSIENT_OZONE_CONCENTRATIONS)
# endif
# ifdef salbtable
  ENABLE(SALBTABLE)
# endif
# ifdef salbform1
  ENABLE(SALBFORM1)
# endif
# ifdef specified_anncycle_co2_lowlev
  ENABLE(SPECIFIED_ANNCYCLE_CO2_LOWLEV)
# endif
# ifdef decoupled_bgc_co2
  ENABLE(DECOUPLED_BGC_CO2)
# endif
# ifdef use_gem
  ENABLE(USE_GEM)
# endif

#undef carbon
#undef mam
#undef cslm
#undef transient_aerosol_emissions
#undef emists
#undef explvol
#undef radforce
#undef tprhs
#undef qprhs
#undef uprhs
#undef vprhs
#undef qconsav
#undef tprhsc
#undef qprhsc
#undef uprhsc
#undef vprhsc
#undef xconsav
#undef xprhs
#undef xprhsc
#undef xtraconv
#undef xtrachem
#undef xtrapla1
#undef xtrapla2
#undef xtrals
#undef aodpth
#undef use_cosp
#undef xtradust
#undef x01
#undef x02
#undef x03
#undef x04
#undef x05
#undef x06
#undef x07
#undef x08
#undef x09
#undef pla
#undef pam
#undef pfrc
#undef cdncfrc
#undef rad_flux_profs
#undef specified_co2
#undef with_solvar
#undef use_mcica
#undef transient_ozone_concentrations
#undef salbtable
#undef salbform1
#undef specified_anncycle_co2_lowlev
#undef decoupled_bgc_co2
#undef use_gem
