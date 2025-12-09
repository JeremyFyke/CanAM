#ifdef PHYBUSINDDCL

#define PHYVAR2D(NAME, DESC) integer :: NAME = 0
#define PHYVAR3D(NAME, DESC) integer :: NAME = 0

#else

#define PHYVAR2D(NAME, DESC) call gesdict(ni, nk, NAME, DESC)
#define PHYVAR3D(NAME, DESC) call gesdict(ni, nk, NAME, DESC)

#endif


! BUS DYN
  PHYVAR3D(gz_moins,    'VN=PW_GZ:M  ;ON=GZM  ;VD=Geopotential at t-dt on momentum levels        ;VS=M  ;VB=d1' )

  PHYVAR3D(huplus  ,    'VN=TR/HU:P  ;ON=UH   ;VD=Specific humidity at t+dt                      ;VS=T  ;VB=d1;IN=HU')

  PHYVAR3D(sigm    ,    'VN=PW_PM:P  ;ON=SL   ;VD=Sigma momentum values at t+dt                  ;VS=M  ;VB=d1' )
  PHYVAR3D(sigt    ,    'VN=PW_PT:P  ;ON=SIGT ;VD=Sigma thermo values at t+dt                    ;VS=T  ;VB=d1' )

  PHYVAR3D(tplus   ,    'VN=PW_TT:P  ;ON=2T   ;VD=Temperature at t+dt                            ;VS=T  ;VB=d1;IN=TT')

  PHYVAR3D(uplus   ,    'VN=PW_UU:P  ;ON=UP   ;VD=Wind speed along-x at t+dt                     ;VS=M  ;VB=d1;IN=UU')

  PHYVAR3D(vplus   ,    'VN=PW_VV:P  ;ON=VP   ;VD=Wind speed along-y at t+dt                     ;VS=M  ;VB=d1;IN=VV')
  PHYVAR3D(wplus   ,    'VN=PW_WZ:P  ;ON=WP   ;VD=Wind speed along-z at t+dt                     ;VS=T  ;VB=d1;IN=WW')

  PHYVAR2D(me_moins,    'VN=PW_ME:M  ;ON=MEM  ;VD=Driver topography at t-dt                      ;VS=A  ;VB=d1')
  PHYVAR2D(p0_plus ,    'VN=PW_P0:P  ;ON=P0P  ;VD=Driver surface pressure at t+dt                ;VS=A  ;VB=d1; MIN=0')

  PHYVAR2D(tdiag    ,   'VN=tdiag    ;ON=TJ   ;VD=Diagnostic screen level temperature            ;VS=A  ;VB=p0' )
  PHYVAR2D(qdiag    ,   'VN=qdiag    ;ON=DQ   ;VD=Diagnostic screen level humidity               ;VS=A  ;VB=p0' )
  PHYVAR2D(udiag    ,   'VN=udiag    ;ON=UD   ;VD=Diagnostic anemometer-level zonal wind         ;VS=A  ;VB=p0' )
  PHYVAR2D(vdiag    ,   'VN=vdiag    ;ON=VD   ;VD=Diagnostic anemometer-level meridional wind    ;VS=A  ;VB=p0' )
  PHYVAR2D(dlat    ,    'VN=dlat     ;ON=LA   ;VD=Latitude                                       ;VS=A  ;VB=p0' )
  PHYVAR2D(dlon    ,    'VN=dlon     ;ON=LO   ;VD=Longitude                                      ;VS=A  ;VB=p0' )
  PHYVAR2D(dxdy    ,    'VN=dxdy     ;ON=DX   ;VD=Area of each model grid tile                   ;VS=A  ;VB=p0' )
  PHYVAR2D(tdmask  ,    'VN=tdmask   ;ON=MPTD ;VD=Horizontal weight for tendency application     ;VS=A  ;VB=p0' )
  PHYVAR2D(grdmask ,    'VN=grdmask  ;ON=GMSK ;VD=Grid cell mask - Panel weights - for YY        ;VS=A  ;VB=p0' )

IF_BLOCK(cplocn_l)
  PHYVAR2D(cpl_sst ,    'VN=CPL_SST  ;ON=SSTC ;VD=SST received from the coupler in coupled mode  ;VS=A  ;VB=p0' )
  PHYVAR2D(cpl_gti ,    'VN=CPL_GTI  ;ON=SSTC ;VD=GTIO received from the coupler in coupled mode ;VS=A  ;VB=p0' )
  PHYVAR2D(cpl_sno ,    'VN=CPL_SNO  ;ON=SSTC ;VD=Snow water from sea ice from the coupler       ;VS=A  ;VB=p0' )
IF_BLOCK_ELSE
  PHYVAR2D(wrk_sst ,    'VN=AMIP_SST ;ON=SST  ;VD=Working bus for reading SST                    ;VS=A  ;VB=p1' )
IF_BLOCK_END

IF_BLOCK(index(Bcor_cabcor_S, 'u') > 0)
  PHYVAR3D(biasu,       'VN=BIASU    ;ON=BASU ;VD=bias for u   ;VS=M        ;VB=p1; IN=BCUU' )
IF_BLOCK_END
IF_BLOCK(index(Bcor_cabcor_S, 'v') > 0)
  PHYVAR3D(biasv,       'VN=BIASV    ;ON=BASV ;VD=bias for v   ;VS=M        ;VB=p1; IN=BCVV' )
IF_BLOCK_END
IF_BLOCK(index(Bcor_cabcor_S, 't') > 0)
  PHYVAR3D(biast,       'VN=BIAST    ;ON=BAST ;VD=bias for t   ;VS=T        ;VB=p1; IN=BCTT' )
IF_BLOCK_END

! BUS ENT

  PHYVAR2D(snorow_ent , 'VN=SNO_ENT  ;ON=SNOI ;VD=Entry bus for reading [initial] snow mass      ;VS=A  ;VB=e1 ;IN=SNO' )

  PHYVAR2D(gtrow_ent ,  'VN=GT_ENT   ;ON=GT0  ;VD=Entry bus for reading initial aggregated ground temperature;VS=A;VB=e1' )

  PHYVAR2D(sic_ent ,    'VN=SIC_ENT  ;ON=SICW ;VD=Entry bus for reading sic                      ;VS=A  ;VB=e1 ;IN=SIC0' )

  PHYVAR2D(sicn_ent,    'VN=SICN_ENT ;ON=SCNW ;VD=Entry bus for reading sicn                     ;VS=A  ;VB=e1 ;IN=SCN0' )

IF_BLOCK(lndcvrmod == 12345)
  PHYVAR2D(frac_ent,    'VN=FRAC_ENT ;ON=FRAC ;VD=Fractional coverage of CTEM PFTs  ;VS=A*'//C_NTLD_ICTEM//'  ;VB=e1 ;IN=FRAC' )
IF_BLOCK_END
!

!!> \file
!!> This is an example of adding text at the end of the routine.
!!! Your detailed description of the routine can be put here, including scientific
!!! numerics, and another other important information.
!!! Doxygen should be able to translate LaTeX and it is possible to include
!!! references using "\cite", for example, \cite vonSalzen2013.
!!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!!! or in the equation environment \n
!!! (NOTE that HTML will not number the equation but it will in LaTeX),
!!! \f{equation}{
!!!  F_1=ma_1
!!! \f}
