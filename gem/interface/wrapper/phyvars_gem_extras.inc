#ifdef PHYBUSINDDCL

#define PHYVAR2D(NAME, DESC) integer :: NAME = 0
#define PHYVAR3D(NAME, DESC) integer :: NAME = 0

#else

#define PHYVAR2D(NAME, DESC) call gesdict(ni, nk, NAME, DESC)
#define PHYVAR3D(NAME, DESC) call gesdict(ni, nk, NAME, DESC)

#endif


! BUS DYN
  PHYVAR3D(gz_moins,          'VN=PW_GZ:M     ;ON=GZM  ;VD=Geopotential at t-dt on momentum levels        ;VS=M  ;VB=d1' )

  PHYVAR3D(huphytd ,          'VN=phytd_hu    ;ON=QPHY ;VD=Total Q tendency due to physics                ;VS=T  ;VB=v0' )
  PHYVAR3D(huplus  ,          'VN=TR/HU:P     ;ON=UH   ;VD=Specific humidity at t+dt                      ;VS=T  ;VB=d1;IN=HU')

  PHYVAR3D(sigm    ,          'VN=PW_PM:P     ;ON=SL   ;VD=Sigma momentum values at t+dt                  ;VS=M  ;VB=d1' )
  PHYVAR3D(sigt    ,          'VN=PW_PT:P     ;ON=SIGT ;VD=Sigma thermo values at t+dt                    ;VS=T  ;VB=d1' )

  PHYVAR3D(tphytd  ,          'VN=phytd_tt    ;ON=TPHY ;VD=Total T tendency due to physics                ;VS=T  ;VB=v0' )
  PHYVAR3D(tplus   ,          'VN=PW_TT:P     ;ON=2T   ;VD=Temperature at t+dt                            ;VS=T  ;VB=d1;IN=TT')

  PHYVAR3D(uphytd  ,          'VN=phytd_uu    ;ON=UPHY ;VD=Total U tendency due to physics                ;VS=M  ;VB=v0' )
  PHYVAR3D(uplus   ,          'VN=PW_UU:P     ;ON=UP   ;VD=Wind speed along-x at t+dt                     ;VS=M  ;VB=d1;IN=UU')

  PHYVAR3D(vphytd  ,          'VN=phytd_vv    ;ON=VPHY ;VD=Total V tendency due to physics                ;VS=M  ;VB=v0' )
  PHYVAR3D(vplus   ,          'VN=PW_VV:P     ;ON=VP   ;VD=Wind speed along-y at t+dt                     ;VS=M  ;VB=d1;IN=VV')
  PHYVAR3D(wplus   ,          'VN=PW_WZ:P     ;ON=WP   ;VD=Wind speed along-z at t+dt                     ;VS=T  ;VB=d1;IN=WW')

  PHYVAR2D(me_moins,          'VN=PW_ME:M     ;ON=MEM  ;VD=Driver topography at t-dt                      ;VS=A  ;VB=d1')
  PHYVAR2D(p0_plus ,          'VN=PW_P0:P     ;ON=P0P  ;VD=Driver surface pressure at t+dt                ;VS=A  ;VB=d1; MIN=0')

  PHYVAR2D(tdiag    ,         'VN=tdiag       ;ON=TJ   ;VD=Diagnostic screen level temperature            ;VS=A  ;VB=p0' )
  PHYVAR2D(qdiag    ,         'VN=qdiag       ;ON=DQ   ;VD=Diagnostic screen level humidity               ;VS=A  ;VB=p0' )
  PHYVAR2D(udiag    ,         'VN=udiag       ;ON=UD   ;VD=Diagnostic anemometer-level zonal wind         ;VS=A  ;VB=p0' )
  PHYVAR2D(vdiag    ,         'VN=vdiag       ;ON=VD   ;VD=Diagnostic anemometer-level meridional wind    ;VS=A  ;VB=p0' )
  PHYVAR2D(dlat    ,          'VN=dlat        ;ON=LA   ;VD=Latitude                                       ;VS=A  ;VB=p0' )
  PHYVAR2D(dlon    ,          'VN=dlon        ;ON=LO   ;VD=Longitude                                      ;VS=A  ;VB=p0' )
  PHYVAR2D(dxdy    ,          'VN=dxdy        ;ON=DX   ;VD=Area of each model grid tile                   ;VS=A  ;VB=p0' )
  PHYVAR2D(tdmask  ,          'VN=tdmask      ;ON=MPTD ;VD=Horizontal weight for tendency application     ;VS=A  ;VB=p0' )
  PHYVAR2D(grdmask ,          'VN=grdmask     ;ON=GMSK ;VD=Grid cell mask - Panel weights - for YY      ;VS=A  ;VB=p0' )

IF_BLOCK(cplocn_l)
  PHYVAR2D(cpl_sst ,          'VN=CPL_SST     ;ON=SSTC ;VD=SST received from the coupler in coupled mode  ;VS=A  ;VB=p0' )
  PHYVAR2D(cpl_gti ,          'VN=CPL_GTI     ;ON=SSTC ;VD=GTIO received from the coupler in coupled mode ;VS=A  ;VB=p0' )
  PHYVAR2D(cpl_sno ,          'VN=CPL_SNO     ;ON=SSTC ;VD=Snow water from sea ice from the coupler       ;VS=A  ;VB=p0' )
IF_BLOCK_ELSE
  PHYVAR2D(wrk_sst ,          'VN=WRK_SST     ;ON=SSTW ;VD=Working bus for reading sst                    ;VS=A  ;VB=p1 ;IN=GT' )
IF_BLOCK_END

! BUS ENT

  PHYVAR2D(sic_ent ,          'VN=SIC_ENT     ;ON=SICW ;VD=Entry bus for reading sic                      ;VS=A  ;VB=e1 ;IN=SIC0' )

  PHYVAR2D(sicn_ent,          'VN=SICN_ENT    ;ON=SCNW ;VD=Entry bus for reading sicn                     ;VS=A  ;VB=e1 ;IN=SCN0' )

IF_BLOCK(lndcvrmod == 12345)
  PHYVAR2D(frac_ent,          'VN=FRAC_ENT    ;ON=FRAC ;VD=Fractional coverage of CTEM PFTs  ;VS=A*'//C_NTLD_ICTEM//'  ;VB=e1 ;IN=FRAC' )
IF_BLOCK_END
!

! Temporary work-around for the issue in reading the extraneous number lake temperature levels
  PHYVAR3D(n_tlakrow1, 'VN=TLAK1     ;ON=TLA1 ;VD=Part 1-Temperature profile of unresolved lake tile [K] ;VS=A*40  ;VB=p0' )
  PHYVAR3D(n_tlakrow2, 'VN=TLAK2     ;ON=TLA2 ;VD=Part 2-Temperature profile of unresolved lake tile [K] ;VS=A*40  ;VB=p0' )
  PHYVAR3D(n_tlakrow3, 'VN=TLAK3     ;ON=TLA3 ;VD=Part 3-Temperature profile of unresolved lake tile [K] ;VS=A*40  ;VB=p0' )
  PHYVAR3D(n_tlakrow4, 'VN=TLAK4     ;ON=TLA4 ;VD=Part 4-Temperature profile of unresolved lake tile [K] ;VS=A*40  ;VB=p0' )
  PHYVAR3D(n_tlakrow5, 'VN=TLAK5     ;ON=TLA5 ;VD=Part 5-Temperature profile of unresolved lake tile [K] ;VS=A*40  ;VB=p0' )

IF_BLOCK(options%explvol .and. ivtau == 2)
! Work-around for issues in reading multi-level explosive volcano optics input, when 'LEVSA'
! is greater than number of model levels
!!NOTE: The order below is very important for the physics array points in phys_array_constructor.F90
  PHYVAR3D(n_swe1_rol, 'VN= SWE1_ROL ;ON=SWE1 ;VD=  SWE1_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_swe2_rol, 'VN= SWE2_ROL ;ON=SWE2 ;VD=  SWE2_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_swe3_rol, 'VN= SWE3_ROL ;ON=SWE3 ;VD=  SWE3_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_swe4_rol, 'VN= SWE4_ROL ;ON=SWE4 ;VD=  SWE4_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')

  PHYVAR3D(n_sws1_rol, 'VN= SWS1_ROL ;ON=SWS1 ;VD=  SWS1_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_sws2_rol, 'VN= SWS2_ROL ;ON=SWS2 ;VD=  SWS2_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_sws3_rol, 'VN= SWS3_ROL ;ON=SWS3 ;VD=  SWS3_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_sws4_rol, 'VN= SWS4_ROL ;ON=SWS4 ;VD=  SWS4_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')

  PHYVAR3D(n_swg1_rol, 'VN= SWG1_ROL ;ON=SWG1 ;VD=  SWG1_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_swg2_rol, 'VN= SWG2_ROL ;ON=SWG2 ;VD=  SWG2_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_swg3_rol, 'VN= SWG3_ROL ;ON=SWG3 ;VD=  SWG3_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_swg4_rol, 'VN= SWG4_ROL ;ON=SWG4 ;VD=  SWG4_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')

  PHYVAR3D(n_lwe1_rol, 'VN= LWE1_ROL ;ON=LWE1 ;VD=  LWE1_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lwe2_rol, 'VN= LWE2_ROL ;ON=LWE2 ;VD=  LWE2_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lwe3_rol, 'VN= LWE3_ROL ;ON=LWE3 ;VD=  LWE3_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lwe4_rol, 'VN= LWE4_ROL ;ON=LWE4 ;VD=  LWE4_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lwe5_rol, 'VN= LWE5_ROL ;ON=LWE5 ;VD=  LWE5_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lwe6_rol, 'VN= LWE6_ROL ;ON=LWE6 ;VD=  LWE6_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lwe7_rol, 'VN= LWE7_ROL ;ON=LWE7 ;VD=  LWE7_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lwe8_rol, 'VN= LWE8_ROL ;ON=LWE8 ;VD=  LWE8_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lwe9_rol, 'VN= LWE9_ROL ;ON=LWE9 ;VD=  LWE9_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')

  PHYVAR3D(n_lws1_rol, 'VN= LWS1_ROL ;ON=LWS1 ;VD=  LWS1_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lws2_rol, 'VN= LWS2_ROL ;ON=LWS2 ;VD=  LWS2_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lws3_rol, 'VN= LWS3_ROL ;ON=LWS3 ;VD=  LWS3_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lws4_rol, 'VN= LWS4_ROL ;ON=LWS4 ;VD=  LWS4_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lws5_rol, 'VN= LWS5_ROL ;ON=LWS5 ;VD=  LWS5_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lws6_rol, 'VN= LWS6_ROL ;ON=LWS6 ;VD=  LWS6_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lws7_rol, 'VN= LWS7_ROL ;ON=LWS7 ;VD=  LWS7_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lws8_rol, 'VN= LWS8_ROL ;ON=LWS8 ;VD=  LWS8_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lws9_rol, 'VN= LWS9_ROL ;ON=LWS9 ;VD=  LWS9_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
!
  PHYVAR3D(n_sle1_row, 'VN= SLE1_ROW ;ON=SLE1 ;VD=  SLE1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_sle2_row, 'VN= SLE2_ROW ;ON=SLE2 ;VD=  SLE2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_sle3_row, 'VN= SLE3_ROW ;ON=SLE3 ;VD=  SLE3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_sle4_row, 'VN= SLE4_ROW ;ON=SLE4 ;VD=  SLE4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')

  PHYVAR3D(n_sls1_row, 'VN= SLS1_ROW ;ON=SLS1 ;VD=  SLS1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_sls2_row, 'VN= SLS2_ROW ;ON=SLS2 ;VD=  SLS2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_sls3_row, 'VN= SLS3_ROW ;ON=SLS3 ;VD=  SLS3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_sls4_row, 'VN= SLS4_ROW ;ON=SLS4 ;VD=  SLS4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')

  PHYVAR3D(n_slg1_row, 'VN= SLG1_ROW ;ON=SLG1 ;VD=  SLG1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_slg2_row, 'VN= SLG2_ROW ;ON=SLG2 ;VD=  SLG2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_slg3_row, 'VN= SLG3_ROW ;ON=SLG3 ;VD=  SLG3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_slg4_row, 'VN= SLG4_ROW ;ON=SLG4 ;VD=  SLG4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')

  PHYVAR3D(n_lle1_row, 'VN= LLE1_ROW ;ON=LLE1 ;VD=  LLE1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lle2_row, 'VN= LLE2_ROW ;ON=LLE2 ;VD=  LLE2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lle3_row, 'VN= LLE3_ROW ;ON=LLE3 ;VD=  LLE3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lle4_row, 'VN= LLE4_ROW ;ON=LLE4 ;VD=  LLE4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lle5_row, 'VN= LLE5_ROW ;ON=LLE5 ;VD=  LLE5_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lle6_row, 'VN= LLE6_ROW ;ON=LLE6 ;VD=  LLE6_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lle7_row, 'VN= LLE7_ROW ;ON=LLE7 ;VD=  LLE7_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lle8_row, 'VN= LLE8_ROW ;ON=LLE8 ;VD=  LLE8_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lle9_row, 'VN= LLE9_ROW ;ON=LLE9 ;VD=  LLE9_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')

  PHYVAR3D(n_lls1_row, 'VN= LLS1_ROW ;ON=LLS1 ;VD=  LLS1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lls2_row, 'VN= LLS2_ROW ;ON=LLS2 ;VD=  LLS2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lls3_row, 'VN= LLS3_ROW ;ON=LLS3 ;VD=  LLS3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lls4_row, 'VN= LLS4_ROW ;ON=LLS4 ;VD=  LLS4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lls5_row, 'VN= LLS5_ROW ;ON=LLS5 ;VD=  LLS5_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lls6_row, 'VN= LLS6_ROW ;ON=LLS6 ;VD=  LLS6_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lls7_row, 'VN= LLS7_ROW ;ON=LLS7 ;VD=  LLS7_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lls8_row, 'VN= LLS8_ROW ;ON=LLS8 ;VD=  LLS8_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lls9_row, 'VN= LLS9_ROW ;ON=LLS9 ;VD=  LLS9_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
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
