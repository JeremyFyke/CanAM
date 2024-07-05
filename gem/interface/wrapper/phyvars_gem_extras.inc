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
  PHYVAR3D(n_sle1_rol, 'VN= SLE1_ROL ;ON=SLE1 ;VD=  SLE1_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_sle2_rol, 'VN= SLE2_ROL ;ON=SLE2 ;VD=  SLE2_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_sle3_rol, 'VN= SLE3_ROL ;ON=SLE3 ;VD=  SLE3_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_sle4_rol, 'VN= SLE4_ROL ;ON=SLE4 ;VD=  SLE4_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')

  PHYVAR3D(n_sls1_rol, 'VN= SLS1_ROL ;ON=SLS1 ;VD=  SLS1_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_sls2_rol, 'VN= SLS2_ROL ;ON=SLS2 ;VD=  SLS2_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_sls3_rol, 'VN= SLS3_ROL ;ON=SLS3 ;VD=  SLS3_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_sls4_rol, 'VN= SLS4_ROL ;ON=SLS4 ;VD=  SLS4_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')

  PHYVAR3D(n_slg1_rol, 'VN= SLG1_ROL ;ON=SLG1 ;VD=  SLG1_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_slg2_rol, 'VN= SLG2_ROL ;ON=SLG2 ;VD=  SLG2_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_slg3_rol, 'VN= SLG3_ROL ;ON=SLG3 ;VD=  SLG3_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_slg4_rol, 'VN= SLG4_ROL ;ON=SLG4 ;VD=  SLG4_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')

  PHYVAR3D(n_lle1_rol, 'VN= LLE1_ROL ;ON=LLE1 ;VD=  LLE1_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lle2_rol, 'VN= LLE2_ROL ;ON=LLE2 ;VD=  LLE2_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lle3_rol, 'VN= LLE3_ROL ;ON=LLE3 ;VD=  LLE3_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lle4_rol, 'VN= LLE4_ROL ;ON=LLE4 ;VD=  LLE4_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lle5_rol, 'VN= LLE5_ROL ;ON=LLE5 ;VD=  LLE5_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lle6_rol, 'VN= LLE6_ROL ;ON=LLE6 ;VD=  LLE6_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lle7_rol, 'VN= LLE7_ROL ;ON=LLE7 ;VD=  LLE7_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lle8_rol, 'VN= LLE8_ROL ;ON=LLE8 ;VD=  LLE8_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lle9_rol, 'VN= LLE9_ROL ;ON=LLE9 ;VD=  LLE9_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')

  PHYVAR3D(n_lls1_rol, 'VN= LLS1_ROL ;ON=LLS1 ;VD=  LLS1_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lls2_rol, 'VN= LLS2_ROL ;ON=LLS2 ;VD=  LLS2_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lls3_rol, 'VN= LLS3_ROL ;ON=LLS3 ;VD=  LLS3_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lls4_rol, 'VN= LLS4_ROL ;ON=LLS4 ;VD=  LLS4_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lls5_rol, 'VN= LLS5_ROL ;ON=LLS5 ;VD=  LLS5_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lls6_rol, 'VN= LLS6_ROL ;ON=LLS6 ;VD=  LLS6_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lls7_rol, 'VN= LLS7_ROL ;ON=LLS7 ;VD=  LLS7_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lls8_rol, 'VN= LLS8_ROL ;ON=LLS8 ;VD=  LLS8_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
  PHYVAR3D(n_lls9_rol, 'VN= LLS9_ROL ;ON=LLS9 ;VD=  LLS9_ROL explvol variable ;VS=A*'//C_LEVSA//' ;VB=p1')
!
  PHYVAR3D(n_swe1_row, 'VN= SWE1_ROW ;ON=SWE1 ;VD=  SWE1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_swe2_row, 'VN= SWE2_ROW ;ON=SWE2 ;VD=  SWE2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_swe3_row, 'VN= SWE3_ROW ;ON=SWE3 ;VD=  SWE3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_swe4_row, 'VN= SWE4_ROW ;ON=SWE4 ;VD=  SWE4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')

  PHYVAR3D(n_sws1_row, 'VN= SWS1_ROW ;ON=SWS1 ;VD=  SWS1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_sws2_row, 'VN= SWS2_ROW ;ON=SWS2 ;VD=  SWS2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_sws3_row, 'VN= SWS3_ROW ;ON=SWS3 ;VD=  SWS3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_sws4_row, 'VN= SWS4_ROW ;ON=SWS4 ;VD=  SWS4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')

  PHYVAR3D(n_swg1_row, 'VN= SWG1_ROW ;ON=SWG1 ;VD=  SWG1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_swg2_row, 'VN= SWG2_ROW ;ON=SWG2 ;VD=  SWG2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_swg3_row, 'VN= SWG3_ROW ;ON=SWG3 ;VD=  SWG3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_swg4_row, 'VN= SWG4_ROW ;ON=SWG4 ;VD=  SWG4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')

  PHYVAR3D(n_lwe1_row, 'VN= LWE1_ROW ;ON=LWE1 ;VD=  LWE1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lwe2_row, 'VN= LWE2_ROW ;ON=LWE2 ;VD=  LWE2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lwe3_row, 'VN= LWE3_ROW ;ON=LWE3 ;VD=  LWE3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lwe4_row, 'VN= LWE4_ROW ;ON=LWE4 ;VD=  LWE4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lwe5_row, 'VN= LWE5_ROW ;ON=LWE5 ;VD=  LWE5_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lwe6_row, 'VN= LWE6_ROW ;ON=LWE6 ;VD=  LWE6_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lwe7_row, 'VN= LWE7_ROW ;ON=LWE7 ;VD=  LWE7_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lwe8_row, 'VN= LWE8_ROW ;ON=LWE8 ;VD=  LWE8_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lwe9_row, 'VN= LWE9_ROW ;ON=LWE9 ;VD=  LWE9_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')

  PHYVAR3D(n_lws1_row, 'VN= LWS1_ROW ;ON=LWS1 ;VD=  LWS1_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lws2_row, 'VN= LWS2_ROW ;ON=LWS2 ;VD=  LWS2_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lws3_row, 'VN= LWS3_ROW ;ON=LWS3 ;VD=  LWS3_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lws4_row, 'VN= LWS4_ROW ;ON=LWS4 ;VD=  LWS4_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lws5_row, 'VN= LWS5_ROW ;ON=LWS5 ;VD=  LWS5_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lws6_row, 'VN= LWS6_ROW ;ON=LWS6 ;VD=  LWS6_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lws7_row, 'VN= LWS7_ROW ;ON=LWS7 ;VD=  LWS7_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lws8_row, 'VN= LWS8_ROW ;ON=LWS8 ;VD=  LWS8_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
  PHYVAR3D(n_lws9_row, 'VN= LWS9_ROW ;ON=LWS9 ;VD=  LWS9_ROW explvol variable ;VS=A*'//C_LEVSA//' ;VB=p0')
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
