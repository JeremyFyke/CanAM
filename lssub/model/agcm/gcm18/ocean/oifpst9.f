      SUBROUTINE OIFPST9(GT,SNO,SIC,BEGO,BWGO,ZSNOW,ALBS,GTP,DELICE,
     1                   RUNOFF,GC,PRESS,GTA,HSEA,TS,QS,HSENS,HLAT,
     2                   FSG,FLG,RES,CBGO,SICN,SNOM,WTRG,WTRS,
     3                   TISL,DENS,FFLXT,SNOFAC,
     4                   ILSL,JL,DELT,ICEMOD,ILG,IS,IF)
C.......................................................................
C     * MAR 12/15 - G.FLATO.     NEW VERSION FOR GCM18:
C     *                          - "HOPEN" MODIFIED TO PROPERLY INCLUDE
C     *                            RESIDUAL.
C     * NOV 15/13 - M.LAZARE/    PREVIOUS VERSION OIFPST8 FOR GCM17:
C     *             M.NAMAZI.    - ADD CALCULATION OF "TISL".
C     *                          - SNOFAC PROMOTED TO ARRAY AND PASSED OUT.
C     *                          - CORRECT SNOM CALCULATION.
C     * APR 30/12 - M.LAZARE.    PREVIOUS VERSION OIFPST7 FOR GCM16:
C     *                          - PASS IN AND USE FLGROL, RATHER THAN
C     *                            FDLROL AND USING SIGMA*T**4 (MORE
C     *                            ACCURATE).
C     *                          - HSEA PASSED OUT AND USED IN PHYSICS,
C     *                            RATHER THAN LEFT AS INTERNAL, IN
C     *                            CASE IT IS NEEDED LATER.
C     * JUN 15/06 - M.LAZARE.    PREVIOUS VERSION OIFPST6 FOR GCM15F/G/H/I:
C     *                          - "ZERO","ONE" DATA CONSTANTS ADDED AND
C     *                            USED IN CALLS TO INTRINSICS.
C     *                          - USES INTERNAL WORK ARRAYS INSTEAD
C     *                            OF PASSING IN "WRK" WORKSPACE FROM
C     *                            PHYSICS.  
C     * JAN 22/05 - D.ROBITAILLE.PREVIOUS VERSION OIFPST5 FOR GCM15C/D/E: 
C     *                          - DEFAULT ISICN=1 NOW AND CONSISTENCY
C     *                            CHECK ADDED AT END OF LOOP 500
C     *                            BETWEEN SIC AND SICN. 
C     * NOV 01/04 - G.FLATO      - PREVIOUS VERSION OIFPST4 FOR GCM15B.
C
C     * PURPOSE:
C     * OVER SEA-ICE, EVALUATE THE GROUND ENERGY BALANCE, TAKING INTO 
C     * ACCOUNT SOLAR FLUX, ATM. AND TERRESTRIAL FLUXES, SENSIBLE AND 
C     * EVAPORATION HEAT LOSS, HEAT LOST TO UNDERLYING SEA WATER.
C     * METHOD: THERMAL-INERTIA.
C     * SCHEME: FORWARD 1-DELT STEP.
C
C     * THIS IS FOLLOWED BY A THERMODYNAMIC SEA-ICE MODEL (AFTER
C     * SEMTNER, JPO MAY, 1976), WHICH DETERMINES CHANGES TO ICE AND
C     * SNOW AMOUNTS OVER PACK ICE.
C     
C     * FINALLY, CHANGE IN ICE CONCENTRATION IS COMPUTED (AFTER HIBLER,
C     * JPO, JULY, 1979) BASED ON GROWTH OR MELT.
C
C---------------------------------------------------------------------- 
C     * DICTIONARY OF VARIABLES
C
C  ALFA  - leads fraction, i.e. (1.-sicn)
C  ASIC  - initial sea ice amount in (kg m-2)
C  ASNO  - initial snow amount (water equivalent) in (kg m-2)
C  AGT   - initial ground temperature in (K)
C  BEGO  - net energy balance at ice/ocean interface (W m-2)
C  BGT   - snow (ground) temperature (K) after surface melt.
C  BSIC  - sea ice amount (kg m-2) after sublimation/deposition but
C          before surface melt
C  BSNO  - snow amount (kg m-2) after sublimation/deposition but
C          before surface melt
C  BWGO  - contribution to net fresh water flux into ocean due to ice 
C          growth or melt (kg m-2 s-1)
C  C     - SQRT(2) times the 'average' heat capacity of the upper snow/ice
C          surface layer (J m-2 K-1).
C  CBGO  - Energy removed at sea-ice/ocean interface to ensure that
C          no heat flow into ice-covered ocean occurs when sea-ice
C          mass is specified (W m-2)
C  CICE  - SQRT(2) times CPACK (J m-2 K-1)
C  CONI  - thermal conductivity of ice (W m K-1)
C  CONS  - thermal conductivity of snow (W m K-1)
C  CPACK - heat capacity of 10cm 'upper layer' of pack ice (J m-2 K-1)
C  FLG   - net l/w flux at surface (W m-2)
C  FSG   - net solar flux absorbed at surface (W m-2)
C  FSIC  - sea ice amount (kg m-2) before bottom melting or freezing
C  FSNO  - snow amount (kg m-2) before bottom melting or freezing
C  DELE  - EVAPR * DELT - total evaporation over time step (kg m-2)
C  DELICE- change in sea ice amount over time step (kg m-2) from 
C          observations (used when ICEMOD=0) (from routine phsil3)
C  DELM  - equivalent heat available for surface melt (kg m-2)
C  DELSIC- scalar variable equivalent to input DELICE 
C  DELT  - model time step (s)
C  DENI  - sea ice density (kg m-3)
C  DENS  - snow density (kg m-3)
C  DFSIC - thickness of 'thin' ice, specified in SPWCON8 (m)
C  EVAPR - ground evaporation rate (kg m-2 s-1)
C  FFLXT - fresh water flux into ocean due to surface melt (kg m-2)
C  FFLXB - fresh water flux into ocean due to bottom growth or melt (kg m-2)
C  FO    - heat flux from ocean, taken as max(0.,RES) to eliminate negative 
C          values of RES
C  FSG   - net absorbed solar flux at sfc (w m-2)
C  GC    - ground cover type (1.=pack ice, 0.=open water, -1.=land)
C  GT    - ground temperature (K)
C  GTA   - diurnal average ground temperature (K)
C  GTFSW - freezing point of sea water (K)
C  GTMSI - melting point of sea ice = TFREZ - 0.1 (K)
C  GTP   - "target" ground temperature (K) used in non-interactive ocean.
C  H_0   - lead closing parameter (m)
C  HF    - latent heat of fusion (J kg-1) of snow or sea ice = HS-HV
C  HLAT  - latent heat flux (W m-2)
C  HOPEN - conductive heat flux up through 'thin' ice (W m-2)
C  HS    - latent heat of sublimation (J kg-1)
C  HV    - latent heat of vaporization (J kg-1)
C  HSEA  - conductive heat flux up through sea ice (W m-2)
C  HSENS - sensible heat flux (W m-2)
C  IADJ  - flag to indicate if GC changed by growth/melt
C  ICEMOD- switch =1 if interactive icemodel is being used, =0 if not
C  ISICN - switch =1 if prognostic sea-ice concentration, =0 if not
C  QFN   - snow evaporation rate (water equivilent) (kg m-2 s-1)
C  QS    - lowest level specific humidity (kg/Kg)
C  RES   - residual (ground energy balance climatology) (W m-2), used to 
C          mimic oceanic heat transport when slab ocean is used or for
C          'lakes' when 3-D ocean is used.
C  RUNOFF- over ocean, freshwater supplied from liquid precipitation or
C          surface melt (kg m-2)
C  SIC   - sea ice amount (kg m-2)
C  SICMIN- minimum sea ice amount, below which grid cell is considered to 
C          be open water (kg m-2)
C  SICN  - fraction of sea-ice coverage (i.e. ice concentration)
C          when ICEMOD=0 (kg m-2)
C  SMI   - net source rate of ice mass (kg m-2 s-1)
C  SNO   - snow amount (kg m-2)
C  SNOFAC- fraction of snow on seaice
C  SNOM  - snow melting rate (water equivilent) (kg m-2 s-1)
C  TFREZ - freezing temperature of fresh water or melting point of snow (K)
C  TS    - lowest level potential temperature (K)
C  WTRG  - rate of increase of mass of sea-ice due to compacting of snow
C          (kg m-2 s-1)
C  WTRS  - rate of decrease of mass of snow due to compacting into sea-ice
C          (kg m-2 s-1)
C
      IMPLICIT REAL   (A-H,O-Z),
     +INTEGER (I-N)
C
C     * OUTPUT FIELDS:
C
      REAL  , DIMENSION(ILG)  :: GT,SNO,SIC,BEGO,BWGO,ZSNOW,ALBS,GTP,
     1                           RUNOFF,SNOM,WTRG,WTRS,CBGO,SICN,
     2                           HSEA,TISL,SNOFAC,DENS,FFLXT
C
C     * INPUT FIELDS:
C
      REAL  , DIMENSION(ILG)  :: GC,PRESS,GTA,TS,QS,HSENS,HLAT,FSG,FLG,
     1                           RES,DELICE
      INTEGER,DIMENSION(ILG)  :: ILSL,JL
C
C     * INTERNAL WORK FIELDS.
C
      REAL  , DIMENSION(ILG)  :: C,EVAPR,DELE,DELM,ASIC,ASNO,AGT,
     1                           BSIC,BSNO,BGT,FSIC,FSNO,FFLXB,
     2                           HOPEN,CSNOW,ZICE   
      INTEGER,DIMENSION(ILG)  :: IADJ
C
      COMMON /PARAMS/WW,TW,A,ASQ,GRAV,RGAS,RGOCP,RGOASQ,CPRES,
     1               RGASV
      COMMON /PARAM1/PI,RVORD,TFREZ,HS,HV,DAYLNT
      COMMON /PARAM3/CSNO,CPACK,GTFSW,RKHI,SBC,SNOMAX 
      COMMON /PARAM5/ CONI,DENI,SICMIN,DFSIC,CONF 
C
      DATA ISICN/1/
      DATA ZERO,ONE / 0., 1. /
C-------------------------------------------------------------------
      SNOLIM=(DENI-275.)/0.54
      DO 100 I=IS,IF
        IF(GC(I).GT.0.5)                        THEN
C
C         * INITIALIZE VARIABLES.
C
          ASIC(I)=SIC(I)
          ASNO(I)=SNO(I)
          AGT (I)=GT (I)
C
C         * FRACTION OF SNOW COVER IN GRID SQUARE OVER SEA-ICE.
C
          SNOFAC(I)=MIN(ONE,SQRT(SNO(I)/SNOMAX))
C 
C         * HEAT CAPACITY OF PACK ICE (NORMALIZED BY SQRT(2)).
C 
          C(I)=CPACK*SQRT(2.) 
C 
C         * HEAT FLUX THROUGH PACK ICE FROM UNDERLYING SEA WATER (HSEA). 
C         * SEE SUBROUTINE OIFPRP5 FOR SNOW DENSITY JUSTIFICATION COMMENTS. 
C         * CONVERT ANY SNOW MASS HAVING DENSITY GREATER THAN DENI TO 
C         * SEA-ICE (BASED ON USUAL EXPONENTIAL FORMULA WITH A=0.54 AND 
C         * SURFACE DENSITY OF 275 KG/M3).
C 
          IF(SNO(I).GT.SNOLIM) THEN 
            SIC(I)=SIC(I)+(SNO(I)-SNOLIM)
            SNO(I)=SNOLIM
            WTRG(I)=WTRG(I)+(SNO(I)-SNOLIM)/DELT
            WTRS(I)=WTRS(I)-(SNO(I)-SNOLIM)/DELT
          ENDIF
          IF(SNO(I).GT.SNOMAX) THEN 
            DENS(I)=0.54*SNO(I)/LOG(1.+0.54*SNO(I)/275.)
          ELSE 
            DENS(I)=275. 
          ENDIF
          CONS=2.805E-6*DENS(I)**2
          CSNOW(I)=CONS      
          RCONMF=CONI/CONF 
          RCON=CONI/CONS 
          DSNO=SNO(I)/DENS(I)
          ZSNOW(I)=DSNO 
          DSIC=SIC(I)/DENI
          DSIC=MAX(DSIC,DFSIC)
          ZICE(I)=DSIC       
          FACT=DSIC+RCON*DSNO
          ALFA=MAX(ZERO, MIN((1.-SICN(I)),ONE) )
          DEPTH=RCONMF*DFSIC*FACT/(ALFA*FACT+(1.-ALFA)*RCONMF*DFSIC) 
          HSEA(I)=CONI*(GTFSW-GTA(I))/DEPTH
          EVAPR(I)=HLAT(I)/HS
C 
C         * TIME STEP THE GROUND TEMPERATURE. 
C
          GT(I)=GT(I)+(FSG(I)+FLG(I)-HSENS(I)-HLAT(I)+HSEA(I)) * 
     1                DELT/C(I)
        ENDIF
  100 CONTINUE
C==================================================================
C     * THERMODYNAMIC ICE MODEL (AFTER SEMTNER).
C
      NADJ=0
      HF=HS-HV     
      CICE=CPACK*SQRT(2.) 
      GTMSI=TFREZ-0.1 

      DO 200 I=IS,IF
        IF(GC(I).GT.0.5)                                     THEN
C     
C         * INITIALIZE VARIABLES.
C         * NOTE THAT RUNOFF=PCP(ABOVE TFREEZ) IS INITIALIZED IN 
C         * SUBROUTINE OIFPRP5.
C
          BEGO(I)=-1.*HSEA(I) 
          BWGO(I)=RUNOFF(I)
          FFLXB(I)=0.
          FFLXT(I)=0.
          DELE(I)=0. 
          DELM(I)=0. 
          IADJ(I)=0
C 
C         * SUBLIMATION/DEPOSITION. 
C 
          DELE(I)=EVAPR(I)*DELT 
          IF(SNO(I).GT.DELE(I))         THEN
            SNO(I)=SNO(I)-DELE(I) 
          ELSE
            SIC(I)=SIC(I)-(DELE(I)-SNO(I)) 
            SNO(I)=0. 
          ENDIF 
          IF(ICEMOD.EQ.0)   SIC(I)=MAX(SIC(I),SICMIN) 
          IF(ICEMOD.NE.0 .AND. SIC(I).LT.SICMIN) THEN 
            SIC(I)=MAX(SIC(I),ZERO) 
            IADJ(I)=1
            NADJ=NADJ+1
          ENDIF
          BSIC(I)=SIC(I)
          BSNO(I)=SNO(I)  
        ENDIF
  200 CONTINUE
C 
C     * CALCULATE MELTING AND RUNOFF IF GT IS GREATER THAN FREEZING 
C     * AND ADJUST GT FOR LATENT HEAT LOSS. 
C
      DO 300 I=IS,IF
        IF(GC(I).GT.0.5 .AND. IADJ(I).EQ.0)                THEN 
          IF(GT(I).GT.TFREZ .AND. SNO(I).GT.0.0) THEN 
C 
C           * WHEN THERE IS SNOW THE SURFACE TEMPERATURE MUST BE ABOVE 
C           * THE MELTING POINT OF SNOW (TFREZ) FOR MELTING TO OCCUR.
C           * IF ALL SNOW IS MELTED, THE RESULTING GT IS CALCULATED. 
C 
            DELM(I)=(GT(I)-TFREZ)*C(I)/HF 
            IF(SNO(I).GE.DELM(I)) THEN 
              SNO(I)=SNO(I)-DELM(I)
              RUNOFF(I)=RUNOFF(I)+DELM(I)/DELT 
              GT(I)=TFREZ
            ELSE 
              RUNOFF(I)=RUNOFF(I)+SNO(I)/DELT
              GT(I)=GT(I)-HF*SNO(I)/C(I)
              SNO(I)=0.0 
            ENDIF
          ENDIF
          SNOM(I)=(BSNO(I)-SNO(I))/DELT
          BGT(I)=GT(I)
C 
          IF(GT(I).GT.GTMSI .AND. SNO(I).EQ.0.0) THEN 
C 
C           * WHEN THERE ISN'T ANY SNOW THE SURFACE TEMPERATURE NEEDS ONLY 
C           * BE ABOVE THE MELTING POINT OF ICE (GTMSI) FOR MELTING
C           * TO OCCUR.
C 
            DELM(I)=(GT(I)-GTMSI)*CICE/HF
            IF(DELM(I).LT.SIC(I)) THEN 
              SIC(I)=SIC(I)-DELM(I)
              GT(I)=GTMSI
            ELSE 
              GT(I)=GT(I)-HF*SIC(I)/CICE 
              SIC(I)=0.
            ENDIF
            IF(ICEMOD.NE.0) THEN 
              RUNOFF(I)=RUNOFF(I)+MIN(DELM(I),BSIC(I))/DELT 
            ENDIF
          ENDIF 
          IF(ICEMOD.NE.0 .AND. SIC(I).LT.SICMIN) THEN 
            SIC(I)=MAX(SIC(I),ZERO) 
            IADJ(I)=1
            NADJ=NADJ+1
          ENDIF
        ENDIF
  300 CONTINUE
C
      DO 350 I=IS,IF
        IF(GC(I).GT.0.5 .AND. IADJ(I).EQ.0)                        THEN 
C
C         * CALCULATE FRESH WATER FLUX DUE TO SURFACE MELT - SAVE ICE
C         * AND SNOW AMOUNT BEFORE GROWTH/MELT AT BOTTOM.
C
          FFLXT(I)=((BSIC(I)-SIC(I))+(BSNO(I)-SNO(I)))/DELT
          FSIC(I)=SIC(I)
          FSNO(I)=SNO(I)
        ENDIF
  350 CONTINUE
C
      HFODT=HF/DELT
      HFOCI=HF/CICE 
      DTOHF=DELT/HF
      IF(ICEMOD.EQ.0)                                               THEN
C
        DO 400 I=IS,IF
          IF(GC(I).GT.0.5 .AND. IADJ(I).EQ.0)                THEN 
C 
C           * "DMELT" IS THE ICE-THICKNESS CHANGE FROM TOP.
C 
            DMELT=SIC(I)-ASIC(I) 
C
C           * "DELSIC" IS THE OBSERVED ICE MASS CHANGE.
C
            DELSIC=DELICE(I)
C
C           * CALCULATE FRESH WATER FLUX AT BOTTOM DUE TO GROWTH OR MELT.
C           * RESET SEA-ICE MASS TO INTERPOLATED VALUE COMING INTO
C           * THIS ROUTINE. 
C
C           * RESET FFLXT TO INCLUDE ONLY SNOWMELT FOR CORRECT DIAGNOSIS
C           * OF OBWG   --G.FLATO - 15/FEB/01
C
            FFLXT(I)=(BSNO(I)-SNO(I))/DELT
            FFLXB(I)=(-DELSIC)/DELT  ! freshwater flux due to SIC change
            SIC(I)=ASIC(I)
C 
C           * DIAGNOSTIC EQUATION FOR ENERGY BALANCE AT OCEAN INTERFACE, 
C           * I.E. "BEGO". 
C           * RESET GT TO VALUE PRIOR TO SEA-ICE MELTING. 
C 
            BEGO(I) = BEGO(I) + HFODT*(DELSIC-DMELT)
            CBGO(I) = MIN(BEGO(I),ZERO) - BEGO(I) 
            BEGO(I) = BEGO(I) + CBGO(I)
            IF(SNO(I).EQ.0. .AND. DELSIC.LT.0.) THEN 
              IF(SIC(I).GT.0.) THEN
                GT(I)=GTMSI 
              ELSE
                GT(I)=BGT(I)-HFOCI*ABS(DELSIC)
              ENDIF
            ENDIF 
          ENDIF
  400   CONTINUE
      ELSE
        DO 500 I=IS,IF
          IF(GC(I).GT.0.5 .AND. IADJ(I).EQ.0)                      THEN 
C 
C           * CALCULATE MELTING/FREEZING AT BOTTOM. IF SEA ICE MELTS TO
C           * SICMIN AND THERE IS SOME SNOW ON TOP OF IT, THEN CONVERT 
C           * ENOUGH SNOW INTO SEA ICE TO RETURN SIC TO SICMIN.
C           * LIMIT RESIDUAL TO NON-NEGATIVE VALUES SINCE OTHERWISE WOULD
C           * BE INDICATIVE OF HEAT ADVECTION AWAY FROM "COLD" POINT.
C 
            FO=MAX(ZERO,RES(I)) 
            SIC(I)=SIC(I)+DTOHF*(HSEA(I)-FO)
            BEGO(I)=BEGO(I)+HFODT*(SIC(I)-FSIC(I))
C 
            IF((SNO(I)+SIC(I)).LT.SICMIN) THEN 
              SIC(I)=SNO(I)+SIC(I) 
              SNO(I)=0.
            ENDIF
            IF(SIC(I).LT.SICMIN .AND. (SNO(I)+SIC(I)).GE.SICMIN) THEN 
              SNO(I)=SNO(I)-(SICMIN-SIC(I))
              SIC(I)=SICMIN
            ENDIF
            IF(SIC(I).LT.SICMIN) THEN 
              SIC(I)=MAX(SIC(I),ZERO) 
              IADJ(I)=1
              NADJ=NADJ+1
            ENDIF
C
C           * CALCULATE FRESH WATER FLUX AT BOTTOM DUE TO GROWTH OR MELT.
C
            FFLXB(I)=((FSIC(I)-SIC(I))+(FSNO(I)-SNO(I)))/DELT
C
C           * CHOICE OF DIAGNOSTIC OF PROGNOSTIC CONCENTRATION CALCULATION
C
            IF(ISICN.EQ.1)                                        THEN
C
C             * PROGNOSTIC CALCULATION OF CHANGE IN CONCENTRATION (SICN) 
C             * DUE TO GROWTH OR MELT, BASED ON HIBLER (1979).
C
              HOPEN(I)=CONF*(GTFSW-GTA(I))/DFSIC - FO
              H_0=0.5                       ! lead closing parameter (m)
              SMI=(FSIC(I)-ASIC(I))/DELT

              IF(HOPEN(I).LE.0.)                                   THEN
                SA=0.
              ELSE
                SA=(1./H_0)*(HOPEN(I)/(HF*DENI))*(1.-SICN(I))
              ENDIF

              IF(SMI.LT.0.)                                        THEN
                SA=SA+SMI*SICN(I)/(2.*SIC(I))
              ENDIF

              SICN(I)=SICN(I) + SA*DELT
            ELSE
C
C             * DIAGNOSTIC CALCULATION OF CHANGE IN CONCENTRATION (SICN) 
C             * AS IN MCFARLANE ET AL. (1992).
C
              ALFA=MIN((45./SIC(I))**1.25,ONE)
              SICN(I)=1.-ALFA
            ENDIF
C
C           * ENFORCE SICN .LE. 1.0 and SICN .GE. 0.
C
            SICN(I)= MIN(SICN(I),ONE)
            SICN(I)= MAX(SICN(I),ZERO)
            
          ENDIF
C
C         * ENFORCE THAT SICN = 0 IF ICE AMOUNT DROPS BELOW SICMIN
C
          IF (SIC(I).LT.SICMIN) SICN(I) = 0.
  500   CONTINUE
      ENDIF 
C
      DO 550 I=IS,IF
        IF(GC(I).GT.0.5 .AND. IADJ(I).EQ.0)                      THEN 
C
C         * CALCULATE CONTRIBUTION TO NET FRESH WATER FLUX INTO OCEAN.
C
          BWGO(I)= BWGO(I) + (FFLXT(I)+FFLXB(I))
        ENDIF
  550 CONTINUE
C
C     * UPDATE SNOW ALBEDO.
C
      DO 600 I=IS,IF
        IF(GC(I).GT.0.5 .AND. SNO(I).GT.0. .AND. IADJ(I).EQ.0)   THEN 
            IF(GT(I).GE.TFREZ .AND. ALBS(I).GT.0.50)      THEN                                           
              TIMFAC=EXP(LOG((ALBS(I)-0.50)/0.34)-                    
     1                 2.778E-6*DELT)                                      
              ALBS(I)=0.34*TIMFAC+0.50                                 
            ELSE IF(GT(I).LT.TFREZ .AND. ALBS(I).GT.0.70) THEN                                                            
              TIMFAC=EXP(LOG((ALBS(I)-0.70)/0.14)-                    
     1                 2.778E-6*DELT)                                      
              ALBS(I)=0.14*TIMFAC+0.70                                 
            ENDIF
        ENDIF 
  600 CONTINUE
C
      IF(ICEMOD.NE.0 .AND. NADJ.GT.0)                               THEN
        DO 700 I=IS,IF
          IF(GC(I).GT.0.5 .AND. IADJ(I).EQ.1)                   THEN 
C 
C           * SEA ICE AT THIS GRID POINT HAS BEEN MELTED TO LESS THAN
C           * SICMIN AND THE GROUND COVER MUST BE ADJUSTED.
C 
            GC(I)=0.0 
            SNO(I)=0.0
            GT(I)=GTFSW 
            GTP(I)=GTFSW
            IF(ASIC(I).GE.SICMIN)    THEN
              WRITE(6,6000) ILSL(I),JL(I)
              WRITE(6,6010) DELE(I),DELM(I),AGT(I),ASIC(I),ASNO(I)
              WRITE(6,6020) HSEA(I),RES(I),GT(I),SIC(I),SNO(I)
            ENDIF
          ENDIF
  700   CONTINUE 
      ENDIF 
C
      DO 800 I=IS,IF                   
        IF(GC(I).GT.0.5 .AND. SNO(I).GT.0.)   THEN                                         
          TISL(I)=(-CONI*ZSNOW(I)*GTFSW-CSNOW(I)*ZICE(I)
     1         *GT(I))/(-CONI*ZSNOW(I)-CSNOW(I)*ZICE(I))
        ENDIF 
  800 CONTINUE
C---------------------------------------------------------------------
 6000 FORMAT('0SEA ICE DISAPPEARS AT I=',I5,', J=',I5)
 6010 FORMAT(' EVAP,MELT,AGT,ASIC,ASNO:',5F9.3) 
 6020 FORMAT(' HSEA, RES, GT, SIC, SNO:',5F9.3,/) 


C-----------------------------------------------------------------------
      RETURN
      END 
