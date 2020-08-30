!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      SUBROUTINE NLCLMXTKE(XROW,QH,TH,P,Z,ZF,DSHJ,SHXKJ,SQFLX,TQFLX,
     1                     SHFLX,THFLX,CDM,CVSG,SIGMA,PRESSG,X,
     2                     ITRPHS,DT,GRAV,RGAS,TVFA,TFREZ,
     2                     TICE,HV,HS,IIWC,ILWC,MSG,IL1,IL2,ILG,ILEV,
     3                     LEV,NTRAC,QT,HMN,DSR,CHI,RRL,CPM,DSMIX,HINT,
     4                     QINT,TVPPBL,TAU,XINT,SXFLX,
     5                     BCR,PBLT,ZER,QTN,HMNN,
     6                     QCW,ZCLF,ZCRAUT,SSH,ALMX,ALMC,VMODL,
     7                     ALMIX,  DHLDZ,   DRWDZ,   HMNMIN,    QTMIN, 
     8                     IMXL,CNDROL,DEPROL,XLWROL,XICROL,ISAVLS,
     9                     XLMTKE, INLCLM, CLD_he)
C  
C     * NOV 2015 - Y.HE and N. MCFARLANE, updated with TKE related mixing length
C     *                            - and multi-layer clouds, et. al.
C
C     * PERFORMS NON-LOCAL MIXING IN PLANETARY BOUNDARY LAYER BASED
C     * ON SIMPLE ADJUSTMENT SCHEME. THE MIXING IS PERFORMED FOR LIQUID 
C     * WATER STATIC ENERGY AND TOTAL WATER. TEMPERATURE AND SPECIFIC 
C     * HUMIDITY ARE OBTAINED FROM UNRAVELLING PROCEDURE. A 
C     * SEMI-IMPLICIT METHOD IS USED.
C
      IMPLICIT REAL   (A-H,O-Z),
     +INTEGER (I-N)
C 
      REAL   XROW(ILG,LEV,NTRAC)
      REAL   QH   (ILG,ILEV),  TH   (ILG,ILEV),  DSHJ (ILG,ILEV),
     1       Z    (ILG,ILEV),  P    (ILG,ILEV),  ZF   (ILG,ILEV),
     2       SHXKJ(ILG,ILEV),  CVSG (ILG,ILEV),  SIGMA(ILG,ILEV),
     3       ALMX (ILG,ILEV),  ALMC(ILG,ILEV)
      REAL   SQFLX  (ILG),     TQFLX  (ILG), 
     1       SHFLX  (ILG),     THFLX  (ILG),
     2       CDM    (ILG),     PRESSG (ILG),     X      (ILG),
     3       PBLT   (ILG),     ZER    (ILG),     QTN    (ILG),
     4       HMNN   (ILG),     QCW    (ILG),     ZCLF   (ILG), 
     5       ZCRAUT (ILG),     SSH    (ILG),     ALMIX  (ILG),  
     6       DHLDZ  (ILG),     DRWDZ  (ILG),     HMNMIN (ILG),
     7       QTMIN  (ILG),   VMODL  (ILG)
      REAL   DSR  (ILG,ILEV),  CHI  (ILG,ILEV),  CPM   (ILG,ILEV),
     1       RRL  (ILG,ILEV),  QT   (ILG,ILEV),  HMN   (ILG,ILEV)
      REAL  CNDROL(ILG,ILEV), DEPROL(ILG,ILEV),  XLWROL(ILG,ILEV),
     1      XICROL(ILG,ILEV)
      REAL   DSMIX  (ILG),     HINT   (ILG),     QINT   (ILG),
     1       TVPPBL (ILG),     TAU    (ILG),     BCR    (ILG)
      REAL   XINT(ILG,NTRAC),SXFLX(ILG,NTRAC)
c 
      REAL   XLMTKE (ILG,ILEV), CLD_he(ILG,ILEV)
      INTEGER INLCLM(ILG)
c
      INTEGER IMXL(ILG)
      INTEGER ITRPHS(NTRAC)
c 
C     * INTERNAL WORK ARRAY.
C 
      REAL  QCWVAR (ILG)
C 
      REAL   SSH_he(ILG,ILEV)
      REAL   Chs_he(ILG,ILEV), Chu_he(ILG,ILEV)
      REAL   Cqs_he(ILG,ILEV), Cqu_he(ILG,ILEV)
      REAL   aN2cld_he(ILG)
      REAL   Frnlflx(ILG) ! 09262017
c 
      REAL   aN2m(ILG)

      REAL   Ch1d_he, Cq1d_he
      REAL   Chsav,Chuav,Cqsav,Cquav,ZCLFavg    
      REAL   dst_he  
c 
      PARAMETER ( QCWCRIT=0. )
c      PARAMETER ( TAUPRP=1.0 )
      PARAMETER ( TAUPRP=0.2 ) ! 09122017
c
      PARAMETER ( YSEC=0.) ! itke10
c      PARAMETER ( YSEC=0.999 )
C
      COMMON /EPS  / A,B,EPS1,EPS2                                     
      COMMON /ESTWI/ RW1,RW2,RW3,RI1,RI2,RI3
C
C     * STATEMENT FUNCTION TO CALCULATE SATURATION VAPOUR PRESSURE
C     * OVER WATER OR ICE.
C
      ESW(TTT)    = EXP(RW1+RW2/TTT)*TTT**RW3
      ESI(TTT)    = EXP(RI1+RI2/TTT)*TTT**RI3
C
      DATA ZERO,ONE /0., 1./
      DATA PZ3  /0.03/
C=======================================================================
C     * CONSTANTS.
C
      EXPM1=EXP(-1.)
      CSIGMA=0.2
      ICVSG=0
      ISUBG=1
      YFR=0.50
      ZSECFRL=1.E-7
      ZEPCLC=1.E-3
c p15
      ALMIX1=600.
      c0_he = 3.75 ! 03202017
C
C     * INITIAL PROFILES OF THERMODYNAMIC PROPERTIES:
C     * TOTAL WATER MIXING RATIO AND LIQUID WATER STATIC ENERGY,
C
c 12302016 track
c       write(*,*)'TVFA,RGAS=',TVFA,RGAS,GRAV
c          DO IL=IL1,IL2
c       write(*,*)'DSHJ=',(DSHJ(IL,L),L=ILEV,ILEV-7,-1)
c          END DO
c 0122Pv3
       DO 20 L=1,ILEV
       DO 20 IL=IL1,IL2 
          SSH_he(IL,L)=0.
          Chs_he(IL,L)=0.
          Chu_he(IL,L)=0.
          Cqs_he(IL,L)=0.
          Cqu_he(IL,L)=0.
  20    CONTINUE
        
       DO 25 IL=IL1,IL2
          aN2cld_he(IL)=0.
          Frnlflx(IL)=1. 
  25   CONTINUE  
        aFLXF=1.0
        FLXF_he=aFLXF
c define bottom level clouds
        L=ILEV 
c statcld now within the loop-30
        DO 30 IL=IL1,IL2 
        ALMIX(IL)=MAX(XLMTKE(IL,ILEV),10.)
        QCWX=(XROW(IL,ILEV,ILWC)+XROW(IL,ILEV,IIWC))*1.0
        QV=QH(IL,ILEV-1)*DSR(IL,ILEV-1)
        QTN(IL)=QV+QCWX
c itke20
        QTN(IL)=MAX(QTN(IL),0.)
c
        QT(IL,ILEV-1)=QTN(IL)
        QCWX=(XROW(IL,ILEV+1,ILWC)+XROW(IL,ILEV+1,IIWC))*1.0
        QV=QH(IL,ILEV)*DSR(IL,ILEV)
        QTN(IL)=QV+QCWX
        QT(IL,ILEV)=QTN(IL)
        DZ=Z(IL,ILEV-1)-Z(IL,ILEV)
        DHLDZ(IL)=(HMN(IL,ILEV-1)-HMN(IL,ILEV))/DZ
        DRWDZ(IL)=(QT(IL,ILEV-1)-QT(IL,ILEV))/DZ
        dst_he=CPM(IL,ILEV)*TH(IL,ILEV)+GRAV*Z(IL,ILEV)
        HMNN(IL)=dst_he-RRL(IL,ILEV)*QCWX 
c      write(*,*)'nl30: TH,HMNN=',TH(IL,ILEV),HMNN(IL)
        X(IL)=1.  
c*oct2-frconv
          RHO=100.*P(IL,ILEV)/(RGAS*TH(IL,ILEV))
          DRDQV=1.
          RFX=SQFLX(IL)*DRDQV/RHO
          TPOT=TH(IL,ILEV)/SHXKJ(IL,ILEV)
          VPTFLX=(SHFLX(IL)/(RHO*CPM(IL,ILEV)))*(1.+TVFA*QH(IL,ILEV))
     1           +TVFA*RFX*TPOT
          DPBL=ZF(IL,ILEV-1)
          WSTAR=MAX(GRAV*VPTFLX*DPBL/(TVPPBL(IL)/DPBL),ZERO)**(1./3.)
          USTAR=SQRT(CDM(IL))*VMODL(IL)
c 1010ref1
          ZMOLINV= 0.4*MAX(GRAV*VPTFLX/(TVPOT*(USTAR**3)),0.)
          azomol= 10.*ZMOLINV
c 1010ref3 comment out
c          IF(azomol.GT.0.5) THEN
c            INLCLM(IL)=1
c          ELSE
c            INLCLM(IL)=0
c          END IF 
c*oct2-frconv
  30    CONTINUE 
        IDUM=0
        ICALL=3
       CALL STATCLD5(QCW,ZCLF,SIGMA(1,ILEV),ZCRAUT,QCWVAR,SSH,
     1               CVSG(1,ILEV),QTN,HMNN,CHI(1,ILEV),CPM(1,ILEV),
     2               P(1,ILEV),Z(1,ILEV),RRL(1,ILEV),ZER,X,
     3               ALMIX,DHLDZ,DRWDZ,IDUM,
     4               GRAV,DT,ILEV,ILG,IL1,IL2,ICVSG,ISUBG,
     5               ILEV,ICALL)
c
       DO 35 IL=IL1,IL2
         CLD_he(IL,ILEV)=ZCLF(IL)
         QCWE=XROW(IL,ILEV+1,ILWC)*1.0
         aa=1.+0.61*QT(IL,ILEV)-1.61*QCWE
         Sv_he=CPM(IL,ILEV)*TH(IL,ILEV)*aa+GRAV*Z(IL,ILEV) 
         TX=(HMNN(IL)-GRAV*Z(IL,ILEV))/CPM(IL,ILEV)
         EST=(1.-CHI(IL,ILEV))*ESW(TX)+CHI(IL,ILEV)*ESI(TX)
         DRSSDT=EPS1*P(IL,ILEV)
     1          *((1.-CHI(IL,ILEV))*ESW(TX)*(RW3-RW2/TX)
     2          +CHI(IL,ILEV) *ESI(TX)*(RI3-RI2/TX))
     3          /(TX*(P(IL,ILEV)-EPS2*EST)**2)
         gamma_he=(RRL(IL,ILEV)/CPM(IL,ILEV))*DRSSDT
         a1=CPM(IL,ILEV)*TH(IL,ILEV)/RRL(IL,ILEV)
         Cbeta=(1.+gamma_he*a1*(1+TVFA))/(1.+gamma_he)
         Cafa_he=GRAV/Sv_he
         Chs_he(IL,ILEV)=Cafa_he*Cbeta
         Chu_he(IL,ILEV)=Cafa_he
         Cqs_he(IL,ILEV)=RRL(IL,ILEV)*Cafa_he*(Cbeta-a1) 
         Cqu_he(IL,ILEV)=1.0*Cafa_he*CPM(IL,ILEV)*TVFA
  35    CONTINUE 
c 
c         write(*,*)'nl50: TH=',TH(1,ILEV),QH(1,ILEV)
      DO 50 L=MSG+1,ILEV
      DO 50 IL=IL1,IL2
        DSR(IL,L)=1.0 
        QCWX=(XROW(IL,L+1,ILWC)+XROW(IL,L+1,IIWC))*DSR(IL,L)
        QV=QH(IL,L)*DSR(IL,L)
        QT(IL,L)=QV+QCWX
        dst_he=CPM(IL,L)*TH(IL,L)+GRAV*Z(IL,L) 
        HMN(IL,L)=dst_he-RRL(IL,L)*QCWX 
  50  CONTINUE  
C
C=======================================================================
C     * DETERMINE DEPTH OF MIXED LAYER FROM ADJUSTMENT SCHEME FOR
C     * MIXED LAYER WITH FLUXES ACROSS TOP AND BOTTOM LAYERS.
C
C      L=ILEV
      DO 100 IL=IL1,IL2
        TVPOT=TH(IL,ILEV)*(1.+TVFA*QH(IL,ILEV))/SHXKJ(IL,ILEV)
c**        TVPPBL(IL)=TVPOT*ZF(IL,ILEV)
        TVPPBL(IL)=TVPOT
        HINT(IL)=HMN(IL,ILEV)*DSHJ(IL,ILEV)
        QINT(IL)=QT (IL,ILEV)*DSHJ(IL,ILEV)
        DSMIX(IL)=DSHJ(IL,ILEV)
        IMXL(IL)=ILEV
        BCR(IL)=9.E+20
c itke55
        aN2m(IL)=-9.E+20
c
        HMNMIN(IL)=HMN(IL,ILEV)
        QTMIN(IL)=QT(IL,ILEV)
  100 CONTINUE
C
C     * PERFORM SEMI-IMPLICIT TIME INTEGRATION TO DETERMINE
C     * THERMODYNAMIC PROPERTIES AT THE TOP OF THE VIRTUAL MIXED 
C     * LAYER. USE BUOYANCY IN THAT LAYER (RELATIVE TO LAYER ABOVE)
C     * TO DETERMINE DEPTH OF MIXED LAYER.
c
c Begin to search from ILEV-2 level (keep bottom 2-level within mixing layer)
c 09212017 Revised time scale proportional to both taumax and taunt
      DO 200 L=ILEV-1,MSG+2,-1
c       DO 200 L=ILEV-2,MSG+2,-1
       DO 125 IL=IL1,IL2
        IF ( IMXL(IL).EQ.(L+1) ) THEN
C
C         * ADJUSTMENT TIME SCALE IN MIXED LAYER.
C
          RHO=100.*P(IL,ILEV)/(RGAS*TH(IL,ILEV))
          DRDQV=1.
          RFX=SQFLX(IL)*DRDQV/RHO
          TPOT=TH(IL,ILEV)/SHXKJ(IL,ILEV)
          VPTFLX=(SHFLX(IL)/(RHO*CPM(IL,ILEV)))*(1.+TVFA*QH(IL,ILEV))
     1           +TVFA*RFX*TPOT
          DPBL=ZF(IL,L+1)
c*          WSTAR=MAX(GRAV*VPTFLX*DPBL/(TVPPBL(IL)/DPBL),ZERO)**(1./3.)
          WSTAR=MAX(GRAV*VPTFLX*DPBL/(TVPPBL(IL)),ZERO)**(1./3.)

          USTAR=SQRT(CDM(IL))*VMODL(IL)
          WVARSFC=1.3*(USTAR**3+.6*(ZF(IL,ILEV)/DPBL)*WSTAR**3)**0.3333
c*oct2          AMOLINV= MIN(-0.4*GRAV*VPTFLX/(TVPOT*(USTAR**3)),0.)
c*oct2          zomol= DPBL*AMOLINV
c*oct2          fim = (1.-16.*zomol)**(-0.25)
c*oct2          fih= (1.-8.*zomol)**(-0.5)
c*oct2          bcndfac=(1.+0.2*(WSTAR**2)/(3.75*USTAR**2))
c*oct2          slscalfac_he=1./(bcndfac**1.5)
c*oct2          risl=zomol*fih/(fim**2)
c*oct2          ribyprsl = zomol/fim
c*oct2          denom= 1.- slscalfac_he*risl/sqrt(2.)
c*oct2          gsl_he= slscalfac_he*(1.-ribyprsl/denom)
c*oct2          dpbleff_he=0.4*dpbl/(gsl_he*fim)
c***
          TAUMAX=900.  ! 0927ref1
c          TAUMAX=2700. ! 0927ref0
          SBFLX=GRAV*VPTFLX/TPOT

          aTKES=c0_he*USTAR**2+0.2*WSTAR**2  
          teinv=max(SBFLX/aTKES,0.) 
c 09212017
c***          TAU(IL)=TAUPRP*max(DPBL,300.)/MAX(SQRT(aTKES),PZ3)
c***          TAU(IL)=max(dpbleff,120.)/MAX(SQRT(aTKES),PZ3)
          IF((INLCLM(IL).GT.0).AND.(VPTFLX.GT.1.e-6)) THEN
c**** set encroachment time scale ***
c***           THVP=TH(IL,L+1)*(1.+TVFA*QH(IL,L+1))/SHXKJ(IL,L+1)
c***           THVA=TH(IL,L)*(1.+TVFA*QH(IL,L))/SHXKJ(IL,L)
c***           THVM=TH(IL,L-1)*(1.+TVFA*QH(IL,L-1))/SHXKJ(IL,L-1)
c***           THVBA=0.5*(THVP+THVA)
c***           THVBM=0.5*(THVA+THVM)
c***           DTHVDZ=(THVBM-THVBA)/(ZF(IL,L)-ZF(IL,L+1))
c***           THVGRAD=MAX(DTHVDZ,1.E-6)
c***           TAUENC=0.5*(DPBL**2)*THVGRAD/VPTFLX
c***           TAU(IL)=TAUMAX*TAUENC/(TAUMAX+TAUENC)
c***            TAU(IL)=DPBL/WVARSFC
               TAU(IL)=RGAS*TVPPBL(IL)*DSMIX(IL)/(GRAV*WVARSFC)
c*frnl 1025ref1
               Frnlflx(IL)=1.
               TAU1 = TAU(IL)
               TAU(IL)=TAU1/MAX(Frnlflx(IL),.001)
c*frnl
          ELSE
            TAU(IL)=TAUMAX
          ENDIF
c***          IF((INLCLM(IL).GT.0).AND.(VPTFLX.GT.0.)) THEN
c***          Frnlflx(IL)=1./3.
c***          ENDIF
c          TAU(IL)=TAUMAX/(1.+teinv*TAUMAX)
c          TAU(IL)=TAUPRP*DPBL/MAX(SQRT(0.6*WSTAR**2+USTAR**2),PZ3)
c
C end 09212017 
C         * LIQ. WATER STATIC ENERGY AND TOTAL WATER AT TOP OF MIXED LAYER.
C
          FAC=GRAV/(PRESSG(IL)*DSMIX(IL))
          WEIGH=MIN(MAX(TAU(IL)/(TAU(IL)+DT),ZERO),ONE)
c*
          HMNMIN(IL)=MIN(HMNMIN(IL),HMN(IL,L+1))
c 
          THFLXT=0.  
          QTMIN(IL)=MIN(QTMIN(IL),QT(IL,L+1))
c          TQFLXT=MIN(TQFLX(IL),SQFLX(IL)+YSEC*QTMIN(IL)/(DT*FAC)) !  0504 THF1
          TQFLXT=0.  ! THF0 itke10
          HMNN(IL)=WEIGH*HMN(IL,L+1)+(1.-WEIGH)*HINT(IL)/DSMIX(IL)
c     1            +DT*FAC*FLXF_he*(SHFLX(IL)-THFLXT)      
     1            +DT*FAC*FLXF_he*Frnlflx(IL)*(SHFLX(IL)-THFLXT)   ! 09262017
          QTN (IL)=WEIGH*QT (IL,L+1)+(1.-WEIGH)*QINT(IL)/DSMIX(IL)
c     1            +DT*FAC*FLXF_he*(SQFLX(IL,N)-TQFLXT) 
     1            +DT*FAC*FLXF_he*Frnlflx(IL)*(SQFLX(IL)-TQFLXT)   ! 09262017 
c
          IF ( QTN(IL).LE.0. ) CALL WRN('NLCLMXTKE',-1) 
          QTN(IL)=MAX(QTN(IL),0.) 
C
c          DZ       =Z   (IL,L-1)-Z  (IL,L)
c          DHLDZ(IL)=(HMN(IL,L-1)-HMN(IL,L))/DZ
c          DRWDZ(IL)=(QT (IL,L-1)-QT (IL,L))/DZ
          DZ       =Z   (IL,L)-Z  (IL,L+1)
          DHLDZ(IL)=(HMN(IL,L)-HMN(IL,L+1))/DZ
          DRWDZ(IL)=(QT (IL,L)-QT (IL,L+1))/DZ
          ALMIX(IL)=MAX(XLMTKE(IL,L),10.)  
          X(IL)=1.
        ELSE
c          X(IL)=0.  
          DZ       =Z   (IL,L)-Z  (IL,L+1)
          DHLDZ(IL)=(HMN(IL,L)-HMN(IL,L+1))/DZ
          DRWDZ(IL)=(QT (IL,L)-QT (IL,L+1))/DZ
          ALMIX(IL)=MAX(XLMTKE(IL,L),10.) 
          HMNN(IL)=HMN(IL,L)
          QTN (IL)=QT (IL,L)
          X(IL)=1.
        ENDIF
  125  CONTINUE 
C
       IDUM=0
       ICALL=4 
       CALL STATCLD5(QCW,ZCLF,SIGMA(1,L),ZCRAUT,QCWVAR,SSH,
     1               CVSG(1,L),QTN,HMNN,CHI(1,L),CPM(1,L),
     2               P(1,L),Z(1,L),RRL(1,L),ZER,X,
     3               ALMIX,DHLDZ,DRWDZ,IDUM,
     4               GRAV,DT,ILEV,ILG,IL1,IL2,ICVSG,ISUBG,
     5               L,ICALL                                 )
c 
c       write(*,*)'nl150: TH=',TH(1,ILEV),QH(1,ILEV)
       DO 150 IL=IL1,IL2 
c aN2cld based on BP2009
         CLD_he(IL,L)=ZCLF(IL)  
         QCWE=XROW(IL,L+1,ILWC)*1.0
         aa=1.+0.61*QT(IL,L)-1.61*QCWE
         Sv_he=CPM(IL,L)*TH(IL,L)*aa+GRAV*Z(IL,L) 
         TX=(HMNN(IL)-GRAV*Z(IL,L))/CPM(IL,L) 
         EST=(1.-CHI(IL,L))*ESW(TX)+CHI(IL,L)*ESI(TX)
         DRSSDT=EPS1*P(IL,L)
     1          *((1.-CHI(IL,L))*ESW(TX)*(RW3-RW2/TX)
     2          +CHI(IL,L)*ESI(TX)*(RI3-RI2/TX))
     3          /(TX*(P(IL,L)-EPS2*EST)**2)
         gamma_he=(RRL(IL,L)/CPM(IL,L))*DRSSDT
         a1=CPM(IL,L)*TH(IL,L)/RRL(IL,L)
         Cbeta=(1.+gamma_he*a1*(1+TVFA))/(1.+gamma_he)
         Cafa_he=GRAV/Sv_he
         Chs_he(IL,L)=Cafa_he*Cbeta
         Chu_he(IL,L)=Cafa_he
         Cqs_he(IL,L)=RRL(IL,L)*Cafa_he*(Cbeta-a1) 
         Cqu_he(IL,L)=1.0*Cafa_he*CPM(IL,L)*TVFA
c 0119P
         Chsav=0.5*(Chs_he(IL,L)+Chs_he(IL,L+1))
         Chuav=0.5*(Chu_he(IL,L)+Chu_he(IL,L+1))
         Cqsav=0.5*(Cqs_he(IL,L)+Cqs_he(IL,L+1))
         Cquav=0.5*(Cqu_he(IL,L)+Cqu_he(IL,L+1))
         aa=(ZCLF(IL)+CLD_he(IL,L+1))*0.5
         ZCLFav=MIN(ZCLF(IL),aa)
c 0113 v2 (local)
c         Chsav=Chs_he(IL,L)
c         Chuav=Chu_he(IL,L)
c         Cqsav=Cqs_he(IL,L)
c         Cquav=Cqu_he(IL,L)
c         ZCLFav=ZCLF(IL)
c
         Ch1d_he=ZCLFav*Chsav+(1.-ZCLFav)*Chuav 
         Cq1d_he=ZCLFav*Cqsav+(1.-ZCLFav)*Cquav 
c
         DZ_he=Z(IL,L)-Z(IL,L+1)
         DSLDZ_he=(HMN(IL,L)-HMNN(IL))/DZ_he
         DQTDZ_he=(QT(IL,L)-QTN(IL))/DZ_he
         aN2cld_he(IL)=Ch1d_he*DSLDZ_he+Cq1d_he*DQTDZ_he
c         write(*,*)L,'vn3334: ',aN2cld_he(IL),Ch1d_he,Cq1d_he
        IF ( IMXL(IL).EQ.(L+1) ) THEN
C
C         * CLOUD LIQUID AND ICE WATER CONTENTS FROM DIAGNOSTIC
C         * RELATIONSHIP.
C
          QLWC=(1.-CHI(IL,L))*QCW(IL)
          QIWC=CHI(IL,L)*QCW(IL)
C
C         * ADJUSTED WATER VAPOUR MIXING RATIO AND TEMPERATURE.
C
          QVN=QTN(IL)-QCW(IL)
          TN =(HV*QLWC+HS*QIWC-GRAV*Z(IL,L)+HMNN(IL))/CPM(IL,L)
C
C         * BUOYANCY FOR AIR AT TOP OF VIRTUAL MIXED LAYER IN AMBIENT
C         * AIR AT THAT LEVEL.
C
          QCWE=(XROW(IL,L+1,ILWC)+XROW(IL,L+1,IIWC))*DSR(IL,L)
          QVE=QH(IL,L)*DSR(IL,L)
          TV =TH(IL,L)*(1.+TVFA*QVE-(1.+TVFA)*QCWE)
          TPV=TN      *(1.+TVFA*QVN-(1.+TVFA)*QCW(IL) )
          BUOY=GRAV*( TPV-TV )/TV
C
C         * TEST FOR BUOYANCY.
C
c          IF ( BUOY.GE.0. .AND. 
c     1        .NOT.(BUOY.GT.BCR(IL).AND.QCW(IL).GT.QCWCRIT)   ) THENa
c 0323 
c         IF((aN2cld_he(IL).LE.0.0).and.(XROW(IL,L,IIWC).LE.1.e-6)) THEN
C itke55
          IF ( aN2cld_he(IL).LE.0. .AND.
     1  .NOT.(aN2cld_he(IL).LT.aN2m(IL).AND.QCW(IL).GT.QCWCRIT)) THEN
            IMXL(IL)=L
C
C         * VERTICALLY INTEGRATED LIQ. WATER ENERGY AND TOTAL WATER,
C         * AND DEPTH OF MIXED LAYER.
C
c*            TVPOT=TH(IL,L)*(1.+TVFA*QH(IL,L))/SHXKJ(IL,L)
c*            TVPPBL(IL)=TVPPBL(IL)+TVPOT*(ZF(IL,L)-ZF(IL,L+1))
            HINT(IL)=HINT(IL)+HMN(IL,L)*DSHJ(IL,L)
            QINT(IL)=QINT(IL)+QT (IL,L)*DSHJ(IL,L)
            DSMIX(IL)=DSMIX(IL)+DSHJ(IL,L)
            BCR(IL)=BUOY
c itke55
            aN2m(IL)=aN2cld_he(IL)
          ENDIF
c 0403
          IF ( INLCLM(IL).EQ.0 ) IMXL(IL)=ILEV 
        ENDIF 
  150  CONTINUE
  200 CONTINUE
C
C     TRACERS.
C
c      write(*,*)'n3276: bef loop-400'
      DO 400 N=1,NTRAC 
        IF ( ITRPHS(N).NE.0 .OR. N.EQ.ILWC .OR. N.EQ.IIWC ) THEN
          DO 420 IL=IL1,IL2 
            XINT (IL,N)=0.
            SXFLX(IL,N)=0.
  420     CONTINUE
          DO 440 L=ILEV,MSG+1,-1 
          DO 440 IL=IL1,IL2 
            IF ( L.GE.IMXL(IL) ) THEN
              XINT(IL,N)=XINT(IL,N)+XROW(IL,L+1,N)*DSHJ(IL,L)
            ENDIF
  440     CONTINUE
          DO 460 L=ILEV,MSG+1,-1 
          DO 460 IL=IL1,IL2 
            IF ( L.GE.IMXL(IL) ) THEN
C
C             * PERFORM SEMI-IMPLICIT TIME INTEGRATION TO DETERMINE
C             * THERMODYNAMIC PROPERTIES.
C
            FAC=GRAV/(PRESSG(IL)*DSMIX(IL))
            WEIGH=MIN(MAX(TAU(IL)/(TAU(IL)+DT),0.),1.)
c
c           WEIGH=MIN(MAX(TAU(IL)/(TAU(IL)+300.),0.),1.) 
            XROW(IL,L+1,N)=WEIGH*XROW(IL,L+1,N)+(1.-WEIGH)*XINT(IL,N)
c*     1                               /DSMIX(IL)+DT*FAC*SXFLX(IL,N)
     1            /DSMIX(IL)+DT*FAC*Frnlflx(IL)*SXFLX(IL,N)
            END IF         
  460     CONTINUE
        ENDIF
  400  CONTINUE
C 0113v3
C     * SAVE CLOUD WATER/ICE PROFILES AFTER MIXING AS PASSIVE TRACERS.
C
      IF ( ISAVLS.NE.0 ) THEN
        DO 470 L=MSG+1,ILEV
        DO 470 IL=IL1,IL2 
          XLWROL(IL,L)=XROW(IL,L+1,ILWC)
          XICROL(IL,L)=XROW(IL,L+1,IIWC)
  470   CONTINUE
      ENDIF
C
C======================================================================
C     * CALCULATE NEW THERMODYNAMIC VALUES IN MIXED LAYER FOR GIVEN
C     * MIXED LAYER DEPTH AND SURFACE FLUXES. EFFECTS OF FLUXES
C     * ACROSS TOP OF MIXED LAYER ARE ACCOUNTED FOR IN PARAMETERIZATIONS
C     * OF CONVECTION AND THEREFORE DO NOT AFFECT THESE CALCULATION.
C
      DO 550 L=ILEV,MSG+1,-1
       DO 525 IL=IL1,IL2
        IF ( L.GE.IMXL(IL) ) THEN
C
C         * LIQ. WATER STATIC ENERGY AND TOTAL WATER.
C
          FAC=GRAV/(PRESSG(IL)*DSMIX(IL))
          WEIGH=MIN(MAX(TAU(IL)/(TAU(IL)+DT),ZERO),ONE)
c         WEIGH=MIN(MAX(TAU(IL)/(TAU(IL)+300.),0.),1.) ! 03212017
c ref4 
c 
          HMNN(IL)=WEIGH*HMN(IL,L)+(1.-WEIGH)*HINT(IL)/DSMIX(IL)
cc     1            +DT*FAC*SHFLX(IL)
c*     1            +DT*FAC*FLXF_he*SHFLX(IL) 
     1            +DT*FAC*Frnlflx(IL)*SHFLX(IL) 
          a1=DT*FAC*FLXF_he*SHFLX(IL)
c Yanping modify (no non-local mixing when IMIX too shallow=ILEV) 
         QTN (IL)=WEIGH*QT (IL,L)+(1.-WEIGH)*QINT(IL)/DSMIX(IL)
     1            +DT*FAC*Frnlflx(IL)*SQFLX(IL)
c 0403 itke5
          IF ( QTN(IL).LE.0. ) CALL WRN('NLCLMXTKE',-2)    
          QTN(IL)=MAX(QTN(IL),0.)  
c
          DZ       =Z   (IL,L-1)-Z  (IL,L)
          DHLDZ(IL)=(HMN(IL,L-1)-HMN(IL,L))/DZ
          DRWDZ(IL)=(QT (IL,L-1)-QT (IL,L))/DZ
c 0323
c          ALMIX(IL)=MAX(ALMX(IL,L),ALMC(IL,L),10.) 
         ALMIX(IL)=XLMTKE(IL,L)
          LPBL=NINT(PBLT(IL))
          X(IL)=1.
        ELSE
          X(IL)=0.
        ENDIF
  525 CONTINUE 
C
      IDUM=0
      ICALL=5 
      CALL STATCLD5(QCW,ZCLF,SIGMA(1,L),ZCRAUT,QCWVAR,SSH,
     1               CVSG(1,L),QTN,HMNN,CHI(1,L),CPM(1,L),
     2               P(1,L),Z(1,L),RRL(1,L),ZER,X,
     3               ALMIX,DHLDZ,DRWDZ,IDUM,
     4               GRAV,DT,ILEV,ILG,IL1,IL2,ICVSG,ISUBG,
     5               L,ICALL                                 )
C
       DO 540 IL=IL1,IL2
          CLD_he(IL,L)=max(0.,ZCLF(IL))
          SSH_he(IL,L)=SSH(IL) 
        IF ( L.GE.IMXL(IL) ) THEN
C
C         * CLOUD LIQUID AND ICE WATER CONTENTS FROM DIAGNOSTIC
C         * RELATIONSHIP.
C
          QLWC=(1.-CHI(IL,L))*QCW(IL)
          QIWC=CHI(IL,L)*QCW(IL)
          XROW(IL,L+1,ILWC)=QLWC/DSR(IL,L)
          XROW(IL,L+1,IIWC)=QIWC/DSR(IL,L)
          aQCW=max(0.,XROW(IL,L+1,ILWC)+XROW(IL,L+1,IIWC)) 
C
C         * ADJUSTED WATER VAPOUR MIXING RATIO AND TEMPERATURE.
C
          QVN=QTN(IL)-QCW(IL)
c itke5
          QVN=max(0.,QTN(IL)-QCW(IL))
c
          QH(IL,L)=QVN/DSR(IL,L)
c          TH(IL,L)=(HMNN(IL)+RRL(IL,L)*aQCW-GRAV*Z(IL,L))/CPM(IL,L)
          aTH=(HMNN(IL)+RRL(IL,L)*aQCW-GRAV*Z(IL,L))/CPM(IL,L)
          TH(IL,L)=(HV*QLWC+HS*QIWC-GRAV*Z(IL,L)+HMNN(IL))/CPM(IL,L) 
          HMN(IL,L)=HMNN(IL)
          QT(IL,L)=QTN(IL)
        ENDIF
  540  CONTINUE
  550 CONTINUE
c
c 1102ref2 update TH, HMN, and QT within well mixed layer
       DO 552 IL=IL1,IL2
       DO 552 L = IMXL(IL),ILEV
          HMN(IL,L)=HMNN(IL)
          QT(IL,L)=QTN(IL)
c
          QLWC=(1.-CHI(IL,L))*QCW(IL)
          QIWC=CHI(IL,L)*QCW(IL)
          XROW(IL,L+1,ILWC)=QLWC/DSR(IL,L)
          XROW(IL,L+1,IIWC)=QIWC/DSR(IL,L)
          aQCW=max(0.,XROW(IL,L+1,ILWC)+XROW(IL,L+1,IIWC))
          TH(IL,L)=(HV*QLWC+HS*QIWC-GRAV*Z(IL,L)+HMNN(IL))/CPM(IL,L)
  552 CONTINUE
c end 1102ref2
c      
C*** add the remainder of the surface fluxes to the lowest layer variables
c**
        DO 555 IL=IL1,IL2
c 1025ref1
           IF (Frnlflx(IL).LT.1.) THEN
          FACsf=GRAV/(PRESSG(IL)*DSHJ(IL,ILEV))
         QH(IL,ILEV)=QH(IL,ILEV)+DT*FACsf*(1.-Frnlflx(IL))*SQFLX(IL) 
         a1=DT*FACsf*(1.-Frnlflx(IL))
         TH(IL,ILEV)=TH(IL,ILEV)+a1*SHFLX(IL)/CPM(IL,ILEV)
         QT(IL,ILEV) = QT(IL,ILEV)+DT*FACsf*(1.-Frnlflx(IL))*SQFLX(IL) 
         HMN(IL,ILEV)=HMN(IL,ILEV)+DT*FACsf*(1.-Frnlflx(IL))*SHFLX(IL) 
           ENDIF ! Frnlflx
  555   CONTINUE
c 1025ref1 
       DO 557 IL=IL1,IL2
          aa_he=Frnlflx(IL) 
        IF (aa_he.lt.1.) THEN
          FACsf=GRAV/(PRESSG(IL)*DSHJ(IL,ILEV))
       DO 556 N=1,NTRAC
       IF (ITRPHS(N).NE.0 .OR. N.EQ.ILWC .OR. N.EQ.IIWC ) THEN
          a1 = XROW(IL,ILEV+1,N)
          XROW(IL,ILEV+1,N)=a1 + DT*FACsf*aa_he*SXFLX(IL,N)
       END IF
  556  CONTINUE
       ENDIF
  557  CONTINUE
c
C     * SAVE CONDENSATION/DEPOSITION TENDENCIES.
C
c      write(*,*)'nl600: TH=',TH(1,ILEV),QH(1,ILEV)
      IF ( ISAVLS.NE.0 ) THEN
        DO 600 L=MSG+1,ILEV
        DO 600 IL=IL1,IL2 
          CNDROL(IL,L)=(XROW(IL,L+1,ILWC)-XLWROL(IL,L))/DT
          DEPROL(IL,L)=(XROW(IL,L+1,IIWC)-XICROL(IL,L))/DT
  600   CONTINUE
      ENDIF
C
      RETURN
C-----------------------------------------------------------------------
      END
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.  
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}
