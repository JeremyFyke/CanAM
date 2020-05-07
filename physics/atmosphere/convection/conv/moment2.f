!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      SUBROUTINE MOMENT2(DUDT,DVDT,DU,ALPHA,DP,ED,EU,MC,MD,MU,
     1                   P,QD,QU,QHAT,SD,SU,SHAT,T,U,V,Z,ZF,
     2                   DSR,DSUBCLD,JB,JD,JT,
     3                   MSG,DT,GRAV,CPRES,RGAS,ILEV,IL1G,IL2G,ILG,JLAT)
C
C     * MAY 27/2006 - M.LAZARE.    NEW VERSION FOR GCM15F:
C     *                            - NOW USES INTERNAL WORK ARRAYS
C     *                              INSTEAD OF PASSED WORKSPACE.    
C     * MAY 05/03 - K.VONSALZEN    PREVIOUS VERSION MOMENT UP TO GCM15E.
C     * JULY 17/92. - GUANG JUN ZHANG, M.LAZARE. ORIGINAL PORT.
C
C     * PERFORMS MOMENTUM MIXING DUE TO CUMULUS PARAMETRIZATION.
C
      IMPLICIT REAL   (A-H,O-Z),
     +INTEGER (I-N)

      PARAMETER(NBF=10)
 
      REAL   DUDT(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   DVDT(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   DSR(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   DU(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   ALPHA(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   DP(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   ED(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   EU(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   MC(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   MD(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   MU(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   P(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   QD(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   QU(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   QHAT(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   SD(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   SU(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   SHAT(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   T(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   U(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   V(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   Z(ILG,ILEV) !<Variable description\f$[units]\f$
      REAL   ZF(ILG,ILEV) !<Variable description\f$[units]\f$

C    
      REAL   DSUBCLD(ILG) !<Variable description\f$[units]\f$
C
      INTEGER   JB(ILG) !<Variable description\f$[units]\f$   
      INTEGER   JD(ILG) !<Variable description\f$[units]\f$
      INTEGER   JT(ILG) !<Variable description\f$[units]\f$

C==================================================================
C PHYSICAL (ADJUSTABLE) PARAMETERS
C
C Define and document here any adjustable parameters.
C This should be variable described using the Doxygen format above as
C well as a description of its minimum/default/maximum.
C
C Here is an example,
C
C REAL BETA !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
C           !! It is compute differently when using bulk or PAM aerosols.
C           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
C==================================================================

C
C     * INTERNAL WORK FIELDS.
C
      REAL   AC(ILG,ILEV),    AD(ILG,ILEV),    AU(ILG,ILEV),
     1       ACFL(ILG,ILEV),  ADFL(ILG,ILEV),  AUFL(ILG,ILEV),
     2       B1(ILG,ILEV),    B1FL(ILG,ILEV),  BD(ILG,ILEV),
     3       BU(ILG,ILEV),    D0(ILG,ILEV),    D0HAT(ILG,ILEV), 
     4       DELPX(ILG,ILEV), DELPY(ILG,ILEV), DZ(ILG,ILEV),
     5       DZF(ILG,ILEV),   EC(ILG,ILEV),    E(ILG,ILEV), 
     6       EHAT(ILG,ILEV),  RHO(ILG,ILEV),   RHOHAT(ILG,ILEV),
     7       UHAT(ILG,ILEV),  VHAT(ILG,ILEV),  UC(ILG,ILEV), 
     8       VC(ILG,ILEV),    W0(ILG,ILEV),    W1(ILG,ILEV),
     9      W0FL(ILG,ILEV),  W1FL(ILG,ILEV) 
C
      REAL   COSA(ILG),    SINA(ILG),    CCX(ILG),     CCY(ILG),
     1       UMN(ILG),     VMN(ILG),     DEP(ILG)  
C
      REAL   FX(ILG,ILEV,NBF), HX(ILG,ILEV,NBF),  DX(ILG,ILEV,NBF),
     1       AA(ILG,ILEV,NBF), BB(ILG,ILEV,NBF),  CC(ILG,ILEV,NBF), 
     2       FY(ILG,ILEV,NBF), HY(ILG,ILEV,NBF),  DY(ILG,ILEV,NBF) 
C  
      COMMON/CONST/ALFA1(NBF),ALFA2(NBF),BSJ0(NBF),BSJ1(NBF), 
     1             BSJ0CHI,FACTOR 
      COMMON/TAU/TAU(NBF) 
      COMMON/RLMT/N,RC,RMAX 
C----------------------------------------------------------------------
C***********************************************************************
CCCCC INITIALIZE RELEVANT INTERFACIAL AND MIDLAYER VARIABLES     CCCCC
C***********************************************************************
      RC=3000.
      CHI=3.8317/RC 
      SHAPE=0.8 
C
      DO 5 J=MSG+1,ILEV 
      DO 5 IL=IL1G,IL2G 
        BU(IL,J)=0. 
        ALPHA(IL,J)=0.5 
        BD(IL,J)=0. 
        DELPX(IL,J)=0. 
        DELPY(IL,J)=0. 
        EC(IL,J)=EU(IL,J)+ED(IL,J)
        IF(T(IL,J).GT.0.)                                   THEN
            RHO(IL,J)=100.*P(IL,J)/(RGAS*T(IL,J)) 
        ENDIF 
    5 CONTINUE
C
      DO 10 N=1,NBF 
      DO 10 J=MSG+1,ILEV
      DO 10 IL=IL1G,IL2G
        FX(IL,J,N)=0. 
        FY(IL,J,N)=0. 
        HX(IL,J,N)=0. 
        HY(IL,J,N)=0. 
   10 CONTINUE
C
      DO 15 J=MSG+2,ILEV
      DO 15 IL=IL1G,IL2G
        BU(IL,J)=(   SU(IL,J)-SHAT(IL,J)+0.608*( QU(IL,J) 
     1          *(SU(IL,J)-GRAV/CPRES*ZF(IL,J))-QHAT(IL,J)
     2          *(SHAT(IL,J)-GRAV/CPRES*ZF(IL,J)) )  )
     3          /( (SHAT(IL,J)-GRAV/CPRES*ZF(IL,J)) 
     4          *(1.+.608*QHAT(IL,J)) )*GRAV
        BD(IL,J)=(   SD(IL,J)-SHAT(IL,J)+0.608*( QD(IL,J) 
     1          *(SD(IL,J)-GRAV/CPRES*ZF(IL,J))-QHAT(IL,J)
     2          *(SHAT(IL,J)-GRAV/CPRES*ZF(IL,J)) )  )
     3          /( (SHAT(IL,J)-GRAV/CPRES*ZF(IL,J)) 
     4          *(1.+.608*QHAT(IL,J)) )*GRAV
   15 CONTINUE
C
      DO 20 IL=IL1G,IL2G
        UMN(IL)=0.
        VMN(IL)=0.
C       DEP(IL)=0.
        COSA(IL)=0.
        SINA(IL)=0.  
        CCX(IL)=0.
        CCY(IL)=0.
   20 CONTINUE
C                                                                
      DO 25 J=1,ILEV
      DO 25 IL=IL1G,IL2G
        IF(J.GE.JT(IL) .AND. J.LT.JB(IL))                           THEN
          UMN(IL)=UMN(IL)+U(IL,J)*P(IL,J)/T(IL,J)*
     1            (ZF(IL,J)-ZF(IL,J+1))                
          VMN(IL)=VMN(IL)+V(IL,J)*P(IL,J)/T(IL,J)*
     1            (ZF(IL,J)-ZF(IL,J+1))                
C         DEP(IL)=DEP(IL)+P(IL,J)/T(IL,J)*(ZF(IL,J)-ZF(IL,J+1))   
        ENDIF                      
   25 CONTINUE  
C
      DO 30 IL=IL1G,IL2G
        WINDMAG=SQRT(UMN(IL)**2+VMN(IL)**2)
C       IF(DEP(IL).NE.0. .AND. WINDMAG.NE.0.)                       THEN
        IF(WINDMAG.NE.0.)                                           THEN
          COSA(IL)=UMN(IL)/WINDMAG
          SINA(IL)=VMN(IL)/WINDMAG
C         CCX(IL)=0.*UMN(IL)/DEP(IL)
C         CCY(IL)=0.*VMN(IL)/DEP(IL)
        ENDIF
   30 CONTINUE 
C
      DO 35 J=MSG+1,ILEV
      DO 35 IL=IL1G,IL2G
        IF(J.GT.MSG+1)                                            THEN
         RHOHAT(IL,J)=ALPHA(IL,J)*RHO(IL,J-1)+(1.-ALPHA(IL,J))*RHO(IL,J) 
         DZF(IL,J)=Z(IL,J-1)-Z(IL,J) 
         UHAT(IL,J)=ALPHA(IL,J)*U(IL,J-1)+(1.-ALPHA(IL,J))*U(IL,J) 
         VHAT(IL,J)=ALPHA(IL,J)*V(IL,J-1)+(1.-ALPHA(IL,J))*V(IL,J) 
        ELSE
         RHOHAT(IL,J)=RHO(IL,J)
         DZF(IL,J)=ZF(IL,J)-Z(IL,J)
         UHAT(IL,J)=U(IL,J)
         VHAT(IL,J)=V(IL,J)
        ENDIF 
        UC(IL,J)=UHAT(IL,J) 
        VC(IL,J)=VHAT(IL,J) 
   35 CONTINUE
C
      DO 40 J=MSG+1,ILEV
      DO 40 IL=IL1G,IL2G
        IF(J.LT.ILEV)                                         THEN
           DZ(IL,J)=ZF(IL,J)-ZF(IL,J+1) 
        ELSE
           DZ(IL,ILEV)=ZF(IL,ILEV)
        ENDIF 
   40 CONTINUE
C     ******************************************************************
C     AU, AD,AC ARE ACTUAL FRACTIONAL CLOUD AREA TIMES GRAV 
C     ******************************************************************
      DO 75 J=MSG+1,ILEV
      DO 75 IL=IL1G,IL2G
        IF(J.GE.JT(IL))                                      THEN 
           AU(IL,J)=MU(IL,JB(IL))/RHOHAT(IL,JB(IL)) 
        ELSE
           AU(IL,J)=0.
        ENDIF 
        IF(J.GE.JD(IL))                                       THEN
           AD(IL,J)=-MD(IL,JD(IL))/ RHOHAT(IL,JD(IL)) 
        ELSE
           AD(IL,J)=0.
        ENDIF 
        AC(IL,J)=AU(IL,J)+AD(IL,J)
        IF(AC(IL,J).GT.0.)                                   THEN 
           W0(IL,J)=MC(IL,J)/(RHOHAT(IL,J)*AC(IL,J))
        ELSE
           W0(IL,J)=0.
        ENDIF 
   75 CONTINUE
C
      DO 80 J=MSG+1,ILEV
      DO 80 IL=IL1G,IL2G
        IF(J.LT.ILEV)                                     THEN
           ACFL(IL,J)=ALPHA(IL,J)*AC(IL,J)+(1.-ALPHA(IL,J))*AC(IL,J+1)
           AUFL(IL,J)=ALPHA(IL,J)*AU(IL,J)+(1.-ALPHA(IL,J))*AU(IL,J+1)
           ADFL(IL,J)=ALPHA(IL,J)*AD(IL,J)+(1.-ALPHA(IL,J))*AD(IL,J+1)
           W0FL(IL,J)=ALPHA(IL,J)*W0(IL,J)+(1.-ALPHA(IL,J))*W0(IL,J+1)
        ELSE
           ACFL(IL,J)=ALPHA(IL,J)*AC(IL,J)
           AUFL(IL,J)=ALPHA(IL,J)*AU(IL,J)
           ADFL(IL,J)=ALPHA(IL,J)*AD(IL,J)
           W0FL(IL,J)=ALPHA(IL,J)*W0(IL,J)
        ENDIF 
   80 CONTINUE
C
      DO 250 J=MSG+1,ILEV 
      DO 250 IL=IL1G,IL2G 
        IF(J.LT.JB(IL) .AND. J.GE.JT(IL) .AND. ACFL(IL,J).GT.0.)   THEN 
           D0(IL,J)=( MC(IL,J+1)-MC(IL,J) ) 
     1              /(RHO(IL,J)*DZ(IL,J)*ACFL(IL,J))
        ELSE
           IF(J.EQ.JB(IL) .AND. ACFL(IL,J).GT.0. )                 THEN 
              D0(IL,J)= -MC(IL,J)/(RHO(IL,J)*DZ(IL,J)*ACFL(IL,J)) 
           ELSE 
              D0(IL,J)=0. 
           ENDIF
        ENDIF 
        IF(J.LT.JB(IL) .AND. J.GE.JT(IL) .AND. ACFL(IL,J).GT.0. 
     1     .AND. ADFL(IL,J).GT.0. .AND. AUFL(IL,J).GT.0.)          THEN 
           E(IL,J)=1./CHI**2*ADFL(IL,J)/(ACFL(IL,J)*RHO(IL,J))
     1             *( 1./(AUFL(IL,J)*DZ(IL,J))
     2             *(MU(IL,J)-MU(IL,J+1))-1./(ADFL(IL,J)*DZ(IL,J))
     3             *(MD(IL,J)-MD(IL,J+1)) ) 
     4       *SHAPE/FACTOR
        ELSE
           E(IL,J)=0. 
        ENDIF 
  250 CONTINUE
C
      DO 275 J=MSG+1,ILEV 
      DO 275 IL=IL1G,IL2G 
        IF(J.GT.MSG+1)                                            THEN
          D0HAT(IL,J)=ALPHA(IL,J)*D0(IL,J-1)+(1.-ALPHA(IL,J))*D0(IL,J)
          EHAT(IL,J)=ALPHA(IL,J)*E(IL,J-1)+(1.-ALPHA(IL,J))*E(IL,J) 
        ELSE
          D0HAT(IL,J)=(1.-ALPHA(IL,J))*D0(IL,J) 
          EHAT(IL,J)=(1.-ALPHA(IL,J))*E(IL,J) 
        ENDIF 
  275 CONTINUE
C     **********************************************
C     CALCULATE FIRST HARMONICS IN THERMODYNAMICS 
C     **********************************************
      DO 325 J=MSG+1,ILEV 
      DO 325 IL=IL1G,IL2G 
        IF( J.GE.JD(IL) .AND. J.LE.JB(IL) .AND. AU(IL,J).GT.0.
     1      .AND. AD(IL,J).GT.0. .AND. AC(IL,J).GT.0. )             THEN
          W1(IL,J)=SHAPE/FACTOR*(MU(IL,J)/AU(IL,J)-MD(IL,J)/AD(IL,J)) 
     1             *AD(IL,J)/(AC(IL,J)*RHOHAT(IL,J))
          B1(IL,J)=SHAPE/FACTOR*(BU(IL,J)-BD(IL,J))*AD(IL,J)/AC(IL,J) 
        ELSE
          W1(IL,J)=0. 
          B1(IL,J)=0. 
        ENDIF 
  325 CONTINUE
C
      DO 350 J=MSG+1,ILEV 
      DO 350 IL=IL1G,IL2G 
        IF(J.LT.ILEV)                                            THEN 
          W1FL(IL,J)=ALPHA(IL,J)*W1(IL,J)+(1.-ALPHA(IL,J))*W1(IL,J+1) 
          B1FL(IL,J)=ALPHA(IL,J)*B1(IL,J)+(1.-ALPHA(IL,J))*B1(IL,J+1) 
        ELSE
          W1FL(IL,J)=ALPHA(IL,J)*W1(IL,J) 
          B1FL(IL,J)=ALPHA(IL,J)*B1(IL,J) 
        ENDIF 
  350 CONTINUE
C
      DO 500 N=1,NBF
      DO 500 J=MSG+1,ILEV 
      DO 500 IL=IL1G,IL2G 
        IF(J.LT.JB(IL) .AND. J.GE.JT(IL) .AND. MC(IL,J).GT.0. 
     1     .AND. MC(IL,J+1).GT.0.)                                  THEN
           FX(IL,J,N)=2.*RHO(IL,J)/BSJ0(N)**2
     1         *( D0(IL,J)*E(IL,J)*CHI**2*COSA(IL)*ALFA1(N) 
     2         +2.*W0FL(IL,J)*RC/RMAX**2*BSJ1(N)
     3         *( (EHAT(IL,J)-EHAT(IL,J+1))/DZ(IL,J)*CHI*COSA(IL) 
     4         *BSJ0CHI+(U (IL,J)-U (IL,J+1))/DZ(IL,J) )
     5         -(D0HAT(IL,J)-D0HAT(IL,J+1))/DZ(IL,J)*W1FL(IL,J)*COSA(IL)
     6         *(ALFA2(N)-ALFA1(N))    -2.*( (W0(IL,J)-W0(IL,J+1))
     7         *(W1(IL,J)-W1(IL,J+1))/DZ(IL,J)**2 
     8         -W0FL(IL,J)*W1FL(IL,J) 
     9         *( LOG(RHO(IL,J-1))/(DZ(IL,J)*DZF(IL,J))
     A         -(1./DZF(IL,J)+1./DZF(IL,J+1))/DZ(IL,J)
     B         *LOG(RHO(IL,J)) 
     C         +LOG(RHO(IL,J+1))/(DZ(IL,J)*DZF(IL,J+1)) ) )
     D         *COSA(IL)*ALFA1(N) 
     E         +(RHOHAT(IL,J)*B1(IL,J)-RHOHAT(IL,J+1)*B1(IL,J+1)) 
     F         /(DZ(IL,J)*RHO(IL,J))*COSA(IL)*ALFA1(N) )
           FY(IL,J,N)=2.*RHO(IL,J)/BSJ0(N)**2
     1         *( D0(IL,J)*E(IL,J)*CHI**2*SINA(IL)*ALFA1(N) 
     2         +2.*W0FL(IL,J)*RC/RMAX**2*BSJ1(N)
     3         *( (EHAT(IL,J)-EHAT(IL,J+1))/DZ(IL,J)*CHI*SINA(IL) 
     4         *BSJ0CHI+(V (IL,J)-V (IL,J+1))/DZ(IL,J) )
     5         -(D0HAT(IL,J)-D0HAT(IL,J+1))/DZ(IL,J)*W1FL(IL,J)*SINA(IL)
     6         *(ALFA2(N)-ALFA1(N))    -2.*( (W0(IL,J)-W0(IL,J+1))
     7         *(W1(IL,J)-W1(IL,J+1))/DZ(IL,J)**2 
     8         -W0FL(IL,J)*W1FL(IL,J) 
     9         *( LOG(RHO(IL,J-1))/(DZ(IL,J)*DZF(IL,J))
     A         -(1./DZF(IL,J)+1./DZF(IL,J+1))/DZ(IL,J)
     B         *LOG(RHO(IL,J)) 
     C         +LOG(RHO(IL,J+1))/(DZ(IL,J)*DZF(IL,J+1)) ) )
     D         *SINA(IL)*ALFA1(N) 
     E         +(RHOHAT(IL,J)*B1(IL,J)-RHOHAT(IL,J+1)*B1(IL,J+1)) 
     F         /(DZ(IL,J)*RHO(IL,J))*SINA(IL)*ALFA1(N) )
        ENDIF 
  500 CONTINUE
C  
      DO 525 N=1,NBF
      DO 525 IL=IL1G,IL2G 
        AA(IL,MSG+1,N)=0. 
        BB(IL,MSG+1,N)=1./ DZF(IL,MSG+2)
        CC(IL,MSG+1,N)=-1./ DZF(IL,MSG+2) 
  
        AA(IL,ILEV,N)=1./ DZF(IL,ILEV)
        BB(IL,ILEV,N)=-1./ DZF(IL,ILEV) 
        CC(IL,ILEV,N)=0.
  
        DX(IL,MSG+1,N)=B1(IL,MSG+2)*ALFA1(N)*2
     1               *COSA(IL)/BSJ0(N)**2 
        DX(IL,ILEV,N)=B1(IL,ILEV)*ALFA1(N)*2
     1              *COSA(IL)/BSJ0(N)**2
  
        DY(IL,MSG+1,N)=B1(IL,MSG+2)*ALFA1(N)*2
     1               *SINA(IL)/BSJ0(N)**2 
        DY(IL,ILEV,N)=B1(IL,ILEV)*ALFA1(N)*2
     1              *SINA(IL)/BSJ0(N)**2
  525 CONTINUE
C
      DO 550 N=1,NBF
      DO 550 J=MSG+2,ILEV-1 
      DO 550 IL=IL1G,IL2G 
        AA(IL,J,N)=1./( DZ(IL,J)*DZF(IL,J) )
        BB(IL,J,N)=-( 1./DZ(IL,J)*(1./DZF(IL,J)+1./DZF(IL,J+1)) 
     1           +(TAU(N)/RMAX)**2 )
        CC(IL,J,N)=1./( DZ(IL,J)*DZF(IL,J+1) )
  
        DX(IL,J,N)=FX(IL,J,N) 
        DY(IL,J,N)=FY(IL,J,N) 
  550 CONTINUE
C
      DO 575 N=1,NBF
      DO 575 IL=IL1G,IL2G 
        CC(IL,MSG+1,N)=CC(IL,MSG+1,N)/BB(IL,MSG+1,N)
        DX(IL,MSG+1,N)=DX(IL,MSG+1,N)/BB(IL,MSG+1,N)
        DY(IL,MSG+1,N)=DY(IL,MSG+1,N)/BB(IL,MSG+1,N)
  575 CONTINUE
C
      DO 600 N=1,NBF
      DO 600 J=MSG+2,ILEV 
      DO 600 IL=IL1G,IL2G 
        CC(IL,J,N)=CC(IL,J,N)/(BB(IL,J,N)-AA(IL,J,N)*CC(IL,J-1,N))
        DX(IL,J,N)=(DX(IL,J,N)-AA(IL,J,N)*DX(IL,J-1,N)) 
     1           /(BB(IL,J,N)-AA(IL,J,N)*CC(IL,J-1,N))
        DY(IL,J,N)=(DY(IL,J,N)-AA(IL,J,N)*DY(IL,J-1,N)) 
     1           /(BB(IL,J,N)-AA(IL,J,N)*CC(IL,J-1,N))
  600 CONTINUE
C
      DO 650 N=1,NBF
      DO 650 J=ILEV-1,MSG+1,-1
      DO 650 IL=IL1G,IL2G 
        DX(IL,J,N)=DX(IL,J,N)-CC(IL,J,N)*DX(IL,J+1,N) 
        DY(IL,J,N)=DY(IL,J,N)-CC(IL,J,N)*DY(IL,J+1,N) 
  650 CONTINUE
C
      DO 700 N=1,NBF
      DO 700 J=MSG+1,ILEV 
      DO 700 IL=IL1G,IL2G 
        HX(IL,J,N)=DX(IL,J,N) 
        HY(IL,J,N)=DY(IL,J,N) 
        DELPX(IL,J)=DELPX(IL,J)+HX(IL,J,N)*BSJ1(N)
        DELPY(IL,J)=DELPY(IL,J)+HY(IL,J,N)*BSJ1(N)
  700 CONTINUE
C
      DO 850 J=MSG+1,ILEV 
      DO 850 IL=IL1G,IL2G 
        DELPX(IL,J)=DELPX(IL,J)/RC
        DELPY(IL,J)=DELPY(IL,J)/RC
  850 CONTINUE
C     ************************************
C     CALCULATE THE CLOUD MEAN WIND 
C     ************************************
      DO 875 J=ILEV-1,MSG+1,-1
      DO 875 IL=IL1G,IL2G 
        IF(MC(IL,J).GT.0. 
     1         .AND. J.GT.JT(IL) .AND.J.LT.JB(IL))      THEN 
           UC(IL,J)=1./( MC(IL,J)-DZ(IL,J)*(EC(IL,J)/2.-DU(IL,J))
     1           *ALPHA(IL,J+1) ) *(  MC(IL,J+1)*UC(IL,J+1) + DZ(IL,J)
     2           *( EC(IL,J)*U(IL,J) + (EC(IL,J)/2.-DU(IL,J)) 
     3           *(1.-ALPHA(IL,J+1))*UC(IL,J+1) 
     4           +  EC(IL,J)/2. 
     5           *( -BSJ0CHI/(2.*CHI*DZ(IL,J)) 
     6           *( LOG(MC(IL,J))-LOG(MC(IL,J+1)) )
     7           *W1FL(IL,J)*COSA(IL)
     8           + BSJ0CHI*CHI*E(IL,J)*COSA(IL) )
     9           -EC(IL,J)/2.*CCX(IL) 
     A           -ACFL(IL,J)*DELPX(IL,J) )  ) 
           VC(IL,J)=1./( MC(IL,J)-DZ(IL,J)*(EC(IL,J)/2.-DU(IL,J))
     1           *ALPHA(IL,J+1) ) *(  MC(IL,J+1)*VC(IL,J+1) + DZ(IL,J)
     2           *( EC(IL,J)*V(IL,J) + (EC(IL,J)/2.-DU(IL,J)) 
     3           *(1.-ALPHA(IL,J+1))*VC(IL,J+1) 
     4           +  EC(IL,J)/2. 
     5           *( -BSJ0CHI/(2.*CHI*DZ(IL,J)) 
     6           *( LOG(MC(IL,J))-LOG(MC(IL,J+1)) )
     7           *W1FL(IL,J)*SINA(IL)
     8           + BSJ0CHI*CHI*E(IL,J)*SINA(IL) )
     9           -EC(IL,J)/2.*CCY(IL) 
     A           -ACFL(IL,J)*DELPY(IL,J) )  ) 
        ENDIF 
  875 CONTINUE 
C 
      RNU=1.
      DO 950 J=MSG+1,ILEV
      DO 950 IL=IL1G,IL2G
        IF( J.GE.JT(IL) .AND. J.LE.JB(IL) )                         THEN
           UHAT(IL,J)=UHAT(IL,J)+RNU*ALPHA(IL,J)*DT*DUDT(IL,J-1)
           VHAT(IL,J)=VHAT(IL,J)+RNU*ALPHA(IL,J)*DT*DVDT(IL,J-1)
           DPEFF=DSR(IL,J)*DP(IL,J)
           IF(J.EQ.JT(IL))                                     THEN
             DUDT(IL,J)=1./(1+RNU*ALPHA(IL,J+1)*MC(IL,J+1)*DT/DPEFF)*
     1                  MC(IL,J+1)*(UC(IL,J+1)-UHAT(IL,J+1))/DPEFF 
             DVDT(IL,J)=1./(1+RNU*ALPHA(IL,J+1)*MC(IL,J+1)*DT/DPEFF)*
     1                  MC(IL,J+1)*(VC(IL,J+1)-VHAT(IL,J+1))/DPEFF 
           ELSE IF(J.LT.JB(IL))                                THEN
             DUDT(IL,J)=1./(1+RNU*ALPHA(IL,J+1)*MC(IL,J+1)*DT/DPEFF)
     1                 *(MC(IL,J+1)*(UC(IL,J+1)-UHAT(IL,J+1)) 
     2                 -MC(IL,J)*(UC(IL,J)-UHAT(IL,J)))/DPEFF
             DVDT(IL,J)=1./(1+RNU*ALPHA(IL,J+1)*MC(IL,J+1)*DT/DPEFF)
     1                 *(MC(IL,J+1)*(VC(IL,J+1)-VHAT(IL,J+1)) 
     2                 -MC(IL,J)*(VC(IL,J)-VHAT(IL,J)))/DPEFF
           ELSE 
             DUDT(IL,J)=-1./DSUBCLD(IL)*MC(IL,J)*(UC(IL,J)-UHAT(IL,J)) 
             DVDT(IL,J)=-1./DSUBCLD(IL)*MC(IL,J)*(VC(IL,J)-VHAT(IL,J)) 
           ENDIF
        ENDIF 
  950 CONTINUE
C  
      RETURN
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
