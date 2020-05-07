!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      SUBROUTINE DYNCAL4D
     1                 ( RUJ, RVJ, RTJ, RQJ, RPSJ, RXJ, XUJ, XVJ,
     2                   EJ, TUJ, TVJ, QUJ, QVJ,
     3                   NI2, NI, NK, NM, ITRAC, NTRAC,
     4                   ZJ, DJ, UJ, VJ, TJ, QJ, PSJ, PSLMJ, PSTHJ, XJ,
     5                   VGRPSJ, SGDTJK, SSDRJK, PHIJK,
     6                   OMSPJ, HSJ, DBAR, UBAR, VBAR,
     7                   DSGJ, DSHJ, DLNSGJ, D1SGJ,
     8                   A1SGJ, B1SGJ, D2SGJ, A2SGJ, B2SGJ,
     9                   DB, D2B, FJ, R, RV, CPD, CPV, GRAV, JLAT)
C
C     * FEB 04/2004 - M.LAZARE.   NEW VERSION FOR GCM13D ONWARD, WHICH
C     *                           USES ADDITIONAL WORK ARRAYS "DBAR",
C     *                           "UBAR" AND "VBAR" TO ELIMINATE
C     *                           UNNECESSARY REPEATED CALCULATIONS NEAR
C     *                           THE END OF THIS ROUTINE.
C     * JAN 08/2004 - M.LAZARE.   FINAL INSTALLED VERSION FOR IBM (DYNCAL4C):
C     *                           - "ISTR" ADDED TO "INTVLS" COMMON BLOCK.
C     *                           - MODIFY LENGTHS OF CHARACTER STRINGS
C     *                             PASSED IN PRNTROW CALLS TO CONFORM
C     *                             TO PROPER LENGTH EXPECTED BY THE
C     *                             CHARACTER DECLARATIONS IN THE SUBROUTINE,
C     *                             SO THAT THE PRINTOUT WILL NOT BE GARBLED.
C     *                           - "FIZDYN" OPTION REMOVED (INCLUDING
C     *                             CALLED COMMON DECKS) AND HENCE
C     *                             "SHUMREF" AND "MOIST" IN CALL AS WELL.
C     * JUl 10/2003 - M.LAZARE.   NEW WORKING VERSION FOR IBM (DYNCAL4B).
C     *                           - ADD USE OF "DYN_PAKFLDS_13B" AND
C     *                             "DYNTEND_ROWFLDS_13B" MODULES, ALONG
C     *                             WITH "PACK_FIZDYN_13B" COMMON DECK.
C     *                           - PASS IN "SHUMREF", "PSJ" AND DO ALL
C     *                             "DYNTEND" CALCULATIONS, INCLUDING "DQDSROW"
C     *                             AND ZEROING OF MISSING MOISTURE LEVELS,
C     *                             IN THIS ROUTINE.
C     *                           - "FIZDYN"->"DYNTEND".
C     *                           - "NC4TO8" REPLACES HOLLERITHS AND IMPLICIT
C     *                             STATEMENT FOR F90 ADDED.
C     * MAY 15/96 - M.LAZARE.     PREVIOUS VERSION DYNCAL4 FOR GCM13A.
C     *                           - DYNAMICS FOR MOISTURE VARIABLE NOW
C     *                             ONLY DONE IF NM.NE.0 (I.E. BRACKETED
C     *                             BY "IF" BLOCKS IN 3 PLACES, FOR S/L).
C     * JAN 10/94 - M.LAZARE.     - WROW ONLY SAVED FOR FIZDYN OPTION.
C     *                           - CALLS NEW COMFIZD2 WHICH HAS
C     *                             WROW DIMENSION ADDED.
C     * DEC 27/90 - M.LAZARE.     PREVIOUS VERSION DYNCAL3.

C     * DYNAMIQUE DU MODELE SPECTRAL SEMI-IMPLICITE,
C     * AUX ELEMENTS FINIS CONSTANTS PAR MORCEAUX.
C     * CALCUL DE LA CONTRIBUTION DES TERMES NON-LINEAIRES
C     * AUX COTES DROITS DES EQUATIONS POUR LA LATITUDE J.
C     * TOUTES LES VARIABLES IMPLIQUEES SONT DEFINEES AU TEMPS T.

C     * THE "N"-TRACER FORMULATION INVOLVES EXTERIOR LOOPING OVER
C     * 1,N TRACERS FOR ALL NECESSARY CALCULATIONS.

C     * RIGHT-HAND SIDES ARE INITIALIZED FROM PHYSICS TENDENCIES.
C     * THE RIGHT-HAND SIDES ARE CALCULATED FOR THE MOMENTUM (U,V)
C     * EQUATIONS; CONVERSION TO VORTICITY AND DIVERGENCE IS
C     * DONE DURING THE SPECTRAL TRANSFORM.

C     * NK         : NOMBRE DE COUCHES.
C     * NM         : NOMBRE DE COUCHES D'HUMIDITE.
C     * NI         : NOMBRE DE LONGITUDES.
C     * NI2        : LONGUEUR DES VECTEURS

C     * FJ         : PARAMETRE DE CORIOLIS.
C     * R          : CONSTANTE DES GAZ POUR L'AIR SEC.
C     * RV         : CONSTANTE DES GAZ POUR LA VAPEUR D'EAU.
C     * CPD        : CHALEUR SPECIFIQUE DE L'AIR SEC.
C     * CPV        : CHALEUR SPECIFIQUE DE LA VAPEUR D'EAU.
C     * GRAV       : GRAVITATIONAL CONSTANT.
C     * MOIST      : LOGICAL SWITCH INDICATING MOISTURE VARIABLE.
C     * JLAT       : GAUSSIAN LATITUDE LOOP INDEX FOR DEBUGGING.

C     * ON CALCULE LES QUANTITES:                                COUCHE
C     * ------------------------                           (G: VENTS)
C     *                                                    (H: THERMO.)

C     * RUJ(I,K)   : PARTIE DU COTE DROIT, EQN DU VENT ZONAL.          G
C     * RVJ(I,K)   : PARTIE DU COTE DROIT, EQN DU VENT MERIDIONAL.     G
C     * RTJ(I,K)   : PARTIE DU COTE DROIT, EQN THERMODYNAMIQUE.        H
C     * RQJ(I,KM)  : PARTIE DU COTE DROIT, EQUATION DE L'HUMIDITE.     H
C     * RXJ(I,K,N) : PARTIE DU COTE DROIT, EQN DU TRACEUR.             H
C     * RPSJ(I)    : COTE DROIT DE L'EQUATION DE CONTINUITE.
C     * EJ(I,K)    : TERMES D'ENERGIE DANS L'EQN DE LA DIVERGENCE.     G
C     * XUJ(I,K,N) : LE PRODUIT  X*U .                                 H
C     * XVJ(I,K,N) : LE PRODUIT  X*V .                                 H
C     * TUJ(I,K)   : LE PRODUIT  T*U .                                 H
C     * TVJ(I,K)   : LE PRODUIT  T*V .                                 H
C     * QUJ(I,KM)  : LE PRODUIT  Q*U .                                 H
C     * QVJ(I,KM)  : LE PRODUIT  Q*V .                                 H
C     * OMSPJ(I,K) : OMEGA SUR P, MOYENNE DE COUCHE                    H

C     * A PARTIR DES DONNEES D'ENTREE:
C     * -----------------------------

C     * ZJ(I,K)    : TOURBILLON RELATIF A LA LATITUDE J.               G
C     * DJ(I,K)    : DIVERGENCE A LA LATITUDE J.                       G
C     * UJ(I,K)    : VENT ZONAL A LA LATITUDE J.                       G
C     * VJ(I,K)    : VENT MERIDIONAL A LA LATITUDE J.                  G
C     * TJ(I,K)    : TEMPERATURE A LA LATITUDE J.                      H
C     * QJ(I,KM)   : VARIABLE D'HUMIDITE A LA LATITUDE J.              H
C     * XJ(I,K,N)  : F(TRACEUR) A LA LATITUDE J .                      H
C     * HSJ(I,K)   : HUMIDITE SPECIFIC A LA LATITUDE J.                H
C     * PSJ(I)     : LOG DE LA PRESSION DE SURFACE A LA LATITUDE J
C     * PSLMJ(I)   : DERIVEE LONGITUDINALE A LA LATITUDE J
C     *              DU LOG DE LA PRESSION DE SURFACE (LPS) .
C     * PSTHJ(I)   : DERIVEE LATITUDINALE A LA LATITUDE J
C     *              DU LOG DE LA PRESSION DE SURFACE (LPS) .

C     * ON SE SERT DES CHAMPS DE TRAVAIL SUIVANTS:
C     * -----------------------------------------

C     * VGRPSJ(I,K): V.GRAD(LPS) .
C     * DBAR(I,K)  : MEAN DIVERGENCE                                   G
C     * UBAR(I,K)  : MEAN U-WIND                                       G
C     * VBAR(I,K)  : MEAN V-WIND                                       G
C     * SGDTJK(I)  : SIGMA DOT = ETA DOT * (D P/D ETA) / PRES.SURF.
C     *              A LA BASE DES COUCHES DU VENT                     G
C     * SHDTJKI    : SIGMA DOT = ETA DOT * (D P/D ETA) / PRES.SURF.
C     *              A LA BASE DES COUCHES THERMODYNAMIQUES            H
C     * SSDRJK(I)  : SOMME DES COUCHES 1 A K DE "D ROND" * DSIGMA.     G
C     * PHIJK(I)   : SOMME DES COUCHES K A NK DE R*T*DLNSG.            H

C     * ON SE SERT AUSSI DES PARAMETRES SUIVANTS:
C     * ----------------------------------------

C     * DSGJ(I,K)     : EPAISSEUR SIGMA DES COUCHES DU VENTS.          G
C     * DSHJ(I,K)     : EPAISSEUR SIGMA DES COUCHES POUR T ET Q.       H
C     * DLNSGJ(I,K)   : D LN(SIGMA) DES COUCHES THERMODYNAMIQUES.      H
C     * D1SGJ(I,K)    : PREMIERE DEMI-COUCHE
C     * A1SGJ(I,K)    : PARAMETRE ALPHA1/PRES.SURF.
C     * B1SGJ(I,K)    : PARAMETRE BETA1
C     * D2SGJ(I,K)    : DEUXIEME DEMI-COUCHE
C     * A2SGJ(I,K)    : PARAMETRE ALPHA2/PRES.SURF.
C     * B2SGJ(I,K)    : PARAMETRE BETA2
C     *
C     * K-1/2 ---------------------
C     *            .
C     *            .        D2SG
C     *            .            K
C     *            V        ------------------ K-1/2
C     *             K                  .
C     *            .        D1SG       .
C     *            .            K      .
C     * K+1/2 ---------------------    T
C     *            .                    K
C     *            .        D2SG       .
C     *            .            K+1    .
C     *            V        ------------------ K+1/2
C     *             K+1                .
C     *            .        D1SG       .
C     *            .            K+1    .
C     * K+3/2 ---------------------    T
C     *                                 K+1
C     *                     D2SG       .
C     *                         K+2    .
C     *                     ------------------ K+3/2
C     *

      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)

C     * SORTIES:

      REAL  RUJ  (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  RVJ (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  RTJ (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  RQJ (NI2,NM) 	!<Variable description\f$[units]\f$
      REAL  RPSJ (NI2   )	!<Variable description\f$[units]\f$
      REAL  RXJ  (NI2,NK,NTRAC)	!<Variable description\f$[units]\f$
      REAL  EJ   (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  TUJ (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  TVJ (NI2,NK) 	!<Variable description\f$[units]\f$
      REAL  QUJ  (NI2,NM)	!<Variable description\f$[units]\f$
      REAL  QVJ (NI2,NM)	!<Variable description\f$[units]\f$
      REAL  XUJ  (NI2,NK,NTRAC)	!<Variable description\f$[units]\f$
      REAL  XVJ (NI2,NK,NTRAC)	!<Variable description\f$[units]\f$
      REAL  OMSPJ(NI2,NK) 	!<Variable description\f$[units]\f$

C     * ENTREES:

      REAL  ZJ   (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  DJ   (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  UJ   (NI2,NK) 	!<Variable description\f$[units]\f$
      REAL  VJ   (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  TJ  (NI2,NK) 	!<Variable description\f$[units]\f$
      REAL  QJ   (NI2,NM)	!<Variable description\f$[units]\f$
      REAL  HSJ  (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  XJ   (NI2,NK,NTRAC)	!<Variable description\f$[units]\f$
      REAL  PSJ(NI2   ) 	!<Variable description\f$[units]\f$
      REAL  PSLMJ(NI2   )	!<Variable description\f$[units]\f$
      REAL  PSTHJ(NI2   )	!<Variable description\f$[units]\f$

C     * CHAMPS DE TRAVAIL:

      REAL VGRPSJ(NI2,NK)	!<Variable description\f$[units]\f$
      REAL DBAR(NI2,NK)		!<Variable description\f$[units]\f$
      REAL UBAR(NI2,NK)		!<Variable description\f$[units]\f$
      REAL VBAR(NI2,NK) 	!<Variable description\f$[units]\f$
      REAL SGDTJK(NI2) 		!<Variable description\f$[units]\f$
      REAL SSDRJK(NI2)		!<Variable description\f$[units]\f$
      REAL PHIJK(NI2)		!<Variable description\f$[units]\f$

C     * PARAMETRES DE LA DISCRETISATION VERTICALE:

      REAL  DSGJ  (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  DSHJ  (NI2,NK) 	!<Variable description\f$[units]\f$
      REAL  DLNSGJ(NI2,NK) 	!<Variable description\f$[units]\f$
      REAL  D1SGJ (NI2,NK) 	!<Variable description\f$[units]\f$
      REAL  A1SGJ (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  B1SGJ (NI2,NK) 	!<Variable description\f$[units]\f$
      REAL  D2SGJ (NI2,NK) 	!<Variable description\f$[units]\f$
      REAL  A2SGJ (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  B2SGJ (NI2,NK)	!<Variable description\f$[units]\f$
      REAL  DB (NK)		!<Variable description\f$[units]\f$
      REAL  D2B (NK)		!<Variable description\f$[units]\f$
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

      COMMON /EPS/ AA,BB,EPS1,EPS2
      COMMON /INTVLS/ ISSP,ISGG,ISRAD,ISBEG,ISEN,ISTR,IEPR,ICSW,ICLW,
     1                JLATPR
C-----------------------------------------------------------------------
C     * PRINT OUT INPUT VALUES FOR DEBUGGING, IF DESIRED.
C
      IF(JLAT.EQ.JLATPR) WRITE(6,6000)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW( TJ,'TJ     ','AT START      ',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(HSJ,'HSJ    ','AT START      ',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW( UJ,'UJ     ','AT START      ',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW( VJ,'VJ     ','AT START      ',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RTJ,'RTJ    ','AT START      ',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RQJ,'RQJ    ','AT START      ',
     1                                NM,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RUJ,'RUJ    ','AT START      ',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RVJ,'RVJ    ','AT START      ',
     1                                NK,1,NI2,1,NI,JLAT)

      IF(JLAT.EQ.JLATPR.AND.ITRAC.NE.0)THEN
          DO 1000 N=1,NTRAC
              CALL PRNTROW(RXJ(1,1,N),'RXJ    ','AT START      ',
     1                     NK,1,NI2,1,NI,JLAT)
              CALL PRNTROW(XJ (1,1,N),'XJ     ','AT START      ',
     1                     NK,1,NI2,1,NI,JLAT)
 1000     CONTINUE
      ENDIF

      MSG = NK - NM
C
C-----------------------------------------------------------------------
C            ETAPE 1 :  INITIALISATION DE DIVERS CHAMPS.
C     ------------------------------------------------------------------

            DO 1001 I = 1,NI
              SSDRJK (I)= 0.
              SGDTJK (I)= 0.
              RPSJ   (I)= 0.
              PHIJK  (I)= 0.
 1001       CONTINUE

C     -----------------------------------------------------------------
C            ETAPE 2 :    CALCUL DE RPS
C     -----------------------------------------------------------------

      DO 2001 K = 1,NK
            DO 2001 I = 1,NI

            VGRPSJ(I,K) =  UJ(I,K)*PSLMJ(I) + VJ(I,K)*PSTHJ(I)
            DRJKI       =  DJ(I,K) + VGRPSJ(I,K)*DB(K)/DSGJ(I,K)
            RPSJ(I)     =  RPSJ(I) - DRJKI*DSGJ(I,K)

 2001 CONTINUE

C     -----------------------------------------------------------------
C            ETAPE 3A:    CONTRIBUTION DE SIGMA DOT DANS RU,RV,RT.
C     -----------------------------------------------------------------

      DO 3001 K=1,NK-1
            DO 3001 I=1,NI

            SGDTJK(I) = SGDTJK(I)-(RPSJ(I)+VGRPSJ(I,K))*DB(K)
     1                                         -DJ(I,K)*DSGJ(I,K)

            RUJ(I,K)  = RUJ(I,K)
     1                - (SGDTJK(I)*(UJ(I,K+1)-UJ(I,K)))/(2.*DSGJ(I,K  ))
            RUJ(I,K+1)= RUJ(I,K+1)
     2                - (SGDTJK(I)*(UJ(I,K+1)-UJ(I,K)))/(2.*DSGJ(I,K+1))

            RVJ(I,K)  = RVJ(I,K)
     1                - (SGDTJK(I)*(VJ(I,K+1)-VJ(I,K)))/(2.*DSGJ(I,K  ))
            RVJ(I,K+1)= RVJ(I,K+1)
     2                - (SGDTJK(I)*(VJ(I,K+1)-VJ(I,K)))/(2.*DSGJ(I,K+1))

            SHDTJKI   = SGDTJK(I)-(RPSJ(I)+VGRPSJ(I,K+1))*D2B(K+1)
     1                                       -DJ(I,K+1)*D2SGJ(I,K+1)

            RTJ(I,K)  = RTJ(I,K)
     1                -   (SHDTJKI*(TJ(I,K+1)-TJ(I,K)))/(2.*DSHJ(I,K  ))

            RTJ(I,K+1)= RTJ(I,K+1)
     1                -   (SHDTJKI*(TJ(I,K+1)-TJ(I,K)))/(2.*DSHJ(I,K+1))

 3001 CONTINUE

C     -----------------------------------------------------------------
C            ETAPE 3B:    CONTRIBUTION DE SIGMA DOT DANS RQ.
C     -----------------------------------------------------------------

      IF (NM.GT.0) THEN

          DO 3101 I=1,NI
            SGDTJK(I) = 0.
 3101     CONTINUE

          DO 3301 KM=1,NM-1
          K = KM+(NK-NM)
          DO 3301 I=1,NI

            SGDTJK(I) = SGDTJK(I)-(RPSJ(I)+VGRPSJ(I,K))*DB(K)
     1                                         -DJ(I,K)*DSGJ(I,K)
            SHDTJKI   = SGDTJK(I)-(RPSJ(I)+VGRPSJ(I,K+1))*D2B(K+1)
     1                                       -DJ(I,K+1)*D2SGJ(I,K+1)

            RQJ(I,KM)  = RQJ(I,KM)
     1                 -(SHDTJKI*(QJ(I,KM+1)-QJ(I,KM)))/(2.*DSHJ(I,K  ))

            RQJ(I,KM+1)= RQJ(I,KM+1)
     1                 -(SHDTJKI*(QJ(I,KM+1)-QJ(I,KM)))/(2.*DSHJ(I,K+1))


 3301     CONTINUE

      ENDIF
C     ------------------------------------------------------------------
C            ETAPE 3C:     CONTRIBUTION DE SIGMA DOT DANS RX.
C     ------------------------------------------------------------------

      IF(ITRAC.NE.0) THEN

          DO 3304 N=1,NTRAC
              DO 3303 I=1,NI
                  SGDTJK(I) = 0.
 3303         CONTINUE
          DO 3304 K=1,NK-1
          DO 3304 I=1,NI

            SGDTJK(I) = SGDTJK(I)-(RPSJ(I)+VGRPSJ(I,K))*DB(K)
     1                                        -DJ(I,K)*DSGJ(I,K)
            SHDTJKI   = SGDTJK(I)-(RPSJ(I)+VGRPSJ(I,K+1))*D2B(K+1)
     1                                        -DJ(I,K+1)*D2SGJ(I,K+1)

            RXJ(I,K,N)  = RXJ(I,K,N)-(SHDTJKI*
     1                    (XJ(I,K+1,N)-XJ(I,K,N)))/(2.*DSHJ(I,K))
            RXJ(I,K+1,N)= RXJ(I,K+1,N)-(SHDTJKI*
     1                    (XJ(I,K+1,N)-XJ(I,K,N)))/(2.*DSHJ(I,K+1))

 3304     CONTINUE

      ENDIF

      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RTJ,'RTJ    ','AFTER SIGMADOT',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RQJ,'RQJ    ','AFTER SIGMADOT',
     1                                NM,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RUJ,'RUJ    ','AFTER SIGMADOT',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RVJ,'RVJ    ','AFTER SIGMADOT',
     1                                NK,1,NI2,1,NI,JLAT)

      IF(JLAT.EQ.JLATPR.AND.ITRAC.NE.0)THEN
          DO 3305 N=1,NTRAC
              CALL PRNTROW(RXJ(1,1,N),'RXJ    ','AFTER SIGMADOT',
     1                     NK,1,NI2,1,NI,JLAT)
 3305     CONTINUE
      ENDIF
C     -----------------------------------------------------------------
C      ETAPE 4 :    CALCUL DE OMSPJ (OMEGA SUR P) AND DIAGNOSTIC W
C     -----------------------------------------------------------------

      DO 4001 K=1,NK-1
            DO 4001 I = 1,NI

            DRJKI      =  DJ(I,K) + VGRPSJ(I,K)*DB(K)/DSGJ(I,K)
            DRJKPI     =  DJ(I,K+1) + VGRPSJ(I,K+1)*DB(K+1)/DSGJ(I,K+1)

            OMSPJ(I,K) = ( - SSDRJK(I)*DLNSGJ(I,K)
     1                     - DRJKI*A1SGJ(I,K) - DRJKPI*A2SGJ(I,K+1)
     2                     + VGRPSJ(I,K)*B1SGJ(I,K)
     3                     + VGRPSJ(I,K+1)*B2SGJ(I,K+1) )/DSHJ(I,K)
            SSDRJK(I)  = SSDRJK(I) +DRJKI*DSGJ(I,K)

 4001 CONTINUE

C     -----------------------------------------------------------------

      K=NK
            DO 4002 I = 1,NI

            DRJKI      =  DJ(I,K) + VGRPSJ(I,K)*DB(K)/DSGJ(I,K)

            OMSPJ(I,K) = ( - SSDRJK(I)*DLNSGJ(I,K) - DRJKI*A1SGJ(I,K)
     1                     + VGRPSJ(I,K)*B1SGJ(I,K) )/DSHJ(I,K)
 4002       CONTINUE

C     -----------------------------------------------------------------
C            ETAPE 5 : 1. CONTRIBUTION DES AUTRES TERMES DANS RU,RV
C                      2. CONTRIBUTION DU TERME ADIABATIQUE DANS RT
C     -----------------------------------------------------------------

      K=1
            DO 5001 I = 1,NI

            QIJK  = HSJ(I,K)
            RSCPV = (R+(RV-R)*QIJK   )/(CPD+(CPV-CPD)*QIJK   )
            RB1KI = (R+(RV-R)*QIJK   )*(B1SGJ(I,K)/DSGJ(I,K))

            RUJ(I,K)   = RUJ(I,K) +(ZJ(I,K)+FJ)*VJ(I,K)
     1                 - RB1KI*TJ(I,K)*PSLMJ(I)

            RVJ(I,K)   = RVJ(I,K) -(ZJ(I,K)+FJ)*UJ(I,K)
     1                 - RB1KI*TJ(I,K)*PSTHJ(I)

            RTJ(I,K)   = RTJ(I,K) + RSCPV*TJ(I,K)*OMSPJ(I,K)

 5001       CONTINUE

C     -----------------------------------------------------------------

      DO 5002 K=2,NK
            DO 5002 I = 1,NI

            QIJK  = HSJ(I,K)
            QIJKM1= HSJ(I,K-1)
            RSCPV = (R+(RV-R)*QIJK   )/(CPD+(CPV-CPD)*QIJK   )
            RB1KI = (R+(RV-R)*QIJK   )*(B1SGJ(I,K)/DSGJ(I,K))
            RB2KI = (R+(RV-R)*QIJKM1 )*(B2SGJ(I,K)/DSGJ(I,K))

            RUJ(I,K)   = RUJ(I,K) +(ZJ(I,K)+FJ)*VJ(I,K)
     1                 -(RB2KI*TJ(I,K-1)+ RB1KI*TJ(I,K))*PSLMJ(I)

            RVJ(I,K)   = RVJ(I,K) -(ZJ(I,K)+FJ)*UJ(I,K)
     1                 -(RB2KI*TJ(I,K-1)+ RB1KI*TJ(I,K))*PSTHJ(I)

            RTJ(I,K)   = RTJ(I,K) + RSCPV*TJ(I,K)*OMSPJ(I,K)

 5002 CONTINUE
C     -----------------------------------------------------------------
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RTJ,'RTJ    ','AFTER STEP 5  ',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RQJ,'RQJ    ','AFTER STEP 5  ',
     1                                NM,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RUJ,'RUJ    ','AFTER STEP 5  ',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RVJ,'RVJ    ','AFTER STEP 5  ',
     1                                NK,1,NI2,1,NI,JLAT)
C     -----------------------------------------------------------------
C            ETAPE 6 :    CONTRIBUTION DE TD ET QD DANS RT ET RQ
C                         ET DE XD DANS RX.
C                         CALCUL DE TU,QU,TV,QV
C                         ET DE XU,XV.
C     -----------------------------------------------------------------
C
C     * FIRST GENERATE DBAR,UBAR,VBAR ARRAYS WHICH ARE COMMON TO THE
C     * ENSUING SET OF CALCULATIONS.
C
      DO K=1,NK-1
      DO I=1,NI
       DBAR(I,K) = (DJ(I,K)*D1SGJ(I,K)+DJ(I,K+1)*D2SGJ(I,K+1))/DSHJ(I,K)
       UBAR(I,K) = (UJ(I,K)*D1SGJ(I,K)+UJ(I,K+1)*D2SGJ(I,K+1))/DSHJ(I,K)
       VBAR(I,K) = (VJ(I,K)*D1SGJ(I,K)+VJ(I,K+1)*D2SGJ(I,K+1))/DSHJ(I,K)
      ENDDO
      ENDDO
C
      K=NK
      DO I = 1,NI
       DBAR(I,K) = DJ(I,K)*D1SGJ(I,K)/DSHJ(I,K)
       UBAR(I,K) = UJ(I,K)*D1SGJ(I,K)/DSHJ(I,K)
       VBAR(I,K) = VJ(I,K)*D1SGJ(I,K)/DSHJ(I,K)
      ENDDO
C
      DO 6001 K=1,NK-1
      DO 6001 I=1,NI
         RTJ(I,K) = RTJ(I,K) + TJ(I,K)*DBAR(I,K)
         TUJ(I,K) = TJ(I,K)*UBAR(I,K)
         TVJ(I,K) = TJ(I,K)*VBAR(I,K)
 6001 CONTINUE

C     -----------------------------------------------------------------
      IF (NM.GT.0) THEN
      DO 6002 KM=1,NM-1
      K = KM+(NK-NM)
      DO 6002 I=1,NI
         RQJ(I,KM) = RQJ(I,KM) + QJ(I,KM)*DBAR(I,K)
         QUJ(I,KM) = QJ(I,KM)*UBAR(I,K)
         QVJ(I,KM) = QJ(I,KM)*VBAR(I,K)
 6002 CONTINUE
      ENDIF
C     -----------------------------------------------------------------

      K=NK
      DO 6003 I = 1,NI
         RTJ(I,K) = RTJ(I,K) + TJ(I,K)*DBAR(I,K)
         TUJ(I,K) = TJ(I,K)*UBAR(I,K)
         TVJ(I,K) = TJ(I,K)*VBAR(I,K)
 6003 CONTINUE

C     -----------------------------------------------------------------
      IF (NM.GT.0) THEN
      KM = NM
      K  = NK
      DO 6004 I = 1,NI
         RQJ(I,KM)  = RQJ(I,KM) + QJ(I,KM)*DBAR(I,K)
         QUJ(I,KM)  = QJ(I,KM)*UBAR(I,K)
         QVJ(I,KM)  = QJ(I,KM)*VBAR(I,K)
 6004 CONTINUE
      ENDIF
C     ------------------------------------------------------------------
      IF(ITRAC.NE.0) THEN

      DO 6005 N=1,NTRAC
      DO 6005 K=1,NK-1
      DO 6005 I=1,NI
         RXJ(I,K,N) = RXJ(I,K,N) + XJ(I,K,N)*DBAR(I,K)
         XUJ(I,K,N) = XJ(I,K,N)*UBAR(I,K)
         XVJ(I,K,N) = XJ(I,K,N)*VBAR(I,K)
 6005 CONTINUE

C     ------------------------------------------------------------------

      K=NK
      DO 6006 N=1,NTRAC
      DO 6006 I = 1,NI
         RXJ(I,K,N) = RXJ(I,K,N) + XJ(I,K,N)*DBAR(I,K)
         XUJ(I,K,N) = XJ(I,K,N)*UBAR(I,K)
         XVJ(I,K,N) = XJ(I,K,N)*VBAR(I,K)
 6006 CONTINUE

      ENDIF

      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RTJ,'RTJ    ','AT END        ',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RQJ,'RQJ    ','AT END        ',
     1                                NM,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RUJ,'RUJ    ','AT END        ',
     1                                NK,1,NI2,1,NI,JLAT)
      IF(JLAT.EQ.JLATPR) CALL PRNTROW(RVJ,'RVJ    ','AT END        ',
     1                                NK,1,NI2,1,NI,JLAT)

      IF(JLAT.EQ.JLATPR.AND.ITRAC.NE.0)THEN
          DO 6010 N=1,NTRAC
              CALL PRNTROW(RXJ(1,1,N),'RXJ    ','AT END        ',
     1                     NK,1,NI2,1,NI,JLAT)
 6010     CONTINUE
      ENDIF

C     -----------------------------------------------------------------
C            ETAPE 7 :    CALCUL DE E (ENERGIE CINETIQUE + POTENTIELLE)
C     -----------------------------------------------------------------

      DO 7001 K=NK,2,-1
            DO 7001 I=1,NI

            QIJK  = HSJ(I,K)
            QIJKM1= HSJ(I,K-1)
            RDLNK =(R+(RV-R)*QIJK   )*DLNSGJ(I,K)
            RA1KV =(R+(RV-R)*QIJK   )*(A1SGJ(I,K)/DSGJ(I,K))
            RA2KV =(R+(RV-R)*QIJKM1 )*(A2SGJ(I,K)/DSGJ(I,K))

            EJ(I,K) = 0.5*(UJ(I,K)*UJ(I,K) + VJ(I,K)*VJ(I,K))
     1                +PHIJK(I) +RA1KV*TJ(I,K)+RA2KV*TJ(I,K-1)

            PHIJK(I)= PHIJK(I)+RDLNK*TJ(I,K)

 7001 CONTINUE

C     -----------------------------------------------------------------

      K=1
            DO 7002 I=1,NI

            QIJK  = HSJ(I,K)
            RA1KV =(R+(RV-R)*QIJK   )*(A1SGJ(I,K)/DSGJ(I,K))

            EJ(I,K) = 0.5*(UJ(I,K)*UJ(I,K) + VJ(I,K)*VJ(I,K))
     1                +PHIJK(I) +RA1KV*TJ(I,K)

 7002       CONTINUE

      IF(JLAT.EQ.JLATPR) CALL PRNTROW(EJ,'EJ     ','ENERGY AT END ',
     1                                NK,1,NI2,1,NI,JLAT)

      RETURN
C-----------------------------------------------------------------------
 6000 FORMAT('1INSIDE DYNAMICS:')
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
