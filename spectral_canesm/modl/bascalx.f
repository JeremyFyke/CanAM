!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
      SUBROUTINE BASCALX(SGB,SHB, SG,SH, NK,LAY)
  
C     * SEP 23/03 - M.LAZARE. ADD "MPINFO" COMMON BLOCK TO CONTROL ONLY
C     *                       WRITING TO STANDARD OUTPUT ON NODE 0. 
C     *********************** THIS MEANS THAT THIS ROUTINE MUST NOW
C     *********************** BE IN THE "MODEL" ARCHIVE LIBRARY INSTEAD
C     *********************** OF "COMM", WHERE "BASCAL" WILL CONTINUE TO
C     *********************** BE USED.
C     * JAN 25/93 - E.CHAN.   PREVIOUS VERSION BASCAL.
C
C     * CALCUL DES BASES DES COUCHES A PARTIR DE
C     * LA POSITION DES "MILIEUX".
C     * 
C     * SGB(K)    : BASES DES COUCHES DU VENT.
C     * SHB(K)    : BASES DES COUCHES DE TEMPERATURE. 
C     * SG(K)     : MILIEU DES COUCHES DU VENT. 
C     * SH(K)     : MILIEU DES COUCHES DE TEMPERATURE.
C     * NK        : NOMBRE DE COUCHES.
C     * 
C     * LAY = TYPE D'ARRANGEMENT DES INTERFACES PAR RAPPORT 
C     *       AUX MILIEUX DE COUCHES. 
C     *     = 0, COMME LAY=2 POUR V ET LAY=4 POUR T,
C     *          POUR COMPATIBILITE AVEC VERSION ANTERIEURE DU GCM. 
C     *     = 1 / 2, INTERFACES DES COUCHES PLACEES A DISTANCE EGALE
C     *              SIGMA / GEOMETRIQUE DU MILIEU DES COUCHES
C     *              ADJACENTES.
C     *     = 3 / 4, BASES DES COUCHES EXTRAPOLEES EN MONTANT 
C     *              DE SORTE QUE LES MILIEUX DES COUCHES SOIENT
C     *              AU CENTRE SIGMA / GEOMETRIQUE DES COUCHES. 
C     * DECOUPLAGE DE L'EPAISSEUR DES COUCHES PEUT RESULTER 
C     * DE L'APPLICATION DE LAY=3 OU 4 (AUSSI =0 POUR T) SI 
C     * LES MILIEUX DE COUCHES NE SONT PAS DEFINIS DE FACON 
C     * APPROPRIES. 
C 
      IMPLICIT REAL (A-H,O-Z),
     +INTEGER (I-N)
C
      REAL SGB(NK)      !<Variable description\f$[units]\f$
      REAL SHB(NK)      !<Variable description\f$[units]\f$
      REAL  SG(NK)      !<Variable description\f$[units]\f$
      REAL SH (NK)      !<Variable description\f$[units]\f$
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
      INTEGER*4 MYNODE 
C
      COMMON /MPINFO/ MYNODE
C-------------------------------------------------------------------- 
C     * DEFINITION DES BASES DES COUCHES. 
C 
      IF(LAY.EQ.0) THEN 
         SGB(NK)=1.E0 
         SHB(NK)=1.E0 
         DO 1 K=NK-1,1,-1 
            SGB(K) = SQRT(SG(K)*SG(K+1))
            SHB(K) = SH(K+1)**2/SHB(K+1)
    1    CONTINUE 
C 
      ELSEIF(LAY.EQ.1) THEN 
         DO 3 K=1,NK-1
            SGB(K)=0.5E0*(SG(K)+SG(K+1))
            SHB(K)=0.5E0*(SH(K)+SH(K+1))
    3    CONTINUE 
         SGB(NK)=1.0E0
         SHB(NK)=1.0E0
C 
      ELSEIF(LAY.EQ.2) THEN 
         DO 4 K=1,NK-1
            SGB(K)=SQRT(SG(K)*SG(K+1))
            SHB(K)=SQRT(SH(K)*SH(K+1))
    4    CONTINUE 
         SGB(NK)=1.0E0
         SHB(NK)=1.0E0
C 
      ELSEIF(LAY.EQ.3) THEN 
         SGB(NK)=1.0E0
         SHB(NK)=1.0E0
         DO 5 K=NK-1,1,-1 
            SGB(K)=2.E0*SG(K+1)-SGB(K+1)
            SHB(K)=2.E0*SH(K+1)-SHB(K+1)
    5    CONTINUE 
C 
      ELSEIF(LAY.EQ.4) THEN 
         SGB(NK)=1.0E0
         SHB(NK)=1.0E0
         DO 6 K=NK-1,1,-1 
            SGB(K)=SG(K+1)**2/SGB(K+1)
            SHB(K)=SH(K+1)**2/SHB(K+1)
    6    CONTINUE 
C 
      ELSE
         CALL XIT('BASCALX',-1) 
      ENDIF 
C
      IF(MYNODE.EQ.0)                                THEN
         CALL WRITLEV(SG,NK,' SG ')
         CALL WRITLEV(SGB,NK,' SGB')
         CALL WRITLEV(SH,NK,' SH ')
         CALL WRITLEV(SHB,NK,' SHB')
      ENDIF
C
      RETURN
C-------------------------------------------------------------- 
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
