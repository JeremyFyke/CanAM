      SUBROUTINE DUSTP (PN0,PHI0,PSI,ILGA,ISEC,
     1                  FLND,GT,SMFR,FN,ZSPD,USTARD,
     2                  SUZ0,SLAI,SPOT,ST02,ST03,ST04,ST06,
     3                  ST13,ST14,ST15,ST16,ST17,
     4                  ISVDUST,DEFA,DEFC,
     5                  FALL,FA10,FA2,FA1,
     6                  DUWD,DUST,DUTH,USMK,
     7                  DIAGMAS,DIAGNUM,ISDUST)
C-----------------------------------------------------------------------
C     PURPOSE:
C     --------
C     CACULATION OF SIZE-DEPENDENT DUST FLUX.
C
C     HISTORY:
C     --------
C     * FEB 05/2015 - M.LAZARE/     NEW VERSION FOR GCM18:
C     *               K.VONSALZEN.  - FLND PASSED IN INSTEAD OF {GC,MASK},
C     *                               FOR FRACTIONAL LAND MASK SUPPORT. THIS IS
C     *                               THEN PASSED ON IN CALL TO DUFCC.
C     *                               THIS ELIMINATES THE BUG WHERE HAD "MASK(IL).EQ.-0.5".
C     *                             - {ZSPD,USTARD} PASSED IN INSTEAD OF {SFCU,SFCV,GUST}
C     *                               BECAUSE THIS SCREEN-LEVEL QUANTITY
C     *                               ALREADY CALCULATED IN EARLIER ROUTINES.
C     * NOV 14/2013 - M.LAZARE      CUSCPLA PARAMETER VALUE DECLARATION
C     *                             REMOVED AND NO LONGER PASSED TO DUFCC.
C     * AUG 25/2009 - K.VONSALZEN   MODIFIED FOR AEROCOM SIZE PARAMETERS
C                                   AND EMISSION FLUX FROM BULK SCHEME.
C     * SEP  4/2008 - K.VONSALZEN   NEW
C
C-----------------------------------------------------------------------
C
      USE SDPARM
      USE SDCODE
      USE DUPARM1
C
      IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)
C
      REAL, INTENT(IN),  DIMENSION(ILGA) :: FLND,GT,SMFR,FN,
     1                                      ZSPD,USTARD,SUZ0,SLAI,
     2                                      SPOT,ST02,ST03,ST04,ST06,
     3                                      ST13,ST14,ST15,ST16,ST17
      REAL, INTENT(OUT), DIMENSION(ILGA,ISEC) :: PN0,PHI0,PSI
      REAL, INTENT(OUT), DIMENSION(ILGA,ISDUST*2) :: DIAGMAS,DIAGNUM
C
      REAL, DIMENSION(NCLASS) :: UTH
      REAL, DIMENSION(NATS,NCLASS) :: SREL,SRELV,SU_SRELV
      REAL, DIMENSION(ILGA,ISEC) :: TDFLX,TDSIZE,TDVAR
      REAL, DIMENSION(ILGA) :: TDMASK
C
      REAL, DIMENSION(ILGA) :: DEFA,DEFC,
     1                         FALL,FA10,FA2,FA1,
     2                         DUWD,DUST,DUTH,USMK
C-----------------------------------------------------------------------
C     * DUST EMISSION FROM THE SURFACE
C
       CALL DUINIT1(UTH,SREL,SRELV,SU_SRELV,CUSCPLA)
C
       CALL DUFCC (FLND,GT,SMFR,FN,ZSPD,USTARD,
     1             SUZ0,SLAI,SPOT,ST02,ST03,ST04,ST06,
     2             ST13,ST14,ST15,ST16,ST17,
     3             UTH,SREL,SRELV,SU_SRELV,
     4             TDFLX,TDSIZE,TDVAR,TDMASK,ILGA,ISEC,
     5             ISVDUST,DEFA,DEFC,
     6             FALL,FA10,FA2,FA1,
     7             DUWD,DUST,DUTH,USMK,
     8             DIAGMAS,DIAGNUM,ISDUST)
C
C-----------------------------------------------------------------------
C     * INITIALIZATION OF PLA PARAMETERS.
C
      PN0 =0.
      PHI0=YNA
      PSI =YNA
C
C     * EMISSION FLUX EXPRESSED IN TERMS OF PLA PARAMETERS FOR
C       LOG-NORMAL SIZE DISTRIBUTION.
C
      DO IL=1,ILGA
        IF (TDMASK(IL)==1.) THEN
         DO IS=1,ISEC
          PN0 (IL,IS)=TDFLX(IL,IS)*
     1                1./(SQRT(2.*YPI)*LOG(TDVAR(IL,IS)))
          PHI0(IL,IS)=LOG(TDSIZE(IL,IS)/R0)
          PSI (IL,IS)=1./(2.*LOG(TDVAR(IL,IS))**2)
         ENDDO
        ENDIF
      ENDDO
C
      END SUBROUTINE DUSTP
