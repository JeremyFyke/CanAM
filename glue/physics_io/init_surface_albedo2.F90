!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
#include "cppdef_config.h"

#ifdef use_spectral
      SUBROUTINE INIT_SURFACE_ALBEDO2(KSALB_IN)
C***********************************************************************
C     * APR 30/12 - L.SOLHEIM. NEW VERSION FOR GCM16:
C     *                        REMOVE CHECKSUM SINCE MORE THAN ONE CHOICE.
C     *                        ORIGINAL VERSION INIT_SURFACE_ALBEDO:
C     * FEB 05/07 - F.MAJAESS  ADJUSTED IN SUPPORT OF 32-BITS MODE.
C     * MAR 17/04 - L.SOLHEIM. MODIFIED DEC 08/04 TO REMOVE THREADPRIVATE.
C
C***********************************************************************
C     * READ A CCCMA FORMAT FILE CONTAINING A LOOKUP TABLE FOR SURFACE
C     * ALBEDO THAT HAS DEPENDENCE ON OPTICAL DEPTH, ZENITH ANGLE,
C     * WINDSPEED AND OCEAN CHLOROPHYL FOR EACH OF 4 SOLAR BANDS.
C
C     * INPUT:
C     *   KSALB - FLAGS THE TYPE OF SURFACE ALBEDO CALCULATION TO BE DONE
C     *           IF KSALB .NE. 1 THEN SIMPLY RETURN WITHOUT FILLING
C     *           THE TABLE IN SALBTAB COMMON
C***********************************************************************
        IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)

        INTEGER IU
        INTEGER KSALB_IN  !<Variable description\f$[units]\f$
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
        LOGICAL OK
        COMMON /ICOM/ IBUF(8), IDAT(1)
        integer machine,intsize
        INTEGER*4 MYNODE
        COMMON /MPINFO/ MYNODE
        common /machtyp/ machine,intsize
        !--- table dimensions
        ! nb ...number of bands
        !       4 currently 0.20-0.69, 0.69-1.19, 1.19-2.38, 2.38-4.00 um
        ! nt ...number of aerosol/cloud optical depths
        ! ns ...number of solar zenith angles
        ! nw ...number of wind speeds
        ! nc ...number of chlorophyll concentration values
        parameter (nb=4, nt=16, ns=15, nw=7, nc=5)

C       * SALBCOM communicates info about the type of surface albedo
C       * calculation to be used. Currently
C       * KSALB = 0 ...surface albedo is calculated in CLASS_
C       * KSALB = 1 ...surface albedo is calculated from a lookup table
C       * KSALB = 2 ...surface albedo is calculated from a formula
        COMMON /SALBCOM/ KSALB
C

C       * Surface albedo lookup table used when KSALB=1
        COMMON /SALBTAB/ ALBEDO_TABLE(nb,nc,nw,ns,nt), INIT_TABLE
        DATA INIT_TABLE /0/
C-----------------------------------------------------------------
c.......Assign this flag to common
        KSALB=KSALB_IN

        IF (KSALB.EQ.1) THEN
          IF (MYNODE.EQ.0) THEN
            WRITE(6,*)'INIT_SURFACE_ALBEDO2: Initializing albedo'
     1               ,' lookup table with data from a file.'
          ENDIF

c.........Get an available unit number
          iu=newunit(60)

c.........Open the file containing the albedo lookup table
          INQUIRE(FILE="ALBTABLE",EXIST=OK)
          IF (.NOT.OK) THEN
              WRITE(6,*)'INIT_SURFACE_ALBEDO2: ',
     1                  'Error accessing nasa_albedo_lookup_table2'
            CALL XIT('INIT_SURFACE_ALBEDO2',-1)
          ENDIF
          OPEN(IU,FILE='ALBTABLE',FORM='UNFORMATTED')

c.........Read the albedo lookup table
          LREC=nb*nc*nw*ns*machine
          DO I=1,nt
            CALL GETFLD2(IU,ALBEDO_TABLE(1,1,1,1,I),
     &           NC4TO8("GRID"),I,NC4TO8(" ALB"),1,IBUF,LREC,OK)
            IF (.NOT.OK) CALL XIT('INIT_SURFACE_ALBEDO2',-2)
          ENDDO
          CLOSE(IU)
          ICHKSUM=NINT(SUM(ALBEDO_TABLE))
c          IF (ICHKSUM.NE.4853) THEN ! checksum for old table
          INIT_TABLE=1
        ENDIF

        IF (KSALB.EQ.2) THEN
          IF (MYNODE.EQ.0) THEN
            WRITE(6,*)'INIT_SURFACE_ALBEDO2: Surface albedo'
     &               ,' calculation from formula'
          ENDIF
        ENDIF

        RETURN
      END
      
#elif defined use_gem
      SUBROUTINE INIT_SURFACE_ALBEDO2 (KSALB_IN,F_path_S)
!***********************************************************************
!     * FEB 05/07 - F.MAJAESS  ADJUSTED IN SUPPORT OF 32-BITS MODE.
!     * MAR 17/04 - L.SOLHEIM. MODIFIED DEC 08/04 TO REMOVE THREADPRIVATE.
!
!***********************************************************************
!     * READ A CCCMA FORMAT FILE CONTAINING A LOOKUP TABLE FOR SURFACE
!     * ALBEDO THAT HAS DEPENDENCE ON OPTICAL DEPTH, ZENITH ANGLE,
!     * WINDSPEED AND OCEAN CHLOROPHYL FOR EACH OF 4 SOLAR BANDS.
!
!     * INPUT:
!     *   KSALB - FLAGS THE TYPE OF SURFACE ALBEDO CALCULATION TO BE DONE
!     *           IF KSALB .NE. 1 THEN SIMPLY RETURN WITHOUT FILLING
!     *           THE TABLE IN SALBTAB COMMON
!***********************************************************************
        IMPLICIT REAL (A-H,O-Z), INTEGER (I-N)

        character*(*) F_path_S
        character*1024 fichier

        INTEGER IU,KSALB_IN
        INTEGER*4 MYNODE
        COMMON /MPINFO/ MYNODE
        !--- table dimensions
        ! nb ...number of bands
        !       4 currently 0.20-0.69, 0.69-1.19, 1.19-2.38, 2.38-4.00 um
        ! nt ...number of aerosol/cloud optical depths
        ! ns ...number of solar zenith angles
        ! nw ...number of wind speeds
        ! nc ...number of chlorophyll concentration values
        parameter (nb=4, nt=16, ns=15, nw=7, nc=5)

!       * SALBCOM communicates info about the type of surface albedo
!       * calculation to be used. Currently
!       * KSALB = 0 ...surface albedo is calculated in CLASS_
!       * KSALB = 1 ...surface albedo is calculated from a lookup table
!       * KSALB = 2 ...surface albedo is calculated from a formula
        COMMON /SALBCOM/ KSALB
!
        integer  wkoffit,FTYP
        external wkoffit
#if !defined (CCCMA_IO)
        integer  ier,cle,ni,nj,nk
        integer  fnom,fstouv,fstlirx,fstfrm,fclos
        external fnom,fstouv,fstlirx,fstfrm,fclos
#else
        LOGICAL OK
        COMMON /ICOM/ IBUF(8), IDAT(1)
        integer machine,intsize
        common /machtyp/ machine,intsize
#endif
!       * Surface albedo lookup table used when KSALB=1
        COMMON /SALBTAB/ ALBEDO_TABLE(nb,nc,nw,ns,nt), INIT_TABLE
        DATA INIT_TABLE /0/
!

!.......Assign this flag to common
        KSALB=KSALB_IN
!Here we use the name of "rad_table.fst", but actually, it is albedo table
        fichier= trim(F_path_S)//'rad_table.fst'

        IF (KSALB.EQ.1) THEN

          IF (MYNODE.EQ.0) THEN
            WRITE(6,*)'INIT_SURFACE_ALBEDO: Initializing albedo'  &
                     ,' lookup table with data from a file.'
          ENDIF

          FTYP = WKOFFIT( fichier )
#if !defined (CCCMA_IO)
          if (FTYP.ne.1 .and. FTYP.ne.33) then
              WRITE(6,*)'INIT_SURFACE_ALBEDO: ',                     &
                        'Either the nasa_albedo_lookup_table2 is ',  &
                        'empty or not the right type.'
              CALL XIT('INIT_SURFACE_ALBEDO',-1)
          endif

!.........Open the file containing the albedo lookup table
          IU = 0
          ier = fnom( IU,fichier,'STD+RND+R/O', 0 )
          IF (ier.ne.0) THEN
              WRITE(6,*)'INIT_SURFACE_ALBEDO: fnom,',                &
                        'Error accessing nasa_albedo_lookup_table2'
            CALL XIT('INIT_SURFACE_ALBEDO',-1)
          ENDIF
          ier = fstouv( IU, 'RND' )
          IF (ier.lt.0) THEN
              WRITE(6,*)'INIT_SURFACE_ALBEDO: fstouv ,',ier,         &
                        'Error accessing nasa_albedo_lookup_table2'
            CALL XIT('INIT_SURFACE_ALBEDO',-1)
          ENDIF

!.........Read the albedo lookup table
          LREC=nb*nc*nw*ns
          cle = 0
          DO I=1,nt
             cle = fstlirx( ALBEDO_TABLE(1,1,1,1,I),                 &
                            cle,IU,ni,nj,nk,-1,'NASA_ALBEDO',        &
                            -1,-1,I,' ','ALB' )
             if (cle.lt.0 .or. ni*nj*nk.ne.LREC)                     &
                CALL XIT('INIT_SURFACE_ALBEDO',-2)
          ENDDO
          ier = fstfrm( IU )
          ier = fclos( IU )
#else
          if (FTYP.ne.4) then
              WRITE(6,*)'INIT_SURFACE_ALBEDO: ',                     &
                        'Either the nasa_albedo_lookup_table2 is ',  &
                        'empty or not the right type.'
              CALL XIT('INIT_SURFACE_ALBEDO',-1)
          endif

!.........Get an available unit number
          iu=newunit(60)

!.........Open the file containing the albedo lookup table
          INQUIRE(FILE="../albtable",EXIST=OK)
          IF (.NOT.OK) THEN
              WRITE(6,*)'INIT_SURFACE_ALBEDO: ',                     &
                        'Error accessing nasa_albedo_lookup_table2'
            CALL XIT('INIT_SURFACE_ALBEDO',-1)
          ENDIF

          OPEN(IU,FILE='../albtable',FORM='UNFORMATTED')

!.........Read the albedo lookup table
          LREC=nb*nc*nw*ns*machine
          DO I=1,nt
            CALL GETFLD2(IU,ALBEDO_TABLE(1,1,1,1,I),                 &
                 NC4TO8("GRID"),I,NC4TO8(" ALB"),1,IBUF,LREC,OK)
            IF (.NOT.OK) CALL XIT('INIT_SURFACE_ALBEDO',-2)
          ENDDO
          CLOSE(IU)
#endif
          ICHKSUM=NINT(SUM(ALBEDO_TABLE))
!          IF (ICHKSUM.NE.4853) THEN ! checksum for old table
          INIT_TABLE=1
        ENDIF

        IF (KSALB.EQ.2) THEN
          IF (MYNODE.EQ.0) THEN
            WRITE(6,*)'INIT_SURFACE_ALBEDO: Surface albedo'          &
                     ,' calculation from formula'
          ENDIF
        ENDIF

        RETURN
      END
#endif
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
