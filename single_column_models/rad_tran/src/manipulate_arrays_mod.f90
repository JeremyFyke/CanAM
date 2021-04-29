!>\file
!>\brief Routines to manipulate the arrays (allocate, deallocate and zero)
!!
!! @author Jason Cole
!

MODULE manipulate_arrays_mod

  PRIVATE :: check_status_alloc_dealloc
  
CONTAINS
  
  SUBROUTINE alloc_dealloc_arrays(allocate_arrays, & ! INPUT
                                  cfg              )
                                  
    ! Call routine to allocate or deallocate arrays
    
    USE read_config_file_mod, only : cfg_values
    
    IMPLICIT NONE
    
    ! INPUT
    TYPE(cfg_values), INTENT(IN) :: cfg
    
    LOGICAL, INTENT(IN) :: allocate_arrays


    CALL ALLOC_DEALLOC_1D(allocate_arrays, & ! INPUT
                          cfg              )
                         
    CALL ALLOC_DEALLOC_2D(allocate_arrays, & ! INPUT
                          cfg              )

    CALL ALLOC_DEALLOC_3D(allocate_arrays, & ! INPUT
                          cfg              )
    
  END SUBROUTINE alloc_dealloc_arrays

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  SUBROUTINE ALLOC_DEALLOC_1D(allocate_arrays, & ! INPUT
                              cfg              )
    
    ! Call routine to allocate or deallocate 1D arrays
    
    USE read_config_file_mod, only : cfg_values
    USE arrays_mod
    
    IMPLICIT NONE
    
    ! INPUT
    TYPE(cfg_values), INTENT(IN) :: cfg
    
    LOGICAL, INTENT(IN) :: allocate_arrays
    
    ! LOCAL
    INTEGER :: d1
    INTEGER :: status
    
    d1 = cfg%ilg
    
    IF (allocate_arrays) THEN
      ALLOCATE(FSGROL(d1), &
               FSDROL(d1), &
               FSFROL(d1),&
               FSVROL(d1),&
               FSIROL(d1),&
               FDLROL(d1),&
               FLGROL(d1),&
               FDLCROL(d1),&
               CSBROL(d1),&
               CLBROL(d1),&
               FSRROL(d1),&
               FSRCROL(d1),&
               OLRROL(d1),&
               OLRCROL(d1),&
               PARROL(d1),&
               CSDROL(d1),&
               CSFROL(d1),&
               FSLOROL(d1),&
               FSAMROL(d1),&
               FLAMROL(d1),&
               FSOROL(d1),&
               EXB1ROL(d1),&
               EXB2ROL(d1),&
               EXB3ROL(d1),&
               EXB4ROL(d1),&
               EXB5ROL(d1),&
               EXBTROL(d1),&
               ODB1ROL(d1),&
               ODB2ROL(d1),&
               ODB3ROL(d1),&
               ODB4ROL(d1),&
               ODB5ROL(d1),&
               ODBTROL(d1),&
               ODBVROL(d1),&
               OFB1ROL(d1),&
               OFB2ROL(d1),&
               OFB3ROL(d1),&
               OFB4ROL(d1),&
               OFB5ROL(d1),&
               OFBTROL(d1),&
               ABB1ROL(d1),&
               ABB2ROL(d1),&
               ABB3ROL(d1),&
               ABB4ROL(d1),&
               ABB5ROL(d1),&
               ABBTROL(d1),&
               EXS1ROL(d1),&
               EXS2ROL(d1),&
               EXS3ROL(d1),&
               EXS4ROL(d1),&
               EXS5ROL(d1),&
               EXSTROL(d1),&
               ODS1ROL(d1),&
               ODS2ROL(d1),&
               ODS3ROL(d1),&
               ODS4ROL(d1),&
               ODS5ROL(d1),&
               ODSTROL(d1),&
               ODSVROL(d1),&
               OFS1ROL(d1),&
               OFS2ROL(d1),&
               OFS3ROL(d1),&
               OFS4ROL(d1),&
               OFS5ROL(d1),&
               OFSTROL(d1),&
               ABS1ROL(d1),&
               ABS2ROL(d1),&
               ABS3ROL(d1),&
               ABS4ROL(d1),&
               ABS5ROL(d1),&
               ABSTROL(d1),&
               PRESSG(d1),&
               GTROW(d1),&
               OZTOP(d1),&
               CSZROW(d1),&
               VTAUROW(d1),&
               TROPROW(d1),&
               EMISROW(d1),&
               CLDTROL(d1),&
               RADJ(d1), &
               TSI(d1), &
               NCLDY(d1), &
               SOLV(12), &
               STAT=status)
   ELSE
     DEALLOCATE(FSGROL, &
                FSDROL, &
                FSFROL,&
                FSVROL,&
                FSIROL,&
                FDLROL,&
                FLGROL,&
                FDLCROL,&
                CSBROL,&
                CLBROL,&
                FSRROL,&
                FSRCROL,&
                OLRROL,&
                OLRCROL,&
                PARROL,&
                CSDROL,&
                CSFROL,&
                FSLOROL,&
                FSAMROL,&
                FLAMROL,&
                FSOROL,&
                EXB1ROL,&
                EXB2ROL,&
                EXB3ROL,&
                EXB4ROL,&
                EXB5ROL,&
                EXBTROL,&
                ODB1ROL,&
                ODB2ROL,&
                ODB3ROL,&
                ODB4ROL,&
                ODB5ROL,&
                ODBTROL,&
                ODBVROL,&
                OFB1ROL,&
                OFB2ROL,&
                OFB3ROL,&
                OFB4ROL,&
                OFB5ROL,&
                OFBTROL,&
                ABB1ROL,&
                ABB2ROL,&
                ABB3ROL,&
                ABB4ROL,&
                ABB5ROL,&
                ABBTROL,&
                EXS1ROL,&
                EXS2ROL,&
                EXS3ROL,&
                EXS4ROL,&
                EXS5ROL,&
                EXSTROL,&
                ODS1ROL,&
                ODS2ROL,&
                ODS3ROL,&
                ODS4ROL,&
                ODS5ROL,&
                ODSTROL,&
                ODSVROL,&
                OFS1ROL,&
                OFS2ROL,&
                OFS3ROL,&
                OFS4ROL,&
                OFS5ROL,&
                OFSTROL,&
                ABS1ROL,&
                ABS2ROL,&
                ABS3ROL,&
                ABS4ROL,&
                ABS5ROL,&
                ABSTROL,&
                PRESSG,&
                GTROW,&
                OZTOP,&
                CSZROW,&
                VTAUROW,&
                TROPROW,&
                EMISROW,&
                CLDTROL,&
                RADJ, &
                TSI, &
                NCLDY, &
                SOLV, &
                STAT=status)
    END IF ! allocate_arrays
    
    CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                    status)
    
    RETURN
  END SUBROUTINE ALLOC_DEALLOC_1D

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  SUBROUTINE ALLOC_DEALLOC_2D(allocate_arrays, & ! INPUT
                              cfg              )
    
    ! Call routine to allocate or deallocate 2D arrays
    
    USE read_config_file_mod, only : cfg_values
    USE arrays_mod
    USE parameters_mod, only : nbs 
    
    IMPLICIT NONE
    
    ! INPUT
    TYPE(cfg_values), INTENT(IN) :: cfg
    
    LOGICAL, INTENT(IN) :: allocate_arrays
    
    ! LOCAL
    INTEGER :: d1
    INTEGER :: d2
    INTEGER :: status
    
    ! Handle arrays with size (ILG,ILEV)
    d1 = cfg%ilg
    d2 = cfg%ilev
    
    IF (allocate_arrays) THEN ! Allocate
      ALLOCATE(HRSROW(d1,d2), &
               HRLROW(d1,d2),&
               HRSCROW(d1,d2),&
               HRLCROW(d1,d2),&
               HRSH2OROW(d1,d2,3),&
               HRSO3ROW(d1,d2,9),&
               HRSCO2ROW(d1,d2),&
               HRSO2ROW(d1,d2,2),&
               HRSCH4ROW(d1,d2),&
               HRLH2OROW(d1,d2,9),&
               HRLO3ROW(d1,d2),&
               HRLCO2ROW(d1,d2,2),&
               HRLCH4ROW(d1,d2),&
               HRSN2OROW(d1,d2),&
               HRLN2OROW(d1,d2),&
               TBNDROL(d1,d2),&
               EA55ROL(d1,d2),&
               SHJ(d1,d2),&
               DSHJ(d1,d2),&
               DZ(d1,d2),&
               UNOTND(d1,d2),&
               OZPHS (d1,d2),&
               QC(d1,d2),&
               CO2ROX(d1,d2),&
               CH4ROX(d1,d2),&
               N2OROX(d1,d2),&
               F11ROX(d1,d2),&
               F12ROX(d1,d2),&
               F113ROX(d1,d2),&
               F114ROX(d1,d2),&
               CCLD(d1,d2),&
               RHC(d1,d2),&
               ANU(d1,d2),&
               ETA(d1,d2),&
               WCDW(d1,d2),&
               CLDROW(d1,d2),&
               CLWROW(d1,d2),&
               CICROW(d1,d2),&
               CLDCDD(d1,d2),&
               RADEQVW(d1,d2),&
               RADEQVI(d1,d2),&
               RLC_CF(d1,d2),&
               RLC_CW(d1,d2),&
               STAT=status)
     ELSE ! Deallocate
      DEALLOCATE(HRSROW, &
                 HRLROW,&
                 HRSCROW,&
                 HRLCROW,&
                 HRSH2OROW,&
                 HRSO3ROW,&
                 HRSCO2ROW,&
                 HRSO2ROW,&
                 HRSCH4ROW,&
                 HRLH2OROW,&
                 HRLO3ROW,&
                 HRLCO2ROW,&
                 HRLCH4ROW,&
                 HRSN2OROW,&
                 HRLN2OROW,&
                 TBNDROL,&
                 EA55ROL,&
                 SHJ,&
                 DSHJ,&
                 DZ,&
                 UNOTND,&
                 OZPHS ,&
                 QC,&
                 CO2ROX,&
                 CH4ROX,&
                 N2OROX,&
                 F11ROX,&
                 F12ROX,&
                 F113ROX,&
                 F114ROX,&
                 CCLD,&
                 RHC,&
                 ANU,&
                 ETA,&
                 WCDW,&
                 CLDROW,&
                 CLWROW,&
                 CICROW,&
                 CLDCDD,&
                 RADEQVW,&
                 RADEQVI,&
                 RLC_CF,&
                 RLC_CW,&
                 STAT=status)
    END IF ! allocate_arrays
    
    CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                    status)

    ! Handle arrays with size (ILG,ILEV+1)
    d1 = cfg%ilg
    d2 = cfg%ilev+1
    
    IF (allocate_arrays) THEN ! Allocate
      ALLOCATE(TFROW(d1,d2), &
               STAT=status)
    ELSE ! Deallocate
      DEALLOCATE(TFROW, &
                 STAT=status)
    END IF ! allocate_arrays 
    CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                    status)

    ! Handle arrays with size (ILG,ILEV+2)
    d1 = cfg%ilg
    d2 = cfg%ilev+2
    
    IF (allocate_arrays) THEN ! Allocate
      ALLOCATE(FSAUROL(d1,d2), &
               FSADROL(d1,d2), &
               FLAUROL(d1,d2), &
               FLADROL(d1,d2), &
               FSCUROL(d1,d2), &
               FSCDROL(d1,d2), &
               FLCUROL(d1,d2), &
               FLCDROL(d1,d2), &
               STAT=status)
    ELSE ! Deallocate
      DEALLOCATE(FSAUROL,   &
                 FSADROL,   &
                 FLAUROL,   &
                 FLADROL,   &
                 FSCUROL,   &
                 FSCDROL,   &
                 FLCUROL,   &
                 FLCDROL,   &      
                 STAT=status)
    END IF ! allocate_arrays 
    CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                    status)
                                        
    ! Handle arrays with size (ILG,LEV)
    d1 = cfg%ilg
    d2 = cfg%lev
    
    IF (allocate_arrays) THEN ! Allocate
      ALLOCATE(SHTJ(d1,d2), &
               STAT=status)
    ELSE ! Deallocate
      DEALLOCATE(SHTJ, &
                 STAT=status)
    END IF ! allocate_arrays 
    CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                    status)
    
    ! Handle arrays with size (ILG,NBS)
    d1 = cfg%ilg
    d2 = nbs
    
    IF (allocate_arrays) THEN ! Allocate
      ALLOCATE(FSDBROL(d1,d2), &
               FSFBROL(d1,d2), &
               CSDBROL(d1,d2), &
               CSFBROL(d1,d2), &
               FSSBROL(d1,d2), &
               FSSCBROL(d1,d2), &
               WRKAROL(d1,d2), &
               WRKBROL(d1,d2), &
               SALBROL(d1,d2), &
               CSALROL(d1,d2), &
               STAT=status)
    ELSE ! Deallocate
      DEALLOCATE(FSDBROL, &
                 FSFBROL, &
                 CSDBROL, &
                 CSFBROL, &
                 FSSBROL, &
                 FSSCBROL, &
                 WRKAROL, &
                 WRKBROL, &
                 SALBROL, &
                 CSALROL, &
                 STAT=status)
    END IF ! allocate_arrays 
    CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                    status)

    ! Handle arrays with size (ILG,NBS)
    d1 = cfg%ilg
    d2 = cfg%im
    
    IF (allocate_arrays) THEN ! Allocate
      ALLOCATE(FSGROT(d1,d2), &
               FSDROT(d1,d2),&
               FSFROT(d1,d2),&
               FSVROT(d1,d2),&
               FSIROT(d1,d2),&
               FDLROT(d1,d2),&
               FLGROT(d1,d2),&
               FDLCROT(d1,d2),&
               CSBROT(d1,d2),&
               CLBROT(d1,d2),&
               PARROT(d1,d2),&
               CSDROT(d1,d2),&
               CSFROT(d1,d2),&
               GTROT(d1,d2),&
               FAREROT(d1,d2),&
               STAT=status)
    ELSE ! Deallocate
      DEALLOCATE(FSGROT, &
                 FSDROT,&
                 FSFROT,&
                 FSVROT,&
                 FSIROT,&
                 FDLROT,&
                 FLGROT,&
                 FDLCROT,&
                 CSBROT,&
                 CLBROT,&
                 PARROT,&
                 CSDROT,&
                 CSFROT,&
                 GTROT,&
                 FAREROT,&      
                 STAT=status)
    END IF ! allocate_arrays 
    CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                    status)

    ! Handle arrays with size (ILG,MAX_SAM)
    d1 = cfg%ilg
    d2 = cfg%max_sam
    
    IF (allocate_arrays) THEN ! Allocate
      ALLOCATE(COLNUM_SW(d1,d2), &
               COLNUM_LW(d1,d2), &
               STAT=status)
    ELSE ! Deallocate
      DEALLOCATE(COLNUM_SW, &
                 COLNUM_LW, &
                 STAT=status)           
    END IF ! allocate_arrays 
    CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                    status)

    ! Handle arrays with size (ILG,4)
    d1 = cfg%ilg
    d2 = 4
    
    IF (allocate_arrays) THEN ! Allocate
      ALLOCATE(ISEEDROW(d1,d2), &
               STAT=status)
    ELSE ! Deallocate
      DEALLOCATE(ISEEDROW, &
                 STAT=status)           
    END IF ! allocate_arrays 
    CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                    status)
                                                     
    RETURN
  END SUBROUTINE ALLOC_DEALLOC_2D

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  SUBROUTINE ALLOC_DEALLOC_3D(allocate_arrays, & ! INPUT
                              cfg              )
    
    ! Call routine to allocate or deallocate 3D arrays
    
    USE read_config_file_mod, only : cfg_values
    USE arrays_mod
    USE parameters_mod, only : nbs, &
                               nbl
    IMPLICIT NONE
    
    ! INPUT
    TYPE(cfg_values), INTENT(IN) :: cfg
    
    LOGICAL, INTENT(IN) :: allocate_arrays
    
    ! LOCAL
    INTEGER :: d1
    INTEGER :: d2
    INTEGER :: d3
    INTEGER :: status
    
    ! Handle arrays with size (ILG,ILEV,IDIMR)
    
    d1 = cfg%ilg
    d2 = cfg%ilev
    d3 = cfg%idimr
    
    IF (allocate_arrays) THEN
      ALLOCATE(AERIN(d1,d2,d3), &
               STAT=status)
    ELSE
      DEALLOCATE(AERIN, &
                 STAT=status)
    END IF ! allocate_arrays

    CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                    status)
   
    ! Handle arrays with size (ILG,IM,NBS)
    
    d1 = cfg%ilg
    d2 = cfg%im
    d3 = nbs
    
    IF (allocate_arrays) THEN
      ALLOCATE(FSDBROT(d1,d2,d3),&
               FSFBROT(d1,d2,d3),&
               CSDBROT(d1,d2,d3),&
               CSFBROT(d1,d2,d3),&
               FSSBROT(d1,d2,d3),&
               FSSCBROT(d1,d2,d3),&
               STAT=status)
    ELSE
      DEALLOCATE(FSDBROT,&
                 FSFBROT,&
                 CSDBROT,&
                 CSFBROT,&
                 FSSBROT,&
                 FSSCBROT,&
                 STAT=status)
    END IF ! allocate_arrays
   
   CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                   status)
               
    ! Handle arrays with size (ILG,ILEV,NBS)
    
    d1 = cfg%ilg
    d2 = cfg%ilev
    d3 = nbs
    
    IF (allocate_arrays) THEN
      ALLOCATE(SW_EXT_SA(d1,d2,d3), &
               SW_SSA_SA(d1,d2,d3), &
               SW_G_SA(d1,d2,d3), &
               STAT=status)
   ELSE
     DEALLOCATE(SW_EXT_SA, &
                SW_SSA_SA, &
                SW_G_SA, &
                STAT=status)
   END IF ! allocate_arrays
   
   CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                   status)

    ! Handle arrays with size (ILG,ILEV,NBL)
    
    d1 = cfg%ilg
    d2 = cfg%ilev
    d3 = nbl
    
    IF (allocate_arrays) THEN
      ALLOCATE(LW_ABS_SA(d1,d2,d3), &
               STAT=status)
   ELSE
     DEALLOCATE(LW_ABS_SA, &
                STAT=status)
   END IF ! allocate_arrays
   
   CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                   status)

    ! Handle arrays with size (ILG,ILEV,NXLOC)
    
    d1 = cfg%ilg
    d2 = cfg%ilev
    d3 = cfg%nxloc
    
    IF (allocate_arrays) THEN
      ALLOCATE(REL_SUB(d1,d2,d3), &
               REI_SUB(d1,d2,d3), &
               CLW_SUB(d1,d2,d3), &
               CIC_SUB(d1,d2,d3), &
               STAT=status)
   ELSE
     DEALLOCATE(REL_SUB, &
                REI_SUB, &
                CLW_SUB, &
                CIC_SUB, &
                STAT=status)
   END IF ! allocate_arrays
   
   CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                   status)

    ! Handle arrays with size (ILG,IM,NBS)
    
    d1 = cfg%ilg
    d2 = cfg%im
    d3 = nbs
    
    IF (allocate_arrays) THEN
      ALLOCATE(SALBROT(d1,d2,d3), &
               CSALROT(d1,d2,d3), &
               STAT=status)
   ELSE
     DEALLOCATE(SALBROT, &
                CSALROT, &
                STAT=status)
   END IF ! allocate_arrays
   
   CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                   status)

    ! Handle arrays with size (ILG,IM)
    
    d1 = cfg%ilg
    d2 = cfg%im
    
    IF (allocate_arrays) THEN
      ALLOCATE(EMISROT(d1,d2), &
               STAT=status)
   ELSE
     DEALLOCATE(EMISROT, &
                STAT=status)
   END IF ! allocate_arrays
   
   CALL CHECK_STATUS_ALLOC_DEALLOC(allocate_arrays, & ! INPUT
                                   status)
                                   
   RETURN
   
 END SUBROUTINE ALLOC_DEALLOC_3D
 
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  
  SUBROUTINE zero_arrays()
    
    ! Initialize all arrays to zero.
    
    USE arrays_mod
    USE parameters_mod, only : R_ZERO, &
                               I_ZERO
                               
    IMPLICIT NONE
    
    !==========================================================================
    ! Zero 3D arrays

    AERIN = R_ZERO
    SW_EXT_SA = R_ZERO
    SW_SSA_SA = R_ZERO
    SW_G_SA = R_ZERO
    LW_ABS_SA = R_ZERO
    REL_SUB = R_ZERO
    REI_SUB = R_ZERO
    CLW_SUB = R_ZERO
    CIC_SUB = R_ZERO
    SALBROT = R_ZERO
    CSALROT = R_ZERO
    EMISROT = R_ZERO
    
    !==========================================================================
    ! Zero 2D arrays
    
     HRSROW = R_ZERO
     HRLROW = R_ZERO
     HRSCROW = R_ZERO
     HRLCROW = R_ZERO
     HRSH2OROW = R_ZERO
     HRSO3ROW = R_ZERO
     HRSCO2ROW = R_ZERO
     HRSO2ROW = R_ZERO
     HRSCH4ROW = R_ZERO
     HRLH2OROW = R_ZERO
     HRLO3ROW = R_ZERO
     HRLCO2ROW = R_ZERO
     HRLCH4ROW = R_ZERO
     HRSN2OROW = R_ZERO
     HRLN2OROW = R_ZERO
     TBNDROL = R_ZERO
     EA55ROL = R_ZERO
     SHJ = R_ZERO
     DSHJ = R_ZERO
     DZ = R_ZERO
     UNOTND = R_ZERO
     OZPHS = R_ZERO
     QC = R_ZERO
     CO2ROX = R_ZERO
     CH4ROX = R_ZERO
     N2OROX = R_ZERO
     F11ROX = R_ZERO
     F12ROX = R_ZERO
     F113ROX = R_ZERO
     F114ROX = R_ZERO
     CCLD = R_ZERO
     RHC = R_ZERO
     ANU = R_ZERO
     ETA = R_ZERO
     WCDW = R_ZERO
    
     CLDROW= R_ZERO
     CLWROW = R_ZERO 
     CICROW = R_ZERO
     CLDCDD = R_ZERO
     RADEQVW = R_ZERO
     RADEQVI = R_ZERO
     RLC_CF = R_ZERO
     RLC_CW = R_ZERO

     SHTJ = R_ZERO
     
     TFROW = R_ZERO
     
     FSAUROL = R_ZERO
     FSADROL = R_ZERO
     FLAUROL = R_ZERO
     FLADROL = R_ZERO
     FSCUROL = R_ZERO
     FSCDROL = R_ZERO
     FLCUROL = R_ZERO
     FLCDROL = R_ZERO

     FSDBROL = R_ZERO
     FSFBROL = R_ZERO
     CSDBROL = R_ZERO
     CSFBROL = R_ZERO
     FSSBROL = R_ZERO
     FSSCBROL = R_ZERO
     WRKAROL = R_ZERO
     WRKBROL = R_ZERO
     SALBROL = R_ZERO
     CSALROL = R_ZERO

     FSGROT = R_ZERO
     FSDROT = R_ZERO
     FSFROT = R_ZERO
     FSVROT = R_ZERO
     FSIROT = R_ZERO
     FDLROT = R_ZERO
     FLGROT = R_ZERO
     FDLCROT = R_ZERO
     CSBROT = R_ZERO
     CLBROT = R_ZERO
     PARROT = R_ZERO
     CSDROT = R_ZERO
     CSFROT = R_ZERO
     FSDBROT = R_ZERO
     FSFBROT = R_ZERO
     CSDBROT = R_ZERO
     CSFBROT = R_ZERO
     FSSBROT = R_ZERO
     FSSCBROT = R_ZERO
     GTROT = R_ZERO
     FAREROT = R_ZERO

     COLNUM_SW = R_ZERO
     COLNUM_LW = R_ZERO
     
     ISEEDROW = I_ZERO
     
     !==========================================================================
     ! Zero 1D arrays
     
     FSGROL = R_ZERO
     FSDROL = R_ZERO
     FSFROL = R_ZERO
     FSVROL = R_ZERO
     FSIROL = R_ZERO
     FDLROL = R_ZERO
     FLGROL = R_ZERO
     FDLCROL = R_ZERO
     CSBROL = R_ZERO
     CLBROL = R_ZERO
     FSRROL = R_ZERO
     FSRCROL = R_ZERO
     OLRROL = R_ZERO
     OLRCROL = R_ZERO
     PARROL = R_ZERO
     CSDROL = R_ZERO
     CSFROL = R_ZERO
     FSLOROL = R_ZERO
     FSAMROL = R_ZERO
     FLAMROL = R_ZERO
     FSOROL = R_ZERO
     EXB1ROL = R_ZERO
     EXB2ROL = R_ZERO
     EXB3ROL = R_ZERO
     EXB4ROL = R_ZERO
     EXB5ROL = R_ZERO
     EXBTROL = R_ZERO
     ODB1ROL = R_ZERO
     ODB2ROL = R_ZERO
     ODB3ROL = R_ZERO
     ODB4ROL = R_ZERO
     ODB5ROL = R_ZERO
     ODBTROL = R_ZERO
     ODBVROL = R_ZERO
     OFB1ROL = R_ZERO
     OFB2ROL = R_ZERO
     OFB3ROL = R_ZERO
     OFB4ROL = R_ZERO
     OFB5ROL = R_ZERO
     OFBTROL = R_ZERO
     ABB1ROL = R_ZERO
     ABB2ROL = R_ZERO
     ABB3ROL = R_ZERO
     ABB4ROL = R_ZERO
     ABB5ROL = R_ZERO
     ABBTROL = R_ZERO
     EXS1ROL = R_ZERO
     EXS2ROL = R_ZERO
     EXS3ROL = R_ZERO
     EXS4ROL = R_ZERO
     EXS5ROL = R_ZERO
     EXSTROL = R_ZERO
     ODS1ROL = R_ZERO
     ODS2ROL = R_ZERO
     ODS3ROL = R_ZERO
     ODS4ROL = R_ZERO
     ODS5ROL = R_ZERO
     ODSTROL = R_ZERO
     ODSVROL = R_ZERO
     OFS1ROL = R_ZERO
     OFS2ROL = R_ZERO
     OFS3ROL = R_ZERO
     OFS4ROL = R_ZERO
     OFS5ROL = R_ZERO
     OFSTROL = R_ZERO
     ABS1ROL = R_ZERO
     ABS2ROL = R_ZERO
     ABS3ROL = R_ZERO
     ABS4ROL = R_ZERO
     ABS5ROL = R_ZERO
     ABSTROL = R_ZERO
     PRESSG = R_ZERO
     GTROW = R_ZERO
     OZTOP = R_ZERO
     CSZROW = R_ZERO
     VTAUROW = R_ZERO
     TROPROW = R_ZERO
     EMISROW = R_ZERO
     CLDTROL = R_ZERO
     RADJ = R_ZERO
     TSI = R_ZERO
     SOLV = R_ZERO
     NCLDY = I_ZERO

  END SUBROUTINE zero_arrays

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  
  SUBROUTINE CHECK_STATUS_ALLOC_DEALLOC(allocate_array, & ! INPUT
                                        status)
    
    ! Check if the status of the allocation or deallocation
    ! was successful.  If not exit with an error code.
    
    USE parameters_mod, ONLY : ALLOCATE_OK,         &
                               DEALLOCATE_OK,       &
                               EXIT_CODE_ALLOCATE,  &
                               EXIT_CODE_DEALLOCATE
    
    IMPLICIT NONE
    
    ! INPUT
    LOGICAL, INTENT(IN) :: allocate_array
    INTEGER, INTENT(IN) :: status
    
    IF (allocate_array) THEN ! Check status of allocation
      IF (status /= ALLOCATE_OK) THEN
        STOP  EXIT_CODE_ALLOCATE
      END IF
    ELSE ! Check status of deallocation
      IF (status /= DEALLOCATE_OK) THEN
        STOP  EXIT_CODE_DEALLOCATE
      END IF
    END IF ! allocate_array      
    
    RETURN
  END SUBROUTINE CHECK_STATUS_ALLOC_DEALLOC
  
END MODULE manipulate_arrays_mod

!> \file
!> Routines to manipulate the arrays (allocate, deallocate and zero)
