MODULE ARRAYS_MOD
      
    REAL, ALLOCATABLE, DIMENSION(:,:,:) :: & ! Size (ILG, LEV)
    SHTJ, &
    TFROW
    
    REAL, ALLOCATABLE, DIMENSION(:,:,:) :: & ! Size (ILG, ILEV)
    SHJ, &
    DSHJ, &
    DZ, &
    UNOTND, & ! Actually temperature
    OZPHS, &
    QC, & 
    CO2ROX, &
    CH4ROX, &
    N2OROX, &
    F11ROX, &
    F12ROX, &
    F113ROX, &
    F114ROX, &
    CCLD, &
    RHC, &
    ANU, &
    ETA
    
    INTEGER, ALLOCATABLE, DIMENSION(:,:,:) :: & ! Size (ILG, 4)
    ISEED
    
    REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: & ! Size (ILG,ILEV,9)
    AERIN
    
    REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: & ! Size (ILG,ILEV,9)
    SW_EXT_SA, & ! Size (ILG,ILEV,NBS)
    SW_SSA_SA, &
    SW_G_SA, &
    LW_ABS_SA ! Size (ILG,ILEV,NBL)
    
    REAL, ALLOCATABLE, DIMENSION(:,:) :: &! Size (ILG)
    PRESSG, &
    GTROW, &
    OZTOP, &
    CSZROW, &
    VTAUROW, &
    TROPROW, &
    EMISROW, &
    CLDTROL
    
    INTEGER, ALLOCATABLE, DIMENSION(:,:) :: & ! Size (ILG)
    NCLDY
    
    REAL, ALLOCATABLE, DIMENSION(:,:,:) :: &! Size (ILG,NBS)
    SALBROL,&
    CSALROL
    
    REAL, ALLOCATABLE, DIMENSION(:,:,:) :: &! Size (ILG,IM)
    EMISROT, &
    GTROT, &
    FAREROT
    
    REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: &! Size (ILG,IM,NBS)
    SALBROT, &
    CSALROT
    
    REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: &! Size (ILG,ILEV,NXLOC)
    REL_SUB, &
    REI_SUB, &
    CLW_SUB, &
    CIC_SUB
END MODULE ARRAYS_MOD

MODULE ALLOCATE_DEALLOCATE_ARRAYS_MOD
  
  PUBLIC ALLOCATE_DEALLOCATE_ARRAYS
  
CONTAINS
  
  SUBROUTINE ALLOCATE_DEALLOCATE_ARRAYS(NLAT, &
                                        ILG,   &
                                        ILEV,  &
                                        LEV,   &
                                        NXLOC, &
                                        IM,    &
                                        NBS,   &
                                        NBL)
    
    ! Allocate the arrays to read in slices from CanAM
    
    
    USE ARRAYS_MOD
    IMPLICIT NONE
    
    ! INPUT
    INTEGER, INTENT(IN) :: &
    NLAT,  &
    ILG,   &
    ILEV,  &
    LEV,   &
    NXLOC, &
    IM,    &
    NBS,   &
    NBL
    
    ! LOCAL
    INTEGER :: &
    d1, &
    d2, &
    d3, &
    d4
    
    d1 = NLAT
    d2 = ILG
    d3 = LEV
    ALLOCATE(SHTJ(d1,d2,d3))
    ALLOCATE(TFROW(d1,d2,d3))
    
    d1 = NLAT
    d2 = ILG
    d3 = ILEV
    ALLOCATE(SHJ(d1,d2,d3), &
             DSHJ(d1,d2,d3), &
             DZ(d1,d2,d3), &
             UNOTND(d1,d2,d3), & ! Actually temperature
             OZPHS(d1,d2,d3), &
             QC(d1,d2,d3), & 
             CO2ROX(d1,d2,d3), &
             CH4ROX(d1,d2,d3), &
             F11ROX(d1,d2,d3), &
             N2OROX(d1,d2,d3), &
             F113ROX(d1,d2,d3), &
             F12ROX(d1,d2,d3), &
             F114ROX(d1,d2,d3), &
             CCLD(d1,d2,d3), & 
             RHC(d1,d2,d3), &
             ANU(d1,d2,d3), &
             ETA(d1,d2,d3))
        
      d1 = NLAT     
      d2 = ILG
      d3 = 4
      ALLOCATE(ISEED(d1,d2,d3))
      
      d1 = NLAT
      d2 = ILG
      d3 = ILEV
      d4 = 9
      ALLOCATE(AERIN(d1,d2,d3,d4))
      
      d1 = NLAT
      d2 = ILG
      d3 = ILEV
      d4 = NBS
      ALLOCATE(SW_EXT_SA(d1,d2,d3,d4), & 
               SW_SSA_SA(d1,d2,d3,d4), &
               SW_G_SA(d1,d2,d3,d4))
        
      d1 = NLAT       
      d2 = ILG
      d3 = ILEV
      d4 = NBL
      ALLOCATE(LW_ABS_SA(d1,d2,d3,d4))
               
      d1 = NLAT
      d2 = ILG
      ALLOCATE(PRESSG(d1,d2), &
               GTROW(d1,d2), &
               OZTOP(d1,d2), &
               CSZROW(d1,d2), &
               VTAUROW(d1,d2), &
               TROPROW(d1,d2), &
               EMISROW(d1,d2), &
               CLDTROL(d1,d2), &
               NCLDY(d1,d2))
               
       d1 = NLAT
       d2 = ILG
       d3 = NBS
       ALLOCATE(SALBROL(d1,d2,d3), &
                CSALROL(d1,d2,d3))
                
       d1 = NLAT
       d2 = ILG
       d3 = IM
       ALLOCATE(EMISROT(d1,d2,d3), &
                GTROT(d1,d2,d3), &
                FAREROT(d1,d2,d3))
              
       d1 = NLAT
       d2 = ILG
       d3 = IM
       d4 = NBS
       ALLOCATE(SALBROT(d1,d2,d3,d4), &
                CSALROT(d1,d2,d3,d4))
        
       d1 = NLAT        
       d2 = ILG
       d3 = ILEV
       d4 = NXLOC
       ALLOCATE(REL_SUB(d1,d2,d3,d4), &
                REI_SUB(d1,d2,d3,d4), &
                CLW_SUB(d1,d2,d3,d4), &
                CIC_SUB(d1,d2,d3,d4))
                
    RETURN
    
  END SUBROUTINE ALLOCATE_DEALLOCATE_ARRAYS
END MODULE ALLOCATE_DEALLOCATE_ARRAYS_MOD

MODULE NETCDF_UTIL_MOD

  PRIVATE :: CHECK
CONTAINS
  
  SUBROUTINE CREATE_NETCDF(NLAT, &
                           ILG, &
                           ILEV,&
                           LEV, &
                           NXLOC, &
                           IM, &
                           NBS, &
                           NBL, &
                           OFILENAME)
   
   ! Create the netCDF file with the appropriate variables, etc..
   
   USE NETCDF
   
   IMPLICIT NONE
   
   ! PARAMETER
   
   ! INPUT
   INTEGER, INTENT(IN) :: &
   NLAT, &
   ILG, &
   ILEV,&
   LEV, &
   NXLOC, &
   IM, &
   NBS, &
   NBL

   CHARACTER(LEN=*), INTENT(IN) :: &
   OFILENAME
   
   ! LOCAL
   INTEGER :: ncid
   INTEGER :: lat_dimid
   INTEGER :: ilev_dimid
   INTEGER :: lev_dimid
   INTEGER :: ilg_dimid
   INTEGER :: ntile_dimid
   INTEGER :: nbl_dimid
   INTEGER :: nbs_dimid
   INTEGER :: subcolumn_dimid
   INTEGER :: iseed_dimid
   INTEGER :: aerosol_dimid
   
   INTEGER :: varid
   
   INTEGER, DIMENSION(1) :: dimids_1d
   INTEGER, DIMENSION(2) :: dimids_2d
   INTEGER, DIMENSION(3) :: dimids_3d
   INTEGER, DIMENSION(4) :: dimids_4d
   
   CHARACTER(LEN=10), ALLOCATABLE, DIMENSION(:) :: varnames
   
   INTEGER ::  ivar
   
   ! Open the file
   CALL CHECK(nf90_create(TRIM(ofilename), nf90_clobber, ncid))
   
   ! Create the dimensions
   CALL CHECK(nf90_def_dim(ncid,'latitude', NLAT, lat_dimid))
   CALL CHECK(nf90_def_dim(ncid,'levels', lev, lev_dimid))
   CALL CHECK(nf90_def_dim(ncid,'layers', ilev, ilev_dimid))
   CALL CHECK(nf90_def_dim(ncid,'longitude', ilg, ilg_dimid))
   CALL CHECK(nf90_def_dim(ncid,'sfc_tiles', im, ntile_dimid))
   CALL CHECK(nf90_def_dim(ncid,'lw_bands', nbl, nbl_dimid))
   CALL CHECK(nf90_def_dim(ncid,'sw_bands', nbs, nbs_dimid))
   CALL CHECK(nf90_def_dim(ncid,'subcolumns', nxloc, subcolumn_dimid))
   CALL CHECK(nf90_def_dim(ncid,'iseed', 4, iseed_dimid))
   CALL CHECK(nf90_def_dim(ncid,'aerosol', 9, aerosol_dimid))
   
   ! Create the variables
   dimids_3d = (/ lat_dimid, ilg_dimid,lev_dimid /)
   CALL CHECK(nf90_def_var(ncid, "shtj", NF90_FLOAT, dimids_3d, varid))
   CALL CHECK(nf90_def_var(ncid, "tfrow", NF90_FLOAT, dimids_3d, varid))

   dimids_3d = (/ lat_dimid,ilg_dimid,ilev_dimid /)
   ALLOCATE(varnames(17))
   varnames(1:17)=(/ "shj    ","dshj   ","dz     ","tlayer ","ozphs  ","qc     ",&
                     "co2rox ","ch4rox ","n2orox ","f11rox ","f12rox ","f113rox",&
                     "f114rox","ccld   ","rhc    ","anu    ","eta    "/)
   DO ivar = 1, 17
     CALL CHECK(nf90_def_var(ncid,TRIM(varnames(ivar)), NF90_FLOAT, dimids_3d, varid))
   END DO
   
   dimids_3d = (/ lat_dimid, ilg_dimid, iseed_dimid /)
   CALL CHECK(nf90_def_var(ncid, "iseed", NF90_INT, dimids_3d, varid))
   
   dimids_4d = (/ lat_dimid, ilg_dimid, ilev_dimid, aerosol_dimid /)
   CALL CHECK(nf90_def_var(ncid, "aerin", NF90_FLOAT, dimids_4d, varid))
   
   dimids_4d = (/ lat_dimid, ilg_dimid, ilev_dimid, nbs_dimid /)
   CALL CHECK(nf90_def_var(ncid, "sw_ext_sa", NF90_FLOAT, dimids_4d, varid))
   CALL CHECK(nf90_def_var(ncid, "sw_ssa_sa", NF90_FLOAT, dimids_4d, varid))
   CALL CHECK(nf90_def_var(ncid, "sw_g_sa", NF90_FLOAT, dimids_4d, varid))
   
   dimids_4d = (/ lat_dimid, ilg_dimid, ilev_dimid, nbl_dimid /)
   CALL CHECK(nf90_def_var(ncid, "lw_abs_sa", NF90_FLOAT, dimids_4d, varid))
   
   dimids_2d = (/ lat_dimid, ilg_dimid /)
   CALL CHECK(nf90_def_var(ncid, "pressg", NF90_FLOAT, dimids_2d, varid))
   CALL CHECK(nf90_def_var(ncid, "gtrow", NF90_FLOAT, dimids_2d, varid))
   CALL CHECK(nf90_def_var(ncid, "oztop", NF90_FLOAT, dimids_2d, varid))
   CALL CHECK(nf90_def_var(ncid, "cszrow", NF90_FLOAT, dimids_2d, varid))
   CALL CHECK(nf90_def_var(ncid, "vtaurow", NF90_FLOAT, dimids_2d, varid))
   CALL CHECK(nf90_def_var(ncid, "troprow", NF90_FLOAT, dimids_2d, varid))
   CALL CHECK(nf90_def_var(ncid, "emisrow", NF90_FLOAT, dimids_2d, varid))
   CALL CHECK(nf90_def_var(ncid, "cldtrol", NF90_FLOAT, dimids_2d, varid))
   
   CALL CHECK(nf90_def_var(ncid, "ncldy", NF90_INT, dimids_2d, varid))
   
   dimids_3d = (/ lat_dimid, ilg_dimid, nbs_dimid /)
   CALL CHECK(nf90_def_var(ncid, "salbrol", NF90_FLOAT, dimids_3d, varid))
   CALL CHECK(nf90_def_var(ncid, "csalrol", NF90_FLOAT, dimids_3d, varid))

   dimids_3d = (/ lat_dimid, ilg_dimid, ntile_dimid /)
   CALL CHECK(nf90_def_var(ncid, "emisrot", NF90_FLOAT, dimids_3d, varid))
   CALL CHECK(nf90_def_var(ncid, "gtrot", NF90_FLOAT, dimids_3d, varid))
   CALL CHECK(nf90_def_var(ncid, "farerot", NF90_FLOAT, dimids_3d, varid))
   
   dimids_4d = (/ lat_dimid, ilg_dimid, ntile_dimid, nbs_dimid /)
   CALL CHECK(nf90_def_var(ncid, "salbrot", NF90_FLOAT, dimids_4d, varid))
   CALL CHECK(nf90_def_var(ncid, "csalrot", NF90_FLOAT, dimids_4d, varid))
   
   dimids_4d = (/ lat_dimid, ilg_dimid, ilev_dimid, subcolumn_dimid /)
   CALL CHECK(nf90_def_var(ncid, "rel_sub", NF90_FLOAT, dimids_4d, varid))
   CALL CHECK(nf90_def_var(ncid, "rei_sub", NF90_FLOAT, dimids_4d, varid))
   CALL CHECK(nf90_def_var(ncid, "clw_sub", NF90_FLOAT, dimids_4d, varid))
   CALL CHECK(nf90_def_var(ncid, "cic_sub", NF90_FLOAT, dimids_4d, varid))

   CALL CHECK(nf90_enddef(ncid))
   
   CALL CHECK(nf90_close(ncid))
   
 END SUBROUTINE CREATE_NETCDF
 
  SUBROUTINE WRITE_NETCDF(OFILENAME)
    
    ! Write data to the netCDF
    
    USE NETCDF
    USE ARRAYS_MOD
    
    IMPLICIT NONE
    
    ! INPUT
    CHARACTER(LEN=*), INTENT(IN) :: OFILENAME
    
    ! LOCAL
    INTEGER :: ncid
    INTEGER :: varid
    
    CHARACTER(LEN=10) :: varname
    
    ! Open the netCDF file

    CALL CHECK(nf90_open(TRIM(ofilename), nf90_write, ncid))

    ! Write the 2D data
    varname="pressg"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,pressg))

    varname="gtrow"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,gtrow))

    varname="oztop"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,oztop))

    varname="cszrow"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,cszrow))

    varname="vtaurow"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,vtaurow))
    
    varname="troprow"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,troprow))

    varname="emisrow"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,emisrow))

    varname="cldtrol"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,cldtrol))

    varname="ncldy"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,ncldy))
        
    ! Write the 3D data
    varname="shtj"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,shtj))

    varname="tfrow"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,tfrow))
    
    varname="shj"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,shj))
    
    varname="dshj"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,dshj))

    varname="dz"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,dz))

    varname="tlayer"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,unotnd))

    varname="ozphs"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,ozphs))

    varname="qc"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,qc))

    varname="co2rox"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,co2rox))

    varname="ch4rox"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,ch4rox))

    varname="n2orox"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,n2orox))

    varname="f11rox"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,f11rox))
    
    varname="f113rox"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,f113rox))

    varname="f12rox"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,f12rox))

    varname="f114rox"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,f114rox))

    varname="ccld"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,ccld))

    varname="rhc"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,rhc))

    varname="anu"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,anu))

    varname="eta"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,eta))
    
    varname="iseed"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,iseed))

    varname="salbrol"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,salbrol))

    varname="csalrol"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,csalrol))
    
    varname="emisrot"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,emisrot))

    varname="gtrot"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,gtrot))

    varname="farerot"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,farerot))
    
    ! 4D data
    varname="aerin"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,aerin))
    
    varname="sw_ext_sa"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,sw_ext_sa))
    
    varname="sw_ssa_sa"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,sw_ssa_sa))
    
    varname="sw_g_sa"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,sw_g_sa))
    
    varname="lw_abs_sa"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,lw_abs_sa))
    
    varname="salbrot"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,salbrot))
    
    varname="csalrot"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,csalrot))
    
    varname="rel_sub"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,rel_sub))
    
    varname="rei_sub"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,rei_sub))
    
    varname="clw_sub"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,clw_sub))
    
    varname="cic_sub"
    CALL CHECK(nf90_inq_varid(ncid,TRIM(varname),varid))
    CALL CHECK(nf90_put_var(ncid,varid,cic_sub))
        
    ! Close the netCDF file
    
    CALL CHECK(nf90_close(ncid))
    
    RETURN
    
  END SUBROUTINE WRITE_NETCDF
  
  SUBROUTINE check(status)

    USE netcdf

    IMPLICIT NONE

    INTEGER, INTENT (in) :: status

    IF(status /= nf90_noerr) THEN 
       WRITE(6,'(A,I5)') 'netCDF library error code ',status
       WRITE(6,*) TRIM(ADJUSTL(nf90_strerror(status)))
       STOP 
    END IF
    
    RETURN
    
  END SUBROUTINE check
END MODULE NETCDF_UTIL_MOD

MODULE READ_ASCII_MOD
  
CONTAINS
  
  SUBROUTINE READ_ASCII(ilat,&
                        unit_num, &
                        ilg, &
                        ilev,&
                        lev, &
                        nxloc, &
                        im, &
                        nbs, &
                        nbl)
                        
    ! Reads in the "slices" from the file and puts it into a global array
    USE ARRAYS_MOD
    IMPLICIT NONE
    
    ! INPUT
    INTEGER, INTENT(IN) :: ilat
    INTEGER, INTENT(IN) :: unit_num
    INTEGER, INTENT(IN) :: ilg, &
                           ilev,&
                           lev, &
                           nxloc, &
                           im, &
                           nbs, &
                           nbl
    ! LOCAL
    INTEGER :: ijunk
    INTEGER :: ix, &
               iz, &
               icol, &
               iband, &
               itile
               
    CHARACTER(LEN=256) :: cjunk
    
    ! Read the data on levels
    READ(unit_num,*)
    DO iz = 1, lev
      DO ix = 1, ilg
          READ(unit_num,*) ijunk, ijunk, shtj(ilat,ix,iz),tfrow(ilat,ix,iz)
      END DO ! ix
    END DO ! iz
    
    ! Read the data on layers
    READ(unit_num,*)
    READ(unit_num,*)    
    DO iz = 1, ilev
      DO ix = 1, ilg
          READ(unit_num,'(2I4,2E14.7,2F10.3,11E14.7,2F10.3)') ijunk, ijunk, &
                  shj(ilat,ix,iz), dshj(ilat,ix,iz), dz(ilat,ix,iz), unotnd(ilat,ix,iz),  &
                  ozphs(ilat,ix,iz), qc(ilat,ix,iz),                            &
                  co2rox(ilat,ix,iz), ch4rox(ilat,ix,iz), n2orox(ilat,ix,iz),        &
                  f11rox(ilat,ix,iz), f12rox(ilat,ix,iz), f113rox(ilat,ix,iz), f114rox(ilat,ix,iz), &
                  ccld(ilat,ix,iz), rhc(ilat,ix,iz), anu(ilat,ix,iz), eta(ilat,ix,iz)
      END DO 
    END DO
    
    ! Read in the random number seeds
    READ(unit_num,*)
    DO ix = 1, ilg
        READ(unit_num,'(I4,4I14)') ijunk, (iseed(ilat,ix,iz),iz=1,4)
    END DO
        
    ! Read in the aerosol information
    READ(unit_num,*)
    DO iz = 1, ilev
      DO ix = 1, ilg 
          READ(unit_num,'(2I4,9E14.7)') ijunk,ijunk,(aerin(ilat,ix,iz,icol),icol=1,9)
      END DO
    END DO
    
    ! Read in the stratospheric aerosols
    READ(unit_num,*)
    DO iz = 1, ilev
      DO ix = 1, ilg 
          READ(unit_num,'(2I4,12E14.7)') ijunk,ijunk,                          &
                                   (sw_ext_sa(ilat,ix,iz,iband),iband=1,nbs), &
                                   (sw_ssa_sa(ilat,ix,iz,iband),iband=1,nbs), &
                                   (sw_g_sa(ilat,ix,iz,iband),iband=1,nbs)
       END DO
     END DO

    READ(unit_num,*)     
    DO iz = 1, ilev
      DO ix = 1, ilg !cfg%il1, cfg%il2
          READ(unit_num,'(2I4,9E14.7)') ijunk,ijunk,&
                                  (lw_abs_sa(ilat,ix,iz,iband),iband=1, nbl)
      END DO
    END DO
    
    ! Read surface data that is not on tiles
    READ(unit_num,*) 
    DO ix = 1, ilg !cfg%il1, cfg%il2
         READ(unit_num,'(I4,2F10.2,E14.7,5E14.7,I4)') ijunk,           &
             pressg(ilat,ix), gtrow(ilat,ix), oztop(ilat,ix), cszrow(ilat,ix),       &
             vtaurow(ilat,ix), troprow(ilat,ix), emisrow(ilat,ix), cldtrol(ilat,ix), &
             ncldy(ilat,ix)
    END DO
    
    READ(unit_num,*)    
    DO ix = 1, ilg !cfg%il1, cfg%il2
       READ(unit_num,'(I4,8E14.7)') ijunk,                           &
                             (salbrol(ilat,ix,iband),iband=1, nbs), &
                             (csalrol(ilat,ix,iband),iband=1, nbs)
    END DO
    
    ! Read surface data that is on tiles
    READ(unit_num,*)
    DO ix = 1, ilg !cfg%il1, cfg%il2
        READ(unit_num,'(I4,18E14.7)') ijunk,                             &
                               (emisrot(ilat,ix,itile),itile=1,im), &
                               (gtrot(ilat,ix,itile),itile=1,im),   &
                               (farerot(ilat,ix,itile),itile=1,im) 
    END DO
    
    READ(unit_num,*)
    DO ix = 1, ilg !cfg%il1, cfg%il2
        DO itile = 1, im
          READ(unit_num,'(2I4,8E14.7)') ijunk, ijunk,                          &
                                 (salbrot(ilat,ix,itile,iband),iband=1, nbs), &
                                 (csalrot(ilat,ix,itile,iband),iband=1, nbs)
        END DO
    END DO

    ! Read in the subcolumn data
    READ(unit_num,*)
    DO iz = 1, ilev
      DO ix = 1, ilg !cfg%il1, cfg%il2
          READ(unit_num,'(2I4,300F10.3,300E14.7)') ijunk, ijunk,                  &
                                    (rel_sub(ilat,ix,iz,icol),icol=1,nxloc), &
                                    (rei_sub(ilat,ix,iz,icol),icol=1,nxloc), &
                                    (clw_sub(ilat,ix,iz,icol),icol=1,nxloc), &
                                    (cic_sub(ilat,ix,iz,icol),icol=1,nxloc)
      END DO
    END DO
    
    
    RETURN
  END SUBROUTINE READ_ASCII
END MODULE READ_ASCII_MOD

PROGRAM convert_canesm_ascii2netcdf
  
  ! Program to read in data from ASCII files that print right before call to 
  ! raddriv (radiative transfer driver) the inputs to that routine.
  ! There will be separate ASCII files for each longitude "slice" in CanAM plus
  ! one file called "fort.98" that will contain scalar information, including
  ! array sizes.
  ! Compile on laptop
  ! gfortran convert_canesm_ascii2netcdf.f90 -I/HOME/jcl/opt_local/include \
  ! -I/HOME/jcl/opt_local/include -Wl,-rpath=/HOME/jcl/opt_local/lib \
  ! -L/HOME/jcl/opt_local/lib -lnetcdff  -o convert_canesm_ascii2netcdf.exe
  !
  ! Compile on laptop with debug
  ! gfortran -g -O0 -cpp -fbacktrace -ffpe-trap=invalid,zero,overflow -fcheck=all \
  ! -fno-automatic -Wall -Wextra convert_canesm_ascii2netcdf.f90 \
  ! -I/HOME/jcl/opt_local/include -I/HOME/jcl/opt_local/include -Wl,-rpath=/HOME/jcl/opt_local/lib \
  ! -L/HOME/jcl/opt_local/lib -lnetcdff  -o convert_canesm_ascii2netcdf.exe
  
  USE ALLOCATE_DEALLOCATE_ARRAYS_MOD, ONLY: ALLOCATE_DEALLOCATE_ARRAYS
  USE NETCDF_UTIL_MOD, ONLY: CREATE_NETCDF, WRITE_NETCDF
  USE READ_ASCII_MOD, ONLY: READ_ASCII
  
  IMPLICIT NONE
  
  ! Parameters
    INTEGER, PARAMETER :: NBS = 4
    INTEGER, PARAMETER :: NBL = 9
    CHARACTER(LEN=256), PARAMETER :: OFILENAME = "CanAM_raddriv_input.nc"
    INTEGER, PARAMETER :: NLAT = 64
    REAL, PARAMETER :: pi = 3.141
    REAL, PARAMETER :: rad2deg = 180.0/pi
    
  ! Local scalars
    INTEGER :: &
    IDIMR, &
    IPAM, &
    ISVAOD, &
    IMAM, &
    IEXPLVOL, &
    IVTAU, &
    MAX_SAM, &
    IL1, &
    IL2, &
    ILG, &
    ILEV, &
    LEV, &
    NXLOC, &
    IM, &
    IVERS, &
    JLAT, &
    MCICA, &
    IRADFORCE, &
    IRAD_FLUX_PROFS, &
    IACTIVE_RT, &
    ITILERAD
    
    REAL :: &
    SOLAR_C, &
    CLDWATMIN
    
    INTEGER :: &
    ijunk,     &
    ilat
    
  ! Local arrays
    INTEGER, DIMENSION(NLAT) :: UNIT_NUM
    REAL, DIMENSION(NLAT) :: LAT
    
  ! Read the file with all of the scalars.  Will allow allocation of the arrays
    READ(98,*)
    READ(98,*)
    READ(98,*)
    READ(98,*)
    READ(98,'(7I4,7I4,F10.3,E14.7,7I4)') &
    IDIMR, IPAM, ISVAOD,IMAM, IEXPLVOL, IVTAU, MAX_SAM, &
    IL1, IL2, ILG, ILEV, LEV, NXLOC, IM, &
    SOLAR_C, CLDWATMIN, IVERS, JLAT, &
    MCICA, IRADFORCE, IRAD_FLUX_PROFS, IACTIVE_RT, &
    ITILERAD

  ! Read in the file with the unit numbers for the files and the associated 
  ! latitudes
    OPEN(UNIT=15,FILE="map_lat_file.txt")
    DO ilat = 1, NLAT
      READ(15,*) UNIT_NUM(ilat),lat(ilat)
    END DO ! ilat
    lat = lat*rad2deg
    
  ! Allocate arrays
    CALL ALLOCATE_DEALLOCATE_ARRAYS(NLAT, &
                                    IL2, &
                                    ILEV,&
                                    LEV, &
                                    NXLOC, &
                                    IM, &
                                    NBS, &
                                    NBL)
    
  ! Create the netCDF file
    CALL CREATE_NETCDF(NLAT, &                       
                       IL2, &
                       ILEV,&
                       LEV, &
                       NXLOC, &
                       IM, &
                       NBS, &
                       NBL, &
                       OFILENAME)
    
  
  ! Loop over each slice, reading in data from the appropriate file
  DO ilat = 1, NLAT
    CALL READ_ASCII(ilat,&
                    unit_num(ilat), &
                    il2, &
                    ilev,&
                    lev, &
                    nxloc, &
                    im, &
                    nbs, &
                    nbl)
  END DO ! ilat
  
  ! Write the data to the netCDF file
  
  CALL WRITE_NETCDF(OFILENAME)
  
END PROGRAM convert_canesm_ascii2netcdf
