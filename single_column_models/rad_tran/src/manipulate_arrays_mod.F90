!>\file
!>\brief Routines to manipulate the arrays (allocate, deallocate and zero)
!!
!! @author Jason Cole
!

module manipulate_arrays_mod
  implicit none
  private :: check_status_alloc_dealloc
  
contains
  
  subroutine alloc_dealloc_arrays(allocate_arrays, & ! input
                                  cfg              )
                                  
    ! call routine to allocate or deallocate arrays
    
    use read_config_file_mod, only : cfg_values
    
    implicit none
    
    ! input
    type(cfg_values), intent(in) :: cfg !< Configuration
    
    logical, intent(in) :: allocate_arrays !< Switch to allocate (true) or deallocate (false) arrays


    call alloc_dealloc_1d(allocate_arrays, & ! input
                          cfg              )
                         
    call alloc_dealloc_2d(allocate_arrays, & ! input
                          cfg              )

    call alloc_dealloc_3d(allocate_arrays, & ! input
                          cfg              )
    
  end subroutine alloc_dealloc_arrays

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  subroutine alloc_dealloc_1d(allocate_arrays, & ! input
                              cfg              )
    
    ! call routine to allocate or deallocate 1d arrays
    
    use read_config_file_mod, only : cfg_values
    use arrays_mod
    
    implicit none
    
    ! input
    type(cfg_values), intent(in) :: cfg !< Configuration
    
    logical, intent(in) :: allocate_arrays !< Switch to allocate (true) or deallocate (false) arrays
    
    ! local
    integer :: d1
    integer :: status
    
    d1 = cfg%ilg
    
    if (allocate_arrays) then
      allocate(fsgrol(d1), &
               fsdrol(d1), &
               fsfrol(d1),&
               fsvrol(d1),&
               fsirol(d1),&
               fdlrol(d1),&
               flgrol(d1),&
               fdlcrol(d1),&
               csbrol(d1),&
               clbrol(d1),&
               fsrrol(d1),&
               fsrcrol(d1),&
               olrrol(d1),&
               olrcrol(d1),&
               parrol(d1),&
               csdrol(d1),&
               csfrol(d1),&
               fslorol(d1),&
               fsamrol(d1),&
               flamrol(d1),&
               fsorol(d1),&
               exb1rol(d1),&
               exb2rol(d1),&
               exb3rol(d1),&
               exb4rol(d1),&
               exb5rol(d1),&
               exbtrol(d1),&
               odb1rol(d1),&
               odb2rol(d1),&
               odb3rol(d1),&
               odb4rol(d1),&
               odb5rol(d1),&
               odbtrol(d1),&
               odbvrol(d1),&
               ofb1rol(d1),&
               ofb2rol(d1),&
               ofb3rol(d1),&
               ofb4rol(d1),&
               ofb5rol(d1),&
               ofbtrol(d1),&
               abb1rol(d1),&
               abb2rol(d1),&
               abb3rol(d1),&
               abb4rol(d1),&
               abb5rol(d1),&
               abbtrol(d1),&
               exs1rol(d1),&
               exs2rol(d1),&
               exs3rol(d1),&
               exs4rol(d1),&
               exs5rol(d1),&
               exstrol(d1),&
               ods1rol(d1),&
               ods2rol(d1),&
               ods3rol(d1),&
               ods4rol(d1),&
               ods5rol(d1),&
               odstrol(d1),&
               odsvrol(d1),&
               ofs1rol(d1),&
               ofs2rol(d1),&
               ofs3rol(d1),&
               ofs4rol(d1),&
               ofs5rol(d1),&
               ofstrol(d1),&
               abs1rol(d1),&
               abs2rol(d1),&
               abs3rol(d1),&
               abs4rol(d1),&
               abs5rol(d1),&
               abstrol(d1),&
               pressg(d1),&
               gtrow(d1),&
               oztop(d1),&
               cszrow(d1),&
               vtaurow(d1),&
               troprow(d1),&
               emisrow(d1),&
               cldtrol(d1),&
               radj(d1), &
               tsi(d1), &
               ncldy(d1), &
               solv(12), &
               stat=status)
   else
     deallocate(fsgrol, &
                fsdrol, &
                fsfrol,&
                fsvrol,&
                fsirol,&
                fdlrol,&
                flgrol,&
                fdlcrol,&
                csbrol,&
                clbrol,&
                fsrrol,&
                fsrcrol,&
                olrrol,&
                olrcrol,&
                parrol,&
                csdrol,&
                csfrol,&
                fslorol,&
                fsamrol,&
                flamrol,&
                fsorol,&
                exb1rol,&
                exb2rol,&
                exb3rol,&
                exb4rol,&
                exb5rol,&
                exbtrol,&
                odb1rol,&
                odb2rol,&
                odb3rol,&
                odb4rol,&
                odb5rol,&
                odbtrol,&
                odbvrol,&
                ofb1rol,&
                ofb2rol,&
                ofb3rol,&
                ofb4rol,&
                ofb5rol,&
                ofbtrol,&
                abb1rol,&
                abb2rol,&
                abb3rol,&
                abb4rol,&
                abb5rol,&
                abbtrol,&
                exs1rol,&
                exs2rol,&
                exs3rol,&
                exs4rol,&
                exs5rol,&
                exstrol,&
                ods1rol,&
                ods2rol,&
                ods3rol,&
                ods4rol,&
                ods5rol,&
                odstrol,&
                odsvrol,&
                ofs1rol,&
                ofs2rol,&
                ofs3rol,&
                ofs4rol,&
                ofs5rol,&
                ofstrol,&
                abs1rol,&
                abs2rol,&
                abs3rol,&
                abs4rol,&
                abs5rol,&
                abstrol,&
                pressg,&
                gtrow,&
                oztop,&
                cszrow,&
                vtaurow,&
                troprow,&
                emisrow,&
                cldtrol,&
                radj, &
                tsi, &
                ncldy, &
                solv, &
                stat=status)
    end if ! allocate_arrays
    
    call check_status_alloc_dealloc(allocate_arrays, & ! input
                                    status)
    
    return
  end subroutine alloc_dealloc_1d

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  subroutine alloc_dealloc_2d(allocate_arrays, & ! input
                              cfg              )
    
    ! call routine to allocate or deallocate 2d arrays
    
    use read_config_file_mod, only : cfg_values
    use arrays_mod
    use parameters_mod, only : nbs 
    
    implicit none
    
    ! input
    type(cfg_values), intent(in) :: cfg !< Configuration
    
    logical, intent(in) :: allocate_arrays !< Switch to allocate (true) or deallocate (false) arrays
    
    ! local
    integer :: d1
    integer :: d2
    integer :: status
    
    ! handle arrays with size (ilg,ilev)
    d1 = cfg%ilg
    d2 = cfg%ilev
    
    if (allocate_arrays) then ! allocate
      allocate(hrsrow(d1,d2), &
               hrlrow(d1,d2),&
               hrscrow(d1,d2),&
               hrlcrow(d1,d2),&
               hrsh2orow(d1,d2,3),&
               hrso3row(d1,d2,9),&
               hrsco2row(d1,d2),&
               hrso2row(d1,d2,2),&
               hrsch4row(d1,d2),&
               hrlh2orow(d1,d2,9),&
               hrlo3row(d1,d2),&
               hrlco2row(d1,d2,2),&
               hrlch4row(d1,d2),&
               hrsn2orow(d1,d2),&
               hrln2orow(d1,d2),&
               tbndrol(d1,d2),&
               ea55rol(d1,d2),&
               shj(d1,d2),&
               dshj(d1,d2),&
               dz(d1,d2),&
               unotnd(d1,d2),&
               ozphs (d1,d2),&
               qc(d1,d2),&
               co2rox(d1,d2),&
               ch4rox(d1,d2),&
               n2orox(d1,d2),&
               f11rox(d1,d2),&
               f12rox(d1,d2),&
               f113rox(d1,d2),&
               f114rox(d1,d2),&
               ccld(d1,d2),&
               rhc(d1,d2),&
               anu(d1,d2),&
               eta(d1,d2),&
               wcdw(d1,d2),&
               cldrow(d1,d2),&
               clwrow(d1,d2),&
               cicrow(d1,d2),&
               cldcdd(d1,d2),&
               radeqvw(d1,d2),&
               radeqvi(d1,d2),&
               rlc_cf(d1,d2),&
               rlc_cw(d1,d2),&
               stat=status)
     else ! deallocate
      deallocate(hrsrow, &
                 hrlrow,&
                 hrscrow,&
                 hrlcrow,&
                 hrsh2orow,&
                 hrso3row,&
                 hrsco2row,&
                 hrso2row,&
                 hrsch4row,&
                 hrlh2orow,&
                 hrlo3row,&
                 hrlco2row,&
                 hrlch4row,&
                 hrsn2orow,&
                 hrln2orow,&
                 tbndrol,&
                 ea55rol,&
                 shj,&
                 dshj,&
                 dz,&
                 unotnd,&
                 ozphs ,&
                 qc,&
                 co2rox,&
                 ch4rox,&
                 n2orox,&
                 f11rox,&
                 f12rox,&
                 f113rox,&
                 f114rox,&
                 ccld,&
                 rhc,&
                 anu,&
                 eta,&
                 wcdw,&
                 cldrow,&
                 clwrow,&
                 cicrow,&
                 cldcdd,&
                 radeqvw,&
                 radeqvi,&
                 rlc_cf,&
                 rlc_cw,&
                 stat=status)
    end if ! allocate_arrays
    
    call check_status_alloc_dealloc(allocate_arrays, & ! input
                                    status)

    ! handle arrays with size (ilg,ilev+1)
    d1 = cfg%ilg
    d2 = cfg%ilev+1
    
    if (allocate_arrays) then ! allocate
      allocate(tfrow(d1,d2), &
               stat=status)
    else ! deallocate
      deallocate(tfrow, &
                 stat=status)
    end if ! allocate_arrays 
    call check_status_alloc_dealloc(allocate_arrays, & ! input
                                    status)

    ! handle arrays with size (ilg,ilev+2)
    d1 = cfg%ilg
    d2 = cfg%ilev+2
    
    if (allocate_arrays) then ! allocate
      allocate(fsaurol(d1,d2), &
               fsadrol(d1,d2), &
               flaurol(d1,d2), &
               fladrol(d1,d2), &
               fscurol(d1,d2), &
               fscdrol(d1,d2), &
               flcurol(d1,d2), &
               flcdrol(d1,d2), &
               stat=status)
    else ! deallocate
      deallocate(fsaurol,   &
                 fsadrol,   &
                 flaurol,   &
                 fladrol,   &
                 fscurol,   &
                 fscdrol,   &
                 flcurol,   &
                 flcdrol,   &      
                 stat=status)
    end if ! allocate_arrays 
    call check_status_alloc_dealloc(allocate_arrays, & ! input
                                    status)
                                        
    ! handle arrays with size (ilg,lev)
    d1 = cfg%ilg
    d2 = cfg%lev
    
    if (allocate_arrays) then ! allocate
      allocate(shtj(d1,d2), &
               stat=status)
    else ! deallocate
      deallocate(shtj, &
                 stat=status)
    end if ! allocate_arrays 
    call check_status_alloc_dealloc(allocate_arrays, & ! input
                                    status)
    
    ! handle arrays with size (ilg,nbs)
    d1 = cfg%ilg
    d2 = nbs
    
    if (allocate_arrays) then ! allocate
      allocate(fsdbrol(d1,d2), &
               fsfbrol(d1,d2), &
               csdbrol(d1,d2), &
               csfbrol(d1,d2), &
               fssbrol(d1,d2), &
               fsscbrol(d1,d2), &
               wrkarol(d1,d2), &
               wrkbrol(d1,d2), &
               salbrol(d1,d2), &
               csalrol(d1,d2), &
               stat=status)
    else ! deallocate
      deallocate(fsdbrol, &
                 fsfbrol, &
                 csdbrol, &
                 csfbrol, &
                 fssbrol, &
                 fsscbrol, &
                 wrkarol, &
                 wrkbrol, &
                 salbrol, &
                 csalrol, &
                 stat=status)
    end if ! allocate_arrays 
    call check_status_alloc_dealloc(allocate_arrays, & ! input
                                    status)

    ! handle arrays with size (ilg,nbs)
    d1 = cfg%ilg
    d2 = cfg%im
    
    if (allocate_arrays) then ! allocate
      allocate(fsgrot(d1,d2), &
               fsdrot(d1,d2),&
               fsfrot(d1,d2),&
               fsvrot(d1,d2),&
               fsirot(d1,d2),&
               fdlrot(d1,d2),&
               flgrot(d1,d2),&
               fdlcrot(d1,d2),&
               csbrot(d1,d2),&
               clbrot(d1,d2),&
               parrot(d1,d2),&
               csdrot(d1,d2),&
               csfrot(d1,d2),&
               gtrot(d1,d2),&
               farerot(d1,d2),&
               stat=status)
    else ! deallocate
      deallocate(fsgrot, &
                 fsdrot,&
                 fsfrot,&
                 fsvrot,&
                 fsirot,&
                 fdlrot,&
                 flgrot,&
                 fdlcrot,&
                 csbrot,&
                 clbrot,&
                 parrot,&
                 csdrot,&
                 csfrot,&
                 gtrot,&
                 farerot,&      
                 stat=status)
    end if ! allocate_arrays 
    call check_status_alloc_dealloc(allocate_arrays, & ! input
                                    status)

    ! handle arrays with size (ilg,max_sam)
    d1 = cfg%ilg
    d2 = cfg%max_sam
    
    if (allocate_arrays) then ! allocate
      allocate(colnum_sw(d1,d2), &
               colnum_lw(d1,d2), &
               colnum(d1,d2),    &
               stat=status)
    else ! deallocate
      deallocate(colnum_sw, &
                 colnum_lw, &
                 colnum,    &
                 stat=status)           
    end if ! allocate_arrays 
    call check_status_alloc_dealloc(allocate_arrays, & ! input
                                    status)

    ! handle arrays with size (ilg,4)
    d1 = cfg%ilg
    d2 = 4
    
    if (allocate_arrays) then ! allocate
      allocate(iseedrow(d1,d2), &
               stat=status)
    else ! deallocate
      deallocate(iseedrow, &
                 stat=status)           
    end if ! allocate_arrays 
    call check_status_alloc_dealloc(allocate_arrays, & ! input
                                    status)
                                                     
    return
  end subroutine alloc_dealloc_2d

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  subroutine alloc_dealloc_3d(allocate_arrays, & ! input
                              cfg              )
    
    ! Call routine to allocate or deallocate 3d arrays
    
    use read_config_file_mod, only : cfg_values
    use arrays_mod
    use parameters_mod, only : nbs, &
                               nbl
    implicit none
    
    ! input
    type(cfg_values), intent(in) :: cfg !< Configuration
    
    logical, intent(in) :: allocate_arrays !< Switch to allocate (true) or deallocate (false) arrays
    
    ! local
    integer :: d1
    integer :: d2
    integer :: d3
    integer :: status
    
    ! Handle arrays with size (ilg,ilev,idimr)
    
    d1 = cfg%ilg
    d2 = cfg%ilev
    d3 = cfg%idimr
    
    if (allocate_arrays) then
      allocate(aerin(d1,d2,d3), &
               stat=status)
    else
      deallocate(aerin, &
                 stat=status)
    end if ! allocate_arrays

    call check_status_alloc_dealloc(allocate_arrays, & ! Input
                                    status)
   
    ! handle arrays with size (ilg,im,nbs)
    
    d1 = cfg%ilg
    d2 = cfg%im
    d3 = nbs
    
    if (allocate_arrays) then
      allocate(fsdbrot(d1,d2,d3),&
               fsfbrot(d1,d2,d3),&
               csdbrot(d1,d2,d3),&
               csfbrot(d1,d2,d3),&
               fssbrot(d1,d2,d3),&
               fsscbrot(d1,d2,d3),&
               stat=status)
    else
      deallocate(fsdbrot,&
                 fsfbrot,&
                 csdbrot,&
                 csfbrot,&
                 fssbrot,&
                 fsscbrot,&
                 stat=status)
    end if ! allocate_arrays
   
   call check_status_alloc_dealloc(allocate_arrays, & ! Input
                                   status)
               
    ! handle arrays with size (ilg,ilev,nbs)
    
    d1 = cfg%ilg
    d2 = cfg%ilev
    d3 = nbs
    
    if (allocate_arrays) then
      allocate(sw_ext_sa(d1,d2,d3), &
               sw_ssa_sa(d1,d2,d3), &
               sw_g_sa(d1,d2,d3), &
               stat=status)
   else
     deallocate(sw_ext_sa, &
                sw_ssa_sa, &
                sw_g_sa, &
                stat=status)
   end if ! allocate_arrays
   
   call check_status_alloc_dealloc(allocate_arrays, & ! input
                                   status)

    ! handle arrays with size (ilg,ilev,nbl)
    
    d1 = cfg%ilg
    d2 = cfg%ilev
    d3 = nbl
    
    if (allocate_arrays) then
      allocate(lw_abs_sa(d1,d2,d3), &
               stat=status)
   else
     deallocate(lw_abs_sa, &
                stat=status)
   end if ! allocate_arrays
   
   call check_status_alloc_dealloc(allocate_arrays, & ! input
                                   status)

    ! handle arrays with size (ilg,ilev,nxloc)
    
    d1 = cfg%ilg
    d2 = cfg%ilev
    d3 = cfg%nxloc
    
    if (allocate_arrays) then
      allocate(rel_sub(d1,d2,d3), &
               rei_sub(d1,d2,d3), &
               clw_sub(d1,d2,d3), &
               cic_sub(d1,d2,d3), &
               stat=status)
   else
     deallocate(rel_sub, &
                rei_sub, &
                clw_sub, &
                cic_sub, &
                stat=status)
   end if ! allocate_arrays
   
   call check_status_alloc_dealloc(allocate_arrays, & ! input
                                   status)

    ! handle arrays with size (ilg,im,nbs)
    
    d1 = cfg%ilg
    d2 = cfg%im
    d3 = nbs
    
    if (allocate_arrays) then
      allocate(salbrot(d1,d2,d3), &
               csalrot(d1,d2,d3), &
               stat=status)
   else
     deallocate(salbrot, &
                csalrot, &
                stat=status)
   end if ! allocate_arrays
   
   call check_status_alloc_dealloc(allocate_arrays, & ! input
                                   status)

    ! handle arrays with size (ilg,im)
    
    d1 = cfg%ilg
    d2 = cfg%im
    
    if (allocate_arrays) then
      allocate(emisrot(d1,d2), &
               stat=status)
   else
     deallocate(emisrot, &
                stat=status)
   end if ! allocate_arrays
   
   call check_status_alloc_dealloc(allocate_arrays, & ! input
                                   status)
                                   
   return
   
 end subroutine alloc_dealloc_3d
 
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  
  subroutine zero_arrays()
    
    ! initialize all arrays to zero.
    
    use arrays_mod
    use parameters_mod, only : r_zero, &
                               i_zero
                               
    implicit none
    
    !==========================================================================
    ! zero 3d arrays

    aerin = r_zero
    sw_ext_sa = r_zero
    sw_ssa_sa = r_zero
    sw_g_sa = r_zero
    lw_abs_sa = r_zero
    rel_sub = r_zero
    rei_sub = r_zero
    clw_sub = r_zero
    cic_sub = r_zero
    salbrot = r_zero
    csalrot = r_zero
    emisrot = r_zero
    
    !==========================================================================
    ! zero 2d arrays
    
     hrsrow = r_zero
     hrlrow = r_zero
     hrscrow = r_zero
     hrlcrow = r_zero
     hrsh2orow = r_zero
     hrso3row = r_zero
     hrsco2row = r_zero
     hrso2row = r_zero
     hrsch4row = r_zero
     hrlh2orow = r_zero
     hrlo3row = r_zero
     hrlco2row = r_zero
     hrlch4row = r_zero
     hrsn2orow = r_zero
     hrln2orow = r_zero
     tbndrol = r_zero
     ea55rol = r_zero
     shj = r_zero
     dshj = r_zero
     dz = r_zero
     unotnd = r_zero
     ozphs = r_zero
     qc = r_zero
     co2rox = r_zero
     ch4rox = r_zero
     n2orox = r_zero
     f11rox = r_zero
     f12rox = r_zero
     f113rox = r_zero
     f114rox = r_zero
     ccld = r_zero
     rhc = r_zero
     anu = r_zero
     eta = r_zero
     wcdw = r_zero
    
     cldrow= r_zero
     clwrow = r_zero 
     cicrow = r_zero
     cldcdd = r_zero
     radeqvw = r_zero
     radeqvi = r_zero
     rlc_cf = r_zero
     rlc_cw = r_zero

     shtj = r_zero
     
     tfrow = r_zero
     
     fsaurol = r_zero
     fsadrol = r_zero
     flaurol = r_zero
     fladrol = r_zero
     fscurol = r_zero
     fscdrol = r_zero
     flcurol = r_zero
     flcdrol = r_zero

     fsdbrol = r_zero
     fsfbrol = r_zero
     csdbrol = r_zero
     csfbrol = r_zero
     fssbrol = r_zero
     fsscbrol = r_zero
     wrkarol = r_zero
     wrkbrol = r_zero
     salbrol = r_zero
     csalrol = r_zero

     fsgrot = r_zero
     fsdrot = r_zero
     fsfrot = r_zero
     fsvrot = r_zero
     fsirot = r_zero
     fdlrot = r_zero
     flgrot = r_zero
     fdlcrot = r_zero
     csbrot = r_zero
     clbrot = r_zero
     parrot = r_zero
     csdrot = r_zero
     csfrot = r_zero
     fsdbrot = r_zero
     fsfbrot = r_zero
     csdbrot = r_zero
     csfbrot = r_zero
     fssbrot = r_zero
     fsscbrot = r_zero
     gtrot = r_zero
     farerot = r_zero

     colnum_sw = r_zero
     colnum_lw = r_zero
     colnum    = r_zero
     
     iseedrow = i_zero
     
     !==========================================================================
     ! zero 1d arrays
     
     fsgrol = r_zero
     fsdrol = r_zero
     fsfrol = r_zero
     fsvrol = r_zero
     fsirol = r_zero
     fdlrol = r_zero
     flgrol = r_zero
     fdlcrol = r_zero
     csbrol = r_zero
     clbrol = r_zero
     fsrrol = r_zero
     fsrcrol = r_zero
     olrrol = r_zero
     olrcrol = r_zero
     parrol = r_zero
     csdrol = r_zero
     csfrol = r_zero
     fslorol = r_zero
     fsamrol = r_zero
     flamrol = r_zero
     fsorol = r_zero
     exb1rol = r_zero
     exb2rol = r_zero
     exb3rol = r_zero
     exb4rol = r_zero
     exb5rol = r_zero
     exbtrol = r_zero
     odb1rol = r_zero
     odb2rol = r_zero
     odb3rol = r_zero
     odb4rol = r_zero
     odb5rol = r_zero
     odbtrol = r_zero
     odbvrol = r_zero
     ofb1rol = r_zero
     ofb2rol = r_zero
     ofb3rol = r_zero
     ofb4rol = r_zero
     ofb5rol = r_zero
     ofbtrol = r_zero
     abb1rol = r_zero
     abb2rol = r_zero
     abb3rol = r_zero
     abb4rol = r_zero
     abb5rol = r_zero
     abbtrol = r_zero
     exs1rol = r_zero
     exs2rol = r_zero
     exs3rol = r_zero
     exs4rol = r_zero
     exs5rol = r_zero
     exstrol = r_zero
     ods1rol = r_zero
     ods2rol = r_zero
     ods3rol = r_zero
     ods4rol = r_zero
     ods5rol = r_zero
     odstrol = r_zero
     odsvrol = r_zero
     ofs1rol = r_zero
     ofs2rol = r_zero
     ofs3rol = r_zero
     ofs4rol = r_zero
     ofs5rol = r_zero
     ofstrol = r_zero
     abs1rol = r_zero
     abs2rol = r_zero
     abs3rol = r_zero
     abs4rol = r_zero
     abs5rol = r_zero
     abstrol = r_zero
     pressg = r_zero
     gtrow = r_zero
     oztop = r_zero
     cszrow = r_zero
     vtaurow = r_zero
     troprow = r_zero
     emisrow = r_zero
     cldtrol = r_zero
     radj = r_zero
     tsi = r_zero
     solv = r_zero
     ncldy = i_zero

  end subroutine zero_arrays

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  
  subroutine check_status_alloc_dealloc(allocate_array, & ! input
                                        status)
    
    ! Check if the status of the allocation or deallocation
    ! was successful.  If not exit with an error code.
    
    use parameters_mod, only : allocate_ok,         &
                               deallocate_ok,       &
                               exit_code_allocate,  &
                               exit_code_deallocate
    
    implicit none
    
    ! input
    logical, intent(in) :: allocate_array !< Switch to allocate (true) or deallocate (false) arrays
    integer, intent(in) :: status !< Status of allocation/deallocation request
    
    if (allocate_array) then ! Check status of allocation
      if (status /= allocate_ok) then
        stop  exit_code_allocate
      end if
    else ! check status of deallocation
      if (status /= deallocate_ok) then
        stop  exit_code_deallocate
      end if
    end if ! allocate_array      
    
    return
  end subroutine check_status_alloc_dealloc
  
end module manipulate_arrays_mod

!> \file
!> Routines to manipulate the arrays (allocate, deallocate and zero)
