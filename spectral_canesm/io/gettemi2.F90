!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine gettemi2 (nlon,incd,irefyr,iday,kount, &
                     ijpak,nuan,num_em_aero,ind_bc,    &
                     ind_oc,ind_sulf, ind_ch4)
  !
  !     * april 17, 2015 - m.lazare.     cosmetic revision (same name kept)
  !     *                                to have "keeptim" common block
  !     *                                definition line in upper case,
  !     *                                so that "myrssti" does not conflict
  !     *                                with the cpp directive (compiler
  !     *                                warnings generated).
  !     * jun 18/2013 - k.vonsalzen. new version for gcm17+:
  !     *                            - add {sbio,sshi,obio,oshi,bbio,bshi}.
  !     * apr 20/2010 - k.vonsalzen. previous version gettem for gcm15i+.
  !
  !     * read-in transient emission data.
  !
  use mpi_info_mod, only : mynode
  use msizes, only: ilat
  use compak
  use agcm_types_mod,   only: phys_options

  implicit none
  integer, intent(in) :: iday  !< Julian calendar day of year \f$[day]\f$
  integer, intent(in) :: ijpak
  integer, intent(in) :: incd
  integer, intent(in) :: irefyr(num_em_aero)
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: nlon
  integer, intent(in) :: nuan
  integer, intent(in) :: num_em_aero !< Number of aerosol emission scenarios \f$[]\f$
  integer, intent(in) :: ind_bc      !< Index of BC aerosol emission scenario \f$[]\f$
  integer, intent(in) :: ind_oc      !< Index of OC aerosol emission scenario \f$[]\f$
  integer, intent(in) :: ind_sulf    !< Index of sulfate aerosol emission scenario \f$[]\f$
  integer, intent(in) :: ind_ch4    !< Index of CH4 emission scenario \f$[]\f$

  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  real :: day1
  real :: day2
  real :: day3
  integer :: i
  integer :: ijpakx
  integer :: imdh
  integer :: isavdts
  integer :: iyear
  integer :: myrssti
  integer, external :: nc4to8
  real :: w1
  real :: w2

  !--- keeptime is required for iyear
  common /keeptim/ iyear,imdh,myrssti,isavdts

  !--- local
  integer :: year_prev(num_em_aero)
  integer :: year_next(num_em_aero)
  integer :: mon_prev
  integer :: mon_next
  integer :: ib2p_all,ib2p_bc,ib2p_oc,ib2p_sulf, ib2p_ch4
  integer :: ib2n_all,ib2n_bc,ib2n_oc,ib2n_sulf, ib2n_ch4
  integer :: curr_year(num_em_aero)

  !--- a list containing mid month days of the year
  integer, parameter, dimension(12) :: mm_doy = (/ 16,46,75,106,136,167,197,228,259,289,320,350 /)

  !--- a list containing mid month days for each month
  integer, parameter, dimension(12) :: mm_dom = (/ 16,14,16,15,16,15,16,16,15,16,15,16 /)
  !----------------------------------------------------------------------
  !

  if (mynode == 0) then
    write(6, * )'GETTEMI2: NEW CHEMISTRY FORCING REQUIRED'
  end if

  !.....determine the year for which data is required
  where (irefyr > 0)
    !--- when irefyr > 0 read emissions from the data file for
    !--- a repeated annual cycle of year irefyr
    curr_year = irefyr
  else where
    !--- otherwise read time dependent emissions from the data
    !--- file using iyear to determine the current year
    curr_year = iyear
  end where

  !.....check on iday
  if (iday < 1 .or. iday > 365) then
    if (mynode == 0) then
      write(6, * )'GETTEMI2: IDAY is out of range. IDAY = ',iday
    end if
    call xit("GETTEMI2", - 1)
  end if

  !.....determine previous and next year/month, relative to iday
  mon_prev = 0
  if (iday >= 1 .and. iday < mm_doy(1)) then
    year_prev(:) = curr_year(:) - 1
    year_next(:) = curr_year(:)
    mon_prev = 12
    mon_next = 1
  else if (iday >= mm_doy(12) .and. iday <= 365) then
    year_prev(:) = curr_year(:)
    year_next(:) = curr_year(:) + 1
    mon_prev = 12
    mon_next = 1
  else
    do i = 2,12
      if (iday >= mm_doy(i - 1) .and. iday < mm_doy(i)) then
        year_prev(:) = curr_year(:)
        year_next(:) = curr_year(:)
        mon_prev = i - 1
        mon_next = i
        exit
      end if
    end do
  end if

  if (mon_prev == 0) then
    if (mynode == 0) then
      write(6, * )'GETTEMI2: Problem setting year/month on IDAY = ',iday
    end if
    call xit("GETTEMI2", - 2)
  end if

  ! xxx
  if (any(year_prev == 1849) .and. mon_prev == 12) then
    where(year_prev == 1849)
        year_prev = 1850
    end where
    mon_prev = 12
  end if
  if (any(year_next == 2001) .and. mon_next == 1) then
    where(year_next == 2001)
       year_next = 2000
    end where
    mon_next = 1
  end if
  ! xxx

  !--- determine time stamps (ibuf2 values) to be used to read
  !--- appropriate data from the file
  ! ib2p=1000000*year_prev+10000*mon_prev+100*mm_dom(mon_prev)
  ! ib2n=1000000*year_next+10000*mon_next+100*mm_dom(mon_next)
  ib2p_bc = year_prev(ind_bc) * 100 + mon_prev
  ib2n_bc = year_next(ind_bc) * 100 + mon_next
  ib2p_oc = year_prev(ind_oc) * 100 + mon_prev
  ib2n_oc = year_next(ind_oc) * 100 + mon_next
  ib2p_sulf = year_prev(ind_sulf) * 100 + mon_prev
  ib2n_sulf = year_next(ind_sulf) * 100 + mon_next

  if (phys_options%prognostic_ch4==1) then
    ib2p_ch4 = year_prev(ind_ch4) * 100 + mon_prev
    ib2n_ch4 = year_next(ind_ch4) * 100 + mon_next
  end if

  if (mynode == 0) then
    write(6, * )'GETTEMI2: year_prev,mon_prev: ', &
                     year_prev,mon_prev
    write(6, * )'GETTEMI2: year_next,mon_next: ', &
                     year_next,mon_next
    write(6, * )'GETTEMI2: ib2p_bc,ib2n_bc,ib2p_oc,ib2n_oc,ib2p_sulf,ib2n_sulf,ib2p_ch4,ib2n_ch4: ',&
                     ib2p_bc,ib2n_bc,ib2p_oc,ib2n_oc,ib2p_sulf,ib2n_sulf,ib2p_ch4,ib2n_ch4
  end if
  !
  !     * get new boundary fields for next mid-month day.
  !

  if (incd == 0) then
    !
    !       * model is stationary.
    !
    if (kount == 0) then
      !
      !         * start-up time. read-in fields for average of month.
      !         * initialize target fields as well, although not used.
      !
      if (phys_options%switch_new_lltrans) then      
        ! new sectors: can put in the desired [B,O,S] order
        call getagbx(bsffpak,nc4to8("BSFF"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bstkpak,nc4to8("BSTK"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bshipak,nc4to8("BSHI"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(babbpak,nc4to8("BABB"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bairpak,nc4to8("BAIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bsavpak,nc4to8("BSAV"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bfirpak,nc4to8("BFIR"),nuan,nlon,nlat,ib2n_bc)        
        call getagbx(osffpak,nc4to8("OSFF"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ostkpak,nc4to8("OSTK"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oshipak,nc4to8("OSHI"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oabbpak,nc4to8("OABB"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oairpak,nc4to8("OAIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(osavpak,nc4to8("OSAV"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ofirpak,nc4to8("OFIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ssffpak,nc4to8("SSFF"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sstkpak,nc4to8("SSTK"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sshipak,nc4to8("SSHI"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sabbpak,nc4to8("SABB"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sairpak,nc4to8("SAIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(ssavpak,nc4to8("SSAV"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sfirpak,nc4to8("SFIR"),nuan,nlon,nlat,ib2n_sulf)
        !
        call getagbx(bsffpal,nc4to8("BSFF"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bstkpal,nc4to8("BSTK"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bshipal,nc4to8("BSHI"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(babbpal,nc4to8("BABB"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bairpal,nc4to8("BAIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bsavpal,nc4to8("BSAV"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bfirpal,nc4to8("BFIR"),nuan,nlon,nlat,ib2n_bc)        
        call getagbx(osffpal,nc4to8("OSFF"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ostkpal,nc4to8("OSTK"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oshipal,nc4to8("OSHI"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oabbpal,nc4to8("OABB"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oairpal,nc4to8("OAIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(osavpal,nc4to8("OSAV"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ofirpal,nc4to8("OFIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ssffpal,nc4to8("SSFF"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sstkpal,nc4to8("SSTK"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sshipal,nc4to8("SSHI"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sabbpal,nc4to8("SABB"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sairpal,nc4to8("SAIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(ssavpal,nc4to8("SSAV"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sfirpal,nc4to8("SFIR"),nuan,nlon,nlat,ib2n_sulf)

        if (phys_options%prognostic_ch4==1) then
          call getagbx(csffpak,nc4to8("CSFF"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cstkpak,nc4to8("CSTK"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cshipak,nc4to8("CSHI"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cabbpak,nc4to8("CABB"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cairpak,nc4to8("CAIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csavpak,nc4to8("CSAV"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cfirpak,nc4to8("CFIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cterpak,nc4to8("CTER"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cothpak,nc4to8("COTH"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csuppak,nc4to8("CSUP"),nuan,nlon,nlat,ib2n_ch4)

          call getagbx(csffpal,nc4to8("CSFF"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cstkpal,nc4to8("CSTK"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cshipal,nc4to8("CSHI"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cabbpal,nc4to8("CABB"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cairpal,nc4to8("CAIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csavpal,nc4to8("CSAV"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cfirpal,nc4to8("CFIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cterpal,nc4to8("CTER"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cothpal,nc4to8("COTH"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csuppal,nc4to8("CSUP"),nuan,nlon,nlat,ib2n_ch4)
        endif

      else
        ! old sectors: have to stick with the old order or file won't read properly 
        call getagbx(sairpak,nc4to8("SAIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(ssfcpak,nc4to8("SSFC"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sbiopak,nc4to8("SBIO"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sshipak,nc4to8("SSHP"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sstkpak,nc4to8("SSTK"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sfirpak,nc4to8("SFIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(bairpak,nc4to8("BAIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bsfcpak,nc4to8("BSFC"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bbiopak,nc4to8("BBIO"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bshipak,nc4to8("BSHP"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bstkpak,nc4to8("BSTK"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bfirpak,nc4to8("BFIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(oairpak,nc4to8("OAIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(osfcpak,nc4to8("OSFC"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(obiopak,nc4to8("OBIO"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oshipak,nc4to8("OSHP"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ostkpak,nc4to8("OSTK"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ofirpak,nc4to8("OFIR"),nuan,nlon,nlat,ib2n_oc)
        !
        call getagbx(sairpal,nc4to8("SAIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(ssfcpal,nc4to8("SSFC"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sbiopal,nc4to8("SBIO"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sshipal,nc4to8("SSHP"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sstkpal,nc4to8("SSTK"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sfirpal,nc4to8("SFIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(bairpal,nc4to8("BAIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bsfcpal,nc4to8("BSFC"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bbiopal,nc4to8("BBIO"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bshipal,nc4to8("BSHP"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bstkpal,nc4to8("BSTK"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bfirpal,nc4to8("BFIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(oairpal,nc4to8("OAIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(osfcpal,nc4to8("OSFC"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(obiopal,nc4to8("OBIO"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oshipal,nc4to8("OSHP"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ostkpal,nc4to8("OSTK"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ofirpal,nc4to8("OFIR"),nuan,nlon,nlat,ib2n_oc)

        if (phys_options%prognostic_ch4==1) then
          call getagbx(cairpak,nc4to8("CAIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cshipak,nc4to8("CSHP"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csfcpak,nc4to8("CSFC"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cstkpak,nc4to8("CSTK"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cfirpak,nc4to8("CFIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cbiopak,nc4to8("CBIO"),nuan,nlon,nlat,ib2n_ch4)

          call getagbx(cairpal,nc4to8("CAIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cshipal,nc4to8("CSHP"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csfcpal,nc4to8("CSFC"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cstkpal,nc4to8("CSTK"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cfirpal,nc4to8("CFIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cbiopal,nc4to8("CBIO"),nuan,nlon,nlat,ib2n_ch4)
        endif
      end if 

    end if  ! end case incd==0, kount==0
  
  else  ! incd != 0
    !
    !       * the model is moving.
    !
    if (kount == 0) then
      !
      !         * start-up time. get fields for previous and target mid-month days.
      !
      if (phys_options%switch_new_lltrans) then
        ! new sectors: can put in the desired [B,O,S] order
        rewind nuan
        call getagbx(bsffpak,nc4to8("BSFF"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(bstkpak,nc4to8("BSTK"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(bshipak,nc4to8("BSHI"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(babbpak,nc4to8("BABB"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(bairpak,nc4to8("BAIR"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(bsavpak,nc4to8("BSAV"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(bfirpak,nc4to8("BFIR"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(osffpak,nc4to8("OSFF"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(ostkpak,nc4to8("OSTK"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(oshipak,nc4to8("OSHI"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(oabbpak,nc4to8("OABB"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(oairpak,nc4to8("OAIR"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(osavpak,nc4to8("OSAV"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(ofirpak,nc4to8("OFIR"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(ssffpak,nc4to8("SSFF"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(sstkpak,nc4to8("SSTK"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(sshipak,nc4to8("SSHI"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(sabbpak,nc4to8("SABB"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(sairpak,nc4to8("SAIR"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(ssavpak,nc4to8("SSAV"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(sfirpak,nc4to8("SFIR"),nuan,nlon,nlat,ib2p_sulf)
        !
        rewind nuan
        call getagbx(bsffpal,nc4to8("BSFF"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bstkpal,nc4to8("BSTK"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bshipal,nc4to8("BSHI"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(babbpal,nc4to8("BABB"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bairpal,nc4to8("BAIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bsavpal,nc4to8("BSAV"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bfirpal,nc4to8("BFIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(osffpal,nc4to8("OSFF"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ostkpal,nc4to8("OSTK"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oshipal,nc4to8("OSHI"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oabbpal,nc4to8("OABB"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oairpal,nc4to8("OAIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(osavpal,nc4to8("OSAV"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ofirpal,nc4to8("OFIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ssffpal,nc4to8("SSFF"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sstkpal,nc4to8("SSTK"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sshipal,nc4to8("SSHI"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sabbpal,nc4to8("SABB"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sairpal,nc4to8("SAIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(ssavpal,nc4to8("SSAV"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sfirpal,nc4to8("SFIR"),nuan,nlon,nlat,ib2n_sulf)
        !
        if (phys_options%prognostic_ch4==1) then
          call getagbx(csffpak,nc4to8("CSFF"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cstkpak,nc4to8("CSTK"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cshipak,nc4to8("CSHI"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cabbpak,nc4to8("CABB"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cairpak,nc4to8("CAIR"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(csavpak,nc4to8("CSAV"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cfirpak,nc4to8("CFIR"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cterpak,nc4to8("CTER"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cothpak,nc4to8("COTH"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(csuppak,nc4to8("CSUP"),nuan,nlon,nlat,ib2p_ch4)

          call getagbx(csffpal,nc4to8("CSFF"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cstkpal,nc4to8("CSTK"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cshipal,nc4to8("CSHI"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cabbpal,nc4to8("CABB"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cairpal,nc4to8("CAIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csavpal,nc4to8("CSAV"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cfirpal,nc4to8("CFIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cterpal,nc4to8("CTER"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cothpal,nc4to8("COTH"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csuppal,nc4to8("CSUP"),nuan,nlon,nlat,ib2n_ch4)
        endif
      else 
        ! old sectors: need to use original order or file won't read properly
        rewind nuan
        call getagbx(sairpak,nc4to8("SAIR"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(ssfcpak,nc4to8("SSFC"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(sbiopak,nc4to8("SBIO"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(sshipak,nc4to8("SSHP"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(sstkpak,nc4to8("SSTK"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(sfirpak,nc4to8("SFIR"),nuan,nlon,nlat,ib2p_sulf)
        call getagbx(bairpak,nc4to8("BAIR"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(bsfcpak,nc4to8("BSFC"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(bbiopak,nc4to8("BBIO"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(bshipak,nc4to8("BSHP"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(bstkpak,nc4to8("BSTK"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(bfirpak,nc4to8("BFIR"),nuan,nlon,nlat,ib2p_bc)
        call getagbx(oairpak,nc4to8("OAIR"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(osfcpak,nc4to8("OSFC"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(obiopak,nc4to8("OBIO"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(oshipak,nc4to8("OSHP"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(ostkpak,nc4to8("OSTK"),nuan,nlon,nlat,ib2p_oc)
        call getagbx(ofirpak,nc4to8("OFIR"),nuan,nlon,nlat,ib2p_oc)
        !
        rewind nuan 
        call getagbx(sairpal,nc4to8("SAIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(ssfcpal,nc4to8("SSFC"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sbiopal,nc4to8("SBIO"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sshipal,nc4to8("SSHP"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sstkpal,nc4to8("SSTK"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sfirpal,nc4to8("SFIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(bairpal,nc4to8("BAIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bsfcpal,nc4to8("BSFC"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bbiopal,nc4to8("BBIO"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bshipal,nc4to8("BSHP"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bstkpal,nc4to8("BSTK"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bfirpal,nc4to8("BFIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(oairpal,nc4to8("OAIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(osfcpal,nc4to8("OSFC"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(obiopal,nc4to8("OBIO"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oshipal,nc4to8("OSHP"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ostkpal,nc4to8("OSTK"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ofirpal,nc4to8("OFIR"),nuan,nlon,nlat,ib2n_oc)
        !
        if (phys_options%prognostic_ch4==1) then
          rewind nuan
          call getagbx(cairpak,nc4to8("CAIR"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cshipak,nc4to8("CSHP"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(csfcpak,nc4to8("CSFC"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cstkpak,nc4to8("CSTK"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cfirpak,nc4to8("CFIR"),nuan,nlon,nlat,ib2p_ch4)
          call getagbx(cbiopak,nc4to8("CBIO"),nuan,nlon,nlat,ib2p_ch4)

          rewind nuan
          call getagbx(cairpal,nc4to8("CAIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cshipal,nc4to8("CSHP"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csfcpal,nc4to8("CSFC"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cstkpal,nc4to8("CSTK"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cfirpal,nc4to8("CFIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cbiopal,nc4to8("CBIO"),nuan,nlon,nlat,ib2n_ch4)
        endif
      end if
      
      !
      !--- interpolate to current day
      day1 = real(mm_doy(mon_prev))
      day2 = real(iday)
      day3 = real(mm_doy(mon_next))
      if (day2 < day1) day2 = day2 + 365.
      if (day3 < day2) day3 = day3 + 365.
      w1 = (day2 - day1)/(day3 - day1)
      w2 = (day3 - day2)/(day3 - day1)
      if (mynode == 0) then
        write(6, * ) &
         'GETTEMI2: Interpolating at ',curr_year,' day',iday, &
         ' between ',year_prev,' day',mm_doy(mon_prev), &
         ' and ',year_next,' day',mm_doy(mon_next), &
         ' using weights ',w1,w2
      end if
      !
      ijpakx = (nlon - 1) * ilat
      do i = 1,ijpakx
        !  sectors used in both old and new lltrans: 
        bairpak(i) = w1 * bairpal(i) + w2 * bairpak(i)
        bshipak(i) = w1 * bshipal(i) + w2 * bshipak(i)
        bstkpak(i) = w1 * bstkpal(i) + w2 * bstkpak(i)
        bfirpak(i) = w1 * bfirpal(i) + w2 * bfirpak(i)
        oairpak(i) = w1 * oairpal(i) + w2 * oairpak(i)
        oshipak(i) = w1 * oshipal(i) + w2 * oshipak(i)
        ostkpak(i) = w1 * ostkpal(i) + w2 * ostkpak(i)
        ofirpak(i) = w1 * ofirpal(i) + w2 * ofirpak(i)
        sairpak(i) = w1 * sairpal(i) + w2 * sairpak(i)
        sshipak(i) = w1 * sshipal(i) + w2 * sshipak(i)
        sstkpak(i) = w1 * sstkpal(i) + w2 * sstkpak(i)
        sfirpak(i) = w1 * sfirpal(i) + w2 * sfirpak(i)
        if ( phys_options%prognostic_ch4==1 ) then
          cairpak(i) = w1 * cairpal(i) + w2 * cairpak(i)
          cshipak(i) = w1 * cshipal(i) + w2  *cshipak(i)
          cstkpak(i) = w1 * cstkpal(i) + w2 * cstkpak(i)
          cfirpak(i) = w1 * cfirpal(i) + w2 * cfirpak(i)
        end if
        !  new lltrans sectors: 
        if (phys_options%switch_new_lltrans) then      
          bsffpak(i) = w1 * bsffpal(i) + w2 * bsffpak(i)
          babbpak(i) = w1 * babbpal(i) + w2 * babbpak(i)
          bsavpak(i) = w1 * bsavpal(i) + w2 * bsavpak(i)
          osffpak(i) = w1 * osffpal(i) + w2 * osffpak(i)
          oabbpak(i) = w1 * oabbpal(i) + w2 * oabbpak(i)
          osavpak(i) = w1 * osavpal(i) + w2 * osavpak(i)
          ssffpak(i) = w1 * ssffpal(i) + w2 * ssffpak(i)
          sabbpak(i) = w1 * sabbpal(i) + w2 * sabbpak(i)
          ssavpak(i) = w1 * ssavpal(i) + w2 * ssavpak(i)
          if ( phys_options%prognostic_ch4==1 ) then
            csffpak(i) = w1 * csffpal(i) + w2 * csffpak(i)
            cabbpak(i) = w1 * cabbpal(i) + w2 * cabbpak(i)
            csavpak(i) = w1 * csavpal(i) + w2 * csavpak(i)
            cterpak(i) = w1 * cterpal(i) + w2 * cterpak(i)
            cothpak(i) = w1 * cothpal(i) + w2 * cothpak(i)
            csuppak(i) = w1 * csuppal(i) + w2 * csuppak(i)
          end if
        !  old lltrans sectors:
        else 
          bsfcpak(i) = w1 * bsfcpal(i) + w2 * bsfcpak(i)
          bbiopak(i) = w1 * bbiopal(i) + w2 * bbiopak(i)
          osfcpak(i) = w1 * osfcpal(i) + w2 * osfcpak(i)
          obiopak(i) = w1 * obiopal(i) + w2 * obiopak(i)
          ssfcpak(i) = w1 * ssfcpal(i) + w2 * ssfcpak(i)
          sbiopak(i) = w1 * sbiopal(i) + w2 * sbiopak(i)
          if ( phys_options%prognostic_ch4==1 ) then
            csfcpak(i) = w1 * csfcpal(i) + w2 * csfcpak(i)
            cbiopak(i) = w1 * cbiopal(i) + w2 * cbiopak(i)
          end if
        end if 
      end do
    else
      !
      !         * this is in the middle of a run.
      !      
      if (phys_options%switch_new_lltrans) then
        ! new sectors: can put in the desired [B,O,S] order
        rewind nuan
        call getagbx(bsffpal,nc4to8("BSFF"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bstkpal,nc4to8("BSTK"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bshipal,nc4to8("BSHI"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(babbpal,nc4to8("BABB"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bairpal,nc4to8("BAIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bsavpal,nc4to8("BSAV"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bfirpal,nc4to8("BFIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(osffpal,nc4to8("OSFF"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ostkpal,nc4to8("OSTK"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oshipal,nc4to8("OSHI"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oabbpal,nc4to8("OABB"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oairpal,nc4to8("OAIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(osavpal,nc4to8("OSAV"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ofirpal,nc4to8("OFIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ssffpal,nc4to8("SSFF"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sstkpal,nc4to8("SSTK"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sshipal,nc4to8("SSHI"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sabbpal,nc4to8("SABB"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sairpal,nc4to8("SAIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(ssavpal,nc4to8("SSAV"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sfirpal,nc4to8("SFIR"),nuan,nlon,nlat,ib2n_sulf)
        if (phys_options%prognostic_ch4==1) then
          rewind nuan
          call getagbx(csffpal,nc4to8("CSFF"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cstkpal,nc4to8("CSTK"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cshipal,nc4to8("CSHI"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cabbpal,nc4to8("CABB"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cairpal,nc4to8("CAIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csavpal,nc4to8("CSAV"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cfirpal,nc4to8("CFIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cterpal,nc4to8("CTER"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cothpal,nc4to8("COTH"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csuppal,nc4to8("CSUP"),nuan,nlon,nlat,ib2n_ch4)
        endif
      else 
        ! old sectors: need to use original order or file won't read properly
        rewind nuan
        call getagbx(sairpal,nc4to8("SAIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(ssfcpal,nc4to8("SSFC"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sbiopal,nc4to8("SBIO"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sshipal,nc4to8("SSHP"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sstkpal,nc4to8("SSTK"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(sfirpal,nc4to8("SFIR"),nuan,nlon,nlat,ib2n_sulf)
        call getagbx(bairpal,nc4to8("BAIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bsfcpal,nc4to8("BSFC"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bbiopal,nc4to8("BBIO"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bshipal,nc4to8("BSHP"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bstkpal,nc4to8("BSTK"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(bfirpal,nc4to8("BFIR"),nuan,nlon,nlat,ib2n_bc)
        call getagbx(oairpal,nc4to8("OAIR"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(osfcpal,nc4to8("OSFC"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(obiopal,nc4to8("OBIO"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(oshipal,nc4to8("OSHP"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ostkpal,nc4to8("OSTK"),nuan,nlon,nlat,ib2n_oc)
        call getagbx(ofirpal,nc4to8("OFIR"),nuan,nlon,nlat,ib2n_oc)
        if (phys_options%prognostic_ch4==1) then
          call getagbx(cairpal,nc4to8("CAIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cshipal,nc4to8("CSHP"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(csfcpal,nc4to8("CSFC"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cstkpal,nc4to8("CSTK"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cfirpal,nc4to8("CFIR"),nuan,nlon,nlat,ib2n_ch4)
          call getagbx(cbiopal,nc4to8("CBIO"),nuan,nlon,nlat,ib2n_ch4)
        endif
      end if
    end if
  end if
       
  return
end subroutine gettemi2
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
