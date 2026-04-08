!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine restart_classic(in, lu, lev, ibuf, kount, khem)
  !
  !     * Jun 30/2022 - E.Chan  - New routine based on restart_ctem
  !     *                       - Note that lctem (defined in hydlabt) is
  !     *                         still dimensioned ictemp1, and lctem2 
  !     *                         (defined locally with size ictemp2) is 
  !     *                         used for those variables that need it.
  !     *                       - Once CLASS/CTEM is no longer supported, then
  !     *                         lctem (dimensioned ictemp2) can be used
  !     *                         for both cases.
  !     ==================================================================
  !     * read/write ts file
  !     ==================================================================

  !     * read or write re-start CLASSIC file for the gcm.
  !     * in = +1, read-in
  !     * in = -1, write-out
  !
  use psizes_19
  use compak
  use io_labels,      only : lct, lctem, lctemg
  use agcm_types_mod, only : phys_options
  use classicParams,  only : c_switch
  !
  implicit none
  integer, intent(in) :: in
  integer, intent(in) :: lu
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: khem
  !
  !     * input/output work arrays (must be contiguous).
  !
  integer, intent(inout), dimension(8) :: ibuf !< Variable description\f$[units]\f$

  integer :: itime
  integer :: kk
  integer :: l
  integer :: klen
  integer :: nc4to8
  integer :: ntlc
  integer :: ntlc1
  integer :: ntlc2
  integer :: ntlcg
  integer :: lctem2(ntld*ictemp2)

  integer, dimension(8) :: jbuf !<
  logical :: ok !<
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

  ! Initialize variables.

  ntlc=ntld*ictem
  ntlc1=ntld*ictemp1

  ntlc2=ntld*ictemp2
  lctem2= [ (l,l=1,ictemp2) ]

  ntlcg=ntld*ictemp2*ignd

  !-----------------------------------------------------------------------------------
  if (in==+1) then

    ! Skip first superlabel, if it exists.
     
    call fbuffin (lu,jbuf,-8,kk,klen)
    if (kk>=0) then
      print *, '0Problem reading CLASSIC restart file.'
      call xit('RESTART_CLASSIC',-10)
    end if
    if (jbuf(1) /= nc4to8("LABL")) rewind(lu)

    ! Get the timestamp by reading IBUF of the first data record.

    call fbuffin (-lu,jbuf,-8,kk,klen)
    if (kk>=0) then
      print *, '0BAD RESTART ORDER FOR FIELD: ',jbuf(3)
      call xit('RESTART_CLASSIC',-50)
    end if
    itime=jbuf(2)
    backspace(lu)

    !         *************************************************************
    !         * Read the packed CLASSIC fields ****************************
    !         *************************************************************

    call setlab(ibuf,nc4to8("GRID"),itime,-1,-1,lonsl+1,nlat,khem,0)

    ibuf(3) = nc4to8("ACVT")
    call rpkphs4(lu,maxAnnualActLyrpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("ARCG")
    call rpkphs4(lu,cfluxcgpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("ARCS")
    call rpkphs4(lu,cfluxcspat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("BNFA")
    call rpkphs4(lu,bnf_antpat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("BNFN")
    call rpkphs4(lu,bnf_natpat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CBLF")
    call rpkphs4(lu,bleafcpat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CCG1")
    call rpkphs4(lu,co2cg1pat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CCG2")
    call rpkphs4(lu,co2cg2pat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CCS1")
    call rpkphs4(lu,co2cs1pat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CCS2")
    call rpkphs4(lu,co2cs2pat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CGLN")
    call rpkphs4(lu,gleafmas_nspat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CGLS")
    call rpkphs4(lu,gleafmas_spat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CLTM")
    call rpkphs4(lu,litrmsmosspat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("CLTR")
    call rpkphs4(lu,litrmasspat, ntlcg,ibuf,lonsl,nlat,ilat,lev,lctemg)

    ibuf(3) = nc4to8("CMOS")
    call rpkphs4(lu,Cmossmaspat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("CPET")
    call rpkphs4(lu,peatSoilCpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("CRTN")
    call rpkphs4(lu,rootmass_nspat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CRTS")
    call rpkphs4(lu,rootmass_spat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CSOC")
    call rpkphs4(lu,soilcmaspat, ntlcg,ibuf,lonsl,nlat,ilat,lev,lctemg)

    ibuf(3) = nc4to8("CSTN")
    call rpkphs4(lu,stemmass_nspat,  ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("CSTS")
    call rpkphs4(lu,stemmass_spat,  ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("DMOS")
    call rpkphs4(lu,dmosspat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("FCOL")
    call rpkphs4(lu,fcolpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("HCL1")
    call rpkphs4(lu,colddays_harvestpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("HCL2")
    call rpkphs4(lu,colddays_leaffallpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("HCRT")
    call rpkphs4(lu,lastrpat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HCST")
    call rpkphs4(lu,lastspat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HFLN")
    call rpkphs4(lu,flhrloss_nspat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HFLS")
    call rpkphs4(lu,flhrloss_spat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HGEF")
    call rpkphs4(lu,growtpat,  ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HLAI")
    call rpkphs4(lu,thisylpat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HLMG")
    call rpkphs4(lu,lygleafmasmaxpat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HLMR")
    call rpkphs4(lu,lyrootmassmaxpat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HLMS")
    call rpkphs4(lu,lystemmassmaxpat, ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HLST")
    call rpkphs4(lu,leafspat,  ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HPAD")
    call rpkphs4(lu,posphpat,  ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HRHL")
    call rpkphs4(lu,roothpat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("HSHL")
    call rpkphs4(lu,stemhpat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("IPET")
    call rpkphs4(lu,ipeatlandpat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("NBLF")
    call rpkphs4(lu,nbleafmaspat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("NGLN")
    call rpkphs4(lu,ngleafmas_nspat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("NGLS")
    call rpkphs4(lu,ngleafmas_spat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("NLTR")
    call rpkphs4(lu,nlitrmasspat,ntlc2,ibuf,lonsl,nlat,ilat,lev,lctem2)

    ibuf(3) = nc4to8("NNH4")
    call rpkphs4(lu,nh4_masspat,ntlc1,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("NNO3")
    call rpkphs4(lu,no3_masspat,ntlc1,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("NRTN")
    call rpkphs4(lu,nrootmass_nspat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("NRTS")
    call rpkphs4(lu,nrootmass_spat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("NSOC")
    call rpkphs4(lu,soilnmaspat,ntlc2,ibuf,lonsl,nlat,ilat,lev,lctem2)

    ibuf(3) = nc4to8("NSTN")
    call rpkphs4(lu,nstemmass_nspat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("NSTS")
    call rpkphs4(lu,nstemmass_spat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("TBLF")
    call rpkphs4(lu,tracerBLeafMasspat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("TGLF")
    call rpkphs4(lu,tracerGLeafMasspat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("TLTR")
    call rpkphs4(lu,tracerLitrMasspat, ntlcg,ibuf,lonsl,nlat,ilat,lev,lctemg)

    ibuf(3) = nc4to8("TMLT")
    call rpkphs4(lu,tracerMossLitrMasspat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("TMOS")
    call rpkphs4(lu,tracerMossCMasspat,ntld,ibuf,lonsl,nlat,ilat,lev,lct)

    ibuf(3) = nc4to8("TRTM")
    call rpkphs4(lu,tracerRootMasspat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    ibuf(3) = nc4to8("TSOC")
    call rpkphs4(lu,tracerSoilCMasspat, ntlcg,ibuf,lonsl,nlat,ilat,lev,lctemg)

    ibuf(3) = nc4to8("TSTM")
    call rpkphs4(lu,tracerStemMasspat,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)

    if (c_switch%Ncycle_on) then
        ! Check if REDC is in the restart file:
       call fbuffin (-lu,jbuf,-8,kk,klen)
       backspace(lu)
       if (jbuf(3) /= nc4to8("REDC")) then
          ! REDC is not in the restart file, so set to zero initially.
          write(6,*) "restart does not include N-cycle field redcoeff_vcmaxpak. Setting it to zero."
          redcoeff_vcmaxpak = 0.
       else
          ibuf(3) = nc4to8("REDC")
          call rpkphs4(lu,redcoeff_vcmaxpak,ntlc,ibuf,lonsl,nlat,ilat,lev,lctem)
       end if
    end if

    if (c_switch%PFTCompetition) then
        ! Check if ADFC is in the restart file:
       call fbuffin (-lu,jbuf,-8,kk,klen)
       backspace(lu)
       if (jbuf(3) /= nc4to8("ADFC")) then
          ! ADFC as a representation of the PFTCompetition option is not in the restart file,
          ! so set to zero initially.
          write(6,*) 'restart does not include PFTCompetition fields. Setting it to zero.'
          anndefctpak = 0.
          annpcppak = 0.
          ariditypak = 0.
          annsrplspak = 0.0
          defctmonpak = 0.0
          dry_season_lengthpak = 0.0
          gdd5pak = 0.0
          srplsmonpak = 0.0
          tcoldmpak = 0.0
          twarmmpak = 0.0
       else
          ibuf(3) = nc4to8("ADFC")
          call rpkphs4(lu,anndefctpak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("APCP")
          call rpkphs4(lu,annpcppak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("ARID")
          call rpkphs4(lu,ariditypak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("ASRP")
          call rpkphs4(lu,annsrplspak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("DEFM")
          call rpkphs4(lu,defctmonpak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("DSNL")
          call rpkphs4(lu,dry_season_lengthpak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("GDD5")
          call rpkphs4(lu,gdd5pak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("SRPM")
          call rpkphs4(lu,srplsmonpak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("TCLD")
          call rpkphs4(lu,tcoldmpak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("TWRM")
          call rpkphs4(lu,twarmmpak,1,ibuf,lonsl,nlat,ilat,lev,lct)
       end if
    end if

    if (phys_options%ctem_fire) then
        ! Check if EMBC is in the restart file:
       call fbuffin (-lu,jbuf,-8,kk,klen)
       backspace(lu)
       if (jbuf(3)/=nc4to8("EMBC")) then
          ! EMBC is not in the restart file, so set to zero initially.
          write(6,*) 'restart does not include EMBC/EMOC/EMS2. Setting it to zero.'
          embcpak = 0.  ! set EMBC to zero if not in restart file
          emocpak = 0.  ! set EMOC to zero if not in restart file
          emso2pak = 0. ! set EMS2 to zero if not in restart file
       else
          ibuf(3) = nc4to8("EMBC")
          call rpkphs4(lu,embcpak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("EMOC")
          call rpkphs4(lu,emocpak,1,ibuf,lonsl,nlat,ilat,lev,lct)

          ibuf(3) = nc4to8("EMS2")
          call rpkphs4(lu,emso2pak,1,ibuf,lonsl,nlat,ilat,lev,lct)
       end if
    end if

    if (phys_options%cffeps_plume) then
      ! FIEN might not be in the restart. Set to zero if not present, but read in if present.
      call fbuffin (-lu,jbuf,-8,kk,klen)
      backspace (lu)
      if (jbuf(3)/=nc4to8("FIEN")) then
        write(6,*) 'Fire energy not in restart.'
        write(6,*) 'Setting to zero.'
        fienpak = 0.0
        fabpak = 0.0
      else  
        ibuf(3) = nc4to8("FIEN")
        call rpkphs4(lu,fienpak,1,ibuf,lonsl,nlat,ilat,lev,lct)
        ibuf(3) = nc4to8(" FAB")
        call rpkphs4(lu,fabpak,1,ibuf,lonsl,nlat,ilat,lev,lct)
      end if
    end if

    close(lu)

  !----------------------------------------------------------------------
  else if (in==-1) then

    open(lu,file='NEWTS',form='UNFORMATTED')
    rewind lu

    !         *************************************************************
    !         * Write the packed CLASSIC fields ***************************
    !         *************************************************************

    call setlab(ibuf,nc4to8("GRID"),kount,-1,-1,lonsl+1,nlat,khem,0)
    
    ibuf(3) = nc4to8("ACVT")
    call wpkphs4(lu,maxAnnualActLyrpat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("ARCG")
    call wpkphs4(lu,cfluxcgpat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("ARCS")
    call wpkphs4(lu,cfluxcspat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("BNFA")
    call wpkphs4(lu,bnf_antpat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("BNFN")
    call wpkphs4(lu,bnf_natpat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CBLF")
    call wpkphs4(lu,bleafcpat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CCG1")
    call wpkphs4(lu,co2cg1pat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CCG2")
    call wpkphs4(lu,co2cg2pat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CCS1")
    call wpkphs4(lu,co2cs1pat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CCS2")
    call wpkphs4(lu,co2cs2pat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CGLN")
    call wpkphs4(lu,gleafmas_nspat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CGLS")
    call wpkphs4(lu,gleafmas_spat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CLTM")
    call wpkphs4(lu,litrmsmosspat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("CLTR")
    call wpkphs4(lu,litrmasspat, ntlcg,ibuf,lonsl,nlat,ilat,ilev,lev,lctemg)

    ibuf(3) = nc4to8("CMOS")
    call wpkphs4(lu,Cmossmaspat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("CPET")
    call wpkphs4(lu,peatSoilCpat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("CRTN")
    call wpkphs4(lu,rootmass_nspat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CRTS")
    call wpkphs4(lu,rootmass_spat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CSOC")
    call wpkphs4(lu,soilcmaspat, ntlcg,ibuf,lonsl,nlat,ilat,ilev,lev,lctemg)

    ibuf(3) = nc4to8("CSTN")
    call wpkphs4(lu,stemmass_nspat,  ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("CSTS")
    call wpkphs4(lu,stemmass_spat,  ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("DMOS")
    call wpkphs4(lu,dmosspat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("FCOL")
    call wpkphs4(lu,fcolpat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("HCL1")
    call wpkphs4(lu,colddays_harvestpat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("HCL2")
    call wpkphs4(lu,colddays_leaffallpat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("HCRT")
    call wpkphs4(lu,lastrpat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HCST")
    call wpkphs4(lu,lastspat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HFLN")
    call wpkphs4(lu,flhrloss_nspat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HFLS")
    call wpkphs4(lu,flhrloss_spat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HGEF")
    call wpkphs4(lu,growtpat,  ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HLAI")
    call wpkphs4(lu,thisylpat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HLMG")
    call wpkphs4(lu,lygleafmasmaxpat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HLMR")
    call wpkphs4(lu,lyrootmassmaxpat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HLMS")
    call wpkphs4(lu,lystemmassmaxpat, ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HLST")
    call wpkphs4(lu,leafspat,  ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HPAD")
    call wpkphs4(lu,posphpat,  ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HRHL")
    call wpkphs4(lu,roothpat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("HSHL")
    call wpkphs4(lu,stemhpat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("IPET")
    call wpkphs4(lu,ipeatlandpat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("NBLF")
    call wpkphs4(lu,nbleafmaspat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("NGLN")
    call wpkphs4(lu,ngleafmas_nspat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("NGLS")
    call wpkphs4(lu,ngleafmas_spat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("NLTR")
    call wpkphs4(lu,nlitrmasspat,ntlc2,ibuf,lonsl,nlat,ilat,ilev,lev,lctem2)

    ibuf(3) = nc4to8("NNH4")
    call wpkphs4(lu,nh4_masspat,ntlc1,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("NNO3")
    call wpkphs4(lu,no3_masspat,ntlc1,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("NRTN")
    call wpkphs4(lu,nrootmass_nspat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("NRTS")
    call wpkphs4(lu,nrootmass_spat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("NSOC")
    call wpkphs4(lu,soilnmaspat,ntlc2,ibuf,lonsl,nlat,ilat,ilev,lev,lctem2)

    ibuf(3) = nc4to8("NSTN")
    call wpkphs4(lu,nstemmass_nspat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("NSTS")
    call wpkphs4(lu,nstemmass_spat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("TBLF")
    call wpkphs4(lu,tracerBLeafMasspat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("TGLF")
    call wpkphs4(lu,tracerGLeafMasspat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("TLTR")
    call wpkphs4(lu,tracerLitrMasspat, ntlcg,ibuf,lonsl,nlat,ilat,ilev,lev,lctemg)

    ibuf(3) = nc4to8("TMLT")
    call wpkphs4(lu,tracerMossLitrMasspat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("TMOS")
    call wpkphs4(lu,tracerMossCMasspat,ntld,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

    ibuf(3) = nc4to8("TRTM")
    call wpkphs4(lu,tracerRootMasspat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    ibuf(3) = nc4to8("TSOC")
    call wpkphs4(lu,tracerSoilCMasspat, ntlcg,ibuf,lonsl,nlat,ilat,ilev,lev,lctemg)

    ibuf(3) = nc4to8("TSTM")
    call wpkphs4(lu,tracerStemMasspat,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)

    if (c_switch%Ncycle_on) then
       ibuf(3) = nc4to8("REDC")
       call wpkphs4(lu,redcoeff_vcmaxpak,ntlc,ibuf,lonsl,nlat,ilat,ilev,lev,lctem)
    end if

    if (c_switch%PFTCompetition) then
       ibuf(3) = nc4to8("ADFC")
       call wpkphs4(lu,anndefctpak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("APCP")
       call wpkphs4(lu,annpcppak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("ARID")
       call wpkphs4(lu,ariditypak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("ASRP")
       call wpkphs4(lu,annsrplspak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("DEFM")
       call wpkphs4(lu,defctmonpak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("DSNL")
       call wpkphs4(lu,dry_season_lengthpak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("GDD5")
       call wpkphs4(lu,gdd5pak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("SRPM")
       call wpkphs4(lu,srplsmonpak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("TCLD")
       call wpkphs4(lu,tcoldmpak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("TWRM")
       call wpkphs4(lu,twarmmpak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)
    end if

    if (phys_options%ctem_fire) then
       ibuf(3) = nc4to8("EMBC")
       call wpkphs4(lu,embcpak, 1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("EMOC")
       call wpkphs4(lu,emocpak, 1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)

       ibuf(3) = nc4to8("EMS2")
       call wpkphs4(lu,emso2pak, 1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)
    end if

    if (phys_options%cffeps_plume) then
      ibuf(3) = nc4to8("FIEN")
      call wpkphs4(lu,fienpak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)
      ibuf(3) = nc4to8(" FAB")
      call wpkphs4(lu,fabpak,1,ibuf,lonsl,nlat,ilat,ilev,lev,lct)
    end if
    
    close(lu)

  end if

  return
end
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

