!>\file
!>\brief brief description of the routine purpose.
!!
!! @author routine author name(s)
!
 subroutine canam_init(ps, p, c, t, es, phis, trac, tracna, itrac, inp, inm, &
                       psm, pm, cm, tm, esm, tracm, indxa, indxna, &
                       qsrcratl, xsrcratl, ntrspec, levspec, idiv, &
                       kount, ijpak, ijpakz, lon1, rhow, rlim, gll, mynode)
  use compak
  use io_labels,        only : ls, lh, lsrtotal, lc, lg, lct, lgt
  use comopen,          only : nugg, nuch, nusp
  use times_mod,        only : iday, mday, mdayt
  use phys_consts,      only : grav, tfrez
  use tracers_info_mod, only : itrinit, xsrcrat, xsrcrm1, xsrc0, xsrcm, xscl0, xsclm, &
                               qscl0, qsclm, qsrc0, qsrcm, qsrcrat, qsrcrm1
  use sdparm,           only : yna
  use tileinfo_mod,     only : iosic, iowat, iulak, irlic, irlwt
  use chem_params_mod,  only : nchdg, nvdep, nwflx
  use agcm_types_mod,   only : phys_options
  use agcm_types_mod,   only : phys_diag
  use agcm_config_mod,  only : agcm_options

  implicit none

  integer, intent(in)    :: inp
  integer, intent(in)    :: inm
  integer, intent(in)    :: ijpak
  integer, intent(in)    :: ijpakz
  integer, intent(in)    :: itrac
  integer, intent(in)    :: levspec
  integer, intent(in)    :: ntrspec
  integer, intent(in)    :: kount
  integer, intent(in)    :: lon1
  integer, intent(in)    :: mynode
  logical, intent(in)    :: idiv
  real,    intent(in)    :: rhow
  real,    intent(in)    :: rlim
  real,    dimension(ngll), intent(in) :: gll !< Variable description\f$[units]\f$

  complex, intent(inout), dimension(rl) :: p !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(rl) :: c !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(rl) :: t !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(rs) :: es !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la) :: ps !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la) :: phis !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(rl,ntraca) :: trac !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(rl) :: pm !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(rl) :: cm !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(rl) :: tm !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(rs) :: esm !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(la) :: psm !< Variable description\f$[units]\f$
  complex, intent(inout), dimension(rl,ntraca) :: tracm !< Variable description\f$[units]\f$
  !
  real, intent(out), dimension(ip0j * ilev * ntracn,2) :: tracna !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilev)        :: qsrcratl
  real, intent(out), dimension(ilev, ntrac) :: xsrcratl
  !
  integer, intent(in), dimension(ntraca) :: indxa !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntracn) :: indxna !< Variable description\f$[units]\f$

  integer :: i
  integer :: l
  integer :: m
  integer :: n
  integer :: ii
  integer :: ijpakx
  integer :: isf
  integer :: isg
  integer :: ntbs
  logical :: is_init

  real :: tzeroc, fveg, sandx, depthx, fwat
!
  is_init = .false.
  ! * Section 1. Input for initial start of the model, i.e. kount=0.
  ! *            Get grid physics from nugg and spectral fields from nusp.

  call getgg14(nugg,tgpat,thlqpat,thicpat, &
               sicnpak,sicpak,gtpak,snopak, &
               luinpak,luimpak,lrinpak,lrimpak, &
               envpak,gampak,psipak,alphpak,deltpak,sigxpak, &
               phispak, &
               sandpat,claypat,orgmpat,dpthpat,drnpat,socipat, &
               fcanpat,alvcpat,alicpat,lnz0pat, &
               lamxpat,lamnpat,cmaspat,rootpat, &
               hlakpak,llakpak,blakpak, &
               flkupak,flkrpak,gicnpak,flndpak, &
               lc,lg,lct,lgt,ican,icanp1,ignd,ntld,ijpak, &
               lon1,nlat,iday,gll)
  !
  call getnae (nuch,escvpak,ehcvpak,esevpak,ehevpak, &
               ijpak,lon1,nlat,gll)
  call getdue (nuch,spotpak,st01pak,st02pak, &
               st03pak,st04pak,st06pak,st13pak, &
               st14pak,st15pak,st16pak,st17pak, &
               ijpak,lon1,nlat,gll)

  call getspex (nusp,phis,ps, t ,p,c,es,la,lm,ilev,levspec, &
                ls,lh,idiv,latotal,lmtotal,lsrtotal)
  !
  ! * Initialize tracer fields about to be read.
  ! * Then read from start file if not using surface input.
  !
  trac = 0.0
  tracna = 0.0
  if (itrinit /= 0) then
    if (ntraca > 0)  then
      call getrac4 (nusp,trac,la,lm,ilev,lh,itrac,ntrac,ntraca, &
                    indxa,latotal,lmtotal,lsrtotal)
    end if
    !
    if (ntracn > 0) then
      call getracna3 (nusp,tracna,ilev,lh,itrac,ntrac,ntracn, &
                      indxna,ip0j,lon1,nlat,gll)
    end if
  end if
  !
  if (ntracn > 0) then
    !
    ! * Copy inp time  level into inm time level
    !
    tracna(:, inm) = tracna(:, inp)
  end if

  qsrcrat = 1.
  qsrcrm1 = 1.
  qsrcm   = 1.
  qsrc0   = 1.
  qscl0   = 1.
  qsclm   = 1.
  do l = 1,ilev
    qsrcratl(l) = 0.
  end do
  !
  do n = 1,ntrac
    xsrcrat(n) = 1.
    xsrcrm1(n) = 1.
    xsrc0  (n) = 1.
    xsrcm  (n) = 1.
    xscl0  (n) = 1.
    xsclm  (n) = 1.
    do l = 1,ilev
      xsrcratl(l,n) = 0.
    end do
  end do
  !
  ! * Initialize grid fields.
  !

  !
  ! * Read specified chemistry forcing from a file at start of run.
  !
  call read_chem_forcings(kount, .false., .false., ijpak, ijpakz, lon1, gll, mynode)
  !
  ! * Initialize t-1 spectral fields.
  !
  call ccopy (la*ilev,  p ,1,  pm  ,1)
  call ccopy (la*ilev,  c ,1,  cm  ,1)
  call ccopy (la*ilev,  t ,1,  tm  ,1)
  call ccopy (la*levs, es ,1, esm  ,1)
  call ccopy (la     , ps ,1, psm  ,1)
  call ccopy (la*ilev*ntrspec,trac,1,tracm,1)
  !
!
!   * Initialize selected fields.
!
  tzeroc = 273.16
!----------------------------------------------------------------------
!   * reset farepat if running with fractional glaciers
!   * and re-define ground properties to those of glaciers
!   * for this tile.
!   * note that one just has to redefine the sand for
!   * the first layer; there is code below to re-define
!   * the other layers, and tg/thlq/thic, based on this.
! ****************************************************************
!   * note !! ! For now, the code below will only work when
!   *         running with "general" and "land glacier" tiles,
!   *         ie ntld=2. to generalize requires more thought
!   *         and possibly changes to initialization.
!*****************************************************************
!
!--------------------------------------------------------------
!     * define fractional area arrays.
!
!     * note that this overrides what is currently in program
!     * initg14 and that should be removed when this works
!     * (and this comment !). also to be removed are the
!     * reading of "FARE" and "MASK" in getgg14.
!
!     * important !! !! THE USER MUST HAND-CODE CHANGES HERE
!     *               when tiling changes !! !
!
  ijpakx = lonsl * ilat
  do n = 1,ntld
    farepat(1:ijpakx,n) = flndpak(1:ijpakx)
  end do
!
  if (ntlk > 0) then
     if (iulak > 0) then
        farepat(1:ijpakx, iulak) = flkupak(1:ijpakx)
     end if
     if (irlwt > 0) then
        farepat(1:ijpakx, irlwt) = (1. - lrinpak(1:ijpakx)) * flkrpak(1:ijpakx)
     end if
     if (irlic > 0) then
        farepat(1:ijpakx, irlic) = lrinpak(1:ijpakx) * flkrpak(1:ijpakx)
     end if
     if ((iulak + irlwt + irlic) <= 0) then
        call xit('INIT12', - 4)
     end if
  !
     ldmxpak = 0.
     lzicpak = 0.
     do i = 1,lonsl * ilat
        if (flkupak(i) /= 0.) lzicpak(i) = luimpak(i) / 913.
     end do
     if (phys_options%cslm) then
        delupak = 0.
        dtmppak = 0.
        expwpak = 0.
        gredpak = 0.
        nlklpak = 0.
        rhompak = 0.
        t0lkpak = 0.
        tslkpak = 0.
        tkelpak = 0.
        do l = 1,nlklm
          tlakpak(:,l) = 0.
        end do
        !
        do i = 1,lonsl * ilat
          if (flkupak(i) /= 0.) then
             nlklpak(i) = real(nint(hlakpak(i)/0.50))    ! delzlk=0.5
             delupak(i) = 0.
             t0lkpak(i) = max(gtpak(i), 277.16)
             tslkpak(i) = max(gtpak(i), 277.16)
             tkelpak(i) = 1.0e-12                ! tkemin=1.0e-12
             ldmxpak(i) = 0.5 * nint(nlklpak(i)) - 1
             dtmppak(i) = 0.
!
!            * initial mixed layer temp (celsius), density, expansivity,
!            * and reduced gravity
!
             rhompak(i) = 999.975 * &
                   (1. - 8.2545e-6 * ((t0lkpak(i) - tfrez) - 3.9816) * &
                   ((t0lkpak(i) - tfrez) - 3.9816))
             expwpak(i) = - 1.0 * ( - 2. * 999.975 * 8.2545e-6 * &
                   ((t0lkpak(i) - tfrez) - 3.9816))/rhompak(i)
             gredpak(i) = grav * abs(rhow - rhompak(i))/rhow
          end if
        end do
!
!       * abort conditions for cslm.
!
        do i = 1,lonsl * ilat
          if (flkupak(i) > 0.) then
            if (nlklpak(i) > real(nlklm)) then
              print * , '0Bad NLAK value: I,NLKLPAK(I),NLKLM = ', &
                   i,nlklpak(i),nlklm
              call xit('GCM18', - 12)
            end if
!
            if (gredpak(i) <= 0.) then
              call xit('GCM18', - 14)
            end if
!
            do l = 1,nlklpak(i)
              tlakpak(i,l) = max(gtpak(i),277.16)
            end do
          end if
        end do
     end if
  end if ! ntlk>0
!
  if (iowat > 0) then
     farepat(1:ijpakx, iowat) = (1. - sicnpak(1:ijpakx)) * &
                           (1. - flndpak(1:ijpakx) - flkupak(1:ijpakx) - flkrpak(1:ijpakx))
  end if
  if (iosic > 0) then
     farepat(1:ijpakx, iosic) = sicnpak(1:ijpakx) * &
                           (1. - flndpak(1:ijpakx) - flkupak(1:ijpakx) - flkrpak(1:ijpakx))
  end if
  if ((iowat + iosic) <= 0) then
      call xit('INIT12', - 1)
  end if
  if (ntwt <= 1) then
    call xit('INIT12', - 2)
  end if
!--------------------------------------------------------------
!     * the following code can be used as a template in case
!     * running with glaciers as a tile. it might require
!     * further modifications.
!
!     if (ntld>1) then
!        if (ilgic > 0) then
!            farepat(:,ilgic)=gicnpak*flndpak
!            sandpat(:,ilgic,:)=-4.
!            fcanpat(:,ilgic,:)=0.
!            snopat (:,ilgic)=min(snopat(:,ilgic), 60.)
!         end if
!         if (ntld==2)                   then
!            farepat(:,ntld)=(1.-gicnpak)*flndpak
!         end if
!      else
!         CALL XIT('INIT12',-1)
!      end if
!-------------------------------------------------------------
!
  do i = 1, ijpakx
     if (sandpat(i, 1, 1) == -4 .and. snopak(i) > 60.0) &
        snopak(i) = 60.0
  end do
!
!     * zero out values of sno below 1.e-3.
!
  do i = 1, ijpakx
     if (snopak(i) > 1.e-3) then
        rhonpak (i)= 300.
        anpak(i) = 0.84
        fnpak(i) = 1.
        refpak(i) = 5.45256270447e-05
        bcsnpak(i) = 0.
     else
        snopak(i) = 0.
        rhonpak(i) = 0.
        anpak(i) = 0.
        fnpak(i) = 0.
        refpak(i) = 0.
        bcsnpak(i) = 0.
     end if
  end do
  emispak = 1.
  !
  tnpak(1:ijpakx) = min(gtpak(1:ijpakx), tzeroc)
  !
  do i = 1,lonsl * ilat
    !
    if (flndpak(i) > 0.) then
      if (gtpak(i) > tzeroc) then
        ttpat(i,:) = 1.
      else
        ttpat(i,:) = 0.
      end if
      tvpat(i,:) = gtpak(i)
    else
      ttpat(i,:) = 2.
      tvpat(i,:) = 0.
    end if
    !
    !        * ensure total vegetation cover is less than/equal to 1.
    !
    do m = 1,ntld
      fveg = 0.0
      do l = 1,icanp1
        fveg = fveg + fcanpat(i,m,l)
      end do
      if (fveg > 1.0) then
        do l = 1,icanp1
          fcanpat(i,m,l) = fcanpat(i,m,l)/fveg
        end do
      end if
    end do
    !
    !        * set liquid/frozen water contents for rock layers
    !        * and glaciers and set tg for glaciers.
    !
    do m = 1,ntld
      do l = 1,ignd
        sandx = sandpat(i,m,l)
        depthx = zbot(l) - delz(l) + rlim
        if (sandpat(i,m,1) == - 4.) then
          sandpat(i,m,l) = - 4.
          thlqpat(i,m,l) = 0.
          thicpat(i,m,l) = 1.
          tgpat(i,m,l) = min(tgpat(i,m,l),tzeroc)
        else if (sandx /= - 3. .and. dpthpat(i,m) < depthx) then
          sandpat(i,m,l) = - 3.
          thlqpat(i,m,l) = 0.
          thicpat(i,m,l) = 0.
        end if
      end do
    end do
  end do
  !
  !     * Initialization of grid-average (untiled) albedoes.
  !
  do i = 1, ijpakx
     if (sicnpak(i) >= 0.15 .or. snopak(i) > 0.) then
        salbpal(i,1) = 0.778
        salbpal(i,2) = 0.443
        salbpal(i,3) = 0.055
        salbpal(i,4) = 0.036
        csalpal(i,1) = 0.778
        csalpal(i,2) = 0.443
        csalpal(i,3) = 0.055
        csalpal(i,4) = 0.036
     else
        salbpal(i,1) = 0.15
        salbpal(i,2) = 0.15
        salbpal(i,3) = 0.15
        salbpal(i,4) = 0.15
        csalpal(i,1) = 0.15
        csalpal(i,2) = 0.15
        csalpal(i,3) = 0.15
        csalpal(i,4) = 0.15
     end if
  end do
  !
  !     * other tiled fields which exist over all tiles.
  !
  do i = 1,lonsl * ilat
    !
    !       * general initialization for all tiles to start.
    !
    do m = 1,im
      emispat(i,m) = 0.
      csalpat(i,m,1) = 0.
      salbpat(i,m,1) = 0.
      csalpat(i,m,2) = 0.
      salbpat(i,m,2) = 0.
      csalpat(i,m,3) = 0.
      salbpat(i,m,3) = 0.
      csalpat(i,m,4) = 0.
      salbpat(i,m,4) = 0.
      !
      gtpat  (i,m) = gtpak(i)
      snopat (i,m) = 0.
      anpat  (i,m) = 0.
      fnpat  (i,m) = 0.
      tnpat  (i,m) = 0.
      rhonpat(i,m) = 0.
      refpat (i,m) = 0.
      bcsnpat(i,m) = 0.
    end do
    !
    !       * land tiles.
    !
    do m = 1,ntld
      if (flndpak(i) > 0.) then
        !
        ! * set pat fields from initialized read-in pak fields (getgg13)
        ! * and above.
        !
        emispat(i,m) = 1.
        csalpat(i,m,1)=0.25
        salbpat(i,m,1)=0.25
        csalpat(i,m,2)=0.25
        salbpat(i,m,2)=0.25
        csalpat(i,m,3)=0.25
        salbpat(i,m,3)=0.25
        csalpat(i,m,4)=0.25
        salbpat(i,m,4)=0.25

        if (snopak(i) > 0.) then
          snopat (i,m) = snopak (i)
          anpat  (i,m) = anpak  (i)
          fnpat  (i,m) = fnpak  (i)
          tnpat  (i,m) = tnpak  (i)
          rhonpat(i,m) = rhonpak(i)
          refpat (i,m) = refpak (i)
          bcsnpat(i,m) = bcsnpak(i)
        else
          snopat (i,m) = 0.
          anpat  (i,m) = 0.
          tnpat  (i,m) = 0.
          rhonpat(i,m) = 0.
          refpat (i,m) = 0.
          bcsnpat(i,m) = 0.
        end if
      end if
    end do
    !
    !       * unresolved lakes.
    !
    if (flkupak(i) > 0.) then
      if (luimpak(i) > 0.) then
        gtpat  (i,iulak)  = 273.15
        emispat(i,iulak)  = 1.
        csalpat(i,iulak,1) = 0.778
        salbpat(i,iulak,1) = 0.778
        csalpat(i,iulak,2) = 0.443
        salbpat(i,iulak,2) = 0.443
        csalpat(i,iulak,3) = 0.055
        salbpat(i,iulak,3) = 0.055
        csalpat(i,iulak,4) = 0.036
        salbpat(i,iulak,4) = 0.036
      else
        gtpat  (i,iulak)  = gtpak(i)
        emispat(i,iulak)  = 0.97   ! emsw
        csalpat(i,iulak,1)=0.05
        salbpat(i,iulak,1)=0.05
        csalpat(i,iulak,2)=0.05
        salbpat(i,iulak,2)=0.05
        csalpat(i,iulak,3)=0.05
        salbpat(i,iulak,3)=0.05
        csalpat(i,iulak,4)=0.05
        salbpat(i,iulak,4)=0.05
      end if
    end if
    !
    !       * resolved lakes (assumed no initial snow and all ice-covered).
    !
    if (flkrpak(i) > 0.) then
      if (lrinpak(i) > 0.) then
        gtpat  (i,irlic)  = 273.15
        emispat(i,irlic)  = 1.
        csalpat(i,irlic,1) = 0.778
        salbpat(i,irlic,1) = 0.778
        csalpat(i,irlic,2) = 0.443
        salbpat(i,irlic,2) = 0.443
        csalpat(i,irlic,3) = 0.055
        salbpat(i,irlic,3) = 0.055
        csalpat(i,irlic,4) = 0.036
        salbpat(i,irlic,4) = 0.036
      end if
      if (lrinpak(i) < 1.) then
        gtpat  (i,irlwt)  = gtpak(i)
        emispat(i,irlwt)  = 0.97   ! emsw
        csalpat(i,irlwt,1)=0.05
        salbpat(i,irlwt,1)=0.05
        csalpat(i,irlwt,2)=0.05
        salbpat(i,irlwt,2)=0.05
        csalpat(i,irlwt,3)=0.05
        salbpat(i,irlwt,3)=0.05
        csalpat(i,irlwt,4)=0.05
        salbpat(i,irlwt,4)=0.05
      end if
    end if
    !
    !       * ocean tiles (assume no snow and ice-covered).
    !
    fwat = 1. - flndpak(i) - flkupak(i) - flkrpak(i)
    if (fwat > 0.) then
      if (sicnpak(i) > 0.) then
        gtpat  (i,iosic)  = 273.15
        emispat(i,iosic)  = 1.
        csalpat(i,iosic,1) = 0.778
        salbpat(i,iosic,1) = 0.778
        csalpat(i,iosic,2) = 0.443
        salbpat(i,iosic,2) = 0.443
        csalpat(i,iosic,3) = 0.055
        salbpat(i,iosic,3) = 0.055
        csalpat(i,iosic,4) = 0.036
        salbpat(i,iosic,4) = 0.036
      end if
      if (sicnpak(i) < 1.) then
        gtpat  (i,iowat)  = gtpak(i)
        emispat(i,iowat)  = 0.97   ! emsw
        csalpat(i,iowat,1)=0.05
        salbpat(i,iowat,1)=0.05
        csalpat(i,iowat,2)=0.05
        salbpat(i,iowat,2)=0.05
        csalpat(i,iowat,3)=0.05
        salbpat(i,iowat,3)=0.05
        csalpat(i,iowat,4)=0.05
        salbpat(i,iowat,4)=0.05
      end if
    end if
  end do
  !
  !     * set tt for glaciers.
  !
  do m = 1, ntld
    do i = 1,lonsl * ilat
       if (sandpat(i,m,1) == - 4.) ttpat(i, m) = - 2.
    end do
  end do
  !
  !     * initialize the bedrock temperature, the temperature and humidity
  !     * of the air in the canopy space, and the vegetation canopy mass.
  !
  tbaspat(1:ijpakx,:) = tgpat(1:ijpakx,:,ignd)
  tavpat(1:ijpakx,:) = tvpat(1:ijpakx,:)
  qavpat(1:ijpakx,:) = 0.5e-4
  mvpat(1:ijpakx,:) = 0.
  !
  !     * initialize the temperature of the ground/snow surface
  !     * for each of the 4 subareas.
  !
  tsfspat(:,:,1:2) = tzeroc
  tsfspat(:,:,3) = tgpat(:,:,1)
  tsfspat(:,:,4) = tgpat(:,:,1)
  !
  pbltpak = real(ilev)
  tcvpak  = real(ilev)
  gtapak(1:ijpakx)  = gtpak(1:ijpakx)
  stmxpak(1:ijpakx) = gtpak(1:ijpakx)
  stmnpak(1:ijpakx) = gtpak(1:ijpakx)
  !----------------------------------------------------------------------
  !
  !     * initialize remaining packed arrays to zero.
  !
  ntbs = im*nbs
  call pkzeros2(clbpat,ijpak,  im)
  call pkzeros2(csbpat,ijpak,  im)
  call pkzeros2(csdpat,ijpak,  im)
  call pkzeros2(csfpat,ijpak,  im)
  call pkzeros2(fdlpat,ijpak,  im)
  call pkzeros2(fdlcpat,ijpak,  im)
  call pkzeros2(flgpat,ijpak,  im)
  call pkzeros2(fsdpat,ijpak,  im)
  call pkzeros2(fsfpat,ijpak,  im)
  call pkzeros2(fsgpat,ijpak,  im)
  call pkzeros2(fsipat,ijpak,  im)
  call pkzeros2(fsvpat,ijpak,  im)
  call pkzeros2(parpat,ijpak,  im)
  call pkzeros2(fsdbpat,ijpak,ntbs)
  call pkzeros2(fsfbpat,ijpak,ntbs)
  call pkzeros2(fssbpat,ijpak,ntbs)
  call pkzeros2(csdbpat,ijpak,ntbs)
  call pkzeros2(csfbpat,ijpak,ntbs)
  call pkzeros2(fsscbpat,ijpak,ntbs)
  !
  call pkzeros2(fsopal,ijpak,   1)
  call pkzeros2(csalpal,ijpak, nbs)
  call pkzeros2(salbpal,ijpak, nbs)
  call pkzeros2(csdpal,ijpak,   1)
  call pkzeros2(csfpal,ijpak,   1)
  call pkzeros2(fsdbpal,ijpak, nbs)
  call pkzeros2(fsfbpal,ijpak, nbs)
  call pkzeros2(fssbpal,ijpak, nbs)
  call pkzeros2(csdbpal,ijpak, nbs)
  call pkzeros2(csfbpal,ijpak, nbs)
  call pkzeros2(fsscbpal,ijpak, nbs)
  call pkzeros2(wrkapal,ijpak, nbs)
  call pkzeros2(wrkbpal,ijpak, nbs)
  call pkzeros2(fsgpal,ijpak,   1)
  call pkzeros2(fsdpal,ijpak,   1)
  call pkzeros2(fsfpal,ijpak,   1)
  call pkzeros2(fsvpal,ijpak,   1)
  call pkzeros2(fsipal,ijpak,   1)
  call pkzeros2(fsrpal,ijpak,   1)
  call pkzeros2(fsrcpal,ijpak,   1)
  call pkzeros2(fdlpal,ijpak,   1)
  call pkzeros2(fdlcpal,ijpak,   1)
  call pkzeros2(flgpal,ijpak,   1)
  call pkzeros2(fslopal,ijpak,   1)
  call pkzeros2(parpal,ijpak,   1)
  call pkzeros2(olrpal,ijpak,   1)
  call pkzeros2(olrcpal,ijpak,   1)
  call pkzeros2(csbpal,ijpak,   1)
  call pkzeros2(clbpal,ijpak,   1)
  call pkzeros2(flampal,ijpak,   1)
  call pkzeros2(fsampal,ijpak,   1)
  call pkzeros2(flanpal,ijpak,   1)
  call pkzeros2(fsanpal,ijpak,   1)
  !
  call pkzeros2(pblhpak,ijpak,   1)
  call pkzeros2(clwtpal,ijpak,   1)
  call pkzeros2(cictpal,ijpak,   1)
  call pkzeros2(wvlpak,ijpak,   1)
  call pkzeros2(wvfpak,ijpak,   1)
  !
  call pkzeros2(pwatpam,ijpak,   1)
  call pkzeros2(qtphpam,ijpak,   1)
  call pkzeros2(qtpfpam,ijpak,   1)
  call pkzeros2(qtptpam,ijpak,   1)
  !
  call pkzeros2(cldtpal,ijpak,   1)
  call pkzeros2(cldopal,ijpak,   1)
  !
  call pkzeros2(tfxpak,ijpak,   1)
  call pkzeros2(qfxpak,ijpak,   1)
  call pkzeros2(chfxpak,ijpak,   1)
  call pkzeros2(cqfxpak,ijpak,   1)
  call pkzeros2(cbmfpal,ijpak,   1)
  !
  call pkzeros2(hrspak,ijpak,ilev)
  call pkzeros2(hrlpak,ijpak,ilev)
  call pkzeros2(cldpak,ijpak,ilev)
  call pkzeros2(tacnpak,ijpak,ilev)
  call pkzeros2(rhpak,ijpak,ilev)
  call pkzeros2(clwpak,ijpak,ilev)
  call pkzeros2(cicpak,ijpak,ilev)
  call pkzeros2(cvarpak,ijpak,ilev)
  call pkzeros2(cvmcpak,ijpak,ilev)
  call pkzeros2(cvsgpak,ijpak,ilev)
  call pkzeros2(almxpak,ijpak,ilev)
  call pkzeros2(almcpak,ijpak,ilev)

  !
  ! * TKE.
  !
  if (phys_options%use_tke) then
     tkempak=0.
     xlmpak=0.
     svarpak=0.
     xlmpat=0.
  end if
  !
  ! * OTHERS.
  !

  wsnopak = 0.
  wtabpak = 0.
  zpndpak = 0.
  depbpak = 0.
  !
  tpndpat = 0.
  wsnopat = 0.
  wvlpat = 0.
  wvfpat = 0.
  zpndpat = 0.

  call pkzeros2(sclfpak,ijpak,ilev)
  call pkzeros2(scdnpak,ijpak,ilev)
  call pkzeros2(slwcpak,ijpak,ilev)
  call pkzeros2(ometpak,ijpak,ilev)
  call pkzeros2(zdetpak,ijpak,ilev)
  call pkzeros2(clcvpak,ijpak,ilev)
  call pkzeros2(qwf0pal,ijpak,ilev)
  call pkzeros2(qwfmpal,ijpak,ilev)
  !
  ! * time varying CTEM.
  !
  soilcpat  = 0.
  litrcpat  = 0.
  rootcpat  = 0.
  stemcpat  = 0.
  gleafcpat = 0.
  bleafcpat = 0.
  fallhpat  = 0.
  posphpat  = 0.
  leafspat  = 0.
  growtpat  = 0.
  lastrpat  = 0.
  lastspat  = 0.
  thisylpat = 0.
  stemhpat  = 0.
  roothpat  = 0.
  tempcpat  = 0.
  ailcbpat  = 0.
  bmasvpat  = 0.
  veghpat   = 0.
  rootdpat  = 0.
  !
  prefpat   = 0.
  newfpat   = 0.
  !
  cvegpat   = 0.
  cdebpat   = 0.
  chumpat   = 0.

  sfrcpal = 1.
    !
  do n = 1,ntrac
    call pkzeros2(xsfxpak(1,n)  ,ijpak,   1)
    call pkzeros2(xsfxpal(1,n)  ,ijpak,   1)
    call pkzeros2(xsrfpal(1,n)  ,ijpak,   1)
    call pkzeros2(xtpfpam(1,n)  ,ijpak,   1)
    call pkzeros2(xtphpam(1,n)  ,ijpak,   1)
    call pkzeros2(xtvipak(1,n)  ,ijpak,   1)
    call pkzeros2(xtvipam(1,n)  ,ijpak,   1)
    call pkzeros2(xtptpam(1,n)  ,ijpak,   1)
    call pkzeros2(xwf0pal(1,1,n),ijpak,ilev)
    call pkzeros2(xwfmpal(1,1,n),ijpak,ilev)
    !
  end do
  if (phys_options%pla .and. phys_options%pam) then
      call pkzeros2(ssldpak,ijpak,ilev)
      call pkzeros2(resspak,ijpak,ilev)
      call pkzeros2(vesspak,ijpak,ilev)
      call pkzeros2(dsldpak,ijpak,ilev)
      call pkzeros2(redspak,ijpak,ilev)
      call pkzeros2(vedspak,ijpak,ilev)
      call pkzeros2(bcldpak,ijpak,ilev)
      call pkzeros2(rebcpak,ijpak,ilev)
      call pkzeros2(vebcpak,ijpak,ilev)
      call pkzeros2(ocldpak,ijpak,ilev)
      call pkzeros2(reocpak,ijpak,ilev)
      call pkzeros2(veocpak,ijpak,ilev)
      call pkzeros2(amldpak,ijpak,ilev)
      call pkzeros2(reampak,ijpak,ilev)
      call pkzeros2(veampak,ijpak,ilev)
      call pkzeros2(fr1pak ,ijpak,ilev)
      call pkzeros2(fr2pak ,ijpak,ilev)
      call pkzeros2(zcdnpak,ijpak,ilev)
      call pkzeros2(bcicpak,ijpak,ilev)
      do isf = 1,kextt
        oednpak(:,:,isf) = yna
        oercpak(:,:,isf) = yna
      end do
      oidnpak = yna
      oircpak = yna
      call pkzeros2(svvbpak,ijpak,ilev)
      psvvpak = yna
      do isf = 1,nrmfld
        call pkzeros2(svmbpak(1,1,isf),ijpak,ilev)
        call pkzeros2(svcbpak(1,1,isf),ijpak,ilev)
      end do
      do isf = 1,kextt
        call pkzeros2(devbpak(1,1,isf),ijpak,ilev)
        pdevpak(:,:,isf) = yna
        do isg = 1,nrmfld
          call pkzeros2(dembpak(1,1,isf,isg),ijpak,ilev)
          call pkzeros2(decbpak(1,1,isf,isg),ijpak,ilev)
        end do
      end do
      call pkzeros2(divbpak,ijpak,ilev)
      pdivpak = yna
      do isf = 1,nrmfld
        call pkzeros2(dimbpak(1,1,isf),ijpak,ilev)
        call pkzeros2(dicbpak(1,1,isf),ijpak,ilev)
      end do
      do isf = 1,kextt
        revbpak(:,:,isf) = yna
        prevpak(:,:,isf) = yna
        do isg = 1,nrmfld
          call pkzeros2(rembpak(1,1,isf,isg),ijpak,ilev)
          call pkzeros2(recbpak(1,1,isf,isg),ijpak,ilev)
        end do
      end do
      rivbpak = yna
      privpak = yna
      do isf = 1,nrmfld
        call pkzeros2(rimbpak(1,1,isf),ijpak,ilev)
        call pkzeros2(ricbpak(1,1,isf),ijpak,ilev)
      end do
      if (phys_diag%radforce) then
         call pkzeros2(sulipak,ijpak,ilev)
         call pkzeros2(rsuipak,ijpak,ilev)
         call pkzeros2(vsuipak,ijpak,ilev)
         call pkzeros2(f1supak,ijpak,ilev)
         call pkzeros2(f2supak,ijpak,ilev)
         call pkzeros2(bclipak,ijpak,ilev)
         call pkzeros2(rbcipak,ijpak,ilev)
         call pkzeros2(vbcipak,ijpak,ilev)
         call pkzeros2(f1bcpak,ijpak,ilev)
         call pkzeros2(f2bcpak,ijpak,ilev)
         call pkzeros2(oclipak,ijpak,ilev)
         call pkzeros2(rocipak,ijpak,ilev)
         call pkzeros2(vocipak,ijpak,ilev)
         call pkzeros2(f1ocpak,ijpak,ilev)
         call pkzeros2(f2ocpak,ijpak,ilev)
      end if
    end if

    if (phys_options%gas_chem) then
      call pkzeros2 (wflxpak, ijpak,  nwflx)
      call pkzeros2 (vddppak, ijpak,  nvdep)
      call pkzeros2 (vdsfpak, ijpak,      1)
      call pkzeros2 (elnipak, ijpak,      1)
      call pkzeros2 (elcgpak, ijpak,      1)
      call pkzeros2 (elccpak, ijpak,      1)
      call pkzeros2 (chdgpak, ijpak, nchdg*ilev)
      call pkzeros2 (csadpak, ijpak, 2*ilev)
      call pkzeros2 (avsppak, ijpak,      1)
      call pkzeros2 (chltpak, ijpak,  ntrac)
      call pkzeros2 (chlspak, ijpak,  ntrac)
      call pkzeros2 (cmhfpak, ijpak,   ilev)
    end if

    ! Initialize river routing fields
    if (agcm_options%agcm_river_routing) then
       ygwogrd = 0.0
       ygwsgrd = 0.0
       yswigrd = 0.0
       yswogrd = 0.0
       yswsgrd = 0.0
       ydepgrd = 0.0
       rvelgrd = 0.0
       foulgrd = 0.0
       rivogrd = 0.0
    end if

  return
 end subroutine canam_init
!> \file
!> this is an example of adding text at the end of the routine.
!! your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! doxygen should be able to translate latex and it is possible to include
!! references using "\cite", for example, \cite vonsalzen2013.
!! equations can be included as well, as inline equations \f$ f=ma \f$,
!! or in the equation environment \n
!! (note that html will not number the equation but it will in latex),
!! \f{equation}{
!!  f_1=ma_1
!! \f}
