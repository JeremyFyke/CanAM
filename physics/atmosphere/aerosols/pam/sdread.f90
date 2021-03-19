subroutine sdread
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     input and saving of aerosol type information.
  !
  !     history:
  !     --------
  !     * mar 29/2006 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  use sdpio
  use sdparm
  !
  implicit none
  integer :: icnt
  integer :: icnte
  integer :: icntk
  integer :: icntp
  integer :: iok
  integer :: is
  integer :: iscbt
  integer :: iscet
  integer :: isect
  integer :: ist
  integer :: kx
  integer :: ky
  !
  integer, dimension(kmax) :: kioext !<
  integer, dimension(kmax) :: kioint !<
  namelist /sdbpar/ aext,aint
  !
  !-----------------------------------------------------------------------
  !     * initialize work and io arrays.
  !
  kioext = ina
  kioint = ina
  do kx = 1,kmax
    aext%tp(kx)%isec = ina
    aext%tp(kx)%dpst = yna
    aext%tp(kx)%radb = yna
    aext%tp(kx)%dens = yna
    aext%tp(kx)%molw = yna
    aext%tp(kx)%nuio = yna
    aext%tp(kx)%kappa = yna
    aext%tp(kx)%stick = yna
    aext%tp(kx)%psim(:) = yna
    aext%tp(kx)%name(1:1) = cna
  end do
  aint%isec = ina
  aint%dpst = yna
  aint%radb = yna
  aint%stick = yna
  aint%psim(:) = yna
  do kx = 1,kmax
    aint%tp(kx)%iscb = 1
    aint%tp(kx)%isce = ina
    aint%tp(kx)%dens = yna
    aint%tp(kx)%molw = yna
    aint%tp(kx)%nuio = yna
    aint%tp(kx)%kappa = yna
    aint%tp(kx)%name(1:1) = cna
  end do
  !
  !-----------------------------------------------------------------------
  !     * read namelists.
  !
  read(5,nml = sdbpar,end = 1001)
  !
  !-----------------------------------------------------------------------
  !     * check input for externally mixed aerosol.
  !
  do kx = 1,kmax
    icnte = 0
    icntp = 0
    if (aext%tp(kx)%isec /= ina)              icnte = icnte + 1
    if (abs(aext%tp(kx)%radb - yna) > ytiny)    icnte = icnte + 1
    if (abs(aext%tp(kx)%psim(1) - yna) > ytiny) icnte = icnte + 1
    if (aext%tp(kx)%name(1:1) /= cna)         icnte = icnte + 1
    if (abs(aext%tp(kx)%dens - yna) > ytiny)    icnte = icnte + 1
    if (abs(aext%tp(kx)%stick - yna) > ytiny)   icnte = icnte + 1
    if (abs(aext%tp(kx)%molw - yna) > ytiny) then
      icntp = icntp + 1
    end if
    if (abs(aext%tp(kx)%nuio - yna) > ytiny) then
      icntp = icntp + 1
    end if
    if (abs(aext%tp(kx)%kappa - yna) <= ytiny) then
      if ( .not.((icntp == 2 .and. icnte == 6) .or. icntp == 0) &
          ) then
        call xit('sdread', - 2)
      end if
    else
      if ( .not.(icnte == 6)                                 ) then
        call xit('sdread', - 2)
      end if
    end if
  end do
  icnt = 0
  do kx = 1,kmax
    do ky = kx + 1,kmax
      if (aext%tp(kx)%name == aext%tp(ky)%name &
          .and. aext%tp(kx)%name(1:1) /= cna) icnt = 1
    end do
  end do
  if (icnt /= 0) then
    call xit('sdread', - 3)
  end if
  !
  !     * check input for internally mixed aerosol.
  !
  icnte = 0
  if (aint%isec /= ina)              icnte = icnte + 1
  if (abs(aint%radb - yna) > ytiny)    icnte = icnte + 1
  if (abs(aint%stick - yna) > ytiny)   icnte = icnte + 1
  if (abs(aint%psim(1) - yna) > ytiny) icnte = icnte + 1
  do kx = 1,kmax
    icntp = 0
    icntk = 0
    if (aint%tp(kx)%name(1:1) /= cna) then
      icntp = icntp + 1
      icntk = icntk + 1
    end if
    if (abs(aint%tp(kx)%dens - yna) > ytiny) then
      icntp = icntp + 1
      icntk = icntk + 1
    end if
    if (abs(aint%tp(kx)%molw - yna) > ytiny) then
      icntp = icntp + 1
    end if
    if (abs(aint%tp(kx)%nuio - yna) > ytiny) then
      icntp = icntp + 1
    end if
    if (abs(aint%tp(kx)%kappa - yna) <= ytiny) then
      if ( .not.((icntp == 4 .and. icnte == 4) .or. icntp == 0) &
          ) then
        call xit('sdread', - 4)
      end if
    else
      if ( .not.((icntk == 2 .and. icnte == 4) .or. icntk == 0) &
          ) then
        call xit('sdread', - 4)
      end if
    end if
  end do
  icnt = 0
  do kx = 1,kmax
    do ky = kx + 1,kmax
      if (aint%tp(kx)%name == aint%tp(ky)%name &
          .and. aint%tp(kx)%name(1:1) /= cna) icnt = 1
    end do
  end do
  if (icnt /= 0) then
    call xit('sdread', - 5)
  end if
  !
  !-----------------------------------------------------------------------
  !     * assume size distribution covers the entire range for
  !     * internally mixed aerosol species if not otherwise specified.
  !
  do kx = 1,kmax
    if (aint%tp(kx)%isce == ina .and. aint%isec /= ina) then
      aint%tp(kx)%isce = aint%isec
    end if
  end do
  !
  !-----------------------------------------------------------------------
  !     * determine lengths of individual input arrays for externally
  !     * mixed aerosol.
  !
  do kx = 1,kmax
    isect = ina
    do is = 1,ismax
      if (abs(aext%tp(kx)%psim(is) - yna) > ytiny) then
        isect = is
      end if
    end do
    if (isect /= aext%tp(kx)%isec) then
      call xit('sdread', - 6)
    end if
  end do
  !
  !     * determine lengths of individual input arrays for internally
  !     * mixed aerosol.
  !
  isect = ina
  do is = 1,ismax
    if (abs(aint%psim(is) - yna) > ytiny) then
      isect = is
    end if
  end do
  if (isect /= aint%isec) then
    call xit('sdread', - 7)
  end if
  !
  !-----------------------------------------------------------------------
  !     * determine total number of externally mixed aerosol types.
  !
  kext = 0
  do kx = 1,kmax
    if (aext%tp(kx)%name(1:1) /= cna) then
      kext = kext + 1
      kioext(kext) = kx
    end if
  end do
  !
  !     * determine total number of internally mixed aerosol types.
  !
  kint = 0
  do kx = 1,kmax
    if (aint%tp(kx)%name(1:1) /= cna) then
      kint = kint + 1
      kioint(kint) = kx
    end if
  end do
  !
  !-----------------------------------------------------------------------
  !     * check if there is at least one aerosol type in each section
  !     * of the internally mixed aerosol.
  !
  if (kint > 0) then
    ist = aint%isec
    do is = 1,ist
      iok = 0
      do kx = 1,kint
        iscbt = aint%tp(kioint(kx))%iscb
        iscet = aint%tp(kioint(kx))%isce
        if (is >= iscbt .and. is <= iscet) then
          iok = iok + 1
        end if
      end do
      if (iok == 0) then
        call xit('sdread', - 8)
      end if
    end do
  end if
  !
  !     * check if detailed chemical information is used or
  !     * kappa approach for externally mixed aerosol.
  !
  if (kext > 0) then
    icnt = 0
    do kx = 1,kext
      if (abs(aext%tp(kx)%kappa - yna) > ytiny)   icnt = icnt + 1
    end do
    if (icnt == kext) iexkap = 1
    icnt = 0
    do kx = 1,kext
      if (abs(aext%tp(kx)%nuio - yna) > ytiny)    icnt = icnt + 1
    end do
    if ( (icnt == kext .and. iexkap == 1) &
        .or. (icnt /= kext .and. iexkap /= 1) ) then
      call xit('sdread', - 9)
    end if
  end if
  !
  !     * check if detailed chemical information is used or
  !     * kappa approach for internally mixed aerosol.
  !
  if (kint > 0) then
    icnt = 0
    do kx = 1,kint
      if (abs(aint%tp(kx)%kappa - yna) > ytiny)   icnt = icnt + 1
    end do
    if (icnt == kint) iinkap = 1
    icnt = 0
    do kx = 1,kint
      if (abs(aint%tp(kx)%nuio - yna) > ytiny)    icnt = icnt + 1
    end do
    if ( (icnt == kint .and. iinkap == 1) &
        .or. (icnt /= kint .and. iinkap /= 1) ) then
      call xit('sdread', - 9)
    end if
  end if
  !
  !-----------------------------------------------------------------------
  !     * allocate internally used parameter arrays.
  !
  if (kext > 0) then
    allocate(aextf%tp(kext))
    do kx = 1,kext
      allocate(aextf%tp(kx)%psim(aext%tp(kioext(kx))%isec))
    end do
  end if
  if (kint > 0) then
    allocate(aintf%tp(kint))
    allocate(aintf%psim(aint%isec))
  end if
  !
  !-----------------------------------------------------------------------
  !     * copy results for externally mixed aerosols into corresponding
  !     * intenrally used arrays.
  !
  if (kext > 0) then
    do kx = 1,kext
      aextf%tp(kx)%name = aext%tp(kioext(kx))%name
      ist = aext%tp(kioext(kx))%isec
      aextf%tp(kx)%isec = ist
      do is = 1,ist
        aextf%tp(kx)%psim(is) = aext%tp(kioext(kx))%psim(is)
      end do
      aextf%tp(kx)%dpst = aext%tp(kioext(kx))%dpst
      aextf%tp(kx)%radb = aext%tp(kioext(kx))%radb
      aextf%tp(kx)%dens = aext%tp(kioext(kx))%dens
      aextf%tp(kx)%molw = aext%tp(kioext(kx))%molw
      aextf%tp(kx)%nuio = aext%tp(kioext(kx))%nuio
      aextf%tp(kx)%kappa = aext%tp(kioext(kx))%kappa
      aextf%tp(kx)%stick = aext%tp(kioext(kx))%stick
    end do
  end if
  !
  !-----------------------------------------------------------------------
  !     * copy results for internally mixed aerosols into corresponding
  !     * intenrally used arrays.
  !
  if (kint > 0) then
    ist = aint%isec
    aintf%isec = ist
    do is = 1,ist
      aintf%psim(is) = aint%psim(is)
    end do
    aintf%dpst = aint%dpst
    aintf%radb = aint%radb
    aintf%stick = aint%stick
    do kx = 1,kint
      aintf%tp(kx)%name = aint%tp(kioint(kx))%name
      iscbt = aint%tp(kioint(kx))%iscb
      iscet = aint%tp(kioint(kx))%isce
      if (iscbt >= 1 .and. iscet <= aint%isec) then
        aintf%tp(kx)%iscb = iscbt
        aintf%tp(kx)%isce = iscet
      else
        call xit('sdread', - 8)
      end if
      aintf%tp(kx)%dens = aint%tp(kioint(kx))%dens
      aintf%tp(kx)%molw = aint%tp(kioint(kx))%molw
      aintf%tp(kx)%nuio = aint%tp(kioint(kx))%nuio
      aintf%tp(kx)%kappa = aint%tp(kioint(kx))%kappa
    end do
  end if
  !
  return
1001 call xit('sdread', - 1)
  !
end subroutine sdread
