subroutine sdsum
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     writes out summary of results from pla initialization.
  !
  !     history:
  !     --------
  !     * mar 31/2006 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  integer :: ind
  integer :: ir
  integer :: is
  integer :: isect
  integer :: ist
  integer :: kx
  real :: val
  real :: vmax
  real :: vmin
  !
  character(len = 17) :: ctmp17 !<
  character(len = 3) :: ctmp2 !<
  !
  !-----------------------------------------------------------------------
  !
  write(6,'(1x)')
  write(6,'(a22)')    ' *** aerosol properties'
  write(6,'(1x)')
  write(6,'(a36,i3)') &
            'total number of types of aerosols : ',kext + kint
  write(6,'(a36,i3)') &
            '                 externally mixed : ',kext
  write(6,'(a36,i3)') &
            '                 internally mixed : ',kint
  if (kext > 0) then
    write(6,'(1x)')
    write(6,'(a34)') &
            'externally mixed types of aerosols'
    do kx = 1,kext
      write(6,'(1x)')
      write(6,'(2x,a70)') aextf%tp(kx)%name
      write(6,'(2x,a28,i3)') &
              'number of sections        : ',aextf%tp(kx)%isec
      write(6,'(2x,a28,f6.3,a3,f6.3)') &
              'radius range (micron)     : ',aextf%tp(kx)%radb/r0,' - ' &
                                            ,aextf%tp(kx)%rade/r0
      write(6,'(2x,a28,f10.8,a4,f10.8)') &
              'width of sections         : ',aextf%tp(kx)%dpst,' - > ', &
                                             aextf%tp(kx)%dpstar
      write(6,'(4x,a43)') &
              'section    pla distribution width parameter'
      do is = 1,aextf%tp(kx)%isec
        vmin = ylarge
        vmax = - ylarge
        do ir = 1,aextf%tp(kx)%idrb
          val = aextf%tp(kx)%psib(is,ir)%vl
          if (aextf%tp(kx)%flg(is,ir) ) then
            vmin = min(vmin,val)
            vmax = max(vmax,val)
          end if
        end do
        write(6,'(4x,i3,7x,f5.2,a4,f6.2,a3,f6.2)') &
              is,aextf%tp(kx)%psim(is),' - > ',vmin,' - ',vmax
      end do
      write(6,'(2x,a28,f7.2)') &
              'density (kg/m3)           : ',aextf%tp(kx)%dens
      write(6,'(2x,a28,f7.2)') &
              'molecular weight (g/mol)  : ',aextf%tp(kx)%molw * 1.e+03
      write(6,'(2x,a28,f7.2)') &
              'number of ions            : ',aextf%tp(kx)%nuio
      write(6,'(2x,a28,f7.2)') &
              'kappa                     : ',aextf%tp(kx)%kappa
      write(6,'(2x,a28,f7.2)') &
              'sticking probability      : ',aextf%tp(kx)%stick
    end do
  end if
  if (kint > 0) then
    write(6,'(1x)')
    write(6,'(a34)') &
            'internally mixed types of aerosols'
    write(6,'(1x)')
    write(6,'(2x,a28,i3)') &
              'number of sections        : ',aintf%isec
    write(6,'(2x,a28,f6.3,a3,f6.3)') &
              'radius range (micron)     : ',aintf%radb/r0,' - ' &
                                            ,aintf%rade/r0
    write(6,'(2x,a28,f10.8,a4,f10.8)') &
              'width of sections         : ',aintf%dpst,' - > ', &
                                             aintf%dpstar
    write(6,'(2x,a28,f7.2)') &
              'sticking probability      : ',aintf%stick
    write(6,'(4x,a43)') &
              'section    pla distribution width parameter'
    do is = 1,aintf%isec
      vmin = ylarge
      vmax = - ylarge
      do ir = 1,aintf%idrb
        val = aintf%psib(is,ir)%vl
        if (aintf%flg(is,ir) ) then
          vmin = min(vmin,val)
          vmax = max(vmax,val)
        end if
      end do
      write(6,'(4x,i3,7x,f5.2,a4,f6.2,a3,f6.2)') &
              is,aintf%psim(is),' - > ',vmin,' - ',vmax
    end do
    do kx = 1,kint
      write(6,'(1x)')
      write(6,'(2x,a70)') aintf%tp(kx)%name
      isect = aintf%tp(kx)%isce - aintf%tp(kx)%iscb + 1
      if (isect /= aintf%isec) then
        write(6,'(2x,a28,i2)') &
              'number of sections        : ',isect
        write(6,'(2x,a28,f6.3,a3,f6.3)') &
              'radius range (micron)     : ', &
                              aintf%dryr(aintf%tp(kx)%iscb)%vl/r0,' - ' &
                             ,aintf%dryr(aintf%tp(kx)%isce)%vr/r0
      end if
      write(6,'(2x,a28,f7.2)') &
              'density (kg/m3)           : ',aintf%tp(kx)%dens
      write(6,'(2x,a28,f7.2)') &
              'molecular weight (g/mol)  : ',aintf%tp(kx)%molw * 1.e+03
      write(6,'(2x,a28,f7.2)') &
              'number of ions            : ',aintf%tp(kx)%nuio
      write(6,'(2x,a28,f7.2)') &
              'kappa                     : ',aintf%tp(kx)%kappa
    end do
  end if
  write(6,'(1x)')
  write(6,'(a19)')    ' *** aerosol tracers'
  write(6,'(1x)')
  write(6,'(a34,i3)') &
            'total number of aerosol tracers : ',ntracs
  write(6,'(1x)')
  write(6,'(a26)') &
            'aerosol mass concentration'
  if (kext > 0) then
    write(6,'(a36)') &
            '  externally mixed types of aerosols'
    write(6,'(2x,a50)') &
            'aerosol index      aerosol type      section index'
    do is = 1,isaext
      ctmp17 = aextf%tp(sextf%isaer(is)%ityp)%name
      ind = sextf%isaer(is)%ism
      if (ind < 10) then
        write(ctmp2,'(a2,i1)') 'a0',ind
      else
        write(ctmp2,'(a1,i2)') 'a',ind
      end if
      write(6,'(4x,a3,14x,a17,3x,i3)') &
                                       ctmp2,ctmp17,sextf%isaer(is)%isi
    end do
  end if
  if (kint > 0) then
    write(6,'(a36)') &
            '  internally mixed types of aerosols'
    write(6,'(2x,a50)') &
            'aerosol index      aerosol type      section index'
    do is = 1,isaint
      do ist = 1,sintf%isaer(is)%itypt
        ctmp17 = aintf%tp(sintf%isaer(is)%ityp(ist))%name
        ind = sintf%isaer(is)%ism(ist)
        if (ind < 10) then
          write(ctmp2,'(a2,i1)') 'a0',ind
        else
          write(ctmp2,'(a1,i2)') 'a',ind
        end if
        write(6,'(4x,a3,14x,a17,3x,i3)') &
                                       ctmp2,ctmp17,sintf%isaer(is)%isi
      end do
    end do
  end if
  write(6,'(a28)') &
            'aerosol number concentration'
  if (kext > 0) then
    write(6,'(a36)') &
            '  externally mixed types of aerosols'
    write(6,'(2x,a50)') &
            'aerosol index      aerosol type      section index'
    do is = 1,isaext
      ctmp17 = aextf%tp(sextf%isaer(is)%ityp)%name
      ind = sextf%isaer(is)%isn
      if (ind < 10) then
        write(ctmp2,'(a2,i1)') 'a0',ind
      else
        write(ctmp2,'(a1,i2)') 'a',ind
      end if
      write(6,'(4x,a3,14x,a17,3x,i3)') &
                                       ctmp2,ctmp17,sextf%isaer(is)%isi
    end do
  end if
  if (kint > 0) then
    write(6,'(a36)') &
            '  internally mixed types of aerosols'
    write(6,'(2x,a50)') &
            'aerosol index      aerosol type      section index'
    do is = 1,isaint
      do ist = 1,sintf%isaer(is)%itypt
        ctmp17 = aintf%tp(sintf%isaer(is)%ityp(ist))%name
        ind = sintf%isaer(is)%isn
        if (ind < 10) then
          write(ctmp2,'(a2,i1)') 'a0',ind
        else
          write(ctmp2,'(a1,i2)') 'a',ind
        end if
        write(6,'(4x,a3,14x,a17,3x,i3)') &
                                       ctmp2,ctmp17,sintf%isaer(is)%isi
      end do
    end do
  end if
  write(6,'(1x)')
  write(6,'(a36,i3)') &
            'number of soluble aerosol tracers : ',iswett
  write(6,'(1x)')
  write(6,'(a26)') &
            'aerosol mass concentration'
  if (kext > 0) then
    write(6,'(a36)') &
            '  externally mixed types of aerosols'
    write(6,'(2x,a50)') &
            'aerosol index      aerosol type      section index'
    do is = 1,iswext
      ctmp17 = aextf%tp(sextf%iswet(is)%ityp)%name
      ind = sextf%iswet(is)%ism
      if (ind < 10) then
        write(ctmp2,'(a2,i1)') 'a0',ind
      else
        write(ctmp2,'(a1,i2)') 'a',ind
      end if
      write(6,'(4x,a3,14x,a17,3x,i3)') &
                                       ctmp2,ctmp17,sextf%iswet(is)%isi
    end do
  end if
  if (kint > 0) then
    write(6,'(a36)') &
            '  internally mixed types of aerosols'
    write(6,'(2x,a50)') &
            'aerosol index      aerosol type      section index'
    do is = 1,iswint
      do ist = 1,sintf%iswet(is)%itypt
        ctmp17 = aintf%tp(sintf%iswet(is)%ityp(ist))%name
        ind = sintf%iswet(is)%ism(ist)
        if (ind < 10) then
          write(ctmp2,'(a2,i1)') 'a0',ind
        else
          write(ctmp2,'(a1,i2)') 'a',ind
        end if
        write(6,'(4x,a3,14x,a17,3x,i3)') &
                                       ctmp2,ctmp17,sintf%iswet(is)%isi
      end do
    end do
  end if
  write(6,'(a28)') &
            'aerosol number concentration'
  if (kext > 0) then
    write(6,'(a36)') &
            '  externally mixed types of aerosols'
    write(6,'(2x,a50)') &
            'aerosol index      aerosol type      section index'
    do is = 1,iswext
      ctmp17 = aextf%tp(sextf%iswet(is)%ityp)%name
      ind = sextf%iswet(is)%isn
      if (ind < 10) then
        write(ctmp2,'(a2,i1)') 'a0',ind
      else
        write(ctmp2,'(a1,i2)') 'a',ind
      end if
      write(6,'(4x,a3,14x,a17,3x,i3)') &
                                       ctmp2,ctmp17,sextf%iswet(is)%isi
    end do
  end if
  if (kint > 0) then
    write(6,'(a36)') &
            '  internally mixed types of aerosols'
    write(6,'(2x,a50)') &
            'aerosol index      aerosol type      section index'
    do is = 1,iswint
      do ist = 1,sintf%iswet(is)%itypt
        ctmp17 = aintf%tp(sintf%iswet(is)%ityp(ist))%name
        ind = sintf%iswet(is)%isn
        if (ind < 10) then
          write(ctmp2,'(a2,i1)') 'a0',ind
        else
          write(ctmp2,'(a1,i2)') 'a',ind
        end if
        write(6,'(4x,a3,14x,a17,3x,i3)') &
                                       ctmp2,ctmp17,sintf%iswet(is)%isi
      end do
    end do
  end if
  write(6,'(1x)')
  !
end subroutine sdsum
