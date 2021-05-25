subroutine dplaout (den0,dephi0,depsi,deddn, &
                    isdiag,ilga,desize,deflux,defnum)
  !
  use sdparm
  use fpdef
  !
  implicit none
  real :: dph
  integer :: il
  integer, intent(in) :: ilga
  integer :: ip
  integer :: is
  integer, intent(in) :: isdiag
  integer :: isec
  integer :: isi
  integer :: isp
  real :: ph
  real :: ph0
  real :: ph1
  real :: rad
  real :: radb
  real :: rade
  !
  real(r8), parameter :: y2cm3 = 1.e-06_r8 !<
  real(r8), parameter :: y2ug = 1.e+15_r8 !<
  real, intent(in), dimension(ilga,1,isextmd) :: den0 !<
  real, intent(in), dimension(ilga,1,isextmd) :: dephi0 !<
  real, intent(in), dimension(ilga,1,isextmd) :: depsi !<
  real, intent(in), dimension(ilga,1,isextmd) :: deddn !<
  real, intent(out), dimension(ilga,isdiag) :: desize !<
  real, intent(out), dimension(ilga,isdiag) :: deflux !<
  real, intent(out), dimension(ilga,isdiag) :: defnum !<
  !
  real, dimension(isdiag) :: ansd !<
  real, dimension(isdiag) :: amsd !<
  real, dimension(isdiag) :: aphip !<
  real(r8) :: atmp !<
  !
  isec = isextmd
  radb = aextf%tp(kextmd)%radb
  rade = aextf%tp(kextmd)%rade
  ph0 = log(radb/r0)
  ph1 = log(rade/r0)
  dph = ph1 - ph0
  do il = 1,ilga
    do is = 1,isextmd
      do ip = 1,isdiag
        ph = ph0 + real(ip - 1) * dph/real(isdiag - 1)
        rad = exp(ph)
        aphip(ip) = ph
        isp = ina
        if (aphip(ip) <= aextf%tp(kextmd)%phi(1)%vl) then
          isp = 1
        else if (aphip(ip) > aextf%tp(kextmd)%phi(isec)%vr) then
          isp = isec
        else
          do isi = 1,isec
            if (aphip(ip) >  aextf%tp(kextmd)%phi(isi)%vl &
                .and. aphip(ip) <= aextf%tp(kextmd)%phi(isi)%vr) then
              isp = isi
            end if
          end do
        end if
        if (isp /= ina) then
          if (den0(il,1,isp) > ytiny &
              .and. abs(depsi(il,1,isp) - yna) > ytiny) then
            atmp = - depsi(il,1,isp) * (aphip(ip) - dephi0(il,1,isp)) ** 2
            atmp = &! proc-depend
                   exp(atmp)
            ansd(ip) = den0(il,1,isp) * y2cm3 * atmp
            amsd(ip) = y2ug * ycnst * ((r0 * rad) ** 3) * deddn(il,1,isp) * ansd(ip)
          else
            ansd(ip) = 0.
            amsd(ip) = 0.
          end if
        else
          ansd(ip) = 0.
          amsd(ip) = 0.
        end if
      end do
      !
      do ip = 1,isdiag
        !        radius [um]
        desize(il,ip) = exp(aphip(ip))
        !        dm/dlogr [ug/m3]
        deflux(il,ip) = amsd(ip)
        !        dn/dlogr [1/cm3]
        defnum(il,ip) = ansd(ip)
      end do
      !
    end do
  end do
  !
end subroutine dplaout
