subroutine cdncem(emcdnc,pemas,pepsi,pimas,pipsi,pifrc, &
                  rhoa,ilga,leva)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     cloud droplet number concentration based on simple empirical
  !     relationship between cdnc and sulphate concentration.
  !
  !     history:
  !     --------
  !     * feb 10/2010 - k.vonsalzen   newly installed.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  integer, intent(in) :: ilga
  integer :: is
  integer, intent(in) :: leva
  !
  real, intent(in), dimension(ilga,leva)             :: rhoa !<
  real, intent(in), dimension(ilga,leva,isaext)      :: pemas !<
  real, intent(in), dimension(ilga,leva,isaext)      :: pepsi !<
  real, intent(in), dimension(ilga,leva,isaint)      :: pimas !<
  real, intent(in), dimension(ilga,leva,isaint)      :: pipsi !<
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !<
  real, intent(out), dimension(ilga,leva)            :: emcdnc !<
  real, dimension(ilga,leva)                         :: sulph !<
  real, dimension(ilga,leva)                         :: term !<
  !
  !-----------------------------------------------------------------------
  !     * sulphate concentration (mg/m**3).
  !
  sulph = 0.
  if (kintso4 > 0) then
    do is = 1,isintso4
      where (abs(pipsi(:,:,iinso4(is)) - yna) > ytiny)
        sulph = sulph + pimas(:,:,iinso4(is)) &
                * pifrc(:,:,iinso4(is),kintso4)
      end where
    end do
  end if
  if (kextso4 > 0) then
    do is = 1,isextso4
      where (abs(pepsi(:,:,iexso4(is)) - yna) > ytiny)
        sulph = sulph + pemas(:,:,iexso4(is))
      end where
    end do
  end if
  where (sulph > ysmall)
    sulph = sulph * wso4/wamsul * rhoa * 1.e+09
  else where
    sulph = 0.
  end where
  !
  !-----------------------------------------------------------------------
  !     * cdnc concentration (per kg of air).
  !
  term = 0.3
  emcdnc = sulph ** term
  emcdnc = emcdnc * 66. * 1.e+06/rhoa
  !
end subroutine cdncem
