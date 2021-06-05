subroutine grvstl(pedndt,pedmdt,pidfdt,pidndt,pidmdt,penum,pemas, &
                  pen0,pephi0,pepsi,pephis0,pedphi0,peddn, &
                  pewetrc,pifrc,pinum,pimas,pin0,piphi0, &
                  pipsi,piphis0,pidphi0,piddn,piwetrc, &
                  t,p,dp,rhoa,grav,dt,ilga,leva)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     gravitational settling of aerosol particles. it is necessary
  !     to provide consistent representations of the aerosol size
  !     distributions in terms of number and mass concentrations,
  !     pla parameters, and dry particle density as input to this subroutine.
  !
  !     history:
  !     --------
  !     * feb 19/2010 - k.vonsalzen   correct pifrcs
  !     * mar 26/2007 - k.vonsalzen   modified for ext. and int. mixed
  !                                   aerosol species
  !     * dec 11/2005 - k.vonsalzen   new.
  !
  !     ************************ index of variables **********************
  !
  !     primary input/output variables (argument list):
  !
  ! i   dp       difference in air pressure between bottom and top of grid
  !              cell (pa)
  ! i   dt       time step (sec)
  ! i   grav     gravtiational accelaration (m/s2)
  ! i   ilga     number of grid points in horizontal direction
  ! i   leva     number of grid pointa in vertical direction
  ! i   p        air pressure (pa)
  ! i   peddn    density of dry aerosol particle (kg/m3), ext. mixture
  ! o   pedmdt   mass tendency (kg/kg/sec), ext. mixture
  ! o   pedndt   number tendency (1/kg/sec), ext. mixture
  ! i   pedphi0  section width, ext. mixture
  ! i   pemas    aerosol mass concentration (kg/kg), ext. mixture
  ! i   pen0     1st pla size distribution parameter (amplitude), ext.
  !              mixture
  ! i   penum    aerosol number concentration (1/kg), ext. mixture
  ! i   pephi0   3rd pla size distribution parameter (mode size), ext.
  !              mixture
  ! i   pephis0  particle size at the lower section boundary, ext. mixture
  ! i   pepsi    2nd pla size distribution parameter (width), ext. mixture
  ! i   pewetrc  total/wet paricle radius (m), ext. mixture
  ! i   piddn    density of dry aerosol particle (kg/m3), int. mixture
  ! o   pidfdt   aerosol species mass fraction tendency (1/sec), int.
  !              mixture
  ! o   pidmdt   mass tendency (kg/kg/sec), int. mixture
  ! o   pidndt   number tendency (1/kg/sec), int. mixture
  ! i   pidphi0  section width, int. mixture
  ! i   pifrc    aerosol species mass fraction
  ! i   pimas    aerosol mass concentration (kg/kg), int. mixture
  ! i   pin0     1st pla size distribution parameter (amplitude), int.
  !              mixture
  ! i   pinum    aerosol number concentration (1/kg), int. mixture
  ! i   piphi0   3rd pla size distribution parameter (mode size), int.
  !              mixture
  ! i   piphis0  particle size at the lower section boundary, int. mixture
  ! i   pipsi    2nd pla size distribution parameter (width), int. mixture
  ! i   piwetrc  total/wet paricle radius (m), int. mixture
  ! i   rh       relative humidity (dimensionless)
  ! i   t        air temperature (k)
  !
  !     secondary input/output variables (via modules and common blocks):
  !
  ! i   isaext   number of aerosol tracers, ext. mixture
  ! i   isaint   number of aerosol tracers, int. mixture
  ! i   kint     number of internally mixed aerosol types, int. mixture
  ! i   ytiny    smallest valid number
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  real, intent(in) :: dt
  real, intent(in) :: grav
  integer :: is
  integer :: it
  integer :: l
  !
  real, intent(out), dimension(ilga,leva,isaext) :: pedndt !<
  real, intent(out), dimension(ilga,leva,isaext) :: pedmdt !<
  real, intent(out), dimension(ilga,leva,isaint) :: pidndt !<
  real, intent(out), dimension(ilga,leva,isaint) :: pidmdt !<
  real, intent(out), dimension(ilga,leva,isaint,kint) :: pidfdt !<
  real, intent(in), dimension(ilga,leva,isaext) :: pen0 !<
  real, intent(in), dimension(ilga,leva,isaext) :: pephi0 !<
  real, intent(in), dimension(ilga,leva,isaext) :: pepsi !<
  real, intent(in), dimension(ilga,leva,isaext) :: pewetrc !<
  real, intent(in), dimension(ilga,leva,isaext) :: peddn !<
  real, intent(in), dimension(ilga,leva,isaext) :: pephis0 !<
  real, intent(in), dimension(ilga,leva,isaext) :: pedphi0 !<
  real, intent(in), dimension(ilga,leva,isaext) :: penum !<
  real, intent(in), dimension(ilga,leva,isaext) :: pemas !<
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !<
  real, intent(in), dimension(ilga,leva,isaint) :: pin0 !<
  real, intent(in), dimension(ilga,leva,isaint) :: piphi0 !<
  real, intent(in), dimension(ilga,leva,isaint) :: pipsi !<
  real, intent(in), dimension(ilga,leva,isaint) :: piwetrc !<
  real, intent(in), dimension(ilga,leva,isaint) :: piddn !<
  real, intent(in), dimension(ilga,leva,isaint) :: piphis0 !<
  real, intent(in), dimension(ilga,leva,isaint) :: pidphi0 !<
  real, intent(in), dimension(ilga,leva,isaint) :: pinum !<
  real, intent(in), dimension(ilga,leva,isaint) :: pimas !<
  real, intent(in), dimension(ilga,leva) :: t !<
  real, intent(in), dimension(ilga,leva) :: rhoa !<
  real, intent(in), dimension(ilga,leva) :: dp !<
  real, intent(in), dimension(ilga,leva) :: p !<
  integer, intent(in) :: ilga !<
  integer, intent(in) :: leva !<
  !
  real, allocatable, dimension(:,:,:) :: pefn !<
  real, allocatable, dimension(:,:,:) :: pefm !<
  real, allocatable, dimension(:,:,:) :: pegsvdn !<
  real, allocatable, dimension(:,:,:) :: pegsvdm !<
  real, allocatable, dimension(:,:,:) :: pifn !<
  real, allocatable, dimension(:,:,:) :: pifm !<
  real, allocatable, dimension(:,:,:) :: pigsvdn !<
  real, allocatable, dimension(:,:,:) :: pigsvdm !<
  real, allocatable, dimension(:,:,:,:) :: pifms !<
  real, allocatable, dimension(:,:,:,:) :: pidmdts !<
  real, allocatable, dimension(:,:,:,:) :: pimass !<
  real, allocatable, dimension(:,:,:,:) :: pifrcs !<
  real, allocatable, dimension(:,:) :: pesfn !<
  real, allocatable, dimension(:,:) :: pesfm !<
  real, allocatable, dimension(:,:) :: pisfn !<
  real, allocatable, dimension(:,:) :: pisfm !<
  real, allocatable, dimension(:,:,:) :: pisfms !<
  real, allocatable, dimension(:,:,:) :: pimasst !<
  real, dimension(ilga,leva) :: amu !<
  real, dimension(ilga,leva) :: amfp !<
  real, dimension(ilga,leva) :: term1 !<
  real, dimension(ilga,leva) :: vcfl !<
  logical, parameter :: ksrmv = .true. ! surface removal
  !
  !-----------------------------------------------------------------------
  !     * allocate work space.
  !
  if (isaext > 0) then
    allocate(pefn   (ilga,leva,isaext))
    allocate(pefm   (ilga,leva,isaext))
    allocate(pegsvdn(ilga,leva,isaext))
    allocate(pegsvdm(ilga,leva,isaext))
    allocate(pesfn  (ilga,isaext))
    allocate(pesfm  (ilga,isaext))
  end if
  if (isaint > 0) then
    allocate(pifrcs (ilga,leva,isaint,kint))
    allocate(pimass (ilga,leva,isaint,kint))
    allocate(pidmdts(ilga,leva,isaint,kint))
    allocate(pifms  (ilga,leva,isaint,kint))
    allocate(pimasst(ilga,leva,isaint))
    allocate(pisfms (ilga,isaint,kint))
    allocate(pifn   (ilga,leva,isaint))
    allocate(pifm   (ilga,leva,isaint))
    allocate(pigsvdn(ilga,leva,isaint))
    allocate(pigsvdm(ilga,leva,isaint))
    allocate(pisfn  (ilga,isaint))
    allocate(pisfm  (ilga,isaint))
  end if
  !
  !-----------------------------------------------------------------------
  !     * dynamic viscosity of air.
  !
  term1 = sqrt(t)
  term1 = term1 * t
  amu = 145.8 * 1.e-8 * term1/(t + 110.4)
  !
  !     * mean free path (k.v. beard, 1976) and cunningham slip
  !     * correction factor.
  !
  term1 = sqrt(t/293.15)
  amfp = 6.54e-8 * (amu/1.818e-5) * (1.013e5/p) * term1
  !
  !-----------------------------------------------------------------------
  !     * maximum fall velocity according to cfl criterion.
  !
  vcfl = .999 * dp/(rhoa * grav * dt)
  !
  !-----------------------------------------------------------------------
  !     * terminal fall velocities.
  !
  if (isaext > 0) &
      call gspar(pegsvdn,pegsvdm,rhoa,vcfl,amu,amfp,penum,pemas,pen0, &
      pephi0,pepsi,pephis0,pedphi0,peddn,pewetrc, &
      pedryrc,grav,ilga,leva,isaext)
  if (isaint > 0) &
      call gspar(pigsvdn,pigsvdm,rhoa,vcfl,amu,amfp,pinum,pimas,pin0, &
      piphi0,pipsi,piphis0,pidphi0,piddn,piwetrc, &
      pidryrc,grav,ilga,leva,isaint)
  !
  !-----------------------------------------------------------------------
  !     * tracer fluxes at grid cell interfaces.
  !
  l = leva
  do is = 1,isaext
    pesfn(:,  is) = rhoa(:,l) * pegsvdn(:,l,is) * penum(:,l,is)
    pefn (:,:,is) = rhoa(:,:) * pegsvdn(:,:,is) * penum(:,:,is)
    pesfm(:,  is) = rhoa(:,l) * pegsvdm(:,l,is) * pemas(:,l,is)
    pefm (:,:,is) = rhoa(:,:) * pegsvdm(:,:,is) * pemas(:,:,is)
  end do
  l = leva
  do is = 1,isaint
    pisfn(:,  is) = rhoa(:,l) * pigsvdn(:,l,is) * pinum(:,l,is)
    pifn (:,:,is) = rhoa(:,:) * pigsvdn(:,:,is) * pinum(:,:,is)
    do it = 1,kint
      pisfms(:,  is,it) = rhoa(:,l) * pigsvdm(:,l,is) &
                          * pifrc(:,l,is,it) * pimas(:,l,is)
      pifms (:,:,is,it) = rhoa(:,:) * pigsvdm(:,:,is) &
                          * pifrc(:,:,is,it) * pimas(:,:,is)
    end do
  end do
  !
  !-----------------------------------------------------------------------
  !     * tendencies from upstream calculations.
  !
  do is = 1,isaext
    l = 1
    pedndt(:,l,is) = grav * ( - pefn(:,l,is))/dp(:,l)
    pedmdt(:,l,is) = grav * ( - pefm(:,l,is))/dp(:,l)
    do l = 2,leva - 1
      pedndt(:,l,is) = grav * (pefn(:,l - 1,is) - pefn(:,l,is))/dp(:,l)
      pedmdt(:,l,is) = grav * (pefm(:,l - 1,is) - pefm(:,l,is))/dp(:,l)
    end do
  end do
  do is = 1,isaint
    l = 1
    pidndt(:,l,is) = grav * ( - pifn(:,l,is))/dp(:,l)
    do it = 1,kint
      pidmdts(:,l,is,it) = grav * ( - pifms(:,l,is,it))/dp(:,l)
    end do
    do l = 2,leva - 1
      pidndt(:,l,is) = grav * (pifn(:,l - 1,is) - pifn(:,l,is))/dp(:,l)
      do it = 1,kint
        pidmdts(:,l,is,it) = &
                             grav * (pifms(:,l - 1,is,it) - pifms(:,l,is,it))/dp(:,l)
      end do
    end do
  end do
  !
  !-----------------------------------------------------------------------
  !     * surface removal. note that this part should be included in
  !     * the parameterization of dry deposition in later model versions !
  !
  if (ksrmv) then
    l = leva
    do is = 1,isaext
      pedndt(:,l,is) = grav * (pefn(:,l - 1,is) - pesfn(:,is))/dp(:,l)
      pedmdt(:,l,is) = grav * (pefm(:,l - 1,is) - pesfm(:,is))/dp(:,l)
    end do
    do is = 1,isaint
      pidndt(:,l,is) = grav * (pifn(:,l - 1,is) - pisfn(:,is))/dp(:,l)
      do it = 1,kint
        pidmdts(:,l,is,it) = &
                             grav * (pifms(:,l - 1,is,it) - pisfms(:,is,it))/dp(:,l)
      end do
    end do
  end if
  !
  !-----------------------------------------------------------------------
  !     * new mass concentrations for internally mixed aerosol after
  !     * gravitational settling.
  !
  if (isaint > 0) then
    do it = 1,kint
      pimass(:,:,:,it) = pifrc(:,:,:,it) * pimas(:,:,:) &
                         + dt * pidmdts(:,:,:,it)
    end do
    do it = 1,kint
      pimasst = sum(pimass,dim = 4)
      where (pimasst > max(pimass(:,:,:,it)/ylarge,ytiny) )
        pifrcs(:,:,:,it) = pimass(:,:,:,it)/pimasst
      else where
        pifrcs(:,:,:,it) = pifrc(:,:,:,it)
      end where
    end do
    pidmdt = (pimasst - pimas)/dt
    pidfdt = (pifrcs - pifrc)/dt
  end if
  !
  !-----------------------------------------------------------------------
  !     * deallocate work space.
  !
  if (isaext > 0) then
    deallocate(pefn)
    deallocate(pefm)
    deallocate(pegsvdn)
    deallocate(pegsvdm)
    deallocate(pesfn)
    deallocate(pesfm)
  end if
  if (isaint > 0) then
    deallocate(pifrcs)
    deallocate(pimass)
    deallocate(pidmdts)
    deallocate(pifms)
    deallocate(pimasst)
    deallocate(pisfms)
    deallocate(pifn)
    deallocate(pifm)
    deallocate(pigsvdn)
    deallocate(pigsvdm)
    deallocate(pisfn)
    deallocate(pisfm)
  end if
  !
end subroutine grvstl
