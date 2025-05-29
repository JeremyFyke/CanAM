!> \file
!> \brief Coordinates calculation of dust emission flux.
!!
!! @author R. Digby, Y. Peng, K. von Salzen
!
subroutine dustemibulk(xemis, esdrow, esdarow, esdcrow, esdxrow, dmskrow, xtradust, &
                       ustarbs, zspdsbs, flndrow, bsfrac, gtrow, smfrac, fnrol,     &
                       suz0row, spotrow, st01row, st02row, st03row, st04row,        &
                       st06row, st13row, st14row, st15row, st16row, st17row,        &
                       pressg, dshj, ilg, il1, il2, ilev, ntrac, ztmst, idua, iduc)
  !
  !     * this routine calculates the surface dust emission flux
  !     * in accumulation and coarse modes
  !
  use duparm, only : nsoils, nbins,  &
                     imin_fine, imax_fine, &
                     imin_coarse, imax_coarse
                     
  use sdphys, only : grav
  !
  implicit none
  !
  integer, intent(in) :: il1
  integer, intent(in) :: il2
  integer, intent(in) :: ilev
  integer, intent(in) :: ilg
  integer, intent(in) :: idua
  integer, intent(in) :: iduc
  integer, intent(in) :: ntrac
  logical, intent(in) :: xtradust
  real,    intent(in) :: ztmst
  !
  !      * i/o fields.
  !
  real, intent(in), dimension(ilg) :: ustarbs !< wind friction velocity [m/s]
  real, intent(in), dimension(ilg) :: zspdsbs !< surface wind speed including gustiness enhancement [m/s]
  real, intent(in), dimension(ilg) :: flndrow !< land fraction [dimensionless]
  real, intent(in), dimension(ilg) :: bsfrac  !< bare bare soil fraction [dimensionless]
  real, intent(in), dimension(ilg) :: gtrow   !< instantaneous ground temperature [K]  
  real, intent(in), dimension(ilg) :: smfrac  !< soil moisture [???]
  real, intent(in), dimension(ilg) :: fnrol   !< snow cover [???]
  !   
  real, intent(in), dimension(ilg)      :: pressg !< 
  real, intent(in), dimension(ilg,ilev) :: dshj !< 
  ! 
  real, intent(in), dimension(ilg) :: suz0row !< climatological surface roughness length [cm]
  real, intent(in), dimension(ilg) :: spotrow !< fraction of paleo lake bed soils in gridcell [dimensionless] 
  real, intent(in), dimension(ilg) :: st01row !< fraction of soil type 1 in gridcell [dimensionless]
  real, intent(in), dimension(ilg) :: st02row !< fraction of soil type 2 in gridcell [dimensionless]
  real, intent(in), dimension(ilg) :: st03row !< fraction of soil type 3 in gridcell [dimensionless]
  real, intent(in), dimension(ilg) :: st04row !< fraction of soil type 4 in gridcell [dimensionless]
  real, intent(in), dimension(ilg) :: st06row !< fraction of soil type 6 in gridcell [dimensionless]
  real, intent(in), dimension(ilg) :: st13row !< fraction of soil type 13 in gridcell [dimensionless]
  real, intent(in), dimension(ilg) :: st14row !< fraction of soil type 14 in gridcell [dimensionless]
  real, intent(in), dimension(ilg) :: st15row !< fraction of soil type 15 in gridcell [dimensionless]
  real, intent(in), dimension(ilg) :: st16row !< fraction of soil type 16 in gridcell [dimensionless]
  real, intent(in), dimension(ilg) :: st17row !< fraction of soil type 17 in gridcell [dimensionless]
  !
  real, intent(out), dimension(ilg) :: esdrow  !< dust emission flux, all sizes [kg/m2/s]
  real, intent(out), dimension(ilg) :: esdarow !< dust emission flux, fine mode [kg/m2/s]
  real, intent(out), dimension(ilg) :: esdcrow !< dust emission flux, coarse mode [kg/m2/s]
  real, intent(out), dimension(ilg) :: esdxrow !< dust emission flux, xtracoarse mode (not included in vert flux) [kg/m2/s]
  real, intent(out), dimension(ilg) :: dmskrow !< dust emission mask: is this gridcell a potential source? [dimensionless]
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xemis !< tracer MRs [kg/kg]

  ! 
  !  internal work fields
  !
  real, dimension(nbins) :: uth !< threshold wind friction vel for a smooth dry surface [cm/s]
  real, dimension(nsoils,nbins) :: mrel !< mass distribution of each soil type [dimensionless]
  real, dimension(nsoils,nbins) :: mcum !< cumulative mass distribution of each soil type [dimensionless]
  real, dimension(nsoils,nbins) :: srel !< "relative surface" distribution of each soil type [dimensionless]
  !
  real, dimension(ilg,nbins) :: fluxdist !< size-resolved dust flux [g/cm2/s]
  real, dimension(ilg) :: flux_ai !< fine mode dust flux [kg/m2/s]
  real, dimension(ilg) :: flux_ci !< coarse mode dust flux [kg/m2/s]
  real, dimension(ilg) :: flux_xi !< ultracoarse mode dust flux [kg/m2/s]
  !
  real :: il
  real :: fac

  real :: num_samples
  !
  !  call duinit: calculate inputs for dust emission
  !  only needs to be done once/run but is alas done every timestep
  !
  call duinit(uth, mrel, mcum, srel)

  !
  !  call dustflux: calculate emission flux per gridcell in 192 size bins.
  !  Results are in cgs account for barefrac but not flnd.
  !
    
  call dustflux(fluxdist, uth, mrel, mcum, srel, dmskrow,                & 
                ustarbs, zspdsbs, flndrow, bsfrac, gtrow, smfrac, fnrol, &
                suz0row, spotrow, st01row, st02row, st03row, st04row,    &
                st06row, st13row, st14row, st15row, st16row, st17row,    &
                ilg)
  !    
  !  scale flux by land fraction;
  !  convert from cgs [g/cm2/s] to si [kg/m2/s]
  !
  do il = il1, il2
    fluxdist(il,:) = fluxdist(il,:) * flndrow(il) * 10.
  end do

  !  
  !  Divide flux distribution (fluxdust) into fine and coarse modes 
  !  for the bulk scheme. 
  !  Currently also calculate flux_xi which is the non-emitted flux
  !  (for diagnostic purposes during development, will remove).
  !

  do il = il1, il2
    flux_ai(il) = sum(fluxdist(il, imin_fine : imax_fine))
    flux_ci(il) = sum(fluxdist(il, imin_coarse : imax_coarse))
    flux_xi(il) = sum(fluxdist(il, imax_coarse : nbins))
  end do


  ! output arrays
  
  if (xtradust) then
    esdarow(:) = 0.
    esdcrow(:) = 0.
    esdxrow(:) = 0.
    esdrow(:) = 0.
  end if 
  
  do il = il1, il2
    ! 
    ! update xemis (converting from flux to change in mixing ratio)
    ! we are in SI units now so grav can be used as-is.
    fac = ztmst * grav / (dshj(il,ilev) * pressg(il))
    xemis(il,ilev,idua) = xemis(il,ilev,idua) + flux_ai(il) * fac
    xemis(il,ilev,iduc) = xemis(il,ilev,iduc) + flux_ci(il) * fac
    !
    ! save diagnostic fluxes
    if (xtradust) then
      esdarow(il) = flux_ai(il)
      esdcrow(il) = flux_ci(il)
      esdxrow(il) = flux_xi(il)
      esdrow(il)  = esdarow(il) + esdcrow(il)
    end if 
  end do 

  return
end subroutine dustemibulk
!> \file
