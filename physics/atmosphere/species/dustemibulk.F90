!> \file
!> \brief Coordinates calculation of dust emission flux.
!!
!! @author R. Digby, Y. Peng, K. von Salzen
!
subroutine dustemibulk(xemis, esdrow, esdarow, esdcrow, esdxrow, fluxdist, xtradust, &
                       flndrow, fact3d, ilg, il1, il2, ilev, ntrac, idua, iduc)
  !
  !     * this routine calculates the surface dust emission flux
  !     * in accumulation and coarse modes
  !
  use duparm, only : nbins, imin_fine, imax_fine, imin_coarse, imax_coarse
                     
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
  !
  !      * i/o fields.
  !
  real, intent(in), dimension(ilg) :: flndrow !< land fraction \f$[dimensionless]\f$
  real, intent(in), dimension(ilg,ilev) :: fact3d   ! scale factor to convert units
  ! 
  real, intent(out), dimension(ilg) :: esdrow  !< dust emission flux, all sizes \f$[kg/m2/s]\f$
  real, intent(out), dimension(ilg) :: esdarow !< dust emission flux, fine mode \f$[kg/m2/s]\f$
  real, intent(out), dimension(ilg) :: esdcrow !< dust emission flux, coarse mode \f$[kg/m2/s]\f$
  real, intent(out), dimension(ilg) :: esdxrow !< dust emission flux, xtracoarse mode (not included in vert flux) \f$[kg/m2/s]\f$
  real, intent(inout), dimension(ilg,nbins) :: fluxdist !< size-resolved dust flux \f$[g/cm2/s]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xemis !< tracer MRs \f$[kg/kg]\f$

  ! 
  !  internal work fields
  !
  real, dimension(ilg) :: flux_ai !< fine mode dust flux \f$[kg/m2/s]\f$
  real, dimension(ilg) :: flux_ci !< coarse mode dust flux \f$[kg/m2/s]\f$
  real, dimension(ilg) :: flux_xi !< ultracoarse mode dust flux \f$[kg/m2/s]\f$
  !
  integer :: il

  real :: num_samples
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
    xemis(il,ilev,idua) = xemis(il,ilev,idua) + flux_ai(il) * fact3d(il,ilev)
    xemis(il,ilev,iduc) = xemis(il,ilev,iduc) + flux_ci(il) * fact3d(il,ilev)
  end do 
  !
  if (xtradust) then
    ! save diagnostic fluxes
    do il = il1, il2
      esdarow(il) = flux_ai(il)
      esdcrow(il) = flux_ci(il)
      esdxrow(il) = flux_xi(il)
      esdrow(il)  = esdarow(il) + esdcrow(il)
    end do
  end if

  return
end subroutine dustemibulk
!> \file
