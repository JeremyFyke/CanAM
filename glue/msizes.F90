!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module msizes
  !=======================================================================
  !     * aug 14,2018 - m. lazare. - remove unused iflm.
  !     * nov 1,2017  - j. cole.   - add variables to handle zonal fields
  !     * apr 18,2015 - f. majaess.- add "ntlkd" definition to better
  !     *                            handle no lake tiles in trinfo10
  !     *                            namelists.
  !     * feb 12,2015 - m. lazare. - add tiling dimensions based on
  !                                  namelist output (for gcm18+).
  !     *                          - remove ilevp2 (unused), backstitched.
  !     * dec 15,2003 - m. lazare. - parms13b split into msizes,psizes.
  !     * dec 10,2003 - m. lazare. - nintsw now hard-coded.
  !     *                          - $nnode$ -> $nnode_a$.
  !     *                          - ntracn,ntraca added.
  !     *                          - ntraca used instead of ntrac in nlev1e.
  !     * dec 03,2003 - l. solheim - consolodation of "parmsub" parameters
  !                                  into a single module
  !=======================================================================
  !
  implicit none

  !     * number of tracers
  integer :: ntrac
  integer :: ntraca
  integer :: ntracn
  !
  !     * number of mosaic tiles per grid cell and
  !     * total number of tiles.
  !
  integer :: ntld
  integer :: ntlk
  integer :: ntwt
  integer :: im
  integer :: ntlkd

  !     * number of model levels
  integer :: ilev
  integer :: ilevp1
  integer :: ilevp2
  integer :: klev
  !     * number of moisture levels
  integer :: levs

  !
  integer :: ip0j

  !     * physics "latitude" dimension
  integer :: ilg
  !
  !     * physics tile gathered array dimension
  !
  integer :: ilgl
  integer :: ilgk
  integer :: ilgw
  integer :: ilgm

  !
  !     * ctem parameters from base file.
  !
  !
  !     lndcvrmod ! = 12345 means continuously update land cover
  !                   from 1850 to 2100
  !               ! = 1990 or any other year means use land cover
  !               !   for july of that year all the time.
  !
  !     lndcvr_offset ! = offset to add to model year to get calendar
  !                   !   year to use for land cover when lndcvrmod = 12345
  !
  integer :: lndcvrmod
  integer :: lndcvr_offset

  real :: ptoit
end module msizes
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
