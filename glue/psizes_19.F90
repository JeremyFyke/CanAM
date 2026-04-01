!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

module psizes_19
  !=======================================================================
  !     * feb 18/2018 - m.lazare.    new support for ioztyp=6 for cmip6.
  !     * aug 11,2017 - m.lazare.    add size definitions for cslm.
  !     * aug 07,2017 - m.lazare.    initial git version.
  !     * mar 04,2016 - m.lazare.    new working version for gcm19:
  !     *                            - add sizes related to ictem+1.
  !     *                            - lon replaced by lonp.
  !     * feb 12,2015 - m.lazare.    previous version for gcm18:
  !     *                            - remove definition of im and ilgm.
  !     *                              these are now calculated in new
  !     *                              msizes, consistantly with new
  !     *                              generalized tiling.
  !     * jul 13,2013 - m.lazare/    new version for gcm17:
  !     * jul 13,2013 - e. chan/     - added parameters for class mosaic tiles.
  !     *               k.vonsalzen. - moved soil layer definitions from
  !     *                              class driver.
  !     *                            - added new sizes for pam (msgt,msgp1,msgp2).
  !     * may 08/2012 - j.cole.      previous version psizes_16 for gcm16:
  !     *                            - define value for max_sam, the
  !     *                              maximum number of samples that will
  !     *                              be taken in the mcica computations.
  !     * may 05/2010 - j.cole/      previous version psizes_15i for gcm15i:
  !     *               k.vonsalzen/ - "use_mcica" and/or "use_cosp" cpp
  !     *               v.arora.       directives replace isccpsim" update
  !     *                              directive.
  !     *                            - define ictem and nol2pfts parameters
  !     *                              for ctem.
  !     *                            - define parameter levair, the number
  !     *                              of aircraft emissions levels.
  !     *                            - define parameter levozc, the number
  !     *                              of levels in the randel historical
  !     *                              ozone dataset.
  !     *                            - radforce update directive changed
  !     *                              to cpp.
  !     *                            - use_mcica and use_cosp cpp directives
  !     *                              changed to lower case.
  !     * feb 22/2009 - j.cole.      previous version psizes_15h for gcm15h:
  !     *                            - now using decorrelation lengths
  !     *                              for cloud overlap (ioverlap=2).
  !     * apr 21/2008 - l.solheim.   previous version psizes_15g for gcm15g:
  !     * apr 10/2008 - m.lazare/    - add "radforce" section.
  !     *               j.cole.      - modify expression for ilenphs.
  !     *                            - add levwf parameter statement for
  !     *                              aerocom emissions.
  !     *                            - revised mcica/isccpsim paramater
  !     *                              statements.
  !     *                            - cleaned-up workspace in new inparms_15g.
  !     * feb 07/2007 - m.lazare/    previous version psizes_15f for gcm15f:
  !     *               j.cole.      - modify abort condition to allow ioztyp=3.
  !     *                            - add sizes for isccp simulator.
  !     * may 31/2006 - m.lazare.    - remove calculation of iwrkph and iva,
  !     *                              since are no longer needed with all
  !     *                              associated workspace removed for this
  !     *                              new version.
  !     * dec 15/2005 - k.vonsalzen. previous version psizes_15d for gcm15d/e:
  !     *                            - ntracnc augmented by two (for two
  !     *                              momentum components).
  !     *                            - iwrkc augmented by one grid slice
  !     *                              for added convection internal
  !     *                              work array.
  !     * may 15/2004 - l.solheim. previous version psizes_15b for gcm15b/c.
  !=======================================================================
  !
  use msizes
  implicit none
  !.....land surface (class)
  !
  !     * number of distinct canopy types in class
  integer, parameter :: ican = 4
  integer, parameter :: icanp1 = ican + 1
  !
  !     * number of soil layers in classic
  !
  integer, parameter  :: ignd_20 = 20
  real, target, dimension(ignd_20) :: delz_20 = (/0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 3.0, 5.0, 10.0, 20.0, 20.0/)
  real, target, dimension(ignd_20) :: zbot_20 = (/0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.6, 2.2, 3.0, 4.0, 7.0, 12.0, 22.0, 42.0, 62.0/)
  !
  !     * number of soil layers in class/ctem
  !
  integer, parameter :: ignd_3 = 3
  real, target, dimension(ignd_3) :: delz_3 = (/0.10,0.25,3.75/)
  real, target, dimension(ignd_3) :: zbot_3 = (/0.10,0.35,4.10/)
  !
  integer :: ignd
  real, pointer, dimension(:) :: delz, zbot
  !
  !     * number of vegetation types
  !
  integer, parameter :: ictem = 9
  integer, parameter :: ictemp1 = ictem + 1
  integer, parameter :: ictemp2 = ictem + 2 ! iccp2 in classicParams (classic)

  integer, dimension(4), parameter :: nol2pfts = (/ 2, 3, 2, 2 /)
  integer, parameter :: l2max = 3
  !
  integer, parameter :: nslopes = 8
  !
  !     * maximum number of lake levels in cslm.
  !
  integer, parameter :: nlklm_200 = 200
  integer, parameter :: nlklm_10  = 10
  integer :: nlklm
  integer, parameter :: igl = 1
  !
  !     * gathered array sizes.
  !
  integer :: ilglc
  integer :: ilgim

  !.....ozone

  !     * switch for input ozone distribution
  integer :: ioztyp

  !     * number of ozone levels
  integer :: levoz

  !     * number of levels in randel ozone dataset
  integer, parameter :: levozc = 24

  !...Oxidants

  !   * switch for input oxidants distribution
  integer :: ioxtyp

  !   * number of oxidants levels
  integer :: levox

  !.....stratospheric aerosols
  !     * number of levels in ethz stratospheric aerosols dataset
  integer :: levsa = 1

  !.....radiation - Index of topmost layer for full l/w radiation.
  integer :: lev1 = 1

  !     * number of spectral intervals in shortwave radiation code
  integer, parameter :: nbs = 4

  !     * number of spectral intervals in longwave radiation code
  integer, parameter :: nbl = 9


  !     * number of windfires and open burning levels
  integer, parameter :: levwf = 6
  !     * number of aircraft emission levels
  integer, parameter :: levair = 25

  ! nxloc => number of subcolumns to use for mcica
  ! nxloc_cosp => number of subcolumns to use for COSP
  integer :: nxloc = 1
  integer :: nxloc_cosp = 1
  
!NOTE: The following 3 variables (nrfp, levrf, and max_sam) are not paramaters,
!      but initial value; they can and will be reset in the rad_force2 module
!      if radiative forcing is enabled
  !--- number of radiative forcing perturbations employed
  integer :: nrfp = 1

  !--- number of levels in diagnostic output fields for radiative forcing.
  integer :: levrf = 1

  ! potential maximum number of samples that will be taken in the mcica computations
  integer :: max_sam = 1

! define the pdf to use for the horizontal variability of cloud condensate
! idist = 1 use beta distribution
! idist = 2 use gamma distribution
   integer, parameter :: idist = 2

! ioverlap = 0 => maximum-random overlap of clouds (cccma)
! ioverlap = 1 => maximum-random overlap of clouds (geleyn and hollingsworth)
! ioverlap = 2 => set overlap using decorrelation lengths
   integer, parameter :: ioverlap = 2

! horizontal variability flag for cloud generator
! ipph = 0 => homogeneous clouds
! ipph = 1 => inhomogeneous clouds
   integer, parameter :: ipph = 1

! ipph_re = 0 => homogeneous effective radius in clouds
! ipph_re = 1 => inhomogeneous effective radius in clouds
! ivers = 1, 2 or 3 => sets the level of mcica noise (1 clds (most noise), 2 spec, 3 ref (least noise))
   integer, parameter :: ipph_re = 0
   integer, parameter :: ivers = 1

   integer :: izpblt  ! Number of diagnostic PBL thermodynamic state levels
   integer :: izpblm  ! Number of diagnostic PBL momentum state levels

contains

end module psizes_19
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
