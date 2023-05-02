module hydcon
  !     * feb 09, 2015 - d.verseghy. new version for gcm18 and class 3.6:
  !     *                            - modify value for tcsand.
  !     * jan 06, 2010 - e. chan     previous version hydcon4 for class 3.5.
  !     *                            - changed hcpice from 1.96e6 to 1.9257e6.
  !     *                            - added new constants and common blocks.
  !     *                            - shortened class4 common block consistent
  !     *                              with new class version.
  !     * jun 12, 2005 - m.lazare.   previous version hydcon3 for gcm15f/g/h/i:
  !     *                            - "DELT" passed through call instead
  !     *                              of using "TIMES" common block (only
  !     *                              used to read delt).
  !     * april 11, 2001 - m.lazare. previous version hydcon.
  !     *                            defines constants in common blocks
  !     *                            at start of model, used in class.
  !     *                            this is called at the beginning of
  !     *                            a model job, in section 0, and
  !     *                            applies for model versions gcm12
  !     *                            through gcm15.
  !
  use phys_consts,    only : grav, rgas, rgasv, tfrez, sbc, cpres, pi, vkc, vmin
  use phys_parm_defs, only : ct => ap_ct
  implicit none

  !     * class parameters:

  real, parameter :: tcw    = 0.57
  real, parameter :: tcice  = 2.24
  real, parameter :: tcsand = 2.5
  real, parameter :: tcfine = 2.5
  real, parameter :: tcom   = 0.25

  real, parameter :: tcdrys = 0.275
  real, parameter :: rhosol = 2.65e3
  real, parameter :: rhoom  = 1.30e3

  real, parameter :: hcpw   = 4.187e6
  real, parameter :: hcpice = 1.9257e6
  real, parameter :: hcpsol = 2.25e6
  real, parameter :: hcpom  = 2.50e6

  real, parameter :: hcpsnd = 2.13e6
  real, parameter :: hcpfin = 2.38e6
  real, parameter :: sphw   = 4.186e3
  real, parameter :: sphice = 2.10e3
  real, parameter :: sphveg = 2.70e3
  real, parameter :: sphair = cpres

  real, parameter :: rhow   = 1.0e3
  real, parameter :: rhoice = 0.917e3
  real, parameter :: tcglac = 2.24
  real, parameter :: clhmlt = 0.334e6
  real, parameter :: clhvap = 2.501e6

  real, parameter :: zolng  = -4.605
  real, parameter :: zolns  = -6.908
  real, parameter :: zolni  = -6.215
  real, parameter :: zoratg = 3.0

  real, parameter :: alvsi  = 0.95
  real, parameter :: aliri  = 0.73
  real, parameter :: alvso  = 0.05
  real, parameter :: aliro  = 0.30
  real, parameter :: albrck = 0.16

  real, parameter :: delta  = 0.608
  real, parameter :: as     = 12.0
  real, parameter :: asx    = 4.7
  real, parameter :: angmax = 0.85

  real, parameter :: ci     = 40.0
  real, parameter :: bs     = 1.0
  real, parameter :: beta   = 1.0
  real, parameter :: factn  = 1.2
  real, parameter :: hmin   = 40

  real, dimension(18,4,2), parameter ::  growyr = reshape(  &
                [213.,213.,213.,213.,213.,213.,0.,0.,0.,    &
                0.,0.,0., 75.,106.,136.,167.,167.,167.,     &
                273.,273.,273.,273.,273.,273.,0.,0.,0.,     &
                0.,0.,0.,135.,166.,196.,196.,196.,196.,     &
                121.,121.,121.,121.,121.,121.,0.,0.,0.,     &
                0.,0.,0.,275.,244.,214.,214.,214.,214.,     &
                151.,151.,151.,151.,151.,151.,0.,0.,0.,     &
                0.,0.,0.,305.,274.,244.,244.,244.,244.,     &
                213.,213.,213.,213.,213.,213.,0.,0.,0.,     &
                0.,0., 75.,106.,136.,167.,167.,167.,167.,   &
                273.,273.,273.,273.,273.,273.,0.,0.,0.,     &
                0.,0.,135.,166.,196.,196.,196.,196.,196.,   &
                121.,121.,121.,121.,121.,121.,0.,0.,0.,     &
                0.,0.,275.,244.,214.,214.,214.,214.,214.,   &
                151.,151.,151.,151.,151.,151.,0.,0.,0.,     &
                0.,0.,305.,274.,244.,244.,244.,244.,244. ], &
                [18,4,2])
  !
  real, dimension(4), parameter :: zorat    = [1.0, 1.0, 1.0, 1.0]
  real, dimension(4), parameter :: canext   = [-0.5, -1.5, -0.8, -0.8]
  real, dimension(4), parameter :: xleaf    = [0.0247, 0.0204, 0.0456, 0.0456]
  real, dimension(3), parameter :: thporg   = [0.93, 0.88, 0.83]
  real, dimension(3), parameter :: throrg   = [0.275, 0.620, 0.705]
  real, dimension(3), parameter :: thmorg   = [0.04, 0.15, 0.22]
  real, dimension(3), parameter :: borg     = [2.7, 6.1, 12.0]
  real, dimension(3), parameter :: psisorg  = [0.0103, 0.0102, 0.0101]
  real, dimension(3), parameter :: grksorg  = [2.8e-4, 2.0e-6, 1.0e-7]
!
!     * define lake parameters.
!
  real, parameter :: emsw = 0.97
  real, parameter :: dhmax = 2.0
  real, parameter :: dumax = 0.1

  real, parameter :: tkecn = 1.33
  real, parameter :: tkecf = 0.25
  real, parameter :: tkece = 1.15
  real, parameter :: tkecs = 0.20
  real, parameter :: tkecl = 0.2350

  real, parameter :: hdpthmin = 0.5
  real, parameter :: tkemin   = 1.0e-12
  real, parameter :: delmax   = 5.0
  real, parameter :: delmin   = 0.5
  real, parameter :: delzlk   = 0.5       ! layer depth below skin layer
  real, parameter :: delskin  = 0.05      ! depth of skin layer
  !
  !==================================================================
end module hydcon
