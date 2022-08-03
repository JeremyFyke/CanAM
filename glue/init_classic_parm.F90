!>\file
!>\brief Get CLASSIC run parameters and options.
!!
!! @author E. Chan
!

subroutine init_classic_parm(phys_parm_iu)
  !***********************************************************************
  ! Read in CLASSIC run parameters and job options from namelists. 
  ! (PHYS_PARM for now).
  !
  ! Input
  !   integer   phys_parm_iu ...PHYS_PARM file unit number 
  !
  !***********************************************************************

  ! To avoid name conflicts between CanAM and CLASSIC modules, variables
  ! with the same name are referenced locally from CanAM modules with
  ! an underscore appended to the name.

  use psizes_19, only : ican_ => ican, ictem, l2max_ => l2max, &
                        icanp1, ictemp1, ictemp2, ignd_ => ignd, 
                        ilg_ => ilg, ntld, ilgm, nbs_ => nbs
  use times_mod, only : delt_ => delt

  use classicParams, only ; ican, icc, l2max, icp1, iccp1, iccp2, ignd, nlat, nmos, ilg, nbs, &
                            readInParams
  use readJobOpts,   only : readOptions

  implicit none

  !--- Input
  integer,   intent(in) :: phys_parm_iu !<PHYS_PARM file unit number\f$[unit-less]\f$
  !integer*4, intent(in) :: mynode !<Variable description\f$[units]\f$
  !
  !==================================================================
  ! CLASSIC Parameters and Options
  !==================================================================
  !
  !--- Check to ensure that equivalent parameters defined in msizes/psizes_90 
  !    and in classicParams have the same values.
  !    In the future, consider using defining these in one place (e.g. in cppdef_sizes.h).

  ! Number of PFTs considered by the physics subroutines. 
  !ican = 4 
  ! Number of CTEM level PFTs.
  !icc = 9 
  ! Maximum number of level 2 CTEM PFTs. This is the maximum number of CTEM PFTs associated with a single CLASS PFT.
  !l2max = 3 

  if (ican  /= ican_)   call xit2('init_classic_parm',-1)
  if (icc   /= ictem)   call xit2('init_classic_parm',-2)
  if (l2max /= l2max_)  call xit2('init_classic_parm',-3)
  if (icp1  /= icanp1)  call xit2('init_classic_parm',-4)
  if (iccp1 /= ictemp1) call xit2('init_classic_parm',-5)
  if (iccp2 /= ictemp2) call xit2('init_classic_parm',-6)
  if (ignd  /= ignd_)   call xit2('init_classic_parm',-7)
  if (nlat  /= ilg_)    call xit2('init_classic_parm',-8)
  if (nmos  /= ntld)    call xit2('init_classic_parm',-9)
  if (ilg   /= ilgm)    call xit2('init_classic_parm',-10)
  if (nbs   /= nbs_)    call xit2('init_classic_parm',-11)

  !--- Read CLASSIC parameters and job options from namelist(s).
  !    Note that nol2pfts is defined in psizes_19, but CLASSIC will use the definition in readInParams.

  rewind(phys_parm_iu)
  call readInParams(phys_parm_iu)
  rewind(phys_parm_iu)
  call readOptions(phys_parm_iu)

  ! Override delt read in by readInParams with the value read in by ingcm12 (called before this routine).
  ! NB: Set delt here rather than in classic_interface.

  delt = delt_ 

end subroutine init_classic_parm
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
