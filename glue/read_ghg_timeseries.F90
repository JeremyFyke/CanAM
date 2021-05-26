!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
#include "cppdef_config.h"

#ifdef use_spectral
  subroutine read_ghg_timeseries()
  
    ! purpose:
    !
    !-----------------------------------------------------------
    ! read in the greenhouse gas time-series file selected.
    !-----------------------------------------------------------
  
    ! method:
    !
    !-----------------------------------------------------------
    ! read in all data from the specified file.  the expectation
    ! is that the following data will be in the file in the
    ! following order with the following variable names.
    !
    ! it is also assumed that the time-series are "padded" with an
    ! extra points at the beginning and end so the values can be
    ! interpolated.
    !
    ! yrfr - years associated with each time-series as year fractions
    !        i.e., 1990.5
    !  co2 - carbon dioxide
    !  ch4 - methane
    !  n2o - nitrous oxide
    ! ce11 - effective cfc-11
    ! cf11 - cfc-11
    ! cf12 - cfc-12
    ! f113 - cfc-113
    ! f114 - cfc-114
    !-----------------------------------------------------------
  
    use ghgts2_defs
  
    implicit none
  
    ! input
  
    ! output
  
    ! local
  
    ! array
  
    real, dimension(max_ghg_scn) :: wrk !<
    integer :: ibuf(8) !<
    integer :: idat(2*max_ghg_scn) !<
    common /icom/ ibuf,idat
  
    ! scalar
  
    integer :: nughg !<
    integer :: newunit !<
    integer :: nc4to8 !<
  
    logical :: found !<
    logical :: ok !<
  
    ! open the file
  
    inquire(file=ghgts_fn,exist=found)
  
    if (found) then
      nughg=newunit(70)
      open(nughg,file=ghgts_fn,form='UNFORMATTED')
    else
      write(6,*)'FILE GHGTS IS MISSING.'
      call xit('GCM:GHGTS',-1)
    end if
  
    ! read in the time
  
    ghgts_time(:) = 0.0
    call getfld2(nughg,ghgts_time,nc4to8("TIME"),-1,nc4to8("YRFR"), &
                     -1,ibuf,2*max_ghg_scn,ok)
  
    if (.not. ok) call xit('GCM:GHGTS',-2)
  
    if (ibuf(5) > max_ghg_scn) then
      write(6,*) &
          'INCREASE THE VALUE OF MAX_GHG_SCN IN MODULE GHGTS2_DEFS', &
          ' TO AT LEAST ',ibuf(5)
      call xit('GCM:GHGTS',-3)
    end if
  
    ! set the number of timesteps to ibuf(5) for all gases
    ! note that "f11" will cover cfc-11 and effective cfc-11
    n_co2_scn  = ibuf(5)
    n_ch4_scn  = ibuf(5)
    n_n2o_scn  = ibuf(5)
    n_f11_scn  = ibuf(5)
    n_f12_scn  = ibuf(5)
    n_f113_scn = ibuf(5)
    n_f114_scn = ibuf(5)
  
    ! now read in the gases from the file
  
    ! co2
    ghgts_co2(:) = 0.0
    call getfld2(nughg,ghgts_co2,nc4to8("TIME"),-1,nc4to8(" CO2"), &
                     -1,ibuf,2*max_ghg_scn,ok)
  
    if (.not.ok) call xit('GCM:GHGTS',-5)
  
    ! ch4
    ghgts_ch4(:) = 0.0
    call getfld2(nughg,ghgts_ch4,nc4to8("TIME"),-1,nc4to8(" CH4"), &
                     -1,ibuf,2*max_ghg_scn,ok)
  
    if (.not.ok) call xit('GCM:GHGTS',-6)
  
    ! n2o
    ghgts_n2o(:) = 0.0
    call getfld2(nughg,ghgts_n2o,nc4to8("TIME"),-1,nc4to8(" N2O"), &
                     -1,ibuf,2*max_ghg_scn,ok)
  
    if (.not.ok) call xit('GCM:GHGTS',-5)
  
    ! ce11
    ghgts_e11(:) = 0.0
    call getfld2(nughg,ghgts_e11,nc4to8("TIME"),-1,nc4to8("CE11"), &
                     -1,ibuf,2*max_ghg_scn,ok)
  
    if (.not.ok) call xit('GCM:GHGTS',-5)
  
    ! cf11
    ghgts_f11(:) = 0.0
    call getfld2(nughg,ghgts_f11,nc4to8("TIME"),-1,nc4to8("CF11"), &
                     -1,ibuf,2*max_ghg_scn,ok)
  
    if (.not.ok) call xit('GCM:GHGTS',-5)
  
    ! cf12
    ghgts_f12(:) = 0.0
    call getfld2(nughg,ghgts_f12,nc4to8("TIME"),-1,nc4to8("CF12"), &
                     -1,ibuf,2*max_ghg_scn,ok)
  
    if (.not.ok) call xit('GCM:GHGTS',-5)
  
    ! f113
    ghgts_f113(:) = 0.0
    call getfld2(nughg,ghgts_f113,nc4to8("TIME"),-1,nc4to8("F113"), &
                     -1,ibuf,2*max_ghg_scn,ok)
  
    if (.not.ok) call xit('GCM:GHGTS',-5)
  
    ! f114
    ghgts_f114(:) = 0.0
    call getfld2(nughg,ghgts_f114,nc4to8("TIME"),-1,nc4to8("F114"), &
                     -1,ibuf,2*max_ghg_scn,ok)
  
    if (.not.ok) call xit('GCM:GHGTS',-5)
  
    return
  
  end
#elif defined use_gem
  subroutine read_ghg_timeseries(F_path_S)

    ! Purpose:
    !
    !-----------------------------------------------------------
    ! Read in the greenhouse gas time-series file selected.
    !-----------------------------------------------------------
    
    ! Method:
    !
    !-----------------------------------------------------------
    ! Read in all data from the specified file.  The expectation
    ! is that the following data will be in the file in the 
    ! following order with the following variable names.
    !
    ! It is also assumed that the time-series are "padded" with an
    ! extra points at the beginning and end so the values can be
    ! interpolated.
    !
    ! YRFR - Years associated with each time-series as year fractions
    !        i.e., 1990.5
    !  CO2 - Carbon dioxide
    !  CH4 - Methane
    !  N2O - Nitrous Oxide
    ! CE11 - Effective CFC-11
    ! CF11 - CFC-11
    ! CF12 - CFC-12
    ! F113 - CFC-113
    ! F114 - CFC-114
    !-----------------------------------------------------------

    use ghgts2_defs

    implicit none

    character(len=*), intent(in) :: F_path_S
    character(len=1024) :: fichier

    integer*4 :: mynode
    common /mpinfo/ mynode

    integer :: iu,newunit
    integer, external :: wkoffit
    integer :: ftyp
    integer :: ier,cle,ni,nj,nk
    integer, external :: fnom,fstouv,fstlirx,fstfrm,fclos

    !.... Get an available unit number
    iu=newunit(80)

    !.... Read data from albedo lookup tables
    fichier= trim(F_path_S)//'rad_table.fst'

    if (mynode==0) then
      write(6,*)'GEM:GHGTS: Initializing ghg from a file '
    endif

    !.... Check file type
    ftyp = wkoffit ( fichier )
    if (ftyp/=1 .and. ftyp/=33) then
       write(6,*)'GEM:GHGTS: ', &
                 'Either the ghg timeseries is ', &
                 'empty or not the right type.'
       call xit('GEM:GHGTS:',-1)
    endif

    !.... Open the file containing the ghg timeseries 
    iu = 0
    ier = fnom( iu,fichier,'STD+RND+R/O', 0 )
    if (ier/=0) then
       write(6,*)'GEM:GHGTS: fnom,', &
                 'Error accessing ghg timeseries file'
       call xit('GEM:GHGTS:',-1)
    endif

    ier = fstouv( iu, 'RND' )
    if (ier<0) then
       write(6,*)'GEM:GHGTS: fstouv ,',ier, &
                 'Error accessing ghg timeseriess'
       call xit('GEM:GHGTS:',-1)
    endif

    !.... Read in the time
    ghgts_time(:) = 0.0
    cle = 0
    cle = fstlirx(ghgts_time, &
          cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','YRFR')
    if (cle<0 ) call xit('GEM:GHGTS',-2)
    if (ni > max_ghg_scn) then
       write(6,*) &
         'INCREASE THE VALUE OF MAX_GHG_SCN IN MODULE GHGTS2_DEFS', &
         ' TO AT LEAST ', ni
       call xit('GEM:GHGTS',-3)
    endif

    !.... Set the number of timesteps to IBUF(5) for all gases
    !.... Note that "f11" will cover CFC-11 and effective CFC-11
    n_co2_scn  = nj
    n_ch4_scn  = nj
    n_n2o_scn  = nj
    n_f11_scn  = nj
    n_f12_scn  = nj
    n_f113_scn = nj
    n_f114_scn = nj

    !.... Now read in the gases from the file
    
    ! CO2
    ghgts_co2(:) = 0.0
    cle = 0
    cle = fstlirx(ghgts_co2, &
          cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','CO2')
    if (cle<0 ) call xit('GEM:GHGTS',-5)

    ! CH4
    ghgts_ch4(:) = 0.0
    cle = 0
    cle = fstlirx(ghgts_ch4, &
          cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','CH4')
    if (cle<0 ) call xit('GEM:GHGTS',-5)

    ! N2O
    ghgts_n2o(:) = 0.0
    cle = 0
    cle = fstlirx(ghgts_n2o, &
          cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','N2O')
    if (cle<0 ) call xit('GEM:GHGTS',-5)

    ! CE11
    ghgts_e11(:) = 0.0
    cle = 0
    cle = fstlirx(ghgts_e11, &
          cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','CE11')
    if (cle<0 ) call xit('GEM:GHGTS',-5)

    ! CF11
    ghgts_f11(:) = 0.0
    cle = 0
    cle = fstlirx(ghgts_f11, &
          cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','CF11')
    if (cle<0 ) call xit('GEM:GHGTS',-5)

    ! CF12
    ghgts_f12(:) = 0.0
    cle = 0
    cle = fstlirx(ghgts_f12, &
          cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','CF12')
    if (cle<0 ) call xit('GEM:GHGTS',-5)

    ! F113
    ghgts_f113(:) = 0.0
    cle = 0
    cle = fstlirx(ghgts_f113, &
          cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','F113')
    if (cle<0 ) call xit('GEM:GHGTS',-5)

    ! F114
    ghgts_f114(:) = 0.0
    cle = 0
    cle = fstlirx(ghgts_f114, &
          cle,iu,ni,nj,nk,-1,'GHG',-1,-1,-1,' ','F114')
    if (cle<0 ) call xit('GEM:GHGTS',-5)

    ier = fstfrm( iu )
    ier = fclos( iu )

    return

  end
#endif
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
