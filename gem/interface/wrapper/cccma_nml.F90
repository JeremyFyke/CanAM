!>\file
!>\brief Convert namelist from gem_settings.nml into those consistent with CCCma
!!
!! @author Mike Lazare
!
!copyright (C) 2001  MSC-RPN COMM  %%%RPNPHY%%%
!** S/P CCCMA_NML
!
 subroutine cccma_nml
   use em_scenarios_defs, only : ghg_co2_scn_offset, ghg_ch4_scn_offset, ghg_n2o_scn_offset,  &
                                 ghg_f11_scn_offset, ghg_f12_scn_offset, ghg_f113_scn_offset, &
                                 ghg_f114_scn_offset,   &
                                 ghg_co2_scn_mode, ghg_ch4_scn_mode, ghg_n2o_scn_mode, ghg_f11_scn_mode, &
                                 ghg_f12_scn_mode, ghg_f113_scn_mode, ghg_f114_scn_mode
!
   implicit none
!
!Author
!          M. Lazare (October 2010)
!
!Revisions
!
!Object
!          Converts namelists read in from gem_settings.nml into
!          namelist files consistent with CCCma routines, for GHG transient
!          forcing.
!
!Arguments
!
!          - Input -
!
!          - Input/Output -
!
!
!Notes
!
!*
!
   integer :: iu
   integer, external :: newunit
!--------------------------------------------------------
!     ghg.

   iu=newunit(0)
   open(iu,file='GHG_CONFIG',form='formatted')

   write (iu,6002) ghg_co2_scn_offset   ,   &
                   ghg_ch4_scn_offset   ,   &
                   ghg_n2o_scn_offset   ,   &
                   ghg_f11_scn_offset   ,   &
                   ghg_f12_scn_offset   ,   &
                   ghg_f113_scn_offset  ,   &
                   ghg_f114_scn_offset  ,   &
                   ghg_co2_scn_mode     ,   &
                   ghg_ch4_scn_mode     ,   &
                   ghg_n2o_scn_mode     ,   &
                   ghg_f11_scn_mode     ,   &
                   ghg_f12_scn_mode     ,   &
                   ghg_f113_scn_mode    ,   &
                   ghg_f114_scn_mode

 6002 format("&ghg_config" /                  &
       "  co2_scn_offset = ",I8,/             &
       "  ch4_scn_offset = ",I8,/             &
       "  n2o_scn_offset = ",I8,/             &
       "  f11_scn_offset = ",I8,/             &
       "  f12_scn_offset = ",I8,/             &
       " f113_scn_offset = ",I8,/             &
       " f114_scn_offset = ",I8,/             &
       "  co2_scn_mode = ",I8,/               &
       "  ch4_scn_mode = ",I8,/               &
       "  n2o_scn_mode = ",I8,/               &
       "  f11_scn_mode = ",I8,/               &
       "  f12_scn_mode = ",I8,/               &
       " f113_scn_mode = ",I8,/               &
       " f114_scn_mode = ",I8,/               &
       "/")
   close(iu)

   return
 end subroutine cccma_nml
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
