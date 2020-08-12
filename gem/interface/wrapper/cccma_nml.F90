!>\file
!>\brief Convert namelist from gemclim_settings.nml into those conssitent with CCCma
!!
!! @author Mike Lazare
!
!copyright (C) 2001  MSC-RPN COMM  %%%RPNPHY%%%
!** S/P CCCMA_NML
!
      SUBROUTINE CCCMA_NML
      use phy_options
!
      IMPLICIT NONE
!
!Author
!          M. Lazare (October 2010)
!
!Revisions
!
!Object
!          Converts namelists read in from gemclim_settings.nml into
!          namelist files consistent with CCCma routines, for transient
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
      integer aerosol_scn_mode, ozone_scn_mode
      integer co2_scn_offset
      integer ch4_scn_offset
      integer n2o_scn_offset
      integer f11_scn_offset
      integer f12_scn_offset
      integer f113_scn_offset
      integer f114_scn_offset
      integer co2_scn_mode
      integer ch4_scn_mode
      integer n2o_scn_mode
      integer f11_scn_mode
      integer f12_scn_mode
      integer f113_scn_mode
      integer f114_scn_mode
      integer iu,newunit
!--------------------------------------------------------
!     aerosols.

      iu=newunit(0)
      open(iu,file='AEROSOL_CONFIG',form='formatted')

      aerosol_scn_mode = em_aerosols

      write (iu,6001) aerosol_scn_mode
 6001 format("&aerosol_config" /       &
       "  aerosol_scn_mode = ",I8,/    &
       "/") 
      close(iu)

!     ghg.

      iu=newunit(0)
      open(iu,file='GHG_CONFIG',form='formatted')

      co2_scn_offset  = ghg_co2_offset
      ch4_scn_offset  = ghg_ch4_offset
      n2o_scn_offset  = ghg_n2o_offset
      f11_scn_offset  = ghg_cfc11_offset
      f12_scn_offset  = ghg_cfc12_offset
      f113_scn_offset = ghg_cfc113_offset
      f114_scn_offset = ghg_cfc114_offset
      co2_scn_mode    = ghg_co2
      ch4_scn_mode    = ghg_ch4
      n2o_scn_mode    = ghg_n2o
      f11_scn_mode    = ghg_cfc11
      f12_scn_mode    = ghg_cfc12
      f113_scn_mode   = ghg_cfc113
      f114_scn_mode   = ghg_cfc114

      write (iu,6002) co2_scn_offset   ,   &
                      ch4_scn_offset   ,   &
                      n2o_scn_offset   ,   &
                      f11_scn_offset   ,   &
                      f12_scn_offset   ,   &
                      f113_scn_offset  ,   &
                      f114_scn_offset  ,   &
                      co2_scn_mode     ,   &
                      ch4_scn_mode     ,   &
                      n2o_scn_mode     ,   &
                      f11_scn_mode     ,   &
                      f12_scn_mode     ,   &
                      f113_scn_mode    ,   &
                      f114_scn_mode
!                      f114_scn_mode    ,   &
!                      ghg_internal_init   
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
!       " ghg_internal_init = ",I8,/           &
       "/") 
      close(iu)

!     ozone.

      iu=newunit(0)
      open(iu,file='OZONE_CONFIG',form='formatted')

      ozone_scn_mode = conc_ozone

      write (iu,6003) ozone_scn_mode
 6003 format("&ozone_config" /       &
       "  ozone_scn_mode = ",I8,/    &
       "/") 
      close(iu)

      END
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
