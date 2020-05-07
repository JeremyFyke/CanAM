!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      MODULE TRACER_CORR_DEFS

      !--- Slava Kharin  ...30 Jul 2019

      !-------------------------------------------------------------
      !--- Set up namelists to hold tracer correction parameters
      !-------------------------------------------------------------

      !--- This module will hold a list of tracer correction parameters
      !--- used in the AGCM.
      
      !--- Define defaults.

      integer ::
     &     reset_tracer_at_kount,
     &     reset_tracer_corr,
     &     reset_xsfx_corr

      !--- This namelist is read in init_tracer_corr

      namelist /tracer_corr/ reset_tracer_at_kount,
     &                       reset_tracer_corr,
     &                       reset_xsfx_corr

      END MODULE TRACER_CORR_DEFS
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
