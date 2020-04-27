C TRACER_CORR_DEFS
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
