!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      MODULE RELAX_PARM_DEFS

      !--- Slava Kharin  ...20 Sep 2018

      !-------------------------------------------------------------
      !--- Set up namelists to hold relaxation parameters
      !-------------------------------------------------------------

      !--- This module will hold a list of relaxation parameters
      !--- used in the AGCM.
      
      !--- Define defaults.

      integer :: 
     &     relax_spc, relax_spc_bc,
     &     relax_tg1, relax_tg1_bc,
     &     relax_wg1, relax_wg1_bc,
     &     relax_ocn, relax_ocn_bc,
     &     iperiod_spc,
     &     iperiod_lnd,iperiod_lnd_clm,
     &     iperiod_ocn,iperiod_ocn_clm,
     &     ntrunc_p,ntrunc_c,ntrunc_t,ntrunc_es,ntrunc_ps,
     &     itrunc_tnd,itrunc_anl,ivfp

      real ::
     &     relax_p,relax_c,relax_t,relax_es,relax_ps,
     &     tauh_p, tauh_c, tauh_t, tauh_es, tauh_ps,
     &     sgtop,shtop,
     &     sgfullt_p,sgfullt_c,shfullt_t,shfullt_e,
     &     sgdampt_p,sgdampt_c,shdampt_t,shdampt_e,
     &     sgbot,shbot,
     &     sgfullb_p,sgfullb_c,shfullb_t,shfullb_e,
     &     sgdampb_p,sgdampb_c,shdampb_t,shdampb_e,
     &     tauh_tg1,tauh_wg1,
     &     tauh_sst,tauh_sic,tauh_edge,
     &     rlx_sst,       rlx_sic,
     &     rlx_tbeg,      rlx_tbei,      rlx_tbes,
     &     rlc_tbeg,      rlc_tbei,      rlc_tbes,
     &     rlx_sbeg,      rlx_sbei,      rlx_sbes,
     &     rlc_sbeg,      rlc_sbei,      rlc_sbes

      !--- namelist used to read in parmsub parameters
      !--- This namelist is read in init_relax_parm

      namelist /relax_parm/
     &     relax_spc, relax_spc_bc,
     &     relax_tg1, relax_tg1_bc,
     &     relax_wg1, relax_wg1_bc,
     &     relax_ocn, relax_ocn_bc,
     &     iperiod_spc,
     &     iperiod_lnd,iperiod_lnd_clm,
     &     iperiod_ocn,iperiod_ocn_clm,
     &     ntrunc_p,ntrunc_c,ntrunc_t,ntrunc_es,ntrunc_ps,
     &     itrunc_tnd,itrunc_anl,ivfp,
     &     relax_p,relax_c,relax_t,relax_es,relax_ps,
     &     tauh_p, tauh_c, tauh_t, tauh_es, tauh_ps,
     &     sgtop,shtop,
     &     sgfullt_p,sgfullt_c,shfullt_t,shfullt_e,
     &     sgdampt_p,sgdampt_c,shdampt_t,shdampt_e,
     &     sgbot,shbot,
     &     sgfullb_p,sgfullb_c,shfullb_t,shfullb_e,
     &     sgdampb_p,sgdampb_c,shdampb_t,shdampb_e,
     &     tauh_tg1,tauh_wg1,
     &     tauh_sst,tauh_sic,tauh_edge,
     &     rlx_sst,       rlx_sic,
     &     rlx_tbeg,      rlx_tbei,      rlx_tbes,
     &     rlc_tbeg,      rlc_tbei,      rlc_tbes,
     &     rlx_sbeg,      rlx_sbei,      rlx_sbes,
     &     rlc_sbeg,      rlc_sbei,      rlc_sbes

      END MODULE RELAX_PARM_DEFS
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
