!---------------------------------- LICENCE BEGIN -------------------------------
! GEM - Library of kernel routines for the GEM numerical atmospheric model
! Copyright (C) 1990-2010 - Division de Recherche en Prevision Numerique
!                       Environnement Canada
! This library is free software; you can redistribute it and/or modify it
! under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, version 2.1 of the License. This library is
! distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
! without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
! PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.
! You should have received a copy of the GNU Lesser General Public License
! along with this library; if not, write to the Free Software Foundation, Inc.,
! 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
!---------------------------------- LICENCE END ---------------------------------
module spn_options
      use, intrinsic :: iso_fortran_env
      implicit none
   public
   save

   !# Nudging profile lower end in hyb level (eg. 1.0 or 0.8)
   !# profile will be set to 0. when hyb > 0.8
!   real :: Spn_start_lev = 1.0
!   namelist /spn  / Spn_start_lev
!   namelist /spn_p/ Spn_start_lev
   real :: Spn_bottom_lev_uv = 0.5
   namelist /spn  / Spn_bottom_lev_uv
   namelist /spn_p/ Spn_bottom_lev_uv
   real :: Spn_bottom_lev_t = 0.5
   namelist /spn  / Spn_bottom_lev_t
   namelist /spn_p/ Spn_bottom_lev_t

   !# Nudging profile upper end in hyb level (eg. 0.0 or 0.2)
   !# profile wll be set to 1.0 when hyb < 0.2
!   real :: Spn_up_const_lev = 0.0
!   namelist /spn  / Spn_up_const_lev
!   namelist /spn_p/ Spn_up_const_lev
   real :: Spn_top_lev_uv = 0.0
   namelist /spn  / Spn_top_lev_uv
   namelist /spn_p/ Spn_top_lev_uv
   real :: Spn_top_lev_t = 0.0
   namelist /spn  / Spn_top_lev_t
   namelist /spn_p/ Spn_top_lev_t
   
   !# Nudging profile transition shape('COS2' or 'LINEAR')
   !# Set the shape between Spn_start_lev and Spn_up_const_lev
   character(len=16) :: Spn_trans_shape_S = 'LINEAR'
   namelist /spn  / Spn_trans_shape_S
   namelist /spn_p/ Spn_trans_shape_S

   !# Nudging relaxation timescale - in hours
!   real :: Spn_relax_hours = 10.
!   namelist /spn  / Spn_relax_hours
!   namelist /spn_p/ Spn_relax_hours
   real :: Spn_relax_hours_bottom_uv = 6.
   namelist /spn  / Spn_relax_hours_bottom_uv
   namelist /spn_p/ Spn_relax_hours_bottom_uv
   real :: Spn_relax_hours_bottom_t = 6.
   namelist /spn  / Spn_relax_hours_bottom_t
   namelist /spn_p/ Spn_relax_hours_bottom_t

   real :: Spn_relax_hours_top_uv = 6.
   namelist /spn  / Spn_relax_hours_top_uv
   namelist /spn_p/ Spn_relax_hours_top_uv
   real :: Spn_relax_hours_top_t = 6.
   namelist /spn  / Spn_relax_hours_top_t
   namelist /spn_p/ Spn_relax_hours_top_t
   !# The filter will be set to 0. for smaller scales (in km)
   real :: Spn_cutoff_scale_large_uv = 1650.
   namelist /spn  / Spn_cutoff_scale_large_uv
   namelist /spn_p/ Spn_cutoff_scale_large_uv
   real :: Spn_cutoff_scale_large_t = 1650.
   namelist /spn  / Spn_cutoff_scale_large_t
   namelist /spn_p/ Spn_cutoff_scale_large_t

   !# The filter will be set to 1.0 for larger scales (in km)
   !# Transition between Spn_cutoff_scale_small and Spn_cutoff_scale_large
   !# will have a COS2 shape.
   real :: Spn_cutoff_scale_small_uv = 750.
   namelist /spn  / Spn_cutoff_scale_small_uv
   namelist /spn_p/ Spn_cutoff_scale_small_uv
   real :: Spn_cutoff_scale_small_t = 750.
   namelist /spn  / Spn_cutoff_scale_small_t
   namelist /spn_p/ Spn_cutoff_scale_small_t

   !# Nudging interval - in sec
   !# Nudging is performed every every Spn_freq sec
   integer :: Spn_freq = -1
   namelist /spn  / Spn_freq
   namelist /spn_p/ Spn_freq

   !# Nudging weight in temporal space (.true. or .false.).
   !# If the driving fields are available every 6 hours and Spn_freq is
   !# set to 30 minutes then nudging will have more weight every six hours
   !# when the driving fields are available
   logical :: Spn_weight_L = .false.
   namelist /spn  / Spn_weight_L
   namelist /spn_p/ Spn_weight_L

   !# The weight factor when Spn_weight_L=.true.
   !# (The weigh factor is COS2**(Spn_wt_pwr), Spn_wt_pwr could  be set as
   !# 0, 2, 4, 6. If Spn_wt_pwr = 2, weight factor is COS2)
   integer :: Spn_wt_pwr = 2
   namelist /spn  / Spn_wt_pwr
   namelist /spn_p/ Spn_wt_pwr

   character(len=16) :: Spn_nudging_S = ' '
   namelist /spn  / Spn_nudging_S
   namelist /spn_p/ Spn_nudging_S


   real :: Bcor_relax_hours_bottom_uv = 0.
   namelist /spn  / Bcor_relax_hours_bottom_uv
   namelist /spn_p/ Bcor_relax_hours_bottom_uv
   real :: Bcor_relax_hours_top_uv = 0.
   namelist /spn  / Bcor_relax_hours_top_uv
   namelist /spn_p/ Bcor_relax_hours_top_uv

   real :: Bcor_relax_hours_bottom_t = 0.
   namelist /spn  / Bcor_relax_hours_bottom_t
   namelist /spn_p/ Bcor_relax_hours_bottom_t
   real :: Bcor_relax_hours_top_t= 0.
   namelist /spn  / Bcor_relax_hours_top_t
   namelist /spn_p/ Bcor_relax_hours_top_t

   real :: Bcor_relax_top_lev_uv = 0.0
   namelist /spn  / Bcor_relax_top_lev_uv
   namelist /spn_p/ Bcor_relax_top_lev_uv
   real :: Bcor_relax_top_lev_t = 0.0
   namelist /spn  / Bcor_relax_top_lev_t
   namelist /spn_p/ Bcor_relax_top_lev_t

   real :: Bcor_relax_bottom_lev_uv = 0.8
   namelist /spn  / Bcor_relax_bottom_lev_uv
   namelist /spn_p/ Bcor_relax_bottom_lev_uv
   real :: Bcor_relax_bottom_lev_t = 0.8
   namelist /spn  / Bcor_relax_bottom_lev_t
   namelist /spn_p/ Bcor_relax_bottom_lev_t

   character(len=16) :: Bcor_trans_shape_S = 'COS2'
   namelist /spn  / Bcor_trans_shape_S
   namelist /spn_p/ Bcor_trans_shape_S

   character(len=16) :: Bcor_cabcor_S = ' '
   namelist /spn  / Bcor_cabcor_S
   namelist /spn_p/ Bcor_cabcor_S

   character(len=16) :: Bcor_relaxation_S = ' '
   namelist /spn  / Bcor_relaxation_S
   namelist /spn_p/ Bcor_relaxation_S   
      
!QMW   character(len=16) :: Spn_nudging_S = ' ' ! depricated
   logical :: Spn_ON_L = .false.
   integer :: Spn_12smin, Spn_12smax, Spn_12sn, Spn_12sn0
   integer :: Spn_22min , Spn_22max , Spn_22n , Spn_22n0
   integer :: Spn_22pil_w, Spn_22pil_e, Spn_interval, Spn_ws
   integer :: Spn_njnh,Spn_nk12,Spn_ni22
   real :: Spn_weight
   real, dimension(:), allocatable :: prof, prof_uv,prof_t
   real, dimension(:), allocatable :: prof_buv,prof_bt
   real(kind=REAL64) , dimension(:,:  ), allocatable :: Spn_flt, Spn_flt_uv,Spn_flt_t
   real(kind=REAL64) , dimension(:,:,:), allocatable :: Spn_fft,&
                                               Spn_fdg, Spn_wrk

contains

!**s/r spn_nml - Read namelist spn

      integer function spn_nml (F_unf)
      use lun
      implicit none
#include <arch_specific.hf>

      integer, intent(in) :: F_unf

      character(len=64) :: nml_S
      logical nml_must
!
!-------------------------------------------------------------------
!
! boiler plate - start
      if ( F_unf < 0 ) then
         spn_nml= 0
         if ( Lun_out >= 0) then
            if ( F_unf == -1 ) write (Lun_out,nml=spn_p)
            if ( F_unf == -2 ) write (Lun_out,nml=spn)
         end if
         return
      end if

      spn_nml= -1 ; nml_must= .false. ; nml_S= 'spn'

      rewind(F_unf)
      read (F_unf, nml=spn, end= 1001, err=1003)
      spn_nml= 0 ; goto 1000
 1001 if (Lun_out >= 0) write (Lun_out, 6005) trim(nml_S)
      if (.not.nml_must) then
         spn_nml= 1
         if (Lun_out >= 0) write (Lun_out, 6002) trim(nml_S)
      end if
      goto 1000
 1003 if (Lun_out >= 0) write (Lun_out, 6007) trim(nml_S)

 1000 if (spn_nml < 0 ) return
      if ((Lun_out>=0).and.(spn_nml==0)) write (Lun_out, 6004) trim(nml_S)
      spn_nml= 1

 6002 format (' Skipping reading of namelist ',A)
 6004 format (' Reading of namelist ',A,' is successful')
 6005 format (' Namelist ',A,' NOT AVAILABLE')
 6007 format (/,' NAMELIST ',A,' IS INVALID'/)
! boiler plate - end

!
!-------------------------------------------------------------------
!
      return
      end function spn_nml

end module spn_options
