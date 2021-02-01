!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

!     * MAY 05/2015 - M.Lazare.

!     * Define some timekeeping variable types for inter-communication
!     * between CTEM routines in AGCM driver and those inside the
!     * surfaces processes driver.

#ifdef use_spectral
      real c_clim_time(3,1:2)
      integer month,lndcvryr1,lndcvryr2
!
      COMMON /CTEMT/ month,lndcvryr1,lndcvryr2,c_clim_time
#elif defined use_gem
      real c_clim_time(3,1:2)
      integer lndcvryr1,lndcvryr2
!
      COMMON /CTEMT/ lndcvryr1,lndcvryr2,c_clim_time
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
