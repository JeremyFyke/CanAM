!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

      MODULE MAMRAD_SIZES
C=======================================================================
C     * APR 29,2011 - M. LAZARE. - NEW MODULE FOR USE IN GCM16.
C=======================================================================

      USE MSIZES
c
c     * from thermdat2:
c
      common /THERDAT/ xvf(ilev), pvf(ilev), O2vf(ilev), CN2vf(ilev),
     *                 Ovf(ilev), AMuvf(ilev), Cpvf(ilev), Gvf(ilev),
     *                 CO2vf(ilev)
      common /THERSH/ effH(ilev), effSRC(ilev), tO2(ilev), 
     *                effO2nir(ilev)
      common /CHHDAT/ X1chem, X2chem, DXchem, WCHEM(ilev), K1CHEM
      common /RADIDX/ WWVS2(ilev),WWVS3(ilev),
     *                WCO2S(ilev),WCO2ST(ilev),
     *                WWVL3(ilev),WCH4L(ilev),WO3L(ilev),
     *                K1CO2S,K2CO2S
c
c     * from precl:
c
      COMMON /VFCLPR/ PDR(3,67),PCD(3,ilev),IDR(67),ICD(ilev)

      END MODULE MAMRAD_SIZES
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
