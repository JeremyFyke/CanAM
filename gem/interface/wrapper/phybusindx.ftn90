!>\file
!>\brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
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

!**s/r phy_busindx
!
      subroutine phybusindx ( F_vn_S, F_bus_S, F_deb, F_nm, F_init )
      implicit none
#include <arch_specific.hf>
!
      character*(*) F_vn_S  !<Variable description\f$[units]\f$
      character*(*) F_bus_S !<Variable description\f$[units]\f$
      integer F_deb         !<Variable description\f$[units]\f$
      integer F_nm          !<Variable description\f$[units]\f$
      integer F_init        !<Variable description\f$[units]\f$
!
!author   
!     Michel Desgagne       Nov   1995
!
!revision
! v2_31 - Desgagne M.     - initial version (from MC2 v4.9.1)
! v3_30 - Desgagne M.     - new physics interface
!
!object
!     Obtain starting index "F_deb", length "F_nm" and init requirement
!     "F_init" for variable "F_vn_S" on bus "F_bus_S".
!
!arguments
!  Name        I/O                 Description
!----------------------------------------------------------------
!  F_vn_S       I            Name of the variable
!  F_bus_S      I            F_bus_S (D,P,V,G)
!  F_deb        O            Starting index on F_bus_S
!  F_nm         O            Length of variable F_vn_S
!  init         O            Initialysation requirement (1=yes)
!----------------------------------------------------------------
!
#include <clib_interface_mu.hf>
#include "buses.cdk"

      integer,external :: phygetindx

      character(len=32) :: varname_S
      character(len=4)  :: outname_S,bus_S,bus0_S,inname_S
      character(len=2)  :: ext
      integer :: busidx,params(BUSPAR_MAXPAR),istat
!-------------------------------------------------------------------
!
      F_deb  = -1
      F_nm   =  0
      F_init = -1

      bus0_S = adjustl(F_bus_S)
      istat  = clib_tolower(bus0_S)
      ext    = ''

      varname_S = trim(F_vn_S)//ext
      outname_S = ' '
      inname_S  = ' '
      bus_S     = ' '

 500  istat = phygetindx(varname_S,outname_S,inname_S,bus_S,busidx,params,size(params))

      if (istat >= 0) then
         istat = clib_tolower(bus_S)
         if (bus0_S(1:1)==bus_S(1:1) .or. bus0_S=='any') then
            F_deb   = params(BUSPAR_I0)
            F_nm    = params(BUSPAR_NIK)
            F_init  = params(BUSPAR_INIT)
         endif
      else
         if (ext /= ',W') then
            ext=',W'
            varname_S = trim(F_vn_S)//ext
            goto 500
         endif
      endif

      if ((F_deb <= 0).and.(outname_S == ' ')) then
         ext       = ''
         varname_S = ' '
         outname_S = trim(F_vn_S)//ext
         goto 500
      endif

      if ((F_deb <= 0).and.(bus0_S.ne.'any')) then
         write (6,910) F_vn_S,'BUS'//trim(F_bus_S)
         call flush(6)
      endif

 910  format (/1x,'===> ERROR IN PHY_BUSINDX: COULD NOT FIND'/ &
               1x,"     VARIABLE '",a8,"' ON '",a6,"'."/)
!
!-------------------------------------------------------------------
!
 701  return
end subroutine phybusindx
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
