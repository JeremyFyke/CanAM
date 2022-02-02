!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine scadr15 (ir,ie,ixd,ixp,id, &
                          len_ir, len_ie, len_maxd, len_maxp, &
                          nlatjd,ilgsld,ilgd,ilev,levs,la,ntrspec, &
                          nlatjp,ilgslp,ilatp,ilgp,ntrac,length)
  !
  !     * dec 21/2007 - m.lazare. new version for gcm15g with only
  !     *                         used pointers kept (cleanup).
  !     * feb 04/2004 - m.lazare. previous version for gcm13d onward (scadr15)
  !     *                         which has three additional 2-d slice
  !     *                         workspace defined for "DBAR", "UBAR"
  !     *                         and "VBAR" workfields passed and used
  !     *                         in new dyncal4d.
  !     * dec 11/2003 - m.lazare. new version for gcm13c (scadr13):
  !     *                         pointers revised for new transform
  !     *                         strategy for ibm-converted model:
  !     *                         - unused "IT" pointer set removed.
  !     *                         - only pointers for "WRKS" left for
  !     *                           forward/backward fourier transforms
  !     *                           allocated as part of "SC" within
  !     *                           core routines, since legendre
  !     *                           transforms moved out to separate
  !     *                           parallel loop over m-space.
  !     *                         - nadvsl,ilatd,ip,ntotsl,lev all
  !     *                           removed (not used).
  !     * dec 20/2002 j.scinocca. previous version (scadr12) for gcm15.
  !     * nov  9/99 - j.scinocca. previous version (scadr11) for gcm13.
  !     * nov 23/98 - m.lazare. - previous version (scadr10) for gcm12.
  !     * feb 29/96 - m.lazare. - previous version (scaddr9) for gcm11.
  !     * dec 31/93 - m.lazare. - previous version (scaddr8) for gcm9/gcm10.
  !     * dec 11/92 - m.lazare. - previous version (scaddr7) for gcm8.
  !
  !     * returns the starting addresses of scratch arrays used
  !     * to vectorize the hybrid model. it also returns lengths (size)
  !     * used for the scratch array at different point in the code.
  !
  implicit none
  integer, intent(in) :: ilatp
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilgd  !< Variable description\f$[units]\f$
  integer, intent(in) :: ilgp  !< Variable description\f$[units]\f$
  integer, intent(in) :: ilgsld  !< Variable description\f$[units]\f$
  integer, intent(in) :: ilgslp  !< Variable description\f$[units]\f$
  integer, intent(in) :: la
  integer :: last
  integer, intent(in) :: length
  integer, intent(in) :: levs  !< Number of moisture levels in the vertical \f$[unitless]\f$
  integer :: nilhd
  integer :: nilhp
  integer, intent(in) :: nlatjd
  integer, intent(in) :: nlatjp
  integer :: nlev1e
  integer :: nlev2e
  integer :: nlev3e
  integer :: nleve
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: ntrspec
  integer, intent(inout) :: ir (*) !< Variable description\f$[units]\f$
  integer, intent(inout) :: ie (*) !< Variable description\f$[units]\f$
  integer, intent(inout) :: id (*) !< Variable description\f$[units]\f$
  integer, intent(inout) :: ixd(*) !< Variable description\f$[units]\f$
  integer, intent(inout) :: ixp(*) !< Variable description\f$[units]\f$
  !
  integer, intent(inout) :: len_ir !< Variable description\f$[units]\f$
  integer, intent(inout) :: len_ie !< Variable description\f$[units]\f$
  integer, intent(inout) :: len_maxd !< Variable description\f$[units]\f$
  integer, intent(inout) :: len_maxp !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  !--------------------------------------------------------------------
  !     * addresses for restart work space.
  !     * --------------------------------
  !
  ir(1)= 1
  ir(2)=ir(1) + ilev
  last  =ir(2) + ilev
  len_ir=last
  !
  if (last  >length) then
    write(6,6000)last,length
    call xit('SCADR15',-1)
  end if
  !
  !     * addresses for enersv_ work space.
  !     * --------------------------------
  !
  ie(1)= 1
  ie(2)=ie(1) + ilev
  ie(3)=ie(2) + ilev
  ie(4)=ie(3) + (7+ntrac)
  last  =ie(4) + ilev
  len_ie=last

  if (last  >length) then
    write(6,6000)last,length
    call xit('SCADR15',-2)
  end if
  !
  !     * the following are required for multiple-latitudes methodology.
  !
  nlev1e = 3*ilev+levs+ntrspec*ilev+1
  nlev2e = 2*ilev+1
  nlev3e = 2*ilev
  nleve  = nlev1e+nlev2e+1
  !
  !     * space internal to the dynamics "CORE" routine.
  !     * ---------------------------------------------

  nilhd=ilgsld/2
  !
  !     * initialize the max length for the sc array in the dynamics
  !
  len_maxd=0
  !
  !     * addresses for non fft-related work space.
  !
  id(1)= 1
  id(2)=id(1)+ ilgd*ilev
  id(3)=id(2)+ ilgd
  id(4)=id(3)+ ilgd
  id(5)=id(4)+ ilgd
  id(6)=id(5)+ ilgd*ilev
  id(7)=id(6)+ ilev**2
  id(8)=id(7)+ ilev**2
  id(9)=id(8)+ ilev
  id(10)=id(9)+ ilev
  id(11)=id(10)+ ilev
  id(12)=id(11)+ ilev
  id(13)=id(12)+ ilev
  id(14)=id(13)+ 2*la*ilev
  id(15)=id(14)+ 2*la*ilev
  id(16)=id(15)+ 2*la
  id(17)=id(16)+ ilgd*ilev
  id(18)=id(17)+ ilgd*ilev
  id(19)=id(18)+ ilgd*ilev
  last  =id(19)+ ilgd*ilev
  len_maxd=max(last,len_maxd)

  if (last  >length) then
    write(6,6000)last,length
    call xit('SCADR15',-3)
  end if
  !
  !     * addresses for dynamics fft work space (wrks).
  !
  ixd(1)= 1
  ixd(2) =ixd(1) + 2*nleve*nlatjd*nilhd
  last   =ixd(2) + 2*nleve*nlatjd*nilhd
  len_maxd=max(last,len_maxd)

  if (last  >length) then
    write(6,6000)last,length
    call xit('SCADR15',-4)
  end if
  !
  !     * space internal to the physics "CORE" routine.
  !     * ---------------------------------------------
  !
  nilhp=ilgslp/2
  !
  !     * initialize the max length for the sc array in the physics.
  !
  len_maxp=0
  !
  !     * addresses for physics fft work space (wrks).
  !
  ixp(1)= 1
  ixp(2)=ixp(1) + 2*nleve*nlatjp*nilhp
  last   =ixp(2) + 2*nleve*nlatjp*nilhp
  len_maxp=max(last,len_maxp)

  if (last  >length) then
    write(6,6000)last,length
    call xit('SCADR15',-5)
  end if
  !
  return
  !-----------------------------------------------------------------------
  6000 format('0SIZE NEEDED=',i10,' DIMENSION=',i10)
end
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
