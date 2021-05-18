!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine savingx (lsav,isav,idt,numsec)
  !
  !     * dec 03/2007 - l.solheim/m.lazare. new version with "IMPLICT NONE"
  !     *                                   and most variables promoted
  !     *                                   to integer*8 :: to prevent overflow
  !     *                                   in 32-bit mode
  !     * nov 18/82 - r.laprise. previous version saving.
  !
  !     * set logical :: switch on the basis of
  !     * isav, the saving interval in number of timestep,
  !     * idt, the length of the timestep, and
  !     * numsec, the elapsed time from the beginning of the simulation.
  !     * at the beginning of a new run, no field is saved
  !
  implicit none

  integer*8, intent(in) :: numsec !< Variable description\f$[units]\f$
  integer*8 :: numseci !<
  integer*8 :: intsav !<
  integer*8 :: modnow !<
  integer*8 :: modnxt !<
  integer, intent(in)   :: isav !< Variable description\f$[units]\f$
  integer, intent(in)   :: idt !< Variable description\f$[units]\f$
  logical, intent(inout)   :: lsav !< Variable description\f$[units]\f$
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

  !---------------------------------------------------------------------
  lsav=.false.
  if (isav>0) then
    !
    intsav=isav*idt
    numseci=numsec+idt
    modnow=mod(numsec ,intsav)
    modnxt=mod(numseci,intsav)
    if  (isav  ==1 &
        .or. modnow<=0 &
        .or.(modnxt-modnow<idt .and. modnxt/=0)) lsav=.true.
    !
  end if
  return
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
