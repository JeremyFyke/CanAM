!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module intervals

  implicit none

  integer :: iclw  = 0 !< interval at which longwave radiation is recalculated.
  integer :: icsw  = 0 !< interval at which shortwave radiation is recalculated.
  integer :: iepr  = 0 !< interval at which energies are printed.
  integer :: isbeg = 0 !< interval for coupling to ocean/sea-ice at which beg,ufs,vfs are saved.
  integer :: isen  = 0 !< interval at which energies are saved.
  integer :: isgg  = 0 !< interval at which gaussian grids are saved.
  integer :: ishf  = 0 !< interval at which high-frequency save fields are saved.
  integer :: ismon = 0 !< interval to save monthly output
  integer :: israd = 0 !< interval at which radiative heating rates and/or physics
  !     *                 tendencies are saved.
  integer :: issp  = 0 !< interval at which spectral forecast is saved.
  integer :: isst  = 0 !< interval at which site level data should be saved.
  integer :: istr  = 0 !< interval at which tracers are saved.
  integer :: icosp = 0 !< interval at which the COSP diagnostic package is run

  logical :: lssp   !< Switch representing end of issp interval\f$[unitless]\f$
  logical :: lsgg   !< Switch representing end of isgg interval\f$[unitless]\f$
  logical :: lsrad  !< Switch representing end of israd interval\f$[unitless]\f$
  logical :: lsbeg  !< Switch representing end of isbeg interval\f$[unitless]\f$
  logical :: lsday  !< Switch representing end of isday interval\f$[unitless]\f$
  logical :: lstr   !< Switch representing end of istr interval\f$[unitless]\f$
  logical :: lshf   !< Switch representing end of high frequency interval\f$[unitless]\f$
  
  logical :: lcsw   !< Switch to do solar radiative transfer (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical :: lclw   !< Switch to do thermal radiative transfer (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical :: ls1hr  !< Switch representing end of 1-hour interval\f$[unitless]\f$
  logical :: ls3hr  !< Switch representing end of 3-hour interval\f$[unitless]\f$
  logical :: ls6hr  !< Switch representing end of 6-hour interval\f$[unitless]\f$
  logical :: lscosp !< Switch to use COSP (.true.= use, .false. = don't use) \f$[unitless]\f$
  logical :: lsst   !< Switch representing end of isst interval\f$[unitless]\f$

  logical :: lsrad_prev  !< lsrad in the previous model timestep\f$[unitless]\f$
  logical :: lsbeg_prev  !< lsbeg in the previous model timestep\f$[unitless]\f$
  logical :: lsday_prev  !< lsday in the previous model timestep\f$[unitless]\f$

  namelist /freq_cfgs/ icsw, iclw, isbeg, ishf, israd, istr, &
                       isgg, isst, issp, iepr

  private :: savingx

  contains

  subroutine intervals_nml_input(iu, mynode)

    implicit none

    integer, intent(in) :: iu
    integer, intent(in) :: mynode
    !
    integer :: nml_read_status
    character(len=256) :: line

    !  Read the tracer_config input namelist
    rewind(iu)
    read(iu, nml = freq_cfgs, iostat = nml_read_status)
    if (nml_read_status > 0) then
      if (mynode == 0) then
        write(6, *) 'Error in reading freq_cfgs namelist in intervals.F90'
        write(6,*) ' Read status = ', nml_read_status
        backspace(iu)
        read(iu, '(A)') line
        write(6,*) 'Invalid line in freq_cfgs namelist is: ', trim(line)
      end if
      call xit('INTERVALS', -1)
      return

    else if (nml_read_status < 0) then
      if (mynode == 0) write(6, *) ' No freq_cfgs namelist found in file --> ABORT !!!!'
      call xit('INTERVALS', -2)
    end if
    ! Print the final frequency parameters
    if (mynode == 0) then
       write(6, *) "Intervals namelist input"
       write(6, nml = freq_cfgs)
    end if

    return
  end subroutine intervals_nml_input

  subroutine saving9()
  !
  !     * mar 22/19 - j. cole    add "LSST/ISST" to save site data
  !     * nov 03/18 - m.lazare.  add "LS3HR" for cmip6 data output.
  !     * apr 25/10 - j.cole.    new version for gcm15i:
  !     *                        - add iscosp/lscosp for cosp simulator.
  !     * dec 03/07 - l.solheim/ previous version saving8 for gcm15g/h:
  !     *             m.lazare.  - calls revised savingx instead of saving.
  !     *                        - implicit none imposed with promotion
  !     *                          as necessary.
  !     * feb 15/05 - m.lazare.  previous version saving7 before gcm15g.
  !
  !     * set logical :: switches for saving or not the sp,gg,beg and rad fields
  !     * also to save certain fields every day and possibly at higher
  !     * frequency, save the tracers at different frequencies
  !     * and compute or not the longwave and shortwave radiation.
  !
   use times_mod, only : delt, ndays, nsecs
   implicit none
   !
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
   integer(kind=8) :: numsec !< Variable description\f$[units]\f$
   integer(kind=8) :: ndays8 !< Variable description\f$[units]\f$
   integer(kind=8) :: nsecs8 !< Variable description\f$[units]\f$
   integer   :: idt !< Variable description\f$[units]\f$
   integer   :: isday !< Variable description\f$[units]\f$
   integer   :: is1hr !< Timestep count for 1-hour interval \f$[units]\f$
   integer   :: is3hr !< Timestep count for 3-hour interval \f$[units]\f$
   integer   :: is6hr !< Timestep count for 6-hour interval \f$[units]\f$

   ndays8=ndays
   nsecs8=nsecs
   numsec=ndays8*86400_8+nsecs8
   if (numsec < 0)            call xit('SAVING9', -1)  ! trap overflow
   idt   =int(delt)
   isday =24*int(3600./delt)
   is1hr = 1*int(3600./delt)
   is3hr = 3*int(3600./delt)
   is6hr = 6*int(3600./delt)   
   !
   call savingx(lssp ,issp ,idt,numsec)
   call savingx(lsgg ,isgg ,idt,numsec)
   call savingx(lsrad,israd,idt,numsec)
   call savingx(lsday,isday,idt,numsec)
   call savingx(lcsw, icsw, idt,numsec)
   call savingx(lclw, iclw, idt,numsec)
   call savingx(lsbeg,isbeg,idt,numsec)
   call savingx(lstr, istr, idt,numsec)
   call savingx(lshf, ishf, idt,numsec)
   call savingx(ls1hr,is1hr,idt,numsec)
   call savingx(ls3hr,is3hr,idt,numsec)
   call savingx(ls6hr,is6hr,idt,numsec)   
   call savingx(lscosp, icsw, idt,numsec)
   call savingx(lsst, isst, idt,numsec)
   !
   !     * tracer saving frequency must be a multiple of general
   !     * spectral saving so that diagnostic operations such as
   !     * interpolation to pressure (through the use of lnsp) will
   !     * function.
   !
   if (mod(istr,issp)/=0)            call xit('SAVING9', -2)

   return
  end subroutine saving9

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

   integer(kind=8), intent(in) :: numsec !< Variable description\f$[units]\f$
   integer, intent(in)   :: isav !< Variable description\f$[units]\f$
   integer, intent(in)   :: idt !< Variable description\f$[units]\f$
   logical, intent(out)  :: lsav !< Variable description\f$[units]\f$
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
   integer(kind=8) :: numseci !<
   integer(kind=8) :: intsav !<
   integer(kind=8) :: modnow !<
   integer(kind=8) :: modnxt !<

   !---------------------------------------------------------------------
   lsav=.false.
   if (isav > 0) then
     !
     intsav=isav*idt
     numseci=numsec+idt
     modnow=mod(numsec ,intsav)
     modnxt=mod(numseci,intsav)
     if  (isav == 1 &
         .or. modnow <= 0 &
         .or.(modnxt-modnow < idt .and. modnxt /= 0)) lsav=.true.
     !
   end if

   return
  end subroutine savingx
   !
 end module intervals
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
