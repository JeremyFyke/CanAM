!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getspex(nf,phis,ps,t,p,c,es,la,lm,ilev,levs,ls,lh,idiv, &
                   latotal,lmtotal,lsrtotal,gll)
  !
  !     * nov 03/03 - m.lazare. new version based on getspe, which
  !     *                       calls new routine "GETSPN" using
  !     *                       work array "GLL", to get load-balanced
  !     *                       spectral data applicable to each node.
  !     * sep 27/92 - m.lazare. - previous version getspe.
  !
  !     * gets initial spectral variables for the g.c.m. from file nf.
  !     * ls,lh = label sigma values for full,half levels.
  !
  !     * input file nf1 must contain spectral fields ....
  !     * mountains            - 1 level
  !     * ln(surface pressure) - 1 level
  !     * temperature          - half levels 1 to ilev.
  !     * vorticity,divergence - full levels 1 to ilev (in pairs)
  !     * moisture variable    - half levels (ilev-levs+1) to ilev
  !
  !     * note - if any field is missing, the program stops.
  !
  implicit none
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer :: l
  integer, intent(in) :: la
  integer, intent(in) :: latotal
  integer, intent(in) :: levs  !< Number of moisture levels in the vertical \f$[unitless]\f$
  integer, intent(in) :: lm
  integer, intent(in) :: lmtotal
  integer :: n
  integer, intent(in) :: nf
  integer :: nc4to8

  complex, intent(inout) :: phis(1)     !< Variable description\f$[units]\f$
  complex, intent(inout) :: ps(1)       !< Variable description\f$[units]\f$
  complex, intent(inout) :: t(la,1)     !< Variable description\f$[units]\f$
  complex, intent(inout) :: p(la,1)     !< Variable description\f$[units]\f$
  complex, intent(inout) :: c(la,1)     !< Variable description\f$[units]\f$
  complex, intent(inout) :: es(la,1)    !< Variable description\f$[units]\f$
  complex, intent(inout) :: gll(latotal)!< Variable description\f$[units]\f$

  integer, intent(in), dimension(1) :: ls !< Variable description\f$[units]\f$
  integer, intent(in), dimension(1) :: lh !< Variable description\f$[units]\f$
  integer, intent(in), dimension(2,lmtotal + 1) :: lsrtotal !< Variable description\f$[units]\f$
  integer, dimension(8) :: ibuf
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
  !
  !     * node information.
  !
  integer*4 :: mynode
  common /mpinfo/ mynode

  logical :: ok
  logical, intent(in) :: idiv
  !------------------------------------------------------------------
  !     * log of surface pressure (newtons /m**2) converted from mb.
  !
  call getspn(nf,ps,gll,latotal,lmtotal,la,lm,lsrtotal, &
              nc4to8("SPEC"),0,nc4to8("LNSP"),1,ok)
  if (mynode == 0) ps(1) = ps(1) + log(100.) * sqrt(2.0)
  !
  !     * mountains (m/sec)**2.
  !
  call getspn(nf,phis,gll,latotal,lmtotal,la,lm,lsrtotal, &
              nc4to8("SPEC"),0,nc4to8("PHIS"),1,ok)
  !
  !     * temperature  (deg k).
  !
  do l = 1,ilev
    call getspn(nf,t(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                nc4to8("SPEC"),0,nc4to8("TEMP"),lh(l),ok)
  end do ! loop 250
  !
  !     * vorticity and divergence (1./sec).
  !     * if idiv is false set divergence to zero.
  !
  do l = 1,ilev
    call getspn(nf,p(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                nc4to8("SPEC"),0,nc4to8("VORT"),ls(l),ok)
    !
    call getspn(nf,c(1,l),gll,latotal,lmtotal,la,lm,lsrtotal, &
                nc4to8("SPEC"),0,nc4to8(" DIV"),ls(l),ok)
    if (.not.idiv) call scof2(c(1,l),la,1,0)
  end do ! loop 350
  !
  !     * moisture variable.
  !
  if (levs == 0) return
  do n = 1,levs
    l = (ilev - levs) + n
    call getspn(nf, es(1,n),gll,latotal,lmtotal,la,lm,lsrtotal, &
                nc4to8("SPEC"),0,nc4to8("  ES"),lh(l),ok)
  end do ! loop 450
  return
  !------------------------------------------------------------------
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

