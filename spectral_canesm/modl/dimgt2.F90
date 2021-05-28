!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine dimgt2(lsrtot,lmtot,lsr,la,lm,mindex)
  !
  !     * nov 04/03 - m.lazare, based on dimgt, except that now lm
  !     *                       is known (passed from gcmparm) and no
  !     *                       lrlmt. results are applicable for the
  !     *                       complete triangle (as before) as well as
  !     *                       the node values (ie subset of m-space).
  !     * dec 03/93 - g. j. b.  - previous version dimgt.
  !
  !     * computes row length information for spectral arrays.
  !
  !     * lsr(1,m),lsr(2,m) = first word in row m of spectral,alp arrays.
  !     * lm = number of spectral rows.
  !     * la = total length of spectral array (complex :: words).
  !     * THE ABOVE IS FOR EACH NODE'S VALUES. THE RESPECTIVE "TOT"
  !     * arrays is for the total triangle. both are required by the model.
  !
  !     * in addition, the "TRUE" values of "M" for the local node
  !     * arrays are calculated and stored respectively in "MINDEX".
  !
  implicit none
  integer, intent(in) :: la
  integer, intent(in) :: lm
  integer :: lmh
  integer :: lmp
  integer :: lmptot
  integer, intent(in) :: lmtot
  integer :: lrtot
  integer :: lsrinc
  integer :: m
  integer :: mc
  integer :: mend
  integer :: mn
  integer :: mstart
  integer :: mval
  integer, intent(inout) :: lsrtot(2,lmtot+1) !< Variable description\f$[units]\f$
  integer, intent(inout) :: lsr(2,lm+1) !< Variable description\f$[units]\f$
  integer, intent(inout), dimension(lm) :: mindex !< Variable description\f$[units]\f$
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

  integer*4 :: mynode !<
  !
  common /mpinfo/ mynode
  !---------------------------------------------------------------------
  !     * first do the calculations for the complete triangle.
  !
  lrtot=lmtot   ! for triangular truncation.
  lsrtot(1,1)=1
  lsrtot(2,1)=1
  lmptot=lmtot+1
  do m=2,lmptot
    lsrtot(1,m)=lsrtot(1,m-1)+lrtot-(m-2)
    lsrtot(2,m)=lsrtot(2,m-1)+lrtot-(m-3)
  end do ! loop 100
  !
  lmh=lmtot/2
  mc=0
  mn=0
  !
  !     * mpi hook.
  !
  mstart=mynode*lm+1
  mend  =mynode*lm+lm
  !
  !     * construct "RECTANGLE" from pairs of low/high zonal wavenumbers.
  !
  do m=1,lmh
    !
    mval=m
    mc=mc+1
    if (mc>=mstart .and. mc .le. mend) then
      mn=mn+1
      mindex(mn)=mval
    end if
    !
    mval=lmtot-m+1
    mc=mc+1
    if (mc>=mstart .and. mc .le. mend) then
      mn=mn+1
      mindex(mn)=mval
    end if
    !
  end do ! loop 150
  !
  !     * now the values applicable to each node.
  !
  lsr(1,1)=1
  lsr(2,1)=1
  lmp=lm+1
  do m=2,lmp
    mval=mindex(m-1)
    lsrinc=lmtot-mval+1
    lsr(1,m)=lsr(1,m-1)+lsrinc
    lsr(2,m)=lsr(2,m-1)+lsrinc+1
  end do ! loop 200
  !
  !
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
