!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module mpi_info_mod
  implicit none
!     * nov 14/2003 - d.robitaille

!     define some variable types for mpi communication

  integer(kind=4) :: coupler !<
  integer(kind=4) :: atmos !<
  integer(kind=4) :: ocean !<
  character(len=8) :: member(0:1000) !<
  !
  !     * number of communicator.
  !
  integer(kind=4) :: agcm_commwrld !<
  integer(kind=4) :: my_cmplx_type !<
  integer(kind=4) :: my_real_type !<
  integer(kind=4) :: my_int_type !<
  !
  !     * On the IBM, the mpi_integer is 32 bits.  mpi_int_sz is the number of
  !     * mpi_integers that comprise an integer so normally mpi_int_sz
  !     * is 2.  That is there are two 32 bit integers in a 64-bit integer.
  !
  integer(kind=4) :: mpi_int_sz !<

  !     * number of nodes.
  integer :: mynode = 0
  integer :: nnode = 1 !<
  
 end module mpi_info_mod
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
