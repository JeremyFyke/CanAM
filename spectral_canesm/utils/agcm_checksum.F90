module agcm_checksum

use iso_fortran_env, only : STDOUT => output_unit, int32
use mpi,             only : MPI_INTEGER, MPI_COMM_WORLD, MPI_SUM
use checksums,       only : checksum_low => checksum

implicit none; private
interface checksum
  module procedure agcm_checksum_array_real_4_1d, &
                   agcm_checksum_array_real_8_1d, &
                   agcm_checksum_array_complex_4_1d, &
                   agcm_checksum_array_complex_8_1d, &
                   agcm_checksum_array_integer_4_1d, &
                   agcm_checksum_array_integer_8_1d, &
                   agcm_checksum_array_real_4_2d, &
                   agcm_checksum_array_real_8_2d, &
                   agcm_checksum_array_complex_4_2d, &
                   agcm_checksum_array_complex_8_2d, &
                   agcm_checksum_array_integer_4_2d, &
                   agcm_checksum_array_integer_8_2d, &
                   agcm_checksum_array_real_4_3d, &
                   agcm_checksum_array_real_8_3d, &
                   agcm_checksum_array_complex_4_3d, &
                   agcm_checksum_array_complex_8_3d, &
                   agcm_checksum_array_integer_4_3d, &
                   agcm_checksum_array_integer_8_3d
end interface checksum

integer, parameter :: MPI_INT_KIND = kind(MPI_INTEGER)
integer, parameter :: CHKSUM_MOD = 10000000

integer(kind=MPI_INT_KIND), save :: AGCM_COMM_WORLD = -1
integer(kind=MPI_INT_KIND), save :: AGCM_COMM_ROOT  = -1
integer(kind=MPI_INT_KIND), save :: AGCM_RANK       = -1


public :: init_agcm_checksum
public :: checksum_dynamic_state
public :: checksum

contains

!> Calculate the checksums for variables that describe the dynamic state of the model
subroutine checksum_dynamic_state( P, C, T, ES, PS, write_unit_in )
  complex, dimension(:) :: P !< Vorticity
  complex, dimension(:) :: C !< Divergence
  complex, dimension(:) :: T !< Temperature
  complex, dimension(:) :: ES !< Specific humidity
  complex, dimension(:) :: PS !< Surface pressure
  integer, optional     :: write_unit_in !< The 'unit' to write to, either a file or by default STDOUT

  integer :: array_chksum, out_unit

  out_unit = STDOUT
  if (present(write_unit_in)) out_unit = write_unit_in

  array_chksum = checksum(P,  "P (vorticity) at model finalization",          out_unit=out_unit)
  array_chksum = checksum(C,  "C (divergence) at model finalization",         out_unit=out_unit)
  array_chksum = checksum(T,  "T (temperature) at model finalization",        out_unit=out_unit)
  array_chksum = checksum(ES, "ES (specific humidity) at model finalization", out_unit=out_unit)
  array_chksum = checksum(PS, "PS (surface pressure) at model finalization",  out_unit=out_unit)

end subroutine checksum_dynamic_state

!> Store information within the module about the MPI Comm world of the AGCM
subroutine init_agcm_checksum( comm_world, root_pe, rank )
  integer(kind=MPI_INT_KIND), intent(in) :: comm_world !< The MPI_COMM_WORLD this processor belongs to
  integer(kind=MPI_INT_KIND), intent(in) :: root_pe    !< The first processor in this comm_world
  integer(kind=MPI_INT_KIND), intent(in) :: rank       !< The rank of this processor within the comm_world

  AGCM_COMM_WORLD = comm_world
  AGCM_COMM_ROOT  = root_pe
  AGCM_RANK       = rank

end subroutine init_agcm_checksum

!> CanAM wrapper to checksum a 1d array of 32-bit real
function agcm_checksum_array_real_4_1d( array, msg, is, ie, out_unit ) result(global_chksum)
  real(kind=4), dimension(:),  intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum (i-direction)
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum (i-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_1d.inc"

end function agcm_checksum_array_real_4_1d

!> CanAM wrapper to checksum a 1d array of 64-bit real
function agcm_checksum_array_real_8_1d( array, msg, is, ie, out_unit ) result(global_chksum)
  real(kind=8), dimension(:),  intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum (i-direction)
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum (i-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_1d.inc"

end function agcm_checksum_array_real_8_1d

!> CanAM wrapper to checksum a 1d array of 32-bit complex
function agcm_checksum_array_complex_4_1d( array, msg, is, ie, out_unit ) result(global_chksum)
  complex(kind=4), dimension(:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum (i-direction)
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum (i-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_1d.inc"

end function agcm_checksum_array_complex_4_1d

!> CanAM wrapper to checksum a 1d array of 64-bit complex
function agcm_checksum_array_complex_8_1d( array, msg, is, ie, out_unit ) result(global_chksum)
  complex(kind=8), dimension(:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum (i-direction)
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum (i-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_1d.inc"

end function agcm_checksum_array_complex_8_1d

!> CanAM wrapper to checksum a 1d array of 32-bit integer
function agcm_checksum_array_integer_4_1d( array, msg, is, ie, out_unit ) result(global_chksum)
  integer(kind=4), dimension(:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum (i-direction)
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum (i-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_1d.inc"

end function agcm_checksum_array_integer_4_1d

!> CanAM wrapper to checksum a 1d array of 64-bit integer
function agcm_checksum_array_integer_8_1d( array, msg, is, ie, out_unit ) result(global_chksum)
  integer(kind=8), dimension(:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum (i-direction)
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum (i-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_1d.inc"

end function agcm_checksum_array_integer_8_1d

!> CanAM wrapper to checksum a 2d array of 32-bit real
function agcm_checksum_array_real_4_2d( array, msg, is, ie, js, je, out_unit ) result(global_chksum)
  real(kind=4), dimension(:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum (i-direction)
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum (i-direction)
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_1d.inc"

end function agcm_checksum_array_real_4_2d

!> CanAM wrapper to checksum a 2d array of 64-bit real
function agcm_checksum_array_real_8_2d( array, msg, is, ie, js, je, out_unit ) result(global_chksum)
  real(kind=8), dimension(:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_2d.inc"

end function agcm_checksum_array_real_8_2d

!> CanAM wrapper to checksum a 2d array of 32-bit complex
function agcm_checksum_array_complex_4_2d( array, msg, is, ie, js, je, out_unit ) result(global_chksum)
  complex(kind=4), dimension(:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_2d.inc"

end function agcm_checksum_array_complex_4_2d

!> CanAM wrapper to checksum a 2d array of 64-bit complex
function agcm_checksum_array_complex_8_2d( array, msg, is, ie, js, je, out_unit ) result(global_chksum)
  complex(kind=8), dimension(:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_2d.inc"

end function agcm_checksum_array_complex_8_2d

!> CanAM wrapper to checksum a 2d array of 32-bit integer
function agcm_checksum_array_integer_4_2d( array, msg, is, ie, js, je, out_unit ) result(global_chksum)
  integer(kind=4), dimension(:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_2d.inc"

end function agcm_checksum_array_integer_4_2d

!> CanAM wrapper to checksum a 2d array of 64-bit integer
function agcm_checksum_array_integer_8_2d( array, msg, is, ie, js, je, out_unit ) result(global_chksum)
  integer(kind=8), dimension(:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_2d.inc"

end function agcm_checksum_array_integer_8_2d

!> CanAM wrapper to checksum a 3d array of 32-bit real
function agcm_checksum_array_real_4_3d( array, msg, is, ie, js, je, ks, ke, out_unit ) result(global_chksum)
  real(kind=4), dimension(:,:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum (i-direction)
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum (i-direction)
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: ks    !< Starting index to checksum (k-direction)
  integer, optional,           intent(in) :: ke    !< Ending index of array to checksum (k-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_2d.inc"

end function agcm_checksum_array_real_4_3d

!> CanAM wrapper to checksum a 3d array of 64-bit real
function agcm_checksum_array_real_8_3d( array, msg, is, ie, js, je, ks, ke, out_unit ) result(global_chksum)
  real(kind=8), dimension(:,:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: ks    !< Starting index to checksum (k-direction)
  integer, optional,           intent(in) :: ke    !< Ending index of array to checksum (k-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_3d.inc"

end function agcm_checksum_array_real_8_3d

!> CanAM wrapper to checksum a 3d array of 32-bit complex
function agcm_checksum_array_complex_4_3d( array, msg, is, ie, js, je, ks, ke, out_unit ) result(global_chksum)
  complex(kind=4), dimension(:,:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: ks    !< Starting index to checksum (k-direction)
  integer, optional,           intent(in) :: ke    !< Ending index of array to checksum (k-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum


  include "agcm_checksum_3d.inc"

end function agcm_checksum_array_complex_4_3d

!> CanAM wrapper to checksum a 3d array of 64-bit complex
function agcm_checksum_array_complex_8_3d( array, msg, is, ie, js, je, ks, ke, out_unit ) result(global_chksum)
  complex(kind=8), dimension(:,:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: ks    !< Starting index to checksum (k-direction)
  integer, optional,           intent(in) :: ke    !< Ending index of array to checksum (k-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_3d.inc"

end function agcm_checksum_array_complex_8_3d

!> CanAM wrapper to checksum a 3d array of 32-bit integer
function agcm_checksum_array_integer_4_3d( array, msg, is, ie, js, je, ks, ke, out_unit ) result(global_chksum)
  integer(kind=4), dimension(:,:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: ks    !< Starting index to checksum (k-direction)
  integer, optional,           intent(in) :: ke    !< Ending index of array to checksum (k-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_3d.inc"

end function agcm_checksum_array_integer_4_3d

!> CanAM wrapper to checksum a 3d array of 64-bit integer
function agcm_checksum_array_integer_8_3d( array, msg, is, ie, js, je, ks, ke, out_unit ) result(global_chksum)
  integer(kind=8), dimension(:,:,:), intent(in) :: array !< The array to be checksummed
  character(len=*),            intent(in) :: msg   !< A message to accompany the checksum
  integer, optional,           intent(in) :: is    !< Starting index to checksum
  integer, optional,           intent(in) :: ie    !< Ending index of array to checksum
  integer, optional,           intent(in) :: js    !< Starting index to checksum (j-direction)
  integer, optional,           intent(in) :: je    !< Ending index of array to checksum (j-direction)
  integer, optional,           intent(in) :: ks    !< Starting index to checksum (k-direction)
  integer, optional,           intent(in) :: ke    !< Ending index of array to checksum (k-direction)
  integer, optional,           intent(in) :: out_unit !< Where to write the message and checksum

  include "agcm_checksum_3d.inc"

end function agcm_checksum_array_integer_8_3d

end module agcm_checksum