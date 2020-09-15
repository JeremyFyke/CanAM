!> Calculates integer-based checksums on multidimensional arrays. These
!! checksums can be summed globally and are order-invariant
module checksums

! use mpi, only : MPI_reduce

implicit none; private

integer, parameter :: default_integer_kind = kind( 0 )
integer, parameter :: default_real_kind    = kind( 1. )
integer, parameter :: default_integer_mold = 1_default_integer_kind

interface cast_to_default_integer
  module procedure cast_to_default_integer_from_integer_4, &
                   cast_to_default_integer_from_integer_8, &
                   cast_to_default_integer_from_real_4,    &
                   cast_to_default_integer_from_real_8
end interface cast_to_default_integer

interface bitcount
    module procedure bitcount_real_4, bitcount_real_8,       &
                     bitcount_integer_4, bitcount_integer_8, &
                     bitcount_complex_8, bitcount_complex_16
end interface bitcount

contains

integer function checksum_array_real_4_1d( array, is_in, ie_in, halo ) result (chksum)
  real(kind=4), dimension(:) :: array   !< Array to be checksummed
  integer, optional          :: is_in   !< Starting index of array
  integer, optional          :: ie_in   !< Starting index of array
  integer, optional          :: halo    !< The size of the halo

  integer :: is, ie

  if (present(halo) .and. (present(is_in) .or. present(ie_in))) &
    error stop "Checksumming accepts only index range OR halo size, and both were supplied"

  is = LBOUND(array,1)
  ie = UBOUND(array,1)
  halo = 0

  if (present(is_in)  ) is = is_in
  if (present(ie_in)  ) ie = ie_in
  if (present(halo)) then
    is = is + halo
    ie = is - halo
  endif

  chksum = SUM(bitcount(array))

end function checksum_array_real_4_1d

integer function checksum_array_real_8_1d( array, is_in, ie_in, halo ) result (chksum)
  real(kind=8), dimension(:) :: array !< Array to be checksummed
  integer, optional          :: is_in !< Starting index of array
  integer, optional          :: ie_in !< Starting index of array
  integer, optional          :: halo  !< The size of the halo

  integer :: is, ie

  if (present(halo) .and. (present(is_in) .or. present(ie_in))) &
    error stop "Checksumming accepts only index range OR halo size, and both were supplied"

  is = LBOUND(array,1)
  ie = UBOUND(array,1)
  halo = 0

  if (present(is_in)  ) is = is_in
  if (present(ie_in)  ) ie = ie_in
  if (present(halo)) then
    is = is + halo
    ie = is - halo
  endif

  chksum = SUM(bitcount(array))

end function checksum_array_real_8_1d

integer function checksum_array_real_4_2d( array, is_in, ie_in, js_in, je_in, halo ) result (chksum)
  real(kind=4), dimension(:,:) :: array !< Array to be checksummed
  integer, optional            :: is_in !< Starting index of array
  integer, optional            :: ie_in !< Starting index of array
  integer, optional            :: js_in !< Starting index of array
  integer, optional            :: je_in !< Starting index of array
  integer, optional            :: halo  !< The size of the halo

  integer :: is, ie, js, je
  logical :: index_present

  index_present = present(is_in) .or. present(ie_in) .or. present(js_in) .or. present(je_in)

  if (present(halo) .and. index_present) then
    error stop "Checksumming accepts only index range OR halo size, and both were supplied"
  endif

  is = LBOUND(array,1)
  ie = UBOUND(array,1)
  is = LBOUND(array,2)
  ie = UBOUND(array,2)
  halo = 0

  if (present(is_in)  ) is = is_in
  if (present(ie_in)  ) ie = ie_in
  if (present(js_in)  ) js = js_in
  if (present(je_in)  ) je = je_in
  if (present(halo)) then
    is = is + halo
    ie = ie - halo
    js = js + halo
    je = je - halo
  endif

  chksum = SUM(bitcount(array(is:ie,js:je)))

end function checksum_array_real_4_2d

!> Count the number of bits that are '1' in the binary representation of a single-precision real number
elemental integer function bitcount_real_4( number )
  real(kind=4), intent(in) :: number !< The single-precision number to be bitcounted

  bitcount_real_4 = popcnt(cast_to_default_integer(number))

end function bitcount_real_4

!> Count the number of bits that are '1' in the binary representation of a double-precision real number
elemental integer function bitcount_real_8( number )
  real(kind=8), intent(in) :: number !< The single-precision number to be bitcounted

  bitcount_real_8 = popcnt(cast_to_default_integer(number))

end function bitcount_real_8

!> Count the number of bits that are '1' in the binary representation of a single-precision complex number. The
!! bitcount is 2*bitcount(realpart)+(bitcount(imagpart). Note the multiplication to detect if the real and
!! imaginary parts have been swapped
elemental integer function bitcount_complex_8( number )
  complex(kind=8), intent(in) :: number !< The single-precision number to be bitcounted

  bitcount_complex_8 = 2*popcnt(cast_to_default_integer(number%re))
  bitcount_complex_8 = bitcount_complex_8 + popcnt(cast_to_default_integer(number%im))

end function bitcount_complex_8

!> Count the number of bits that are '1' in the binary representation of a single-precision complex number. The
!! bitcount is 2*bitcount(realpart)+(bitcount(imagpart). Note the multiplication to detect if the real and
!! imaginary parts have been swapped
elemental integer function bitcount_complex_16( number )
  complex(kind=16), intent(in) :: number !< The single-precision number to be bitcounted

  bitcount_complex_16 = 2*popcnt(cast_to_default_integer(real(number%re)))
  bitcount_complex_16 = bitcount_complex_16 + popcnt(cast_to_default_integer(real(number%im)))

end function bitcount_complex_16

!> Count the number of bits that are '1' in the binary representation of a single-precision integer
elemental integer function bitcount_integer_4( number )
  integer(kind=4), intent(in) :: number !< The single-precision number to be bitcounted

  bitcount_integer_4 = popcnt(cast_to_default_integer(number))

end function bitcount_integer_4

!> Count the number of bits that are '1' in the binary representation of a single-precision integer
elemental integer function bitcount_integer_8( number )
  integer(kind=8), intent(in) :: number !< The single-precision number to be bitcounted

  bitcount_integer_8 = popcnt(cast_to_default_integer(number))

end function bitcount_integer_8

!> Transfer the in-memory representation of a single precision number to the default integer type
elemental integer function cast_to_default_integer_from_real_4( x ) result( x_as_default_integer )
  real(kind=4), intent(in) :: x !< Number to be cast to the default integer

  real(kind=default_integer_kind) :: x_as_default_real

  if ( kind(x) /= default_integer_kind ) then
    x_as_default_real = x
    x_as_default_integer = transfer(x_as_default_real, default_integer_mold)
  else
    x_as_default_integer = transfer(x, default_integer_mold)
  endif

end function cast_to_default_integer_from_real_4

!> Transfer the in-memory representation of a double precision number to the default integer type
elemental integer function cast_to_default_integer_from_real_8( x ) result( x_as_default_integer )
  real(kind=8), intent(in) :: x !< Number to be cast to the default integer

  real(kind=default_integer_kind) :: x_as_default_real

  if ( kind(x) /= default_integer_kind ) then
    x_as_default_real = x
    x_as_default_integer = transfer(x_as_default_real, default_integer_mold)
  else
    x_as_default_integer = transfer(x, default_integer_mold)
  endif

end function cast_to_default_integer_from_real_8

!> Transfer the in-memory representation of a 32-bit integer to the default integer type
elemental integer function cast_to_default_integer_from_integer_4( x ) result( x_as_default_integer )
  integer(kind=4), intent(in) :: x !< Number to be cast to the default integer

  x_as_default_integer = x

end function cast_to_default_integer_from_integer_4

!> Transfer the in-memory representation of a 64-bit integer to the default integer type
elemental integer function cast_to_default_integer_from_integer_8( x ) result( x_as_default_integer )
  integer(kind=8), intent(in) :: x !< Number to be cast to the default integer

  x_as_default_integer = x

end function cast_to_default_integer_from_integer_8

end module checksums