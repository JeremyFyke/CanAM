!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine get_zonal(dataout, & ! output
                           nlat, & ! input
                           nlon, &
                           ilat, &
                           igrid, &
                           iday, &
                           nf, &
                           nlev, &
                           cname)

  !
  !     * dec 21/16 - j. cole
  !
  !     * gets zonal cross-sections of data from file nf and
  !     * create 3-d fields.
  !     * subroutine heavily based on getzon9.
  !

  implicit none

  !
  ! parameters
  !

  !
  ! input data
  !

  integer,intent(in) :: nlat !< Variable description\f$[units]\f$
  integer,intent(in) :: nlon !< Variable description\f$[units]\f$
  integer,intent(in) :: ilat !< Variable description\f$[units]\f$
  integer,intent(in) :: igrid !< Variable description\f$[units]\f$
  integer,intent(in) :: iday !< Variable description\f$[units]\f$
  integer,intent(in) :: nf !< Variable description\f$[units]\f$
  integer,intent(in) :: nlev !< Variable description\f$[units]\f$

  character(len = 4), intent(in) ::  cname    !< Variable description\f$[units]\f$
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
  ! output data
  !

  real, intent(out) :: dataout (igrid,nlev)

  !
  ! local data
  !
  logical :: ok

  real :: dataloc (nlat,nlev)

  integer :: maxx
  integer :: iz
  integer :: i
  integer :: j
  integer :: jstart
  integer :: jend
  integer :: nlath
  integer :: nlatq
  integer :: ni
  integer :: nl
  integer :: jsp
  integer :: jnp
  integer :: jse
  integer :: jne
  integer :: nc4to8
  integer :: ibuf
  integer :: idat
  integer :: mynode
  integer :: machine
  integer :: intsize
  integer :: igridm1


  !
  ! common blocks
  !

  common /icom/ ibuf(8),idat(1)
  common /machtyp/ machine, intsize
  common /mpinfo/ mynode

  !---------------------------------------------------------------------
  ! this subroutine reads in a zonal variable for a given timestep and
  ! "reorders" it into an array used by the agcm.  the array is a zonal,
  ! i.e., latitude and height/pressure.
  !---------------------------------------------------------------------

  !
  !     * allocate the array needed to read in the data.
  !
  !
  !     * find and read cross-section.
  !
  maxx = (nlat * nlev + 8) * machine

  rewind nf

  call find(nf,nc4to8("GRID"),iday,nc4to8(cname),1,ok)
  if (.not. ok) call xit('GET_ZONAL', - 1)

  iz = 1
  call getfld2(nf,dataloc,nc4to8("GRID"),iday,nc4to8(cname), &
                   iz,ibuf,maxx,ok)

  if (.not. ok) then
    print * , '0PROBLEM WITH DATA'
    call xit('GET_ZONAL', - 2)
  end if

  !
  !     * now "pack" the cross-section into a 3d array.
  !

  jstart = mynode * ilat + 1
  jend  = mynode * ilat + ilat

  !
  !     * process each level one at a time.
  !
  if (mod(nlat,4) /= 0) call xit('GET_ZONAL', - 5)

  nlath = nlat/2
  nlatq = nlat/4

  do iz = 1,nlev

    ni = 0
    nl = 0

    !
    !       * create reordered fields.
    !
    do j = 1,nlatq

      jsp = j
      nl = nl + 1
      if (nl >= jstart .and. nl <= jend) then
        do i = 1,nlon
          ni = ni + 1
          dataout(ni,iz) = dataloc (jsp,iz)
        end do ! i
      end if

      jnp = nlat - j + 1
      nl = nl + 1
      if (nl >= jstart .and. nl <= jend) then
        do i = 1,nlon
          ni = ni + 1
          dataout(ni,iz) = dataloc(jnp,iz)
        end do ! i
      end if

      jse = nlath - j + 1
      nl = nl + 1
      if (nl >= jstart .and. nl <= jend) then
        do i = 1,nlon
          ni = ni + 1
          dataout(ni,iz) = dataloc(jse,iz)
        end do ! i
      end if

      jne = nlath + j
      nl = nl + 1
      if (nl >= jstart .and. nl <= jend) then
        do i = 1,nlon
          ni = ni + 1
          dataout(ni,iz) = dataloc(jne,iz)
        end do ! i
      end if

    end do ! j
  end do ! iz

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
