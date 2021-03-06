!
module cnparmb
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     basic parameters for ccn calculations, relevant to tabulated
  !     growth data.
  !
  !     history:
  !     --------
  !     * aug 10/2006 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  implicit real (a-h,o-z), integer (i-n)
  !
  type pntdp
    integer :: ibt !<
    logical, allocatable, dimension(:) :: flg !<
    real, allocatable, dimension(:) :: bsbmin !<
    real, allocatable, dimension(:) :: bsbmax !<
    real, allocatable, dimension(:,:) :: bsb !<
    real, allocatable, dimension(:,:) :: pntl !<
    real, allocatable, dimension(:,:) :: derl !<
    real, allocatable, dimension(:,:) :: pntu !<
    real, allocatable, dimension(:,:) :: deru !<
  end type pntdp
  type pntds
    real, allocatable, dimension(:)  :: pnt !<
    real, allocatable, dimension(:)  :: der !<
  end type pntds
  type reg
    integer :: ibt !<
    logical, allocatable, dimension(:,:) :: kopen !<
    integer, allocatable, dimension(:,:) :: ipnts !<
    type(pntds), allocatable, dimension(:,:) :: xp,tp
  end type reg
  !
end module cnparmb
