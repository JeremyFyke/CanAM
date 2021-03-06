integer function mvidx(v,n,x)

  !     * may 12/2004 - l.solheim
  !     *
  !     * given a monotonic vector v of length n and a value x,
  !     * return the index mvidx such that x is between
  !     * v(mvidx) and v(mvidx+1).
  !     *
  !     * v must be monotonic, either increasing of decreasing.
  !     * there is no check on whether or not this vector is
  !     * monotonic.
  !     *
  !     * this function returns 1 or n-1 if x is out of range.
  !     *
  !     * input:
  !     *
  !     *   real    :: v(n) ...monitonic vector (increasing or decreasing)
  !     *   integer :: n    ...size of v
  !     *   real    :: x    ...single real :: value
  !     *
  !     * output:
  !     *
  !     *   v(mvidx) .le/>= x <=/>= v(mvidx+1)
  !
  !-----------------------------------------------------------------------
  implicit real (a - h,o - z),       integer (i - n)

  real :: x !<
  real, dimension(n) :: v !<
  integer :: n !<
  integer :: jl !<
  integer :: jm !<
  integer :: ju !<
  !-----------------------------------------------------------------------

  if (x == v(1)) then
    mvidx = 1
    return
  end if
  if (x == v(n)) then
    mvidx = n - 1
    return
  end if
  jl = 1
  ju = n
  do while (ju - jl > 1)
    jm = (ju + jl)/2
    if ((v(n) > v(1)).eqv.(x > v(jm))) then
      jl = jm
    else
      ju = jm
    end if
  end do
  mvidx = jl
  return
end
