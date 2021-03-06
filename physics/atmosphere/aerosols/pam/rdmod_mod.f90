!
module rdmod
  !
  !     * dec 10/2017  k.vonsalzen   revised for new aerosol opt. prop.
  !     * feb 10/2015  k.vonsalzen   new version for gcm18:
  !     *                          - added sizes {nhs,nrs,nvs} and
  !     *                            revised calculation for idim2,
  !     *                            in conjunction with changes
  !     *                            to mix3aero and ssaltaerop in
  !     *                            lssub.
  !     * june 6/2013. j.li, k.vonsalzen. original version for gcm17.
  implicit real (a-h,o-z), integer (i-n)
  !
  integer, parameter  :: nbs = 4 !<
  integer, parameter  :: nbl = 9 !<
  integer, parameter  :: nh = 7 !<
  integer, parameter  :: nr = 11 !<
  integer, parameter  :: nv = 5 !<
  integer, parameter  :: nf1 = 11 !<
  integer, parameter  :: nf2 = 13 !<
  integer, parameter  :: nhs = 11 !<
  integer, parameter  :: nrs = 6 !<
  integer, parameter  :: nvs = 3 !<
  integer, parameter  :: idim2=nhs*nrs*nvs !<
  !
  real, dimension(idim2,5) :: sgt2 !<
  real, dimension(idim2,5) :: somgt2 !<
  real, dimension(idim2,6) :: sextt2 !<
  real, dimension(idim2,9) :: sabst2 !<
  !
end module rdmod
