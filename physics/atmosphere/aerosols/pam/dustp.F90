subroutine dustp (pn0,phi0,psi,ilga,isec, &
                  flnd,gt,smfr,fn,zspd,ustard, &
                  suz0,slai,spot,st02,st03,st04,st06, &
                  st13,st14,st15,st16,st17, &
                  isvdust,defa,defc, &
                  fall,fa10,fa2,fa1, &
                  duwd,dust,duth,usmk, &
                  diagmas,diagnum,isdust)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     caculation of size-dependent dust flux.
  !
  !     history:
  !     --------
  !     * feb 05/2015 - m.lazare/     new version for gcm18:
  !     *               k.vonsalzen.  - flnd passed in instead of {gc,mask},
  !     *                               for fractional land mask support. this is
  !     *                               then passed on in call to dufcc.
  !     *                               this eliminates the bug where had "mask(il)==-0.5".
  !     *                             - {zspd,ustard} passed in instead of {sfcu,sfcv,gust}
  !     *                               because this screen-level quantity
  !     *                               already calculated in earlier routines.
  !     * nov 14/2013 - m.lazare      cuscpla parameter value declaration
  !     *                             removed and no longer passed to dufcc.
  !     * aug 25/2009 - k.vonsalzen   modified for aerocom size parameters
  !                                   and emission flux from bulk scheme.
  !     * sep  4/2008 - k.vonsalzen   new
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  use sdcode
  use duparm1
  !
  implicit none
  integer :: il
  integer, intent(in) :: ilga
  integer :: is
  integer, intent(in) :: isdust
  integer, intent(in) :: isec
  integer, intent(in) :: isvdust
  !
  real, intent(in),  dimension(ilga) :: flnd !<
  real, intent(in),  dimension(ilga) :: gt !<
  real, intent(in),  dimension(ilga) :: smfr !<
  real, intent(in),  dimension(ilga) :: fn !<
  real, intent(in),  dimension(ilga) :: zspd !<
  real, intent(in),  dimension(ilga) :: ustard !<
  real, intent(in),  dimension(ilga) :: suz0 !<
  real, intent(in),  dimension(ilga) :: slai !<
  real, intent(in),  dimension(ilga) :: spot !<
  real, intent(in),  dimension(ilga) :: st02 !<
  real, intent(in),  dimension(ilga) :: st03 !<
  real, intent(in),  dimension(ilga) :: st04 !<
  real, intent(in),  dimension(ilga) :: st06 !<
  real, intent(in),  dimension(ilga) :: st13 !<
  real, intent(in),  dimension(ilga) :: st14 !<
  real, intent(in),  dimension(ilga) :: st15 !<
  real, intent(in),  dimension(ilga) :: st16 !<
  real, intent(in),  dimension(ilga) :: st17 !<
  real, intent(out), dimension(ilga,isec) :: pn0 !<
  real, intent(out), dimension(ilga,isec) :: phi0 !<
  real, intent(out), dimension(ilga,isec) :: psi !<
  real, intent(out), dimension(ilga,isdust * 2) :: diagmas !<
  real, intent(out), dimension(ilga,isdust * 2) :: diagnum !<
  !
  real, dimension(nclass) :: uth !<
  real, dimension(nats,nclass) :: srel !<
  real, dimension(nats,nclass) :: srelv !<
  real, dimension(nats,nclass) :: su_srelv !<
  real, dimension(ilga,isec) :: tdflx !<
  real, dimension(ilga,isec) :: tdsize !<
  real, dimension(ilga,isec) :: tdvar !<
  real, dimension(ilga) :: tdmask !<
  !
  real, intent(out), dimension(ilga) :: defa !<
  real, intent(out), dimension(ilga) :: defc !<
  real, intent(out), dimension(ilga) :: fall !<
  real, intent(out), dimension(ilga) :: fa10 !<
  real, intent(out), dimension(ilga) :: fa2 !<
  real, intent(out), dimension(ilga) :: fa1 !<
  real, intent(out), dimension(ilga) :: duwd !<
  real, intent(out), dimension(ilga) :: dust !<
  real, intent(out), dimension(ilga) :: duth !<
  real, intent(out), dimension(ilga) :: usmk !<
  !-----------------------------------------------------------------------
  !     * dust emission from the surface
  !
  call duinit1(uth,srel,srelv,su_srelv,cuscpla)
  !
  call dufcc (flnd,gt,smfr,fn,zspd,ustard, &
              suz0,slai,spot,st02,st03,st04,st06, &
              st13,st14,st15,st16,st17, &
              uth,srel,srelv,su_srelv, &
              tdflx,tdsize,tdvar,tdmask,ilga,isec, &
              isvdust,defa,defc, &
              fall,fa10,fa2,fa1, &
              duwd,dust,duth,usmk, &
              diagmas,diagnum,isdust)
  !
  !-----------------------------------------------------------------------
  !     * initialization of pla parameters.
  !
  pn0 = 0.
  phi0 = yna
  psi = yna
  !
  !     * emission flux expressed in terms of pla parameters for
  !       log-normal size distribution.
  !
  do il = 1,ilga
    if (tdmask(il) == 1.) then
      do is = 1,isec
        pn0 (il,is) = tdflx(il,is) * &
                      1./(sqrt(2. * ypi) * log(tdvar(il,is)))
        phi0(il,is) = log(tdsize(il,is)/r0)
        psi (il,is) = 1./(2. * log(tdvar(il,is)) ** 2)
      end do
    end if
  end do
  !
end subroutine dustp
