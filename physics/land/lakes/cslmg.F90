!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine cslmg (hlakgat,llakgat,blakgat,nlakgat, &
                  tlakgat,t0lakgat,tslkgat,hicelgat,hdpthgat, &
                  expwgat,dtmpgat,tkelgat,delugat,gredgat,rhomgat, &
                  snogat,rhongat,tngat,angat,wsnogat, &
                  fsvgat,fsigat,fdlgat,fsggat,flggat,cszgat, &
                  ulgat,vlgat,tagat,qagat,rhoagat,padrgat,presgat, &
                  zrfmgat,zrfhgat,zdmgat,zdhgat,rpcpgat, &
                  trpcgat,spcpgat,tspcgat,rhsigat,radjgat, &
                  asvdgat,asidgat,fsdbgat,fsfbgat,fssbgat, &
                  refgat,bcsngat,depbgat,pregat, &
                  ikmos,iulak,nlakmax,nmk,nl,nm,ilg,nbs, &
                  hlakrow,llakrow,blakrow,nlakrow, &
                  tlakrow,t0lakrow,tslkrow,hicelrow,hdpthrow, &
                  expwrow,dtmprow,tkelrow,delurow,gredrow,rhomrow, &
                  snorot,rhonrot,tnrot,anrot,wsnorot, &
                  fsvrot,fsirot,fdlrot,fsgrot,flgrot,cszrow, &
                  ulrow,vlrow,tarow,qarow,rhoarow,padrrow,presrow, &
                  zrfmrow,zrfhrow,zdmrow,zdhrow,rpcprow, &
                  trpcrow,spcprow,tspcrow,rhsirow,radjrow, &
                  asvdrot,asidrot,fsdbrot,fsfbrot,fssbrot, &
                  refrot,bcsnrot,depbrow,prerow)
  !
  !     * dec 04/16 - m.lazare. - remove tile dimension for several lake fields.
  !     *                       - change "ROT" -> "ROW" for non-tiled fields.
  !     *                       - renamed lakeg-> cslmg.
  !     *                       - add "DEPB".
  !     * apr 13/15 - d.verseghy. local version for offline testing.
  !     * jan 18/12 - m.mackay.  gather operation for lake tile variables.
  !
  implicit none
  !
  integer, intent(in) :: nmk
  integer, intent(in) :: nl
  integer, intent(in) :: nm
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: nlakmax
  integer, intent(in) :: nbs  !< Number of wavelength intervals for solar radiative transfer \f$[unitless]\f$
  !
  integer, intent(in) :: iulak
  integer, intent(in), dimension(ilg) :: ikmos
  !
  !     * lake and snow fields.
  !
  real, intent(in), dimension(nl) :: hlakrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: llakrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: blakrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: t0lakrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: tslkrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: hicelrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: hdpthrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: expwrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: dtmprow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: tkelrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: delurow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: gredrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: rhomrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: depbrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: prerow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: nlakrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nlakmax) :: tlakrow !< Variable description\f$[units]\f$

  real, intent(in), dimension(nl,nm) :: snorot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: rhonrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: tnrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: anrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: wsnorot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: fsvrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: fsirot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: fdlrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: fsgrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: flgrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: asvdrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: asidrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: refrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm) :: bcsnrot !< Variable description\f$[units]\f$
  !
  real, intent(out), dimension(ilg) :: hlakgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: llakgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: blakgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: t0lakgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: tslkgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: hicelgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: hdpthgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: expwgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: dtmpgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: tkelgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: delugat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: gredgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: rhomgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: depbgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: pregat  !< Variable description\f$[units]\f$
  integer, intent(out), dimension(ilg) :: nlakgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,nlakmax) :: tlakgat !< Variable description\f$[units]\f$

  real, intent(out), dimension(ilg) :: snogat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: rhongat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: tngat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: angat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: wsnogat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: fsvgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: fsigat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: fdlgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: fsggat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: flggat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: asvdgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: asidgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: refgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: bcsngat !< Variable description\f$[units]\f$
  !
  !     * atmospheric and grid-constant input variables.
  !
  real, intent(in), dimension(nl) :: cszrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: ulrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: vlrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: tarow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: qarow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: presrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: rhoarow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: padrrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: zrfmrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: zrfhrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: zdmrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: zdhrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: rpcprow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: trpcrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: spcprow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: tspcrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: rhsirow !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl) :: radjrow !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(nl,nm,nbs) :: fsdbrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm,nbs) :: fsfbrot !< Variable description\f$[units]\f$
  real, intent(in), dimension(nl,nm,nbs) :: fssbrot !< Variable description\f$[units]\f$
  !
  real, intent(out), dimension(ilg) :: cszgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: ulgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: vlgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: tagat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: qagat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: presgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: rhoagat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: padrgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: zrfmgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: zrfhgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: zdmgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: zdhgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: rpcpgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: trpcgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: spcpgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: tspcgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: rhsigat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: radjgat !< Variable description\f$[units]\f$
  !
  real, intent(out), dimension(ilg,nbs) :: fsdbgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,nbs) :: fsfbgat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,nbs) :: fssbgat !< Variable description\f$[units]\f$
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
  integer :: ik
  integer :: k
  integer :: l

  !----------------------------------------------------------------------
  if (nmk > 0) then
    !
    !       * gather lake relevant variables into
    !       * lake-tile gat arrays
    !
    do k = 1,nmk
      ik = ikmos(k)
      snogat (k) = snorot (ik,iulak)
      rhongat(k) = rhonrot(ik,iulak)
      tngat  (k) = tnrot  (ik,iulak)
      angat  (k) = anrot  (ik,iulak)
      asvdgat(k) = asvdrot(ik,iulak)
      asidgat(k) = asidrot(ik,iulak)
      refgat (k) = refrot (ik,iulak)
      bcsngat(k) = bcsnrot(ik,iulak)
      wsnogat(k) = wsnorot(ik,iulak)
      fsvgat (k) = fsvrot (ik,iulak)
      fsigat (k) = fsirot (ik,iulak)
      fdlgat (k) = fdlrot (ik,iulak)
      fsggat (k) = fsgrot (ik,iulak)
      flggat (k) = flgrot (ik,iulak)
      fsigat (k) = fsirot (ik,iulak)
    end do ! loop 100
    !
    do k = 1,nmk
      ik = ikmos(k)
      hlakgat (k) = hlakrow (ik)
      llakgat (k) = llakrow (ik)
      blakgat (k) = blakrow (ik)
      nlakgat (k) = nint(nlakrow (ik))
      t0lakgat(k) = t0lakrow(ik)
      tslkgat (k) = tslkrow (ik)
      hicelgat(k) = hicelrow(ik)
      hdpthgat(k) = hdpthrow(ik)
      expwgat (k) = expwrow (ik)
      dtmpgat (k) = dtmprow (ik)
      tkelgat (k) = tkelrow (ik)
      delugat (k) = delurow (ik)
      gredgat (k) = gredrow (ik)
      rhomgat (k) = rhomrow (ik)
      depbgat (k) = depbrow (ik)
      do l = 1,nlakgat(k)
        tlakgat(k,l) = tlakrow(ik,l)
      end do
    end do ! loop 200

    !       * atmospheric forcing variables needed for lake tiles
    !
    do k = 1,nmk
      ik = ikmos(k)
      cszgat (k) = cszrow (ik)
      ulgat  (k) = ulrow  (ik)
      vlgat  (k) = vlrow  (ik)
      tagat  (k) = tarow  (ik)
      qagat  (k) = qarow  (ik)
      rhoagat(k) = rhoarow(ik)
      padrgat(k) = padrrow(ik)
      presgat(k) = presrow(ik)
      zrfmgat(k) = zrfmrow(ik)
      zrfhgat(k) = zrfhrow(ik)
      zdmgat (k) = zdmrow (ik)
      zdhgat (k) = zdhrow (ik)
      rpcpgat(k) = rpcprow(ik)
      trpcgat(k) = trpcrow(ik)
      spcpgat(k) = spcprow(ik)
      tspcgat(k) = tspcrow(ik)
      rhsigat(k) = rhsirow(ik)
      radjgat(k) = radjrow(ik)
      pregat (k) = prerow (ik)
      do l = 1,nbs
        fsdbgat(k,l) = fsdbrot(ik,iulak,l)
        fsfbgat(k,l) = fsfbrot(ik,iulak,l)
        fssbgat(k,l) = fssbrot(ik,iulak,l)
      end do
    end do ! loop 300
  end if

  return
end subroutine cslmg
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
