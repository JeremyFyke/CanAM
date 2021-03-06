subroutine classs (tbarrot,thlqrot,thicrot,tsfsrot,tpndrot, &
                         zpndrot,tbasrot,albsrot,tsnorot,rhosrot, &
                         snorot, gtrot,  tcanrot,rcanrot,scanrot, &
                         grorot, cmairot,tacrot, qacrot, wsnorot, &
                         refrot, bcsnrot,emisrot,salbrot,csalrot, &
                         cdmrot,  qgrot,  hfsrot, qfsrot,fnrot, &
                         ilmos,jlmos, &
                         nml,nl,nt,nm,ilg,ig,ic,icp1,nbs, &
                         tbargat,thlqgat,thicgat,tsfsgat,tpndgat, &
                         zpndgat,tbasgat,albsgat,tsnogat,rhosgat, &
                         snogat, gtgat,  tcangat,rcangat,scangat, &
                         grogat, cmaigat,tacgat, qacgat, wsnogat, &
                         refgat, bcsngat,emisgat,salbgat,csalgat, &
                         cdmgat,  qggat,  hfsgat, qfsgat,fngat)
  !
  !     * jun 20, 2014 - m.lazare. new version for gcm18, called
  !     *                          by new "sfcproc3":
  !     *                          - adds salbgat/salbrot and
  !     *                            csalgat,csalrot (need to pass
  !     *                            nbs as well).
  !     *                          - adds emisgat/emisrot.
  !     *                          - adds gtgat/gtrot.
  !     *                          - adds nt (ntld in sfcproc2
  !     *                            call) to dimension land-only
  !     *                            rot fields, consistent with
  !     *                            new comrow12.
  !     *                          - unused iwmos,jwmos removed.
  !     * jun 12, 2013 - m.lazare. previous version for gcm17,
  !     *                          called by "sfcproc".
  !     *                          class scatter routine called by
  !     *                          "sfcproc" in new version gcm17.
  !     * note: this contains the following changes compared to the
  !     *       working temporary version used in conjunction with
  !     *       updates to gcm16 (ie not official):
  !     *         1) {REF,BCSN} added for Maryam's new code.
  !     *         2) gflx removed.
  !
  !     * oct 25/11 - m.lazare.   remove operations on internal
  !     *                         rot arrays (now done directly
  !     *                         gat->row in sfcproc).
  !     * oct 07/11 - m.lazare.   remove tsf.
  !     * oct 05/11 - m.lazare.   add sfch.
  !     * oct 04/11 - m.lazare.   remove itct.
  !     * mar 23/06 - d.verseghy. add wsno,fsno.
  !     * mar 18/05 - d.verseghy. additional variables.
  !     * feb 18/05 - d.verseghy. add "TSFS" variables.
  !     * aug 05/04 - d.verseghy. add new diagnostic variables
  !     *                         ilmo, ue and hbl.
  !     * aug 15/02 - d.verseghy. scatter operation on class
  !     *                         variables.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer :: nml !<
  integer :: nl !<
  integer :: nt !<
  integer :: nm !<
  integer :: ilg !<
  integer :: ig !<
  integer :: ic !<
  integer :: icp1 !<
  integer :: nbs !<
  integer :: k !<
  integer :: l !<
  integer :: m !<
  !
  !     * land surface prognostic variables.
  !
  real    :: salbrot(nl,nm,nbs) !<
  real    :: csalrot(nl,nm,nbs) !<

  real    :: tbarrot(nl,nt,ig) !<
  real    :: thlqrot(nl,nt,ig) !<
  real    :: thicrot(nl,nt,ig) !<

  real, dimension(nl,nt,4) :: tsfsrot !<

  real    :: tpndrot(nl,nt) !<
  real    :: zpndrot(nl,nt) !<
  real    :: tbasrot(nl,nt) !<
  real    :: albsrot(nl,nm) !<
  real    :: tsnorot(nl,nm) !<
  real    :: rhosrot(nl,nm) !<
  real    :: snorot (nl,nm) !<
  real    :: gtrot  (nl,nm) !<
  real    :: tcanrot(nl,nt) !<
  real    :: rcanrot(nl,nt) !<
  real    :: scanrot(nl,nt) !<
  real    :: grorot (nl,nt) !<
  real    :: tacrot (nl,nt) !<
  real    :: qacrot (nl,nt) !<
  real    :: wsnorot(nl,nm) !<
  real    :: cmairot(nl,nt) !<
  real    :: refrot (nl,nm) !<
  real    :: bcsnrot(nl,nm) !<
  real    :: emisrot(nl,nm) !<
  real    :: cdmrot (nl,nm) !<
  real    :: qgrot  (nl,nm) !<
  real    :: hfsrot (nl,nm) !<
  real    :: qfsrot (nl,nm) !<
  real    :: fnrot  (nl,nm) !<
  !
  real    :: salbgat(ilg,nbs) !<
  real    :: csalgat(ilg,nbs) !<

  real    :: tbargat(ilg,ig) !<
  real    :: thlqgat(ilg,ig) !<
  real    :: thicgat(ilg,ig) !<

  real, dimension(ilg,4) :: tsfsgat !<

  real    :: tpndgat(ilg) !<
  real    :: zpndgat(ilg) !<
  real    :: tbasgat(ilg) !<
  real    :: albsgat(ilg) !<
  real    :: tsnogat(ilg) !<
  real    :: rhosgat(ilg) !<
  real    :: snogat (ilg) !<
  real    :: gtgat  (ilg) !<
  real    :: tcangat(ilg) !<
  real    :: rcangat(ilg) !<
  real    :: scangat(ilg) !<
  real    :: grogat (ilg) !<
  real    :: tacgat (ilg) !<
  real    :: qacgat (ilg) !<
  real    :: wsnogat(ilg) !<
  real    :: cmaigat(ilg) !<
  real    :: refgat (ilg) !<
  real    :: bcsngat(ilg) !<
  real    :: emisgat(ilg) !<
  real    :: cdmgat (ilg) !<
  real    :: qggat  (ilg) !<
  real    :: hfsgat (ilg) !<
  real    :: qfsgat (ilg) !<
  real    :: fngat  (ilg) !<
  !
  !     * gather-scatter index arrays.
  !
  integer  :: ilmos (ilg) !<
  integer  :: jlmos  (ilg) !<
  !----------------------------------------------------------------------
  do k=1,nml
    tpndrot(ilmos(k),jlmos(k))=tpndgat(k)
    zpndrot(ilmos(k),jlmos(k))=zpndgat(k)
    tbasrot(ilmos(k),jlmos(k))=tbasgat(k)
    albsrot(ilmos(k),jlmos(k))=albsgat(k)
    tsnorot(ilmos(k),jlmos(k))=tsnogat(k)
    rhosrot(ilmos(k),jlmos(k))=rhosgat(k)
    snorot (ilmos(k),jlmos(k))=snogat (k)
    gtrot  (ilmos(k),jlmos(k))=gtgat  (k)
    wsnorot(ilmos(k),jlmos(k))=wsnogat(k)
    tcanrot(ilmos(k),jlmos(k))=tcangat(k)
    rcanrot(ilmos(k),jlmos(k))=rcangat(k)
    scanrot(ilmos(k),jlmos(k))=scangat(k)
    grorot (ilmos(k),jlmos(k))=grogat (k)
    tacrot (ilmos(k),jlmos(k))=tacgat (k)
    qacrot (ilmos(k),jlmos(k))=qacgat (k)
    cmairot(ilmos(k),jlmos(k))=cmaigat(k)
    refrot (ilmos(k),jlmos(k))=refgat (k)
    bcsnrot(ilmos(k),jlmos(k))=bcsngat(k)
    emisrot(ilmos(k),jlmos(k))=emisgat(k)
    cdmrot (ilmos(k),jlmos(k))=cdmgat (k)
    qgrot  (ilmos(k),jlmos(k))=qggat  (k)
    hfsrot (ilmos(k),jlmos(k))=hfsgat (k)
    qfsrot (ilmos(k),jlmos(k))=qfsgat (k)
    fnrot  (ilmos(k),jlmos(k))=fngat  (k)
  end do ! loop 100
  !
  do l=1,nbs
    do k=1,nml
      salbrot(ilmos(k),jlmos(k),l)=salbgat(k,l)
      csalrot(ilmos(k),jlmos(k),l)=csalgat(k,l)
    end do
  end do ! loop 200
  !
  do l=1,ig
    do k=1,nml
      tbarrot(ilmos(k),jlmos(k),l)=tbargat(k,l)
      thlqrot(ilmos(k),jlmos(k),l)=thlqgat(k,l)
      thicrot(ilmos(k),jlmos(k),l)=thicgat(k,l)
    end do
  end do ! loop 300
  !
  do l=1,4
    do k=1,nml
      tsfsrot(ilmos(k),jlmos(k),l)=tsfsgat(k,l)
    end do
  end do ! loop 400
  !
  return
end
