subroutine classg (tbargat,thlqgat,thicgat,tpndgat,zpndgat, &
                         tbasgat,albsgat,tsnogat,rhosgat,snogat, &
                         tcangat,rcangat,scangat,grogat, cmaigat, &
                         fcangat,lnz0gat,alvcgat,alicgat,pamxgat, &
                         pamngat,cmasgat,rootgat,rsmngat,qa50gat, &
                         vpdagat,vpdbgat,psgagat,psgbgat,paidgat, &
                         hgtdgat,acvdgat,acidgat,tsfsgat,wsnogat, &
                         thpgat, thrgat, thmgat, bigat,  psisgat, &
                         grksgat,thragat,hcpsgat,tcsgat, igdrgat, &
                         thfcgat,thlwgat,psiwgat,dlzwgat,zbtwgat, &
                         vmodgat,zsnlgat,zplggat,zplsgat,tacgat, &
                         qacgat, drngat, xslpgat,grkfgat,wfsfgat, &
                         wfcigat,algwvgat,algwngat,algdvgat, &
                         algdngat,asvdgat,asidgat,agvdgat, &
                         agidgat,isndgat,radjgat,zbldgat,z0orgat, &
                         zrfmgat,zrfhgat,zdmgat, zdhgat, fsvgat, &
                         fsigat, fsdbgat,fsfbgat,fssbgat,cszgat, &
                         fsggat, flggat, fdlgat, ulgat,  vlgat, &
                         tagat,  qagat,  presgat,pregat, padrgat, &
                         vpdgat, tadpgat,rhoagat,rpcpgat,trpcgat, &
                         spcpgat,tspcgat,rhsigat,fclogat,dlongat, &
                         ggeogat,gustgat,refgat, bcsngat,depbgat, &
                         ilmos,jlmos, &
                         nml,nl,nt,nm,ilg,ig,ic,icp1,nbs, &
                         tbarrot,thlqrot,thicrot,tpndrot,zpndrot, &
                         tbasrot,albsrot,tsnorot,rhosrot,snorot, &
                         tcanrot,rcanrot,scanrot,grorot, cmairot, &
                         fcanrot,lnz0rot,alvcrot,alicrot,pamxrot, &
                         pamnrot,cmasrot,rootrot,rsmnrot,qa50rot, &
                         vpdarot,vpdbrot,psgarot,psgbrot,paidrot, &
                         hgtdrot,acvdrot,acidrot,tsfsrot,wsnorot, &
                         thprot, thrrot, thmrot, birot,  psisrot, &
                         grksrot,thrarot,hcpsrot,tcsrot, igdrrot, &
                         thfcrot,thlwrot,psiwrot,dlzwrot,zbtwrot, &
                         vmodl,  zsnlrot,zplgrot,zplsrot,tacrot, &
                         qacrot, drnrot, xslprot,grkfrot,wfsfrot, &
                         wfcirot,algwvrot,algwnrot,algdvrot, &
                         algdnrot,asvdrot,asidrot,agvdrot, &
                         agidrot,isndrot,radj   ,zbldrow,z0orrow, &
                         zrfmrow,zrfhrow,zdmrow, zdhrow, fsvrot, &
                         fsirot, fsdbrot,fsfbrot,fssbrot,cszrow, &
                         fsgrot, flgrot, fdlrot, ulrow,  vlrow, &
                         tarow,  qarow,  presrow,prerow, padrrow, &
                         vpdrow, tadprow,rhoarow,rpcprow,trpcrow, &
                         spcprow,tspcrow,rhsirow,fclorow,dlonrow, &
                         ggeorow,gustrol,refrot, bcsnrot,depbrow)
  !
  !     * jan 16, 2015 - m.lazare. new version called by "sfcproc3":
  !     *                          - add thlw.
  !     *                          - {algwv,algwn,algdv,algdn} replace
  !     *                            {algw,algd}.
  !     *                          - fsg,flg,gust added.
  !     *                          - fdlrow changed to fdlrol (cosmetic).
  !     *                          - adds gtgat/gtrot.
  !     *                          - adds nt (ntld in sfcproc2
  !     *                            call) to dimension land-only
  !     *                            rot fields, consistent with
  !     *                            new comrow12.
  !     *                          - unused iwmos,jwmos removed.
  !     * jun 13, 2013 - m.lazare. class gather routine called by
  !     *                          "sfcproc" in new version gcm17.
  !     * note: this contains the following changes compared to the
  !     *       working temporary version used in conjunction with
  !     *       updates to gcm16 (ie not official):
  !     *         1) {DEPB,REF,BCSN} added for Maryam's new code.
  !     *         2) {FSDB,FSFB,FSSB} added for Jason's new code.
  !     * oct 18/11 - m.lazare.  add igdr.
  !     * oct 07/11 - m.lazare.  add vmodl->vmodgat.
  !     * oct 05/11 - m.lazare.  put back in presgrow->presgat
  !     *                        required for added surface rh
  !     *                        calculation.
  !     * oct 03/11 - m.lazare.  remove all initialization to
  !     *                        zero of gat arrays (now done
  !     *                        in class driver).
  !     * sep 16/11 - m.lazare.  - row->rot and grd->row.
  !     *                        - remove initialization of
  !     *                          {alvs,alir} to zero.
  !     *                        - remove presgrow->presgat
  !     *                          (ocean-only now).
  !     *                        - radjrow (64-bit) now radj
  !     *                          (32-bit).
  !     * mar 23/06 - d.verseghy. add wsno,fsno,ggeo.
  !     * mar 18/05 - d.verseghy. additional variables.
  !     * feb 18/05 - d.verseghy. add "TSFS" variables.
  !     * nov 03/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * aug 15/02 - d.verseghy. gather operation on class
  !     *                         variables.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer  :: nml !<
  integer  :: nl !<
  integer  :: nm !<
  integer  :: nt !<
  integer  :: ilg !<
  integer  :: ig !<
  integer  :: ic !<
  integer  :: icp1 !<
  integer  :: k !<
  integer  :: l !<
  integer  :: m !<
  integer  :: nbs !<
  !
  !     * land surface prognostic variables.
  !
  real    :: tbarrot(nl,nt,ig) !<
  real    :: thlqrot(nl,nt,ig) !<
  real    :: thicrot(nl,nt,ig) !<
  real    :: tpndrot(nl,nt) !<
  real    :: zpndrot(nl,nt) !<
  real    :: tbasrot(nl,nt) !<
  real    :: albsrot(nl,nm) !<
  real    :: tsnorot(nl,nm) !<
  real    :: rhosrot(nl,nm) !<
  real    :: snorot (nl,nm) !<
  real    :: tcanrot(nl,nt) !<
  real    :: rcanrot(nl,nt) !<
  real    :: scanrot(nl,nt) !<
  real    :: grorot (nl,nt) !<
  real    :: cmairot(nl,nt) !<
  real    :: tsfsrot(nl,nt,4) !<
  real    :: tacrot (nl,nt) !<
  real    :: qacrot (nl,nt) !<
  real    :: wsnorot(nl,nm) !<
  real    :: refrot (nl,nm) !<
  real    :: bcsnrot(nl,nm) !<
  !
  real    :: tbargat(ilg,ig) !<
  real    :: thlqgat(ilg,ig) !<
  real    :: thicgat(ilg,ig) !<
  real    :: tpndgat(ilg) !<
  real    :: zpndgat(ilg) !<
  real    :: tbasgat(ilg) !<
  real    :: albsgat(ilg) !<
  real    :: tsnogat(ilg) !<
  real    :: rhosgat(ilg) !<
  real    :: snogat (ilg) !<
  real    :: tcangat(ilg) !<
  real    :: rcangat(ilg) !<
  real    :: scangat(ilg) !<
  real    :: grogat (ilg) !<
  real    :: cmaigat(ilg) !<
  real    :: tsfsgat(ilg,4) !<
  real    :: tacgat (ilg) !<
  real    :: qacgat (ilg) !<
  real    :: wsnogat(ilg) !<
  real    :: refgat (ilg) !<
  real    :: bcsngat(ilg) !<
  !
  !     * gather-scatter index arrays.
  !
  integer  :: ilmos (ilg) !<
  integer  :: jlmos  (ilg) !<
  !
  !     * canopy and soil information arrays.
  !     * (the length of these arrays is determined by the number
  !     * of soil layers (3) and the number of broad vegetation
  !     * categories (4, or 5 including urban areas).)
  !
  real          :: fcanrot(nl,nt,icp1) !<
  real          :: lnz0rot(nl,nt,icp1) !<
  real          :: alvcrot(nl,nt,icp1) !<
  real          :: alicrot(nl,nt,icp1) !<
  real          :: pamxrot(nl,nt,ic) !<
  real          :: pamnrot(nl,nt,ic) !<
  real          :: cmasrot(nl,nt,ic) !<
  real          :: rootrot(nl,nt,ic) !<
  real          :: rsmnrot(nl,nt,ic) !<
  real          :: qa50rot(nl,nt,ic) !<
  real          :: vpdarot(nl,nt,ic) !<
  real          :: vpdbrot(nl,nt,ic) !<
  real          :: psgarot(nl,nt,ic) !<
  real          :: psgbrot(nl,nt,ic) !<
  real          :: paidrot(nl,nt,ic) !<
  real          :: hgtdrot(nl,nt,ic) !<
  real          :: acvdrot(nl,nt,ic) !<
  real          :: acidrot(nl,nt,ic) !<
  !
  real          :: fcangat(ilg,icp1) !<
  real          :: lnz0gat(ilg,icp1) !<
  real          :: alvcgat(ilg,icp1) !<
  real          :: alicgat(ilg,icp1) !<
  real          :: pamxgat(ilg,ic) !<
  real          :: pamngat(ilg,ic) !<
  real          :: cmasgat(ilg,ic) !<
  real          :: rootgat(ilg,ic) !<
  real          :: rsmngat(ilg,ic) !<
  real          :: qa50gat(ilg,ic) !<
  real          :: vpdagat(ilg,ic) !<
  real          :: vpdbgat(ilg,ic) !<
  real          :: psgagat(ilg,ic) !<
  real          :: psgbgat(ilg,ic) !<
  real          :: paidgat(ilg,ic) !<
  real          :: hgtdgat(ilg,ic) !<
  real          :: acvdgat(ilg,ic) !<
  real          :: acidgat(ilg,ic) !<
  !
  real    :: thprot (nl,nt,ig) !<
  real    :: thrrot (nl,nt,ig) !<
  real    :: thmrot (nl,nt,ig) !<
  real    :: birot  (nl,nt,ig) !<
  real    :: psisrot(nl,nt,ig) !<
  real    :: grksrot(nl,nt,ig) !<
  real    :: thrarot(nl,nt,ig) !<
  real    :: hcpsrot(nl,nt,ig) !<
  real    :: tcsrot (nl,nt,ig) !<
  real    :: thfcrot(nl,nt,ig) !<
  real    :: thlwrot(nl,nt,ig) !<
  real    :: psiwrot(nl,nt,ig) !<
  real    :: dlzwrot(nl,nt,ig) !<
  real    :: zbtwrot(nl,nt,ig) !<
  real    :: drnrot (nl,nt) !<
  real    :: xslprot(nl,nt) !<
  real    :: grkfrot(nl,nt) !<
  real    :: wfsfrot(nl,nt) !<
  real    :: wfcirot(nl,nt) !<
  real    :: algwvrot(nl,nt) !<
  real    :: algwnrot(nl,nt) !<
  real    :: algdvrot(nl,nt) !<
  real    :: algdnrot(nl,nt) !<
  real    :: asvdrot(nl,nm) !<
  real    :: asidrot(nl,nm) !<
  real    :: agvdrot(nl,nt) !<
  real    :: agidrot(nl,nt) !<
  real    :: zsnlrot(nl,nt) !<
  real    :: zplgrot(nl,nt) !<
  real    :: zplsrot(nl,nt) !<
  !

  real    :: thpgat (ilg,ig) !<
  real    :: thrgat (ilg,ig) !<
  real    :: thmgat (ilg,ig) !<
  real    :: bigat  (ilg,ig) !<
  real    :: psisgat(ilg,ig) !<
  real    :: grksgat(ilg,ig) !<
  real    :: thragat(ilg,ig) !<
  real    :: hcpsgat(ilg,ig) !<
  real    :: tcsgat (ilg,ig) !<
  real    :: thfcgat(ilg,ig) !<
  real    :: thlwgat(ilg,ig) !<
  real    :: psiwgat(ilg,ig) !<
  real    :: dlzwgat(ilg,ig) !<
  real    :: zbtwgat(ilg,ig) !<
  real    :: drngat (ilg) !<
  real    :: xslpgat(ilg) !<
  real    :: grkfgat(ilg) !<
  real    :: wfsfgat(ilg) !<
  real    :: wfcigat(ilg) !<
  real    :: algwvgat(ilg) !<
  real    :: algwngat(ilg) !<
  real    :: algdvgat(ilg) !<
  real    :: algdngat(ilg) !<
  real    :: asvdgat(ilg) !<
  real    :: asidgat(ilg) !<
  real    :: agvdgat(ilg) !<
  real    :: agidgat(ilg) !<
  real    :: zsnlgat(ilg) !<
  real    :: zplggat(ilg) !<
  real    :: zplsgat(ilg) !<
  !
  integer :: isndrot(nl,nt,ig) !<
  integer :: isndgat(ilg,ig) !<
  integer :: igdrrot(nl,nt) !<
  integer :: igdrgat(ilg) !<

  !     * atmospheric and grid-constant input variables.
  !
  real  :: zrfmrow(nl) !<
  real  :: zrfhrow(nl) !<
  real  :: zdmrow (nl) !<
  real  :: zdhrow (nl) !<
  real  :: cszrow (nl) !<
  real  :: ulrow  (nl) !<
  real  :: vlrow  (nl) !<
  real  :: tarow  (nl) !<
  real  :: qarow  (nl) !<
  real  :: presrow(nl) !<
  real  :: prerow (nl) !<
  real  :: padrrow(nl) !<
  real  :: vpdrow (nl) !<
  real  :: tadprow(nl) !<
  real  :: rhoarow(nl) !<
  real  :: zbldrow(nl) !<
  real  :: z0orrow(nl) !<
  real  :: rpcprow(nl) !<
  real  :: trpcrow(nl) !<
  real  :: spcprow(nl) !<
  real  :: tspcrow(nl) !<
  real  :: rhsirow(nl) !<
  real  :: fclorow(nl) !<
  real  :: dlonrow(nl) !<
  real  :: ggeorow(nl) !<
  real  :: gustrol (nl) !<
  real  :: radj   (nl) !<
  real  :: vmodl  (nl) !<
  real  :: depbrow(nl) !<

  real, dimension(nl,nm,nbs) :: fsdbrot !<
  real, dimension(nl,nm,nbs) :: fsfbrot !<
  real, dimension(nl,nm,nbs) :: fssbrot !<
  real, dimension(nl,nm)     :: fsvrot !<
  real, dimension(nl,nm)     :: fsirot !<
  real, dimension(nl,nm)     :: fsgrot !<
  real, dimension(nl,nm)     :: flgrot !<
  real, dimension(nl,nm)     :: fdlrot !<
  !
  real  :: zrfmgat(ilg) !<
  real  :: zrfhgat(ilg) !<
  real  :: zdmgat (ilg) !<
  real  :: zdhgat (ilg) !<
  real  :: fsvgat (ilg) !<
  real  :: fsigat (ilg) !<
  real  :: cszgat (ilg) !<
  real  :: fsggat (ilg) !<
  real  :: flggat (ilg) !<
  real  :: fdlgat (ilg) !<
  real  :: ulgat  (ilg) !<
  real  :: vlgat  (ilg) !<
  real  :: tagat  (ilg) !<
  real  :: qagat  (ilg) !<
  real  :: presgat(ilg) !<
  real  :: pregat (ilg) !<
  real  :: padrgat(ilg) !<
  real  :: vpdgat (ilg) !<
  real  :: tadpgat(ilg) !<
  real  :: rhoagat(ilg) !<
  real  :: zbldgat(ilg) !<
  real  :: z0orgat(ilg) !<
  real  :: rpcpgat(ilg) !<
  real  :: trpcgat(ilg) !<
  real  :: spcpgat(ilg) !<
  real  :: tspcgat(ilg) !<
  real  :: rhsigat(ilg) !<
  real  :: fclogat(ilg) !<
  real  :: dlongat(ilg) !<
  real  :: ggeogat(ilg) !<
  real  :: gustgat(ilg) !<
  real  :: radjgat(ilg) !<
  real  :: vmodgat(ilg) !<
  real  :: depbgat(ilg) !<

  real, dimension(ilg,nbs) :: fsdbgat !<
  real, dimension(ilg,nbs) :: fsfbgat !<
  real, dimension(ilg,nbs) :: fssbgat !<
  !----------------------------------------------------------------------
  do k=1,nml
    tpndgat(k)=tpndrot(ilmos(k),jlmos(k))
    zpndgat(k)=zpndrot(ilmos(k),jlmos(k))
    tbasgat(k)=tbasrot(ilmos(k),jlmos(k))
    albsgat(k)=albsrot(ilmos(k),jlmos(k))
    tsnogat(k)=tsnorot(ilmos(k),jlmos(k))
    rhosgat(k)=rhosrot(ilmos(k),jlmos(k))
    snogat (k)=snorot (ilmos(k),jlmos(k))
    refgat (k)=refrot (ilmos(k),jlmos(k))
    bcsngat(k)=bcsnrot(ilmos(k),jlmos(k))
    wsnogat(k)=wsnorot(ilmos(k),jlmos(k))
    tcangat(k)=tcanrot(ilmos(k),jlmos(k))
    rcangat(k)=rcanrot(ilmos(k),jlmos(k))
    scangat(k)=scanrot(ilmos(k),jlmos(k))
    grogat (k)=grorot (ilmos(k),jlmos(k))
    cmaigat(k)=cmairot(ilmos(k),jlmos(k))
    drngat (k)=drnrot (ilmos(k),jlmos(k))
    xslpgat(k)=xslprot(ilmos(k),jlmos(k))
    grkfgat(k)=grkfrot(ilmos(k),jlmos(k))
    wfsfgat(k)=wfsfrot(ilmos(k),jlmos(k))
    wfcigat(k)=wfcirot(ilmos(k),jlmos(k))
    algwvgat(k)=algwvrot(ilmos(k),jlmos(k))
    algwngat(k)=algwnrot(ilmos(k),jlmos(k))
    algdvgat(k)=algdvrot(ilmos(k),jlmos(k))
    algdngat(k)=algdnrot(ilmos(k),jlmos(k))
    asvdgat(k)=asvdrot(ilmos(k),jlmos(k))
    asidgat(k)=asidrot(ilmos(k),jlmos(k))
    agvdgat(k)=agvdrot(ilmos(k),jlmos(k))
    agidgat(k)=agidrot(ilmos(k),jlmos(k))
    zsnlgat(k)=zsnlrot(ilmos(k),jlmos(k))
    zplggat(k)=zplgrot(ilmos(k),jlmos(k))
    zplsgat(k)=zplsrot(ilmos(k),jlmos(k))
    tacgat (k)=tacrot (ilmos(k),jlmos(k))
    qacgat (k)=qacrot (ilmos(k),jlmos(k))
    igdrgat(k)=igdrrot(ilmos(k),jlmos(k))
    zbldgat(k)=zbldrow(ilmos(k))
    z0orgat(k)=z0orrow(ilmos(k))
    zrfmgat(k)=zrfmrow(ilmos(k))
    zrfhgat(k)=zrfhrow(ilmos(k))
    zdmgat (k)=zdmrow(ilmos(k))
    zdhgat (k)=zdhrow(ilmos(k))
    fsvgat (k)=fsvrot (ilmos(k),jlmos(k))
    fsigat (k)=fsirot (ilmos(k),jlmos(k))
    cszgat (k)=cszrow (ilmos(k))
    fsggat (k)=fsgrot (ilmos(k),jlmos(k))
    flggat (k)=flgrot (ilmos(k),jlmos(k))
    fdlgat (k)=fdlrot (ilmos(k),jlmos(k))
    ulgat  (k)=ulrow  (ilmos(k))
    vlgat  (k)=vlrow  (ilmos(k))
    tagat  (k)=tarow  (ilmos(k))
    qagat  (k)=qarow  (ilmos(k))
    presgat(k)=presrow(ilmos(k))
    pregat (k)=prerow (ilmos(k))
    padrgat(k)=padrrow(ilmos(k))
    vpdgat (k)=vpdrow (ilmos(k))
    tadpgat(k)=tadprow(ilmos(k))
    rhoagat(k)=rhoarow(ilmos(k))
    rpcpgat(k)=rpcprow(ilmos(k))
    trpcgat(k)=trpcrow(ilmos(k))
    spcpgat(k)=spcprow(ilmos(k))
    tspcgat(k)=tspcrow(ilmos(k))
    rhsigat(k)=rhsirow(ilmos(k))
    fclogat(k)=fclorow(ilmos(k))
    dlongat(k)=dlonrow(ilmos(k))
    ggeogat(k)=ggeorow(ilmos(k))
    gustgat(k)=gustrol(ilmos(k))
    radjgat(k)=radj   (ilmos(k))
    vmodgat(k)=vmodl  (ilmos(k))
    depbgat(k)=depbrow(ilmos(k))
  end do ! loop 100
  !
  do l=1,ig
    do k=1,nml
      tbargat(k,l)=tbarrot(ilmos(k),jlmos(k),l)
      thlqgat(k,l)=thlqrot(ilmos(k),jlmos(k),l)
      thicgat(k,l)=thicrot(ilmos(k),jlmos(k),l)
      thpgat (k,l)=thprot (ilmos(k),jlmos(k),l)
      thrgat (k,l)=thrrot (ilmos(k),jlmos(k),l)
      thmgat (k,l)=thmrot (ilmos(k),jlmos(k),l)
      bigat  (k,l)=birot  (ilmos(k),jlmos(k),l)
      psisgat(k,l)=psisrot(ilmos(k),jlmos(k),l)
      grksgat(k,l)=grksrot(ilmos(k),jlmos(k),l)
      thragat(k,l)=thrarot(ilmos(k),jlmos(k),l)
      hcpsgat(k,l)=hcpsrot(ilmos(k),jlmos(k),l)
      tcsgat (k,l)=tcsrot (ilmos(k),jlmos(k),l)
      thfcgat(k,l)=thfcrot(ilmos(k),jlmos(k),l)
      thlwgat(k,l)=thlwrot(ilmos(k),jlmos(k),l)
      psiwgat(k,l)=psiwrot(ilmos(k),jlmos(k),l)
      dlzwgat(k,l)=dlzwrot(ilmos(k),jlmos(k),l)
      zbtwgat(k,l)=zbtwrot(ilmos(k),jlmos(k),l)
      isndgat(k,l)=isndrot(ilmos(k),jlmos(k),l)
    end do ! loop 200
  end do ! loop 250
  !
  do l=1,icp1
    do k=1,nml
      fcangat(k,l)=fcanrot(ilmos(k),jlmos(k),l)
      lnz0gat(k,l)=lnz0rot(ilmos(k),jlmos(k),l)
      alvcgat(k,l)=alvcrot(ilmos(k),jlmos(k),l)
      alicgat(k,l)=alicrot(ilmos(k),jlmos(k),l)
    end do
  end do ! loop 300
  !
  do l=1,ic
    do k=1,nml
      pamxgat(k,l)=pamxrot(ilmos(k),jlmos(k),l)
      pamngat(k,l)=pamnrot(ilmos(k),jlmos(k),l)
      cmasgat(k,l)=cmasrot(ilmos(k),jlmos(k),l)
      rootgat(k,l)=rootrot(ilmos(k),jlmos(k),l)
      rsmngat(k,l)=rsmnrot(ilmos(k),jlmos(k),l)
      qa50gat(k,l)=qa50rot(ilmos(k),jlmos(k),l)
      vpdagat(k,l)=vpdarot(ilmos(k),jlmos(k),l)
      vpdbgat(k,l)=vpdbrot(ilmos(k),jlmos(k),l)
      psgagat(k,l)=psgarot(ilmos(k),jlmos(k),l)
      psgbgat(k,l)=psgbrot(ilmos(k),jlmos(k),l)
      paidgat(k,l)=paidrot(ilmos(k),jlmos(k),l)
      hgtdgat(k,l)=hgtdrot(ilmos(k),jlmos(k),l)
      acvdgat(k,l)=acvdrot(ilmos(k),jlmos(k),l)
      acidgat(k,l)=acidrot(ilmos(k),jlmos(k),l)
      tsfsgat(k,l)=tsfsrot(ilmos(k),jlmos(k),l)
    end do
  end do ! loop 400
  !
  do l = 1, nbs
    do k = 1, nml
      fsdbgat(k,l) = fsdbrot(ilmos(k),jlmos(k),l)
      fsfbgat(k,l) = fsfbrot(ilmos(k),jlmos(k),l)
      fssbgat(k,l) = fssbrot(ilmos(k),jlmos(k),l)
    end do ! k
  end do ! l

  return
end
