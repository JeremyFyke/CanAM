subroutine ctems (rmatcrot,rtctmrot, &
                        ailcrot,paicrot,slaicrot, &
                        fcancrot,todfcrot,ailcgrot,slairot, &
                        cfcanrot,calvcrot,calicrot, &
                        zolncrot,cmascrot, &
                        cfluxcgrot,cfluxcsrot, &
                        co2cg1rot,co2cg2rot,co2cs1rot,co2cs2rot, &
                        tartl,fsnowrtl,tcanortl,tcansrtl, &
                        tbarrtl,tbarcrtl,tbarcsrtl,tbargrtl, &
                        tbargsrtl,thliqcrtl,thliqgrtl,thicecrtl, &
                        ancsrtl,ancgrtl,rmlcsrtl,rmlcgrtl, &
                        soilcrot,litrcrot,rootcrot,stemcrot, &
                        gleafcrot,bleafcrot,fallhrot,posphrot, &
                        leafsrot,growtrot,lastrrot,lastsrot, &
                        thisylrot,stemhrot,roothrot,tempcrot, &
                        ailcbrot,bmasvrot,veghrot,rootdrot, &
                        cvegrot,cdebrot,chumrot,fcolrot, &
                        prefrot,newfrot, &
                        ilmos,jlmos, &
                        nml,nl,nm,ilg,ig,ic,icp1,ictem,ictemp1, &
                        rmatcgat,rtctmgat, &
                        ailcgat,paicgat,slaicgat, &
                        fcancgat,todfcgat,ailcggat,slaigat, &
                        cfcangat,calvcgat,calicgat, &
                        zolncgat,cmascgat, &
                        cfluxcggat,cfluxcsgat, &
                        co2cg1gat,co2cg2gat,co2cs1gat,co2cs2gat, &
                        tagtl,fsnowgtl,tcanogtl,tcansgtl, &
                        tbargtl,tbarcgtl,tbarcsgtl,tbarggtl, &
                        tbargsgtl,thliqcgtl,thliqggtl,thicecgtl, &
                        ancsgtl,ancggtl,rmlcsgtl,rmlcggtl, &
                        soilcgat,litrcgat,rootcgat,stemcgat, &
                        gleafcgat,bleafcgat,fallhgat,posphgat, &
                        leafsgat,growtgat,lastrgat,lastsgat, &
                        thisylgat,stemhgat,roothgat,tempcgat, &
                        ailcbgat,bmasvgat,veghgat,rootdgat, &
                        cveggat,cdebgat,chumgat,fcolgat, &
                        prefgat,newfgat)
  !
  !     * feb 20/16 - m.lazare. new version for gcm19+:
  !     *                       - add all necessary extra arrays to
  !     *                         support moving ctem into agcm.
  !     * nov 10/11 - m.lazare. scatter routine for ctem based on classs.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer  :: nml !<
  integer  :: nl !<
  integer  :: nm !<
  integer  :: ilg !<
  integer  :: ig !<
  integer  :: ic !<
  integer  :: icp1 !<
  integer  :: ictem !<
  integer  :: ictemp1 !<
  integer  :: j !<
  integer  :: k !<
  integer  :: l !<
  integer  :: m !<
  !
  !     * ctem variables.
  !
  real, dimension(nl,nm,ic,ig) :: rmatcrot !<
  real, dimension(nl,nm,ictem,ig) :: rtctmrot !<

  real :: cfcanrot(nl,nm,icp1) !<
  real :: calvcrot (nl,nm,icp1) !<
  real :: calicrot(nl,nm,icp1) !<

  real :: ailcrot  (nl,nm,ic) !<
  real :: paicrot  (nl,nm,ic) !<
  real :: slaicrot (nl,nm,ic) !<
  real :: zolncrot (nl,nm,ic) !<
  real :: cmascrot (nl,nm,ic) !<

  real :: fcancrot (nl,nm,ictem) !<
  real :: todfcrot (nl,nm,ictem) !<
  real :: ailcgrot (nl,nm,ictem) !<
  real :: slairot  (nl,nm,ictem) !<
  real :: co2cg1rot(nl,nm,ictem) !<
  real :: co2cg2rot(nl,nm,ictem) !<
  real :: co2cs1rot(nl,nm,ictem) !<
  real :: co2cs2rot(nl,nm,ictem) !<
  !
  real :: cfluxcsrot(nl,nm) !<
  real :: cfluxcgrot(nl,nm) !<

  real :: tbarrtl  (nl,nm,ig) !<
  real :: tbarcrtl (nl,nm,ig) !<
  real :: tbarcsrtl(nl,nm,ig) !<
  real :: tbargrtl (nl,nm,ig) !<
  real :: tbargsrtl(nl,nm,ig) !<
  real :: thliqcrtl(nl,nm,ig) !<
  real :: thliqgrtl(nl,nm,ig) !<
  real :: thicecrtl(nl,nm,ig) !<
  !
  real :: ancsrtl  (nl,nm,ictem) !<
  real :: ancgrtl  (nl,nm,ictem) !<
  real :: rmlcsrtl (nl,nm,ictem) !<
  real :: rmlcgrtl (nl,nm,ictem) !<
  !
  real :: tartl    (nl,nm) !<
  real :: fsnowrtl (nl,nm) !<
  real :: tcanortl (nl,nm) !<
  real :: tcansrtl (nl,nm) !<

  real :: soilcrot (nl,nm,ictemp1) !<
  real :: litrcrot (nl,nm,ictemp1) !<
  real :: rootcrot (nl,nm,ictem) !<
  real :: stemcrot (nl,nm,ictem) !<
  real :: gleafcrot(nl,nm,ictem) !<
  real :: bleafcrot(nl,nm,ictem) !<
  real :: fallhrot (nl,nm,ictem) !<
  real :: posphrot (nl,nm,ictem) !<
  real :: leafsrot (nl,nm,ictem) !<
  real :: growtrot (nl,nm,ictem) !<
  real :: lastrrot (nl,nm,ictem) !<
  real :: lastsrot (nl,nm,ictem) !<
  real :: thisylrot(nl,nm,ictem) !<
  real :: stemhrot (nl,nm,ictem) !<
  real :: roothrot (nl,nm,ictem) !<
  real :: tempcrot (nl,nm,2) !<
  real :: ailcbrot (nl,nm,ictem) !<
  real :: bmasvrot (nl,nm,ictem) !<
  real :: veghrot  (nl,nm,ictem) !<
  real :: rootdrot (nl,nm,ictem) !<

  real :: cvegrot(nl,nm) !<
  real :: cdebrot(nl,nm) !<
  real :: chumrot(nl,nm) !<
  real :: fcolrot(nl,nm) !<
  !
  !     * ctem vegegation class fraction fields (3 time levels).
  !
  real :: prefrot  (nl,nm,ictem) !<
  real :: newfrot  (nl,nm,ictem) !<
  !------------------------------------------------------------
  real, dimension(ilg,ic,ig) :: rmatcgat !<
  real, dimension(ilg,ictem,ig) :: rtctmgat !<

  real :: cfcangat(ilg,ic) !<
  real :: calvcgat(ilg,ic) !<
  real :: calicgat(ilg,ic) !<

  real :: ailcgat (ilg,ic) !<
  real :: paicgat (ilg,ic) !<
  real :: slaicgat(ilg,ic) !<
  real :: zolncgat(ilg,ic) !<
  real :: cmascgat(ilg,ic) !<

  real :: fcancgat (ilg,ictem) !<
  real :: todfcgat (ilg,ictem) !<
  real :: ailcggat (ilg,ictem) !<
  real :: slaigat  (ilg,ictem) !<
  real :: co2cg1gat(ilg,ictem) !<
  real :: co2cg2gat(ilg,ictem) !<
  real :: co2cs1gat(ilg,ictem) !<
  real :: co2cs2gat(ilg,ictem) !<
  !
  real :: cfluxcsgat(ilg) !<
  real :: cfluxcggat(ilg) !<

  real :: tbargtl  (ilg,ig) !<
  real :: tbarcgtl (ilg,ig) !<
  real :: tbarcsgtl(ilg,ig) !<
  real :: tbarggtl (ilg,ig) !<
  real :: tbargsgtl(ilg,ig) !<
  real :: thliqcgtl(ilg,ig) !<
  real :: thliqggtl(ilg,ig) !<
  real :: thicecgtl(ilg,ig) !<
  !
  real :: ancsgtl  (ilg,ictem) !<
  real :: ancggtl  (ilg,ictem) !<
  real :: rmlcsgtl (ilg,ictem) !<
  real :: rmlcggtl (ilg,ictem) !<
  !
  real :: tagtl    (ilg) !<
  real :: fsnowgtl (ilg) !<
  real :: tcanogtl (ilg) !<
  real :: tcansgtl (ilg) !<

  real    :: soilcgat (ilg,ictemp1) !<
  real    :: litrcgat (ilg,ictemp1) !<
  real    :: rootcgat (ilg,ictem) !<
  real    :: stemcgat (ilg,ictem) !<
  real    :: gleafcgat(ilg,ictem) !<
  real    :: bleafcgat(ilg,ictem) !<
  real    :: fallhgat (ilg,ictem) !<
  real    :: growtgat (ilg,ictem) !<
  real    :: lastrgat (ilg,ictem) !<
  real    :: lastsgat (ilg,ictem) !<
  real    :: thisylgat(ilg,ictem) !<
  real    :: stemhgat (ilg,ictem) !<
  real    :: roothgat (ilg,ictem) !<
  real    :: ailcbgat (ilg,ictem) !<
  real    :: bmasvgat (ilg,ictem) !<
  real    :: veghgat  (ilg,ictem) !<
  real    :: rootdgat (ilg,ictem) !<
  integer :: posphgat (ilg,ictem) !<
  integer :: leafsgat (ilg,ictem) !<
  integer :: tempcgat (ilg,2) !<

  real :: cveggat(ilg) !<
  real :: cdebgat(ilg) !<
  real :: chumgat(ilg) !<
  real :: fcolgat(ilg) !<
  !
  !     * ctem vegegation class fraction fields (3 time levels).
  !
  real :: prefgat  (ilg,ictem) !<
  real :: newfgat  (ilg,ictem) !<
  !
  !     * gather-scatter index arrays.
  !
  integer  :: ilmos (ilg) !<
  integer  :: jlmos  (ilg) !<
  !----------------------------------------------------------------------
  do k=1,nml
    tartl     (ilmos(k),jlmos(k))=tagtl     (k)
    fsnowrtl  (ilmos(k),jlmos(k))=fsnowgtl  (k)
    tcanortl  (ilmos(k),jlmos(k))=tcanogtl  (k)
    tcansrtl  (ilmos(k),jlmos(k))=tcansgtl  (k)
    cfluxcsrot(ilmos(k),jlmos(k))=cfluxcsgat(k)
    cfluxcgrot(ilmos(k),jlmos(k))=cfluxcggat(k)
    cvegrot   (ilmos(k),jlmos(k))=cveggat   (k)
    cdebrot   (ilmos(k),jlmos(k))=cdebgat   (k)
    chumrot   (ilmos(k),jlmos(k))=chumgat   (k)
    fcolrot   (ilmos(k),jlmos(k))=fcolgat   (k)
  end do ! loop 100
  !
  do l=1,ic
    do k=1,nml
      cfcanrot (ilmos(k),jlmos(k),l)=cfcangat(k,l)
      calvcrot (ilmos(k),jlmos(k),l)=calvcgat(k,l)
      calicrot (ilmos(k),jlmos(k),l)=calicgat(k,l)
    end do
  end do ! loop 150
  !
  do l=1,ic
    do k=1,nml
      zolncrot (ilmos(k),jlmos(k),l)=zolncgat(k,l)
      cmascrot (ilmos(k),jlmos(k),l)=cmascgat(k,l)
      ailcrot  (ilmos(k),jlmos(k),l)=ailcgat (k,l)
      paicrot  (ilmos(k),jlmos(k),l)=paicgat (k,l)
      slaicrot (ilmos(k),jlmos(k),l)=slaicgat(k,l)
    end do
  end do ! loop 175
  !
  do l=1,ictem
    do k=1,nml
      fcancrot (ilmos(k),jlmos(k),l)=fcancgat(k,l)
      todfcrot (ilmos(k),jlmos(k),l)=todfcgat(k,l)
      ailcgrot (ilmos(k),jlmos(k),l)=ailcggat(k,l)
      slairot  (ilmos(k),jlmos(k),l)=slaigat(k,l)
      !
      co2cg1rot(ilmos(k),jlmos(k),l)=co2cg1gat(k,l)
      co2cg2rot(ilmos(k),jlmos(k),l)=co2cg2gat(k,l)
      co2cs1rot(ilmos(k),jlmos(k),l)=co2cs1gat(k,l)
      co2cs2rot(ilmos(k),jlmos(k),l)=co2cs2gat(k,l)
      ancsrtl  (ilmos(k),jlmos(k),l)=ancsgtl(k,l)
      ancgrtl  (ilmos(k),jlmos(k),l)=ancggtl(k,l)
      rmlcsrtl (ilmos(k),jlmos(k),l)=rmlcsgtl(k,l)
      rmlcgrtl (ilmos(k),jlmos(k),l)=rmlcggtl(k,l)
      !
      rootcrot (ilmos(k),jlmos(k),l)=rootcgat (k,l)
      stemcrot (ilmos(k),jlmos(k),l)=stemcgat (k,l)
      gleafcrot(ilmos(k),jlmos(k),l)=gleafcgat(k,l)
      bleafcrot(ilmos(k),jlmos(k),l)=bleafcgat(k,l)
      fallhrot (ilmos(k),jlmos(k),l)=fallhgat (k,l)
      posphrot (ilmos(k),jlmos(k),l)=real(posphgat(k,l))
      leafsrot (ilmos(k),jlmos(k),l)=real(leafsgat(k,l))
      growtrot (ilmos(k),jlmos(k),l)=growtgat (k,l)
      lastrrot (ilmos(k),jlmos(k),l)=lastrgat (k,l)
      lastsrot (ilmos(k),jlmos(k),l)=lastsgat (k,l)
      thisylrot(ilmos(k),jlmos(k),l)=thisylgat(k,l)
      stemhrot (ilmos(k),jlmos(k),l)=stemhgat (k,l)
      roothrot (ilmos(k),jlmos(k),l)=roothgat (k,l)
      ailcbrot (ilmos(k),jlmos(k),l)=ailcbgat (k,l)
      bmasvrot (ilmos(k),jlmos(k),l)=bmasvgat (k,l)
      veghrot  (ilmos(k),jlmos(k),l)=veghgat  (k,l)
      rootdrot (ilmos(k),jlmos(k),l)=rootdgat (k,l)
    end do
  end do ! loop 200
  !
  do l=1,ictemp1
    do k=1,nml
      soilcrot (ilmos(k),jlmos(k),l)=soilcgat(k,l)
      litrcrot (ilmos(k),jlmos(k),l)=litrcgat(k,l)
    end do
  end do ! loop 250
  !
  do l=1,2
    do k=1,nml
      tempcrot (ilmos(k),jlmos(k),l)=real(tempcgat(k,l))
    end do
  end do ! loop 280
  !
  do l=1,ig
    do k=1,nml
      tbarrtl  (ilmos(k),jlmos(k),l)=tbargtl  (k,l)
      tbarcrtl (ilmos(k),jlmos(k),l)=tbarcgtl (k,l)
      tbarcsrtl(ilmos(k),jlmos(k),l)=tbarcsgtl(k,l)
      tbargrtl (ilmos(k),jlmos(k),l)=tbarggtl (k,l)
      tbargsrtl(ilmos(k),jlmos(k),l)=tbargsgtl(k,l)
      thliqcrtl(ilmos(k),jlmos(k),l)=thliqcgtl(k,l)
      thliqgrtl(ilmos(k),jlmos(k),l)=thliqggtl(k,l)
      thicecrtl(ilmos(k),jlmos(k),l)=thicecgtl(k,l)
    end do
  end do ! loop 300
  !
  do l=1,ictem
    do k=1,nml
      prefrot  (ilmos(k),jlmos(k),l)=prefgat(k,l)
      newfrot  (ilmos(k),jlmos(k),l)=newfgat(k,l)
    end do
  end do ! loop 350
  !
  do j=1,ig
    do l=1,ic
      do k=1,nml
        rmatcrot(ilmos(k),jlmos(k),l,j)=rmatcgat(k,l,j)
      end do
    end do
  end do ! loop 500
  !
  do j=1,ig
    do l=1,ictem
      do k=1,nml
        rtctmrot(ilmos(k),jlmos(k),l,j)=rtctmgat(k,l,j)
      end do
    end do
  end do ! loop 600

  return
end
