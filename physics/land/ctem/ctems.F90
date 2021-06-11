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
  integer, intent(in)  :: nml !<
  integer, intent(in)  :: nl !<
  integer, intent(in)  :: nm !<
  integer, intent(in)  :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in)  :: ig !<
  integer, intent(in)  :: ic !<
  integer, intent(in)  :: icp1 !<
  integer, intent(in)  :: ictem !<
  integer, intent(in)  :: ictemp1 !<
  integer  :: j !<
  integer  :: k !<
  integer  :: l !<
  integer  :: m !<
  !
  !     * ctem variables.
  !
  real, intent(inout), dimension(nl,nm,ic,ig) :: rmatcrot !<
  real, intent(inout), dimension(nl,nm,ictem,ig) :: rtctmrot !<

  real, intent(inout) :: cfcanrot(nl,nm,icp1) !<
  real, intent(inout) :: calvcrot (nl,nm,icp1) !<
  real, intent(inout) :: calicrot(nl,nm,icp1) !<

  real, intent(inout) :: ailcrot  (nl,nm,ic) !<
  real, intent(inout) :: paicrot  (nl,nm,ic) !<
  real, intent(inout) :: slaicrot (nl,nm,ic) !<
  real, intent(inout) :: zolncrot (nl,nm,ic) !<
  real, intent(inout) :: cmascrot (nl,nm,ic) !<

  real, intent(inout) :: fcancrot (nl,nm,ictem) !<
  real, intent(inout) :: todfcrot (nl,nm,ictem) !<
  real, intent(inout) :: ailcgrot (nl,nm,ictem) !<
  real, intent(inout) :: slairot  (nl,nm,ictem) !<
  real, intent(inout) :: co2cg1rot(nl,nm,ictem) !<
  real, intent(inout) :: co2cg2rot(nl,nm,ictem) !<
  real, intent(inout) :: co2cs1rot(nl,nm,ictem) !<
  real, intent(inout) :: co2cs2rot(nl,nm,ictem) !<
  !
  real, intent(inout) :: cfluxcsrot(nl,nm) !<
  real, intent(inout) :: cfluxcgrot(nl,nm) !<

  real, intent(inout) :: tbarrtl  (nl,nm,ig) !<
  real, intent(inout) :: tbarcrtl (nl,nm,ig) !<
  real, intent(inout) :: tbarcsrtl(nl,nm,ig) !<
  real, intent(inout) :: tbargrtl (nl,nm,ig) !<
  real, intent(inout) :: tbargsrtl(nl,nm,ig) !<
  real, intent(inout) :: thliqcrtl(nl,nm,ig) !<
  real, intent(inout) :: thliqgrtl(nl,nm,ig) !<
  real, intent(inout) :: thicecrtl(nl,nm,ig) !<
  !
  real, intent(inout) :: ancsrtl  (nl,nm,ictem) !<
  real, intent(inout) :: ancgrtl  (nl,nm,ictem) !<
  real, intent(inout) :: rmlcsrtl (nl,nm,ictem) !<
  real, intent(inout) :: rmlcgrtl (nl,nm,ictem) !<
  !
  real, intent(inout) :: tartl    (nl,nm) !<
  real, intent(inout) :: fsnowrtl (nl,nm) !<
  real, intent(inout) :: tcanortl (nl,nm) !<
  real, intent(inout) :: tcansrtl (nl,nm) !<

  real, intent(inout) :: soilcrot (nl,nm,ictemp1) !<
  real, intent(inout) :: litrcrot (nl,nm,ictemp1) !<
  real, intent(inout) :: rootcrot (nl,nm,ictem) !<
  real, intent(inout) :: stemcrot (nl,nm,ictem) !<
  real, intent(inout) :: gleafcrot(nl,nm,ictem) !<
  real, intent(inout) :: bleafcrot(nl,nm,ictem) !<
  real, intent(inout) :: fallhrot (nl,nm,ictem) !<
  real, intent(inout) :: posphrot (nl,nm,ictem) !<
  real, intent(inout) :: leafsrot (nl,nm,ictem) !<
  real, intent(inout) :: growtrot (nl,nm,ictem) !<
  real, intent(inout) :: lastrrot (nl,nm,ictem) !<
  real, intent(inout) :: lastsrot (nl,nm,ictem) !<
  real, intent(inout) :: thisylrot(nl,nm,ictem) !<
  real, intent(inout) :: stemhrot (nl,nm,ictem) !<
  real, intent(inout) :: roothrot (nl,nm,ictem) !<
  real, intent(inout) :: tempcrot (nl,nm,2) !<
  real, intent(inout) :: ailcbrot (nl,nm,ictem) !<
  real, intent(inout) :: bmasvrot (nl,nm,ictem) !<
  real, intent(inout) :: veghrot  (nl,nm,ictem) !<
  real, intent(inout) :: rootdrot (nl,nm,ictem) !<

  real, intent(inout) :: cvegrot(nl,nm) !<
  real, intent(inout) :: cdebrot(nl,nm) !<
  real, intent(inout) :: chumrot(nl,nm) !<
  real, intent(inout) :: fcolrot(nl,nm) !<
  !
  !     * ctem vegegation class fraction fields (3 time levels).
  !
  real, intent(inout) :: prefrot  (nl,nm,ictem) !<
  real, intent(inout) :: newfrot  (nl,nm,ictem) !<
  !------------------------------------------------------------
  real, intent(in), dimension(ilg,ic,ig) :: rmatcgat !<
  real, intent(in), dimension(ilg,ictem,ig) :: rtctmgat !<

  real, intent(in) :: cfcangat(ilg,ic) !<
  real, intent(in) :: calvcgat(ilg,ic) !<
  real, intent(in) :: calicgat(ilg,ic) !<

  real, intent(in) :: ailcgat (ilg,ic) !<
  real, intent(in) :: paicgat (ilg,ic) !<
  real, intent(in) :: slaicgat(ilg,ic) !<
  real, intent(in) :: zolncgat(ilg,ic) !<
  real, intent(in) :: cmascgat(ilg,ic) !<

  real, intent(in) :: fcancgat (ilg,ictem) !<
  real, intent(in) :: todfcgat (ilg,ictem) !<
  real, intent(in) :: ailcggat (ilg,ictem) !<
  real, intent(in) :: slaigat  (ilg,ictem) !<
  real, intent(in) :: co2cg1gat(ilg,ictem) !<
  real, intent(in) :: co2cg2gat(ilg,ictem) !<
  real, intent(in) :: co2cs1gat(ilg,ictem) !<
  real, intent(in) :: co2cs2gat(ilg,ictem) !<
  !
  real, intent(in) :: cfluxcsgat(ilg) !<
  real, intent(in) :: cfluxcggat(ilg) !<

  real, intent(in) :: tbargtl  (ilg,ig) !<
  real, intent(in) :: tbarcgtl (ilg,ig) !<
  real, intent(in) :: tbarcsgtl(ilg,ig) !<
  real, intent(in) :: tbarggtl (ilg,ig) !<
  real, intent(in) :: tbargsgtl(ilg,ig) !<
  real, intent(in) :: thliqcgtl(ilg,ig) !<
  real, intent(in) :: thliqggtl(ilg,ig) !<
  real, intent(in) :: thicecgtl(ilg,ig) !<
  !
  real, intent(in) :: ancsgtl  (ilg,ictem) !<
  real, intent(in) :: ancggtl  (ilg,ictem) !<
  real, intent(in) :: rmlcsgtl (ilg,ictem) !<
  real, intent(in) :: rmlcggtl (ilg,ictem) !<
  !
  real, intent(in) :: tagtl    (ilg) !<
  real, intent(in) :: fsnowgtl (ilg) !<
  real, intent(in) :: tcanogtl (ilg) !<
  real, intent(in) :: tcansgtl (ilg) !<

  real, intent(in)    :: soilcgat (ilg,ictemp1) !<
  real, intent(in)    :: litrcgat (ilg,ictemp1) !<
  real, intent(in)    :: rootcgat (ilg,ictem) !<
  real, intent(in)    :: stemcgat (ilg,ictem) !<
  real, intent(in)    :: gleafcgat(ilg,ictem) !<
  real, intent(in)    :: bleafcgat(ilg,ictem) !<
  real, intent(in)    :: fallhgat (ilg,ictem) !<
  real, intent(in)    :: growtgat (ilg,ictem) !<
  real, intent(in)    :: lastrgat (ilg,ictem) !<
  real, intent(in)    :: lastsgat (ilg,ictem) !<
  real, intent(in)    :: thisylgat(ilg,ictem) !<
  real, intent(in)    :: stemhgat (ilg,ictem) !<
  real, intent(in)    :: roothgat (ilg,ictem) !<
  real, intent(in)    :: ailcbgat (ilg,ictem) !<
  real, intent(in)    :: bmasvgat (ilg,ictem) !<
  real, intent(in)    :: veghgat  (ilg,ictem) !<
  real, intent(in)    :: rootdgat (ilg,ictem) !<
  integer, intent(in) :: posphgat (ilg,ictem) !<
  integer, intent(in) :: leafsgat (ilg,ictem) !<
  integer, intent(in) :: tempcgat (ilg,2) !<

  real, intent(in) :: cveggat(ilg) !<
  real, intent(in) :: cdebgat(ilg) !<
  real, intent(in) :: chumgat(ilg) !<
  real, intent(in) :: fcolgat(ilg) !<
  !
  !     * ctem vegegation class fraction fields (3 time levels).
  !
  real, intent(in) :: prefgat  (ilg,ictem) !<
  real, intent(in) :: newfgat  (ilg,ictem) !<
  !
  !     * gather-scatter index arrays.
  !
  integer, intent(in)  :: ilmos (ilg) !<
  integer, intent(in)  :: jlmos  (ilg) !<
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
