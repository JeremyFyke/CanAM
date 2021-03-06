subroutine ctemg ( &
                        co2cg1gat,co2cg2gat,co2cs1gat,co2cs2gat, &
                        cfluxcsgat,cfluxcggat,co2gat,fsfgat, &
                        lghtgat,wetfgat,wetsgat, &
                        soilcgat,litrcgat,rootcgat,stemcgat, &
                        gleafcgat,bleafcgat,fallhgat,posphgat, &
                        leafsgat,growtgat,lastrgat,lastsgat, &
                        thisylgat,stemhgat,roothgat,tempcgat, &
                        prefgat,newfgat,fcolgat,areagat, &
                        sandgat,claygat,sdepgat, &
                        tagtl,fsnowgtl,tcanogtl,tcansgtl, &
                        tbargtl,tbarcgtl,tbarcsgtl,tbarggtl, &
                        tbargsgtl,thliqcgtl,thliqggtl,thicecgtl, &
                        ancsgtl,ancggtl,rmlcsgtl,rmlcggtl, &
                        ilmos,jlmos, &
                        nml,nl,nt,nm,ilg,ig,ic,icp1, &
                        ictem,ictemp1,kount,gmt, &
                        co2cg1rot,co2cg2rot,co2cs1rot,co2cs2rot, &
                        cfluxcsrot,cfluxcgrot,co2row,fsfrot, &
                        lghtrow,wetfrow,wetsrow, &
                        soilcrot,litrcrot,rootcrot,stemcrot, &
                        gleafcrot,bleafcrot,fallhrot,posphrot, &
                        leafsrot,growtrot,lastrrot,lastsrot, &
                        thisylrot,stemhrot,roothrot,tempcrot, &
                        prefrot,newfrot,fcolrot,arearow, &
                        sandrot,clayrot,sdeprot, &
                        tartl,fsnowrtl,tcanortl,tcansrtl, &
                        tbarrtl,tbarcrtl,tbarcsrtl,tbargrtl, &
                        tbargsrtl,thliqcrtl,thliqgrtl,thicecrtl, &
                        ancsrtl,ancgrtl,rmlcsrtl,rmlcgrtl)
  !
  !     * oct 02/2018 - m.lazare.   - add fcol to ctemg so that exists on timesteps
  !     *                             where ctem is not called, so garbage is not
  !     *                             put into fcolrot from fcolgat in the call to
  !     *                             ctems at those timesteps.
  !     * aug 23/2018 - vivek arora - remove pfhc and pexf
  !     * feb 20/16 - m.lazare. new version for gcm19+:
  !     *                       - add all necessary extra arrays to
  !     *                         support moving ctem into agcm.
  !     * jan 15/15 - m.lazare. previous version for gcm18:
  !     *                       remove fieldsm,wiltsm (replaced by
  !     *                       thfc,thlw used for both ctem and class).
  !     * jan 26/13 - m.lazare. add paicrot/paicgat and slaicrot/slaicgat.
  !     * nov 10/11 - m.lazare. gather routine for ctem based on classg.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer  :: nml !<
  integer  :: nl !<
  integer  :: nt !<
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
  integer  :: kount !<
  real     :: gmt !<
  !
  !     * ctem variables.
  !
  real :: co2cg1rot(nl,nt,ictem) !<
  real :: co2cg2rot(nl,nt,ictem) !<
  real :: co2cs1rot(nl,nt,ictem) !<
  real :: co2cs2rot(nl,nt,ictem) !<

  real :: cfluxcsrot(nl,nt) !<
  real :: cfluxcgrot(nl,nt) !<
  !
  !     * invariant ctem fields.
  !
  real :: lghtrow (nl) !<
  real :: wetfrow (nl) !<
  real :: wetsrow (nl) !<
  !
  !     * input fields to main ctem routine from average over
  !     * coupling period of previous coupling cycle.
  !     * these are not gathered at gmt=0. since the "ROT"
  !     * FIELDS DON'T EXIST AT THIS POINT UNTIL THEY ARE INITIALIZED.
  !
  real :: tbarrtl  (nl,nt,ig) !<
  real :: tbarcrtl (nl,nt,ig) !<
  real :: tbarcsrtl(nl,nt,ig) !<
  real :: tbargrtl (nl,nt,ig) !<
  real :: tbargsrtl(nl,nt,ig) !<
  real :: thliqcrtl(nl,nt,ig) !<
  real :: thliqgrtl(nl,nt,ig) !<
  real :: thicecrtl(nl,nt,ig) !<
  !
  real :: ancsrtl  (nl,nt,ictem) !<
  real :: ancgrtl  (nl,nt,ictem) !<
  real :: rmlcsrtl (nl,nt,ictem) !<
  real :: rmlcgrtl (nl,nt,ictem) !<
  !
  real :: tartl    (nl,nt) !<
  real :: fsnowrtl (nl,nt) !<
  real :: tcanortl (nl,nt) !<
  real :: tcansrtl (nl,nt) !<
  !
  !     * input/output fields from main ctem routine.
  !
  real :: soilcrot (nl,nt,ictemp1) !<
  real :: litrcrot (nl,nt,ictemp1) !<
  real :: rootcrot (nl,nt,ictem) !<
  real :: stemcrot (nl,nt,ictem) !<
  real :: gleafcrot(nl,nt,ictem) !<
  real :: bleafcrot(nl,nt,ictem) !<
  real :: fallhrot (nl,nt,ictem) !<
  real :: posphrot (nl,nt,ictem) !<
  real :: leafsrot (nl,nt,ictem) !<
  real :: growtrot (nl,nt,ictem) !<
  real :: lastrrot (nl,nt,ictem) !<
  real :: lastsrot (nl,nt,ictem) !<
  real :: thisylrot(nl,nt,ictem) !<
  real :: stemhrot (nl,nt,ictem) !<
  real :: roothrot (nl,nt,ictem) !<
  real :: tempcrot (nl,nt,2) !<
  !
  !     * ctem vegegation class fraction fields (3 time levels).
  !
  real :: prefrot  (nl,nt,ictem) !<
  real :: newfrot  (nl,nt,ictem) !<
  !
  !     * co2 land flux.
  !
  real, dimension(nl,nt) :: fcolrot !<
  !
  !     * fraction area of land.
  !
  real, dimension(nl) :: arearow !<
  !
  !     * invariant class input fields.
  !
  real :: sandrot (nl,nt,ig) !<
  real :: clayrot (nl,nt,ig) !<
  real, dimension(nl,nt) :: sdeprot !<
  !-------------------------------------------------------------
  real :: co2cg1gat(ilg,ictem) !<
  real :: co2cg2gat(ilg,ictem) !<
  real :: co2cs1gat(ilg,ictem) !<
  real :: co2cs2gat(ilg,ictem) !<

  real :: cfluxcsgat(ilg) !<
  real :: cfluxcggat(ilg) !<
  !
  !     * invariant ctem fields.
  !
  real :: lghtgat  (ilg) !<
  real :: wetfgat  (ilg) !<
  real :: wetsgat  (ilg) !<
  !
  !     * input fields to main ctem routine from average over
  !     * coupling period of previous coupling cycle.
  !     * these are not gathered at gmt=0. since the "ROT"
  !     * FIELDS DON'T EXIST AT THIS POINT UNTIL THEY ARE INITIALIZED.
  !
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
  !
  !     * input/output fields from main ctem routine.
  !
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
  integer :: posphgat (ilg,ictem) !<
  integer :: leafsgat (ilg,ictem) !<
  integer :: tempcgat (ilg,2) !<
  !
  !     * ctem vegegation class fraction fields (3 time levels).
  !
  real    :: prefgat  (ilg,ictem) !<
  real    :: newfgat  (ilg,ictem) !<
  !
  !     * co2 land flux.
  !
  real, dimension(ilg) :: fcolgat !<
  !
  !     * fraction area of land.
  !
  real, dimension(ilg) :: areagat !<
  !
  !     * invariant class input fields.
  !
  real    :: sandgat  (ilg,ig) !<
  real    :: claygat  (ilg,ig) !<
  real, dimension(ilg) :: sdepgat !<
  !
  !     * atmospheric and grid-constant input variables.
  !
  real  :: co2row(nl) !<
  real  :: fsfrot(nl,nm) !<
  !
  real  :: co2gat(ilg) !<
  real  :: fsfgat(ilg) !<
  !
  !     * gather-scatter index arrays.
  !
  integer  :: ilmos (ilg) !<
  integer  :: jlmos  (ilg) !<
  !----------------------------------------------------------------------

  do k=1,nml
    cfluxcsgat(k)=cfluxcsrot(ilmos(k),jlmos(k))
    cfluxcggat(k)=cfluxcgrot(ilmos(k),jlmos(k))
    co2gat    (k)=co2row    (ilmos(k))
    fsfgat    (k)=fsfrot    (ilmos(k),jlmos(k))
    lghtgat   (k)=lghtrow   (ilmos(k))
    wetfgat   (k)=wetfrow   (ilmos(k))
    wetsgat   (k)=wetsrow   (ilmos(k))
    sdepgat   (k)=sdeprot   (ilmos(k),jlmos(k))
    fcolgat   (k)=fcolrot   (ilmos(k),jlmos(k))
    areagat   (k)=arearow   (ilmos(k))
  end do ! loop 100
  !
  do l=1,ictem
    do k=1,nml
      co2cg1gat(k,l)=co2cg1rot(ilmos(k),jlmos(k),l)
      co2cg2gat(k,l)=co2cg2rot(ilmos(k),jlmos(k),l)
      co2cs1gat(k,l)=co2cs1rot(ilmos(k),jlmos(k),l)
      co2cs2gat(k,l)=co2cs2rot(ilmos(k),jlmos(k),l)
      !
      rootcgat (k,l)=rootcrot (ilmos(k),jlmos(k),l)
      stemcgat (k,l)=stemcrot (ilmos(k),jlmos(k),l)
      gleafcgat(k,l)=gleafcrot(ilmos(k),jlmos(k),l)
      bleafcgat(k,l)=bleafcrot(ilmos(k),jlmos(k),l)
      fallhgat (k,l)=fallhrot (ilmos(k),jlmos(k),l)
      posphgat (k,l)=nint(posphrot(ilmos(k),jlmos(k),l))
      leafsgat (k,l)=nint(leafsrot(ilmos(k),jlmos(k),l))
      growtgat (k,l)=growtrot (ilmos(k),jlmos(k),l)
      lastrgat (k,l)=lastrrot (ilmos(k),jlmos(k),l)
      lastsgat (k,l)=lastsrot (ilmos(k),jlmos(k),l)
      thisylgat(k,l)=thisylrot(ilmos(k),jlmos(k),l)
      stemhgat (k,l)=stemhrot (ilmos(k),jlmos(k),l)
      roothgat (k,l)=roothrot (ilmos(k),jlmos(k),l)
      !
      prefgat  (k,l)=prefrot  (ilmos(k),jlmos(k),l)
      newfgat  (k,l)=newfrot  (ilmos(k),jlmos(k),l)
    end do
  end do ! loop 200
  !
  do l=1,ictemp1
    do k=1,nml
      soilcgat (k,l)=soilcrot (ilmos(k),jlmos(k),l)
      litrcgat (k,l)=litrcrot (ilmos(k),jlmos(k),l)
    end do
  end do ! loop 250
  !
  do l=1,2
    do k=1,nml
      tempcgat (k,l)=nint(tempcrot(ilmos(k),jlmos(k),l))
    end do
  end do ! loop 280
  !
  if (gmt>0. .and. kount>0) then
    do l=1,ig
      do k=1,nml
        tbargtl  (k,l)=tbarrtl  (ilmos(k),jlmos(k),l)
        tbarcgtl (k,l)=tbarcrtl (ilmos(k),jlmos(k),l)
        tbarcsgtl(k,l)=tbarcsrtl(ilmos(k),jlmos(k),l)
        tbarggtl (k,l)=tbargrtl (ilmos(k),jlmos(k),l)
        tbargsgtl(k,l)=tbargsrtl(ilmos(k),jlmos(k),l)
        thliqcgtl(k,l)=thliqcrtl(ilmos(k),jlmos(k),l)
        thliqggtl(k,l)=thliqgrtl(ilmos(k),jlmos(k),l)
        thicecgtl(k,l)=thicecrtl(ilmos(k),jlmos(k),l)
      end do
    end do ! loop 400
    !
    do l=1,ictem
      do k=1,nml
        ancsgtl  (k,l)=ancsrtl  (ilmos(k),jlmos(k),l)
        ancggtl  (k,l)=ancgrtl  (ilmos(k),jlmos(k),l)
        rmlcsgtl (k,l)=rmlcsrtl (ilmos(k),jlmos(k),l)
        rmlcggtl (k,l)=rmlcgrtl (ilmos(k),jlmos(k),l)
      end do
    end do ! loop 500
    !
    do k=1,nml
      tagtl     (k)=tartl     (ilmos(k),jlmos(k))
      fsnowgtl  (k)=fsnowrtl  (ilmos(k),jlmos(k))
      tcanogtl  (k)=tcanortl  (ilmos(k),jlmos(k))
      tcansgtl  (k)=tcansrtl  (ilmos(k),jlmos(k))
    end do ! loop 600
  end if
  !
  do l=1,ig
    do k=1,nml
      sandgat (k,l)  =sandrot (ilmos(k),jlmos(k),l)
      claygat (k,l)  =clayrot (ilmos(k),jlmos(k),l)
    end do
  end do ! loop 700

  return
end
