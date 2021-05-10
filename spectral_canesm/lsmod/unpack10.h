#include "cppdef_config.h"

!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

!     * apr 20/2019 - s.kharin    - fix bug ioffz->ioff in *_ext_gcm_sa_* fields
!     * mar 16/2019 - j. cole     - add  3-hour 2d fields (cf3hr,e3hr)
!     * nov 29/2018 - j. cole     - add/adjust tendencies
!     * nov 02/2018 - j. cole     - add radiative flux profiles
!     * nov 03/2018 - m.lazare.   - added gsno and fnla.
!     *                           - added 3hr save fields.
!     * oct 01/2018 - s.kharin.   - add xtvipas/xtviros for sample burdens.
!     * aug 23/2018 - vivek arora - remove pfhc and pexf
!     * aug 14/2018 - m.lazare.     remove maskpak,gtpal.
!     * aug 14/2018 - m.lazare.     remove {gtm,sicp,sicm,sicnp,sicm}.
!     * aug 01/2018 - m.lazare.     remove {obeg,obwg,res,gc}.
!     * jul 30/2018 - m.lazare.   - unused fmirow removed.
!     *                           - removed non-transient aerosol emission cpp blocks.
!     * mar 09/2018 - m.lazare.   - beg  and bwg  changed from pak/row to
!     *                             pal/rol.
!     * feb 27/2018 - m.lazare.   - qfsl and begl changed from pak/row to
!     *                             pal/rol.
!     *                           - added {begk,bwgk,bwgl,qfso}.
!     * nov 01/2017 - j. cole.     - update for cmip6 stratospheric aerosols
!     * aug 09/2017 - m.lazare.    - add fnpat/fnrot.
!     *                            - flak->{flkr,flku}.
!     *                            - licn->gicn.
!     *                            - add lakes arrays.
!     * aug 07/2017 - m.lazare.    - initial git verison.
!     * mar 26/2015 - m.lazare.    final version for gcm18:
!     *                            - unused {cstrol,cltrol} removed.
!     *                            - add (for nemo/cice support):
!     *                              hsearol,rainsrol,snowsrol
!     *                              obegrol,obwgrol,begorol,bwgorol,
!     *                              begirol,hflirol,
!     *                              hsearol,rainsrol,snowsrol.
!     *                            - remove: ftilpak/ftilrow.
!     *                            - add (for harmonization of field
!     *                              capacity and wilting point between
!     *                              ctem and class):
!     *                              thlwpat/thlwrot.
!     *                            - add (for soil colour index look-up
!     *                              for land surface albedo):
!     *                              algdvpat/algdvrot, algdnpat/algdnrot,
!     *                              algwvpat/algwvrot, algwnpat/algwnrot,
!     *                              socipat/socirot.
!     *                            - add (for fractional land/water/ice):
!     *                              salbpat/salbrot, csalpat/csalrot,
!     *                              emispak/emisrow, emispat/emisrot,
!     *                              wrkapal/wrkarol, wrkbpal/wrkbrol,
!     *                              snopako/snorowo.
!     *                            - add (for pla):
!     *                              psvvpak/psvvrow, pdevpak/pdevrow,
!     *                              pdivpak/pdivrow, prevpak/prevrow,
!     *                              privpak/privrow.
!     *                            - bugfixes for isccp fields and additions
!     *                              for calipso and modis.
!     * feb 04/2014 - m.lazare.    interim version for gcm18:
!     *                            - flakpak,flndpak,gtpat,licnpak added.
!     * nov 19/2013 - m.lazare.    cosmetic: remove {gflx,ga,hbl,ilmo,pet,ue,
!     *                                      wtab,rofs,rofb) "PAT"/"ROT" arrays.
!     * jul 10/2013 - m.lazare/    previous version unpack9 for gcm17:
!     *               k.vonsalzen/ - fsf added as prognostic field
!     *               j.cole/        rather than residual.
!     *                            - extra diagnostic microphysics
!     *                              fields added:
!     *                              {sedi,rliq,rice,rlnc,cliq,cice,
!     *                               vsedi,reliq,reice,cldliq,cldice,ctlnc,cllnc}.
!     *                            - new emission fields:
!     *                              {sbio,sshi,obio,oshi,bbio,bshi} and
!     *                              required altitude field alti.
!     *                            - many new aerosol diagnostic fields
!     *                              for pam, including those for cpp options:
!     *                              "pfrc", "xtrapla1" and "xtrapla2".
!     *                            - the following fields were removed
!     *                              from the "aodpth" cpp option:
!     *                              {sab1,sab2,sab3,sab4,sab5,sabt} and
!     *                              {sas1,sas2,sas3,sas4,sas5,sast},
!     *                              (both pak and pal).
!     *                            - due to the implementation of the mosaic
!     *                              for class_v3.6, prognostic fields
!     *                              were changed from pak/row to pat/rot,
!     *                              with an extra "IM" dimension (for
!     *                              the number of mosaic tiles).
!     *                            - the instantaneous band-mean values for
!     *                              solar fields are now prognostic
!     *                              as well: {fsdb,fsfb,csdb,csfb,fssb,fsscb}.
!     *                            - removed "histemi" fields.
!     *                            - "xtraconv" cpp option moved to before
!     *                              "xtrachem", to be consistent with others.
!     * nb: the following are intermediate revisions to frozen gcm16 code
!     *     (upwardly compatible) to support the new class version in development:
!     * oct 18/2011 - m.lazare.    - add thr,thm,bi,psis,grks,thra,hcps,tcs,thfc,
!     *                              psiw,algd,algw,zbtw,isnd,igdr but only for
!     *                              kount>kstart.
!     * oct 07/2011 - m.lazare.    - add gflx,ga,hbl,pet,ilmo,rofb,rofs,ue,wtab.
!     * jul 13/2011 - e.chan.      - add fare, thlq, thic. change selected
!     *                              row variables to tile versions (rot).
!     *                            - add selected rot variables in
!     *                              addition to their row counterparts.
!     *                            - add tpnd, zpnd, tav, qav, wsno, tsfs.
!     * may 03/2012 - m.lazare/    previous version unpack8 for gcm16:
!     *               k.vonsalzen/ - modify fields to support a newer
!     *               j.cole/        version of cosp which includes
!     *               y.peng.        the modis, misr and ceres and
!     *                              save the appropriate output.
!     *                            - remove {fsa,fla,fstc,fltc} and
!     *                              replace by {fsr,olr,fsrc,olrc}.
!     *                            - new conditional diagnostic output
!     *                              under control of "XTRADUST" and
!     *                              "AODPTH".
!     *                            - additional mam radiation output
!     *                              fields {fsan,flan}.
!     *                            - additional correlated-k output
!     *                              fields: "FLG", "FDLC" and "FLAM".
!     *                            - "FLGROL_R" is actual calculated
!     *                              radiative forcing term instead
!     *                              of "FDLROL_R-SIGMA*T**4".
!     *                            - include "ISEED" for random number
!     *                              generator seed now calculated
!     *                              in model driver instead of physics.
!     * may 02/2010 - m.lazare/    previous version unpack7i for gcm15i:
!     *               k.vonsalzen/ - add fsopal/fsorol ("FSOL").
!     *               j.cole.      - add fields {rmix,smix,rref,sref}
!     *                              for cosp input, many fields for
!     *                              cosp output (with different options)
!     *                              and remove previous direct isccp
!     *                              fields.
!     *                            - add new diagnostic fields:
!     *                              swa (pak/row and pal/rol),swx,swxu,
!     *                              swxv,srh,srhn,srhx,fsdc,fssc,fdlc
!     *                              and remove: swmx.
!     *                            - for convection, add: dmcd,dmcu and
!     *                              remove: acmt,dcmt,scmt,pcps,clds,
!     *                              lhrd,lhrs,shrd,shrs.
!     *                            - add fields for ctem under control
!     *                              of new cpp directive: "COUPLER_CTEM".
!     *                            - add new fields for coupler: ofsg,
!     *                              phis,pmsl,xsrf.
!     *                            - previous update direcive "HISTEMI"
!     *                              converted to cpp:
!     *                              "TRANSIENT_AEROSOL_EMISSIONS" with
!     *                              further choice of cpp directives
!     *                              "HISTEMI" for historical or
!     *                              "EMISTS" for future emissions.
!     *                              the "HISTEMI" fields are the
!     *                              same as previously. for "EMISTS",
!     *                              the following are added (both pak/row
!     *                              and pal/rol since interpolated):
!     *                              sair,ssfc,sstk,sfir,oair,osfc,ostk,ofir,
!     *                              bair,bsfc,bstk,bfir. the first letter
!     *                              indicates the species ("B" for black
!     *                              carbon, "O" for organic carbon and
!     *                              "S" for sulfur), while for each of
!     *                              these, there are "AIR" for aircraft,
!     *                              "SFC" for surface, "STK" for stack
!     *                              and "FIR" for fire, each having
!     *                              different emission heights.
!     *                            - for the chemistry, the following
!     *                              fields have been added:
!     *                              ddd,ddb,ddo,dds,wdld,wdlb,wdlo,wdls,
!     *                              wddd,wddb,wddo,wdds,wdsd,wdsb,wdso,
!     *                              wdss,esd,esfs,eais,ests,efis,esfb,
!     *                              eaib,estb,efib,esfo,eaio,esto,efio
!     *                              and the following have been removed:
!     *                              asfs,ashp,aso3,awds,dafx,dcfx,dda,ddc,
!     *                              esbt,esff,eoff,ebff,eobb,ebbb,eswf,
!     *                              sfd,sfs,wdda,wddc,wdla,wdlc,wdsa,wdsc,
!     *                              cdph,clph,csph.
!     *                            - fairpak/fairrow and fairpal/fairrol
!     *                              added for aircraft emissions
!     *                            - o3cpak/o3crow and o3cpal/o3crol
!     *                              added for chemical ozone interpolation.
!     *                            - update directives turned into
!     *                              cpp directives.
!     * feb 19/2009 - m.lazare.    previous version unpack7h for gcm15h:
!     *                            - add new fields for emissions: eoff,
!     *                              ebff,eobb,ebbb.
!     *                            - add new fields for diagnostics of
!     *                              conservation: qtpt,xtpt.
!     *                            - add new field for chemistry: sfrc.
!     *                            - add new diagnostic cloud fields
!     *                              (using optical depth cutoff):
!     *                              cldo (both pak and pal).
!     *                            - reorganize emission forcing fields
!     *                              dependant whether are under
!     *                              historical emissions (%df histemi)
!     *                              or not.
!     *                            - add fields for explosive volcanoes:
!     *                              vtau and trop under control of
!     *                              "%DF EXPLVOL". each have both pak
!     *                              and pal.
!     * apr 21/2008 - l.solheim/   previous version unpack7g for gcm15g:
!     *               m.lazare/    -  add new radiative forcing arrays
!     *               k.vonsalzen/    (under control of "%DF RADFORCE").
!     *               x.ma.        - new diagnostic fields: wdd4,wds4,edsl,
!     *                              esbf,esff,esvc,esve,eswf along with
!     *                              tdem->edso (under control of
!     *                              "XTRACHEM"), as well as almx,almc
!     *                              and instantaneous clwt,cidt.
!     *                            - new aerocom forcing fields:
!     *                              ebwa,eowa,eswa,eost (each with accumulated
!     *                              and target),escv,ehcv,esev,ehev,
!     *                              ebbt,eobt,ebft,eoft,esdt,esit,esst,
!     *                              esot,espt,esrt.
!     *                            - remove unused: qtpn,utpm,vtpm,tsem,ebc,
!     *                              eoc,eocf,eso2,evol,hvol.
!     * jan 11/2006 - j.cole/      previous version unpack7f for gcm15f:
!     *               m.lazare.    - add isccp simulator fields from jason.
!     * nov 26/2006 - m.lazare.    new version for gcm15f:
!     *                            - two extra new fields ("DMC" and "SMC")
!     *                              under control of "%IF DEF,XTRACONV".
!     * may 07/2006 - m.lazare.    previous version unpack7e for gcm15e.
!========================================================================
!     * general physics arrays.
!
do l=1,ilev
  do i=il1,il2
    pm%almxrow(i,l)  = almxpak(ioff+i,l)
    pm%almcrow(i,l)  = almcpak(ioff+i,l)
    pm%cicrow (i,l)  = cicpak (ioff+i,l)
    pm%clcvrow(i,l)  = clcvpak(ioff+i,l)
    pm%cldrow (i,l)  = cldpak (ioff+i,l)
    pm%clwrow (i,l)  = clwpak (ioff+i,l)
    pm%cvarrow(i,l)  = cvarpak(ioff+i,l)
    pm%cvmcrow(i,l)  = cvmcpak(ioff+i,l)
    pm%cvsgrow(i,l)  = cvsgpak(ioff+i,l)
    pm%hrlrow (i,l)  = hrlpak (ioff+i,l)
    pm%hrsrow (i,l)  = hrspak (ioff+i,l)
    pm%hrlcrow (i,l) = hrlcpak (ioff+i,l)
    pm%hrscrow (i,l) = hrscpak (ioff+i,l)
    pm%ometrow(i,l)  = ometpak(ioff+i,l)
    pm%qwf0rol(i,l)  = qwf0pal(ioff+i,l)
    pm%qwfmrol(i,l)  = qwfmpal(ioff+i,l)
    pm%rhrow  (i,l)  = rhpak  (ioff+i,l)
    pm%scdnrow(i,l)  = scdnpak(ioff+i,l)
    pm%sclfrow(i,l)  = sclfpak(ioff+i,l)
    pm%slwcrow(i,l)  = slwcpak(ioff+i,l)
    pm%tacnrow(i,l)  = tacnpak(ioff+i,l)
    pm%zdetrow(i,l)  = zdetpak(ioff+i,l)
  end do
end do
!
do n=1,ntrac
  do l=1,ilev
    do i=il1,il2
      pm%sfrcrol(i,l,n) = sfrcpal(ioff+i,l,n)
    end do
  end do
end do
do l=1,ilev
  do i=il1,il2
    pm%altirow(i,l)   = altipak(ioff+i,l)
  end do
end do
!
do l=1,levoz
  do i=il1,il2
    pm%ozrol  (i,l) = ozpal  (ioff+i,l)
    pm%ozrow  (i,l) = ozpak  (ioff+i,l)
  end do
end do
!
do l=1,levozc
  do i=il1,il2
    pm%o3crol (i,l) = o3cpal (ioff+i,l)
    pm%o3crow (i,l) = o3cpak (ioff+i,l)
  end do
end do
!
pm%csalrol(il1:il2,1:nbs)     =csalpal(ioff+il1:ioff+il2,1:nbs)
pm%csalrot(il1:il2,1:im,1:nbs)=csalpat(ioff+il1:ioff+il2,1:im,1:nbs)
pm%salbrol(il1:il2,1:nbs)     =salbpal(ioff+il1:ioff+il2,1:nbs)
pm%salbrot(il1:il2,1:im,1:nbs)=salbpat(ioff+il1:ioff+il2,1:im,1:nbs)
pm%csdrol(il1:il2) = csdpal(ioff+il1:ioff+il2)
pm%csfrol(il1:il2) = csfpal(ioff+il1:ioff+il2)
!
do i=il1,il2
  pm%alphrow(i) = alphpak(ioff+i)
  pm%begirol(i) = begipal(ioff+i)
  pm%begkrol(i) = begkpal(ioff+i)
  pm%beglrol(i) = beglpal(ioff+i)
  pm%begorol(i) = begopal(ioff+i)
  pm%begrol (i) = begpal (ioff+i)
  pm%bwgirol(i) = bwgipal(ioff+i)
  pm%bwgkrol(i) = bwgkpal(ioff+i)
  pm%bwglrol(i) = bwglpal(ioff+i)
  pm%bwgorol(i) = bwgopal(ioff+i)
  pm%bwgrol (i) = bwgpal (ioff+i)
  pm%cbmfrol(i) = cbmfpal(ioff+i)
  pm%chfxrow(i) = chfxpak(ioff+i)
  pm%cictrow(i) = cictpak(ioff+i)
  pm%clbrol (i) = clbpal (ioff+i)
  pm%cldtrow(i) = cldtpak(ioff+i)
  pm%cldorow(i) = cldopak(ioff+i)
  pm%cldorol(i) = cldopal(ioff+i)
  pm%cldarow(i) = cldapak(ioff+i)
  pm%cldarol(i) = cldapal(ioff+i)
  pm%clwtrow(i) = clwtpak(ioff+i)
  pm%cqfxrow(i) = cqfxpak(ioff+i)
  pm%csbrol (i) = csbpal (ioff+i)
  pm%cszrol (i) = cszpal (ioff+i)
  pm%deltrow(i) = deltpak(ioff+i)
  pm%dmsorol(i) = dmsopal(ioff+i)
  pm%dmsorow(i) = dmsopak(ioff+i)
  pm%edmsrol(i) = edmspal(ioff+i)
  pm%edmsrow(i) = edmspak(ioff+i)
  pm%emisrow(i) = emispak(ioff+i)
  pm%envrow (i) = envpak (ioff+i)
  pm%fdlcrow(i) = fdlcpak(ioff+i)
  pm%fdlrow (i) = fdlpak (ioff+i)
  pm%flamrol(i) = flampal(ioff+i)
  pm%flamrow(i) = flampak(ioff+i)
  pm%flanrow(i) = flanpak(ioff+i)
  pm%flanrol(i) = flanpal(ioff+i)
  pm%flgcrow(i) = flgcpak(ioff+i)
  pm%flgrow (i) = flgpak (ioff+i)
  pm%flkrrow(i) = flkrpak(ioff+i)
  pm%flkurow(i) = flkupak(ioff+i)
  pm%flndrow(i) = flndpak(ioff+i)
  pm%fsamrol(i) = fsampal(ioff+i)
  pm%fsamrow(i) = fsampak(ioff+i)
  pm%fsanrol(i) = fsanpal(ioff+i)
  pm%fsanrow(i) = fsanpak(ioff+i)
  pm%fsdcrow(i) = fsdcpak(ioff+i)
  pm%fsdrol (i) = fsdpal (ioff+i)
  pm%fsdrow (i) = fsdpak (ioff+i)
  pm%fsfrol (i) = fsfpal (ioff+i)
  pm%fsgcrow(i) = fsgcpak(ioff+i)
  pm%fsgirol(i) = fsgipal(ioff+i)
  pm%fsgorol(i) = fsgopal(ioff+i)
  pm%fsgrow (i) = fsgpak (ioff+i)
  pm%fsirol (i) = fsipal (ioff+i)
  pm%fslorol(i) = fslopal(ioff+i)
  pm%fslorow(i) = fslopak(ioff+i)
  pm%fsorow (i) = fsopak (ioff+i)
  pm%fsrcrow(i) = fsrcpak(ioff+i)
  pm%fsrrow (i) = fsrpak (ioff+i)
  pm%fsscrow(i) = fsscpak(ioff+i)
  pm%fssrow (i) = fsspak (ioff+i)
  pm%fsvrol (i) = fsvpal (ioff+i)
  pm%fsvrow (i) = fsvpak (ioff+i)
  pm%gamrow (i) = gampak (ioff+i)
  pm%gicnrow(i) = gicnpak(ioff+i)
  pm%gtarow (i) = gtapak (ioff+i)
  pm%gtrow  (i) = gtpak  (ioff+i)
  pm%hflrow (i) = hflpak (ioff+i)
  pm%hfsrow (i) = hfspak (ioff+i)
  pm%hsearol(i) = hseapal(ioff+i)
  pm%ofsgrol(i) = ofsgpal(ioff+i)
  pm%olrrow (i) = olrpak (ioff+i)
  pm%olrcrow(i) = olrcpak(ioff+i)
  pm%parrol (i) = parpal (ioff+i)
  pm%pblhrow(i) = pblhpak(ioff+i)
  pm%pbltrow(i) = pbltpak(ioff+i)
  pm%pchfrow(i) = pchfpak(ioff+i)
  pm%pcpcrow(i) = pcpcpak(ioff+i)
  pm%pcprow (i) = pcppak (ioff+i)
  pm%pcpsrow(i) = pcpspak(ioff+i)
  pm%phisrow(i) = phispak(ioff+i)
  pm%plhfrow(i) = plhfpak(ioff+i)
  pm%pmslrol(i) = pmslpal(ioff+i)
  pm%psarow (i) = psapak (ioff+i)
  pm%pshfrow(i) = pshfpak(ioff+i)
  pm%psirow (i) = psipak (ioff+i)
  pm%pwatrow(i) = pwatpak(ioff+i)
  pm%pwatrom(i) = pwatpam(ioff+i)
  pm%qfsrow (i) = qfspak (ioff+i)
  pm%qfslrol(i) = qfslpal(ioff+i)
  pm%qfsorol(i) = qfsopal(ioff+i)
  pm%qfxrow (i) = qfxpak (ioff+i)
  pm%qtphrom(i) = qtphpam(ioff+i)
  pm%qtpfrom(i) = qtpfpam(ioff+i)
  pm%qtptrom(i) = qtptpam(ioff+i)
  pm%rainsrol(i)= rainspal(ioff+i)
  pm%sicnrow(i) = sicnpak(ioff+i)
  pm%sicrow (i) = sicpak (ioff+i)
  pm%sigxrow(i) = sigxpak(ioff+i)
  pm%slimrol(i) = slimpal(ioff+i)
  pm%slimrlw(i) = slimplw(ioff+i)
  pm%slimrsh(i) = slimpsh(ioff+i)
  pm%slimrlh(i) = slimplh(ioff+i)
  pm%snorow (i) = snopak (ioff+i)
  pm%snowsrol(i)= snowspal(ioff+i)
  pm%sqrow  (i) = sqpak  (ioff+i)
  pm%srhrow (i) = srhpak (ioff+i)
  pm%srhnrow(i) = srhnpak(ioff+i)
  pm%srhxrow(i) = srhxpak(ioff+i)
  pm%stmnrow(i) = stmnpak(ioff+i)
  pm%stmxrow(i) = stmxpak(ioff+i)
  pm%strow  (i) = stpak  (ioff+i)
  pm%surow  (i) = supak  (ioff+i)
  pm%svrow  (i) = svpak  (ioff+i)
  pm%swarow (i) = swapak (ioff+i)
  pm%swarol (i) = swapal (ioff+i)
  pm%swxrow (i) = swxpak (ioff+i)
  pm%swxurow(i) = swxupak(ioff+i)
  pm%swxvrow(i) = swxvpak(ioff+i)
  pm%tcvrow (i) = tcvpak (ioff+i)
  pm%tfxrow (i) = tfxpak (ioff+i)
  pm%ufsrol (i) = ufspal (ioff+i)
  pm%ufsrow (i) = ufspak (ioff+i)
  pm%ufsirol(i) = ufsipal(ioff+i)
  pm%ufsorol(i) = ufsopal(ioff+i)
  pm%vfsrol (i) = vfspal (ioff+i)
  pm%vfsrow (i) = vfspak (ioff+i)
  pm%vfsirol(i) = vfsipal(ioff+i)
  pm%vfsorol(i) = vfsopal(ioff+i)
end do
pm%snorot(il1:il2,:)=snopat(ioff+il1:ioff+il2,:)
pm%gtrot (il1:il2,:)=gtpat (ioff+il1:ioff+il2,:)
pm%gtrox (il1:il2,:)=gtpax (ioff+il1:ioff+il2,:)
pm%emisrot(il1:il2,:)=emispat(ioff+il1:ioff+il2,:)
pm%xlmrot(il1:il2,:,:)=xlmpat(ioff+il1:ioff+il2,:,:)
!
do l = 1, nbs
  do i = il1, il2
    pm%fsdbrol (i,l)  = fsdbpal (ioff+i,l)
    pm%fsfbrol (i,l)  = fsfbpal (ioff+i,l)
    pm%csdbrol (i,l)  = csdbpal (ioff+i,l)
    pm%csfbrol (i,l)  = csfbpal (ioff+i,l)
    pm%fssbrol (i,l)  = fssbpal (ioff+i,l)
    pm%fsscbrol (i,l) = fsscbpal (ioff+i,l)
    pm%wrkarol (i,l)  = wrkapal (ioff+i,l)
    pm%wrkbrol (i,l)  = wrkbpal (ioff+i,l)
  end do
end do
pm%clbrot (il1:il2,:)=clbpat (ioff+il1:ioff+il2,:)
pm%csbrot (il1:il2,:)=csbpat (ioff+il1:ioff+il2,:)
pm%csdrot (il1:il2,:)=csdpat (ioff+il1:ioff+il2,:)
pm%csfrot (il1:il2,:)=csfpat (ioff+il1:ioff+il2,:)
pm%fdlrot (il1:il2,:)=fdlpat (ioff+il1:ioff+il2,:)
pm%fdlcrot(il1:il2,:)=fdlcpat(ioff+il1:ioff+il2,:)
pm%flgrot (il1:il2,:)=flgpat (ioff+il1:ioff+il2,:)
pm%fsdrot (il1:il2,:)=fsdpat (ioff+il1:ioff+il2,:)
pm%fsfrot (il1:il2,:)=fsfpat (ioff+il1:ioff+il2,:)
pm%fsgrot (il1:il2,:)=fsgpat (ioff+il1:ioff+il2,:)
pm%fsirot (il1:il2,:)=fsipat (ioff+il1:ioff+il2,:)
pm%fsvrot (il1:il2,:)=fsvpat (ioff+il1:ioff+il2,:)
pm%parrot (il1:il2,:)=parpat (ioff+il1:ioff+il2,:)
!
do l = 1, nbs
  do m = 1, im
    do i = il1, il2
      pm%fsdbrot (i,m,l)  = fsdbpat (ioff+i,m,l)
      pm%fsfbrot (i,m,l)  = fsfbpat (ioff+i,m,l)
      pm%csdbrot (i,m,l)  = csdbpat (ioff+i,m,l)
      pm%csfbrot (i,m,l)  = csfbpat (ioff+i,m,l)
      pm%fssbrot (i,m,l)  = fssbpat (ioff+i,m,l)
      pm%fsscbrot(i,m,l)  = fsscbpat(ioff+i,m,l)
    end do
  end do
end do
!
!
!     * land surface arrays.
!
pm%alicrot(il1:il2,:,:)=alicpat(ioff+il1:ioff+il2,:,:)
pm%alvcrot(il1:il2,:,:)=alvcpat(ioff+il1:ioff+il2,:,:)
pm%fcanrot(il1:il2,:,:)=fcanpat(ioff+il1:ioff+il2,:,:)
pm%lnz0rot(il1:il2,:,:)=lnz0pat(ioff+il1:ioff+il2,:,:)
pm%cmasrot(il1:il2,:,:)=cmaspat(ioff+il1:ioff+il2,:,:)
pm%lamnrot(il1:il2,:,:)=lamnpat(ioff+il1:ioff+il2,:,:)
pm%lamxrot(il1:il2,:,:)=lamxpat(ioff+il1:ioff+il2,:,:)
pm%rootrot(il1:il2,:,:)=rootpat(ioff+il1:ioff+il2,:,:)

pm%gflxrow(il1:il2,:)  =gflxpak (ioff+il1:ioff+il2,:)
!
do l=1,ignd
  do i=il1,il2
    pm%hfcgrow(i,l) = hfcgpak(ioff+i,l)
    pm%hmfgrow(i,l) = hmfgpak(ioff+i,l)
    pm%qfvgrow(i,l) = qfvgpak(ioff+i,l)
    pm%tgrow  (i,l) = tgpak  (ioff+i,l)
    pm%wgfrow (i,l) = wgfpak (ioff+i,l)
    pm%wglrow (i,l) = wglpak (ioff+i,l)
  end do
end do
pm%sandrot(il1:il2,:,:)=sandpat(ioff+il1:ioff+il2,:,:)
pm%clayrot(il1:il2,:,:)=claypat(ioff+il1:ioff+il2,:,:)
pm%orgmrot(il1:il2,:,:)=orgmpat(ioff+il1:ioff+il2,:,:)
pm%tgrot  (il1:il2,:,:)=tgpat  (ioff+il1:ioff+il2,:,:)
pm%thlqrot(il1:il2,:,:)=thlqpat(ioff+il1:ioff+il2,:,:)
pm%thicrot(il1:il2,:,:)=thicpat(ioff+il1:ioff+il2,:,:)
if (kount>kstart) then
  pm%dlzwrot(il1:il2,:,:)=dlzwpat(ioff+il1:ioff+il2,:,:)
  pm%porgrot(il1:il2,:,:)=porgpat(ioff+il1:ioff+il2,:,:)
  pm%thfcrot(il1:il2,:,:)=thfcpat(ioff+il1:ioff+il2,:,:)
  pm%thlwrot(il1:il2,:,:)=thlwpat(ioff+il1:ioff+il2,:,:)
  pm%thrrot (il1:il2,:,:)=thrpat (ioff+il1:ioff+il2,:,:)
  pm%thmrot (il1:il2,:,:)=thmpat (ioff+il1:ioff+il2,:,:)
  pm%birot  (il1:il2,:,:)=bipat (ioff+il1:ioff+il2,:,:)
  pm%psisrot(il1:il2,:,:)=psispat(ioff+il1:ioff+il2,:,:)
  pm%grksrot(il1:il2,:,:)=grkspat(ioff+il1:ioff+il2,:,:)
  pm%thrarot(il1:il2,:,:)=thrapat(ioff+il1:ioff+il2,:,:)
  pm%hcpsrot(il1:il2,:,:)=hcpspat(ioff+il1:ioff+il2,:,:)
  pm%tcsrot (il1:il2,:,:)=tcspat (ioff+il1:ioff+il2,:,:)
  pm%psiwrot(il1:il2,:,:)=psiwpat(ioff+il1:ioff+il2,:,:)
  pm%zbtwrot(il1:il2,:,:)=zbtwpat(ioff+il1:ioff+il2,:,:)
  pm%isndrot(il1:il2,:,:)=isndpat(ioff+il1:ioff+il2,:,:)
  !
  pm%algdvrot(il1:il2,:) =algdvpat(ioff+il1:ioff+il2,:)
  pm%algdnrot(il1:il2,:) =algdnpat(ioff+il1:ioff+il2,:)
  pm%algwvrot(il1:il2,:) =algwvpat(ioff+il1:ioff+il2,:)
  pm%algwnrot(il1:il2,:) =algwnpat(ioff+il1:ioff+il2,:)
  pm%igdrrot(il1:il2,:)  =igdrpat(ioff+il1:ioff+il2,:)
end if

!
! * TKE fields
!
do l=1,ilev
  do i=il1,il2
    pm%tkemrow (i,l) = tkempak (ioff+i,l)
    pm%xlmrow  (i,l) = xlmpak  (ioff+i,l)
    pm%svarrow (i,l) = svarpak (ioff+i,l)
  end do
end do

do i=il1,il2
  pm%anrow  (i) = anpak  (ioff+i)
  pm%drrow  (i) = drpak  (ioff+i)
  pm%flggrow(i) = flggpak(ioff+i)
  pm%flgnrow(i) = flgnpak(ioff+i)
  pm%flgvrow(i) = flgvpak(ioff+i)
  pm%fnlarow(i) = fnlapak(ioff+i)
  pm%fnrow  (i) = fnpak  (ioff+i)
  pm%fsggrow(i) = fsggpak(ioff+i)
  pm%fsgnrow(i) = fsgnpak(ioff+i)
  pm%fsgvrow(i) = fsgvpak(ioff+i)
  pm%fvgrow (i) = fvgpak (ioff+i)
  pm%fvnrow (i) = fvnpak (ioff+i)
  pm%gsnorow(i) = gsnopak(ioff+i)
  pm%hfcnrow(i) = hfcnpak(ioff+i)
  pm%hfcvrow(i) = hfcvpak(ioff+i)
  pm%hflgrow(i) = hflgpak(ioff+i)
  pm%hflnrow(i) = hflnpak(ioff+i)
  pm%hflvrow(i) = hflvpak(ioff+i)
  pm%hfsgrow(i) = hfsgpak(ioff+i)
  pm%hfsnrow(i) = hfsnpak(ioff+i)
  pm%hfsvrow(i) = hfsvpak(ioff+i)
  pm%hmfnrow(i) = hmfnpak(ioff+i)
  pm%hmfvrow(i) = hmfvpak(ioff+i)
  pm%mvrow  (i) = mvpak  (ioff+i)
  pm%pcpnrow(i) = pcpnpak(ioff+i)
  pm%pigrow (i) = pigpak (ioff+i)
  pm%pinrow (i) = pinpak (ioff+i)
  pm%pivfrow(i) = pivfpak(ioff+i)
  pm%pivlrow(i) = pivlpak(ioff+i)
  pm%qfgrow (i) = qfgpak (ioff+i)
  pm%qfnrow (i) = qfnpak (ioff+i)
  pm%qfvfrow(i) = qfvfpak(ioff+i)
  pm%qfvlrow(i) = qfvlpak(ioff+i)
  pm%rhonrow(i) = rhonpak(ioff+i)
  pm%rofnrow(i) = rofnpak(ioff+i)
  pm%roforol(i) = rofopal(ioff+i)
  pm%roforow(i) = rofopak(ioff+i)
  pm%rofrol (i) = rofpal (ioff+i)
  pm%rofrow (i) = rofpak (ioff+i)
  pm%rofvrow(i) = rofvpak(ioff+i)
  pm%rovgrow(i) = rovgpak(ioff+i)
  pm%skygrow(i) = skygpak(ioff+i)
  pm%skynrow(i) = skynpak(ioff+i)
  pm%smltrow(i) = smltpak(ioff+i)
  pm%tbasrow(i) = tbaspak(ioff+i)
  pm%tnrow  (i) = tnpak  (ioff+i)
  pm%ttrow  (i) = ttpak  (ioff+i)
  pm%tvrow  (i) = tvpak  (ioff+i)
  pm%wtrgrow(i) = wtrgpak(ioff+i)
  pm%wtrnrow(i) = wtrnpak(ioff+i)
  pm%wtrvrow(i) = wtrvpak(ioff+i)
  pm%wvfrow (i) = wvfpak (ioff+i)
  pm%wvlrow (i) = wvlpak (ioff+i)
  pm%znrow  (i) = znpak  (ioff+i)
  pm%garow  (i) = gapak  (ioff+i)
  pm%hblrow (i) = hblpak (ioff+i)
  pm%ilmorow(i) = ilmopak(ioff+i)
  pm%petrow(i)  = petpak (ioff+i)
  pm%rofbrow(i) = rofbpak(ioff+i)
  pm%rofsrow(i) = rofspak(ioff+i)
  pm%uerow  (i) = uepak  (ioff+i)
  pm%wsnorow(i) = wsnopak(ioff+i)
  pm%wtabrow(i) = wtabpak(ioff+i)
  pm%zpndrow(i) = zpndpak(ioff+i)
  pm%refrow (i) = refpak (ioff+i)
  pm%bcsnrow(i) = bcsnpak(ioff+i)
  pm%depbrow(i) = depbpak(ioff+i)
end do
!
pm%cldt3hrow(il1:il2)=cldt3hpak(ioff+il1:ioff+il2)
pm%hfl3hrow (il1:il2)=hfl3hpak (ioff+il1:ioff+il2)
pm%hfs3hrow (il1:il2)=hfs3hpak (ioff+il1:ioff+il2)
pm%rof3hrol (il1:il2)=rof3hpal (ioff+il1:ioff+il2)
pm%wgl3hrow (il1:il2)=wgl3hpak (ioff+il1:ioff+il2)
pm%wgf3hrow (il1:il2)=wgf3hpak (ioff+il1:ioff+il2)
pm%pcp3hrow (il1:il2)=pcp3hpak (ioff+il1:ioff+il2)
pm%pcpc3hrow(il1:il2)=pcpc3hpak(ioff+il1:ioff+il2)
pm%pcpl3hrow(il1:il2)=pcpl3hpak(ioff+il1:ioff+il2)
pm%pcps3hrow(il1:il2)=pcps3hpak(ioff+il1:ioff+il2)
pm%pcpn3hrow(il1:il2)=pcpn3hpak(ioff+il1:ioff+il2)
pm%fdl3hrow (il1:il2)=fdl3hpak (ioff+il1:ioff+il2)
pm%fdlc3hrow(il1:il2)=fdlc3hpak(ioff+il1:ioff+il2)
pm%flg3hrow (il1:il2)=flg3hpak (ioff+il1:ioff+il2)
pm%fss3hrow (il1:il2)=fss3hpak (ioff+il1:ioff+il2)
pm%fssc3hrow(il1:il2)=fssc3hpak(ioff+il1:ioff+il2)
pm%fsd3hrow (il1:il2)=fsd3hpak (ioff+il1:ioff+il2)
pm%fsg3hrow (il1:il2)=fsg3hpak (ioff+il1:ioff+il2)
pm%fsgc3hrow(il1:il2)=fsgc3hpak(ioff+il1:ioff+il2)
pm%sq3hrow  (il1:il2)=sq3hpak  (ioff+il1:ioff+il2)
pm%st3hrow  (il1:il2)=st3hpak  (ioff+il1:ioff+il2)
pm%su3hrow  (il1:il2)=su3hpak  (ioff+il1:ioff+il2)
pm%sv3hrow  (il1:il2)=sv3hpak  (ioff+il1:ioff+il2)

pm%olr3hrow(il1:il2)  = olr3hpak(ioff+il1:ioff+il2)
pm%fsr3hrow(il1:il2)  = fsr3hpak(ioff+il1:ioff+il2)
pm%olrc3hrow(il1:il2) = olrc3hpak(ioff+il1:ioff+il2)
pm%fsrc3hrow(il1:il2) = fsrc3hpak(ioff+il1:ioff+il2)
pm%fso3hrow(il1:il2)  = fso3hpak(ioff+il1:ioff+il2)
pm%pwat3hrow(il1:il2) = pwat3hpak(ioff+il1:ioff+il2)
pm%clwt3hrow(il1:il2) = clwt3hpak(ioff+il1:ioff+il2)
pm%cict3hrow(il1:il2) = cict3hpak(ioff+il1:ioff+il2)
pm%pmsl3hrow(il1:il2) = pmsl3hpak(ioff+il1:ioff+il2)
!
!  * instantaneous variables for sampling
!
do i=il1,il2
  pm%swrol(i)    = swpal(ioff+i)
  pm%srhrol(i)     = srhpal(ioff+i)
  pm%pcprol(i)     = pcppal(ioff+i)
  pm%pcpnrol(i)    = pcpnpal(ioff+i)
  pm%pcpcrol(i)    = pcpcpal(ioff+i)
  pm%qfsirol(i)    = qfsipal(ioff+i)
  pm%qfnrol(i)     = qfnpal(ioff+i)
  pm%qfvfrol(i)    = qfvfpal(ioff+i)
  pm%ufsinstrol(i) = ufsinstpal(ioff+i)
  pm%vfsinstrol(i) = vfsinstpal(ioff+i)
  pm%hflirol(i)    = hflipal(ioff+i)
  pm%hfsirol(i)    = hfsipal(ioff+i)
  pm%fdlrol(i)     = fdlpal(ioff+i)
  pm%flgrol(i)     = flgpal(ioff+i)
  pm%fssrol(i)     = fsspal(ioff+i)
  pm%fsgrol(i)     = fsgpal(ioff+i)
  pm%fsscrol(i)    = fsscpal(ioff+i)
  pm%fsgcrol(i)    = fsgcpal(ioff+i)
  pm%fdlcrol(i)    = fdlcpal(ioff+i)
  pm%fsorol(i)     = fsopal(ioff+i)
  pm%fsrrol(i)     = fsrpal(ioff+i)
  pm%olrrol(i)     = olrpal(ioff+i)
  pm%olrcrol(i)    = olrcpal(ioff+i)
  pm%fsrcrol(i)    = fsrcpal(ioff+i)
  pm%pwatirol(i)   = pwatipal(ioff+i)
  pm%cldtrol(i)    = cldtpal(ioff+i)
  pm%clwtrol(i)    = clwtpal(ioff+i)
  pm%cictrol(i)    = cictpal(ioff+i)
  pm%baltrol(i)    = baltpal(ioff+i)
  pm%pmslirol(i)   = pmslipal(ioff+i)
  pm%cdcbrol(i)    = cdcbpal(ioff+i)
  pm%cscbrol(i)    = cscbpal(ioff+i)
  pm%gtrol(i)      = gtpal(ioff+i)
  pm%tcdrol(i)     = tcdpal(ioff+i)
  pm%bcdrol(i)     = bcdpal(ioff+i)
  pm%psrol(i)      = pspal(ioff+i)
  pm%strol(i)      = stpal(ioff+i)
  pm%surol(i)      = supal(ioff+i)
  pm%svrol(i)      = svpal(ioff+i)
end do ! i

do l = 1, ilev
  do i = il1, il2
    pm%dmcrol(i,l)  = dmcpal(i+ioff,l)
    pm%tarol(i,l)   = tapal(i+ioff,l)
    pm%uarol(i,l)   = uapal(i+ioff,l)
    pm%varol(i,l)   = vapal(i+ioff,l)
    pm%qarol(i,l)   = qapal(i+ioff,l)
    pm%rhrol(i,l)   = rhpal(i+ioff,l)
    pm%zgrol(i,l)   = zgpal(i+ioff,l)
    pm%rkhrol(i,l)  = rkhpal(i+ioff,l)
    pm%rkmrol(i,l)  = rkmpal(i+ioff,l)
    pm%rkqrol(i,l)  = rkqpal(i+ioff,l)

    pm%ttprol(i,l)  = ttppal(i+ioff,l)
    pm%ttpprol(i,l) = ttpppal(i+ioff,l)
    pm%ttpvrol(i,l) = ttpvpal(i+ioff,l)
    pm%ttplrol(i,l) = ttplpal(i+ioff,l)
    pm%ttpsrol(i,l) = ttpspal(i+ioff,l)
    pm%ttlcrol(i,l) = ttlcpal(i+ioff,l)
    pm%ttscrol(i,l) = ttscpal(i+ioff,l)
    pm%ttpcrol(i,l) = ttpcpal(i+ioff,l)
    pm%ttpmrol(i,l) = ttpmpal(i+ioff,l)

    pm%qtprol(i,l)  = qtppal(i+ioff,l)
    pm%qtpprol(i,l) = qtpppal(i+ioff,l)
    pm%qtpvrol(i,l) = qtpvpal(i+ioff,l)
    pm%qtpcrol(i,l) = qtpcpal(i+ioff,l)
    pm%qtpmrol(i,l) = qtpmpal(i+ioff,l)
  end do ! i
end do ! l

pm%anrot(il1:il2,:)=anpat(ioff+il1:ioff+il2,:)
pm%dpthrot(il1:il2,:)=dpthpat(ioff+il1:ioff+il2,:)
pm%drnrot(il1:il2,:)=drnpat(ioff+il1:ioff+il2,:)
pm%fnrot(il1:il2,:)=fnpat(ioff+il1:ioff+il2,:)
pm%mvrot(il1:il2,:)=mvpat(ioff+il1:ioff+il2,:)
pm%qavrot(il1:il2,:)=qavpat(ioff+il1:ioff+il2,:)
pm%rhonrot(il1:il2,:)=rhonpat(ioff+il1:ioff+il2,:)
pm%socirot(il1:il2,:)=socipat(ioff+il1:ioff+il2,:)
pm%tavrot(il1:il2,:)=tavpat(ioff+il1:ioff+il2,:)
pm%tbasrot(il1:il2,:)=tbaspat(ioff+il1:ioff+il2,:)
pm%tnrot(il1:il2,:)=tnpat(ioff+il1:ioff+il2,:)
pm%tpndrot(il1:il2,:)=tpndpat(ioff+il1:ioff+il2,:)
pm%ttrot(il1:il2,:)=ttpat(ioff+il1:ioff+il2,:)
pm%tvrot(il1:il2,:)=tvpat(ioff+il1:ioff+il2,:)
pm%wsnorot(il1:il2,:)=wsnopat(ioff+il1:ioff+il2,:)
pm%wvfrot(il1:il2,:)=wvfpat(ioff+il1:ioff+il2,:)
pm%wvlrot(il1:il2,:)=wvlpat(ioff+il1:ioff+il2,:)
pm%zpndrot(il1:il2,:)=zpndpat(ioff+il1:ioff+il2,:)
pm%refrot(il1:il2,:)=refpat(ioff+il1:ioff+il2,:)
pm%bcsnrot(il1:il2,:)=bcsnpat(ioff+il1:ioff+il2,:)
!
pm%farerot(il1:il2,:)=farepat(ioff+il1:ioff+il2,:)
pm%tsfsrot(il1:il2,:,:)=tsfspat(ioff+il1:ioff+il2,:,:)
#if defined (agcm_ctem)

      pm%rmatcrot  (il1:il2,:,:,:) = rmatcpat  (ioff+il1:ioff+il2,:,:,:)
      pm%rtctmrot  (il1:il2,:,:,:) = rtctmpat  (ioff+il1:ioff+il2,:,:,:)

      pm%cfcanrot  (il1:il2,:,:) = cfcanpat  (ioff+il1:ioff+il2,:,:)
      pm%zolncrot  (il1:il2,:,:) = zolncpat  (ioff+il1:ioff+il2,:,:)
      pm%ailcrot   (il1:il2,:,:) = ailcpat   (ioff+il1:ioff+il2,:,:)
      pm%cmascrot  (il1:il2,:,:) = cmascpat  (ioff+il1:ioff+il2,:,:)
      pm%calvcrot  (il1:il2,:,:) = calvcpat  (ioff+il1:ioff+il2,:,:)
      pm%calicrot  (il1:il2,:,:) = calicpat  (ioff+il1:ioff+il2,:,:)
      pm%paicrot   (il1:il2,:,:) = paicpat   (ioff+il1:ioff+il2,:,:)
      pm%slaicrot  (il1:il2,:,:) = slaicpat  (ioff+il1:ioff+il2,:,:)
      pm%fcancrot  (il1:il2,:,:) = fcancpat  (ioff+il1:ioff+il2,:,:)
      pm%todfcrot  (il1:il2,:,:) = todfcpat  (ioff+il1:ioff+il2,:,:)
      pm%ailcgrot  (il1:il2,:,:) = ailcgpat  (ioff+il1:ioff+il2,:,:)
      pm%slairot   (il1:il2,:,:) = slaipat   (ioff+il1:ioff+il2,:,:)

      pm%fsnowrtl  (il1:il2,:)     = fsnowptl  (ioff+il1:ioff+il2,:)
      pm%tcanortl  (il1:il2,:)     = tcanoptl  (ioff+il1:ioff+il2,:)
      pm%tcansrtl  (il1:il2,:)     = tcansptl  (ioff+il1:ioff+il2,:)
      pm%tartl     (il1:il2,:)     = taptl     (ioff+il1:ioff+il2,:)
      pm%cfluxcsrot(il1:il2,:)     = cfluxcspat(ioff+il1:ioff+il2,:)
      pm%cfluxcgrot(il1:il2,:)     = cfluxcgpat(ioff+il1:ioff+il2,:)
      pm%co2cg1rot (il1:il2,:,:)   = co2cg1pat (ioff+il1:ioff+il2,:,:)
      pm%co2cg2rot (il1:il2,:,:)   = co2cg2pat (ioff+il1:ioff+il2,:,:)
      pm%co2cs1rot (il1:il2,:,:)   = co2cs1pat (ioff+il1:ioff+il2,:,:)
      pm%co2cs2rot (il1:il2,:,:)   = co2cs2pat (ioff+il1:ioff+il2,:,:)
      pm%ancgrtl   (il1:il2,:,:)   = ancgptl   (ioff+il1:ioff+il2,:,:)
      pm%ancsrtl   (il1:il2,:,:)   = ancsptl   (ioff+il1:ioff+il2,:,:)
      pm%rmlcgrtl  (il1:il2,:,:)   = rmlcgptl  (ioff+il1:ioff+il2,:,:)
      pm%rmlcsrtl  (il1:il2,:,:)   = rmlcsptl  (ioff+il1:ioff+il2,:,:)

      pm%tbarrtl   (il1:il2,:,:)   = tbarptl   (ioff+il1:ioff+il2,:,:)
      pm%tbarcrtl  (il1:il2,:,:)   = tbarcptl  (ioff+il1:ioff+il2,:,:)
      pm%tbarcsrtl (il1:il2,:,:)   = tbarcsptl (ioff+il1:ioff+il2,:,:)
      pm%tbargrtl  (il1:il2,:,:)   = tbargptl  (ioff+il1:ioff+il2,:,:)
      pm%tbargsrtl (il1:il2,:,:)   = tbargsptl (ioff+il1:ioff+il2,:,:)
      pm%thliqcrtl (il1:il2,:,:)   = thliqcptl (ioff+il1:ioff+il2,:,:)
      pm%thliqgrtl (il1:il2,:,:)   = thliqgptl (ioff+il1:ioff+il2,:,:)
      pm%thicecrtl (il1:il2,:,:)   = thicecptl (ioff+il1:ioff+il2,:,:)
!
!     * invariant.
!
      pm%wetfrow   (il1:il2)       = wetfpak   (ioff+il1:ioff+il2)
      pm%wetsrow   (il1:il2)       = wetspak   (ioff+il1:ioff+il2)
      pm%lghtrow   (il1:il2)       = lghtpak   (ioff+il1:ioff+il2)
!
!     * time varying.
!
      pm%soilcrot  (il1:il2,:,:)   = soilcpat  (ioff+il1:ioff+il2,:,:)
      pm%litrcrot  (il1:il2,:,:)   = litrcpat  (ioff+il1:ioff+il2,:,:)
      pm%rootcrot  (il1:il2,:,:)   = rootcpat  (ioff+il1:ioff+il2,:,:)
      pm%stemcrot  (il1:il2,:,:)   = stemcpat  (ioff+il1:ioff+il2,:,:)
      pm%gleafcrot (il1:il2,:,:)   = gleafcpat (ioff+il1:ioff+il2,:,:)
      pm%bleafcrot (il1:il2,:,:)   = bleafcpat (ioff+il1:ioff+il2,:,:)
      pm%fallhrot  (il1:il2,:,:)   = fallhpat  (ioff+il1:ioff+il2,:,:)
      pm%posphrot  (il1:il2,:,:)   = posphpat  (ioff+il1:ioff+il2,:,:)
      pm%leafsrot  (il1:il2,:,:)   = leafspat  (ioff+il1:ioff+il2,:,:)
      pm%growtrot  (il1:il2,:,:)   = growtpat  (ioff+il1:ioff+il2,:,:)
      pm%lastrrot  (il1:il2,:,:)   = lastrpat  (ioff+il1:ioff+il2,:,:)
      pm%lastsrot  (il1:il2,:,:)   = lastspat  (ioff+il1:ioff+il2,:,:)
      pm%thisylrot (il1:il2,:,:)   = thisylpat (ioff+il1:ioff+il2,:,:)
      pm%stemhrot  (il1:il2,:,:)   = stemhpat  (ioff+il1:ioff+il2,:,:)
      pm%roothrot  (il1:il2,:,:)   = roothpat  (ioff+il1:ioff+il2,:,:)
      pm%tempcrot  (il1:il2,:,:)   = tempcpat  (ioff+il1:ioff+il2,:,:)
      pm%ailcbrot  (il1:il2,:,:)   = ailcbpat  (ioff+il1:ioff+il2,:,:)
      pm%bmasvrot  (il1:il2,:,:)   = bmasvpat  (ioff+il1:ioff+il2,:,:)
      pm%veghrot   (il1:il2,:,:)   = veghpat   (ioff+il1:ioff+il2,:,:)
      pm%rootdrot  (il1:il2,:,:)   = rootdpat  (ioff+il1:ioff+il2,:,:)
!
      pm%prefrot   (il1:il2,:,:)   = prefpat   (ioff+il1:ioff+il2,:,:)
      pm%newfrot   (il1:il2,:,:)   = newfpat   (ioff+il1:ioff+il2,:,:)
!
      pm%cvegrot   (il1:il2,:)     = cvegpat   (ioff+il1:ioff+il2,:)
      pm%cdebrot   (il1:il2,:)     = cdebpat   (ioff+il1:ioff+il2,:)
      pm%chumrot   (il1:il2,:)     = chumpat   (ioff+il1:ioff+il2,:)
      pm%fcolrot   (il1:il2,:)     = fcolpat   (ioff+il1:ioff+il2,:)
!
!     * ctem diagnostic output fields.
!     * NOTE THAT SAMPLED FIELDS DON'T HAVE TO BE
!     * unpacked since they are zeroed out in
!     * sfcproc2 prior to accumulation over tiles !
!
      pm%cfnprow(il1:il2) = cfnppak(ioff+il1:ioff+il2)
      pm%cfnerow(il1:il2) = cfnepak(ioff+il1:ioff+il2)
      pm%cfrvrow(il1:il2) = cfrvpak(ioff+il1:ioff+il2)
      pm%cfgprow(il1:il2) = cfgppak(ioff+il1:ioff+il2)
      pm%cfnbrow(il1:il2) = cfnbpak(ioff+il1:ioff+il2)
      pm%cffvrow(il1:il2) = cffvpak(ioff+il1:ioff+il2)
      pm%cffdrow(il1:il2) = cffdpak(ioff+il1:ioff+il2)
      pm%cflvrow(il1:il2) = cflvpak(ioff+il1:ioff+il2)
      pm%cfldrow(il1:il2) = cfldpak(ioff+il1:ioff+il2)
      pm%cflhrow(il1:il2) = cflhpak(ioff+il1:ioff+il2)
      pm%cbrnrow(il1:il2) = cbrnpak(ioff+il1:ioff+il2)
      pm%cfrhrow(il1:il2) = cfrhpak(ioff+il1:ioff+il2)
      pm%cfhtrow(il1:il2) = cfhtpak(ioff+il1:ioff+il2)
      pm%cflfrow(il1:il2) = cflfpak(ioff+il1:ioff+il2)
      pm%cfrdrow(il1:il2) = cfrdpak(ioff+il1:ioff+il2)
      pm%cfrgrow(il1:il2) = cfrgpak(ioff+il1:ioff+il2)
      pm%cfrmrow(il1:il2) = cfrmpak(ioff+il1:ioff+il2)
      pm%cfnlrow(il1:il2) = cfnlpak(ioff+il1:ioff+il2)
      pm%cfnsrow(il1:il2) = cfnspak(ioff+il1:ioff+il2)
      pm%cfnrrow(il1:il2) = cfnrpak(ioff+il1:ioff+il2)
      pm%ch4hrow(il1:il2) = ch4hpak(ioff+il1:ioff+il2)
      pm%ch4nrow(il1:il2) = ch4npak(ioff+il1:ioff+il2)
      pm%wfrarow(il1:il2) = wfrapak(ioff+il1:ioff+il2)
      pm%cw1drow(il1:il2) = cw1dpak(ioff+il1:ioff+il2)
      pm%cw2drow(il1:il2) = cw2dpak(ioff+il1:ioff+il2)
      pm%fcolrow(il1:il2) = fcolpak(ioff+il1:ioff+il2)

!
! instantaneous output (used for subdaily output)
!
      pm%cfgprol(il1:il2) = cfgppal(ioff+il1:ioff+il2)
      pm%cfrvrol(il1:il2) = cfrvpal(ioff+il1:ioff+il2)
      pm%cfrhrol(il1:il2) = cfrhpal(ioff+il1:ioff+il2)
      pm%cfrdrol(il1:il2) = cfrdpal(ioff+il1:ioff+il2)

#endif
#if defined explvol
!
!     * explosive volcano fields.
!
      pm%vtaurow(il1:il2) = vtaupak(ioff+il1:ioff+il2)
      pm%vtaurol(il1:il2) = vtaupal(ioff+il1:ioff+il2)
      pm%troprow(il1:il2) = troppak(ioff+il1:ioff+il2)
      pm%troprol(il1:il2) = troppal(ioff+il1:ioff+il2)

      do ib = 1, nbs
         do l = 1, levsa
	   do i = il1, il2
	      pm%sw_ext_sa_row(i,l,ib) = sw_ext_sa_pak(ioffz+il1z,l,ib)
	      pm%sw_ext_sa_rol(i,l,ib) = sw_ext_sa_pal(ioffz+il1z,l,ib)
	      pm%sw_ssa_sa_row(i,l,ib) = sw_ssa_sa_pak(ioffz+il1z,l,ib)
	      pm%sw_ssa_sa_rol(i,l,ib) = sw_ssa_sa_pal(ioffz+il1z,l,ib)
	      pm%sw_g_sa_row(i,l,ib)   = sw_g_sa_pak(ioffz+il1z,l,ib)
	      pm%sw_g_sa_rol(i,l,ib)   = sw_g_sa_pal(ioffz+il1z,l,ib)
            end do ! i
         end do ! l
      end do ! ib

      do ib = 1, nbl
         do l = 1, levsa
	    do i = il1, il2
	      pm%lw_ext_sa_row(i,l,ib) = lw_ext_sa_pak(ioffz+il1z,l,ib)
	      pm%lw_ext_sa_rol(i,l,ib) = lw_ext_sa_pal(ioffz+il1z,l,ib)
	      pm%lw_ssa_sa_row(i,l,ib) = lw_ssa_sa_pak(ioffz+il1z,l,ib)
	      pm%lw_ssa_sa_rol(i,l,ib) = lw_ssa_sa_pal(ioffz+il1z,l,ib)
	      pm%lw_g_sa_row(i,l,ib)   = lw_g_sa_pak(ioffz+il1z,l,ib)
	      pm%lw_g_sa_rol(i,l,ib)   = lw_g_sa_pal(ioffz+il1z,l,ib)
            end do ! i
         end do ! l
      end do ! ib

      do l = 1, levsa
	 do i = il1, il2
	    pm%w055_ext_sa_row(i,l) = w055_ext_sa_pak(ioffz+il1z,l)
	    pm%w055_ext_sa_rol(i,l) = w055_ext_sa_pal(ioffz+il1z,l)
	    pm%w110_ext_sa_row(i,l) = w110_ext_sa_pak(ioffz+il1z,l)
	    pm%w110_ext_sa_rol(i,l) = w110_ext_sa_pal(ioffz+il1z,l)
	    pm%pressure_sa_row(i,l) = pressure_sa_pak(ioffz+il1z,l)
	    pm%pressure_sa_rol(i,l) = pressure_sa_pal(ioffz+il1z,l)
         end do ! i
      end do ! l

      do i = il1, il2
         pm%w055_vtau_sa_row(i) = w055_vtau_sa_pak(ioff+i)
         pm%w055_vtau_sa_rol(i) = w055_vtau_sa_pal(ioff+i)
         pm%w110_vtau_sa_row(i) = w110_vtau_sa_pak(ioff+i)
         pm%w110_vtau_sa_rol(i) = w110_vtau_sa_pal(ioff+i)
      end do ! i

      do l = 1, ilev
         do i = il1, il2
            pm%w055_ext_gcm_sa_row(i,l) = w055_ext_gcm_sa_pak(ioff+i,l)
            pm%w055_ext_gcm_sa_rol(i,l) = w055_ext_gcm_sa_pal(ioff+i,l)
            pm%w110_ext_gcm_sa_row(i,l) = w110_ext_gcm_sa_pak(ioff+i,l)
            pm%w110_ext_gcm_sa_rol(i,l) = w110_ext_gcm_sa_pal(ioff+i,l)
         end do ! i
      end do ! l

#endif
!
!     * lakes fields.
!
do i=il1,il2
  pm%blakrow(i) = blakpak(ioff+i)
  pm%hlakrow(i) = hlakpak(ioff+i)
  pm%ldmxrow(i) = ldmxpak(ioff+i)
  pm%llakrow(i) = llakpak(ioff+i)
  pm%lrimrow(i) = lrimpak(ioff+i)
  pm%lrinrow(i) = lrinpak(ioff+i)
  pm%luimrow(i) = luimpak(ioff+i)
  pm%luinrow(i) = luinpak(ioff+i)
  pm%lzicrow(i) = lzicpak(ioff+i)
#if defined (cslm)
        pm%delurow(i) = delupak(ioff+i)
        pm%dtmprow(i) = dtmppak(ioff+i)
        pm%expwrow(i) = expwpak(ioff+i)
        pm%gredrow(i) = gredpak(ioff+i)
        pm%nlklrow(i) = nlklpak(ioff+i)
        pm%rhomrow(i) = rhompak(ioff+i)
        pm%t0lkrow(i) = t0lkpak(ioff+i)
        pm%tkelrow(i) = tkelpak(ioff+i)
        pm%flglrow(i) = flglpak(ioff+i)
        pm%fnlrow (i) = fnlpak (ioff+i)
        pm%fsglrow(i) = fsglpak(ioff+i)
        pm%hfclrow(i) = hfclpak(ioff+i)
        pm%hfllrow(i) = hfllpak(ioff+i)
        pm%hfslrow(i) = hfslpak(ioff+i)
        pm%hmflrow(i) = hmflpak(ioff+i)
        pm%pilrow (i) = pilpak (ioff+i)
        pm%qflrow (i) = qflpak (ioff+i)
!
        do l=1,nlklm
          pm%tlakrow(i,l) = tlakpak(ioff+i,l)
        end do
#endif
#if defined (flake)
        pm%lshprow(i) = lshppak(ioff+i)
        pm%ltavrow(i) = ltavpak(ioff+i)
        pm%lticrow(i) = lticpak(ioff+i)
        pm%ltmxrow(i) = ltmxpak(ioff+i)
        pm%ltsnrow(i) = ltsnpak(ioff+i)
        pm%ltwbrow(i) = ltwbpak(ioff+i)
        pm%lzsnrow(i) = lzsnpak(ioff+i)
#endif
end do
!
!     * emission fields.
!
do i=il1,il2
  pm%eostrow(i) = eostpak(ioff+i)
  pm%eostrol(i) = eostpal(ioff+i)
  !
  pm%escvrow(i) = escvpak(ioff+i)
  pm%ehcvrow(i) = ehcvpak(ioff+i)
  pm%esevrow(i) = esevpak(ioff+i)
  pm%ehevrow(i) = ehevpak(ioff+i)
end do
#if defined transient_aerosol_emissions
      do l=1,levwf
      do i=il1,il2
        pm%fbbcrow(i,l) = fbbcpak(ioff+i,l)
        pm%fbbcrol(i,l) = fbbcpal(ioff+i,l)
      end do
      end do
      do l=1,levair
      do i=il1,il2
        pm%fairrow(i,l) = fairpak(ioff+i,l)
        pm%fairrol(i,l) = fairpal(ioff+i,l)
      end do
      end do
#if defined emists
      do i=il1,il2
        pm%sairrow(i) = sairpak(ioff+i)
        pm%ssfcrow(i) = ssfcpak(ioff+i)
        pm%sbiorow(i) = sbiopak(ioff+i)
        pm%sshirow(i) = sshipak(ioff+i)
        pm%sstkrow(i) = sstkpak(ioff+i)
        pm%sfirrow(i) = sfirpak(ioff+i)
        pm%sairrol(i) = sairpal(ioff+i)
        pm%ssfcrol(i) = ssfcpal(ioff+i)
        pm%sbiorol(i) = sbiopal(ioff+i)
        pm%sshirol(i) = sshipal(ioff+i)
        pm%sstkrol(i) = sstkpal(ioff+i)
        pm%sfirrol(i) = sfirpal(ioff+i)
        pm%oairrow(i) = oairpak(ioff+i)
        pm%osfcrow(i) = osfcpak(ioff+i)
        pm%obiorow(i) = obiopak(ioff+i)
        pm%oshirow(i) = oshipak(ioff+i)
        pm%ostkrow(i) = ostkpak(ioff+i)
        pm%ofirrow(i) = ofirpak(ioff+i)
        pm%oairrol(i) = oairpal(ioff+i)
        pm%osfcrol(i) = osfcpal(ioff+i)
        pm%obiorol(i) = obiopal(ioff+i)
        pm%oshirol(i) = oshipal(ioff+i)
        pm%ostkrol(i) = ostkpal(ioff+i)
        pm%ofirrol(i) = ofirpal(ioff+i)
        pm%bairrow(i) = bairpak(ioff+i)
        pm%bsfcrow(i) = bsfcpak(ioff+i)
        pm%bbiorow(i) = bbiopak(ioff+i)
        pm%bshirow(i) = bshipak(ioff+i)
        pm%bstkrow(i) = bstkpak(ioff+i)
        pm%bfirrow(i) = bfirpak(ioff+i)
        pm%bairrol(i) = bairpal(ioff+i)
        pm%bsfcrol(i) = bsfcpal(ioff+i)
        pm%bbiorol(i) = bbiopal(ioff+i)
        pm%bshirol(i) = bshipal(ioff+i)
        pm%bstkrol(i) = bstkpal(ioff+i)
        pm%bfirrol(i) = bfirpal(ioff+i)
      end do
#endif
#endif
#if (defined(pla) && defined(pfrc))
      do i=il1,il2
        pm%bcdpfrow(i) = bcdpfpak(ioff+i)
        pm%bcdpfrol(i) = bcdpfpal(ioff+i)
      end do
      do l=1,ilev
      do i=il1,il2
        pm%amldfrow(i,l) = amldfpak(ioff+i,l)
        pm%amldfrol(i,l) = amldfpal(ioff+i,l)
        pm%reamfrow(i,l) = reamfpak(ioff+i,l)
        pm%reamfrol(i,l) = reamfpal(ioff+i,l)
        pm%veamfrow(i,l) = veamfpak(ioff+i,l)
        pm%veamfrol(i,l) = veamfpal(ioff+i,l)
        pm%fr1frow (i,l) = fr1fpak (ioff+i,l)
        pm%fr1frol (i,l) = fr1fpal (ioff+i,l)
        pm%fr2frow (i,l) = fr2fpak (ioff+i,l)
        pm%fr2frol (i,l) = fr2fpal (ioff+i,l)
        pm%ssldfrow(i,l) = ssldfpak(ioff+i,l)
        pm%ssldfrol(i,l) = ssldfpal(ioff+i,l)
        pm%ressfrow(i,l) = ressfpak(ioff+i,l)
        pm%ressfrol(i,l) = ressfpal(ioff+i,l)
        pm%vessfrow(i,l) = vessfpak(ioff+i,l)
        pm%vessfrol(i,l) = vessfpal(ioff+i,l)
        pm%dsldfrow(i,l) = dsldfpak(ioff+i,l)
        pm%dsldfrol(i,l) = dsldfpal(ioff+i,l)
        pm%redsfrow(i,l) = redsfpak(ioff+i,l)
        pm%redsfrol(i,l) = redsfpal(ioff+i,l)
        pm%vedsfrow(i,l) = vedsfpak(ioff+i,l)
        pm%vedsfrol(i,l) = vedsfpal(ioff+i,l)
        pm%bcldfrow(i,l) = bcldfpak(ioff+i,l)
        pm%bcldfrol(i,l) = bcldfpal(ioff+i,l)
        pm%rebcfrow(i,l) = rebcfpak(ioff+i,l)
        pm%rebcfrol(i,l) = rebcfpal(ioff+i,l)
        pm%vebcfrow(i,l) = vebcfpak(ioff+i,l)
        pm%vebcfrol(i,l) = vebcfpal(ioff+i,l)
        pm%ocldfrow(i,l) = ocldfpak(ioff+i,l)
        pm%ocldfrol(i,l) = ocldfpal(ioff+i,l)
        pm%reocfrow(i,l) = reocfpak(ioff+i,l)
        pm%reocfrol(i,l) = reocfpal(ioff+i,l)
        pm%veocfrow(i,l) = veocfpak(ioff+i,l)
        pm%veocfrol(i,l) = veocfpal(ioff+i,l)
        pm%zcdnfrow(i,l) = zcdnfpak(ioff+i,l)
        pm%zcdnfrol(i,l) = zcdnfpal(ioff+i,l)
        pm%bcicfrow(i,l) = bcicfpak(ioff+i,l)
        pm%bcicfrol(i,l) = bcicfpal(ioff+i,l)
      end do
      end do
#endif
!
!     * tracer arrays.
!
do n=1,ntrac
  do i=il1,il2
    pm%xfsrow (i,n) = xfspak (ioff+i,n)
    pm%xsfxrol(i,n) = xsfxpal(ioff+i,n)
    pm%xsfxrow(i,n) = xsfxpak(ioff+i,n)
    pm%xsrfrow(i,n) = xsrfpak(ioff+i,n)
    pm%xsrfrol(i,n) = xsrfpal(ioff+i,n)
    pm%xtviros(i,n) = xtvipas(ioff+i,n)
    pm%xtvirow(i,n) = xtvipak(ioff+i,n)
    pm%xtvirom(i,n) = xtvipam(ioff+i,n)
    pm%xtpfrom(i,n) = xtpfpam(ioff+i,n)
    pm%xtphrom(i,n) = xtphpam(ioff+i,n)
    pm%xtptrom(i,n) = xtptpam(ioff+i,n)
  end do
  do l=1,ilev
    do i=il1,il2
      pm%xwf0rol(i,l,n) = xwf0pal(ioff+i,l,n)
      pm%xwfmrol(i,l,n) = xwfmpal(ioff+i,l,n)
    end do
  end do
end do
!
do l=1,levox
  do i=il1,il2
    pm%h2o2rol(i,l) = h2o2pal(ioff+i,l)
    pm%h2o2row(i,l) = h2o2pak(ioff+i,l)
    pm%hno3rol(i,l) = hno3pal(ioff+i,l)
    pm%hno3row(i,l) = hno3pak(ioff+i,l)
    pm%nh3rol (i,l) = nh3pal (ioff+i,l)
    pm%nh3row (i,l) = nh3pak (ioff+i,l)
    pm%nh4rol (i,l) = nh4pal (ioff+i,l)
    pm%nh4row (i,l) = nh4pak (ioff+i,l)
    pm%no3rol (i,l) = no3pal (ioff+i,l)
    pm%no3row (i,l) = no3pak (ioff+i,l)
    pm%o3rol  (i,l) = o3pal  (ioff+i,l)
    pm%o3row  (i,l) = o3pak  (ioff+i,l)
    pm%ohrol  (i,l) = ohpal  (ioff+i,l)
    pm%ohrow  (i,l) = ohpak  (ioff+i,l)
  end do
end do

do l=1,ilev
  do i=il1,il2
    pm%tbndrol(i,l) = tbndpal(ioff+i,l)
    pm%tbndrow(i,l) = tbndpak(ioff+i,l)
    pm%ea55rol(i,l) = ea55pal(ioff+i,l)
    pm%ea55row(i,l) = ea55pak(ioff+i,l)
    pm%rkmrow (i,l) = rkmpak (ioff+i,l)
    pm%rkhrow (i,l) = rkhpak (ioff+i,l)
    pm%rkqrow (i,l) = rkqpak (ioff+i,l)
  end do
end do
!
do l = 1, 4
  do i=il1,il2
    pm%iseedrow(i,l) = iseedpak(ioff+i,l)
  end do ! i
end do ! l
!
do i=il1,il2
  pm%spotrow(i) = spotpak(ioff+i)
  pm%st01row(i) = st01pak(ioff+i)
  pm%st02row(i) = st02pak(ioff+i)
  pm%st03row(i) = st03pak(ioff+i)
  pm%st04row(i) = st04pak(ioff+i)
  pm%st06row(i) = st06pak(ioff+i)
  pm%st13row(i) = st13pak(ioff+i)
  pm%st14row(i) = st14pak(ioff+i)
  pm%st15row(i) = st15pak(ioff+i)
  pm%st16row(i) = st16pak(ioff+i)
  pm%st17row(i) = st17pak(ioff+i)
  pm%suz0row(i) = suz0pak(ioff+i)
  pm%suz0rol(i) = suz0pal(ioff+i)
  pm%pdsfrow(i) = pdsfpak(ioff+i)
  pm%pdsfrol(i) = pdsfpal(ioff+i)
end do
!
!     * conditional arrays.
!
#if defined rad_flux_profs
      do l = 1, ilev+2
         do i = il1, il2
            pm%fsaurow(i,l) = fsaupak(ioff+i,l)
            pm%fsadrow(i,l) = fsadpak(ioff+i,l)
            pm%flaurow(i,l) = flaupak(ioff+i,l)
            pm%fladrow(i,l) = fladpak(ioff+i,l)
            pm%fscurow(i,l) = fscupak(ioff+i,l)
            pm%fscdrow(i,l) = fscdpak(ioff+i,l)
            pm%flcurow(i,l) = flcupak(ioff+i,l)
            pm%flcdrow(i,l) = flcdpak(ioff+i,l)
         end do ! i
      end do ! l
#endif
do l = 1, ilev+2
  do i = il1, il2
    pm%fsaurol(i,l) = fsaupal(ioff+i,l)
    pm%fsadrol(i,l) = fsadpal(ioff+i,l)
    pm%flaurol(i,l) = flaupal(ioff+i,l)
    pm%fladrol(i,l) = fladpal(ioff+i,l)
    pm%fscurol(i,l) = fscupal(ioff+i,l)
    pm%fscdrol(i,l) = fscdpal(ioff+i,l)
    pm%flcurol(i,l) = flcupal(ioff+i,l)
    pm%flcdrol(i,l) = flcdpal(ioff+i,l)
  end do ! i
end do ! l

#if defined radforce

      !--- upward and downward all-sky and clear-sky fluxes
      pm%fsaurow_r(il1:il2,1:ilev+2,1:nrfp) = &
           fsaupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%fsadrow_r(il1:il2,1:ilev+2,1:nrfp) = &
           fsadpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%flaurow_r(il1:il2,1:ilev+2,1:nrfp) = &
           flaupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%fladrow_r(il1:il2,1:ilev+2,1:nrfp) = &
           fladpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%fscurow_r(il1:il2,1:ilev+2,1:nrfp) = &
           fscupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%fscdrow_r(il1:il2,1:ilev+2,1:nrfp) = &
           fscdpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%flcurow_r(il1:il2,1:ilev+2,1:nrfp) = &
           flcupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%flcdrow_r(il1:il2,1:ilev+2,1:nrfp) = &
           flcdpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)

      pm%fsaurol_r(il1:il2,1:ilev+2,1:nrfp) = &
           fsaupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%fsadrol_r(il1:il2,1:ilev+2,1:nrfp) = &
           fsadpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%flaurol_r(il1:il2,1:ilev+2,1:nrfp) = &
           flaupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%fladrol_r(il1:il2,1:ilev+2,1:nrfp) = &
           fladpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%fscurol_r(il1:il2,1:ilev+2,1:nrfp) = &
           fscupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%fscdrol_r(il1:il2,1:ilev+2,1:nrfp) = &
           fscdpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%flcurol_r(il1:il2,1:ilev+2,1:nrfp) = &
           flcupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      pm%flcdrol_r(il1:il2,1:ilev+2,1:nrfp) = &
           flcdpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)

      !--- temperature perturbation (t_* - t_o) for each perturbation
      pm%rdtrow_r (il1:il2,1:ilev,1:nrfp) = &
           rdtpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
      pm%rdtrol_r (il1:il2,1:ilev,1:nrfp) = &
           rdtpal_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
      pm%rdtrom_r (il1:il2,1:ilev,1:nrfp) = &
           rdtpam_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)

      !--- heating rates for each perturbation
      pm%hrsrow_r (il1:il2,1:ilev,1:nrfp) = &
           hrspak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
      pm%hrlrow_r (il1:il2,1:ilev,1:nrfp) = &
           hrlpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)

      pm%hrscrow_r (il1:il2,1:ilev,1:nrfp) = &
           hrscpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
      pm%hrlcrow_r (il1:il2,1:ilev,1:nrfp) = &
           hrlcpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)

      !--- surface fluxes from secondary radiation calls
      pm%csbrol_r(il1:il2,1:nrfp)  = csbpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%fsgrol_r(il1:il2,1:nrfp)  = fsgpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%fssrol_r(il1:il2,1:nrfp)  = fsspal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%fsscrol_r(il1:il2,1:nrfp) = fsscpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%clbrol_r(il1:il2,1:nrfp)  = clbpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%flgrol_r(il1:il2,1:nrfp)  = flgpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%fdlrol_r(il1:il2,1:nrfp)  = fdlpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%fdlcrol_r(il1:il2,1:nrfp) = fdlcpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%fsrrol_r(il1:il2,1:nrfp)  = fsrpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%fsrcrol_r(il1:il2,1:nrfp) = fsrcpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%fsorol_r(il1:il2,1:nrfp)  = fsopal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%olrrol_r(il1:il2,1:nrfp)  = olrpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%olrcrol_r(il1:il2,1:nrfp) = olrcpal_r(ioff+il1:ioff+il2,1:nrfp)
      pm%fslorol_r(il1:il2,1:nrfp) = fslopal_r(ioff+il1:ioff+il2,1:nrfp)

      do m = 1, im
       pm%csbrot_r(il1:il2,m,1:nrfp) = csbpat_r(ioff+il1:ioff+il2,m,1:nrfp)
       pm%clbrot_r(il1:il2,m,1:nrfp) = clbpat_r(ioff+il1:ioff+il2,m,1:nrfp)
       pm%fsgrot_r(il1:il2,m,1:nrfp) = fsgpat_r(ioff+il1:ioff+il2,m,1:nrfp)
       pm%flgrot_r(il1:il2,m,1:nrfp) = flgpat_r(ioff+il1:ioff+il2,m,1:nrfp)
      end do ! m

      !--- vertical level index of tropopause height
      pm%kthrol(il1:il2) = kthpal(ioff+il1:ioff+il2)
#endif
#if defined qconsav
      do i=il1,il2
          pm%qaddrow(i,1) = qaddpak(ioff+i,1)
          pm%qaddrow(i,2) = qaddpak(ioff+i,2)
          pm%qtphrow(i,1) = qtphpak(ioff+i,1)
          pm%qtphrow(i,2) = qtphpak(ioff+i,2)
      end do
#endif
!
do l=1,ilev
  do i=il1,il2
#if defined tprhs
          pm%ttprow (i,l) = ttppak (ioff+i,l)
#endif
#if defined qprhs
          pm%qtprow (i,l) = qtppak (ioff+i,l)
#endif
#if defined uprhs
          pm%utprow (i,l) = utppak (ioff+i,l)
#endif
#if defined vrphs
          pm%vtprow (i,l) = vtppak (ioff+i,l)
#endif
#if defined qconsav
          pm%qtpfrow(i,l) = qtpfpak(ioff+i,l)
#endif
#if defined tprhsc
          pm%ttpcrow(i,l) = ttpcpak(ioff+i,l)
          pm%ttpkrow(i,l) = ttpkpak(ioff+i,l)
          pm%ttpmrow(i,l) = ttpmpak(ioff+i,l)
          pm%ttpnrow(i,l) = ttpnpak(ioff+i,l)
          pm%ttpprow(i,l) = ttpppak(ioff+i,l)
          pm%ttpvrow(i,l) = ttpvpak(ioff+i,l)
#endif
#if (defined (tprhsc) || defined (radforce))
          pm%ttplrow(i,l) = ttplpak(ioff+i,l)
          pm%ttpsrow(i,l) = ttpspak(ioff+i,l)
          pm%ttscrow(i,l) = ttscpak(ioff+i,l)
          pm%ttlcrow(i,l) = ttlcpak(ioff+i,l)
#endif
#if defined qprhsc
          pm%qtpcrow(i,l) = qtpcpak(ioff+i,l)
          pm%qtpmrow(i,l) = qtpmpak(ioff+i,l)
          pm%qtpprow(i,l) = qtpppak(ioff+i,l)
          pm%qtpvrow(i,l) = qtpvpak(ioff+i,l)
#endif
#if defined uprhsc
          pm%utpcrow(i,l) = utpcpak(ioff+i,l)
          pm%utpgrow(i,l) = utpgpak(ioff+i,l)
          pm%utpnrow(i,l) = utpnpak(ioff+i,l)
          pm%utpsrow(i,l) = utpspak(ioff+i,l)
          pm%utpvrow(i,l) = utpvpak(ioff+i,l)
#endif
#if defined vrphsc
          pm%vtpcrow(i,l) = vtpcpak(ioff+i,l)
          pm%vtpgrow(i,l) = vtpgpak(ioff+i,l)
          pm%vtpnrow(i,l) = vtpnpak(ioff+i,l)
          pm%vtpsrow(i,l) = vtpspak(ioff+i,l)
          pm%vtpvrow(i,l) = vtpvpak(ioff+i,l)
#endif
  end do
end do
!
do n=1,ntrac
#if defined xconsav
        do i=il1,il2
            pm%xaddrow(i,1,n) = xaddpak(ioff+i,1,n)
            pm%xaddrow(i,2,n) = xaddpak(ioff+i,2,n)
            pm%xtphrow(i,1,n) = xtphpak(ioff+i,1,n)
            pm%xtphrow(i,2,n) = xtphpak(ioff+i,2,n)
        end do
#endif
  do l=1,ilev
    do i=il1,il2
#if defined xprhs
            pm%xtprow (i,l,n) = xtppak (ioff+i,l,n)
#endif
#if defined xconsav
            pm%xtpfrow(i,l,n) = xtpfpak(ioff+i,l,n)
#endif
#if defined xprhsc
            pm%xtpcrow(i,l,n) = xtpcpak(ioff+i,l,n)
            pm%xtpmrow(i,l,n) = xtpmpak(ioff+i,l,n)
            pm%xtpprow(i,l,n) = xtpppak(ioff+i,l,n)
            pm%xtpvrow(i,l,n) = xtpvpak(ioff+i,l,n)
#endif
#if defined x01
            pm%x01row (i,l,n) = x01pak (ioff+i,l,n)
#endif
#if defined x02
            pm%x02row (i,l,n) = x02pak (ioff+i,l,n)
#endif
#if defined x03
            pm%x03row (i,l,n) = x03pak (ioff+i,l,n)
#endif
#if defined x04
            pm%x04row (i,l,n) = x04pak (ioff+i,l,n)
#endif
#if defined x05
            pm%x05row (i,l,n) = x05pak (ioff+i,l,n)
#endif
#if defined x06
            pm%x06row (i,l,n) = x06pak (ioff+i,l,n)
#endif
#if defined x07
            pm%x07row (i,l,n) = x07pak (ioff+i,l,n)
#endif
#if defined x08
            pm%x08row (i,l,n) = x08pak (ioff+i,l,n)
#endif
#if defined x09
            pm%x09row (i,l,n) = x09pak (ioff+i,l,n)
#endif
    end do
  end do
end do
#if defined xtraconv
      do i=il1,il2
        pm%bcdrow (i) = bcdpak (ioff+i)
        pm%bcsrow (i) = bcspak (ioff+i)
        pm%caperow(i) = capepak(ioff+i)
        pm%cdcbrow(i) = cdcbpak(ioff+i)
        pm%cinhrow(i) = cinhpak(ioff+i)
        pm%cscbrow(i) = cscbpak(ioff+i)
        pm%tcdrow (i) = tcdpak (ioff+i)
        pm%tcsrow (i) = tcspak (ioff+i)
      end do
!
      do l=1,ilev
      do i=il1,il2
          pm%dmcrow (i,l) = dmcpak (ioff+i,l)
          pm%smcrow (i,l) = smcpak (ioff+i,l)
          pm%dmcdrow(i,l) = dmcdpak(ioff+i,l)
          pm%dmcurow(i,l) = dmcupak(ioff+i,l)
      end do
      end do
#endif
#if defined xtrachem
      do i=il1,il2
        pm%dd4row (i) = dd4pak (ioff+i)
        pm%dox4row(i) = dox4pak(ioff+i)
        pm%doxdrow(i) = doxdpak(ioff+i)
        pm%esdrow (i) = esdpak (ioff+i)
        pm%esfsrow(i) = esfspak(ioff+i)
        pm%eaisrow(i) = eaispak(ioff+i)
        pm%estsrow(i) = estspak(ioff+i)
        pm%efisrow(i) = efispak(ioff+i)
        pm%esfbrow(i) = esfbpak(ioff+i)
        pm%eaibrow(i) = eaibpak(ioff+i)
        pm%estbrow(i) = estbpak(ioff+i)
        pm%efibrow(i) = efibpak(ioff+i)
        pm%esforow(i) = esfopak(ioff+i)
        pm%eaiorow(i) = eaiopak(ioff+i)
        pm%estorow(i) = estopak(ioff+i)
        pm%efiorow(i) = efiopak(ioff+i)
        pm%edslrow(i) = edslpak(ioff+i)
        pm%edsorow(i) = edsopak(ioff+i)
        pm%esvcrow(i) = esvcpak(ioff+i)
        pm%esverow(i) = esvepak(ioff+i)
        pm%noxdrow(i) = noxdpak(ioff+i)
        pm%wdd4row(i) = wdd4pak(ioff+i)
        pm%wdl4row(i) = wdl4pak(ioff+i)
        pm%wds4row(i) = wds4pak(ioff+i)
      end do
#ifndef pla
      do i=il1,il2
        pm%dddrow (i) = dddpak (ioff+i)
        pm%ddbrow (i) = ddbpak (ioff+i)
        pm%ddorow (i) = ddopak (ioff+i)
        pm%ddsrow (i) = ddspak (ioff+i)
        pm%wdldrow(i) = wdldpak(ioff+i)
        pm%wdlbrow(i) = wdlbpak(ioff+i)
        pm%wdlorow(i) = wdlopak(ioff+i)
        pm%wdlsrow(i) = wdlspak(ioff+i)
        pm%wdddrow(i) = wdddpak(ioff+i)
        pm%wddbrow(i) = wddbpak(ioff+i)
        pm%wddorow(i) = wddopak(ioff+i)
        pm%wddsrow(i) = wddspak(ioff+i)
        pm%wdsdrow(i) = wdsdpak(ioff+i)
        pm%wdsbrow(i) = wdsbpak(ioff+i)
        pm%wdsorow(i) = wdsopak(ioff+i)
        pm%wdssrow(i) = wdsspak(ioff+i)
        pm%dd6row (i) = dd6pak (ioff+i)
        pm%sdhprow(i) = sdhppak(ioff+i)
        pm%sdo3row(i) = sdo3pak(ioff+i)
        pm%slhprow(i) = slhppak(ioff+i)
        pm%slo3row(i) = slo3pak(ioff+i)
        pm%sshprow(i) = sshppak(ioff+i)
        pm%sso3row(i) = sso3pak(ioff+i)
        pm%wdd6row(i) = wdd6pak(ioff+i)
        pm%wdl6row(i) = wdl6pak(ioff+i)
        pm%wds6row(i) = wds6pak(ioff+i)
      end do
!
      do l=1,ilev
        do i=il1,il2
           pm%phdrow (i,l) = phdpak (ioff+i,l)
           pm%phlrow (i,l) = phlpak (ioff+i,l)
           pm%phsrow (i,l) = phspak (ioff+i,l)
        end do
      end do
#endif
#endif
#if defined (xtradust)
      do i=il1,il2
        pm%duwdrow(i) = duwdpak(ioff+i)
        pm%dustrow(i) = dustpak(ioff+i)
        pm%duthrow(i) = duthpak(ioff+i)
        pm%usmkrow(i) = usmkpak(ioff+i)
        pm%fallrow(i) = fallpak(ioff+i)
        pm%fa10row(i) = fa10pak(ioff+i)
         pm%fa2row(i) =  fa2pak(ioff+i)
         pm%fa1row(i) =  fa1pak(ioff+i)
        pm%gustrow(i) = gustpak(ioff+i)
        pm%zspdrow(i) = zspdpak(ioff+i)
        pm%vgfrrow(i) = vgfrpak(ioff+i)
        pm%smfrrow(i) = smfrpak(ioff+i)
      end do
#endif
#if (defined(pla) && defined(pam))
      do l=1,ilev
      do i=il1,il2
        pm%ssldrow(i,l)   = ssldpak(ioff+i,l)
        pm%ressrow(i,l)   = resspak(ioff+i,l)
        pm%vessrow(i,l)   = vesspak(ioff+i,l)
        pm%dsldrow(i,l)   = dsldpak(ioff+i,l)
        pm%redsrow(i,l)   = redspak(ioff+i,l)
        pm%vedsrow(i,l)   = vedspak(ioff+i,l)
        pm%bcldrow(i,l)   = bcldpak(ioff+i,l)
        pm%rebcrow(i,l)   = rebcpak(ioff+i,l)
        pm%vebcrow(i,l)   = vebcpak(ioff+i,l)
        pm%ocldrow(i,l)   = ocldpak(ioff+i,l)
        pm%reocrow(i,l)   = reocpak(ioff+i,l)
        pm%veocrow(i,l)   = veocpak(ioff+i,l)
        pm%amldrow(i,l)   = amldpak(ioff+i,l)
        pm%reamrow(i,l)   = reampak(ioff+i,l)
        pm%veamrow(i,l)   = veampak(ioff+i,l)
        pm%fr1row (i,l)   = fr1pak (ioff+i,l)
        pm%fr2row (i,l)   = fr2pak (ioff+i,l)
        pm%zcdnrow(i,l)   = zcdnpak(ioff+i,l)
        pm%bcicrow(i,l)   = bcicpak(ioff+i,l)
        pm%oednrow(i,l,:) = oednpak(ioff+i,l,:)
        pm%oercrow(i,l,:) = oercpak(ioff+i,l,:)
        pm%oidnrow(i,l)   = oidnpak(ioff+i,l)
        pm%oircrow(i,l)   = oircpak(ioff+i,l)
        pm%svvbrow(i,l)   = svvbpak(ioff+i,l)
        pm%psvvrow(i,l)   = psvvpak(ioff+i,l)
        pm%svmbrow(i,l,:) = svmbpak(ioff+i,l,:)
        pm%svcbrow(i,l,:) = svcbpak(ioff+i,l,:)
        pm%pnvbrow(i,l,:)  =pnvbpak(ioff+i,l,:)
        pm%pnmbrow(i,l,:,:)=pnmbpak(ioff+i,l,:,:)
        pm%pncbrow(i,l,:,:)=pncbpak(ioff+i,l,:,:)
        pm%psvbrow(i,l,:,:)  =psvbpak(ioff+i,l,:,:)
        pm%psmbrow(i,l,:,:,:)=psmbpak(ioff+i,l,:,:,:)
        pm%pscbrow(i,l,:,:,:)=pscbpak(ioff+i,l,:,:,:)
        pm%qnvbrow(i,l,:)  =qnvbpak(ioff+i,l,:)
        pm%qnmbrow(i,l,:,:)=qnmbpak(ioff+i,l,:,:)
        pm%qncbrow(i,l,:,:)=qncbpak(ioff+i,l,:,:)
        pm%qsvbrow(i,l,:,:)  =qsvbpak(ioff+i,l,:,:)
        pm%qsmbrow(i,l,:,:,:)=qsmbpak(ioff+i,l,:,:,:)
        pm%qscbrow(i,l,:,:,:)=qscbpak(ioff+i,l,:,:,:)
        pm%qgvbrow(i,l)   = qgvbpak(ioff+i,l)
        pm%qgmbrow(i,l,:) = qgmbpak(ioff+i,l,:)
        pm%qgcbrow(i,l,:) = qgcbpak(ioff+i,l,:)
        pm%qdvbrow(i,l)   = qdvbpak(ioff+i,l)
        pm%qdmbrow(i,l,:) = qdmbpak(ioff+i,l,:)
        pm%qdcbrow(i,l,:) = qdcbpak(ioff+i,l,:)
        pm%onvbrow(i,l,:)  =onvbpak(ioff+i,l,:)
        pm%onmbrow(i,l,:,:)=onmbpak(ioff+i,l,:,:)
        pm%oncbrow(i,l,:,:)=oncbpak(ioff+i,l,:,:)
        pm%osvbrow(i,l,:,:)  =osvbpak(ioff+i,l,:,:)
        pm%osmbrow(i,l,:,:,:)=osmbpak(ioff+i,l,:,:,:)
        pm%oscbrow(i,l,:,:,:)=oscbpak(ioff+i,l,:,:,:)
        pm%ogvbrow(i,l)   = ogvbpak(ioff+i,l)
        pm%ogmbrow(i,l,:) = ogmbpak(ioff+i,l,:)
        pm%ogcbrow(i,l,:) = ogcbpak(ioff+i,l,:)
        pm%devbrow(i,l,:) = devbpak(ioff+i,l,:)
        pm%pdevrow(i,l,:) = pdevpak(ioff+i,l,:)
        pm%dembrow(i,l,:,:)=dembpak(ioff+i,l,:,:)
        pm%decbrow(i,l,:,:)=decbpak(ioff+i,l,:,:)
        pm%divbrow(i,l)   = divbpak(ioff+i,l)
        pm%pdivrow(i,l)   = pdivpak(ioff+i,l)
        pm%dimbrow(i,l,:) = dimbpak(ioff+i,l,:)
        pm%dicbrow(i,l,:) = dicbpak(ioff+i,l,:)
        pm%revbrow(i,l,:) = revbpak(ioff+i,l,:)
        pm%prevrow(i,l,:) = prevpak(ioff+i,l,:)
        pm%rembrow(i,l,:,:)=rembpak(ioff+i,l,:,:)
        pm%recbrow(i,l,:,:)=recbpak(ioff+i,l,:,:)
        pm%rivbrow(i,l)   = rivbpak(ioff+i,l)
        pm%privrow(i,l)   = privpak(ioff+i,l)
        pm%rimbrow(i,l,:) = rimbpak(ioff+i,l,:)
        pm%ricbrow(i,l,:) = ricbpak(ioff+i,l,:)
        pm%sulirow(i,l)   = sulipak(ioff+i,l)
        pm%rsuirow(i,l)   = rsuipak(ioff+i,l)
        pm%vsuirow(i,l)   = vsuipak(ioff+i,l)
        pm%f1surow(i,l)   = f1supak(ioff+i,l)
        pm%f2surow(i,l)   = f2supak(ioff+i,l)
        pm%bclirow(i,l)   = bclipak(ioff+i,l)
        pm%rbcirow(i,l)   = rbcipak(ioff+i,l)
        pm%vbcirow(i,l)   = vbcipak(ioff+i,l)
        pm%f1bcrow(i,l)   = f1bcpak(ioff+i,l)
        pm%f2bcrow(i,l)   = f2bcpak(ioff+i,l)
        pm%oclirow(i,l)   = oclipak(ioff+i,l)
        pm%rocirow(i,l)   = rocipak(ioff+i,l)
        pm%vocirow(i,l)   = vocipak(ioff+i,l)
        pm%f1ocrow(i,l)   = f1ocpak(ioff+i,l)
        pm%f2ocrow(i,l)   = f2ocpak(ioff+i,l)
      end do
      end do
#if defined (xtrapla1)
      do l=1,ilev
      do i=il1,il2
        pm%sncnrow(i,l) = sncnpak(ioff+i,l)
        pm%ssunrow(i,l) = ssunpak(ioff+i,l)
        pm%scndrow(i,l) = scndpak(ioff+i,l)
        pm%sgsprow(i,l) = sgsppak(ioff+i,l)
        pm%ccnrow (i,l) = ccnpak (ioff+i,l)
        pm%cc02row(i,l) = cc02pak(ioff+i,l)
        pm%cc04row(i,l) = cc04pak(ioff+i,l)
        pm%cc08row(i,l) = cc08pak(ioff+i,l)
        pm%cc16row(i,l) = cc16pak(ioff+i,l)
        pm%ccnerow(i,l) = ccnepak(ioff+i,l)
        pm%acasrow(i,l) = acaspak(ioff+i,l)
        pm%acoarow(i,l) = acoapak(ioff+i,l)
        pm%acbcrow(i,l) = acbcpak(ioff+i,l)
        pm%acssrow(i,l) = acsspak(ioff+i,l)
        pm%acmdrow(i,l) = acmdpak(ioff+i,l)
        pm%ntrow  (i,l) = ntpak(ioff+i,l)
        pm%n20row (i,l) = n20pak(ioff+i,l)
        pm%n50row (i,l) = n50pak(ioff+i,l)
        pm%n100row(i,l) = n100pak(ioff+i,l)
        pm%n200row(i,l) = n200pak(ioff+i,l)
        pm%wtrow  (i,l) = wtpak(ioff+i,l)
        pm%w20row (i,l) = w20pak(ioff+i,l)
        pm%w50row (i,l) = w50pak(ioff+i,l)
        pm%w100row(i,l) = w100pak(ioff+i,l)
        pm%w200row(i,l) = w200pak(ioff+i,l)
        pm%rcrirow(i,l) = rcripak(ioff+i,l)
        pm%supsrow(i,l) = supspak(ioff+i,l)
        pm%henrrow(i,l) = henrpak(ioff+i,l)
        pm%o3frrow(i,l) = o3frpak(ioff+i,l)
        pm%h2o2frrow(i,l) = h2o2frpak(ioff+i,l)
        pm%wparrow(i,l) = wparpak(ioff+i,l)
        pm%pm25row(i,l) = pm25pak(ioff+i,l)
        pm%pm10row(i,l) = pm10pak(ioff+i,l)
        pm%dm25row(i,l) = dm25pak(ioff+i,l)
        pm%dm10row(i,l) = dm10pak(ioff+i,l)
      end do
      end do
      do i=il1,il2
        pm%vncnrow(i) = vncnpak(ioff+i)
        pm%vasnrow(i) = vasnpak(ioff+i)
        pm%vscdrow(i) = vscdpak(ioff+i)
        pm%vgsprow(i) = vgsppak(ioff+i)
        pm%voaerow(i) = voaepak(ioff+i)
        pm%vbcerow(i) = vbcepak(ioff+i)
        pm%vaserow(i) = vasepak(ioff+i)
        pm%vmderow(i) = vmdepak(ioff+i)
        pm%vsserow(i) = vssepak(ioff+i)
        pm%voawrow(i) = voawpak(ioff+i)
        pm%vbcwrow(i) = vbcwpak(ioff+i)
        pm%vaswrow(i) = vaswpak(ioff+i)
        pm%vmdwrow(i) = vmdwpak(ioff+i)
        pm%vsswrow(i) = vsswpak(ioff+i)
        pm%voadrow(i) = voadpak(ioff+i)
        pm%vbcdrow(i) = vbcdpak(ioff+i)
        pm%vasdrow(i) = vasdpak(ioff+i)
        pm%vmddrow(i) = vmddpak(ioff+i)
        pm%vssdrow(i) = vssdpak(ioff+i)
        pm%voagrow(i) = voagpak(ioff+i)
        pm%vbcgrow(i) = vbcgpak(ioff+i)
        pm%vasgrow(i) = vasgpak(ioff+i)
        pm%vmdgrow(i) = vmdgpak(ioff+i)
        pm%vssgrow(i) = vssgpak(ioff+i)
        pm%voacrow(i) = voacpak(ioff+i)
        pm%vbccrow(i) = vbccpak(ioff+i)
        pm%vascrow(i) = vascpak(ioff+i)
        pm%vmdcrow(i) = vmdcpak(ioff+i)
        pm%vsscrow(i) = vsscpak(ioff+i)
        pm%vasirow(i) = vasipak(ioff+i)
        pm%vas1row(i) = vas1pak(ioff+i)
        pm%vas2row(i) = vas2pak(ioff+i)
        pm%vas3row(i) = vas3pak(ioff+i)
        pm%vccnrow(i) = vccnpak(ioff+i)
        pm%vcnerow(i) = vcnepak(ioff+i)
      end do
#endif
#if defined (xtrapla2)
      do l=1,ilev
      do i=il1,il2
        pm%cornrow(i,l) = cornpak(ioff+i,l)
        pm%cormrow(i,l) = cormpak(ioff+i,l)
        pm%rsn1row(i,l) = rsn1pak(ioff+i,l)
        pm%rsm1row(i,l) = rsm1pak(ioff+i,l)
        pm%rsn2row(i,l) = rsn2pak(ioff+i,l)
        pm%rsm2row(i,l) = rsm2pak(ioff+i,l)
        pm%rsn3row(i,l) = rsn3pak(ioff+i,l)
        pm%rsm3row(i,l) = rsm3pak(ioff+i,l)
        do isf=1,isdnum
          pm%sdnurow(i,l,isf) = sdnupak(ioff+i,l,isf)
          pm%sdmarow(i,l,isf) = sdmapak(ioff+i,l,isf)
          pm%sdacrow(i,l,isf) = sdacpak(ioff+i,l,isf)
          pm%sdcorow(i,l,isf) = sdcopak(ioff+i,l,isf)
          pm%sssnrow(i,l,isf) = sssnpak(ioff+i,l,isf)
          pm%smdnrow(i,l,isf) = smdnpak(ioff+i,l,isf)
          pm%sianrow(i,l,isf) = sianpak(ioff+i,l,isf)
          pm%sssmrow(i,l,isf) = sssmpak(ioff+i,l,isf)
          pm%smdmrow(i,l,isf) = smdmpak(ioff+i,l,isf)
          pm%sewmrow(i,l,isf) = sewmpak(ioff+i,l,isf)
          pm%ssumrow(i,l,isf) = ssumpak(ioff+i,l,isf)
          pm%socmrow(i,l,isf) = socmpak(ioff+i,l,isf)
          pm%sbcmrow(i,l,isf) = sbcmpak(ioff+i,l,isf)
          pm%siwmrow(i,l,isf) = siwmpak(ioff+i,l,isf)
        end do
      end do
      end do
      do i=il1,il2
        do isf=1,isdiag
          pm%sdvlrow(i,isf) = sdvlpak(ioff+i,isf)
        end do
        pm%vrn1row(i) = vrn1pak(ioff+i)
        pm%vrm1row(i) = vrm1pak(ioff+i)
        pm%vrn2row(i) = vrn2pak(ioff+i)
        pm%vrm2row(i) = vrm2pak(ioff+i)
        pm%vrn3row(i) = vrn3pak(ioff+i)
        pm%vrm3row(i) = vrm3pak(ioff+i)
      end do
      do i=il1,il2
        pm%defarow(i) = defapak(ioff+i)
        pm%defcrow(i) = defcpak(ioff+i)
        do isf=1,isdust
          pm%dmacrow(i,isf) = dmacpak(ioff+i,isf)
          pm%dmcorow(i,isf) = dmcopak(ioff+i,isf)
          pm%dnacrow(i,isf) = dnacpak(ioff+i,isf)
          pm%dncorow(i,isf) = dncopak(ioff+i,isf)
        end do
        do isf=1,isdiag
          pm%defxrow(i,isf) = defxpak(ioff+i,isf)
          pm%defnrow(i,isf) = defnpak(ioff+i,isf)
        end do
      end do
      do i=il1,il2
        pm%tnssrow(i) = tnsspak(ioff+i)
        pm%tnmdrow(i) = tnmdpak(ioff+i)
        pm%tniarow(i) = tniapak(ioff+i)
        pm%tmssrow(i) = tmsspak(ioff+i)
        pm%tmmdrow(i) = tmmdpak(ioff+i)
        pm%tmocrow(i) = tmocpak(ioff+i)
        pm%tmbcrow(i) = tmbcpak(ioff+i)
        pm%tmsprow(i) = tmsppak(ioff+i)
        do n=1,isdnum
          pm%snssrow(i,n) = snsspak(ioff+i,n)
          pm%snmdrow(i,n) = snmdpak(ioff+i,n)
          pm%sniarow(i,n) = sniapak(ioff+i,n)
          pm%smssrow(i,n) = smsspak(ioff+i,n)
          pm%smmdrow(i,n) = smmdpak(ioff+i,n)
          pm%smocrow(i,n) = smocpak(ioff+i,n)
          pm%smbcrow(i,n) = smbcpak(ioff+i,n)
          pm%smsprow(i,n) = smsppak(ioff+i,n)
          pm%siwhrow(i,n) = siwhpak(ioff+i,n)
          pm%sewhrow(i,n) = sewhpak(ioff+i,n)
        end do
      end do
#endif
#endif
#if defined xtrals
      do l=1,ilev
      do i=il1,il2
        pm%aggrow (i,l) = aggpak (ioff+i,l)
        pm%autrow (i,l) = autpak (ioff+i,l)
        pm%cndrow (i,l) = cndpak (ioff+i,l)
        pm%deprow (i,l) = deppak (ioff+i,l)
        pm%evprow (i,l) = evppak (ioff+i,l)
        pm%frhrow (i,l) = frhpak (ioff+i,l)
        pm%frkrow (i,l) = frkpak (ioff+i,l)
        pm%frsrow (i,l) = frspak (ioff+i,l)
        pm%mltirow(i,l) = mltipak(ioff+i,l)
        pm%mltsrow(i,l) = mltspak(ioff+i,l)
        pm%raclrow(i,l) = raclpak(ioff+i,l)
        pm%rainrow(i,l) = rainpak(ioff+i,l)
        pm%sacirow(i,l) = sacipak(ioff+i,l)
        pm%saclrow(i,l) = saclpak(ioff+i,l)
        pm%snowrow(i,l) = snowpak(ioff+i,l)
        pm%subrow (i,l) = subpak (ioff+i,l)
        pm%sedirow(i,l) = sedipak(ioff+i,l)
        pm%rliqrow(i,l) = rliqpak(ioff+i,l)
        pm%ricerow(i,l) = ricepak(ioff+i,l)
        pm%cliqrow(i,l) = cliqpak(ioff+i,l)
        pm%cicerow(i,l) = cicepak(ioff+i,l)
        pm%rlncrow(i,l) = rlncpak(ioff+i,l)

        pm%rliqrol(i,l) = rliqpal(ioff+i,l)
        pm%ricerol(i,l) = ricepal(ioff+i,l)
        pm%cliqrol(i,l) = cliqpal(ioff+i,l)
        pm%cicerol(i,l) = cicepal(ioff+i,l)
        pm%rlncrol(i,l) = rlncpal(ioff+i,l)

      end do
      end do
!
      do i=il1,il2
        pm%vaggrow(i) = vaggpak(ioff+i)
        pm%vautrow(i) = vautpak(ioff+i)
        pm%vcndrow(i) = vcndpak(ioff+i)
        pm%vdeprow(i) = vdeppak(ioff+i)
        pm%vevprow(i) = vevppak(ioff+i)
        pm%vfrhrow(i) = vfrhpak(ioff+i)
        pm%vfrkrow(i) = vfrkpak(ioff+i)
        pm%vfrsrow(i) = vfrspak(ioff+i)
        pm%vmlirow(i) = vmlipak(ioff+i)
        pm%vmlsrow(i) = vmlspak(ioff+i)
        pm%vrclrow(i) = vrclpak(ioff+i)
        pm%vscirow(i) = vscipak(ioff+i)
        pm%vsclrow(i) = vsclpak(ioff+i)
        pm%vsubrow(i) = vsubpak(ioff+i)
        pm%vsedirow(i)  = vsedipak(ioff+i)
        pm%reliqrow(i)  = reliqpak(ioff+i)
        pm%reicerow(i)  = reicepak(ioff+i)
        pm%cldliqrow(i) = cldliqpak(ioff+i)
        pm%cldicerow(i) = cldicepak(ioff+i)
        pm%ctlncrow(i)  = ctlncpak(ioff+i)
        pm%cllncrow(i)  = cllncpak(ioff+i)

        pm%reliqrol(i)  = reliqpal(ioff+i)
        pm%reicerol(i)  = reicepal(ioff+i)
        pm%cldliqrol(i) = cldliqpal(ioff+i)
        pm%cldicerol(i) = cldicepal(ioff+i)
        pm%ctlncrol(i)  = ctlncpal(ioff+i)
        pm%cllncrol(i)  = cllncpal(ioff+i)
      end do
#endif
#if defined (aodpth)
       do i=il1,il2
!
        pm%exb1row(i) = exb1pak(ioff+i)
        pm%exb2row(i) = exb2pak(ioff+i)
        pm%exb3row(i) = exb3pak(ioff+i)
        pm%exb4row(i) = exb4pak(ioff+i)
        pm%exb5row(i) = exb5pak(ioff+i)
        pm%exbtrow(i) = exbtpak(ioff+i)
        pm%odb1row(i) = odb1pak(ioff+i)
        pm%odb2row(i) = odb2pak(ioff+i)
        pm%odb3row(i) = odb3pak(ioff+i)
        pm%odb4row(i) = odb4pak(ioff+i)
        pm%odb5row(i) = odb5pak(ioff+i)
        pm%odbtrow(i) = odbtpak(ioff+i)
        pm%odbvrow(i) = odbvpak(ioff+i)
        pm%ofb1row(i) = ofb1pak(ioff+i)
        pm%ofb2row(i) = ofb2pak(ioff+i)
        pm%ofb3row(i) = ofb3pak(ioff+i)
        pm%ofb4row(i) = ofb4pak(ioff+i)
        pm%ofb5row(i) = ofb5pak(ioff+i)
        pm%ofbtrow(i) = ofbtpak(ioff+i)
        pm%abb1row(i) = abb1pak(ioff+i)
        pm%abb2row(i) = abb2pak(ioff+i)
        pm%abb3row(i) = abb3pak(ioff+i)
        pm%abb4row(i) = abb4pak(ioff+i)
        pm%abb5row(i) = abb5pak(ioff+i)
        pm%abbtrow(i) = abbtpak(ioff+i)
!
        pm%exb1rol(i) = exb1pal(ioff+i)
        pm%exb2rol(i) = exb2pal(ioff+i)
        pm%exb3rol(i) = exb3pal(ioff+i)
        pm%exb4rol(i) = exb4pal(ioff+i)
        pm%exb5rol(i) = exb5pal(ioff+i)
        pm%exbtrol(i) = exbtpal(ioff+i)
        pm%odb1rol(i) = odb1pal(ioff+i)
        pm%odb2rol(i) = odb2pal(ioff+i)
        pm%odb3rol(i) = odb3pal(ioff+i)
        pm%odb4rol(i) = odb4pal(ioff+i)
        pm%odb5rol(i) = odb5pal(ioff+i)
        pm%odbtrol(i) = odbtpal(ioff+i)
        pm%odbvrol(i) = odbvpal(ioff+i)
        pm%ofb1rol(i) = ofb1pal(ioff+i)
        pm%ofb2rol(i) = ofb2pal(ioff+i)
        pm%ofb3rol(i) = ofb3pal(ioff+i)
        pm%ofb4rol(i) = ofb4pal(ioff+i)
        pm%ofb5rol(i) = ofb5pal(ioff+i)
        pm%ofbtrol(i) = ofbtpal(ioff+i)
        pm%abb1rol(i) = abb1pal(ioff+i)
        pm%abb2rol(i) = abb2pal(ioff+i)
        pm%abb3rol(i) = abb3pal(ioff+i)
        pm%abb4rol(i) = abb4pal(ioff+i)
        pm%abb5rol(i) = abb5pal(ioff+i)
        pm%abbtrol(i) = abbtpal(ioff+i)
!
        pm%exs1row(i) = exs1pak(ioff+i)
        pm%exs2row(i) = exs2pak(ioff+i)
        pm%exs3row(i) = exs3pak(ioff+i)
        pm%exs4row(i) = exs4pak(ioff+i)
        pm%exs5row(i) = exs5pak(ioff+i)
        pm%exstrow(i) = exstpak(ioff+i)
        pm%ods1row(i) = ods1pak(ioff+i)
        pm%ods2row(i) = ods2pak(ioff+i)
        pm%ods3row(i) = ods3pak(ioff+i)
        pm%ods4row(i) = ods4pak(ioff+i)
        pm%ods5row(i) = ods5pak(ioff+i)
        pm%odstrow(i) = odstpak(ioff+i)
        pm%odsvrow(i) = odsvpak(ioff+i)
        pm%ofs1row(i) = ofs1pak(ioff+i)
        pm%ofs2row(i) = ofs2pak(ioff+i)
        pm%ofs3row(i) = ofs3pak(ioff+i)
        pm%ofs4row(i) = ofs4pak(ioff+i)
        pm%ofs5row(i) = ofs5pak(ioff+i)
        pm%ofstrow(i) = ofstpak(ioff+i)
        pm%abs1row(i) = abs1pak(ioff+i)
        pm%abs2row(i) = abs2pak(ioff+i)
        pm%abs3row(i) = abs3pak(ioff+i)
        pm%abs4row(i) = abs4pak(ioff+i)
        pm%abs5row(i) = abs5pak(ioff+i)
        pm%abstrow(i) = abstpak(ioff+i)
!
        pm%exs1rol(i) = exs1pal(ioff+i)
        pm%exs2rol(i) = exs2pal(ioff+i)
        pm%exs3rol(i) = exs3pal(ioff+i)
        pm%exs4rol(i) = exs4pal(ioff+i)
        pm%exs5rol(i) = exs5pal(ioff+i)
        pm%exstrol(i) = exstpal(ioff+i)
        pm%ods1rol(i) = ods1pal(ioff+i)
        pm%ods2rol(i) = ods2pal(ioff+i)
        pm%ods3rol(i) = ods3pal(ioff+i)
        pm%ods4rol(i) = ods4pal(ioff+i)
        pm%ods5rol(i) = ods5pal(ioff+i)
        pm%odstrol(i) = odstpal(ioff+i)
        pm%odsvrol(i) = odsvpal(ioff+i)
        pm%ofs1rol(i) = ofs1pal(ioff+i)
        pm%ofs2rol(i) = ofs2pal(ioff+i)
        pm%ofs3rol(i) = ofs3pal(ioff+i)
        pm%ofs4rol(i) = ofs4pal(ioff+i)
        pm%ofs5rol(i) = ofs5pal(ioff+i)
        pm%ofstrol(i) = ofstpal(ioff+i)
        pm%abs1rol(i) = abs1pal(ioff+i)
        pm%abs2rol(i) = abs2pal(ioff+i)
        pm%abs3rol(i) = abs3pal(ioff+i)
        pm%abs4rol(i) = abs4pal(ioff+i)
        pm%abs5rol(i) = abs5pal(ioff+i)
        pm%abstrol(i) = abstpal(ioff+i)
!
      end do
#endif
#if defined use_cosp
! cosp input
      do l = 1, ilev
         do i = il1, il2
            pm%rmixrow(i,l)  = rmixpak(ioff+i,l)
            pm%smixrow(i,l)  = smixpak(ioff+i,l)
            pm%rrefrow(i,l)  = rrefpak(ioff+i,l)
            pm%srefrow(i,l)  = srefpak(ioff+i,l)
         end do ! i
      end do ! l


! cosp output
      do i = il1, il2

! isccp fields
         if (lalbisccp) &
         albisccp(i) = o_albisccp(ioff+i)

         if (ltauisccp) &
         tauisccp(i) = o_tauisccp(ioff+i)

         if (lpctisccp) &
         pctisccp(i) = o_pctisccp(ioff+i)

         if (lcltisccp) &
         cltisccp(i) = o_cltisccp(ioff+i)


         if (lmeantbisccp) &
         meantbisccp(i) = o_meantbisccp(ioff+i)

         if (lmeantbclrisccp) &
         meantbclrisccp(i) = o_meantbclrisccp(ioff+i)

         if (lisccp_sim) &
         sunl(i) = o_sunl(ioff+i)

! calipso fields

         if (lclhcalipso) then
            clhcalipso(i)    = o_clhcalipso(ioff+i)
            cnt_clhcalipso(i) = ocnt_clhcalipso(ioff+i)
         end if

         if (lclmcalipso) then
            clmcalipso(i)    = o_clmcalipso(ioff+i)
            cnt_clmcalipso(i) = ocnt_clmcalipso(ioff+i)
         end if

         if (lcllcalipso) then
            cllcalipso(i)    = o_cllcalipso(ioff+i)
            cnt_cllcalipso(i) = ocnt_cllcalipso(ioff+i)
         end if

         if (lcltcalipso) then
            cltcalipso(i)     = o_cltcalipso(ioff+i)
            cnt_cltcalipso(i) = ocnt_cltcalipso(ioff+i)
         end if

         if (lclhcalipsoliq) then
            clhcalipsoliq(i)    = o_clhcalipsoliq(ioff+i)
            cnt_clhcalipsoliq(i) = ocnt_clhcalipsoliq(ioff+i)
         end if

         if (lclmcalipsoliq) then
            clmcalipsoliq(i)    = o_clmcalipsoliq(ioff+i)
            cnt_clmcalipsoliq(i) = ocnt_clmcalipsoliq(ioff+i)
         end if

         if (lcllcalipsoliq) then
            cllcalipsoliq(i)    = o_cllcalipsoliq(ioff+i)
            cnt_cllcalipsoliq(i) = ocnt_cllcalipsoliq(ioff+i)
         end if

         if (lcltcalipsoliq) then
            cltcalipsoliq(i)     = o_cltcalipsoliq(ioff+i)
            cnt_cltcalipsoliq(i) = ocnt_cltcalipsoliq(ioff+i)
         end if

         if (lclhcalipsoice) then
            clhcalipsoice(i)    = o_clhcalipsoice(ioff+i)
            cnt_clhcalipsoice(i) = ocnt_clhcalipsoice(ioff+i)
         end if

         if (lclmcalipsoice) then
            clmcalipsoice(i)    = o_clmcalipsoice(ioff+i)
            cnt_clmcalipsoice(i) = ocnt_clmcalipsoice(ioff+i)
         end if

         if (lcllcalipsoice) then
            cllcalipsoice(i)    = o_cllcalipsoice(ioff+i)
            cnt_cllcalipsoice(i) = ocnt_cllcalipsoice(ioff+i)
         end if

         if (lcltcalipsoice) then
            cltcalipsoice(i)     = o_cltcalipsoice(ioff+i)
            cnt_cltcalipsoice(i) = ocnt_cltcalipsoice(ioff+i)
         end if

         if (lclhcalipsoun) then
            clhcalipsoun(i)    = o_clhcalipsoun(ioff+i)
            cnt_clhcalipsoun(i) = ocnt_clhcalipsoun(ioff+i)
         end if

         if (lclmcalipsoun) then
            clmcalipsoun(i)    = o_clmcalipsoun(ioff+i)
            cnt_clmcalipsoun(i) = ocnt_clmcalipsoun(ioff+i)
         end if

         if (lcllcalipsoun) then
            cllcalipsoun(i)    = o_cllcalipsoun(ioff+i)
            cnt_cllcalipsoun(i) = ocnt_cllcalipsoun(ioff+i)
         end if

         if (lcltcalipsoun) then
            cltcalipsoun(i)     = o_cltcalipsoun(ioff+i)
            cnt_cltcalipsoun(i) = ocnt_cltcalipsoun(ioff+i)
         end if

! cloudsat+calipso fields
         if (lcltlidarradar) then
            cltlidarradar(i)    = o_cltlidarradar(ioff+i)
            cnt_cltlidarradar(i) = ocnt_cltlidarradar(ioff+i)
         end if
      end do


! several special fields > 1d

! isccp
      if (lclisccp) then
         do ip = 1, 7           ! nptop
            do it = 1, 7        ! ntaucld
               do i = il1, il2
                  clisccp(i,it,ip) = o_clisccp(ioff+i,it,ip)

               end do
            end do
         end do
      end if

! parasol
      if (lparasolrefl) then
         do ip = 1, parasol_nrefl
            do i = il1, il2
               parasol_refl(i,ip)     =  o_parasol_refl(ioff+i,ip)
               cnt_parasol_refl(i,ip) =  ocnt_parasol_refl(ioff+i,ip)
            end do
         end do
      end if

! 3d fields that might be interpolated to special levels or not
      if (use_vgrid) then       ! interpolate to specific heights
         do n = 1, nlr
            do i = il1, il2
               if (lclcalipso) then
                  clcalipso(i,n)     = o_clcalipso(ioff+i,n)
                  cnt_clcalipso(i,n) = ocnt_clcalipso(ioff+i,n)
               end if

               if (lclcalipsoliq) then
                  clcalipsoliq(i,n)     = o_clcalipsoliq(ioff+i,n)
                  cnt_clcalipsoliq(i,n) = ocnt_clcalipsoliq(ioff+i,n)
               end if

               if (lclcalipsoice) then
                  clcalipsoice(i,n)     = o_clcalipsoice(ioff+i,n)
                  cnt_clcalipsoice(i,n) = ocnt_clcalipsoice(ioff+i,n)
               end if

               if (lclcalipsoun) then
                  clcalipsoun(i,n)     = o_clcalipsoun(ioff+i,n)
                  cnt_clcalipsoun(i,n) = ocnt_clcalipsoun(ioff+i,n)
               end if

               if (lclcalipso2) then
                  clcalipso2(i,n)     = o_clcalipso2(ioff+i,n)
                  cnt_clcalipso2(i,n) = ocnt_clcalipso2(ioff+i,n)
               end if

               if (lcfaddbze94 .or. lcfadlidarsr532) then
                  cosp_height_mask(i,n) = o_cosp_height_mask(ioff+i,n)
               end if
            end do
         end do
      else
         do n = 1, ilev
            do i = il1, il2
               if (lclcalipso) then
                   clcalipso(i,n)     =  o_clcalipso(ioff+i,n)
                   cnt_clcalipso(i,n) = ocnt_clcalipso(ioff+i,n)
               end if

               if (lclcalipso2) then
                   clcalipso2(i,n)     = o_clcalipso2(ioff+i,n)
                   cnt_clcalipso2(i,n) = ocnt_clcalipso2(ioff+i,n)
               end if

               if (lcfaddbze94 .or. lcfadlidarsr532) then
                  cosp_height_mask(i,n) = o_cosp_height_mask(ioff+i,n)
               end if
            end do
         end do
      end if

         do n = 1, lidar_ntemp
            do i = il1, il2
               if (lclcalipsotmp) then
                  clcalipsotmp(i,n)     = o_clcalipsotmp(ioff+i,n)
                  cnt_clcalipsotmp(i,n) = ocnt_clcalipsotmp(ioff+i,n)
               end if

               if (lclcalipsotmpliq) then
                  clcalipsotmpliq(i,n)     = o_clcalipsotmpliq(ioff+i,n)
                  cnt_clcalipsotmpliq(i,n) = &
                                     ocnt_clcalipsotmpliq(ioff+i,n)
               end if

               if (lclcalipsotmpice) then
                  clcalipsotmpice(i,n)     = o_clcalipsotmpice(ioff+i,n)
                  cnt_clcalipsotmpice(i,n) = &
                                     ocnt_clcalipsotmpice(ioff+i,n)
               end if

               if (lclcalipsotmpun) then
                  clcalipsotmpun(i,n)     = o_clcalipsotmpun(ioff+i,n)
                  cnt_clcalipsotmpun(i,n) = &
                                     ocnt_clcalipsotmpun(ioff+i,n)
               end if
            end do ! i
         end do ! n
! cfads (2d histograms)

! calipso

      if (use_vgrid) then       ! interpolate to specific heights
         if (lcfadlidarsr532) then
            do isr = 1, sr_bins
               do n = 1, nlr
                  do i = il1, il2
                     cfad_lidarsr532(i,n,isr) = &
                     o_cfad_lidarsr532(ioff+i,n,isr)
                  end do
               end do
            end do
         end if
      else
         if (lcfadlidarsr532) then
            do isr = 1, sr_bins
               do n = 1, ilev
                  do i = il1, il2
                     cfad_lidarsr532(i,n,isr) = &
                     o_cfad_lidarsr532(ioff+i,n,isr)
                  end do
               end do
            end do
         end if
      end if

! cloudsat

      if (use_vgrid) then       ! interpolate to specific heights
         if (lcfaddbze94) then
            do ize = 1, dbze_bins
               do n = 1, nlr
                  do i = il1, il2
                     cfad_dbze94(i,n,ize)= &
                     o_cfad_dbze94(ioff+i,n,ize)
                  end do
               end do
            end do
         end if
      else
         if (lcfaddbze94) then
            do ize = 1, dbze_bins
               do n = 1, ilev
                  do i = il1, il2
                     cfad_dbze94(i,n,ize) = &
                     o_cfad_dbze94(ioff+i,n,ize)
                  end do
               end do
            end do
         end if
      end if
!
      if (lceres_sim) then
         do ip = 1, nceres
            do i = il1, il2
               ceres_cf(i,ip)    = o_ceres_cf(ioff+i,ip)
               ceres_cnt(i,ip)   = o_ceres_cnt(ioff+i,ip)
               ceres_ctp(i,ip)   = o_ceres_ctp(ioff+i,ip)
               ceres_tau(i,ip)   = o_ceres_tau(ioff+i,ip)
               ceres_lntau(i,ip) = o_ceres_lntau(ioff+i,ip)
               ceres_lwp(i,ip)   = o_ceres_lwp(ioff+i,ip)
               ceres_iwp(i,ip)   = o_ceres_iwp(ioff+i,ip)
               ceres_cfl(i,ip)   = o_ceres_cfl(ioff+i,ip)
               ceres_cfi(i,ip)   = o_ceres_cfi(ioff+i,ip)
               ceres_cntl(i,ip)  = o_ceres_cntl(ioff+i,ip)
               ceres_cnti(i,ip)  = o_ceres_cnti(ioff+i,ip)
               ceres_rel(i,ip)   = o_ceres_rel(ioff+i,ip)
               ceres_cdnc(i,ip)  = o_ceres_cdnc(ioff+i,ip)
               ceres_clm(i,ip)   = o_ceres_clm(ioff+i,ip)
               ceres_cntlm(i,ip) = o_ceres_cntlm(ioff+i,ip)
            end do ! i
         end do ! ip
      end if
      if (lceres_sim .and. lswath) then
         do ip = 1, nceres
            do i = il1, il2
               s_ceres_cf(i,ip)    = os_ceres_cf(ioff+i,ip)
               s_ceres_cnt(i,ip)   = os_ceres_cnt(ioff+i,ip)
               s_ceres_ctp(i,ip)   = os_ceres_ctp(ioff+i,ip)
               s_ceres_tau(i,ip)   = os_ceres_tau(ioff+i,ip)
               s_ceres_lntau(i,ip) = os_ceres_lntau(ioff+i,ip)
               s_ceres_lwp(i,ip)   = os_ceres_lwp(ioff+i,ip)
               s_ceres_iwp(i,ip)   = os_ceres_iwp(ioff+i,ip)
               s_ceres_cfl(i,ip)   = os_ceres_cfl(ioff+i,ip)
               s_ceres_cfi(i,ip)   = os_ceres_cfi(ioff+i,ip)
               s_ceres_cntl(i,ip)  = os_ceres_cntl(ioff+i,ip)
               s_ceres_cnti(i,ip)  = os_ceres_cnti(ioff+i,ip)
               s_ceres_rel(i,ip)   = os_ceres_rel(ioff+i,ip)
               s_ceres_cdnc(i,ip)  = os_ceres_cdnc(ioff+i,ip)
               s_ceres_clm(i,ip)   = os_ceres_clm(ioff+i,ip)
               s_ceres_cntlm(i,ip) = os_ceres_cntlm(ioff+i,ip)
            end do ! i
         end do ! ip
      end if

! misr
      if (lclmisr) then
         do i = il1, il2
            misr_cldarea(i)   = o_misr_cldarea(ioff+i)
            misr_mean_ztop(i) = o_misr_mean_ztop(ioff+i)
         end do ! i

         do ip = 1,misr_n_cth
            do i = il1, il2
               dist_model_layertops(i,ip) = &
                                o_dist_model_layertops(ioff+i,ip)
            end do ! i
         end do ! ip

         ibox = 1
         do ip = 1,misr_n_cth
            do it = 1, 7
               do i = il1, il2
                  fq_misr_tau_v_cth(i,ibox) = &
                                o_fq_misr_tau_v_cth(ioff+i,ibox)
               end do ! i
               ibox = ibox + 1
            end do ! it
         end do ! ip
      end if ! lclmisr

! modis
      if (lcltmodis) then
         do i = il1, il2
            modis_cloud_fraction_total_mean(i) = &
                          o_modis_cloud_fraction_total_mean(ioff+i)
         end do ! i
      end if

      if (lclwmodis) then
         do i = il1, il2
            modis_cloud_fraction_water_mean(i) = &
                         o_modis_cloud_fraction_water_mean(ioff+i)
         end do ! i
      end if

      if (lclimodis) then
         do i = il1, il2
            modis_cloud_fraction_ice_mean(i) = &
                           o_modis_cloud_fraction_ice_mean(ioff+i)
         end do ! i
      end if

      if (lclhmodis) then
         do i = il1, il2
            modis_cloud_fraction_high_mean(i) = &
                           o_modis_cloud_fraction_high_mean(ioff+i)
         end do ! i
      end if

      if (lclmmodis) then
         do i = il1, il2
            modis_cloud_fraction_mid_mean(i) = &
                           o_modis_cloud_fraction_mid_mean(ioff+i)
         end do ! i
      end if

      if (lcllmodis) then
         do i = il1, il2
            modis_cloud_fraction_low_mean(i) = &
                           o_modis_cloud_fraction_low_mean(ioff+i)
         end do ! i
      end if

      if (ltautmodis) then
         do i = il1, il2
            modis_optical_thickness_total_mean(i) = &
                       o_modis_optical_thickness_total_mean(ioff+i)
         end do ! i
      end if

      if (ltauwmodis) then
         do i = il1, il2
            modis_optical_thickness_water_mean(i) = &
                       o_modis_optical_thickness_water_mean(ioff+i)
         end do ! i
      end if

      if (ltauimodis) then
         do i = il1, il2
            modis_optical_thickness_ice_mean(i) = &
                         o_modis_optical_thickness_ice_mean(ioff+i)
         end do ! i
      end if

      if (ltautlogmodis) then
         do i = il1, il2
            modis_optical_thickness_total_logmean(i) = &
                   o_modis_optical_thickness_total_logmean(ioff+i)
         end do ! i
      end if

      if (ltauwlogmodis) then
         do i = il1, il2
            modis_optical_thickness_water_logmean(i) = &
                   o_modis_optical_thickness_water_logmean(ioff+i)
         end do ! i
      end if

      if (ltauilogmodis) then
         do i = il1, il2
            modis_optical_thickness_ice_logmean(i) = &
                     o_modis_optical_thickness_ice_logmean(ioff+i)
         end do ! i
      end if

      if (lreffclwmodis) then
         do i = il1, il2
            modis_cloud_particle_size_water_mean(i) = &
                     o_modis_cloud_particle_size_water_mean(ioff+i)
         end do ! i
      end if

      if (lreffclimodis) then
         do i = il1, il2
            modis_cloud_particle_size_ice_mean(i) = &
                      o_modis_cloud_particle_size_ice_mean(ioff+i)
         end do ! i
      end if

      if (lpctmodis) then
         do i = il1, il2
            modis_cloud_top_pressure_total_mean(i) = &
                      o_modis_cloud_top_pressure_total_mean(ioff+i)
         end do ! i
      end if

      if (llwpmodis) then
         do i = il1, il2
            modis_liquid_water_path_mean(i) = &
                             o_modis_liquid_water_path_mean(ioff+i)
         end do ! i
      end if

      if (liwpmodis) then
         do i = il1, il2
            modis_ice_water_path_mean(i) = &
                              o_modis_ice_water_path_mean(ioff+i)
         end do ! i
      end if

      if (lclmodis) then
         ibox = 1
         do ip = 1, a_nummodispressurebins
            do it = 1, a_nummodistaubins+1
               do i = il1, il2
          modis_optical_thickness_vs_cloud_top_pressure(i,ibox)= &
      o_modis_optical_thickness_vs_cloud_top_pressure(ioff+i,ibox)
                end do ! i
                ibox = ibox + 1
             end do ! it
          end do ! ip
      end if

      if (lcrimodis) then
         ibox = 1
         do ip = 1, a_nummodisrefficebins
            do it = 1, a_nummodistaubins+1
               do i = il1, il2
                  modis_optical_thickness_vs_reffice(i,ibox)= &
                  o_modis_optical_thickness_vs_reffice(ioff+i,ibox)
                end do ! i
                ibox = ibox + 1
             end do ! it
          end do ! ip
      end if

      if (lcrlmodis) then
         ibox = 1
         do ip = 1, a_nummodisreffliqbins
            do it = 1, a_nummodistaubins+1
               do i = il1, il2
                  modis_optical_thickness_vs_reffliq(i,ibox)= &
                  o_modis_optical_thickness_vs_reffliq(ioff+i,ibox)
                end do ! i
                ibox = ibox + 1
             end do ! it
          end do ! ip
      end if

      if (llcdncmodis) then
         do i = il1, il2
            modis_liq_cdnc_mean(i) = &
                              o_modis_liq_cdnc_mean(ioff+i)
            modis_liq_cdnc_gcm_mean(i) = &
                              o_modis_liq_cdnc_gcm_mean(ioff+i)
            modis_cloud_fraction_warm_mean(i) = &
                   o_modis_cloud_fraction_warm_mean(ioff+i)
         end do ! i
      end if
#endif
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
