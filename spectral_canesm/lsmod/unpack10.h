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
    phys_mpi%almxrow(i,l)  = almxpak(ioff+i,l)
    phys_mpi%almcrow(i,l)  = almcpak(ioff+i,l)
    phys_mpi%cicrow (i,l)  = cicpak (ioff+i,l)
    phys_mpi%clcvrow(i,l)  = clcvpak(ioff+i,l)
    phys_mpi%cldrow (i,l)  = cldpak (ioff+i,l)
    phys_mpi%clwrow (i,l)  = clwpak (ioff+i,l)
    phys_mpi%cvarrow(i,l)  = cvarpak(ioff+i,l)
    phys_mpi%cvmcrow(i,l)  = cvmcpak(ioff+i,l)
    phys_mpi%cvsgrow(i,l)  = cvsgpak(ioff+i,l)
    phys_mpi%hrlrow (i,l)  = hrlpak (ioff+i,l)
    phys_mpi%hrsrow (i,l)  = hrspak (ioff+i,l)
    phys_mpi%hrlcrow (i,l) = hrlcpak (ioff+i,l)
    phys_mpi%hrscrow (i,l) = hrscpak (ioff+i,l)
    phys_mpi%ometrow(i,l)  = ometpak(ioff+i,l)
    phys_mpi%qwf0rol(i,l)  = qwf0pal(ioff+i,l)
    phys_mpi%qwfmrol(i,l)  = qwfmpal(ioff+i,l)
    phys_mpi%rhrow  (i,l)  = rhpak  (ioff+i,l)
    phys_mpi%scdnrow(i,l)  = scdnpak(ioff+i,l)
    phys_mpi%sclfrow(i,l)  = sclfpak(ioff+i,l)
    phys_mpi%slwcrow(i,l)  = slwcpak(ioff+i,l)
    phys_mpi%tacnrow(i,l)  = tacnpak(ioff+i,l)
    phys_mpi%zdetrow(i,l)  = zdetpak(ioff+i,l)
  end do
end do
!
do n=1,ntrac
  do l=1,ilev
    do i=il1,il2
      phys_mpi%sfrcrol(i,l,n) = sfrcpal(ioff+i,l,n)
    end do
  end do
end do
do l=1,ilev
  do i=il1,il2
    phys_mpi%altirow(i,l)   = altipak(ioff+i,l)
  end do
end do
!
do l=1,levoz
  do i=il1,il2
    phys_mpi%ozrol  (i,l) = ozpal  (ioff+i,l)
    phys_mpi%ozrow  (i,l) = ozpak  (ioff+i,l)
  end do
end do
!
do l=1,levozc
  do i=il1,il2
    phys_mpi%o3crol (i,l) = o3cpal (ioff+i,l)
    phys_mpi%o3crow (i,l) = o3cpak (ioff+i,l)
  end do
end do
!
phys_mpi%csalrol(il1:il2,1:nbs)     =csalpal(ioff+il1:ioff+il2,1:nbs)
phys_mpi%csalrot(il1:il2,1:im,1:nbs)=csalpat(ioff+il1:ioff+il2,1:im,1:nbs)
phys_mpi%salbrol(il1:il2,1:nbs)     =salbpal(ioff+il1:ioff+il2,1:nbs)
phys_mpi%salbrot(il1:il2,1:im,1:nbs)=salbpat(ioff+il1:ioff+il2,1:im,1:nbs)
phys_mpi%csdrol(il1:il2) = csdpal(ioff+il1:ioff+il2)
phys_mpi%csfrol(il1:il2) = csfpal(ioff+il1:ioff+il2)
!
do i=il1,il2
  phys_mpi%alphrow(i) = alphpak(ioff+i)
  phys_mpi%begirol(i) = begipal(ioff+i)
  phys_mpi%begkrol(i) = begkpal(ioff+i)
  phys_mpi%beglrol(i) = beglpal(ioff+i)
  phys_mpi%begorol(i) = begopal(ioff+i)
  phys_mpi%begrol (i) = begpal (ioff+i)
  phys_mpi%bwgirol(i) = bwgipal(ioff+i)
  phys_mpi%bwgkrol(i) = bwgkpal(ioff+i)
  phys_mpi%bwglrol(i) = bwglpal(ioff+i)
  phys_mpi%bwgorol(i) = bwgopal(ioff+i)
  phys_mpi%bwgrol (i) = bwgpal (ioff+i)
  phys_mpi%cbmfrol(i) = cbmfpal(ioff+i)
  phys_mpi%chfxrow(i) = chfxpak(ioff+i)
  phys_mpi%cictrow(i) = cictpak(ioff+i)
  phys_mpi%clbrol (i) = clbpal (ioff+i)
  phys_mpi%cldtrow(i) = cldtpak(ioff+i)
  phys_mpi%cldorow(i) = cldopak(ioff+i)
  phys_mpi%cldorol(i) = cldopal(ioff+i)
  phys_mpi%cldarow(i) = cldapak(ioff+i)
  phys_mpi%cldarol(i) = cldapal(ioff+i)
  phys_mpi%clwtrow(i) = clwtpak(ioff+i)
  phys_mpi%cqfxrow(i) = cqfxpak(ioff+i)
  phys_mpi%csbrol (i) = csbpal (ioff+i)
  phys_mpi%cszrol (i) = cszpal (ioff+i)
  phys_mpi%deltrow(i) = deltpak(ioff+i)
  phys_mpi%dmsorol(i) = dmsopal(ioff+i)
  phys_mpi%dmsorow(i) = dmsopak(ioff+i)
  phys_mpi%edmsrol(i) = edmspal(ioff+i)
  phys_mpi%edmsrow(i) = edmspak(ioff+i)
  phys_mpi%emisrow(i) = emispak(ioff+i)
  phys_mpi%envrow (i) = envpak (ioff+i)
  phys_mpi%fdlcrow(i) = fdlcpak(ioff+i)
  phys_mpi%fdlrow (i) = fdlpak (ioff+i)
  phys_mpi%flamrol(i) = flampal(ioff+i)
  phys_mpi%flamrow(i) = flampak(ioff+i)
  phys_mpi%flanrow(i) = flanpak(ioff+i)
  phys_mpi%flanrol(i) = flanpal(ioff+i)
  phys_mpi%flgcrow(i) = flgcpak(ioff+i)
  phys_mpi%flgrow (i) = flgpak (ioff+i)
  phys_mpi%flkrrow(i) = flkrpak(ioff+i)
  phys_mpi%flkurow(i) = flkupak(ioff+i)
  phys_mpi%flndrow(i) = flndpak(ioff+i)
  phys_mpi%fsamrol(i) = fsampal(ioff+i)
  phys_mpi%fsamrow(i) = fsampak(ioff+i)
  phys_mpi%fsanrol(i) = fsanpal(ioff+i)
  phys_mpi%fsanrow(i) = fsanpak(ioff+i)
  phys_mpi%fsdcrow(i) = fsdcpak(ioff+i)
  phys_mpi%fsdrol (i) = fsdpal (ioff+i)
  phys_mpi%fsdrow (i) = fsdpak (ioff+i)
  phys_mpi%fsfrol (i) = fsfpal (ioff+i)
  phys_mpi%fsgcrow(i) = fsgcpak(ioff+i)
  phys_mpi%fsgirol(i) = fsgipal(ioff+i)
  phys_mpi%fsgorol(i) = fsgopal(ioff+i)
  phys_mpi%fsgrow (i) = fsgpak (ioff+i)
  phys_mpi%fsirol (i) = fsipal (ioff+i)
  phys_mpi%fslorol(i) = fslopal(ioff+i)
  phys_mpi%fslorow(i) = fslopak(ioff+i)
  phys_mpi%fsorow (i) = fsopak (ioff+i)
  phys_mpi%fsrcrow(i) = fsrcpak(ioff+i)
  phys_mpi%fsrrow (i) = fsrpak (ioff+i)
  phys_mpi%fsscrow(i) = fsscpak(ioff+i)
  phys_mpi%fssrow (i) = fsspak (ioff+i)
  phys_mpi%fsvrol (i) = fsvpal (ioff+i)
  phys_mpi%fsvrow (i) = fsvpak (ioff+i)
  phys_mpi%gamrow (i) = gampak (ioff+i)
  phys_mpi%gicnrow(i) = gicnpak(ioff+i)
  phys_mpi%gtarow (i) = gtapak (ioff+i)
  phys_mpi%gtrow  (i) = gtpak  (ioff+i)
  phys_mpi%hflrow (i) = hflpak (ioff+i)
  phys_mpi%hfsrow (i) = hfspak (ioff+i)
  phys_mpi%hsearol(i) = hseapal(ioff+i)
  phys_mpi%ofsgrol(i) = ofsgpal(ioff+i)
  phys_mpi%olrrow (i) = olrpak (ioff+i)
  phys_mpi%olrcrow(i) = olrcpak(ioff+i)
  phys_mpi%parrol (i) = parpal (ioff+i)
  phys_mpi%pblhrow(i) = pblhpak(ioff+i)
  phys_mpi%pbltrow(i) = pbltpak(ioff+i)
  phys_mpi%pchfrow(i) = pchfpak(ioff+i)
  phys_mpi%pcpcrow(i) = pcpcpak(ioff+i)
  phys_mpi%pcprow (i) = pcppak (ioff+i)
  phys_mpi%pcpsrow(i) = pcpspak(ioff+i)
  phys_mpi%phisrow(i) = phispak(ioff+i)
  phys_mpi%plhfrow(i) = plhfpak(ioff+i)
  phys_mpi%pmslrol(i) = pmslpal(ioff+i)
  phys_mpi%psarow (i) = psapak (ioff+i)
  phys_mpi%pshfrow(i) = pshfpak(ioff+i)
  phys_mpi%psirow (i) = psipak (ioff+i)
  phys_mpi%pwatrow(i) = pwatpak(ioff+i)
  phys_mpi%pwatrom(i) = pwatpam(ioff+i)
  phys_mpi%qfsrow (i) = qfspak (ioff+i)
  phys_mpi%qfslrol(i) = qfslpal(ioff+i)
  phys_mpi%qfsorol(i) = qfsopal(ioff+i)
  phys_mpi%qfxrow (i) = qfxpak (ioff+i)
  phys_mpi%qtphrom(i) = qtphpam(ioff+i)
  phys_mpi%qtpfrom(i) = qtpfpam(ioff+i)
  phys_mpi%qtptrom(i) = qtptpam(ioff+i)
  phys_mpi%rainsrol(i)= rainspal(ioff+i)
  phys_mpi%sicnrow(i) = sicnpak(ioff+i)
  phys_mpi%sicrow (i) = sicpak (ioff+i)
  phys_mpi%sigxrow(i) = sigxpak(ioff+i)
  phys_mpi%slimrol(i) = slimpal(ioff+i)
  phys_mpi%slimrlw(i) = slimplw(ioff+i)
  phys_mpi%slimrsh(i) = slimpsh(ioff+i)
  phys_mpi%slimrlh(i) = slimplh(ioff+i)
  phys_mpi%snorow (i) = snopak (ioff+i)
  phys_mpi%snowsrol(i)= snowspal(ioff+i)
  phys_mpi%sqrow  (i) = sqpak  (ioff+i)
  phys_mpi%srhrow (i) = srhpak (ioff+i)
  phys_mpi%srhnrow(i) = srhnpak(ioff+i)
  phys_mpi%srhxrow(i) = srhxpak(ioff+i)
  phys_mpi%stmnrow(i) = stmnpak(ioff+i)
  phys_mpi%stmxrow(i) = stmxpak(ioff+i)
  phys_mpi%strow  (i) = stpak  (ioff+i)
  phys_mpi%surow  (i) = supak  (ioff+i)
  phys_mpi%svrow  (i) = svpak  (ioff+i)
  phys_mpi%swarow (i) = swapak (ioff+i)
  phys_mpi%swarol (i) = swapal (ioff+i)
  phys_mpi%swxrow (i) = swxpak (ioff+i)
  phys_mpi%swxurow(i) = swxupak(ioff+i)
  phys_mpi%swxvrow(i) = swxvpak(ioff+i)
  phys_mpi%tcvrow (i) = tcvpak (ioff+i)
  phys_mpi%tfxrow (i) = tfxpak (ioff+i)
  phys_mpi%ufsrol (i) = ufspal (ioff+i)
  phys_mpi%ufsrow (i) = ufspak (ioff+i)
  phys_mpi%ufsirol(i) = ufsipal(ioff+i)
  phys_mpi%ufsorol(i) = ufsopal(ioff+i)
  phys_mpi%vfsrol (i) = vfspal (ioff+i)
  phys_mpi%vfsrow (i) = vfspak (ioff+i)
  phys_mpi%vfsirol(i) = vfsipal(ioff+i)
  phys_mpi%vfsorol(i) = vfsopal(ioff+i)
end do
phys_mpi%snorot(il1:il2,:)=snopat(ioff+il1:ioff+il2,:)
phys_mpi%gtrot (il1:il2,:)=gtpat (ioff+il1:ioff+il2,:)
phys_mpi%gtrox (il1:il2,:)=gtpax (ioff+il1:ioff+il2,:)
phys_mpi%emisrot(il1:il2,:)=emispat(ioff+il1:ioff+il2,:)
phys_mpi%xlmrot(il1:il2,:,:)=xlmpat(ioff+il1:ioff+il2,:,:)
!
do l = 1, nbs
  do i = il1, il2
    phys_mpi%fsdbrol (i,l)  = fsdbpal (ioff+i,l)
    phys_mpi%fsfbrol (i,l)  = fsfbpal (ioff+i,l)
    phys_mpi%csdbrol (i,l)  = csdbpal (ioff+i,l)
    phys_mpi%csfbrol (i,l)  = csfbpal (ioff+i,l)
    phys_mpi%fssbrol (i,l)  = fssbpal (ioff+i,l)
    phys_mpi%fsscbrol (i,l) = fsscbpal (ioff+i,l)
    phys_mpi%wrkarol (i,l)  = wrkapal (ioff+i,l)
    phys_mpi%wrkbrol (i,l)  = wrkbpal (ioff+i,l)
  end do
end do
phys_mpi%clbrot (il1:il2,:)=clbpat (ioff+il1:ioff+il2,:)
phys_mpi%csbrot (il1:il2,:)=csbpat (ioff+il1:ioff+il2,:)
phys_mpi%csdrot (il1:il2,:)=csdpat (ioff+il1:ioff+il2,:)
phys_mpi%csfrot (il1:il2,:)=csfpat (ioff+il1:ioff+il2,:)
phys_mpi%fdlrot (il1:il2,:)=fdlpat (ioff+il1:ioff+il2,:)
phys_mpi%fdlcrot(il1:il2,:)=fdlcpat(ioff+il1:ioff+il2,:)
phys_mpi%flgrot (il1:il2,:)=flgpat (ioff+il1:ioff+il2,:)
phys_mpi%fsdrot (il1:il2,:)=fsdpat (ioff+il1:ioff+il2,:)
phys_mpi%fsfrot (il1:il2,:)=fsfpat (ioff+il1:ioff+il2,:)
phys_mpi%fsgrot (il1:il2,:)=fsgpat (ioff+il1:ioff+il2,:)
phys_mpi%fsirot (il1:il2,:)=fsipat (ioff+il1:ioff+il2,:)
phys_mpi%fsvrot (il1:il2,:)=fsvpat (ioff+il1:ioff+il2,:)
phys_mpi%parrot (il1:il2,:)=parpat (ioff+il1:ioff+il2,:)
!
do l = 1, nbs
  do m = 1, im
    do i = il1, il2
      phys_mpi%fsdbrot (i,m,l)  = fsdbpat (ioff+i,m,l)
      phys_mpi%fsfbrot (i,m,l)  = fsfbpat (ioff+i,m,l)
      phys_mpi%csdbrot (i,m,l)  = csdbpat (ioff+i,m,l)
      phys_mpi%csfbrot (i,m,l)  = csfbpat (ioff+i,m,l)
      phys_mpi%fssbrot (i,m,l)  = fssbpat (ioff+i,m,l)
      phys_mpi%fsscbrot(i,m,l)  = fsscbpat(ioff+i,m,l)
    end do
  end do
end do
!
!
!     * land surface arrays.
!
phys_mpi%alicrot(il1:il2,:,:)=alicpat(ioff+il1:ioff+il2,:,:)
phys_mpi%alvcrot(il1:il2,:,:)=alvcpat(ioff+il1:ioff+il2,:,:)
phys_mpi%fcanrot(il1:il2,:,:)=fcanpat(ioff+il1:ioff+il2,:,:)
phys_mpi%lnz0rot(il1:il2,:,:)=lnz0pat(ioff+il1:ioff+il2,:,:)
phys_mpi%cmasrot(il1:il2,:,:)=cmaspat(ioff+il1:ioff+il2,:,:)
phys_mpi%lamnrot(il1:il2,:,:)=lamnpat(ioff+il1:ioff+il2,:,:)
phys_mpi%lamxrot(il1:il2,:,:)=lamxpat(ioff+il1:ioff+il2,:,:)
phys_mpi%rootrot(il1:il2,:,:)=rootpat(ioff+il1:ioff+il2,:,:)

phys_mpi%gflxrow(il1:il2,:)  =gflxpak (ioff+il1:ioff+il2,:)
!
do l=1,ignd
  do i=il1,il2
    phys_mpi%hfcgrow(i,l) = hfcgpak(ioff+i,l)
    phys_mpi%hmfgrow(i,l) = hmfgpak(ioff+i,l)
    phys_mpi%qfvgrow(i,l) = qfvgpak(ioff+i,l)
    phys_mpi%tgrow  (i,l) = tgpak  (ioff+i,l)
    phys_mpi%wgfrow (i,l) = wgfpak (ioff+i,l)
    phys_mpi%wglrow (i,l) = wglpak (ioff+i,l)
  end do
end do
phys_mpi%sandrot(il1:il2,:,:)=sandpat(ioff+il1:ioff+il2,:,:)
phys_mpi%clayrot(il1:il2,:,:)=claypat(ioff+il1:ioff+il2,:,:)
phys_mpi%orgmrot(il1:il2,:,:)=orgmpat(ioff+il1:ioff+il2,:,:)
phys_mpi%tgrot  (il1:il2,:,:)=tgpat  (ioff+il1:ioff+il2,:,:)
phys_mpi%thlqrot(il1:il2,:,:)=thlqpat(ioff+il1:ioff+il2,:,:)
phys_mpi%thicrot(il1:il2,:,:)=thicpat(ioff+il1:ioff+il2,:,:)
if (kount>kstart) then
  phys_mpi%dlzwrot(il1:il2,:,:)=dlzwpat(ioff+il1:ioff+il2,:,:)
  phys_mpi%porgrot(il1:il2,:,:)=porgpat(ioff+il1:ioff+il2,:,:)
  phys_mpi%thfcrot(il1:il2,:,:)=thfcpat(ioff+il1:ioff+il2,:,:)
  phys_mpi%thlwrot(il1:il2,:,:)=thlwpat(ioff+il1:ioff+il2,:,:)
  phys_mpi%thrrot (il1:il2,:,:)=thrpat (ioff+il1:ioff+il2,:,:)
  phys_mpi%thmrot (il1:il2,:,:)=thmpat (ioff+il1:ioff+il2,:,:)
  phys_mpi%birot  (il1:il2,:,:)=bipat (ioff+il1:ioff+il2,:,:)
  phys_mpi%psisrot(il1:il2,:,:)=psispat(ioff+il1:ioff+il2,:,:)
  phys_mpi%grksrot(il1:il2,:,:)=grkspat(ioff+il1:ioff+il2,:,:)
  phys_mpi%thrarot(il1:il2,:,:)=thrapat(ioff+il1:ioff+il2,:,:)
  phys_mpi%hcpsrot(il1:il2,:,:)=hcpspat(ioff+il1:ioff+il2,:,:)
  phys_mpi%tcsrot (il1:il2,:,:)=tcspat (ioff+il1:ioff+il2,:,:)
  phys_mpi%psiwrot(il1:il2,:,:)=psiwpat(ioff+il1:ioff+il2,:,:)
  phys_mpi%zbtwrot(il1:il2,:,:)=zbtwpat(ioff+il1:ioff+il2,:,:)
  phys_mpi%isndrot(il1:il2,:,:)=isndpat(ioff+il1:ioff+il2,:,:)
  !
  phys_mpi%algdvrot(il1:il2,:) =algdvpat(ioff+il1:ioff+il2,:)
  phys_mpi%algdnrot(il1:il2,:) =algdnpat(ioff+il1:ioff+il2,:)
  phys_mpi%algwvrot(il1:il2,:) =algwvpat(ioff+il1:ioff+il2,:)
  phys_mpi%algwnrot(il1:il2,:) =algwnpat(ioff+il1:ioff+il2,:)
  phys_mpi%igdrrot(il1:il2,:)  =igdrpat(ioff+il1:ioff+il2,:)
end if

!
! * TKE fields
!
do l=1,ilev
  do i=il1,il2
    phys_mpi%tkemrow (i,l) = tkempak (ioff+i,l)
    phys_mpi%xlmrow  (i,l) = xlmpak  (ioff+i,l)
    phys_mpi%svarrow (i,l) = svarpak (ioff+i,l)
  end do
end do

do i=il1,il2
  phys_mpi%anrow  (i) = anpak  (ioff+i)
  phys_mpi%drrow  (i) = drpak  (ioff+i)
  phys_mpi%flggrow(i) = flggpak(ioff+i)
  phys_mpi%flgnrow(i) = flgnpak(ioff+i)
  phys_mpi%flgvrow(i) = flgvpak(ioff+i)
  phys_mpi%fnlarow(i) = fnlapak(ioff+i)
  phys_mpi%fnrow  (i) = fnpak  (ioff+i)
  phys_mpi%fsggrow(i) = fsggpak(ioff+i)
  phys_mpi%fsgnrow(i) = fsgnpak(ioff+i)
  phys_mpi%fsgvrow(i) = fsgvpak(ioff+i)
  phys_mpi%fvgrow (i) = fvgpak (ioff+i)
  phys_mpi%fvnrow (i) = fvnpak (ioff+i)
  phys_mpi%gsnorow(i) = gsnopak(ioff+i)
  phys_mpi%hfcnrow(i) = hfcnpak(ioff+i)
  phys_mpi%hfcvrow(i) = hfcvpak(ioff+i)
  phys_mpi%hflgrow(i) = hflgpak(ioff+i)
  phys_mpi%hflnrow(i) = hflnpak(ioff+i)
  phys_mpi%hflvrow(i) = hflvpak(ioff+i)
  phys_mpi%hfsgrow(i) = hfsgpak(ioff+i)
  phys_mpi%hfsnrow(i) = hfsnpak(ioff+i)
  phys_mpi%hfsvrow(i) = hfsvpak(ioff+i)
  phys_mpi%hmfnrow(i) = hmfnpak(ioff+i)
  phys_mpi%hmfvrow(i) = hmfvpak(ioff+i)
  phys_mpi%mvrow  (i) = mvpak  (ioff+i)
  phys_mpi%pcpnrow(i) = pcpnpak(ioff+i)
  phys_mpi%pigrow (i) = pigpak (ioff+i)
  phys_mpi%pinrow (i) = pinpak (ioff+i)
  phys_mpi%pivfrow(i) = pivfpak(ioff+i)
  phys_mpi%pivlrow(i) = pivlpak(ioff+i)
  phys_mpi%qfgrow (i) = qfgpak (ioff+i)
  phys_mpi%qfnrow (i) = qfnpak (ioff+i)
  phys_mpi%qfvfrow(i) = qfvfpak(ioff+i)
  phys_mpi%qfvlrow(i) = qfvlpak(ioff+i)
  phys_mpi%rhonrow(i) = rhonpak(ioff+i)
  phys_mpi%rofnrow(i) = rofnpak(ioff+i)
  phys_mpi%roforol(i) = rofopal(ioff+i)
  phys_mpi%roforow(i) = rofopak(ioff+i)
  phys_mpi%rofrol (i) = rofpal (ioff+i)
  phys_mpi%rofrow (i) = rofpak (ioff+i)
  phys_mpi%rofvrow(i) = rofvpak(ioff+i)
  phys_mpi%rovgrow(i) = rovgpak(ioff+i)
  phys_mpi%skygrow(i) = skygpak(ioff+i)
  phys_mpi%skynrow(i) = skynpak(ioff+i)
  phys_mpi%smltrow(i) = smltpak(ioff+i)
  phys_mpi%tbasrow(i) = tbaspak(ioff+i)
  phys_mpi%tnrow  (i) = tnpak  (ioff+i)
  phys_mpi%ttrow  (i) = ttpak  (ioff+i)
  phys_mpi%tvrow  (i) = tvpak  (ioff+i)
  phys_mpi%wtrgrow(i) = wtrgpak(ioff+i)
  phys_mpi%wtrnrow(i) = wtrnpak(ioff+i)
  phys_mpi%wtrvrow(i) = wtrvpak(ioff+i)
  phys_mpi%wvfrow (i) = wvfpak (ioff+i)
  phys_mpi%wvlrow (i) = wvlpak (ioff+i)
  phys_mpi%znrow  (i) = znpak  (ioff+i)
  phys_mpi%garow  (i) = gapak  (ioff+i)
  phys_mpi%hblrow (i) = hblpak (ioff+i)
  phys_mpi%ilmorow(i) = ilmopak(ioff+i)
  phys_mpi%petrow(i)  = petpak (ioff+i)
  phys_mpi%rofbrow(i) = rofbpak(ioff+i)
  phys_mpi%rofsrow(i) = rofspak(ioff+i)
  phys_mpi%uerow  (i) = uepak  (ioff+i)
  phys_mpi%wsnorow(i) = wsnopak(ioff+i)
  phys_mpi%wtabrow(i) = wtabpak(ioff+i)
  phys_mpi%zpndrow(i) = zpndpak(ioff+i)
  phys_mpi%refrow (i) = refpak (ioff+i)
  phys_mpi%bcsnrow(i) = bcsnpak(ioff+i)
  phys_mpi%depbrow(i) = depbpak(ioff+i)
end do
!
phys_mpi%cldt3hrow(il1:il2)=cldt3hpak(ioff+il1:ioff+il2)
phys_mpi%hfl3hrow (il1:il2)=hfl3hpak (ioff+il1:ioff+il2)
phys_mpi%hfs3hrow (il1:il2)=hfs3hpak (ioff+il1:ioff+il2)
phys_mpi%rof3hrol (il1:il2)=rof3hpal (ioff+il1:ioff+il2)
phys_mpi%wgl3hrow (il1:il2)=wgl3hpak (ioff+il1:ioff+il2)
phys_mpi%wgf3hrow (il1:il2)=wgf3hpak (ioff+il1:ioff+il2)
phys_mpi%pcp3hrow (il1:il2)=pcp3hpak (ioff+il1:ioff+il2)
phys_mpi%pcpc3hrow(il1:il2)=pcpc3hpak(ioff+il1:ioff+il2)
phys_mpi%pcpl3hrow(il1:il2)=pcpl3hpak(ioff+il1:ioff+il2)
phys_mpi%pcps3hrow(il1:il2)=pcps3hpak(ioff+il1:ioff+il2)
phys_mpi%pcpn3hrow(il1:il2)=pcpn3hpak(ioff+il1:ioff+il2)
phys_mpi%fdl3hrow (il1:il2)=fdl3hpak (ioff+il1:ioff+il2)
phys_mpi%fdlc3hrow(il1:il2)=fdlc3hpak(ioff+il1:ioff+il2)
phys_mpi%flg3hrow (il1:il2)=flg3hpak (ioff+il1:ioff+il2)
phys_mpi%fss3hrow (il1:il2)=fss3hpak (ioff+il1:ioff+il2)
phys_mpi%fssc3hrow(il1:il2)=fssc3hpak(ioff+il1:ioff+il2)
phys_mpi%fsd3hrow (il1:il2)=fsd3hpak (ioff+il1:ioff+il2)
phys_mpi%fsg3hrow (il1:il2)=fsg3hpak (ioff+il1:ioff+il2)
phys_mpi%fsgc3hrow(il1:il2)=fsgc3hpak(ioff+il1:ioff+il2)
phys_mpi%sq3hrow  (il1:il2)=sq3hpak  (ioff+il1:ioff+il2)
phys_mpi%st3hrow  (il1:il2)=st3hpak  (ioff+il1:ioff+il2)
phys_mpi%su3hrow  (il1:il2)=su3hpak  (ioff+il1:ioff+il2)
phys_mpi%sv3hrow  (il1:il2)=sv3hpak  (ioff+il1:ioff+il2)

phys_mpi%olr3hrow(il1:il2)  = olr3hpak(ioff+il1:ioff+il2)
phys_mpi%fsr3hrow(il1:il2)  = fsr3hpak(ioff+il1:ioff+il2)
phys_mpi%olrc3hrow(il1:il2) = olrc3hpak(ioff+il1:ioff+il2)
phys_mpi%fsrc3hrow(il1:il2) = fsrc3hpak(ioff+il1:ioff+il2)
phys_mpi%fso3hrow(il1:il2)  = fso3hpak(ioff+il1:ioff+il2)
phys_mpi%pwat3hrow(il1:il2) = pwat3hpak(ioff+il1:ioff+il2)
phys_mpi%clwt3hrow(il1:il2) = clwt3hpak(ioff+il1:ioff+il2)
phys_mpi%cict3hrow(il1:il2) = cict3hpak(ioff+il1:ioff+il2)
phys_mpi%pmsl3hrow(il1:il2) = pmsl3hpak(ioff+il1:ioff+il2)
!
!  * instantaneous variables for sampling
!
do i=il1,il2
  phys_mpi%swrol(i)    = swpal(ioff+i)
  phys_mpi%srhrol(i)     = srhpal(ioff+i)
  phys_mpi%pcprol(i)     = pcppal(ioff+i)
  phys_mpi%pcpnrol(i)    = pcpnpal(ioff+i)
  phys_mpi%pcpcrol(i)    = pcpcpal(ioff+i)
  phys_mpi%qfsirol(i)    = qfsipal(ioff+i)
  phys_mpi%qfnrol(i)     = qfnpal(ioff+i)
  phys_mpi%qfvfrol(i)    = qfvfpal(ioff+i)
  phys_mpi%ufsinstrol(i) = ufsinstpal(ioff+i)
  phys_mpi%vfsinstrol(i) = vfsinstpal(ioff+i)
  phys_mpi%hflirol(i)    = hflipal(ioff+i)
  phys_mpi%hfsirol(i)    = hfsipal(ioff+i)
  phys_mpi%fdlrol(i)     = fdlpal(ioff+i)
  phys_mpi%flgrol(i)     = flgpal(ioff+i)
  phys_mpi%fssrol(i)     = fsspal(ioff+i)
  phys_mpi%fsgrol(i)     = fsgpal(ioff+i)
  phys_mpi%fsscrol(i)    = fsscpal(ioff+i)
  phys_mpi%fsgcrol(i)    = fsgcpal(ioff+i)
  phys_mpi%fdlcrol(i)    = fdlcpal(ioff+i)
  phys_mpi%fsorol(i)     = fsopal(ioff+i)
  phys_mpi%fsrrol(i)     = fsrpal(ioff+i)
  phys_mpi%olrrol(i)     = olrpal(ioff+i)
  phys_mpi%olrcrol(i)    = olrcpal(ioff+i)
  phys_mpi%fsrcrol(i)    = fsrcpal(ioff+i)
  phys_mpi%pwatirol(i)   = pwatipal(ioff+i)
  phys_mpi%cldtrol(i)    = cldtpal(ioff+i)
  phys_mpi%clwtrol(i)    = clwtpal(ioff+i)
  phys_mpi%cictrol(i)    = cictpal(ioff+i)
  phys_mpi%baltrol(i)    = baltpal(ioff+i)
  phys_mpi%pmslirol(i)   = pmslipal(ioff+i)
  phys_mpi%cdcbrol(i)    = cdcbpal(ioff+i)
  phys_mpi%cscbrol(i)    = cscbpal(ioff+i)
  phys_mpi%gtrol(i)      = gtpal(ioff+i)
  phys_mpi%tcdrol(i)     = tcdpal(ioff+i)
  phys_mpi%bcdrol(i)     = bcdpal(ioff+i)
  phys_mpi%psrol(i)      = pspal(ioff+i)
  phys_mpi%strol(i)      = stpal(ioff+i)
  phys_mpi%surol(i)      = supal(ioff+i)
  phys_mpi%svrol(i)      = svpal(ioff+i)
end do ! i

do l = 1, ilev
  do i = il1, il2
    phys_mpi%dmcrol(i,l)  = dmcpal(i+ioff,l)
    phys_mpi%tarol(i,l)   = tapal(i+ioff,l)
    phys_mpi%uarol(i,l)   = uapal(i+ioff,l)
    phys_mpi%varol(i,l)   = vapal(i+ioff,l)
    phys_mpi%qarol(i,l)   = qapal(i+ioff,l)
    phys_mpi%rhrol(i,l)   = rhpal(i+ioff,l)
    phys_mpi%zgrol(i,l)   = zgpal(i+ioff,l)
    phys_mpi%rkhrol(i,l)  = rkhpal(i+ioff,l)
    phys_mpi%rkmrol(i,l)  = rkmpal(i+ioff,l)
    phys_mpi%rkqrol(i,l)  = rkqpal(i+ioff,l)

    phys_mpi%ttprol(i,l)  = ttppal(i+ioff,l)
    phys_mpi%ttpprol(i,l) = ttpppal(i+ioff,l)
    phys_mpi%ttpvrol(i,l) = ttpvpal(i+ioff,l)
    phys_mpi%ttplrol(i,l) = ttplpal(i+ioff,l)
    phys_mpi%ttpsrol(i,l) = ttpspal(i+ioff,l)
    phys_mpi%ttlcrol(i,l) = ttlcpal(i+ioff,l)
    phys_mpi%ttscrol(i,l) = ttscpal(i+ioff,l)
    phys_mpi%ttpcrol(i,l) = ttpcpal(i+ioff,l)
    phys_mpi%ttpmrol(i,l) = ttpmpal(i+ioff,l)

    phys_mpi%qtprol(i,l)  = qtppal(i+ioff,l)
    phys_mpi%qtpprol(i,l) = qtpppal(i+ioff,l)
    phys_mpi%qtpvrol(i,l) = qtpvpal(i+ioff,l)
    phys_mpi%qtpcrol(i,l) = qtpcpal(i+ioff,l)
    phys_mpi%qtpmrol(i,l) = qtpmpal(i+ioff,l)
  end do ! i
end do ! l

phys_mpi%anrot(il1:il2,:)=anpat(ioff+il1:ioff+il2,:)
phys_mpi%dpthrot(il1:il2,:)=dpthpat(ioff+il1:ioff+il2,:)
phys_mpi%drnrot(il1:il2,:)=drnpat(ioff+il1:ioff+il2,:)
phys_mpi%fnrot(il1:il2,:)=fnpat(ioff+il1:ioff+il2,:)
phys_mpi%mvrot(il1:il2,:)=mvpat(ioff+il1:ioff+il2,:)
phys_mpi%qavrot(il1:il2,:)=qavpat(ioff+il1:ioff+il2,:)
phys_mpi%rhonrot(il1:il2,:)=rhonpat(ioff+il1:ioff+il2,:)
phys_mpi%socirot(il1:il2,:)=socipat(ioff+il1:ioff+il2,:)
phys_mpi%tavrot(il1:il2,:)=tavpat(ioff+il1:ioff+il2,:)
phys_mpi%tbasrot(il1:il2,:)=tbaspat(ioff+il1:ioff+il2,:)
phys_mpi%tnrot(il1:il2,:)=tnpat(ioff+il1:ioff+il2,:)
phys_mpi%tpndrot(il1:il2,:)=tpndpat(ioff+il1:ioff+il2,:)
phys_mpi%ttrot(il1:il2,:)=ttpat(ioff+il1:ioff+il2,:)
phys_mpi%tvrot(il1:il2,:)=tvpat(ioff+il1:ioff+il2,:)
phys_mpi%wsnorot(il1:il2,:)=wsnopat(ioff+il1:ioff+il2,:)
phys_mpi%wvfrot(il1:il2,:)=wvfpat(ioff+il1:ioff+il2,:)
phys_mpi%wvlrot(il1:il2,:)=wvlpat(ioff+il1:ioff+il2,:)
phys_mpi%zpndrot(il1:il2,:)=zpndpat(ioff+il1:ioff+il2,:)
phys_mpi%refrot(il1:il2,:)=refpat(ioff+il1:ioff+il2,:)
phys_mpi%bcsnrot(il1:il2,:)=bcsnpat(ioff+il1:ioff+il2,:)
!
phys_mpi%farerot(il1:il2,:)=farepat(ioff+il1:ioff+il2,:)
phys_mpi%tsfsrot(il1:il2,:,:)=tsfspat(ioff+il1:ioff+il2,:,:)
#if defined (agcm_ctem)

      phys_mpi%rmatcrot  (il1:il2,:,:,:) = rmatcpat  (ioff+il1:ioff+il2,:,:,:)
      phys_mpi%rtctmrot  (il1:il2,:,:,:) = rtctmpat  (ioff+il1:ioff+il2,:,:,:)

      phys_mpi%cfcanrot  (il1:il2,:,:) = cfcanpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%zolncrot  (il1:il2,:,:) = zolncpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%ailcrot   (il1:il2,:,:) = ailcpat   (ioff+il1:ioff+il2,:,:)
      phys_mpi%cmascrot  (il1:il2,:,:) = cmascpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%calvcrot  (il1:il2,:,:) = calvcpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%calicrot  (il1:il2,:,:) = calicpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%paicrot   (il1:il2,:,:) = paicpat   (ioff+il1:ioff+il2,:,:)
      phys_mpi%slaicrot  (il1:il2,:,:) = slaicpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%fcancrot  (il1:il2,:,:) = fcancpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%todfcrot  (il1:il2,:,:) = todfcpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%ailcgrot  (il1:il2,:,:) = ailcgpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%slairot   (il1:il2,:,:) = slaipat   (ioff+il1:ioff+il2,:,:)

      phys_mpi%fsnowrtl  (il1:il2,:)     = fsnowptl  (ioff+il1:ioff+il2,:)
      phys_mpi%tcanortl  (il1:il2,:)     = tcanoptl  (ioff+il1:ioff+il2,:)
      phys_mpi%tcansrtl  (il1:il2,:)     = tcansptl  (ioff+il1:ioff+il2,:)
      phys_mpi%tartl     (il1:il2,:)     = taptl     (ioff+il1:ioff+il2,:)
      phys_mpi%cfluxcsrot(il1:il2,:)     = cfluxcspat(ioff+il1:ioff+il2,:)
      phys_mpi%cfluxcgrot(il1:il2,:)     = cfluxcgpat(ioff+il1:ioff+il2,:)
      phys_mpi%co2cg1rot (il1:il2,:,:)   = co2cg1pat (ioff+il1:ioff+il2,:,:)
      phys_mpi%co2cg2rot (il1:il2,:,:)   = co2cg2pat (ioff+il1:ioff+il2,:,:)
      phys_mpi%co2cs1rot (il1:il2,:,:)   = co2cs1pat (ioff+il1:ioff+il2,:,:)
      phys_mpi%co2cs2rot (il1:il2,:,:)   = co2cs2pat (ioff+il1:ioff+il2,:,:)
      phys_mpi%ancgrtl   (il1:il2,:,:)   = ancgptl   (ioff+il1:ioff+il2,:,:)
      phys_mpi%ancsrtl   (il1:il2,:,:)   = ancsptl   (ioff+il1:ioff+il2,:,:)
      phys_mpi%rmlcgrtl  (il1:il2,:,:)   = rmlcgptl  (ioff+il1:ioff+il2,:,:)
      phys_mpi%rmlcsrtl  (il1:il2,:,:)   = rmlcsptl  (ioff+il1:ioff+il2,:,:)

      phys_mpi%tbarrtl   (il1:il2,:,:)   = tbarptl   (ioff+il1:ioff+il2,:,:)
      phys_mpi%tbarcrtl  (il1:il2,:,:)   = tbarcptl  (ioff+il1:ioff+il2,:,:)
      phys_mpi%tbarcsrtl (il1:il2,:,:)   = tbarcsptl (ioff+il1:ioff+il2,:,:)
      phys_mpi%tbargrtl  (il1:il2,:,:)   = tbargptl  (ioff+il1:ioff+il2,:,:)
      phys_mpi%tbargsrtl (il1:il2,:,:)   = tbargsptl (ioff+il1:ioff+il2,:,:)
      phys_mpi%thliqcrtl (il1:il2,:,:)   = thliqcptl (ioff+il1:ioff+il2,:,:)
      phys_mpi%thliqgrtl (il1:il2,:,:)   = thliqgptl (ioff+il1:ioff+il2,:,:)
      phys_mpi%thicecrtl (il1:il2,:,:)   = thicecptl (ioff+il1:ioff+il2,:,:)
!
!     * invariant.
!
      phys_mpi%wetfrow   (il1:il2)       = wetfpak   (ioff+il1:ioff+il2)
      phys_mpi%wetsrow   (il1:il2)       = wetspak   (ioff+il1:ioff+il2)
      phys_mpi%lghtrow   (il1:il2)       = lghtpak   (ioff+il1:ioff+il2)
!
!     * time varying.
!
      phys_mpi%soilcrot  (il1:il2,:,:)   = soilcpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%litrcrot  (il1:il2,:,:)   = litrcpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%rootcrot  (il1:il2,:,:)   = rootcpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%stemcrot  (il1:il2,:,:)   = stemcpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%gleafcrot (il1:il2,:,:)   = gleafcpat (ioff+il1:ioff+il2,:,:)
      phys_mpi%bleafcrot (il1:il2,:,:)   = bleafcpat (ioff+il1:ioff+il2,:,:)
      phys_mpi%fallhrot  (il1:il2,:,:)   = fallhpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%posphrot  (il1:il2,:,:)   = posphpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%leafsrot  (il1:il2,:,:)   = leafspat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%growtrot  (il1:il2,:,:)   = growtpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%lastrrot  (il1:il2,:,:)   = lastrpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%lastsrot  (il1:il2,:,:)   = lastspat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%thisylrot (il1:il2,:,:)   = thisylpat (ioff+il1:ioff+il2,:,:)
      phys_mpi%stemhrot  (il1:il2,:,:)   = stemhpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%roothrot  (il1:il2,:,:)   = roothpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%tempcrot  (il1:il2,:,:)   = tempcpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%ailcbrot  (il1:il2,:,:)   = ailcbpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%bmasvrot  (il1:il2,:,:)   = bmasvpat  (ioff+il1:ioff+il2,:,:)
      phys_mpi%veghrot   (il1:il2,:,:)   = veghpat   (ioff+il1:ioff+il2,:,:)
      phys_mpi%rootdrot  (il1:il2,:,:)   = rootdpat  (ioff+il1:ioff+il2,:,:)
!
      phys_mpi%prefrot   (il1:il2,:,:)   = prefpat   (ioff+il1:ioff+il2,:,:)
      phys_mpi%newfrot   (il1:il2,:,:)   = newfpat   (ioff+il1:ioff+il2,:,:)
!
      phys_mpi%cvegrot   (il1:il2,:)     = cvegpat   (ioff+il1:ioff+il2,:)
      phys_mpi%cdebrot   (il1:il2,:)     = cdebpat   (ioff+il1:ioff+il2,:)
      phys_mpi%chumrot   (il1:il2,:)     = chumpat   (ioff+il1:ioff+il2,:)
      phys_mpi%fcolrot   (il1:il2,:)     = fcolpat   (ioff+il1:ioff+il2,:)
!
!     * ctem diagnostic output fields.
!     * NOTE THAT SAMPLED FIELDS DON'T HAVE TO BE
!     * unpacked since they are zeroed out in
!     * sfcproc2 prior to accumulation over tiles !
!
      phys_mpi%cfnprow(il1:il2) = cfnppak(ioff+il1:ioff+il2)
      phys_mpi%cfnerow(il1:il2) = cfnepak(ioff+il1:ioff+il2)
      phys_mpi%cfrvrow(il1:il2) = cfrvpak(ioff+il1:ioff+il2)
      phys_mpi%cfgprow(il1:il2) = cfgppak(ioff+il1:ioff+il2)
      phys_mpi%cfnbrow(il1:il2) = cfnbpak(ioff+il1:ioff+il2)
      phys_mpi%cffvrow(il1:il2) = cffvpak(ioff+il1:ioff+il2)
      phys_mpi%cffdrow(il1:il2) = cffdpak(ioff+il1:ioff+il2)
      phys_mpi%cflvrow(il1:il2) = cflvpak(ioff+il1:ioff+il2)
      phys_mpi%cfldrow(il1:il2) = cfldpak(ioff+il1:ioff+il2)
      phys_mpi%cflhrow(il1:il2) = cflhpak(ioff+il1:ioff+il2)
      phys_mpi%cbrnrow(il1:il2) = cbrnpak(ioff+il1:ioff+il2)
      phys_mpi%cfrhrow(il1:il2) = cfrhpak(ioff+il1:ioff+il2)
      phys_mpi%cfhtrow(il1:il2) = cfhtpak(ioff+il1:ioff+il2)
      phys_mpi%cflfrow(il1:il2) = cflfpak(ioff+il1:ioff+il2)
      phys_mpi%cfrdrow(il1:il2) = cfrdpak(ioff+il1:ioff+il2)
      phys_mpi%cfrgrow(il1:il2) = cfrgpak(ioff+il1:ioff+il2)
      phys_mpi%cfrmrow(il1:il2) = cfrmpak(ioff+il1:ioff+il2)
      phys_mpi%cfnlrow(il1:il2) = cfnlpak(ioff+il1:ioff+il2)
      phys_mpi%cfnsrow(il1:il2) = cfnspak(ioff+il1:ioff+il2)
      phys_mpi%cfnrrow(il1:il2) = cfnrpak(ioff+il1:ioff+il2)
      phys_mpi%ch4hrow(il1:il2) = ch4hpak(ioff+il1:ioff+il2)
      phys_mpi%ch4nrow(il1:il2) = ch4npak(ioff+il1:ioff+il2)
      phys_mpi%wfrarow(il1:il2) = wfrapak(ioff+il1:ioff+il2)
      phys_mpi%cw1drow(il1:il2) = cw1dpak(ioff+il1:ioff+il2)
      phys_mpi%cw2drow(il1:il2) = cw2dpak(ioff+il1:ioff+il2)
      phys_mpi%fcolrow(il1:il2) = fcolpak(ioff+il1:ioff+il2)

!
! instantaneous output (used for subdaily output)
!
      phys_mpi%cfgprol(il1:il2) = cfgppal(ioff+il1:ioff+il2)
      phys_mpi%cfrvrol(il1:il2) = cfrvpal(ioff+il1:ioff+il2)
      phys_mpi%cfrhrol(il1:il2) = cfrhpal(ioff+il1:ioff+il2)
      phys_mpi%cfrdrol(il1:il2) = cfrdpal(ioff+il1:ioff+il2)

#endif
#if defined explvol
!
!     * explosive volcano fields.
!
      phys_mpi%vtaurow(il1:il2) = vtaupak(ioff+il1:ioff+il2)
      phys_mpi%vtaurol(il1:il2) = vtaupal(ioff+il1:ioff+il2)
      phys_mpi%troprow(il1:il2) = troppak(ioff+il1:ioff+il2)
      phys_mpi%troprol(il1:il2) = troppal(ioff+il1:ioff+il2)

      do ib = 1, nbs
         do l = 1, levsa
	   do i = il1, il2
	      phys_mpi%sw_ext_sa_row(i,l,ib) = sw_ext_sa_pak(ioffz+il1z,l,ib)
	      phys_mpi%sw_ext_sa_rol(i,l,ib) = sw_ext_sa_pal(ioffz+il1z,l,ib)
	      phys_mpi%sw_ssa_sa_row(i,l,ib) = sw_ssa_sa_pak(ioffz+il1z,l,ib)
	      phys_mpi%sw_ssa_sa_rol(i,l,ib) = sw_ssa_sa_pal(ioffz+il1z,l,ib)
	      phys_mpi%sw_g_sa_row(i,l,ib)   = sw_g_sa_pak(ioffz+il1z,l,ib)
	      phys_mpi%sw_g_sa_rol(i,l,ib)   = sw_g_sa_pal(ioffz+il1z,l,ib)
            end do ! i
         end do ! l
      end do ! ib

      do ib = 1, nbl
         do l = 1, levsa
	    do i = il1, il2
	      phys_mpi%lw_ext_sa_row(i,l,ib) = lw_ext_sa_pak(ioffz+il1z,l,ib)
	      phys_mpi%lw_ext_sa_rol(i,l,ib) = lw_ext_sa_pal(ioffz+il1z,l,ib)
	      phys_mpi%lw_ssa_sa_row(i,l,ib) = lw_ssa_sa_pak(ioffz+il1z,l,ib)
	      phys_mpi%lw_ssa_sa_rol(i,l,ib) = lw_ssa_sa_pal(ioffz+il1z,l,ib)
	      phys_mpi%lw_g_sa_row(i,l,ib)   = lw_g_sa_pak(ioffz+il1z,l,ib)
	      phys_mpi%lw_g_sa_rol(i,l,ib)   = lw_g_sa_pal(ioffz+il1z,l,ib)
            end do ! i
         end do ! l
      end do ! ib

      do l = 1, levsa
	 do i = il1, il2
	    phys_mpi%w055_ext_sa_row(i,l) = w055_ext_sa_pak(ioffz+il1z,l)
	    phys_mpi%w055_ext_sa_rol(i,l) = w055_ext_sa_pal(ioffz+il1z,l)
	    phys_mpi%w110_ext_sa_row(i,l) = w110_ext_sa_pak(ioffz+il1z,l)
	    phys_mpi%w110_ext_sa_rol(i,l) = w110_ext_sa_pal(ioffz+il1z,l)
	    phys_mpi%pressure_sa_row(i,l) = pressure_sa_pak(ioffz+il1z,l)
	    phys_mpi%pressure_sa_rol(i,l) = pressure_sa_pal(ioffz+il1z,l)
         end do ! i
      end do ! l

      do i = il1, il2
         phys_mpi%w055_vtau_sa_row(i) = w055_vtau_sa_pak(ioff+i)
         phys_mpi%w055_vtau_sa_rol(i) = w055_vtau_sa_pal(ioff+i)
         phys_mpi%w110_vtau_sa_row(i) = w110_vtau_sa_pak(ioff+i)
         phys_mpi%w110_vtau_sa_rol(i) = w110_vtau_sa_pal(ioff+i)
      end do ! i

      do l = 1, ilev
         do i = il1, il2
            phys_mpi%w055_ext_gcm_sa_row(i,l) = w055_ext_gcm_sa_pak(ioff+i,l)
            phys_mpi%w055_ext_gcm_sa_rol(i,l) = w055_ext_gcm_sa_pal(ioff+i,l)
            phys_mpi%w110_ext_gcm_sa_row(i,l) = w110_ext_gcm_sa_pak(ioff+i,l)
            phys_mpi%w110_ext_gcm_sa_rol(i,l) = w110_ext_gcm_sa_pal(ioff+i,l)
         end do ! i
      end do ! l

#endif
!
!     * lakes fields.
!
do i=il1,il2
  phys_mpi%blakrow(i) = blakpak(ioff+i)
  phys_mpi%hlakrow(i) = hlakpak(ioff+i)
  phys_mpi%ldmxrow(i) = ldmxpak(ioff+i)
  phys_mpi%llakrow(i) = llakpak(ioff+i)
  phys_mpi%lrimrow(i) = lrimpak(ioff+i)
  phys_mpi%lrinrow(i) = lrinpak(ioff+i)
  phys_mpi%luimrow(i) = luimpak(ioff+i)
  phys_mpi%luinrow(i) = luinpak(ioff+i)
  phys_mpi%lzicrow(i) = lzicpak(ioff+i)
#if defined (cslm)
        phys_mpi%delurow(i) = delupak(ioff+i)
        phys_mpi%dtmprow(i) = dtmppak(ioff+i)
        phys_mpi%expwrow(i) = expwpak(ioff+i)
        phys_mpi%gredrow(i) = gredpak(ioff+i)
        phys_mpi%nlklrow(i) = nlklpak(ioff+i)
        phys_mpi%rhomrow(i) = rhompak(ioff+i)
        phys_mpi%t0lkrow(i) = t0lkpak(ioff+i)
        phys_mpi%tkelrow(i) = tkelpak(ioff+i)
        phys_mpi%flglrow(i) = flglpak(ioff+i)
        phys_mpi%fnlrow (i) = fnlpak (ioff+i)
        phys_mpi%fsglrow(i) = fsglpak(ioff+i)
        phys_mpi%hfclrow(i) = hfclpak(ioff+i)
        phys_mpi%hfllrow(i) = hfllpak(ioff+i)
        phys_mpi%hfslrow(i) = hfslpak(ioff+i)
        phys_mpi%hmflrow(i) = hmflpak(ioff+i)
        phys_mpi%pilrow (i) = pilpak (ioff+i)
        phys_mpi%qflrow (i) = qflpak (ioff+i)
!
        do l=1,nlklm
          phys_mpi%tlakrow(i,l) = tlakpak(ioff+i,l)
        end do
#endif
#if defined (flake)
        phys_mpi%lshprow(i) = lshppak(ioff+i)
        phys_mpi%ltavrow(i) = ltavpak(ioff+i)
        phys_mpi%lticrow(i) = lticpak(ioff+i)
        phys_mpi%ltmxrow(i) = ltmxpak(ioff+i)
        phys_mpi%ltsnrow(i) = ltsnpak(ioff+i)
        phys_mpi%ltwbrow(i) = ltwbpak(ioff+i)
        phys_mpi%lzsnrow(i) = lzsnpak(ioff+i)
#endif
end do
!
!     * emission fields.
!
do i=il1,il2
  phys_mpi%eostrow(i) = eostpak(ioff+i)
  phys_mpi%eostrol(i) = eostpal(ioff+i)
  !
  phys_mpi%escvrow(i) = escvpak(ioff+i)
  phys_mpi%ehcvrow(i) = ehcvpak(ioff+i)
  phys_mpi%esevrow(i) = esevpak(ioff+i)
  phys_mpi%ehevrow(i) = ehevpak(ioff+i)
end do
#if defined transient_aerosol_emissions
      do l=1,levwf
      do i=il1,il2
        phys_mpi%fbbcrow(i,l) = fbbcpak(ioff+i,l)
        phys_mpi%fbbcrol(i,l) = fbbcpal(ioff+i,l)
      end do
      end do
      do l=1,levair
      do i=il1,il2
        phys_mpi%fairrow(i,l) = fairpak(ioff+i,l)
        phys_mpi%fairrol(i,l) = fairpal(ioff+i,l)
      end do
      end do
#if defined emists
      do i=il1,il2
        phys_mpi%sairrow(i) = sairpak(ioff+i)
        phys_mpi%ssfcrow(i) = ssfcpak(ioff+i)
        phys_mpi%sbiorow(i) = sbiopak(ioff+i)
        phys_mpi%sshirow(i) = sshipak(ioff+i)
        phys_mpi%sstkrow(i) = sstkpak(ioff+i)
        phys_mpi%sfirrow(i) = sfirpak(ioff+i)
        phys_mpi%sairrol(i) = sairpal(ioff+i)
        phys_mpi%ssfcrol(i) = ssfcpal(ioff+i)
        phys_mpi%sbiorol(i) = sbiopal(ioff+i)
        phys_mpi%sshirol(i) = sshipal(ioff+i)
        phys_mpi%sstkrol(i) = sstkpal(ioff+i)
        phys_mpi%sfirrol(i) = sfirpal(ioff+i)
        phys_mpi%oairrow(i) = oairpak(ioff+i)
        phys_mpi%osfcrow(i) = osfcpak(ioff+i)
        phys_mpi%obiorow(i) = obiopak(ioff+i)
        phys_mpi%oshirow(i) = oshipak(ioff+i)
        phys_mpi%ostkrow(i) = ostkpak(ioff+i)
        phys_mpi%ofirrow(i) = ofirpak(ioff+i)
        phys_mpi%oairrol(i) = oairpal(ioff+i)
        phys_mpi%osfcrol(i) = osfcpal(ioff+i)
        phys_mpi%obiorol(i) = obiopal(ioff+i)
        phys_mpi%oshirol(i) = oshipal(ioff+i)
        phys_mpi%ostkrol(i) = ostkpal(ioff+i)
        phys_mpi%ofirrol(i) = ofirpal(ioff+i)
        phys_mpi%bairrow(i) = bairpak(ioff+i)
        phys_mpi%bsfcrow(i) = bsfcpak(ioff+i)
        phys_mpi%bbiorow(i) = bbiopak(ioff+i)
        phys_mpi%bshirow(i) = bshipak(ioff+i)
        phys_mpi%bstkrow(i) = bstkpak(ioff+i)
        phys_mpi%bfirrow(i) = bfirpak(ioff+i)
        phys_mpi%bairrol(i) = bairpal(ioff+i)
        phys_mpi%bsfcrol(i) = bsfcpal(ioff+i)
        phys_mpi%bbiorol(i) = bbiopal(ioff+i)
        phys_mpi%bshirol(i) = bshipal(ioff+i)
        phys_mpi%bstkrol(i) = bstkpal(ioff+i)
        phys_mpi%bfirrol(i) = bfirpal(ioff+i)
      end do
#endif
#endif
#if (defined(pla) && defined(pfrc))
      do i=il1,il2
        phys_mpi%bcdpfrow(i) = bcdpfpak(ioff+i)
        phys_mpi%bcdpfrol(i) = bcdpfpal(ioff+i)
      end do
      do l=1,ilev
      do i=il1,il2
        phys_mpi%amldfrow(i,l) = amldfpak(ioff+i,l)
        phys_mpi%amldfrol(i,l) = amldfpal(ioff+i,l)
        phys_mpi%reamfrow(i,l) = reamfpak(ioff+i,l)
        phys_mpi%reamfrol(i,l) = reamfpal(ioff+i,l)
        phys_mpi%veamfrow(i,l) = veamfpak(ioff+i,l)
        phys_mpi%veamfrol(i,l) = veamfpal(ioff+i,l)
        phys_mpi%fr1frow (i,l) = fr1fpak (ioff+i,l)
        phys_mpi%fr1frol (i,l) = fr1fpal (ioff+i,l)
        phys_mpi%fr2frow (i,l) = fr2fpak (ioff+i,l)
        phys_mpi%fr2frol (i,l) = fr2fpal (ioff+i,l)
        phys_mpi%ssldfrow(i,l) = ssldfpak(ioff+i,l)
        phys_mpi%ssldfrol(i,l) = ssldfpal(ioff+i,l)
        phys_mpi%ressfrow(i,l) = ressfpak(ioff+i,l)
        phys_mpi%ressfrol(i,l) = ressfpal(ioff+i,l)
        phys_mpi%vessfrow(i,l) = vessfpak(ioff+i,l)
        phys_mpi%vessfrol(i,l) = vessfpal(ioff+i,l)
        phys_mpi%dsldfrow(i,l) = dsldfpak(ioff+i,l)
        phys_mpi%dsldfrol(i,l) = dsldfpal(ioff+i,l)
        phys_mpi%redsfrow(i,l) = redsfpak(ioff+i,l)
        phys_mpi%redsfrol(i,l) = redsfpal(ioff+i,l)
        phys_mpi%vedsfrow(i,l) = vedsfpak(ioff+i,l)
        phys_mpi%vedsfrol(i,l) = vedsfpal(ioff+i,l)
        phys_mpi%bcldfrow(i,l) = bcldfpak(ioff+i,l)
        phys_mpi%bcldfrol(i,l) = bcldfpal(ioff+i,l)
        phys_mpi%rebcfrow(i,l) = rebcfpak(ioff+i,l)
        phys_mpi%rebcfrol(i,l) = rebcfpal(ioff+i,l)
        phys_mpi%vebcfrow(i,l) = vebcfpak(ioff+i,l)
        phys_mpi%vebcfrol(i,l) = vebcfpal(ioff+i,l)
        phys_mpi%ocldfrow(i,l) = ocldfpak(ioff+i,l)
        phys_mpi%ocldfrol(i,l) = ocldfpal(ioff+i,l)
        phys_mpi%reocfrow(i,l) = reocfpak(ioff+i,l)
        phys_mpi%reocfrol(i,l) = reocfpal(ioff+i,l)
        phys_mpi%veocfrow(i,l) = veocfpak(ioff+i,l)
        phys_mpi%veocfrol(i,l) = veocfpal(ioff+i,l)
        phys_mpi%zcdnfrow(i,l) = zcdnfpak(ioff+i,l)
        phys_mpi%zcdnfrol(i,l) = zcdnfpal(ioff+i,l)
        phys_mpi%bcicfrow(i,l) = bcicfpak(ioff+i,l)
        phys_mpi%bcicfrol(i,l) = bcicfpal(ioff+i,l)
      end do
      end do
#endif
!
!     * tracer arrays.
!
do n=1,ntrac
  do i=il1,il2
    phys_mpi%xfsrow (i,n) = xfspak (ioff+i,n)
    phys_mpi%xsfxrol(i,n) = xsfxpal(ioff+i,n)
    phys_mpi%xsfxrow(i,n) = xsfxpak(ioff+i,n)
    phys_mpi%xsrfrow(i,n) = xsrfpak(ioff+i,n)
    phys_mpi%xsrfrol(i,n) = xsrfpal(ioff+i,n)
    phys_mpi%xtviros(i,n) = xtvipas(ioff+i,n)
    phys_mpi%xtvirow(i,n) = xtvipak(ioff+i,n)
    phys_mpi%xtvirom(i,n) = xtvipam(ioff+i,n)
    phys_mpi%xtpfrom(i,n) = xtpfpam(ioff+i,n)
    phys_mpi%xtphrom(i,n) = xtphpam(ioff+i,n)
    phys_mpi%xtptrom(i,n) = xtptpam(ioff+i,n)
  end do
  do l=1,ilev
    do i=il1,il2
      phys_mpi%xwf0rol(i,l,n) = xwf0pal(ioff+i,l,n)
      phys_mpi%xwfmrol(i,l,n) = xwfmpal(ioff+i,l,n)
    end do
  end do
end do
!
do l=1,levox
  do i=il1,il2
    phys_mpi%h2o2rol(i,l) = h2o2pal(ioff+i,l)
    phys_mpi%h2o2row(i,l) = h2o2pak(ioff+i,l)
    phys_mpi%hno3rol(i,l) = hno3pal(ioff+i,l)
    phys_mpi%hno3row(i,l) = hno3pak(ioff+i,l)
    phys_mpi%nh3rol (i,l) = nh3pal (ioff+i,l)
    phys_mpi%nh3row (i,l) = nh3pak (ioff+i,l)
    phys_mpi%nh4rol (i,l) = nh4pal (ioff+i,l)
    phys_mpi%nh4row (i,l) = nh4pak (ioff+i,l)
    phys_mpi%no3rol (i,l) = no3pal (ioff+i,l)
    phys_mpi%no3row (i,l) = no3pak (ioff+i,l)
    phys_mpi%o3rol  (i,l) = o3pal  (ioff+i,l)
    phys_mpi%o3row  (i,l) = o3pak  (ioff+i,l)
    phys_mpi%ohrol  (i,l) = ohpal  (ioff+i,l)
    phys_mpi%ohrow  (i,l) = ohpak  (ioff+i,l)
  end do
end do

do l=1,ilev
  do i=il1,il2
    phys_mpi%tbndrol(i,l) = tbndpal(ioff+i,l)
    phys_mpi%tbndrow(i,l) = tbndpak(ioff+i,l)
    phys_mpi%ea55rol(i,l) = ea55pal(ioff+i,l)
    phys_mpi%ea55row(i,l) = ea55pak(ioff+i,l)
    phys_mpi%rkmrow (i,l) = rkmpak (ioff+i,l)
    phys_mpi%rkhrow (i,l) = rkhpak (ioff+i,l)
    phys_mpi%rkqrow (i,l) = rkqpak (ioff+i,l)
  end do
end do
!
do l = 1, 4
  do i=il1,il2
    phys_mpi%iseedrow(i,l) = iseedpak(ioff+i,l)
  end do ! i
end do ! l
!
do i=il1,il2
  phys_mpi%spotrow(i) = spotpak(ioff+i)
  phys_mpi%st01row(i) = st01pak(ioff+i)
  phys_mpi%st02row(i) = st02pak(ioff+i)
  phys_mpi%st03row(i) = st03pak(ioff+i)
  phys_mpi%st04row(i) = st04pak(ioff+i)
  phys_mpi%st06row(i) = st06pak(ioff+i)
  phys_mpi%st13row(i) = st13pak(ioff+i)
  phys_mpi%st14row(i) = st14pak(ioff+i)
  phys_mpi%st15row(i) = st15pak(ioff+i)
  phys_mpi%st16row(i) = st16pak(ioff+i)
  phys_mpi%st17row(i) = st17pak(ioff+i)
  phys_mpi%suz0row(i) = suz0pak(ioff+i)
  phys_mpi%suz0rol(i) = suz0pal(ioff+i)
  phys_mpi%pdsfrow(i) = pdsfpak(ioff+i)
  phys_mpi%pdsfrol(i) = pdsfpal(ioff+i)
end do
!
!     * conditional arrays.
!
#if defined rad_flux_profs
      do l = 1, ilev+2
         do i = il1, il2
            phys_mpi%fsaurow(i,l) = fsaupak(ioff+i,l)
            phys_mpi%fsadrow(i,l) = fsadpak(ioff+i,l)
            phys_mpi%flaurow(i,l) = flaupak(ioff+i,l)
            phys_mpi%fladrow(i,l) = fladpak(ioff+i,l)
            phys_mpi%fscurow(i,l) = fscupak(ioff+i,l)
            phys_mpi%fscdrow(i,l) = fscdpak(ioff+i,l)
            phys_mpi%flcurow(i,l) = flcupak(ioff+i,l)
            phys_mpi%flcdrow(i,l) = flcdpak(ioff+i,l)
         end do ! i
      end do ! l
#endif
do l = 1, ilev+2
  do i = il1, il2
    phys_mpi%fsaurol(i,l) = fsaupal(ioff+i,l)
    phys_mpi%fsadrol(i,l) = fsadpal(ioff+i,l)
    phys_mpi%flaurol(i,l) = flaupal(ioff+i,l)
    phys_mpi%fladrol(i,l) = fladpal(ioff+i,l)
    phys_mpi%fscurol(i,l) = fscupal(ioff+i,l)
    phys_mpi%fscdrol(i,l) = fscdpal(ioff+i,l)
    phys_mpi%flcurol(i,l) = flcupal(ioff+i,l)
    phys_mpi%flcdrol(i,l) = flcdpal(ioff+i,l)
  end do ! i
end do ! l

#if defined radforce

      !--- upward and downward all-sky and clear-sky fluxes
      phys_mpi%fsaurow_r(il1:il2,1:ilev+2,1:nrfp) = &
           fsaupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%fsadrow_r(il1:il2,1:ilev+2,1:nrfp) = &
           fsadpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%flaurow_r(il1:il2,1:ilev+2,1:nrfp) = &
           flaupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%fladrow_r(il1:il2,1:ilev+2,1:nrfp) = &
           fladpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%fscurow_r(il1:il2,1:ilev+2,1:nrfp) = &
           fscupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%fscdrow_r(il1:il2,1:ilev+2,1:nrfp) = &
           fscdpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%flcurow_r(il1:il2,1:ilev+2,1:nrfp) = &
           flcupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%flcdrow_r(il1:il2,1:ilev+2,1:nrfp) = &
           flcdpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)

      phys_mpi%fsaurol_r(il1:il2,1:ilev+2,1:nrfp) = &
           fsaupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%fsadrol_r(il1:il2,1:ilev+2,1:nrfp) = &
           fsadpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%flaurol_r(il1:il2,1:ilev+2,1:nrfp) = &
           flaupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%fladrol_r(il1:il2,1:ilev+2,1:nrfp) = &
           fladpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%fscurol_r(il1:il2,1:ilev+2,1:nrfp) = &
           fscupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%fscdrol_r(il1:il2,1:ilev+2,1:nrfp) = &
           fscdpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%flcurol_r(il1:il2,1:ilev+2,1:nrfp) = &
           flcupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
      phys_mpi%flcdrol_r(il1:il2,1:ilev+2,1:nrfp) = &
           flcdpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)

      !--- temperature perturbation (t_* - t_o) for each perturbation
      phys_mpi%rdtrow_r (il1:il2,1:ilev,1:nrfp) = &
           rdtpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
      phys_mpi%rdtrol_r (il1:il2,1:ilev,1:nrfp) = &
           rdtpal_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
      phys_mpi%rdtrom_r (il1:il2,1:ilev,1:nrfp) = &
           rdtpam_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)

      !--- heating rates for each perturbation
      phys_mpi%hrsrow_r (il1:il2,1:ilev,1:nrfp) = &
           hrspak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
      phys_mpi%hrlrow_r (il1:il2,1:ilev,1:nrfp) = &
           hrlpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)

      phys_mpi%hrscrow_r (il1:il2,1:ilev,1:nrfp) = &
           hrscpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
      phys_mpi%hrlcrow_r (il1:il2,1:ilev,1:nrfp) = &
           hrlcpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)

      !--- surface fluxes from secondary radiation calls
      phys_mpi%csbrol_r(il1:il2,1:nrfp)  = csbpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%fsgrol_r(il1:il2,1:nrfp)  = fsgpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%fssrol_r(il1:il2,1:nrfp)  = fsspal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%fsscrol_r(il1:il2,1:nrfp) = fsscpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%clbrol_r(il1:il2,1:nrfp)  = clbpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%flgrol_r(il1:il2,1:nrfp)  = flgpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%fdlrol_r(il1:il2,1:nrfp)  = fdlpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%fdlcrol_r(il1:il2,1:nrfp) = fdlcpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%fsrrol_r(il1:il2,1:nrfp)  = fsrpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%fsrcrol_r(il1:il2,1:nrfp) = fsrcpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%fsorol_r(il1:il2,1:nrfp)  = fsopal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%olrrol_r(il1:il2,1:nrfp)  = olrpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%olrcrol_r(il1:il2,1:nrfp) = olrcpal_r(ioff+il1:ioff+il2,1:nrfp)
      phys_mpi%fslorol_r(il1:il2,1:nrfp) = fslopal_r(ioff+il1:ioff+il2,1:nrfp)

      do m = 1, im
       phys_mpi%csbrot_r(il1:il2,m,1:nrfp) = csbpat_r(ioff+il1:ioff+il2,m,1:nrfp)
       phys_mpi%clbrot_r(il1:il2,m,1:nrfp) = clbpat_r(ioff+il1:ioff+il2,m,1:nrfp)
       phys_mpi%fsgrot_r(il1:il2,m,1:nrfp) = fsgpat_r(ioff+il1:ioff+il2,m,1:nrfp)
       phys_mpi%flgrot_r(il1:il2,m,1:nrfp) = flgpat_r(ioff+il1:ioff+il2,m,1:nrfp)
      end do ! m

      !--- vertical level index of tropopause height
      phys_mpi%kthrol(il1:il2) = kthpal(ioff+il1:ioff+il2)
#endif
#if defined qconsav
      do i=il1,il2
          phys_mpi%qaddrow(i,1) = qaddpak(ioff+i,1)
          phys_mpi%qaddrow(i,2) = qaddpak(ioff+i,2)
          phys_mpi%qtphrow(i,1) = qtphpak(ioff+i,1)
          phys_mpi%qtphrow(i,2) = qtphpak(ioff+i,2)
      end do
#endif
!
do l=1,ilev
  do i=il1,il2
#if defined tprhs
          phys_mpi%ttprow (i,l) = ttppak (ioff+i,l)
#endif
#if defined qprhs
          phys_mpi%qtprow (i,l) = qtppak (ioff+i,l)
#endif
#if defined uprhs
          phys_mpi%utprow (i,l) = utppak (ioff+i,l)
#endif
#if defined vrphs
          phys_mpi%vtprow (i,l) = vtppak (ioff+i,l)
#endif
#if defined qconsav
          phys_mpi%qtpfrow(i,l) = qtpfpak(ioff+i,l)
#endif
#if defined tprhsc
          phys_mpi%ttpcrow(i,l) = ttpcpak(ioff+i,l)
          phys_mpi%ttpkrow(i,l) = ttpkpak(ioff+i,l)
          phys_mpi%ttpmrow(i,l) = ttpmpak(ioff+i,l)
          phys_mpi%ttpnrow(i,l) = ttpnpak(ioff+i,l)
          phys_mpi%ttpprow(i,l) = ttpppak(ioff+i,l)
          phys_mpi%ttpvrow(i,l) = ttpvpak(ioff+i,l)
#endif
#if (defined (tprhsc) || defined (radforce))
          phys_mpi%ttplrow(i,l) = ttplpak(ioff+i,l)
          phys_mpi%ttpsrow(i,l) = ttpspak(ioff+i,l)
          phys_mpi%ttscrow(i,l) = ttscpak(ioff+i,l)
          phys_mpi%ttlcrow(i,l) = ttlcpak(ioff+i,l)
#endif
#if defined qprhsc
          phys_mpi%qtpcrow(i,l) = qtpcpak(ioff+i,l)
          phys_mpi%qtpmrow(i,l) = qtpmpak(ioff+i,l)
          phys_mpi%qtpprow(i,l) = qtpppak(ioff+i,l)
          phys_mpi%qtpvrow(i,l) = qtpvpak(ioff+i,l)
#endif
#if defined uprhsc
          phys_mpi%utpcrow(i,l) = utpcpak(ioff+i,l)
          phys_mpi%utpgrow(i,l) = utpgpak(ioff+i,l)
          phys_mpi%utpnrow(i,l) = utpnpak(ioff+i,l)
          phys_mpi%utpsrow(i,l) = utpspak(ioff+i,l)
          phys_mpi%utpvrow(i,l) = utpvpak(ioff+i,l)
#endif
#if defined vrphsc
          phys_mpi%vtpcrow(i,l) = vtpcpak(ioff+i,l)
          phys_mpi%vtpgrow(i,l) = vtpgpak(ioff+i,l)
          phys_mpi%vtpnrow(i,l) = vtpnpak(ioff+i,l)
          phys_mpi%vtpsrow(i,l) = vtpspak(ioff+i,l)
          phys_mpi%vtpvrow(i,l) = vtpvpak(ioff+i,l)
#endif
  end do
end do
!
do n=1,ntrac
#if defined xconsav
        do i=il1,il2
            phys_mpi%xaddrow(i,1,n) = xaddpak(ioff+i,1,n)
            phys_mpi%xaddrow(i,2,n) = xaddpak(ioff+i,2,n)
            phys_mpi%xtphrow(i,1,n) = xtphpak(ioff+i,1,n)
            phys_mpi%xtphrow(i,2,n) = xtphpak(ioff+i,2,n)
        end do
#endif
  do l=1,ilev
    do i=il1,il2
#if defined xprhs
            phys_mpi%xtprow (i,l,n) = xtppak (ioff+i,l,n)
#endif
#if defined xconsav
            phys_mpi%xtpfrow(i,l,n) = xtpfpak(ioff+i,l,n)
#endif
#if defined xprhsc
            phys_mpi%xtpcrow(i,l,n) = xtpcpak(ioff+i,l,n)
            phys_mpi%xtpmrow(i,l,n) = xtpmpak(ioff+i,l,n)
            phys_mpi%xtpprow(i,l,n) = xtpppak(ioff+i,l,n)
            phys_mpi%xtpvrow(i,l,n) = xtpvpak(ioff+i,l,n)
#endif
#if defined x01
            phys_mpi%x01row (i,l,n) = x01pak (ioff+i,l,n)
#endif
#if defined x02
            phys_mpi%x02row (i,l,n) = x02pak (ioff+i,l,n)
#endif
#if defined x03
            phys_mpi%x03row (i,l,n) = x03pak (ioff+i,l,n)
#endif
#if defined x04
            phys_mpi%x04row (i,l,n) = x04pak (ioff+i,l,n)
#endif
#if defined x05
            phys_mpi%x05row (i,l,n) = x05pak (ioff+i,l,n)
#endif
#if defined x06
            phys_mpi%x06row (i,l,n) = x06pak (ioff+i,l,n)
#endif
#if defined x07
            phys_mpi%x07row (i,l,n) = x07pak (ioff+i,l,n)
#endif
#if defined x08
            phys_mpi%x08row (i,l,n) = x08pak (ioff+i,l,n)
#endif
#if defined x09
            phys_mpi%x09row (i,l,n) = x09pak (ioff+i,l,n)
#endif
    end do
  end do
end do
#if defined xtraconv
      do i=il1,il2
        phys_mpi%bcdrow (i) = bcdpak (ioff+i)
        phys_mpi%bcsrow (i) = bcspak (ioff+i)
        phys_mpi%caperow(i) = capepak(ioff+i)
        phys_mpi%cdcbrow(i) = cdcbpak(ioff+i)
        phys_mpi%cinhrow(i) = cinhpak(ioff+i)
        phys_mpi%cscbrow(i) = cscbpak(ioff+i)
        phys_mpi%tcdrow (i) = tcdpak (ioff+i)
        phys_mpi%tcsrow (i) = tcspak (ioff+i)
      end do
!
      do l=1,ilev
      do i=il1,il2
          phys_mpi%dmcrow (i,l) = dmcpak (ioff+i,l)
          phys_mpi%smcrow (i,l) = smcpak (ioff+i,l)
          phys_mpi%dmcdrow(i,l) = dmcdpak(ioff+i,l)
          phys_mpi%dmcurow(i,l) = dmcupak(ioff+i,l)
      end do
      end do
#endif
#if defined xtrachem
      do i=il1,il2
        phys_mpi%dd4row (i) = dd4pak (ioff+i)
        phys_mpi%dox4row(i) = dox4pak(ioff+i)
        phys_mpi%doxdrow(i) = doxdpak(ioff+i)
        phys_mpi%esdrow (i) = esdpak (ioff+i)
        phys_mpi%esfsrow(i) = esfspak(ioff+i)
        phys_mpi%eaisrow(i) = eaispak(ioff+i)
        phys_mpi%estsrow(i) = estspak(ioff+i)
        phys_mpi%efisrow(i) = efispak(ioff+i)
        phys_mpi%esfbrow(i) = esfbpak(ioff+i)
        phys_mpi%eaibrow(i) = eaibpak(ioff+i)
        phys_mpi%estbrow(i) = estbpak(ioff+i)
        phys_mpi%efibrow(i) = efibpak(ioff+i)
        phys_mpi%esforow(i) = esfopak(ioff+i)
        phys_mpi%eaiorow(i) = eaiopak(ioff+i)
        phys_mpi%estorow(i) = estopak(ioff+i)
        phys_mpi%efiorow(i) = efiopak(ioff+i)
        phys_mpi%edslrow(i) = edslpak(ioff+i)
        phys_mpi%edsorow(i) = edsopak(ioff+i)
        phys_mpi%esvcrow(i) = esvcpak(ioff+i)
        phys_mpi%esverow(i) = esvepak(ioff+i)
        phys_mpi%noxdrow(i) = noxdpak(ioff+i)
        phys_mpi%wdd4row(i) = wdd4pak(ioff+i)
        phys_mpi%wdl4row(i) = wdl4pak(ioff+i)
        phys_mpi%wds4row(i) = wds4pak(ioff+i)
      end do
#ifndef pla
      do i=il1,il2
        phys_mpi%dddrow (i) = dddpak (ioff+i)
        phys_mpi%ddbrow (i) = ddbpak (ioff+i)
        phys_mpi%ddorow (i) = ddopak (ioff+i)
        phys_mpi%ddsrow (i) = ddspak (ioff+i)
        phys_mpi%wdldrow(i) = wdldpak(ioff+i)
        phys_mpi%wdlbrow(i) = wdlbpak(ioff+i)
        phys_mpi%wdlorow(i) = wdlopak(ioff+i)
        phys_mpi%wdlsrow(i) = wdlspak(ioff+i)
        phys_mpi%wdddrow(i) = wdddpak(ioff+i)
        phys_mpi%wddbrow(i) = wddbpak(ioff+i)
        phys_mpi%wddorow(i) = wddopak(ioff+i)
        phys_mpi%wddsrow(i) = wddspak(ioff+i)
        phys_mpi%wdsdrow(i) = wdsdpak(ioff+i)
        phys_mpi%wdsbrow(i) = wdsbpak(ioff+i)
        phys_mpi%wdsorow(i) = wdsopak(ioff+i)
        phys_mpi%wdssrow(i) = wdsspak(ioff+i)
        phys_mpi%dd6row (i) = dd6pak (ioff+i)
        phys_mpi%sdhprow(i) = sdhppak(ioff+i)
        phys_mpi%sdo3row(i) = sdo3pak(ioff+i)
        phys_mpi%slhprow(i) = slhppak(ioff+i)
        phys_mpi%slo3row(i) = slo3pak(ioff+i)
        phys_mpi%sshprow(i) = sshppak(ioff+i)
        phys_mpi%sso3row(i) = sso3pak(ioff+i)
        phys_mpi%wdd6row(i) = wdd6pak(ioff+i)
        phys_mpi%wdl6row(i) = wdl6pak(ioff+i)
        phys_mpi%wds6row(i) = wds6pak(ioff+i)
      end do
!
      do l=1,ilev
        do i=il1,il2
           phys_mpi%phdrow (i,l) = phdpak (ioff+i,l)
           phys_mpi%phlrow (i,l) = phlpak (ioff+i,l)
           phys_mpi%phsrow (i,l) = phspak (ioff+i,l)
        end do
      end do
#endif
#endif
#if defined (xtradust)
      do i=il1,il2
        phys_mpi%duwdrow(i) = duwdpak(ioff+i)
        phys_mpi%dustrow(i) = dustpak(ioff+i)
        phys_mpi%duthrow(i) = duthpak(ioff+i)
        phys_mpi%usmkrow(i) = usmkpak(ioff+i)
        phys_mpi%fallrow(i) = fallpak(ioff+i)
        phys_mpi%fa10row(i) = fa10pak(ioff+i)
         phys_mpi%fa2row(i) =  fa2pak(ioff+i)
         phys_mpi%fa1row(i) =  fa1pak(ioff+i)
        phys_mpi%gustrow(i) = gustpak(ioff+i)
        phys_mpi%zspdrow(i) = zspdpak(ioff+i)
        phys_mpi%vgfrrow(i) = vgfrpak(ioff+i)
        phys_mpi%smfrrow(i) = smfrpak(ioff+i)
      end do
#endif
#if (defined(pla) && defined(pam))
      do l=1,ilev
      do i=il1,il2
        phys_mpi%ssldrow(i,l)   = ssldpak(ioff+i,l)
        phys_mpi%ressrow(i,l)   = resspak(ioff+i,l)
        phys_mpi%vessrow(i,l)   = vesspak(ioff+i,l)
        phys_mpi%dsldrow(i,l)   = dsldpak(ioff+i,l)
        phys_mpi%redsrow(i,l)   = redspak(ioff+i,l)
        phys_mpi%vedsrow(i,l)   = vedspak(ioff+i,l)
        phys_mpi%bcldrow(i,l)   = bcldpak(ioff+i,l)
        phys_mpi%rebcrow(i,l)   = rebcpak(ioff+i,l)
        phys_mpi%vebcrow(i,l)   = vebcpak(ioff+i,l)
        phys_mpi%ocldrow(i,l)   = ocldpak(ioff+i,l)
        phys_mpi%reocrow(i,l)   = reocpak(ioff+i,l)
        phys_mpi%veocrow(i,l)   = veocpak(ioff+i,l)
        phys_mpi%amldrow(i,l)   = amldpak(ioff+i,l)
        phys_mpi%reamrow(i,l)   = reampak(ioff+i,l)
        phys_mpi%veamrow(i,l)   = veampak(ioff+i,l)
        phys_mpi%fr1row (i,l)   = fr1pak (ioff+i,l)
        phys_mpi%fr2row (i,l)   = fr2pak (ioff+i,l)
        phys_mpi%zcdnrow(i,l)   = zcdnpak(ioff+i,l)
        phys_mpi%bcicrow(i,l)   = bcicpak(ioff+i,l)
        phys_mpi%oednrow(i,l,:) = oednpak(ioff+i,l,:)
        phys_mpi%oercrow(i,l,:) = oercpak(ioff+i,l,:)
        phys_mpi%oidnrow(i,l)   = oidnpak(ioff+i,l)
        phys_mpi%oircrow(i,l)   = oircpak(ioff+i,l)
        phys_mpi%svvbrow(i,l)   = svvbpak(ioff+i,l)
        phys_mpi%psvvrow(i,l)   = psvvpak(ioff+i,l)
        phys_mpi%svmbrow(i,l,:) = svmbpak(ioff+i,l,:)
        phys_mpi%svcbrow(i,l,:) = svcbpak(ioff+i,l,:)
        phys_mpi%pnvbrow(i,l,:)  =pnvbpak(ioff+i,l,:)
        phys_mpi%pnmbrow(i,l,:,:)=pnmbpak(ioff+i,l,:,:)
        phys_mpi%pncbrow(i,l,:,:)=pncbpak(ioff+i,l,:,:)
        phys_mpi%psvbrow(i,l,:,:)  =psvbpak(ioff+i,l,:,:)
        phys_mpi%psmbrow(i,l,:,:,:)=psmbpak(ioff+i,l,:,:,:)
        phys_mpi%pscbrow(i,l,:,:,:)=pscbpak(ioff+i,l,:,:,:)
        phys_mpi%qnvbrow(i,l,:)  =qnvbpak(ioff+i,l,:)
        phys_mpi%qnmbrow(i,l,:,:)=qnmbpak(ioff+i,l,:,:)
        phys_mpi%qncbrow(i,l,:,:)=qncbpak(ioff+i,l,:,:)
        phys_mpi%qsvbrow(i,l,:,:)  =qsvbpak(ioff+i,l,:,:)
        phys_mpi%qsmbrow(i,l,:,:,:)=qsmbpak(ioff+i,l,:,:,:)
        phys_mpi%qscbrow(i,l,:,:,:)=qscbpak(ioff+i,l,:,:,:)
        phys_mpi%qgvbrow(i,l)   = qgvbpak(ioff+i,l)
        phys_mpi%qgmbrow(i,l,:) = qgmbpak(ioff+i,l,:)
        phys_mpi%qgcbrow(i,l,:) = qgcbpak(ioff+i,l,:)
        phys_mpi%qdvbrow(i,l)   = qdvbpak(ioff+i,l)
        phys_mpi%qdmbrow(i,l,:) = qdmbpak(ioff+i,l,:)
        phys_mpi%qdcbrow(i,l,:) = qdcbpak(ioff+i,l,:)
        phys_mpi%onvbrow(i,l,:)  =onvbpak(ioff+i,l,:)
        phys_mpi%onmbrow(i,l,:,:)=onmbpak(ioff+i,l,:,:)
        phys_mpi%oncbrow(i,l,:,:)=oncbpak(ioff+i,l,:,:)
        phys_mpi%osvbrow(i,l,:,:)  =osvbpak(ioff+i,l,:,:)
        phys_mpi%osmbrow(i,l,:,:,:)=osmbpak(ioff+i,l,:,:,:)
        phys_mpi%oscbrow(i,l,:,:,:)=oscbpak(ioff+i,l,:,:,:)
        phys_mpi%ogvbrow(i,l)   = ogvbpak(ioff+i,l)
        phys_mpi%ogmbrow(i,l,:) = ogmbpak(ioff+i,l,:)
        phys_mpi%ogcbrow(i,l,:) = ogcbpak(ioff+i,l,:)
        phys_mpi%devbrow(i,l,:) = devbpak(ioff+i,l,:)
        phys_mpi%pdevrow(i,l,:) = pdevpak(ioff+i,l,:)
        phys_mpi%dembrow(i,l,:,:)=dembpak(ioff+i,l,:,:)
        phys_mpi%decbrow(i,l,:,:)=decbpak(ioff+i,l,:,:)
        phys_mpi%divbrow(i,l)   = divbpak(ioff+i,l)
        phys_mpi%pdivrow(i,l)   = pdivpak(ioff+i,l)
        phys_mpi%dimbrow(i,l,:) = dimbpak(ioff+i,l,:)
        phys_mpi%dicbrow(i,l,:) = dicbpak(ioff+i,l,:)
        phys_mpi%revbrow(i,l,:) = revbpak(ioff+i,l,:)
        phys_mpi%prevrow(i,l,:) = prevpak(ioff+i,l,:)
        phys_mpi%rembrow(i,l,:,:)=rembpak(ioff+i,l,:,:)
        phys_mpi%recbrow(i,l,:,:)=recbpak(ioff+i,l,:,:)
        phys_mpi%rivbrow(i,l)   = rivbpak(ioff+i,l)
        phys_mpi%privrow(i,l)   = privpak(ioff+i,l)
        phys_mpi%rimbrow(i,l,:) = rimbpak(ioff+i,l,:)
        phys_mpi%ricbrow(i,l,:) = ricbpak(ioff+i,l,:)
        phys_mpi%sulirow(i,l)   = sulipak(ioff+i,l)
        phys_mpi%rsuirow(i,l)   = rsuipak(ioff+i,l)
        phys_mpi%vsuirow(i,l)   = vsuipak(ioff+i,l)
        phys_mpi%f1surow(i,l)   = f1supak(ioff+i,l)
        phys_mpi%f2surow(i,l)   = f2supak(ioff+i,l)
        phys_mpi%bclirow(i,l)   = bclipak(ioff+i,l)
        phys_mpi%rbcirow(i,l)   = rbcipak(ioff+i,l)
        phys_mpi%vbcirow(i,l)   = vbcipak(ioff+i,l)
        phys_mpi%f1bcrow(i,l)   = f1bcpak(ioff+i,l)
        phys_mpi%f2bcrow(i,l)   = f2bcpak(ioff+i,l)
        phys_mpi%oclirow(i,l)   = oclipak(ioff+i,l)
        phys_mpi%rocirow(i,l)   = rocipak(ioff+i,l)
        phys_mpi%vocirow(i,l)   = vocipak(ioff+i,l)
        phys_mpi%f1ocrow(i,l)   = f1ocpak(ioff+i,l)
        phys_mpi%f2ocrow(i,l)   = f2ocpak(ioff+i,l)
      end do
      end do
#if defined (xtrapla1)
      do l=1,ilev
      do i=il1,il2
        phys_mpi%sncnrow(i,l) = sncnpak(ioff+i,l)
        phys_mpi%ssunrow(i,l) = ssunpak(ioff+i,l)
        phys_mpi%scndrow(i,l) = scndpak(ioff+i,l)
        phys_mpi%sgsprow(i,l) = sgsppak(ioff+i,l)
        phys_mpi%ccnrow (i,l) = ccnpak (ioff+i,l)
        phys_mpi%cc02row(i,l) = cc02pak(ioff+i,l)
        phys_mpi%cc04row(i,l) = cc04pak(ioff+i,l)
        phys_mpi%cc08row(i,l) = cc08pak(ioff+i,l)
        phys_mpi%cc16row(i,l) = cc16pak(ioff+i,l)
        phys_mpi%ccnerow(i,l) = ccnepak(ioff+i,l)
        phys_mpi%acasrow(i,l) = acaspak(ioff+i,l)
        phys_mpi%acoarow(i,l) = acoapak(ioff+i,l)
        phys_mpi%acbcrow(i,l) = acbcpak(ioff+i,l)
        phys_mpi%acssrow(i,l) = acsspak(ioff+i,l)
        phys_mpi%acmdrow(i,l) = acmdpak(ioff+i,l)
        phys_mpi%ntrow  (i,l) = ntpak(ioff+i,l)
        phys_mpi%n20row (i,l) = n20pak(ioff+i,l)
        phys_mpi%n50row (i,l) = n50pak(ioff+i,l)
        phys_mpi%n100row(i,l) = n100pak(ioff+i,l)
        phys_mpi%n200row(i,l) = n200pak(ioff+i,l)
        phys_mpi%wtrow  (i,l) = wtpak(ioff+i,l)
        phys_mpi%w20row (i,l) = w20pak(ioff+i,l)
        phys_mpi%w50row (i,l) = w50pak(ioff+i,l)
        phys_mpi%w100row(i,l) = w100pak(ioff+i,l)
        phys_mpi%w200row(i,l) = w200pak(ioff+i,l)
        phys_mpi%rcrirow(i,l) = rcripak(ioff+i,l)
        phys_mpi%supsrow(i,l) = supspak(ioff+i,l)
        phys_mpi%henrrow(i,l) = henrpak(ioff+i,l)
        phys_mpi%o3frrow(i,l) = o3frpak(ioff+i,l)
        phys_mpi%h2o2frrow(i,l) = h2o2frpak(ioff+i,l)
        phys_mpi%wparrow(i,l) = wparpak(ioff+i,l)
        phys_mpi%pm25row(i,l) = pm25pak(ioff+i,l)
        phys_mpi%pm10row(i,l) = pm10pak(ioff+i,l)
        phys_mpi%dm25row(i,l) = dm25pak(ioff+i,l)
        phys_mpi%dm10row(i,l) = dm10pak(ioff+i,l)
      end do
      end do
      do i=il1,il2
        phys_mpi%vncnrow(i) = vncnpak(ioff+i)
        phys_mpi%vasnrow(i) = vasnpak(ioff+i)
        phys_mpi%vscdrow(i) = vscdpak(ioff+i)
        phys_mpi%vgsprow(i) = vgsppak(ioff+i)
        phys_mpi%voaerow(i) = voaepak(ioff+i)
        phys_mpi%vbcerow(i) = vbcepak(ioff+i)
        phys_mpi%vaserow(i) = vasepak(ioff+i)
        phys_mpi%vmderow(i) = vmdepak(ioff+i)
        phys_mpi%vsserow(i) = vssepak(ioff+i)
        phys_mpi%voawrow(i) = voawpak(ioff+i)
        phys_mpi%vbcwrow(i) = vbcwpak(ioff+i)
        phys_mpi%vaswrow(i) = vaswpak(ioff+i)
        phys_mpi%vmdwrow(i) = vmdwpak(ioff+i)
        phys_mpi%vsswrow(i) = vsswpak(ioff+i)
        phys_mpi%voadrow(i) = voadpak(ioff+i)
        phys_mpi%vbcdrow(i) = vbcdpak(ioff+i)
        phys_mpi%vasdrow(i) = vasdpak(ioff+i)
        phys_mpi%vmddrow(i) = vmddpak(ioff+i)
        phys_mpi%vssdrow(i) = vssdpak(ioff+i)
        phys_mpi%voagrow(i) = voagpak(ioff+i)
        phys_mpi%vbcgrow(i) = vbcgpak(ioff+i)
        phys_mpi%vasgrow(i) = vasgpak(ioff+i)
        phys_mpi%vmdgrow(i) = vmdgpak(ioff+i)
        phys_mpi%vssgrow(i) = vssgpak(ioff+i)
        phys_mpi%voacrow(i) = voacpak(ioff+i)
        phys_mpi%vbccrow(i) = vbccpak(ioff+i)
        phys_mpi%vascrow(i) = vascpak(ioff+i)
        phys_mpi%vmdcrow(i) = vmdcpak(ioff+i)
        phys_mpi%vsscrow(i) = vsscpak(ioff+i)
        phys_mpi%vasirow(i) = vasipak(ioff+i)
        phys_mpi%vas1row(i) = vas1pak(ioff+i)
        phys_mpi%vas2row(i) = vas2pak(ioff+i)
        phys_mpi%vas3row(i) = vas3pak(ioff+i)
        phys_mpi%vccnrow(i) = vccnpak(ioff+i)
        phys_mpi%vcnerow(i) = vcnepak(ioff+i)
      end do
#endif
#if defined (xtrapla2)
      do l=1,ilev
      do i=il1,il2
        phys_mpi%cornrow(i,l) = cornpak(ioff+i,l)
        phys_mpi%cormrow(i,l) = cormpak(ioff+i,l)
        phys_mpi%rsn1row(i,l) = rsn1pak(ioff+i,l)
        phys_mpi%rsm1row(i,l) = rsm1pak(ioff+i,l)
        phys_mpi%rsn2row(i,l) = rsn2pak(ioff+i,l)
        phys_mpi%rsm2row(i,l) = rsm2pak(ioff+i,l)
        phys_mpi%rsn3row(i,l) = rsn3pak(ioff+i,l)
        phys_mpi%rsm3row(i,l) = rsm3pak(ioff+i,l)
        do isf=1,isdnum
          phys_mpi%sdnurow(i,l,isf) = sdnupak(ioff+i,l,isf)
          phys_mpi%sdmarow(i,l,isf) = sdmapak(ioff+i,l,isf)
          phys_mpi%sdacrow(i,l,isf) = sdacpak(ioff+i,l,isf)
          phys_mpi%sdcorow(i,l,isf) = sdcopak(ioff+i,l,isf)
          phys_mpi%sssnrow(i,l,isf) = sssnpak(ioff+i,l,isf)
          phys_mpi%smdnrow(i,l,isf) = smdnpak(ioff+i,l,isf)
          phys_mpi%sianrow(i,l,isf) = sianpak(ioff+i,l,isf)
          phys_mpi%sssmrow(i,l,isf) = sssmpak(ioff+i,l,isf)
          phys_mpi%smdmrow(i,l,isf) = smdmpak(ioff+i,l,isf)
          phys_mpi%sewmrow(i,l,isf) = sewmpak(ioff+i,l,isf)
          phys_mpi%ssumrow(i,l,isf) = ssumpak(ioff+i,l,isf)
          phys_mpi%socmrow(i,l,isf) = socmpak(ioff+i,l,isf)
          phys_mpi%sbcmrow(i,l,isf) = sbcmpak(ioff+i,l,isf)
          phys_mpi%siwmrow(i,l,isf) = siwmpak(ioff+i,l,isf)
        end do
      end do
      end do
      do i=il1,il2
        do isf=1,isdiag
          phys_mpi%sdvlrow(i,isf) = sdvlpak(ioff+i,isf)
        end do
        phys_mpi%vrn1row(i) = vrn1pak(ioff+i)
        phys_mpi%vrm1row(i) = vrm1pak(ioff+i)
        phys_mpi%vrn2row(i) = vrn2pak(ioff+i)
        phys_mpi%vrm2row(i) = vrm2pak(ioff+i)
        phys_mpi%vrn3row(i) = vrn3pak(ioff+i)
        phys_mpi%vrm3row(i) = vrm3pak(ioff+i)
      end do
      do i=il1,il2
        phys_mpi%defarow(i) = defapak(ioff+i)
        phys_mpi%defcrow(i) = defcpak(ioff+i)
        do isf=1,isdust
          phys_mpi%dmacrow(i,isf) = dmacpak(ioff+i,isf)
          phys_mpi%dmcorow(i,isf) = dmcopak(ioff+i,isf)
          phys_mpi%dnacrow(i,isf) = dnacpak(ioff+i,isf)
          phys_mpi%dncorow(i,isf) = dncopak(ioff+i,isf)
        end do
        do isf=1,isdiag
          phys_mpi%defxrow(i,isf) = defxpak(ioff+i,isf)
          phys_mpi%defnrow(i,isf) = defnpak(ioff+i,isf)
        end do
      end do
      do i=il1,il2
        phys_mpi%tnssrow(i) = tnsspak(ioff+i)
        phys_mpi%tnmdrow(i) = tnmdpak(ioff+i)
        phys_mpi%tniarow(i) = tniapak(ioff+i)
        phys_mpi%tmssrow(i) = tmsspak(ioff+i)
        phys_mpi%tmmdrow(i) = tmmdpak(ioff+i)
        phys_mpi%tmocrow(i) = tmocpak(ioff+i)
        phys_mpi%tmbcrow(i) = tmbcpak(ioff+i)
        phys_mpi%tmsprow(i) = tmsppak(ioff+i)
        do n=1,isdnum
          phys_mpi%snssrow(i,n) = snsspak(ioff+i,n)
          phys_mpi%snmdrow(i,n) = snmdpak(ioff+i,n)
          phys_mpi%sniarow(i,n) = sniapak(ioff+i,n)
          phys_mpi%smssrow(i,n) = smsspak(ioff+i,n)
          phys_mpi%smmdrow(i,n) = smmdpak(ioff+i,n)
          phys_mpi%smocrow(i,n) = smocpak(ioff+i,n)
          phys_mpi%smbcrow(i,n) = smbcpak(ioff+i,n)
          phys_mpi%smsprow(i,n) = smsppak(ioff+i,n)
          phys_mpi%siwhrow(i,n) = siwhpak(ioff+i,n)
          phys_mpi%sewhrow(i,n) = sewhpak(ioff+i,n)
        end do
      end do
#endif
#endif
#if defined xtrals
      do l=1,ilev
      do i=il1,il2
        phys_mpi%aggrow (i,l) = aggpak (ioff+i,l)
        phys_mpi%autrow (i,l) = autpak (ioff+i,l)
        phys_mpi%cndrow (i,l) = cndpak (ioff+i,l)
        phys_mpi%deprow (i,l) = deppak (ioff+i,l)
        phys_mpi%evprow (i,l) = evppak (ioff+i,l)
        phys_mpi%frhrow (i,l) = frhpak (ioff+i,l)
        phys_mpi%frkrow (i,l) = frkpak (ioff+i,l)
        phys_mpi%frsrow (i,l) = frspak (ioff+i,l)
        phys_mpi%mltirow(i,l) = mltipak(ioff+i,l)
        phys_mpi%mltsrow(i,l) = mltspak(ioff+i,l)
        phys_mpi%raclrow(i,l) = raclpak(ioff+i,l)
        phys_mpi%rainrow(i,l) = rainpak(ioff+i,l)
        phys_mpi%sacirow(i,l) = sacipak(ioff+i,l)
        phys_mpi%saclrow(i,l) = saclpak(ioff+i,l)
        phys_mpi%snowrow(i,l) = snowpak(ioff+i,l)
        phys_mpi%subrow (i,l) = subpak (ioff+i,l)
        phys_mpi%sedirow(i,l) = sedipak(ioff+i,l)
        phys_mpi%rliqrow(i,l) = rliqpak(ioff+i,l)
        phys_mpi%ricerow(i,l) = ricepak(ioff+i,l)
        phys_mpi%cliqrow(i,l) = cliqpak(ioff+i,l)
        phys_mpi%cicerow(i,l) = cicepak(ioff+i,l)
        phys_mpi%rlncrow(i,l) = rlncpak(ioff+i,l)

        phys_mpi%rliqrol(i,l) = rliqpal(ioff+i,l)
        phys_mpi%ricerol(i,l) = ricepal(ioff+i,l)
        phys_mpi%cliqrol(i,l) = cliqpal(ioff+i,l)
        phys_mpi%cicerol(i,l) = cicepal(ioff+i,l)
        phys_mpi%rlncrol(i,l) = rlncpal(ioff+i,l)

      end do
      end do
!
      do i=il1,il2
        phys_mpi%vaggrow(i) = vaggpak(ioff+i)
        phys_mpi%vautrow(i) = vautpak(ioff+i)
        phys_mpi%vcndrow(i) = vcndpak(ioff+i)
        phys_mpi%vdeprow(i) = vdeppak(ioff+i)
        phys_mpi%vevprow(i) = vevppak(ioff+i)
        phys_mpi%vfrhrow(i) = vfrhpak(ioff+i)
        phys_mpi%vfrkrow(i) = vfrkpak(ioff+i)
        phys_mpi%vfrsrow(i) = vfrspak(ioff+i)
        phys_mpi%vmlirow(i) = vmlipak(ioff+i)
        phys_mpi%vmlsrow(i) = vmlspak(ioff+i)
        phys_mpi%vrclrow(i) = vrclpak(ioff+i)
        phys_mpi%vscirow(i) = vscipak(ioff+i)
        phys_mpi%vsclrow(i) = vsclpak(ioff+i)
        phys_mpi%vsubrow(i) = vsubpak(ioff+i)
        phys_mpi%vsedirow(i)  = vsedipak(ioff+i)
        phys_mpi%reliqrow(i)  = reliqpak(ioff+i)
        phys_mpi%reicerow(i)  = reicepak(ioff+i)
        phys_mpi%cldliqrow(i) = cldliqpak(ioff+i)
        phys_mpi%cldicerow(i) = cldicepak(ioff+i)
        phys_mpi%ctlncrow(i)  = ctlncpak(ioff+i)
        phys_mpi%cllncrow(i)  = cllncpak(ioff+i)

        phys_mpi%reliqrol(i)  = reliqpal(ioff+i)
        phys_mpi%reicerol(i)  = reicepal(ioff+i)
        phys_mpi%cldliqrol(i) = cldliqpal(ioff+i)
        phys_mpi%cldicerol(i) = cldicepal(ioff+i)
        phys_mpi%ctlncrol(i)  = ctlncpal(ioff+i)
        phys_mpi%cllncrol(i)  = cllncpal(ioff+i)
      end do
#endif
#if defined (aodpth)
       do i=il1,il2
!
        phys_mpi%exb1row(i) = exb1pak(ioff+i)
        phys_mpi%exb2row(i) = exb2pak(ioff+i)
        phys_mpi%exb3row(i) = exb3pak(ioff+i)
        phys_mpi%exb4row(i) = exb4pak(ioff+i)
        phys_mpi%exb5row(i) = exb5pak(ioff+i)
        phys_mpi%exbtrow(i) = exbtpak(ioff+i)
        phys_mpi%odb1row(i) = odb1pak(ioff+i)
        phys_mpi%odb2row(i) = odb2pak(ioff+i)
        phys_mpi%odb3row(i) = odb3pak(ioff+i)
        phys_mpi%odb4row(i) = odb4pak(ioff+i)
        phys_mpi%odb5row(i) = odb5pak(ioff+i)
        phys_mpi%odbtrow(i) = odbtpak(ioff+i)
        phys_mpi%odbvrow(i) = odbvpak(ioff+i)
        phys_mpi%ofb1row(i) = ofb1pak(ioff+i)
        phys_mpi%ofb2row(i) = ofb2pak(ioff+i)
        phys_mpi%ofb3row(i) = ofb3pak(ioff+i)
        phys_mpi%ofb4row(i) = ofb4pak(ioff+i)
        phys_mpi%ofb5row(i) = ofb5pak(ioff+i)
        phys_mpi%ofbtrow(i) = ofbtpak(ioff+i)
        phys_mpi%abb1row(i) = abb1pak(ioff+i)
        phys_mpi%abb2row(i) = abb2pak(ioff+i)
        phys_mpi%abb3row(i) = abb3pak(ioff+i)
        phys_mpi%abb4row(i) = abb4pak(ioff+i)
        phys_mpi%abb5row(i) = abb5pak(ioff+i)
        phys_mpi%abbtrow(i) = abbtpak(ioff+i)
!
        phys_mpi%exb1rol(i) = exb1pal(ioff+i)
        phys_mpi%exb2rol(i) = exb2pal(ioff+i)
        phys_mpi%exb3rol(i) = exb3pal(ioff+i)
        phys_mpi%exb4rol(i) = exb4pal(ioff+i)
        phys_mpi%exb5rol(i) = exb5pal(ioff+i)
        phys_mpi%exbtrol(i) = exbtpal(ioff+i)
        phys_mpi%odb1rol(i) = odb1pal(ioff+i)
        phys_mpi%odb2rol(i) = odb2pal(ioff+i)
        phys_mpi%odb3rol(i) = odb3pal(ioff+i)
        phys_mpi%odb4rol(i) = odb4pal(ioff+i)
        phys_mpi%odb5rol(i) = odb5pal(ioff+i)
        phys_mpi%odbtrol(i) = odbtpal(ioff+i)
        phys_mpi%odbvrol(i) = odbvpal(ioff+i)
        phys_mpi%ofb1rol(i) = ofb1pal(ioff+i)
        phys_mpi%ofb2rol(i) = ofb2pal(ioff+i)
        phys_mpi%ofb3rol(i) = ofb3pal(ioff+i)
        phys_mpi%ofb4rol(i) = ofb4pal(ioff+i)
        phys_mpi%ofb5rol(i) = ofb5pal(ioff+i)
        phys_mpi%ofbtrol(i) = ofbtpal(ioff+i)
        phys_mpi%abb1rol(i) = abb1pal(ioff+i)
        phys_mpi%abb2rol(i) = abb2pal(ioff+i)
        phys_mpi%abb3rol(i) = abb3pal(ioff+i)
        phys_mpi%abb4rol(i) = abb4pal(ioff+i)
        phys_mpi%abb5rol(i) = abb5pal(ioff+i)
        phys_mpi%abbtrol(i) = abbtpal(ioff+i)
!
        phys_mpi%exs1row(i) = exs1pak(ioff+i)
        phys_mpi%exs2row(i) = exs2pak(ioff+i)
        phys_mpi%exs3row(i) = exs3pak(ioff+i)
        phys_mpi%exs4row(i) = exs4pak(ioff+i)
        phys_mpi%exs5row(i) = exs5pak(ioff+i)
        phys_mpi%exstrow(i) = exstpak(ioff+i)
        phys_mpi%ods1row(i) = ods1pak(ioff+i)
        phys_mpi%ods2row(i) = ods2pak(ioff+i)
        phys_mpi%ods3row(i) = ods3pak(ioff+i)
        phys_mpi%ods4row(i) = ods4pak(ioff+i)
        phys_mpi%ods5row(i) = ods5pak(ioff+i)
        phys_mpi%odstrow(i) = odstpak(ioff+i)
        phys_mpi%odsvrow(i) = odsvpak(ioff+i)
        phys_mpi%ofs1row(i) = ofs1pak(ioff+i)
        phys_mpi%ofs2row(i) = ofs2pak(ioff+i)
        phys_mpi%ofs3row(i) = ofs3pak(ioff+i)
        phys_mpi%ofs4row(i) = ofs4pak(ioff+i)
        phys_mpi%ofs5row(i) = ofs5pak(ioff+i)
        phys_mpi%ofstrow(i) = ofstpak(ioff+i)
        phys_mpi%abs1row(i) = abs1pak(ioff+i)
        phys_mpi%abs2row(i) = abs2pak(ioff+i)
        phys_mpi%abs3row(i) = abs3pak(ioff+i)
        phys_mpi%abs4row(i) = abs4pak(ioff+i)
        phys_mpi%abs5row(i) = abs5pak(ioff+i)
        phys_mpi%abstrow(i) = abstpak(ioff+i)
!
        phys_mpi%exs1rol(i) = exs1pal(ioff+i)
        phys_mpi%exs2rol(i) = exs2pal(ioff+i)
        phys_mpi%exs3rol(i) = exs3pal(ioff+i)
        phys_mpi%exs4rol(i) = exs4pal(ioff+i)
        phys_mpi%exs5rol(i) = exs5pal(ioff+i)
        phys_mpi%exstrol(i) = exstpal(ioff+i)
        phys_mpi%ods1rol(i) = ods1pal(ioff+i)
        phys_mpi%ods2rol(i) = ods2pal(ioff+i)
        phys_mpi%ods3rol(i) = ods3pal(ioff+i)
        phys_mpi%ods4rol(i) = ods4pal(ioff+i)
        phys_mpi%ods5rol(i) = ods5pal(ioff+i)
        phys_mpi%odstrol(i) = odstpal(ioff+i)
        phys_mpi%odsvrol(i) = odsvpal(ioff+i)
        phys_mpi%ofs1rol(i) = ofs1pal(ioff+i)
        phys_mpi%ofs2rol(i) = ofs2pal(ioff+i)
        phys_mpi%ofs3rol(i) = ofs3pal(ioff+i)
        phys_mpi%ofs4rol(i) = ofs4pal(ioff+i)
        phys_mpi%ofs5rol(i) = ofs5pal(ioff+i)
        phys_mpi%ofstrol(i) = ofstpal(ioff+i)
        phys_mpi%abs1rol(i) = abs1pal(ioff+i)
        phys_mpi%abs2rol(i) = abs2pal(ioff+i)
        phys_mpi%abs3rol(i) = abs3pal(ioff+i)
        phys_mpi%abs4rol(i) = abs4pal(ioff+i)
        phys_mpi%abs5rol(i) = abs5pal(ioff+i)
        phys_mpi%abstrol(i) = abstpal(ioff+i)
!
      end do
#endif
#if defined use_cosp
! cosp input
      do l = 1, ilev
         do i = il1, il2
            phys_mpi%rmixrow(i,l)  = rmixpak(ioff+i,l)
            phys_mpi%smixrow(i,l)  = smixpak(ioff+i,l)
            phys_mpi%rrefrow(i,l)  = rrefpak(ioff+i,l)
            phys_mpi%srefrow(i,l)  = srefpak(ioff+i,l)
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
