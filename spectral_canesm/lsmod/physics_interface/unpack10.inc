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
self%almcrow(il1:il2,:) = almcpak(ioff+il1:ioff+il2,:)
self%almxrow(il1:il2,:) = almxpak(ioff+il1:ioff+il2,:)
self%cicrow (il1:il2,:) = cicpak (ioff+il1:ioff+il2,:)
self%clcvrow(il1:il2,:) = clcvpak(ioff+il1:ioff+il2,:)
self%cldrow (il1:il2,:) = cldpak (ioff+il1:ioff+il2,:)
self%clwrow (il1:il2,:) = clwpak (ioff+il1:ioff+il2,:)
self%cvarrow(il1:il2,:)  = cvarpak(ioff+il1:ioff+il2,:)
self%cvmcrow(il1:il2,:)  = cvmcpak(ioff+il1:ioff+il2,:)
self%cvsgrow(il1:il2,:)  = cvsgpak(ioff+il1:ioff+il2,:)
self%hrlrow (il1:il2,:)  = hrlpak (ioff+il1:ioff+il2,:)
self%hrsrow (il1:il2,:)  = hrspak (ioff+il1:ioff+il2,:)
self%hrlcrow (il1:il2,:) = hrlcpak (ioff+il1:ioff+il2,:)
self%hrscrow (il1:il2,:) = hrscpak (ioff+il1:ioff+il2,:)
self%ometrow(il1:il2,:)  = ometpak(ioff+il1:ioff+il2,:)
self%qwf0rol(il1:il2,:)  = qwf0pal(ioff+il1:ioff+il2,:)
self%qwfmrol(il1:il2,:)  = qwfmpal(ioff+il1:ioff+il2,:)
self%rhrow  (il1:il2,:)  = rhpak  (ioff+il1:ioff+il2,:)
self%scdnrow(il1:il2,:)  = scdnpak(ioff+il1:ioff+il2,:)
self%sclfrow(il1:il2,:)  = sclfpak(ioff+il1:ioff+il2,:)
self%slwcrow(il1:il2,:)  = slwcpak(ioff+il1:ioff+il2,:)
self%tacnrow(il1:il2,:)  = tacnpak(ioff+il1:ioff+il2,:)
self%zdetrow(il1:il2,:)  = zdetpak(ioff+il1:ioff+il2,:)
!
self%sfrcrol(il1:il2,:,:) = sfrcpal(ioff+il1:ioff+il2,:,:)
self%altirow(il1:il2,:)   = altipak(ioff+il1:ioff+il2,:)
!
self%ozrol  (il1:il2,:) = ozpal  (ioff+il1:ioff+il2,:)
self%ozrow  (il1:il2,:) = ozpak  (ioff+il1:ioff+il2,:)
!
self%o3crol (il1:il2,:) = o3cpal (ioff+il1:ioff+il2,:)
self%o3crow (il1:il2,:) = o3cpak (ioff+il1:ioff+il2,:)
!
self%csalrol(il1:il2,1:nbs)     =csalpal(ioff+il1:ioff+il2,1:nbs)
self%csalrot(il1:il2,1:im,1:nbs)=csalpat(ioff+il1:ioff+il2,1:im,1:nbs)
self%salbrol(il1:il2,1:nbs)     =salbpal(ioff+il1:ioff+il2,1:nbs)
self%salbrot(il1:il2,1:im,1:nbs)=salbpat(ioff+il1:ioff+il2,1:im,1:nbs)
self%csdrol(il1:il2) = csdpal(ioff+il1:ioff+il2)
self%csfrol(il1:il2) = csfpal(ioff+il1:ioff+il2)
!
self%alphrow(il1:il2) = alphpak(ioff+il1:ioff+il2)
self%begirol(il1:il2) = begipal(ioff+il1:ioff+il2)
self%begkrol(il1:il2) = begkpal(ioff+il1:ioff+il2)
self%beglrol(il1:il2) = beglpal(ioff+il1:ioff+il2)
self%begorol(il1:il2) = begopal(ioff+il1:ioff+il2)
self%begrol (il1:il2) = begpal (ioff+il1:ioff+il2)
self%bwgirol(il1:il2) = bwgipal(ioff+il1:ioff+il2)
self%bwgkrol(il1:il2) = bwgkpal(ioff+il1:ioff+il2)
self%bwglrol(il1:il2) = bwglpal(ioff+il1:ioff+il2)
self%bwgorol(il1:il2) = bwgopal(ioff+il1:ioff+il2)
self%bwgrol (il1:il2) = bwgpal (ioff+il1:ioff+il2)
self%cbmfrol(il1:il2) = cbmfpal(ioff+il1:ioff+il2)
self%chfxrow(il1:il2) = chfxpak(ioff+il1:ioff+il2)
self%cictrow(il1:il2) = cictpak(ioff+il1:ioff+il2)
self%clbrol (il1:il2) = clbpal (ioff+il1:ioff+il2)
self%cldtrow(il1:il2) = cldtpak(ioff+il1:ioff+il2)
self%cldorow(il1:il2) = cldopak(ioff+il1:ioff+il2)
self%cldorol(il1:il2) = cldopal(ioff+il1:ioff+il2)
self%cldarow(il1:il2) = cldapak(ioff+il1:ioff+il2)
self%cldarol(il1:il2) = cldapal(ioff+il1:ioff+il2)
self%clwtrow(il1:il2) = clwtpak(ioff+il1:ioff+il2)
self%cqfxrow(il1:il2) = cqfxpak(ioff+il1:ioff+il2)
self%csbrol (il1:il2) = csbpal (ioff+il1:ioff+il2)
self%cszrol (il1:il2) = cszpal (ioff+il1:ioff+il2)
self%deltrow(il1:il2) = deltpak(ioff+il1:ioff+il2)
self%dmsorol(il1:il2) = dmsopal(ioff+il1:ioff+il2)
self%dmsorow(il1:il2) = dmsopak(ioff+il1:ioff+il2)
self%edmsrol(il1:il2) = edmspal(ioff+il1:ioff+il2)
self%edmsrow(il1:il2) = edmspak(ioff+il1:ioff+il2)
self%emisrow(il1:il2) = emispak(ioff+il1:ioff+il2)
self%envrow (il1:il2) = envpak (ioff+il1:ioff+il2)
self%fdlcrow(il1:il2) = fdlcpak(ioff+il1:ioff+il2)
self%fdlrow (il1:il2) = fdlpak (ioff+il1:ioff+il2)
self%flamrol(il1:il2) = flampal(ioff+il1:ioff+il2)
self%flamrow(il1:il2) = flampak(ioff+il1:ioff+il2)
self%flanrow(il1:il2) = flanpak(ioff+il1:ioff+il2)
self%flanrol(il1:il2) = flanpal(ioff+il1:ioff+il2)
self%flgcrow(il1:il2) = flgcpak(ioff+il1:ioff+il2)
self%flgrow (il1:il2) = flgpak (ioff+il1:ioff+il2)
self%flkrrow(il1:il2) = flkrpak(ioff+il1:ioff+il2)
self%flkurow(il1:il2) = flkupak(ioff+il1:ioff+il2)
self%flndrow(il1:il2) = flndpak(ioff+il1:ioff+il2)
self%fsamrol(il1:il2) = fsampal(ioff+il1:ioff+il2)
self%fsamrow(il1:il2) = fsampak(ioff+il1:ioff+il2)
self%fsanrol(il1:il2) = fsanpal(ioff+il1:ioff+il2)
self%fsanrow(il1:il2) = fsanpak(ioff+il1:ioff+il2)
self%fsdcrow(il1:il2) = fsdcpak(ioff+il1:ioff+il2)
self%fsdrol (il1:il2) = fsdpal (ioff+il1:ioff+il2)
self%fsdrow (il1:il2) = fsdpak (ioff+il1:ioff+il2)
self%fsfrol (il1:il2) = fsfpal (ioff+il1:ioff+il2)
self%fsgcrow(il1:il2) = fsgcpak(ioff+il1:ioff+il2)
self%fsgirol(il1:il2) = fsgipal(ioff+il1:ioff+il2)
self%fsgorol(il1:il2) = fsgopal(ioff+il1:ioff+il2)
self%fsgrow (il1:il2) = fsgpak (ioff+il1:ioff+il2)
self%fsirol (il1:il2) = fsipal (ioff+il1:ioff+il2)
self%fslorol(il1:il2) = fslopal(ioff+il1:ioff+il2)
self%fslorow(il1:il2) = fslopak(ioff+il1:ioff+il2)
self%fsorow (il1:il2) = fsopak (ioff+il1:ioff+il2)
self%fsrcrow(il1:il2) = fsrcpak(ioff+il1:ioff+il2)
self%fsrrow (il1:il2) = fsrpak (ioff+il1:ioff+il2)
self%fsscrow(il1:il2) = fsscpak(ioff+il1:ioff+il2)
self%fssrow (il1:il2) = fsspak (ioff+il1:ioff+il2)
self%fsvrol (il1:il2) = fsvpal (ioff+il1:ioff+il2)
self%fsvrow (il1:il2) = fsvpak (ioff+il1:ioff+il2)
self%gamrow (il1:il2) = gampak (ioff+il1:ioff+il2)
self%gicnrow(il1:il2) = gicnpak(ioff+il1:ioff+il2)
self%gtarow (il1:il2) = gtapak (ioff+il1:ioff+il2)
self%gtrow  (il1:il2) = gtpak  (ioff+il1:ioff+il2)
self%hflrow (il1:il2) = hflpak (ioff+il1:ioff+il2)
self%hfsrow (il1:il2) = hfspak (ioff+il1:ioff+il2)
self%hsearol(il1:il2) = hseapal(ioff+il1:ioff+il2)
self%ofsgrol(il1:il2) = ofsgpal(ioff+il1:ioff+il2)
self%olrrow (il1:il2) = olrpak (ioff+il1:ioff+il2)
self%olrcrow(il1:il2) = olrcpak(ioff+il1:ioff+il2)
self%parrol (il1:il2) = parpal (ioff+il1:ioff+il2)
self%pblhrow(il1:il2) = pblhpak(ioff+il1:ioff+il2)
self%pbltrow(il1:il2) = pbltpak(ioff+il1:ioff+il2)
self%pchfrow(il1:il2) = pchfpak(ioff+il1:ioff+il2)
self%pcpcrow(il1:il2) = pcpcpak(ioff+il1:ioff+il2)
self%pcprow (il1:il2) = pcppak (ioff+il1:ioff+il2)
self%pcpsrow(il1:il2) = pcpspak(ioff+il1:ioff+il2)
self%phisrow(il1:il2) = phispak(ioff+il1:ioff+il2)
self%plhfrow(il1:il2) = plhfpak(ioff+il1:ioff+il2)
self%pmslrol(il1:il2) = pmslpal(ioff+il1:ioff+il2)
self%psarow (il1:il2) = psapak (ioff+il1:ioff+il2)
self%pshfrow(il1:il2) = pshfpak(ioff+il1:ioff+il2)
self%psirow (il1:il2) = psipak (ioff+il1:ioff+il2)
self%pwatrow(il1:il2) = pwatpak(ioff+il1:ioff+il2)
self%pwatrom(il1:il2) = pwatpam(ioff+il1:ioff+il2)
self%qfsrow (il1:il2) = qfspak (ioff+il1:ioff+il2)
self%qfslrol(il1:il2) = qfslpal(ioff+il1:ioff+il2)
self%qfsorol(il1:il2) = qfsopal(ioff+il1:ioff+il2)
self%qfxrow (il1:il2) = qfxpak (ioff+il1:ioff+il2)
self%qtphrom(il1:il2) = qtphpam(ioff+il1:ioff+il2)
self%qtpfrom(il1:il2) = qtpfpam(ioff+il1:ioff+il2)
self%qtptrom(il1:il2) = qtptpam(ioff+il1:ioff+il2)
self%rainsrol(il1:il2)= rainspal(ioff+il1:ioff+il2)
self%sicnrow(il1:il2) = sicnpak(ioff+il1:ioff+il2)
self%sicrow (il1:il2) = sicpak (ioff+il1:ioff+il2)
self%sigxrow(il1:il2) = sigxpak(ioff+il1:ioff+il2)
self%slimrol(il1:il2) = slimpal(ioff+il1:ioff+il2)
self%slimrlw(il1:il2) = slimplw(ioff+il1:ioff+il2)
self%slimrsh(il1:il2) = slimpsh(ioff+il1:ioff+il2)
self%slimrlh(il1:il2) = slimplh(ioff+il1:ioff+il2)
self%snorow (il1:il2) = snopak (ioff+il1:ioff+il2)
self%snowsrol(il1:il2)= snowspal(ioff+il1:ioff+il2)
self%sqrow  (il1:il2) = sqpak  (ioff+il1:ioff+il2)
self%srhrow (il1:il2) = srhpak (ioff+il1:ioff+il2)
self%srhnrow(il1:il2) = srhnpak(ioff+il1:ioff+il2)
self%srhxrow(il1:il2) = srhxpak(ioff+il1:ioff+il2)
self%stmnrow(il1:il2) = stmnpak(ioff+il1:ioff+il2)
self%stmxrow(il1:il2) = stmxpak(ioff+il1:ioff+il2)
self%strow  (il1:il2) = stpak  (ioff+il1:ioff+il2)
self%surow  (il1:il2) = supak  (ioff+il1:ioff+il2)
self%svrow  (il1:il2) = svpak  (ioff+il1:ioff+il2)
self%swarow (il1:il2) = swapak (ioff+il1:ioff+il2)
self%swarol (il1:il2) = swapal (ioff+il1:ioff+il2)
self%swxrow (il1:il2) = swxpak (ioff+il1:ioff+il2)
self%swxurow(il1:il2) = swxupak(ioff+il1:ioff+il2)
self%swxvrow(il1:il2) = swxvpak(ioff+il1:ioff+il2)
self%tcvrow (il1:il2) = tcvpak (ioff+il1:ioff+il2)
self%tfxrow (il1:il2) = tfxpak (ioff+il1:ioff+il2)
self%ufsrol (il1:il2) = ufspal (ioff+il1:ioff+il2)
self%ufsrow (il1:il2) = ufspak (ioff+il1:ioff+il2)
self%ufsirol(il1:il2) = ufsipal(ioff+il1:ioff+il2)
self%ufsorol(il1:il2) = ufsopal(ioff+il1:ioff+il2)
self%vfsrol (il1:il2) = vfspal (ioff+il1:ioff+il2)
self%vfsrow (il1:il2) = vfspak (ioff+il1:ioff+il2)
self%vfsirol(il1:il2) = vfsipal(ioff+il1:ioff+il2)
self%vfsorol(il1:il2) = vfsopal(ioff+il1:ioff+il2)
self%snorot(il1:il2,:)=snopat(ioff+il1:ioff+il2,:)
self%gtrot (il1:il2,:)=gtpat (ioff+il1:ioff+il2,:)
self%gtrox (il1:il2,:)=gtpax (ioff+il1:ioff+il2,:)
self%emisrot(il1:il2,:)=emispat(ioff+il1:ioff+il2,:)
self%xlmrot(il1:il2,:,:)=xlmpat(ioff+il1:ioff+il2,:,:)
!
self%fsdbrol (il1:il2,:)  = fsdbpal (ioff+il1:ioff+il2,:)
self%fsfbrol (il1:il2,:)  = fsfbpal (ioff+il1:ioff+il2,:)
self%csdbrol (il1:il2,:)  = csdbpal (ioff+il1:ioff+il2,:)
self%csfbrol (il1:il2,:)  = csfbpal (ioff+il1:ioff+il2,:)
self%fssbrol (il1:il2,:)  = fssbpal (ioff+il1:ioff+il2,:)
self%fsscbrol (il1:il2,:) = fsscbpal (ioff+il1:ioff+il2,:)
self%wrkarol (il1:il2,:)  = wrkapal (ioff+il1:ioff+il2,:)
self%wrkbrol (il1:il2,:)  = wrkbpal (ioff+il1:ioff+il2,:)
self%clbrot (il1:il2,:)=clbpat (ioff+il1:ioff+il2,:)
self%csbrot (il1:il2,:)=csbpat (ioff+il1:ioff+il2,:)
self%csdrot (il1:il2,:)=csdpat (ioff+il1:ioff+il2,:)
self%csfrot (il1:il2,:)=csfpat (ioff+il1:ioff+il2,:)
self%fdlrot (il1:il2,:)=fdlpat (ioff+il1:ioff+il2,:)
self%fdlcrot(il1:il2,:)=fdlcpat(ioff+il1:ioff+il2,:)
self%flgrot (il1:il2,:)=flgpat (ioff+il1:ioff+il2,:)
self%fsdrot (il1:il2,:)=fsdpat (ioff+il1:ioff+il2,:)
self%fsfrot (il1:il2,:)=fsfpat (ioff+il1:ioff+il2,:)
self%fsgrot (il1:il2,:)=fsgpat (ioff+il1:ioff+il2,:)
self%fsirot (il1:il2,:)=fsipat (ioff+il1:ioff+il2,:)
self%fsvrot (il1:il2,:)=fsvpat (ioff+il1:ioff+il2,:)
self%parrot (il1:il2,:)=parpat (ioff+il1:ioff+il2,:)
!
self%fsdbrot (il1:il2,:,:)  = fsdbpat (ioff+il1:ioff+il2,:,:)
self%fsfbrot (il1:il2,:,:)  = fsfbpat (ioff+il1:ioff+il2,:,:)
self%csdbrot (il1:il2,:,:)  = csdbpat (ioff+il1:ioff+il2,:,:)
self%csfbrot (il1:il2,:,:)  = csfbpat (ioff+il1:ioff+il2,:,:)
self%fssbrot (il1:il2,:,:)  = fssbpat (ioff+il1:ioff+il2,:,:)
self%fsscbrot(il1:il2,:,:)  = fsscbpat(ioff+il1:ioff+il2,:,:)
!
!
!     * land surface arrays.
!
self%alicrot(il1:il2,:,:)=alicpat(ioff+il1:ioff+il2,:,:)
self%alvcrot(il1:il2,:,:)=alvcpat(ioff+il1:ioff+il2,:,:)
self%fcanrot(il1:il2,:,:)=fcanpat(ioff+il1:ioff+il2,:,:)
self%lnz0rot(il1:il2,:,:)=lnz0pat(ioff+il1:ioff+il2,:,:)
self%cmasrot(il1:il2,:,:)=cmaspat(ioff+il1:ioff+il2,:,:)
self%lamnrot(il1:il2,:,:)=lamnpat(ioff+il1:ioff+il2,:,:)
self%lamxrot(il1:il2,:,:)=lamxpat(ioff+il1:ioff+il2,:,:)
self%rootrot(il1:il2,:,:)=rootpat(ioff+il1:ioff+il2,:,:)

self%gflxrow(il1:il2,:)  =gflxpak (ioff+il1:ioff+il2,:)
!
self%hfcgrow(il1:il2,:) = hfcgpak(ioff+il1:ioff+il2,:)
self%hmfgrow(il1:il2,:) = hmfgpak(ioff+il1:ioff+il2,:)
self%qfvgrow(il1:il2,:) = qfvgpak(ioff+il1:ioff+il2,:)
self%tgrow  (il1:il2,:) = tgpak  (ioff+il1:ioff+il2,:)
self%wgfrow (il1:il2,:) = wgfpak (ioff+il1:ioff+il2,:)
self%wglrow (il1:il2,:) = wglpak (ioff+il1:ioff+il2,:)
self%sandrot(il1:il2,:,:)=sandpat(ioff+il1:ioff+il2,:,:)
self%clayrot(il1:il2,:,:)=claypat(ioff+il1:ioff+il2,:,:)
self%orgmrot(il1:il2,:,:)=orgmpat(ioff+il1:ioff+il2,:,:)
self%tgrot  (il1:il2,:,:)=tgpat  (ioff+il1:ioff+il2,:,:)
self%thlqrot(il1:il2,:,:)=thlqpat(ioff+il1:ioff+il2,:,:)
self%thicrot(il1:il2,:,:)=thicpat(ioff+il1:ioff+il2,:,:)
if (kount>kstart) then
self%dlzwrot(il1:il2,:,:)=dlzwpat(ioff+il1:ioff+il2,:,:)
self%porgrot(il1:il2,:,:)=porgpat(ioff+il1:ioff+il2,:,:)
self%thfcrot(il1:il2,:,:)=thfcpat(ioff+il1:ioff+il2,:,:)
self%thlwrot(il1:il2,:,:)=thlwpat(ioff+il1:ioff+il2,:,:)
self%thrrot (il1:il2,:,:)=thrpat (ioff+il1:ioff+il2,:,:)
self%thmrot (il1:il2,:,:)=thmpat (ioff+il1:ioff+il2,:,:)
self%birot  (il1:il2,:,:)=bipat (ioff+il1:ioff+il2,:,:)
self%psisrot(il1:il2,:,:)=psispat(ioff+il1:ioff+il2,:,:)
self%grksrot(il1:il2,:,:)=grkspat(ioff+il1:ioff+il2,:,:)
self%thrarot(il1:il2,:,:)=thrapat(ioff+il1:ioff+il2,:,:)
self%hcpsrot(il1:il2,:,:)=hcpspat(ioff+il1:ioff+il2,:,:)
self%tcsrot (il1:il2,:,:)=tcspat (ioff+il1:ioff+il2,:,:)
self%psiwrot(il1:il2,:,:)=psiwpat(ioff+il1:ioff+il2,:,:)
self%zbtwrot(il1:il2,:,:)=zbtwpat(ioff+il1:ioff+il2,:,:)
self%isndrot(il1:il2,:,:)=isndpat(ioff+il1:ioff+il2,:,:)
  !
self%algdvrot(il1:il2,:) =algdvpat(ioff+il1:ioff+il2,:)
self%algdnrot(il1:il2,:) =algdnpat(ioff+il1:ioff+il2,:)
self%algwvrot(il1:il2,:) =algwvpat(ioff+il1:ioff+il2,:)
self%algwnrot(il1:il2,:) =algwnpat(ioff+il1:ioff+il2,:)
self%igdrrot(il1:il2,:)  =igdrpat(ioff+il1:ioff+il2,:)
end if

!
! * TKE fields
!
self%tkemrow (il1:il2,:) = tkempak (ioff+il1:ioff+il2,:)
self%xlmrow  (il1:il2,:) = xlmpak  (ioff+il1:ioff+il2,:)
self%svarrow (il1:il2,:) = svarpak (ioff+il1:ioff+il2,:)

self%anrow  (il1:il2) = anpak  (ioff+il1:ioff+il2)
self%drrow  (il1:il2) = drpak  (ioff+il1:ioff+il2)
self%flggrow(il1:il2) = flggpak(ioff+il1:ioff+il2)
self%flgnrow(il1:il2) = flgnpak(ioff+il1:ioff+il2)
self%flgvrow(il1:il2) = flgvpak(ioff+il1:ioff+il2)
self%fnlarow(il1:il2) = fnlapak(ioff+il1:ioff+il2)
self%fnrow  (il1:il2) = fnpak  (ioff+il1:ioff+il2)
self%fsggrow(il1:il2) = fsggpak(ioff+il1:ioff+il2)
self%fsgnrow(il1:il2) = fsgnpak(ioff+il1:ioff+il2)
self%fsgvrow(il1:il2) = fsgvpak(ioff+il1:ioff+il2)
self%fvgrow (il1:il2) = fvgpak (ioff+il1:ioff+il2)
self%fvnrow (il1:il2) = fvnpak (ioff+il1:ioff+il2)
self%gsnorow(il1:il2) = gsnopak(ioff+il1:ioff+il2)
self%hfcnrow(il1:il2) = hfcnpak(ioff+il1:ioff+il2)
self%hfcvrow(il1:il2) = hfcvpak(ioff+il1:ioff+il2)
self%hflgrow(il1:il2) = hflgpak(ioff+il1:ioff+il2)
self%hflnrow(il1:il2) = hflnpak(ioff+il1:ioff+il2)
self%hflvrow(il1:il2) = hflvpak(ioff+il1:ioff+il2)
self%hfsgrow(il1:il2) = hfsgpak(ioff+il1:ioff+il2)
self%hfsnrow(il1:il2) = hfsnpak(ioff+il1:ioff+il2)
self%hfsvrow(il1:il2) = hfsvpak(ioff+il1:ioff+il2)
self%hmfnrow(il1:il2) = hmfnpak(ioff+il1:ioff+il2)
self%hmfvrow(il1:il2) = hmfvpak(ioff+il1:ioff+il2)
self%mvrow  (il1:il2) = mvpak  (ioff+il1:ioff+il2)
self%pcpnrow(il1:il2) = pcpnpak(ioff+il1:ioff+il2)
self%pigrow (il1:il2) = pigpak (ioff+il1:ioff+il2)
self%pinrow (il1:il2) = pinpak (ioff+il1:ioff+il2)
self%pivfrow(il1:il2) = pivfpak(ioff+il1:ioff+il2)
self%pivlrow(il1:il2) = pivlpak(ioff+il1:ioff+il2)
self%qfgrow (il1:il2) = qfgpak (ioff+il1:ioff+il2)
self%qfnrow (il1:il2) = qfnpak (ioff+il1:ioff+il2)
self%qfvfrow(il1:il2) = qfvfpak(ioff+il1:ioff+il2)
self%qfvlrow(il1:il2) = qfvlpak(ioff+il1:ioff+il2)
self%rhonrow(il1:il2) = rhonpak(ioff+il1:ioff+il2)
self%rofnrow(il1:il2) = rofnpak(ioff+il1:ioff+il2)
self%roforol(il1:il2) = rofopal(ioff+il1:ioff+il2)
self%roforow(il1:il2) = rofopak(ioff+il1:ioff+il2)
self%rofrol (il1:il2) = rofpal (ioff+il1:ioff+il2)
self%rofrow (il1:il2) = rofpak (ioff+il1:ioff+il2)
self%rofvrow(il1:il2) = rofvpak(ioff+il1:ioff+il2)
self%rovgrow(il1:il2) = rovgpak(ioff+il1:ioff+il2)
self%skygrow(il1:il2) = skygpak(ioff+il1:ioff+il2)
self%skynrow(il1:il2) = skynpak(ioff+il1:ioff+il2)
self%smltrow(il1:il2) = smltpak(ioff+il1:ioff+il2)
self%tbasrow(il1:il2) = tbaspak(ioff+il1:ioff+il2)
self%tnrow  (il1:il2) = tnpak  (ioff+il1:ioff+il2)
self%ttrow  (il1:il2) = ttpak  (ioff+il1:ioff+il2)
self%tvrow  (il1:il2) = tvpak  (ioff+il1:ioff+il2)
self%wtrgrow(il1:il2) = wtrgpak(ioff+il1:ioff+il2)
self%wtrnrow(il1:il2) = wtrnpak(ioff+il1:ioff+il2)
self%wtrvrow(il1:il2) = wtrvpak(ioff+il1:ioff+il2)
self%wvfrow (il1:il2) = wvfpak (ioff+il1:ioff+il2)
self%wvlrow (il1:il2) = wvlpak (ioff+il1:ioff+il2)
self%znrow  (il1:il2) = znpak  (ioff+il1:ioff+il2)
self%garow  (il1:il2) = gapak  (ioff+il1:ioff+il2)
self%hblrow (il1:il2) = hblpak (ioff+il1:ioff+il2)
self%ilmorow(il1:il2) = ilmopak(ioff+il1:ioff+il2)
self%petrow(il1:il2)  = petpak (ioff+il1:ioff+il2)
self%rofbrow(il1:il2) = rofbpak(ioff+il1:ioff+il2)
self%rofsrow(il1:il2) = rofspak(ioff+il1:ioff+il2)
self%uerow  (il1:il2) = uepak  (ioff+il1:ioff+il2)
self%wsnorow(il1:il2) = wsnopak(ioff+il1:ioff+il2)
self%wtabrow(il1:il2) = wtabpak(ioff+il1:ioff+il2)
self%zpndrow(il1:il2) = zpndpak(ioff+il1:ioff+il2)
self%refrow (il1:il2) = refpak (ioff+il1:ioff+il2)
self%bcsnrow(il1:il2) = bcsnpak(ioff+il1:ioff+il2)
self%depbrow(il1:il2) = depbpak(ioff+il1:ioff+il2)
!
self%cldt3hrow(il1:il2)=cldt3hpak(ioff+il1:ioff+il2)
self%hfl3hrow (il1:il2)=hfl3hpak (ioff+il1:ioff+il2)
self%hfs3hrow (il1:il2)=hfs3hpak (ioff+il1:ioff+il2)
self%rof3hrol (il1:il2)=rof3hpal (ioff+il1:ioff+il2)
self%wgl3hrow (il1:il2)=wgl3hpak (ioff+il1:ioff+il2)
self%wgf3hrow (il1:il2)=wgf3hpak (ioff+il1:ioff+il2)
self%pcp3hrow (il1:il2)=pcp3hpak (ioff+il1:ioff+il2)
self%pcpc3hrow(il1:il2)=pcpc3hpak(ioff+il1:ioff+il2)
self%pcpl3hrow(il1:il2)=pcpl3hpak(ioff+il1:ioff+il2)
self%pcps3hrow(il1:il2)=pcps3hpak(ioff+il1:ioff+il2)
self%pcpn3hrow(il1:il2)=pcpn3hpak(ioff+il1:ioff+il2)
self%fdl3hrow (il1:il2)=fdl3hpak (ioff+il1:ioff+il2)
self%fdlc3hrow(il1:il2)=fdlc3hpak(ioff+il1:ioff+il2)
self%flg3hrow (il1:il2)=flg3hpak (ioff+il1:ioff+il2)
self%fss3hrow (il1:il2)=fss3hpak (ioff+il1:ioff+il2)
self%fssc3hrow(il1:il2)=fssc3hpak(ioff+il1:ioff+il2)
self%fsd3hrow (il1:il2)=fsd3hpak (ioff+il1:ioff+il2)
self%fsg3hrow (il1:il2)=fsg3hpak (ioff+il1:ioff+il2)
self%fsgc3hrow(il1:il2)=fsgc3hpak(ioff+il1:ioff+il2)
self%sq3hrow  (il1:il2)=sq3hpak  (ioff+il1:ioff+il2)
self%st3hrow  (il1:il2)=st3hpak  (ioff+il1:ioff+il2)
self%su3hrow  (il1:il2)=su3hpak  (ioff+il1:ioff+il2)
self%sv3hrow  (il1:il2)=sv3hpak  (ioff+il1:ioff+il2)

self%olr3hrow(il1:il2)  = olr3hpak(ioff+il1:ioff+il2)
self%fsr3hrow(il1:il2)  = fsr3hpak(ioff+il1:ioff+il2)
self%olrc3hrow(il1:il2) = olrc3hpak(ioff+il1:ioff+il2)
self%fsrc3hrow(il1:il2) = fsrc3hpak(ioff+il1:ioff+il2)
self%fso3hrow(il1:il2)  = fso3hpak(ioff+il1:ioff+il2)
self%pwat3hrow(il1:il2) = pwat3hpak(ioff+il1:ioff+il2)
self%clwt3hrow(il1:il2) = clwt3hpak(ioff+il1:ioff+il2)
self%cict3hrow(il1:il2) = cict3hpak(ioff+il1:ioff+il2)
self%pmsl3hrow(il1:il2) = pmsl3hpak(ioff+il1:ioff+il2)
!
!  * instantaneous variables for sampling
!
self%swrol(il1:il2)    = swpal(ioff+il1:ioff+il2)
self%srhrol(il1:il2)     = srhpal(ioff+il1:ioff+il2)
self%pcprol(il1:il2)     = pcppal(ioff+il1:ioff+il2)
self%pcpnrol(il1:il2)    = pcpnpal(ioff+il1:ioff+il2)
self%pcpcrol(il1:il2)    = pcpcpal(ioff+il1:ioff+il2)
self%qfsirol(il1:il2)    = qfsipal(ioff+il1:ioff+il2)
self%qfnrol(il1:il2)     = qfnpal(ioff+il1:ioff+il2)
self%qfvfrol(il1:il2)    = qfvfpal(ioff+il1:ioff+il2)
self%ufsinstrol(il1:il2) = ufsinstpal(ioff+il1:ioff+il2)
self%vfsinstrol(il1:il2) = vfsinstpal(ioff+il1:ioff+il2)
self%hflirol(il1:il2)    = hflipal(ioff+il1:ioff+il2)
self%hfsirol(il1:il2)    = hfsipal(ioff+il1:ioff+il2)
self%fdlrol(il1:il2)     = fdlpal(ioff+il1:ioff+il2)
self%flgrol(il1:il2)     = flgpal(ioff+il1:ioff+il2)
self%fssrol(il1:il2)     = fsspal(ioff+il1:ioff+il2)
self%fsgrol(il1:il2)     = fsgpal(ioff+il1:ioff+il2)
self%fsscrol(il1:il2)    = fsscpal(ioff+il1:ioff+il2)
self%fsgcrol(il1:il2)    = fsgcpal(ioff+il1:ioff+il2)
self%fdlcrol(il1:il2)    = fdlcpal(ioff+il1:ioff+il2)
self%fsorol(il1:il2)     = fsopal(ioff+il1:ioff+il2)
self%fsrrol(il1:il2)     = fsrpal(ioff+il1:ioff+il2)
self%olrrol(il1:il2)     = olrpal(ioff+il1:ioff+il2)
self%olrcrol(il1:il2)    = olrcpal(ioff+il1:ioff+il2)
self%fsrcrol(il1:il2)    = fsrcpal(ioff+il1:ioff+il2)
self%pwatirol(il1:il2)   = pwatipal(ioff+il1:ioff+il2)
self%cldtrol(il1:il2)    = cldtpal(ioff+il1:ioff+il2)
self%clwtrol(il1:il2)    = clwtpal(ioff+il1:ioff+il2)
self%cictrol(il1:il2)    = cictpal(ioff+il1:ioff+il2)
self%baltrol(il1:il2)    = baltpal(ioff+il1:ioff+il2)
self%pmslirol(il1:il2)   = pmslipal(ioff+il1:ioff+il2)
self%cdcbrol(il1:il2)    = cdcbpal(ioff+il1:ioff+il2)
self%cscbrol(il1:il2)    = cscbpal(ioff+il1:ioff+il2)
self%gtrol(il1:il2)      = gtpal(ioff+il1:ioff+il2)
self%tcdrol(il1:il2)     = tcdpal(ioff+il1:ioff+il2)
self%bcdrol(il1:il2)     = bcdpal(ioff+il1:ioff+il2)
self%psrol(il1:il2)      = pspal(ioff+il1:ioff+il2)
self%strol(il1:il2)      = stpal(ioff+il1:ioff+il2)
self%surol(il1:il2)      = supal(ioff+il1:ioff+il2)
self%svrol(il1:il2)      = svpal(ioff+il1:ioff+il2)

self%dmcrol(il1:il2,:)  = dmcpal(ioff+il1:ioff+il2,:)
self%tarol(il1:il2,:)   = tapal(ioff+il1:ioff+il2,:)
self%uarol(il1:il2,:)   = uapal(ioff+il1:ioff+il2,:)
self%varol(il1:il2,:)   = vapal(ioff+il1:ioff+il2,:)
self%qarol(il1:il2,:)   = qapal(ioff+il1:ioff+il2,:)
self%rhrol(il1:il2,:)   = rhpal(ioff+il1:ioff+il2,:)
self%zgrol(il1:il2,:)   = zgpal(ioff+il1:ioff+il2,:)
self%rkhrol(il1:il2,:)  = rkhpal(ioff+il1:ioff+il2,:)
self%rkmrol(il1:il2,:)  = rkmpal(ioff+il1:ioff+il2,:)
self%rkqrol(il1:il2,:)  = rkqpal(ioff+il1:ioff+il2,:)

self%ttprol(il1:il2,:)  = ttppal(ioff+il1:ioff+il2,:)
self%ttpprol(il1:il2,:) = ttpppal(ioff+il1:ioff+il2,:)
self%ttpvrol(il1:il2,:) = ttpvpal(ioff+il1:ioff+il2,:)
self%ttplrol(il1:il2,:) = ttplpal(ioff+il1:ioff+il2,:)
self%ttpsrol(il1:il2,:) = ttpspal(ioff+il1:ioff+il2,:)
self%ttlcrol(il1:il2,:) = ttlcpal(ioff+il1:ioff+il2,:)
self%ttscrol(il1:il2,:) = ttscpal(ioff+il1:ioff+il2,:)
self%ttpcrol(il1:il2,:) = ttpcpal(ioff+il1:ioff+il2,:)
self%ttpmrol(il1:il2,:) = ttpmpal(ioff+il1:ioff+il2,:)

self%qtprol(il1:il2,:)  = qtppal(ioff+il1:ioff+il2,:)
self%qtpprol(il1:il2,:) = qtpppal(ioff+il1:ioff+il2,:)
self%qtpvrol(il1:il2,:) = qtpvpal(ioff+il1:ioff+il2,:)
self%qtpcrol(il1:il2,:) = qtpcpal(ioff+il1:ioff+il2,:)
self%qtpmrol(il1:il2,:) = qtpmpal(ioff+il1:ioff+il2,:)

self%anrot(il1:il2,:)=anpat(ioff+il1:ioff+il2,:)
self%dpthrot(il1:il2,:)=dpthpat(ioff+il1:ioff+il2,:)
self%drnrot(il1:il2,:)=drnpat(ioff+il1:ioff+il2,:)
self%fnrot(il1:il2,:)=fnpat(ioff+il1:ioff+il2,:)
self%mvrot(il1:il2,:)=mvpat(ioff+il1:ioff+il2,:)
self%qavrot(il1:il2,:)=qavpat(ioff+il1:ioff+il2,:)
self%rhonrot(il1:il2,:)=rhonpat(ioff+il1:ioff+il2,:)
self%socirot(il1:il2,:)=socipat(ioff+il1:ioff+il2,:)
self%tavrot(il1:il2,:)=tavpat(ioff+il1:ioff+il2,:)
self%tbasrot(il1:il2,:)=tbaspat(ioff+il1:ioff+il2,:)
self%tnrot(il1:il2,:)=tnpat(ioff+il1:ioff+il2,:)
self%tpndrot(il1:il2,:)=tpndpat(ioff+il1:ioff+il2,:)
self%ttrot(il1:il2,:)=ttpat(ioff+il1:ioff+il2,:)
self%tvrot(il1:il2,:)=tvpat(ioff+il1:ioff+il2,:)
self%wsnorot(il1:il2,:)=wsnopat(ioff+il1:ioff+il2,:)
self%wvfrot(il1:il2,:)=wvfpat(ioff+il1:ioff+il2,:)
self%wvlrot(il1:il2,:)=wvlpat(ioff+il1:ioff+il2,:)
self%zpndrot(il1:il2,:)=zpndpat(ioff+il1:ioff+il2,:)
self%refrot(il1:il2,:)=refpat(ioff+il1:ioff+il2,:)
self%bcsnrot(il1:il2,:)=bcsnpat(ioff+il1:ioff+il2,:)
!
self%farerot(il1:il2,:)=farepat(ioff+il1:ioff+il2,:)
self%tsfsrot(il1:il2,:,:)=tsfspat(ioff+il1:ioff+il2,:,:)
#if defined (agcm_ctem)

self%rmatcrot  (il1:il2,:,:,:) = rmatcpat  (ioff+il1:ioff+il2,:,:,:)
self%rtctmrot  (il1:il2,:,:,:) = rtctmpat  (ioff+il1:ioff+il2,:,:,:)

self%cfcanrot  (il1:il2,:,:) = cfcanpat  (ioff+il1:ioff+il2,:,:)
self%zolncrot  (il1:il2,:,:) = zolncpat  (ioff+il1:ioff+il2,:,:)
self%ailcrot   (il1:il2,:,:) = ailcpat   (ioff+il1:ioff+il2,:,:)
self%cmascrot  (il1:il2,:,:) = cmascpat  (ioff+il1:ioff+il2,:,:)
self%calvcrot  (il1:il2,:,:) = calvcpat  (ioff+il1:ioff+il2,:,:)
self%calicrot  (il1:il2,:,:) = calicpat  (ioff+il1:ioff+il2,:,:)
self%paicrot   (il1:il2,:,:) = paicpat   (ioff+il1:ioff+il2,:,:)
self%slaicrot  (il1:il2,:,:) = slaicpat  (ioff+il1:ioff+il2,:,:)
self%fcancrot  (il1:il2,:,:) = fcancpat  (ioff+il1:ioff+il2,:,:)
self%todfcrot  (il1:il2,:,:) = todfcpat  (ioff+il1:ioff+il2,:,:)
self%ailcgrot  (il1:il2,:,:) = ailcgpat  (ioff+il1:ioff+il2,:,:)
self%slairot   (il1:il2,:,:) = slaipat   (ioff+il1:ioff+il2,:,:)

self%fsnowrtl  (il1:il2,:)     = fsnowptl  (ioff+il1:ioff+il2,:)
self%tcanortl  (il1:il2,:)     = tcanoptl  (ioff+il1:ioff+il2,:)
self%tcansrtl  (il1:il2,:)     = tcansptl  (ioff+il1:ioff+il2,:)
self%tartl     (il1:il2,:)     = taptl     (ioff+il1:ioff+il2,:)
self%cfluxcsrot(il1:il2,:)     = cfluxcspat(ioff+il1:ioff+il2,:)
self%cfluxcgrot(il1:il2,:)     = cfluxcgpat(ioff+il1:ioff+il2,:)
self%co2cg1rot (il1:il2,:,:)   = co2cg1pat (ioff+il1:ioff+il2,:,:)
self%co2cg2rot (il1:il2,:,:)   = co2cg2pat (ioff+il1:ioff+il2,:,:)
self%co2cs1rot (il1:il2,:,:)   = co2cs1pat (ioff+il1:ioff+il2,:,:)
self%co2cs2rot (il1:il2,:,:)   = co2cs2pat (ioff+il1:ioff+il2,:,:)
self%ancgrtl   (il1:il2,:,:)   = ancgptl   (ioff+il1:ioff+il2,:,:)
self%ancsrtl   (il1:il2,:,:)   = ancsptl   (ioff+il1:ioff+il2,:,:)
self%rmlcgrtl  (il1:il2,:,:)   = rmlcgptl  (ioff+il1:ioff+il2,:,:)
self%rmlcsrtl  (il1:il2,:,:)   = rmlcsptl  (ioff+il1:ioff+il2,:,:)

self%tbarrtl   (il1:il2,:,:)   = tbarptl   (ioff+il1:ioff+il2,:,:)
self%tbarcrtl  (il1:il2,:,:)   = tbarcptl  (ioff+il1:ioff+il2,:,:)
self%tbarcsrtl (il1:il2,:,:)   = tbarcsptl (ioff+il1:ioff+il2,:,:)
self%tbargrtl  (il1:il2,:,:)   = tbargptl  (ioff+il1:ioff+il2,:,:)
self%tbargsrtl (il1:il2,:,:)   = tbargsptl (ioff+il1:ioff+il2,:,:)
self%thliqcrtl (il1:il2,:,:)   = thliqcptl (ioff+il1:ioff+il2,:,:)
self%thliqgrtl (il1:il2,:,:)   = thliqgptl (ioff+il1:ioff+il2,:,:)
self%thicecrtl (il1:il2,:,:)   = thicecptl (ioff+il1:ioff+il2,:,:)
!
!     * invariant.
!
self%wetfrow   (il1:il2)       = wetfpak   (ioff+il1:ioff+il2)
self%wetsrow   (il1:il2)       = wetspak   (ioff+il1:ioff+il2)
self%lghtrow   (il1:il2)       = lghtpak   (ioff+il1:ioff+il2)
!
!     * time varying.
!
self%soilcrot  (il1:il2,:,:)   = soilcpat  (ioff+il1:ioff+il2,:,:)
self%litrcrot  (il1:il2,:,:)   = litrcpat  (ioff+il1:ioff+il2,:,:)
self%rootcrot  (il1:il2,:,:)   = rootcpat  (ioff+il1:ioff+il2,:,:)
self%stemcrot  (il1:il2,:,:)   = stemcpat  (ioff+il1:ioff+il2,:,:)
self%gleafcrot (il1:il2,:,:)   = gleafcpat (ioff+il1:ioff+il2,:,:)
self%bleafcrot (il1:il2,:,:)   = bleafcpat (ioff+il1:ioff+il2,:,:)
self%fallhrot  (il1:il2,:,:)   = fallhpat  (ioff+il1:ioff+il2,:,:)
self%posphrot  (il1:il2,:,:)   = posphpat  (ioff+il1:ioff+il2,:,:)
self%leafsrot  (il1:il2,:,:)   = leafspat  (ioff+il1:ioff+il2,:,:)
self%growtrot  (il1:il2,:,:)   = growtpat  (ioff+il1:ioff+il2,:,:)
self%lastrrot  (il1:il2,:,:)   = lastrpat  (ioff+il1:ioff+il2,:,:)
self%lastsrot  (il1:il2,:,:)   = lastspat  (ioff+il1:ioff+il2,:,:)
self%thisylrot (il1:il2,:,:)   = thisylpat (ioff+il1:ioff+il2,:,:)
self%stemhrot  (il1:il2,:,:)   = stemhpat  (ioff+il1:ioff+il2,:,:)
self%roothrot  (il1:il2,:,:)   = roothpat  (ioff+il1:ioff+il2,:,:)
self%tempcrot  (il1:il2,:,:)   = tempcpat  (ioff+il1:ioff+il2,:,:)
self%ailcbrot  (il1:il2,:,:)   = ailcbpat  (ioff+il1:ioff+il2,:,:)
self%bmasvrot  (il1:il2,:,:)   = bmasvpat  (ioff+il1:ioff+il2,:,:)
self%veghrot   (il1:il2,:,:)   = veghpat   (ioff+il1:ioff+il2,:,:)
self%rootdrot  (il1:il2,:,:)   = rootdpat  (ioff+il1:ioff+il2,:,:)
!
self%prefrot   (il1:il2,:,:)   = prefpat   (ioff+il1:ioff+il2,:,:)
self%newfrot   (il1:il2,:,:)   = newfpat   (ioff+il1:ioff+il2,:,:)
!
self%cvegrot   (il1:il2,:)     = cvegpat   (ioff+il1:ioff+il2,:)
self%cdebrot   (il1:il2,:)     = cdebpat   (ioff+il1:ioff+il2,:)
self%chumrot   (il1:il2,:)     = chumpat   (ioff+il1:ioff+il2,:)
self%fcolrot   (il1:il2,:)     = fcolpat   (ioff+il1:ioff+il2,:)
!
!     * ctem diagnostic output fields.
!     * NOTE THAT SAMPLED FIELDS DON'T HAVE TO BE
!     * unpacked since they are zeroed out in
!     * sfcproc2 prior to accumulation over tiles !
!
self%cfnprow(il1:il2) = cfnppak(ioff+il1:ioff+il2)
self%cfnerow(il1:il2) = cfnepak(ioff+il1:ioff+il2)
self%cfrvrow(il1:il2) = cfrvpak(ioff+il1:ioff+il2)
self%cfgprow(il1:il2) = cfgppak(ioff+il1:ioff+il2)
self%cfnbrow(il1:il2) = cfnbpak(ioff+il1:ioff+il2)
self%cffvrow(il1:il2) = cffvpak(ioff+il1:ioff+il2)
self%cffdrow(il1:il2) = cffdpak(ioff+il1:ioff+il2)
self%cflvrow(il1:il2) = cflvpak(ioff+il1:ioff+il2)
self%cfldrow(il1:il2) = cfldpak(ioff+il1:ioff+il2)
self%cflhrow(il1:il2) = cflhpak(ioff+il1:ioff+il2)
self%cbrnrow(il1:il2) = cbrnpak(ioff+il1:ioff+il2)
self%cfrhrow(il1:il2) = cfrhpak(ioff+il1:ioff+il2)
self%cfhtrow(il1:il2) = cfhtpak(ioff+il1:ioff+il2)
self%cflfrow(il1:il2) = cflfpak(ioff+il1:ioff+il2)
self%cfrdrow(il1:il2) = cfrdpak(ioff+il1:ioff+il2)
self%cfrgrow(il1:il2) = cfrgpak(ioff+il1:ioff+il2)
self%cfrmrow(il1:il2) = cfrmpak(ioff+il1:ioff+il2)
self%cfnlrow(il1:il2) = cfnlpak(ioff+il1:ioff+il2)
self%cfnsrow(il1:il2) = cfnspak(ioff+il1:ioff+il2)
self%cfnrrow(il1:il2) = cfnrpak(ioff+il1:ioff+il2)
self%ch4hrow(il1:il2) = ch4hpak(ioff+il1:ioff+il2)
self%ch4nrow(il1:il2) = ch4npak(ioff+il1:ioff+il2)
self%wfrarow(il1:il2) = wfrapak(ioff+il1:ioff+il2)
self%cw1drow(il1:il2) = cw1dpak(ioff+il1:ioff+il2)
self%cw2drow(il1:il2) = cw2dpak(ioff+il1:ioff+il2)
self%fcolrow(il1:il2) = fcolpak(ioff+il1:ioff+il2)

!
! instantaneous output (used for subdaily output)
!
self%cfgprol(il1:il2) = cfgppal(ioff+il1:ioff+il2)
self%cfrvrol(il1:il2) = cfrvpal(ioff+il1:ioff+il2)
self%cfrhrol(il1:il2) = cfrhpal(ioff+il1:ioff+il2)
self%cfrdrol(il1:il2) = cfrdpal(ioff+il1:ioff+il2)

#endif
#if defined explvol
!
!     * explosive volcano fields.
!
self%vtaurow(il1:il2) = vtaupak(ioff+il1:ioff+il2)
self%vtaurol(il1:il2) = vtaupal(ioff+il1:ioff+il2)
self%troprow(il1:il2) = troppak(ioff+il1:ioff+il2)
self%troprol(il1:il2) = troppal(ioff+il1:ioff+il2)

nil = il2-il1+1

self%sw_ext_sa_row(il1:il2,:,:) = SPREAD(sw_ext_sa_pak(ioffz+il1z,:,:),1,nil)
self%sw_ext_sa_rol(il1:il2,:,:) = SPREAD(sw_ext_sa_pal(ioffz+il1z,:,:),1,nil)
self%sw_ssa_sa_row(il1:il2,:,:) = SPREAD(sw_ssa_sa_pak(ioffz+il1z,:,:),1,nil)
self%sw_ssa_sa_rol(il1:il2,:,:) = SPREAD(sw_ssa_sa_pal(ioffz+il1z,:,:),1,nil)
self%sw_g_sa_row(il1:il2,:,:)   = SPREAD(sw_g_sa_pak(ioffz+il1z,:,:),1,nil)
self%sw_g_sa_rol(il1:il2,:,:)   = SPREAD(sw_g_sa_pal(ioffz+il1z,:,:),1,nil)

self%lw_ext_sa_row(il1:il2,:,:) = SPREAD(lw_ext_sa_pak(ioffz+il1z,:,:),1,nil)
self%lw_ext_sa_rol(il1:il2,:,:) = SPREAD(lw_ext_sa_pal(ioffz+il1z,:,:),1,nil)
self%lw_ssa_sa_row(il1:il2,:,:) = SPREAD(lw_ssa_sa_pak(ioffz+il1z,:,:),1,nil)
self%lw_ssa_sa_rol(il1:il2,:,:) = SPREAD(lw_ssa_sa_pal(ioffz+il1z,:,:),1,nil)
self%lw_g_sa_row(il1:il2,:,:)   = SPREAD(lw_g_sa_pak(ioffz+il1z,:,:),1,nil)
self%lw_g_sa_rol(il1:il2,:,:)   = SPREAD(lw_g_sa_pal(ioffz+il1z,:,:),1,nil)

self%w055_ext_sa_row(il1:il2,:) = SPREAD(w055_ext_sa_pak(ioffz+il1z,:),1,nil)
self%w055_ext_sa_rol(il1:il2,:) = SPREAD(w055_ext_sa_pal(ioffz+il1z,:),1,nil)
self%w110_ext_sa_row(il1:il2,:) = SPREAD(w110_ext_sa_pak(ioffz+il1z,:),1,nil)
self%w110_ext_sa_rol(il1:il2,:) = SPREAD(w110_ext_sa_pal(ioffz+il1z,:),1,nil)
self%pressure_sa_row(il1:il2,:) = SPREAD(pressure_sa_pak(ioffz+il1z,:),1,nil)
self%pressure_sa_rol(il1:il2,:) = SPREAD(pressure_sa_pal(ioffz+il1z,:),1,nil)

self%w055_vtau_sa_row(il1:il2) = w055_vtau_sa_pak(ioff+il1:ioff+il2)
self%w055_vtau_sa_rol(il1:il2) = w055_vtau_sa_pal(ioff+il1:ioff+il2)
self%w110_vtau_sa_row(il1:il2) = w110_vtau_sa_pak(ioff+il1:ioff+il2)
self%w110_vtau_sa_rol(il1:il2) = w110_vtau_sa_pal(ioff+il1:ioff+il2)

self%w055_ext_gcm_sa_row(il1:il2,:) = w055_ext_gcm_sa_pak(ioff+il1:ioff+il2,:)
self%w055_ext_gcm_sa_rol(il1:il2,:) = w055_ext_gcm_sa_pal(ioff+il1:ioff+il2,:)
self%w110_ext_gcm_sa_row(il1:il2,:) = w110_ext_gcm_sa_pak(ioff+il1:ioff+il2,:)
self%w110_ext_gcm_sa_rol(il1:il2,:) = w110_ext_gcm_sa_pal(ioff+il1:ioff+il2,:)

#endif
!
!     * lakes fields.
!
self%blakrow(il1:il2) = blakpak(ioff+il1:ioff+il2)
self%hlakrow(il1:il2) = hlakpak(ioff+il1:ioff+il2)
self%ldmxrow(il1:il2) = ldmxpak(ioff+il1:ioff+il2)
self%llakrow(il1:il2) = llakpak(ioff+il1:ioff+il2)
self%lrimrow(il1:il2) = lrimpak(ioff+il1:ioff+il2)
self%lrinrow(il1:il2) = lrinpak(ioff+il1:ioff+il2)
self%luimrow(il1:il2) = luimpak(ioff+il1:ioff+il2)
self%luinrow(il1:il2) = luinpak(ioff+il1:ioff+il2)
self%lzicrow(il1:il2) = lzicpak(ioff+il1:ioff+il2)
#if defined (cslm)
self%delurow(il1:il2) = delupak(ioff+il1:ioff+il2)
self%dtmprow(il1:il2) = dtmppak(ioff+il1:ioff+il2)
self%expwrow(il1:il2) = expwpak(ioff+il1:ioff+il2)
self%gredrow(il1:il2) = gredpak(ioff+il1:ioff+il2)
self%nlklrow(il1:il2) = nlklpak(ioff+il1:ioff+il2)
self%rhomrow(il1:il2) = rhompak(ioff+il1:ioff+il2)
self%t0lkrow(il1:il2) = t0lkpak(ioff+il1:ioff+il2)
self%tkelrow(il1:il2) = tkelpak(ioff+il1:ioff+il2)
self%flglrow(il1:il2) = flglpak(ioff+il1:ioff+il2)
self%fnlrow (il1:il2) = fnlpak (ioff+il1:ioff+il2)
self%fsglrow(il1:il2) = fsglpak(ioff+il1:ioff+il2)
self%hfclrow(il1:il2) = hfclpak(ioff+il1:ioff+il2)
self%hfllrow(il1:il2) = hfllpak(ioff+il1:ioff+il2)
self%hfslrow(il1:il2) = hfslpak(ioff+il1:ioff+il2)
self%hmflrow(il1:il2) = hmflpak(ioff+il1:ioff+il2)
self%pilrow (il1:il2) = pilpak (ioff+il1:ioff+il2)
self%qflrow (il1:il2) = qflpak (ioff+il1:ioff+il2)
!
self%tlakrow(il1:il2,:) = tlakpak(ioff+il1:ioff+il2,:)
#endif
#if defined (flake)
self%lshprow(il1:il2) = lshppak(ioff+il1:ioff+il2)
self%ltavrow(il1:il2) = ltavpak(ioff+il1:ioff+il2)
self%lticrow(il1:il2) = lticpak(ioff+il1:ioff+il2)
self%ltmxrow(il1:il2) = ltmxpak(ioff+il1:ioff+il2)
self%ltsnrow(il1:il2) = ltsnpak(ioff+il1:ioff+il2)
self%ltwbrow(il1:il2) = ltwbpak(ioff+il1:ioff+il2)
self%lzsnrow(il1:il2) = lzsnpak(ioff+il1:ioff+il2)
#endif
!
!     * emission fields.
!
self%eostrow(il1:il2) = eostpak(ioff+il1:ioff+il2)
self%eostrol(il1:il2) = eostpal(ioff+il1:ioff+il2)
  !
self%escvrow(il1:il2) = escvpak(ioff+il1:ioff+il2)
self%ehcvrow(il1:il2) = ehcvpak(ioff+il1:ioff+il2)
self%esevrow(il1:il2) = esevpak(ioff+il1:ioff+il2)
self%ehevrow(il1:il2) = ehevpak(ioff+il1:ioff+il2)
#if defined transient_aerosol_emissions
self%fbbcrow(il1:il2,:) = fbbcpak(ioff+il1:ioff+il2,:)
self%fbbcrol(il1:il2,:) = fbbcpal(ioff+il1:ioff+il2,:)
self%fairrow(il1:il2,:) = fairpak(ioff+il1:ioff+il2,:)
self%fairrol(il1:il2,:) = fairpal(ioff+il1:ioff+il2,:)
#if defined emists
self%sairrow(il1:il2) = sairpak(ioff+il1:ioff+il2)
self%ssfcrow(il1:il2) = ssfcpak(ioff+il1:ioff+il2)
self%sbiorow(il1:il2) = sbiopak(ioff+il1:ioff+il2)
self%sshirow(il1:il2) = sshipak(ioff+il1:ioff+il2)
self%sstkrow(il1:il2) = sstkpak(ioff+il1:ioff+il2)
self%sfirrow(il1:il2) = sfirpak(ioff+il1:ioff+il2)
self%sairrol(il1:il2) = sairpal(ioff+il1:ioff+il2)
self%ssfcrol(il1:il2) = ssfcpal(ioff+il1:ioff+il2)
self%sbiorol(il1:il2) = sbiopal(ioff+il1:ioff+il2)
self%sshirol(il1:il2) = sshipal(ioff+il1:ioff+il2)
self%sstkrol(il1:il2) = sstkpal(ioff+il1:ioff+il2)
self%sfirrol(il1:il2) = sfirpal(ioff+il1:ioff+il2)
self%oairrow(il1:il2) = oairpak(ioff+il1:ioff+il2)
self%osfcrow(il1:il2) = osfcpak(ioff+il1:ioff+il2)
self%obiorow(il1:il2) = obiopak(ioff+il1:ioff+il2)
self%oshirow(il1:il2) = oshipak(ioff+il1:ioff+il2)
self%ostkrow(il1:il2) = ostkpak(ioff+il1:ioff+il2)
self%ofirrow(il1:il2) = ofirpak(ioff+il1:ioff+il2)
self%oairrol(il1:il2) = oairpal(ioff+il1:ioff+il2)
self%osfcrol(il1:il2) = osfcpal(ioff+il1:ioff+il2)
self%obiorol(il1:il2) = obiopal(ioff+il1:ioff+il2)
self%oshirol(il1:il2) = oshipal(ioff+il1:ioff+il2)
self%ostkrol(il1:il2) = ostkpal(ioff+il1:ioff+il2)
self%ofirrol(il1:il2) = ofirpal(ioff+il1:ioff+il2)
self%bairrow(il1:il2) = bairpak(ioff+il1:ioff+il2)
self%bsfcrow(il1:il2) = bsfcpak(ioff+il1:ioff+il2)
self%bbiorow(il1:il2) = bbiopak(ioff+il1:ioff+il2)
self%bshirow(il1:il2) = bshipak(ioff+il1:ioff+il2)
self%bstkrow(il1:il2) = bstkpak(ioff+il1:ioff+il2)
self%bfirrow(il1:il2) = bfirpak(ioff+il1:ioff+il2)
self%bairrol(il1:il2) = bairpal(ioff+il1:ioff+il2)
self%bsfcrol(il1:il2) = bsfcpal(ioff+il1:ioff+il2)
self%bbiorol(il1:il2) = bbiopal(ioff+il1:ioff+il2)
self%bshirol(il1:il2) = bshipal(ioff+il1:ioff+il2)
self%bstkrol(il1:il2) = bstkpal(ioff+il1:ioff+il2)
self%bfirrol(il1:il2) = bfirpal(ioff+il1:ioff+il2)
#endif
#endif
#if (defined(pla) && defined(pfrc))
self%bcdpfrow(il1:il2) = bcdpfpak(ioff+il1:ioff+il2)
self%bcdpfrol(il1:il2) = bcdpfpal(ioff+il1:ioff+il2)
self%amldfrow(il1:il2,:) = amldfpak(ioff+il1:ioff+il2,:)
self%amldfrol(il1:il2,:) = amldfpal(ioff+il1:ioff+il2,:)
self%reamfrow(il1:il2,:) = reamfpak(ioff+il1:ioff+il2,:)
self%reamfrol(il1:il2,:) = reamfpal(ioff+il1:ioff+il2,:)
self%veamfrow(il1:il2,:) = veamfpak(ioff+il1:ioff+il2,:)
self%veamfrol(il1:il2,:) = veamfpal(ioff+il1:ioff+il2,:)
self%fr1frow (il1:il2,:) = fr1fpak (ioff+il1:ioff+il2,:)
self%fr1frol (il1:il2,:) = fr1fpal (ioff+il1:ioff+il2,:)
self%fr2frow (il1:il2,:) = fr2fpak (ioff+il1:ioff+il2,:)
self%fr2frol (il1:il2,:) = fr2fpal (ioff+il1:ioff+il2,:)
self%ssldfrow(il1:il2,:) = ssldfpak(ioff+il1:ioff+il2,:)
self%ssldfrol(il1:il2,:) = ssldfpal(ioff+il1:ioff+il2,:)
self%ressfrow(il1:il2,:) = ressfpak(ioff+il1:ioff+il2,:)
self%ressfrol(il1:il2,:) = ressfpal(ioff+il1:ioff+il2,:)
self%vessfrow(il1:il2,:) = vessfpak(ioff+il1:ioff+il2,:)
self%vessfrol(il1:il2,:) = vessfpal(ioff+il1:ioff+il2,:)
self%dsldfrow(il1:il2,:) = dsldfpak(ioff+il1:ioff+il2,:)
self%dsldfrol(il1:il2,:) = dsldfpal(ioff+il1:ioff+il2,:)
self%redsfrow(il1:il2,:) = redsfpak(ioff+il1:ioff+il2,:)
self%redsfrol(il1:il2,:) = redsfpal(ioff+il1:ioff+il2,:)
self%vedsfrow(il1:il2,:) = vedsfpak(ioff+il1:ioff+il2,:)
self%vedsfrol(il1:il2,:) = vedsfpal(ioff+il1:ioff+il2,:)
self%bcldfrow(il1:il2,:) = bcldfpak(ioff+il1:ioff+il2,:)
self%bcldfrol(il1:il2,:) = bcldfpal(ioff+il1:ioff+il2,:)
self%rebcfrow(il1:il2,:) = rebcfpak(ioff+il1:ioff+il2,:)
self%rebcfrol(il1:il2,:) = rebcfpal(ioff+il1:ioff+il2,:)
self%vebcfrow(il1:il2,:) = vebcfpak(ioff+il1:ioff+il2,:)
self%vebcfrol(il1:il2,:) = vebcfpal(ioff+il1:ioff+il2,:)
self%ocldfrow(il1:il2,:) = ocldfpak(ioff+il1:ioff+il2,:)
self%ocldfrol(il1:il2,:) = ocldfpal(ioff+il1:ioff+il2,:)
self%reocfrow(il1:il2,:) = reocfpak(ioff+il1:ioff+il2,:)
self%reocfrol(il1:il2,:) = reocfpal(ioff+il1:ioff+il2,:)
self%veocfrow(il1:il2,:) = veocfpak(ioff+il1:ioff+il2,:)
self%veocfrol(il1:il2,:) = veocfpal(ioff+il1:ioff+il2,:)
self%zcdnfrow(il1:il2,:) = zcdnfpak(ioff+il1:ioff+il2,:)
self%zcdnfrol(il1:il2,:) = zcdnfpal(ioff+il1:ioff+il2,:)
self%bcicfrow(il1:il2,:) = bcicfpak(ioff+il1:ioff+il2,:)
self%bcicfrol(il1:il2,:) = bcicfpal(ioff+il1:ioff+il2,:)
#endif
!
!     * tracer arrays.
!
self%xfsrow (il1:il2,:) = xfspak (ioff+il1:ioff+il2,:)
self%xsfxrol(il1:il2,:) = xsfxpal(ioff+il1:ioff+il2,:)
self%xsfxrow(il1:il2,:) = xsfxpak(ioff+il1:ioff+il2,:)
self%xsrfrow(il1:il2,:) = xsrfpak(ioff+il1:ioff+il2,:)
self%xsrfrol(il1:il2,:) = xsrfpal(ioff+il1:ioff+il2,:)
self%xtviros(il1:il2,:) = xtvipas(ioff+il1:ioff+il2,:)
self%xtvirow(il1:il2,:) = xtvipak(ioff+il1:ioff+il2,:)
self%xtvirom(il1:il2,:) = xtvipam(ioff+il1:ioff+il2,:)
self%xtpfrom(il1:il2,:) = xtpfpam(ioff+il1:ioff+il2,:)
self%xtphrom(il1:il2,:) = xtphpam(ioff+il1:ioff+il2,:)
self%xtptrom(il1:il2,:) = xtptpam(ioff+il1:ioff+il2,:)
self%xwf0rol(il1:il2,:,:) = xwf0pal(ioff+il1:ioff+il2,:,:)
self%xwfmrol(il1:il2,:,:) = xwfmpal(ioff+il1:ioff+il2,:,:)
!
self%h2o2rol(il1:il2,:) = h2o2pal(ioff+il1:ioff+il2,:)
self%h2o2row(il1:il2,:) = h2o2pak(ioff+il1:ioff+il2,:)
self%hno3rol(il1:il2,:) = hno3pal(ioff+il1:ioff+il2,:)
self%hno3row(il1:il2,:) = hno3pak(ioff+il1:ioff+il2,:)
self%nh3rol (il1:il2,:) = nh3pal (ioff+il1:ioff+il2,:)
self%nh3row (il1:il2,:) = nh3pak (ioff+il1:ioff+il2,:)
self%nh4rol (il1:il2,:) = nh4pal (ioff+il1:ioff+il2,:)
self%nh4row (il1:il2,:) = nh4pak (ioff+il1:ioff+il2,:)
self%no3rol (il1:il2,:) = no3pal (ioff+il1:ioff+il2,:)
self%no3row (il1:il2,:) = no3pak (ioff+il1:ioff+il2,:)
self%o3rol  (il1:il2,:) = o3pal  (ioff+il1:ioff+il2,:)
self%o3row  (il1:il2,:) = o3pak  (ioff+il1:ioff+il2,:)
self%ohrol  (il1:il2,:) = ohpal  (ioff+il1:ioff+il2,:)
self%ohrow  (il1:il2,:) = ohpak  (ioff+il1:ioff+il2,:)

self%tbndrol(il1:il2,:) = tbndpal(ioff+il1:ioff+il2,:)
self%tbndrow(il1:il2,:) = tbndpak(ioff+il1:ioff+il2,:)
self%ea55rol(il1:il2,:) = ea55pal(ioff+il1:ioff+il2,:)
self%ea55row(il1:il2,:) = ea55pak(ioff+il1:ioff+il2,:)
self%rkmrow (il1:il2,:) = rkmpak (ioff+il1:ioff+il2,:)
self%rkhrow (il1:il2,:) = rkhpak (ioff+il1:ioff+il2,:)
self%rkqrow (il1:il2,:) = rkqpak (ioff+il1:ioff+il2,:)
!
self%iseedrow(il1:il2,:) = iseedpak(ioff+il1:ioff+il2,:)
!
do i=il1,il2
self%spotrow(il1:il2) = spotpak(ioff+il1:ioff+il2)
self%st01row(il1:il2) = st01pak(ioff+il1:ioff+il2)
self%st02row(il1:il2) = st02pak(ioff+il1:ioff+il2)
self%st03row(il1:il2) = st03pak(ioff+il1:ioff+il2)
self%st04row(il1:il2) = st04pak(ioff+il1:ioff+il2)
self%st06row(il1:il2) = st06pak(ioff+il1:ioff+il2)
self%st13row(il1:il2) = st13pak(ioff+il1:ioff+il2)
self%st14row(il1:il2) = st14pak(ioff+il1:ioff+il2)
self%st15row(il1:il2) = st15pak(ioff+il1:ioff+il2)
self%st16row(il1:il2) = st16pak(ioff+il1:ioff+il2)
self%st17row(il1:il2) = st17pak(ioff+il1:ioff+il2)
self%suz0row(il1:il2) = suz0pak(ioff+il1:ioff+il2)
self%suz0rol(il1:il2) = suz0pal(ioff+il1:ioff+il2)
self%pdsfrow(il1:il2) = pdsfpak(ioff+il1:ioff+il2)
self%pdsfrol(il1:il2) = pdsfpal(ioff+il1:ioff+il2)
end do
!
!     * conditional arrays.
!
#if defined rad_flux_profs
self%fsaurow(il1:il2,:) = fsaupak(ioff+il1:ioff+il2,:)
self%fsadrow(il1:il2,:) = fsadpak(ioff+il1:ioff+il2,:)
self%flaurow(il1:il2,:) = flaupak(ioff+il1:ioff+il2,:)
self%fladrow(il1:il2,:) = fladpak(ioff+il1:ioff+il2,:)
self%fscurow(il1:il2,:) = fscupak(ioff+il1:ioff+il2,:)
self%fscdrow(il1:il2,:) = fscdpak(ioff+il1:ioff+il2,:)
self%flcurow(il1:il2,:) = flcupak(ioff+il1:ioff+il2,:)
self%flcdrow(il1:il2,:) = flcdpak(ioff+il1:ioff+il2,:)
#endif
self%fsaurol(il1:il2,:) = fsaupal(ioff+il1:ioff+il2,:)
self%fsadrol(il1:il2,:) = fsadpal(ioff+il1:ioff+il2,:)
self%flaurol(il1:il2,:) = flaupal(ioff+il1:ioff+il2,:)
self%fladrol(il1:il2,:) = fladpal(ioff+il1:ioff+il2,:)
self%fscurol(il1:il2,:) = fscupal(ioff+il1:ioff+il2,:)
self%fscdrol(il1:il2,:) = fscdpal(ioff+il1:ioff+il2,:)
self%flcurol(il1:il2,:) = flcupal(ioff+il1:ioff+il2,:)
self%flcdrol(il1:il2,:) = flcdpal(ioff+il1:ioff+il2,:)

#if defined radforce

      !--- upward and downward all-sky and clear-sky fluxes
self%fsaurow_r(il1:il2,1:ilev+2,1:nrfp) = fsaupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%fsadrow_r(il1:il2,1:ilev+2,1:nrfp) = fsadpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%flaurow_r(il1:il2,1:ilev+2,1:nrfp) = flaupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%fladrow_r(il1:il2,1:ilev+2,1:nrfp) = fladpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%fscurow_r(il1:il2,1:ilev+2,1:nrfp) = fscupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%fscdrow_r(il1:il2,1:ilev+2,1:nrfp) = fscdpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%flcurow_r(il1:il2,1:ilev+2,1:nrfp) = flcupak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%flcdrow_r(il1:il2,1:ilev+2,1:nrfp) = flcdpak_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%fsaurol_r(il1:il2,1:ilev+2,1:nrfp) = fsaupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%fsadrol_r(il1:il2,1:ilev+2,1:nrfp) = fsadpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%flaurol_r(il1:il2,1:ilev+2,1:nrfp) = flaupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%fladrol_r(il1:il2,1:ilev+2,1:nrfp) = fladpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%fscurol_r(il1:il2,1:ilev+2,1:nrfp) = fscupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%fscdrol_r(il1:il2,1:ilev+2,1:nrfp) = fscdpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%flcurol_r(il1:il2,1:ilev+2,1:nrfp) = flcupal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)
self%flcdrol_r(il1:il2,1:ilev+2,1:nrfp) = flcdpal_r(ioff+il1:ioff+il2,1:ilev+2,1:nrfp)

      !--- temperature perturbation (t_* - t_o) for each perturbation
self%rdtrow_r (il1:il2,1:ilev,1:nrfp) = rdtpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
self%rdtrol_r (il1:il2,1:ilev,1:nrfp) = rdtpal_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
self%rdtrom_r (il1:il2,1:ilev,1:nrfp) = rdtpam_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)

      !--- heating rates for each perturbation
self%hrsrow_r (il1:il2,1:ilev,1:nrfp) = hrspak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
self%hrlrow_r (il1:il2,1:ilev,1:nrfp) = hrlpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)

self%hrscrow_r (il1:il2,1:ilev,1:nrfp) = hrscpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)
self%hrlcrow_r (il1:il2,1:ilev,1:nrfp) = hrlcpak_r (ioff+il1:ioff+il2,1:ilev,1:nrfp)

      !--- surface fluxes from secondary radiation calls
self%csbrol_r(il1:il2,1:nrfp)  = csbpal_r(ioff+il1:ioff+il2,1:nrfp)
self%fsgrol_r(il1:il2,1:nrfp)  = fsgpal_r(ioff+il1:ioff+il2,1:nrfp)
self%fssrol_r(il1:il2,1:nrfp)  = fsspal_r(ioff+il1:ioff+il2,1:nrfp)
self%fsscrol_r(il1:il2,1:nrfp) = fsscpal_r(ioff+il1:ioff+il2,1:nrfp)
self%clbrol_r(il1:il2,1:nrfp)  = clbpal_r(ioff+il1:ioff+il2,1:nrfp)
self%flgrol_r(il1:il2,1:nrfp)  = flgpal_r(ioff+il1:ioff+il2,1:nrfp)
self%fdlrol_r(il1:il2,1:nrfp)  = fdlpal_r(ioff+il1:ioff+il2,1:nrfp)
self%fdlcrol_r(il1:il2,1:nrfp) = fdlcpal_r(ioff+il1:ioff+il2,1:nrfp)
self%fsrrol_r(il1:il2,1:nrfp)  = fsrpal_r(ioff+il1:ioff+il2,1:nrfp)
self%fsrcrol_r(il1:il2,1:nrfp) = fsrcpal_r(ioff+il1:ioff+il2,1:nrfp)
self%fsorol_r(il1:il2,1:nrfp)  = fsopal_r(ioff+il1:ioff+il2,1:nrfp)
self%olrrol_r(il1:il2,1:nrfp)  = olrpal_r(ioff+il1:ioff+il2,1:nrfp)
self%olrcrol_r(il1:il2,1:nrfp) = olrcpal_r(ioff+il1:ioff+il2,1:nrfp)
self%fslorol_r(il1:il2,1:nrfp) = fslopal_r(ioff+il1:ioff+il2,1:nrfp)

      do m = 1, im
self%csbrot_r(il1:il2,m,1:nrfp) = csbpat_r(ioff+il1:ioff+il2,m,1:nrfp)
self%clbrot_r(il1:il2,m,1:nrfp) = clbpat_r(ioff+il1:ioff+il2,m,1:nrfp)
self%fsgrot_r(il1:il2,m,1:nrfp) = fsgpat_r(ioff+il1:ioff+il2,m,1:nrfp)
self%flgrot_r(il1:il2,m,1:nrfp) = flgpat_r(ioff+il1:ioff+il2,m,1:nrfp)
      end do ! m

      !--- vertical level index of tropopause height
self%kthrol(il1:il2) = kthpal(ioff+il1:ioff+il2)
#endif
#if defined qconsav
self%qaddrow(il1:il2,1) = qaddpak(ioff+il1:ioff+il2,1)
self%qaddrow(il1:il2,2) = qaddpak(ioff+il1:ioff+il2,2)
self%qtphrow(il1:il2,1) = qtphpak(ioff+il1:ioff+il2,1)
self%qtphrow(il1:il2,2) = qtphpak(ioff+il1:ioff+il2,2)
#endif
!
#if defined tprhs
self%ttprow (il1:il2,:) = ttppak (ioff+il1:ioff+il2,:)
#endif
#if defined qprhs
self%qtprow (il1:il2,:) = qtppak (ioff+il1:ioff+il2,:)
#endif
#if defined uprhs
self%utprow (il1:il2,:) = utppak (ioff+il1:ioff+il2,:)
#endif
#if defined vrphs
self%vtprow (il1:il2,:) = vtppak (ioff+il1:ioff+il2,:)
#endif
#if defined qconsav
self%qtpfrow(il1:il2,:) = qtpfpak(ioff+il1:ioff+il2,:)
#endif
#if defined tprhsc
self%ttpcrow(il1:il2,:) = ttpcpak(ioff+il1:ioff+il2,:)
self%ttpkrow(il1:il2,:) = ttpkpak(ioff+il1:ioff+il2,:)
self%ttpmrow(il1:il2,:) = ttpmpak(ioff+il1:ioff+il2,:)
self%ttpnrow(il1:il2,:) = ttpnpak(ioff+il1:ioff+il2,:)
self%ttpprow(il1:il2,:) = ttpppak(ioff+il1:ioff+il2,:)
self%ttpvrow(il1:il2,:) = ttpvpak(ioff+il1:ioff+il2,:)
#endif
#if (defined (tprhsc) || defined (radforce))
self%ttplrow(il1:il2,:) = ttplpak(ioff+il1:ioff+il2,:)
self%ttpsrow(il1:il2,:) = ttpspak(ioff+il1:ioff+il2,:)
self%ttscrow(il1:il2,:) = ttscpak(ioff+il1:ioff+il2,:)
self%ttlcrow(il1:il2,:) = ttlcpak(ioff+il1:ioff+il2,:)
#endif
#if defined qprhsc
self%qtpcrow(il1:il2,:) = qtpcpak(ioff+il1:ioff+il2,:)
self%qtpmrow(il1:il2,:) = qtpmpak(ioff+il1:ioff+il2,:)
self%qtpprow(il1:il2,:) = qtpppak(ioff+il1:ioff+il2,:)
self%qtpvrow(il1:il2,:) = qtpvpak(ioff+il1:ioff+il2,:)
#endif
#if defined uprhsc
self%utpcrow(il1:il2,:) = utpcpak(ioff+il1:ioff+il2,:)
self%utpgrow(il1:il2,:) = utpgpak(ioff+il1:ioff+il2,:)
self%utpnrow(il1:il2,:) = utpnpak(ioff+il1:ioff+il2,:)
self%utpsrow(il1:il2,:) = utpspak(ioff+il1:ioff+il2,:)
self%utpvrow(il1:il2,:) = utpvpak(ioff+il1:ioff+il2,:)
#endif
#if defined vrphsc
self%vtpcrow(il1:il2,:) = vtpcpak(ioff+il1:ioff+il2,:)
self%vtpgrow(il1:il2,:) = vtpgpak(ioff+il1:ioff+il2,:)
self%vtpnrow(il1:il2,:) = vtpnpak(ioff+il1:ioff+il2,:)
self%vtpsrow(il1:il2,:) = vtpspak(ioff+il1:ioff+il2,:)
self%vtpvrow(il1:il2,:) = vtpvpak(ioff+il1:ioff+il2,:)
#endif
!
#if defined xconsav
self%xaddrow(il1:il2,:,:) = xaddpak(ioff+il1:ioff+il2,:,:)
self%xaddrow(il1:il2,:,:) = xaddpak(ioff+il1:ioff+il2,:,:)
self%xtphrow(il1:il2,:,:) = xtphpak(ioff+il1:ioff+il2,:,:)
self%xtphrow(il1:il2,:,:) = xtphpak(ioff+il1:ioff+il2,:,:)
#endif
#if defined xprhs
self%xtprow (il1:il2,:,:) = xtppak (ioff+il1:ioff+il2,:,:)
#endif
#if defined xconsav
self%xtpfrow(il1:il2,:,:) = xtpfpak(ioff+il1:ioff+il2,:,:)
#endif
#if defined xprhsc
self%xtpcrow(il1:il2,:,:) = xtpcpak(ioff+il1:ioff+il2,:,:)
self%xtpmrow(il1:il2,:,:) = xtpmpak(ioff+il1:ioff+il2,:,:)
self%xtpprow(il1:il2,:,:) = xtpppak(ioff+il1:ioff+il2,:,:)
self%xtpvrow(il1:il2,:,:) = xtpvpak(ioff+il1:ioff+il2,:,:)
#endif
#if defined x01
self%x01row (il1:il2,:,:) = x01pak (ioff+il1:ioff+il2,:,:)
#endif
#if defined x02
self%x02row (il1:il2,:,:) = x02pak (ioff+il1:ioff+il2,:,:)
#endif
#if defined x03
self%x03row (il1:il2,:,:) = x03pak (ioff+il1:ioff+il2,:,:)
#endif
#if defined x04
self%x04row (il1:il2,:,:) = x04pak (ioff+il1:ioff+il2,:,:)
#endif
#if defined x05
self%x05row (il1:il2,:,:) = x05pak (ioff+il1:ioff+il2,:,:)
#endif
#if defined x06
self%x06row (il1:il2,:,:) = x06pak (ioff+il1:ioff+il2,:,:)
#endif
#if defined x07
self%x07row (il1:il2,:,:) = x07pak (ioff+il1:ioff+il2,:,:)
#endif
#if defined x08
self%x08row (il1:il2,:,:) = x08pak (ioff+il1:ioff+il2,:,:)
#endif
#if defined x09
self%x09row (il1:il2,:,:) = x09pak (ioff+il1:ioff+il2,:,:)
#endif
#if defined xtraconv
self%bcdrow (il1:il2) = bcdpak (ioff+il1:ioff+il2)
self%bcsrow (il1:il2) = bcspak (ioff+il1:ioff+il2)
self%caperow(il1:il2) = capepak(ioff+il1:ioff+il2)
self%cdcbrow(il1:il2) = cdcbpak(ioff+il1:ioff+il2)
self%cinhrow(il1:il2) = cinhpak(ioff+il1:ioff+il2)
self%cscbrow(il1:il2) = cscbpak(ioff+il1:ioff+il2)
self%tcdrow (il1:il2) = tcdpak (ioff+il1:ioff+il2)
self%tcsrow (il1:il2) = tcspak (ioff+il1:ioff+il2)
!
self%dmcrow (il1:il2,:) = dmcpak (ioff+il1:ioff+il2,:)
self%smcrow (il1:il2,:) = smcpak (ioff+il1:ioff+il2,:)
self%dmcdrow(il1:il2,:) = dmcdpak(ioff+il1:ioff+il2,:)
self%dmcurow(il1:il2,:) = dmcupak(ioff+il1:ioff+il2,:)
#endif
#if defined xtrachem
self%dd4row (il1:il2) = dd4pak (ioff+il1:ioff+il2)
self%dox4row(il1:il2) = dox4pak(ioff+il1:ioff+il2)
self%doxdrow(il1:il2) = doxdpak(ioff+il1:ioff+il2)
self%esdrow (il1:il2) = esdpak (ioff+il1:ioff+il2)
self%esfsrow(il1:il2) = esfspak(ioff+il1:ioff+il2)
self%eaisrow(il1:il2) = eaispak(ioff+il1:ioff+il2)
self%estsrow(il1:il2) = estspak(ioff+il1:ioff+il2)
self%efisrow(il1:il2) = efispak(ioff+il1:ioff+il2)
self%esfbrow(il1:il2) = esfbpak(ioff+il1:ioff+il2)
self%eaibrow(il1:il2) = eaibpak(ioff+il1:ioff+il2)
self%estbrow(il1:il2) = estbpak(ioff+il1:ioff+il2)
self%efibrow(il1:il2) = efibpak(ioff+il1:ioff+il2)
self%esforow(il1:il2) = esfopak(ioff+il1:ioff+il2)
self%eaiorow(il1:il2) = eaiopak(ioff+il1:ioff+il2)
self%estorow(il1:il2) = estopak(ioff+il1:ioff+il2)
self%efiorow(il1:il2) = efiopak(ioff+il1:ioff+il2)
self%edslrow(il1:il2) = edslpak(ioff+il1:ioff+il2)
self%edsorow(il1:il2) = edsopak(ioff+il1:ioff+il2)
self%esvcrow(il1:il2) = esvcpak(ioff+il1:ioff+il2)
self%esverow(il1:il2) = esvepak(ioff+il1:ioff+il2)
self%noxdrow(il1:il2) = noxdpak(ioff+il1:ioff+il2)
self%wdd4row(il1:il2) = wdd4pak(ioff+il1:ioff+il2)
self%wdl4row(il1:il2) = wdl4pak(ioff+il1:ioff+il2)
self%wds4row(il1:il2) = wds4pak(ioff+il1:ioff+il2)
#ifndef pla
self%dddrow (il1:il2) = dddpak (ioff+il1:ioff+il2)
self%ddbrow (il1:il2) = ddbpak (ioff+il1:ioff+il2)
self%ddorow (il1:il2) = ddopak (ioff+il1:ioff+il2)
self%ddsrow (il1:il2) = ddspak (ioff+il1:ioff+il2)
self%wdldrow(il1:il2) = wdldpak(ioff+il1:ioff+il2)
self%wdlbrow(il1:il2) = wdlbpak(ioff+il1:ioff+il2)
self%wdlorow(il1:il2) = wdlopak(ioff+il1:ioff+il2)
self%wdlsrow(il1:il2) = wdlspak(ioff+il1:ioff+il2)
self%wdddrow(il1:il2) = wdddpak(ioff+il1:ioff+il2)
self%wddbrow(il1:il2) = wddbpak(ioff+il1:ioff+il2)
self%wddorow(il1:il2) = wddopak(ioff+il1:ioff+il2)
self%wddsrow(il1:il2) = wddspak(ioff+il1:ioff+il2)
self%wdsdrow(il1:il2) = wdsdpak(ioff+il1:ioff+il2)
self%wdsbrow(il1:il2) = wdsbpak(ioff+il1:ioff+il2)
self%wdsorow(il1:il2) = wdsopak(ioff+il1:ioff+il2)
self%wdssrow(il1:il2) = wdsspak(ioff+il1:ioff+il2)
self%dd6row (il1:il2) = dd6pak (ioff+il1:ioff+il2)
self%sdhprow(il1:il2) = sdhppak(ioff+il1:ioff+il2)
self%sdo3row(il1:il2) = sdo3pak(ioff+il1:ioff+il2)
self%slhprow(il1:il2) = slhppak(ioff+il1:ioff+il2)
self%slo3row(il1:il2) = slo3pak(ioff+il1:ioff+il2)
self%sshprow(il1:il2) = sshppak(ioff+il1:ioff+il2)
self%sso3row(il1:il2) = sso3pak(ioff+il1:ioff+il2)
self%wdd6row(il1:il2) = wdd6pak(ioff+il1:ioff+il2)
self%wdl6row(il1:il2) = wdl6pak(ioff+il1:ioff+il2)
self%wds6row(il1:il2) = wds6pak(ioff+il1:ioff+il2)
!
self%phdrow (il1:il2,:) = phdpak (ioff+il1:ioff+il2,:)
self%phlrow (il1:il2,:) = phlpak (ioff+il1:ioff+il2,:)
self%phsrow (il1:il2,:) = phspak (ioff+il1:ioff+il2,:)
#endif
#endif
#if defined (xtradust)
      do i=il1,il2
self%duwdrow(il1:il2) = duwdpak(ioff+il1:ioff+il2)
self%dustrow(il1:il2) = dustpak(ioff+il1:ioff+il2)
self%duthrow(il1:il2) = duthpak(ioff+il1:ioff+il2)
self%usmkrow(il1:il2) = usmkpak(ioff+il1:ioff+il2)
self%fallrow(il1:il2) = fallpak(ioff+il1:ioff+il2)
self%fa10row(il1:il2) = fa10pak(ioff+il1:ioff+il2)
self%fa2row(il1:il2) =  fa2pak(ioff+il1:ioff+il2)
self%fa1row(il1:il2) =  fa1pak(ioff+il1:ioff+il2)
self%gustrow(il1:il2) = gustpak(ioff+il1:ioff+il2)
self%zspdrow(il1:il2) = zspdpak(ioff+il1:ioff+il2)
self%vgfrrow(il1:il2) = vgfrpak(ioff+il1:ioff+il2)
self%smfrrow(il1:il2) = smfrpak(ioff+il1:ioff+il2)
      end do
#endif
#if (defined(pla) && defined(pam))
self%ssldrow(il1:il2,:)   = ssldpak(ioff+il1:ioff+il2,:)
self%ressrow(il1:il2,:)   = resspak(ioff+il1:ioff+il2,:)
self%vessrow(il1:il2,:)   = vesspak(ioff+il1:ioff+il2,:)
self%dsldrow(il1:il2,:)   = dsldpak(ioff+il1:ioff+il2,:)
self%redsrow(il1:il2,:)   = redspak(ioff+il1:ioff+il2,:)
self%vedsrow(il1:il2,:)   = vedspak(ioff+il1:ioff+il2,:)
self%bcldrow(il1:il2,:)   = bcldpak(ioff+il1:ioff+il2,:)
self%rebcrow(il1:il2,:)   = rebcpak(ioff+il1:ioff+il2,:)
self%vebcrow(il1:il2,:)   = vebcpak(ioff+il1:ioff+il2,:)
self%ocldrow(il1:il2,:)   = ocldpak(ioff+il1:ioff+il2,:)
self%reocrow(il1:il2,:)   = reocpak(ioff+il1:ioff+il2,:)
self%veocrow(il1:il2,:)   = veocpak(ioff+il1:ioff+il2,:)
self%amldrow(il1:il2,:)   = amldpak(ioff+il1:ioff+il2,:)
self%reamrow(il1:il2,:)   = reampak(ioff+il1:ioff+il2,:)
self%veamrow(il1:il2,:)   = veampak(ioff+il1:ioff+il2,:)
self%fr1row (il1:il2,:)   = fr1pak (ioff+il1:ioff+il2,:)
self%fr2row (il1:il2,:)   = fr2pak (ioff+il1:ioff+il2,:)
self%zcdnrow(il1:il2,:)   = zcdnpak(ioff+il1:ioff+il2,:)
self%bcicrow(il1:il2,:)   = bcicpak(ioff+il1:ioff+il2,:)
self%oednrow(il1:il2,:,:) = oednpak(ioff+il1:ioff+il2,:,:)
self%oercrow(il1:il2,:,:) = oercpak(ioff+il1:ioff+il2,:,:)
self%oidnrow(il1:il2,:)   = oidnpak(ioff+il1:ioff+il2,:)
self%oircrow(il1:il2,:)   = oircpak(ioff+il1:ioff+il2,:)
self%svvbrow(il1:il2,:)   = svvbpak(ioff+il1:ioff+il2,:)
self%psvvrow(il1:il2,:)   = psvvpak(ioff+il1:ioff+il2,:)
self%svmbrow(il1:il2,:,:) = svmbpak(ioff+il1:ioff+il2,:,:)
self%svcbrow(il1:il2,:,:) = svcbpak(ioff+il1:ioff+il2,:,:)
self%pnvbrow(il1:il2,:,:)  =pnvbpak(ioff+il1:ioff+il2,:,:)
self%pnmbrow(il1:il2,:,:,:)=pnmbpak(ioff+il1:ioff+il2,:,:,:)
self%pncbrow(il1:il2,:,:,:)=pncbpak(ioff+il1:ioff+il2,:,:,:)
self%psvbrow(il1:il2,:,:,:)  =psvbpak(ioff+il1:ioff+il2,:,:,:)
self%psmbrow(il1:il2,:,:,:,:)=psmbpak(ioff+il1:ioff+il2,:,:,:,:)
self%pscbrow(il1:il2,:,:,:,:)=pscbpak(ioff+il1:ioff+il2,:,:,:,:)
self%qnvbrow(il1:il2,:,:)  =qnvbpak(ioff+il1:ioff+il2,:,:)
self%qnmbrow(il1:il2,:,:,:)=qnmbpak(ioff+il1:ioff+il2,:,:,:)
self%qncbrow(il1:il2,:,:,:)=qncbpak(ioff+il1:ioff+il2,:,:,:)
self%qsvbrow(il1:il2,:,:,:)  =qsvbpak(ioff+il1:ioff+il2,:,:,:)
self%qsmbrow(il1:il2,:,:,:,:)=qsmbpak(ioff+il1:ioff+il2,:,:,:,:)
self%qscbrow(il1:il2,:,:,:,:)=qscbpak(ioff+il1:ioff+il2,:,:,:,:)
self%qgvbrow(il1:il2,:)   = qgvbpak(ioff+il1:ioff+il2,:)
self%qgmbrow(il1:il2,:,:) = qgmbpak(ioff+il1:ioff+il2,:,:)
self%qgcbrow(il1:il2,:,:) = qgcbpak(ioff+il1:ioff+il2,:,:)
self%qdvbrow(il1:il2,:)   = qdvbpak(ioff+il1:ioff+il2,:)
self%qdmbrow(il1:il2,:,:) = qdmbpak(ioff+il1:ioff+il2,:,:)
self%qdcbrow(il1:il2,:,:) = qdcbpak(ioff+il1:ioff+il2,:,:)
self%onvbrow(il1:il2,:,:)  =onvbpak(ioff+il1:ioff+il2,:,:)
self%onmbrow(il1:il2,:,:,:)=onmbpak(ioff+il1:ioff+il2,:,:,:)
self%oncbrow(il1:il2,:,:,:)=oncbpak(ioff+il1:ioff+il2,:,:,:)
self%osvbrow(il1:il2,:,:,:)  =osvbpak(ioff+il1:ioff+il2,:,:,:)
self%osmbrow(il1:il2,:,:,:,:)=osmbpak(ioff+il1:ioff+il2,:,:,:,:)
self%oscbrow(il1:il2,:,:,:,:)=oscbpak(ioff+il1:ioff+il2,:,:,:,:)
self%ogvbrow(il1:il2,:)   = ogvbpak(ioff+il1:ioff+il2,:)
self%ogmbrow(il1:il2,:,:) = ogmbpak(ioff+il1:ioff+il2,:,:)
self%ogcbrow(il1:il2,:,:) = ogcbpak(ioff+il1:ioff+il2,:,:)
self%devbrow(il1:il2,:,:) = devbpak(ioff+il1:ioff+il2,:,:)
self%pdevrow(il1:il2,:,:) = pdevpak(ioff+il1:ioff+il2,:,:)
self%dembrow(il1:il2,:,:,:)=dembpak(ioff+il1:ioff+il2,:,:,:)
self%decbrow(il1:il2,:,:,:)=decbpak(ioff+il1:ioff+il2,:,:,:)
self%divbrow(il1:il2,:)   = divbpak(ioff+il1:ioff+il2,:)
self%pdivrow(il1:il2,:)   = pdivpak(ioff+il1:ioff+il2,:)
self%dimbrow(il1:il2,:,:) = dimbpak(ioff+il1:ioff+il2,:,:)
self%dicbrow(il1:il2,:,:) = dicbpak(ioff+il1:ioff+il2,:,:)
self%revbrow(il1:il2,:,:) = revbpak(ioff+il1:ioff+il2,:,:)
self%prevrow(il1:il2,:,:) = prevpak(ioff+il1:ioff+il2,:,:)
self%rembrow(il1:il2,:,:,:)=rembpak(ioff+il1:ioff+il2,:,:,:)
self%recbrow(il1:il2,:,:,:)=recbpak(ioff+il1:ioff+il2,:,:,:)
self%rivbrow(il1:il2,:)   = rivbpak(ioff+il1:ioff+il2,:)
self%privrow(il1:il2,:)   = privpak(ioff+il1:ioff+il2,:)
self%rimbrow(il1:il2,:,:) = rimbpak(ioff+il1:ioff+il2,:,:)
self%ricbrow(il1:il2,:,:) = ricbpak(ioff+il1:ioff+il2,:,:)
self%sulirow(il1:il2,:)   = sulipak(ioff+il1:ioff+il2,:)
self%rsuirow(il1:il2,:)   = rsuipak(ioff+il1:ioff+il2,:)
self%vsuirow(il1:il2,:)   = vsuipak(ioff+il1:ioff+il2,:)
self%f1surow(il1:il2,:)   = f1supak(ioff+il1:ioff+il2,:)
self%f2surow(il1:il2,:)   = f2supak(ioff+il1:ioff+il2,:)
self%bclirow(il1:il2,:)   = bclipak(ioff+il1:ioff+il2,:)
self%rbcirow(il1:il2,:)   = rbcipak(ioff+il1:ioff+il2,:)
self%vbcirow(il1:il2,:)   = vbcipak(ioff+il1:ioff+il2,:)
self%f1bcrow(il1:il2,:)   = f1bcpak(ioff+il1:ioff+il2,:)
self%f2bcrow(il1:il2,:)   = f2bcpak(ioff+il1:ioff+il2,:)
self%oclirow(il1:il2,:)   = oclipak(ioff+il1:ioff+il2,:)
self%rocirow(il1:il2,:)   = rocipak(ioff+il1:ioff+il2,:)
self%vocirow(il1:il2,:)   = vocipak(ioff+il1:ioff+il2,:)
self%f1ocrow(il1:il2,:)   = f1ocpak(ioff+il1:ioff+il2,:)
self%f2ocrow(il1:il2,:)   = f2ocpak(ioff+il1:ioff+il2,:)
#if defined (xtrapla1)
self%sncnrow(il1:il2,:) = sncnpak(ioff+il1:ioff+il2,:)
self%ssunrow(il1:il2,:) = ssunpak(ioff+il1:ioff+il2,:)
self%scndrow(il1:il2,:) = scndpak(ioff+il1:ioff+il2,:)
self%sgsprow(il1:il2,:) = sgsppak(ioff+il1:ioff+il2,:)
self%ccnrow (il1:il2,:) = ccnpak (ioff+il1:ioff+il2,:)
self%cc02row(il1:il2,:) = cc02pak(ioff+il1:ioff+il2,:)
self%cc04row(il1:il2,:) = cc04pak(ioff+il1:ioff+il2,:)
self%cc08row(il1:il2,:) = cc08pak(ioff+il1:ioff+il2,:)
self%cc16row(il1:il2,:) = cc16pak(ioff+il1:ioff+il2,:)
self%ccnerow(il1:il2,:) = ccnepak(ioff+il1:ioff+il2,:)
self%acasrow(il1:il2,:) = acaspak(ioff+il1:ioff+il2,:)
self%acoarow(il1:il2,:) = acoapak(ioff+il1:ioff+il2,:)
self%acbcrow(il1:il2,:) = acbcpak(ioff+il1:ioff+il2,:)
self%acssrow(il1:il2,:) = acsspak(ioff+il1:ioff+il2,:)
self%acmdrow(il1:il2,:) = acmdpak(ioff+il1:ioff+il2,:)
self%ntrow  (il1:il2,:) = ntpak(ioff+il1:ioff+il2,:)
self%n20row (il1:il2,:) = n20pak(ioff+il1:ioff+il2,:)
self%n50row (il1:il2,:) = n50pak(ioff+il1:ioff+il2,:)
self%n100row(il1:il2,:) = n100pak(ioff+il1:ioff+il2,:)
self%n200row(il1:il2,:) = n200pak(ioff+il1:ioff+il2,:)
self%wtrow  (il1:il2,:) = wtpak(ioff+il1:ioff+il2,:)
self%w20row (il1:il2,:) = w20pak(ioff+il1:ioff+il2,:)
self%w50row (il1:il2,:) = w50pak(ioff+il1:ioff+il2,:)
self%w100row(il1:il2,:) = w100pak(ioff+il1:ioff+il2,:)
self%w200row(il1:il2,:) = w200pak(ioff+il1:ioff+il2,:)
self%rcrirow(il1:il2,:) = rcripak(ioff+il1:ioff+il2,:)
self%supsrow(il1:il2,:) = supspak(ioff+il1:ioff+il2,:)
self%henrrow(il1:il2,:) = henrpak(ioff+il1:ioff+il2,:)
self%o3frrow(il1:il2,:) = o3frpak(ioff+il1:ioff+il2,:)
self%h2o2frrow(il1:il2,:) = h2o2frpak(ioff+il1:ioff+il2,:)
self%wparrow(il1:il2,:) = wparpak(ioff+il1:ioff+il2,:)
self%pm25row(il1:il2,:) = pm25pak(ioff+il1:ioff+il2,:)
self%pm10row(il1:il2,:) = pm10pak(ioff+il1:ioff+il2,:)
self%dm25row(il1:il2,:) = dm25pak(ioff+il1:ioff+il2,:)
self%dm10row(il1:il2,:) = dm10pak(ioff+il1:ioff+il2,:)
self%vncnrow(il1:il2) = vncnpak(ioff+il1:ioff+il2)
self%vasnrow(il1:il2) = vasnpak(ioff+il1:ioff+il2)
self%vscdrow(il1:il2) = vscdpak(ioff+il1:ioff+il2)
self%vgsprow(il1:il2) = vgsppak(ioff+il1:ioff+il2)
self%voaerow(il1:il2) = voaepak(ioff+il1:ioff+il2)
self%vbcerow(il1:il2) = vbcepak(ioff+il1:ioff+il2)
self%vaserow(il1:il2) = vasepak(ioff+il1:ioff+il2)
self%vmderow(il1:il2) = vmdepak(ioff+il1:ioff+il2)
self%vsserow(il1:il2) = vssepak(ioff+il1:ioff+il2)
self%voawrow(il1:il2) = voawpak(ioff+il1:ioff+il2)
self%vbcwrow(il1:il2) = vbcwpak(ioff+il1:ioff+il2)
self%vaswrow(il1:il2) = vaswpak(ioff+il1:ioff+il2)
self%vmdwrow(il1:il2) = vmdwpak(ioff+il1:ioff+il2)
self%vsswrow(il1:il2) = vsswpak(ioff+il1:ioff+il2)
self%voadrow(il1:il2) = voadpak(ioff+il1:ioff+il2)
self%vbcdrow(il1:il2) = vbcdpak(ioff+il1:ioff+il2)
self%vasdrow(il1:il2) = vasdpak(ioff+il1:ioff+il2)
self%vmddrow(il1:il2) = vmddpak(ioff+il1:ioff+il2)
self%vssdrow(il1:il2) = vssdpak(ioff+il1:ioff+il2)
self%voagrow(il1:il2) = voagpak(ioff+il1:ioff+il2)
self%vbcgrow(il1:il2) = vbcgpak(ioff+il1:ioff+il2)
self%vasgrow(il1:il2) = vasgpak(ioff+il1:ioff+il2)
self%vmdgrow(il1:il2) = vmdgpak(ioff+il1:ioff+il2)
self%vssgrow(il1:il2) = vssgpak(ioff+il1:ioff+il2)
self%voacrow(il1:il2) = voacpak(ioff+il1:ioff+il2)
self%vbccrow(il1:il2) = vbccpak(ioff+il1:ioff+il2)
self%vascrow(il1:il2) = vascpak(ioff+il1:ioff+il2)
self%vmdcrow(il1:il2) = vmdcpak(ioff+il1:ioff+il2)
self%vsscrow(il1:il2) = vsscpak(ioff+il1:ioff+il2)
self%vasirow(il1:il2) = vasipak(ioff+il1:ioff+il2)
self%vas1row(il1:il2) = vas1pak(ioff+il1:ioff+il2)
self%vas2row(il1:il2) = vas2pak(ioff+il1:ioff+il2)
self%vas3row(il1:il2) = vas3pak(ioff+il1:ioff+il2)
self%vccnrow(il1:il2) = vccnpak(ioff+il1:ioff+il2)
self%vcnerow(il1:il2) = vcnepak(ioff+il1:ioff+il2)
#endif
#if defined (xtrapla2)
self%cornrow(il1:il2,:) = cornpak(ioff+il1:ioff+il2,:)
self%cormrow(il1:il2,:) = cormpak(ioff+il1:ioff+il2,:)
self%rsn1row(il1:il2,:) = rsn1pak(ioff+il1:ioff+il2,:)
self%rsm1row(il1:il2,:) = rsm1pak(ioff+il1:ioff+il2,:)
self%rsn2row(il1:il2,:) = rsn2pak(ioff+il1:ioff+il2,:)
self%rsm2row(il1:il2,:) = rsm2pak(ioff+il1:ioff+il2,:)
self%rsn3row(il1:il2,:) = rsn3pak(ioff+il1:ioff+il2,:)
self%rsm3row(il1:il2,:) = rsm3pak(ioff+il1:ioff+il2,:)
self%sdnurow(il1:il2,:,:) = sdnupak(ioff+il1:ioff+il2,:,:)
self%sdmarow(il1:il2,:,:) = sdmapak(ioff+il1:ioff+il2,:,:)
self%sdacrow(il1:il2,:,:) = sdacpak(ioff+il1:ioff+il2,:,:)
self%sdcorow(il1:il2,:,:) = sdcopak(ioff+il1:ioff+il2,:,:)
self%sssnrow(il1:il2,:,:) = sssnpak(ioff+il1:ioff+il2,:,:)
self%smdnrow(il1:il2,:,:) = smdnpak(ioff+il1:ioff+il2,:,:)
self%sianrow(il1:il2,:,:) = sianpak(ioff+il1:ioff+il2,:,:)
self%sssmrow(il1:il2,:,:) = sssmpak(ioff+il1:ioff+il2,:,:)
self%smdmrow(il1:il2,:,:) = smdmpak(ioff+il1:ioff+il2,:,:)
self%sewmrow(il1:il2,:,:) = sewmpak(ioff+il1:ioff+il2,:,:)
self%ssumrow(il1:il2,:,:) = ssumpak(ioff+il1:ioff+il2,:,:)
self%socmrow(il1:il2,:,:) = socmpak(ioff+il1:ioff+il2,:,:)
self%sbcmrow(il1:il2,:,:) = sbcmpak(ioff+il1:ioff+il2,:,:)
self%siwmrow(il1:il2,:,:) = siwmpak(ioff+il1:ioff+il2,:,:)
self%sdvlrow(il1:il2,:) = sdvlpak(ioff+il1:ioff+il2,:)
self%vrn1row(il1:il2) = vrn1pak(ioff+il1:ioff+il2)
self%vrm1row(il1:il2) = vrm1pak(ioff+il1:ioff+il2)
self%vrn2row(il1:il2) = vrn2pak(ioff+il1:ioff+il2)
self%vrm2row(il1:il2) = vrm2pak(ioff+il1:ioff+il2)
self%vrn3row(il1:il2) = vrn3pak(ioff+il1:ioff+il2)
self%vrm3row(il1:il2) = vrm3pak(ioff+il1:ioff+il2)
self%defarow(il1:il2) = defapak(ioff+il1:ioff+il2)
self%defcrow(il1:il2) = defcpak(ioff+il1:ioff+il2)
self%dmacrow(il1:il2,:) = dmacpak(ioff+il1:ioff+il2,:)
self%dmcorow(il1:il2,:) = dmcopak(ioff+il1:ioff+il2,:)
self%dnacrow(il1:il2,:) = dnacpak(ioff+il1:ioff+il2,:)
self%dncorow(il1:il2,:) = dncopak(ioff+il1:ioff+il2,:)
self%defxrow(il1:il2,:) = defxpak(ioff+il1:ioff+il2,:)
self%defnrow(il1:il2,:) = defnpak(ioff+il1:ioff+il2,:)
self%tnssrow(il1:il2) = tnsspak(ioff+il1:ioff+il2)
self%tnmdrow(il1:il2) = tnmdpak(ioff+il1:ioff+il2)
self%tniarow(il1:il2) = tniapak(ioff+il1:ioff+il2)
self%tmssrow(il1:il2) = tmsspak(ioff+il1:ioff+il2)
self%tmmdrow(il1:il2) = tmmdpak(ioff+il1:ioff+il2)
self%tmocrow(il1:il2) = tmocpak(ioff+il1:ioff+il2)
self%tmbcrow(il1:il2) = tmbcpak(ioff+il1:ioff+il2)
self%tmsprow(il1:il2) = tmsppak(ioff+il1:ioff+il2)
self%snssrow(il1:il2,:) = snsspak(ioff+il1:ioff+il2,:)
self%snmdrow(il1:il2,:) = snmdpak(ioff+il1:ioff+il2,:)
self%sniarow(il1:il2,:) = sniapak(ioff+il1:ioff+il2,:)
self%smssrow(il1:il2,:) = smsspak(ioff+il1:ioff+il2,:)
self%smmdrow(il1:il2,:) = smmdpak(ioff+il1:ioff+il2,:)
self%smocrow(il1:il2,:) = smocpak(ioff+il1:ioff+il2,:)
self%smbcrow(il1:il2,:) = smbcpak(ioff+il1:ioff+il2,:)
self%smsprow(il1:il2,:) = smsppak(ioff+il1:ioff+il2,:)
self%siwhrow(il1:il2,:) = siwhpak(ioff+il1:ioff+il2,:)
self%sewhrow(il1:il2,:) = sewhpak(ioff+il1:ioff+il2,:)
#endif
#endif
#if defined xtrals
self%aggrow (il1:il2,:) = aggpak (ioff+il1:ioff+il2,:)
self%autrow (il1:il2,:) = autpak (ioff+il1:ioff+il2,:)
self%cndrow (il1:il2,:) = cndpak (ioff+il1:ioff+il2,:)
self%deprow (il1:il2,:) = deppak (ioff+il1:ioff+il2,:)
self%evprow (il1:il2,:) = evppak (ioff+il1:ioff+il2,:)
self%frhrow (il1:il2,:) = frhpak (ioff+il1:ioff+il2,:)
self%frkrow (il1:il2,:) = frkpak (ioff+il1:ioff+il2,:)
self%frsrow (il1:il2,:) = frspak (ioff+il1:ioff+il2,:)
self%mltirow(il1:il2,:) = mltipak(ioff+il1:ioff+il2,:)
self%mltsrow(il1:il2,:) = mltspak(ioff+il1:ioff+il2,:)
self%raclrow(il1:il2,:) = raclpak(ioff+il1:ioff+il2,:)
self%rainrow(il1:il2,:) = rainpak(ioff+il1:ioff+il2,:)
self%sacirow(il1:il2,:) = sacipak(ioff+il1:ioff+il2,:)
self%saclrow(il1:il2,:) = saclpak(ioff+il1:ioff+il2,:)
self%snowrow(il1:il2,:) = snowpak(ioff+il1:ioff+il2,:)
self%subrow (il1:il2,:) = subpak (ioff+il1:ioff+il2,:)
self%sedirow(il1:il2,:) = sedipak(ioff+il1:ioff+il2,:)
self%rliqrow(il1:il2,:) = rliqpak(ioff+il1:ioff+il2,:)
self%ricerow(il1:il2,:) = ricepak(ioff+il1:ioff+il2,:)
self%cliqrow(il1:il2,:) = cliqpak(ioff+il1:ioff+il2,:)
self%cicerow(il1:il2,:) = cicepak(ioff+il1:ioff+il2,:)
self%rlncrow(il1:il2,:) = rlncpak(ioff+il1:ioff+il2,:)

self%rliqrol(il1:il2,:) = rliqpal(ioff+il1:ioff+il2,:)
self%ricerol(il1:il2,:) = ricepal(ioff+il1:ioff+il2,:)
self%cliqrol(il1:il2,:) = cliqpal(ioff+il1:ioff+il2,:)
self%cicerol(il1:il2,:) = cicepal(ioff+il1:ioff+il2,:)
self%rlncrol(il1:il2,:) = rlncpal(ioff+il1:ioff+il2,:)

self%vaggrow(il1:il2) = vaggpak(ioff+il1:ioff+il2)
self%vautrow(il1:il2) = vautpak(ioff+il1:ioff+il2)
self%vcndrow(il1:il2) = vcndpak(ioff+il1:ioff+il2)
self%vdeprow(il1:il2) = vdeppak(ioff+il1:ioff+il2)
self%vevprow(il1:il2) = vevppak(ioff+il1:ioff+il2)
self%vfrhrow(il1:il2) = vfrhpak(ioff+il1:ioff+il2)
self%vfrkrow(il1:il2) = vfrkpak(ioff+il1:ioff+il2)
self%vfrsrow(il1:il2) = vfrspak(ioff+il1:ioff+il2)
self%vmlirow(il1:il2) = vmlipak(ioff+il1:ioff+il2)
self%vmlsrow(il1:il2) = vmlspak(ioff+il1:ioff+il2)
self%vrclrow(il1:il2) = vrclpak(ioff+il1:ioff+il2)
self%vscirow(il1:il2) = vscipak(ioff+il1:ioff+il2)
self%vsclrow(il1:il2) = vsclpak(ioff+il1:ioff+il2)
self%vsubrow(il1:il2) = vsubpak(ioff+il1:ioff+il2)
self%vsedirow(il1:il2)  = vsedipak(ioff+il1:ioff+il2)
self%reliqrow(il1:il2)  = reliqpak(ioff+il1:ioff+il2)
self%reicerow(il1:il2)  = reicepak(ioff+il1:ioff+il2)
self%cldliqrow(il1:il2) = cldliqpak(ioff+il1:ioff+il2)
self%cldicerow(il1:il2) = cldicepak(ioff+il1:ioff+il2)
self%ctlncrow(il1:il2)  = ctlncpak(ioff+il1:ioff+il2)
self%cllncrow(il1:il2)  = cllncpak(ioff+il1:ioff+il2)

self%reliqrol(il1:il2)  = reliqpal(ioff+il1:ioff+il2)
self%reicerol(il1:il2)  = reicepal(ioff+il1:ioff+il2)
self%cldliqrol(il1:il2) = cldliqpal(ioff+il1:ioff+il2)
self%cldicerol(il1:il2) = cldicepal(ioff+il1:ioff+il2)
self%ctlncrol(il1:il2)  = ctlncpal(ioff+il1:ioff+il2)
self%cllncrol(il1:il2)  = cllncpal(ioff+il1:ioff+il2)
#endif
#if defined (aodpth)
!
self%exb1row(il1:il2) = exb1pak(ioff+il1:ioff+il2)
self%exb2row(il1:il2) = exb2pak(ioff+il1:ioff+il2)
self%exb3row(il1:il2) = exb3pak(ioff+il1:ioff+il2)
self%exb4row(il1:il2) = exb4pak(ioff+il1:ioff+il2)
self%exb5row(il1:il2) = exb5pak(ioff+il1:ioff+il2)
self%exbtrow(il1:il2) = exbtpak(ioff+il1:ioff+il2)
self%odb1row(il1:il2) = odb1pak(ioff+il1:ioff+il2)
self%odb2row(il1:il2) = odb2pak(ioff+il1:ioff+il2)
self%odb3row(il1:il2) = odb3pak(ioff+il1:ioff+il2)
self%odb4row(il1:il2) = odb4pak(ioff+il1:ioff+il2)
self%odb5row(il1:il2) = odb5pak(ioff+il1:ioff+il2)
self%odbtrow(il1:il2) = odbtpak(ioff+il1:ioff+il2)
self%odbvrow(il1:il2) = odbvpak(ioff+il1:ioff+il2)
self%ofb1row(il1:il2) = ofb1pak(ioff+il1:ioff+il2)
self%ofb2row(il1:il2) = ofb2pak(ioff+il1:ioff+il2)
self%ofb3row(il1:il2) = ofb3pak(ioff+il1:ioff+il2)
self%ofb4row(il1:il2) = ofb4pak(ioff+il1:ioff+il2)
self%ofb5row(il1:il2) = ofb5pak(ioff+il1:ioff+il2)
self%ofbtrow(il1:il2) = ofbtpak(ioff+il1:ioff+il2)
self%abb1row(il1:il2) = abb1pak(ioff+il1:ioff+il2)
self%abb2row(il1:il2) = abb2pak(ioff+il1:ioff+il2)
self%abb3row(il1:il2) = abb3pak(ioff+il1:ioff+il2)
self%abb4row(il1:il2) = abb4pak(ioff+il1:ioff+il2)
self%abb5row(il1:il2) = abb5pak(ioff+il1:ioff+il2)
self%abbtrow(il1:il2) = abbtpak(ioff+il1:ioff+il2)
!
self%exb1rol(il1:il2) = exb1pal(ioff+il1:ioff+il2)
self%exb2rol(il1:il2) = exb2pal(ioff+il1:ioff+il2)
self%exb3rol(il1:il2) = exb3pal(ioff+il1:ioff+il2)
self%exb4rol(il1:il2) = exb4pal(ioff+il1:ioff+il2)
self%exb5rol(il1:il2) = exb5pal(ioff+il1:ioff+il2)
self%exbtrol(il1:il2) = exbtpal(ioff+il1:ioff+il2)
self%odb1rol(il1:il2) = odb1pal(ioff+il1:ioff+il2)
self%odb2rol(il1:il2) = odb2pal(ioff+il1:ioff+il2)
self%odb3rol(il1:il2) = odb3pal(ioff+il1:ioff+il2)
self%odb4rol(il1:il2) = odb4pal(ioff+il1:ioff+il2)
self%odb5rol(il1:il2) = odb5pal(ioff+il1:ioff+il2)
self%odbtrol(il1:il2) = odbtpal(ioff+il1:ioff+il2)
self%odbvrol(il1:il2) = odbvpal(ioff+il1:ioff+il2)
self%ofb1rol(il1:il2) = ofb1pal(ioff+il1:ioff+il2)
self%ofb2rol(il1:il2) = ofb2pal(ioff+il1:ioff+il2)
self%ofb3rol(il1:il2) = ofb3pal(ioff+il1:ioff+il2)
self%ofb4rol(il1:il2) = ofb4pal(ioff+il1:ioff+il2)
self%ofb5rol(il1:il2) = ofb5pal(ioff+il1:ioff+il2)
self%ofbtrol(il1:il2) = ofbtpal(ioff+il1:ioff+il2)
self%abb1rol(il1:il2) = abb1pal(ioff+il1:ioff+il2)
self%abb2rol(il1:il2) = abb2pal(ioff+il1:ioff+il2)
self%abb3rol(il1:il2) = abb3pal(ioff+il1:ioff+il2)
self%abb4rol(il1:il2) = abb4pal(ioff+il1:ioff+il2)
self%abb5rol(il1:il2) = abb5pal(ioff+il1:ioff+il2)
self%abbtrol(il1:il2) = abbtpal(ioff+il1:ioff+il2)
!
self%exs1row(il1:il2) = exs1pak(ioff+il1:ioff+il2)
self%exs2row(il1:il2) = exs2pak(ioff+il1:ioff+il2)
self%exs3row(il1:il2) = exs3pak(ioff+il1:ioff+il2)
self%exs4row(il1:il2) = exs4pak(ioff+il1:ioff+il2)
self%exs5row(il1:il2) = exs5pak(ioff+il1:ioff+il2)
self%exstrow(il1:il2) = exstpak(ioff+il1:ioff+il2)
self%ods1row(il1:il2) = ods1pak(ioff+il1:ioff+il2)
self%ods2row(il1:il2) = ods2pak(ioff+il1:ioff+il2)
self%ods3row(il1:il2) = ods3pak(ioff+il1:ioff+il2)
self%ods4row(il1:il2) = ods4pak(ioff+il1:ioff+il2)
self%ods5row(il1:il2) = ods5pak(ioff+il1:ioff+il2)
self%odstrow(il1:il2) = odstpak(ioff+il1:ioff+il2)
self%odsvrow(il1:il2) = odsvpak(ioff+il1:ioff+il2)
self%ofs1row(il1:il2) = ofs1pak(ioff+il1:ioff+il2)
self%ofs2row(il1:il2) = ofs2pak(ioff+il1:ioff+il2)
self%ofs3row(il1:il2) = ofs3pak(ioff+il1:ioff+il2)
self%ofs4row(il1:il2) = ofs4pak(ioff+il1:ioff+il2)
self%ofs5row(il1:il2) = ofs5pak(ioff+il1:ioff+il2)
self%ofstrow(il1:il2) = ofstpak(ioff+il1:ioff+il2)
self%abs1row(il1:il2) = abs1pak(ioff+il1:ioff+il2)
self%abs2row(il1:il2) = abs2pak(ioff+il1:ioff+il2)
self%abs3row(il1:il2) = abs3pak(ioff+il1:ioff+il2)
self%abs4row(il1:il2) = abs4pak(ioff+il1:ioff+il2)
self%abs5row(il1:il2) = abs5pak(ioff+il1:ioff+il2)
self%abstrow(il1:il2) = abstpak(ioff+il1:ioff+il2)
!
self%exs1rol(il1:il2) = exs1pal(ioff+il1:ioff+il2)
self%exs2rol(il1:il2) = exs2pal(ioff+il1:ioff+il2)
self%exs3rol(il1:il2) = exs3pal(ioff+il1:ioff+il2)
self%exs4rol(il1:il2) = exs4pal(ioff+il1:ioff+il2)
self%exs5rol(il1:il2) = exs5pal(ioff+il1:ioff+il2)
self%exstrol(il1:il2) = exstpal(ioff+il1:ioff+il2)
self%ods1rol(il1:il2) = ods1pal(ioff+il1:ioff+il2)
self%ods2rol(il1:il2) = ods2pal(ioff+il1:ioff+il2)
self%ods3rol(il1:il2) = ods3pal(ioff+il1:ioff+il2)
self%ods4rol(il1:il2) = ods4pal(ioff+il1:ioff+il2)
self%ods5rol(il1:il2) = ods5pal(ioff+il1:ioff+il2)
self%odstrol(il1:il2) = odstpal(ioff+il1:ioff+il2)
self%odsvrol(il1:il2) = odsvpal(ioff+il1:ioff+il2)
self%ofs1rol(il1:il2) = ofs1pal(ioff+il1:ioff+il2)
self%ofs2rol(il1:il2) = ofs2pal(ioff+il1:ioff+il2)
self%ofs3rol(il1:il2) = ofs3pal(ioff+il1:ioff+il2)
self%ofs4rol(il1:il2) = ofs4pal(ioff+il1:ioff+il2)
self%ofs5rol(il1:il2) = ofs5pal(ioff+il1:ioff+il2)
self%ofstrol(il1:il2) = ofstpal(ioff+il1:ioff+il2)
self%abs1rol(il1:il2) = abs1pal(ioff+il1:ioff+il2)
self%abs2rol(il1:il2) = abs2pal(ioff+il1:ioff+il2)
self%abs3rol(il1:il2) = abs3pal(ioff+il1:ioff+il2)
self%abs4rol(il1:il2) = abs4pal(ioff+il1:ioff+il2)
self%abs5rol(il1:il2) = abs5pal(ioff+il1:ioff+il2)
self%abstrol(il1:il2) = abstpal(ioff+il1:ioff+il2)
#endif
#if defined use_cosp
! cosp input
self%rmixrow(il1:il2,:)  = rmixpak(ioff+il1:ioff+il2,:)
self%smixrow(il1:il2,:)  = smixpak(ioff+il1:ioff+il2,:)
self%rrefrow(il1:il2,:)  = rrefpak(ioff+il1:ioff+il2,:)
self%srefrow(il1:il2,:)  = srefpak(ioff+il1:ioff+il2,:)


! cosp output

! isccp fields
         if (lalbisccp) &
         albisccp(il1:il2) = o_albisccp(ioff+il1:ioff+il2)

         if (ltauisccp) &
         tauisccp(il1:il2) = o_tauisccp(ioff+il1:ioff+il2)

         if (lpctisccp) &
         pctisccp(il1:il2) = o_pctisccp(ioff+il1:ioff+il2)

         if (lcltisccp) &
         cltisccp(il1:il2) = o_cltisccp(ioff+il1:ioff+il2)


         if (lmeantbisccp) &
         meantbisccp(il1:il2) = o_meantbisccp(ioff+il1:ioff+il2)

         if (lmeantbclrisccp) &
         meantbclrisccp(il1:il2) = o_meantbclrisccp(ioff+il1:ioff+il2)

         if (lisccp_sim) &
         sunl(il1:il2) = o_sunl(ioff+il1:ioff+il2)

! calipso fields

         if (lclhcalipso) then
            clhcalipso(il1:il2)    = o_clhcalipso(ioff+il1:ioff+il2)
            cnt_clhcalipso(il1:il2) = ocnt_clhcalipso(ioff+il1:ioff+il2)
         end if

         if (lclmcalipso) then
            clmcalipso(il1:il2)    = o_clmcalipso(ioff+il1:ioff+il2)
            cnt_clmcalipso(il1:il2) = ocnt_clmcalipso(ioff+il1:ioff+il2)
         end if

         if (lcllcalipso) then
            cllcalipso(il1:il2)    = o_cllcalipso(ioff+il1:ioff+il2)
            cnt_cllcalipso(il1:il2) = ocnt_cllcalipso(ioff+il1:ioff+il2)
         end if

         if (lcltcalipso) then
            cltcalipso(il1:il2)     = o_cltcalipso(ioff+il1:ioff+il2)
            cnt_cltcalipso(il1:il2) = ocnt_cltcalipso(ioff+il1:ioff+il2)
         end if

         if (lclhcalipsoliq) then
            clhcalipsoliq(il1:il2)    = o_clhcalipsoliq(ioff+il1:ioff+il2)
            cnt_clhcalipsoliq(il1:il2) = ocnt_clhcalipsoliq(ioff+il1:ioff+il2)
         end if

         if (lclmcalipsoliq) then
            clmcalipsoliq(il1:il2)    = o_clmcalipsoliq(ioff+il1:ioff+il2)
            cnt_clmcalipsoliq(il1:il2) = ocnt_clmcalipsoliq(ioff+il1:ioff+il2)
         end if

         if (lcllcalipsoliq) then
            cllcalipsoliq(il1:il2)    = o_cllcalipsoliq(ioff+il1:ioff+il2)
            cnt_cllcalipsoliq(il1:il2) = ocnt_cllcalipsoliq(ioff+il1:ioff+il2)
         end if

         if (lcltcalipsoliq) then
            cltcalipsoliq(il1:il2)     = o_cltcalipsoliq(ioff+il1:ioff+il2)
            cnt_cltcalipsoliq(il1:il2) = ocnt_cltcalipsoliq(ioff+il1:ioff+il2)
         end if

         if (lclhcalipsoice) then
            clhcalipsoice(il1:il2)    = o_clhcalipsoice(ioff+il1:ioff+il2)
            cnt_clhcalipsoice(il1:il2) = ocnt_clhcalipsoice(ioff+il1:ioff+il2)
         end if

         if (lclmcalipsoice) then
            clmcalipsoice(il1:il2)    = o_clmcalipsoice(ioff+il1:ioff+il2)
            cnt_clmcalipsoice(il1:il2) = ocnt_clmcalipsoice(ioff+il1:ioff+il2)
         end if

         if (lcllcalipsoice) then
            cllcalipsoice(il1:il2)    = o_cllcalipsoice(ioff+il1:ioff+il2)
            cnt_cllcalipsoice(il1:il2) = ocnt_cllcalipsoice(ioff+il1:ioff+il2)
         end if

         if (lcltcalipsoice) then
            cltcalipsoice(il1:il2)     = o_cltcalipsoice(ioff+il1:ioff+il2)
            cnt_cltcalipsoice(il1:il2) = ocnt_cltcalipsoice(ioff+il1:ioff+il2)
         end if

         if (lclhcalipsoun) then
            clhcalipsoun(il1:il2)    = o_clhcalipsoun(ioff+il1:ioff+il2)
            cnt_clhcalipsoun(il1:il2) = ocnt_clhcalipsoun(ioff+il1:ioff+il2)
         end if

         if (lclmcalipsoun) then
            clmcalipsoun(il1:il2)    = o_clmcalipsoun(ioff+il1:ioff+il2)
            cnt_clmcalipsoun(il1:il2) = ocnt_clmcalipsoun(ioff+il1:ioff+il2)
         end if

         if (lcllcalipsoun) then
            cllcalipsoun(il1:il2)    = o_cllcalipsoun(ioff+il1:ioff+il2)
            cnt_cllcalipsoun(il1:il2) = ocnt_cllcalipsoun(ioff+il1:ioff+il2)
         end if

         if (lcltcalipsoun) then
            cltcalipsoun(il1:il2)     = o_cltcalipsoun(ioff+il1:ioff+il2)
            cnt_cltcalipsoun(il1:il2) = ocnt_cltcalipsoun(ioff+il1:ioff+il2)
         end if

! cloudsat+calipso fields
         if (lcltlidarradar) then
            cltlidarradar(il1:il2)    = o_cltlidarradar(ioff+il1:ioff+il2)
            cnt_cltlidarradar(il1:il2) = ocnt_cltlidarradar(ioff+il1:ioff+il2)
         end if
      end do


! several special fields > 1d

! isccp
      if (lclisccp) then
         do ip = 1, 7           ! nptop
            do it = 1, 7        ! ntaucld
               do i = il1, il2
                  clisccp(i,it,ip) = o_clisccp(ioff+il1:ioff+il2,)

               end do
            end do
         end do
      end if

! parasol
      if (lparasolrefl) then
         do ip = 1, parasol_nrefl
            do i = il1, il2
               parasol_refl(i,ip)     =  o_parasol_refl(ioff+il1:ioff+il2,ip)
               cnt_parasol_refl(i,ip) =  ocnt_parasol_refl(ioff+il1:ioff+il2,ip)
            end do
         end do
      end if

! 3d fields that might be interpolated to special levels or not
      if (use_vgrid) then       ! interpolate to specific heights
         do n = 1, nlr
            do i = il1, il2
               if (lclcalipso) then
                  clcalipso(i,n)     = o_clcalipso(ioff+il1:ioff+il2,n)
                  cnt_clcalipso(i,n) = ocnt_clcalipso(ioff+il1:ioff+il2,n)
               end if

               if (lclcalipsoliq) then
                  clcalipsoliq(i,n)     = o_clcalipsoliq(ioff+il1:ioff+il2,n)
                  cnt_clcalipsoliq(i,n) = ocnt_clcalipsoliq(ioff+il1:ioff+il2,n)
               end if

               if (lclcalipsoice) then
                  clcalipsoice(i,n)     = o_clcalipsoice(ioff+il1:ioff+il2,n)
                  cnt_clcalipsoice(i,n) = ocnt_clcalipsoice(ioff+il1:ioff+il2,n)
               end if

               if (lclcalipsoun) then
                  clcalipsoun(i,n)     = o_clcalipsoun(ioff+il1:ioff+il2,n)
                  cnt_clcalipsoun(i,n) = ocnt_clcalipsoun(ioff+il1:ioff+il2,n)
               end if

               if (lclcalipso2) then
                  clcalipso2(i,n)     = o_clcalipso2(ioff+il1:ioff+il2,n)
                  cnt_clcalipso2(i,n) = ocnt_clcalipso2(ioff+il1:ioff+il2,n)
               end if

               if (lcfaddbze94 .or. lcfadlidarsr532) then
                  cosp_height_mask(i,n) = o_cosp_height_mask(ioff+il1:ioff+il2,n)
               end if
            end do
         end do
      else
         do n = 1, ilev
            do i = il1, il2
               if (lclcalipso) then
                   clcalipso(i,n)     =  o_clcalipso(ioff+il1:ioff+il2,n)
                   cnt_clcalipso(i,n) = ocnt_clcalipso(ioff+il1:ioff+il2,n)
               end if

               if (lclcalipso2) then
                   clcalipso2(i,n)     = o_clcalipso2(ioff+il1:ioff+il2,n)
                   cnt_clcalipso2(i,n) = ocnt_clcalipso2(ioff+il1:ioff+il2,n)
               end if

               if (lcfaddbze94 .or. lcfadlidarsr532) then
                  cosp_height_mask(i,n) = o_cosp_height_mask(ioff+il1:ioff+il2,n)
               end if
            end do
         end do
      end if

         do n = 1, lidar_ntemp
            do i = il1, il2
               if (lclcalipsotmp) then
                  clcalipsotmp(i,n)     = o_clcalipsotmp(ioff+il1:ioff+il2,n)
                  cnt_clcalipsotmp(i,n) = ocnt_clcalipsotmp(ioff+il1:ioff+il2,n)
               end if

               if (lclcalipsotmpliq) then
                  clcalipsotmpliq(i,n)     = o_clcalipsotmpliq(ioff+il1:ioff+il2,n)
                  cnt_clcalipsotmpliq(i,n) = &
                                     ocnt_clcalipsotmpliq(ioff+il1:ioff+il2,n)
               end if

               if (lclcalipsotmpice) then
                  clcalipsotmpice(i,n)     = o_clcalipsotmpice(ioff+il1:ioff+il2,n)
                  cnt_clcalipsotmpice(i,n) = &
                                     ocnt_clcalipsotmpice(ioff+il1:ioff+il2,n)
               end if

               if (lclcalipsotmpun) then
                  clcalipsotmpun(i,n)     = o_clcalipsotmpun(ioff+il1:ioff+il2,n)
                  cnt_clcalipsotmpun(i,n) = &
                                     ocnt_clcalipsotmpun(ioff+il1:ioff+il2,n)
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
                     o_cfad_lidarsr532(ioff+il1:ioff+il2,n,isr)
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
                     o_cfad_lidarsr532(ioff+il1:ioff+il2,n,isr)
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
                     o_cfad_dbze94(ioff+il1:ioff+il2,n,ize)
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
                     o_cfad_dbze94(ioff+il1:ioff+il2,n,ize)
                  end do
               end do
            end do
         end if
      end if
!
      if (lceres_sim) then
         do ip = 1, nceres
            do i = il1, il2
               ceres_cf(i,ip)    = o_ceres_cf(ioff+il1:ioff+il2,ip)
               ceres_cnt(i,ip)   = o_ceres_cnt(ioff+il1:ioff+il2,ip)
               ceres_ctp(i,ip)   = o_ceres_ctp(ioff+il1:ioff+il2,ip)
               ceres_tau(i,ip)   = o_ceres_tau(ioff+il1:ioff+il2,ip)
               ceres_lntau(i,ip) = o_ceres_lntau(ioff+il1:ioff+il2,ip)
               ceres_lwp(i,ip)   = o_ceres_lwp(ioff+il1:ioff+il2,ip)
               ceres_iwp(i,ip)   = o_ceres_iwp(ioff+il1:ioff+il2,ip)
               ceres_cfl(i,ip)   = o_ceres_cfl(ioff+il1:ioff+il2,ip)
               ceres_cfi(i,ip)   = o_ceres_cfi(ioff+il1:ioff+il2,ip)
               ceres_cntl(i,ip)  = o_ceres_cntl(ioff+il1:ioff+il2,ip)
               ceres_cnti(i,ip)  = o_ceres_cnti(ioff+il1:ioff+il2,ip)
               ceres_rel(i,ip)   = o_ceres_rel(ioff+il1:ioff+il2,ip)
               ceres_cdnc(i,ip)  = o_ceres_cdnc(ioff+il1:ioff+il2,ip)
               ceres_clm(i,ip)   = o_ceres_clm(ioff+il1:ioff+il2,ip)
               ceres_cntlm(i,ip) = o_ceres_cntlm(ioff+il1:ioff+il2,ip)
            end do ! i
         end do ! ip
      end if
      if (lceres_sim .and. lswath) then
         do ip = 1, nceres
            do i = il1, il2
               s_ceres_cf(i,ip)    = os_ceres_cf(ioff+il1:ioff+il2,ip)
               s_ceres_cnt(i,ip)   = os_ceres_cnt(ioff+il1:ioff+il2,ip)
               s_ceres_ctp(i,ip)   = os_ceres_ctp(ioff+il1:ioff+il2,ip)
               s_ceres_tau(i,ip)   = os_ceres_tau(ioff+il1:ioff+il2,ip)
               s_ceres_lntau(i,ip) = os_ceres_lntau(ioff+il1:ioff+il2,ip)
               s_ceres_lwp(i,ip)   = os_ceres_lwp(ioff+il1:ioff+il2,ip)
               s_ceres_iwp(i,ip)   = os_ceres_iwp(ioff+il1:ioff+il2,ip)
               s_ceres_cfl(i,ip)   = os_ceres_cfl(ioff+il1:ioff+il2,ip)
               s_ceres_cfi(i,ip)   = os_ceres_cfi(ioff+il1:ioff+il2,ip)
               s_ceres_cntl(i,ip)  = os_ceres_cntl(ioff+il1:ioff+il2,ip)
               s_ceres_cnti(i,ip)  = os_ceres_cnti(ioff+il1:ioff+il2,ip)
               s_ceres_rel(i,ip)   = os_ceres_rel(ioff+il1:ioff+il2,ip)
               s_ceres_cdnc(i,ip)  = os_ceres_cdnc(ioff+il1:ioff+il2,ip)
               s_ceres_clm(i,ip)   = os_ceres_clm(ioff+il1:ioff+il2,ip)
               s_ceres_cntlm(i,ip) = os_ceres_cntlm(ioff+il1:ioff+il2,ip)
            end do ! i
         end do ! ip
      end if

! misr
      if (lclmisr) then
         do i = il1, il2
            misr_cldarea(il1:il2)   = o_misr_cldarea(ioff+il1:ioff+il2)
            misr_mean_ztop(il1:il2) = o_misr_mean_ztop(ioff+il1:ioff+il2)
         end do ! i

         do ip = 1,misr_n_cth
            do i = il1, il2
               dist_model_layertops(i,ip) = &
                                o_dist_model_layertops(ioff+il1:ioff+il2,ip)
            end do ! i
         end do ! ip

         ibox = 1
         do ip = 1,misr_n_cth
            do it = 1, 7
               do i = il1, il2
                  fq_misr_tau_v_cth(i,ibox) = &
                                o_fq_misr_tau_v_cth(ioff+il1:ioff+il2,ibox)
               end do ! i
               ibox = ibox + 1
            end do ! it
         end do ! ip
      end if ! lclmisr

! modis
      if (lcltmodis) then
         do i = il1, il2
            modis_cloud_fraction_total_mean(il1:il2) = &
                          o_modis_cloud_fraction_total_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (lclwmodis) then
         do i = il1, il2
            modis_cloud_fraction_water_mean(il1:il2) = &
                         o_modis_cloud_fraction_water_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (lclimodis) then
         do i = il1, il2
            modis_cloud_fraction_ice_mean(il1:il2) = &
                           o_modis_cloud_fraction_ice_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (lclhmodis) then
         do i = il1, il2
            modis_cloud_fraction_high_mean(il1:il2) = &
                           o_modis_cloud_fraction_high_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (lclmmodis) then
         do i = il1, il2
            modis_cloud_fraction_mid_mean(il1:il2) = &
                           o_modis_cloud_fraction_mid_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (lcllmodis) then
         do i = il1, il2
            modis_cloud_fraction_low_mean(il1:il2) = &
                           o_modis_cloud_fraction_low_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (ltautmodis) then
         do i = il1, il2
            modis_optical_thickness_total_mean(il1:il2) = &
                       o_modis_optical_thickness_total_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (ltauwmodis) then
         do i = il1, il2
            modis_optical_thickness_water_mean(il1:il2) = &
                       o_modis_optical_thickness_water_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (ltauimodis) then
         do i = il1, il2
            modis_optical_thickness_ice_mean(il1:il2) = &
                         o_modis_optical_thickness_ice_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (ltautlogmodis) then
         do i = il1, il2
            modis_optical_thickness_total_logmean(il1:il2) = &
                   o_modis_optical_thickness_total_logmean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (ltauwlogmodis) then
         do i = il1, il2
            modis_optical_thickness_water_logmean(il1:il2) = &
                   o_modis_optical_thickness_water_logmean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (ltauilogmodis) then
         do i = il1, il2
            modis_optical_thickness_ice_logmean(il1:il2) = &
                     o_modis_optical_thickness_ice_logmean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (lreffclwmodis) then
         do i = il1, il2
            modis_cloud_particle_size_water_mean(il1:il2) = &
                     o_modis_cloud_particle_size_water_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (lreffclimodis) then
         do i = il1, il2
            modis_cloud_particle_size_ice_mean(il1:il2) = &
                      o_modis_cloud_particle_size_ice_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (lpctmodis) then
         do i = il1, il2
            modis_cloud_top_pressure_total_mean(il1:il2) = &
                      o_modis_cloud_top_pressure_total_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (llwpmodis) then
         do i = il1, il2
            modis_liquid_water_path_mean(il1:il2) = &
                             o_modis_liquid_water_path_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (liwpmodis) then
         do i = il1, il2
            modis_ice_water_path_mean(il1:il2) = &
                              o_modis_ice_water_path_mean(ioff+il1:ioff+il2)
         end do ! i
      end if

      if (lclmodis) then
         ibox = 1
         do ip = 1, a_nummodispressurebins
            do it = 1, a_nummodistaubins+1
               do i = il1, il2
          modis_optical_thickness_vs_cloud_top_pressure(i,ibox)= &
      o_modis_optical_thickness_vs_cloud_top_pressure(ioff+il1:ioff+il2,ibox)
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
                  o_modis_optical_thickness_vs_reffice(ioff+il1:ioff+il2,ibox)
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
                  o_modis_optical_thickness_vs_reffliq(ioff+il1:ioff+il2,ibox)
                end do ! i
                ibox = ibox + 1
             end do ! it
          end do ! ip
      end if

      if (llcdncmodis) then
         do i = il1, il2
            modis_liq_cdnc_mean(il1:il2) = &
                              o_modis_liq_cdnc_mean(ioff+il1:ioff+il2)
            modis_liq_cdnc_gcm_mean(il1:il2) = &
                              o_modis_liq_cdnc_gcm_mean(ioff+il1:ioff+il2)
            modis_cloud_fraction_warm_mean(il1:il2) = &
                   o_modis_cloud_fraction_warm_mean(ioff+il1:ioff+il2)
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
