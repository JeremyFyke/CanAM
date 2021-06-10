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
!=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>=>
!     * general physics arrays.
!
phys_mpi%almcrow => almcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%almxrow => almxpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%cicrow  => cicpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%clcvrow => clcvpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%cldrow  => cldpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%clwrow  => clwpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%cvarrow => cvarpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%cvmcrow => cvmcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%cvsgrow => cvsgpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%hrlrow  => hrlpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%hrsrow  => hrspak (ioff+1:(ioff+lonp+2),:)
phys_mpi%hrlcrow  => hrlcpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%hrscrow  => hrscpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%ometrow => ometpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%qwf0rol => qwf0pal(ioff+1:(ioff+lonp+2),:)
phys_mpi%qwfmrol => qwfmpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%rhrow   => rhpak  (ioff+1:(ioff+lonp+2),:)
phys_mpi%scdnrow => scdnpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%sclfrow => sclfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%slwcrow => slwcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%tacnrow => tacnpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%zdetrow => zdetpak(ioff+1:(ioff+lonp+2),:)
!
phys_mpi%sfrcrol => sfrcpal(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%altirow => altipak(ioff+1:(ioff+lonp+2),:)
!
phys_mpi%ozrol   => ozpal  (ioff+1:(ioff+lonp+2),:)
phys_mpi%ozrow   => ozpak  (ioff+1:(ioff+lonp+2),:)
!
phys_mpi%o3crol  => o3cpal (ioff+1:(ioff+lonp+2),:)
phys_mpi%o3crow  => o3cpak (ioff+1:(ioff+lonp+2),:)
!
phys_mpi%csalrol =>csalpal(ioff+1:(ioff+lonp+2),1:nbs)
phys_mpi%csalrot =>csalpat(ioff+1:(ioff+lonp+2),1:im,1:nbs)
phys_mpi%salbrol =>salbpal(ioff+1:(ioff+lonp+2),1:nbs)
phys_mpi%salbrot =>salbpat(ioff+1:(ioff+lonp+2),1:im,1:nbs)
phys_mpi%csdrol => csdpal(ioff+1:(ioff+lonp+2))
phys_mpi%csfrol => csfpal(ioff+1:(ioff+lonp+2))
!
phys_mpi%alphrow => alphpak(ioff+1:(ioff+lonp+2))
phys_mpi%begirol => begipal(ioff+1:(ioff+lonp+2))
phys_mpi%begkrol => begkpal(ioff+1:(ioff+lonp+2))
phys_mpi%beglrol => beglpal(ioff+1:(ioff+lonp+2))
phys_mpi%begorol => begopal(ioff+1:(ioff+lonp+2))
phys_mpi%begrol  => begpal (ioff+1:(ioff+lonp+2))
phys_mpi%bwgirol => bwgipal(ioff+1:(ioff+lonp+2))
phys_mpi%bwgkrol => bwgkpal(ioff+1:(ioff+lonp+2))
phys_mpi%bwglrol => bwglpal(ioff+1:(ioff+lonp+2))
phys_mpi%bwgorol => bwgopal(ioff+1:(ioff+lonp+2))
phys_mpi%bwgrol  => bwgpal (ioff+1:(ioff+lonp+2))
phys_mpi%cbmfrol => cbmfpal(ioff+1:(ioff+lonp+2))
phys_mpi%chfxrow => chfxpak(ioff+1:(ioff+lonp+2))
phys_mpi%cictrow => cictpak(ioff+1:(ioff+lonp+2))
phys_mpi%clbrol  => clbpal (ioff+1:(ioff+lonp+2))
phys_mpi%cldtrow => cldtpak(ioff+1:(ioff+lonp+2))
phys_mpi%cldorow => cldopak(ioff+1:(ioff+lonp+2))
phys_mpi%cldorol => cldopal(ioff+1:(ioff+lonp+2))
phys_mpi%cldarow => cldapak(ioff+1:(ioff+lonp+2))
phys_mpi%cldarol => cldapal(ioff+1:(ioff+lonp+2))
phys_mpi%clwtrow => clwtpak(ioff+1:(ioff+lonp+2))
phys_mpi%cqfxrow => cqfxpak(ioff+1:(ioff+lonp+2))
phys_mpi%csbrol  => csbpal (ioff+1:(ioff+lonp+2))
phys_mpi%cszrol  => cszpal (ioff+1:(ioff+lonp+2))
phys_mpi%deltrow => deltpak(ioff+1:(ioff+lonp+2))
phys_mpi%dmsorol => dmsopal(ioff+1:(ioff+lonp+2))
phys_mpi%dmsorow => dmsopak(ioff+1:(ioff+lonp+2))
phys_mpi%edmsrol => edmspal(ioff+1:(ioff+lonp+2))
phys_mpi%edmsrow => edmspak(ioff+1:(ioff+lonp+2))
phys_mpi%emisrow => emispak(ioff+1:(ioff+lonp+2))
phys_mpi%envrow  => envpak (ioff+1:(ioff+lonp+2))
phys_mpi%fdlcrow => fdlcpak(ioff+1:(ioff+lonp+2))
phys_mpi%fdlrow  => fdlpak (ioff+1:(ioff+lonp+2))
phys_mpi%flamrol => flampal(ioff+1:(ioff+lonp+2))
phys_mpi%flamrow => flampak(ioff+1:(ioff+lonp+2))
phys_mpi%flanrow => flanpak(ioff+1:(ioff+lonp+2))
phys_mpi%flanrol => flanpal(ioff+1:(ioff+lonp+2))
phys_mpi%flgcrow => flgcpak(ioff+1:(ioff+lonp+2))
phys_mpi%flgrow  => flgpak (ioff+1:(ioff+lonp+2))
phys_mpi%flkrrow => flkrpak(ioff+1:(ioff+lonp+2))
phys_mpi%flkurow => flkupak(ioff+1:(ioff+lonp+2))
phys_mpi%flndrow => flndpak(ioff+1:(ioff+lonp+2))
phys_mpi%fsamrol => fsampal(ioff+1:(ioff+lonp+2))
phys_mpi%fsamrow => fsampak(ioff+1:(ioff+lonp+2))
phys_mpi%fsanrol => fsanpal(ioff+1:(ioff+lonp+2))
phys_mpi%fsanrow => fsanpak(ioff+1:(ioff+lonp+2))
phys_mpi%fsdcrow => fsdcpak(ioff+1:(ioff+lonp+2))
phys_mpi%fsdrol  => fsdpal (ioff+1:(ioff+lonp+2))
phys_mpi%fsdrow  => fsdpak (ioff+1:(ioff+lonp+2))
phys_mpi%fsfrol  => fsfpal (ioff+1:(ioff+lonp+2))
phys_mpi%fsgcrow => fsgcpak(ioff+1:(ioff+lonp+2))
phys_mpi%fsgirol => fsgipal(ioff+1:(ioff+lonp+2))
phys_mpi%fsgorol => fsgopal(ioff+1:(ioff+lonp+2))
phys_mpi%fsgrow  => fsgpak (ioff+1:(ioff+lonp+2))
phys_mpi%fsirol  => fsipal (ioff+1:(ioff+lonp+2))
phys_mpi%fslorol => fslopal(ioff+1:(ioff+lonp+2))
phys_mpi%fslorow => fslopak(ioff+1:(ioff+lonp+2))
phys_mpi%fsorow  => fsopak (ioff+1:(ioff+lonp+2))
phys_mpi%fsrcrow => fsrcpak(ioff+1:(ioff+lonp+2))
phys_mpi%fsrrow  => fsrpak (ioff+1:(ioff+lonp+2))
phys_mpi%fsscrow => fsscpak(ioff+1:(ioff+lonp+2))
phys_mpi%fssrow  => fsspak (ioff+1:(ioff+lonp+2))
phys_mpi%fsvrol  => fsvpal (ioff+1:(ioff+lonp+2))
phys_mpi%fsvrow  => fsvpak (ioff+1:(ioff+lonp+2))
phys_mpi%gamrow  => gampak (ioff+1:(ioff+lonp+2))
phys_mpi%gicnrow => gicnpak(ioff+1:(ioff+lonp+2))
phys_mpi%gtarow  => gtapak (ioff+1:(ioff+lonp+2))
phys_mpi%gtrow   => gtpak  (ioff+1:(ioff+lonp+2))
phys_mpi%hflrow  => hflpak (ioff+1:(ioff+lonp+2))
phys_mpi%hfsrow  => hfspak (ioff+1:(ioff+lonp+2))
phys_mpi%hsearol => hseapal(ioff+1:(ioff+lonp+2))
phys_mpi%ofsgrol => ofsgpal(ioff+1:(ioff+lonp+2))
phys_mpi%olrrow  => olrpak (ioff+1:(ioff+lonp+2))
phys_mpi%olrcrow => olrcpak(ioff+1:(ioff+lonp+2))
phys_mpi%parrol  => parpal (ioff+1:(ioff+lonp+2))
phys_mpi%pblhrow => pblhpak(ioff+1:(ioff+lonp+2))
phys_mpi%pbltrow => pbltpak(ioff+1:(ioff+lonp+2))
phys_mpi%pchfrow => pchfpak(ioff+1:(ioff+lonp+2))
phys_mpi%pcpcrow => pcpcpak(ioff+1:(ioff+lonp+2))
phys_mpi%pcprow  => pcppak (ioff+1:(ioff+lonp+2))
phys_mpi%pcpsrow => pcpspak(ioff+1:(ioff+lonp+2))
phys_mpi%phisrow => phispak(ioff+1:(ioff+lonp+2))
phys_mpi%plhfrow => plhfpak(ioff+1:(ioff+lonp+2))
phys_mpi%pmslrol => pmslpal(ioff+1:(ioff+lonp+2))
phys_mpi%psarow  => psapak (ioff+1:(ioff+lonp+2))
phys_mpi%pshfrow => pshfpak(ioff+1:(ioff+lonp+2))
phys_mpi%psirow  => psipak (ioff+1:(ioff+lonp+2))
phys_mpi%pwatrow => pwatpak(ioff+1:(ioff+lonp+2))
phys_mpi%pwatrom => pwatpam(ioff+1:(ioff+lonp+2))
phys_mpi%qfsrow  => qfspak (ioff+1:(ioff+lonp+2))
phys_mpi%qfslrol => qfslpal(ioff+1:(ioff+lonp+2))
phys_mpi%qfsorol => qfsopal(ioff+1:(ioff+lonp+2))
phys_mpi%qfxrow  => qfxpak (ioff+1:(ioff+lonp+2))
phys_mpi%qtphrom => qtphpam(ioff+1:(ioff+lonp+2))
phys_mpi%qtpfrom => qtpfpam(ioff+1:(ioff+lonp+2))
phys_mpi%qtptrom => qtptpam(ioff+1:(ioff+lonp+2))
phys_mpi%rainsrol => rainspal(ioff+1:(ioff+lonp+2))
phys_mpi%sicnrow => sicnpak(ioff+1:(ioff+lonp+2))
phys_mpi%sicrow  => sicpak (ioff+1:(ioff+lonp+2))
phys_mpi%sigxrow => sigxpak(ioff+1:(ioff+lonp+2))
phys_mpi%slimrol => slimpal(ioff+1:(ioff+lonp+2))
phys_mpi%slimrlw => slimplw(ioff+1:(ioff+lonp+2))
phys_mpi%slimrsh => slimpsh(ioff+1:(ioff+lonp+2))
phys_mpi%slimrlh => slimplh(ioff+1:(ioff+lonp+2))
phys_mpi%snorow  => snopak (ioff+1:(ioff+lonp+2))
phys_mpi%snowsrol => snowspal(ioff+1:(ioff+lonp+2))
phys_mpi%sqrow   => sqpak  (ioff+1:(ioff+lonp+2))
phys_mpi%srhrow  => srhpak (ioff+1:(ioff+lonp+2))
phys_mpi%srhnrow => srhnpak(ioff+1:(ioff+lonp+2))
phys_mpi%srhxrow => srhxpak(ioff+1:(ioff+lonp+2))
phys_mpi%stmnrow => stmnpak(ioff+1:(ioff+lonp+2))
phys_mpi%stmxrow => stmxpak(ioff+1:(ioff+lonp+2))
phys_mpi%strow   => stpak  (ioff+1:(ioff+lonp+2))
phys_mpi%surow   => supak  (ioff+1:(ioff+lonp+2))
phys_mpi%svrow   => svpak  (ioff+1:(ioff+lonp+2))
phys_mpi%swarow  => swapak (ioff+1:(ioff+lonp+2))
phys_mpi%swarol  => swapal (ioff+1:(ioff+lonp+2))
phys_mpi%swxrow  => swxpak (ioff+1:(ioff+lonp+2))
phys_mpi%swxurow => swxupak(ioff+1:(ioff+lonp+2))
phys_mpi%swxvrow => swxvpak(ioff+1:(ioff+lonp+2))
phys_mpi%tcvrow  => tcvpak (ioff+1:(ioff+lonp+2))
phys_mpi%tfxrow  => tfxpak (ioff+1:(ioff+lonp+2))
phys_mpi%ufsrol  => ufspal (ioff+1:(ioff+lonp+2))
phys_mpi%ufsrow  => ufspak (ioff+1:(ioff+lonp+2))
phys_mpi%ufsirol => ufsipal(ioff+1:(ioff+lonp+2))
phys_mpi%ufsorol => ufsopal(ioff+1:(ioff+lonp+2))
phys_mpi%vfsrol  => vfspal (ioff+1:(ioff+lonp+2))
phys_mpi%vfsrow  => vfspak (ioff+1:(ioff+lonp+2))
phys_mpi%vfsirol => vfsipal(ioff+1:(ioff+lonp+2))
phys_mpi%vfsorol => vfsopal(ioff+1:(ioff+lonp+2))
phys_mpi%snorot =>snopat(ioff+1:(ioff+lonp+2),:)
phys_mpi%gtrot  =>gtpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%gtrox  =>gtpax (ioff+1:(ioff+lonp+2),:)
phys_mpi%emisrot =>emispat(ioff+1:(ioff+lonp+2),:)
phys_mpi%xlmrot =>xlmpat(ioff+1:(ioff+lonp+2),:,:)
!
phys_mpi%fsdbrol  => fsdbpal (ioff+1:(ioff+lonp+2),:)
phys_mpi%fsfbrol  => fsfbpal (ioff+1:(ioff+lonp+2),:)
phys_mpi%csdbrol  => csdbpal (ioff+1:(ioff+lonp+2),:)
phys_mpi%csfbrol  => csfbpal (ioff+1:(ioff+lonp+2),:)
phys_mpi%fssbrol  => fssbpal (ioff+1:(ioff+lonp+2),:)
phys_mpi%fsscbrol  => fsscbpal (ioff+1:(ioff+lonp+2),:)
phys_mpi%wrkarol  => wrkapal (ioff+1:(ioff+lonp+2),:)
phys_mpi%wrkbrol  => wrkbpal (ioff+1:(ioff+lonp+2),:)
phys_mpi%clbrot  =>clbpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%csbrot  =>csbpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%csdrot  =>csdpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%csfrot  =>csfpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%fdlrot  =>fdlpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%fdlcrot =>fdlcpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%flgrot  =>flgpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%fsdrot  =>fsdpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%fsfrot  =>fsfpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%fsgrot  =>fsgpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%fsirot  =>fsipat (ioff+1:(ioff+lonp+2),:)
phys_mpi%fsvrot  =>fsvpat (ioff+1:(ioff+lonp+2),:)
phys_mpi%parrot  =>parpat (ioff+1:(ioff+lonp+2),:)
!
phys_mpi%fsdbrot  => fsdbpat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%fsfbrot  => fsfbpat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%csdbrot  => csdbpat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%csfbrot  => csfbpat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%fssbrot  => fssbpat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%fsscbrot => fsscbpat(ioff+1:(ioff+lonp+2),:,:)
!
!
!     * land surface arrays.
!
phys_mpi%alicrot =>alicpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%alvcrot =>alvcpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%fcanrot =>fcanpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%lnz0rot =>lnz0pat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%cmasrot =>cmaspat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%lamnrot =>lamnpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%lamxrot =>lamxpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%rootrot =>rootpat(ioff+1:(ioff+lonp+2),:,:)

phys_mpi%gflxrow =>gflxpak (ioff+1:(ioff+lonp+2),:)
!
phys_mpi%hfcgrow => hfcgpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%hmfgrow => hmfgpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%qfvgrow => qfvgpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%tgrow   => tgpak  (ioff+1:(ioff+lonp+2),:)
phys_mpi%wgfrow  => wgfpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%wglrow  => wglpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%sandrot =>sandpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%clayrot =>claypat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%orgmrot =>orgmpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%tgrot   =>tgpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thlqrot =>thlqpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thicrot =>thicpat(ioff+1:(ioff+lonp+2),:,:)
if (kount>kstart) then
phys_mpi%dlzwrot =>dlzwpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%porgrot =>porgpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thfcrot =>thfcpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thlwrot =>thlwpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thrrot  =>thrpat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thmrot  =>thmpat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%birot   =>bipat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%psisrot =>psispat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%grksrot =>grkspat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thrarot =>thrapat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%hcpsrot =>hcpspat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%tcsrot  =>tcspat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%psiwrot =>psiwpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%zbtwrot =>zbtwpat(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%isndrot =>isndpat(ioff+1:(ioff+lonp+2),:,:)
  !
phys_mpi%algdvrot =>algdvpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%algdnrot =>algdnpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%algwvrot =>algwvpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%algwnrot =>algwnpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%igdrrot =>igdrpat(ioff+1:(ioff+lonp+2),:)
end if

!
! * TKE fields
!
phys_mpi%tkemrow  => tkempak (ioff+1:(ioff+lonp+2),:)
phys_mpi%xlmrow   => xlmpak  (ioff+1:(ioff+lonp+2),:)
phys_mpi%svarrow  => svarpak (ioff+1:(ioff+lonp+2),:)

phys_mpi%anrow   => anpak  (ioff+1:(ioff+lonp+2))
phys_mpi%drrow   => drpak  (ioff+1:(ioff+lonp+2))
phys_mpi%flggrow => flggpak(ioff+1:(ioff+lonp+2))
phys_mpi%flgnrow => flgnpak(ioff+1:(ioff+lonp+2))
phys_mpi%flgvrow => flgvpak(ioff+1:(ioff+lonp+2))
phys_mpi%fnlarow => fnlapak(ioff+1:(ioff+lonp+2))
phys_mpi%fnrow   => fnpak  (ioff+1:(ioff+lonp+2))
phys_mpi%fsggrow => fsggpak(ioff+1:(ioff+lonp+2))
phys_mpi%fsgnrow => fsgnpak(ioff+1:(ioff+lonp+2))
phys_mpi%fsgvrow => fsgvpak(ioff+1:(ioff+lonp+2))
phys_mpi%fvgrow  => fvgpak (ioff+1:(ioff+lonp+2))
phys_mpi%fvnrow  => fvnpak (ioff+1:(ioff+lonp+2))
phys_mpi%gsnorow => gsnopak(ioff+1:(ioff+lonp+2))
phys_mpi%hfcnrow => hfcnpak(ioff+1:(ioff+lonp+2))
phys_mpi%hfcvrow => hfcvpak(ioff+1:(ioff+lonp+2))
phys_mpi%hflgrow => hflgpak(ioff+1:(ioff+lonp+2))
phys_mpi%hflnrow => hflnpak(ioff+1:(ioff+lonp+2))
phys_mpi%hflvrow => hflvpak(ioff+1:(ioff+lonp+2))
phys_mpi%hfsgrow => hfsgpak(ioff+1:(ioff+lonp+2))
phys_mpi%hfsnrow => hfsnpak(ioff+1:(ioff+lonp+2))
phys_mpi%hfsvrow => hfsvpak(ioff+1:(ioff+lonp+2))
phys_mpi%hmfnrow => hmfnpak(ioff+1:(ioff+lonp+2))
phys_mpi%hmfvrow => hmfvpak(ioff+1:(ioff+lonp+2))
phys_mpi%mvrow   => mvpak  (ioff+1:(ioff+lonp+2))
phys_mpi%pcpnrow => pcpnpak(ioff+1:(ioff+lonp+2))
phys_mpi%pigrow  => pigpak (ioff+1:(ioff+lonp+2))
phys_mpi%pinrow  => pinpak (ioff+1:(ioff+lonp+2))
phys_mpi%pivfrow => pivfpak(ioff+1:(ioff+lonp+2))
phys_mpi%pivlrow => pivlpak(ioff+1:(ioff+lonp+2))
phys_mpi%qfgrow  => qfgpak (ioff+1:(ioff+lonp+2))
phys_mpi%qfnrow  => qfnpak (ioff+1:(ioff+lonp+2))
phys_mpi%qfvfrow => qfvfpak(ioff+1:(ioff+lonp+2))
phys_mpi%qfvlrow => qfvlpak(ioff+1:(ioff+lonp+2))
phys_mpi%rhonrow => rhonpak(ioff+1:(ioff+lonp+2))
phys_mpi%rofnrow => rofnpak(ioff+1:(ioff+lonp+2))
phys_mpi%roforol => rofopal(ioff+1:(ioff+lonp+2))
phys_mpi%roforow => rofopak(ioff+1:(ioff+lonp+2))
phys_mpi%rofrol  => rofpal (ioff+1:(ioff+lonp+2))
phys_mpi%rofrow  => rofpak (ioff+1:(ioff+lonp+2))
phys_mpi%rofvrow => rofvpak(ioff+1:(ioff+lonp+2))
phys_mpi%rovgrow => rovgpak(ioff+1:(ioff+lonp+2))
phys_mpi%skygrow => skygpak(ioff+1:(ioff+lonp+2))
phys_mpi%skynrow => skynpak(ioff+1:(ioff+lonp+2))
phys_mpi%smltrow => smltpak(ioff+1:(ioff+lonp+2))
phys_mpi%tbasrow => tbaspak(ioff+1:(ioff+lonp+2))
phys_mpi%tnrow   => tnpak  (ioff+1:(ioff+lonp+2))
phys_mpi%ttrow   => ttpak  (ioff+1:(ioff+lonp+2))
phys_mpi%tvrow   => tvpak  (ioff+1:(ioff+lonp+2))
phys_mpi%wtrgrow => wtrgpak(ioff+1:(ioff+lonp+2))
phys_mpi%wtrnrow => wtrnpak(ioff+1:(ioff+lonp+2))
phys_mpi%wtrvrow => wtrvpak(ioff+1:(ioff+lonp+2))
phys_mpi%wvfrow  => wvfpak (ioff+1:(ioff+lonp+2))
phys_mpi%wvlrow  => wvlpak (ioff+1:(ioff+lonp+2))
phys_mpi%znrow   => znpak  (ioff+1:(ioff+lonp+2))
phys_mpi%garow   => gapak  (ioff+1:(ioff+lonp+2))
phys_mpi%hblrow  => hblpak (ioff+1:(ioff+lonp+2))
phys_mpi%ilmorow => ilmopak(ioff+1:(ioff+lonp+2))
phys_mpi%petrow => petpak (ioff+1:(ioff+lonp+2))
phys_mpi%rofbrow => rofbpak(ioff+1:(ioff+lonp+2))
phys_mpi%rofsrow => rofspak(ioff+1:(ioff+lonp+2))
phys_mpi%uerow   => uepak  (ioff+1:(ioff+lonp+2))
phys_mpi%wsnorow => wsnopak(ioff+1:(ioff+lonp+2))
phys_mpi%wtabrow => wtabpak(ioff+1:(ioff+lonp+2))
phys_mpi%zpndrow => zpndpak(ioff+1:(ioff+lonp+2))
phys_mpi%refrow  => refpak (ioff+1:(ioff+lonp+2))
phys_mpi%bcsnrow => bcsnpak(ioff+1:(ioff+lonp+2))
phys_mpi%depbrow => depbpak(ioff+1:(ioff+lonp+2))
!
phys_mpi%cldt3hrow =>cldt3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%hfl3hrow  =>hfl3hpak (ioff+1:(ioff+lonp+2))
phys_mpi%hfs3hrow  =>hfs3hpak (ioff+1:(ioff+lonp+2))
phys_mpi%rof3hrol  =>rof3hpal (ioff+1:(ioff+lonp+2))
phys_mpi%wgl3hrow  =>wgl3hpak (ioff+1:(ioff+lonp+2))
phys_mpi%wgf3hrow  =>wgf3hpak (ioff+1:(ioff+lonp+2))
phys_mpi%pcp3hrow  =>pcp3hpak (ioff+1:(ioff+lonp+2))
phys_mpi%pcpc3hrow =>pcpc3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%pcpl3hrow =>pcpl3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%pcps3hrow =>pcps3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%pcpn3hrow =>pcpn3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%fdl3hrow  =>fdl3hpak (ioff+1:(ioff+lonp+2))
phys_mpi%fdlc3hrow =>fdlc3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%flg3hrow  =>flg3hpak (ioff+1:(ioff+lonp+2))
phys_mpi%fss3hrow  =>fss3hpak (ioff+1:(ioff+lonp+2))
phys_mpi%fssc3hrow =>fssc3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%fsd3hrow  =>fsd3hpak (ioff+1:(ioff+lonp+2))
phys_mpi%fsg3hrow  =>fsg3hpak (ioff+1:(ioff+lonp+2))
phys_mpi%fsgc3hrow =>fsgc3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%sq3hrow   =>sq3hpak  (ioff+1:(ioff+lonp+2))
phys_mpi%st3hrow   =>st3hpak  (ioff+1:(ioff+lonp+2))
phys_mpi%su3hrow   =>su3hpak  (ioff+1:(ioff+lonp+2))
phys_mpi%sv3hrow   =>sv3hpak  (ioff+1:(ioff+lonp+2))

phys_mpi%olr3hrow => olr3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%fsr3hrow => fsr3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%olrc3hrow => olrc3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%fsrc3hrow => fsrc3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%fso3hrow => fso3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%pwat3hrow => pwat3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%clwt3hrow => clwt3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%cict3hrow => cict3hpak(ioff+1:(ioff+lonp+2))
phys_mpi%pmsl3hrow => pmsl3hpak(ioff+1:(ioff+lonp+2))
!
!  * instantaneous variables for sampling
!
phys_mpi%swrol => swpal(ioff+1:(ioff+lonp+2))
phys_mpi%srhrol => srhpal(ioff+1:(ioff+lonp+2))
phys_mpi%pcprol => pcppal(ioff+1:(ioff+lonp+2))
phys_mpi%pcpnrol => pcpnpal(ioff+1:(ioff+lonp+2))
phys_mpi%pcpcrol => pcpcpal(ioff+1:(ioff+lonp+2))
phys_mpi%qfsirol => qfsipal(ioff+1:(ioff+lonp+2))
phys_mpi%qfnrol => qfnpal(ioff+1:(ioff+lonp+2))
phys_mpi%qfvfrol => qfvfpal(ioff+1:(ioff+lonp+2))
phys_mpi%ufsinstrol => ufsinstpal(ioff+1:(ioff+lonp+2))
phys_mpi%vfsinstrol => vfsinstpal(ioff+1:(ioff+lonp+2))
phys_mpi%hflirol => hflipal(ioff+1:(ioff+lonp+2))
phys_mpi%hfsirol => hfsipal(ioff+1:(ioff+lonp+2))
phys_mpi%fdlrol => fdlpal(ioff+1:(ioff+lonp+2))
phys_mpi%flgrol => flgpal(ioff+1:(ioff+lonp+2))
phys_mpi%fssrol => fsspal(ioff+1:(ioff+lonp+2))
phys_mpi%fsgrol => fsgpal(ioff+1:(ioff+lonp+2))
phys_mpi%fsscrol => fsscpal(ioff+1:(ioff+lonp+2))
phys_mpi%fsgcrol => fsgcpal(ioff+1:(ioff+lonp+2))
phys_mpi%fdlcrol => fdlcpal(ioff+1:(ioff+lonp+2))
phys_mpi%fsorol => fsopal(ioff+1:(ioff+lonp+2))
phys_mpi%fsrrol => fsrpal(ioff+1:(ioff+lonp+2))
phys_mpi%olrrol => olrpal(ioff+1:(ioff+lonp+2))
phys_mpi%olrcrol => olrcpal(ioff+1:(ioff+lonp+2))
phys_mpi%fsrcrol => fsrcpal(ioff+1:(ioff+lonp+2))
phys_mpi%pwatirol => pwatipal(ioff+1:(ioff+lonp+2))
phys_mpi%cldtrol => cldtpal(ioff+1:(ioff+lonp+2))
phys_mpi%clwtrol => clwtpal(ioff+1:(ioff+lonp+2))
phys_mpi%cictrol => cictpal(ioff+1:(ioff+lonp+2))
phys_mpi%baltrol => baltpal(ioff+1:(ioff+lonp+2))
phys_mpi%pmslirol => pmslipal(ioff+1:(ioff+lonp+2))
phys_mpi%cdcbrol => cdcbpal(ioff+1:(ioff+lonp+2))
phys_mpi%cscbrol => cscbpal(ioff+1:(ioff+lonp+2))
phys_mpi%gtrol => gtpal(ioff+1:(ioff+lonp+2))
phys_mpi%tcdrol => tcdpal(ioff+1:(ioff+lonp+2))
phys_mpi%bcdrol => bcdpal(ioff+1:(ioff+lonp+2))
phys_mpi%psrol => pspal(ioff+1:(ioff+lonp+2))
phys_mpi%strol => stpal(ioff+1:(ioff+lonp+2))
phys_mpi%surol => supal(ioff+1:(ioff+lonp+2))
phys_mpi%svrol => svpal(ioff+1:(ioff+lonp+2))

phys_mpi%dmcrol => dmcpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%tarol => tapal(ioff+1:(ioff+lonp+2),:)
phys_mpi%uarol => uapal(ioff+1:(ioff+lonp+2),:)
phys_mpi%varol => vapal(ioff+1:(ioff+lonp+2),:)
phys_mpi%qarol => qapal(ioff+1:(ioff+lonp+2),:)
phys_mpi%rhrol => rhpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%zgrol => zgpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%rkhrol => rkhpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%rkmrol => rkmpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%rkqrol => rkqpal(ioff+1:(ioff+lonp+2),:)

phys_mpi%ttprol => ttppal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpprol => ttpppal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpvrol => ttpvpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttplrol => ttplpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpsrol => ttpspal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttlcrol => ttlcpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttscrol => ttscpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpcrol => ttpcpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpmrol => ttpmpal(ioff+1:(ioff+lonp+2),:)

phys_mpi%qtprol => qtppal(ioff+1:(ioff+lonp+2),:)
phys_mpi%qtpprol => qtpppal(ioff+1:(ioff+lonp+2),:)
phys_mpi%qtpvrol => qtpvpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%qtpcrol => qtpcpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%qtpmrol => qtpmpal(ioff+1:(ioff+lonp+2),:)

phys_mpi%anrot =>anpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%dpthrot =>dpthpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%drnrot =>drnpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%fnrot =>fnpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%mvrot =>mvpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%qavrot =>qavpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%rhonrot =>rhonpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%socirot =>socipat(ioff+1:(ioff+lonp+2),:)
phys_mpi%tavrot =>tavpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%tbasrot =>tbaspat(ioff+1:(ioff+lonp+2),:)
phys_mpi%tnrot =>tnpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%tpndrot =>tpndpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttrot =>ttpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%tvrot =>tvpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%wsnorot =>wsnopat(ioff+1:(ioff+lonp+2),:)
phys_mpi%wvfrot =>wvfpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%wvlrot =>wvlpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%zpndrot =>zpndpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%refrot =>refpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%bcsnrot =>bcsnpat(ioff+1:(ioff+lonp+2),:)
!
phys_mpi%farerot =>farepat(ioff+1:(ioff+lonp+2),:)
phys_mpi%tsfsrot =>tsfspat(ioff+1:(ioff+lonp+2),:,:)
#if defined (agcm_ctem)

phys_mpi%rmatcrot   => rmatcpat  (ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%rtctmrot   => rtctmpat  (ioff+1:(ioff+lonp+2),:,:,:)

phys_mpi%cfcanrot   => cfcanpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%zolncrot   => zolncpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%ailcrot    => ailcpat   (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%cmascrot   => cmascpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%calvcrot   => calvcpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%calicrot   => calicpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%paicrot    => paicpat   (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%slaicrot   => slaicpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%fcancrot   => fcancpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%todfcrot   => todfcpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%ailcgrot   => ailcgpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%slairot    => slaipat   (ioff+1:(ioff+lonp+2),:,:)

phys_mpi%fsnowrtl   => fsnowptl  (ioff+1:(ioff+lonp+2),:)
phys_mpi%tcanortl   => tcanoptl  (ioff+1:(ioff+lonp+2),:)
phys_mpi%tcansrtl   => tcansptl  (ioff+1:(ioff+lonp+2),:)
phys_mpi%tartl      => taptl     (ioff+1:(ioff+lonp+2),:)
phys_mpi%cfluxcsrot => cfluxcspat(ioff+1:(ioff+lonp+2),:)
phys_mpi%cfluxcgrot => cfluxcgpat(ioff+1:(ioff+lonp+2),:)
phys_mpi%co2cg1rot  => co2cg1pat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%co2cg2rot  => co2cg2pat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%co2cs1rot  => co2cs1pat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%co2cs2rot  => co2cs2pat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%ancgrtl    => ancgptl   (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%ancsrtl    => ancsptl   (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%rmlcgrtl   => rmlcgptl  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%rmlcsrtl   => rmlcsptl  (ioff+1:(ioff+lonp+2),:,:)

phys_mpi%tbarrtl    => tbarptl   (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%tbarcrtl   => tbarcptl  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%tbarcsrtl  => tbarcsptl (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%tbargrtl   => tbargptl  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%tbargsrtl  => tbargsptl (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thliqcrtl  => thliqcptl (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thliqgrtl  => thliqgptl (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thicecrtl  => thicecptl (ioff+1:(ioff+lonp+2),:,:)
!
!     * invariant.
!
phys_mpi%wetfrow    => wetfpak   (ioff+1:(ioff+lonp+2))
phys_mpi%wetsrow    => wetspak   (ioff+1:(ioff+lonp+2))
phys_mpi%lghtrow    => lghtpak   (ioff+1:(ioff+lonp+2))
!
!     * time varying.
!
phys_mpi%soilcrot   => soilcpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%litrcrot   => litrcpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%rootcrot   => rootcpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%stemcrot   => stemcpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%gleafcrot  => gleafcpat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%bleafcrot  => bleafcpat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%fallhrot   => fallhpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%posphrot   => posphpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%leafsrot   => leafspat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%growtrot   => growtpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%lastrrot   => lastrpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%lastsrot   => lastspat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%thisylrot  => thisylpat (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%stemhrot   => stemhpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%roothrot   => roothpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%tempcrot   => tempcpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%ailcbrot   => ailcbpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%bmasvrot   => bmasvpat  (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%veghrot    => veghpat   (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%rootdrot   => rootdpat  (ioff+1:(ioff+lonp+2),:,:)
!
phys_mpi%prefrot    => prefpat   (ioff+1:(ioff+lonp+2),:,:)
phys_mpi%newfrot    => newfpat   (ioff+1:(ioff+lonp+2),:,:)
!
phys_mpi%cvegrot    => cvegpat   (ioff+1:(ioff+lonp+2),:)
phys_mpi%cdebrot    => cdebpat   (ioff+1:(ioff+lonp+2),:)
phys_mpi%chumrot    => chumpat   (ioff+1:(ioff+lonp+2),:)
phys_mpi%fcolrot    => fcolpat   (ioff+1:(ioff+lonp+2),:)
!
!     * ctem diagnostic output fields.
!     * NOTE THAT SAMPLED FIELDS DON'T HAVE TO BE
!     * unpacked since they are zeroed out in
!     * sfcproc2 prior to accumulation over tiles !
!
phys_mpi%cfnprow => cfnppak(ioff+1:(ioff+lonp+2))
phys_mpi%cfnerow => cfnepak(ioff+1:(ioff+lonp+2))
phys_mpi%cfrvrow => cfrvpak(ioff+1:(ioff+lonp+2))
phys_mpi%cfgprow => cfgppak(ioff+1:(ioff+lonp+2))
phys_mpi%cfnbrow => cfnbpak(ioff+1:(ioff+lonp+2))
phys_mpi%cffvrow => cffvpak(ioff+1:(ioff+lonp+2))
phys_mpi%cffdrow => cffdpak(ioff+1:(ioff+lonp+2))
phys_mpi%cflvrow => cflvpak(ioff+1:(ioff+lonp+2))
phys_mpi%cfldrow => cfldpak(ioff+1:(ioff+lonp+2))
phys_mpi%cflhrow => cflhpak(ioff+1:(ioff+lonp+2))
phys_mpi%cbrnrow => cbrnpak(ioff+1:(ioff+lonp+2))
phys_mpi%cfrhrow => cfrhpak(ioff+1:(ioff+lonp+2))
phys_mpi%cfhtrow => cfhtpak(ioff+1:(ioff+lonp+2))
phys_mpi%cflfrow => cflfpak(ioff+1:(ioff+lonp+2))
phys_mpi%cfrdrow => cfrdpak(ioff+1:(ioff+lonp+2))
phys_mpi%cfrgrow => cfrgpak(ioff+1:(ioff+lonp+2))
phys_mpi%cfrmrow => cfrmpak(ioff+1:(ioff+lonp+2))
phys_mpi%cfnlrow => cfnlpak(ioff+1:(ioff+lonp+2))
phys_mpi%cfnsrow => cfnspak(ioff+1:(ioff+lonp+2))
phys_mpi%cfnrrow => cfnrpak(ioff+1:(ioff+lonp+2))
phys_mpi%ch4hrow => ch4hpak(ioff+1:(ioff+lonp+2))
phys_mpi%ch4nrow => ch4npak(ioff+1:(ioff+lonp+2))
phys_mpi%wfrarow => wfrapak(ioff+1:(ioff+lonp+2))
phys_mpi%cw1drow => cw1dpak(ioff+1:(ioff+lonp+2))
phys_mpi%cw2drow => cw2dpak(ioff+1:(ioff+lonp+2))
phys_mpi%fcolrow => fcolpak(ioff+1:(ioff+lonp+2))

!
! instantaneous output (used for subdaily output)
!
phys_mpi%cfgprol => cfgppal(ioff+1:(ioff+lonp+2))
phys_mpi%cfrvrol => cfrvpal(ioff+1:(ioff+lonp+2))
phys_mpi%cfrhrol => cfrhpal(ioff+1:(ioff+lonp+2))
phys_mpi%cfrdrol => cfrdpal(ioff+1:(ioff+lonp+2))

#endif
#if defined explvol
!
!     * explosive volcano fields.
!
phys_mpi%vtaurow => vtaupak(ioff+1:(ioff+lonp+2))
phys_mpi%vtaurol => vtaupal(ioff+1:(ioff+lonp+2))
phys_mpi%troprow => troppak(ioff+1:(ioff+lonp+2))
phys_mpi%troprol => troppal(ioff+1:(ioff+lonp+2))

nil => il2-il1+1

phys_mpi%sw_ext_sa_row => SPREAD(sw_ext_sa_pak(ioffz+il1z,:,:),1,nil)
phys_mpi%sw_ext_sa_rol => SPREAD(sw_ext_sa_pal(ioffz+il1z,:,:),1,nil)
phys_mpi%sw_ssa_sa_row => SPREAD(sw_ssa_sa_pak(ioffz+il1z,:,:),1,nil)
phys_mpi%sw_ssa_sa_rol => SPREAD(sw_ssa_sa_pal(ioffz+il1z,:,:),1,nil)
phys_mpi%sw_g_sa_row => SPREAD(sw_g_sa_pak(ioffz+il1z,:,:),1,nil)
phys_mpi%sw_g_sa_rol => SPREAD(sw_g_sa_pal(ioffz+il1z,:,:),1,nil)

phys_mpi%lw_ext_sa_row => SPREAD(lw_ext_sa_pak(ioffz+il1z,:,:),1,nil)
phys_mpi%lw_ext_sa_rol => SPREAD(lw_ext_sa_pal(ioffz+il1z,:,:),1,nil)
phys_mpi%lw_ssa_sa_row => SPREAD(lw_ssa_sa_pak(ioffz+il1z,:,:),1,nil)
phys_mpi%lw_ssa_sa_rol => SPREAD(lw_ssa_sa_pal(ioffz+il1z,:,:),1,nil)
phys_mpi%lw_g_sa_row => SPREAD(lw_g_sa_pak(ioffz+il1z,:,:),1,nil)
phys_mpi%lw_g_sa_rol => SPREAD(lw_g_sa_pal(ioffz+il1z,:,:),1,nil)

phys_mpi%w055_ext_sa_row => SPREAD(w055_ext_sa_pak(ioffz+il1z,:),1,nil)
phys_mpi%w055_ext_sa_rol => SPREAD(w055_ext_sa_pal(ioffz+il1z,:),1,nil)
phys_mpi%w110_ext_sa_row => SPREAD(w110_ext_sa_pak(ioffz+il1z,:),1,nil)
phys_mpi%w110_ext_sa_rol => SPREAD(w110_ext_sa_pal(ioffz+il1z,:),1,nil)
phys_mpi%pressure_sa_row => SPREAD(pressure_sa_pak(ioffz+il1z,:),1,nil)
phys_mpi%pressure_sa_rol => SPREAD(pressure_sa_pal(ioffz+il1z,:),1,nil)

phys_mpi%w055_vtau_sa_row => w055_vtau_sa_pak(ioff+1:(ioff+lonp+2))
phys_mpi%w055_vtau_sa_rol => w055_vtau_sa_pal(ioff+1:(ioff+lonp+2))
phys_mpi%w110_vtau_sa_row => w110_vtau_sa_pak(ioff+1:(ioff+lonp+2))
phys_mpi%w110_vtau_sa_rol => w110_vtau_sa_pal(ioff+1:(ioff+lonp+2))

phys_mpi%w055_ext_gcm_sa_row => w055_ext_gcm_sa_pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%w055_ext_gcm_sa_rol => w055_ext_gcm_sa_pal(ioff+1:(ioff+lonp+2),:)
phys_mpi%w110_ext_gcm_sa_row => w110_ext_gcm_sa_pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%w110_ext_gcm_sa_rol => w110_ext_gcm_sa_pal(ioff+1:(ioff+lonp+2),:)

#endif
!
!     * lakes fields.
!
phys_mpi%blakrow => blakpak(ioff+1:(ioff+lonp+2))
phys_mpi%hlakrow => hlakpak(ioff+1:(ioff+lonp+2))
phys_mpi%ldmxrow => ldmxpak(ioff+1:(ioff+lonp+2))
phys_mpi%llakrow => llakpak(ioff+1:(ioff+lonp+2))
phys_mpi%lrimrow => lrimpak(ioff+1:(ioff+lonp+2))
phys_mpi%lrinrow => lrinpak(ioff+1:(ioff+lonp+2))
phys_mpi%luimrow => luimpak(ioff+1:(ioff+lonp+2))
phys_mpi%luinrow => luinpak(ioff+1:(ioff+lonp+2))
phys_mpi%lzicrow => lzicpak(ioff+1:(ioff+lonp+2))
#if defined (cslm)
phys_mpi%delurow => delupak(ioff+1:(ioff+lonp+2))
phys_mpi%dtmprow => dtmppak(ioff+1:(ioff+lonp+2))
phys_mpi%expwrow => expwpak(ioff+1:(ioff+lonp+2))
phys_mpi%gredrow => gredpak(ioff+1:(ioff+lonp+2))
phys_mpi%nlklrow => nlklpak(ioff+1:(ioff+lonp+2))
phys_mpi%rhomrow => rhompak(ioff+1:(ioff+lonp+2))
phys_mpi%t0lkrow => t0lkpak(ioff+1:(ioff+lonp+2))
phys_mpi%tkelrow => tkelpak(ioff+1:(ioff+lonp+2))
phys_mpi%flglrow => flglpak(ioff+1:(ioff+lonp+2))
phys_mpi%fnlrow  => fnlpak (ioff+1:(ioff+lonp+2))
phys_mpi%fsglrow => fsglpak(ioff+1:(ioff+lonp+2))
phys_mpi%hfclrow => hfclpak(ioff+1:(ioff+lonp+2))
phys_mpi%hfllrow => hfllpak(ioff+1:(ioff+lonp+2))
phys_mpi%hfslrow => hfslpak(ioff+1:(ioff+lonp+2))
phys_mpi%hmflrow => hmflpak(ioff+1:(ioff+lonp+2))
phys_mpi%pilrow  => pilpak (ioff+1:(ioff+lonp+2))
phys_mpi%qflrow  => qflpak (ioff+1:(ioff+lonp+2))
!
phys_mpi%tlakrow => tlakpak(ioff+1:(ioff+lonp+2),:)
#endif
#if defined (flake)
phys_mpi%lshprow => lshppak(ioff+1:(ioff+lonp+2))
phys_mpi%ltavrow => ltavpak(ioff+1:(ioff+lonp+2))
phys_mpi%lticrow => lticpak(ioff+1:(ioff+lonp+2))
phys_mpi%ltmxrow => ltmxpak(ioff+1:(ioff+lonp+2))
phys_mpi%ltsnrow => ltsnpak(ioff+1:(ioff+lonp+2))
phys_mpi%ltwbrow => ltwbpak(ioff+1:(ioff+lonp+2))
phys_mpi%lzsnrow => lzsnpak(ioff+1:(ioff+lonp+2))
#endif
!
!     * emission fields.
!
phys_mpi%eostrow => eostpak(ioff+1:(ioff+lonp+2))
phys_mpi%eostrol => eostpal(ioff+1:(ioff+lonp+2))
  !
phys_mpi%escvrow => escvpak(ioff+1:(ioff+lonp+2))
phys_mpi%ehcvrow => ehcvpak(ioff+1:(ioff+lonp+2))
phys_mpi%esevrow => esevpak(ioff+1:(ioff+lonp+2))
phys_mpi%ehevrow => ehevpak(ioff+1:(ioff+lonp+2))
#if defined transient_aerosol_emissions
phys_mpi%fbbcrow => fbbcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%fbbcrol => fbbcpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%fairrow => fairpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%fairrol => fairpal(ioff+1:(ioff+lonp+2),:)
#if defined emists
phys_mpi%sairrow => sairpak(ioff+1:(ioff+lonp+2))
phys_mpi%ssfcrow => ssfcpak(ioff+1:(ioff+lonp+2))
phys_mpi%sbiorow => sbiopak(ioff+1:(ioff+lonp+2))
phys_mpi%sshirow => sshipak(ioff+1:(ioff+lonp+2))
phys_mpi%sstkrow => sstkpak(ioff+1:(ioff+lonp+2))
phys_mpi%sfirrow => sfirpak(ioff+1:(ioff+lonp+2))
phys_mpi%sairrol => sairpal(ioff+1:(ioff+lonp+2))
phys_mpi%ssfcrol => ssfcpal(ioff+1:(ioff+lonp+2))
phys_mpi%sbiorol => sbiopal(ioff+1:(ioff+lonp+2))
phys_mpi%sshirol => sshipal(ioff+1:(ioff+lonp+2))
phys_mpi%sstkrol => sstkpal(ioff+1:(ioff+lonp+2))
phys_mpi%sfirrol => sfirpal(ioff+1:(ioff+lonp+2))
phys_mpi%oairrow => oairpak(ioff+1:(ioff+lonp+2))
phys_mpi%osfcrow => osfcpak(ioff+1:(ioff+lonp+2))
phys_mpi%obiorow => obiopak(ioff+1:(ioff+lonp+2))
phys_mpi%oshirow => oshipak(ioff+1:(ioff+lonp+2))
phys_mpi%ostkrow => ostkpak(ioff+1:(ioff+lonp+2))
phys_mpi%ofirrow => ofirpak(ioff+1:(ioff+lonp+2))
phys_mpi%oairrol => oairpal(ioff+1:(ioff+lonp+2))
phys_mpi%osfcrol => osfcpal(ioff+1:(ioff+lonp+2))
phys_mpi%obiorol => obiopal(ioff+1:(ioff+lonp+2))
phys_mpi%oshirol => oshipal(ioff+1:(ioff+lonp+2))
phys_mpi%ostkrol => ostkpal(ioff+1:(ioff+lonp+2))
phys_mpi%ofirrol => ofirpal(ioff+1:(ioff+lonp+2))
phys_mpi%bairrow => bairpak(ioff+1:(ioff+lonp+2))
phys_mpi%bsfcrow => bsfcpak(ioff+1:(ioff+lonp+2))
phys_mpi%bbiorow => bbiopak(ioff+1:(ioff+lonp+2))
phys_mpi%bshirow => bshipak(ioff+1:(ioff+lonp+2))
phys_mpi%bstkrow => bstkpak(ioff+1:(ioff+lonp+2))
phys_mpi%bfirrow => bfirpak(ioff+1:(ioff+lonp+2))
phys_mpi%bairrol => bairpal(ioff+1:(ioff+lonp+2))
phys_mpi%bsfcrol => bsfcpal(ioff+1:(ioff+lonp+2))
phys_mpi%bbiorol => bbiopal(ioff+1:(ioff+lonp+2))
phys_mpi%bshirol => bshipal(ioff+1:(ioff+lonp+2))
phys_mpi%bstkrol => bstkpal(ioff+1:(ioff+lonp+2))
phys_mpi%bfirrol => bfirpal(ioff+1:(ioff+lonp+2))
#endif
#endif
#if (defined(pla) && defined(pfrc))
phys_mpi%bcdpfrow => bcdpfpak(ioff+1:(ioff+lonp+2))
phys_mpi%bcdpfrol => bcdpfpal(ioff+1:(ioff+lonp+2))
phys_mpi%amldfrow => amldfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%amldfrol => amldfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%reamfrow => reamfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%reamfrol => reamfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%veamfrow => veamfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%veamfrol => veamfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%fr1frow  => fr1fpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%fr1frol  => fr1fpal (ioff+1:(ioff+lonp+2),:)
phys_mpi%fr2frow  => fr2fpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%fr2frol  => fr2fpal (ioff+1:(ioff+lonp+2),:)
phys_mpi%ssldfrow => ssldfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ssldfrol => ssldfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ressfrow => ressfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ressfrol => ressfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%vessfrow => vessfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vessfrol => vessfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%dsldfrow => dsldfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%dsldfrol => dsldfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%redsfrow => redsfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%redsfrol => redsfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%vedsfrow => vedsfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vedsfrol => vedsfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%bcldfrow => bcldfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%bcldfrol => bcldfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%rebcfrow => rebcfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rebcfrol => rebcfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%vebcfrow => vebcfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vebcfrol => vebcfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ocldfrow => ocldfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ocldfrol => ocldfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%reocfrow => reocfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%reocfrol => reocfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%veocfrow => veocfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%veocfrol => veocfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%zcdnfrow => zcdnfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%zcdnfrol => zcdnfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%bcicfrow => bcicfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%bcicfrol => bcicfpal(ioff+1:(ioff+lonp+2),:)
#endif
!
!     * tracer arrays.
!
phys_mpi%xfsrow  => xfspak (ioff+1:(ioff+lonp+2),:)
phys_mpi%xsfxrol => xsfxpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%xsfxrow => xsfxpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%xsrfrow => xsrfpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%xsrfrol => xsrfpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%xtviros => xtvipas(ioff+1:(ioff+lonp+2),:)
phys_mpi%xtvirow => xtvipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%xtvirom => xtvipam(ioff+1:(ioff+lonp+2),:)
phys_mpi%xtpfrom => xtpfpam(ioff+1:(ioff+lonp+2),:)
phys_mpi%xtphrom => xtphpam(ioff+1:(ioff+lonp+2),:)
phys_mpi%xtptrom => xtptpam(ioff+1:(ioff+lonp+2),:)
phys_mpi%xwf0rol => xwf0pal(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%xwfmrol => xwfmpal(ioff+1:(ioff+lonp+2),:,:)
!
phys_mpi%h2o2rol => h2o2pal(ioff+1:(ioff+lonp+2),:)
phys_mpi%h2o2row => h2o2pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%hno3rol => hno3pal(ioff+1:(ioff+lonp+2),:)
phys_mpi%hno3row => hno3pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%nh3rol  => nh3pal (ioff+1:(ioff+lonp+2),:)
phys_mpi%nh3row  => nh3pak (ioff+1:(ioff+lonp+2),:)
phys_mpi%nh4rol  => nh4pal (ioff+1:(ioff+lonp+2),:)
phys_mpi%nh4row  => nh4pak (ioff+1:(ioff+lonp+2),:)
phys_mpi%no3rol  => no3pal (ioff+1:(ioff+lonp+2),:)
phys_mpi%no3row  => no3pak (ioff+1:(ioff+lonp+2),:)
phys_mpi%o3rol   => o3pal  (ioff+1:(ioff+lonp+2),:)
phys_mpi%o3row   => o3pak  (ioff+1:(ioff+lonp+2),:)
phys_mpi%ohrol   => ohpal  (ioff+1:(ioff+lonp+2),:)
phys_mpi%ohrow   => ohpak  (ioff+1:(ioff+lonp+2),:)

phys_mpi%tbndrol => tbndpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%tbndrow => tbndpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ea55rol => ea55pal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ea55row => ea55pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rkmrow  => rkmpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%rkhrow  => rkhpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%rkqrow  => rkqpak (ioff+1:(ioff+lonp+2),:)
!
phys_mpi%iseedrow => iseedpak(ioff+1:(ioff+lonp+2),:)
!
do i=>il1,il2
phys_mpi%spotrow => spotpak(ioff+1:(ioff+lonp+2))
phys_mpi%st01row => st01pak(ioff+1:(ioff+lonp+2))
phys_mpi%st02row => st02pak(ioff+1:(ioff+lonp+2))
phys_mpi%st03row => st03pak(ioff+1:(ioff+lonp+2))
phys_mpi%st04row => st04pak(ioff+1:(ioff+lonp+2))
phys_mpi%st06row => st06pak(ioff+1:(ioff+lonp+2))
phys_mpi%st13row => st13pak(ioff+1:(ioff+lonp+2))
phys_mpi%st14row => st14pak(ioff+1:(ioff+lonp+2))
phys_mpi%st15row => st15pak(ioff+1:(ioff+lonp+2))
phys_mpi%st16row => st16pak(ioff+1:(ioff+lonp+2))
phys_mpi%st17row => st17pak(ioff+1:(ioff+lonp+2))
phys_mpi%suz0row => suz0pak(ioff+1:(ioff+lonp+2))
phys_mpi%suz0rol => suz0pal(ioff+1:(ioff+lonp+2))
phys_mpi%pdsfrow => pdsfpak(ioff+1:(ioff+lonp+2))
phys_mpi%pdsfrol => pdsfpal(ioff+1:(ioff+lonp+2))
end do
!
!     * conditional arrays.
!
#if defined rad_flux_profs
phys_mpi%fsaurow => fsaupak(ioff+1:(ioff+lonp+2),:)
phys_mpi%fsadrow => fsadpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%flaurow => flaupak(ioff+1:(ioff+lonp+2),:)
phys_mpi%fladrow => fladpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%fscurow => fscupak(ioff+1:(ioff+lonp+2),:)
phys_mpi%fscdrow => fscdpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%flcurow => flcupak(ioff+1:(ioff+lonp+2),:)
phys_mpi%flcdrow => flcdpak(ioff+1:(ioff+lonp+2),:)
#endif
phys_mpi%fsaurol => fsaupal(ioff+1:(ioff+lonp+2),:)
phys_mpi%fsadrol => fsadpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%flaurol => flaupal(ioff+1:(ioff+lonp+2),:)
phys_mpi%fladrol => fladpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%fscurol => fscupal(ioff+1:(ioff+lonp+2),:)
phys_mpi%fscdrol => fscdpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%flcurol => flcupal(ioff+1:(ioff+lonp+2),:)
phys_mpi%flcdrol => flcdpal(ioff+1:(ioff+lonp+2),:)

#if defined radforce

      !--- upward and downward all-sky and clear-sky fluxes
phys_mpi%fsaurow_r => fsaupak_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%fsadrow_r => fsadpak_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%flaurow_r => flaupak_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%fladrow_r => fladpak_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%fscurow_r => fscupak_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%fscdrow_r => fscdpak_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%flcurow_r => flcupak_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%flcdrow_r => flcdpak_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%fsaurol_r => fsaupal_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%fsadrol_r => fsadpal_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%flaurol_r => flaupal_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%fladrol_r => fladpal_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%fscurol_r => fscupal_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%fscdrol_r => fscdpal_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%flcurol_r => flcupal_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)
phys_mpi%flcdrol_r => flcdpal_r(ioff+1:(ioff+lonp+2),1:ilev+2,1:nrfp)

      !--- temperature perturbation (t_* - t_o) for each perturbation
phys_mpi%rdtrow_r  => rdtpak_r (ioff+1:(ioff+lonp+2),1:ilev,1:nrfp)
phys_mpi%rdtrol_r  => rdtpal_r (ioff+1:(ioff+lonp+2),1:ilev,1:nrfp)
phys_mpi%rdtrom_r  => rdtpam_r (ioff+1:(ioff+lonp+2),1:ilev,1:nrfp)

      !--- heating rates for each perturbation
phys_mpi%hrsrow_r  => hrspak_r (ioff+1:(ioff+lonp+2),1:ilev,1:nrfp)
phys_mpi%hrlrow_r  => hrlpak_r (ioff+1:(ioff+lonp+2),1:ilev,1:nrfp)

phys_mpi%hrscrow_r  => hrscpak_r (ioff+1:(ioff+lonp+2),1:ilev,1:nrfp)
phys_mpi%hrlcrow_r  => hrlcpak_r (ioff+1:(ioff+lonp+2),1:ilev,1:nrfp)

      !--- surface fluxes from secondary radiation calls
phys_mpi%csbrol_r => csbpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%fsgrol_r => fsgpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%fssrol_r => fsspal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%fsscrol_r => fsscpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%clbrol_r => clbpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%flgrol_r => flgpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%fdlrol_r => fdlpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%fdlcrol_r => fdlcpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%fsrrol_r => fsrpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%fsrcrol_r => fsrcpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%fsorol_r => fsopal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%olrrol_r => olrpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%olrcrol_r => olrcpal_r(ioff+1:(ioff+lonp+2),1:nrfp)
phys_mpi%fslorol_r => fslopal_r(ioff+1:(ioff+lonp+2),1:nrfp)

      do m => 1, im
phys_mpi%csbrot_r => csbpat_r(ioff+1:(ioff+lonp+2),m,1:nrfp)
phys_mpi%clbrot_r => clbpat_r(ioff+1:(ioff+lonp+2),m,1:nrfp)
phys_mpi%fsgrot_r => fsgpat_r(ioff+1:(ioff+lonp+2),m,1:nrfp)
phys_mpi%flgrot_r => flgpat_r(ioff+1:(ioff+lonp+2),m,1:nrfp)
      end do ! m

      !--- vertical level index of tropopause height
phys_mpi%kthrol => kthpal(ioff+1:(ioff+lonp+2))
#endif
#if defined qconsav
phys_mpi%qaddrow => qaddpak(ioff+1:(ioff+lonp+2),1)
phys_mpi%qaddrow => qaddpak(ioff+1:(ioff+lonp+2),2)
phys_mpi%qtphrow => qtphpak(ioff+1:(ioff+lonp+2),1)
phys_mpi%qtphrow => qtphpak(ioff+1:(ioff+lonp+2),2)
#endif
!
#if defined tprhs
phys_mpi%ttprow  => ttppak (ioff+1:(ioff+lonp+2),:)
#endif
#if defined qprhs
phys_mpi%qtprow  => qtppak (ioff+1:(ioff+lonp+2),:)
#endif
#if defined uprhs
phys_mpi%utprow  => utppak (ioff+1:(ioff+lonp+2),:)
#endif
#if defined vrphs
phys_mpi%vtprow  => vtppak (ioff+1:(ioff+lonp+2),:)
#endif
#if defined qconsav
phys_mpi%qtpfrow => qtpfpak(ioff+1:(ioff+lonp+2),:)
#endif
#if defined tprhsc
phys_mpi%ttpcrow => ttpcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpkrow => ttpkpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpmrow => ttpmpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpnrow => ttpnpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpprow => ttpppak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpvrow => ttpvpak(ioff+1:(ioff+lonp+2),:)
#endif
#if (defined (tprhsc) || defined (radforce))
phys_mpi%ttplrow => ttplpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttpsrow => ttpspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttscrow => ttscpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ttlcrow => ttlcpak(ioff+1:(ioff+lonp+2),:)
#endif
#if defined qprhsc
phys_mpi%qtpcrow => qtpcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%qtpmrow => qtpmpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%qtpprow => qtpppak(ioff+1:(ioff+lonp+2),:)
phys_mpi%qtpvrow => qtpvpak(ioff+1:(ioff+lonp+2),:)
#endif
#if defined uprhsc
phys_mpi%utpcrow => utpcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%utpgrow => utpgpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%utpnrow => utpnpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%utpsrow => utpspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%utpvrow => utpvpak(ioff+1:(ioff+lonp+2),:)
#endif
#if defined vrphsc
phys_mpi%vtpcrow => vtpcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vtpgrow => vtpgpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vtpnrow => vtpnpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vtpsrow => vtpspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vtpvrow => vtpvpak(ioff+1:(ioff+lonp+2),:)
#endif
!
#if defined xconsav
phys_mpi%xaddrow => xaddpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%xaddrow => xaddpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%xtphrow => xtphpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%xtphrow => xtphpak(ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined xprhs
phys_mpi%xtprow  => xtppak (ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined xconsav
phys_mpi%xtpfrow => xtpfpak(ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined xprhsc
phys_mpi%xtpcrow => xtpcpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%xtpmrow => xtpmpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%xtpprow => xtpppak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%xtpvrow => xtpvpak(ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined x01
phys_mpi%x01row  => x01pak (ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined x02
phys_mpi%x02row  => x02pak (ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined x03
phys_mpi%x03row  => x03pak (ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined x04
phys_mpi%x04row  => x04pak (ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined x05
phys_mpi%x05row  => x05pak (ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined x06
phys_mpi%x06row  => x06pak (ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined x07
phys_mpi%x07row  => x07pak (ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined x08
phys_mpi%x08row  => x08pak (ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined x09
phys_mpi%x09row  => x09pak (ioff+1:(ioff+lonp+2),:,:)
#endif
#if defined xtraconv
phys_mpi%bcdrow  => bcdpak (ioff+1:(ioff+lonp+2))
phys_mpi%bcsrow  => bcspak (ioff+1:(ioff+lonp+2))
phys_mpi%caperow => capepak(ioff+1:(ioff+lonp+2))
phys_mpi%cdcbrow => cdcbpak(ioff+1:(ioff+lonp+2))
phys_mpi%cinhrow => cinhpak(ioff+1:(ioff+lonp+2))
phys_mpi%cscbrow => cscbpak(ioff+1:(ioff+lonp+2))
phys_mpi%tcdrow  => tcdpak (ioff+1:(ioff+lonp+2))
phys_mpi%tcsrow  => tcspak (ioff+1:(ioff+lonp+2))
!
phys_mpi%dmcrow  => dmcpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%smcrow  => smcpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%dmcdrow => dmcdpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%dmcurow => dmcupak(ioff+1:(ioff+lonp+2),:)
#endif
#if defined xtrachem
phys_mpi%dd4row  => dd4pak (ioff+1:(ioff+lonp+2))
phys_mpi%dox4row => dox4pak(ioff+1:(ioff+lonp+2))
phys_mpi%doxdrow => doxdpak(ioff+1:(ioff+lonp+2))
phys_mpi%esdrow  => esdpak (ioff+1:(ioff+lonp+2))
phys_mpi%esfsrow => esfspak(ioff+1:(ioff+lonp+2))
phys_mpi%eaisrow => eaispak(ioff+1:(ioff+lonp+2))
phys_mpi%estsrow => estspak(ioff+1:(ioff+lonp+2))
phys_mpi%efisrow => efispak(ioff+1:(ioff+lonp+2))
phys_mpi%esfbrow => esfbpak(ioff+1:(ioff+lonp+2))
phys_mpi%eaibrow => eaibpak(ioff+1:(ioff+lonp+2))
phys_mpi%estbrow => estbpak(ioff+1:(ioff+lonp+2))
phys_mpi%efibrow => efibpak(ioff+1:(ioff+lonp+2))
phys_mpi%esforow => esfopak(ioff+1:(ioff+lonp+2))
phys_mpi%eaiorow => eaiopak(ioff+1:(ioff+lonp+2))
phys_mpi%estorow => estopak(ioff+1:(ioff+lonp+2))
phys_mpi%efiorow => efiopak(ioff+1:(ioff+lonp+2))
phys_mpi%edslrow => edslpak(ioff+1:(ioff+lonp+2))
phys_mpi%edsorow => edsopak(ioff+1:(ioff+lonp+2))
phys_mpi%esvcrow => esvcpak(ioff+1:(ioff+lonp+2))
phys_mpi%esverow => esvepak(ioff+1:(ioff+lonp+2))
phys_mpi%noxdrow => noxdpak(ioff+1:(ioff+lonp+2))
phys_mpi%wdd4row => wdd4pak(ioff+1:(ioff+lonp+2))
phys_mpi%wdl4row => wdl4pak(ioff+1:(ioff+lonp+2))
phys_mpi%wds4row => wds4pak(ioff+1:(ioff+lonp+2))
#ifndef pla
phys_mpi%dddrow  => dddpak (ioff+1:(ioff+lonp+2))
phys_mpi%ddbrow  => ddbpak (ioff+1:(ioff+lonp+2))
phys_mpi%ddorow  => ddopak (ioff+1:(ioff+lonp+2))
phys_mpi%ddsrow  => ddspak (ioff+1:(ioff+lonp+2))
phys_mpi%wdldrow => wdldpak(ioff+1:(ioff+lonp+2))
phys_mpi%wdlbrow => wdlbpak(ioff+1:(ioff+lonp+2))
phys_mpi%wdlorow => wdlopak(ioff+1:(ioff+lonp+2))
phys_mpi%wdlsrow => wdlspak(ioff+1:(ioff+lonp+2))
phys_mpi%wdddrow => wdddpak(ioff+1:(ioff+lonp+2))
phys_mpi%wddbrow => wddbpak(ioff+1:(ioff+lonp+2))
phys_mpi%wddorow => wddopak(ioff+1:(ioff+lonp+2))
phys_mpi%wddsrow => wddspak(ioff+1:(ioff+lonp+2))
phys_mpi%wdsdrow => wdsdpak(ioff+1:(ioff+lonp+2))
phys_mpi%wdsbrow => wdsbpak(ioff+1:(ioff+lonp+2))
phys_mpi%wdsorow => wdsopak(ioff+1:(ioff+lonp+2))
phys_mpi%wdssrow => wdsspak(ioff+1:(ioff+lonp+2))
phys_mpi%dd6row  => dd6pak (ioff+1:(ioff+lonp+2))
phys_mpi%sdhprow => sdhppak(ioff+1:(ioff+lonp+2))
phys_mpi%sdo3row => sdo3pak(ioff+1:(ioff+lonp+2))
phys_mpi%slhprow => slhppak(ioff+1:(ioff+lonp+2))
phys_mpi%slo3row => slo3pak(ioff+1:(ioff+lonp+2))
phys_mpi%sshprow => sshppak(ioff+1:(ioff+lonp+2))
phys_mpi%sso3row => sso3pak(ioff+1:(ioff+lonp+2))
phys_mpi%wdd6row => wdd6pak(ioff+1:(ioff+lonp+2))
phys_mpi%wdl6row => wdl6pak(ioff+1:(ioff+lonp+2))
phys_mpi%wds6row => wds6pak(ioff+1:(ioff+lonp+2))
!
phys_mpi%phdrow  => phdpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%phlrow  => phlpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%phsrow  => phspak (ioff+1:(ioff+lonp+2),:)
#endif
#endif
#if defined (xtradust)
      do i=>il1,il2
phys_mpi%duwdrow => duwdpak(ioff+1:(ioff+lonp+2))
phys_mpi%dustrow => dustpak(ioff+1:(ioff+lonp+2))
phys_mpi%duthrow => duthpak(ioff+1:(ioff+lonp+2))
phys_mpi%usmkrow => usmkpak(ioff+1:(ioff+lonp+2))
phys_mpi%fallrow => fallpak(ioff+1:(ioff+lonp+2))
phys_mpi%fa10row => fa10pak(ioff+1:(ioff+lonp+2))
phys_mpi%fa2row =>  fa2pak(ioff+1:(ioff+lonp+2))
phys_mpi%fa1row =>  fa1pak(ioff+1:(ioff+lonp+2))
phys_mpi%gustrow => gustpak(ioff+1:(ioff+lonp+2))
phys_mpi%zspdrow => zspdpak(ioff+1:(ioff+lonp+2))
phys_mpi%vgfrrow => vgfrpak(ioff+1:(ioff+lonp+2))
phys_mpi%smfrrow => smfrpak(ioff+1:(ioff+lonp+2))
      end do
#endif
#if (defined(pla) && defined(pam))
phys_mpi%ssldrow => ssldpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ressrow => resspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vessrow => vesspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%dsldrow => dsldpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%redsrow => redspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vedsrow => vedspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%bcldrow => bcldpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rebcrow => rebcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vebcrow => vebcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ocldrow => ocldpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%reocrow => reocpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%veocrow => veocpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%amldrow => amldpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%reamrow => reampak(ioff+1:(ioff+lonp+2),:)
phys_mpi%veamrow => veampak(ioff+1:(ioff+lonp+2),:)
phys_mpi%fr1row  => fr1pak (ioff+1:(ioff+lonp+2),:)
phys_mpi%fr2row  => fr2pak (ioff+1:(ioff+lonp+2),:)
phys_mpi%zcdnrow => zcdnpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%bcicrow => bcicpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%oednrow => oednpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%oercrow => oercpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%oidnrow => oidnpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%oircrow => oircpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%svvbrow => svvbpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%psvvrow => psvvpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%svmbrow => svmbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%svcbrow => svcbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%pnvbrow =>pnvbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%pnmbrow =>pnmbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%pncbrow =>pncbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%psvbrow =>psvbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%psmbrow =>psmbpak(ioff+1:(ioff+lonp+2),:,:,:,:)
phys_mpi%pscbrow =>pscbpak(ioff+1:(ioff+lonp+2),:,:,:,:)
phys_mpi%qnvbrow =>qnvbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%qnmbrow =>qnmbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%qncbrow =>qncbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%qsvbrow =>qsvbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%qsmbrow =>qsmbpak(ioff+1:(ioff+lonp+2),:,:,:,:)
phys_mpi%qscbrow =>qscbpak(ioff+1:(ioff+lonp+2),:,:,:,:)
phys_mpi%qgvbrow => qgvbpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%qgmbrow => qgmbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%qgcbrow => qgcbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%qdvbrow => qdvbpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%qdmbrow => qdmbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%qdcbrow => qdcbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%onvbrow =>onvbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%onmbrow =>onmbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%oncbrow =>oncbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%osvbrow =>osvbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%osmbrow =>osmbpak(ioff+1:(ioff+lonp+2),:,:,:,:)
phys_mpi%oscbrow =>oscbpak(ioff+1:(ioff+lonp+2),:,:,:,:)
phys_mpi%ogvbrow => ogvbpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ogmbrow => ogmbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%ogcbrow => ogcbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%devbrow => devbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%pdevrow => pdevpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%dembrow =>dembpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%decbrow =>decbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%divbrow => divbpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%pdivrow => pdivpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%dimbrow => dimbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%dicbrow => dicbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%revbrow => revbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%prevrow => prevpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%rembrow =>rembpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%recbrow =>recbpak(ioff+1:(ioff+lonp+2),:,:,:)
phys_mpi%rivbrow => rivbpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%privrow => privpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rimbrow => rimbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%ricbrow => ricbpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%sulirow => sulipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rsuirow => rsuipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vsuirow => vsuipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%f1surow => f1supak(ioff+1:(ioff+lonp+2),:)
phys_mpi%f2surow => f2supak(ioff+1:(ioff+lonp+2),:)
phys_mpi%bclirow => bclipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rbcirow => rbcipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vbcirow => vbcipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%f1bcrow => f1bcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%f2bcrow => f2bcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%oclirow => oclipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rocirow => rocipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vocirow => vocipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%f1ocrow => f1ocpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%f2ocrow => f2ocpak(ioff+1:(ioff+lonp+2),:)
#if defined (xtrapla1)
phys_mpi%sncnrow => sncnpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ssunrow => ssunpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%scndrow => scndpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%sgsprow => sgsppak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ccnrow  => ccnpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%cc02row => cc02pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%cc04row => cc04pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%cc08row => cc08pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%cc16row => cc16pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ccnerow => ccnepak(ioff+1:(ioff+lonp+2),:)
phys_mpi%acasrow => acaspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%acoarow => acoapak(ioff+1:(ioff+lonp+2),:)
phys_mpi%acbcrow => acbcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%acssrow => acsspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%acmdrow => acmdpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ntrow   => ntpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%n20row  => n20pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%n50row  => n50pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%n100row => n100pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%n200row => n200pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%wtrow   => wtpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%w20row  => w20pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%w50row  => w50pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%w100row => w100pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%w200row => w200pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rcrirow => rcripak(ioff+1:(ioff+lonp+2),:)
phys_mpi%supsrow => supspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%henrrow => henrpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%o3frrow => o3frpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%h2o2frrow => h2o2frpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%wparrow => wparpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%pm25row => pm25pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%pm10row => pm10pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%dm25row => dm25pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%dm10row => dm10pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vncnrow => vncnpak(ioff+1:(ioff+lonp+2))
phys_mpi%vasnrow => vasnpak(ioff+1:(ioff+lonp+2))
phys_mpi%vscdrow => vscdpak(ioff+1:(ioff+lonp+2))
phys_mpi%vgsprow => vgsppak(ioff+1:(ioff+lonp+2))
phys_mpi%voaerow => voaepak(ioff+1:(ioff+lonp+2))
phys_mpi%vbcerow => vbcepak(ioff+1:(ioff+lonp+2))
phys_mpi%vaserow => vasepak(ioff+1:(ioff+lonp+2))
phys_mpi%vmderow => vmdepak(ioff+1:(ioff+lonp+2))
phys_mpi%vsserow => vssepak(ioff+1:(ioff+lonp+2))
phys_mpi%voawrow => voawpak(ioff+1:(ioff+lonp+2))
phys_mpi%vbcwrow => vbcwpak(ioff+1:(ioff+lonp+2))
phys_mpi%vaswrow => vaswpak(ioff+1:(ioff+lonp+2))
phys_mpi%vmdwrow => vmdwpak(ioff+1:(ioff+lonp+2))
phys_mpi%vsswrow => vsswpak(ioff+1:(ioff+lonp+2))
phys_mpi%voadrow => voadpak(ioff+1:(ioff+lonp+2))
phys_mpi%vbcdrow => vbcdpak(ioff+1:(ioff+lonp+2))
phys_mpi%vasdrow => vasdpak(ioff+1:(ioff+lonp+2))
phys_mpi%vmddrow => vmddpak(ioff+1:(ioff+lonp+2))
phys_mpi%vssdrow => vssdpak(ioff+1:(ioff+lonp+2))
phys_mpi%voagrow => voagpak(ioff+1:(ioff+lonp+2))
phys_mpi%vbcgrow => vbcgpak(ioff+1:(ioff+lonp+2))
phys_mpi%vasgrow => vasgpak(ioff+1:(ioff+lonp+2))
phys_mpi%vmdgrow => vmdgpak(ioff+1:(ioff+lonp+2))
phys_mpi%vssgrow => vssgpak(ioff+1:(ioff+lonp+2))
phys_mpi%voacrow => voacpak(ioff+1:(ioff+lonp+2))
phys_mpi%vbccrow => vbccpak(ioff+1:(ioff+lonp+2))
phys_mpi%vascrow => vascpak(ioff+1:(ioff+lonp+2))
phys_mpi%vmdcrow => vmdcpak(ioff+1:(ioff+lonp+2))
phys_mpi%vsscrow => vsscpak(ioff+1:(ioff+lonp+2))
phys_mpi%vasirow => vasipak(ioff+1:(ioff+lonp+2))
phys_mpi%vas1row => vas1pak(ioff+1:(ioff+lonp+2))
phys_mpi%vas2row => vas2pak(ioff+1:(ioff+lonp+2))
phys_mpi%vas3row => vas3pak(ioff+1:(ioff+lonp+2))
phys_mpi%vccnrow => vccnpak(ioff+1:(ioff+lonp+2))
phys_mpi%vcnerow => vcnepak(ioff+1:(ioff+lonp+2))
#endif
#if defined (xtrapla2)
phys_mpi%cornrow => cornpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%cormrow => cormpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rsn1row => rsn1pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rsm1row => rsm1pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rsn2row => rsn2pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rsm2row => rsm2pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rsn3row => rsn3pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rsm3row => rsm3pak(ioff+1:(ioff+lonp+2),:)
phys_mpi%sdnurow => sdnupak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%sdmarow => sdmapak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%sdacrow => sdacpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%sdcorow => sdcopak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%sssnrow => sssnpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%smdnrow => smdnpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%sianrow => sianpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%sssmrow => sssmpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%smdmrow => smdmpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%sewmrow => sewmpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%ssumrow => ssumpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%socmrow => socmpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%sbcmrow => sbcmpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%siwmrow => siwmpak(ioff+1:(ioff+lonp+2),:,:)
phys_mpi%sdvlrow => sdvlpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%vrn1row => vrn1pak(ioff+1:(ioff+lonp+2))
phys_mpi%vrm1row => vrm1pak(ioff+1:(ioff+lonp+2))
phys_mpi%vrn2row => vrn2pak(ioff+1:(ioff+lonp+2))
phys_mpi%vrm2row => vrm2pak(ioff+1:(ioff+lonp+2))
phys_mpi%vrn3row => vrn3pak(ioff+1:(ioff+lonp+2))
phys_mpi%vrm3row => vrm3pak(ioff+1:(ioff+lonp+2))
phys_mpi%defarow => defapak(ioff+1:(ioff+lonp+2))
phys_mpi%defcrow => defcpak(ioff+1:(ioff+lonp+2))
phys_mpi%dmacrow => dmacpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%dmcorow => dmcopak(ioff+1:(ioff+lonp+2),:)
phys_mpi%dnacrow => dnacpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%dncorow => dncopak(ioff+1:(ioff+lonp+2),:)
phys_mpi%defxrow => defxpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%defnrow => defnpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%tnssrow => tnsspak(ioff+1:(ioff+lonp+2))
phys_mpi%tnmdrow => tnmdpak(ioff+1:(ioff+lonp+2))
phys_mpi%tniarow => tniapak(ioff+1:(ioff+lonp+2))
phys_mpi%tmssrow => tmsspak(ioff+1:(ioff+lonp+2))
phys_mpi%tmmdrow => tmmdpak(ioff+1:(ioff+lonp+2))
phys_mpi%tmocrow => tmocpak(ioff+1:(ioff+lonp+2))
phys_mpi%tmbcrow => tmbcpak(ioff+1:(ioff+lonp+2))
phys_mpi%tmsprow => tmsppak(ioff+1:(ioff+lonp+2))
phys_mpi%snssrow => snsspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%snmdrow => snmdpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%sniarow => sniapak(ioff+1:(ioff+lonp+2),:)
phys_mpi%smssrow => smsspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%smmdrow => smmdpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%smocrow => smocpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%smbcrow => smbcpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%smsprow => smsppak(ioff+1:(ioff+lonp+2),:)
phys_mpi%siwhrow => siwhpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%sewhrow => sewhpak(ioff+1:(ioff+lonp+2),:)
#endif
#endif
#if defined xtrals
phys_mpi%aggrow  => aggpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%autrow  => autpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%cndrow  => cndpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%deprow  => deppak (ioff+1:(ioff+lonp+2),:)
phys_mpi%evprow  => evppak (ioff+1:(ioff+lonp+2),:)
phys_mpi%frhrow  => frhpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%frkrow  => frkpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%frsrow  => frspak (ioff+1:(ioff+lonp+2),:)
phys_mpi%mltirow => mltipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%mltsrow => mltspak(ioff+1:(ioff+lonp+2),:)
phys_mpi%raclrow => raclpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rainrow => rainpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%sacirow => sacipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%saclrow => saclpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%snowrow => snowpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%subrow  => subpak (ioff+1:(ioff+lonp+2),:)
phys_mpi%sedirow => sedipak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rliqrow => rliqpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%ricerow => ricepak(ioff+1:(ioff+lonp+2),:)
phys_mpi%cliqrow => cliqpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%cicerow => cicepak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rlncrow => rlncpak(ioff+1:(ioff+lonp+2),:)

phys_mpi%rliqrol => rliqpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%ricerol => ricepal(ioff+1:(ioff+lonp+2),:)
phys_mpi%cliqrol => cliqpal(ioff+1:(ioff+lonp+2),:)
phys_mpi%cicerol => cicepal(ioff+1:(ioff+lonp+2),:)
phys_mpi%rlncrol => rlncpal(ioff+1:(ioff+lonp+2),:)

phys_mpi%vaggrow => vaggpak(ioff+1:(ioff+lonp+2))
phys_mpi%vautrow => vautpak(ioff+1:(ioff+lonp+2))
phys_mpi%vcndrow => vcndpak(ioff+1:(ioff+lonp+2))
phys_mpi%vdeprow => vdeppak(ioff+1:(ioff+lonp+2))
phys_mpi%vevprow => vevppak(ioff+1:(ioff+lonp+2))
phys_mpi%vfrhrow => vfrhpak(ioff+1:(ioff+lonp+2))
phys_mpi%vfrkrow => vfrkpak(ioff+1:(ioff+lonp+2))
phys_mpi%vfrsrow => vfrspak(ioff+1:(ioff+lonp+2))
phys_mpi%vmlirow => vmlipak(ioff+1:(ioff+lonp+2))
phys_mpi%vmlsrow => vmlspak(ioff+1:(ioff+lonp+2))
phys_mpi%vrclrow => vrclpak(ioff+1:(ioff+lonp+2))
phys_mpi%vscirow => vscipak(ioff+1:(ioff+lonp+2))
phys_mpi%vsclrow => vsclpak(ioff+1:(ioff+lonp+2))
phys_mpi%vsubrow => vsubpak(ioff+1:(ioff+lonp+2))
phys_mpi%vsedirow => vsedipak(ioff+1:(ioff+lonp+2))
phys_mpi%reliqrow => reliqpak(ioff+1:(ioff+lonp+2))
phys_mpi%reicerow => reicepak(ioff+1:(ioff+lonp+2))
phys_mpi%cldliqrow => cldliqpak(ioff+1:(ioff+lonp+2))
phys_mpi%cldicerow => cldicepak(ioff+1:(ioff+lonp+2))
phys_mpi%ctlncrow => ctlncpak(ioff+1:(ioff+lonp+2))
phys_mpi%cllncrow => cllncpak(ioff+1:(ioff+lonp+2))

phys_mpi%reliqrol => reliqpal(ioff+1:(ioff+lonp+2))
phys_mpi%reicerol => reicepal(ioff+1:(ioff+lonp+2))
phys_mpi%cldliqrol => cldliqpal(ioff+1:(ioff+lonp+2))
phys_mpi%cldicerol => cldicepal(ioff+1:(ioff+lonp+2))
phys_mpi%ctlncrol => ctlncpal(ioff+1:(ioff+lonp+2))
phys_mpi%cllncrol => cllncpal(ioff+1:(ioff+lonp+2))
#endif
#if defined (aodpth)
!
phys_mpi%exb1row => exb1pak(ioff+1:(ioff+lonp+2))
phys_mpi%exb2row => exb2pak(ioff+1:(ioff+lonp+2))
phys_mpi%exb3row => exb3pak(ioff+1:(ioff+lonp+2))
phys_mpi%exb4row => exb4pak(ioff+1:(ioff+lonp+2))
phys_mpi%exb5row => exb5pak(ioff+1:(ioff+lonp+2))
phys_mpi%exbtrow => exbtpak(ioff+1:(ioff+lonp+2))
phys_mpi%odb1row => odb1pak(ioff+1:(ioff+lonp+2))
phys_mpi%odb2row => odb2pak(ioff+1:(ioff+lonp+2))
phys_mpi%odb3row => odb3pak(ioff+1:(ioff+lonp+2))
phys_mpi%odb4row => odb4pak(ioff+1:(ioff+lonp+2))
phys_mpi%odb5row => odb5pak(ioff+1:(ioff+lonp+2))
phys_mpi%odbtrow => odbtpak(ioff+1:(ioff+lonp+2))
phys_mpi%odbvrow => odbvpak(ioff+1:(ioff+lonp+2))
phys_mpi%ofb1row => ofb1pak(ioff+1:(ioff+lonp+2))
phys_mpi%ofb2row => ofb2pak(ioff+1:(ioff+lonp+2))
phys_mpi%ofb3row => ofb3pak(ioff+1:(ioff+lonp+2))
phys_mpi%ofb4row => ofb4pak(ioff+1:(ioff+lonp+2))
phys_mpi%ofb5row => ofb5pak(ioff+1:(ioff+lonp+2))
phys_mpi%ofbtrow => ofbtpak(ioff+1:(ioff+lonp+2))
phys_mpi%abb1row => abb1pak(ioff+1:(ioff+lonp+2))
phys_mpi%abb2row => abb2pak(ioff+1:(ioff+lonp+2))
phys_mpi%abb3row => abb3pak(ioff+1:(ioff+lonp+2))
phys_mpi%abb4row => abb4pak(ioff+1:(ioff+lonp+2))
phys_mpi%abb5row => abb5pak(ioff+1:(ioff+lonp+2))
phys_mpi%abbtrow => abbtpak(ioff+1:(ioff+lonp+2))
!
phys_mpi%exb1rol => exb1pal(ioff+1:(ioff+lonp+2))
phys_mpi%exb2rol => exb2pal(ioff+1:(ioff+lonp+2))
phys_mpi%exb3rol => exb3pal(ioff+1:(ioff+lonp+2))
phys_mpi%exb4rol => exb4pal(ioff+1:(ioff+lonp+2))
phys_mpi%exb5rol => exb5pal(ioff+1:(ioff+lonp+2))
phys_mpi%exbtrol => exbtpal(ioff+1:(ioff+lonp+2))
phys_mpi%odb1rol => odb1pal(ioff+1:(ioff+lonp+2))
phys_mpi%odb2rol => odb2pal(ioff+1:(ioff+lonp+2))
phys_mpi%odb3rol => odb3pal(ioff+1:(ioff+lonp+2))
phys_mpi%odb4rol => odb4pal(ioff+1:(ioff+lonp+2))
phys_mpi%odb5rol => odb5pal(ioff+1:(ioff+lonp+2))
phys_mpi%odbtrol => odbtpal(ioff+1:(ioff+lonp+2))
phys_mpi%odbvrol => odbvpal(ioff+1:(ioff+lonp+2))
phys_mpi%ofb1rol => ofb1pal(ioff+1:(ioff+lonp+2))
phys_mpi%ofb2rol => ofb2pal(ioff+1:(ioff+lonp+2))
phys_mpi%ofb3rol => ofb3pal(ioff+1:(ioff+lonp+2))
phys_mpi%ofb4rol => ofb4pal(ioff+1:(ioff+lonp+2))
phys_mpi%ofb5rol => ofb5pal(ioff+1:(ioff+lonp+2))
phys_mpi%ofbtrol => ofbtpal(ioff+1:(ioff+lonp+2))
phys_mpi%abb1rol => abb1pal(ioff+1:(ioff+lonp+2))
phys_mpi%abb2rol => abb2pal(ioff+1:(ioff+lonp+2))
phys_mpi%abb3rol => abb3pal(ioff+1:(ioff+lonp+2))
phys_mpi%abb4rol => abb4pal(ioff+1:(ioff+lonp+2))
phys_mpi%abb5rol => abb5pal(ioff+1:(ioff+lonp+2))
phys_mpi%abbtrol => abbtpal(ioff+1:(ioff+lonp+2))
!
phys_mpi%exs1row => exs1pak(ioff+1:(ioff+lonp+2))
phys_mpi%exs2row => exs2pak(ioff+1:(ioff+lonp+2))
phys_mpi%exs3row => exs3pak(ioff+1:(ioff+lonp+2))
phys_mpi%exs4row => exs4pak(ioff+1:(ioff+lonp+2))
phys_mpi%exs5row => exs5pak(ioff+1:(ioff+lonp+2))
phys_mpi%exstrow => exstpak(ioff+1:(ioff+lonp+2))
phys_mpi%ods1row => ods1pak(ioff+1:(ioff+lonp+2))
phys_mpi%ods2row => ods2pak(ioff+1:(ioff+lonp+2))
phys_mpi%ods3row => ods3pak(ioff+1:(ioff+lonp+2))
phys_mpi%ods4row => ods4pak(ioff+1:(ioff+lonp+2))
phys_mpi%ods5row => ods5pak(ioff+1:(ioff+lonp+2))
phys_mpi%odstrow => odstpak(ioff+1:(ioff+lonp+2))
phys_mpi%odsvrow => odsvpak(ioff+1:(ioff+lonp+2))
phys_mpi%ofs1row => ofs1pak(ioff+1:(ioff+lonp+2))
phys_mpi%ofs2row => ofs2pak(ioff+1:(ioff+lonp+2))
phys_mpi%ofs3row => ofs3pak(ioff+1:(ioff+lonp+2))
phys_mpi%ofs4row => ofs4pak(ioff+1:(ioff+lonp+2))
phys_mpi%ofs5row => ofs5pak(ioff+1:(ioff+lonp+2))
phys_mpi%ofstrow => ofstpak(ioff+1:(ioff+lonp+2))
phys_mpi%abs1row => abs1pak(ioff+1:(ioff+lonp+2))
phys_mpi%abs2row => abs2pak(ioff+1:(ioff+lonp+2))
phys_mpi%abs3row => abs3pak(ioff+1:(ioff+lonp+2))
phys_mpi%abs4row => abs4pak(ioff+1:(ioff+lonp+2))
phys_mpi%abs5row => abs5pak(ioff+1:(ioff+lonp+2))
phys_mpi%abstrow => abstpak(ioff+1:(ioff+lonp+2))
!
phys_mpi%exs1rol => exs1pal(ioff+1:(ioff+lonp+2))
phys_mpi%exs2rol => exs2pal(ioff+1:(ioff+lonp+2))
phys_mpi%exs3rol => exs3pal(ioff+1:(ioff+lonp+2))
phys_mpi%exs4rol => exs4pal(ioff+1:(ioff+lonp+2))
phys_mpi%exs5rol => exs5pal(ioff+1:(ioff+lonp+2))
phys_mpi%exstrol => exstpal(ioff+1:(ioff+lonp+2))
phys_mpi%ods1rol => ods1pal(ioff+1:(ioff+lonp+2))
phys_mpi%ods2rol => ods2pal(ioff+1:(ioff+lonp+2))
phys_mpi%ods3rol => ods3pal(ioff+1:(ioff+lonp+2))
phys_mpi%ods4rol => ods4pal(ioff+1:(ioff+lonp+2))
phys_mpi%ods5rol => ods5pal(ioff+1:(ioff+lonp+2))
phys_mpi%odstrol => odstpal(ioff+1:(ioff+lonp+2))
phys_mpi%odsvrol => odsvpal(ioff+1:(ioff+lonp+2))
phys_mpi%ofs1rol => ofs1pal(ioff+1:(ioff+lonp+2))
phys_mpi%ofs2rol => ofs2pal(ioff+1:(ioff+lonp+2))
phys_mpi%ofs3rol => ofs3pal(ioff+1:(ioff+lonp+2))
phys_mpi%ofs4rol => ofs4pal(ioff+1:(ioff+lonp+2))
phys_mpi%ofs5rol => ofs5pal(ioff+1:(ioff+lonp+2))
phys_mpi%ofstrol => ofstpal(ioff+1:(ioff+lonp+2))
phys_mpi%abs1rol => abs1pal(ioff+1:(ioff+lonp+2))
phys_mpi%abs2rol => abs2pal(ioff+1:(ioff+lonp+2))
phys_mpi%abs3rol => abs3pal(ioff+1:(ioff+lonp+2))
phys_mpi%abs4rol => abs4pal(ioff+1:(ioff+lonp+2))
phys_mpi%abs5rol => abs5pal(ioff+1:(ioff+lonp+2))
phys_mpi%abstrol => abstpal(ioff+1:(ioff+lonp+2))
#endif
#if defined use_cosp
! cosp input
phys_mpi%rmixrow => rmixpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%smixrow => smixpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%rrefrow => rrefpak(ioff+1:(ioff+lonp+2),:)
phys_mpi%srefrow => srefpak(ioff+1:(ioff+lonp+2),:)


! cosp output

! isccp fields
         if (lalbisccp) &
         albisccp => o_albisccp(ioff+1:(ioff+lonp+2))

         if (ltauisccp) &
         tauisccp => o_tauisccp(ioff+1:(ioff+lonp+2))

         if (lpctisccp) &
         pctisccp => o_pctisccp(ioff+1:(ioff+lonp+2))

         if (lcltisccp) &
         cltisccp => o_cltisccp(ioff+1:(ioff+lonp+2))


         if (lmeantbisccp) &
         meantbisccp => o_meantbisccp(ioff+1:(ioff+lonp+2))

         if (lmeantbclrisccp) &
         meantbclrisccp => o_meantbclrisccp(ioff+1:(ioff+lonp+2))

         if (lisccp_sim) &
         sunl => o_sunl(ioff+1:(ioff+lonp+2))

! calipso fields

         if (lclhcalipso) then
            clhcalipso => o_clhcalipso(ioff+1:(ioff+lonp+2))
            cnt_clhcalipso => ocnt_clhcalipso(ioff+1:(ioff+lonp+2))
         end if

         if (lclmcalipso) then
            clmcalipso => o_clmcalipso(ioff+1:(ioff+lonp+2))
            cnt_clmcalipso => ocnt_clmcalipso(ioff+1:(ioff+lonp+2))
         end if

         if (lcllcalipso) then
            cllcalipso => o_cllcalipso(ioff+1:(ioff+lonp+2))
            cnt_cllcalipso => ocnt_cllcalipso(ioff+1:(ioff+lonp+2))
         end if

         if (lcltcalipso) then
            cltcalipso => o_cltcalipso(ioff+1:(ioff+lonp+2))
            cnt_cltcalipso => ocnt_cltcalipso(ioff+1:(ioff+lonp+2))
         end if

         if (lclhcalipsoliq) then
            clhcalipsoliq => o_clhcalipsoliq(ioff+1:(ioff+lonp+2))
            cnt_clhcalipsoliq => ocnt_clhcalipsoliq(ioff+1:(ioff+lonp+2))
         end if

         if (lclmcalipsoliq) then
            clmcalipsoliq => o_clmcalipsoliq(ioff+1:(ioff+lonp+2))
            cnt_clmcalipsoliq => ocnt_clmcalipsoliq(ioff+1:(ioff+lonp+2))
         end if

         if (lcllcalipsoliq) then
            cllcalipsoliq => o_cllcalipsoliq(ioff+1:(ioff+lonp+2))
            cnt_cllcalipsoliq => ocnt_cllcalipsoliq(ioff+1:(ioff+lonp+2))
         end if

         if (lcltcalipsoliq) then
            cltcalipsoliq => o_cltcalipsoliq(ioff+1:(ioff+lonp+2))
            cnt_cltcalipsoliq => ocnt_cltcalipsoliq(ioff+1:(ioff+lonp+2))
         end if

         if (lclhcalipsoice) then
            clhcalipsoice => o_clhcalipsoice(ioff+1:(ioff+lonp+2))
            cnt_clhcalipsoice => ocnt_clhcalipsoice(ioff+1:(ioff+lonp+2))
         end if

         if (lclmcalipsoice) then
            clmcalipsoice => o_clmcalipsoice(ioff+1:(ioff+lonp+2))
            cnt_clmcalipsoice => ocnt_clmcalipsoice(ioff+1:(ioff+lonp+2))
         end if

         if (lcllcalipsoice) then
            cllcalipsoice => o_cllcalipsoice(ioff+1:(ioff+lonp+2))
            cnt_cllcalipsoice => ocnt_cllcalipsoice(ioff+1:(ioff+lonp+2))
         end if

         if (lcltcalipsoice) then
            cltcalipsoice => o_cltcalipsoice(ioff+1:(ioff+lonp+2))
            cnt_cltcalipsoice => ocnt_cltcalipsoice(ioff+1:(ioff+lonp+2))
         end if

         if (lclhcalipsoun) then
            clhcalipsoun => o_clhcalipsoun(ioff+1:(ioff+lonp+2))
            cnt_clhcalipsoun => ocnt_clhcalipsoun(ioff+1:(ioff+lonp+2))
         end if

         if (lclmcalipsoun) then
            clmcalipsoun => o_clmcalipsoun(ioff+1:(ioff+lonp+2))
            cnt_clmcalipsoun => ocnt_clmcalipsoun(ioff+1:(ioff+lonp+2))
         end if

         if (lcllcalipsoun) then
            cllcalipsoun => o_cllcalipsoun(ioff+1:(ioff+lonp+2))
            cnt_cllcalipsoun => ocnt_cllcalipsoun(ioff+1:(ioff+lonp+2))
         end if

         if (lcltcalipsoun) then
            cltcalipsoun => o_cltcalipsoun(ioff+1:(ioff+lonp+2))
            cnt_cltcalipsoun => ocnt_cltcalipsoun(ioff+1:(ioff+lonp+2))
         end if

! cloudsat+calipso fields
         if (lcltlidarradar) then
            cltlidarradar => o_cltlidarradar(ioff+1:(ioff+lonp+2))
            cnt_cltlidarradar => ocnt_cltlidarradar(ioff+1:(ioff+lonp+2))
         end if
      end do


! several special fields > 1d

! isccp
      if (lclisccp) then
         do ip => 1, 7           ! nptop
            do it => 1, 7        ! ntaucld
               do i => il1, il2
                  clisccp => o_clisccp(ioff+1:(ioff+lonp+2),)

               end do
            end do
         end do
      end if

! parasol
      if (lparasolrefl) then
         do ip => 1, parasol_nrefl
            do i => il1, il2
               parasol_refl =>  o_parasol_refl(ioff+1:(ioff+lonp+2),ip)
               cnt_parasol_refl =>  ocnt_parasol_refl(ioff+1:(ioff+lonp+2),ip)
            end do
         end do
      end if

! 3d fields that might be interpolated to special levels or not
      if (use_vgrid) then       ! interpolate to specific heights
         do n => 1, nlr
            do i => il1, il2
               if (lclcalipso) then
                  clcalipso => o_clcalipso(ioff+1:(ioff+lonp+2),n)
                  cnt_clcalipso => ocnt_clcalipso(ioff+1:(ioff+lonp+2),n)
               end if

               if (lclcalipsoliq) then
                  clcalipsoliq => o_clcalipsoliq(ioff+1:(ioff+lonp+2),n)
                  cnt_clcalipsoliq => ocnt_clcalipsoliq(ioff+1:(ioff+lonp+2),n)
               end if

               if (lclcalipsoice) then
                  clcalipsoice => o_clcalipsoice(ioff+1:(ioff+lonp+2),n)
                  cnt_clcalipsoice => ocnt_clcalipsoice(ioff+1:(ioff+lonp+2),n)
               end if

               if (lclcalipsoun) then
                  clcalipsoun => o_clcalipsoun(ioff+1:(ioff+lonp+2),n)
                  cnt_clcalipsoun => ocnt_clcalipsoun(ioff+1:(ioff+lonp+2),n)
               end if

               if (lclcalipso2) then
                  clcalipso2 => o_clcalipso2(ioff+1:(ioff+lonp+2),n)
                  cnt_clcalipso2 => ocnt_clcalipso2(ioff+1:(ioff+lonp+2),n)
               end if

               if (lcfaddbze94 .or. lcfadlidarsr532) then
                  cosp_height_mask => o_cosp_height_mask(ioff+1:(ioff+lonp+2),n)
               end if
            end do
         end do
      else
         do n => 1, ilev
            do i => il1, il2
               if (lclcalipso) then
                   clcalipso =>  o_clcalipso(ioff+1:(ioff+lonp+2),n)
                   cnt_clcalipso => ocnt_clcalipso(ioff+1:(ioff+lonp+2),n)
               end if

               if (lclcalipso2) then
                   clcalipso2 => o_clcalipso2(ioff+1:(ioff+lonp+2),n)
                   cnt_clcalipso2 => ocnt_clcalipso2(ioff+1:(ioff+lonp+2),n)
               end if

               if (lcfaddbze94 .or. lcfadlidarsr532) then
                  cosp_height_mask => o_cosp_height_mask(ioff+1:(ioff+lonp+2),n)
               end if
            end do
         end do
      end if

         do n => 1, lidar_ntemp
            do i => il1, il2
               if (lclcalipsotmp) then
                  clcalipsotmp => o_clcalipsotmp(ioff+1:(ioff+lonp+2),n)
                  cnt_clcalipsotmp => ocnt_clcalipsotmp(ioff+1:(ioff+lonp+2),n)
               end if

               if (lclcalipsotmpliq) then
                  clcalipsotmpliq => o_clcalipsotmpliq(ioff+1:(ioff+lonp+2),n)
                  cnt_clcalipsotmpliq => &
                                     ocnt_clcalipsotmpliq(ioff+1:(ioff+lonp+2),n)
               end if

               if (lclcalipsotmpice) then
                  clcalipsotmpice => o_clcalipsotmpice(ioff+1:(ioff+lonp+2),n)
                  cnt_clcalipsotmpice => &
                                     ocnt_clcalipsotmpice(ioff+1:(ioff+lonp+2),n)
               end if

               if (lclcalipsotmpun) then
                  clcalipsotmpun => o_clcalipsotmpun(ioff+1:(ioff+lonp+2),n)
                  cnt_clcalipsotmpun => &
                                     ocnt_clcalipsotmpun(ioff+1:(ioff+lonp+2),n)
               end if
            end do ! i
         end do ! n
! cfads (2d histograms)

! calipso

      if (use_vgrid) then       ! interpolate to specific heights
         if (lcfadlidarsr532) then
            do isr => 1, sr_bins
               do n => 1, nlr
                  do i => il1, il2
                     cfad_lidarsr532 => &
                     o_cfad_lidarsr532(ioff+1:(ioff+lonp+2),n,isr)
                  end do
               end do
            end do
         end if
      else
         if (lcfadlidarsr532) then
            do isr => 1, sr_bins
               do n => 1, ilev
                  do i => il1, il2
                     cfad_lidarsr532 => &
                     o_cfad_lidarsr532(ioff+1:(ioff+lonp+2),n,isr)
                  end do
               end do
            end do
         end if
      end if

! cloudsat

      if (use_vgrid) then       ! interpolate to specific heights
         if (lcfaddbze94) then
            do ize => 1, dbze_bins
               do n => 1, nlr
                  do i => il1, il2
                     cfad_dbze94 => &
                     o_cfad_dbze94(ioff+1:(ioff+lonp+2),n,ize)
                  end do
               end do
            end do
         end if
      else
         if (lcfaddbze94) then
            do ize => 1, dbze_bins
               do n => 1, ilev
                  do i => il1, il2
                     cfad_dbze94 => &
                     o_cfad_dbze94(ioff+1:(ioff+lonp+2),n,ize)
                  end do
               end do
            end do
         end if
      end if
!
      if (lceres_sim) then
         do ip => 1, nceres
            do i => il1, il2
               ceres_cf => o_ceres_cf(ioff+1:(ioff+lonp+2),ip)
               ceres_cnt => o_ceres_cnt(ioff+1:(ioff+lonp+2),ip)
               ceres_ctp => o_ceres_ctp(ioff+1:(ioff+lonp+2),ip)
               ceres_tau => o_ceres_tau(ioff+1:(ioff+lonp+2),ip)
               ceres_lntau => o_ceres_lntau(ioff+1:(ioff+lonp+2),ip)
               ceres_lwp => o_ceres_lwp(ioff+1:(ioff+lonp+2),ip)
               ceres_iwp => o_ceres_iwp(ioff+1:(ioff+lonp+2),ip)
               ceres_cfl => o_ceres_cfl(ioff+1:(ioff+lonp+2),ip)
               ceres_cfi => o_ceres_cfi(ioff+1:(ioff+lonp+2),ip)
               ceres_cntl => o_ceres_cntl(ioff+1:(ioff+lonp+2),ip)
               ceres_cnti => o_ceres_cnti(ioff+1:(ioff+lonp+2),ip)
               ceres_rel => o_ceres_rel(ioff+1:(ioff+lonp+2),ip)
               ceres_cdnc => o_ceres_cdnc(ioff+1:(ioff+lonp+2),ip)
               ceres_clm => o_ceres_clm(ioff+1:(ioff+lonp+2),ip)
               ceres_cntlm => o_ceres_cntlm(ioff+1:(ioff+lonp+2),ip)
            end do ! i
         end do ! ip
      end if
      if (lceres_sim .and. lswath) then
         do ip => 1, nceres
            do i => il1, il2
               s_ceres_cf => os_ceres_cf(ioff+1:(ioff+lonp+2),ip)
               s_ceres_cnt => os_ceres_cnt(ioff+1:(ioff+lonp+2),ip)
               s_ceres_ctp => os_ceres_ctp(ioff+1:(ioff+lonp+2),ip)
               s_ceres_tau => os_ceres_tau(ioff+1:(ioff+lonp+2),ip)
               s_ceres_lntau => os_ceres_lntau(ioff+1:(ioff+lonp+2),ip)
               s_ceres_lwp => os_ceres_lwp(ioff+1:(ioff+lonp+2),ip)
               s_ceres_iwp => os_ceres_iwp(ioff+1:(ioff+lonp+2),ip)
               s_ceres_cfl => os_ceres_cfl(ioff+1:(ioff+lonp+2),ip)
               s_ceres_cfi => os_ceres_cfi(ioff+1:(ioff+lonp+2),ip)
               s_ceres_cntl => os_ceres_cntl(ioff+1:(ioff+lonp+2),ip)
               s_ceres_cnti => os_ceres_cnti(ioff+1:(ioff+lonp+2),ip)
               s_ceres_rel => os_ceres_rel(ioff+1:(ioff+lonp+2),ip)
               s_ceres_cdnc => os_ceres_cdnc(ioff+1:(ioff+lonp+2),ip)
               s_ceres_clm => os_ceres_clm(ioff+1:(ioff+lonp+2),ip)
               s_ceres_cntlm => os_ceres_cntlm(ioff+1:(ioff+lonp+2),ip)
            end do ! i
         end do ! ip
      end if

! misr
      if (lclmisr) then
         do i => il1, il2
            misr_cldarea => o_misr_cldarea(ioff+1:(ioff+lonp+2))
            misr_mean_ztop => o_misr_mean_ztop(ioff+1:(ioff+lonp+2))
         end do ! i

         do ip => 1,misr_n_cth
            do i => il1, il2
               dist_model_layertops => &
                                o_dist_model_layertops(ioff+1:(ioff+lonp+2),ip)
            end do ! i
         end do ! ip

         ibox => 1
         do ip => 1,misr_n_cth
            do it => 1, 7
               do i => il1, il2
                  fq_misr_tau_v_cth => &
                                o_fq_misr_tau_v_cth(ioff+1:(ioff+lonp+2),ibox)
               end do ! i
               ibox => ibox + 1
            end do ! it
         end do ! ip
      end if ! lclmisr

! modis
      if (lcltmodis) then
         do i => il1, il2
            modis_cloud_fraction_total_mean => &
                          o_modis_cloud_fraction_total_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (lclwmodis) then
         do i => il1, il2
            modis_cloud_fraction_water_mean => &
                         o_modis_cloud_fraction_water_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (lclimodis) then
         do i => il1, il2
            modis_cloud_fraction_ice_mean => &
                           o_modis_cloud_fraction_ice_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (lclhmodis) then
         do i => il1, il2
            modis_cloud_fraction_high_mean => &
                           o_modis_cloud_fraction_high_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (lclmmodis) then
         do i => il1, il2
            modis_cloud_fraction_mid_mean => &
                           o_modis_cloud_fraction_mid_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (lcllmodis) then
         do i => il1, il2
            modis_cloud_fraction_low_mean => &
                           o_modis_cloud_fraction_low_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (ltautmodis) then
         do i => il1, il2
            modis_optical_thickness_total_mean => &
                       o_modis_optical_thickness_total_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (ltauwmodis) then
         do i => il1, il2
            modis_optical_thickness_water_mean => &
                       o_modis_optical_thickness_water_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (ltauimodis) then
         do i => il1, il2
            modis_optical_thickness_ice_mean => &
                         o_modis_optical_thickness_ice_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (ltautlogmodis) then
         do i => il1, il2
            modis_optical_thickness_total_logmean => &
                   o_modis_optical_thickness_total_logmean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (ltauwlogmodis) then
         do i => il1, il2
            modis_optical_thickness_water_logmean => &
                   o_modis_optical_thickness_water_logmean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (ltauilogmodis) then
         do i => il1, il2
            modis_optical_thickness_ice_logmean => &
                     o_modis_optical_thickness_ice_logmean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (lreffclwmodis) then
         do i => il1, il2
            modis_cloud_particle_size_water_mean => &
                     o_modis_cloud_particle_size_water_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (lreffclimodis) then
         do i => il1, il2
            modis_cloud_particle_size_ice_mean => &
                      o_modis_cloud_particle_size_ice_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (lpctmodis) then
         do i => il1, il2
            modis_cloud_top_pressure_total_mean => &
                      o_modis_cloud_top_pressure_total_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (llwpmodis) then
         do i => il1, il2
            modis_liquid_water_path_mean => &
                             o_modis_liquid_water_path_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (liwpmodis) then
         do i => il1, il2
            modis_ice_water_path_mean => &
                              o_modis_ice_water_path_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if

      if (lclmodis) then
         ibox => 1
         do ip => 1, a_nummodispressurebins
            do it => 1, a_nummodistaubins+1
               do i => il1, il2
          modis_optical_thickness_vs_cloud_top_pressure => &
      o_modis_optical_thickness_vs_cloud_top_pressure(ioff+1:(ioff+lonp+2),ibox)
                end do ! i
                ibox => ibox + 1
             end do ! it
          end do ! ip
      end if

      if (lcrimodis) then
         ibox => 1
         do ip => 1, a_nummodisrefficebins
            do it => 1, a_nummodistaubins+1
               do i => il1, il2
                  modis_optical_thickness_vs_reffice => &
                  o_modis_optical_thickness_vs_reffice(ioff+1:(ioff+lonp+2),ibox)
                end do ! i
                ibox => ibox + 1
             end do ! it
          end do ! ip
      end if

      if (lcrlmodis) then
         ibox => 1
         do ip => 1, a_nummodisreffliqbins
            do it => 1, a_nummodistaubins+1
               do i => il1, il2
                  modis_optical_thickness_vs_reffliq => &
                  o_modis_optical_thickness_vs_reffliq(ioff+1:(ioff+lonp+2),ibox)
                end do ! i
                ibox => ibox + 1
             end do ! it
          end do ! ip
      end if

      if (llcdncmodis) then
         do i => il1, il2
            modis_liq_cdnc_mean => &
                              o_modis_liq_cdnc_mean(ioff+1:(ioff+lonp+2))
            modis_liq_cdnc_gcm_mean => &
                              o_modis_liq_cdnc_gcm_mean(ioff+1:(ioff+lonp+2))
            modis_cloud_fraction_warm_mean => &
                   o_modis_cloud_fraction_warm_mean(ioff+1:(ioff+lonp+2))
         end do ! i
      end if
#endif
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=>ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=>ma_1
!! \f}
