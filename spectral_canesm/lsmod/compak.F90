#include "cppdef_config.h"
!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

!     * Jul 05/2022 - E. Chan     - Add variables for CLASSIC
!     * mar 16/2019 - j. cole     - add  3-hour 2d fields (cf3hr,e3hr)
!     * nov 29/2018 - j. cole     - add/adjust tendencies
!     * nov 02/2018 - j. cole     - add radiative flux profiles
!     * nov 20/2018 - m.lazare.   - ensure eco2pak and eco2pal are defined for all cases.
!     * nov 03/2018 - m.lazare.   - added gsno and fnla.
!     *                           - added 3hr save fields.
!     * oct 01/2018 - s.kharin.   - add xtvipas for sampled burdens.
!     * aug 23/2018 - vivek arora - remove pfhc and pexf
!     * aug 21/2018 - m.lazare.     remove {alsw,allw}.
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
!     * apr 19/2018 - m.lazare.    - add eco2 arrays (current and target).
!     * feb 06/2018 - m.lazare.    - add {ftox,ftoy} and {tdox,tdoy}.
!     * nov 01/2017 - j. cole.     - add arrays to support cmip6 stratospheric
!     *                              aerosols.
!     * aug 10/2017 - m.lazare.    - add fnpat.
!     *                            - flak->{flkr,flku}.
!     *                            - licn->gicn.
!     *                            - add lakes arrays.
!     *                            - wsnopat dimension changed from
!     *                              to im to support use over
!     *                              sea/lake ice.
!     *                            - add local rflndpak to pass to
!     *                              coupler init for non-ocean fraction.
!     * aug 07/2017 - m.lazare.    initial git verison.
!     * mar 26/2015 - m.lazare.    final version for gcm18:
!     *                            - unused {cstpal,cltpal} removed.
!     *                            - add (for nemo/cice support):
!     *                              obegpal,obwgpal,begopal,bwgopal,
!     *                              begipal,hflipal,
!     *                              hseapal,rainspal,snowspal.
!     *                            - remove: ftilpak.
!     *                            - add (for harmonization of field
!     *                              capacity and wilting point between
!     *                              ctem and class): thlwpat.
!     *                            - add (for soil colour index look-up
!     *                              for land surface albedo):
!     *                              algdvpat,algdnpat,
!     *                              algwvpat,algwnpat,socipat.
!     *                            - add (for fractional land/water/ice):
!     *                              salbpat,csalpat,emispak,emispat,
!     *                              wrkapal,wrkbpal,snopako.
!     *                            - add (for pla):
!     *                              psvvpak,pdevpak,pdivpak,prevpak,
!     *                              privpak.
!     * feb 04/2014 - m.lazare.    interim version for gcm18:
!     *                            - ntld used instead of im for land-only
!     *                              mosaic fields.
!     *                            - flakpak,flndpak,gtpat,licnpak added.
!     *                            - {thlqpak,thicpak} removed.
!     * nov 19/2013 - m.lazare.    cosmetic: remove {gflx,ga,hbl,ilmo,pet,ue,
!     *                                      wtab,rofs,rofb) "PAT" arrays.
!     * jul 10/2013 - m.lazare/    previous version compak11 for gcm17:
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
!     * nb: the following are intermediate revisions to frozen gcm16 code
!     *     (upwardly compatible) to support the new class version in development:
!     * oct 19/2011 - m.lazare.    - add thr,thm,bi,psis,grks,thra,hcps,tcs,thfc,
!     *                              psiw,algd,algw,zbtw,isnd,igdr.
!     * oct 07/2011 - m.lazare.    - add gflx,ga,hbl,pet,ilmo,rofb,rofs,ue,wtab.
!     * jul 13/2011 - e.chan.      - for selected variables, add new packed tile
!     *                              versions (pat) or convert from pak to pat.
!     *                            - add tpnd, zpnd, tav, qav, wsno, tsfs.
!     * may 07/2012 - m.lazare/    previous version compak10 for gcm16:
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
!     * may 02/2010 - m.lazare/    previous version compak9i for gcm15i:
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
!     * feb 20/2009 - m.lazare.    previous version compak9h for gcm15h:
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
!     * apr 21/2008 - l.solheim/   previous version compak9g for gcm15g:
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
!     * jan 11/2006 - j.cole/      previous version compak9f for gcm15f:
!     *               m.lazare.    - add isccp simulator fields from jason.
!     * nov 26/2006 - m.lazare.    - two extra new fields ("DMC" and "SMC")
!     *                              under control of "%IF DEF,XTRACONV".
!=========================================================================
module compak

  use psizes_19
  use compar,    only : nrmfld, isaintt, kextt, isdust, isdiag, isdnum, kintt, isaintt
  use chem_params_mod, only: levssad,nlvarc,nchdg, nlso4,nsfcem,nvdep,nwflx

  implicit none

!     * general physics arrays.
!
  real, dimension(ip0j), target :: phiepak  ! unused

    real, target :: almcpak(ip0j,ilev)
    real, target :: almxpak(ip0j,ilev)
    real, target :: cicpak (ip0j,ilev)
    real, target :: clcvpak(ip0j,ilev)
    real, target :: cldpak (ip0j,ilev)
    real, target :: clwpak (ip0j,ilev)
    real, target :: csalpal(ip0j,nbs)
    real, target :: csalpat(ip0j,im,nbs)
    real, target :: cvarpak(ip0j,ilev)
    real, target :: cvmcpak(ip0j,ilev)
    real, target :: cvsgpak(ip0j,ilev)
    real, target :: h2o2pak(ip0j,levox)
    real, target :: h2o2pal(ip0j,levox)
    real, target :: hno3pak(ip0j,levox)
    real, target :: hno3pal(ip0j,levox)
    real, target :: hrlpak (ip0j,ilev)
    real, target :: hrspak (ip0j,ilev)
    real, target :: hrlcpak(ip0j,ilev)
    real, target :: hrscpak(ip0j,ilev)
    real, target :: nh3pak (ip0j,levox)
    real, target :: nh3pal (ip0j,levox)
    real, target :: nh4pak (ip0j,levox)
    real, target :: nh4pal (ip0j,levox)
    real, target :: no3pak (ip0j,levox)
    real, target :: no3pal (ip0j,levox)
    real, target :: o3pak  (ip0j,levox)
    real, target :: o3pal  (ip0j,levox)
    real, target :: o3cpak (ip0j,levozc)
    real, target :: o3cpal (ip0j,levozc)
    real, target :: ohpak  (ip0j,levox)
    real, target :: ohpal  (ip0j,levox)
    real, target :: ometpak(ip0j,ilev)
    real, target :: ozpak  (ip0j,levoz)
    real, target :: ozpal  (ip0j,levoz)
    real, target :: qwf0pal(ip0j,ilev)
    real, target :: qwfmpal(ip0j,ilev)
    real, target :: rhpak  (ip0j,ilev)
    real, target :: salbpal(ip0j,nbs)
    real, target :: salbpat(ip0j,im,nbs)
    real, target :: scdnpak(ip0j,ilev)
    real, target :: sclfpak(ip0j,ilev)
    real, target :: slwcpak(ip0j,ilev)
    real, target :: tacnpak(ip0j,ilev)
    real, target :: tbndpak(ip0j,ilev)
    real, target :: tbndpal(ip0j,ilev)
    real, target :: ea55pak(ip0j,ilev)
    real, target :: ea55pal(ip0j,ilev)
    real, target :: wrkapal(ip0j,nbs)
    real, target :: wrkbpal(ip0j,nbs)
    real, target :: zdetpak(ip0j,ilev)
    real, target :: sfrcpal(ip0j,ilev,ntrac)
    real, target :: altipak (ip0j,ilev)
    real, target :: ftoxpak(ip0j,ilev), ftoypak(ip0j,ilev)
    real, target :: tdoxpak(ip0j,ilev), tdoypak(ip0j,ilev)
    real, target :: ftnepak(ip0j,ilev), ftnwpak(ip0j,ilev)
    real, target :: ftnypak(ip0j,ilev)
    real, target :: tdnxpak(ip0j,ilev), tdnypak(ip0j,ilev)
    real, target :: rhogpak(ip0j,ilev)

    real, target :: dlatpak  (ip0j) ! latitude in degrees
    real, target :: latupak  (ip0j)
    real, target :: latdpak  (ip0j)
    real, target :: lonupak  (ip0j)
    real, target :: londpak  (ip0j)
!
    real, target :: alphpak(ip0j)
    real, target :: begipal(ip0j)
    real, target :: begkpal(ip0j)
    real, target :: beglpal(ip0j)
    real, target :: begopal(ip0j)
    real, target :: begpal (ip0j)
    real, target :: bwgipal(ip0j)
    real, target :: bwgkpal(ip0j)
    real, target :: bwglpal(ip0j)
    real, target :: bwgopal(ip0j)
    real, target :: bwgpal (ip0j)
    real, target :: cbmfpal(ip0j)
    real, target :: chfxpak(ip0j)
    real, target :: cictpak(ip0j)
    real, target :: clbpal (ip0j)
    real, target :: clbpat (ip0j,im)
    real, target :: cldtpak(ip0j)
    real, target :: cldopak(ip0j)
    real, target :: cldopal(ip0j)
    real, target :: cldapak(ip0j)
    real, target :: cldapal(ip0j)
    real, target :: clwtpak(ip0j)
    real, target :: cqfxpak(ip0j)
    real, target :: csbpal (ip0j)
    real, target :: csbpat (ip0j,im)
    real, target :: csdpal (ip0j)
    real, target :: csdpat (ip0j,im)
    real, target :: csfpal (ip0j)
    real, target :: csfpat (ip0j,im)
    real, target :: cszpal (ip0j)
    real, target :: deltpak(ip0j)
    real, target :: dlonpak(ip0j)
    real, target :: dmsopak(ip0j)
    real, target :: dmsopal(ip0j)
    real, target :: eco2pak(ip0j)
    real, target :: eco2pal(ip0j)
    real, target :: edmspak(ip0j)
    real, target :: edmspal(ip0j)
    real, target :: emispak(ip0j)
    real, target :: emispat(ip0j,im)
    real, target :: envpak (ip0j)
    real, target :: fdlpak (ip0j)
    real, target :: fdlpat (ip0j,im)
    real, target :: fdlcpak(ip0j)
    real, target :: fdlcpat(ip0j,im)
    real, target :: flampak(ip0j)
    real, target :: flampal(ip0j)
    real, target :: flanpak(ip0j)
    real, target :: flanpal(ip0j)
    real, target :: flgcpak(ip0j)
    real, target :: flgpak (ip0j)
    real, target :: flgpat (ip0j,im)
    real, target :: flkrpak(ip0j)
    real, target :: flkupak(ip0j)
    real, target :: flndpak(ip0j)
    real, target :: fsampak(ip0j)
    real, target :: fsampal(ip0j)
    real, target :: fsanpak(ip0j)
    real, target :: fsanpal(ip0j)
    real, target :: fsdcpak(ip0j)
    real, target :: fsdpak (ip0j)
    real, target :: fsdpal (ip0j)
    real, target :: fsdpat (ip0j,im)
    real, target :: fsfpal (ip0j)
    real, target :: fsfpat (ip0j,im)
    real, target :: fsgcpak(ip0j)
    real, target :: fsgpak (ip0j)
    real, target :: fsgipal(ip0j)
    real, target :: fsgopal(ip0j)
    real, target :: fsgpat (ip0j,im)
    real, target :: fsipal (ip0j)
    real, target :: fsipat (ip0j,im)
    real, target :: fslopak(ip0j)
    real, target :: fslopal(ip0j)
    real, target :: fsopak (ip0j)
    real, target :: fsrcpak(ip0j)
    real, target :: fsrpak (ip0j)
    real, target :: fsscpak(ip0j)
    real, target :: fsspak (ip0j)
    real, target :: fsvpak (ip0j)
    real, target :: fsvpal (ip0j)
    real, target :: fsvpat (ip0j,im)
    real, target :: fsdbpal (ip0j,nbs)
    real, target :: fsdbpat (ip0j,im,nbs)
    real, target :: fsfbpal (ip0j,nbs)
    real, target :: fsfbpat (ip0j,im,nbs)
    real, target :: csdbpal (ip0j,nbs)
    real, target :: csdbpat (ip0j,im,nbs)
    real, target :: csfbpal (ip0j,nbs)
    real, target :: csfbpat (ip0j,im,nbs)
    real, target :: fssbpal (ip0j,nbs)
    real, target :: fssbpat (ip0j,im,nbs)
    real, target :: fsscbpal(ip0j,nbs)
    real, target :: fsscbpat(ip0j,im,nbs)
    real, target :: gampak (ip0j)
    real, target :: gicnpak(ip0j)
    real, target :: gtapak (ip0j)
    real, target :: gtpak  (ip0j)
    real, target :: gtpat  (ip0j,im)
    real, target :: gtpax  (ip0j,im)
    real, target :: hflpak (ip0j)
    real, target :: hfspak (ip0j)
    real, target :: hseapal(ip0j)
    real, target :: ilslpak(ip0j)
    real, target :: jlpak  (ip0j)
    real, target :: ofsgpal(ip0j)
    real, target :: olrpak (ip0j)
    real, target :: olrcpak(ip0j)
    real, target :: parpal (ip0j)
    real, target :: parpat (ip0j,im)
    real, target :: pblhpak(ip0j)
    real, target :: pbltpak(ip0j)
    real, target :: pchfpak(ip0j)
    real, target :: pcpcpak(ip0j)
    real, target :: pcppak (ip0j)
    real, target :: pcpspak(ip0j)
    real, target :: phispak(ip0j)
    real, target :: plhfpak(ip0j)
    real, target :: pmslpal(ip0j)
    real, target :: psapak (ip0j)
    real, target :: pshfpak(ip0j)
    real, target :: psipak (ip0j)
    real, target :: pwatpak(ip0j)
    real, target :: pwatpam(ip0j)
    real, target :: qfspak (ip0j)
    real, target :: qfslpal(ip0j)
    real, target :: qfsopal(ip0j)
    real, target :: qfxpak (ip0j)
    real, target :: qtpfpam(ip0j)
    real, target :: qtphpam(ip0j)
    real, target :: qtptpam(ip0j)
    real*8, target :: radjpak(ip0j)
    real, target :: rainspal(ip0j)
    real, target :: sicnpak(ip0j)
    real, target :: sicpak (ip0j)
    real, target :: sigxpak(ip0j)
    real, target :: slimpal(ip0j)
    real, target :: slimplw(ip0j),slimpsh(ip0j),slimplh(ip0j)
    real, target :: snopak (ip0j)
    real, target :: snopat (ip0j,im)
    real, target :: snowspal(ip0j)
    real, target :: sqpak  (ip0j)
    real, target :: srhpak (ip0j)
    real, target :: srhnpak(ip0j)
    real, target :: srhxpak(ip0j)
    real, target :: stmnpak(ip0j)
    real, target :: stmxpak(ip0j)
    real, target :: stpak  (ip0j)
    real, target :: supak  (ip0j)
    real, target :: svpak  (ip0j)
    real, target :: swapak (ip0j)
    real, target :: swapal (ip0j)
    real, target :: swxpak (ip0j)
    real, target :: swxupak(ip0j)
    real, target :: swxvpak(ip0j)
    real, target :: tcvpak (ip0j)
    real, target :: tfxpak (ip0j)
    real, target :: ufspak (ip0j)
    real, target :: ufspal (ip0j)
    real, target :: ufsipal(ip0j)
    real, target :: ufsopal(ip0j)
    real, target :: vfspak (ip0j)
    real, target :: vfspal (ip0j)
    real, target :: vfsipal(ip0j)
    real, target :: vfsopal(ip0j)
    real*8, target :: wjpak  (ip0j)
    real, target :: rkmpak (ip0j,ilev)  ! momentum eddy diffusivities
    real, target :: rkhpak (ip0j,ilev)  ! temperature eddy diffusivities
    real, target :: rkqpak (ip0j,ilev)  ! water vapour eddy diffusivities

! * tke additional fields.
    real, target :: tkempak(ip0j,ilev)
    real, target :: xlmpak (ip0j,ilev)
    real, target :: svarpak(ip0j,ilev)
    real, target :: xlmpat (ip0j,im,ilev)
!
!     * 3-hour save fields.
!
    real, target :: cldt3hpak(ip0j)
    real, target :: hfl3hpak (ip0j)
    real, target :: hfs3hpak (ip0j)
    real, target :: rof3hpal (ip0j)
    real, target :: wgl3hpak (ip0j)
    real, target :: wgf3hpak (ip0j)
    real, target :: pcp3hpak (ip0j)
    real, target :: pcpc3hpak(ip0j)
    real, target :: pcps3hpak(ip0j)
    real, target :: pcpl3hpak(ip0j)
    real, target :: pcpn3hpak(ip0j)
    real, target :: fdl3hpak (ip0j)
    real, target :: fdlc3hpak(ip0j)
    real, target :: flg3hpak (ip0j)
    real, target :: fss3hpak (ip0j)
    real, target :: fssc3hpak(ip0j)
    real, target :: fsd3hpak (ip0j)
    real, target :: fsg3hpak (ip0j)
    real, target :: fsgc3hpak(ip0j)
    real, target :: sq3hpak  (ip0j)
    real, target :: st3hpak  (ip0j)
    real, target :: su3hpak  (ip0j)
    real, target :: sv3hpak  (ip0j)

    real, target :: olr3hpak  (ip0j) ! all-sky outgoing thermal toa
    real, target :: fsr3hpak  (ip0j) ! all-sky outgoing solar toa
    real, target :: olrc3hpak (ip0j) ! clear-sky outgoing thermal toa
    real, target :: fsrc3hpak (ip0j) ! clear-sky outgoing solar toa
    real, target :: fso3hpak  (ip0j) ! incident solar at toa
    real, target :: pwat3hpak (ip0j) ! precipitable water
    real, target :: clwt3hpak (ip0j) ! vertically integrated non-precipitating liquid water
    real, target :: cict3hpak (ip0j) ! vertically integrated non-precipitating ice water
    real, target :: pmsl3hpak (ip0j) ! sea-level pressure

!
!     * instantaneous variables for sampling
!

    real, target :: swpal(ip0j)       ! wind speed
    real, target :: srhpal(ip0j)      ! near-surface relative humidity
    real, target :: pcppal(ip0j)      ! total precip
    real, target :: pcpnpal(ip0j)     ! snow precip
    real, target :: pcpcpal(ip0j)     ! convective precip
    real, target :: qfsipal(ip0j)     ! evaporation including sublimation and transpiration
    real, target :: qfnpal(ip0j)      ! surface snow and ice sublimation flux
    real, target :: qfvfpal(ip0j)     !
    real, target :: ufsinstpal(ip0j)  ! surface downward eastward wind stress
    real, target :: vfsinstpal(ip0j)  ! surface downward northward wind stress
    real, target :: hflipal(ip0j)     ! surface upward latent heat flux
    real, target :: hfsipal(ip0j)     ! surface upward sensible heat flux
    real, target :: fdlpal(ip0j)      ! surface downwelling longwave radiation
    real, target :: flgpal(ip0j)      ! net longwave radiation (subtract from fdl to get upward flux)
    real, target :: fsspal(ip0j)      ! surface downwelling shortwave radiation
    real, target :: fsgpal(ip0j)      ! net shortwave radiation (subtract from fss to get upward flux)
    real, target :: fsscpal(ip0j)     ! surface downwelling clear-sky shortwave radiation
    real, target :: fsgcpal(ip0j)     ! surface upwelling clear-sky shortwave radiation (subtract from fssc to get upward flux)
    real, target :: fdlcpal (ip0j)    ! surface downwelling clear-sky longwave radiation
    real, target :: fsopal  (ip0j)    ! toa incident shortwave radiation
    real, target :: fsrpal  (ip0j)    ! top-of-atmosphere outgoing shortwave radiation
    real, target :: olrpal  (ip0j)    ! toa outgoing longwave radiation
    real, target :: olrcpal (ip0j)    ! toa outgoing clear-sky longwave radiation
    real, target :: fsrcpal (ip0j)    ! toa outgoing clear-sky shortwave radiation
    real, target :: pwatipal(ip0j)    ! water vapor path
    real, target :: cldtpal (ip0j)    ! total cloud cover percentage
    real, target :: clwtpal (ip0j)    ! condensed water path (liquid)
    real, target :: cictpal(ip0j)     ! condensed water path (ice)
    real, target :: baltpal(ip0j)     ! net downward radiative flux at top of model
    real, target :: pmslipal(ip0j)    ! sea level pressure
    real, target :: cdcbpal(ip0j)     ! fraction of time convection occurs in cell
    real, target :: cscbpal(ip0j)     ! fraction of time shallow convection occurs
    real, target :: gtpal(ip0j)       ! surface temperature

    real, target :: tcdpal(ip0j)     ! pressure at top of convection
    real, target :: bcdpal(ip0j)     ! pressure at bottom of convection
    real, target :: pspal(ip0j)      ! surface pressure

    real, target :: stpal(ip0j)       ! near surface temperature
    real, target :: supal(ip0j)       ! near surface east wind
    real, target :: svpal(ip0j)       ! near surface north wind

! instantaneous 3d fields
    real, target :: dmcpal(ip0j,ilev) ! net convective mass flux
    real, target :: tapal(ip0j,ilev)  ! temperature (from physics)
    real, target :: uapal(ip0j,ilev)  ! eastward wind (from physics)
    real, target :: vapal(ip0j,ilev)  ! northward wind (from physics)
    real, target :: qapal(ip0j,ilev)  ! specific humidity (from physics)
    real, target :: rhpal(ip0j,ilev)  ! relative humidity (from physics)
    real, target :: zgpal(ip0j,ilev)  ! geopotential height (from physics)
    real, target :: rkhpal(ip0j,ilev)  ! eddy coefficient for temperature
    real, target :: rkmpal(ip0j,ilev)  ! eddy coefficient for momentum
    real, target :: rkqpal(ip0j,ilev)  ! water vapour eddy diffusivities

    real, target :: ttppal(ip0j,ilev)  ! temperature tendency from model physics
    real, target :: ttpppal(ip0j,ilev)  !
    real, target :: ttpvpal(ip0j,ilev)  !
    real, target :: ttplpal(ip0j,ilev)  ! temperature tendency from lw heating
    real, target :: ttpspal(ip0j,ilev)  ! clear-sky temperature tendency from sw heating
    real, target :: ttlcpal(ip0j,ilev)  ! clear-sky temperature tendency from lw heating
    real, target :: ttscpal(ip0j,ilev)  ! temperature tendency from sw heating
    real, target :: ttpcpal(ip0j,ilev)  ! temperature tendency from convection
    real, target :: ttpmpal(ip0j,ilev)  ! temperature tendency from convection

    real, target :: qtpcpal(ip0j,ilev)  ! specific humidity tendency from convection
    real, target :: qtpmpal(ip0j,ilev)  ! specific humidity tendency from convection
    real, target :: qtpppal(ip0j,ilev)  !
    real, target :: qtpvpal(ip0j,ilev)  !
    real, target :: qtppal(ip0j,ilev)  ! specific humidity tendency from model physics

!
!     * others.
!
    real, target :: fcoopak(ip0j)
    integer, target :: iseedpak(ip0j,4)
    real, target :: rflndpak(ip0j)
    real, target :: randompak(ip0j)
!
!     * lakes.
!
    real, target :: blakpak(ip0j)
    real, target :: hlakpak(ip0j)
    real, target :: ldmxpak(ip0j)
    real, target :: llakpak(ip0j)
    real, target :: lrimpak(ip0j)
    real, target :: lrinpak(ip0j)
    real, target :: luimpak(ip0j)
    real, target :: luinpak(ip0j)
    real, target :: lzicpak(ip0j)
    real, target :: delupak(ip0j)
    real, target :: dtmppak(ip0j)
    real, target :: expwpak(ip0j)
    real, target :: gredpak(ip0j)
    real, target :: nlklpak(ip0j)
    real, target :: rhompak(ip0j)
    real, target :: t0lkpak(ip0j)
    real, target :: tkelpak(ip0j)
    real, target :: tlakpak(ip0j,nlklm)
!
    real, target :: flglpak(ip0j)
    real, target :: fnlpak (ip0j)
    real, target :: fsglpak(ip0j)
    real, target :: hfclpak(ip0j)
    real, target :: hfllpak(ip0j)
    real, target :: hfslpak(ip0j)
    real, target :: hmflpak(ip0j)
    real, target :: pilpak (ip0j)
    real, target :: qflpak (ip0j)
    real, target :: lshppak(ip0j)
    real, target :: ltavpak(ip0j)
    real, target :: lticpak(ip0j)
    real, target :: ltmxpak(ip0j)
    real, target :: ltsnpak(ip0j)
    real, target :: ltwbpak(ip0j)
    real, target :: lzsnpak(ip0j)
!
!     * emissions.
!
    real, target :: eostpak(ip0j)
    real, target :: eostpal(ip0j)
!
    real, target :: escvpak(ip0j)
    real, target :: ehcvpak(ip0j)
    real, target :: esevpak(ip0j)
    real, target :: ehevpak(ip0j)
!
    real, target :: fbbcpak(ip0j,levwf)
    real, target :: fbbcpal(ip0j,levwf)
    real, target :: fairpak(ip0j,levair)
    real, target :: fairpal(ip0j,levair)
    real, target ::  sairpak(ip0j)
    real, target ::  ssfcpak(ip0j)
    real, target ::  sbiopak(ip0j)
    real, target ::  sshipak(ip0j)
    real, target ::  sstkpak(ip0j)
    real, target ::  sfirpak(ip0j)
    real, target ::  sairpal(ip0j)
    real, target ::  ssfcpal(ip0j)
    real, target ::  sbiopal(ip0j)
    real, target ::  sshipal(ip0j)
    real, target ::  sstkpal(ip0j)
    real, target ::  sfirpal(ip0j)
    real, target ::  oairpak(ip0j)
    real, target ::  osfcpak(ip0j)
    real, target ::  obiopak(ip0j)
    real, target ::  oshipak(ip0j)
    real, target ::  ostkpak(ip0j)
    real, target ::  ofirpak(ip0j)
    real, target ::  oairpal(ip0j)
    real, target ::  osfcpal(ip0j)
    real, target ::  obiopal(ip0j)
    real, target ::  oshipal(ip0j)
    real, target ::  ostkpal(ip0j)
    real, target ::  ofirpal(ip0j)
    real, target ::  bairpak(ip0j)
    real, target ::  bsfcpak(ip0j)
    real, target ::  bbiopak(ip0j)
    real, target ::  bshipak(ip0j)
    real, target ::  bstkpak(ip0j)
    real, target ::  bfirpak(ip0j)
    real, target ::  bairpal(ip0j)
    real, target ::  bsfcpal(ip0j)
    real, target ::  bbiopal(ip0j)
    real, target ::  bshipal(ip0j)
    real, target ::  bstkpal(ip0j)
    real, target ::  bfirpal(ip0j)
    real, target ::  amldfpak(ip0j,ilev)
    real, target ::  amldfpal(ip0j,ilev)
    real, target ::  reamfpak(ip0j,ilev)
    real, target ::  reamfpal(ip0j,ilev)
    real, target ::  veamfpak(ip0j,ilev)
    real, target ::  veamfpal(ip0j,ilev)
    real, target ::  fr1fpak(ip0j,ilev)
    real, target ::  fr1fpal(ip0j,ilev)
    real, target ::  fr2fpak(ip0j,ilev)
    real, target ::  fr2fpal(ip0j,ilev)
    real, target ::  ssldfpak(ip0j,ilev)
    real, target ::  ssldfpal(ip0j,ilev)
    real, target ::  ressfpak(ip0j,ilev)
    real, target ::  ressfpal(ip0j,ilev)
    real, target ::  vessfpak(ip0j,ilev)
    real, target ::  vessfpal(ip0j,ilev)
    real, target ::  dsldfpak(ip0j,ilev)
    real, target ::  dsldfpal(ip0j,ilev)
    real, target ::  redsfpak(ip0j,ilev)
    real, target ::  redsfpal(ip0j,ilev)
    real, target ::  vedsfpak(ip0j,ilev)
    real, target ::  vedsfpal(ip0j,ilev)
    real, target ::  bcldfpak(ip0j,ilev)
    real, target ::  bcldfpal(ip0j,ilev)
    real, target ::  rebcfpak(ip0j,ilev)
    real, target ::  rebcfpal(ip0j,ilev)
    real, target ::  vebcfpak(ip0j,ilev)
    real, target ::  vebcfpal(ip0j,ilev)
    real, target ::  ocldfpak(ip0j,ilev)
    real, target ::  ocldfpal(ip0j,ilev)
    real, target ::  reocfpak(ip0j,ilev)
    real, target ::  reocfpal(ip0j,ilev)
    real, target ::  veocfpak(ip0j,ilev)
    real, target ::  veocfpal(ip0j,ilev)
    real, target ::  zcdnfpak(ip0j,ilev)
    real, target ::  zcdnfpal(ip0j,ilev)
    real, target ::  bcicfpak(ip0j,ilev)
    real, target ::  bcicfpal(ip0j,ilev)
    real, target ::  bcdpfpak(ip0j)
    real, target ::  bcdpfpal(ip0j)
!
! Gas-pase chemistry arrays
!
    real, target :: ssadpak(ip0j,levssad)
    real, target :: ssadpal(ip0j,levssad)
    real, target :: wflxpak(ip0j,nwflx)
    real, target :: schmpak(ip0j)
    real, target :: vddppak(ip0j,nvdep)
    real, target :: vdsfpak(ip0j)
    real, target :: sfempak(ip0j,nsfcem)
    real, target :: sfempal(ip0j,nsfcem)
    real, target :: acempak(ip0j,nlvarc)
    real, target :: acempal(ip0j,nlvarc)
    real, target :: elnipak(ip0j)
    real, target :: elcgpak(ip0j)
    real, target :: elccpak(ip0j)
    real, target :: chdgpak(ip0j,ilev,nchdg)
    real, target :: csadpak(ip0j,ilev,2)
    real, target :: avsppak(ip0j)
    real, target :: sfsapak(ip0j,nlso4)
    real, target :: sfsapal(ip0j,nlso4)
    real, target :: chltpak(ip0j,ntrac)
    real, target :: chlspak(ip0j,ntrac)
    real, target :: cmhfpak(ip0j,ilev)
    real, target :: clifpak(ip0j,ilev)
!
!     * general tracer arrays.
!
    real, target :: xfspak (ip0j,ntrac)
    real, target :: xsfxpak(ip0j,ntrac)
    real, target :: xsfxpal(ip0j,ntrac)
    real, target :: xsrfpak(ip0j,ntrac)
    real, target :: xsrfpal(ip0j,ntrac)
    real, target :: xtpfpam(ip0j,ntrac)
    real, target :: xtphpam(ip0j,ntrac)
    real, target :: xtptpam(ip0j,ntrac)
    real, target :: xtvipas(ip0j,ntrac)
    real, target :: xtvipak(ip0j,ntrac)
    real, target :: xtvipam(ip0j,ntrac)
    real, target :: xwf0pal(ip0j,ilev,ntrac)
    real, target :: xwfmpal(ip0j,ilev,ntrac)
!
!     * land surface scheme arrays.
!
    real, target :: alicpat(ip0j,ntld,ican + 1)
    real, target :: alvcpat(ip0j,ntld,ican + 1)
    real, target :: claypat(ip0j,ntld,ignd)
    real, target :: cmaspat(ip0j,ntld,ican)
    real, target :: dzgpak (ip0j,ignd)
    real, target :: fcanpat(ip0j,ntld,ican + 1)
    real, target :: gflxpak(ip0j,ignd)
    real, target :: hfcgpak(ip0j,ignd)
    real, target :: hmfgpak(ip0j,ignd)
    real, target :: lamnpat(ip0j,ntld,ican)
    real, target :: lamxpat(ip0j,ntld,ican)
    real, target :: lnz0pat(ip0j,ntld,ican + 1)
    real, target :: orgmpat(ip0j,ntld,ignd)
    real, target :: porgpak(ip0j,ignd)
    real, target :: fcappak(ip0j,ignd)
    real, target :: dlzwpat(ip0j,ntld,ignd)
    real, target :: porgpat(ip0j,ntld,ignd)
    real, target :: thfcpat(ip0j,ntld,ignd)
    real, target :: thlwpat(ip0j,ntld,ignd)
    real, target :: thrpat (ip0j,ntld,ignd)
    real, target :: thmpat (ip0j,ntld,ignd)
    real, target :: bipat  (ip0j,ntld,ignd)
    real, target :: psispat(ip0j,ntld,ignd)
    real, target :: grkspat(ip0j,ntld,ignd)
    real, target :: thrapat(ip0j,ntld,ignd)
    real, target :: hcpspat(ip0j,ntld,ignd)
    real, target :: tcspat (ip0j,ntld,ignd)
    real, target :: psiwpat(ip0j,ntld,ignd)
    real, target :: zbtwpat(ip0j,ntld,ignd)
    integer, target :: isndpat(ip0j,ntld,ignd)
    real, target :: qfvgpak(ip0j,ignd)
    real, target :: rootpat(ip0j,ntld,ican)
    real, target :: sandpat(ip0j,ntld,ignd)
    real, target :: tgpak  (ip0j,ignd)
    real, target :: tgpat  (ip0j,ntld,ignd)
    real, target :: thicpat(ip0j,ntld,ignd)
    real, target :: thlqpat(ip0j,ntld,ignd)
    real, target :: wgfpak (ip0j,ignd)
    real, target :: wglpak (ip0j,ignd)
!
    real, target :: anpak  (ip0j)
    real, target :: anpat  (ip0j,im)
    real, target :: dpthpak(ip0j)
    real, target :: dpthpat(ip0j,ntld)
    real, target :: algdvpat(ip0j,ntld)
    real, target :: algdnpat(ip0j,ntld)
    real, target :: algwvpat(ip0j,ntld)
    real, target :: algwnpat(ip0j,ntld)
    integer, target :: igdrpat(ip0j,ntld)
    real, target :: drnpat (ip0j,ntld)
    real, target :: drpak  (ip0j)
    real, target :: flggpak(ip0j)
    real, target :: flgnpak(ip0j)
    real, target :: flgvpak(ip0j)
    real, target :: fnlapak(ip0j)
    real, target :: fnpak  (ip0j)
    real, target :: fnpat  (ip0j,im)
    real, target :: fsggpak(ip0j)
    real, target :: fsgnpak(ip0j)
    real, target :: fsgvpak(ip0j)
    real, target :: fvgpak (ip0j)
    real, target :: fvnpak (ip0j)
    real, target :: gapak  (ip0j)
    real, target :: gsnopak(ip0j)
    real, target :: hblpak (ip0j)
    real, target :: hfcnpak(ip0j)
    real, target :: hfcvpak(ip0j)
    real, target :: hflgpak(ip0j)
    real, target :: hflnpak(ip0j)
    real, target :: hflvpak(ip0j)
    real, target :: hfsgpak(ip0j)
    real, target :: hfsnpak(ip0j)
    real, target :: hfsvpak(ip0j)
    real, target :: hmfnpak(ip0j)
    real, target :: hmfvpak(ip0j)
    real, target :: mvpak  (ip0j)
    real, target :: ilmopak(ip0j)
    real, target :: ilmopal(ip0j)
    real, target :: mvpat  (ip0j,ntld)
    real, target :: pcpnpak(ip0j)
    real, target :: petpak (ip0j)
    real, target :: pivfpak(ip0j)
    real, target :: pivlpak(ip0j)
    real, target :: pigpak (ip0j)
    real, target :: pinpak (ip0j)
    real, target :: qfgpak (ip0j)
    real, target :: qfnpak (ip0j)
    real, target :: qfvfpak(ip0j)
    real, target :: qfvlpak(ip0j)
    real, target :: rhonpak(ip0j)
    real, target :: rhonpat(ip0j,im)
    real, target :: rofbpak(ip0j)
    real, target :: refpak(ip0j)
    real, target :: refpat(ip0j,im)
    real, target :: bcsnpak(ip0j)
    real, target :: bcsnpat(ip0j,im)
    real, target :: rofnpak(ip0j)
    real, target :: rofopak(ip0j)
    real, target :: rofopal(ip0j)
    real, target :: rofpak (ip0j)
    real, target :: rofpal (ip0j)
    real, target :: rofspak(ip0j)
    real, target :: rofvpak(ip0j)
    real, target :: rovgpak(ip0j)
    real, target :: skygpak(ip0j)
    real, target :: skynpak(ip0j)
    real, target :: smltpak(ip0j)
    real, target :: socipat(ip0j,ntld)
    real, target :: tbaspak(ip0j)
    real, target :: tbaspat(ip0j,ntld)
    real, target :: tnpak  (ip0j)
    real, target :: tnpat  (ip0j,im)
    real, target :: ttpak  (ip0j)
    real, target :: ttpat  (ip0j,ntld)
    real, target :: tvpak  (ip0j)
    real, target :: tvpat  (ip0j,ntld)
    real, target :: uepak  (ip0j)
    real, target :: uepal  (ip0j)
    real, target :: wtabpak(ip0j)
    real, target :: wtrgpak(ip0j)
    real, target :: wtrnpak(ip0j)
    real, target :: wtrvpak(ip0j)
    real, target :: wvfpak (ip0j)
    real, target :: wvfpat (ip0j,ntld)
    real, target :: wvlpak (ip0j)
    real, target :: wvlpat (ip0j,ntld)
    real, target :: znpak  (ip0j)
    real, target :: depbpak(ip0j)
    real, target :: tpndpat(ip0j,ntld)
    real, target :: zpndpak(ip0j)
    real, target :: zpndpat(ip0j,ntld)
    real, target :: tavpat (ip0j,ntld)
    real, target :: qavpat (ip0j,ntld)
    real, target :: wsnopak(ip0j)
    real, target :: wsnopat(ip0j,im)

    real, target :: farepat(ip0j,im)
    real, target :: tsfspat(ip0j,ntld,4)
!
!     * ctem related variables
!
    real, target :: cfcanpat  (ip0j,ntld,icanp1)
    real, target :: calvcpat  (ip0j,ntld,icanp1)
    real, target :: calicpat  (ip0j,ntld,icanp1)

    real, target :: zolncpat  (ip0j,ntld,ican)
    real, target :: cmascpat  (ip0j,ntld,ican)
    real, target :: rmatcpat  (ip0j,ntld,ican,  ignd)
    real, target :: rtctmpat  (ip0j,ntld,ictem, ignd)

    real, target :: ailcpat   (ip0j,ntld,ican)
    real, target :: paicpat   (ip0j,ntld,ican)
    real, target :: slaicpat  (ip0j,ntld,ican)
    real, target :: fcancpat  (ip0j,ntld,ictem)
    real, target :: todfcpat  (ip0j,ntld,ictem)
    real, target :: ailcgpat  (ip0j,ntld,ictem)
    real, target :: slaipat   (ip0j,ntld,ictem)
    real, target :: co2cg1pat (ip0j,ntld,ictem)
    real, target :: co2cg2pat (ip0j,ntld,ictem)
    real, target :: co2cs1pat (ip0j,ntld,ictem)
    real, target :: co2cs2pat (ip0j,ntld,ictem)
    real, target :: ancgptl   (ip0j,ntld,ictem)
    real, target :: ancsptl   (ip0j,ntld,ictem)
    real, target :: rmlcgptl  (ip0j,ntld,ictem)
    real, target :: rmlcsptl  (ip0j,ntld,ictem)

    real, target :: fsnowptl  (ip0j,ntld)
    real, target :: tcanoptl  (ip0j,ntld)
    real, target :: tcansptl  (ip0j,ntld)
    real, target :: taptl     (ip0j,ntld)
    real, target :: cfluxcspat(ip0j,ntld)
    real, target :: cfluxcgpat(ip0j,ntld)

    real, target :: tbarptl   (ip0j,ntld,ignd)
    real, target :: tbarcptl  (ip0j,ntld,ignd)
    real, target :: tbarcsptl (ip0j,ntld,ignd)
    real, target :: tbargptl  (ip0j,ntld,ignd)
    real, target :: tbargsptl (ip0j,ntld,ignd)
    real, target :: thliqcptl (ip0j,ntld,ignd)
    real, target :: thliqgptl (ip0j,ntld,ignd)
    real, target :: thicecptl (ip0j,ntld,ignd)

!
!     * invariant.
!
!if defined agcm_classic
    real, target :: wetfpat  (ip0j,ntld)
    real, target :: wetspat  (ip0j,ntld,8)
!else
    real, target :: wetfpak  (ip0j)
    real, target :: wetspak  (ip0j)
!endif
    real, target :: lghtpak  (ip0j)
!
!     * time varying.
!
!if defined agcm_classic
    real, target :: soilcmaspat          (ip0j,ntld,ictemp2,ignd)
    real, target :: litrmasspat          (ip0j,ntld,ictemp2,ignd)
    real, target :: maxAnnualActLyrpat   (ip0j,ntld)
    real, target :: anndefctpat          (ip0j,ntld)
    real, target :: annpcppat            (ip0j,ntld)
    real, target :: ariditypat           (ip0j,ntld)
    real, target :: annsrplspat          (ip0j,ntld)
    real, target :: bnf_antpat           (ip0j,ntld,ictem)
    real, target :: bnf_natpat           (ip0j,ntld,ictem)
    real, target :: gleafmas_nspat       (ip0j,ntld,ictem)
    real, target :: gleafmas_spat        (ip0j,ntld,ictem)
    real, target :: litrmsmosspat        (ip0j,ntld)
    real, target :: Cmossmaspat          (ip0j,ntld)
    real, target :: peatSoilCpat         (ip0j,ntld)
    real, target :: rootmass_nspat       (ip0j,ntld,ictem)
    real, target :: rootmass_spat        (ip0j,ntld,ictem)
    real, target :: stemmass_nspat       (ip0j,ntld,ictem)
    real, target :: stemmass_spat        (ip0j,ntld,ictem)
    real, target :: defctmonpat          (ip0j,ntld)
    real, target :: dmosspat             (ip0j,ntld)
    real, target :: dry_season_lengthpat (ip0j,ntld)
    real, target :: gdd5pat              (ip0j,ntld)
    real, target :: colddays_harvestpat  (ip0j,ntld)
    real, target :: colddays_leaffallpat (ip0j,ntld)
    real, target :: flhrloss_nspat       (ip0j,ntld,ictem)
    real, target :: flhrloss_spat        (ip0j,ntld,ictem)
    real, target :: lygleafmasmaxpat     (ip0j,ntld,ictem)
    real, target :: lyrootmassmaxpat     (ip0j,ntld,ictem)
    real, target :: lystemmassmaxpat     (ip0j,ntld,ictem)
    real, target :: ipeatlandpat         (ip0j,ntld)
    real, target :: nbleafmaspat         (ip0j,ntld,ictem)
    real, target :: ngleafmas_nspat      (ip0j,ntld,ictem)
    real, target :: ngleafmas_spat       (ip0j,ntld,ictem)
    real, target :: nlitrmasspat         (ip0j,ntld,ictemp2)
    real, target :: nh4_masspat          (ip0j,ntld,ictemp2)
    real, target :: no3_masspat          (ip0j,ntld,ictemp2)
    real, target :: nrootmass_nspat      (ip0j,ntld,ictem)
    real, target :: nrootmass_spat       (ip0j,ntld,ictem)
    real, target :: soilnmaspat          (ip0j,ntld,ictemp2)
    real, target :: nstemmass_nspat      (ip0j,ntld,ictem)
    real, target :: nstemmass_spat       (ip0j,ntld,ictem)
    real, target :: srplsmonpat          (ip0j,ntld)
    real, target :: tracerBLeafMasspat   (ip0j,ntld,ictem)
    real, target :: tcoldmpat            (ip0j,ntld)
    real, target :: tracerGLeafMasspat   (ip0j,ntld,ictem)
    real, target :: tracerLitrMasspat    (ip0j,ntld,ictemp2,ignd)
    real, target :: tracerMossLitrMasspat(ip0j,ntld)
    real, target :: tracerMossCMasspat   (ip0j,ntld)
    real, target :: tracerRootMasspat    (ip0j,ntld,ictem)
    real, target :: tracerSoilCMasspat   (ip0j,ntld,ictemp2,ignd)
    real, target :: tracerStemMasspat    (ip0j,ntld,ictem)
    real, target :: twarmmpat            (ip0j,ntld)
!else
    real, target :: soilcpat (ip0j,ntld,ictemp1)
    real, target :: litrcpat (ip0j,ntld,ictemp1)
    real, target :: rootcpat (ip0j,ntld,ictem)
    real, target :: stemcpat (ip0j,ntld,ictem)
    real, target :: gleafcpat(ip0j,ntld,ictem)
    real, target :: fallhpat (ip0j,ntld,ictem)
    real, target :: tempcpat (ip0j,ntld,2)
!endif
    real, target :: bleafcpat(ip0j,ntld,ictem)
    real, target :: posphpat (ip0j,ntld,ictem)
    real, target :: leafspat (ip0j,ntld,ictem)
    real, target :: growtpat (ip0j,ntld,ictem)
    real, target :: lastrpat (ip0j,ntld,ictem)
    real, target :: lastspat (ip0j,ntld,ictem)
    real, target :: thisylpat(ip0j,ntld,ictem)
    real, target :: stemhpat (ip0j,ntld,ictem)
    real, target :: roothpat (ip0j,ntld,ictem)
    real, target :: ailcbpat (ip0j,ntld,ictem)
    real, target :: bmasvpat (ip0j,ntld,ictem)
    real, target :: veghpat  (ip0j,ntld,ictem)
    real, target :: rootdpat (ip0j,ntld,ictem)
!
    real, target :: prefpat  (ip0j,ntld,ictem)
    real, target :: newfpat  (ip0j,ntld,ictem)
!
    real, target :: cvegpat  (ip0j,ntld)
    real, target :: cdebpat  (ip0j,ntld)
    real, target :: chumpat  (ip0j,ntld)
    real, target :: fcolpat  (ip0j,ntld)
!
!     * ctem diagnostic output fields.
!
    real, target :: cvegpak(ip0j)
    real, target :: cdebpak(ip0j)
    real, target :: chumpak(ip0j)
    real, target :: claipak(ip0j)
    real, target :: cfnppak(ip0j)
    real, target :: cfnepak(ip0j)
    real, target :: cfrvpak(ip0j)
    real, target :: cfgppak(ip0j)
    real, target :: cfnbpak(ip0j)
    real, target :: cffvpak(ip0j)
    real, target :: cffdpak(ip0j)
    real, target :: cflvpak(ip0j)
    real, target :: cfldpak(ip0j)
    real, target :: cflhpak(ip0j)
    real, target :: cbrnpak(ip0j)
    real, target :: cfrhpak(ip0j)
    real, target :: cfhtpak(ip0j)
    real, target :: cflfpak(ip0j)
    real, target :: cfrdpak(ip0j)
    real, target :: cfrgpak(ip0j)
    real, target :: cfrmpak(ip0j)
    real, target :: cvglpak(ip0j)
    real, target :: cvgspak(ip0j)
    real, target :: cvgrpak(ip0j)
    real, target :: cfnlpak(ip0j)
    real, target :: cfnspak(ip0j)
    real, target :: cfnrpak(ip0j)
    real, target :: ch4hpak(ip0j)
    real, target :: ch4npak(ip0j)
    real, target :: wfrapak(ip0j)
    real, target :: cw1dpak(ip0j)
    real, target :: cw2dpak(ip0j)
    real, target :: fcolpak(ip0j)
    real, target :: curfpak(ip0j,ictem)

!     additional ctem related cmip6 output

    real, target :: brfrpak(ip0j)   ! baresoilfrac
    real, target :: c3crpak(ip0j)   ! cropfracc3
    real, target :: c4crpak(ip0j)   ! cropfracc4
    real, target :: crpfpak(ip0j)   ! cropfrac
    real, target :: c3grpak(ip0j)   ! grassfracc3
    real, target :: c4grpak(ip0j)   ! grassfracc4
    real, target :: grsfpak(ip0j)   ! grassfrac
    real, target :: bdtfpak(ip0j)   ! treefracbdldcd
    real, target :: betfpak(ip0j)   ! treefracbdlevg
    real, target :: ndtfpak(ip0j)   ! treefracndldcd
    real, target :: netfpak(ip0j)   ! treefracndlevg
    real, target :: treepak(ip0j)   ! treefrac
    real, target :: vegfpak(ip0j)   ! vegfrac
    real, target :: c3pfpak(ip0j)   ! c3pftfrac
    real, target :: c4pfpak(ip0j)   ! c4pftfrac
    real, target :: clndpak(ip0j)   ! cland

!
! instantaneous output (used for subdaily output)
!
    real, target :: cfgppal (ip0j) ! gpp
    real, target :: cfrvpal (ip0j) ! ra
    real, target :: cfrhpal (ip0j) ! rh
    real, target :: cfrdpal (ip0j) ! rh

    real, target :: vtaupak(ip0j)
    real, target :: vtaupal(ip0j)
    real, target :: sw_ext_sa_pak(ip0jz,levsa,nbs)
    real, target :: sw_ext_sa_pal(ip0jz,levsa,nbs)
    real, target :: sw_ssa_sa_pak(ip0jz,levsa,nbs)
    real, target :: sw_ssa_sa_pal(ip0jz,levsa,nbs)
    real, target :: sw_g_sa_pak(ip0jz,levsa,nbs)
    real, target :: sw_g_sa_pal(ip0jz,levsa,nbs)
    real, target :: lw_ext_sa_pak(ip0jz,levsa,nbl)
    real, target :: lw_ext_sa_pal(ip0jz,levsa,nbl)
    real, target :: lw_ssa_sa_pak(ip0jz,levsa,nbl)
    real, target :: lw_ssa_sa_pal(ip0jz,levsa,nbl)
    real, target :: lw_g_sa_pak(ip0jz,levsa,nbl)
    real, target :: lw_g_sa_pal(ip0jz,levsa,nbl)
    real, target :: w055_ext_sa_pak(ip0jz,levsa)
    real, target :: w055_ext_sa_pal(ip0jz,levsa)
    real, target :: w055_vtau_sa_pak(ip0j)
    real, target :: w055_vtau_sa_pal(ip0j)
    real, target :: w055_ext_gcm_sa_pak(ip0j,ilev)
    real, target :: w055_ext_gcm_sa_pal(ip0j,ilev)
    real, target :: w110_ext_sa_pak(ip0jz,levsa)
    real, target :: w110_ext_sa_pal(ip0jz,levsa)
    real, target :: w110_vtau_sa_pak(ip0j)
    real, target :: w110_vtau_sa_pal(ip0j)
    real, target :: w110_ext_gcm_sa_pak(ip0j,ilev)
    real, target :: w110_ext_gcm_sa_pal(ip0j,ilev)
    real, target :: pressure_sa_pak(ip0jz,levsa)
    real, target :: pressure_sa_pal(ip0jz,levsa)
    real, target :: troppak(ip0j)
    real, target :: troppal(ip0j)

    real, target :: spotpak(ip0j)
    real, target :: st01pak(ip0j)
    real, target :: st02pak(ip0j)
    real, target :: st03pak(ip0j)
    real, target :: st04pak(ip0j)
    real, target :: st06pak(ip0j)
    real, target :: st13pak(ip0j)
    real, target :: st14pak(ip0j)
    real, target :: st15pak(ip0j)
    real, target :: st16pak(ip0j)
    real, target :: st17pak(ip0j)
    real, target :: suz0pak(ip0j)
    real, target :: suz0pal(ip0j)
    real, target :: pdsfpak(ip0j)
    real, target :: pdsfpal(ip0j)
    real, target :: duwdpak(ip0j)
    real, target :: dustpak(ip0j)
    real, target :: duthpak(ip0j)
    real, target :: usmkpak(ip0j)
    real, target :: fallpak(ip0j)
    real, target :: fa10pak(ip0j)
    real, target :: fa2pak(ip0j)
    real, target :: fa1pak(ip0j)
    real, target :: gustpak(ip0j)
    real, target :: zspdpak(ip0j)
    real, target :: vgfrpak(ip0j)
    real, target :: smfrpak(ip0j)

! note that for vertical profiles
! level 1 is the top of atmosphere
! level 2 is the top of the model
! level ilev+2 is the surface
    real, target :: fsaupak (ip0j,ilev + 2) ! upward all-sky shortwave flux profile
    real, target :: fsadpak (ip0j,ilev + 2) ! downward all-sky shortwave flux profile
    real, target :: flaupak (ip0j,ilev + 2) ! upward all-sky longwave flux profile
    real, target :: fladpak (ip0j,ilev + 2) ! downward all-sky longwave flux profile
    real, target :: fscupak (ip0j,ilev + 2) ! upward clear-sky shortwave flux profile
    real, target :: fscdpak (ip0j,ilev + 2) ! downward clear-sky shortwave flux profile
    real, target :: flcupak (ip0j,ilev + 2) ! upward clear-sky longwave flux profile
    real, target :: flcdpak (ip0j,ilev + 2) ! downward clear-sky longwave flux profile
    real, target :: fsaupal (ip0j,ilev + 2) ! upward all-sky shortwave flux profile
    real, target :: fsadpal (ip0j,ilev + 2) ! downward all-sky shortwave flux profile
    real, target :: flaupal (ip0j,ilev + 2) ! upward all-sky longwave flux profile
    real, target :: fladpal (ip0j,ilev + 2) ! downward all-sky longwave flux profile
    real, target :: fscupal (ip0j,ilev + 2) ! upward clear-sky shortwave flux profile
    real, target :: fscdpal (ip0j,ilev + 2) ! downward clear-sky shortwave flux profile
    real, target :: flcupal (ip0j,ilev + 2) ! upward clear-sky longwave flux profile
    real, target :: flcdpal (ip0j,ilev + 2) ! downward clear-sky longwave flux profile

    real, target :: fsaupak_r (ip0j,ilev + 2,nrfp) ! upward all-sky shortwave flux profile
    real, target :: fsadpak_r (ip0j,ilev + 2,nrfp) ! downward all-sky shortwave flux profile
    real, target :: flaupak_r (ip0j,ilev + 2,nrfp) ! upward all-sky longwave flux profile
    real, target :: fladpak_r (ip0j,ilev + 2,nrfp) ! downward all-sky longwave flux profile
    real, target :: fscupak_r (ip0j,ilev + 2,nrfp) ! upward clear-sky shortwave flux profile
    real, target :: fscdpak_r (ip0j,ilev + 2,nrfp) ! downward clear-sky shortwave flux profile
    real, target :: flcupak_r (ip0j,ilev + 2,nrfp) ! upward clear-sky longwave flux profile
    real, target :: flcdpak_r (ip0j,ilev + 2,nrfp) ! downward clear-sky longwave flux profile

    real, target :: fsaupal_r (ip0j,ilev + 2,nrfp) ! upward all-sky shortwave flux profile
    real, target :: fsadpal_r (ip0j,ilev + 2,nrfp) ! downward all-sky shortwave flux profile
    real, target :: flaupal_r (ip0j,ilev + 2,nrfp) ! upward all-sky longwave flux profile
    real, target :: fladpal_r (ip0j,ilev + 2,nrfp) ! downward all-sky longwave flux profile
    real, target :: fscupal_r (ip0j,ilev + 2,nrfp) ! upward clear-sky shortwave flux profile
    real, target :: fscdpal_r (ip0j,ilev + 2,nrfp) ! downward clear-sky shortwave flux profile
    real, target :: flcupal_r (ip0j,ilev + 2,nrfp) ! upward clear-sky longwave flux profile
    real, target :: flcdpal_r (ip0j,ilev + 2,nrfp) ! downward clear-sky longwave flux profile

    real, target :: rdtpak_r  (ip0j,ilev,nrfp)
    real, target :: rdtpal_r  (ip0j,ilev,nrfp)
    real, target :: rdtpam_r  (ip0j,ilev,nrfp)
    real, target :: hrspak_r  (ip0j,ilev,nrfp)
    real, target :: hrlpak_r  (ip0j,ilev,nrfp)
    real, target :: hrscpak_r (ip0j,ilev,nrfp)
    real, target :: hrlcpak_r (ip0j,ilev,nrfp)
    real, target :: csbpal_r  (ip0j,nrfp)
    real, target :: fsgpal_r  (ip0j,nrfp)
    real, target :: fsspal_r  (ip0j,nrfp)
    real, target :: fsscpal_r (ip0j,nrfp)
    real, target :: clbpal_r  (ip0j,nrfp)
    real, target :: flgpal_r  (ip0j,nrfp)
    real, target :: fdlpal_r  (ip0j,nrfp)
    real, target :: fdlcpal_r (ip0j,nrfp)
    real, target :: fsrpal_r  (ip0j,nrfp)
    real, target :: fsrcpal_r (ip0j,nrfp)
    real, target :: fsopal_r  (ip0j,nrfp)
    real, target :: olrpal_r  (ip0j,nrfp)
    real, target :: olrcpal_r (ip0j,nrfp)
    real, target :: fslopal_r (ip0j,nrfp)
    real, target :: csbpat_r  (ip0j,im,nrfp)
    real, target :: clbpat_r  (ip0j,im,nrfp)
    real, target :: fsgpat_r  (ip0j,im,nrfp)
    real, target :: flgpat_r  (ip0j,im,nrfp)
    real, target :: kthpal    (ip0j)
!
!     * tprhs defined
    real, target :: ttppak (ip0j,ilev)
!
!     * qprhs defined
    real, target :: qtppak (ip0j,ilev)
!
!     * uprhs defined
    real, target :: utppak (ip0j,ilev)
!
!     * vprhs defined
    real, target :: vtppak (ip0j,ilev)
!
!     * qconsav defined
    real, target :: qaddpak(ip0j,2)
    real, target :: qtphpak(ip0j,2)
    real, target :: qtpfpak(ip0j,ilev)
!
!     * tprhsc defined
    real, target :: ttpcpak(ip0j,ilev)
    real, target :: ttpkpak(ip0j,ilev)
    real, target :: ttpmpak(ip0j,ilev)
    real, target :: ttpppak(ip0j,ilev)
    real, target :: ttpvpak(ip0j,ilev)
    real, target :: ttplpak(ip0j,ilev)
    real, target :: ttpspak(ip0j,ilev)
    real, target :: ttscpak(ip0j,ilev)
    real, target :: ttlcpak(ip0j,ilev)
!
!     * qprhsc defined
    real, target :: qtpcpak(ip0j,ilev)
    real, target :: qtpmpak(ip0j,ilev)
    real, target :: qtpppak(ip0j,ilev)
    real, target :: qtpvpak(ip0j,ilev)
!
!     * uprhsc defined
    real, target :: utpcpak(ip0j,ilev)
    real, target :: utpgpak(ip0j,ilev)
    real, target :: utpnpak(ip0j,ilev)
    real, target :: utpspak(ip0j,ilev)
    real, target :: utpvpak(ip0j,ilev)
!
!     * vprhsc defined
    real, target :: vtpcpak(ip0j,ilev)
    real, target :: vtpgpak(ip0j,ilev)
    real, target :: vtpnpak(ip0j,ilev)
    real, target :: vtpspak(ip0j,ilev)
    real, target :: vtpvpak(ip0j,ilev)
!
!     * xconsav defined
    real, target :: xaddpak(ip0j,2,ntrac)
    real, target :: xtphpak(ip0j,2,ntrac)
    real, target :: xtpfpak(ip0j,ilev,ntrac)
!
!     * xprhs defined
    real, target :: xtppak(ip0j,ilev,ntrac)
!
!     * xprhsc defined
    real, target :: xtpcpak(ip0j,ilev,ntrac)
    real, target :: xtpmpak(ip0j,ilev,ntrac)
    real, target :: xtpppak(ip0j,ilev,ntrac)
    real, target :: xtpvpak(ip0j,ilev,ntrac)

!
!     * xtraconv defined
!
    real, target :: bcdpak (ip0j)
    real, target :: bcspak (ip0j)
    real, target :: capepak(ip0j)
    real, target :: cdcbpak(ip0j)
    real, target :: cinhpak(ip0j)
    real, target :: cscbpak(ip0j)
    real, target :: dmcpak (ip0j,ilev)
    real, target :: dmcdpak(ip0j,ilev)
    real, target :: dmcupak(ip0j,ilev)
    real, target :: smcpak (ip0j,ilev)
    real, target :: tcdpak (ip0j)
    real, target :: tcspak (ip0j)
!
    real, target :: dd4pak (ip0j)
    real, target :: dox4pak(ip0j)
    real, target :: doxdpak(ip0j)
    real, target :: esdpak (ip0j)
    real, target :: esfspak(ip0j)
    real, target :: eaispak(ip0j)
    real, target :: estspak(ip0j)
    real, target :: efispak(ip0j)
    real, target :: esfbpak(ip0j)
    real, target :: eaibpak(ip0j)
    real, target :: estbpak(ip0j)
    real, target :: efibpak(ip0j)
    real, target :: esfopak(ip0j)
    real, target :: eaiopak(ip0j)
    real, target :: estopak(ip0j)
    real, target :: efiopak(ip0j)
    real, target :: edslpak(ip0j)
    real, target :: edsopak(ip0j)
    real, target :: esvcpak(ip0j)
    real, target :: esvepak(ip0j)
    real, target :: noxdpak(ip0j)
    real, target :: wdd4pak(ip0j)
    real, target :: wdl4pak(ip0j)
    real, target :: wds4pak(ip0j)
    real, target :: dddpak (ip0j)
    real, target :: ddbpak (ip0j)
    real, target :: ddopak (ip0j)
    real, target :: ddspak (ip0j)
    real, target :: wdldpak(ip0j)
    real, target :: wdlbpak(ip0j)
    real, target :: wdlopak(ip0j)
    real, target :: wdlspak(ip0j)
    real, target :: wdddpak(ip0j)
    real, target :: wddbpak(ip0j)
    real, target :: wddopak(ip0j)
    real, target :: wddspak(ip0j)
    real, target :: wdsdpak(ip0j)
    real, target :: wdsbpak(ip0j)
    real, target :: wdsopak(ip0j)
    real, target :: wdsspak(ip0j)
    real, target :: dd6pak (ip0j)
    real, target :: phdpak (ip0j,ilev)
    real, target :: phlpak (ip0j,ilev)
    real, target :: phspak (ip0j,ilev)
    real, target :: sdhppak(ip0j)
    real, target :: sdo3pak(ip0j)
    real, target :: slhppak(ip0j)
    real, target :: slo3pak(ip0j)
    real, target :: sshppak(ip0j)
    real, target :: sso3pak(ip0j)
    real, target :: wdd6pak(ip0j)
    real, target :: wdl6pak(ip0j)
    real, target :: wds6pak(ip0j)

    real, target :: ssldpak (ip0j,ilev)
    real, target :: resspak (ip0j,ilev)
    real, target :: vesspak (ip0j,ilev)
    real, target :: dsldpak (ip0j,ilev)
    real, target :: redspak (ip0j,ilev)
    real, target :: vedspak (ip0j,ilev)
    real, target :: bcldpak (ip0j,ilev)
    real, target :: rebcpak (ip0j,ilev)
    real, target :: vebcpak (ip0j,ilev)
    real, target :: ocldpak (ip0j,ilev)
    real, target :: reocpak (ip0j,ilev)
    real, target :: veocpak (ip0j,ilev)
    real, target :: amldpak (ip0j,ilev)
    real, target :: reampak (ip0j,ilev)
    real, target :: veampak (ip0j,ilev)
    real, target :: fr1pak  (ip0j,ilev)
    real, target :: fr2pak  (ip0j,ilev)
    real, target :: zcdnpak (ip0j,ilev)
    real, target :: bcicpak (ip0j,ilev)
    real, target :: oednpak (ip0j,ilev,kextt)
    real, target :: oercpak (ip0j,ilev,kextt)
    real, target :: oidnpak (ip0j,ilev)
    real, target :: oircpak (ip0j,ilev)
    real, target :: svvbpak (ip0j,ilev)
    real, target :: psvvpak (ip0j,ilev)
    real, target :: svmbpak (ip0j,ilev,nrmfld)
    real, target :: svcbpak (ip0j,ilev,nrmfld)
    real, target :: qnvbpak (ip0j,ilev,isaintt)
    real, target :: qnmbpak (ip0j,ilev,isaintt,nrmfld)
    real, target :: qncbpak (ip0j,ilev,isaintt,nrmfld)
    real, target :: qsvbpak (ip0j,ilev,isaintt,kintt)
    real, target :: qsmbpak (ip0j,ilev,isaintt,kintt,nrmfld)
    real, target :: qscbpak (ip0j,ilev,isaintt,kintt,nrmfld)
    real, target :: qgvbpak (ip0j,ilev)
    real, target :: qgmbpak (ip0j,ilev,nrmfld)
    real, target :: qgcbpak (ip0j,ilev,nrmfld)
    real, target :: qdvbpak (ip0j,ilev)
    real, target :: qdmbpak (ip0j,ilev,nrmfld)
    real, target :: qdcbpak (ip0j,ilev,nrmfld)
    real, target :: devbpak (ip0j,ilev,kextt)
    real, target :: pdevpak (ip0j,ilev,kextt)
    real, target :: dembpak (ip0j,ilev,kextt,nrmfld)
    real, target :: decbpak (ip0j,ilev,kextt,nrmfld)
    real, target :: divbpak (ip0j,ilev)
    real, target :: pdivpak (ip0j,ilev)
    real, target :: dimbpak (ip0j,ilev,nrmfld)
    real, target :: dicbpak (ip0j,ilev,nrmfld)
    real, target :: revbpak (ip0j,ilev,kextt)
    real, target :: prevpak (ip0j,ilev,kextt)
    real, target :: rembpak (ip0j,ilev,kextt,nrmfld)
    real, target :: recbpak (ip0j,ilev,kextt,nrmfld)
    real, target :: rivbpak (ip0j,ilev)
    real, target :: privpak (ip0j,ilev)
    real, target :: rimbpak (ip0j,ilev,nrmfld)
    real, target :: ricbpak (ip0j,ilev,nrmfld)
    real, target :: sulipak (ip0j,ilev)
    real, target :: rsuipak (ip0j,ilev)
    real, target :: vsuipak (ip0j,ilev)
    real, target :: f1supak (ip0j,ilev)
    real, target :: f2supak (ip0j,ilev)
    real, target :: bclipak (ip0j,ilev)
    real, target :: rbcipak (ip0j,ilev)
    real, target :: vbcipak (ip0j,ilev)
    real, target :: f1bcpak (ip0j,ilev)
    real, target :: f2bcpak (ip0j,ilev)
    real, target :: oclipak (ip0j,ilev)
    real, target :: rocipak (ip0j,ilev)
    real, target :: vocipak (ip0j,ilev)
    real, target :: f1ocpak (ip0j,ilev)
    real, target :: f2ocpak (ip0j,ilev)
    real, target :: sncnpak (ip0j,ilev)
    real, target :: ssunpak (ip0j,ilev)
    real, target :: scndpak (ip0j,ilev)
    real, target :: sgsppak (ip0j,ilev)
    real, target :: ccnpak  (ip0j,ilev)
    real, target :: cc02pak (ip0j,ilev)
    real, target :: cc04pak (ip0j,ilev)
    real, target :: cc08pak (ip0j,ilev)
    real, target :: cc16pak (ip0j,ilev)
    real, target :: ccnepak (ip0j,ilev)
    real, target :: acaspak (ip0j,ilev)
    real, target :: acoapak (ip0j,ilev)
    real, target :: acbcpak (ip0j,ilev)
    real, target :: acsspak (ip0j,ilev)
    real, target :: acmdpak (ip0j,ilev)
    real, target :: ntpak   (ip0j,ilev)
    real, target :: n20pak  (ip0j,ilev)
    real, target :: n50pak  (ip0j,ilev)
    real, target :: n100pak (ip0j,ilev)
    real, target :: n200pak (ip0j,ilev)
    real, target :: wtpak   (ip0j,ilev)
    real, target :: w20pak  (ip0j,ilev)
    real, target :: w50pak  (ip0j,ilev)
    real, target :: w100pak (ip0j,ilev)
    real, target :: w200pak (ip0j,ilev)
    real, target :: rcripak (ip0j,ilev)
    real, target :: supspak (ip0j,ilev)
    real, target :: henrpak (ip0j,ilev)
    real, target :: o3frpak (ip0j,ilev)
    real, target :: h2o2frpak(ip0j,ilev)
    real, target :: wparpak (ip0j,ilev)
    real, target :: pm25pak (ip0j,ilev)
    real, target :: pm10pak (ip0j,ilev)
    real, target :: dm25pak (ip0j,ilev)
    real, target :: dm10pak (ip0j,ilev)
    real, target :: vncnpak (ip0j)
    real, target :: vasnpak (ip0j)
    real, target :: vscdpak (ip0j)
    real, target :: vgsppak (ip0j)
    real, target :: voaepak (ip0j)
    real, target :: vbcepak (ip0j)
    real, target :: vasepak (ip0j)
    real, target :: vmdepak (ip0j)
    real, target :: vssepak (ip0j)
    real, target :: voawpak (ip0j)
    real, target :: vbcwpak (ip0j)
    real, target :: vaswpak (ip0j)
    real, target :: vmdwpak (ip0j)
    real, target :: vsswpak (ip0j)
    real, target :: voadpak (ip0j)
    real, target :: vbcdpak (ip0j)
    real, target :: vasdpak (ip0j)
    real, target :: vmddpak (ip0j)
    real, target :: vssdpak (ip0j)
    real, target :: voagpak (ip0j)
    real, target :: vbcgpak (ip0j)
    real, target :: vasgpak (ip0j)
    real, target :: vmdgpak (ip0j)
    real, target :: vssgpak (ip0j)
    real, target :: voacpak (ip0j)
    real, target :: vbccpak (ip0j)
    real, target :: vascpak (ip0j)
    real, target :: vmdcpak (ip0j)
    real, target :: vsscpak (ip0j)
    real, target :: vasipak (ip0j)
    real, target :: vas1pak (ip0j)
    real, target :: vas2pak (ip0j)
    real, target :: vas3pak (ip0j)
    real, target :: vccnpak (ip0j)
    real, target :: vcnepak (ip0j)

    real, target :: cornpak (ip0j,ilev)
    real, target :: cormpak (ip0j,ilev)
    real, target :: rsn1pak (ip0j,ilev)
    real, target :: rsm1pak (ip0j,ilev)
    real, target :: rsn2pak (ip0j,ilev)
    real, target :: rsm2pak (ip0j,ilev)
    real, target :: rsn3pak (ip0j,ilev)
    real, target :: rsm3pak (ip0j,ilev)
    real, target :: sdnupak (ip0j,ilev,isdnum)
    real, target :: sdmapak (ip0j,ilev,isdnum)
    real, target :: sdacpak (ip0j,ilev,isdnum)
    real, target :: sdcopak (ip0j,ilev,isdnum)
    real, target :: sssnpak (ip0j,ilev,isdnum)
    real, target :: smdnpak (ip0j,ilev,isdnum)
    real, target :: sianpak (ip0j,ilev,isdnum)
    real, target :: sssmpak (ip0j,ilev,isdnum)
    real, target :: smdmpak (ip0j,ilev,isdnum)
    real, target :: sewmpak (ip0j,ilev,isdnum)
    real, target :: ssumpak (ip0j,ilev,isdnum)
    real, target :: socmpak (ip0j,ilev,isdnum)
    real, target :: sbcmpak (ip0j,ilev,isdnum)
    real, target :: siwmpak (ip0j,ilev,isdnum)
    real, target :: sdvlpak (ip0j,isdiag)
    real, target :: vrn1pak (ip0j)
    real, target :: vrm1pak (ip0j)
    real, target :: vrn2pak (ip0j)
    real, target :: vrm2pak (ip0j)
    real, target :: vrn3pak (ip0j)
    real, target :: vrm3pak (ip0j)
    real, target :: defapak(ip0j)
    real, target :: defcpak(ip0j)
    real, target :: dmacpak(ip0j,isdust)
    real, target :: dmcopak(ip0j,isdust)
    real, target :: dnacpak(ip0j,isdust)
    real, target :: dncopak(ip0j,isdust)
    real, target :: defxpak(ip0j,isdiag)
    real, target :: defnpak(ip0j,isdiag)
    real, target :: tnsspak(ip0j)
    real, target :: tnmdpak(ip0j)
    real, target :: tniapak(ip0j)
    real, target :: tmsspak(ip0j)
    real, target :: tmmdpak(ip0j)
    real, target :: tmocpak(ip0j)
    real, target :: tmbcpak(ip0j)
    real, target :: tmsppak(ip0j)
    real, target :: snsspak(ip0j,isdnum)
    real, target :: snmdpak(ip0j,isdnum)
    real, target :: sniapak(ip0j,isdnum)
    real, target :: smsspak(ip0j,isdnum)
    real, target :: smmdpak(ip0j,isdnum)
    real, target :: smocpak(ip0j,isdnum)
    real, target :: smbcpak(ip0j,isdnum)
    real, target :: smsppak(ip0j,isdnum)
    real, target :: siwhpak(ip0j,isdnum)
    real, target :: sewhpak(ip0j,isdnum)

    real, target :: cndpal (ip0j,ilev)
    real, target :: deppal (ip0j,ilev)
    real, target :: rainpal(ip0j,ilev)
    real, target :: snowpal(ip0j,ilev)
    
    real, target :: aggpak (ip0j,ilev)
    real, target :: autpak (ip0j,ilev)
    real, target :: cndpak (ip0j,ilev)
    real, target :: deppak (ip0j,ilev)
    real, target :: evppak (ip0j,ilev)
    real, target :: frhpak (ip0j,ilev)
    real, target :: frkpak (ip0j,ilev)
    real, target :: frspak (ip0j,ilev)
    real, target :: mltipak(ip0j,ilev)
    real, target :: mltspak(ip0j,ilev)
    real, target :: raclpak(ip0j,ilev)
    real, target :: rainpak(ip0j,ilev)
    real, target :: sacipak(ip0j,ilev)
    real, target :: saclpak(ip0j,ilev)
    real, target :: snowpak(ip0j,ilev)
    real, target :: subpak (ip0j,ilev)
    real, target :: sedipak(ip0j,ilev)
    real, target :: rliqpak(ip0j,ilev)
    real, target :: ricepak(ip0j,ilev)
    real, target :: rlncpak(ip0j,ilev)
    real, target :: cliqpak(ip0j,ilev)
    real, target :: cicepak(ip0j,ilev)

    real, target :: rliqpal(ip0j,ilev)
    real, target :: ricepal(ip0j,ilev)
    real, target :: rlncpal(ip0j,ilev)
    real, target :: cliqpal(ip0j,ilev)
    real, target :: cicepal(ip0j,ilev)
!
    real, target :: vaggpak(ip0j)
    real, target :: vautpak(ip0j)
    real, target :: vcndpak(ip0j)
    real, target :: vdeppak(ip0j)
    real, target :: vevppak(ip0j)
    real, target :: vfrhpak(ip0j)
    real, target :: vfrkpak(ip0j)
    real, target :: vfrspak(ip0j)
    real, target :: vmlipak(ip0j)
    real, target :: vmlspak(ip0j)
    real, target :: vrclpak(ip0j)
    real, target :: vscipak(ip0j)
    real, target :: vsclpak(ip0j)
    real, target :: vsubpak(ip0j)
    real, target :: vsedipak(ip0j)
    real, target :: reliqpak(ip0j)
    real, target :: reicepak(ip0j)
    real, target :: cldliqpak(ip0j)
    real, target :: cldicepak(ip0j)
    real, target :: ctlncpak(ip0j)
    real, target :: cllncpak(ip0j)

    real, target :: reliqpal(ip0j)
    real, target :: reicepal(ip0j)
    real, target :: cldliqpal(ip0j)
    real, target :: cldicepal(ip0j)
    real, target :: ctlncpal(ip0j)
    real, target :: cllncpal(ip0j)
! cosp input
    real, target :: rmixpak(ip0j,ilev)
    real, target :: smixpak(ip0j,ilev)
    real, target :: rrefpak(ip0j,ilev)
    real, target :: srefpak(ip0j,ilev)
!
!     exxx: extinction
!     odxx: optical depth
!     ofxx: fine mode optical depth (bulk), of06: angstrom coefficient (pla)
!     abxx: absorption
!
!     xxbx: at band 1
!     xxsx: at 550 nm
!
!     xxx1: so4,
!     xxx2: ss,
!     xxx3: du,
!     xxx4: bc,
!     xxx5: pom
!     xxxt: total
!
    real, target :: exb1pak(ip0j)
    real, target :: exb2pak(ip0j)
    real, target :: exb3pak(ip0j)
    real, target :: exb4pak(ip0j)
    real, target :: exb5pak(ip0j)
    real, target :: exbtpak(ip0j)
    real, target :: odb1pak(ip0j)
    real, target :: odb2pak(ip0j)
    real, target :: odb3pak(ip0j)
    real, target :: odb4pak(ip0j)
    real, target :: odb5pak(ip0j)
    real, target :: odbtpak(ip0j)
    real, target :: odbvpak(ip0j)
    real, target :: ofb1pak(ip0j)
    real, target :: ofb2pak(ip0j)
    real, target :: ofb3pak(ip0j)
    real, target :: ofb4pak(ip0j)
    real, target :: ofb5pak(ip0j)
    real, target :: ofbtpak(ip0j)
    real, target :: abb1pak(ip0j)
    real, target :: abb2pak(ip0j)
    real, target :: abb3pak(ip0j)
    real, target :: abb4pak(ip0j)
    real, target :: abb5pak(ip0j)
    real, target :: abbtpak(ip0j)
!
    real, target :: exb1pal(ip0j)
    real, target :: exb2pal(ip0j)
    real, target :: exb3pal(ip0j)
    real, target :: exb4pal(ip0j)
    real, target :: exb5pal(ip0j)
    real, target :: exbtpal(ip0j)
    real, target :: odb1pal(ip0j)
    real, target :: odb2pal(ip0j)
    real, target :: odb3pal(ip0j)
    real, target :: odb4pal(ip0j)
    real, target :: odb5pal(ip0j)
    real, target :: odbtpal(ip0j)
    real, target :: odbvpal(ip0j)
    real, target :: ofb1pal(ip0j)
    real, target :: ofb2pal(ip0j)
    real, target :: ofb3pal(ip0j)
    real, target :: ofb4pal(ip0j)
    real, target :: ofb5pal(ip0j)
    real, target :: ofbtpal(ip0j)
    real, target :: abb1pal(ip0j)
    real, target :: abb2pal(ip0j)
    real, target :: abb3pal(ip0j)
    real, target :: abb4pal(ip0j)
    real, target :: abb5pal(ip0j)
    real, target :: abbtpal(ip0j)
!
    real, target :: exs1pak(ip0j)
    real, target :: exs2pak(ip0j)
    real, target :: exs3pak(ip0j)
    real, target :: exs4pak(ip0j)
    real, target :: exs5pak(ip0j)
    real, target :: exstpak(ip0j)
    real, target :: ods1pak(ip0j)
    real, target :: ods2pak(ip0j)
    real, target :: ods3pak(ip0j)
    real, target :: ods4pak(ip0j)
    real, target :: ods5pak(ip0j)
    real, target :: odstpak(ip0j)
    real, target :: odsvpak(ip0j)
    real, target :: ofs1pak(ip0j)
    real, target :: ofs2pak(ip0j)
    real, target :: ofs3pak(ip0j)
    real, target :: ofs4pak(ip0j)
    real, target :: ofs5pak(ip0j)
    real, target :: ofstpak(ip0j)
    real, target :: abs1pak(ip0j)
    real, target :: abs2pak(ip0j)
    real, target :: abs3pak(ip0j)
    real, target :: abs4pak(ip0j)
    real, target :: abs5pak(ip0j)
    real, target :: abstpak(ip0j)
!
    real, target :: exs1pal(ip0j)
    real, target :: exs2pal(ip0j)
    real, target :: exs3pal(ip0j)
    real, target :: exs4pal(ip0j)
    real, target :: exs5pal(ip0j)
    real, target :: exstpal(ip0j)
    real, target :: ods1pal(ip0j)
    real, target :: ods2pal(ip0j)
    real, target :: ods3pal(ip0j)
    real, target :: ods4pal(ip0j)
    real, target :: ods5pal(ip0j)
    real, target :: odstpal(ip0j)
    real, target :: odsvpal(ip0j)
    real, target :: ofs1pal(ip0j)
    real, target :: ofs2pal(ip0j)
    real, target :: ofs3pal(ip0j)
    real, target :: ofs4pal(ip0j)
    real, target :: ofs5pal(ip0j)
    real, target :: ofstpal(ip0j)
    real, target :: abs1pal(ip0j)
    real, target :: abs2pal(ip0j)
    real, target :: abs3pal(ip0j)
    real, target :: abs4pal(ip0j)
    real, target :: abs5pal(ip0j)
    real, target :: abstpal(ip0j)
!
    real, target :: x01pak (ip0j,ilev,ntrac)
    real, target :: x02pak (ip0j,ilev,ntrac)
    real, target :: x03pak (ip0j,ilev,ntrac)
    real, target :: x04pak (ip0j,ilev,ntrac)
    real, target :: x05pak (ip0j,ilev,ntrac)
    real, target :: x06pak (ip0j,ilev,ntrac)
    real, target :: x07pak (ip0j,ilev,ntrac)
    real, target :: x08pak (ip0j,ilev,ntrac)
    real, target :: x09pak (ip0j,ilev,ntrac)

  common /pak/ almcpak
  common /pak/ almxpak
  common /pak/ cicpak
  common /pak/ clcvpak
  common /pak/ cldpak
  common /pak/ clwpak
  common /pak/ csalpal
  common /pak/ csalpat
  common /pak/ cvarpak
  common /pak/ cvmcpak
  common /pak/ cvsgpak
  common /pak/ h2o2pak
  common /pak/ h2o2pal
  common /pak/ hno3pak
  common /pak/ hno3pal
  common /pak/ hrlpak
  common /pak/ hrspak
  common /pak/ hrlcpak
  common /pak/ hrscpak
  common /pak/ nh3pak
  common /pak/ nh3pal
  common /pak/ nh4pak
  common /pak/ nh4pal
  common /pak/ no3pak
  common /pak/ no3pal
  common /pak/ o3pak
  common /pak/ o3pal
  common /pak/ o3cpak
  common /pak/ o3cpal
  common /pak/ ohpak
  common /pak/ ohpal
  common /pak/ ometpak
  common /pak/ ozpak
  common /pak/ ozpal
  common /pak/ qwf0pal
  common /pak/ qwfmpal
  common /pak/ rhpak
  common /pak/ salbpal
  common /pak/ salbpat
  common /pak/ scdnpak
  common /pak/ sclfpak
  common /pak/ slwcpak
  common /pak/ tacnpak
  common /pak/ tbndpak
  common /pak/ tbndpal
  common /pak/ ea55pak
  common /pak/ ea55pal
  common /pak/ wrkapal
  common /pak/ wrkbpal
  common /pak/ zdetpak
  common /pak/ sfrcpal
  common /pak/ altipak
  common /pak/ ftoxpak
  common /pak/ tdoxpak
  common /pak/ ftnepak
  common /pak/ ftnypak
  common /pak/ tdnxpak
  common /pak/ rhogpak

common /pak/ dlatpak
common /pak/ latupak
common /pak/ latdpak
common /pak/ lonupak
common /pak/ londpak
!
common /pak/ alphpak
common /pak/ begipal
common /pak/ begkpal
common /pak/ beglpal
common /pak/ begopal
common /pak/ begpal
common /pak/ bwgipal
common /pak/ bwgkpal
common /pak/ bwglpal
common /pak/ bwgopal
common /pak/ bwgpal
common /pak/ cbmfpal
common /pak/ chfxpak
common /pak/ cictpak
common /pak/ clbpal
common /pak/ clbpat
common /pak/ cldtpak
common /pak/ cldopak
common /pak/ cldopal
common /pak/ cldapak
common /pak/ cldapal
common /pak/ clwtpak
common /pak/ cqfxpak
common /pak/ csbpal
common /pak/ csbpat
common /pak/ csdpal
common /pak/ csdpat
common /pak/ csfpal
common /pak/ csfpat
common /pak/ cszpal
common /pak/ deltpak
common /pak/ dlonpak
common /pak/ dmsopak
common /pak/ dmsopal
common /pak/ eco2pak
common /pak/ eco2pal
common /pak/ edmspak
common /pak/ edmspal
common /pak/ emispak
common /pak/ emispat
common /pak/ envpak
common /pak/ fdlpak
common /pak/ fdlpat
common /pak/ fdlcpak
common /pak/ fdlcpat
common /pak/ flampak
common /pak/ flampal
common /pak/ flanpak
common /pak/ flanpal
common /pak/ flgcpak
common /pak/ flgpak
common /pak/ flgpat
common /pak/ flkrpak
common /pak/ flkupak
common /pak/ flndpak
common /pak/ fsampak
common /pak/ fsampal
common /pak/ fsanpak
common /pak/ fsanpal
common /pak/ fsdcpak
common /pak/ fsdpak
common /pak/ fsdpal
common /pak/ fsdpat
common /pak/ fsfpal
common /pak/ fsfpat
common /pak/ fsgcpak
common /pak/ fsgpak
common /pak/ fsgipal
common /pak/ fsgopal
common /pak/ fsgpat
common /pak/ fsipal
common /pak/ fsipat
common /pak/ fslopak
common /pak/ fslopal
common /pak/ fsopak
common /pak/ fsrcpak
common /pak/ fsrpak
common /pak/ fsscpak
common /pak/ fsspak
common /pak/ fsvpak
common /pak/ fsvpal
common /pak/ fsvpat
common /pak/ fsdbpal
common /pak/ fsdbpat
common /pak/ fsfbpal
common /pak/ fsfbpat
common /pak/ csdbpal
common /pak/ csdbpat
common /pak/ csfbpal
common /pak/ csfbpat
common /pak/ fssbpal
common /pak/ fssbpat
common /pak/ fsscbpal
common /pak/ fsscbpat
common /pak/ gampak
common /pak/ gicnpak
common /pak/ gtapak
common /pak/ gtpak
common /pak/ gtpat
common /pak/ gtpax
common /pak/ hflpak
common /pak/ hfspak
common /pak/ hseapal
common /pak/ ilslpak
common /pak/ jlpak
common /pak/ ofsgpal
common /pak/ olrpak
common /pak/ olrcpak
common /pak/ parpal
common /pak/ parpat
common /pak/ pblhpak
common /pak/ pbltpak
common /pak/ pchfpak
common /pak/ pcpcpak
common /pak/ pcppak
common /pak/ pcpspak
common /pak/ phispak
common /pak/ plhfpak
common /pak/ pmslpal
common /pak/ psapak
common /pak/ pshfpak
common /pak/ psipak
common /pak/ pwatpak
common /pak/ pwatpam
common /pak/ qfspak
common /pak/ qfslpal
common /pak/ qfsopal
common /pak/ qfxpak
common /pak/ qtpfpam
common /pak/ qtphpam
common /pak/ qtptpam
common /pak/ radjpak
common /pak/ rainspal
common /pak/ sicnpak
common /pak/ sicpak
common /pak/ sigxpak
common /pak/ slimpal
common /pak/ slimplw
common /pak/ snopak
common /pak/ snopat
common /pak/ snowspal
common /pak/ sqpak
common /pak/ srhpak
common /pak/ srhnpak
common /pak/ srhxpak
common /pak/ stmnpak
common /pak/ stmxpak
common /pak/ stpak
common /pak/ supak
common /pak/ svpak
common /pak/ swapak
common /pak/ swapal
common /pak/ swxpak
common /pak/ swxupak
common /pak/ swxvpak
common /pak/ tcvpak
common /pak/ tfxpak
common /pak/ ufspak
common /pak/ ufspal
common /pak/ ufsipal
common /pak/ ufsopal
common /pak/ vfspak
common /pak/ vfspal
common /pak/ vfsipal
common /pak/ vfsopal
common /pak/ wjpak
common /pak/ rkmpak
common /pak/ rkhpak
common /pak/ rkqpak

! * tke additional fields.
common /pak/ tkempak
common /pak/ xlmpak
common /pak/ svarpak
common /pak/ xlmpat
!
!     * 3-hour save fields.
!
common /pak/ cldt3hpak
common /pak/ hfl3hpak
common /pak/ hfs3hpak
common /pak/ rof3hpal
common /pak/ wgl3hpak
common /pak/ wgf3hpak
common /pak/ pcp3hpak
common /pak/ pcpc3hpak
common /pak/ pcps3hpak
common /pak/ pcpl3hpak
common /pak/ pcpn3hpak
common /pak/ fdl3hpak
common /pak/ fdlc3hpak
common /pak/ flg3hpak
common /pak/ fss3hpak
common /pak/ fssc3hpak
common /pak/ fsd3hpak
common /pak/ fsg3hpak
common /pak/ fsgc3hpak
common /pak/ sq3hpak
common /pak/ st3hpak
common /pak/ su3hpak
common /pak/ sv3hpak

common /pak/ olr3hpak
common /pak/ fsr3hpak
common /pak/ olrc3hpak
common /pak/ fsrc3hpak
common /pak/ fso3hpak
common /pak/ pwat3hpak
common /pak/ clwt3hpak
common /pak/ cict3hpak
common /pak/ pmsl3hpak

!
!     * instantaneous variables for sampling
!

common /pak/ swpal
common /pak/ srhpal
common /pak/ pcppal
common /pak/ pcpnpal
common /pak/ pcpcpal
common /pak/ qfsipal
common /pak/ qfnpal
common /pak/ qfvfpal
common /pak/ ufsinstpal
common /pak/ vfsinstpal
common /pak/ hflipal
common /pak/ hfsipal
common /pak/ fdlpal
common /pak/ flgpal
common /pak/ fsspal
common /pak/ fsgpal
common /pak/ fsscpal
common /pak/ fsgcpal
common /pak/ fdlcpal
common /pak/ fsopal
common /pak/ fsrpal
common /pak/ olrpal
common /pak/ olrcpal
common /pak/ fsrcpal
common /pak/ pwatipal
common /pak/ cldtpal
common /pak/ clwtpal
common /pak/ cictpal
common /pak/ baltpal
common /pak/ pmslipal
common /pak/ cdcbpal
common /pak/ cscbpal
common /pak/ gtpal

common /pak/ tcdpal
common /pak/ bcdpal
common /pak/ pspal

common /pak/ stpal
common /pak/ supal
common /pak/ svpal

! instantaneous 3d fields
common /pak/ dmcpal
common /pak/ tapal
common /pak/ uapal
common /pak/ vapal
common /pak/ qapal
common /pak/ rhpal
common /pak/ zgpal
common /pak/ rkhpal
common /pak/ rkmpal
common /pak/ rkqpal

common /pak/ ttppal
common /pak/ ttpppal
common /pak/ ttpvpal
common /pak/ ttplpal
common /pak/ ttpspal
common /pak/ ttlcpal
common /pak/ ttscpal
common /pak/ ttpcpal
common /pak/ ttpmpal

common /pak/ qtpcpal
common /pak/ qtpmpal
common /pak/ qtpppal
common /pak/ qtpvpal
common /pak/ qtppal

!
!     * others.
!
common /pak/ fcoopak
common /pak/ iseedpak
common /pak/ rflndpak
common /pak/ randompak
!
!     * lakes.
!
common /pak/ blakpak
common /pak/ hlakpak
common /pak/ ldmxpak
common /pak/ llakpak
common /pak/ lrimpak
common /pak/ lrinpak
common /pak/ luimpak
common /pak/ luinpak
common /pak/ lzicpak
#if defined (cslm)
      common /pak/ delupak
      common /pak/ dtmppak
      common /pak/ expwpak
      common /pak/ gredpak
      common /pak/ nlklpak
      common /pak/ rhompak
      common /pak/ t0lkpak
      common /pak/ tkelpak
      common /pak/ tlakpak
!
      common /pak/ flglpak
      common /pak/ fnlpak
      common /pak/ fsglpak
      common /pak/ hfclpak
      common /pak/ hfllpak
      common /pak/ hfslpak
      common /pak/ hmflpak
      common /pak/ pilpak
      common /pak/ qflpak
#endif
!
!     * emissions.
!
common /pak/ eostpak
common /pak/ eostpal
!
common /pak/ escvpak
common /pak/ ehcvpak
common /pak/ esevpak
common /pak/ ehevpak
!
#if defined transient_aerosol_emissions
      common /pak/ fbbcpak
      common /pak/ fbbcpal
      common /pak/ fairpak
      common /pak/ fairpal
#if defined emists
      common /pak/  sairpak
      common /pak/  ssfcpak
      common /pak/  sbiopak
      common /pak/  sshipak
      common /pak/  sstkpak
      common /pak/  sfirpak
      common /pak/  sairpal
      common /pak/  ssfcpal
      common /pak/  sbiopal
      common /pak/  sshipal
      common /pak/  sstkpal
      common /pak/  sfirpal
      common /pak/  oairpak
      common /pak/  osfcpak
      common /pak/  obiopak
      common /pak/  oshipak
      common /pak/  ostkpak
      common /pak/  ofirpak
      common /pak/  oairpal
      common /pak/  osfcpal
      common /pak/  obiopal
      common /pak/  oshipal
      common /pak/  ostkpal
      common /pak/  ofirpal
      common /pak/  bairpak
      common /pak/  bsfcpak
      common /pak/  bbiopak
      common /pak/  bshipak
      common /pak/  bstkpak
      common /pak/  bfirpak
      common /pak/  bairpal
      common /pak/  bsfcpal
      common /pak/  bbiopal
      common /pak/  bshipal
      common /pak/  bstkpal
      common /pak/  bfirpal
#endif
#endif
#if (defined(pla) && defined(pfrc))
      common /pak/  amldfpak
      common /pak/  amldfpal
      common /pak/  reamfpak
      common /pak/  reamfpal
      common /pak/  veamfpak
      common /pak/  veamfpal
      common /pak/  fr1fpak
      common /pak/  fr1fpal
      common /pak/  fr2fpak
      common /pak/  fr2fpal
      common /pak/  ssldfpak
      common /pak/  ssldfpal
      common /pak/  ressfpak
      common /pak/  ressfpal
      common /pak/  vessfpak
      common /pak/  vessfpal
      common /pak/  dsldfpak
      common /pak/  dsldfpal
      common /pak/  redsfpak
      common /pak/  redsfpal
      common /pak/  vedsfpak
      common /pak/  vedsfpal
      common /pak/  bcldfpak
      common /pak/  bcldfpal
      common /pak/  rebcfpak
      common /pak/  rebcfpal
      common /pak/  vebcfpak
      common /pak/  vebcfpal
      common /pak/  ocldfpak
      common /pak/  ocldfpal
      common /pak/  reocfpak
      common /pak/  reocfpal
      common /pak/  veocfpak
      common /pak/  veocfpal
      common /pak/  zcdnfpak
      common /pak/  zcdnfpal
      common /pak/  bcicfpak
      common /pak/  bcicfpal
      common /pak/  bcdpfpak
      common /pak/  bcdpfpal
#endif
! The following are required for gas-phase chemistry
  common /pak/ ssadpak
  common /pak/ ssadpal
  common /pak/ wflxpak
  common /pak/ schmpak
  common /pak/ vddppak
  common /pak/ vdsfpak
  common /pak/ sfempak
  common /pak/ sfempal
  common /pak/ acempak
  common /pak/ acempal
  common /pak/ elnipak
  common /pak/ elcgpak
  common /pak/ elccpak
  common /pak/ chdgpak
  common /pak/ csadpak
  common /pak/ avsppak
  common /pak/ sfsapak
  common /pak/ sfsapal
  common /pak/ chltpak
  common /pak/ chlspak
  common /pak/ cmhfpak
  common /pak/ clifpak
!
!     * general tracer arrays.
!
common /pak/ xfspak
common /pak/ xsfxpak
common /pak/ xsfxpal
common /pak/ xsrfpak
common /pak/ xsrfpal
common /pak/ xtpfpam
common /pak/ xtphpam
common /pak/ xtptpam
common /pak/ xtvipas
common /pak/ xtvipak
common /pak/ xtvipam
common /pak/ xwf0pal
common /pak/ xwfmpal
!
!     * land surface scheme arrays.
!
common /pak/ alicpat
common /pak/ alvcpat
common /pak/ claypat
common /pak/ cmaspat
common /pak/ dzgpak
common /pak/ fcanpat
common /pak/ gflxpak
common /pak/ hfcgpak
common /pak/ hmfgpak
common /pak/ lamnpat
common /pak/ lamxpat
common /pak/ lnz0pat
common /pak/ orgmpat
common /pak/ porgpak
common /pak/ fcappak
common /pak/ dlzwpat
common /pak/ porgpat
common /pak/ thfcpat
common /pak/ thlwpat
common /pak/ thrpat
common /pak/ thmpat
common /pak/ bipat
common /pak/ psispat
common /pak/ grkspat
common /pak/ thrapat
common /pak/ hcpspat
common /pak/ tcspat
common /pak/ psiwpat
common /pak/ zbtwpat
common /pak/ isndpat
common /pak/ qfvgpak
common /pak/ rootpat
common /pak/ sandpat
common /pak/ tgpak
common /pak/ tgpat
common /pak/ thicpat
common /pak/ thlqpat
common /pak/ wgfpak
common /pak/ wglpak
!
common /pak/ anpak
common /pak/ anpat
common /pak/ dpthpak
common /pak/ dpthpat
common /pak/ algdvpat
common /pak/ algdnpat
common /pak/ algwvpat
common /pak/ algwnpat
common /pak/ igdrpat
common /pak/ drnpat
common /pak/ drpak
common /pak/ flggpak
common /pak/ flgnpak
common /pak/ flgvpak
common /pak/ fnlapak
common /pak/ fnpak
common /pak/ fnpat
common /pak/ fsggpak
common /pak/ fsgnpak
common /pak/ fsgvpak
common /pak/ fvgpak
common /pak/ fvnpak
common /pak/ gapak
common /pak/ gsnopak
common /pak/ hblpak
common /pak/ hfcnpak
common /pak/ hfcvpak
common /pak/ hflgpak
common /pak/ hflnpak
common /pak/ hflvpak
common /pak/ hfsgpak
common /pak/ hfsnpak
common /pak/ hfsvpak
common /pak/ hmfnpak
common /pak/ hmfvpak
common /pak/ mvpak
common /pak/ ilmopak
common /pak/ ilmopal
common /pak/ mvpat
common /pak/ pcpnpak
common /pak/ petpak
common /pak/ pivfpak
common /pak/ pivlpak
common /pak/ pigpak
common /pak/ pinpak
common /pak/ qfgpak
common /pak/ qfnpak
common /pak/ qfvfpak
common /pak/ qfvlpak
common /pak/ rhonpak
common /pak/ rhonpat
common /pak/ rofbpak
common /pak/ refpak
common /pak/ refpat
common /pak/ bcsnpak
common /pak/ bcsnpat
common /pak/ rofnpak
common /pak/ rofopak
common /pak/ rofopal
common /pak/ rofpak
common /pak/ rofpal
common /pak/ rofspak
common /pak/ rofvpak
common /pak/ rovgpak
common /pak/ skygpak
common /pak/ skynpak
common /pak/ smltpak
common /pak/ socipat
common /pak/ tbaspak
common /pak/ tbaspat
common /pak/ tnpak
common /pak/ tnpat
common /pak/ ttpak
common /pak/ ttpat
common /pak/ tvpak
common /pak/ tvpat
common /pak/ uepak
common /pak/ uepal
common /pak/ wtabpak
common /pak/ wtrgpak
common /pak/ wtrnpak
common /pak/ wtrvpak
common /pak/ wvfpak
common /pak/ wvfpat
common /pak/ wvlpak
common /pak/ wvlpat
common /pak/ znpak
common /pak/ depbpak
common /pak/ tpndpat
common /pak/ zpndpak
common /pak/ zpndpat
common /pak/ tavpat
common /pak/ qavpat
common /pak/ wsnopak
common /pak/ wsnopat

common /pak/ farepat
common /pak/ tsfspat
!
! * ctem related variables
!
common /pak/ cfcanpat
common /pak/ calvcpat
common /pak/ calicpat

common /pak/ zolncpat
common /pak/ cmascpat
common /pak/ rmatcpat
common /pak/ rtctmpat

common /pak/ ailcpat
common /pak/ paicpat
common /pak/ slaicpat
common /pak/ fcancpat
common /pak/ todfcpat
common /pak/ ailcgpat
common /pak/ slaipat
common /pak/ co2cg1pat
common /pak/ co2cg2pat
common /pak/ co2cs1pat
common /pak/ co2cs2pat
common /pak/ ancgptl
common /pak/ ancsptl
common /pak/ rmlcgptl
common /pak/ rmlcsptl
common /pak/ fsnowptl
common /pak/ tcanoptl
common /pak/ tcansptl
common /pak/ taptl
common /pak/ cfluxcspat
common /pak/ cfluxcgpat

common /pak/ tbarptl
common /pak/ tbarcptl
common /pak/ tbarcsptl
common /pak/ tbargptl
common /pak/ tbargsptl
common /pak/ thliqcptl
common /pak/ thliqgptl
common /pak/ thicecptl
!
!* invariant.
!
#if defined agcm_classic
  common /pak/ wetfpat
  common /pak/ wetspat
#else
  common /pak/ wetfpak
  common /pak/ wetspak
#endif
common /pak/ lghtpak

#if defined agcm_classic
  common /pak/ soilcmaspat
  common /pak/ litrmasspat
  common /pak/ maxAnnualActLyrpat
  common /pak/ anndefctpat
  common /pak/ annpcppat
  common /pak/ ariditypat
  common /pak/ annsrplspat
  common /pak/ bnf_antpat
  common /pak/ bnf_natpat
  common /pak/ gleafmas_nspat
  common /pak/ gleafmas_spat
  common /pak/ litrmsmosspat
  common /pak/ Cmossmaspat
  common /pak/ peatSoilCpat
  common /pak/ rootmass_nspat
  common /pak/ rootmass_spat
  common /pak/ stemmass_nspat
  common /pak/ stemmass_spat
  common /pak/ defctmonpat
  common /pak/ dmosspat
  common /pak/ dry_season_lengthpat
  common /pak/ gdd5pat
  common /pak/ colddays_harvestpat
  common /pak/ colddays_leaffallpat
  common /pak/ flhrloss_nspat
  common /pak/ flhrloss_spat
  common /pak/ lygleafmasmaxpat
  common /pak/ lyrootmassmaxpat
  common /pak/ lystemmassmaxpat
  common /pak/ ipeatlandpat
  common /pak/ nbleafmaspat
  common /pak/ ngleafmas_nspat 
  common /pak/ ngleafmas_spat
  common /pak/ nlitrmasspat
  common /pak/ nh4_masspat
  common /pak/ no3_masspat
  common /pak/ nrootmass_nspat
  common /pak/ nrootmass_spat
  common /pak/ soilnmaspat
  common /pak/ nstemmass_nspat
  common /pak/ nstemmass_spat
  common /pak/ srplsmonpat
  common /pak/ tracerBLeafMasspat
  common /pak/ tcoldmpat
  common /pak/ tracerGLeafMasspat
  common /pak/ tracerLitrMasspat
  common /pak/ tracerMossLitrMasspat
  common /pak/ tracerMossCMasspat
  common /pak/ tracerRootMasspat
  common /pak/ tracerSoilCMasspat
  common /pak/ tracerStemMasspat
  common /pak/ twarmmpat
#else
  common /pak/ soilcpat
  common /pak/ litrcpat
  common /pak/ rootcpat
  common /pak/ stemcpat
  common /pak/ gleafcpat
  common /pak/ fallhpat
  common /pak/ tempcpat
#endif

common /pak/ bleafcpat
common /pak/ posphpat
common /pak/ leafspat
common /pak/ growtpat
common /pak/ lastrpat
common /pak/ lastspat
common /pak/ thisylpat
common /pak/ stemhpat
common /pak/ roothpat
common /pak/ ailcbpat
common /pak/ bmasvpat
common /pak/ veghpat
common /pak/ rootdpat
!
common /pak/ prefpat
common /pak/ newfpat
!
common /pak/ cvegpat
common /pak/ cdebpat
common /pak/ chumpat
common /pak/ fcolpat
!
common /pak/ cvegpak
common /pak/ cdebpak
common /pak/ chumpak
common /pak/ claipak
common /pak/ cfnppak
common /pak/ cfnepak
common /pak/ cfrvpak
common /pak/ cfgppak
common /pak/ cfnbpak
common /pak/ cffvpak
common /pak/ cffdpak
common /pak/ cflvpak
common /pak/ cfldpak
common /pak/ cflhpak
common /pak/ cbrnpak
common /pak/ cfrhpak
common /pak/ cfhtpak
common /pak/ cflfpak
common /pak/ cfrdpak
common /pak/ cfrgpak
common /pak/ cfrmpak
common /pak/ cvglpak
common /pak/ cvgspak
common /pak/ cvgrpak
common /pak/ cfnlpak
common /pak/ cfnspak
common /pak/ cfnrpak
common /pak/ ch4hpak
common /pak/ ch4npak
common /pak/ wfrapak
common /pak/ cw1dpak
common /pak/ cw2dpak
common /pak/ fcolpak
common /pak/ curfpak
!
common /pak/ brfrpak
common /pak/ c3crpak
common /pak/ c4crpak
common /pak/ crpfpak
common /pak/ c3grpak
common /pak/ c4grpak
common /pak/ grsfpak
common /pak/ bdtfpak
common /pak/ betfpak
common /pak/ ndtfpak
common /pak/ netfpak
common /pak/ treepak
common /pak/ vegfpak
common /pak/ c3pfpak
common /pak/ c4pfpak
common /pak/ clndpak
!
common /pak/ cfgppal
common /pak/ cfrvpal
common /pak/ cfrhpal
common /pak/ cfrdpal
#if defined explvol
      common /pak/ vtaupak
      common /pak/ vtaupal
      common /pak/ sw_ext_sa_pak
      common /pak/ sw_ext_sa_pal
      common /pak/ sw_ssa_sa_pak
      common /pak/ sw_ssa_sa_pal
      common /pak/ sw_g_sa_pak
      common /pak/ sw_g_sa_pal
      common /pak/ lw_ext_sa_pak
      common /pak/ lw_ext_sa_pal
      common /pak/ lw_ssa_sa_pak
      common /pak/ lw_ssa_sa_pal
      common /pak/ lw_g_sa_pak
      common /pak/ lw_g_sa_pal
      common /pak/ w055_ext_sa_pak
      common /pak/ w055_ext_sa_pal
      common /pak/ w055_vtau_sa_pak
      common /pak/ w055_vtau_sa_pal
      common /pak/ w055_ext_gcm_sa_pak
      common /pak/ w055_ext_gcm_sa_pal
      common /pak/ w110_ext_sa_pak
      common /pak/ w110_ext_sa_pal
      common /pak/ w110_vtau_sa_pak
      common /pak/ w110_vtau_sa_pal
      common /pak/ w110_ext_gcm_sa_pak
      common /pak/ w110_ext_gcm_sa_pal
      common /pak/ pressure_sa_pak
      common /pak/ pressure_sa_pal
      common /pak/ troppak
      common /pak/ troppal
#endif      

common /pak/ spotpak
common /pak/ st01pak
common /pak/ st02pak
common /pak/ st03pak
common /pak/ st04pak
common /pak/ st06pak
common /pak/ st13pak
common /pak/ st14pak
common /pak/ st15pak
common /pak/ st16pak
common /pak/ st17pak
common /pak/ suz0pak
common /pak/ suz0pal
common /pak/ pdsfpak
common /pak/ pdsfpal
#if defined (xtradust)
      common /pak/ duwdpak
      common /pak/ dustpak
      common /pak/ duthpak
      common /pak/ usmkpak
      common /pak/ fallpak
      common /pak/ fa10pak
      common /pak/ fa2pak
      common /pak/ fa1pak
      common /pak/ gustpak
      common /pak/ zspdpak
      common /pak/ vgfrpak
      common /pak/ smfrpak
#endif

#if defined rad_flux_profs
! note that for vertical profiles
! level 1 is the top of atmosphere
! level 2 is the top of the model
! level ilev+2 is the surface
      common /pak/ fsaupak
      common /pak/ fsadpak
      common /pak/ flaupak
      common /pak/ fladpak
      common /pak/ fscupak
      common /pak/ fscdpak
      common /pak/ flcupak
      common /pak/ flcdpak
#endif
common /pak/ fsaupal
common /pak/ fsadpal
common /pak/ flaupal
common /pak/ fladpal
common /pak/ fscupal
common /pak/ fscdpal
common /pak/ flcupal
common /pak/ flcdpal

#if defined radforce
      common /pak/ fsaupak_r
      common /pak/ fsadpak_r
      common /pak/ flaupak_r
      common /pak/ fladpak_r
      common /pak/ fscupak_r
      common /pak/ fscdpak_r
      common /pak/ flcupak_r
      common /pak/ flcdpak_r

      common /pak/ fsaupal_r
      common /pak/ fsadpal_r
      common /pak/ flaupal_r
      common /pak/ fladpal_r
      common /pak/ fscupal_r
      common /pak/ fscdpal_r
      common /pak/ flcupal_r
      common /pak/ flcdpal_r

      common /pak/ rdtpak_r
      common /pak/ rdtpal_r
      common /pak/ rdtpam_r
      common /pak/ hrspak_r
      common /pak/ hrlpak_r
      common /pak/ hrscpak_r
      common /pak/ hrlcpak_r
      common /pak/ csbpal_r
      common /pak/ fsgpal_r
      common /pak/ fsspal_r
      common /pak/ fsscpal_r
      common /pak/ clbpal_r
      common /pak/ flgpal_r
      common /pak/ fdlpal_r
      common /pak/ fdlcpal_r
      common /pak/ fsrpal_r
      common /pak/ fsrcpal_r
      common /pak/ fsopal_r
      common /pak/ olrpal_r
      common /pak/ olrcpal_r
      common /pak/ fslopal_r
      common /pak/ csbpat_r
      common /pak/ clbpat_r
      common /pak/ fsgpat_r
      common /pak/ flgpat_r
      common /pak/ kthpal
#endif
#if defined tprhs
!
!     * tprhs defined
      common /pak/ ttppak
#endif
#if defined qprhs
!
!     * qprhs defined
      common /pak/ qtppak
#endif
#if defined uprhs
!
!     * uprhs defined
      common /pak/ utppak
#endif
#if defined vprhs
!
!     * vprhs defined
      common /pak/ vtppak
#endif
#if defined qconsav
!
!     * qconsav defined
      common /pak/ qaddpak
      common /pak/ qtphpak
      common /pak/ qtpfpak
#endif
#if defined tprhsc
!
!     * tprhsc defined
      common /pak/ ttpcpak
      common /pak/ ttpkpak
      common /pak/ ttpmpak
      common /pak/ ttpppak
      common /pak/ ttpvpak
#endif
#if (defined (tprhsc) || defined (radforce))
      common /pak/ ttplpak
      common /pak/ ttpspak
      common /pak/ ttscpak
      common /pak/ ttlcpak
#endif
#if defined qprhsc
!
!     * qprhsc defined
      common /pak/ qtpcpak
      common /pak/ qtpmpak
      common /pak/ qtpppak
      common /pak/ qtpvpak
#endif
#if defined uprhsc
!
!     * uprhsc defined
      common /pak/ utpcpak
      common /pak/ utpgpak
      common /pak/ utpnpak
      common /pak/ utpspak
      common /pak/ utpvpak
#endif
#if defined vprhsc
!
!     * vprhsc defined
      common /pak/ vtpcpak
      common /pak/ vtpgpak
      common /pak/ vtpnpak
      common /pak/ vtpspak
      common /pak/ vtpvpak
#endif
#if defined xconsav
!
!     * xconsav defined
      common /pak/ xaddpak
      common /pak/ xtphpak
      common /pak/ xtpfpak
#endif
#if defined xprhs
!
!     * xprhs defined
      common /pak/ xtppak
#endif
#if defined xprhsc
!
!     * xprhsc defined
      common /pak/ xtpcpak
      common /pak/ xtpmpak
      common /pak/ xtpppak
      common /pak/ xtpvpak

#endif
#if defined xtraconv
!
!     * xtraconv defined
!
      common /pak/ bcdpak
      common /pak/ bcspak
      common /pak/ capepak
      common /pak/ cdcbpak
      common /pak/ cinhpak
      common /pak/ cscbpak
      common /pak/ dmcpak
      common /pak/ dmcdpak
      common /pak/ dmcupak
      common /pak/ smcpak
      common /pak/ tcdpak
      common /pak/ tcspak
#endif
#if defined xtrachem
!
      common /pak/ dd4pak
      common /pak/ dox4pak
      common /pak/ doxdpak
      common /pak/ esdpak
      common /pak/ esfspak
      common /pak/ eaispak
      common /pak/ estspak
      common /pak/ efispak
      common /pak/ esfbpak
      common /pak/ eaibpak
      common /pak/ estbpak
      common /pak/ efibpak
      common /pak/ esfopak
      common /pak/ eaiopak
      common /pak/ estopak
      common /pak/ efiopak
      common /pak/ edslpak
      common /pak/ edsopak
      common /pak/ esvcpak
      common /pak/ esvepak
      common /pak/ noxdpak
      common /pak/ wdd4pak
      common /pak/ wdl4pak
      common /pak/ wds4pak
#ifndef pla
      common /pak/ dddpak
      common /pak/ ddbpak
      common /pak/ ddopak
      common /pak/ ddspak
      common /pak/ wdldpak
      common /pak/ wdlbpak
      common /pak/ wdlopak
      common /pak/ wdlspak
      common /pak/ wdddpak
      common /pak/ wddbpak
      common /pak/ wddopak
      common /pak/ wddspak
      common /pak/ wdsdpak
      common /pak/ wdsbpak
      common /pak/ wdsopak
      common /pak/ wdsspak
      common /pak/ dd6pak
      common /pak/ phdpak
      common /pak/ phlpak
      common /pak/ phspak
      common /pak/ sdhppak
      common /pak/ sdo3pak
      common /pak/ slhppak
      common /pak/ slo3pak
      common /pak/ sshppak
      common /pak/ sso3pak
      common /pak/ wdd6pak
      common /pak/ wdl6pak
      common /pak/ wds6pak
#endif
#endif
#if (defined(pla) && defined(pam))
      common /pak/ ssldpak
      common /pak/ resspak
      common /pak/ vesspak
      common /pak/ dsldpak
      common /pak/ redspak
      common /pak/ vedspak
      common /pak/ bcldpak
      common /pak/ rebcpak
      common /pak/ vebcpak
      common /pak/ ocldpak
      common /pak/ reocpak
      common /pak/ veocpak
      common /pak/ amldpak
      common /pak/ reampak
      common /pak/ veampak
      common /pak/ fr1pak
      common /pak/ fr2pak
      common /pak/ zcdnpak
      common /pak/ bcicpak
      common /pak/ oednpak
      common /pak/ oercpak
      common /pak/ oidnpak
      common /pak/ oircpak
      common /pak/ svvbpak
      common /pak/ psvvpak
      common /pak/ svmbpak
      common /pak/ svcbpak
      common /pak/ qnvbpak
      common /pak/ qnmbpak
      common /pak/ qncbpak
      common /pak/ qsvbpak
      common /pak/ qsmbpak
      common /pak/ qscbpak
      common /pak/ qgvbpak
      common /pak/ qgmbpak
      common /pak/ qgcbpak
      common /pak/ qdvbpak
      common /pak/ qdmbpak
      common /pak/ qdcbpak
      common /pak/ devbpak
      common /pak/ pdevpak
      common /pak/ dembpak
      common /pak/ decbpak
      common /pak/ divbpak
      common /pak/ pdivpak
      common /pak/ dimbpak
      common /pak/ dicbpak
      common /pak/ revbpak
      common /pak/ prevpak
      common /pak/ rembpak
      common /pak/ recbpak
      common /pak/ rivbpak
      common /pak/ privpak
      common /pak/ rimbpak
      common /pak/ ricbpak
      common /pak/ sulipak
      common /pak/ rsuipak
      common /pak/ vsuipak
      common /pak/ f1supak
      common /pak/ f2supak
      common /pak/ bclipak
      common /pak/ rbcipak
      common /pak/ vbcipak
      common /pak/ f1bcpak
      common /pak/ f2bcpak
      common /pak/ oclipak
      common /pak/ rocipak
      common /pak/ vocipak
      common /pak/ f1ocpak
      common /pak/ f2ocpak
#if defined (xtrapla1)
      common /pak/ sncnpak
      common /pak/ ssunpak
      common /pak/ scndpak
      common /pak/ sgsppak
      common /pak/ ccnpak
      common /pak/ cc02pak
      common /pak/ cc04pak
      common /pak/ cc08pak
      common /pak/ cc16pak
      common /pak/ ccnepak
      common /pak/ acaspak
      common /pak/ acoapak
      common /pak/ acbcpak
      common /pak/ acsspak
      common /pak/ acmdpak
      common /pak/ ntpak
      common /pak/ n20pak
      common /pak/ n50pak
      common /pak/ n100pak
      common /pak/ n200pak
      common /pak/ wtpak
      common /pak/ w20pak
      common /pak/ w50pak
      common /pak/ w100pak
      common /pak/ w200pak
      common /pak/ rcripak
      common /pak/ supspak
      common /pak/ henrpak
      common /pak/ o3frpak
      common /pak/ h2o2frpak
      common /pak/ wparpak
      common /pak/ pm25pak
      common /pak/ pm10pak
      common /pak/ dm25pak
      common /pak/ dm10pak
      common /pak/ vncnpak
      common /pak/ vasnpak
      common /pak/ vscdpak
      common /pak/ vgsppak
      common /pak/ voaepak
      common /pak/ vbcepak
      common /pak/ vasepak
      common /pak/ vmdepak
      common /pak/ vssepak
      common /pak/ voawpak
      common /pak/ vbcwpak
      common /pak/ vaswpak
      common /pak/ vmdwpak
      common /pak/ vsswpak
      common /pak/ voadpak
      common /pak/ vbcdpak
      common /pak/ vasdpak
      common /pak/ vmddpak
      common /pak/ vssdpak
      common /pak/ voagpak
      common /pak/ vbcgpak
      common /pak/ vasgpak
      common /pak/ vmdgpak
      common /pak/ vssgpak
      common /pak/ voacpak
      common /pak/ vbccpak
      common /pak/ vascpak
      common /pak/ vmdcpak
      common /pak/ vsscpak
      common /pak/ vasipak
      common /pak/ vas1pak
      common /pak/ vas2pak
      common /pak/ vas3pak
      common /pak/ vccnpak
      common /pak/ vcnepak
#endif
#if defined (xtrapla2)
      common /pak/ cornpak
      common /pak/ cormpak
      common /pak/ rsn1pak
      common /pak/ rsm1pak
      common /pak/ rsn2pak
      common /pak/ rsm2pak
      common /pak/ rsn3pak
      common /pak/ rsm3pak
      common /pak/ sdnupak
      common /pak/ sdmapak
      common /pak/ sdacpak
      common /pak/ sdcopak
      common /pak/ sssnpak
      common /pak/ smdnpak
      common /pak/ sianpak
      common /pak/ sssmpak
      common /pak/ smdmpak
      common /pak/ sewmpak
      common /pak/ ssumpak
      common /pak/ socmpak
      common /pak/ sbcmpak
      common /pak/ siwmpak
      common /pak/ sdvlpak
      common /pak/ vrn1pak
      common /pak/ vrm1pak
      common /pak/ vrn2pak
      common /pak/ vrm2pak
      common /pak/ vrn3pak
      common /pak/ vrm3pak
      common /pak/ defapak
      common /pak/ defcpak
      common /pak/ dmacpak
      common /pak/ dmcopak
      common /pak/ dnacpak
      common /pak/ dncopak
      common /pak/ defxpak
      common /pak/ defnpak
      common /pak/ tnsspak
      common /pak/ tnmdpak
      common /pak/ tniapak
      common /pak/ tmsspak
      common /pak/ tmmdpak
      common /pak/ tmocpak
      common /pak/ tmbcpak
      common /pak/ tmsppak
      common /pak/ snsspak
      common /pak/ snmdpak
      common /pak/ sniapak
      common /pak/ smsspak
      common /pak/ smmdpak
      common /pak/ smocpak
      common /pak/ smbcpak
      common /pak/ smsppak
      common /pak/ siwhpak
      common /pak/ sewhpak
#endif
#endif

      common /pak/ cndpal
      common /pak/ deppal
      common /pak/ rainpal
      common /pak/ snowpal
      
#if defined xtrals
      common /pak/ aggpak
      common /pak/ autpak
      common /pak/ cndpak
      common /pak/ deppak
      common /pak/ evppak
      common /pak/ frhpak
      common /pak/ frkpak
      common /pak/ frspak
      common /pak/ mltipak
      common /pak/ mltspak
      common /pak/ raclpak
      common /pak/ rainpak
      common /pak/ sacipak
      common /pak/ saclpak
      common /pak/ snowpak
      common /pak/ subpak
      common /pak/ sedipak
      common /pak/ rliqpak
      common /pak/ ricepak
      common /pak/ rlncpak
      common /pak/ cliqpak
      common /pak/ cicepak

      common /pak/ rliqpal
      common /pak/ ricepal
      common /pak/ rlncpal
      common /pak/ cliqpal
      common /pak/ cicepal
!
      common /pak/ vaggpak
      common /pak/ vautpak
      common /pak/ vcndpak
      common /pak/ vdeppak
      common /pak/ vevppak
      common /pak/ vfrhpak
      common /pak/ vfrkpak
      common /pak/ vfrspak
      common /pak/ vmlipak
      common /pak/ vmlspak
      common /pak/ vrclpak
      common /pak/ vscipak
      common /pak/ vsclpak
      common /pak/ vsubpak
      common /pak/ vsedipak
      common /pak/ reliqpak
      common /pak/ reicepak
      common /pak/ cldliqpak
      common /pak/ cldicepak
      common /pak/ ctlncpak
      common /pak/ cllncpak

      common /pak/ reliqpal
      common /pak/ reicepal
      common /pak/ cldliqpal
      common /pak/ cldicepal
      common /pak/ ctlncpal
      common /pak/ cllncpal
#endif
#if defined use_cosp
! cosp input
      common /pak/ rmixpak
      common /pak/ smixpak
      common /pak/ rrefpak
      common /pak/ srefpak
#endif
#if defined (aodpth)
!
!     exxx: extinction
!     odxx: optical depth
!     ofxx: fine mode optical depth (bulk), of06: angstrom coefficient (pla)
!     abxx: absorption
!
!     xxbx: at band 1
!     xxsx: at 550 nm
!
!     xxx1: so4,
!     xxx2: ss,
!     xxx3: du,
!     xxx4: bc,
!     xxx5: pom
!     xxxt: total
!
      common /pak/ exb1pak
      common /pak/ exb2pak
      common /pak/ exb3pak
      common /pak/ exb4pak
      common /pak/ exb5pak
      common /pak/ exbtpak
      common /pak/ odb1pak
      common /pak/ odb2pak
      common /pak/ odb3pak
      common /pak/ odb4pak
      common /pak/ odb5pak
      common /pak/ odbtpak
      common /pak/ odbvpak
      common /pak/ ofb1pak
      common /pak/ ofb2pak
      common /pak/ ofb3pak
      common /pak/ ofb4pak
      common /pak/ ofb5pak
      common /pak/ ofbtpak
      common /pak/ abb1pak
      common /pak/ abb2pak
      common /pak/ abb3pak
      common /pak/ abb4pak
      common /pak/ abb5pak
      common /pak/ abbtpak
!
      common /pak/ exb1pal
      common /pak/ exb2pal
      common /pak/ exb3pal
      common /pak/ exb4pal
      common /pak/ exb5pal
      common /pak/ exbtpal
      common /pak/ odb1pal
      common /pak/ odb2pal
      common /pak/ odb3pal
      common /pak/ odb4pal
      common /pak/ odb5pal
      common /pak/ odbtpal
      common /pak/ odbvpal
      common /pak/ ofb1pal
      common /pak/ ofb2pal
      common /pak/ ofb3pal
      common /pak/ ofb4pal
      common /pak/ ofb5pal
      common /pak/ ofbtpal
      common /pak/ abb1pal
      common /pak/ abb2pal
      common /pak/ abb3pal
      common /pak/ abb4pal
      common /pak/ abb5pal
      common /pak/ abbtpal
!
      common /pak/ exs1pak
      common /pak/ exs2pak
      common /pak/ exs3pak
      common /pak/ exs4pak
      common /pak/ exs5pak
      common /pak/ exstpak
      common /pak/ ods1pak
      common /pak/ ods2pak
      common /pak/ ods3pak
      common /pak/ ods4pak
      common /pak/ ods5pak
      common /pak/ odstpak
      common /pak/ odsvpak
      common /pak/ ofs1pak
      common /pak/ ofs2pak
      common /pak/ ofs3pak
      common /pak/ ofs4pak
      common /pak/ ofs5pak
      common /pak/ ofstpak
      common /pak/ abs1pak
      common /pak/ abs2pak
      common /pak/ abs3pak
      common /pak/ abs4pak
      common /pak/ abs5pak
      common /pak/ abstpak
!
      common /pak/ exs1pal
      common /pak/ exs2pal
      common /pak/ exs3pal
      common /pak/ exs4pal
      common /pak/ exs5pal
      common /pak/ exstpal
      common /pak/ ods1pal
      common /pak/ ods2pal
      common /pak/ ods3pal
      common /pak/ ods4pal
      common /pak/ ods5pal
      common /pak/ odstpal
      common /pak/ odsvpal
      common /pak/ ofs1pal
      common /pak/ ofs2pal
      common /pak/ ofs3pal
      common /pak/ ofs4pal
      common /pak/ ofs5pal
      common /pak/ ofstpal
      common /pak/ abs1pal
      common /pak/ abs2pal
      common /pak/ abs3pal
      common /pak/ abs4pal
      common /pak/ abs5pal
      common /pak/ abstpal
!
#endif
#if defined x01
      common /pak/ x01pak
#endif
#if defined x02
      common /pak/ x02pak
#endif
#if defined x03
      common /pak/ x03pak
#endif
#if defined x04
      common /pak/ x04pak
#endif
#if defined x05
      common /pak/ x05pak
#endif
#if defined x06
      common /pak/ x06pak
#endif
#if defined x07
      common /pak/ x07pak
#endif
#if defined x08
      common /pak/ x08pak
#endif
#if defined x09
      common /pak/ x09pak
#endif

save
 real :: ygwogrd
 real :: ygwsgrd
 real :: yswigrd
 real :: yswogrd
 real :: yswsgrd
 real :: ydepgrd
 real :: rvelgrd
 real :: foulgrd
#if defined agcm_river_routing
!
!     * river routing fields passed through restart.
!     * note !! ! THESE MAY ULTIMATELY CONVERTED TO "PAK" FIELDS
!     *         at some point.
!
      common /grdfull/ ygwogrd(lonsl + 1,nlat)
      common /grdfull/ ygwsgrd(lonsl + 1,nlat)
      common /grdfull/ yswogrd(lonsl + 1,nlat)
      common /grdfull/ yswsgrd(lonsl + 1,nlat)
      common /grdfull/ yswigrd(lonsl + 1,nlat)
      common /grdfull/ ydepgrd(lonsl + 1,nlat)
!
!     * river routing fields saved to history file.
!     * note !! ! THESE MAY ULTIMATELY CONVERTED TO "PAK" FIELDS
!     *         at some point.
!
      common /grdfull/ rvelgrd(lonsl + 1,nlat)
      common /grdfull/ foulgrd(lonsl + 1,nlat)
#endif
!
!     * river routing fields saved to history file **and**
!     * written to coupler.
!     * note !! ! THESE MAY ULTIMATELY CONVERTED TO "PAK" FIELDS
!     *         at some point.
!
 real :: rivogrd
common /grdfull/ rivogrd(lonsl + 1,nlat)
save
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

end module compak

