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
  use compar,    only : nrmfld, kextt, isdust, isdiag, isdnum
  use chem_params_mod, only: levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, nwflx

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

!
!     * river routing fields passed through restart.
!     * note !! ! THESE MAY ULTIMATELY CONVERTED TO "PAK" FIELDS
!     *         at some point.
!
    real :: ygwogrd(lonsl + 1,nlat)
    real :: ygwsgrd(lonsl + 1,nlat)
    real :: yswigrd(lonsl + 1,nlat)
    real :: yswogrd(lonsl + 1,nlat)
    real :: yswsgrd(lonsl + 1,nlat)
    real :: ydepgrd(lonsl + 1,nlat)
!
!     * river routing fields saved to history file.
!     * note !! ! THESE MAY ULTIMATELY CONVERTED TO "PAK" FIELDS
!     *         at some point.
!
    real :: rvelgrd(lonsl + 1,nlat)
    real :: foulgrd(lonsl + 1,nlat)
!
!     * river routing fields saved to history file **and**
!     * written to coupler.
!     * note !! ! THESE MAY ULTIMATELY CONVERTED TO "PAK" FIELDS
!     *         at some point.
!
    real :: rivogrd(lonsl + 1,nlat)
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
