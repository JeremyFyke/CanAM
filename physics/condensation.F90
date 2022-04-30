!>\file condensation.F90
!>\brief Cloud microphysics
!!
!! @author
!
 module condensation_mod

 implicit none

 public :: condensation

 contains
 subroutine condensation(phys_arrays, throw, qrow, xrow, pressg, tfrow, hrow, zclf,    &
                         qlwc, qiwc, qc, rhc, dshj, shj, shtj, dzth, snow, rainls,     &
                         qcwvar, zfevap, zmratep, zfsnow, zmlwc, zfrain, zfsubl, zcdn, &
                         clrfr, clrfs, rmixrol, smixrol, rrefrol, srefrol, qtn, hmn,   &
                         il1, il2, lev, dtadv, ipam, saverad)
  use phys_arrays_mod,  only : phys_arrays_type
  use agcm_types_mod,   only : phys_options
  use psizes_19,        only : ilg, ilev, ntrac

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: ipam  !< Switch to use PAM or bulk aerosol scheme (0=bulk. 1=PAM) \f$[unitless]\f$
  real, intent(in) :: dtadv  !< Timestep for atmospheric model \f$[seconds]\f$
  real, intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$

  class(phys_arrays_type), intent(inout)         :: phys_arrays

  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow    !< Tracers concentration
  real, intent(in)   , dimension(ilg)            :: pressg  !< Surface pressure \f$[Pa]\f$
  real, intent(inout), dimension(ilg,ilev)       :: throw !< Temperature at mid-layer.
  real, intent(inout), dimension(ilg,ilev)       :: qrow !< Specific humidity
  real, intent(out)  , dimension(ilg,ilev)       :: hrow !<
  real, intent(in)   , dimension(ilg,ilev+1)     :: tfrow !< Temperature at interface.
  real, intent(out)  , dimension(ilg,ilev)       :: qiwc !<
  real, intent(out)  , dimension(ilg,ilev)       :: qlwc !<
  real, intent(out)  , dimension(ilg,ilev)       :: zclf !<
  real, intent(inout), dimension(ilg,ilev)       :: zcdn !<
  real, intent(out)  , dimension(ilg)            :: snow !<
  real, intent(out)  , dimension(ilg)            :: rainls !<
  real, intent(out)  , dimension(ilg,ilev)       :: qc !<
  real, intent(out)  , dimension(ilg,ilev)       :: rhc !<
  real, intent(out)  , dimension(ilg,ilev)       :: clrfr !<
  real, intent(out)  , dimension(ilg,ilev)       :: clrfs !<
  real, intent(out)  , dimension(ilg,ilev)       :: qcwvar !<
  real, intent(out)  , dimension(ilg,ilev)       :: zfevap !<
  real, intent(out)  , dimension(ilg,ilev)       :: zfrain !<
  real, intent(out)  , dimension(ilg,ilev)       :: zfsubl !<
  real, intent(out)  , dimension(ilg,ilev)       :: zfsnow !<
  real, intent(out)  , dimension(ilg,ilev)       :: zmlwc !<
  real, intent(out)  , dimension(ilg,ilev)       :: zmratep !<
  real, intent(out)  , dimension(ilg,ilev)       :: rmixrol !<
  real, intent(out)  , dimension(ilg,ilev)       :: smixrol !<
  real, intent(out)  , dimension(ilg,ilev)       :: rrefrol !<
  real, intent(out)  , dimension(ilg,ilev)       :: srefrol !<
  real, intent(out)  , dimension(ilg,ilev)       :: qtn !<
  real, intent(out)  , dimension(ilg,ilev)       :: hmn !<
  !
  !     * vertical levelling information.
  !
  real, intent(in),    dimension(ilg,ilev+1)     :: shtj !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)       :: shj  !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)       :: dshj !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)       :: dzth !< Thickness of thermodynamic layers in height coordinates \f$[m]\f$

  real,   dimension(ilg,ilev)         :: dqldt !<
!
!     * internal workspace for optional cloud microphysics output:
!       (xtrals CPP definition)
!
  real,   dimension(ilg,ilev)         :: aggrox !<
  real,   dimension(ilg,ilev)         :: autrox !<
  real,   dimension(ilg,ilev)         :: evprox !<
  real,   dimension(ilg,ilev)         :: frhrox !<
  real,   dimension(ilg,ilev)         :: frkrox !<
  real,   dimension(ilg,ilev)         :: frsrox !<
  real,   dimension(ilg,ilev)         :: mltirox !<
  real,   dimension(ilg,ilev)         :: mltsrox !<
  real,   dimension(ilg,ilev)         :: raclrox !<
  real,   dimension(ilg,ilev)         :: rainrox !<
  real,   dimension(ilg,ilev)         :: sacirox !<
  real,   dimension(ilg,ilev)         :: saclrox !<
  real,   dimension(ilg,ilev)         :: snowrox !<
  real,   dimension(ilg,ilev)         :: subrox !<
  real,   dimension(ilg,ilev)         :: sedirox !<
  real,   dimension(ilg,ilev)         :: cndrox !<
  real,   dimension(ilg,ilev)         :: deprox !<
  !
  real,   dimension(ilg,ilev)         :: tprow !<
  real,   dimension(ilg,ilev)         :: qprow !<
!
  integer :: il
  integer :: icosp
  integer :: jk
  integer :: lev1
  real    :: dtodt
  real    :: dqodt
  real    :: rcdt
  !
  !     * there must be no cloud within first "LEV1" layers for radiation
  !     * to work properly. this is defined in the "TOPLW" subroutine
  !     * called at the beginning of the model.
  !
  common /itoplw/ lev1
!
! Initilize to zero "right-hand side" terms that are sampled instantaneously.
! It is possible that they will not be computed unless the correct tendencies options
! are set which will cause problems for accumulation of these variables.
  if (phys_options%tprhsc) then
      tprow(il1:il2, 1:ilev) = throw(il1:il2, 1:ilev)
  else
      tprow(il1:il2, 1:ilev) = 0.0
  end if
!
  if (phys_options%qprhsc) then
      qprow(il1:il2, 1:ilev) =  qrow(il1:il2, 1:ilev)
  else
      qprow(il1:il2, 1:ilev) = 0.0
  end if
!
  if (phys_options%use_cosp) then
      icosp = 1
! zero work arrays
      do jk=1,ilev
         do il=il1,il2
            rmixrol(il,jk) = 0.0
            smixrol(il,jk) = 0.0
            rrefrol(il,jk) = 0.0
            srefrol(il,jk) = 0.0
         end do ! il
      end do  ! l
  else
      icosp = 0
  end if

  if (phys_options%pla) then
!
!     * overwrite emiprically-based cdnc by results from pla calculations.
!
     if (phys_options%pfrc .and. phys_options%cdncfrc) then
        zcdn=max(phys_arrays%zcdnfrow,1.e+06)
     else
        zcdn=max(phys_arrays%zcdnrow,1.e+06)
     end if
  end if
  !
  !     * restore dqldt from zdetrow prior to use in cond.
  !
  dqldt(il1:il2, 1:ilev) = phys_arrays%zdetrow(il1:il2, 1:ilev) / dtadv
  !
  !     * updating tfrow to be consistent with modified throw.
  !
  call cond11(xrow,throw,qrow,hrow,zclf,zcdn, &
              dshj,shj,shtj,rainls,snow,pressg,qlwc, &
              qiwc,tfrow,dqldt,zfevap,zmratep,zfsnow,zmlwc, &
              clrfr,zfrain,phys_arrays%cvarrow,phys_arrays%cvmcrow,phys_arrays%cvsgrow,&
              phys_arrays%pbltrow,qc,rhc, clrfs,zfsubl,qcwvar,phys_arrays%xlmrow, &
              phys_arrays%almcrow,phys_arrays%almxrow,&
              dtadv,ntrac,ilg,il1,il2,ilev,lev,ipam,icosp, &
              rmixrol,smixrol,rrefrol,srefrol, &
              aggrox,autrox,cndrox,deprox, &
              evprox,frhrox,frkrox,frsrox, &
              mltirox,mltsrox,raclrox,rainrox, &
              sacirox,saclrox,snowrox,subrox,sedirox,qtn,hmn)

  if (phys_options%canam_mach .or. phys_options%xtrals) then
     do jk=1,ilev
        do il=il1,il2
           phys_arrays%rainrol(il,jk) = rainrox(il,jk)
           phys_arrays%snowrol(il,jk) = snowrox(il,jk)
        enddo
     enddo
  end if

  if (phys_options%canam_mach) then
     do jk = 1, ilev
        do il = il1, il2
           phys_arrays%cndrol(il,jk) = cndrox(il,jk)
           phys_arrays%deprol(il,jk) = deprox(il,jk)
        end do
     end do
  end if
!
  if (phys_options%xtrals) then
!
!     * accumulate into diagnostic output arrays.
!
      do jk=1,ilev
      do il=il1,il2
        phys_arrays%aggrow (il,jk) = phys_arrays%aggrow (il,jk) + aggrox (il,jk)*saverad
        phys_arrays%autrow (il,jk) = phys_arrays%autrow (il,jk) + autrox (il,jk)*saverad
        phys_arrays%cndrow (il,jk) = phys_arrays%cndrow (il,jk) + cndrox (il,jk)*saverad
        phys_arrays%deprow (il,jk) = phys_arrays%deprow (il,jk) + deprox (il,jk)*saverad
        phys_arrays%evprow (il,jk) = phys_arrays%evprow (il,jk) + evprox (il,jk)*saverad
        phys_arrays%frhrow (il,jk) = phys_arrays%frhrow (il,jk) + frhrox (il,jk)*saverad
        phys_arrays%frkrow (il,jk) = phys_arrays%frkrow (il,jk) + frkrox (il,jk)*saverad
        phys_arrays%frsrow (il,jk) = phys_arrays%frsrow (il,jk) + frsrox (il,jk)*saverad
        phys_arrays%mltirow(il,jk) = phys_arrays%mltirow(il,jk) + mltirox(il,jk)*saverad
        phys_arrays%mltsrow(il,jk) = phys_arrays%mltsrow(il,jk) + mltsrox(il,jk)*saverad
        phys_arrays%raclrow(il,jk) = phys_arrays%raclrow(il,jk) + raclrox(il,jk)*saverad
        phys_arrays%rainrow(il,jk) = phys_arrays%rainrow(il,jk) + rainrox(il,jk)*saverad
        phys_arrays%sacirow(il,jk) = phys_arrays%sacirow(il,jk) + sacirox(il,jk)*saverad
        phys_arrays%saclrow(il,jk) = phys_arrays%saclrow(il,jk) + saclrox(il,jk)*saverad
        phys_arrays%snowrow(il,jk) = phys_arrays%snowrow(il,jk) + snowrox(il,jk)*saverad
        phys_arrays%subrow (il,jk) = phys_arrays%subrow (il,jk) + subrox (il,jk)*saverad
        phys_arrays%sedirow(il,jk) = phys_arrays%sedirow(il,jk) + sedirox(il,jk)*saverad
!
        phys_arrays%vaggrow(il) = phys_arrays%vaggrow(il) + dzth(il,jk)*aggrox (il,jk)*saverad
        phys_arrays%vautrow(il) = phys_arrays%vautrow(il) + dzth(il,jk)*autrox (il,jk)*saverad
        phys_arrays%vcndrow(il) = phys_arrays%vcndrow(il) + dzth(il,jk)*cndrox (il,jk)*saverad
        phys_arrays%vdeprow(il) = phys_arrays%vdeprow(il) + dzth(il,jk)*deprox (il,jk)*saverad
        phys_arrays%vevprow(il) = phys_arrays%vevprow(il) + dzth(il,jk)*evprox (il,jk)*saverad
        phys_arrays%vfrhrow(il) = phys_arrays%vfrhrow(il) + dzth(il,jk)*frhrox (il,jk)*saverad
        phys_arrays%vfrkrow(il) = phys_arrays%vfrkrow(il) + dzth(il,jk)*frkrox (il,jk)*saverad
        phys_arrays%vfrsrow(il) = phys_arrays%vfrsrow(il) + dzth(il,jk)*frsrox (il,jk)*saverad
        phys_arrays%vmlirow(il) = phys_arrays%vmlirow(il) + dzth(il,jk)*mltirox(il,jk)*saverad
        phys_arrays%vmlsrow(il) = phys_arrays%vmlsrow(il) + dzth(il,jk)*mltsrox(il,jk)*saverad
        phys_arrays%vrclrow(il) = phys_arrays%vrclrow(il) + dzth(il,jk)*raclrox(il,jk)*saverad
        phys_arrays%vscirow(il) = phys_arrays%vscirow(il) + dzth(il,jk)*sacirox(il,jk)*saverad
        phys_arrays%vsclrow(il) = phys_arrays%vsclrow(il) + dzth(il,jk)*saclrox(il,jk)*saverad
        phys_arrays%vsubrow(il) = phys_arrays%vsubrow(il) + dzth(il,jk)*subrox (il,jk)*saverad
        phys_arrays%vsedirow(il) = phys_arrays%vsedirow(il) + dzth(il,jk)*sedirox (il,jk)*saverad
      end do
      end do
  end if
  !
  rcdt  = 1./dtadv
  do jk = 1, ilev
    do il = il1, il2
      dtodt = (throw(il,jk)-tprow(il,jk))*rcdt
      dqodt = ( qrow(il,jk)-qprow(il,jk))*rcdt
      if (phys_options%tprhsc) then
         phys_arrays%ttpprow(il,jk) = phys_arrays%ttpprow(il,jk) + dtodt*saverad
      end if
      if (phys_options%qprhsc) then
          phys_arrays%qtpprow(il,jk) = phys_arrays%qtpprow(il,jk) + dqodt*saverad
      end if
      phys_arrays%ttpprol(il,jk) = dtodt
      phys_arrays%qtpprol(il,jk) = dqodt
    end do
  end do
  !
  !     * zero out liquid/ice and cloud amount in upper stratosphere.
  !
  qlwc(il1:il2, 1:lev1) = 0.0
  qiwc(il1:il2, 1:lev1) = 0.0
!
  return

  end subroutine condensation
 end module condensation_mod
