!>\file aerosols_optics.F90
!>\brief Driver to evaluate aerosols optical properties for the radiative transfer
!!
!! @author
!
 module aerosols_optics_mod

 implicit none

 public :: aerosols_optics

 contains
 subroutine aerosols_optics(aerin, exta, exoma, exomga, fa, absa, rh, dp, dz,  &
                     switch_pla, isvaod, idimr, il1, il2, ilg, lay, &
                     exb2, exb3, exbt, odb2, odb3, odbt, ofb2, ofb3, ofbt, abb2, abb3, abbt, &
                     exs1, exs2, exs3, exs4, exs5, exst, ods1, ods2, ods3, ods4, ods5, odst, &
                     ofs1, ofs2, ofs3, ofs4, ofs5, ofst, abs1, abs2, abs3, abs4, abs5, abst, &
                     ecae, ecdu, ecss)

  use psizes_19,      only : nbs, nbl
  use agcm_types_mod, only : phys_options

  implicit none

  integer, intent(in) :: idimr
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: isvaod  !< Switch to save extra aerosol diagnostics (0 = don't save, 1 = save) \f$[unitless]\f$
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  logical, intent(in) :: switch_pla !< Switch to use PAM or bulk aerosol scheme \f$[unitless]\f$
  real, intent(in), dimension(ilg,lay,idimr) :: aerin !< Aerosol mixing ratio \f$[gram/gram]\f$
  real, intent(in), dimension(ilg,lay)       :: rh    !< Relative humidity \f$[\%]\f$
  real, intent(in), dimension(ilg,lay)       :: dp    !< Air mass path for a model layer (Pressure thickness/grav) \f$[m]\f$
  real, intent(in), dimension(ilg,lay)       :: dz    !< Layer thickness for thermodynamic layers \f$[m]\f$
  real, intent(out), dimension(ilg,lay,nbs)  :: exta   !< Aerosol shortwave extinction optical depth
  real, intent(out), dimension(ilg,lay,nbs)  :: exoma  !< Aerosol optical depth times SSA
  real, intent(out), dimension(ilg,lay,nbs)  :: exomga !< Aerosol optical depth times asymmetry factor
  real, intent(out), dimension(ilg,lay,nbs)  :: fa     !<
  real, intent(out), dimension(ilg,lay,nbl)  :: absa   !< Aerosol longwave absorption coefficient

  real, intent(out), dimension(ilg), optional :: exb2 !<
  real, intent(out), dimension(ilg), optional :: exb3 !<
  real, intent(out), dimension(ilg), optional :: exbt !<
  real, intent(out), dimension(ilg), optional :: odb2 !<
  real, intent(out), dimension(ilg), optional :: odb3 !<
  real, intent(out), dimension(ilg), optional :: odbt !<
  real, intent(out), dimension(ilg), optional :: ofb2 !<
  real, intent(out), dimension(ilg), optional :: ofb3 !<
  real, intent(out), dimension(ilg), optional :: ofbt !<
  real, intent(out), dimension(ilg), optional :: abb2 !<
  real, intent(out), dimension(ilg), optional :: abb3 !<
  real, intent(out), dimension(ilg), optional :: abbt !<
  !
  real, intent(out), dimension(ilg), optional :: exs1 !<
  real, intent(out), dimension(ilg), optional :: exs2 !<
  real, intent(out), dimension(ilg), optional :: exs3 !<
  real, intent(out), dimension(ilg), optional :: exs4 !<
  real, intent(out), dimension(ilg), optional :: exs5 !<
  real, intent(out), dimension(ilg), optional :: exst !<
  real, intent(out), dimension(ilg), optional :: ods1 !<
  real, intent(out), dimension(ilg), optional :: ods2 !<
  real, intent(out), dimension(ilg), optional :: ods3 !<
  real, intent(out), dimension(ilg), optional :: ods4 !<
  real, intent(out), dimension(ilg), optional :: ods5 !<
  real, intent(out), dimension(ilg), optional :: odst !<
  real, intent(out), dimension(ilg), optional :: ofs1 !<
  real, intent(out), dimension(ilg), optional :: ofs2 !<
  real, intent(out), dimension(ilg), optional :: ofs3 !<
  real, intent(out), dimension(ilg), optional :: ofs4 !<
  real, intent(out), dimension(ilg), optional :: ofs5 !<
  real, intent(out), dimension(ilg), optional :: ofst !<
  real, intent(out), dimension(ilg), optional :: abs1 !<
  real, intent(out), dimension(ilg), optional :: abs2 !<
  real, intent(out), dimension(ilg), optional :: abs3 !<
  real, intent(out), dimension(ilg), optional :: abs4 !<
  real, intent(out), dimension(ilg), optional :: abs5 !<
  real, intent(out), dimension(ilg), optional :: abst !<
  !
  real, intent(out), dimension(ilg,lay), optional :: ecae  !< diagnostic aerosol extinction at 550nm - all aerosols
  real, intent(out), dimension(ilg,lay), optional :: ecdu  !< diagnostic aerosol extinction at 550nm - dust
  real, intent(out), dimension(ilg,lay), optional :: ecss  !< diagnostic aerosol extinction at 550nm - sea salt
  !

  real :: am3loads
  real :: dsloads
  real :: fr3
  real :: ssloads
  real :: x55
  real :: x86
  integer :: i
  integer :: ib
  integer :: j
  integer :: k

  real  , dimension(ilg,lay) :: exta055!< Aerosol extinction optical thickness \f$[1]\f$
  real  , dimension(ilg,lay) :: ecbos !< diagnostic aerosol extinction at 550nm - bc,oc,so2 - internal work array
  real  , dimension(ilg,lay) :: am3load
  real  , dimension(ilg,lay) :: ream3
  real  , dimension(ilg,lay) :: veam3
  real  , dimension(ilg,lay) :: fr1
  real  , dimension(ilg,lay) :: fr2
  real  , dimension(ilg,lay) :: ssload
  real  , dimension(ilg,lay) :: ress
  real  , dimension(ilg,lay) :: vess
  real  , dimension(ilg,lay) :: dsload
  real  , dimension(ilg,lay) :: reds
  real  , dimension(ilg,lay) :: veds
  real  , dimension(ilg,lay) :: bcload
  real  , dimension(ilg,lay) :: ocload
  real  , dimension(ilg,lay) :: so4load
  real  , dimension(ilg,lay) :: mso4load
  real  , dimension(ilg,lay) :: ssload1
  real  , dimension(ilg,lay) :: ssload2
  real  , dimension(ilg,lay) :: dsload1
  real  , dimension(ilg,lay) :: dsload2
  real  , dimension(ilg,lay) :: bcoload
  real  , dimension(ilg,lay) :: bcyload
  real  , dimension(ilg,lay) :: ocoload
  real  , dimension(ilg,lay) :: ocyload
  real  , dimension(ilg,lay) :: mocoload
  real  , dimension(ilg,lay) :: mocyload
  real  , dimension(ilg,lay) :: reso4
  real  , dimension(ilg,lay) :: veso4
  real  , dimension(ilg,lay) :: rebcy
  real  , dimension(ilg,lay) :: vebcy
  real  , dimension(ilg,lay) :: reocy
  real  , dimension(ilg,lay) :: veocy
  real  , dimension(ilg,lay) :: rebco
  real  , dimension(ilg,lay) :: vebco
  !
  real  ,  dimension(ilg,lay,nbs) :: extb
  real  ,  dimension(ilg,lay,nbs) :: odfb
  real  ,  dimension(ilg,lay,nbs) :: ssab
  real  ,  dimension(ilg,lay,nbs) :: absb
  real  ,  dimension(ilg,lay)     :: oma055
  real  ,  dimension(ilg,lay)     :: ga055
  real  ,  dimension(ilg,lay)     :: extb055
  real  ,  dimension(ilg,lay)     :: odf055
  real  ,  dimension(ilg,lay)     :: ssa055
  real  ,  dimension(ilg,lay)     :: abs055
  real  ,  dimension(ilg,lay)     :: exta086
  !
  real  ,  dimension(ilg,lay,4) :: taua055
  real  ,  dimension(ilg,lay,4) :: taua086
  real  ,  dimension(ilg,lay,4) :: absa055
  !
  real  ,  dimension(ilg,lay)     :: sexta055
  real  ,  dimension(ilg,lay)     :: sexta086
  real  ,  dimension(ilg,lay)     :: sssa055
  real  ,  dimension(ilg,lay)     :: dexta055
  real  ,  dimension(ilg,lay)     :: dexta086
  real  ,  dimension(ilg,lay)     :: dssa055
  !
  !     * work arrays used for diagnosis of aerosol optical properties.
  !
  real, dimension (ilg,6) :: aods
  real, dimension (ilg,6) :: exts
  real, dimension (ilg,6) :: abss
  real, dimension (ilg,6) :: mass
  real, dimension (ilg,6) :: angstr
  real, dimension (ilg,6) :: aod86
  !
  ! * Set minimum AOD vvalue used in calculating the angstrom parameter
  real, parameter :: aodmin = 1.e-05
  !
  !     There are two schemes for aerosol radiative treatment, bulk and
  !     PLA, in bulk scheme the aerosol size is considered for only two
  !     modes, in PLA the spectral size distribution is considered. Five
  !     types of aerosols of so4, bc, oc, sea salt and dust are included,
  !     for PLA the internal mixing of so4, bc and oc is used.
  !
  !     * aerosol input information.
  !
  if (.not. switch_pla) then
     so4load(il1:il2,1:lay) = aerin(il1:il2,1:lay,1)
     ssload1(il1:il2,1:lay) = aerin(il1:il2,1:lay,2)
     ssload2(il1:il2,1:lay) = aerin(il1:il2,1:lay,3)
     dsload1(il1:il2,1:lay) = aerin(il1:il2,1:lay,4)
     dsload2(il1:il2,1:lay) = aerin(il1:il2,1:lay,5)
     bcoload(il1:il2,1:lay) = aerin(il1:il2,1:lay,6)
     bcyload(il1:il2,1:lay) = aerin(il1:il2,1:lay,7)
     ocoload(il1:il2,1:lay) = aerin(il1:il2,1:lay,8)
     ocyload(il1:il2,1:lay) = aerin(il1:il2,1:lay,9)
     ream3  (il1:il2,1:lay) = 0.166
     veam3  (il1:il2,1:lay) = 0.617
     rebco  (il1:il2,1:lay) = 0.05
     vebco  (il1:il2,1:lay) = 0.617
  else
     am3load(il1:il2,1:lay) = aerin(il1:il2,1:lay,1)
     ream3  (il1:il2,1:lay) = aerin(il1:il2,1:lay,2)
     veam3  (il1:il2,1:lay) = aerin(il1:il2,1:lay,3)
     fr1    (il1:il2,1:lay) = aerin(il1:il2,1:lay,4)
     fr2    (il1:il2,1:lay) = aerin(il1:il2,1:lay,5)
     ssload (il1:il2,1:lay) = aerin(il1:il2,1:lay,6)
     ress   (il1:il2,1:lay) = aerin(il1:il2,1:lay,7)
     vess   (il1:il2,1:lay) = aerin(il1:il2,1:lay,8)
     dsload (il1:il2,1:lay) = aerin(il1:il2,1:lay,9)
     reds   (il1:il2,1:lay) = aerin(il1:il2,1:lay,10)
     veds   (il1:il2,1:lay) = aerin(il1:il2,1:lay,11)
     bcload (il1:il2,1:lay) = aerin(il1:il2,1:lay,12)
     rebco  (il1:il2,1:lay) = aerin(il1:il2,1:lay,13)
     vebco  (il1:il2,1:lay) = aerin(il1:il2,1:lay,14)
     ocload (il1:il2,1:lay) = aerin(il1:il2,1:lay,15)
  end if
  !
  !     * effective radius and variance of hydrophilic species that
  !     * are treated as externally mixed (unused).
  !
  reso4(:,:) = ream3(:,:)
  rebcy(:,:) = ream3(:,:)
  reocy(:,:) = ream3(:,:)
  veso4(:,:) = veam3(:,:)
  vebcy(:,:) = veam3(:,:)
  veocy(:,:) = veam3(:,:)
  !
  !----------------------------------------------------------------------
  !     initialize the band-dependant optical property arrays
  !----------------------------------------------------------------------
  !
  do ib = 1, nbs
     do k  = 1, lay
        do i  = il1, il2
           exta  (i,k,ib)  =  1.0e-20
           exoma (i,k,ib)  =  1.0e-20
           exomga(i,k,ib)  =  1.0e-20
           fa    (i,k,ib)  =  0.0
        end do
     end do
  end do

  do ib = 1, nbl
     do k  = 1, lay
        do i  = il1, il2
           absa(i,k,ib) =  1.0e-20
        end do
     end do
  end do
 !
  if (isvaod /= 0) then
     do i = il1, il2
      !
        exs1(i) = 0.0
        exs2(i) = 0.0
        exs3(i) = 0.0
        exs4(i) = 0.0
        exs5(i) = 0.0
        exst(i) = 0.0
        ods1(i) = 0.0
        ods2(i) = 0.0
        ods3(i) = 0.0
        ods4(i) = 0.0
        ods5(i) = 0.0
        odst(i) = 0.0
        ofs1(i) = 0.0
        ofs2(i) = 0.0
        ofs3(i) = 0.0
        ofs4(i) = 0.0
        ofs5(i) = 0.0
        ofst(i) = 0.0
        abs1(i) = 0.0
        abs2(i) = 0.0
        abs3(i) = 0.0
        abs4(i) = 0.0
        abs5(i) = 0.0
        abst(i) = 0.0
        do k = 1, lay
           ecbos(i,k) = 0.0           
           ecae(i,k) = 0.0
           ecdu(i,k) = 0.0
           ecss(i,k) = 0.0
        end do
     end do
     do k = 1, lay
        do i = il1, il2
           ecbos(i,k) = 0.0
           ecae(i,k) = 0.0
           ecdu(i,k) = 0.0
           ecss(i,k) = 0.0
        end do
     end do
  end if
  !
  if (.not. switch_pla) then ! bulk aerosol optics
  !
     if (isvaod /= 0) then
        do i = il1, il2
         !
           exb2(i) = 0.0
           exb3(i) = 0.0
           exbt(i) = 0.0
           odb2(i) = 0.0
           odb3(i) = 0.0
           odbt(i) = 0.0
           ofb2(i) = 0.0
           ofb3(i) = 0.0
           ofbt(i) = 0.0
           abb2(i) = 0.0
           abb3(i) = 0.0
           abbt(i) = 0.0
           !
        end do
        do ib = 1, nbs
           do k  = 1, lay
              do i  = il1, il2
                 extb  (i,k,ib)  =  0.0
                 odfb  (i,k,ib)  =  0.0
                 ssab  (i,k,ib)  =  0.0
                 absb  (i,k,ib)  =  0.0
              end do
           end do
        end do
     end if
  !----------------------------------------------------------------------
  !     calculate the sulfate aerosol optical properties, the aerosol is
  !     hygroscopic growth dependent
  !----------------------------------------------------------------------
  !
     do k = 1, lay
        do i = il1, il2
        !----------------------------------------------------------------------
        !  scale so4 to (nh)4so4, organic aerosol mass = 1.4 * ocyload, for blk
        !----------------------------------------------------------------------
        !
           mso4load(i,k) =  4.12 * so4load(i,k)
           mocoload(i,k) =  1.40 * ocoload(i,k)
           mocyload(i,k) =  1.40 * ocyload(i,k)
        end do
     end do
     !
     if (phys_options%aeromxdata_resoln(1:4) == "HIGH") then
        call aeromx3op1(exta, exoma, exomga, fa, absa, taua055, absa055, &
                        taua086, rh, mso4load, bcoload, bcyload, mocoload, &
                        mocyload, ream3, veam3, reso4, veso4, rebcy, &
                        vebcy, reocy, veocy, rebco, vebco, il1, il2, ilg, lay)
     else
        call aeromx3op (exta, exoma, exomga, fa, absa, taua055, &
                        absa055, taua086, rh, mso4load, bcoload, &
                        bcyload, mocoload, mocyload, ream3, veam3, &
                        reso4, veso4, rebcy, vebcy, reocy, veocy, &
                        rebco, vebco, il1, il2, ilg, lay)
     end if
    !
    !       *  sulfate/bc/oc aod
    !
     if (isvaod /= 0) then
        do k = 1, lay
           do i = il1,il2
              ods1(i) =  ods1(i) + taua055(i,k,1) * dp(i,k)
              ods4(i) =  ods4(i) + taua055(i,k,2) * dp(i,k)
              ods5(i) =  ods5(i) + taua055(i,k,3) * dp(i,k)
              odst(i) =  odst(i) + taua055(i,k,4) * dp(i,k)
              abs1(i) =  abs1(i) + absa055(i,k,1) * dp(i,k)
              abs4(i) =  abs4(i) + absa055(i,k,2) * dp(i,k)
              abs5(i) =  abs5(i) + absa055(i,k,3) * dp(i,k)
              abst(i) =  abst(i) + absa055(i,k,4) * dp(i,k)
              ecbos(i,k) = taua055(i,k,4) * dp(i,k) / dz(i,k)
           end do
        end do
     end if
    !
     do k  = 1, lay
        do i  = il1, il2
           exta055(i,k) = 1.0e-20
           oma055(i,k)  = 1.0e-20
           ga055(i,k)   = 0.0
           extb055(i,k) =  0.0
           odf055(i,k)  =  0.0
           ssa055(i,k)  =  0.0
           abs055(i,k)  =  0.0
        end do
     end do
    !
    !----------------------------------------------------------------------
    !     calculate the sea salt (ss) aerosol optical properties,
    !     the aerosol is hygroscopic growth dependent.
    !     2 mode: 1 (fine) and 2 (coarse)
    !----------------------------------------------------------------------
    !
     call ssaltaero5 (exta, exoma, exomga, fa, absa, &
                      exta055, oma055, ga055, &
                      extb, odfb, ssab, absb, extb055,odf055, &
                      ssa055, abs055, rh, ssload1, ssload2, &
                      il1, il2, ilg, lay)
    !
    !       *  sea salt aod
    !
     if (isvaod /= 0) then
        do k = 1, lay
           do i = il1,il2
              odb2(i) =  odb2(i) + extb(i,k,1) * 10000.0 * &
                        (ssload1(i,k) + ssload2(i,k)) * dp(i,k)
              exb2(i) =  exb2(i) + extb(i,k,1) / lay
              ofb2(i) =  ofb2(i) + odfb(i,k,1) * 10000.0 * ssload1(i,k) * dp(i,k)
              abb2(i) =  abb2(i) + absb(i,k,1) * dp(i,k)
              ods2(i) =  ods2(i) + extb055(i,k) * 10000.0 * &
                        (ssload1(i,k) + ssload2(i,k)) * dp(i,k)
              exs2(i) =  exs2(i) + extb055(i,k) / lay
              ofs2(i) =  ofs2(i) + odf055(i,k) * 10000.0 * ssload1(i,k) * dp(i,k)
              abs2(i) =  abs2(i) + abs055(i,k) * dp(i,k)
              ecss(i,k) = 10000.0 * extb055(i,k) * &
                        (ssload1(i,k) + ssload2(i,k)) * dp(i,k) / dz(i,k)
           end do
        end do
     end if
    !
    !----------------------------------------------------------------------
    !     calculate the dust (ds) aerosol optical properties,
    !     2 mode: 1 (fine) and 2 (coarse)
    !----------------------------------------------------------------------
    !
     call dustaero3(exta, exoma, exomga, fa, absa, &
                    exta055, oma055, ga055, &
                    extb, odfb, ssab, absb, extb055,odf055, &
                    ssa055, abs055, dsload1, dsload2, &
                    il1, il2, ilg, lay)

     if (isvaod /= 0) then
        !
        ! *  dust aod
        !
        do k = 1, lay
           do i = il1,il2
              odb3(i) =  odb3(i) + extb(i,k,1) * 10000.0 * &
                        (dsload1(i,k) + dsload2(i,k)) * dp(i,k)
              exb3(i) =  exb3(i) + extb(i,k,1) / lay
              ofb3(i) =  ofb3(i) + odfb(i,k,1) * 10000.0 * dsload1(i,k) *  dp(i,k)
              abb3(i) =  abb3(i) + absb(i,k,1) * dp(i,k)
              ods3(i) =  ods3(i) + extb055(i,k) * 10000.0 * &
                        (dsload1(i,k) + dsload2(i,k)) * dp(i,k)
              exs3(i) =  exs3(i) + extb055(i,k) / lay
              ofs3(i) =  ofs3(i) + odf055(i,k) * 10000.0 * dsload1(i,k) *  dp(i,k)
              abs3(i) =  abs3(i) + abs055(i,k) * dp(i,k)
              ecdu(i,k) = 10000.0 * extb055(i,k) * (dsload1(i,k) + dsload2(i,k)) * dp(i,k) / dz(i,k)
           end do
        end do
        !
        ! Sum up total (all-species) aerosol optical properties
        do i = il1,il2
           odbt(i) =  odbt(i) + odb2(i) + odb3(i)
           ofbt(i) =  ofbt(i) + ofb2(i) + ofb3(i)
           odst(i) =  odst(i) + ods2(i) + ods3(i)
           ofst(i) =  ofst(i) + ofs2(i) + ofs3(i)
           abst(i) =  abst(i) + abs2(i) + abs3(i)
           do k = 1, lay
              ecae(i,k) = ecbos(i,k) + ecdu(i,k) + ecss(i,k)
          end do 
        end do
        do k = 1, lay
           do i = il1,il2
              ecae(i,k) = ecbos(i,k) + ecdu(i,k) + ecss(i,k)
           end do
        end do
     end if
    !
  else ! PAM aerosol optics
    !
    !----------------------------------------------------------------------
    !     diagonostic optical properties at 550nm and angstrom parameter
    !     1, 2, 3, 4, 5 are for sulfate, seasalt, dust, bc and oc
    !     6 is for the all-species total
    !     aods is vertical integrated aod at 0.55 um
    !     exts is vertical mass weighted mean extinction coefficient
    !     abss is absorptance = aod (1 - ssa)
    !     ecbos, ecdu, ecss, ecae are aerosol extinction at 550nm for
    !     bc+oc+so4, dust, sea salt, and the aerosol total respectively
    !----------------------------------------------------------------------
    !
     if (isvaod /= 0) then
        do i = il1, il2
           do j = 1, 6
              mass(i,j)  =  0.0
              aods(i,j)  =  0.0
              exts(i,j)  =  0.0
              abss(i,j)  =  0.0
              aod86(i,j) =  0.0
           end do
        end do
     end if
    !
    !----------------------------------------------------------------------
    !     calculate the aerosol optical properties for internal mixing of
    !     sulfate, bc and oc. aerosol is hygroscopic growth dependent.
    !     continous size distribution
    !----------------------------------------------------------------------
    !
    !
    !     * mass mixing ratios of internally mixed aerosol species.
    !
     do k = 1, lay
        do i = il1, il2
           fr3          = min(max((1. - fr1(i,k) - fr2(i,k)), 0.),1.)
           so4load(i,k) = fr1(i,k) * am3load(i,k)
           bcyload(i,k) = fr2(i,k) * am3load(i,k)
           ocyload(i,k) = fr3 * am3load(i,k)
        !
        !     * mass mixing ratios of externally mixed aerosol species.
        !
           bcoload(i,k) = bcload(i,k)
           ocoload(i,k) = ocload(i,k)
        end do
     end do
    !
     call aeromx3op1(exta, exoma, exomga, fa, absa, taua055, absa055, &
                    taua086, rh, so4load, bcoload, bcyload, ocoload, &
                    ocyload, ream3, veam3, reso4, veso4, rebcy, &
                    vebcy, reocy, veocy, rebco, vebco, il1, il2, ilg, lay)
    !
     if (isvaod /= 0) then
        do k = 1, lay
           do i = il1, il2
              fr3           =  min(max((1. - fr1(i,k) - fr2(i,k)),0.), 1.)
              am3loads      =  10000. * am3load(i,k) * dp(i,k)
              mass(i,1)     =  mass(i,1) + am3loads * fr1(i,k)
              mass(i,4)     =  mass(i,4) + am3loads * fr2(i,k)
              mass(i,5)     =  mass(i,5) + am3loads * fr3
              mass(i,6)     =  mass(i,6) + am3loads
          !
              aods(i,1)     =  aods(i,1) +  taua055(i,k,1) * dp(i,k)
              aods(i,4)     =  aods(i,4) +  taua055(i,k,2) * dp(i,k)
              aods(i,5)     =  aods(i,5) +  taua055(i,k,3) * dp(i,k)
              aods(i,6)     =  aods(i,6) +  taua055(i,k,4) * dp(i,k)
              aod86(i,1)    =  aod86(i,1) + taua086(i,k,1) * dp(i,k)
              aod86(i,4)    =  aod86(i,4) + taua086(i,k,2) * dp(i,k)
              aod86(i,5)    =  aod86(i,5) + taua086(i,k,3) * dp(i,k)
              aod86(i,6)    =  aod86(i,6) + taua086(i,k,4) * dp(i,k)
          !
              abss(i,1)     =  abss(i,1) + absa055(i,k,1) * dp(i,k)
              abss(i,4)     =  abss(i,4) + absa055(i,k,2) * dp(i,k)
              abss(i,5)     =  abss(i,5) + absa055(i,k,3) * dp(i,k)
              abss(i,6)     =  abss(i,6) + absa055(i,k,4) * dp(i,k)
          !
              ecbos(i,k)    = taua055(i,k,4) * dp(i,k) / dz(i,k)
          !
           end do
        end do
     end if
    !
    !----------------------------------------------------------------------
    !     calculate the sea salt (ss) aerosol optical properties, the
    !     aerosol is hygroscopic growth dependent, continous size
    !     distribution
    !----------------------------------------------------------------------
    !
     call ssaltaerop1(exta, exoma, exomga, fa, absa, sexta055, sexta086, &
                      sssa055, rh, ssload, ress, vess, il1, il2, ilg, lay)
    !
     if (isvaod /= 0) then
        do k = 1, lay
           do i = il1, il2
              ssloads       =  10000.0 * ssload(i,k) * dp(i,k)
              x55           =  sexta055(i,k) * ssloads
              x86           =  sexta086(i,k) * ssloads
          !
              aod86(i,2)    =  aod86(i,2) + x86
              aods(i,2)     =  aods(i,2) + x55
              mass(i,2)     =  mass(i,2) + ssloads
              abss(i,2)     =  abss(i,2) + x55 * (1.0 - sssa055(i,k))
          !
              ecss(i,k)     = x55 / dz(i,k)
          !
           end do
        end do
     end if
    !
    !----------------------------------------------------------------------
    !     calculate the dust (ds) aerosol optical properties, no
    !     hygroscopic effect, continous size distribution
    !----------------------------------------------------------------------
    !
     call dustaerop1(exta, exoma, exomga, fa, absa, dexta055, dexta086, &
                     dssa055, dsload, reds, veds, il1, il2, ilg, lay)
    !
     exta055(il1:il2, 1:lay) = sexta055(il1:il2, 1:lay) + dexta055(il1:il2, 1:lay)
    !
     if (isvaod /= 0) then
        do k = 1, lay
           do i = il1, il2
              dsloads       =  10000.0 * dsload(i,k) * dp(i,k)
              x55           =  dexta055(i,k) * dsloads
              x86           =  dexta086(i,k) * dsloads
          !
              aod86(i,3)    =  aod86(i,3) + x86
              aods(i,3)     =  aods(i,3) + x55
              mass(i,3)     =  mass(i,3) + dsloads
              abss(i,3)     =  abss(i,3) + x55 * (1.0 - dssa055(i,k))
          !
              ecdu(i,k)     = x55 / dz(i,k)
          !
           end do
        end do
      !
        do i = il1, il2
           aods(i,6)     =  aods(i,6) + aods(i,2) + aods(i,3)
           abss(i,6)     =  abss(i,6) + abss(i,2) + abss(i,3)
           mass(i,6)     =  mass(i,6) + mass(i,2) + mass(i,3)
           aod86(i,6)    =  aod86(i,6) + aod86(i,2) + aod86(i,3)
           do j = 1, 6
              if (mass(i,j) > 0.0) then
                 exts(i,j) =  aods(i,j) / mass(i,j)
              else
                 exts(i,j) =  0.0
              end if
           end do
        !----------------------------------------------------------------------
        !     angstrom parameter, based on 0.55 and 0.865 um,
        !     2.20843 = - 1 / log (0.55 / 0.865)
        !----------------------------------------------------------------------
        !
           do j = 1, 6
              if (aod86(i,j) < aodmin) then
                 angstr(i,j) =  0.0
              else
                 angstr(i,j) =  2.20843 * log (aods(i,j) / aod86(i,j))
              end if
           end do
        end do
      !
      !        * save results in output arrays.
      !
        do i = il1, il2
           ods1(i) = aods(i,1)
           ods2(i) = aods(i,2)
           ods3(i) = aods(i,3)
           ods4(i) = aods(i,4)
           ods5(i) = aods(i,5)
           odst(i) = aods(i,6)
        !
        !           * save total aerosol optical depth for daytime/clear conditions.
        !
        !            odst(i)=0.
        !            if ( rmu(i) > 0.001 .and. cldt(i) < 0.5) then
        !              odst(i)=aods(i,6)
        !            end if
        !
           exs1(i) = exts(i,1)
           exs2(i) = exts(i,2)
           exs3(i) = exts(i,3)
           exs4(i) = exts(i,4)
           exs5(i) = exts(i,5)
           exst(i) = exts(i,6)
        !
           abs1(i) = abss(i,1)
           abs2(i) = abss(i,2)
           abs3(i) = abss(i,3)
           abs4(i) = abss(i,4)
           abs5(i) = abss(i,5)
           abst(i) = abss(i,6)
        !
        !           * save total absorption aerosol optical depth for
        !           * daytime/clear conditions.
        !
        !            abst(i)=0.
        !            if ( rmu(i) > 0.001 .and. cldt(i) < 0.5) then
        !              abst(i)=abss(i,6)
        !            end if
        !
           ofs1(i) = angstr(i,1)
           ofs2(i) = angstr(i,2)
           ofs3(i) = angstr(i,3)
           ofs4(i) = angstr(i,4)
           ofs5(i) = angstr(i,5)
           ofst(i) = angstr(i,6)
        !
        !           * save angstrom exponent for daytime/clear conditions.
        !
        !            ofst(i)=0.
        !            if ( rmu(i) > 0.001 .and. cldt(i) < 0.5) then
        !              ofst(i)=angstr(i,6)
        !            end if
        !
        !           * diagnostic aerosol extinction
        !
           do k = 1, lay
             ecae(i,k) = ecbos(i,k) + ecss(i,k) + ecdu(i,k)
           end do

        end do
     end if

  end if
  !

  return
 end subroutine aerosols_optics

 end module aerosols_optics_mod
