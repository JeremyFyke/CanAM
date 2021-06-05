!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine mamrad4(hrs, hrl, &
                         hrsh2o, hrso3, hrsco2, hrso2, &
                         hrlh2o, hrlo3, hrlco2, hrlch4, hrln2o, &
                         t, rmu, &
                         xvf, pvf, o2vf, cn2vf, ovf, amuvf, &
                         cpvf, gvf, co2vf, &
                         effh, effsrc, to2, effo2nir, &
                         x1chem, x2chem, dxchem, wchem, k1chem, &
                         wwvs2, wwvs3, wco2s, wco2st, &
                         wwvl3, wch4l, wo3l, k1co2s, k2co2s, &
                         pdr, pcd, idr, icd, &
                         co2_ppm, lay,ilg,il1,il2)

  !****************************************************************************
  !*                                                                          *
  !*                       subroutine mamrad4
  !*                                                                          *
  !****************************************************************************
  !
  ! to merge/adapt the original ckd scheme with/to the ma schemes/conditions
  !
  !                                   apr, 2011 - m. lazare (adapted for gcm16).
  !                                   july, 2004, v. i. fomichev

  ! called by physics driver.
  ! calls co2nir, pcoolg2

  ! input
  ! ^^^^^   (all the ckd arrays are ordered from the top down):
  !
  ! hrsh2o(ilg,lay,3) - solar heating in the h2o bands.
  !                     1: 8400-14500 (+contribution from o3 in this band)
  !                        set to 0 above 100 hpa
  !                     2: 4200-8400; 3: 2500-4200.
  ! hrso3(ilg,lay,9) - solar heating in the o3 bands.
  !                    1: 42000-50000; 2: 37400-42000; 3: 35700-37400
  !                    4: 34000-35700; 5: 32185-34000; 6: 30300-32185
  !                    7: 25000-30300; 8: 20000-25000; 9: 14500-20000.
  !                      (+contribution from h2o below 100hpa in this band)
  ! hrsco2(ilg,lay) - solar heating in the co2 near-ir bands. contributions
  !                   from intervals (4200-8400)+(2500-4200).
  ! hrso2(ilg,lay,2) - solar heating due to o2.
  !                    1: 42000-50000; 2: (14500-20000)+(8400-14500).
  !
  ! hrlh2o(ilg,lay,9) - ir heating in h2o bands(cm-1).
  !                     1: 2200-2500 (+contribution from n2o in this band)
  !                     2: 1900-2200 (+n2o); 3: 1400-1900; 4: 1100-1400 (+cfcs)
  !                     5: 980-1100 (+co2+cfcs); 6: 800-980 (+cfcs)
  !                     7: 540-800 (n2o+o3+h2o are included in hrlco2(x,x,2))
  !                     8: 340-540; 9: 0-340.
  ! hrlo3(ilg,lay) - ir heating in the 9.6um o3 band (interval: 980-1100)
  ! hrlco2(ilg,lay,2)- ir heating in co2 bands.
  !                    1: 2200-2500 (4.3um band)
  !                    2: 540-980 (15um band, plus n2o+o3+h2o in 540-800).
  ! hrlch4(ilg,lay) - ir heating in 7-9um ch4 band (interval 1100-1400).
  ! hrln2o(ilg,lay) - ir heating in 7-9um n2o band (interval 1100-1400).
  !
  ! input arrays formed in thermdat2, vmrco2, precl2, and dpmco2 (surface --> top):
  !
  !  /therdat/:
  !     pvf - pressure (mb); xvf - log-pressure height
  !     O2vf,CN2vf,Ovf - vmr's for O2, N2, and O
  !     amuvf - air molecule weight (g/mol)
  !     cpvf -specific heat (erg/g/k); gvf - gravity acceleration (m s-2)
  !     co2vf - vmr for co2 is determined in the vmrco2 subroutine
  !  /thersh/:
  !     effh - solar heating efficiency in the hartley o3 band
  !     effsrc - solar heating efficiency for src
  !     to2 - o2 column number density (cm-2) at the model mid-layer levels
  !     effo2nir - solar heating efficiency in the "NIR" o2 bands (.629-1.27um)
  !  /chhdat/:
  !     x1chem, x2chem, dxchem - merging region boundaries (to implement chem.heat)
  !     k1chem, wchem - model index for x1chem and weights at x > x2chem
  !  /radidx/:
  !     indexes and weights from this block are used to smoothly indroduce the
  !     upper atmosphere radiation scheme (similar to k1chem, wchem)
  !     wwvs2 - weights for h2o heating in 4200-8400 cm-1
  !     wwvs3 - weights for h2o heating in 2500-4200 cm-1
  !     k1co2s,k2co2s,wco2s,wco2st - indexes and weights for the nir co2 bands
  !     wwvl3 - weights for h2o ir heating in 1400-1900 cm-1
  !     wch4l - weights for ch4 ir heating in 1100-1400 cm-1
  !     wo3l  - weights for o3 ir heating in 980-1100 cm-1 (9.6um)
  !  /vfclpr/:
  !     pdr(3,67)- coefficients for interpolation from x(n) to xr(67) grid
  !     idr(67)- the indexes of levels (for x(n)) for second order
  !              interpolation from x(n) to xr(67) grid
  !     pcd(3,n),icd(n) - coefficients and indexes of levels for
  !                       interpolation from xc(59) to x(n)
  !
  ! t(ilg,lay) - temperature (k) for mid-layer levels.
  ! co2_ppm - co2 vmr in the troposphere
  ! rmu(ilg) - cosine of the zenith angle
  ! lay - number of levels, ilg - number of longitudes (from il1 to il2)
  !
  ! output
  ! ^^^^^^ (should be ordered similar to the input, i.e. top -> surface)
  ! hrs, hrl(ilg,lay) - total solar and ir heating from ckd and the ma.

  implicit none
  real :: a10
  real :: aku
  real :: alambda
  real :: chem
  real, intent(in) :: co2_ppm
  real :: co2clp
  real :: co2ht
  real :: const
  real :: d
  real :: g
  real :: h2ol
  real :: h2os
  real :: heato2
  integer :: i
  integer :: il
  integer :: k
  integer :: kk
  real :: o2ht
  real :: o3ht
  real :: s
  real :: srb
  real :: src
  real :: src1
  real :: src2
  real :: tt
  real :: wco2l
  real :: xf
  real :: xhf
  real :: y
  real :: z
  real :: zco2o
  real :: zn2
  real :: zo2

  real, intent(inout), dimension(ilg,lay) :: hrs !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,lay) :: hrl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,lay,3) :: hrsh2o !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,lay,9) :: hrso3 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,lay) :: hrsco2 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,lay,2) :: hrso2 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,lay,9) :: hrlh2o !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,lay) :: hrlo3 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,lay,2) :: hrlco2 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,lay) :: hrlch4 !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,lay) :: hrln2o !< Variable description\f$[units]\f$
  !
  real, intent(in)  , dimension(3,lay) :: pcd !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(3,67)  :: pdr !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: xvf !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: pvf !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: o2vf !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: cn2vf !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: ovf !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: amuvf !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: cpvf !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: gvf !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: co2vf !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: effh !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: effsrc !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: to2 !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: effo2nir !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: wwvs2 !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: wwvs3 !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: wco2s !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: wco2st !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: wwvl3 !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: wch4l !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: wo3l !< Variable description\f$[units]\f$
  real, intent(in)  , dimension(lay)   :: wchem !< Variable description\f$[units]\f$
  integer, intent(in),dimension(lay)   :: icd !< Variable description\f$[units]\f$
  integer, intent(in),dimension(67)    :: idr !< Variable description\f$[units]\f$
  real, intent(in) :: x1chem !< Variable description\f$[units]\f$
  real, intent(in) :: x2chem !< Variable description\f$[units]\f$
  real, intent(in) :: dxchem !< Variable description\f$[units]\f$
  integer, intent(in) :: k1chem !< Variable description\f$[units]\f$
  integer, intent(in) :: k1co2s !< Variable description\f$[units]\f$
  integer, intent(in) :: k2co2s !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,lay) :: t !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rmu !< Variable description\f$[units]\f$
  integer, intent(in) :: lay   !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================
  ! internal arrays:

  ! chemical potential energy generated by o3 and o2 (only hz) photolysis
  !                 (ordered top --> surface)

  real, dimension(ilg,lay) :: chpot !<

  ! arrays used in the matrix parameterization for the the nir co2 bands

  real :: hsco2(ilg,lay) !<
  real :: hspco2(ilg,49) !<

  ! arrays used in the matrix parameterization for the 15um co2 bands

  real :: tpco2(ilg,67) !<
  real :: hpco2(ilg,59) !<
  real :: flpco2(ilg) !<
  real :: spco2(ilg,67) !<
  real :: alpco2(ilg,17) !<
  real :: h2pco2(ilg) !<
  real :: co2r(17) !<
  real :: o2r(17) !<
  real :: sn2r(17) !<
  real :: or(17) !<
  real :: amr(17) !<

  common /pirgrd/ xf(67), xhf(59)
  !=====================================================================
  ! **************** solar heating ********************************

  ! ---------------------------------------------------------------
  ! i. o3 heating in 9 spectral intervals (14500-50000) and o2 in 42000-50000
  !

  ! calculate the chemical potential energy and net heating (i.e. take out
  ! chemical potential energy and introduce efficiency in the hartley o3 band).
  !
  ! part of the o3 and o2 heating converted to the chemical potential energy
  ! in each spectral interval with quantum energy of hv:
  !      o3: po3=do3/hv, do3=1.01ev=1.666e-19 j
  !      02: p02=do2/hv, do2=5.12ev=8.203e-19 j
  ! po3: 42000-50000: 0.9043
  ! po3: 42000-50000: 0.1837; 37400-42000: 0.2120; 35700-37400: 0.2296
  !      34000-35700: 0.2408; 32185-34000: 0.2536; 30300-32185: 0.2687
  !      25000-30300: 0.3061; 20000-25000: 0.3774; 14500-20000: 0.4989.

  do k = 1, lay
    kk = lay+1-k
    do i = il1, il2
      ! o2 hz band:
      hrs(i,k)   = hrso2(i,k,1)*0.0957
      chpot(i,k) = hrso2(i,k,1)*0.9043
      ! o3 ha band:
      o3ht = hrso3(i,k,1)+hrso3(i,k,2)+hrso3(i,k,3)+ &
               hrso3(i,k,4)+hrso3(i,k,5)
      chem = hrso3(i,k,1)*0.1837 + hrso3(i,k,2)*0.2120 + &
               hrso3(i,k,3)*0.2296 + hrso3(i,k,4)*0.2408 + &
               hrso3(i,k,5)*0.2536
      chpot(i,k) = chpot(i,k) + chem
      hrs(i,k) = hrs(i,k) + (o3ht - chem)*effh(kk)
      ! other (hu &sh) o3 bands:
      o3ht = hrso3(i,k,6)+hrso3(i,k,7)+hrso3(i,k,8)+hrso3(i,k,9)
      chem = hrso3(i,k,6)*0.2687 + hrso3(i,k,7)*0.3061 + &
               hrso3(i,k,8)*0.3774 + hrso3(i,k,9)*0.4989
      chpot(i,k) = chpot(i,k) + chem
      hrs(i,k) = hrs(i,k) + (o3ht - chem)
    end do
  end do

  ! return chemical potential energy:
  ! note: when chemical heating is implementing, introduce efficiency for
  !       o+o2+m -> o3+m reaction (contribution of the o3 hot bands)
  do k = 1, lay
    do i = il1, il2
      hrs(i,k) = hrs(i,k) + chpot(i,k)
    end do
  end do

  ! ---------------------------------------------------------------
  ! ii. o2 heating in srb and src (only include if the model lid above x1chem)
  !

  ! solar heating due to absorption in schumann-runge c continuum (src) and
  ! schumann-runge bands by the method of strobel (jrg, c vol 83, p 6225, 1978)
  ! with taking into account the heating efficiency for src from
  ! mlynczack &solomon (jgr, vol 98, p 10517, 1993) (efficiency for srb =1)
  ! only net (i.e. without chemical potential) heating is included.
  ! the src heating efficiency and o2 column amount is calculated in thermdat2
  ! and passed through common block thersh (arrays: effsrc and to2)

  if (xvf(lay)>x1chem) then

    do k = k1chem, lay
      ! loop is done from the surface up
      kk = lay+1-k
      do i = il1, il2
        heato2 = 0.0
        if (rmu(i) > 0.0) then
          !  * o2 amount: downward looking paths:
          g=to2(k)*35./sqrt(1224.0*rmu(i)*rmu(i)+1.)
          !  * src:
          src1=2.716e6*exp(-1.e-17*g)
          src2=(5.902e23*exp(-2.9e-19*g)-3.312e23*exp(-1.7e-18*g) &
            -2.590e23*exp(-1.15e-17*g))/g
          src = (src1+src2)*effsrc(k)
          !  * srb:
          srb=1.463e5
          if (g>1.e18) srb=1./(1.113e-24*g+5.712e-15*sqrt(g))
          !  * o2 heating (k/s):
          heato2=o2vf(k)*(src+srb)/amuvf(k)/cpvf(k)
          !  * to include smoothly between x1chem and x2chem
          heato2=wchem(k)*heato2
        end if
        !  * net (chemical potential energy is taken out) o2 heating is added
        !  * to hrs(lay,ilg) array.

        hrs(i,kk) = hrs(i,kk) + heato2

      end do ! loop 10
    end do ! loop 20

  end if

  ! ---------------------------------------------------------------
  ! iii. h2o heating in 3 spectral intervals (2500-14500)
  !

  ! to account for nlte (based on the source function calculation) the
  ! following approximation used:
  ! 1.8400-14500 (0.69-1.19um)- zero heating above 100 hpa is already forced
  ! 2.4200-8400 (1.19-2.38um)- heating smoothly reduced to 0 between x=2-3
  ! 3.2500-4200 (2.38-4.00um)- heating smoothly reduced to 0 between x=7.5-12.25
  !   (the dominating/strongest bands in 4200-8400: 011, 101 -> 000, the first
  !    one is under nlte above ~5 km, the second one - above the ground, so we
  !    include these bands only in the troposphere)
  !   (the dominating/strongest band in 2500-4200 is 001-000, 2.7um. It's under
  !    nlte above ~40-50 km, the source function departs from the lte by ~10 km
  !    below than that of the 2.7um co2 band. calculations for the nir co2,
  !    1.05-4.3um (2.7um also dominates), show that lte is valid up to x~8.1 and
  !    at x=12.5 nlte heating is ~0.1 of the lte value. so, we introduced a
  !    similar decrease but started lower and, so, reduced the lte heating in
  !    2500-4200 interval 0 between x=7.5-12.25).

  do k = 1, lay
    kk = lay+1-k
    do i = il1, il2
      h2os=hrsh2o(i,kk,1)+hrsh2o(i,kk,2)*wwvs2(k)+ &
        hrsh2o(i,kk,3)*wwvs3(k)
      hrs(i,kk) = hrs(i,kk) + h2os
    end do
  end do

  ! ---------------------------------------------------------------
  ! iv. o2 heating in 2 spectral intervals (8400-20000)
  !

  ! to accout for nlte the efficiency from mlynczak &marshall is used
  ! (grl, 1996, vol. 23, p. 657, fig. 1.)

  do k = 1, lay
    kk = lay+1-k
    do i = il1, il2
      o2ht=hrso2(i,kk,2)*effo2nir(k)
      hrs(i,kk) = hrs(i,kk) + o2ht
    end do
  end do

  ! ---------------------------------------------------------------
  ! v. co2 heating in the near-ir bands (3 spectral intervals: 2200-8400)
  !         (note, interval 2200-2500 belongs to the longwave part)
  !

  ! parameterization by ogibalov and fomichev (adv.space res, 2003, p. 759)
  ! is used in the nlte region above x=8.5. between x=7.0-8.5 the heating
  ! rates are merged with the ckd results.

  call co2nir(hsco2,hspco2,rmu, &
                  xvf,co2vf,pcd,icd,k1co2s,k2co2s,wco2s,wco2st, &
                  co2_ppm,lay,ilg,il1,il2)

  do k = 1, lay
    kk = lay+1-k
    do i = il1, il2
      co2ht=wco2s(k)*hrsco2(i,kk) + (1.-wco2s(k))*hsco2(i,k)
      hrs(i,kk) = hrs(i,kk) + co2ht
    end do
  end do

  ! **************** longwave cooling ********************************

  ! ---------------------------------------------------------------
  ! i. h2o+n2o in 2 intervals: 2200-2500 (4-4.54um); 1900-2200 (4.54-5.26um)
  !

  ! main effect in the ma: (weak) heating due to absorption of solar radiation.
  ! h2o band 010-001 + 010-100 in 1900-2200 cm-1.
  ! source function: 010 - nlte above ~75 km; 001 - nlte above ~40-50 km
  !  100 - nlte as low as 3-5 km.
  ! n2o band 001-000. source function: nlte above ~55km.
  ! weights wwvs3 (2500-4200 h2o) is used: reduced to 0 between x=7.5-12.25).

  do k = 1, lay
    kk = lay+1-k
    do i = il1, il2
      hrl(i,kk) = wwvs3(k)*(hrlh2o(i,kk,1)+hrlh2o(i,kk,2)) &
                    + wco2s(k)*hrlco2(i,kk,1)
    end do
  end do

  ! ---------------------------------------------------------------
  ! ii. h2o in 1400-1900 cm-1 (5.26-7.14 um)

  ! main effect in the ma: (weak) cooling near the stratopause; (weak) heating
  !  below 30 km and above 55 km (partly due to absorption of solar radiation).
  ! dominating band 010-000 (6.3um). source function: nlte above ~75 km.
  ! heating rate (lopez-puertas and taylor, 2001): nlte small below ~85 km and
  !  very strong above 100 km, nlte heating above 100 km is ~0.
  ! reduce heating rates to 0 between x=11.5-14.

  do k = 1, lay
    kk = lay+1-k
    do i = il1, il2
      hrl(i,kk) = hrl(i,kk) + wwvl3(k)*hrlh2o(i,kk,3)
    end do
  end do

  ! ---------------------------------------------------------------
  ! iii. h2o+cfs, ch4, n2o in 1100-1400 cm-1 (7.14-9.09um)

  ! main effect in the ma: (weak) cooling near the stratopause; (weak) heating
  !  below 25 km and above 60 km. ch4 dominates (especially above x=10).

  ! h2o: continuum + wings of 6.3um. (no nlte study for continuum).
  ! cfs: no nlte study.
  ! n2o bands 020-000; 100-000 (dominating). source function: nlte above ~75km
  !  for both day and night.
  ! ch4 bands 0001-0000 (dominates); 0101-0100; 0002-0001. source function
  !  for 0001: nlte above 65-70 km.
  ! reduce heating rate to 0 between
  !   x=11.5-14 for h2o+cfs and n2o  (similar to 1400-1900)
  !   x=10.5-13.0 for ch4 (by 1.0 lower than for 1400-1900).

  do k = 1, lay
    kk = lay+1-k
    do i = il1, il2
      h2ol = wwvl3(k)*(hrlh2o(i,kk,4)+hrln2o(i,kk))+ &
               wch4l(k)*hrlch4(i,kk)
      hrl(i,kk) = hrl(i,kk) + h2ol
    end do
  end do


  ! ---------------------------------------------------------------
  ! iv. h2o+co2+cfs, o3 in 980-1100 cm-1 (9.09-10.2um)

  ! main effect in the ma: cooling near the stratopause; (weak) heating
  !  below ~30 km and above 60 km. o3 dominates (the only contributor above x=8)
  ! h2o+co2+cfs: no nlte study.
  ! o3 bands 001-000 (9.6um, dominates); 100-000. source functions for
  !  fundamental bands under nlte above 70-75 km without diurnal variation (note
  !  strong diurnal variation for hot bands, but they are less important).
  ! heating rate (fomichev et al., 1994, lopez-puertas and taylor, 2001): nlte
  !  above ~75 km.
  ! reduce heating rates to 0 between
  !  x=11.5-14 for h2o+co2+cfs (similar to 1400-1900)
  !  x=10-15 for o3. based on f.et al., 1994 results without chemical pumping:
  !      o3 heating =0 at ~x=15; ratio nlte/lte ~0.3 at x=13.5 - consistent
  !      with l.-p. &t. (2001); starts to deviate from lte at ~x=10).

  do k = 1, lay
    kk = lay+1-k
    do i = il1, il2
      h2ol = wwvl3(k)*hrlh2o(i,kk,5)+wo3l(k)*hrlo3(i,kk)
      hrl(i,kk) = hrl(i,kk) + h2ol
    end do
  end do

  ! ---------------------------------------------------------------
  ! v. h2o+cfs in 800-980 cm-1 (10.2-12.5um) (co2 contribution included later)

  ! main effect in the ma: zero above ~x=1. no nlte study.
  ! reduce to 0 between x=11.5-14 (similar to 1400-1900).

  do k = 1, lay
    kk = lay+1-k
    do i = il1, il2
      hrl(i,kk) = hrl(i,kk) + wwvl3(k)*hrlh2o(i,kk,6)
    end do
  end do

  ! ---------------------------------------------------------------
  ! vi. h2o+n2o+o3 in 540-800cm-1 (12.5-18.52um) (co2 included later)

  ! main effect in the ma:(weak) cooling at ~x=3-7, zero above.
  ! h2o: no nlte study
  ! n2o band 010-000. source function: nlte above ~75km (gusev &shved,jastp,1997)
  ! o3 band 010-000 (14.1um). source function: nlte above ~75 km.
  ! heating rate for the 14.1um o3 band is studied by manuilova et al. (2001).
  !  o3 band contributes mainly below ~50 km (likely dominates h2o+n2o in this
  !  spectral interval.
  ! reduce heating rates to 0 between x=11.5-14 (similar to 1400-1900).

  do k = 1, lay
    kk = lay+1-k
    do i = il1, il2
      hrl(i,kk) = hrl(i,kk) + wwvl3(k)*hrlh2o(i,kk,7)
    end do
  end do

  ! ---------------------------------------------------------------
  ! vii. h2o in 2 intervals: 340-540 (18.52-29.4um); 0-340 cm-1 (> 29.4um)

  ! main effect in the ma: cooling, 0-340 dominates (especially above x=10)
  ! rotational band. lte (e.g., see gordiets &markov,1982).

  do k = 1, lay
    do i = il1, il2
      hrl(i,k) = hrl(i,k) + hrlh2o(i,k,8)+hrlh2o(i,k,9)
    end do
  end do

  ! ---------------------------------------------------------------
  ! viii. co2 in 2 intervals: 540-980 (10.2-18.52um)

  ! main effect in the ma: dominates in the ma cooling
  ! parameterization by fomichev et al. (1998) is used in the nlte region
  ! above x=10.75. between x=9.25-10.75 the nlte heating rates are merged with
  ! values provided by the ckd scheme.

  ! *** prepare input data for the nlte parameterization ***

  ! * co2-o deactivation rate constant (cm3/s):
  zco2o = 3.e-12

  ! * t interpolation to the parameterization grid (x=0-12.25)
  do i = 1,50
    if (xf(i)<=xvf(lay)) then
      k = idr(i)
      kk= lay+1-k
      do il = il1,il2
        tpco2(il,i) = pdr(1,i)*t(il,kk)+pdr(2,i)*t(il,kk-1)+ &
                          pdr(3,i)*t(il,kk-2)
      end do
    else
      do il = il1,il2
        tpco2(il,i) = t(il,1)
      end do
    end if
  end do

  ! * t, o2, o, n2, co2 and am interpolation to the param. grid (x=12.5-16.5)
  do i = 51, 67
    if (xf(i)<=xvf(lay)) then
      k = idr(i)
      kk= lay+1-k
      co2r(i-50)=pdr(1,i)*co2vf(k)+pdr(2,i)*co2vf(k+1)+ &
                                   pdr(3,i)*co2vf(k+2)
      o2r(i-50)=pdr(1,i)*o2vf(k)+pdr(2,i)*o2vf(k+1)+ &
                                   pdr(3,i)*o2vf(k+2)
      sn2r(i-50)=pdr(1,i)*cn2vf(k)+pdr(2,i)*cn2vf(k+1)+ &
                                   pdr(3,i)*cn2vf(k+2)
      or(i-50)=pdr(1,i)*ovf(k)+pdr(2,i)*ovf(k+1)+ &
                                   pdr(3,i)*ovf(k+2)
      amr(i-50)=pdr(1,i)*amuvf(k)+pdr(2,i)*amuvf(k+1)+ &
                                   pdr(3,i)*amuvf(k+2)
      do il = il1,il2
        tpco2(il,i) = pdr(1,i)*t(il,kk)+pdr(2,i)*t(il,kk-1)+ &
                          pdr(3,i)*t(il,kk-2)
      end do
    else
      co2r(i-50)=co2vf(lay)
      o2r(i-50)=o2vf(lay)
      sn2r(i-50)=cn2vf(lay)
      or(i-50)=ovf(lay)
      amr(i-50)=amuvf(lay)
      do il = il1,il2
        tpco2(il,i) = t(il,1)
      end do
    end if
  end do

  ! * cooling rates at the parameterization grid
  call pcoolg2(hpco2,tpco2,co2r,o2r,sn2r,or,amr,zco2o,flpco2, &
                   spco2,alpco2,h2pco2,ilg,il1,il2)

  ! * cooling rates at the model grid
  do k = 1, lay
    kk = lay+1-k
    if (xvf(k)<=9.25) then
      do il = il1,il2
        hrl(il,kk) = hrl(il,kk) + hrlco2(il,kk,2)
      end do
    else if (xvf(k)<=10.75) then
      i = icd(k)
      wco2l = (10.75-xvf(k))/1.5
      do il = il1,il2
        co2clp = (pcd(1,k)*hpco2(il,i)+pcd(2,k)*hpco2(il,i+1)+ &
                    pcd(3,k)*hpco2(il,i+2))/cpvf(k)
        hrl(il,kk) = hrl(il,kk) + &
                        wco2l*hrlco2(il,kk,2)+(1.-wco2l)*co2clp
      end do
    else if (xvf(k)<=16.5) then
      i = icd(k)
      do il = il1,il2
        co2clp = (pcd(1,k)*hpco2(il,i)+pcd(2,k)*hpco2(il,i+1)+ &
                    pcd(3,k)*hpco2(il,i+2))/cpvf(k)
        hrl(il,kk) = hrl(il,kk) + co2clp
      end do
    else
      ! cooling rate above x=16.5
      do il = il1,il2
        ! quantum survival probability (alambda):
        ! --- v-t constants for o2 and n2
        tt=t(il,kk)
        y=tt**(-1./3.)
        zn2=5.5e-17*sqrt(tt)+6.7e-10*exp(-83.8*y)
        zo2=1.e-15*exp(23.37-230.9*y+564.*y*y)
        ! --- air number density:
        d=1.e6*exp(-xvf(k))/(tt*1.38066e-16)
        ! --- collisional deactivation rate:
        z=(cn2vf(k)*zn2+o2vf(k)*zo2+ovf(k)*zco2o)*d
        alambda = a10/(a10+z)
        ! --- source function
        s = exp(aku/tt)
        ! --- cooling rate
        co2clp = const/amuvf(k)*co2vf(k)* &
                     (1.-alambda)*(flpco2(il)-s)/cpvf(k)
        hrl(il,kk) = hrl(il,kk) + co2clp
      end do
    end if
  end do

  return
end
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
