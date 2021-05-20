subroutine snoalba(alvssn,alirsn,alvssc,alirsc,albsno, &
                         trsnowc, alsno, trsnowg, fsdb, fsfb, rhosno, &
                         refsn,bcsn,sno,csz,zsnow,fsnow,asvdat,asidat, &
                         alvsg, alirg, &
                         ilg,ig,il1,il2,jl,ials,nbs,isnoalb)
  !
  !     * feb 09/15 - j.cole.     new version for gcm18 and class 3.6:
  !     *                         - bcsno calculation only done if c_flag
  !     *                           indicates it is relevant to do so.
  !     * nov 16/13 - j.cole.     final version for gcm17:
  !     *                         - fixes to get the proper bc mixing ratio in
  !     *                           snow, which required passing in and using
  !     *                           the snow density rhon.
  !     * jun 22/13 - j.cole.     add code for "ISNOALB" option,
  !     *                         which is based on 4-band solar.
  !     * feb 05/07 - d.verseghy. streamline calculations of
  !     *                         alvssn and alirsn.
  !     * apr 13/06 - d.verseghy. separate albedos for open and
  !     *                         canopy-covered snow.
  !     * nov 03/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * mar 18/02 - d.verseghy. updates to allow assignment of
  !     *                         user-specified values to snow
  !     *                         albedo.
  !     * jun 05/97 - d.verseghy. class - version 2.7.
  !     *                         specify location of ice sheets
  !     *                         by soil texture array rather
  !     *                         than by soil colour index.
  !     * nov 29/94 - m.lazare.   class - version 2.3.
  !     *                         call abort changed to call xit to
  !     *                         ENABLE RUNNING ON PC'S.
  !     * mar 13/92 - m.lazare.   code for model version gcm7 -
  !     *                         divide previous subroutine
  !     *                         "SNOALB" into "SNOALBA" and
  !     *                         "SNOALBW" and vectorize.
  !     * aug 12/91 - d.verseghy. code for model version gcm7u -
  !     *                         class version 2.0 (with canopy).
  !     * apr 11/89 - d.verseghy. disaggregate snow albedo into
  !     *                         visible and near-ir portions
  !     *                         calculate transmissivity to
  !     *                         shortwave radiation.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ig !<
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: jl !<
  integer, intent(in) :: ials !<
  integer :: iptbad !<
  integer :: i !<
  integer :: ib !<
  integer, intent(in) :: nbs   !< Number of wavelength intervals for solar radiative transfer \f$[unitless]\f$
  integer, intent(in) :: isnoalb !<
  !
  !     * output arrays.
  !
  real, intent(inout)   :: alsno(ilg,nbs) !<
  real, intent(inout)   :: trsnowg(ilg,nbs) !<
  real, intent(inout)   :: alvssn(ilg) !<
  real, intent(inout)   :: alirsn(ilg) !<
  real, intent(inout)   :: alvssc(ilg) !<
  real, intent(inout)   :: alirsc(ilg) !<
  real, intent(in)   :: alvsg (ilg) !<
  real, intent(in)   :: alirg (ilg) !<
  real, intent(inout)   :: trsnowc(ilg) !<
  !
  !     * input arrays.
  !
  real, intent(in)   :: fsdb(ilg,nbs) !<
  real, intent(in)   :: fsfb(ilg,nbs) !<
  real, intent(inout)   :: albsno(ilg) !<
  real, intent(in)   :: zsnow (ilg) !<
  real, intent(in)   :: fsnow (ilg) !<
  real, intent(in)   :: asvdat(ilg) !<
  real, intent(in)   :: asidat(ilg) !<
  real, intent(in)   :: refsn (ilg) !<
  real, intent(in)   :: bcsn  (ilg) !<
  real, intent(in)   :: csz   (ilg) !<
  real, intent(in)   :: sno   (ilg) !<
  real, intent(in)   :: rhosno(ilg) !<
  !
  !     * local arrays
  !
  real :: salbg(ilg,nbs) !<
  real :: aldir(ilg,nbs) !<
  real :: aldif (ilg,nbs) !<
  real :: trdir(ilg,nbs) !<
  real :: trdif (ilg,nbs) !<
  real :: refsno(ilg) !<
  real :: bcsno(ilg) !<
  integer, dimension(ilg) :: c_flag !<
  !
  !     * constants.
  !
  real :: wdirct !<
  real :: wdiff !<
  integer :: sum_c_flag !<
  !------------------------------------------------------------------
  iptbad=0
  do i=il1,il2
    if (albsno(i)<0.50.and.albsno(i)>0.499) albsno(i)=0.50
    if (fsnow(i)>0.0 .and. ials==0) then
      if (albsno(i)>0.70) then
        alvssn(i)=0.7857*albsno(i)+0.2900
        alirsn(i)=1.2142*albsno(i)-0.2900
      else
        alvssn(i)=0.9706*albsno(i)+0.1347
        alirsn(i)=1.0294*albsno(i)-0.1347
      end if
      if (alvssn(i)>0.999.or.alvssn(i)<0.001) iptbad=i
      if (alirsn(i)>0.999.or.alirsn(i)<0.001) iptbad=i
    else if (fsnow(i)>0.0 .and. ials==1) then
      alvssn(i)=asvdat(i)
      alirsn(i)=asidat(i)
    end if
    alvssc(i)=alvssn(i)
    alirsc(i)=alirsn(i)
    trsnowc(i)=exp(-25.0*zsnow(i))
  end do ! loop 100
  !
  if (iptbad/=0) then
    write(6,6100) iptbad,jl,alvssn(iptbad),alirsn(iptbad)
    6100    format('0AT (I,J)= (',i3,',',i3,'), ALVSSN,ALIRSN = ',2f10.5)
    call xit('SNOALBA',-1)
  end if
  !
  if (isnoalb == 0) then
    do i = il1, il2
      alsno(i,1) = alvssn(i)
      alsno(i,2) = alirsn(i)
      alsno(i,3) = alirsn(i)
      alsno(i,4) = alirsn(i)

      trsnowg(i,1:nbs) = trsnowc(i)
    end do ! i
  else if (isnoalb == 1) then
    do ib = 1, nbs
      do i = il1, il2
        if (ib == 1) then
          salbg(i,ib) = alvsg(i)
          alsno(i,ib) = alvssn(i)
        else
          salbg(i,ib) = alirg(i)
          alsno(i,ib) = alirsn(i)
        end if
      end do ! i
    end do ! ib
    sum_c_flag = 0
    do i = il1, il2
      if (zsnow(i) > 0.0) then
        c_flag(i) = 1
      else
        c_flag(i) = 0
      end if
      sum_c_flag = sum_c_flag + c_flag(i)
    end do ! i

    if (ials == 0) then
      if (sum_c_flag > 0) then
        ! convert the units of the snow grain size and bc mixing ratio
        ! snow grain size from meters to microns and bc from kg bc/m^3 to ng bc/kg snow
        do i = il1,il2
          if (c_flag(i) == 1) then
            refsno(i) = refsn(i)*1.0e6
            bcsno(i)  = (bcsn(i)/rhosno(i))*1.0e12
          end if
        end do ! i

        call snow_albval(aldif, & ! output
                                aldir, &
                                csz, & ! input
                                salbg, &
                                bcsno, &
                                refsno, &
                                sno, &
                                c_flag, &
                                il1, &
                                il2, &
                                ilg, &
                                nbs)

        call snow_tranval(trdif, & ! output
                                 trdir, &
                                 csz, & ! input
                                 salbg, &
                                 bcsno, &
                                 refsno, &
                                 sno, &
                                 c_flag, &
                                 il1, &
                                 il2, &
                                 ilg, &
                                 nbs)

        do ib = 1, nbs
          do i = il1, il2
            if (c_flag(i) == 1) then
              wdirct = fsdb(i,ib) &
                                 /(fsdb(i,ib)+fsfb(i,ib)+1.e-10)
              wdiff  = 1.0-wdirct
              alsno(i,ib) = aldif (i,ib)*wdiff &
                                      + aldir(i,ib)*wdirct
              trsnowg(i,ib) = trdif (i,ib)*wdiff &
                                        + trdir(i,ib)*wdirct
            end if ! c_flag
          end do ! i
        end do ! ib
      else ! sum_c_flag == 0
        do i = il1, il2
          alsno(i,1)     = alvssn(i)
          alsno(i,2:nbs) = alirsn(i)
          trsnowg(i,1:nbs) = trsnowc(i)
        end do ! i
      end if ! sum_c_flag
    else if (ials == 1) then
      do i = il1, il2
        alsno(i,1) = asvdat(i)
        alsno(i,2) = asidat(i)
        alsno(i,3) = asidat(i)
        alsno(i,4) = asidat(i)

        trsnowg(i,1:nbs) = trsnowc(i)
      end do ! i
    end if ! ials
  end if ! isnoalb

  return
end
