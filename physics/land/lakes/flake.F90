!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine flake (ltsngat, lticgat, ltavgat, ltmxgat, ltwbgat, &
                  lshpgat, lzsngat, lzicgat, ldmxgat, gtgat, &
                  snogat,  angat,   salbgat, csalgat, zngat, &
                  tislgat, smltgat, rofngat, rofgat,  luimgat, &
                  pcsngat, &
                  hlakgat, pregat,  qfsgat,  gcgat,   rhsigat, &
                  snowgat, fsvgat,  fsigat,  fdlgat,  radjgat, &
                  hfsgat,  hflgat,  vmodgat, cdmgat,  rhoagat, &
                  rhongat, rpregat, spcpgat, &
                  delt, rhow, tw, deni, nbs, ilg, nmk)
  !
  !     * driver for flake.         dec 07, 2016 - m.lazare.
  !
  implicit none
  !
  !     * i/o fields unique to flake:
  !
  real, intent(inout), dimension(ilg) :: ltsngat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: lticgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ltavgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ltmxgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ltwbgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: lshpgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: lzsngat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: lzicgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ldmxgat !< Variable description\f$[units]\f$
  !
  !     * i/o fields in common with rest of physics:
  !
  real, intent(inout), dimension(ilg,nbs) :: salbgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,nbs) :: csalgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gtgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: snogat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: angat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: zngat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: tislgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: smltgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofngat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: rofgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: luimgat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pcsngat !< Variable description\f$[units]\f$
  !
  !     * input fields:
  !
  real, intent(in), dimension(ilg) :: hlakgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: pregat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: qfsgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gcgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rhsigat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: snowgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: fsvgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: fsigat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: fdlgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: radjgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: hfsgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: hflgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: vmodgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: cdmgat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rhoagat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rhongat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rpregat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: spcpgat !< Variable description\f$[units]\f$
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

  !
  !     * local arrays/variable consistent with flake constructs.
  !     * "ireals" sets the number of desired significant digits
  !     * for real :: variables, corresponding to 8-byte reals.
  !
  integer, parameter       :: ireals = selected_real_kind (12,200)

  real (kind = ireals)       :: dmsnowdt
  real (kind = ireals)       :: i_atm_in
  real (kind = ireals)       :: non_solar_heat
  real (kind = ireals)       :: ustar
  real (kind = ireals)       :: depth_w
  real (kind = ireals)       :: depth_bs
  real (kind = ireals)       :: t_bs
  real (kind = ireals)       :: par_coriolis
  real (kind = ireals)       :: del_time
  real (kind = ireals)       :: t_snow_in
  real (kind = ireals)       :: t_ice_in
  real (kind = ireals)       :: t_mnw_in
  real (kind = ireals)       :: t_wml_in
  real (kind = ireals)       :: t_bot_in
  real (kind = ireals)       :: t_b1_in
  real (kind = ireals)       :: c_t_in
  real (kind = ireals)       :: h_snow_in
  real (kind = ireals)       :: h_ice_in
  real (kind = ireals)       :: h_ml_in
  real (kind = ireals)       :: h_b1_in
  real (kind = ireals)       :: t_sfc_p
  real (kind = ireals)       :: albedo_water
  real (kind = ireals)       :: albedo_ice
  real (kind = ireals)       :: albedo_snow
  real (kind = ireals)       :: t_snow_out
  real (kind = ireals)       :: t_ice_out
  real (kind = ireals)       :: t_mnw_out
  real (kind = ireals)       :: t_wml_out
  real (kind = ireals)       :: t_bot_out
  real (kind = ireals)       :: t_b1_out
  real (kind = ireals)       :: c_t_out
  real (kind = ireals)       :: h_snow_out
  real (kind = ireals)       :: h_ice_out
  real (kind = ireals)       :: h_ml_out
  real (kind = ireals)       :: h_b1_out
  real (kind = ireals)       :: t_sfc_n
  !
  real, intent(in) :: delt !< Variable description\f$[units]\f$
  real, intent(in) :: rhow
  real, intent(in) :: tw
  real, intent(in) :: deni
  real :: ricemelt
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: nmk
  integer :: k
  integer, intent(in) :: nbs  !< Number of wavelength intervals for solar radiative transfer \f$[unitless]\f$
  integer :: l
  !==================================================================
  !       * for now, the simplest way to test is to call the interface
  !       * in a loop over the gathered lake (tiled) points.
  !       * we will likely move this inside later as suggested in the
  !       * documentation.
  !
  do k = 1,nmk
    !
    !         * also, we have set "lflk_botsed_use" to ".false." in
    !         * module "flake_configure", so "depth_bs" and "T_bs" are not
    !         * used and are set to zero here for completeness. the prognostic
    !         * "T_B1" and "H_B1" are therefore not done and left as scalars.
    !
    !         * we remove the passing of albedoes to the flake interface,
    !         * because we now pass fsg instead of fss.
    !
    !         * dmsnowdt=0 is used as per suggestion by flake documentation.
    !         * this is due to concerns about stability of snow module.
    !
    !         * store agcm fields into data types for flake.
    !
    depth_bs = 0.
    t_bs = 0.
    h_b1_in = 0.
    t_b1_in = 0.
    dmsnowdt = 0.
    !         dmsnowdt       = snowgat(k) ! no snowfall !
    i_atm_in       = fsvgat(k) + fsigat(k)
    non_solar_heat = fdlgat(k) - hfsgat(k) - hflgat(k)
    ustar          = vmodgat(k) * sqrt(cdmgat(k) * rhoagat(k)/rhow)
    depth_w        = hlakgat(k)
    par_coriolis   = tw * sin(radjgat(k))
    del_time       = delt
    t_snow_in      = ltsngat(k)
    t_ice_in       = lticgat(k)
    t_mnw_in       = ltavgat(k)
    t_wml_in       = ltmxgat(k)
    t_bot_in       = ltwbgat(k)
    c_t_in         = lshpgat(k)
    h_snow_in      = lzsngat(k)
    h_ice_in       = lzicgat(k)
    h_ml_in        = ldmxgat(k)
    t_sfc_p        = gtgat(k)
    !
    call flake_interface (dmsnowdt, i_atm_in, &
                          non_solar_heat, ustar, &
                          depth_w, depth_bs, t_bs, &
                          par_coriolis, del_time, &
                          t_snow_in,  t_ice_in, &
                          t_mnw_in,  t_wml_in, &
                          t_bot_in,  t_b1_in, &
                          c_t_in,  h_snow_in, &
                          h_ice_in,  h_ml_in, &
                          h_b1_in, t_sfc_p, &
                          albedo_water, albedo_ice, albedo_snow, &
                          t_snow_out, t_ice_out, &
                          t_mnw_out, t_wml_out, &
                          t_bot_out, t_b1_out, &
                          c_t_out, h_snow_out, &
                          h_ice_out, h_ml_out, &
                          h_b1_out, t_sfc_n)
    !
    !         * calculate effective albedo for diagnostic puproses.
    !         * the code is copied directly from the flake routines.
    !
    if (h_ice_in >= 1.e-9) then                      ! ice exists
      if (h_snow_in >= 1.e-5) then                    ! there is snow above the ice
        angat   (k) = albedo_snow
        do l = 1,nbs
          salbgat(k,l) = albedo_snow
          csalgat(k,l) = albedo_snow
        end do
      else                                           ! no snow above the ice
        do l = 1,nbs
          salbgat(k,l) = albedo_ice
          csalgat(k,l) = albedo_ice
        end do
      end if
    else                                            ! no ice-snow cover
      do l = 1,nbs
        salbgat(k,l) = albedo_water
        csalgat(k,l) = albedo_water
      end do
    end if
    !
    !         * store flake output into usual gcm-type fields.
    !
    ltsngat(k) = t_snow_out
    lticgat(k) = t_ice_out
    ltavgat(k) = t_mnw_out
    ltmxgat(k) = t_wml_out
    ltwbgat(k) = t_bot_out
    lshpgat(k) = c_t_out
    lzsngat(k) = h_snow_out
    lzicgat(k) = h_ice_out
    ldmxgat(k) = h_ml_out
    gtgat  (k) = t_sfc_n
    !
    zngat  (k) = lzsngat(k)
    tislgat(k) = lticgat(k)
    snogat (k) = lzsngat(k) * rhongat(k)   ! but not consistent density !! !
    !
    !         * calculate snow melt and runoff.
    !
    if (lzsngat(k) < h_snow_in) then
      smltgat(k) = abs((lzsngat(k) - h_snow_in) * rhongat(k))
      rofngat(k) = smltgat(k)/delt
    else
      smltgat(k) = 0.
      rofngat(k) = 0.
    end if
    if (lzicgat(k) < h_ice_in) then
      ricemelt   = abs((lzicgat(k) - h_ice_in) * deni/delt)
    else
      ricemelt   = 0.
    end if
    !
    !         * calculate runoff for fresh water flux.
    !
    if (gcgat(k) == 1.) then
      rofgat(k) = rpregat(k) + rofngat(k) + ricemelt
    else
      rofgat(k) = pregat(k) - qfsgat(k)
    end if
    !
    !         * calculate additional fields.
    !
    luimgat (k) = lzicgat(k) * deni
    pcsngat (k) = spcpgat(k) * rhsigat(k)
  end do
  !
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

