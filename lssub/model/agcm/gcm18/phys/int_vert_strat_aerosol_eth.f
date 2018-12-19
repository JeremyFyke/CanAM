      SUBROUTINE INT_VERT_STRAT_AEROSOL_ETH(sw_ext_sa_gcm,    ! OUTPUT
     &                                      sw_ssa_sa_gcm, 
     &                                      sw_g_sa_gcm,
     &                                      lw_abs_sa_gcm,
     &                                      w055_vtau_sa_gcm,
     &                                      w110_vtau_sa_gcm,
     &                                      w055_ext_sa_gcm,
     &                                      w110_ext_sa_gcm,
     &                                      sw_ext_sa_in,     ! INPUT
     &                                      sw_ssa_sa_in,
     &                                      sw_g_sa_in,
     &                                      lw_ext_sa_in,
     &                                      lw_ssa_sa_in,
     &                                      w055_ext_sa_in,
     &                                      w110_ext_sa_in,
     &                                      pres_sa_in,
     &                                      shtj,
     &                                      shj,
     &                                      dz,
     &                                      trop_pres,
     &                                      pres_sfc,
     &                                      ilgz,
     &                                      il1z,
     &                                      il2z,
     &                                      ilg,
     &                                      il1,
     &                                      il2,
     &                                      nlev_gcm,
     &                                      nlay_gcm,
     &                                      nlev_sa,
     &                                      nbs,
     &                                      nbl)


C
C     * JAN 10/17 - J. COLE   
C
C     * INTERPOLATE STRATOSPHERIC AEROSOL DATA FROM ETHZ VERTICAL
C     * GRID (PRESSURES) ONTO THE CURRENT GCM VERTICAL LEVELS AND
C     * GENERATE SOME DIAGNOSTIC OUTPUT.
C
C     METHOD:
C
C     INTERPOLATE DATA FROM INPUT VERTICAL GRID ONTO GCM VERTICAL GRID.
C     THE STRATOSPHERIC AEROSOL DATASET EXTENDS RATHER LOW DOWN INTO THE ATMOSPHERE,
C     SO WE FOLLOW THE ETHZ ADVICE AND ONLY USE THE AEROSOL OPTICAL PROPERTIES ABOVE
C     THE LOCAL TROPOPAUSE.
C
C     FOR DIAGNOSTICS WE SAVE THE VERTICALLY INTEGRATED OPTICAL THICKNESS ABOVE
C     THE LOCAL TROPOPAUSE FOR 0.55 AND 11 MICRONS.
C
C     NOTE THAT THE GCM PRESSURE GOES FROM TOP TO BOTTOM WHILE ETHZ PRESSURES
C     GO FROM BOTTOM TO TOP.

      IMPLICIT NONE

! PARAMETERS

      REAL, PARAMETER ::
     & R_ZERO = 0.0,
     & R_ONE  = 1.0,
     & M2KM   = 0.001

! INPUT

      INTEGER, INTENT(IN) :: 
     & ilgz,
     & il1z,
     & il2z,
     & ilg,
     & il1,
     & il2,
     & nlev_gcm,
     & nlay_gcm,
     & nlev_sa,
     & nbs,
     & nbl

      REAL, INTENT(IN) ::
     & sw_ext_sa_in(ilgz,nlev_sa,nbs), ! (1/km)
     & sw_ssa_sa_in(ilgz,nlev_sa,nbs), ! (unitless)
     & sw_g_sa_in(ilgz,nlev_sa,nbs),   ! (unitless)
     & lw_ext_sa_in(ilgz,nlev_sa,nbl), ! (1/km)
     & lw_ssa_sa_in(ilgz,nlev_sa,nbl), ! (unitless)
     & w055_ext_sa_in(ilgz,nlev_sa),   ! (1/km)
     & w110_ext_sa_in(ilgz,nlev_sa),   ! (1/km)
     & pres_sa_in(ilgz,nlev_sa),       ! (Pa)
     & trop_pres(ilg),                 ! (hPa)
     & shtj(ilg,nlev_gcm),             ! (unitless)
     & shj(ilg,nlay_gcm),              ! (unitless)
     & pres_sfc(ilg),                  ! (hPa)
     & dz(ilg,nlay_gcm)                ! (meters)

! OUTPUT
      REAL, INTENT(OUT) ::
     & sw_ext_sa_gcm(ilg,nlay_gcm,nbs), ! (1/km)
     & sw_ssa_sa_gcm(ilg,nlay_gcm,nbs), ! (unitless)
     & sw_g_sa_gcm(ilg,nlay_gcm,nbs),   ! (unitless)
     & lw_abs_sa_gcm(ilg,nlay_gcm,nbl), ! (1/km)
     & w055_vtau_sa_gcm(ilg),           ! (unitless)
     & w110_vtau_sa_gcm(ilg),           ! (unitless)
     & w055_ext_sa_gcm(ilg,nlay_gcm),   ! (unitless)
     & w110_ext_sa_gcm(ilg,nlay_gcm)    ! (unitless

! LOCAL

      INTEGER :: 
     & ilay_sa,
     & ilay_gcm,
     & ilev_gcm,
     & ilz,
     & il,
     & ib,
     & ip,
     & nlev_sa_m1

      REAL ::
     & pres_lev1,
     & pres_lev2,
     & sum_wgt,
     & w055_ext,
     & w110_ext,
     & dz_loc

      INTEGER ::
     & lay_ind_trop(ilg),
     & lp(2)

      REAL ::
     & pres_lay(ilg,nlay_gcm),
     & w(2),
     & sw_ext(nbs),
     & sw_ssa(nbs),
     & sw_g(nbs),
     & lw_abs(nbl)

      nlev_sa_m1 = nlev_sa - 1

!
! Zero out the output, values are only added if above the tropopause.
!

      sw_ext_sa_gcm(:,:,:) = R_ZERO
      sw_ssa_sa_gcm(:,:,:) = R_ZERO
      sw_g_sa_gcm(:,:,:)   = R_ZERO
      lw_abs_sa_gcm(:,:,:) = R_ZERO
      w055_vtau_sa_gcm(:)  = R_ZERO
      w110_vtau_sa_gcm(:)  = R_ZERO
      w055_ext_sa_gcm(:,:) = R_ZERO
      w110_ext_sa_gcm(:,:) = R_ZERO

!
! Compute the pressure of the GCM layers.
!
      
      DO ilay_gcm = 1, nlay_gcm
         DO il = il1, il2
            pres_lay(il,ilay_gcm) = pres_sfc(il)*shj(il,ilay_gcm)
         END DO ! il
      END DO ! ilay_gcm

!
! Find the local model layer that contains the tropopause.
!      

      DO ilay_gcm = 1, nlay_gcm
         DO il = il1, il2
            pres_lev1 = pres_sfc(il)*shtj(il,ilay_gcm)
            pres_lev2 = pres_sfc(il)*shtj(il,ilay_gcm+1)
            
            IF (trop_pres(il) .GT. pres_lev1 .AND.
     &          trop_pres(il) .LE. pres_lev2) THEN ! Tropopause is somewhere in this layer
               lay_ind_trop(il) = ilay_gcm
            END IF

         END DO ! il
      END DO ! ilay_gcm
      
!
! Loop over the model levels and interpolate the stratospheric aerosols
! from the ETHZ levels to the GCM levels.  This is only done for levels
! that are above the tropopause.
!
      
      ilz = 1

      DO ilay_gcm = 1, nlay_gcm
         DO il = il1, il2
            IF (ilay_gcm .LT. lay_ind_trop(il)) THEN
               pres_lev1 =  pres_lay(il,ilay_gcm)

               sw_ext(:) = R_ZERO
               sw_ssa(:) = R_ZERO
               sw_g(:)   = R_ZERO
               lw_abs(:) = R_ZERO
               w055_ext  = R_ZERO
               w110_ext  = R_ZERO
               sum_wgt   = R_ONE

               DO ilay_sa = 1, nlev_sa_m1

                  IF (pres_sa_in(ilz,ilay_sa)   .GE. pres_lev1 .AND.
     &                pres_sa_in(ilz,ilay_sa+1) .LT. pres_lev1) THEN

                     w(1)    = pres_lev1 - pres_sa_in(ilz,ilay_sa+1)
                     w(2)    = pres_sa_in(ilz,ilay_sa) - pres_lev1
                     lp(1)   = ilay_sa+1
                     lp(2)   = ilay_sa
                     sum_wgt = SUM(w)

                     DO ip = 1, 2
                        sw_ext(:) = sw_ext(:)
     &                            + sw_ext_sa_in(ilz,lp(ip),:)*w(ip)
                        
                        sw_ssa(:) = sw_ssa(:)
     &                            + sw_ssa_sa_in(ilz,lp(ip),:)
     &                             *sw_ext_sa_in(ilz,lp(ip),:)*w(ip)

                        sw_g(:)   = sw_g(:)
     &                            + sw_ssa_sa_in(ilz,lp(ip),:)
     &                             *sw_ext_sa_in(ilz,lp(ip),:)
     &                             *sw_g_sa_in(ilz,lp(ip),:)*w(ip)

                        lw_abs(:) = lw_abs(:)
     &                            + lw_ext_sa_in(ilz,lp(ip),:)
     &                             *(R_ONE-lw_ssa_sa_in(ilz,lp(ip),:))
     &                            *w(ip)
                        
                        w055_ext  = w055_ext
     &                            + w055_ext_sa_in(ilz,lp(ip))*w(ip)

                        w110_ext  = w110_ext
     &                            + w110_ext_sa_in(ilz,lp(ip))*w(ip)

                     END DO ! ip
                 END IF ! pres_sa_in
               END DO ! ilay_sa

               IF (SUM(sw_ext) > R_ZERO) THEN
                  sw_g_sa_gcm(il,ilay_gcm,:)   = sw_g(:)/sw_ssa(:)
                  sw_ssa_sa_gcm(il,ilay_gcm,:) = sw_ssa(:)/sw_ext(:)
                  sw_ext_sa_gcm(il,ilay_gcm,:) = sw_ext(:)/sum_wgt
               ELSE
                  sw_g_sa_gcm(il,ilay_gcm,:)   = R_ZERO
                  sw_ssa_sa_gcm(il,ilay_gcm,:) = R_ZERO
                  sw_ext_sa_gcm(il,ilay_gcm,:) = R_ZERO
               END IF
               
               IF (SUM(lw_abs) > R_ZERO) THEN
                  lw_abs_sa_gcm(il,ilay_gcm,:) = lw_abs(:)/sum_wgt
               ELSE
                  lw_abs_sa_gcm(il,ilay_gcm,:) = R_ZERO
               END IF
               
               IF (w055_ext > R_ZERO) THEN
                  w055_ext_sa_gcm(il,ilay_gcm) = w055_ext/sum_wgt
               ELSE
                  w055_ext_sa_gcm(il,ilay_gcm) = R_ZERO
               END IF

               IF (w110_ext > R_ZERO) THEN
                  w110_ext_sa_gcm(il,ilay_gcm) = w110_ext/sum_wgt
               ELSE
                  w110_ext_sa_gcm(il,ilay_gcm) = R_ZERO
               END IF

!
! Diagnose the vertically integerate optical thickness above the local
! tropopause.
!
               dz_loc = dz(il,ilay_gcm)*M2KM ! Layer thickness in km

               w055_vtau_sa_gcm(il) = w055_vtau_sa_gcm(ilz)
     &                              + (w055_ext/sum_wgt)*dz_loc

               w110_vtau_sa_gcm(il) = w110_vtau_sa_gcm(ilz)
     &                              + (w110_ext/sum_wgt)*dz_loc
               
            END IF ! trop
         END DO ! il
      END DO ! ilay_gcm


      RETURN

      END
