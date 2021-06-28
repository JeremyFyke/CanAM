! cosp input
   subroutine cosp_canesm_input(ioff, il1, il2, ilev)
      use cosp_defs

      implicit none

      integer, intent(in) :: ioff
      integer, intent(in) :: il1
      integer, intent(in) :: il2
      integer, intent(in) :: ilev

      integer :: i, n, isr, ip, it, ibox, ize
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


! several special fields > 1d

! isccp
      if (lclisccp) then
         do ip = 1, 7           ! nptop
            do it = 1, 7        ! ntaucld
               clisccp(il1:il2,it,ip) = o_clisccp(ioff+il1:ioff+il2,it,ip)
            end do
         end do
      end if

! parasol
      if (lparasolrefl) then
         do ip = 1, parasol_nrefl
            parasol_refl(il1:il2,ip)     =  o_parasol_refl(ioff+il1:ioff+il2,ip)
            cnt_parasol_refl(il1:il2,ip) =  ocnt_parasol_refl(ioff+il1:ioff+il2,ip)
         end do
      end if

! 3d fields that might be interpolated to special levels or not
      if (use_vgrid) then       ! interpolate to specific heights
         do n = 1, nlr
            if (lclcalipso) then
               clcalipso(il1:il2,n)     = o_clcalipso(ioff+il1:ioff+il2,n)
               cnt_clcalipso(il1:il2,n) = ocnt_clcalipso(ioff+il1:ioff+il2,n)
            end if

            if (lclcalipsoliq) then
               clcalipsoliq(il1:il2,n)     = o_clcalipsoliq(ioff+il1:ioff+il2,n)
               cnt_clcalipsoliq(il1:il2,n) = ocnt_clcalipsoliq(ioff+il1:ioff+il2,n)
            end if

            if (lclcalipsoice) then
               clcalipsoice(il1:il2,n)     = o_clcalipsoice(ioff+il1:ioff+il2,n)
               cnt_clcalipsoice(il1:il2,n) = ocnt_clcalipsoice(ioff+il1:ioff+il2,n)
            end if

            if (lclcalipsoun) then
               clcalipsoun(il1:il2,n)     = o_clcalipsoun(ioff+il1:ioff+il2,n)
               cnt_clcalipsoun(il1:il2,n) = ocnt_clcalipsoun(ioff+il1:ioff+il2,n)
            end if

            if (lclcalipso2) then
               clcalipso2(il1:il2,n)     = o_clcalipso2(ioff+il1:ioff+il2,n)
               cnt_clcalipso2(il1:il2,n) = ocnt_clcalipso2(ioff+il1:ioff+il2,n)
            end if

            if (lcfaddbze94 .or. lcfadlidarsr532) then
               cosp_height_mask(il1:il2,n) = o_cosp_height_mask(ioff+il1:ioff+il2,n)
            end if
         end do
      else
         do n = 1, ilev
            if (lclcalipso) then
                clcalipso(il1:il2,n)     =  o_clcalipso(ioff+il1:ioff+il2,n)
                cnt_clcalipso(il1:il2,n) = ocnt_clcalipso(ioff+il1:ioff+il2,n)
            end if

            if (lclcalipso2) then
                clcalipso2(il1:il2,n)     = o_clcalipso2(ioff+il1:ioff+il2,n)
                cnt_clcalipso2(il1:il2,n) = ocnt_clcalipso2(ioff+il1:ioff+il2,n)
            end if

            if (lcfaddbze94 .or. lcfadlidarsr532) then
               cosp_height_mask(il1:il2,n) = o_cosp_height_mask(ioff+il1:ioff+il2,n)
            end if
         end do
      end if

         do n = 1, lidar_ntemp
            if (lclcalipsotmp) then
               clcalipsotmp(il1:il2,n)     = o_clcalipsotmp(ioff+il1:ioff+il2,n)
               cnt_clcalipsotmp(il1:il2,n) = ocnt_clcalipsotmp(ioff+il1:ioff+il2,n)
            end if

            if (lclcalipsotmpliq) then
               clcalipsotmpliq(il1:il2,n)     = o_clcalipsotmpliq(ioff+il1:ioff+il2,n)
               cnt_clcalipsotmpliq(il1:il2,n) = &
                                  ocnt_clcalipsotmpliq(ioff+il1:ioff+il2,n)
            end if

            if (lclcalipsotmpice) then
               clcalipsotmpice(il1:il2,n)     = o_clcalipsotmpice(ioff+il1:ioff+il2,n)
               cnt_clcalipsotmpice(il1:il2,n) = &
                                  ocnt_clcalipsotmpice(ioff+il1:ioff+il2,n)
            end if

            if (lclcalipsotmpun) then
               clcalipsotmpun(il1:il2,n)     = o_clcalipsotmpun(ioff+il1:ioff+il2,n)
               cnt_clcalipsotmpun(il1:il2,n) = &
                                  ocnt_clcalipsotmpun(ioff+il1:ioff+il2,n)
            end if
         end do ! n
! cfads (2d histograms)

! calipso

      if (use_vgrid) then       ! interpolate to specific heights
         if (lcfadlidarsr532) then
            do isr = 1, sr_bins
               do n = 1, nlr
                  cfad_lidarsr532(il1:il2,n,isr) = &
                  o_cfad_lidarsr532(ioff+il1:ioff+il2,n,isr)
               end do
            end do
         end if
      else
         if (lcfadlidarsr532) then
            do isr = 1, sr_bins
               do n = 1, ilev
                  cfad_lidarsr532(il1:il2,n,isr) = &
                  o_cfad_lidarsr532(ioff+il1:ioff+il2,n,isr)
               end do
            end do
         end if
      end if

! cloudsat

      if (use_vgrid) then       ! interpolate to specific heights
         if (lcfaddbze94) then
            do ize = 1, dbze_bins
               do n = 1, nlr
                  cfad_dbze94(il1:il2,n,ize)= &
                  o_cfad_dbze94(ioff+il1:ioff+il2,n,ize)
               end do
            end do
         end if
      else
         if (lcfaddbze94) then
            do ize = 1, dbze_bins
               do n = 1, ilev
                  cfad_dbze94(il1:il2,n,ize) = &
                  o_cfad_dbze94(ioff+il1:ioff+il2,n,ize)
               end do
            end do
         end if
      end if
!
      if (lceres_sim) then
         do ip = 1, nceres
            ceres_cf(il1:il2,ip)    = o_ceres_cf(ioff+il1:ioff+il2,ip)
            ceres_cnt(il1:il2,ip)   = o_ceres_cnt(ioff+il1:ioff+il2,ip)
            ceres_ctp(il1:il2,ip)   = o_ceres_ctp(ioff+il1:ioff+il2,ip)
            ceres_tau(il1:il2,ip)   = o_ceres_tau(ioff+il1:ioff+il2,ip)
            ceres_lntau(il1:il2,ip) = o_ceres_lntau(ioff+il1:ioff+il2,ip)
            ceres_lwp(il1:il2,ip)   = o_ceres_lwp(ioff+il1:ioff+il2,ip)
            ceres_iwp(il1:il2,ip)   = o_ceres_iwp(ioff+il1:ioff+il2,ip)
            ceres_cfl(il1:il2,ip)   = o_ceres_cfl(ioff+il1:ioff+il2,ip)
            ceres_cfi(il1:il2,ip)   = o_ceres_cfi(ioff+il1:ioff+il2,ip)
            ceres_cntl(il1:il2,ip)  = o_ceres_cntl(ioff+il1:ioff+il2,ip)
            ceres_cnti(il1:il2,ip)  = o_ceres_cnti(ioff+il1:ioff+il2,ip)
            ceres_rel(il1:il2,ip)   = o_ceres_rel(ioff+il1:ioff+il2,ip)
            ceres_cdnc(il1:il2,ip)  = o_ceres_cdnc(ioff+il1:ioff+il2,ip)
            ceres_clm(il1:il2,ip)   = o_ceres_clm(ioff+il1:ioff+il2,ip)
            ceres_cntlm(il1:il2,ip) = o_ceres_cntlm(ioff+il1:ioff+il2,ip)
         end do ! ip
      end if
      if (lceres_sim .and. lswath) then
         do ip = 1, nceres
            s_ceres_cf(il1:il2,ip)    = os_ceres_cf(ioff+il1:ioff+il2,ip)
            s_ceres_cnt(il1:il2,ip)   = os_ceres_cnt(ioff+il1:ioff+il2,ip)
            s_ceres_ctp(il1:il2,ip)   = os_ceres_ctp(ioff+il1:ioff+il2,ip)
            s_ceres_tau(il1:il2,ip)   = os_ceres_tau(ioff+il1:ioff+il2,ip)
            s_ceres_lntau(il1:il2,ip) = os_ceres_lntau(ioff+il1:ioff+il2,ip)
            s_ceres_lwp(il1:il2,ip)   = os_ceres_lwp(ioff+il1:ioff+il2,ip)
            s_ceres_iwp(il1:il2,ip)   = os_ceres_iwp(ioff+il1:ioff+il2,ip)
            s_ceres_cfl(il1:il2,ip)   = os_ceres_cfl(ioff+il1:ioff+il2,ip)
            s_ceres_cfi(il1:il2,ip)   = os_ceres_cfi(ioff+il1:ioff+il2,ip)
            s_ceres_cntl(il1:il2,ip)  = os_ceres_cntl(ioff+il1:ioff+il2,ip)
            s_ceres_cnti(il1:il2,ip)  = os_ceres_cnti(ioff+il1:ioff+il2,ip)
            s_ceres_rel(il1:il2,ip)   = os_ceres_rel(ioff+il1:ioff+il2,ip)
            s_ceres_cdnc(il1:il2,ip)  = os_ceres_cdnc(ioff+il1:ioff+il2,ip)
            s_ceres_clm(il1:il2,ip)   = os_ceres_clm(ioff+il1:ioff+il2,ip)
            s_ceres_cntlm(il1:il2,ip) = os_ceres_cntlm(ioff+il1:ioff+il2,ip)
         end do ! ip
      end if

! misr
      if (lclmisr) then
         misr_cldarea(il1:il2)   = o_misr_cldarea(ioff+il1:ioff+il2)
         misr_mean_ztop(il1:il2) = o_misr_mean_ztop(ioff+il1:ioff+il2)

         do ip = 1,misr_n_cth
            dist_model_layertops(il1:il2,ip) = &
                             o_dist_model_layertops(ioff+il1:ioff+il2,ip)
         end do ! ip

         ibox = 1
         do ip = 1,misr_n_cth
            do it = 1, 7
               fq_misr_tau_v_cth(il1:il2,ibox) = &
                             o_fq_misr_tau_v_cth(ioff+il1:ioff+il2,ibox)
               ibox = ibox + 1
            end do ! it
         end do ! ip
      end if ! lclmisr

! modis
      if (lcltmodis) then
         modis_cloud_fraction_total_mean(il1:il2) = &
                       o_modis_cloud_fraction_total_mean(ioff+il1:ioff+il2)
      end if

      if (lclwmodis) then
         modis_cloud_fraction_water_mean(il1:il2) = &
                      o_modis_cloud_fraction_water_mean(ioff+il1:ioff+il2)
      end if

      if (lclimodis) then
         modis_cloud_fraction_ice_mean(il1:il2) = &
                        o_modis_cloud_fraction_ice_mean(ioff+il1:ioff+il2)
      end if

      if (lclhmodis) then
        modis_cloud_fraction_high_mean(il1:il2) = &
                       o_modis_cloud_fraction_high_mean(ioff+il1:ioff+il2)
      end if

      if (lclmmodis) then
         modis_cloud_fraction_mid_mean(il1:il2) = &
                        o_modis_cloud_fraction_mid_mean(ioff+il1:ioff+il2)
      end if

      if (lcllmodis) then
         modis_cloud_fraction_low_mean(il1:il2) = &
                        o_modis_cloud_fraction_low_mean(ioff+il1:ioff+il2)
      end if

      if (ltautmodis) then
         modis_optical_thickness_total_mean(il1:il2) = &
                    o_modis_optical_thickness_total_mean(ioff+il1:ioff+il2)
      end if

      if (ltauwmodis) then
         modis_optical_thickness_water_mean(il1:il2) = &
                    o_modis_optical_thickness_water_mean(ioff+il1:ioff+il2)
      end if

      if (ltauimodis) then
         modis_optical_thickness_ice_mean(il1:il2) = &
                      o_modis_optical_thickness_ice_mean(ioff+il1:ioff+il2)
      end if

      if (ltautlogmodis) then
         modis_optical_thickness_total_logmean(il1:il2) = &
                o_modis_optical_thickness_total_logmean(ioff+il1:ioff+il2)
      end if

      if (ltauwlogmodis) then
         modis_optical_thickness_water_logmean(il1:il2) = &
                o_modis_optical_thickness_water_logmean(ioff+il1:ioff+il2)
      end if

      if (ltauilogmodis) then
         modis_optical_thickness_ice_logmean(il1:il2) = &
                  o_modis_optical_thickness_ice_logmean(ioff+il1:ioff+il2)
      end if

      if (lreffclwmodis) then
         modis_cloud_particle_size_water_mean(il1:il2) = &
                  o_modis_cloud_particle_size_water_mean(ioff+il1:ioff+il2)
      end if

      if (lreffclimodis) then
         modis_cloud_particle_size_ice_mean(il1:il2) = &
                   o_modis_cloud_particle_size_ice_mean(ioff+il1:ioff+il2)
      end if

      if (lpctmodis) then
         modis_cloud_top_pressure_total_mean(il1:il2) = &
                   o_modis_cloud_top_pressure_total_mean(ioff+il1:ioff+il2)
      end if

      if (llwpmodis) then
         modis_liquid_water_path_mean(il1:il2) = &
                          o_modis_liquid_water_path_mean(ioff+il1:ioff+il2)
      end if

      if (liwpmodis) then
         modis_ice_water_path_mean(il1:il2) = &
                           o_modis_ice_water_path_mean(ioff+il1:ioff+il2)
      end if

      if (lclmodis) then
         ibox = 1
         do ip = 1, a_nummodispressurebins
            do it = 1, a_nummodistaubins+1
               modis_optical_thickness_vs_cloud_top_pressure(il1:il2,ibox)= &
      o_modis_optical_thickness_vs_cloud_top_pressure(ioff+il1:ioff+il2,ibox)
               ibox = ibox + 1
             end do ! it
          end do ! ip
      end if

      if (lcrimodis) then
         ibox = 1
         do ip = 1, a_nummodisrefficebins
            do it = 1, a_nummodistaubins+1
               modis_optical_thickness_vs_reffice(il1:il2,ibox)= &
                  o_modis_optical_thickness_vs_reffice(ioff+il1:ioff+il2,ibox)
               ibox = ibox + 1
             end do ! it
          end do ! ip
      end if

      if (lcrlmodis) then
         ibox = 1
         do ip = 1, a_nummodisreffliqbins
            do it = 1, a_nummodistaubins+1
               modis_optical_thickness_vs_reffliq(il1:il2,ibox)= &
               o_modis_optical_thickness_vs_reffliq(ioff+il1:ioff+il2,ibox)
               ibox = ibox + 1
             end do ! it
          end do ! ip
      end if

      if (llcdncmodis) then
         modis_liq_cdnc_mean(il1:il2) = &
                           o_modis_liq_cdnc_mean(ioff+il1:ioff+il2)
         modis_liq_cdnc_gcm_mean(il1:il2) = &
                           o_modis_liq_cdnc_gcm_mean(ioff+il1:ioff+il2)
         modis_cloud_fraction_warm_mean(il1:il2) = &
                o_modis_cloud_fraction_warm_mean(ioff+il1:ioff+il2)
      end if

   return
   end subroutine cosp_canesm_input
!
!**********************************************************************************
! put the accumulating arrays from cosp into the output arrays
!
! cosp output
   subroutine cosp_canesm_output(ioff, il1, il2, ilev)
      use cosp_defs

      implicit none

      integer, intent(in) :: ioff
      integer, intent(in) :: il1
      integer, intent(in) :: il2
      integer, intent(in) :: ilev

      integer :: i, n, isr, ip, it, ibox, ize

      do i = il1, il2

! isccp fields
         if (lalbisccp) &
         o_albisccp(ioff+i) = albisccp(i)

         if (ltauisccp) &
         o_tauisccp(ioff+i) = tauisccp(i)

         if (lpctisccp) &
         o_pctisccp(ioff+i) = pctisccp(i)

         if (lcltisccp) &
         o_cltisccp(ioff+i) = cltisccp(i)


         if (lmeantbisccp) &
         o_meantbisccp(ioff+i) = meantbisccp(i)

         if (lmeantbclrisccp) &
         o_meantbclrisccp(ioff+i) = meantbclrisccp(i)

         if (lisccp_sim) &
         o_sunl(ioff+i) = sunl(i)

! calipso fields

         if (lclhcalipso) then
            o_clhcalipso(ioff+i)    = clhcalipso(i)
            ocnt_clhcalipso(ioff+i) = cnt_clhcalipso(i)
         end if

         if (lclmcalipso) then
            o_clmcalipso(ioff+i)    = clmcalipso(i)
            ocnt_clmcalipso(ioff+i) = cnt_clmcalipso(i)
         end if

         if (lcllcalipso) then
            o_cllcalipso(ioff+i)    = cllcalipso(i)
            ocnt_cllcalipso(ioff+i) = cnt_cllcalipso(i)
         end if

         if (lcltcalipso) then
            o_cltcalipso(ioff+i)    = cltcalipso(i)
            ocnt_cltcalipso(ioff+i) = cnt_cltcalipso(i)
         end if

         if (lclhcalipsoliq) then
            o_clhcalipsoliq(ioff+i)    = clhcalipsoliq(i)
            ocnt_clhcalipsoliq(ioff+i) = cnt_clhcalipsoliq(i)
         end if

         if (lclmcalipsoliq) then
            o_clmcalipsoliq(ioff+i)    = clmcalipsoliq(i)
            ocnt_clmcalipsoliq(ioff+i) = cnt_clmcalipsoliq(i)
         end if

         if (lcllcalipsoliq) then
            o_cllcalipsoliq(ioff+i)    = cllcalipsoliq(i)
            ocnt_cllcalipsoliq(ioff+i) = cnt_cllcalipsoliq(i)
         end if

         if (lcltcalipsoliq) then
            o_cltcalipsoliq(ioff+i)    = cltcalipsoliq(i)
            ocnt_cltcalipsoliq(ioff+i) = cnt_cltcalipsoliq(i)
         end if

         if (lclhcalipsoice) then
            o_clhcalipsoice(ioff+i)    = clhcalipsoice(i)
            ocnt_clhcalipsoice(ioff+i) = cnt_clhcalipsoice(i)
         end if

         if (lclmcalipsoice) then
            o_clmcalipsoice(ioff+i)    = clmcalipsoice(i)
            ocnt_clmcalipsoice(ioff+i) = cnt_clmcalipsoice(i)
         end if

         if (lcllcalipsoice) then
            o_cllcalipsoice(ioff+i)    = cllcalipsoice(i)
            ocnt_cllcalipsoice(ioff+i) = cnt_cllcalipsoice(i)
         end if

         if (lcltcalipsoice) then
            o_cltcalipsoice(ioff+i)    = cltcalipsoice(i)
            ocnt_cltcalipsoice(ioff+i) = cnt_cltcalipsoice(i)
         end if

         if (lclhcalipsoun) then
            o_clhcalipsoun(ioff+i)    = clhcalipsoun(i)
            ocnt_clhcalipsoun(ioff+i) = cnt_clhcalipsoun(i)
         end if

         if (lclmcalipsoun) then
            o_clmcalipsoun(ioff+i)    = clmcalipsoun(i)
            ocnt_clmcalipsoun(ioff+i) = cnt_clmcalipsoun(i)
         end if

         if (lcllcalipsoun) then
            o_cllcalipsoun(ioff+i)    = cllcalipsoun(i)
            ocnt_cllcalipsoun(ioff+i) = cnt_cllcalipsoun(i)
         end if

         if (lcltcalipsoun) then
            o_cltcalipsoun(ioff+i)    = cltcalipsoun(i)
            ocnt_cltcalipsoun(ioff+i) = cnt_cltcalipsoun(i)
         end if


! cloudsat+calipso fields
         if (lcltlidarradar) then
            o_cltlidarradar(ioff+i)    = cltlidarradar(i)
            ocnt_cltlidarradar(ioff+i) = cnt_cltlidarradar(i)
         end if
      end do


! several special fields > 1d

! isccp
      if (lclisccp) then
         do ip = 1, 7           ! nptop
            do it = 1, 7        ! ntaucld
               do i = il1, il2
                  o_clisccp(ioff+i,it,ip) = clisccp(i,it,ip)

               end do
            end do
         end do
      end if

! parasol
      if (lparasolrefl) then
         do ip = 1, parasol_nrefl
            do i = il1, il2
               o_parasol_refl(ioff+i,ip)    =  parasol_refl(i,ip)
               ocnt_parasol_refl(ioff+i,ip) =  cnt_parasol_refl(i,ip)
            end do
         end do
      end if

! 3d fields that might be interpolated to special levels or not
      if (use_vgrid) then       ! interpolate to specific heights
         do n = 1, nlr
            do i = il1, il2
               if (lclcalipso) then
                  o_clcalipso(ioff+i,n)    = clcalipso(i,n)
                  ocnt_clcalipso(ioff+i,n) = cnt_clcalipso(i,n)
               end if

               if (lclcalipsoliq) then
                  o_clcalipsoliq(ioff+i,n) = clcalipsoliq(i,n)
                  ocnt_clcalipsoliq(ioff+i,n) = cnt_clcalipsoliq(i,n)
               end if

               if (lclcalipsoice) then
                  o_clcalipsoice(ioff+i,n) = clcalipsoice(i,n)
                  ocnt_clcalipsoice(ioff+i,n) = cnt_clcalipsoice(i,n)
               end if

               if (lclcalipsoun) then
                  o_clcalipsoun(ioff+i,n) = clcalipsoun(i,n)
                  ocnt_clcalipsoun(ioff+i,n) = cnt_clcalipsoun(i,n)
               end if

               if (lclcalipso2) then
                  o_clcalipso2(ioff+i,n)    = clcalipso2(i,n)
                  ocnt_clcalipso2(ioff+i,n) = cnt_clcalipso2(i,n)
               end if

               if (lcfaddbze94 .or. lcfadlidarsr532) then
                  o_cosp_height_mask(ioff+i,n) = cosp_height_mask(i,n)
               end if
            end do
         end do
      else
         do n = 1, ilev
            do i = il1, il2
               if (lclcalipso) then
                   o_clcalipso(ioff+i,n) =  clcalipso(i,n)
                   ocnt_clcalipso(ioff+i,n) = cnt_clcalipso(i,n)
               end if

               if (lclcalipsoliq) then
                  o_clcalipsoliq(ioff+i,n) = clcalipsoliq(i,n)
                  ocnt_clcalipsoliq(ioff+i,n) = cnt_clcalipsoliq(i,n)
               end if

               if (lclcalipsoice) then
                  o_clcalipsoice(ioff+i,n) = clcalipsoice(i,n)
                  ocnt_clcalipsoice(ioff+i,n) = cnt_clcalipsoice(i,n)
               end if

               if (lclcalipsoun) then
                  o_clcalipsoun(ioff+i,n) = clcalipsoun(i,n)
                  ocnt_clcalipsoun(ioff+i,n) = cnt_clcalipsoun(i,n)
               end if

               if (lclcalipso2) then
                   o_clcalipso2(ioff+i,n) = clcalipso2(i,n)
                   ocnt_clcalipso2(ioff+i,n) = cnt_clcalipso2(i,n)
               end if

               if (lcfaddbze94 .or. lcfadlidarsr532) then
                  o_cosp_height_mask(ioff+i,n) = cosp_height_mask(i,n)
               end if
            end do
         end do
      end if

         do n = 1, lidar_ntemp
            do i = il1, il2
               if (lclcalipsotmp) then
                  o_clcalipsotmp(ioff+i,n) = clcalipsotmp(i,n)
                  ocnt_clcalipsotmp(ioff+i,n) = cnt_clcalipsotmp(i,n)
               end if

               if (lclcalipsotmpliq) then
                  o_clcalipsotmpliq(ioff+i,n) = clcalipsotmpliq(i,n)
                  ocnt_clcalipsotmpliq(ioff+i,n) = &
                                        cnt_clcalipsotmpliq(i,n)
               end if

               if (lclcalipsotmpice) then
                  o_clcalipsotmpice(ioff+i,n) = clcalipsotmpice(i,n)
                  ocnt_clcalipsotmpice(ioff+i,n) = &
                                        cnt_clcalipsotmpice(i,n)
               end if

               if (lclcalipsotmpun) then
                  o_clcalipsotmpun(ioff+i,n) = clcalipsotmpun(i,n)
                  ocnt_clcalipsotmpun(ioff+i,n) = &
                                         cnt_clcalipsotmpun(i,n)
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
                     o_cfad_lidarsr532(ioff+i,n,isr) = &
                     cfad_lidarsr532(i,n,isr)
                  end do
               end do
            end do
         end if
      else
         if (lcfadlidarsr532) then
            do isr = 1, sr_bins
               do n = 1, ilev
                  do i = il1, il2
                     o_cfad_lidarsr532(ioff+i,n,isr) = &
                     cfad_lidarsr532(i,n,isr)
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
                     o_cfad_dbze94(ioff+i,n,ize)= &
                     cfad_dbze94(i,n,ize)
                  end do
               end do
            end do
         end if
      else
         if (lcfaddbze94) then
            do ize = 1, dbze_bins
               do n = 1, ilev
                  do i = il1, il2
                     o_cfad_dbze94(ioff+i,n,ize) = &
                     cfad_dbze94(i,n,ize)
                  end do
               end do
            end do
         end if
      end if
      if (lceres_sim) then
         do ip = 1, nceres
            do i = il1, il2
               o_ceres_cf(ioff+i,ip)    = ceres_cf(i,ip)
               o_ceres_cnt(ioff+i,ip)   = ceres_cnt(i,ip)
               o_ceres_ctp(ioff+i,ip)   = ceres_ctp(i,ip)
               o_ceres_tau(ioff+i,ip)   = ceres_tau(i,ip)
               o_ceres_lntau(ioff+i,ip) = ceres_lntau(i,ip)
               o_ceres_lwp(ioff+i,ip)   = ceres_lwp(i,ip)
               o_ceres_iwp(ioff+i,ip)   = ceres_iwp(i,ip)
               o_ceres_cfl(ioff+i,ip)   = ceres_cfl(i,ip)
               o_ceres_cfi(ioff+i,ip)   = ceres_cfi(i,ip)
               o_ceres_cntl(ioff+i,ip)  = ceres_cntl(i,ip)
               o_ceres_cnti(ioff+i,ip)  = ceres_cnti(i,ip)
               o_ceres_rel(ioff+i,ip)   = ceres_rel(i,ip)
               o_ceres_cdnc(ioff+i,ip)  = ceres_cdnc(i,ip)
               o_ceres_clm(ioff+i,ip)   = ceres_clm(i,ip)
               o_ceres_cntlm(ioff+i,ip) = ceres_cntlm(i,ip)
            end do ! i
         end do ! ip
      end if
      if (lceres_sim .and. lswath) then
         do ip = 1, nceres
            do i = il1, il2
               os_ceres_cf(ioff+i,ip)    = s_ceres_cf(i,ip)
               os_ceres_cnt(ioff+i,ip)   = s_ceres_cnt(i,ip)
               os_ceres_ctp(ioff+i,ip)   = s_ceres_ctp(i,ip)
               os_ceres_tau(ioff+i,ip)   = s_ceres_tau(i,ip)
               os_ceres_lntau(ioff+i,ip) = s_ceres_lntau(i,ip)
               os_ceres_lwp(ioff+i,ip)   = s_ceres_lwp(i,ip)
               os_ceres_iwp(ioff+i,ip)   = s_ceres_iwp(i,ip)
               os_ceres_cfl(ioff+i,ip)   = s_ceres_cfl(i,ip)
               os_ceres_cfi(ioff+i,ip)   = s_ceres_cfi(i,ip)
               os_ceres_cntl(ioff+i,ip)  = s_ceres_cntl(i,ip)
               os_ceres_cnti(ioff+i,ip)  = s_ceres_cnti(i,ip)
               os_ceres_rel(ioff+i,ip)   = s_ceres_rel(i,ip)
               os_ceres_cdnc(ioff+i,ip)  = s_ceres_cdnc(i,ip)
               os_ceres_clm(ioff+i,ip)   = s_ceres_clm(i,ip)
               os_ceres_cntlm(ioff+i,ip) = s_ceres_cntlm(i,ip)
            end do ! i
         end do ! ip
      end if

! misr
      if (lclmisr) then
         do i = il1, il2
            o_misr_cldarea(ioff+i)   = misr_cldarea(i)
            o_misr_mean_ztop(ioff+i) = misr_mean_ztop(i)
         end do ! i

         do ip = 1,misr_n_cth
            do i = il1, il2
               o_dist_model_layertops(ioff+i,ip) = &
                                     dist_model_layertops(i,ip)
            end do ! i
         end do ! ip

         ibox = 1
         do ip = 1,misr_n_cth
            do it = 1, 7
               do i = il1, il2
                  o_fq_misr_tau_v_cth(ioff+i,ibox) = &
                                     fq_misr_tau_v_cth(i,ibox)
               end do ! i
               ibox = ibox + 1
            end do ! it
         end do ! ip
      end if ! lclmisr

! modis
      if (lcltmodis) then
         do i = il1, il2
            o_modis_cloud_fraction_total_mean(ioff+i) = &
                              modis_cloud_fraction_total_mean(i)
         end do ! i
      end if

      if (lclwmodis) then
         do i = il1, il2
            o_modis_cloud_fraction_water_mean(ioff+i) = &
                              modis_cloud_fraction_water_mean(i)
         end do ! i
      end if

      if (lclimodis) then
         do i = il1, il2
            o_modis_cloud_fraction_ice_mean(ioff+i) = &
                              modis_cloud_fraction_ice_mean(i)
         end do ! i
      end if

      if (lclhmodis) then
         do i = il1, il2
            o_modis_cloud_fraction_high_mean(ioff+i) = &
                              modis_cloud_fraction_high_mean(i)
         end do ! i
      end if

      if (lclmmodis) then
         do i = il1, il2
            o_modis_cloud_fraction_mid_mean(ioff+i) = &
                              modis_cloud_fraction_mid_mean(i)
         end do ! i
      end if

      if (lcllmodis) then
         do i = il1, il2
            o_modis_cloud_fraction_low_mean(ioff+i) = &
                              modis_cloud_fraction_low_mean(i)
         end do ! i
      end if

      if (ltautmodis) then
         do i = il1, il2
            o_modis_optical_thickness_total_mean(ioff+i) = &
                            modis_optical_thickness_total_mean(i)
         end do ! i
      end if

      if (ltauwmodis) then
         do i = il1, il2
            o_modis_optical_thickness_water_mean(ioff+i) = &
                            modis_optical_thickness_water_mean(i)
         end do ! i
      end if

      if (ltauimodis) then
         do i = il1, il2
            o_modis_optical_thickness_ice_mean(ioff+i) = &
                            modis_optical_thickness_ice_mean(i)
         end do ! i
      end if

      if (ltautlogmodis) then
         do i = il1, il2
            o_modis_optical_thickness_total_logmean(ioff+i) = &
                        modis_optical_thickness_total_logmean(i)
         end do ! i
      end if

      if (ltauwlogmodis) then
         do i = il1, il2
            o_modis_optical_thickness_water_logmean(ioff+i) = &
                         modis_optical_thickness_water_logmean(i)
         end do ! i
      end if

      if (ltauilogmodis) then
         do i = il1, il2
            o_modis_optical_thickness_ice_logmean(ioff+i) = &
                          modis_optical_thickness_ice_logmean(i)
         end do ! i
      end if

      if (lreffclwmodis) then
         do i = il1, il2
            o_modis_cloud_particle_size_water_mean(ioff+i) = &
                        modis_cloud_particle_size_water_mean(i)
         end do ! i
      end if

      if (lreffclimodis) then
         do i = il1, il2
            o_modis_cloud_particle_size_ice_mean(ioff+i) = &
                        modis_cloud_particle_size_ice_mean(i)
         end do ! i
      end if

      if (lpctmodis) then
         do i = il1, il2
            o_modis_cloud_top_pressure_total_mean(ioff+i) = &
                       modis_cloud_top_pressure_total_mean(i)
         end do ! i
      end if

      if (llwpmodis) then
         do i = il1, il2
            o_modis_liquid_water_path_mean(ioff+i) = &
                                 modis_liquid_water_path_mean(i)
         end do ! i
      end if

      if (liwpmodis) then
         do i = il1, il2
            o_modis_ice_water_path_mean(ioff+i) = &
                                 modis_ice_water_path_mean(i)
         end do ! i
      end if

      if (lclmodis) then
         ibox = 1
         do ip = 1, a_nummodispressurebins
            do it = 1, a_nummodistaubins+1
               do i = il1, il2
          o_modis_optical_thickness_vs_cloud_top_pressure(ioff+i,ibox)= &
              modis_optical_thickness_vs_cloud_top_pressure(i,ibox)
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
                      o_modis_optical_thickness_vs_reffice(ioff+i,ibox)= &
                         modis_optical_thickness_vs_reffice(i,ibox)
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
                      o_modis_optical_thickness_vs_reffliq(ioff+i,ibox)= &
                         modis_optical_thickness_vs_reffliq(i,ibox)
                end do ! i
                ibox = ibox + 1
             end do ! it
          end do ! ip
      end if

      if (llcdncmodis) then
         do i = il1, il2
            o_modis_liq_cdnc_mean(ioff+i) = &
                                 modis_liq_cdnc_mean(i)
            o_modis_liq_cdnc_gcm_mean(ioff+i) = &
                                 modis_liq_cdnc_gcm_mean(i)
            o_modis_cloud_fraction_warm_mean(ioff+i) = &
                      modis_cloud_fraction_warm_mean(i)
         end do ! i
      end if

   return
   end subroutine cosp_canesm_output
