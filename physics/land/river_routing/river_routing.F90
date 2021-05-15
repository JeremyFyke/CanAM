!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine river_routing(fout,fout_land,velocity, &
                         previous_gw_store,previous_sw_store,previous_sw_outflow, &
                         previous_sw_inflow,previous_depth,previous_gw_outflow, &
                         rof,rofo,flnd,flak,slope,width,length,direction,gw_delay, &
                         lat1,lon1,lat2,lon2,lat3,lon3,lat4,lon4,lat5,lon5, &
                         lat6,lon6,lat7,lon7,landmask, &
                         delt,isbeg,lonsl,lon,lat)
  !=======================================================================
  !
  !     * river routing algorithm - vivek arora
  !
  !     * aug 2/2016   - m. lazare - lonsl also passed in and used to dimension
  !                                  all arrays except {rof,rofo,flnd,flak}.
  !                                - all references to "LON-1" (including do-loops)
  !                                  changed to "LONSL".
  !                                - re-ordering of subroutine statement to
  !                                  better reflect what is output only, input
  !                                  only, i/o and internal.
  !                                - flak used as well as flnd to define what is
  !                                  ocean fraction (focn=1.-flnd-flak) and this is now
  !                                  used instead of "1.-FLND".
  !                                - delt and isbeg passed in and used to calculate
  !                                  dtcoup, which replaces hardcoded 86400. (ie one day).
  !                                  this is also passed to a new version of
  !                                  do_surface_routing.
  !                                - "YESTERDAYS" -> "PREVIOUS".
  !     * aug 2016     - v. arora  changes made by vivek for switch over to cmip6
  !                                 setup with nemo ocean and new coupler.
  !                                 take out all flinging stuff from closed
  !                                 oceans and lakes. plus account for fractional
  !                                 land. this code, therefore, now only routes
  !                                 runoff to produce routed runoff that is dumped
  !                                 into grid cells with land fraction less than 0.49.
  !
  !                                 this routed runoff called fout is what will needed
  !                                 to be passed to the coupler.
  !
  !     * nov 10/2015 - m.lazare. adapted from coupler routine for agcm:
  !     *                         - no cpp directives.
  !     *                         - lon,lat,maxx passed in instead of
  !     *                           parameter statement.
  !
  !     * 19/07/00 dy.robitaille/v.arora
  !         modified great lakes/st. lawrence river code
  !         solved previous/current time step variable mix-up bug
  !
  !     * s.tinis
  !         modified for cgcm3 use
  !
  !     * input rof total runoff in kg/m^2/s over land
  !     * input rofo - overland runoff in kg/m^2/s
  !     * input flnd - fraction of land in each grid cell
  !     * input flak - fraction of inland lake fraction

  !     * output fout flux in kgm/m^2/s, at the mouth of rivers all along
  !     * the continental edges and over inland water bodies.
  !
  !     * fout_land - output flux in  m^3/s over land, using this we
  !     * can see what does the river discharge looks like at any point within
  !     * a river basin, as well as find the outflow into the ocean cells
  !     * along the continental edges, but fout_land cannot be used to find
  !     * fresh water flux (p-e) over ocean cells. thus this quantity is
  !     * essentially for diagnostics. the actual freshwater flux which
  !     * affects salinity is given by fout
  !
  !     * details of river routing parameters
  !
  !     * slope - the slope between the grid cells found using the mean
  !     *         elevations
  !
  !     * width - width of the river along the various sections of the
  !     *          digital river network at the gcm resolution parameterized
  !     *          using a width-mean annual discharge relationship
  !
  !     * length - distance between the upstream and downstream cell in km.
  !
  !     * direction - direction of river flow
  !     *             1 - north, 2 - ne, 3 - east, 4 - se,
  !     *             5 - south, 6 - sw, 7 - west, 8 - nw
  !     *             0 - internally drained cell
  !     *             9 - internally drained river mouth
  !
  !     * gw_delay - ground water delay factor for the gcm cell, function
  !     *            of major soil type in the grid cell
  !
  !     * lat1, lon1 - latitude and longitude of neighbouring cell which
  !     *                drains its water into the given gcm cell
  !     *               there are upto 7 neighbouring upstream cells at 96x48
  !     *               resolution, that is why we go upto lat7 & lon7
  !
  !     * landmask - ground cover extracted from my routing parameter file, based
  !     *      on which routing is performed. this is different from any gc
  !     *      in the agcm and based on 0.49 fractional land threshold.
  !     *      all grid cells with less than 49% land are deemed water/ocean
  !     *      as far as river routing is concerned.
  !
  !=======================================================================

  implicit none

  integer, intent(in) :: isbeg  !< Timestep interval for coupling to ocean/sea-ice and to save fields related to that coupling \f$[unitless]\f$
  integer, intent(in) :: lonsl
  integer, intent(in) :: lon
  integer, intent(in) :: lat
  !
  !     * output.
  !
  real, intent(inout), dimension(lon,lat) :: fout !< Variable description\f$[units]\f$
  real, intent(inout), dimension(lon,lat) :: fout_land !< Variable description\f$[units]\f$
  real, intent(inout), dimension(lon,lat) :: velocity !< Variable description\f$[units]\f$
  !
  !     * input/output.
  !
  real, intent(inout), dimension(lon,lat) :: previous_sw_inflow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(lon,lat) :: previous_depth !< Variable description\f$[units]\f$
  real, intent(inout), dimension(lon,lat) :: previous_sw_store !< Variable description\f$[units]\f$
  real, intent(inout), dimension(lon,lat) :: previous_sw_outflow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(lon,lat) :: previous_gw_outflow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(lon,lat) :: previous_gw_store !< Variable description\f$[units]\f$
  !
  !     * input.
  !
  real, intent(in), dimension(lon,lat) :: rof !< Variable description\f$[units]\f$
  real, intent(in), dimension(lon,lat) :: rofo !< Variable description\f$[units]\f$
  real, intent(in), dimension(lon,lat) :: flnd !< Variable description\f$[units]\f$
  real, intent(in), dimension(lon,lat) :: flak !< Variable description\f$[units]\f$

  real, intent(in), dimension(lonsl,lat) :: slope !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: width !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: length !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: direction !< Variable description\f$[units]\f$
  real, intent(inout), dimension(lonsl,lat) :: gw_delay !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: landmask !< Variable description\f$[units]\f$

  real, intent(in), dimension(lonsl,lat) :: lat1 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lat2 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lat3 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lat4 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lat5 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lat6 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lat7 !< Variable description\f$[units]\f$

  real, intent(in), dimension(lonsl,lat) :: lon1 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lon2 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lon3 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lon4 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lon5 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lon6 !< Variable description\f$[units]\f$
  real, intent(in), dimension(lonsl,lat) :: lon7 !< Variable description\f$[units]\f$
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
  !     * internal.
  !
  real, dimension(lonsl,lat) :: gcm_cell_area
  real, dimension(lonsl,lat) :: percolation
  real, dimension(lonsl,lat) :: surface_runoff
  real, dimension(lonsl,lat) :: neighbour_inflow

  real, dimension(lonsl,lat) :: sw_inflow
  real, dimension(lonsl,lat) :: depth
  real, dimension(lonsl,lat) :: sw_store
  real, dimension(lonsl,lat) :: sw_outflow
  real, dimension(lonsl,lat) :: gw_outflow
  real, dimension(lonsl,lat) :: gw_store
  real, dimension(lonsl,lat) :: gw_inflow

  integer, dimension(7,lonsl,lat) :: neighbour_lat
  integer, dimension(7,lonsl,lat) :: neighbour_lon

  real*8 :: pi
  real*8 , dimension(lat) :: wl
  real*8 , dimension(lat) :: radl
  real*8 , dimension(lat) :: wossl
  real*8 , dimension(lat) :: sl
  real*8 , dimension(lat) :: cl
  real*8 , dimension(lonsl) :: ml

  real :: earth_radius
  real :: cc
  real, intent(in) :: delt

  real :: prev_depth
  real :: prev_going_in
  real :: cur_slope
  real :: cur_distance
  real :: cur_width
  real :: vel
  real :: cur_depth
  real :: going_in
  real :: coming_out
  real :: focn
  real :: dtcoup
  real :: fwater

  integer :: lath
  integer :: i
  integer :: j
  integer :: dir
  integer :: n
  integer :: n_lat
  integer :: n_lon
  integer :: nwdmax

  parameter(nwdmax = 18528)
  parameter(pi = 3.1415926535898d0)
  parameter(earth_radius = 6371.22)                              ! km
  !-----------------------------------------------------------------------
  !     calculate coupling time frequency in seconds

  dtcoup = delt * real(isbeg)

  !     first, initialize velocity, fout and fout_land to zero

  do j = 1,lat
    do i = 1,lonsl
      fout     (i,j) = 0.0
      fout_land(i,j) = 0.0
      velocity (i,j) = 0.0
    end do
  end do

  !     get the gaussian weights into wl so that we can find the
  !     areas of the gcm cells, we need these areas because the routing
  !     algorithm finds discharge in m^3/s which we will later convert to
  !     kg/m^2/s

  lath = lat/2
  call gaussg(lath,sl,wl,cl,radl,wossl)
  call trigl(lath,sl,wl,cl,radl,wossl)

  !     wl contains zonal weights, lets find meridional weights

  do i = 1,lonsl
    ml(i) = 1.0/(real(lonsl))
  end do

  !     find the areas of gcm cells in km^2

  do j = 1,lat
    do i = 1,lonsl

      gcm_cell_area(i,j) = 4 * pi * (earth_radius ** 2) * wl(j) * ml(i)/2.0

      !       dividing by 2.0 because wl(1 to lat) add to 2.0 not 1.0

    end do
  end do

  !     okay now we know the area of gcm cells
  !     arrange lats and lons of neighbouring cells in an array

  do j = 1,lat
    do i = 1,lonsl
      neighbour_lat(1,i,j) = nint(lat1(i,j))
      neighbour_lat(2,i,j) = nint(lat2(i,j))
      neighbour_lat(3,i,j) = nint(lat3(i,j))
      neighbour_lat(4,i,j) = nint(lat4(i,j))
      neighbour_lat(5,i,j) = nint(lat5(i,j))
      neighbour_lat(6,i,j) = nint(lat6(i,j))
      neighbour_lat(7,i,j) = nint(lat7(i,j))

      neighbour_lon(1,i,j) = nint(lon1(i,j))
      neighbour_lon(2,i,j) = nint(lon2(i,j))
      neighbour_lon(3,i,j) = nint(lon3(i,j))
      neighbour_lon(4,i,j) = nint(lon4(i,j))
      neighbour_lon(5,i,j) = nint(lon5(i,j))
      neighbour_lon(6,i,j) = nint(lon6(i,j))
      neighbour_lon(7,i,j) = nint(lon7(i,j))

    end do
  end do

  !     the land surface scheme saves rof - total runoff and rofo - the
  !     overland runoff. so we have to find deep soil percolation/base flow
  !     ourselves for land cells only

  do j = 1,lat
    do i = 1,lonsl
      if (landmask(i,j) < - 0.5) then
        percolation(i,j) = rof(i,j) - rofo(i,j)
        if (percolation(i,j) < 0.0) then
          percolation(i,j) = 0.0
        end if
        !        to deal with great lakes, and any large lakes for that matter,
        !        which affect river flow we need a simple mechanism to increase
        !        the residence time of water. e.g. the residence time of water in
        !        lake superior (the largest great lake is ~200 yrs) and in lake
        !        erie is around 2-3 yrs. residence time in inland lakes depends
        !        on lake volume (which, of course, depends on lake depth and area).
        !        we do have lake depth, but area is tricky because a lake maybe spread
        !        across multiple grid cells.
        !
        !        so for now we just assume if lake fraction is greater than some
        !        threshold then we increase the gw_delay to some relatively larger
        !        number than our max. value of 60 days
        !
        if (flak(i,j) > 0.4) then
          gw_delay(i,j) = 300.0
        end if

      end if
    end do
  end do

  !     do the routing bit cell by cell for each land cell
  !     & add p-e for ocean cells

  do j = 1,lat
    do i = 1,lonsl

      !       set the temporary variables to zero before each new grid point calculations
      !
      prev_depth = 0.
      prev_going_in = 0.
      cur_slope = 0.
      cur_distance = 0.
      cur_width = 0.
      vel = 0.
      cur_depth = 0.
      going_in = 0.
      coming_out = 0.

      if (landmask(i,j) < - 0.5) then               ! do routing calculation for land cells
        !                                             ! this mask comes from river parameters file
        !                                             ! and is based on fractional land threshold
        !                                             ! of 0.49 that vivek used.
        dir = nint(direction(i,j))

        if (dir >= 1 .and. dir <= 8) then        ! ordinary land grid cells

          !         convert kg/m^2/s into m^3/s; the conversion formula is:
          !           flow(m^3/s) = flux(kg/m^2/s)*area(km^2)*10^6(m^2/km^2)/density(=1000 kg/m^3)
          !                         * flnd

          surface_runoff(i,j) = rofo(i,j) * flnd(i,j) * &
                                gcm_cell_area(i,j) * 1000.0
          gw_inflow(i,j) = percolation(i,j) * flnd(i,j) * &
                           gcm_cell_area(i,j) * 1000.0

          !         so far we know what is the surface runoff and gw_inflow, now we
          !         find the inflow from neighbouring cells, which could even be a little
          !         far located internally drained cells

          neighbour_inflow(i,j) = 0.0
          do n = 1,7
            n_lat = neighbour_lat(n,i,j)
            n_lon = neighbour_lon(n,i,j)
            if (n_lat /= 0 .and. n_lon /= 0) then
              neighbour_inflow(i,j) = neighbour_inflow(i,j) + &
                                      previous_sw_outflow(n_lon,n_lat)
            end if
          end do


          !         find the gw factor using the gw delay factor

          if (gw_delay(i,j) == 0.0)call        xit('RIVER_ROUTING', - 1)

          cc = exp( - 1.0/gw_delay(i,j))

          !         find the gw outflow and update the gw store

          gw_outflow(i,j) = cc * previous_gw_outflow(i,j) + &
                            (1.0 - cc) * gw_inflow(i,j)
          gw_store(i,j) = previous_gw_store(i,j) + gw_inflow(i,j) * dtcoup &
                          - gw_outflow(i,j) * dtcoup

          !         check if gw store goes below zero and correct accordingly

          if (gw_store(i,j) < 0.0) then
            if (previous_gw_store(i,j) > 0.0) then
              gw_outflow(i,j) = previous_gw_store(i,j)/dtcoup + &
                                gw_inflow(i,j) - 0.05
              if (gw_outflow(i,j) < 0.0)gw_outflow(i,j) = 0.0
              gw_store(i,j) = previous_gw_store(i,j) + &
                              gw_inflow(i,j) * dtcoup - gw_outflow(i,j) * dtcoup
            end if
          end if

          !         now we are ready to route the water thru the river channel
          !         so we find what goes into the river channel

          sw_inflow(i,j) = surface_runoff(i,j) + gw_outflow(i,j) + &
                           neighbour_inflow(i,j)


          !         prepare to call the surface routing subroutine


          going_in = sw_inflow(i,j)
          prev_going_in = previous_sw_inflow(i,j)
          prev_depth = previous_depth(i,j)
          cur_slope = slope(i,j)
          cur_distance = length(i,j) * 1000. ! conversion from km to m
          cur_width = width(i,j)

          !         check for -ve inflow

          if (going_in < 0.0) then
            write( * , * )'FOR CELL (LONG,LAT) [',i,',',j,']'
            write( * , * )' - VE FLOW GOING IN FOR SURFACE ROUTING = ',going_in
            write( * , * )'SURFACE RUNOFF    = ',surface_runoff(i,j)
            write( * , * )'GW_OUTFLOW        = ',gw_outflow(i,j)
            write( * , * )'NEIGHBOUR_INFLOW  = ',neighbour_inflow(i,j)
            call                  xit('RIVER_ROUTING', - 2)
          end if

          !         call the surface routing subroutine

          call do_surface_routing(going_in,coming_out,prev_depth, &
                                  cur_slope,cur_distance,prev_going_in,cur_depth,vel, &
                                  cur_width,dtcoup)

          !         check for -ve outflow

          if (coming_out < 0.0) then
            write( * , * )'FOR CELL (LONG,LAT) [',i,',',j,']'
            write( * , * )' - VE FLOW COMING OUT OF SURFACE ROUTING = ' &
      ,coming_out
            write( * , * )'COMING OUT = ',coming_out
            call                  xit('RIVER_ROUTING', - 3)
          end if


          sw_outflow(i,j) = coming_out

          sw_store(i,j) = previous_sw_store(i,j) + &
                          (sw_inflow(i,j) - sw_outflow(i,j)) * dtcoup


          !         check if sw store goes below zero, correct sw_outflow
          !         and adjust the flow depth accordingly


          if (sw_store(i,j) < 0.0) then
            if (previous_sw_store(i,j) > 0.0) then
              sw_outflow(i,j) = previous_sw_store(i,j)/dtcoup + &
                                sw_inflow(i,j) - 0.1
              if (sw_outflow(i,j) < 0.0) then
                sw_outflow(i,j) = 0.0
              end if
              sw_store(i,j) = previous_sw_store(i,j) + &
                              sw_inflow(i,j) * dtcoup - sw_outflow(i,j) * dtcoup

              !           also adjust the flow depth to match the corrected outflow
              !           0.040 in the eqn. below is manning n
              cur_depth = ((sw_outflow(i,j) * 0.040)/ &
                          (width(i,j) * slope(i,j) ** 0.5)) ** (3./5.)

              !           save the new velocity as well
              vel = (1./0.040) * ((cur_depth) ** (2./3.)) * (slope(i,j) ** 0.5)

            end if
          end if

          velocity(i,j) = vel
          depth(i,j) = cur_depth


          fout_land(i,j) = sw_outflow(i,j)

        end if                                ! if dir is between 1 and 8 ie ordinary cells

        if (dir == 0) then                ! if internally drained cells

          !          if internally drained cell then everything goes into the
          !          groundwater store which has a time delay of 100 days

          gw_inflow(i,j) = rof(i,j) * flnd(i,j) * &
                           gcm_cell_area(i,j) * 1000.0

          neighbour_inflow(i,j) = 0.0
          do n = 1,7
            n_lat = neighbour_lat(n,i,j)
            n_lon = neighbour_lon(n,i,j)
            if (n_lat /= 0 .and. n_lon /= 0) then
              neighbour_inflow(i,j) = neighbour_inflow(i,j) + &
                                      previous_sw_outflow(n_lon,n_lat)
            end if
          end do

          !          add neighbour inflow to gw inflow as well and
          !          find the gw outflow and update the gw store

          gw_inflow(i,j) = gw_inflow(i,j) +  neighbour_inflow(i,j)

          !          find the gw outflow and update the gw store

          cc = exp( - 1./100.)
          gw_outflow(i,j) = cc * previous_gw_outflow(i,j) + &
                            (1.0 - cc) * gw_inflow(i,j)
          gw_store(i,j) = previous_gw_store(i,j) + gw_inflow(i,j) * dtcoup &
                          - gw_outflow(i,j) * dtcoup

          !         check if gw store goes below zero and correct accordingly

          if (gw_store(i,j) < 0.0) then
            if (previous_gw_store(i,j) > 0.0) then
              gw_outflow(i,j) = previous_gw_store(i,j)/dtcoup + &
                                gw_inflow(i,j) - 0.05
              if (gw_outflow(i,j) < 0.0)gw_outflow(i,j) = 0.0
              gw_store(i,j) = previous_gw_store(i,j) + &
                              gw_inflow(i,j) * dtcoup - gw_outflow(i,j) * dtcoup
            end if
          end if

          !          and thus surface water outflow for a internally drained cell is
          !          nothing but its gw outflow and this will be moved to nearest
          !         ocean cell or nearest river basin as baseflow. and where does
          !          this is taken account of - its taken account of in neighbours

          sw_outflow(i,j) = gw_outflow(i,j)

          fout_land(i,j) = sw_outflow(i,j)

        end if                                ! if dir is 0 ie internally drained cells


        if (dir == 9) then                ! internally drained river mouth

          !          now we deal with internally drained river mouths, these cells
          !          get water from neighbouring cells and there own surface runoff +
          !          deep soil percolation but everything ends up in the gw store

          gw_inflow(i,j) = rof(i,j) * flnd(i,j) * &
                           gcm_cell_area(i,j) * 1000.0

          neighbour_inflow(i,j) = 0.0
          do n = 1,7
            n_lat = neighbour_lat(n,i,j)
            n_lon = neighbour_lon(n,i,j)
            if (n_lat /= 0 .and. n_lon /= 0) then
              neighbour_inflow(i,j) = neighbour_inflow(i,j) + &
                                      previous_sw_outflow(n_lon,n_lat)
            end if
          end do

          !          add neighbour inflow to gw inflow as well and
          !          find the gw outflow and update the gw store

          gw_inflow(i,j) = gw_inflow(i,j) +  neighbour_inflow(i,j)

          cc = exp( - 1./100.)
          gw_outflow(i,j) = cc * previous_gw_outflow(i,j) + &
                            (1.0 - cc) * gw_inflow(i,j)
          gw_store(i,j) = previous_gw_store(i,j) + gw_inflow(i,j) * dtcoup &
                          - gw_outflow(i,j) * dtcoup


          sw_outflow(i,j) = gw_outflow(i,j)

          fout_land(i,j) = sw_outflow(i,j)


        end if                                ! if dir is 11 ie internally drained river mouths

      else if (landmask(i,j) > - 0.5) then        ! take care of freshwater flux into the oceans
        !                                           ! these are grid cells with less than 0.49 land
        !                                           ! fraction used by vivek to find river parameters.
        !
        !       these grid cells receive freshwaster from routed runoff at the continental
        !       edges, plus their own rof without any routing. e.g if one of the hawaiian
        !       ISLANDS COVERS 0.48 FRACTION OF A GRID CELL, IT'S RUNOFF CONTRIBUTES TO FRESHWATER
        !       to the ocean in the same grid cell.

        !       these cells may also receive routed runoff from from nearby
        !       internally drained cells and internally drained river mouths.

        !       note that when routed runoff (m3/s) is moved to an ocean cell
        !       it needs to be converted to kg/(m^2.s) by division with agcm grid cell
        !       area into which this routed runoff is being dumped.

        neighbour_inflow(i,j) = 0.0
        do n = 1,7
          n_lat = neighbour_lat(n,i,j)
          n_lon = neighbour_lon(n,i,j)
          if (n_lat /= 0 .and. n_lon /= 0) then
            neighbour_inflow(i,j) = neighbour_inflow(i,j) + &
                                    previous_sw_outflow(n_lon,n_lat)
          end if
        end do

        !         this takes care of everything that drains into the given ocean
        !         cell, now convert this into kg/m^2/s by dividing by the gcm cell
        !         area, and this is what the agcm grid cell finally needs.
        !         note that this water needs to be spread over the water area
        !         so we need to multiply with (1-flnd-flak)

        !         the logic is that we try to spread the routed water and any
        !         runoff from the same grid cell over the ocn fraction. in the
        !         event there is no ocean in this grid cell we spread the water
        !         over the flak fraction.

        focn = max(0.,min(1.0 - flnd(i,j) - flak(i,j),1.))

        if (focn < 1e-05) then ! no ocean in this grid cell
          !                              ! spread routed runoff over flak
          if (flak(i,j) > 1e-5) then
            fwater = flak(i,j)
          else
            write( * , * )'FOCN(',i,',',j,') = ',focn
            write( * , * )'FLAK(',i,',',j,') = ',flak(i,j)
            write( * , * )'FLND(',i,',',j,') = ',flnd(i,j)
            write( * , * )'WEIRD GRID CELL WITH LAND LIKELY LESS THAN'
            write( * , * )'0.49 FRACTION, AND VERY LITTLE FOCN AND'
            write( * , * )'FLAK.'
            write( * , * )'AN INDICATION THAT RIVER PARAMETERS FILE'
            write( * , * )'IS INCONSISTENT WITH FRACTIONAL LAND MASK'
            call                 xit('RIVER_ROUTING', - 4)
          end if
        else
          fwater = focn
        end if

        neighbour_inflow(i,j) =  neighbour_inflow(i,j)/ &
                                (gcm_cell_area(i,j) * 1000.0 * fwater)

        !        ALSO ADD THIS GRID CELL'S OWN RUNOFF WITHOUT ANY ROUTING
        fout(i,j) = neighbour_inflow(i,j) + rof(i,j) * &
                    flnd(i,j)/fwater

      end if                                ! this is if landmask = -1.0 or 0.0 loop

    end do                                ! this is the do i = 1,lonsl loop
  end do                                 ! this is the do j = 1,lat loop

  !     now we update all previous stores and flows

  do j = 1,lat
    do i = 1,lonsl
      if (landmask(i,j) < - 0.5) then               ! for land cells
        dir = nint(direction(i,j))

        if (dir >= 1 .and. dir <= 8) then        ! ordinary land grid cells
          previous_gw_outflow(i,j) = gw_outflow(i,j)
          previous_gw_store(i,j) = gw_store(i,j)
          previous_sw_store(i,j) = sw_store(i,j)
          previous_sw_outflow(i,j) = sw_outflow(i,j)
          previous_sw_inflow(i,j) = sw_inflow(i,j)
          previous_depth(i,j) = depth(i,j)
        end if                                ! ordinary land grid cells

        if (dir == 0) then                     ! if internally drained cells
          previous_gw_outflow(i,j) = gw_outflow(i,j)
          previous_gw_store(i,j) = gw_store(i,j)
          previous_sw_outflow(i,j) = sw_outflow(i,j)
        end if                                ! if dir is 0 ie internally drained cells

        if (dir == 9) then                    ! internally drained river mouth
          previous_gw_outflow(i,j)       = gw_outflow(i,j)
          previous_gw_store(i,j) = gw_store(i,j)
          previous_sw_outflow(i,j) = sw_outflow(i,j)
        end if                                ! if dir is 11 ie internally drained river mouths

      end if                                 ! if land
    end do                                ! this is the do i = 1,lonsl loop
  end do                                 ! this is the do j = 1,lat loop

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
