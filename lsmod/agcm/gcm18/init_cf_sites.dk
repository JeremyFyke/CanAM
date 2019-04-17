%DECK INIT_CF_SITES

      subroutine INIT_CF_SITES(mynode,cf_sites_flag)
c***********************************************************************
c Read list of sites needed for CMIP6 data request.
c
c Input
c   integer*4 mynode  ...mpi node (used to restrict I/O to node 0)
c
c Output

c Jason Cole 22 March 2019 - Initial version
c***********************************************************************
      use cf_sites_defs, only: num_sites,
     1                         cf_site_lon,
     2                         cf_site_lat,
     3                         cf_site_ind

      implicit none

      !--- Input
      integer*4, intent(in) :: mynode
      logical, intent(in) :: cf_sites_flag

      !--- Local
      integer :: iu, newunit, isite, idummy
      logical :: ok

c-----------------------------------------------------------------------
!--- If the sites are not being used for this run, just allocate the
!--- arrays with size 1
      if (.not. cf_sites_flag) then
        num_sites=1
        Allocate(cf_site_lon(num_sites))
        Allocate(cf_site_lat(num_sites))
        Allocate(cf_site_ind(num_sites))
      else
        !--- Read list of latitude and longitudes for sites from a file
        inquire(file='CF_SITES',exist=ok)
        if (ok) then
          iu=newunit(0)
          open(iu,file='CF_SITES',form='formatted')
          read(iu,*) num_sites
          !--- Allocate the number of sites that will be used.
          Allocate(cf_site_lon(num_sites))
          Allocate(cf_site_lat(num_sites))
          Allocate(cf_site_ind(num_sites))
          !--- Read the latitude/longitude information
          do isite = 1, num_sites
            read(iu,*) idummy, cf_site_lon(isite),cf_site_lat(isite)
          end do ! isite
          close(iu)

          if (mynode.eq.0) then
            write(6,*)' '
            write(6,*) 'Number of sites ',num_sites
            write(6,*)' '
            call flush(6)
          endif
        else
          write(6,*)'Namelist file CF_SITES is missing.'
          call xit("INIT_CF_SITES",-1)
        endif ! ok
      endif ! cf_sites_flag

      end subroutine INIT_CF_SITES
