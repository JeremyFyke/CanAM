!>\file
!>\brief Expands a zonal field so it is replicated for all longitudes
!!
!! @author Jason Cole

      subroutine expand_zonal_2D(data_out, ! OUTPUT
     &                           data_in, ! INPUT
     &                           nlat,
     &                           nlon,
     &                           nx_out,
     &                           nx_in)
        
        implicit none
  
! Output data
       REAL, INTENT(OUT) :: data_out(nx_out) !< Output with zonal value expanded to 2D array 
       
! Input data
       REAL, INTENT(IN) :: data_in(nx_in) !< Zonal input
       INTEGER, INTENT(IN) :: nlat          !< Number of points along the latitude dimension
       INTEGER, INTENT(IN) :: nlon          !< Number of points along the longitude dimension
       INTEGER, INTENT(IN) :: nx_out        !< Number of points in the output data
       INTEGER, INTENT(IN) :: nx_in         !< Number of points in the input data
       
! Local data

      INTEGER :: ilat
      INTEGER :: ilon
      INTEGER :: icount 
      
! Loop over the data and expand the zonal data so it fills the 2D data, replicating the
! zonal data for each longitude point.
! Not that it is assumed that the 2D array has longitude as the fastest varying dimension,
! then the latitude dimension.

       icount = 0
       DO ilat = 1, nlat
         DO ilon = 1, nlon
           icount = icount + 1
           data_out(icount) = data_in(ilat)
         END DO ! i
       END DO ! j
! There is an extra element in the output data, set it to the first element to avoid it
! having junk in it.
       icount = icount + 1
       data_out(icount) = data_in(1)

       RETURN
       
       END SUBROUTINE EXPAND_ZONAL_2D
!> \file
!> Expand a zonal field so it fills a 2D field in which the zonal data
!! is replicated for each point long the longitude dimension.
