
!====6=================================================================72

       integer nxm,nym,nzm            ! maximum number of grid points
                                      ! Compile-time upper bounds on the
                                      ! grid size. The ACTUAL grid of a
                                      ! run is read at run time from the
                                      ! .par file and may be any size up
                                      ! to these limits, so a single
                                      ! binary serves every case as long
                                      ! as the case fits inside them.
                                      ! Unified to 40x40x30 so that both
                                      ! test cases fit: Paris (30x30x30)
                                      ! and Bogota (40x40x30).

        parameter (nxm=40,nym=40,nzm=30)
        
       integer nmax                   ! maximum number of grid points

	parameter (nmax=40)

!
      integer ncm                        ! maximum number of tracers
      parameter (ncm=6)                

      integer nclasm                   ! maximum number of landuse classes
        parameter (nclasm=24)
       
      integer ndm
        parameter (ndm=2)              ! maximum number of street directions	

      integer nz_um
        parameter (nz_um=40)           ! maximum number of vertical levels
	                               ! inside the urban grid.
       				       
      integer ngm                      ! maximum number of ground levels
        parameter (ngm=11)
       				       
      integer nwm                      ! maximum number of wall levels
        parameter (nwm=11)
       				       
      integer nrm                      ! maximum number of roof levels
        parameter (nrm=11)
      
      integer nsm
       parameter (nsm=12)
		

!====6=================================================================72
