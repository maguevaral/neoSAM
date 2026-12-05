
!====6=================================================================72

       integer nxm,nym,nzm            ! maximum number of grid points

        parameter (nxm=30,nym=30,nzm=30)
        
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
