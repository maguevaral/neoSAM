
!====6=================================================================72

       integer nxm,nym,nzm            ! maximum number of grid points
!       parameter (nxm=96,nym=1,nzm=32)
!       parameter (nxm=51,nym=1,nzm=25)
!       parameter (nxm=1,nym=1,nzm=25)
!       parameter (nxm=2,nym=1,nzm=30)
        parameter (nxm=13,nym=15,nzm=30)
!       parameter (nxm=51,nym=1,nzm=30)
        
       integer nmax                   ! maximum number of grid points
!       parameter (nmax=96)
!       parameter (nmax=51)
!       parameter (nmax=25)
        parameter (nmax=30)

      integer nclasm                   ! maximum number of landuse classes
        parameter (nclasm=24)
       
      integer ndm
        parameter (ndm=2)              ! maximum number of street directions	

      integer nz_um
        parameter (nz_um=14)           ! maximum number of vertical levels
	                               ! inside the urban grid.
       				       
      integer ngm                      ! maximum number of ground levels
        parameter (ngm=11)
       				       
      integer nwm                      ! maximum number of wall levels
        parameter (nwm=11)
       				       
      integer nrm                      ! maximum number of roof levels
        parameter (nrm=11)
      
      integer nsm
       parameter (nsm=6)
		

!====6=================================================================72
