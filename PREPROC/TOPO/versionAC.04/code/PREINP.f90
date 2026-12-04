      
      subroutine PREINP(swini,lpar,lmes,nx,ny,latn,lonn, &
                        ngrid,nxinp,nyinp,latinp,loninp,topoinp)      
                      
! -----------------------------------------------------------------------
!                    Prepare the input data
! -----------------------------------------------------------------------

      use constants
      use cdf

      implicit none
      
      include 'dim.h'
             
! Inputs
!-------
      integer swini                              ! initialisation switch
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number
      integer nx,ny                              ! number of grid points
      real latn(nym+1,nxm+1)                     ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                     ! longitude at the volume nodes [-180°,180°]

! Outputs
!--------    
      integer ngrid                              ! number of input grids
      integer nxinp(ngridm)
      integer nyinp(ngridm)                      ! Number of cells in y/x directions
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      real topoinp(ngridm,nyinpm,nxinpm)         ! topography in the input grid [m]   
   
! Local		
!------
      integer igrid  
      integer ix,iy
      real shlon,shlat                           ! Shift to fit topo grid

      integer formatfile(ngridm)                 ! input file format
      character*256 inpdir(ngridm)               ! input directory name
                             
      real dlatinp(ngridm)                       ! Max resolution of Input grid [°]
      real dloninp(ngridm)                       ! Max resolution of Input grid [°]
      real dlat,dlon                             ! Min resolution of FVM grid [°]              
     
! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------

      if (swini.eq.1) then

       call rppreinp (lmes,lpar,ngrid,inpdir,formatfile,shlon,shlat) 

       do igrid=1,ngrid

        !Read input files
        !----------------

        if (formatfile(igrid).eq.1) then                 !GTOPO30
          call preinpGTOPO30(swini,lpar,lmes,igrid,inpdir,  &
	                     latn,lonn,shlon,shlat,         &
  	                     nxinp,nyinp,latinp,loninp,topoinp)
			    
        end if
 
       end do ! igrid
	
     end if  ! swini    

! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then
      
      end if
	
! -----------------------------------------------------------------------
! Last step
! -----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if 
      
      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine rppreinp (lmes,lpar,ngrid,inpdir,formatfile,shlon,shlat)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!    Read the input parameters concerning the radiation calculation
! ----------------------------------------------------------------------

      implicit none
      
      include 'dim.h'
       
! Inputs
!-------  
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number 

! Outputs
!-------- 
      integer ngrid                              ! number of input grids
      integer formatfile(ngridm)                 ! input file format
      character*256 inpdir(ngridm)               ! input directory name
      real shlon,shlat		                 ! Shift to fit topo grid                          ! Shift to fit topo grid

! Local
!------            
      integer igrid                              ! grid index
      integer nsub                               ! number of subcolumn
      character*256 sub(256)                     ! subcolumn
      character*256 line                         ! line read
      
! ----------------------------------------------------------------------
     
      !Read the command file
      !---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line
      
       if (index(line,'Host topo files').ne.0) then
      
	read(lpar,'(A256)')
        igrid=0
 30	read(lpar,'(A256)') line
	call ckisub(line,sub,nsub)
	if (nsub.eq.4) then
	 igrid=igrid+1
	 inpdir(igrid)=sub(1)
	 read(sub(2),*) formatfile(igrid)
	 read(sub(3),*) shlon
	 read(sub(4),*) shlat
	 go to 30    
	end if 
	
	ngrid=igrid       
       
       end if       
              
      go to 10
 20   continue

      return
      end
       
! ===6================================================================72 
! ===6================================================================72
