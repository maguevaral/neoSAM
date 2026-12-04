      
      subroutine PREINP(swini,lpar,lmes,nx,ny,latn,lonn, &
                        ngrid,nxinp,nyinp,latinp,loninp,landinp,classname)      
                      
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
      real landinp(ngridm,nyinpm,nxinpm,0:nclasm)! landuse in the input grid [-]   
      character*5 classname(0:nclasm)            ! landuse class name (WATER, RURAL, URBAN)
   
! Local		
!------
      integer igrid  
      integer ix,iy,ic

      integer formatfile(ngridm)                 ! input file format
      character*256 inpdir(ngridm)               ! input directory name
                             
      real dlatinp(ngridm)                       ! Max resolution of Input grid [°]
      real dloninp(ngridm)                       ! Max resolution of Input grid [°]
      real dlat,dlon                             ! Min resolution of FVM grid [°]              
     
! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------

      if (swini.eq.1) then

       call rppreinp(lmes,lpar,ngrid,inpdir,formatfile) 

!      Give a name for the main FVM landuse classes
!      --------------------------------------------
       classname(0)='WATER'
       do ic=1,13
        classname(ic)='RURAL'
       end do
       do ic=14,nclasm
        classname(ic)='URBAN'
       end do

       
       do igrid=1,ngrid

!      Read input files
!      ----------------

        if (formatfile(igrid).eq.1) then                 !GLC2000
         call preinpGLC2000(swini,lpar,lmes,igrid,inpdir,latn,lonn,  &
  	                    nxinp,nyinp,latinp,loninp,landinp)
			    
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

      subroutine rppreinp (lmes,lpar,ngrid,inpdir,formatfile)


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

! Local
!------            
      integer igrid                              ! grid index
      integer nsub                               ! number of subcolumn
      character*256 sub(256)                          ! subcolumn
      character*256 line                         ! line read
      
! ----------------------------------------------------------------------
     
! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line
      
       if (index(line,'Host landuse files').ne.0) then
 
	read(lpar,'(A256)')
        igrid=0
 30	read(lpar,'(A256)') line

	call ckisub(line,sub,nsub)

	if (nsub.eq.2) then
	 igrid=igrid+1
	 inpdir(igrid)=sub(1)
	 read(sub(2),*) formatfile(igrid)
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
