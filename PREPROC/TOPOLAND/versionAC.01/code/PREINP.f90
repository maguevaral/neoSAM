      
      subroutine PREINP(swini,lpar,lmes,latc,lonc,nxinp,nyinp,latinp,loninp,topoinp)
                      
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
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center 
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center     
      

! Outputs
!--------    
      integer (kind=iintegers) nyinp,nxinp       ! Number of cells in y,x directions 
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      real (kind=ireals) topoinp(nyinpm,nxinpm)  ! topography in the input grid [m]
   
! Local
!------
      integer  ngrid                              ! number of input grids[1;ngrid]
      integer  igrid                              ! index for the number of input grids[1;ngrid]
      integer i,j
      
      integer formatfile(ngridm)                 ! input file format
      character*256 inpdir(ngridm)               ! input directory name

      real lats                                  ! Latitude Start of the domain
      real late                                  ! Latitude End of the domain
      real lons                                  ! Longitude Start of the domain
      real lone                                  ! Longitude End of the domain

      real latsouth                              ! Latitude Start of the domain
      real latnorth                              ! Latitude End of the domain
      real lonwest                               ! Longitude Start of the domain
      real loneast                               ! Longitude End of the domain
     
! ---------------------------------------------------------------------

! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------
	      
      if (swini.eq.1) then
	
        
      call rppreinp (lmes,lpar,ngrid,inpdir,formatfile) 
	
      do igrid=1,ngrid
	
       if (formatfile(igrid).eq.1) then                 !GTOPO30
	call preinpGTOPO30(lmes,swini,igrid,inpdir(igrid),  &
     		           latc,lonc,topoinp,latinp,loninp,nyinp,nxinp)
       end if


		 	 
       end do ! igrid
	
      end if      


! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then

       do igrid=1,ngrid
	
       if (formatfile(igrid).eq.1) then                !GTOPO30
	call preinpGTOPO30(lmes,swini,igrid,inpdir(igrid), &
     		           latc,lonc,topoinp,latinp,loninp,nyinp,nxinp)

        end if
	 	 
       end do
      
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
      character*256 sub(256)                     ! subcolumn
      character*256 line                         ! line read
      
! ----------------------------------------------------------------------
     
! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line


       if (index(line,'Host topo files').ne.0) then
	read(lpar,'(A256)')
        igrid=0
 30	read(lpar,'(A256)') line
	call ckisub(line,sub,nsub)
	if (nsub.eq.3) then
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
       
! ===6=================================================================72
! ===6=================================================================72   

 
