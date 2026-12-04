
      subroutine INTERP(swini,lpar,lmes,ngrid,nx,ny,nz,latn,lonn,  &
                        latinp,loninp,nxinp,nyinp,topoinp, &
			topo)
			
! -----------------------------------------------------------------------
!                    Prepare the input data
! -----------------------------------------------------------------------			

      use constants

      implicit none
      
      include 'dim.h'
      
      
! Inputs
!-------

      integer swini                              ! initialisation switch
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number
      integer ngrid                              ! number of input grid
      
      integer nx,ny,nz                           ! number of grid points (FVM)           
      real latn(nym+1,nxm+1)                      ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                      ! longitude at the volume nodes [-180°,180°]

   
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      real (kind=ireals) topoinp(ngridm,nyinpm,nxinpm)   ! topography in the input grid [m]
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      
      
! Outputs
!-------- 


       real topo(1:nym,1:nxm)                ! topography at the volume center [m]
!      real topo(0:nym+1,0:nxm+1)           ! topography at the volume center [m]
      

! Local		
!------

      integer iy,ix				 ! loop index on mesh grid
      integer igrid                              ! grid index      
      integer iyinp,ixinp		         ! loop index on input grid
      
      real cumul				 ! Cumulates the value of topo found for each cell
      real sum
      integer npt
      integer counter				 ! Counts the number of input dots found for each cell
      integer count_min				 ! Check the min number of input used in one cell

      real dlat,dlon                              ! resolution of the FVM grid [°]
      real dlatinp,dloninp                        ! resolution of the input grid [°]
      real yint                                   ! point coordinate
      real xint                                   ! point coordinate
      real x(2,2)                                 ! coordinates at the cell nodes (longitude [-180°,180°])
      real y(2,2)                                 ! coordinates at the cell nodes (latitude [-90°,90°])

! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------
	      
     if (swini.eq.1) then

      count_min=999
      
      do ix=1,nx
      do iy=1,ny
	
        x(1,1)=lonn(iy,ix)     ; y(1,1)=latn(1,1)
	x(1,2)=lonn(iy,ix+1)   ; y(1,2)=latn(iy,ix+1)
	x(2,2)=lonn(iy+1,ix+1) ; y(2,2)=latn(iy+1,ix+1)
	x(2,1)=lonn(iy+1,ix)   ; y(2,1)=latn(iy+1,ix)
	
        do igrid=1,ngrid

         cumul(igrid)=0.
         counter(igrid)=0.      
	
	
         do ixinp=1,nxinp(igrid)
	 do iyinp=1,nyinp(igrid)
	
          xint=loninp(igrid,iyinp,ixinp)
	  yint=latinp(igrid,iyinp,ixinp)    

          call locate(lmes,xint,yint,nx,ny,x,y,swloc)
	 
	  if (swloc.eq.1) then
	   cumul(igrid)=cumul(igrid)+topoinp(igrid,iyinp,ixinp)
	   counter(igrid)=counter(igrid)+1.
	  end if
	 
         end do ! iyinp
	 end do ! ixinp
	
	end do ! igrid  


        topo(iy,x)=-999.

        do igrid=1,ngrid
         sum=sum+cumul(igrid)
	 npt=npt+counter(igrid)
	end do
        if (npt.gt.0) topo(iy,ix)=sum/npt

 	write(*,*) 'topo',topo(iy,ix)

      end do ! iy
      end do ! ix
      
      count_min=min(count_min,counter)

	
     end if ! swini=1     

! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then

       do igrid=1,ngrid
      



       end do ! igrid
      
      end if  ! swini=0   
      
! -----------------------------------------------------------------------
! Last step
! -----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if       

      return
      end      

! ===6================================================================72
! ===6================================================================72

      subroutine locate(lmes,xint,yint,nx,ny,x,y,swloc)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


      implicit none
      include 'dim.h'
      
! Inputs
!-------
      integer lmes                                ! message file unit number
      real yint                                   ! point coordinate
      real xint                                   ! point coordinate
      real x(2,2)                                 ! coordinates at the cell nodes (longitude [-180°,180°])
      real y(2,2)                                 ! coordinates at the cell nodes (latitude [-90°,90°])

! Outputs
!--------
      integer swloc                               ! location swich (=0 xint, yint is not inside the cell)

! Local
!------
      real dist1,dist2,dist3,dist4

!-------------------------------------------------------------------

! The aim of this subroutine is to find the four points of the input grid enclosing each original point with a
! minimal surface and to find the related grid.
!
!             x(2,1)              x(2,2)
!             y(2,1)              y(2,2)
!              ° ***************** °            °: input grid points
!             *     | dist3       *             #: original grid point
!      dist4,*     |             *              ------: distances between the original point and a segment
!           *---- # ------------*               
!          *     |    dist2    *
!         *     |dist1        *
!        ° ***************** °	
!      x(1,1)               x(1,2)
!      y(1,1)               y(1,2)
!----------------------------------------------------------------------------------------------------------

      swloc=0

      call distface(1,x(1,1),y(1,1),x(1,2),y(1,2),xint,yint,dist1)      

      call distface(1,x(1,2),y(1,2),x(2,2),y(2,2),xint,yint,dist2)      

      call distface(1,x(2,1),y(2,1),x(2,2),y(2,2),xint,yint,dist3)      

      call distface(1,x(1,1),y(1,1),x(2,1),y(2,1),xint,yint,dist4)      

      if (dist1*dist3.le.0.and.dist2*dist4.le.0) then
        swloc=1
      end if

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine distface(swlon,x1,y1,x2,y2,xint,yint,dist)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      implicit none
      
! Inputs
!-------
      integer swlon                             ! swlon=1 when x1, x2 are longitudes from [-180°,180°]
      real x1,y1                                ! coordinates for the first point of the segment
      real x2,y2                                ! coordinates for the second point of the segment
      real xint,yint                            ! coordinates of the interpolated point

! Outputs
!--------
      real dist                                 ! distance between the interpolated point and the element faces

! Local
!------
      real a,b,c                                ! coefficients fot the calculation of a distance between a point and a line

!-----------------------------------------------------------------------
!
! Calculation of the distance between the first segment and the original point
!
!                *****************             
!             *                   *             #: original grid point
!            *                   *              ------: distance between the original point and the segment
!           *     #             *                 
!          *     |             *    	       °: input grid points      
!         *     |dist         *   
!        ° ***************** °	
!    (x1,y1)              (x2,y2)
! 
!-----------------------------------------------------------------------

      if (swlon.eq.1.and.abs(x1-x2).gt.180.) then
       if (x2.eq.min(x1,x2)) x2=x2+360.
       if (x1.eq.min(x1,x2)) x1=x1+360.
      end if
       
      if (x1.eq.x2) then
         a=1
         b=0
         c=-x1
      else  
         a=-(y1-y2)/(x1-x2)
         b=1.0
         c=(y1-y2)/(x1-x2)*x1-y1
      end if

      dist=(a*xint+b*yint+c)/sqrt(a**2+b**2)

      if (swlon.eq.1.and.abs(x1-x2).gt.180.) then
       if (x2.eq.min(x1,x2)) x2=x2-360.
       if (x1.eq.min(x1,x2)) x1=x1-360.
      end if

      return
      end
      
! ===6================================================================72
! ===6================================================================72
