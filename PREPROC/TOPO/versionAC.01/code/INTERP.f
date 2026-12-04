! ===6================================================================72
! ===6================================================================72

      subroutine INTERP(lmes,swini,nxinp,nyinp,latinp,loninp,topoinp,
     &                  nx,ny,latn,lonn,topo)
         

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


      implicit none
      include 'dim.h'


! Inputs
!-------
      integer lmes                               ! message file unit number
      integer swini                              ! initialisation switch
      integer nx,ny                              ! number of grid points      
      real latn(nym+1,nxm+1)                      ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                      ! longitude at the volume nodes [-180°,180°]

      integer nxinp                              ! number of points in the input grids
      integer nyinp                              ! number of points in the input grids
      real latinp(nyinpm,nxinpm)                 ! latitude in the input grid in [°]
      real loninp(nyinpm,nxinpm)                 ! longitude in the input grid in [°] 
      real topoinp(nyinpm,nxinpm)                ! topography in the input grid 

      
!Outputs
!--------
      real topo(0:nym+1,0:nxm+1)                  ! topography at the volume center [m]


! Local
!------
      integer ntopo(0:nym+1,0:nxm+1)
      integer ix,iy                              ! indexes of the original grid
      integer i,j
      integer ixinp,iyinp                        ! indexes for the input grid
      real xint,yint                             ! 


!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
! Initialisation
!-----------------------------------------------------------------------

      if (swini.eq.1) then

       do ix=0,nx+1
       do iy=0,ny+1
        topo(iy,ix)=0.
	ntopo(iy,ix)=0
        do iclas=1,nclas
	 landuse(iclas,iy,ix)=0.
	end do
       end do ! iy
       end do ! ix

       do ixinp=1,nxinp
       do iyinp=1,nyinp

        xint=loninp(iyinp,ixinp)
        yint=latinp(iyinp,ixinp)
 
        call locate(lmes,xint,yint,nx,ny,latn,lonn,ix,iy)

        if (ix.ne.-999.and.iy.ne.-999) then
         if (topoinp(iy,ix).ne.-9999.) then
          topo(iy,ix)=topo(iy,ix)+topoinp(iyinp,ixinp)
	  nland(iy,ix)=nland(iy,ix)+1
	 end if
	ntopo(iy,ix)=ntopo(iy,ix)+1
	end if
	
       end do  ! iyinp
       end do  ! ixinp

       do ix=1,nx+1
       do iy=1,ny+1
        topo(iy,ix)=topo(iy,ix)/ntopo(iy,ix)
	if (nland(iy,ix).ge.ntopo(iy,ix)/2.) then
         landuse(6,iy,ix)=1.
	else
	 landuse(0,iy,ix)=1.	
	end if

       end do ! iy
       end do ! ix
       
      end if !swini


!-----------------------------------------------------------------------
! Each time steps
!-----------------------------------------------------------------------

      if (swini.eq.0) then

      end if ! swini
      

!-----------------------------------------------------------------------
! Last step
!-----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine locate(lmes,xint,yint,nx,ny,latn,lonn,ixloc,iyloc)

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
      real yint                                   ! latitude at the volume center 
      real xint                                   ! longitude at the volume center
      integer nx,ny                               ! number of grid points      
      real latn(nym+1,nxm+1)                      ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                      ! longitude at the volume nodes [-180°,180°]

! Outputs
!--------
      integer ixloc, iyloc                        ! index the cell containing the volume center
      integer cell(4,2)                           ! indexes for the coordinates at the 4 enclosing corners
      integer nzloc                               ! number of vertical points on the chosen grid

! Local
!------
      integer ix,iy
      real dist1,dist2,dist3,dist4
      real lonmax,lonmin
      real x1,y1                                  ! coordinates for the first point of the segment
      real x2,y2                                  ! coordinates for the second point of the segment

!-------------------------------------------------------------------

! The aim of this subroutine is to find the four points of the input grid enclosing each original point with a
! minimal surface and to find the related grid.
!
!              ° ***************** °            °: input grid points
!             *     | dist(3,i)   *             #: original grid point
!     dist(4,*i)   |             *              ------: distances between the original point and a segment
!           *---- # ------------*               
!          *     |    dist(2,i)*
!         *     |dist(1,i)    *
!        ° ***************** °	
!
!----------------------------------------------------------------------------------------------------------

      ixloc=-999
      iyloc=-999
      
      lonmax=maxval(lonn)
      latmax=maxval(latn)
      
      if (xint.ge.lonmin.and.xint.le.lonmax
     &    .and.yint.ge.latmin.and.yint.le.latmax) then
       

       do ix=1,nx
       do iy=1,ny

WARNING verifier lorsque les longitudes franchissent -180 ou 180      
        x1=lonn(iy,ix)
        y1=latn(iy,ix)
        x2=lonn(iy,ix+1)
        y2=latn(iy,ix+1)

        call distface(1,x1,y1,x2,y2,xint,yint,dist1)      

WARNING verifier lorsque les longitudes franchissent -180 ou 180      
        x1=lonc(iy,ix+1)
        y1=latc(iy,ix+1)
        x2=lonc(iy+1,ix+1)
        y2=latc(iy+1,ix+1)

        call distface(1,x1,y1,x2,y2,xint,yint,dist2)      

WARNING verifier lorsque les longitudes franchissent -180 ou 180      
        x1=lonc(iy+1,ix)
        y1=latc(iy+1,ix)
        x2=lonc(iy+1,ix+1)
        y2=latc(iy+1,ix+1)

        call distface(1,x1,y1,x2,y2,xint,yint,dist3)      

WARNING verifier lorsque les longitudes franchissent -180 ou 180      
        x1=lonc(iy,ix)
        y1=latc(iy,ix)
        x2=lonc(iy+1,ix)
        y2=latc(iy+1,ix)

        call distface(1,x1,y1,x2,y2,xint,yint,dist4)      

        if (dist1*dist3.le.0.and.dist2*dist4.le.0) then
         ixloc=ix
	 iyloc=iy
        end if

       end do
       end do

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
