! ===6================================================================72
! ===6================================================================72

      subroutine INTERP(lmes,swini,nx,ny,nz,latc,lonc,altc,
     &                  ngrid,nxinp,nyinp,nzinp,
     &                  latinp,loninp,altinp,topoinp,
     &                  v1inp,v2inp,ptinp,huminp,prinp,rsinp,
     &                  p0,rair,cp,grav,
     &                  rs,rho,v1,v2,v3,pt,hum,pr,tp)
         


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
      integer nx,ny,nz                           ! number of grid points      
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center [-180°,180°]
      real altc(0:nzm+1,0:nym+1,0:nxm+1)         ! altitude at the volume center (but altc(0,iy,ix)=ground)

      integer ngrid                              ! number of input grids
      integer nxinp(ngridm)                      ! number of points in the input grids
      integer nyinp(ngridm)                      ! number of points in the input grids
      integer nzinp(ngridm)                      ! number of points in the input grids

      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°] 
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)   ! altitude in the input grid
      real topoinp(ngridm,nyinpm,nxinpm)         ! topography in the input grid 

      real v1inp(ngridm,nzinpm,nyinpm,nxinpm)    ! wind velocity in the input grid in [m.s¯¹]
      real v2inp(ngridm,nzinpm,nyinpm,nxinpm)    ! wind velocity in the input grid in [m.s¯¹] 
      real ptinp(ngridm,nzinpm,nyinpm,nxinpm)    ! potential temperature in the input grid in [K]  
      real huminp(ngridm,nzinpm,nyinpm,nxinpm)   ! absolute air humidity in the input grid in [kg vapor.k]
      real prinp(ngridm,nzinpm,nyinpm,nxinpm)    ! pressure in the input grid [Pa]
      real rsinp(ngridm,nyinpm,nxinpm)           ! solar radiation in the input grid [W.m¯²]

      real p0                               
      real rair                                  ! ideal gas constant for dry air in [J.kg¯¹.K¯¹]
      real cp                                    ! heat capacity at constant pressure for dry air in [J.kg¯¹.K¯¹] 
      real grav                                  ! averaged gravity acceleration [m.s¯2]
      
!Outputs
!--------
      real rho(0:nzm+1,0:nym+1,0:nxm+1)          ! air density in [kg.m¯³]
      real v1(0:nzm+1,0:nym+1,0:nxm+1)           ! wind velocity in [m.s¯¹]
      real v2(0:nzm+1,0:nym+1,0:nxm+1)           ! wind velocity in [m.s¯¹]
      real v3(0:nzm+1,0:nym+1,0:nxm+1)           ! wind velocity in [Pa.s¯¹]
      real pt(0:nzm+1,0:nym+1,0:nxm+1)           ! potential temperature in [K]
      real hum(0:nzm+1,0:nym+1,0:nxm+1)          ! absolute air humidity in [kg vapor.kg¯¹ dry air]  
      real pr(0:nzm+1,0:nym+1,0:nxm+1)           ! pressure [Pa] 
      real tp(0:nzm+1,0:nym+1,0:nxm+1)           ! temperature [K]
      real rs(0:nym+1,0:nxm+1)                   ! solar radiation [W.m¯²]


! Local
!------
      integer ix,iy,iz                           ! indexes to read the original grid
      integer i,j
      integer izinp                              ! index for the input levels
      integer icorn,icoord                       ! indexes for the corners and coordinates of the cell              
      real xint,yint,zint                        ! point of the original grid
      integer cell(4,2,0:nym+1,0:nxm+1)          ! indexes for the coordinates at the 4 enclosing corners
      integer cell0D(4,2)                        ! indexes for the coordinates at the 4 enclosing corners
      real alt1D(0:nzm+1)                        ! fvm altitude 
      real pt1D(0:nzm+1)                         ! potential temperature in [K]
      real rho1D(0:nzm+1)                        ! air density in [kg.m¯³]
      real tp1D(0:nzm+1)                         ! temperature [K]
      real v11D(0:nzm+1)                         ! wind velocity in [m.s¯¹]
      real v21D(0:nzm+1)                         ! wind velocity in [m.s¯¹]
      real v31D(0:nzm+1)                         ! wind velocity in [m.s¯¹]
      real pr1D(0:nzm+1)                         ! pressure [Pa] 
      real hum1D(0:nzm+1)                        ! absolute air humidity in [kg vapor.kg¯¹ dry air] 

      real rs0D                                  ! solar radiation [W.m¯²]

      integer nzloc                              ! number of levels on the chosen grid for interpolation
      save nzloc
      integer igloc                              ! index for the grid used for the spatial interpolation
      save igloc

      real latmax,latmin
      real lonmax,lonmin
      integer ixinp,iyinp,igrid

!--------------------------------------------------------------------------

! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------

      if (swini.eq.1) then

       do ix=0,nxm+1
       do iy=0,nym+1
   
        do iz=0,nzm+1
         v1(iz,iy,ix)=-999.
         v2(iz,iy,ix)=-999.
         v3(iz,iy,ix)=-999.
         pt(iz,iy,ix)=-999.
         tp(iz,iy,ix)=-999.
         hum(iz,iy,ix)=-999.
         rho(iz,iy,ix)=-999.
         pr(iz,iy,ix)=-999.
        end do
  
        rs(iy,ix)=-999. 
  
       end do ! iy
       end do ! ix

      latmax=-99999.
      latmin=99999.
      lonmax=-99999.
      lonmin=99999.
      
      do igrid=1,ngrid
      do ixinp=1,nxinp(igrid)
      do iyinp=1,nyinp(igrid)
       latmax=max(latmax,latinp(igrid,iyinp,ixinp))
       latmin=min(latmin,latinp(igrid,iyinp,ixinp))
       lonmax=max(lonmax,loninp(igrid,iyinp,ixinp))
       lonmin=min(lonmin,loninp(igrid,iyinp,ixinp))
      end do
      end do
      end do

       do ix=0,nx+1
       do iy=0,ny+1

        if (lonc(iy,ix).gt.lonmax
     &  .or.lonc(iy,ix).lt.lonmin) then
         write(lmes,*)  'Longitude min-max :',lonmin,lonmax
         write(lmes,*)  'Latitude min-max :',latmin,latmax
         write(lmes,*) 'Point outside the grid:',ix,iy
         write(lmes,*)  'Longitude ouside:',lonc(iy,ix)
	end if
        if (latc(iy,ix).gt.latmax
     &  .or.latc(iy,ix).lt.latmin) then
         write(lmes,*)  'Longitude min-max :',lonmin,lonmax
         write(lmes,*)  'Latitude min-max :',latmin,latmax
         write(lmes,*) 'Point outside the grid:',ix,iy
         write(lmes,*)  'Latitude ouside:',latc(iy,ix)
	end if

        xint=lonc(iy,ix)
        yint=latc(iy,ix)

        call sorthor(lmes,xint,yint,ngrid,
     &               nxinp,nyinp,nzinp,latinp,loninp,
     &               igloc,cell0D,nzloc)
     
	
	do i=1,4
	do j=1,2
	 cell(i,j,iy,ix)=cell0D(i,j)
	end do
	end do

        do iz=0,nz+1
         alt1D(iz)=altc(iz,iy,ix)
        end do

	
        call interpol(lmes,swini,xint,yint,nz,latinp,loninp,
     &                topoinp,altinp,cell0D,igloc,p0,rair,cp,grav,
     &                nzloc,v1inp,v2inp,ptinp,huminp,
     &                prinp,rsinp,alt1D,
     &                pt1D,v11D,v21D,v31D,hum1D,pr1D,tp1D,
     &                rho1D,rs0D)

	
        rs(iy,ix)=rs0D
	
        do iz=0,nz+1
         v1(iz,iy,ix)=v11D(iz)
         v2(iz,iy,ix)=v21D(iz)
         v3(iz,iy,ix)=v31D(iz)
         pt(iz,iy,ix)=pt1D(iz)
         tp(iz,iy,ix)=tp1D(iz)
         hum(iz,iy,ix)=hum1D(iz)
         rho(iz,iy,ix)=rho1D(iz)
         pr(iz,iy,ix)=pr1D(iz)     
        end do
       

       end do ! iy
       end do ! ix


      end if !swini


! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then

       do ix=0,nx+1
       do iy=0,ny+1

        xint=lonc(iy,ix)
        yint=latc(iy,ix)

	do i=1,4
	do j=1,2
	 cell0D(i,j)=cell(i,j,iy,ix)
	end do
	end do

        do iz=0,nz+1
         alt1D(iz)=altc(iz,iy,ix)     
        end do

        call interpol(lmes,swini,xint,yint,nz,latinp,loninp,
     &                topoinp,altinp,cell0D,igloc,p0,rair,cp,grav,
     &                nzloc,v1inp,v2inp,ptinp,huminp,
     &                prinp,rsinp,alt1D,
     &                pt1D,v11D,v21D,v31D,hum1D,pr1D,tp1D,
     &                rho1D,rs0D)
     
    
        rs(iy,ix)=rs0D
     
        do iz=0,nz+1
         v1(iz,iy,ix)=v11D(iz)
         v2(iz,iy,ix)=v21D(iz)
         v3(iz,iy,ix)=v31D(iz)
         pt(iz,iy,ix)=pt1D(iz)
         tp(iz,iy,ix)=tp1D(iz)
         hum(iz,iy,ix)=hum1D(iz)
         rho(iz,iy,ix)=rho1D(iz)
         pr(iz,iy,ix)=pr1D(iz)
        end do ! iz


       end do ! iy
       end do ! ix

      end if ! swini
      

! -----------------------------------------------------------------------
! Last step
! -----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine sorthor(lmes,xint,yint,ngrid,
     &                   nxinp,nyinp,nzinp,latinp,loninp,
     &                   igloc,cell,nzloc)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


      implicit none
      include 'dim.h'
      
! Inputs
!-------
      integer lmes                              ! message file unit number
      real yint                                 ! latitude at the volume center 
      real xint                                 ! longitude at the volume center
      integer ngrid                             ! number of input grids
      integer nxinp(ngridm)                     ! number of points in the input grids
      integer nyinp(ngridm)                     ! number of points in the input grids
      integer nzinp(ngridm)                     ! number of points in the input grids
      real latinp(ngridm,nyinpm,nxinpm)         ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)         ! longitude in the input grid in [°] 

! Outputs
!--------
      integer igloc                             ! index for the grid used for the spatial interpolation
      integer cell(4,2)                         ! indexes for the coordinates at the 4 enclosing corners
      integer nzloc                             ! number of vertical points on the chosen grid

! Local
!------
      logical inside                            ! logical condition to check if the element of the input grid enclose the original point
      real mindistance(ngridm)                  ! minimal " distance" between the original point and the points of the input grid
      real mincell                              ! minimal cell of all input grids
      integer corn(4,2,ngridm)                  ! corners of the cell
      integer igrid                             ! index for the input grid
      integer icoord,icorn                      ! indexes for the corners and coordinates of the cell 
      integer iy_l,ix_l                         ! indexes for the input grid
      real weight(4)                            ! weights for each point used for interpolation     
      real x1,y1                                ! coordinates for the first point of the segment
      real x2,y2                                ! coordinates for the second point of the segment
      real dist(4,ngrid)                        ! distance between a point and a segment
      real distance(ngrid)                      ! sum of the distances between a point and the 4 enclosing segments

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

      inside=.false.

      do igrid=1,ngrid

       mindistance(igrid)=1.e32

       do iy_l=1,nyinp(igrid)-1
       do ix_l=1,nxinp(igrid)-1


! Calculation of the distance between the first segment and the original point
!
!                *****************             
!             *                   *             #: original grid point
!            *                   *              ------: distance between the original point and the segment
!           *     #             *                 
!          *     |             *    	       °: input grid points given by their lon/lat (x1,y1),(x2,y2)      
!         *     |dist(1,i)    *   
!        ° ***************** °	
!    (x1,y1)              (x2,y2) 
!	

        x1=loninp(igrid,iy_l,ix_l)
        x2=loninp(igrid,iy_l,ix_l+1)
        y1=latinp(igrid,iy_l,ix_l)
        y2=latinp(igrid,iy_l,ix_l+1)
       
	call distface(1,x1,y1,x2,y2,xint,yint,dist(1,igrid))

! Calculation of the distance between the second segment and the original point
!
!                ***************** ° (x2,y2)           
!             *                   *             #: original grid point
!            *                   *              ------: distance between the original point and the segment
!           *     # ------------*               
!          *          dist(2,i)*               °: input grid points given by their lon/lat (x1,y1),(x2,y2)
!         *                   *
!          ***************** ° (x1,y1)	
!

        x1=loninp(igrid,iy_l,ix_l+1)
        x2=loninp(igrid,iy_l+1,ix_l+1)
        y1=latinp(igrid,iy_l,ix_l+1)
        y2=latinp(igrid,iy_l+1,ix_l+1)

	call distface(1,x1,y1,x2,y2,xint,yint,dist(2,igrid))

! Calculation of the distance between the third segment and the original point
!
!           (x1,y1)              (x2,y2)
!              ° ***************** °            
!             *     | dist(3,i)   *             #: original grid point
!            *     |             *              ------: distance between the original point and the segment
!           *     #             *               
!          *                   *               °: input grid points given by their lon/lat (x1,y1),(x2,y2)
!         *                   *
!          *****************  	
!

        x1=loninp(igrid,iy_l+1,ix_l)
        x2=loninp(igrid,iy_l+1,ix_l+1)
        y1=latinp(igrid,iy_l+1,ix_l)
        y2=latinp(igrid,iy_l+1,ix_l+1)
  
	call distface(1,x1,y1,x2,y2,xint,yint,dist(3,igrid))

! Calculation of the distance between the fourth segment and the original point
!
!      (x2,y2) ° *****************              
!             *                   *             #: original grid point
!            * dist(4,i)         *              ------: distance between the original point and the segment
!           *---- #             *               
!          *                   *                °: input grid points given by their lon/lat (x1,y1),(x2,y2)
!         *                   *
!(x1,y1) ° *****************  
!

        x1=loninp(igrid,iy_l,ix_l)
        x2=loninp(igrid,iy_l+1,ix_l)
        y1=latinp(igrid,iy_l,ix_l)
        y2=latinp(igrid,iy_l+1,ix_l)
  
	call distface(1,x1,y1,x2,y2,xint,yint,dist(4,igrid))


! Test if the original point is enclosed by the four input points under consideration
! and calculation of the sum of the distances between the segments and the original point


        if((dist(1,igrid)*dist(3,igrid).le.0).and.
     &     (dist(2,igrid)*dist(4,igrid).le.0)) then
                 inside=.true.

         distance(igrid)=abs(dist(1,igrid))+abs(dist(2,igrid))
     &                 +abs(dist(3,igrid))+abs(dist(4,igrid))



! Find the minimal element enclosing the point for each grid and define the corners of this element


         if (distance(igrid).lt.mindistance(igrid)) then

          mindistance(igrid)=distance(igrid)

          corn(1,1,igrid)=ix_l
          corn(1,2,igrid)=iy_l

          corn(2,1,igrid)=ix_l+1
          corn(2,2,igrid)=iy_l

          corn(3,1,igrid)=ix_l+1
          corn(3,2,igrid)=iy_l+1

          corn(4,1,igrid)=ix_l
          corn(4,2,igrid)=iy_l+1

! Test if the original point is on an input point

          if (dist(1,igrid).eq.0.and.dist(2,igrid).eq.0) then
           corn(2,1,igrid)=ix_l+1
           corn(2,2,igrid)=iy_l      
           corn(1,1,igrid)=corn(2,1,igrid)
           corn(1,2,igrid)=corn(2,2,igrid)
           corn(3,1,igrid)=corn(2,1,igrid)
           corn(3,2,igrid)=corn(2,2,igrid)
           corn(4,1,igrid)=corn(2,1,igrid)
           corn(4,2,igrid)=corn(2,2,igrid)      
          end if

          if (dist(2,igrid).eq.0.and.dist(3,igrid).eq.0) then
           corn(3,1,igrid)=ix_l+1
           corn(3,2,igrid)=iy_l+1
           corn(1,1,igrid)=corn(3,1,igrid)
           corn(1,2,igrid)=corn(3,2,igrid)
           corn(2,1,igrid)=corn(3,1,igrid)
           corn(2,2,igrid)=corn(3,2,igrid)
           corn(4,1,igrid)=corn(3,1,igrid)
           corn(4,2,igrid)=corn(3,2,igrid)
          end if

          if (dist(3,igrid).eq.0.and.dist(4,igrid).eq.0) then
           corn(4,1,igrid)=ix_l
           corn(4,2,igrid)=iy_l+1
           corn(1,1,igrid)=corn(4,1,igrid)
           corn(1,2,igrid)=corn(4,2,igrid)
           corn(2,1,igrid)=corn(4,1,igrid)
           corn(2,2,igrid)=corn(4,2,igrid)
           corn(3,1,igrid)=corn(4,1,igrid)
           corn(3,2,igrid)=corn(4,2,igrid)
          end if

          if (dist(4,igrid).eq.0.and.dist(1,igrid).eq.0) then
           corn(1,1,igrid)=ix_l
           corn(1,2,igrid)=iy_l
           corn(2,1,igrid)=corn(1,1,igrid)
           corn(2,2,igrid)=corn(1,2,igrid)
           corn(3,1,igrid)=corn(1,1,igrid)
           corn(3,2,igrid)=corn(1,2,igrid)
           corn(4,1,igrid)=corn(1,1,igrid)
           corn(4,2,igrid)=corn(1,2,igrid)
          end if


         end if
        end if

       enddo !ix
       enddo !iy

      end do ! igrid


      if (inside.eq..false.) then
       write(lmes,'(A)') 'The local grid is not fully included into'
       write(lmes,'(A)') 'the input grids'
         write(lmes,*)  'Longitude :',xint
         write(lmes,*)  'Latitude :',yint
       stop
      end if
      
! Find the minimal element of all input grids and the related grid for each point of the original grid


      mincell=minval(mindistance)

      do igrid=1,ngrid
       if (mindistance(igrid).eq.mincell) then
        igloc=igrid
       end if
      end do ! igrid
      nzloc=nzinp(igloc) ! number of vertical levels of the chosen grid

      do icorn=1,4
      do icoord=1,2
       cell(icorn,icoord)=corn(icorn,icoord,igloc) 
      end do ! icorn
      end do ! icoor
      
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
      integer swlon                             ! swlon=1 when x1, x2 are longitudes frome [-180°,180°]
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

      subroutine  interpol(lmes,swini,xint,yint,nz,latinp,loninp,
     &                     topoinp,altinp,cell,igloc,p0,rair,cp,grav,
     &                     nzloc,v1inp,v2inp,ptinp,huminp,
     &                     prinp,rsinp,alt,
     &                     pt,v1,v2,v3,hum,pr,tp,
     &                     rho,rs)
                 



!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


      implicit none
      include 'dim.h'


! Inputs
!-------
      integer lmes                                 ! message file unit number
      integer swini                                ! switch
      real xint,yint                               ! point of the original grid
      integer nz                                   ! number of grid points
      real latinp(ngridm,nyinpm,nxinpm)            ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)            ! longitude in the input grid in [°] 
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)     ! altitude in the input grid
      real topoinp(ngridm,nyinpm,nxinpm)           ! topography in the input grid
      integer cell(4,2)                            ! minimal distance cell for each grid point
      integer igloc                                ! index for the chosen grid
      integer nzloc                                ! number of input vertical points           
      real v1inp(ngridm,nzinpm,nyinpm,nxinpm)      ! wind velocity in the input grid in [m.s¯¹]
      real v2inp(ngridm,nzinpm,nyinpm,nxinpm)      ! wind velocity in the input grid in [m.s¯¹] 
      real ptinp(ngridm,nzinpm,nyinpm,nxinpm)      ! potential temperature in the input grid in [K]  
      real huminp(ngridm,nzinpm,nyinpm,nxinpm)     ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real prinp(ngridm,nzinpm,nyinpm,nxinpm)      ! pressure in the input grid in [Pa]
      real rsinp(ngridm,nyinpm,nxinpm)             ! solar radiation in the input grid [W.m¯²]
      real alt(0:nzm+1)                            ! altitude of the fvm levels                             
      real p0                                      ! reference pressure at the sea level (1000mbar)
      real rair                                    ! ideal gas constant for dry air in [J.kg¯¹.K¯¹]
      real cp                                      ! heat capacity at constant pressure for dry air in [J.kg¯¹.K¯¹] 
      real grav                                    ! averaged gravity acceleration [m.s¯2]

 
! Outputs
!--------
      real pt(0:nzm+1)                             ! potential temperature in [K]
      real rho(0:nzm+1)                            ! air density in [kg.m¯³]
      real tp(0:nzm+1)                             ! air temperature [K]
      real v1(0:nzm+1)                             ! wind velocity in [m.s¯¹]
      real v2(0:nzm+1)                             ! wind velocity in [m.s¯¹]
      real v3(0:nzm+1)                             ! wind velocity in [m.s¯¹]
      real pr(0:nzm+1)                             ! air pressure [Pa] 
      real hum(0:nzm+1)                            ! absolute air humidity in [kg vapor.kg¯¹ dry air]
      real rs                                      ! solar radiation [W.m¯²]


! Local
!-----
      real weight(4)                               ! weights for each point used for interpolation     
      real altloc(nzinpm)                          ! altitude interpolated horizontally
      real topoloc                                 ! topography interpolated horizontally
      real v1loc(nzinpm)                           ! wind velocity interpolated horizontally in [m.s¯¹]
      real v2loc(nzinpm)                           ! wind velocity interpolated horizontally in [m.s¯¹]
      real v3loc(nzinpm)                           ! wind velocity interpolated horizontally in [m.s¯¹]
      real ptloc(nzinpm)                           ! potential temperature interpolated horizontally in [K]
      real humloc(nzinpm)                          ! humidity interpolated horizontally [kg vapor.kg¯¹ dry air]
      real prloc(nzinpm)                           ! pressure interpolated horizontally [Pa]
      real altshft(nzinpm)                         ! shifted altitude
      integer iz,izinp                             ! indexes
      real alttop                                  ! altitude at the top of the column
      real prtop                                   ! pressure at the top of the column
      real pttop                                   ! potential temperature at the top of the column
      real ppr(0:nzm+1)                            ! potential pressure
      real deltaz(0:nzm+1)                         ! thickness of fvm level
      real z(0:nzm+1)                              ! height of fvm level
      real rcp,cpr,alfa                            ! physical factors
      real deltatopo                               ! difference of topography between the input model and fvm
      real beta(0:nzm+1)                           ! combination factor
      real z0,v1loc0,v2loc0                        ! roughness length, zero-velocity 
      real k                                       ! parameter for the logarithmic law
      integer nzv1,nzv2,nzhum,nzpt
      real altag(0:nzm+1)                          ! altitude of the fvm levels above fvm ground                             
      real altshftag                                             


!-----------------------------------------------------------------------

      rcp=rair/cp
      cpr=cp/rair
      alfa=grav*(p0**rcp)/cp  
	

! Calculation of weights
!----------------------

      call weighting(lmes,xint,yint,latinp,loninp,cell,
     &               igloc,weight)
      
!---------------------------       
! Horizontal interpolation !
!--------------------------

! Topography interpolation

      call horinter0D(topoinp,igloc,weight,cell,
     &                topoloc)

!Solar radiation interpolation

      call horinter0D(rsinp,igloc,weight,cell,
     &                  rs)

!Altitude interpolation

      call horinter1D(altinp,nzloc,igloc,weight,cell,
     &                altloc)

!Wind velocity in the x-direction interpolation

      call horinter1D(v1inp,nzloc,igloc,weight,cell,
     &                v1loc)


!Wind velocity in the y-direction interpolation

      call horinter1D(v2inp,nzloc,igloc,weight,cell,
     &                v2loc)


!Potential temperature interpolation

      call horinter1D(ptinp,nzloc,igloc,weight,cell,
     &                ptloc)


!Absolute humidity interpolation

      call horinter1D(huminp,nzloc,igloc,weight,cell,
     &                humloc)


!Pressure interpolation

      call horinter1D(prinp,nzloc,igloc,weight,cell,
     &                prloc)

!-------------------------
! vertical interpolation !
!------------------------

! Calculation of the altitudes above ground
! -----------------------------------------
      do iz=0,nz+1
       altag(iz)=alt(iz)-alt(0)
       if (altag(iz).lt.0) write(lmes,*) 'Wrong FVM altitude'
      end do                 
	

! Calculation of the shifted altitudes
! ------------------------------------
      deltatopo=topoloc-alt(0)
      do izinp=1,nzloc
       altshft(izinp)=altloc(izinp)-deltatopo
       altshftag=altshft(izinp)-alt(0)
       if (altshftag.lt.0) write(lmes,*) 'Wrong input altitude'
      end do


! Combination factor
!--------------------
      call combinfactor(nz,altag,3000.,5000.,2.,beta)
	
     
!Potential temperature interpolation
	
      iz=0
  10  iz=iz+1
      if ((ptloc(iz).ne.-999).and.(iz.lt.nzloc)) go to 10
      nzpt=iz-1
	
      call gradinterp(nz,nzpt,alt,altloc,altshft,                ! with gradient
     &                ptloc,beta,pt)

	
!Wind velocity in the x-direction interpolation

      iz=0
  20  iz=iz+1 
      if ((v1loc(iz).ne.-999.).and.(iz.lt.nzloc)) go to 20
      nzv1=iz-1

      v1loc0=0. 
      z0=0.01  
      k=(v1loc(1)-v1loc0)/log((altshft(1)-alt(0))/z0)

      call varinterp(nz,nzv1,alt,altloc,altshft,
     &               v1loc,beta,k,v1)

	
!Wind velocity in the y-direction interpolation
      
      iz=0
  30  iz=iz+1  
      if ((v2loc(iz).ne.-999.).and.(iz.lt.nzloc)) go to 30
      nzv2=iz-1

      v2loc0=0. 
      k=(v2loc(1)-v2loc0)/log((altshft(1)-alt(0))/z0) 

      call varinterp(nz,nzv2,alt,altloc,altshft,
     &               v2loc,beta,k,v2)

	
!Humidity interpolation

      iz=0
  40  iz=iz+1  
      if ((humloc(iz).ne.-999.).and.(iz.lt.nzloc)) go to 40
      nzhum=iz-1

      k=(humloc(2)-humloc(1))
     & /log((altshft(2)-alt(0))/(altshft(1)-alt(0)))

      call varinterp(nz,nzhum,alt,altloc,altshft,
     &               humloc,beta,k,hum)


!-------------------------------
! Others variables calculation !
!------------------------------

	
!Pressure integration
	
      alttop=alt(nz+1)
      call intpro(0,0,alttop,nzloc,prloc,altloc,prtop)
       
      z(1)=alt(0)
      z(0)=z(1)
  
      do iz=1,nz
       z(iz+1)=2*alt(iz)-z(iz)
      end do

      do iz=0,nz
       deltaz(iz)=z(iz+1)-z(iz)
      enddo
	
      ppr(nz+1)=prtop**rcp
 	     
      do iz=0,nz
  
       ppr(nz-iz)=ppr(nz+1-iz)+alfa/2.*
     &            (deltaz(nz+1-iz)/
     &             pt(nz+1-iz)+     
     &             deltaz(nz-iz)/pt(nz-iz))     
      end do
	
      do iz=0,nz+1
       pr(iz)=ppr(iz)**cpr
      end do
	
!Temperature calculation

      do iz=0,nz+1      
       tp(iz)=pt(iz)*((pr(iz)/p0)**rcp)
      end do
	
 
!Density calculation
	
      do iz=0,nz+1
       rho(iz)=pr(iz)/(rair*tp(iz))
      end do
	

!Wind velocity in the z-direction setting

      do iz=0,nz+1
       v3(iz)=0.
      end do

      return
      end
      
! ===6================================================================72
! ===6================================================================72

      subroutine weighting(lmes,xint,yint,latinp,loninp,cell,
     &                     igloc,weight)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


      implicit none
      include 'dim.h'


!     -------------------------------------------------------------------
!                       Weights calculation
!     -------------------------------------------------------------------    

! Inputs
!-------
      integer lmes                              ! message file unit number
      real xint,yint                            ! point of the original grid
      real latinp(ngridm,nyinpm,nxinpm)         ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)         ! longitude in the input grid in [°] 
      integer cell(4,2)                         ! minimal distance cell for each grid point
      integer igloc                             ! index for the chosen grid


! Outputs
!-------
      real weight(4)                            ! weights for each point used for interpolation     

! Local
!-----
      real x1,x2,x3,x4                          ! longitude of the points used for interpolation 
      real y1,y2,y3,y4                          ! latitude of the points used for interpolation 
      real a12,b12,c12               
      real a23,b23,c23
      real a34,b34,c34
      real a41,b41,c41                          ! coefficients for the distance between a straight line and a point
      real dist(4)                              ! distance between a straight line and a point
      real u1,u2,u3,u4                          ! normalized distances
      real f00,f01 
      real f10,f11                              ! weights based on normalized distances
!------------------------------------------------------------------------


! Calculation of the "weight" functions
     
      x1=loninp(igloc,cell(1,2),cell(1,1))
      y1=latinp(igloc,cell(1,2),cell(1,1))
      x2=loninp(igloc,cell(2,2),cell(2,1))
      y2=latinp(igloc,cell(2,2),cell(2,1))

      call distface(1,x1,y1,x2,y2,xint,yint,dist(1))

      x1=loninp(igloc,cell(2,2),cell(2,1))
      y1=latinp(igloc,cell(2,2),cell(2,1))
      x2=loninp(igloc,cell(3,2),cell(3,1))
      y3=latinp(igloc,cell(3,2),cell(3,1))

      call distface(1,x1,y1,x2,y2,xint,yint,dist(2))

      x1=loninp(igloc,cell(3,2),cell(3,1))
      y1=latinp(igloc,cell(3,2),cell(3,1))
      x2=loninp(igloc,cell(4,2),cell(4,1))
      y2=latinp(igloc,cell(4,2),cell(4,1))

      call distface(1,x1,y1,x2,y2,xint,yint,dist(3))

      x1=loninp(igloc,cell(4,2),cell(4,1))
      y1=latinp(igloc,cell(4,2),cell(4,1))
      x2=loninp(igloc,cell(1,2),cell(1,1))
      y2=latinp(igloc,cell(1,2),cell(1,1))

      call distface(1,x1,y1,x2,y2,xint,yint,dist(4))

      
      if ( (dist(1)+dist(3)).ne.0.and.
     &     (dist(2)+dist(4)).ne.0 ) then

       u1=abs(dist(1))/(abs(dist(1))+abs(dist(3)))
       u2=abs(dist(2))/(abs(dist(2))+abs(dist(4)))
       u3=abs(dist(3))/(abs(dist(1))+abs(dist(3)))
       u4=abs(dist(4))/(abs(dist(2))+abs(dist(4)))

       f00=(1-u1)*(1-u4)
       f01=u3*(1-u2)
       f10=u2*(1-u3)
       f11=u1*u4

      else

       f00=1
       f01=0
       f10=0
       f11=0

      endif

      weight(1)=f00
      weight(2)=f01
      weight(3)=f11
      weight(4)=f10


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine horinter0D(varinp,igloc,weight,cell,
     &                      varloc0D)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      implicit none
      include 'dim.h'

!     -------------------------------------------------------------------
!                       Horizontal interpolation for 2D variables
!     -------------------------------------------------------------------    

! Inputs
!-------

      real varinp(ngridm,nyinpm,nxinpm)               ! variable on the input grid
      integer igloc                                   ! index for the chosen grid
      real weight(4)                                  ! weights for each point used for interpolation     
      integer cell(4,2)                               ! indexes for the coordinates at the 4 enclosing corners

! Outputs
!-------

      real varloc0D                                   ! variable interpolated horizontally     

! Local
!-----

      integer icorn                                   ! index for the points used for interpolation                                         
      real varpond0D(4)                               ! weighted variable

!------------------------------------------------------------------------


!initialisation


      varloc0D=-999


!calculation of the weighted variables

      do icorn=1,4

       varpond0D(icorn)=weight(icorn)*
     &             varinp(igloc,cell(icorn,2),cell(icorn,1))

       if (varinp(igloc,cell(icorn,2),cell(icorn,1))
     &     .eq.-999) then
         varpond0D(icorn)=-999
       end if
     
      end do ! icorn


!calculation of the interpolated variable

      varloc0D=varpond0D(1)+
     &        +varpond0D(2)+varpond0D(3)+varpond0D(4)

      if((varpond0D(1).eq.-999).or.
     &      (varpond0D(2).eq.-999).or.(varpond0D(3).eq.-999).or.
     &      (varpond0D(4).eq.-999)) then
       varloc0D=-999
      end if

      return 
      end


! ===6================================================================72
! ===6================================================================72

      subroutine horinter1D(varinp,nzloc,igloc,weight,cell,
     &                      varloc1D)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      implicit none
      include 'dim.h'

!     -------------------------------------------------------------------
!                       Horizontal interpolation for 3D variables
!     -------------------------------------------------------------------    

! Inputs
!-------
      real varinp(ngridm,nzinpm,nyinpm,nxinpm)        ! variable on the input grid
      integer nzloc                                   ! number of input vertical points                            
      integer igloc                                   ! index for the chosen grid
      real weight(4)                                  ! weights for each point used for interpolation                              
      integer cell(4,2)                               ! indexes for the coordinates at the 4 enclosing corners

! Outputs
!-------
      real varloc1D(nzinpm)                           ! variable interpolated horizontally 

! Local
!-----
      integer izinp                                   ! index for the vertical                                   
      integer icorn                                   ! index for the points used for interpolation
      real varpond1D(4,nzinpm)                        ! weighted variable

!------------------------------------------------------------------------


!initialisation

      do izinp=1,nzinpm
       varloc1D(izinp)=-999
      end do

!calculation of the weighted variables


      do izinp=1,nzloc

       do icorn=1,4

        varpond1D(icorn,izinp)=weight(icorn)*
     &        varinp(igloc,izinp,cell(icorn,2),cell(icorn,1))

        if(varinp(igloc,izinp,cell(icorn,2),cell(icorn,1))
     &       .eq.-999) then
         varpond1D(icorn,izinp)=-999
        endif
     
       end do ! icorn

!calculation of the interpolated variable

       varloc1D(izinp)=varpond1D(1,izinp)
     &                +varpond1D(2,izinp)+varpond1D(3,izinp)
     &                +varpond1D(4,izinp)

       if((varpond1D(1,izinp).eq.-999).or.(varpond1D(2,izinp).
     &       eq.-999).or.(varpond1D(3,izinp).eq.-999).or.
     &       (varpond1D(4,izinp).eq.-999)) then
        varloc1D(izinp)=-999
       endif

      end do ! izinp

      return 
      end

! ===6================================================================72
! ===6================================================================72
     
       subroutine intpro(ibcdo,ibcup,zint,nz,c,z,cint)
!
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      implicit none
      include 'dim.h'

!     -------------------------------------------------------------------
!                        Profile interpolation
!     -------------------------------------------------------------------    

! Input
       integer ibcdo             ! lower boundary condition switch
       integer ibcup             ! upper boundary condition switch
       integer nz                ! point number of the profile
       real c(nz)                ! value on each points
       real z(nz)                ! coordinate of each points
       real zint                 ! coordinate of the interpolated point

! Output       
       real cint                 ! interpolated value
      
! Local
       integer iz,izinf,izsup    ! index for the vertical and for the lower and upper limits resp.
       
!    --------------------------------------------------------------------        

       iz=0
  10   iz=iz+1
  
       if (zint.ge.z(iz).and.iz.lt.nz) go to 10
       
       izinf=iz-1
       izsup=iz

       if (zint.ge.z(1).and.zint.le.z(nz)) then      
        cint=((z(izsup)-zint)*c(izinf)
     &       +(zint-z(izinf))*c(izsup))/(z(izsup)-z(izinf))
      
       end if

       if (zint.lt.z(1)) then
        cint=-999.                                               ! control number
        if (ibcdo.eq.1) cint=c(1)                                ! constant value
        if (ibcdo.eq.2) cint=c(1)+((c(2)-c(1))                   ! linear
     &                       /(z(2)-z(1)))*(zint-z(1))
       end if

       if (zint.gt.z(nz)) then             
        cint=-999.                                               ! control number
        if (ibcup.eq.1) cint=c(nz)                               ! constant value
        if (ibcup.eq.2) cint=c(nz-1)+((c(nz)-c(nz-1))            ! linear
     &                       /(z(nz)-z(nz-1)))*(zint-z(nz-1))
       end if

      return
      end

! ===6================================================================72
! ===6================================================================72

      
      subroutine combinfactor(nz,alt,altlow,altup,pow,beta)
!
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      implicit none
      include 'dim.h'

!     -------------------------------------------------------------------
!         Combination factor for the 2 columns (with & without shift)
!     -------------------------------------------------------------------    

! Input      
      integer nz                    ! number of levels 
      real alt(0:nzm+1)             ! altitude above ground                             
      real pow                      ! power for decrease rate
      real altlow                   ! below this altitude beta=0 
      real altup                    ! above this altitude beta=1
      
! Output
      real beta(0:nzm+1)            ! combination factor    
       
! Local

      integer iz                    ! index for the vertical
      integer izlow,izup            ! number of levels with shifted only and with unshifted only, resp.
!    --------------------------------------------------------------------


      iz=0
10    iz=iz+1
      if ((alt(iz).lt.altlow).and.(iz.le.nz+1)) go to 10       
      izlow=iz
       
      iz=0
20    iz=iz+1       
      if ((alt(iz).lt.altup).and.(iz.le.nz+1)) go to 20   
      izup=iz

      do iz=0,nz+1
       if((iz.gt.izlow).and.(iz.lt.izup))then
        beta(iz)=((real(iz)-real(izlow))/real(izup))**pow
       elseif(iz.le.izlow)then
        beta(iz)=0
       else
        beta(iz)=1
       end if
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72
     

       subroutine gradinterp(nz,nzloc,alt,altinp,altshft,varinp,
     &                        beta,var)
!
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      implicit none
      include 'dim.h'

!     -------------------------------------------------------------------
!        Gradient interpolation
!     -------------------------------------------------------------------    
     
! Input      
      integer nzloc                              ! number of input vertical points
      integer nz                                 ! number of fvm vertical points         
      real alt(0:nzm+1)                          ! altitude of the fvm levels
      real altinp(nzinpm)                        ! altitude of the input levels
      real varinp(nzinpm)                        ! variable on the input levels
      real altshft(nzinpm-1)                     ! shifted altitude
      real beta(0:nzm+1)                         ! combination factor

! Output
      real var(0:nzm+1)                          ! variable on the fvm grid 

! Local
      integer nzref                              ! number of levels on the fine reference
      parameter (nzref=300) 
      integer ibcdo                              ! lower boundary condition switch
      integer ibcup                              ! upper boundary condition switch
      real h                                     ! height of fvm column
      real dzref                                 ! thickness of a fine reference level
      real altref(nzref+1)                       ! altitude of the fine reference level
      integer i,iz                               ! indexes for the fine reference column and the fvm column respectively
      real varref(nzref+1),varrefshft(nzref+1)   ! variable on the fine reference column and on the fine reference shifted column resp.
      real gradref(nzref),gradrefshft(nzref)     ! gradient on the fine reference column and on the fine reference shifted column resp.
      real gradnew(nzref)                        ! mixed gradient
      real teta(nzref)                           ! combination factor interpolated on the fine reference column
      real altreftop                             ! altitude at the top of the column
      real varnew(nzref+1)                       ! variable on the fine reference column
       
!    --------------------------------------------------------------------

      ibcdo=2   ! linear interpolation of the values below the columns
      ibcup=2   ! linear interpolation of the values above the columns

      h=alt(nz+1)-alt(0)
      dzref=h/(nzref)


      do i=1,nzref+1

       altref(1)=alt(0)
       altref(i)=altref(1)+(i-1)*dzref

!     Linear interpolation on the 2 columns

       call intpro(ibcdo,ibcup,altref(i),nzloc,varinp,altinp,
     &             varref(i))
         
       call intpro(ibcdo,ibcup,altref(i),nzloc,varinp,altshft,
     &             varrefshft(i))

      end do ! i


!     Calculation of the gradient on the 2 columns
 
      do i=1,nzref
       gradref(i)=(varref(i+1)-varref(i))/
     &             (altref(i+1)-altref(i))
      
       gradrefshft(i)=(varrefshft(i+1)-varrefshft(i))/
     &                 (altref(i+1)-altref(i))    
      end do ! i


!     Combination of the 2 gradients
  
      do i=1,nzref
        call intpro(ibcdo,ibcup,altref(i),nz+2,beta,alt,
     &              teta(i))
        gradnew(i)=(1-teta(i))*gradrefshft(i)+teta(i)*gradref(i)
      end do

      altreftop=altref(nzref+1)
      varnew(nzref+1)=varref(nzref+1)

      do i=0,nzref-1
       varnew(nzref-i)=varnew(nzref+1-i)-gradnew(nzref-i)*
     &                (altref(nzref+1-i)-altref(nzref-i))  
      end do

      do iz=1,nz+1
       call intpro(ibcdo,ibcup,alt(iz),nzref+1,varnew,altref,
     &             var(iz))     
      enddo

      var(0)=var(1)

      return
      end

! ===6================================================================72
! ===6================================================================72
             
      subroutine varinterp(nz,nzinp,alt,altinp,altshft,
     &                     varinp,beta,k,var)
              

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      implicit none
      include 'dim.h'

!     -------------------------------------------------------------------
!        Variable interpolation
!     -------------------------------------------------------------------    
 
     
! Input      
      integer nzinp                        ! number of input vertical points
      real altinp(nzinpm)                  ! altitude of the input levels
      real altshft(nzinpm)                 ! shifted input levels
      real varinp(nzinpm)                  ! variable on the input levels
      integer nz                           ! number of fvm vertical points
      real alt(0:nzm+1)                    ! altitude of the fvm levels
      real beta(0:nzm+1)                   ! combination factor
      real k                               ! parameter for the logarithmic law

! Output
      real var(0:nzm+1)                    ! variable on the fvm grid 

      
! Local
      integer iz                           ! index for the vertical
      integer ibcdo                        ! lower boundary condition switch
      integer ibcup                        ! upper boundary condition switch
      real vardiff(0:nzm+1)                ! variable interpolated according to the input levels
      real varshft(0:nzm+1)                ! variable interpolated according to the shifted levels
       
!    --------------------------------------------------------------------      


      ibcdo=1   ! constant values below the columns
      ibcup=2   ! linear interpolation of the values above the columns

      do iz=1,nz+1

       call intpro(ibcdo,ibcup,alt(iz),nzinp,varinp,altinp,
     &             vardiff(iz))
           
       call intpro(ibcdo,ibcup,alt(iz),nzinp,varinp,altshft,
     &             varshft(iz))


       if (k.ne.0.and.alt(iz).lt.altshft(1)) 
     &    varshft(iz)=varinp(1)
     &               +k*log((alt(iz)-alt(0))/(altshft(1)-alt(0)))
          
       var(iz)=(1-beta(iz))*varshft(iz)+beta(iz)*vardiff(iz)     

      enddo
      
      var(0)=var(1)

      return
      end

! ===6================================================================72
! ===6================================================================72
 
