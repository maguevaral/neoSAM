! ===6================================================================72
! ===6================================================================72

      subroutine INTERP(lmes,swini,nx,ny,nz,latc,lonc,altc,    &
                        ngrid,nxinp,nyinp,nzinp,               &
                        latinp,loninp,altinp,topoinp,          &
                        v1inp,v2inp,ptinp,huminp,prinp,rsinp,  &
                        tkeinp,cdzinp,ustinp,tstinp,           &
                        p0,rair,cp,grav,                       &
                        rs,rho,v1,v2,v3,pt,hum,pr,tp,          &
                        tke,cdz,ust,tst)                        
         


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
      real tkeinp(ngridm,nzinpm,nyinpm,nxinpm)   ! turbulent kinetic energy
      real cdzinp(ngridm,nzinpm,nyinpm,nxinpm)   ! vertical turbulent coefficient
      real ustinp(ngridm,nyinpm,nxinpm)          ! friction velocity u*
      real tstinp(ngridm,nyinpm,nxinpm)          ! teta star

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
      real tke(0:nzm+1,0:nym+1,0:nxm+1)          ! turbulent kinetic energy
      real cdz(0:nzm+1,0:nym+1,0:nxm+1)          ! vertical turbulent coefficient
      real ust(0:nym+1,0:nxm+1)                  ! friction velocity u*
      real tst(0:nym+1,0:nxm+1)                  ! teta star


! Local
!------
      integer igloc(0:nym+1,0:nxm+1)             ! index of the grid used for the spatial interpolation
      save igloc
      integer ixloc(4,0:nym+1,0:nxm+1)           ! indexes for the X coordinates of the cell used for the interpolation
      save ixloc
      integer iyloc(4,0:nym+1,0:nxm+1)           ! indexes for the Y coordinates of the cell used for the interpolation
      save iyloc
      real weight(4,0:nym+1,0:nxm+1)             ! weights for each point used for interpolation     
      save weight
      integer nzloc(0:nym+1,0:nxm+1)             ! number of levels used for the interpolation
      save nzloc
      
      integer ix,iy,iz                           ! indexes to read the original grid
      real xint,yint                             ! point of the original grid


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
         tke(iz,iy,ix)=-999.
         cdz(iz,iy,ix)=-999.
        end do
  
        rs(iy,ix)=-999. 
        ust(iy,ix)=-999. 
        tst(iy,ix)=-999. 
  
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

        if (lonc(iy,ix).gt.lonmax   &
        .or.lonc(iy,ix).lt.lonmin) then
         write(lmes,*)  'Longitude min-max :',lonmin,lonmax
         write(lmes,*)  'Latitude min-max :',latmin,latmax
         write(lmes,*) 'Point outside the grid:',ix,iy
         write(lmes,*)  'Longitude ouside:',lonc(iy,ix)
	end if
        if (latc(iy,ix).gt.latmax   &
        .or.latc(iy,ix).lt.latmin) then
         write(lmes,*)  'Longitude min-max :',lonmin,lonmax
         write(lmes,*)  'Latitude min-max :',latmin,latmax
         write(lmes,*) 'Point outside the grid:',ix,iy
         write(lmes,*)  'Latitude ouside:',latc(iy,ix)
	end if

        xint=lonc(iy,ix)
        yint=latc(iy,ix)

        call sorthor(lmes,ngrid,nxinp,nyinp,nzinp,                   &
                     xint,yint,latinp,loninp,                        &
                     igloc(iy,ix),ixloc(:,iy,ix),                    &
		     iyloc(:,iy,ix),weight(:,iy,ix),nzloc(iy,ix))

	
        call interpol(lmes,xint,yint,nz,altc(:,iy,ix),                &
                      igloc(iy,ix),ixloc(:,iy,ix),iyloc(:,iy,ix),     &
                      weight(:,iy,ix),nzloc(iy,ix),                   &
                      latinp,loninp,altinp,topoinp,v1inp,v2inp,       &
                      ptinp,huminp,prinp,rsinp,tkeinp,cdzinp,         &
                      ustinp,tstinp,                                  &
                      p0,rair,cp,grav,                                &
                      v1(:,iy,ix),v2(:,iy,ix),v3(:,iy,ix),            &
		      pt(:,iy,ix),hum(:,iy,ix),pr(:,iy,ix),           &
		      tp(:,iy,ix),rho(:,iy,ix),tke(:,iy,ix),          &
                      cdz(:,iy,ix),rs(iy,ix),ust(iy,ix),tst(iy,ix))       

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


        call interpol(lmes,xint,yint,nz,altc(:,iy,ix),                &
                      igloc(iy,ix),ixloc(:,iy,ix),iyloc(:,iy,ix),     &
                      weight(:,iy,ix),nzloc(iy,ix),                   &
                      latinp,loninp,altinp,topoinp,v1inp,v2inp,       &
                      ptinp,huminp,prinp,rsinp,tkeinp,cdzinp,         &
                      ustinp,tstinp,                                  &
                      p0,rair,cp,grav,                                &
                      v1(:,iy,ix),v2(:,iy,ix),v3(:,iy,ix),            &
		      pt(:,iy,ix),hum(:,iy,ix),pr(:,iy,ix),           &
		      tp(:,iy,ix),rho(:,iy,ix),tke(:,iy,ix),          &
                      cdz(:,iy,ix),rs(iy,ix),ust(iy,ix),tst(iy,ix))       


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

      subroutine sorthor(lmes,ngrid,nxinp,nyinp,nzinp,            &
                         xint,yint,latinp,loninp,                 &
                         igloc,ixloc,iyloc,weight,nzloc)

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
      integer ngrid                             ! number of input grids
      integer nxinp(ngridm)                     ! number of points in the input grids
      integer nyinp(ngridm)                     ! number of points in the input grids
      integer nzinp(ngridm)                     ! number of points in the input grids
      real yint                                 ! latitude at the volume center 
      real xint                                 ! longitude at the volume center
      real latinp(ngridm,nyinpm,nxinpm)         ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)         ! longitude in the input grid in [°] 

! Outputs
!--------
      integer igloc                             ! index of the grid used for the spatial interpolation
      integer ixloc(4)                          ! indexes for the X coordinates of the cell used for the interpolation
      integer iyloc(4)                          ! indexes for the Y coordinates of the cell used for the interpolation
      real weight(4)                            ! weights for each point used for interpolation     
      integer nzloc                             ! number of levels used for the interpolation

! Local
! -----
      integer igrid
      integer ix,iy
      integer swloc                             ! location swich (=0 xint,yint inside the cell, =1 outside)
      real mindist                              ! minimum distance
      real dist(4)                              ! distance to the faces
      real x(2,2)
      real y(2,2)
      real distance
      real u1,u2,u3,u4
      real distx,disty    

!---------------------------------------------------------------------------------------------------
!
!  Find the cell where the point xint, yint is located
!  In case the point xint, yint is inside several grid, the routine chose the finest resolution 
!   for theinterpolation
!  Find the weighing factors to interpolate between the for point of the cell
!
!            ix,iy+1            ix+1,iy+1
!              ° ***************** °            °: input grid points
!             *     | dist(3)     *             #: original grid point
!     dist(4)*     |             *              ------: distances between the original point and a segment
!           *---- # ------------*               
!          *     |    dist(2)  *
!         *     |dist(1)      *
!        ° ***************** °	
!      ix,iy              ix+1,iy
!----------------------------------------------------------------------------------------------------------
 
      igloc=-1
           
      mindist=1.E+32

      do igrid=1,ngrid

       do ix=1,nxinp(igrid)-1
       do iy=1,nyinp(igrid)-1	

        x(1,1)=loninp(igrid,iy,ix)     ; y(1,1)=latinp(igrid,iy,ix)
        x(1,2)=loninp(igrid,iy,ix+1)   ; y(1,2)=latinp(igrid,iy,ix+1)
        x(2,2)=loninp(igrid,iy+1,ix+1) ; y(2,2)=latinp(igrid,iy+1,ix+1)
        x(2,1)=loninp(igrid,iy+1,ix)   ; y(2,1)=latinp(igrid,iy+1,ix)


        call locate(lmes,xint,yint,x,y,swloc,dist)

        if (swloc.eq.1) then

         distance=abs(dist(1))+abs(dist(2))+abs(dist(3))+abs(dist(4))
	 
	 if (distance.lt.mindist) then
	 
	  mindist=distance

	  igloc=igrid
	  
	  nzloc=nzinp(igloc)
	 
	  ixloc(1)=ix   ; iyloc(1)=iy
	  ixloc(2)=ix+1 ; iyloc(2)=iy
	  ixloc(3)=ix+1 ; iyloc(3)=iy+1
	  ixloc(4)=ix   ; iyloc(4)=iy+1

          disty=abs(dist(1))+abs(dist(3))
	  if (disty.ne.0) then	  
           u1=abs(dist(1))/disty ; u3=abs(dist(3))/disty
	  else
           u1=0. ; u3=0.
	  end if
          distx=abs(dist(2))+abs(dist(4))
	  if (distx.ne.0) then	  
           u2=abs(dist(2))/distx ; u4=abs(dist(4))/distx
	  else
           u2=0. ; u4=0.
	  end if

          weight(1)=(1-u1)*(1-u4)
          weight(2)=u3*(1-u2)
          weight(3)=u1*u4
          weight(4)=u2*(1-u3)

	 end if
	 
	end if

       end do  ! iy
       end do  ! ix

      end do   ! igrid

      if (igloc.eq.-1) then
       write(lmes,'(A)') 'Progam stops into "sorthor"'
       write(lmes,'(A)') 'The local grid is not fully included into'
       write(lmes,'(A)') 'the input grids'
         write(lmes,*)  'Longitude :',xint
         write(lmes,*)  'Latitude :',yint
       stop
      end if
      
      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine locate(lmes,xint,yint,x,y,swloc,dist)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


      implicit none
      include 'dim.h'
      
! Inputs
!-------
      integer lmes                         ! message file unit number
      real yint                            ! point coordinate
      real xint                            ! point coordinate
      real x(2,2)                          ! coordinates at the cell nodes (longitude [-180°,180°])
      real y(2,2)                          ! coordinates at the cell nodes (latitude [-90°,90°])
      
! Outputs
!--------
      integer swloc                        ! location swich (=0 xint,yint inside the cell, =1 outside)
      real dist(4)                         ! distance to the face

! Local
!------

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
!-----------------------------------------------------------------------------------------------------

      swloc=0

      call distface(1,x(1,1),y(1,1),x(1,2),y(1,2),xint,yint,dist(1))

      call distface(1,x(2,1),y(2,1),x(2,2),y(2,2),xint,yint,dist(3))

      call distface(2,y(1,2),x(1,2),y(2,2),x(2,2),yint,xint,dist(2))

      call distface(2,y(1,1),x(1,1),y(2,1),x(2,1),yint,xint,dist(4))

      if (dist(1)*dist(3).le.0.and.dist(2)*dist(4).le.0) then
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
      integer swlon                      ! swlon=1 when x1, x2 are longitudes from [-180°,180°]
                                         ! swlon=2 when y1, y2 are longitudes from [-180°,180°]
      real x1,y1                         ! coordinates for the first point of the segment
      real x2,y2                         ! coordinates for the second point of the segment
      real xint,yint                     ! coordinates of the interpolated point

! Outputs
!--------
      real dist                          ! distance between the interpolated point and the element faces

! Local
!------
      real a,b,c                         ! coefficients fot the calculation of a distance between a point and a line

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
       if (x1.lt.0.) x1=x1+360.
       if (x2.lt.0.) x2=x2+360.
       if (xint.lt.0.) xint=xint+360.
      end if
      if (swlon.eq.2.and.abs(y1-y2).gt.180.) then
       if (y1.lt.0.) y1=y1+360.
       if (y2.lt.0.) y2=y2+360.
       if (yint.lt.0.) yint=yint+360.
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
       if (x1.gt.180) x1=x1-360.
       if (x2.gt.180) x2=x2-360.
       if (xint.gt.180) xint=xint-360.
      end if
      if (swlon.eq.2.and.abs(y1-y2).gt.180.) then
       if (y1.gt.180) y1=y1-360.
       if (y2.gt.180) y2=y2-360.
       if (yint.gt.180) yint=yint-360.
      end if
 
      return
      end
           
! ===6================================================================72
! ===6================================================================72

      subroutine interpol(lmes,xint,yint,nz,alt,                       &
                          igloc,ixloc,iyloc,weight,nzloc,              &
                          latinp,loninp,altinp,topoinp,v1inp,v2inp,    &
			  ptinp,huminp,prinp,rsinp,tkeinp,cdzinp,      &
			  ustinp,tstinp,                               &
			  p0,rair,cp,grav,                             &
                          v1,v2,v3,pt,hum,pr,tp,rho,tke,cdz,           &
			  rs,ust,tst)
                 

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


      implicit none
      include 'dim.h'


! Inputs
! ------


! Inputs
!-------
      integer lmes                              ! message file unit number
      real xint,yint                            ! point of the original grid
      integer nz                                ! number of grid points
      real alt(0:nzm+1)                         ! altitude of the fvm levels                             
      integer igloc                             ! index of the grid used for the spatial interpolation
      integer ixloc(4)                          ! indexes for the X coordinates of the cell used for the interpolation
      integer iyloc(4)                          ! indexes for the Y coordinates of the cell used for the interpolation
      real weight(4)                            ! weights for each point used for interpolation     
      integer nzloc                             ! number of input vertical points           
      real latinp(ngridm,nyinpm,nxinpm)         ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)         ! longitude in the input grid in [°] 
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)  ! altitude in the input grid
      real topoinp(ngridm,nyinpm,nxinpm)        ! topography in the input grid
      real v1inp(ngridm,nzinpm,nyinpm,nxinpm)   ! wind velocity in the input grid in [m.s¯¹]
      real v2inp(ngridm,nzinpm,nyinpm,nxinpm)   ! wind velocity in the input grid in [m.s¯¹] 
      real ptinp(ngridm,nzinpm,nyinpm,nxinpm)   ! potential temperature in the input grid in [K]  
      real huminp(ngridm,nzinpm,nyinpm,nxinpm)  ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real prinp(ngridm,nzinpm,nyinpm,nxinpm)   ! pressure in the input grid in [Pa]
      real rsinp(ngridm,nyinpm,nxinpm)          ! solar radiation in the input grid [W.m¯²]
      real tkeinp(ngridm,nzinpm,nyinpm,nxinpm)  ! turbulent kinetic energy
      real cdzinp(ngridm,nzinpm,nyinpm,nxinpm)  ! vertical turbulent coefficient
      real ustinp(ngridm,nyinpm,nxinpm)         ! friction velocity u*
      real tstinp(ngridm,nyinpm,nxinpm)         ! teta star
      real p0                                   ! reference pressure at the sea level (1000mbar)
      real rair                                 ! ideal gas constant for dry air in [J.kg¯¹.K¯¹]
      real cp                                   ! heat capacity at constant pressure for dry air in [J.kg¯¹.K¯¹] 
      real grav                                 ! averaged gravity acceleration [m.s¯2]

 
! Outputs
!--------
      real v1(0:nzm+1)                             ! wind velocity in [m.s¯¹]
      real v2(0:nzm+1)                             ! wind velocity in [m.s¯¹]
      real v3(0:nzm+1)                             ! wind velocity in [m.s¯¹]
      real pt(0:nzm+1)                             ! potential temperature in [K]
      real hum(0:nzm+1)                            ! absolute air humidity in [kg vapor.kg¯¹ dry air]
      real pr(0:nzm+1)                             ! air pressure [Pa] 
      real tp(0:nzm+1)                             ! air temperature [K]
      real rho(0:nzm+1)                            ! air density in [kg.m¯³]
      real tke(0:nzm+1)                            ! turbulent kinetic energy
      real cdz(0:nzm+1)                            ! vertical turbulent coefficient
      real rs                                      ! solar radiation [W.m¯²]
      real ust                                     ! friction velocity u*
      real tst                                     ! teta star



! Local
!-----
      real altloc(nzinpm)                          ! altitude interpolated horizontally
      real topoloc                                 ! topography interpolated horizontally
      real v1loc(nzinpm)                           ! wind velocity interpolated horizontally in [m.s¯¹]
      real v2loc(nzinpm)                           ! wind velocity interpolated horizontally in [m.s¯¹]
      real v3loc(nzinpm)                           ! wind velocity interpolated horizontally in [m.s¯¹]
      real ptloc(nzinpm)                           ! potential temperature interpolated horizontally in [K]
      real humloc(nzinpm)                          ! humidity interpolated horizontally [kg vapor.kg¯¹ dry air]
      real prloc(nzinpm)                           ! pressure interpolated horizontally [Pa]
      real tkeloc(nzinpm)                          ! turbulent kinetic energy
      real cdzloc(nzinpm)                          ! vertical turbulent coefficient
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
      integer nzv1,nzv2,nzhum,nzpt,nztke,nzcdz
      real altag(0:nzm+1)                          ! altitude of the fvm levels above fvm ground                             
      real altshftag                                             
      real altfaceloc(nzinpm)                      ! altitude interpolated horizontally at the face 
      real altface(0:nzm)                          ! altitude of the fvm at the face


!-----------------------------------------------------------------------

      rcp=rair/cp
      cpr=cp/rair
      alfa=grav*(p0**rcp)/cp

  
!---------------------------       
! Horizontal interpolation !
!--------------------------

      call horinter0D(igloc,ixloc,iyloc,weight,topoinp,topoloc)      ! Topography

      call horinter0D(igloc,ixloc,iyloc,weight,rsinp,rs)             !Solar radiation

      call horinter0D(igloc,ixloc,iyloc,weight,ustinp,ust)           !Friction velocity

      call horinter0D(igloc,ixloc,iyloc,weight,tstinp,tst)           !Teta star

      call horinter1D(igloc,ixloc,iyloc,weight,nzloc,altinp,altloc)  !Altitude

      call horinter1D(igloc,ixloc,iyloc,weight,nzloc,v1inp,v1loc)    !Wind velocity in x-direction

      call horinter1D(igloc,ixloc,iyloc,weight,nzloc,v2inp,v2loc)    !Wind velocity in y-direction

      call horinter1D(igloc,ixloc,iyloc,weight,nzloc,ptinp,ptloc)    !Potential temperature

      call horinter1D(igloc,ixloc,iyloc,weight,nzloc,huminp,humloc)  !Absolute humidity

      call horinter1D(igloc,ixloc,iyloc,weight,nzloc,prinp,prloc)    !Pressure

      call horinter1D(igloc,ixloc,iyloc,weight,nzloc,tkeinp,tkeloc)  !Turbulent kinetic energy

      call horinter1D(igloc,ixloc,iyloc,weight,nzloc,cdzinp,cdzloc)  !Turbulent coeficient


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
	
      call gradinterp(nz,nzpt,alt,altloc,altshft,ptloc,beta,pt)                ! with gradient

	
!Wind velocity in the x-direction interpolation

      iz=0
  20  iz=iz+1 
      if ((v1loc(iz).ne.-999.).and.(iz.lt.nzloc)) go to 20
      nzv1=iz-1

      v1loc0=0. 
      z0=0.01  
      k=(v1loc(1)-v1loc0)/log((altshft(1)-alt(0))/z0)

      call varinterp(nz,nzv1,alt,altloc,altshft,v1loc,beta,k,v1)

	
!Wind velocity in the y-direction interpolation
      
      iz=0
  30  iz=iz+1  
      if ((v2loc(iz).ne.-999.).and.(iz.lt.nzloc)) go to 30
      nzv2=iz-1

      v2loc0=0. 
      k=(v2loc(1)-v2loc0)/log((altshft(1)-alt(0))/z0) 

      call varinterp(nz,nzv2,alt,altloc,altshft,v2loc,beta,k,v2)

	
!Humidity interpolation

      iz=0
  40  iz=iz+1  
      if ((humloc(iz).ne.-999.).and.(iz.lt.nzloc)) go to 40
      nzhum=iz-1

      k=(humloc(2)-humloc(1))/log((altshft(2)-alt(0))/(altshft(1)-alt(0)))

      call varinterp(nz,nzhum,alt,altloc,altshft,humloc,beta,k,hum)


!Turbulent kinetic energy interpolation

      iz=0
  50  iz=iz+1  
      if ((tkeloc(iz).ne.-999.).and.(iz.lt.nzloc)) go to 50
      nztke=iz-1

      k=(tkeloc(2)-tkeloc(1))/log((altshft(2)-alt(0))/(altshft(1)-alt(0)))

      call varinterp(nz,nztke,alt,altloc,altshft,tkeloc,beta,k,tke)


!Turbulent coefficient interpolation

      iz=0
  60  iz=iz+1  
      if ((cdzloc(iz).ne.-999.).and.(iz.lt.nzloc)) go to 60
      nzcdz=iz-1

      altfaceloc(1)=0.
      altfaceloc(2)=(altloc(1)-topoloc)*2.
      do izinp=2,nzloc-1
       altfaceloc(izinp+1)=altfaceloc(izinp)                      &
                          +(altloc(izinp)-altloc(izinp-1))/2.     &
                          +(altloc(izinp+1)-altloc(izinp))/2.
      end do

      altface(1)=0.
      altface(2)=(alt(1)-alt(0))*2.
      do iz=2,nz-1
       altface(iz+1)=altface(iz)                                 &
                       +(alt(iz)-alt(iz-1))/2.                   &
                       +(alt(iz+1)-alt(iz))/2.
      end do
      
      do iz=1,nz
      
       call intpro(2,2,altface(iz),nzcdz,cdzloc,altfaceloc,cdz(iz))
      
      end do
       
!-------------------------------
! Others variables calculation !
!------------------------------

	
!Pressure integration
	
      alttop=alt(nz+1)
      call intpro(2,2,alttop,nzloc,prloc,altloc,prtop)
       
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
  
       ppr(nz-iz)=ppr(nz+1-iz)                            &
                 +alfa/2.*(deltaz(nz+1-iz)/pt(nz+1-iz)    &
                 +deltaz(nz-iz)/pt(nz-iz))     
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

      subroutine horinter0D(igloc,ixloc,iyloc,weight,varinp,var)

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
      integer igloc                             ! index of the grid used for the spatial interpolation
      integer ixloc(4)                          ! indexes for the X coordinates of the cell used for the interpolation
      integer iyloc(4)                          ! indexes for the Y coordinates of the cell used for the interpolation
      real weight(4)                            ! weights for each point used for interpolation     
      real varinp(ngridm,nyinpm,nxinpm)         ! variable on the input grid

! Outputs
!-------
      real var                                  ! variable interpolated horizontally     

! Local
!-----
      integer i                                 ! index for the cell points used for interpolation                                         

!------------------------------------------------------------------------

      var=0.

      do i=1,4

       if (varinp(igloc,iyloc(i),ixloc(i)).ne.-999.            &
           .and.var.ne.-999.) then
        var=var+weight(i)*varinp(igloc,iyloc(i),ixloc(i))
       else
	var=-999.
       end if
       
      end do ! i

      return 
      end

! ===6================================================================72
! ===6================================================================72

      subroutine horinter1D(igloc,ixloc,iyloc,weight,nzloc,varinp,var)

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
      integer igloc                             ! index of the grid used for the spatial interpolation
      integer ixloc(4)                          ! indexes for the X coordinates of the cell used for the interpolation
      integer iyloc(4)                          ! indexes for the Y coordinates of the cell used for the interpolation
      real weight(4)                            ! weights for each point used for interpolation     
      integer nzloc                             ! number of input vertical points           
      real varinp(ngridm,nzinpm,nyinpm,nxinpm)  ! variable on the input grid

! Outputs
!-------
      real var(nzinpm)                          ! variable interpolated horizontally 

! Local
!-----
      integer i                                 ! index for the cell points used for interpolation                                         
      integer iz
      
!------------------------------------------------------------------------

      var=0.

      do iz=1,nzloc
      do i=1,4

       if (varinp(igloc,iz,iyloc(i),ixloc(i)).ne.-999.                  &
           .and.var(iz).ne.-999.) then
        var(iz)=var(iz)+weight(i)*varinp(igloc,iz,iyloc(i),ixloc(i))
       else
	var=-999.
       end if
       
      end do ! i
      end do ! iz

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
       integer ibcdo             ! lower boundary condition switch (=1 constant, =2 linear)
       integer ibcup             ! upper boundary condition switch (=1 constant, =2 linear)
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
        cint=((z(izsup)-zint)*c(izinf)                          &
             +(zint-z(izinf))*c(izsup))/(z(izsup)-z(izinf))
      
       end if

       if (zint.lt.z(1)) then
        cint=-999.                                                  ! control number
        if (ibcdo.eq.1) cint=c(1)                                   ! constant value
        if (ibcdo.eq.2)            &                                                              
            cint=c(1)+((c(2)-c(1))/(z(2)-z(1)))*(zint-z(1))         ! linear    
       end if

       if (zint.gt.z(nz)) then             
        cint=-999.                                                         ! control number
        if (ibcup.eq.1) cint=c(nz)                                         ! constant value
        if (ibcup.eq.2)                &                                   ! linear
             cint=c(nz-1)+((c(nz)-c(nz-1))/(z(nz)-z(nz-1)))*(zint-z(nz-1))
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
      if ((alt(iz).lt.altlow).and.(iz.lt.nz+1)) go to 10       
      izlow=iz
       
      iz=0
20    iz=iz+1       
      if ((alt(iz).lt.altup).and.(iz.lt.nz+1)) go to 20   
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
     

       subroutine gradinterp(nz,nzloc,alt,altinp,altshft,varinp,beta,var)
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

       call intpro(ibcdo,ibcup,altref(i),nzloc,varinp,altinp,varref(i))
         
       call intpro(ibcdo,ibcup,altref(i),nzloc,varinp,altshft,varrefshft(i))

      end do ! i


!     Calculation of the gradient on the 2 columns
 
      do i=1,nzref
       gradref(i)=(varref(i+1)-varref(i))/(altref(i+1)-altref(i))
      
       gradrefshft(i)=(varrefshft(i+1)-varrefshft(i))/(altref(i+1)-altref(i))    
      end do ! i


!     Combination of the 2 gradients
  
      do i=1,nzref
        call intpro(ibcdo,ibcup,altref(i),nz+2,beta,alt,teta(i))
        gradnew(i)=(1-teta(i))*gradrefshft(i)+teta(i)*gradref(i)
      end do

      altreftop=altref(nzref+1)
      varnew(nzref+1)=varref(nzref+1)

      do i=0,nzref-1
       varnew(nzref-i)=varnew(nzref+1-i)-gradnew(nzref-i)*       &
                      (altref(nzref+1-i)-altref(nzref-i))  
      end do

      do iz=1,nz+1
       call intpro(ibcdo,ibcup,alt(iz),nzref+1,varnew,altref,var(iz))     
      enddo

      var(0)=var(1)

      return
      end

! ===6================================================================72
! ===6================================================================72
             
      subroutine varinterp(nz,nzinp,alt,altinp,altshft,varinp,beta,k,var)
              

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

       call intpro(ibcdo,ibcup,alt(iz),nzinp,varinp,altinp,vardiff(iz))
           
       call intpro(ibcdo,ibcup,alt(iz),nzinp,varinp,altshft,varshft(iz))


       if (k.ne.0.and.alt(iz).lt.altshft(1))                       &
           varshft(iz)=varinp(1)+k*log((alt(iz)-alt(0))/(altshft(1)-alt(0)))
          
       var(iz)=(1-beta(iz))*varshft(iz)+beta(iz)*vardiff(iz)     

      enddo
      
      var(0)=var(1)

      return
      end

! ===6================================================================72
! ===6================================================================72
 
