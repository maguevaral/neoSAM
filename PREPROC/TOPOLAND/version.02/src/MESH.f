       subroutine MESH (swtopo,swini,lpar,lmes,erad,
     &                  nx,ny,nz,latc,lonc,altc,latn,lonn,topo,
     &                  sx,sy,sz,snx,sny,snz,dxc,dyc,dzc,vc,ibc,
     &                  xn,yn,zn,xc,yc,zc)
     
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! -----------------------------------------------------------------------
!                 Calculation of the mesh characteristics
! -----------------------------------------------------------------------

      implicit none
      
      include 'dim.h'
       
! Input: 
      integer lpar                             ! unit number of the parameter file
      integer lmes                             ! unit number of the message file
      integer swini                            ! initialisation switch
      integer swtopo                           ! reading topography swich
      real erad                                ! earth radius

! Output
      integer nx,ny,nz                         ! number of grid points
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real latn(nym+1,nxm+1)                   ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                   ! longitude at the volume nodes [-180°,180°]
      real xn(nzm+1,nym+1,nxm+1)
      real yn(nzm+1,nym+1,nxm+1)
      real zn(nzm+1,nym+1,nxm+1)               ! volume nodes coordinates
      real xc(0:nzm+1,0:nym+1,0:nxm+1)
      real yc(0:nzm+1,0:nym+1,0:nxm+1)
      real zc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume center coordinates
      real snx(3,nzm,nym,nxm+1)
      real sny(3,nzm,nym+1,nxm)
      real snz(3,nzm+1,nym,nxm)                ! surface * normal of the control volumes
      real sx(nzm,nym,nxm+1)
      real sy(nzm,nym+1,nxm)
      real sz(nzm+1,nym,nxm)                   ! surface of the control volumes
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real dxc(0:nzm+1,0:nym+1,0:nxm+1)
      real dyc(0:nzm+1,0:nym+1,0:nxm+1)
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of he control volumes
      real topo(0:nym+1,0:nxm+1)               ! altitude of the topograhy
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      

! Local

! -----------------------------------------------------------------------


! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------

      if (swini.eq.1) then

!      Mesh generation (calculation of the grid nodes coordinates xn, yn, zn)
!      ---------------
	
        call mesgen (swtopo,lmes,lpar,nx,ny,nz,erad,
     &               xn,yn,zn,latc,lonc,altc,latn,lonn,ibc,topo)


!      Calculation of the mesh characteristics (cell volumes, cell surfaces,...)
!      ---------------------------------------

        call mescha (nx,ny,nz,xn,yn,zn,xc,yc,zc,dxc,dyc,dzc,
     &               sx,sy,sz,snx,sny,snz,vc)


      end if      


! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then
      
      end if


! -----------------------------------------------------------------------
! Last step
! -----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini
      

      return
      end

! ===6=================================================================72
! ===6=================================================================72

      subroutine mesgen (swtopo,lmes,lpar,nx,ny,nz,erad,
     &                   xn,yn,zn,latc,lonc,altc,latn,lonn,ibc,topo)
       
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!                   Calculate or read the mesh points
! -------------------------------------------------------------------------

      implicit none

      include 'dim.h'

!  Input: 
      integer swtopo                           ! reading topography swich
      integer lpar                             ! unit number of the parameter file
      integer lmes                             ! unit number of the message file
      integer nx,ny,nz                         ! number of grid points
      real erad                                ! earth radius

!  Output:
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      real xn(nzm+1,nym+1,nxm+1)
      real yn(nzm+1,nym+1,nxm+1)
      real zn(nzm+1,nym+1,nxm+1)               ! coordinate of the control volumes nodes
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real topo(0:nym+1,0:nxm+1)               ! altitude of the topograhy
      real latn(nym+1,nxm+1)                   ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                   ! longitude at the volume nodes [-180°,180°]

!  Local
      integer ix,iy
      integer ibcsou                           ! boundary condition switch for the south border
      integer ibcnor                           ! boundary condition switch for the north border
      integer ibcwes                           ! boundary condition switch for the west border
      integer ibceas                           ! boundary condition switch for the east border
      integer ibcbot                           ! boundary condition switch for the bottom border
      integer ibctop                           ! boundary condition switch for the top border
      real rlati                               ! latitude of the bottom-left grid corner  [°]
      real rlong                               ! longitude of the bottom-left grid corner  [°]
      
      real dxcart(nxm)
      real dycart(nym)
      real dzcart(nzm)                          ! cartesian space step in X, Y and Z
      character*256 topofile                    ! name of the topography file       
       
! --------------------------------------------------------------------------
	
! Read the input parameter file
! -----------------------------

       call rpmesh (lpar,lmes,nx,ny,nz,
     &              dxcart,dycart,dzcart,rlati,rlong,topofile,
     &              ibcsou,ibcnor,ibcwes,ibceas,ibcbot,ibctop)

	
! Generate the mesh from the parameter file
! -----------------------------------------
       if (index(topofile,'nothing').ne.0..or.swtopo.eq.0) then
        do ix=0,nx+1
        do iy=0,ny+1
         topo(iy,ix)=0.
        end do
        end do         
        call mesdef (lmes,nx,ny,nz,erad,
     &               dxcart,dycart,dzcart,rlati,rlong,topo,
     &               ibcsou,ibcnor,ibcwes,ibceas,ibcbot,ibctop,
     &               xn,yn,zn,latc,lonc,altc,latn,lonn,ibc)        

       end if
       
! Generate the mesh from the parameter file and the topography
! ------------------------------------------------------------    
       if (index(topofile,'.topo').ne.0..and.swtopo.ne.0) then       
        call retopo (lmes,nx,ny,nz,topofile,topo)
        call mesdef (lmes,nx,ny,nz,erad,
     &               dxcart,dycart,dzcart,rlati,rlong,topo,
     &               ibcsou,ibcnor,ibcwes,ibceas,ibcbot,ibctop,
     &               xn,yn,zn,latc,lonc,altc,latn,lonn,ibc)        
       endif
	
       if (index(topofile,'.cdf').ne.0..and.swtopo.ne.0) then
       	call retopocdf (lmes,topofile,topo)
        call mesdef (lmes,nx,ny,nz,erad,
     &               dxcart,dycart,dzcart,rlati,rlong,topo,
     &               ibcsou,ibcnor,ibcwes,ibceas,ibcbot,ibctop,
     &               xn,yn,zn,latc,lonc,altc,latn,lonn,ibc) 
       end if
	
	
	
! Read the mesh coordinates from a file
! -------------------------------------
       if (index(topofile,'.mesh').ne.0..and.swtopo.ne.0) then      
        call remesh (lmes,nx,ny,nz,topofile,xn,yn,zn,latc,lonc,altc,ibc)       
       end if
       
       if (index(topofile,'.topo').ne.0..and.
     &     index(topofile,'.mesh').ne.0..and.
     &     index(topofile,'nothing').ne.0.) then
        write(lmes,'(A)') 
     &   'The name of the topography file must contain:'
        write(lmes,'(A)') 
     &   '".topo" if it is only the topography,'       
        write(lmes,'(A)') 
     &   '".mesh" if it is the complete mesh,'
        write(lmes,'(A)') 
     &   '"nothing" if you want a flat mesh'
        stop 
       end if
              
       return
       end

! ===6=================================================================72
! ===6=================================================================72

      subroutine rpmesh (lpar,lmes,nx,ny,nz,
     &                   dxcart,dycart,dzcart,rlati,rlong,topofile,
     &                   ibcsou,ibcnor,ibcwes,ibceas,ibcbot,ibctop)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!             Read the input parameters for the mesh definition
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer lpar,lmes                        ! parameter and message file unit number

! Output
      integer nx,ny,nz                         ! number of grid points
      integer ibcsou                           ! boundary condition switch for the south border
      integer ibcnor                           ! boundary condition switch for the north border
      integer ibcwes                           ! boundary condition switch for the west border
      integer ibceas                           ! boundary condition switch for the east border
      integer ibcbot                           ! boundary condition switch for the bottom border
      integer ibctop                           ! boundary condition switch for the top border
      real rlati                               ! latitude of the bottom-left grid corner  [°]
      real rlong                               ! longitude of the bottom-left grid corner  [°]
      real dxcart(nxm)
      real dycart(nym)
      real dzcart(nzm)                         ! cartesian space step in X, Y and Z
      character*256 topofile                   ! topography file name

! Local
      integer nr,ix,iy,iz,nsub
      real dr
      character*256 line,name,sub(256)                     

! ----------------------------------------------------------------------
   
       
! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line

       if (index(line,'Grid cell dimensions in X').ne.0) then
        nx=0
 30     read(lpar,*,ERR=40) nr,dr
         nx=nx+nr
         if (nx.gt.nxm) then
          write(lmes,*) 'Error in the number of horizontal levels'
          write(lmes,*) '"nxm" in "dim.h" must be at least:',nx
          stop
         end if        
         do ix=nx-nr+1,nx
          dxcart(ix)=dr
         end do
        go to 30
 40     if (nx.ne.nxm) then
          write(lmes,*) 'The memory dimension is not the optimum'
          write(lmes,*) '"nxm" in "dim.h" must be equal to:',nx
        end if        
       end if
       if (index(line,'Grid cell dimensions in Y').ne.0) then
        ny=0
 50     read(lpar,*,ERR=60) nr,dr
         ny=ny+nr
         if (ny.gt.nym) then
          write(lmes,*) 'Error in the number of horizontal levels'
          write(lmes,*) '"nym" in "dim.h" must be at least:',ny
          stop
         end if        
         do iy=ny-nr+1,ny
          dycart(iy)=dr
         end do
        go to 50
 60     if (ny.ne.nym) then
          write(lmes,*) 'The memory dimension is not the optimum'
          write(lmes,*) '"nym" in "dim.h" must be equal to:',ny
          stop
        end if  
       end if       
       if (index(line,'Grid cell dimensions in Z').ne.0) then
        nz=0
 70     read(lpar,*,ERR=80) nr,dr
         nz=nz+nr       
         if (nz.gt.nzm) then
          write(lmes,*) 'Error in the number of vertical levels'
          write(lmes,*) '"nzm" in "dim.h" must be at least:',nz
          stop
         end if 	 
         do iz=nz-nr+1,nz
          dzcart(iz)=dr
         end do
        go to 70
 80     if (nz.ne.nzm) then
          write(lmes,*) 'The memory dimension is not the optimum'
          write(lmes,*) '"nzm" in "dim.h" must be equal to:',nz
          stop
        end if  
       end if
       if (index(line,'Name of the topography file').ne.0) then
         read(lpar,'(A256)') name
         call ckisub(name,sub,nsub)
         if (nsub.gt.1.or.nsub.le.0) then
          write(lmes,*)'Program stop'
          write(lmes,*)'Error reading the topography file name'
          write(lmes,*)'No spaces must be included in the name'
           stop
         end if
         topofile=sub(1)
       end if
       if (index(line,'Latitude and longitude').ne.0) then
         read(lpar,*) rlati,rlong                       
       end if
       if (index(line,'Boundary conditions').ne.0) then
         read(lpar,*)                      
         read(lpar,*) ibcwes,ibceas,ibcsou,ibcnor,ibcbot,ibctop                       
       end if

      
      go to 10
      
 20   continue

! Data preparation (units...)
! ===========================

!   km -> m
!   -------

      do ix=1,nx
      dxcart(ix)=dxcart(ix)*1000.
      end do
      do iy=1,ny
       dycart(iy)=dycart(iy)*1000.
      end do

            
      rewind(lpar)
      
      return           
      end
    
! ===6=================================================================72
! ===6=================================================================72

      subroutine retopo (lmes,nx,ny,nz,topofile,topo)
       
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!                    Read the topography
! -------------------------------------------------------------------------

      implicit none

      include 'dim.h'

!  Input:
      integer nx,ny,nz               ! number of grid points
      integer lmes                   ! unit number of the messsage file
      character*256 topofile         ! name of the topography file
      
!  Output
      real topo(0:nym+1,0:nxm+1)     ! altitude of the topography at the volume center

!  Local
      integer ltopo                  ! unit number of the topography file
      integer nxr,nyr,ix,iy
      character*256 line
      
! --------------------------------------------------------------------------
	
	
       ltopo=50
       open (unit=ltopo,file=topofile,status='old')
              
 10    read(ltopo,'(A256)') line
        if (index(line,'*').ne.1) go to 10

       read(ltopo,*) nxr,nyr

       if (nx.ne.nxr.or.ny.ne.nyr) then
        write(lmes,*) 
     &    'Error in the number of point of the topography,'
        write(lmes,*) 
     &    'check the topography file and the number points.'
        stop
       end if
       
       do ix=1,nx
       do iy=1,ny
        read(ltopo,*) topo(iy,ix)
       end do
       end do
              do ix=1,nx
        topo(0,ix)=topo(1,ix)
	topo(ny+1,ix)=topo(ny,ix)
       end do
       do iy=1,ny
        topo(iy,0)=topo(iy,1)
	topo(iy,nx+1)=topo(iy,nx)
       end do
       topo(0,0)=(topo(1,0)+topo(0,1))/2.
       topo(0,nx+1)=(topo(1,nx+1)+topo(0,nx))/2.
       topo(ny+1,0)=(topo(ny+1,1)+topo(ny,0))/2.
       topo(ny+1,nx+1)=(topo(ny+1,nx)+topo(ny,nx+1))/2.

       close(ltopo)
              
       return
       end

! ===6=================================================================72
! ===6=================================================================72

      subroutine mesdef (lmes,nx,ny,nz,erad,
     &                   dxcart,dycart,dzcart,rlati,rlong,topo,
     &                   ibcsou,ibcnor,ibcwes,ibceas,ibcbot,ibctop,
     &                   xn,yn,zn,latc,lonc,altc,latn,lonn,ibc)
           
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!                       Default mesh preparation
! -------------------------------------------------------------------------

      implicit none

      include 'dim.h'

!  Input
      integer nx,ny,nz                         ! number of grid points
      integer lmes                             ! unit number of the messsage file
      integer ibcsou                           ! boundary condition switch for the south border
      integer ibcnor                           ! boundary condition switch for the north border
      integer ibcwes                           ! boundary condition switch for the west border
      integer ibceas                           ! boundary condition switch for the east border
      integer ibcbot                           ! boundary condition switch for the bottom border
      integer ibctop                           ! boundary condition switch for the top border
      real erad                                ! earth radius
      real dxcart(nx)
      real dycart(ny)
      real dzcart(nz)                          ! cartesian space step in X, Y and Z
      real rlati                               ! latitude of the bottom-left grid corner  [°]
      real rlong                               ! longitude of the bottom-left grid corner  [°]
      real topo(0:ny+1,0:nx+1)                 ! altitude of the conrol volume center

!  Output:
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      real xn(nzm+1,nym+1,nxm+1)
      real yn(nzm+1,nym+1,nxm+1)
      real zn(nzm+1,nym+1,nxm+1)               ! coordinate of the volume nodes
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real latn(nym+1,nxm+1)                   ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                   ! longitude at the volume nodes [-180°,180°]

!  Local:
      integer ix,iy,iz
      integer ix0,iy0,ix1,iy1
      integer nzconst
      real dx,dy
      real xlocal,ylocal
      real f00,f01,f10,f11
      real zconst,zavg
      real dlat(nxm)
      real dlon(nym+1,nxm)
      real pi 
      parameter (pi=3.1415926535897932384626433832795) 


! --------------------------------------------------------------------------

!     Calculation of the volume corner cartesian coordinates
!     ------------------------------------------------------

      do iz=1,nz+1
      do iy=1,ny+1
       xn(iz,iy,1)=0.
       do ix=1,nx
        xn(iz,iy,ix+1)=xn(iz,iy,ix)+dxcart(ix)
       end do
      end do  ! iy
      end do  ! iz

      do iz=1,nz+1
      do ix=1,nx+1
       yn(iz,1,ix)=0.
       do iy=1,ny
        yn(iz,iy+1,ix)=yn(iz,iy,ix)+dycart(iy)
       end do
      end do  ! ix
      end do  ! iz

      do iy=1,ny+1
      do ix=1,nx+1
       zn(1,iy,ix)=0.
       do iz=1,nz
        zn(iz+1,iy,ix)=zn(iz,iy,ix)+dzcart(iz)
       end do
      end do  ! ix
      end do  ! iy


!    Topography interpolation (center -> corners)
!    --------------------------------------------
       
      do ix=1,nx+1
      do iy=1,ny+1

       ix0=max(1,ix-1)
       ix1=min(nx,ix)
       iy0=max(1,iy-1)
       iy1=min(ny,iy)
	       
csurf        s00=dxcart(ix-1)*dycart(iy-1)/4.
csurf        s10=dxcart(ix)*dycart(iy-1)/4.
csurf        s01=dxcart(ix-1)*dycart(iy)/4.
csurf        s11=dxcart(ix)*dycart(iy)/4.
csurf        stot=s00+s10+s01+s11
csurf        f00=s00/stot
csurf        f10=s10/stot
csurf        f01=s01/stot
csurf        f11=s11/stot
        
       dx=(dxcart(ix0)+dxcart(ix1))/2.
       dy=(dycart(iy0)+dycart(iy1))/2.
       xlocal=dxcart(ix0)/2.
       ylocal=dycart(iy1)/2.
       f00=(dx-xlocal)*(dy-ylocal)/dx/dy
       f10=xlocal*(dy-ylocal)/dx/dy
       f01=(dx-xlocal)*ylocal/dx/dy
       f11=xlocal*ylocal/dx/dy

       zn(1,iy,ix)=f00*topo(iy0,ix0)+f10*topo(iy0,ix1)
     &            +f01*topo(iy1,ix0)+f11*topo(iy1,ix1)        
     
      end do
      end do
       

!    Calculation of the mesh deformation
!    -----------------------------------

      do iy=1,ny+1
      do ix=1,nx+1
       nzconst=max(nz,2)
!!      nzconst=max(nz+1-ndamp,2)
       zconst=zn(nzconst,1,1)
       do iz=2,nzconst
        if (zconst.ne.0.) then
         zn(iz,iy,ix)=zn(1,iy,ix)
     &               +zn(iz,iy,ix)*(zconst-zn(1,iy,ix))/zconst
        else
         write (lmes,*) 'Mesh definition problems'
         write (lmes,*) 'grid point altitude are zero'
         stop
        end if
       end do
      end do
      end do


!    Calculation of the altitude of the cell
!    ---------------------------------------
      do ix=1,nx
      do iy=1,ny
       do iz=1,nz
        altc(iz,iy,ix)=(zn(iz,iy,ix)+zn(iz,iy+1,ix+1)
     &                 +zn(iz,iy+1,ix)+zn(iz,iy,ix+1)
     &                 +zn(iz+1,iy,ix)+zn(iz+1,iy+1,ix+1)
     &                 +zn(iz+1,iy+1,ix)+zn(iz+1,iy,ix+1))/8.
       end do
       iz=0
       altc(iz,iy,ix)=(zn(iz+1,iy,ix)+zn(iz+1,iy+1,ix+1)
     &                +zn(iz+1,iy+1,ix)+zn(iz+1,iy,ix+1))/4.
       iz=nz+1
       zavg=(zn(iz,iy,ix)+zn(iz,iy+1,ix+1)
     &        +zn(iz,iy+1,ix)+zn(iz,iy,ix+1))/4.
       altc(iz,iy,ix)=zavg+abs((zavg-altc(nz,iy,ix)))
      end do 
      end do

      do iz=0,nz+1
      do ix=1,nx
       altc(iz,0,ix)=altc(iz,1,ix)
       altc(iz,ny+1,ix)=altc(iz,ny,ix)
      end do
      end do
      do iz=0,nz+1
      do iy=1,ny
       altc(iz,iy,0)=altc(iz,iy,1)
       altc(iz,iy,nx+1)=altc(iz,iy,nx)
      end do
      end do
      do iz=0,nz+1
       altc(iz,0,0)=altc(iz,1,1)
       altc(iz,0,nx+1)=altc(iz,1,nx)
       altc(iz,ny+1,0)=altc(iz,ny,1)
       altc(iz,ny+1,nx+1)=altc(iz,ny,nx)
      end do
       
     
!   Latitude and longitude at the volume center
!   -------------------------------------------
       
      do iy=1,ny
       dlat(iy)=dycart(iy)/erad*360./2./pi
      end do ! iy

      do ix=1,nx+1
       latn(1,ix)=rlati
       do iy=2,ny+1
        latn(iy,ix)=latn(iy-1,ix)+dlat(iy-1)
       end do ! iy
      end do ! ix

      do ix=1,nx
       latc(0,ix)=rlati-dlat(1)/2.
       latc(1,ix)=rlati+dlat(1)/2.
       do iy=2,ny
        latc(iy,ix)=latc(iy-1,ix)+(dlat(iy-1)+dlat(iy))/2.
       end do ! iy
       latc(ny+1,ix)=latc(ny,ix)+dlat(ny)
      end do ! ix
      do iy=0,ny+1
       latc(iy,0)=latc(iy,1)
       latc(iy,nx+1)=latc(iy,nx)
      end do
       

      do ix=1,nx
      do iy=1,ny+1
       dlon(iy,ix)=dxcart(ix)
     &           /cos((latn(iy,ix+1)+latn(iy,ix)/2.)*2.*pi/360.)
     &           /erad*360./2./pi
      end do ! iy
      end do ! ix

      do iy=1,ny+1
       lonn(iy,1)=rlong
       do ix=2,nx+1
        lonn(iy,ix)=lonn(iy,ix-1)+(dlon(iy,ix-1)+dlon(iy,ix))/2.
       end do ! iy
      end do ! ix

      do ix=1,nx
      do iy=1,ny
       dlon(iy,ix)=dxcart(ix)/cos(latc(iy,ix)*2.*pi/360.)
     &                       /erad*360./2./pi
      end do ! iy
      end do ! ix

      do iy=1,ny
       lonc(iy,0)=rlong-dlon(iy,1)/2.
       lonc(iy,1)=rlong+dlon(iy,1)/2.
       do ix=2,nx
        lonc(iy,ix)=lonc(iy,ix-1)+(dlon(iy,ix-1)+dlon(iy,ix))/2.
       end do ! iy
       lonc(iy,nx+1)=lonc(iy,nx)+dlon(iy,nx)
      end do ! ix
      do ix=0,nx+1
       lonc(0,ix)=lonc(1,ix)
       lonc(ny+1,ix)=lonc(ny,ix)
      end do

      do iy=1,ny+1
      do ix=1,nx+1
       if (lonn(iy,ix).lt.-180.) lonn(iy,ix)=lonn(iy,ix)+360. 
       if (lonn(iy,ix).gt.180.) lonn(iy,ix)=lonn(iy,ix)-360.
      end do
      end do

      do iy=0,ny+1
      do ix=0,nx+1
       if (lonc(iy,ix).lt.-180.) lonc(iy,ix)=lonc(iy,ix)+360. 
       if (lonc(iy,ix).gt.180.) lonc(iy,ix)=lonc(iy,ix)-360.
      end do
      end do


    
!    Attribute the boundary condition switch
!    ---------------------------------------

!     Initialisation
      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1
       ibc(iz,iy,ix)=0
      end do
      end do
      end do

!     Boundary in X        
      do iy=0,ny+1
      do iz=0,nz+1
        ix=0
        ibc(iz,iy,ix)=ibcwes
        ix=nx+1
        ibc(iz,iy,ix)=ibceas 
      end do
      end do
  
!     Boundary in Y     
      do ix=0,nx+1
      do iz=0,nz+1
        iy=0
        ibc(iz,iy,ix)=ibcsou
        iy=ny+1
        ibc(iz,iy,ix)=ibcnor
      end do
      end do

!     Boundary un Z       
      do ix=0,nx+1
      do iy=0,ny+1
        iz=0
        ibc(iz,iy,ix)=ibcbot
        iz=nz+1
	ibc(iz,iy,ix)=ibctop
      end do
      end do
       
                
      return
      end
                      
! ===6=================================================================72
! ===6=================================================================72

      subroutine remesh (lmes,nx,ny,nz,topofile,xn,yn,zn,latc,lonc,
     &                   altc,ibc)
       
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!                      Read the mesh points
! -------------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer lmes                             ! messsage file unit number 
      integer nx,ny,nz                         ! number of grid points
      character*256 topofile                   ! name of the mesh file

! Output
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      real xn(nzm+1,nym+1,nxm+1)
      real yn(nzm+1,nym+1,nxm+1)
      real zn(nzm+1,nym+1,nxm+1)               ! coordinates of the volume nodes
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center

! Local
      integer ltopo                            ! topography file unit number       
      integer ix,iy,iz
      integer ixr,iyr,izr,nxr,nyr,nzr
      character*256 line

! --------------------------------------------------------------------------

! Write the mesh nodes
! --------------------

       ltopo=50
       open (unit=ltopo,file=topofile,status='old')

 10    read(ltopo,'(A256)') line
        if (index(line,'*').ne.1) go to 10
 
       read(ltopo,*) nxr,nyr,nzr

       if (nx.ne.nxr.or.ny.ne.nyr.or.nz.ne.nzr) then
        write(lmes,*) 
     &    'Error in the number of mesh cells,'
        write(lmes,*) 
     &    'check the mesh file and the number cells.'
        stop
       end if

       do ix=1,nx+1
       do iy=1,ny+1
       do iz=1,nz+1
        read(ltopo,*) ixr,iyr,izr,
     &                xn(izr,iyr,ixr),yn(izr,iyr,ixr),zn(izr,iyr,ixr)
       end do
       end do
       end do
       do ix=1,nx
       do iy=1,ny
       do iz=1,nz
        read(ltopo,*) ixr,iyr,izr,altc(izr,iyr,ixr)
       end do
       end do
       end do
       do ix=1,nx
       do iy=1,ny
        read(ltopo,*) ixr,iyr,latc(iyr,ixr),lonc(iyr,ixr)
       end do
       end do
       do ix=1,nx
       do iy=1,ny
       do iz=1,nz
        read(ltopo,*) ixr,iyr,izr,ibc(izr,iyr,ixr)
       end do
       end do
       end do
              
       close(ltopo)
       
       return
       end

! ===6=================================================================72
! ===6=================================================================72

      subroutine mescha (nx,ny,nz,xn,yn,zn,xc,yc,zc,dxc,dyc,dzc,
     &                   sx,sy,sz,snx,sny,snz,vc)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!                Calculation of the mesh characteristics
! -------------------------------------------------------------------------

      implicit none

      include 'dim.h'

!  Input:        
      integer nx,ny,nz                    ! number of grid points
      real xn(nzm+1,nym+1,nxm+1)          ! coordinate of the volume nodes
      real yn(nzm+1,nym+1,nxm+1)
      real zn(nzm+1,nym+1,nxm+1)

!  Output:
      real snx(3,nzm,nym,nxm+1)           ! components of the normal*surface of the volume
      real sny(3,nzm,nym+1,nxm)
      real snz(3,nzm+1,nym,nxm)
      real sx(nzm,nym,nxm+1)              ! surface of the control volumes
      real sy(nzm,nym+1,nxm)
      real sz(nzm+1,nym,nxm)
      real vc(0:nzm+1,0:nym+1,0:nxm+1)    ! volume of the control volumes
      real dxc(0:nzm+1,0:nym+1,0:nxm+1)   ! space step of the control volumes
      real dyc(0:nzm+1,0:nym+1,0:nxm+1)
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)
      real xc(0:nzm+1,0:nym+1,0:nxm+1)    ! coordinate of the volume centers
      real yc(0:nzm+1,0:nym+1,0:nxm+1)
      real zc(0:nzm+1,0:nym+1,0:nxm+1)

!  Local
       
! --------------------------------------------------------------------------


!     Calculation of the coordinate at the center of the cells
!     --------------------------------------------------------

       call cencoo (nx,ny,nz,xn,yn,zn,xc,yc,zc)
       
!     Calculation of the space step at the center of the volume
!     ---------------------------------------------------------

       call spaste (nx,ny,nz,xn,yn,zn,dxc,dyc,dzc)
       
       
!     Calculation of the volumes
!     ---------------------------

       call volume (nx,ny,nz,xn,yn,zn,vc)

!     Calculation of the surfaces and the normal
!     ------------------------------------------

       call surfac (nx,ny,nz,xn,yn,zn,sx,sy,sz,snx,sny,snz)
                      
      return
      end

! ===6=================================================================72
! ===6=================================================================72

      subroutine spaste (nx,ny,nz,xn,yn,zn,dxc,dyc,dzc)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!       Calculation of the space step at the center of the volume
! -------------------------------------------------------------------------

      implicit none

      include 'dim.h'

!  Input:        
      integer nx,ny,nz                    ! number of grid points
      real xn(nzm+1,nym+1,nxm+1)          ! coordinate of the volume nodes
      real yn(nzm+1,nym+1,nxm+1)
      real zn(nzm+1,nym+1,nxm+1)

!  Output:
      real dxc(0:nzm+1,0:nym+1,0:nxm+1)   ! space step of the control volumes
      real dyc(0:nzm+1,0:nym+1,0:nxm+1)
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)

! Local     
      integer ix,iy,iz       
      real zsup,zinf,ysup,yinf,xsup,xinf
       
! --------------------------------------------------------------------------

       do iy=1,ny
       do ix=1,nx
       do iz=1,nz
        zsup=(zn(iz+1,iy,ix)+zn(iz+1,iy+1,ix+1)
     &       +zn(iz+1,iy+1,ix)+zn(iz+1,iy,ix+1))/4.
        zinf=(zn(iz,iy,ix)+zn(iz,iy+1,ix+1)
     &       +zn(iz,iy+1,ix)+zn(iz,iy,ix+1))/4.
         dzc(iz,iy,ix)=zsup-zinf
        end do
       end do
       end do

       do iy=1,ny
       do ix=1,nx
       do iz=1,nz
        ysup=(yn(iz,iy+1,ix)+yn(iz+1,iy+1,ix+1)
     &       +yn(iz+1,iy+1,ix)+yn(iz,iy+1,ix+1))/4.
        yinf=(yn(iz,iy,ix)+yn(iz+1,iy,ix+1)
     &       +yn(iz+1,iy,ix)+yn(iz,iy,ix+1))/4.
        dyc(iz,iy,ix)=ysup-yinf
       end do
       end do
       end do

       do iy=1,ny
       do ix=1,nx
       do iz=1,nz
        xsup=(xn(iz,iy,ix+1)+xn(iz+1,iy+1,ix+1)
     &       +xn(iz+1,iy,ix+1)+xn(iz,iy+1,ix+1))/4.
        xinf=(xn(iz,iy,ix)+xn(iz+1,iy+1,ix)
     &       +xn(iz+1,iy,ix)+xn(iz,iy+1,ix))/4.
        dxc(iz,iy,ix)=xsup-xinf
       end do
       end do
       end do

       call filbor(nx,ny,nz,dxc)                    
       call filbor(nx,ny,nz,dyc)                    
       call filbor(nx,ny,nz,dzc)                    
                    
       return
       end

! ===6=================================================================72
! ===6=================================================================72

      subroutine volume (nx,ny,nz,xn,yn,zn,vc)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!                Calculation of the volume of the cells
! -------------------------------------------------------------------------
!
!
!                     8                7
!                     +---------------+ 
!                    /|              /|
!                   / |             / |
!                  /  |            /  |
!                 /   |           /   |
!   ix,iy,iz+1 5 /    |        6 /    |
!               +---------------+     |
!               |     |         |     |
!               |     +---------|-----+
!               |    /4         |    /3
!               |   /ix,iy+1,iz |   /
!               |  /            |  /
!               | /             | /
!               |/              |/
!               +---------------+
!               1                2
!           ix,iy,iz          ix+1,iy,iz
!
! --------------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz                    ! number of grid points
      real xn(nzm+1,nym+1,nxm+1)          ! coordinate of the volume nodes
      real yn(nzm+1,nym+1,nxm+1)
      real zn(nzm+1,nym+1,nxm+1)

! Output
       real vc(0:nzm+1,0:nym+1,0:nxm+1)

! Local
      integer ix,iy,iz,i
      real xtmp(8),ytmp(8),ztmp(8)
      real ixv(8),iyv(8),izv(8)

! --------------------------------------------------------------------------
       
       do iy=1,ny
       do ix=1,nx
       do iz=1,nz

        ixv(1)=ix
        iyv(1)=iy
        izv(1)=iz

        ixv(2)=ix+1
        iyv(2)=iy
        izv(2)=iz
        
        ixv(3)=ix+1
        iyv(3)=iy+1
        izv(3)=iz

        ixv(4)=ix
        iyv(4)=iy+1
        izv(4)=iz

        ixv(5)=ix
        iyv(5)=iy
        izv(5)=iz+1

        ixv(6)=ix+1
        iyv(6)=iy
        izv(6)=iz+1

        ixv(7)=ix+1
        iyv(7)=iy+1
        izv(7)=iz+1

        ixv(8)=ix
        iyv(8)=iy+1
        izv(8)=iz+1
                 
        do i=1,8
         xtmp(i)=xn(izv(i),iyv(i),ixv(i))
         ytmp(i)=yn(izv(i),iyv(i),ixv(i))
         ztmp(i)=zn(izv(i),iyv(i),ixv(i))
        end do
       
        call volloc(xtmp,ytmp,ztmp,vc(iz,iy,ix))
                
       end do
       end do
       end do

       call filbor(nx,ny,nz,vc)                    
                       
      return
      end

! ===6=================================================================72
! ===6=================================================================72

      subroutine surfac (nx,ny,nz,xn,yn,zn,sx,sy,sz,snx,sny,snz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!                Calculation of the surface of the volume
! -------------------------------------------------------------------------
! 
!                   3 +
!                    /|
!                   / |
!                  /  |
!                 /   |
!                /    |         
!             4 +---------------+
!               |2    |        3|
!               |   2 +---------|-----+
!               |    /4         |    /3
!               |   /           |   /
!               |  /            |  /
!               | /             | /
!               |/1            4|/
!             1 +---------------+
!               1               2
!
!
! ---------------------------------------------------------------------------
!
!  Input: - xn,yn,zn: coordinate of the volume nodes
!
!  Output: - snx,sny,snz: components of the normal*surface of the volume
!          - sx,sy,sz   : surface of the control volumes
!
! --------------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer nx,ny,nz           ! number of grid points
      real xn(nzm+1,nym+1,nxm+1) ! coordinate of the volume nodes
      real yn(nzm+1,nym+1,nxm+1)
      real zn(nzm+1,nym+1,nxm+1)

!  Output:
      real snx(3,nzm,nym,nxm+1)  ! components of the normal*surface of the volume
      real sny(3,nzm,nym+1,nxm)
      real snz(3,nzm+1,nym,nxm)
      real sx(nzm,nym,nxm+1)     ! surface of the control volumes
      real sy(nzm,nym+1,nxm)
      real sz(nzm+1,nym,nxm)

! Local
       integer ix,iy,iz,i
       real xtmp(8),ytmp(8),ztmp(8)
       real stmp,sntmp(3)
       real ixs(4),iys(4),izs(4)

! --------------------------------------------------------------------------


! Calculation of the surface in X-direction
! -----------------------------------------

       do iy=1,ny
       do iz=1,nz
       do ix=1,nx+1
       
        ixs(1)=ix
        iys(1)=iy
        izs(1)=iz

        ixs(2)=ix
        iys(2)=iy+1
        izs(2)=iz      

        ixs(3)=ix
        iys(3)=iy+1
        izs(3)=iz+1

        ixs(4)=ix
        iys(4)=iy
        izs(4)=iz+1

        do i=1,4
         xtmp(i)=xn(izs(i),iys(i),ixs(i))
         ytmp(i)=yn(izs(i),iys(i),ixs(i))
         ztmp(i)=zn(izs(i),iys(i),ixs(i))
        end do
        

        call surloc (xtmp,ytmp,ztmp,stmp,sntmp)
 
        sx(iz,iy,ix)=stmp      
        snx(1,iz,iy,ix)=sntmp(1)
        snx(2,iz,iy,ix)=sntmp(2)
        snx(3,iz,iy,ix)=sntmp(3)      

       end do
       end do 
       end do 

! Calculation of the surface in Y-direction
! -----------------------------------------

       do iz=1,nz
       do ix=1,nx
       do iy=1,ny+1
       
        ixs(1)=ix
        iys(1)=iy
        izs(1)=iz

        ixs(2)=ix
        iys(2)=iy
        izs(2)=iz+1      

        ixs(3)=ix+1
        iys(3)=iy
        izs(3)=iz+1

        ixs(4)=ix+1
        iys(4)=iy
        izs(4)=iz

        do i=1,4
         xtmp(i)=xn(izs(i),iys(i),ixs(i))
         ytmp(i)=yn(izs(i),iys(i),ixs(i))
         ztmp(i)=zn(izs(i),iys(i),ixs(i))
        end do
        
        call surloc (xtmp,ytmp,ztmp,stmp,sntmp)

        sy(iz,iy,ix)=stmp
        sny(1,iz,iy,ix)=sntmp(1)
        sny(2,iz,iy,ix)=sntmp(2)
        sny(3,iz,iy,ix)=sntmp(3)      
          
       end do
       end do 
       end do 

! Calculation of the surface in Z-direction
! -----------------------------------------

       do ix=1,nx
       do iy=1,ny
       do iz=1,nz+1
              
        ixs(1)=ix
        iys(1)=iy
        izs(1)=iz

        ixs(2)=ix+1
        iys(2)=iy
        izs(2)=iz      

        ixs(3)=ix+1
        iys(3)=iy+1
        izs(3)=iz

        ixs(4)=ix
        iys(4)=iy+1
        izs(4)=iz

        do i=1,4
         xtmp(i)=xn(izs(i),iys(i),ixs(i))
         ytmp(i)=yn(izs(i),iys(i),ixs(i))
         ztmp(i)=zn(izs(i),iys(i),ixs(i))
        end do
        

        call surloc (xtmp,ytmp,ztmp,stmp,sntmp)

        sz(iz,iy,ix)=stmp
        snz(1,iz,iy,ix)=sntmp(1)
        snz(2,iz,iy,ix)=sntmp(2)
        snz(3,iz,iy,ix)=sntmp(3)      

       end do
       end do 
       end do
                
       return
       end
 
! ===6=================================================================72
! ===6=================================================================72

      subroutine cencoo (nx,ny,nz,xn,yn,zn,xc,yc,zc)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!            Calculation of the coordinate at the volume center
! -------------------------------------------------------------------------

      implicit none

      include 'dim.h'

!  Input:        
      integer nx,ny,nz                   ! number of grid points
      real xn(nzm+1,nym+1,nxm+1)         ! coordinate of the volume nodes
      real yn(nzm+1,nym+1,nxm+1)
      real zn(nzm+1,nym+1,nxm+1)

!  Output:
      real xc(0:nzm+1,0:nym+1,0:nxm+1)   ! coordinate of the volume centers
      real yc(0:nzm+1,0:nym+1,0:nxm+1)
      real zc(0:nzm+1,0:nym+1,0:nxm+1)

! Local      
      integer ix,iy,iz

! --------------------------------------------------------------------------

       do iy=1,ny
       do ix=1,nx
       do iz=1,nz
        xc(iz,iy,ix)=(xn(iz,iy,ix)+xn(iz,iy+1,ix+1)
     &               +xn(iz,iy+1,ix)+xn(iz,iy,ix+1)
     &               +xn(iz+1,iy,ix)+xn(iz+1,iy+1,ix+1)
     &               +xn(iz+1,iy+1,ix)+xn(iz+1,iy,ix+1))/8.
        yc(iz,iy,ix)=(yn(iz,iy,ix)+yn(iz,iy+1,ix+1)
     &               +yn(iz,iy+1,ix)+yn(iz,iy,ix+1)
     &               +yn(iz+1,iy,ix)+yn(iz+1,iy+1,ix+1)
     &               +yn(iz+1,iy+1,ix)+yn(iz+1,iy,ix+1))/8.
        zc(iz,iy,ix)=(zn(iz,iy,ix)+zn(iz,iy+1,ix+1)
     &               +zn(iz,iy+1,ix)+zn(iz,iy,ix+1)
     &               +zn(iz+1,iy,ix)+zn(iz+1,iy+1,ix+1)
     &               +zn(iz+1,iy+1,ix)+zn(iz+1,iy,ix+1))/8.
       end do
       end do 
       end do 
                       
      return
      end
       
! ===6=================================================================72
! ===6=================================================================72

      subroutine volloc(xn,yn,zn,voltot)
      
! -------------------------------------------------------------------------
!                      Calculation of the volume
! -------------------------------------------------------------------------
!                     8                7
!                     +---------------+ 
!                    /|              /|
!                   / |             / |
!                  /  |            /  |
!                 /   |           /   |
!              5 /    |        6 /    |
!               +---------------+     |
!               |     |         |     |
!               |     +---------|-----+
!               |    /4         |    /3
!               |   /           |   /
!               |  /            |  /
!               | /             | /
!               |/              |/
!               +---------------+
!               1               2
!
! ---------------------------------------------------------------------------

      implicit none

! Input
      real xn(8),yn(8),zn(8)         ! coordinate of the volume nodes

! Output
      real voltot                    ! volume of the control volume
      
!Local
      real xl1,yl1,zl1,xl2,yl2,zl2,curlx,curly,curlz
      real vol1,vol2,vol3,vol4,vol5,vol6
      real alfa,beta,gama      
!----------------------------------------------------------------      

!First volume calculation
!------------------------

!     Calculation of the coordinate of the 2 vectors of the surface

       xl1=xn(4)-xn(8)
       yl1=yn(4)-yn(8)
       zl1=zn(4)-zn(8)

       xl2=xn(7)-xn(8)
       yl2=yn(7)-yn(8)
       zl2=zn(7)-zn(8)

!     Calculation of the curl of the 2 vectors

       curlx=yl1*zl2-zl1*yl2
       curly=zl1*xl2-xl1*zl2
       curlz=xl1*yl2-yl1*xl2
      
!     Calculation of the middle point

       alfa=xn(6)-xn(8)
       beta=yn(6)-yn(8)
       gama=zn(6)-zn(8)             
      
!     Calculation of the volume

	vol1=abs((alfa*curlx+beta*curly+gama*curlz))/6.		      
      
      
!Second volume calculation
!------------------------

!     Calculation of the coordinate of the 2 vectors of the surface

       xl1=xn(5)-xn(8)
       yl1=yn(5)-yn(8)
       zl1=zn(5)-zn(8)

       xl2=xn(6)-xn(8)
       yl2=yn(6)-yn(8)
       zl2=zn(6)-zn(8)

!     Calculation of the curl of the 2 vectors

       curlx=yl1*zl2-zl1*yl2
       curly=zl1*xl2-xl1*zl2
       curlz=xl1*yl2-yl1*xl2      
      
!     Calculation of the middle point

       alfa=xn(4)-xn(8)
       beta=yn(4)-yn(8)
       gama=zn(4)-zn(8)             
      
!     Calculation of the volume

	vol2=abs((alfa*curlx+beta*curly+gama*curlz))/6.
	
!Third volume calculation
!------------------------

!     Calculation of the coordinate of the 2 vectors of the surface

       xl1=xn(4)-xn(3)
       yl1=yn(4)-yn(3)
       zl1=zn(4)-zn(3)

       xl2=xn(6)-xn(3)
       yl2=yn(6)-yn(3)
       zl2=zn(6)-zn(3)

!     Calculation of the curl of the 2 vectors

       curlx=yl1*zl2-zl1*yl2
       curly=zl1*xl2-xl1*zl2
       curlz=xl1*yl2-yl1*xl2      
      
!     Calculation of the middle point

       alfa=xn(7)-xn(3)
       beta=yn(7)-yn(3)
       gama=zn(7)-zn(3)             
      
!     Calculation of the volume

	vol3=abs((alfa*curlx+beta*curly+gama*curlz))/6.
	
!Fourth volume calculation
!------------------------

!     Calculation of the coordinate of the 2 vectors of the surface

       xl1=xn(1)-xn(5)
       yl1=yn(1)-yn(5)
       zl1=zn(1)-zn(5)

       xl2=xn(6)-xn(5)
       yl2=yn(6)-yn(5)
       zl2=zn(6)-zn(5)

!     Calculation of the curl of the 2 vectors

       curlx=yl1*zl2-zl1*yl2
       curly=zl1*xl2-xl1*zl2
       curlz=xl1*yl2-yl1*xl2      
      
!     Calculation of the middle point

       alfa=xn(4)-xn(5)
       beta=yn(4)-yn(5)
       gama=zn(4)-zn(5)             
      
!     Calculation of the volume

	vol4=abs((alfa*curlx+beta*curly+gama*curlz))/6.						    
      
!Fifth volume calculation
!------------------------

!     Calculation of the coordinate of the 2 vectors of the surface

       xl1=xn(1)-xn(2)
       yl1=yn(1)-yn(2)
       zl1=zn(1)-zn(2)

       xl2=xn(6)-xn(2)
       yl2=yn(6)-yn(2)
       zl2=zn(6)-zn(2)

!     Calculation of the curl of the 2 vectors

       curlx=yl1*zl2-zl1*yl2
       curly=zl1*xl2-xl1*zl2
       curlz=xl1*yl2-yl1*xl2      
      
!     Calculation of the middle point

       alfa=xn(4)-xn(2)
       beta=yn(4)-yn(2)
       gama=zn(4)-zn(2)             
      
!     Calculation of the volume

	vol5=abs(alfa*curlx+beta*curly+gama*curlz)/6.
	
!Sixth volume calculation
!------------------------

!     Calculation of the coordinate of the 2 vectors of the surface

       xl1=xn(4)-xn(2)
       yl1=yn(4)-yn(2)
       zl1=zn(4)-zn(2)

       xl2=xn(3)-xn(2)
       yl2=yn(3)-yn(2)
       zl2=zn(3)-zn(2)

!     Calculation of the curl of the 2 vectors

       curlx=yl1*zl2-zl1*yl2
       curly=zl1*xl2-xl1*zl2
       curlz=xl1*yl2-yl1*xl2      
      
!     Calculation of the middle point

       alfa=xn(6)-xn(2)
       beta=yn(6)-yn(2)
       gama=zn(6)-zn(2)             
      
!     Calculation of the volume

	vol6=abs(alfa*curlx+beta*curly+gama*curlz)/6.	
	
!Calculation of the total volume

	voltot=vol1+vol2+vol3+vol4+vol5+vol6
			      
      return
      end

! ===6=================================================================72
! ===6=================================================================72

      subroutine surloc (xn,yn,zn,surf,snor)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! --------------------------------------------------------------------
!             Calculation of the surface for 4 points
! --------------------------------------------------------------------
!
!                  3           4
!                   +---------+
!                   |         |
!                   |         |
!                   |         |
!                   +---------+
!                  2           1
!
! -------------------------------------------------------------------------

      implicit none

! Input       
      real xn(4),yn(4),zn(4)             ! coordinate of the four points

! Output
      real surf                          ! surface
      real snor(3)                       ! normale*surface

! Local
      real xl1,yl1,zl1,xl2,yl2,zl2,curlx,curly,curlz
       
! -------------------------------------------------------------------------


!     Calculation of the coordinate of the 2 vectors of the surface

       xl1=xn(3)-xn(1)
       yl1=yn(3)-yn(1)
       zl1=zn(3)-zn(1)

       xl2=xn(4)-xn(2)
       yl2=yn(4)-yn(2)
       zl2=zn(4)-zn(2)

!     Calculation of the curl of the 2 vectors

       curlx=yl1*zl2-zl1*yl2
       curly=zl1*xl2-xl1*zl2
       curlz=xl1*yl2-yl1*xl2

!     Calculation of the surface

       surf=((curlx*curlx+curly*curly+curlz*curlz)**.5)/2. 

!     Calculation of the surface*normale

       snor(1)=curlx/2.
       snor(2)=curly/2.
       snor(3)=curlz/2.

      return
      end
              
! ===6=================================================================72
! ===6=================================================================72

      subroutine dsdtdu(s,t,u,ds,dt,du)

      implicit none

        
      real s,t,u
      real ds(8),dt(8),du(8)

!       Derivees partielles des fonctions d'interpolation

        ds(1)=-(1.0-t)*(1.0-u)/8.0
        ds(2)=-ds(1)
        ds(3)=(1.0+t)*(1.0-u)/8.0
        ds(4)=-ds(3)
        ds(5)=-(1.0-t)*(1.0+u)/8.0
        ds(6)=-ds(5)
        ds(7)=(1.0+t)*(1.0+u)/8.0
        ds(8)=-ds(7)
        dt(1)=-(1.0-s)*(1.0-u)/8.0
        dt(2)=-(1.0+s)*(1.0-u)/8.0
        dt(3)=-dt(2)
        dt(4)=-dt(1)
        dt(5)=-(1.0-s)*(1.0+u)/8.0
        dt(6)=-(1.0+s)*(1.0+u)/8.0
        dt(7)=-dt(6)
        dt(8)=-dt(5)
        du(1)=-(1.0-s)*(1.0-t)/8.0
        du(2)=-(1.0+s)*(1.0-t)/8.0
        du(3)=-(1.0+s)*(1.0+t)/8.0
        du(4)=-(1.0-s)*(1.0+t)/8.0
        du(5)=-du(1)
        du(6)=-du(2)
        du(7)=-du(3)
        du(8)=-du(4)
        
      return
      end

! ===6=================================================================72
! ===6=================================================================72

      subroutine pgauss(cloc1,cloc2,cloc3)

      implicit none
        
      real a,b

      real cloc1(48),cloc2(48),cloc3(48)

!       Coordonnees locales de 48 points d'integration

!!        a=0.5d+0
!!        b=0.5d+0
        a=0.5+1.0/((12.0)**0.5)
        b=0.5-1.0/((12.0)**0.5)
        cloc1(1)=0.0
        cloc1(2)=0.0
        cloc1(3)=0.0
        cloc1(4)=0.0
        cloc1(5)=0.0
        cloc1(6)=0.0
        cloc1(7)=0.0
        cloc1(8)=0.0
        cloc1(9)=0.0
        cloc1(10)=0.0
        cloc1(11)=0.0
        cloc1(12)=0.0
        cloc1(13)=0.0
        cloc1(14)=0.0
        cloc1(15)=0.0
        cloc1(16)=0.0
        cloc1(17)=-a
        cloc1(18)=-b
        cloc1(19)=-b
        cloc1(20)=-a
        cloc1(21)=b
        cloc1(22)=a
        cloc1(23)=a
        cloc1(24)=b
        cloc1(25)=b
        cloc1(26)=a
        cloc1(27)=a
        cloc1(28)=b
        cloc1(29)=-a
        cloc1(30)=-b
        cloc1(31)=-b
        cloc1(32)=-a
        cloc1(33)=-a
        cloc1(34)=-b
        cloc1(35)=-b
        cloc1(36)=-a
        cloc1(37)=b
        cloc1(38)=a
        cloc1(39)=a
        cloc1(40)=b
        cloc1(41)=b
        cloc1(42)=a
        cloc1(43)=a
        cloc1(44)=b
        cloc1(45)=-a
        cloc1(46)=-b
        cloc1(47)=-b
        cloc1(48)=-a
        cloc2(1)=-a
        cloc2(2)=-b
        cloc2(3)=-b
        cloc2(4)=-a
        cloc2(5)=b
        cloc2(6)=a
        cloc2(7)=a
        cloc2(8)=b
        cloc2(9)=b
        cloc2(10)=a
        cloc2(11)=a
        cloc2(12)=b
        cloc2(13)=-a
        cloc2(14)=-b
        cloc2(15)=-b
        cloc2(16)=-a
        cloc2(17)=0.0
        cloc2(18)=0.0
        cloc2(19)=0.0
        cloc2(20)=0.0
        cloc2(21)=0.0
        cloc2(22)=0.0
        cloc2(23)=0.0
        cloc2(24)=0.0
        cloc2(25)=0.0
        cloc2(26)=0.0
        cloc2(27)=0.0
        cloc2(28)=0.0
        cloc2(29)=0.0
        cloc2(30)=0.0
        cloc2(31)=0.0
        cloc2(32)=0.0
        cloc2(33)=-a
        cloc2(34)=-a
        cloc2(35)=-b
        cloc2(36)=-b
        cloc2(37)=-a
        cloc2(38)=-a
        cloc2(39)=-b
        cloc2(40)=-b
        cloc2(41)=b
        cloc2(42)=b
        cloc2(43)=a
        cloc2(44)=a
        cloc2(45)=b
        cloc2(46)=b
        cloc2(47)=a
        cloc2(48)=a
        cloc3(1)=-a
        cloc3(2)=-a
        cloc3(3)=-b
        cloc3(4)=-b
        cloc3(5)=-a
        cloc3(6)=-a
        cloc3(7)=-b
        cloc3(8)=-b
        cloc3(9)=b
        cloc3(10)=b
        cloc3(11)=a
        cloc3(12)=a
        cloc3(13)=b
        cloc3(14)=b
        cloc3(15)=a
        cloc3(16)=a
        cloc3(17)=-a
        cloc3(18)=-a
        cloc3(19)=-b
        cloc3(20)=-b
        cloc3(21)=-a
        cloc3(22)=-a
        cloc3(23)=-b
        cloc3(24)=-b
        cloc3(25)=b
        cloc3(26)=b
        cloc3(27)=a
        cloc3(28)=a
        cloc3(29)=b
        cloc3(30)=b
        cloc3(31)=a
        cloc3(32)=a
        cloc3(33)=0.0
        cloc3(34)=0.0
        cloc3(35)=0.0
        cloc3(36)=0.0
        cloc3(37)=0.0
        cloc3(38)=0.0
        cloc3(39)=0.0
        cloc3(40)=0.0
        cloc3(41)=0.0
        cloc3(42)=0.0
        cloc3(43)=0.0
        cloc3(44)=0.0
        cloc3(45)=0.0
        cloc3(46)=0.0
        cloc3(47)=0.0
        cloc3(48)=0.0
        
      return
      end
           
! ===6=================================================================72
! ===6=================================================================72

	subroutine retopocdf(lmes,nfile,topo)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     + readncep.f                                                     +
!     + O. Fuhrer, 22.6.2006                                           +        
!     + LPAS - EPFL - Lausanne - Switzerland                           +
!     + Email: oliver.fuhrer@epfl.ch                                   +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++       
      
! ----------------------------------------------------------------------
!   Read the original topography
! ----------------------------------------------------------------------       
     
      use cdf
      implicit none
      include 'dim.h'
      
      
!Inputs
!------     
	integer lmes
	character*256 nfile                         ! original topography file name

! Outputs
!---------
	real topo(0:nym+1,0:nxm+1)                  ! topography in the original grid
   
 ! Local
!------
	integer nx,ny                                ! number of longitudes,latitudes,in the original topo file
	integer ix,iy
!--------------------------------------------------------
      
!     open NetCDF session
 
      call cdfbegin(nfile,caller='retopo',
     &	create=.false.,readonly=.true.)

!     get dimensions
 
      if (.not.cdfdimyes('x')) then
        print *,'ERROR: x-dimension not found!'
        stop
      endif
 
      if (.not.cdfdimyes('y')) then
        print *,'ERROR: y-dimension not found!'
        stop
      endif
 
 
      call cdfdimget('x',nx)
      call cdfdimget('y',ny)

!     check dimensions
 
      if ( nx.gt.nxm) then
         print *,'ERROR: x-dimensions not large enough!'
         print *,' x max,real =',nxm,nx
         stop
      endif
  
      if ( ny.gt.nym) then
         print *,'ERROR: y-dimensions not large enough!'
         print *,' y max,real =',nym,ny
         stop
      endif
      
    
!     get grid axes

       if (.not.cdfvaryes('x')) then
         print *,'ERROR: x-axe not found!'
         stop
      endif
      
      if (.not.cdfvaryes('y')) then
         print *,'ERROR: y-axe not found!'
         stop
      endif
      
!     get topography 

      call cdfvarget('topo',topo(1:ny,1:nx))
     
	
!     close NetCDF session
 
      call cdfend()

	do ix=0,nx+1
	do iy=0,ny+1
	topo(0,ix)=topo(1,ix)
	topo(ny+1,ix)=topo(ny,ix)
	topo(iy,0)=topo(iy,1)
	topo(iy,nx+1)=topo(iy,nx)
	topo(0,0)=(topo(0,1)+topo(1,0))/2
	topo(ny+1,nx+1)=(topo(ny+1,nx)+topo(ny,nx+1))/2
	enddo
	enddo
      return
      end
      

! ===6=================================================================72
! ===6=================================================================72


