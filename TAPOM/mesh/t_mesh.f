      subroutine mesh (lpar,lmes,ltopo,lmesh,
     &                  nx,ny,nz,sx,sy,sz,snx,sny,snz,dxc,dyc,dzc,vc,
     &                  x,y,z,xc,yc,zc,latc,longc,altic)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c
c -----------------------------------------------------------------------
c                 Calculation of the mesh characteristics
c -----------------------------------------------------------------------
c
c      Input: - lpar : unit number of the parameter file
c             - lmes : unit number of the message file
c             - ltopo: unit number of the topography file
c             - lmesh: unit number of the mesh file
c
c      Output: - nx,ny,nz    : number of grid cells in the 3 directions
c              - sx,sy,sz    : surfaces of the control volumes
c              - snx,sny,snz : suface*normal of the control volumes
c              - dxc,dyc,dzc : space step
c              - vc          : volume
c              - x,y,z       : coordinates of the volume corners
c              - xc,yc,zc    : coordinates of the volume centers
c              - latc        : latitude of the volume centers (ground level)
c              - longc       : longitude of the volume centers (ground level)
c              - altic      : altitude of the volume centers
c
c -----------------------------------------------------------------------

      implicit none

      include 'dim.h'
      
      integer nx,ny,nz,lpar,lmes,lmesh,ltopo
       
      real x,y,z,xc,yc,zc,snx,sny,snz,sx,sy,sz,vc,dxc,dyc,dzc
      real dxcart,dycart,dzcart
      real lati,long,lat,lon,latc,longc,altit,altic,topo
       
      character*100 topofile/'nothing'/ !input topo or mesh file
      character*100 meshfile/'nothing'/ !output mesh file

c -----------------------------------------------------------------------
       
      dimension x(nzm+1,nym+1,nxm+1)
      dimension y(nzm+1,nym+1,nxm+1)
      dimension z(nzm+1,nym+1,nxm+1)
      dimension xc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension yc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension zc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension snx(3,nzm,nym,nxm+1),sny(3,nzm,nym+1,nxm)
      dimension snz(3,nzm+1,nym,nxm)
      dimension sx(nzm,nym,nxm+1),sy(nzm,nym+1,nxm)
      dimension sz(nzm+1,nym,nxm)
      dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension dxc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension dyc(0:nzm+1,0:nym+1,0:nxm+1)
      dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)
      
      dimension dxcart(nxm),dycart(nym),dzcart(nzm)
      
      dimension topo(nym,nxm)
      dimension lat(nym+1,nxm+1),lon(nym+1,nxm+1)
      dimension altit(nzm+1,nym+1,nxm+1)
      dimension latc(nym,nxm),longc(nym,nxm),altic(0:nzm,nym,nxm)
              
c -----------------------------------------------------------------------

c Read the input parameter file
c -----------------------------

      call rpmesh (lpar,lmes,nx,ny,nz,dxcart,dycart,dzcart,lati,long,
     &             meshfile,topofile)

c Mesh generation
c ---------------

      call mesgen (lmes,ltopo,nx,ny,nz,topofile,lati,long,
     &             dxcart,dycart,dzcart,x,y,z,topo,lat,lon)


c Calculation of the mesh characteristics
c ---------------------------------------

      call mescha (nx,ny,nz,x,y,z,lat,lon,xc,yc,zc,dxc,dyc,dzc,topo,
     &             sx,sy,sz,snx,sny,snz,vc,latc,longc,altit,altic)


c Write the mesh file
c -------------------

10    if ((index(meshfile,'.dat').ne.0)) then
         call prmesh (lmesh,nx,ny,nz,meshfile,x,y,z,lat,lon,altit)
      elseif ((index(meshfile,'nothing').eq.0)) then
         call prmeshcdf (meshfile,nx,ny,nz,x,y,z,lat,lon,altit)
      endif
      
      return
      end

c ===6=8===============================================================72
      subroutine calcalt (nx,ny,nz,topo,dzc,lat,lon,altit,
     &                    latc,longc,altic)

      implicit none

      include 'dim.h'

c -- Input:
      integer nx,ny,nz
      real topo(nym,nxm),dzc(0:nzm+1,0:nym+1,0:nxm+1)
      real lat(nym+1,nxm+1),lon(nym+1,nxm+1),altit(nzm+1,nym+1,nxm+1)

c -- Output:
      real latc(nym,nxm),longc(nym,nxm),altic(0:nzm,nym,nxm)

c -- Local:
      integer ix,iy,iz
      real dz/0./,alt

      do ix=1,nx+1
         do iy=1,ny+1
            do iz=1,nz+1
               if (ix.eq.1.and.iy.eq.1) then
                  dz=dz + dzc(iz-1,iy,ix)
                  alt=topo(iy,ix)
               elseif (ix.eq.nx+1.and.iy.eq.1) then
                  dz=dz + dzc(iz-1,iy,nx)
                  alt=topo(iy,nx)
               elseif (ix.eq.1.and.iy.eq.ny+1) then
                  dz=dz + dzc(iz-1,ny,ix)
                  alt=topo(ny,ix)
               elseif (ix.eq.nx+1.and.iy.eq.ny+1) then
                  dz=dz + dzc(iz-1,ny,nx)
                  alt=topo(ny,nx)
               elseif (ix.eq.1) then
                  dz=dz + (dzc(iz-1,iy-1,ix)+dzc(iz-1,iy,ix))/2
                  alt=(topo(iy-1,ix)+topo(iy,ix))/2
               elseif (ix.eq.nx+1) then
                  dz=dz + (dzc(iz-1,iy-1,nx)+dzc(iz-1,iy,nx))/2
                  alt=(topo(iy-1,nx)+topo(iy,nx))/2
               elseif (iy.eq.1) then
                  dz=dz + (dzc(iz-1,iy,ix-1)+dzc(iz-1,iy,ix))/2
                  alt=(topo(iy,ix-1)+topo(iy,ix))/2
               elseif (iy.eq.ny+1) then
                  dz=dz + (dzc(iz-1,ny,ix-1)+dzc(iz-1,ny,ix))/2
                  alt=(topo(ny,ix-1)+topo(ny,ix))/2
               else
                  dz=dz + (dzc(iz-1,iy-1,ix-1)+dzc(iz-1,iy-1,ix)+
     &                 dzc(iz-1,iy,ix-1)+dzc(iz-1,iy,ix))/4
                  alt=(topo(iy-1,ix-1)+topo(iy-1,ix)+
     &                 topo(iy,ix-1)+topo(iy,ix))/4
               endif
               if (iz.eq.1) dz=0 !reinitialised at every iz loop!!
               altit(iz,iy,ix)=alt+dz
            enddo
         enddo
      enddo


c     Calculation of the lat, long and altitude at the centers
c     --------------------------------------------------------

      call cenlla (nx,ny,nz,topo,lat,lon,altit,latc,longc,altic)


      return
      end
c ===6=8===============================================================72

       subroutine rpmesh (lpar,lmes,nx,ny,nz,dxcart,dycart,dzcart,lati,
     &                    long,meshfile,topofile)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c

c ----------------------------------------------------------------------
c             Read the input parameters for the mesh definition
c ----------------------------------------------------------------------
c
c Output: - nx,ny,nz : number of point in X, Y and Z direction
c         - dxcart |
c         - dycart |-> cartesian space step in X, Y and Z
c         - dzcart |
c         - meshfile : name the the mesh file
c         - topofile : name of the topography file
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nx,ny,nz,nr,ix,iy,iz,nsub,lpar,lmes
       
       real dxcart,dycart,dzcart,dr,lati,long

       character*100 topofile,meshfile
       character*100 line,name,sub(100)                     

       dimension dxcart(nxm),dycart(nym),dzcart(nzm)
     
       
c Read the command file
c ---------------------

 10   read(lpar,'(A100)',END=20) line

       if (index(line,'Grid cell dimensions in X').ne.0) then
        nx=0
 30     read(lpar,*,ERR=40) nr,dr
         nx=nx+nr
         if (nx.gt.nxm) then
          write(6,*) 'Error in the number of horizontal levels'
          write(6,*) '"nxm" in "dim.h" must be at least:',nx
          stop
         end if        
         do ix=nx-nr+1,nx
          dxcart(ix)=dr
         end do
        go to 30
 40    end if
       if (index(line,'Grid cell dimensions in Y').ne.0) then
        ny=0
 50     read(lpar,*,ERR=60) nr,dr
         ny=ny+nr
         if (ny.gt.nym) then
          write(6,*) 'Error in the number of horizontal levels'
          write(6,*) '"nym" in "dim.h" must be at least:',ny
          stop
         end if        
         do iy=ny-nr+1,ny
          dycart(iy)=dr
         end do
        go to 50
 60    end if       
       if (index(line,'Grid cell dimensions in Z').ne.0) then
        nz=0
 70     read(lpar,*,ERR=80) nr,dr
         nz=nz+nr
         if (nz.gt.nzm) then
          write(6,*) 'Error in the number of vertical levels'
          write(6,*) '"nzm" in "dim.h" must be at least:',nz
          stop
         end if        
         do iz=nz-nr+1,nz
          dzcart(iz)=dr
         end do
        go to 70
 80    end if
       if (index(line,'Name of the topography file').ne.0) then
         read(lpar,'(A100)') name
         call ckisub(name,sub,nsub)
         if (nsub.gt.1.or.nsub.le.0) then
          write(6,*)'Program stop'
          write(6,*)'Error reading the topography file name'
          write(6,*)'No spaces must be included in the name'
           stop
         end if
         topofile=sub(1)
       end if
       if (index(line,'Name of the output mesh file').ne.0) then
         read(lpar,'(A100)') name
         call ckisub(name,sub,nsub)
         if (nsub.gt.1.or.nsub.le.0) then
          write(6,*)'Program stop'
          write(6,*)'Error reading the output mesh file name'
          write(6,*)'No spaces must be included in the name'
           stop
         end if
         meshfile=sub(1)
       end if
       if (index(line,'Latitude and longitude').ne.0) then
        read(lpar,*) lati,long                
       end if
      
      go to 10
      
 20   continue

      if (topofile.ne.'nothing'.and.topofile.eq.meshfile) then
         write(6,*) 'The names of the mesh file and' 
         write(6,*) 'the topography file are the same.'
         stop
      end if

c Data preparation (units...)
c ===========================

c   km -> m
c   -------

      do ix=1,nx
       dxcart(ix)=dxcart(ix)*1000.
      end do
      do iy=1,ny
       dycart(iy)=dycart(iy)*1000.
      end do
            
      rewind(lpar)
      
      return           
      end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine mesgen (lmes,ltopo,nx,ny,nz,topofile,lati,long,
     &                    dxcart,dycart,dzcart,x,y,z,topo,lat,lon)
       
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ 

c -------------------------------------------------------------------------
c                   Calculate or read the mesh points
c -------------------------------------------------------------------------
c
c  Input: - topofile: name of the topography file
c         - ltopo   : unit number of the topography file
c
c  Output: - x,y,z: coordinate of the control volumes corners
c          - lat  : latitude of the volume corners (ground level)
c          - long : longitude of the volume corners (ground level)
c          - topo : topography
c          - mesh : if a mesh file already exists, mesh = 1
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer lmes,ltopo,nx,ny,nz,ix,iy
       
       real dxcart,dycart,dzcart,x,y,z,topo,lati,long,lat,lon
       
       character*100 topofile

       dimension lat(nym+1,nxm+1),lon(nym+1,nxm+1)
       dimension dxcart(nxm),dycart(nym),dzcart(nzm)
       dimension x(nzm+1,nym+1,nxm+1),y(nzm+1,nym+1,nxm+1)
       dimension z(nzm+1,nym+1,nxm+1)
       
       dimension topo(nym,nxm)
       logical topoexists /.false./
             
c       mesh=0

       if (index(topofile,'.cdf').ne.0.) then
          call remeshcdf (topofile,nx,ny,nz,x,y,z,lat,lon,topo,
     &                    topoexists)
          if (topoexists) then
             call retopocdf (topofile,nx,ny,nz,topo)
             call mesdef (lmes,nx,ny,nz,dxcart,dycart,dzcart,topo,
     &            lati,long,x,y,z,lat,lon) 
          end if
       else if (index(topofile,'nothing').ne.0.) then
          do ix=1,nx
          do iy=1,ny
           topo(ix,iy)=0.
           call mesdef (lmes,nx,ny,nz,dxcart,dycart,dzcart,topo,
     &                  lati,long,x,y,z,lat,lon)
          end do
          end do
       else
          write(lmes,'(A)') 
     &         'The name of the topography file must contain:'     
          write(lmes,'(A)') 
     &         '".cdf" if it is topography in a netcdf file or,'
          write(lmes,'(A)') 
     &         '"nothing" if you want no altitudes'
          stop 
       end if
       
       return
       end
    
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine retopo (lmes,ltopo,nx,ny,topofile,topo)
       
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ 

c -------------------------------------------------------------------------
c                    Read the topography
c -------------------------------------------------------------------------
c
c  Input: - topofile: name of the topography file
c         - ltopo   : unit number of the topography file
c
c  Output: - topo: altitude of the topographie at the volume center
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer lmes,ltopo,nx,ny,nxr,nyr,ix,iy
       
       real topo
              
       character*100 line,topofile
       
       dimension topo(nym,nxm)

       open (unit=ltopo,file=topofile,status='old')
              
 10    read(ltopo,'(A100)') line
        if (index(line,'*').ne.1) go to 10

       read(ltopo,*) nxr,nyr

       if (nxr.lt.nx.or.nyr.lt.ny) then
        print*,'WARNING: number of points of the topography is less'
        print*,'than the number of points of the domain!'
       else if(nxr.gt.nx.or.nyr.lt.ny) then
        print*,'ERROR: number of points of the topography is larger'
        print*,'than the number of points of the domain!'
        print*,'Execution aborted...'
        print*,'--'
        stop
       end if
       
       do ix=1,nx
       do iy=1,ny
        read(ltopo,*) topo(iy,ix)
       end do
       end do

       close(ltopo)
              
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine mesdef (lmes,nx,ny,nz,dxcart,dycart,dzcart,topo,lati,
     &                    long,x,y,z,lat,lon)
       
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ 

c -------------------------------------------------------------------------
c                    Mesh deformation
c -------------------------------------------------------------------------
c
c  Input: - dxcart |
c         - dycart |-> cartesian space step in X, Y and Z
c         - dzcart |
c         - topo: altitude of the conrol volume center
c
c  Output: - x,y,z: coordinate of the mesh points
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nx,ny,nz,ix,iy,iz,lmes
       
       real x,y,z,dxcart,dycart,dzcart,topo,lati,long,lat,lon
       real dx,dy,xlocal,ylocal,f00,f01,f10,f11,zconst,rt,rtmp,pii
       
c --------------------------------------------------------------------------

       dimension dxcart(nxm),dycart(nym),dzcart(nzm),rtmp(nym+1)       
       dimension x(nzm+1,nym+1,nxm+1)
       dimension y(nzm+1,nym+1,nxm+1)
       dimension z(nzm+1,nym+1,nxm+1)
       dimension topo(nym,nxm)
       dimension lat(nym+1,nxm+1),lon(nym+1,nxm+1)

c --------------------------------------------------------------------------

c     Calculation of the volume corner cartesian coordinates
c     ------------------------------------------------------

       do iz=1,nz+1
       do iy=1,ny+1
        x(iz,iy,1)=0.
        do ix=2,nx+1
         x(iz,iy,ix)=x(iz,iy,ix-1)+dxcart(ix-1)
        end do
       end do
       end do

       do iz=1,nz+1
       do ix=1,nx+1
        y(iz,1,ix)=0.
        do iy=2,ny+1
         y(iz,iy,ix)=y(iz,iy-1,ix)+dycart(iy-1)
        end do
       end do
       end do

       do iy=1,ny+1
       do ix=1,nx+1
        z(1,iy,ix)=0.
        do iz=2,nz+1
         z(iz,iy,ix)=z(iz-1,iy,ix)+dzcart(iz-1)
        end do
       end do
       end do
       

c     Topography interpolation (center -> corners)
c     --------------------------------------------

       do ix=2,nx
       do iy=2,ny
  
        dx=(dxcart(ix-1)+dxcart(ix))/2.
        dy=(dycart(iy-1)+dycart(iy))/2.
        xlocal=dxcart(ix-1)/2.
        ylocal=dycart(iy-1)/2.
        f00=(dx-xlocal)*(dy-ylocal)/dx/dy
        f10=xlocal*(dy-ylocal)/dx/dy
        f01=(dx-xlocal)*ylocal/dx/dy
        f11=xlocal*ylocal/dx/dy
        
        z(1,iy,ix)=f00*topo(iy-1,ix-1)+f10*topo(iy-1,ix)
     &            +f01*topo(iy,ix-1)+f11*topo(iy,ix)
     
       end do
       end do
       
       do ix=2,nx   
        dx=(dxcart(ix-1)+dxcart(ix))/2.  
        xlocal=dxcart(ix-1)/2.
        f01=(dx-xlocal)/dx
        f11=xlocal/dx  
        z(1,1,ix)=f01*topo(1,ix-1)+f11*topo(1,ix)
        z(1,ny+1,ix)=f01*topo(ny,ix-1)+f11*topo(ny,ix)
       end do
       
       do iy=2,ny
        dy=(dycart(iy-1)+dycart(iy))/2.
        ylocal=dycart(iy-1)/2.
        f10=(dy-ylocal)/dy
        f11=ylocal/dy        
        z(1,iy,1)=f10*topo(iy-1,1)+f11*topo(iy,1)
        z(1,iy,nx+1)=f10*topo(iy-1,nx)+f11*topo(iy,nx)
       end do
       
       z(1,1,1)=topo(1,1)
       z(1,ny+1,1)=topo(ny,1)
       z(1,1,nx+1)=topo(1,nx)
       z(1,ny+1,nx+1)=topo(ny,nx)
       

c     Calculation of the mesh deformation
c     -----------------------------------

       zconst=z(nz+1,1,1)

       do iy=1,ny+1
       do ix=1,nx+1
       do iz=2,nz+1
         if (zconst.ne.0.) then
          z(iz,iy,ix)=z(1,iy,ix)
     &               +z(iz,iy,ix)*(zconst-z(1,iy,ix))/zconst
         else
          write (lmes,'(A)') 'Mesh definition problems'
          write (lmes,'(A)') 'grid point altitude are zero'
          stop
         end if
       end do
       end do
       end do

c     Calculation of the volume corner latitude and longitude coordinates
c     -------------------------------------------------------------------

      rt=6370997.
      pii=3.14159265
      
      lat(1,1)=lati
      lon(1,1)=long
      do ix=2,nx+1
         lat(1,ix)=lati
         rtmp(1)=rt*cos(2*pii*lat(1,ix)/360)
         lon(1,ix)=lon(1,ix-1)+dxcart(ix-1)*360/(2*pii*rtmp(1))
      end do
      do iy=2,ny+1
         lon(iy,1)=long
         lat(iy,1)=lat(iy-1,1)+(360*dycart(iy-1)/(2*pii*rt))
      end do

      do iy=2,ny+1
         do ix=2,nx+1
            lat(iy,ix)=lat(iy-1,ix)+(360*dycart(iy-1)/(2*pii*rt))
            rtmp(iy)=rt*cos(2*pii*lat(iy,ix)/360)
            lon(iy,ix)=lon(iy,ix-1)+dxcart(ix-1)*360/(2*pii*rtmp(iy))
         end do
      end do

      return
      end
                      
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine remesh (ltopo,nx,ny,nz,topofile,x,y,z,lat,lon,
     &                    altit)
       
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ 

c -------------------------------------------------------------------------
c                      Read the mesh points
c -------------------------------------------------------------------------
c
c  Input: - topofile: name of the mesh file
c         - ltopo   : unit number of the mesh file
c
c  Output: - x,y,z: coordinate of the volume corners
c          - lat  : latitude of the volume corners (ground level)
c          - lon : longitude of the volume corners (ground level)
c          - altit: altitude of the volume corners
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nx,ny,nz,ix,iy,iz,nxr,nyr,nzr,ltopo
       integer ixr,iyr,izr
       
       real x,y,z
       
       character*100 line,topofile

c --------------------------------------------------------------------------
       
       real lat(nym+1,nxm+1),lon(nym+1,nxm+1),altit(nzm+1,nym+1,nxm+1)
       dimension x(nzm+1,nym+1,nxm+1)
       dimension y(nzm+1,nym+1,nxm+1)
       dimension z(nzm+1,nym+1,nxm+1)

c --------------------------------------------------------------------------

c Write the mesh nodes
c --------------------

       open (unit=ltopo,file=topofile,status='old')

 10    read(ltopo,'(A100)') line
        if (index(line,'*').ne.1) go to 10
 
       read(ltopo,*) nxr,nyr,nzr

       if (nx.ne.nxr.or.ny.ne.nyr.or.nz.ne.nzr) then
        write(6,'(A)') 
     &    'Error in the number of mesh cells,'
        write(6,'(A)') 
     &    'check the mesh file and the number cells.'
        stop
       end if

       do ix=1,nx+1
       do iy=1,ny+1
       do iz=1,nz+1
        read(ltopo,*) ixr,iyr,izr,
     &                 x(iz,iy,ix),y(iz,iy,ix),z(iz,iy,ix),
     &                 lat(iy,ix),lon(iy,ix),altit(iz,iy,ix)
        if ((ix.ne.ixr).or.(iy.ne.iyr).or.(iz.ne.izr)) then
           print*, 'Error reading mesh file: coordinates dosn''t mach.'
           print*, '  Format is: ix iy iz, iz varying fastest'
           print*, 'Execution aborted...'
           print*, ' --'
           stop
        endif
       end do
       end do
       end do

       close(ltopo)
       
       return
       end
              
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine prmesh (lmesh,nx,ny,nz,meshfile,x,y,z,lat,lon,
     &                    altit)
       
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@dgr.epfl.ch                    + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ 

c -------------------------------------------------------------------------
c                      Write the mesh points
c -------------------------------------------------------------------------
c
c  Input: - meshfile: name of the mesh file
c         - lmesh   : unit number of the mesh file
c         - x,y,z: coordinate of the volume corners
c         - lat  : latitude of the volume corners (ground level)
c         - lon : longitude of the volume corners (ground level)
c         - altit: altitude of the volume corners
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nx,ny,nz,ix,iy,iz,lmesh
       
       real x,y,z
       
       character*100 meshfile

c --------------------------------------------------------------------------

       dimension x(nzm+1,nym+1,nxm+1)
       dimension y(nzm+1,nym+1,nxm+1)
       dimension z(nzm+1,nym+1,nxm+1)
       real lat(nym+1,nxm+1),lon(nym+1,nxm+1),altit(nzm+1,nym+1,nxm+1)

c --------------------------------------------------------------------------

       call checkfilename(meshfile)

c Write the mesh nodes
c --------------------

       open (unit=lmesh,file=meshfile,status='new')

       write(lmesh,'(A1)') '*'
       write(lmesh,'(3I4)') nx,ny,nz
       do ix=1,nx+1
          do iy=1,ny+1
             do iz=1,nz+1
                write(lmesh,'(3I4,1P,6E11.3)') ix,iy,iz,
     &               x(iz,iy,ix),y(iz,iy,ix),z(iz,iy,ix),
     &               lat(iy,ix),lon(iy,ix),altit(iz,iy,ix)
             end do
          end do
       end do
       
       close(lmesh)
       
       return
       end
                   
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine mescha (nx,ny,nz,x,y,z,lat,lon,xc,yc,zc,dxc,dyc,dzc,
     &                    topo,sx,sy,sz,snx,sny,snz,vc,latc,longc,
     &                    altit,altic)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@dgr.epfl.ch                    + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ 

c -------------------------------------------------------------------------
c     Calculation of the mesh characteristics
c -------------------------------------------------------------------------
c
c  Input: - x,y,z: coordinate of the volume corners
c
c  Output: - snx,sny,snz: components of the normal*surface of the volume
c          - sx,sy,sz   : surface of the control volumes
c          - vc         : volume of the control volumes
c          - dxc,dyc,dzc: space step of the control volumes
c          - xc,yc,zc   : coordinate of the volume centers
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nx,ny,nz
       
       real x,y,z,xc,yc,zc,dxc,dyc,dzc,vc,snx,sny,snz,sx,sy,sz
       real lat,lon,latc,longc,altit,altic,topo
       
c --------------------------------------------------------------------------

       dimension x(nzm+1,nym+1,nxm+1),y(nzm+1,nym+1,nxm+1)
       dimension z(nzm+1,nym+1,nxm+1)
       dimension xc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension yc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension zc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension snx(3,nzm,nym,nxm+1),sny(3,nzm,nym+1,nxm)
       dimension snz(3,nzm+1,nym,nxm)
       dimension sx(nzm,nym,nxm+1),sy(nzm,nym+1,nxm)
       dimension sz(nzm+1,nym,nxm)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dxc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dyc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension lat(nym+1,nxm+1),lon(nym+1,nxm+1) 
       dimension latc(nym,nxm),longc(nym,nxm),topo(nym,nxm)
       dimension altit(nzm+1,nym+1,nxm+1),altic(0:nzm,nym,nxm)

c --------------------------------------------------------------------------

c     Calculation of the coordinate at the center of the cells
c     --------------------------------------------------------

       call cencoo (nx,ny,nz,x,y,z,xc,yc,zc)
       
c     Calculation of the space step at the center of the volume
c     ---------------------------------------------------------

       call spaste (nx,ny,nz,x,y,z,dxc,dyc,dzc)
       
c     Calculation of the volumes
c     ---------------------------

       call volume (nx,ny,nz,x,y,z,vc)

c     Calculation of the surfaces and the normal
c     ------------------------------------------

       call surfac (nx,ny,nz,x,y,z,sx,sy,sz,snx,sny,snz)


c     Calculation of the alitudes at the corners and 
c     lat, long and alt at the center
c     -----------------------------------------------

      call calcalt (nx,ny,nz,topo,dzc,lat,lon,altit,latc,longc,altic)
                       
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine cenlla (nx,ny,nz,topo,lat,lon,altit,latc,longc,altic)
c     --------------------------------------------------------
c     Calculation of the lat, long and altutude at the centers
c     --------------------------------------------------------
c     M. Junier, EPFL, January 2001
c     --------------------------------------------------------
c
c  Input:  - lat       : latitude of the volume corners (ground level)
c          - lon       : longitude of the volume corners (ground level)
c          - altit     : altitude of the volume corners
c          - topo      : altitude of the centers (ground level

c  Output: - latc       : latitude of the volume centers (ground level)
c          - longc      : longitude of the volume centers (ground level)
c          - altic      : altitude of the volume centers
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'

c -- Input:
       integer nx,ny,nz
       real lat(nym+1,nxm+1),lon(nym+1,nxm+1),altit(nzm+1,nym+1,nxm+1)
       real topo(nym,nxm)

c -- Output:
       real latc(nym,nxm),longc(nym,nxm),altic(0:nzm,nym,nxm)

c -- Local:
       integer ix,iy,iz
       
       do ix=1,nx
          do iy=1,ny
             latc(iy,ix) = (lat(iy,ix) + lat(iy+1,ix) +
     &                      lat(iy,ix+1) + lat(iy+1,ix+1)) / 4
             longc(iy,ix) = (lon(iy,ix) + lon(iy+1,ix) +
     &                      lon(iy,ix+1) + lon(iy+1,ix+1)) / 4

             altic(0,iy,ix)=topo(iy,ix)

             do iz=1,nz
                altic(iz,iy,ix) = (altit(iz,iy,ix) + altit(iz,iy+1,ix) +
     &                   altit(iz,iy,ix+1) + altit(iz,iy+1,ix+1)+
     &                   altit(iz+1,iy,ix) + altit(iz+1,iy+1,ix)+
     &                   altit(iz+1,iy,ix+1) + altit(iz+1,iy+1,ix+1))/8
             enddo
          enddo
       enddo

       return
       end
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine spaste (nx,ny,nz,x,y,z,dxc,dyc,dzc)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c -------------------------------------------------------------------------
c       Calculation of the space step at the center of the volume
c -------------------------------------------------------------------------
c
c  Input: - x,y,z: coordinate of the corners
c
c  Output: - dxc,dyc,dzc : space step of the control volumes
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'
       
       integer nx,ny,nz,ix,iy,iz
       
       real x,y,z,dxc,dyc,dzc,zsup,zinf,ysup,yinf,xsup,xinf
       
c --------------------------------------------------------------------------

       dimension dxc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dyc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension x(nzm+1,nym+1,nxm+1),y(nzm+1,nym+1,nxm+1)
       dimension z(nzm+1,nym+1,nxm+1)

c --------------------------------------------------------------------------

       do iy=1,ny
       do ix=1,nx
       do iz=1,nz
        zsup=(z(iz+1,iy,ix)+z(iz+1,iy+1,ix+1)
     &       +z(iz+1,iy+1,ix)+z(iz+1,iy,ix+1))/4.
        zinf=(z(iz,iy,ix)+z(iz,iy+1,ix+1)
     &       +z(iz,iy+1,ix)+z(iz,iy,ix+1))/4.
         dzc(iz,iy,ix)=zsup-zinf
        end do
       end do
       end do

       do ix=1,nx
       do iz=1,nz
       do iy=1,ny
        ysup=(y(iz,iy+1,ix)+y(iz+1,iy+1,ix+1)
     &       +y(iz+1,iy+1,ix)+y(iz,iy+1,ix+1))/4.
        yinf=(y(iz,iy,ix)+y(iz+1,iy,ix+1)
     &       +y(iz+1,iy,ix)+y(iz,iy,ix+1))/4.
        dyc(iz,iy,ix)=ysup-yinf
       end do
       end do
       end do

       do iy=1,ny
       do iz=1,nz
       do ix=1,nx
        xsup=(x(iz,iy,ix+1)+x(iz+1,iy+1,ix+1)
     &       +x(iz+1,iy,ix+1)+x(iz,iy+1,ix+1))/4.
        xinf=(x(iz,iy,ix)+x(iz+1,iy+1,ix)
     &       +x(iz+1,iy,ix)+x(iz,iy+1,ix))/4.
        dxc(iz,iy,ix)=xsup-xinf
       end do
       end do
       end do

c Estimation at the border       

       call filbor (nx,ny,nz,dxc)
       call filbor (nx,ny,nz,dyc)
       call filbor (nx,ny,nz,dzc)
                     
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine volume (nx,ny,nz,x,y,z,vc)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c -------------------------------------------------------------------------
c                Calculation of the volume of the cells
c -------------------------------------------------------------------------
c
c
c                     8                7
c                     +---------------+ 
c                    /|              /|
c                   / |             / |
c                  /  |            /  |
c                 /   |           /   |
c   ix,iy,iz+1 5 /    |        6 /    |
c               +---------------+     |
c               |     |         |     |
c               |     +---------|-----+
c               |    /4         |    /3
c               |   /ix,iy+1,iz |   /
c               |  /            |  /
c               | /             | /
c               |/              |/
c               +---------------+
c               1                2
c           ix,iy,iz          ix+1,iy,iz
c
c --------------------------------------------------------------------------
c
c  Input: - x,y,z: coordinate of the mesh points
c
c  Output: - vc : volumes of the control volumes
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nx,ny,nz,ix,iy,iz,ixv,iyv,izv,i
       
       real x,y,z,vc,xtmp,ytmp,ztmp
       
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension x(nzm+1,nym+1,nxm+1),y(nzm+1,nym+1,nxm+1)
       dimension z(nzm+1,nym+1,nxm+1)

       dimension xtmp(8),ytmp(8),ztmp(8)
       dimension ixv(8),iyv(8),izv(8)

       
       do ix=1,nx
       do iy=1,ny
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
         xtmp(i)=x(izv(i),iyv(i),ixv(i))
         ytmp(i)=y(izv(i),iyv(i),ixv(i))
         ztmp(i)=z(izv(i),iyv(i),ixv(i))
        end do
       
        call volloc(xtmp,ytmp,ztmp,vc(iz,iy,ix))
                
       end do
       end do
       end do

c Estimation at the border       

       call filbor (nx,ny,nz,vc)
                       
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine surfac (nx,ny,nz,x,y,z,sx,sy,sz,snx,sny,snz)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@dgr.epfl.ch                    + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c -------------------------------------------------------------------------
c                Calculation of the surface of the volume
c -------------------------------------------------------------------------
c 
c                   3 +
c                    /|
c                   / |
c                  /  |
c                 /   |
c                /    |         
c             4 +---------------+
c               |2    |        3|
c               |   2 +---------|-----+
c               |    /4         |    /3
c               |   /           |   /
c               |  /            |  /
c               | /             | /
c               |/1            4|/
c             1 +---------------+
c               1               2
c
c
c ---------------------------------------------------------------------------
c
c  Input: - x,y,z: coordinate of the volume corners
c
c  Output: - snx,sny,snz: components of the normal*surface of the volume
c          - sx,sy,sz   : surface of the control volumes
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'

       integer nx,ny,nz,ix,iy,iz,ixs,iys,izs,i
       
       real x,y,z,snx,sny,snz,sx,sy,sz,xtmp,ytmp,ztmp,sntmp,stmp

c --------------------------------------------------------------------------
       
       dimension x(nzm+1,nym+1,nxm+1),y(nzm+1,nym+1,nxm+1)
       dimension z(nzm+1,nym+1,nxm+1)
       dimension snx(3,nzm,nym,nxm+1),sny(3,nzm,nym+1,nxm)
       dimension snz(3,nzm+1,nym,nxm)
       dimension sx(nzm,nym,nxm+1),sy(nzm,nym+1,nxm)
       dimension sz(nzm+1,nym,nxm)

       dimension xtmp(8),ytmp(8),ztmp(8)
       dimension sntmp(3)
       dimension ixs(4),iys(4),izs(4)

c --------------------------------------------------------------------------

c Calculation of the surface in X-direction
c -----------------------------------------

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
         xtmp(i)=x(izs(i),iys(i),ixs(i))
         ytmp(i)=y(izs(i),iys(i),ixs(i))
         ztmp(i)=z(izs(i),iys(i),ixs(i))
        end do
        

        call surloc (xtmp,ytmp,ztmp,stmp,sntmp)
 
        sx(iz,iy,ix)=stmp      
        snx(1,iz,iy,ix)=sntmp(1)
        snx(2,iz,iy,ix)=sntmp(2)
        snx(3,iz,iy,ix)=sntmp(3)      

       end do
       end do 
       end do 

c Calculation of the surface in Y-direction
c -----------------------------------------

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
         xtmp(i)=x(izs(i),iys(i),ixs(i))
         ytmp(i)=y(izs(i),iys(i),ixs(i))
         ztmp(i)=z(izs(i),iys(i),ixs(i))
        end do
        
        call surloc (xtmp,ytmp,ztmp,stmp,sntmp)

        sy(iz,iy,ix)=stmp
        sny(1,iz,iy,ix)=sntmp(1)
        sny(2,iz,iy,ix)=sntmp(2)
        sny(3,iz,iy,ix)=sntmp(3)      
          
       end do
       end do 
       end do 

c Calculation of the surface in Z-direction
c -----------------------------------------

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
         xtmp(i)=x(izs(i),iys(i),ixs(i))
         ytmp(i)=y(izs(i),iys(i),ixs(i))
         ztmp(i)=z(izs(i),iys(i),ixs(i))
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
 
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine cencoo (nx,ny,nz,x,y,z,xc,yc,zc)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@epfl.ch                        + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c -------------------------------------------------------------------------
c            Calculation of the coordinate at the volume center
c -------------------------------------------------------------------------
c
c  Input: - x,y,z: coordinate of the volume corners
c
c  Output: - x,y,z: coordinate of the volume centers
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'
      
       integer nx,ny,nz,ix,iy,iz
       
       real x,y,z,xc,yc,zc

c --------------------------------------------------------------------------
 
       dimension x(nzm+1,nym+1,nxm+1),y(nzm+1,nym+1,nxm+1)
       dimension z(nzm+1,nym+1,nxm+1)
       dimension xc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension yc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension zc(0:nzm+1,0:nym+1,0:nxm+1)

c --------------------------------------------------------------------------

       do iy=1,ny
       do iz=1,nz
       do ix=1,nx
        xc(iz,iy,ix)=(x(iz,iy,ix)+x(iz,iy+1,ix+1)
     &               +x(iz,iy+1,ix)+x(iz,iy,ix+1)
     &               +x(iz+1,iy,ix)+x(iz+1,iy+1,ix+1)
     &               +x(iz+1,iy+1,ix)+x(iz+1,iy,ix+1))/8.
        yc(iz,iy,ix)=(y(iz,iy,ix)+y(iz,iy+1,ix+1)
     &               +y(iz,iy+1,ix)+y(iz,iy,ix+1)
     &               +y(iz+1,iy,ix)+y(iz+1,iy+1,ix+1)
     &               +y(iz+1,iy+1,ix)+y(iz+1,iy,ix+1))/8.
        zc(iz,iy,ix)=(z(iz,iy,ix)+z(iz,iy+1,ix+1)
     &               +z(iz,iy+1,ix)+z(iz,iy,ix+1)
     &               +z(iz+1,iy,ix)+z(iz+1,iy+1,ix+1)
     &               +z(iz+1,iy+1,ix)+z(iz+1,iy,ix+1))/8.
       end do
       end do 
       end do 

c Estimation at the border       

       call filbor (nx,ny,nz,xc)
       call filbor (nx,ny,nz,yc)
       call filbor (nx,ny,nz,zc)
                       
       return
       end
       
c ===6=8===============================================================72
c ===6=8===============================================================72

        subroutine volloc(x,y,z,voltot)

c -------------------------------------------------------------------------
c                      Calculation of the volume
c -------------------------------------------------------------------------
c                     8                7
c                     +---------------+ 
c                    /|              /|
c                   / |             / |
c                  /  |            /  |
c                 /   |           /   |
c              5 /    |        6 /    |
c               +---------------+     |
c               |     |         |     |
c               |     +---------|-----+
c               |    /4         |    /3
c               |   /           |   /
c               |  /            |  /
c               | /             | /
c               |/              |/
c               +---------------+
c               1               2
c
c ---------------------------------------------------------------------------
c
c  Input: - x,y,z: coordinate of the volume corners
c
c  Output: - voltot: volume of the control volume
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'
       
        integer ivo,niv,ifa,ico,ini,npg,idc,i,k
        
        real cloc1,cloc2,cloc3,x,y,z,vol,ds,dt,du,d,s,t,u,detg,voltot
        real g11,g12,g13,g21,g22,g23,g31,g32,g33

c --------------------------------------------------------------------------
 
        dimension cloc1(48),cloc2(48),cloc3(48),x(8),y(8),z(8),vol(8)
        dimension ds(8),dt(8),du(8),d(9)
        equivalence (g11,d(1)),(g12,d(2)),(g13,d(3))
        equivalence (g21,d(4)),(g22,d(5)),(g23,d(6))
        equivalence (g31,d(7)),(g32,d(8)),(g33,d(9))

c --------------------------------------------------------------------------

c Assign the local coordinates (s,t,u)
c ------------------------------------

       call pgauss(cloc1,cloc2,cloc3)
       
c Integration of the 8 volumes
c ----------------------------

        ivo=0
        do 90 niv=1,2
           ifa=8
           do 80 ico=1,4
              ivo=ivo+1
              ifa=ifa+1
              vol(ivo)=0.0
              do 85 ini=1,2
                 u=cloc3(2*ini+4*niv-1)
                 do 95 npg=1,4
                    idc=4*(ifa-1)+npg
                    s=cloc1(idc)
                    t=cloc2(idc)
                    call dsdtdu(s,t,u,ds,dt,du)
                    do 70 i=1,9
                       d(i)=0.0
   70               continue
                    do 60 k=1,8
                       g11=g11+ds(k)*x(k)
                       g12=g12+ds(k)*y(k)
                       g13=g13+ds(k)*z(k)
                       g21=g21+dt(k)*x(k)
                       g22=g22+dt(k)*y(k)
                       g23=g23+dt(k)*z(k)
                       g31=g31+du(k)*x(k)
                       g32=g32+du(k)*y(k)
                       g33=g33+du(k)*z(k)
   60               continue
                    detg=g11*(g22*g33-g32*g23)+g12*(g31*g23-g21*g33)+
     1                   g13*(g21*g32-g31*g22)
                    vol(ivo)=vol(ivo)+detg/8.0
   95            continue
   85         continue
   80      continue
   90   continue
   
        voltot=0.
        do ivo=1,8
         voltot=voltot+vol(ivo)
        end do
        
        return
        end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine surloc (x,y,z,surf,snor)

c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@dgr.epfl.ch                    + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

c --------------------------------------------------------------------
c             Calculation of the surface for 4 points
c --------------------------------------------------------------------
c
c                  3           4
c                   +---------+
c                   |         |
c                   |         |
c                   |         |
c                   +---------+
c                  2           1
c
c -------------------------------------------------------------------------
c
c     Input:
c      - x,y,z : coordinate of the four points
c
c     Output:
c      - surf : surface
c      - snor : normale*surface
c -------------------------------------------------------------------------
c
       implicit none

       include 'dim.h'
       
       real x,y,z,surf,snor,xl1,yl1,zl1,xl2,yl2,zl2,curlx,curly,curlz
       
       dimension x(4),y(4),z(4)
       dimension snor(3)


c     Calculation of the coordinate of the 2 vectors of the surface

       xl1=x(3)-x(1)
       yl1=y(3)-y(1)
       zl1=z(3)-z(1)

       xl2=x(4)-x(2)
       yl2=y(4)-y(2)
       zl2=z(4)-z(2)

c     Calculation of the curl of the 2 vectors

       curlx=yl1*zl2-zl1*yl2
       curly=zl1*xl2-xl1*zl2
       curlz=xl1*yl2-yl1*xl2

c     Calculation of the surface

       surf=((curlx*curlx+curly*curly+curlz*curlz)**.5)/2. 

c     Calculation of the surface*normale

       snor(1)=curlx/2.
       snor(2)=curly/2.
       snor(3)=curlz/2.

       return
       end
              
c ===6=8===============================================================72
c ===6=8===============================================================72

        subroutine dsdtdu(s,t,u,ds,dt,du)

        implicit none

        include 'dim.h'
        
        real s,t,u,ds,dt,du

        dimension ds(8),dt(8),du(8)

C       Derivees partielles des fonctions d'interpolation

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

c ===6=8===============================================================72
c ===6=8===============================================================72

        subroutine pgauss(cloc1,cloc2,cloc3)

        implicit none

        include 'dim.h'
        
        real cloc1,cloc2,cloc3,a,b

        dimension cloc1(48),cloc2(48),cloc3(48)

C       Coordonnees locales de 48 points d'integration

cc        a=0.5d+0
cc        b=0.5d+0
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
           
c ===6=8===============================================================72
c ===6=8===============================================================72


       subroutine prmeshcdf (meshfile,nx,ny,nz,x,y,z,lat,lon,alt)
c
c -------------------------------------------------------------------------
c                  Write the mesh points (corners) in a cdf file
c -------------------------------------------------------------------------
c
c  Input: - meshfile   : name of the mesh file
c         - x,y,z      : coordinate of the cell corners
c         - lat,lon    : latitude and longitude of the cell corners
c         - alt        : altitude of the cell corners
c
c --------------------------------------------------------------------------

       implicit none

       include 'dim.h'
       include 'netcdf.inc'

c -- input:
       integer nx,ny,nz
       
       real x(nzm+1,nym+1,nxm+1)
       real y(nzm+1,nym+1,nxm+1)
       real z(nzm+1,nym+1,nxm+1)
       real lat(nym+1,nxm+1),lon(nym+1,nxm+1),alt(nzm+1,nym+1,nxm+1)
       
c -- local:
       integer ix,iy,iz
       real xtmp,ytmp,ztmp
       character*100 meshfile
       character*15 where/'prmeshcdf'/
c -- netcdf:
       integer ncid,Xdimid(1),Ydimid(1),Zdimid(1)
       integer xydimids(2),xyzdimids(3)
       integer Xid,Yid,Zid
       integer xcorid,ycorid,zcorid
       integer latid,longid,altid
       integer indx1(1),indx2(2),indx3(3)

c --------------------------------------------------------------------------


       call checkfilename(meshfile)
c  create netcdf file:
       call cdf(nf_create(meshfile,NF_NOCLOBBER,ncid),where)
       call cdf(nf_def_dim(ncid,'X',nx+1,Xdimid),where)
       call cdf(nf_def_var(ncid,'X',NF_REAL,1,Xdimid,Xid),where)
       call cdf(nf_put_att_text(ncid,Xid,'units',2,'km'),where)
       call cdf(nf_def_dim(ncid,'Y',ny+1,Ydimid),where)
       call cdf(nf_def_var(ncid,'Y',NF_REAL,1,Ydimid,Yid),where)
       call cdf(nf_put_att_text(ncid,Yid,'units',2,'km'),where)
       call cdf(nf_def_dim(ncid,'Z',nz+1,Zdimid),where)
       call cdf(nf_def_var(ncid,'Z',NF_REAL,1,Zdimid,Zid),where)
       call cdf(nf_put_att_text(ncid,Zid,'units',1,'m'),where)
c -- three dim variables:
       call ivect3(Xdimid(1),Ydimid(1),Zdimid(1),xyzdimids)
       call cdf(nf_def_var(ncid,'xcor',NF_REAL,3,xyzdimids,xcorid),
     &      where)
       call cdf(nf_put_att_text(ncid,xcorid,'units',1,'m'),where)
       call cdf(nf_put_att_text(ncid,xcorid,'Descr',32,
     &                    'x coordinate of the cell corners'),where)
       call cdf(nf_def_var(ncid,'ycor',NF_REAL,3,xyzdimids,ycorid),
     &      where)
       call cdf(nf_put_att_text(ncid,ycorid,'units',1,'m'),where)
       call cdf(nf_put_att_text(ncid,ycorid,'Descr',32,
     &                    'y coordinate of the cell corners'),where)
       call cdf(nf_def_var(ncid,'zcor',NF_REAL,3,xyzdimids,zcorid),
     &      where)
       call cdf(nf_put_att_text(ncid,zcorid,'units',1,'m'),where)
       call cdf(nf_put_att_text(ncid,zcorid,'Descr',32,
     &                    'z coordinate of the cell corners'),where)
       call cdf(nf_def_var(ncid,'alt',NF_REAL,3,xyzdimids,altid),where)
       call cdf(nf_put_att_text(ncid,altid,'units',1,'m'),where)
       call cdf(nf_put_att_text(ncid,altid,'Descr',28,
     &                    'altitude of the cell corners'),where)
c -- two dim variables:
       call ivect2(Xdimid(1),Ydimid(1),xydimids)
       call cdf(nf_def_var(ncid,'lat',NF_REAL,2,xydimids,latid),where)
       call cdf(nf_put_att_text(ncid,latid,'units',3,'deg'),where)
       call cdf(nf_put_att_text(ncid,latid,'Descr',28,
     &                    'latitude of the cell corners'),where)
       call cdf(nf_def_var(ncid,'long',NF_REAL,2,xydimids,longid),where)
       call cdf(nf_put_att_text(ncid,longid,'units',3,'deg'),where)
       call cdf(nf_put_att_text(ncid,longid,'Descr',29,
     &                    'longitude of the cell corners'),where)

       call cdf(nf_enddef(ncid),where)

c fill the netcdf file:
       do ix=1,nx+1
          xtmp = x(1,1,ix)/1000. !x m -> km
               indx1(1) = ix
          call cdf(nf_put_var1_real(ncid,Xid,indx1,xtmp),where)
       enddo
       do iy=1,ny+1
          ytmp = y(1,iy,1)/1000. !y m -> km
               indx1(1) = iy
          call cdf(nf_put_var1_real(ncid,Yid,indx1,ytmp),where)
       enddo
       do iz=1,nz+1
          ztmp = z(iz,1,1)
               indx1(1) = iz
          call cdf(nf_put_var1_real(ncid,Zid,indx1,ztmp),where)
       enddo

       do ix=1,nx+1
          do iy=1,ny+1
             call ivect2(ix,iy,indx2)
             call cdf
     &            (nf_put_var1_real(ncid,latid,indx2,lat(iy,ix)),where)
             call cdf
     &            (nf_put_var1_real(ncid,longid,indx2,lon(iy,ix)),
     &            where)
             do iz=1,nz+1
                call ivect3(ix,iy,iz,indx3)
                call cdf
     &               (nf_put_var1_real(ncid,xcorid,indx3,x(iz,iy,ix)),
     &               where)
                call cdf
     &               (nf_put_var1_real(ncid,ycorid,indx3,y(iz,iy,ix)),
     &               where)
                call cdf
     &               (nf_put_var1_real(ncid,zcorid,indx3,z(iz,iy,ix)),
     &               where)
                call cdf
     &               (nf_put_var1_real(ncid,altid,indx3,alt(iz,iy,ix)),
     &               where)
             end do
          end do
       end do
       
       call cdf(nf_close(ncid),where)
       
       return
       end
c---------------------------------------------------------------------------

      subroutine remeshcdf (topofile,nx,ny,nz,x,y,z,lat,lon,topo,
     &                      topoexists)
c
c -------------------------------------------------------------------------
c                  Read the mesh points (corners) in a cdf file
c -------------------------------------------------------------------------
c
c  Input:  - topofile   : name of the input mesh file
c          - nx,ny,nz   : domain dimensions
c
c  Output: - x,y,z      : coordinate of the cell corners
c          - lat,lon   : latitude and longitude of the cell corners
c          - alt        : altitude of the cell corners
c
c --------------------------------------------------------------------------

      implicit none

      include 'dim.h'
      include 'netcdf.inc'

c -- input:
      character*100 topofile
      integer nx,ny,nz

c -- output:
      real x(nzm+1,nym+1,nxm+1)
      real y(nzm+1,nym+1,nxm+1)
      real z(nzm+1,nym+1,nxm+1)
      real lat(nym+1,nxm+1),lon(nym+1,nxm+1),alt(nzm+1,nym+1,nxm+1)
      real topo(nym,nxm)
      logical topoexists
      
c -- local:
      integer ix,iy,iz
      real xtmp((nzm+1)*(nym+1)*(nxm+1)),ytmp((nzm+1)*(nym+1)*(nxm+1))
      real ztmp((nzm+1)*(nym+1)*(nxm+1)),alttmp((nzm+1)*(nym+1)*(nxm+1))
      real lattmp((nym+1)*(nxm+1)),longtmp((nym+1)*(nxm+1))
      character*15 where/'remeshcdf'/

c -- netcdf:
      integer ncid
      integer xcorid,ycorid,zcorid
      integer latid,longid,altid,topoid
      integer indx
      integer start2(2),start3(3)
      integer count2(2),count3(3)

c --------------------------------------------------------------------------

      call cdf(nf_open(topofile,NF_NOWRITE,ncid),where)
      
      if (nf_inq_varid(ncid,'topo',topoid).eq.0) then !topo exists

         call cdf(nf_close(ncid),where)
         topoexists = .true.
         return

      else ! topo dose not exist.

         call cdf(nf_inq_varid(ncid,'xcor',xcorid),where)
         call cdf(nf_inq_varid(ncid,'ycor',ycorid),where)
         call cdf(nf_inq_varid(ncid,'zcor',zcorid),where)
         call cdf(nf_inq_varid(ncid,'alt',altid),where)
         call cdf(nf_inq_varid(ncid,'lat',latid),where)
         call cdf(nf_inq_varid(ncid,'long',longid),where)
         
         call ivect3(1,1,1,start3)
         call ivect3(nx+1,ny+1,nz+1,count3)
         call cdf(nf_get_vara_real(ncid,xcorid,start3,count3,xtmp),
     &        where)
         call cdf(nf_get_vara_real(ncid,ycorid,start3,count3,ytmp),
     &        where)
         call cdf(nf_get_vara_real(ncid,zcorid,start3,count3,ztmp),
     &        where)
         call cdf(nf_get_vara_real(ncid,altid,start3,count3,alttmp),
     &        where)
         
         call ivect2(1,1,start2)
         call ivect2(nx+1,ny+1,count2)
         call cdf(nf_get_vara_real(ncid,latid,start2,count2,lattmp),
     &        where)
         call cdf(nf_get_vara_real(ncid,longid,start2,count2,longtmp),
     &        where)

         do ix=1,nx+1
            do iy=1,ny+1
c -- Transformation of 1D vector (x*y) to 2D array (y,x)
               indx = ix+(iy-1)*(nx+1)
               lat(iy,ix) = lattmp(indx)
               lon(iy,ix) = longtmp(indx)
               do iz=1,nz+1
c -- Transformation of 1D vector (x*y*z) to 3D array (z,y,x)
                  indx = ix+(iy-1)*(nx+1)+(iz-1)*(nx+1)*(ny+1)
                  x(iz,iy,ix) = xtmp(indx)
                  y(iz,iy,ix) = ytmp(indx)
                  z(iz,iy,ix) = ztmp(indx)
                  alt(iz,iy,ix) = alttmp(indx)
               enddo
            enddo
         enddo
         
         do ix=1,nx
            do iy=1,ny
               topo(iy,ix) = (alt(1,iy,ix) + alt(1,iy+1,ix) +
     &              alt(1,iy,ix+1) + alt(1,iy+1,ix+1)) / 4
            enddo         
         enddo
         
      endif !  ? topo exists ? 

      call cdf(nf_close(ncid),where)

      return
      end
c --------------------------------------------------------------------------
c---------------------------------------------------------------------------

      subroutine retopocdf (topofile,nx,ny,nz,topo)
c
c -------------------------------------------------------------------------
c                  Read the mesh points (corners) in a cdf file
c -------------------------------------------------------------------------
c
c  Input:  - topofile   : name of the input mesh file
c          - nx,ny,nz   : domain dimensions
c
c  Output: - topo       : topography

c
c --------------------------------------------------------------------------

      implicit none

      include 'dim.h'
      include 'netcdf.inc'

c -- input:
      character*100 topofile
      integer nx,ny,nz

c -- output:
      real topo(nym,nxm)
       
c -- local:
      integer ix,iy
      real topotmp((nym)*(nxm))
      character*15 where/'retopocdf'/

c -- netcdf:
      integer ncid
      integer topoid
      integer indx
      integer start2(2)
      integer count2(2)

c --------------------------------------------------------------------------

      call cdf(nf_open(topofile,NF_NOWRITE,ncid),where)
      call cdf(nf_inq_varid(ncid,'topo',topoid),where)
      call ivect2(1,1,start2)
      call ivect2(nx,ny,count2)
      call cdf(nf_get_vara_real(ncid,topoid,start2,count2,topotmp),
     &         where)
      do ix=1,nx
         do iy=1,ny
c -- Transformation of 1D vector (x*y) to 2D array (y,x)
            indx = ix+(iy-1)*(nx)
            topo(iy,ix) = topotmp(indx)
         enddo
      enddo
      
      call cdf(nf_close(ncid),where)

      return
      end
c --------------------------------------------------------------------------
