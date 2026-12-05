c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine meteo (lpar,lmes,nx,ny,nz,z,zc,dxc,dyc,dzc,snx,sny,
     &                   snz,vc,latic,longc,idate,time,dtext,tmax,
     &                   rair,cp,p0,grav,fracgrid,tprint,ih,nh,
     &                   M0u,M0v,M0w,M0da,M0ah,M0rh,M0pt,M0temp,M0pr,
     &                   M0us,M0al,M0ws,M0fax,M0fay,M0faz,M0dax,M0day,
     &                   M0daz,M0cdz,M1u,M1v,M1w,M1da,M1ah,M1rh,M1pt,
     &                   M1temp,M1pr,M1us,M1al,M1ws,M1fax,M1fay,M1faz,
     &                   M1dax,M1day,M1daz,M1cdz)

c ---------------------------------------------------------------------
c                  Prepare the meteorological variables
c ---------------------------------------------------------------------
c
c Input:  - lpar        : logical unit of the parameter file
c         - lmes        : logical unit of the message file
c         - nx,ny,nz    : number of grid points
c         - z           : z-coordinates of the volume corners
c         - zc          : z-coordinate of the volume center
c         - dxc,dyx,dzc : space step in the 3 directions
c         - snx,sny,snz : suface*normal of the control volumes
c         - vc          : volume of the control volumes
c         - alati       : latitude of the calculation domain [°]
c         - along       : longitude of the calculation domain [°]
c         - idate       : date of start (YYMMDD)
c         - time        : starting GMT time [s]
c         - dtext       : external (user's) time step
c         - tmax        : duration of the simulation [sec]
c         - rair        : gas constant for dry air
c         - cp          : specific heat capacity by constant pressure
c         - p0          : pressure at the reference level
c         - grav        : gravitation
c         - fracgrid    : landuse
c         - tprint      : print time correction (usually GMT - local time)
c         - ih          : current hour
c         - nh          : total number of hours

c Output: - da          : air density at the center of the volume
c         - ah          : absolute humidity at the center of the volume
c         - rh          : relative humidity at the center of the volume
c         - temp        . temperature
c         - pr          : pressure
c         - us          : friction velocity "u star"
c         - al          : inverse of the Monin-Obukhov lenght
c         - ws          : convective velocity scale "w star"
c         - dax,day,daz : air density at the face of the volumes
c         - fax,fay,faz : air masse fluxes at the faces
c                         (vel*sur*nor*den)
c         - cdz         : diffusion coefficient
c
c Local:  - u,v,w       : wind components
c         - drhodt      : (da(t+1)-da(t))/dt
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'
       include 'netcdf.inc'

       integer lpar,lmes,ix,iy,iz,nx,ny,nz,idate,ih,nh
       real alati,along,rair,cp,p0,grav,dtext,time,time1,tmax,tprint
       
       character*100 metfile

       real z(nzm+1,nym+1,nxm+1)
       real zc(0:nzm+1,0:nym+1,0:nxm+1)
       real dxc(0:nzm+1,0:nym+1,0:nxm+1)
       real dyc(0:nzm+1,0:nym+1,0:nxm+1)
       real dzc(0:nzm+1,0:nym+1,0:nxm+1)
       real snx(3,nzm,nym,nxm+1),sny(3,nzm,nym+1,nxm)
       real snz(3,nzm+1,nym,nxm)       
       real vc(0:nzm+1,0:nym+1,0:nxm+1)
       real latic(nym,nxm),longc(nym,nxm)

       real fracgrid(nxm,nym,nlumax)

       logical first/.true./
       save first,metfile,alati,along

       real M0u(0:nzm+1,0:nym+1,0:nxm+1)
       real M0v(0:nzm+1,0:nym+1,0:nxm+1)
       real M0w(0:nzm+1,0:nym+1,0:nxm+1)
       real M0da(0:nzm+1,0:nym+1,0:nxm+1)
       real M0ah(0:nzm+1,0:nym+1,0:nxm+1)
       real M0rh(0:nzm+1,0:nym+1,0:nxm+1)
       real M0pt(0:nzm+1,0:nym+1,0:nxm+1)
       real M0temp(0:nzm+1,0:nym+1,0:nxm+1)
       real M0pr(0:nzm+1,0:nym+1,0:nxm+1)
       real M0us(nym,nxm),M0al(nym,nxm),M0ws(nym,nxm)
       
       real M0fax(nzm,nym,nxm+1),M0fay(nzm,nym+1,nxm)
       real M0faz(nzm+1,nym,nxm)
       real M0dax(nzm,nym,nxm+1),M0day(nzm,nym+1,nxm)
       real M0daz(nzm+1,nym,nxm)
       real M0cdz(nzm+1,nym,nxm)

       real M1u(0:nzm+1,0:nym+1,0:nxm+1)
       real M1v(0:nzm+1,0:nym+1,0:nxm+1)
       real M1w(0:nzm+1,0:nym+1,0:nxm+1)
       real M1da(0:nzm+1,0:nym+1,0:nxm+1)
       real M1ah(0:nzm+1,0:nym+1,0:nxm+1)
       real M1rh(0:nzm+1,0:nym+1,0:nxm+1)
       real M1pt(0:nzm+1,0:nym+1,0:nxm+1)
       real M1temp(0:nzm+1,0:nym+1,0:nxm+1)
       real M1pr(0:nzm+1,0:nym+1,0:nxm+1)
       real M1us(nym,nxm),M1al(nym,nxm),M1ws(nym,nxm)
       
       real M1fax(nzm,nym,nxm+1),M1fay(nzm,nym+1,nxm)
       real M1faz(nzm+1,nym,nxm)
       real M1dax(nzm,nym,nxm+1),M1day(nzm,nym+1,nxm)
       real M1daz(nzm+1,nym,nxm)
       real M1cdz(nzm+1,nym,nxm)

       real drhodt(0:nzm+1,0:nym+1,0:nxm+1)

       integer ntime,it
       character*40 tunits/'                                        '/
       character*9 where/'meteo'/
       
c ---------------------------------------------------------------------

c     Read the general parameters
c     ---------------------------

       if (first) then
          call rpmet (lpar,metfile)
          first = .false.

c        Read the meteorology
c        --------------------

          if (index(metfile,"nothing").eq.0.) then 

  
             call remetfile_new(metfile,ih,M0u,M0v,M0w,M0da,
     &	                        M0ah,M0rh,M0pt,M0temp,
     &                          M0pr,M0us,M0al,M0ws,M0cdz)  

          else 

c        Calculation of a simple meteorology (if no input file available!)
c        -----------------------------------------------------------------

             alati=(latic(1,1)+latic(ny,nx))/2
             along=(2*longc(1,1)+longc(ny,nx)+longc(1,nx))/4 

             call calmet (lpar,lmes,nx,ny,nz,z,zc,dxc,dyc,dzc,snx,sny,
     &         snz,vc,time,alati,along,idate,rair,cp,grav,p0,fracgrid,
     &         tprint,dtext,M0da,M0ah,M0rh,M0temp,M0pr,
     &         M0u,M0v,M0w,M0cdz,M0us,M0al,M0ws)


          end if

       else

          call M0toM1(nx,ny,nz,M0u,M0v,M0w,M0da,M0ah,M0rh,M0pt,M0temp,
     &                M0pr,M0us,M0al,M0ws,M0fax,M0fay,M0faz,M0dax,M0day,
     &                M0daz,M0cdz,M1u,M1v,M1w,M1da,M1ah,M1rh,M1pt,
     &                M1temp,M1pr,M1us,M1al,M1ws,M1fax,M1fay,M1faz,
     &                M1dax,M1day,M1daz,M1cdz) !M0 = M1

       endif

c     Read or calculate the meteorology for it+1
c     ------------------------------------------

       if (index(metfile,"nothing").eq.0.) then 
      

           if (ih.lt.nh) then
             time1=time+dtext
          else
             time1=time
          end if




           call remetfile_new(metfile,ih,M1u,M1v,M1w,M1da,
     &	                      M1ah,M1rh,M1pt,M1temp,
     &                        M1pr,M1us,M1al,M1ws,M1cdz) 
        
       else
          
          time1=time+dtext

          call calmet (lpar,lmes,nx,ny,nz,z,zc,dxc,dyc,dzc,snx,sny,
     &            snz,vc,time1,alati,along,idate,rair,cp,grav,p0,
     &            fracgrid,tprint,dtext,M1da,M1ah,M1rh,M1temp,
     &            M1pr,M1u,M1v,M1w,M1cdz,M1us,M1al,M1ws)


       endif

c      Calculation of the fluxes at the faces
c      --------------------------------------

       do ix=1,nx
          do iy=1,ny
             do iz=1,nz
                drhodt(iz,iy,ix)=
     &               (M1da(iz,iy,ix)-M0da(iz,iy,ix))/dtext
             end do
          end do
       end do

       call calcflu1 (lmes,nx,ny,nz,snx,sny,snz,vc,M0u,M0v,M0w,M0da,
     &                drhodt,M0dax,M0day,M0daz,M0fax,M0fay,M0faz)

       call calcflu1 (lmes,nx,ny,nz,snx,sny,snz,vc,M1u,M1v,M1w,M1da,
     &                drhodt,M1dax,M1day,M1daz,M1fax,M1fay,M1faz)  
      
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

      subroutine M0toM1(nx,ny,nz,M0u,M0v,M0w,M0da,M0ah,M0rh,M0pt,M0temp,
     &                  M0pr,M0us,M0al,M0ws,M0fax,M0fay,M0faz,M0dax,
     &                  M0day,M0daz,M0cdz,M1u,M1v,M1w,M1da,M1ah,M1rh,
     &                  M1pt,M1temp,M1pr,M1us,M1al,M1ws,M1fax,M1fay,
     &                  M1faz,M1dax,M1day,M1daz,M1cdz)
c
c     Actual it is last time step it+1. Put M1 data in M0, to 
c     avoid reading twice the same data.
c
      implicit none

      include 'dim.h'

      integer nx,ny,nz

      real M0u(0:nzm+1,0:nym+1,0:nxm+1)
      real M0v(0:nzm+1,0:nym+1,0:nxm+1)
      real M0w(0:nzm+1,0:nym+1,0:nxm+1)
      real M0da(0:nzm+1,0:nym+1,0:nxm+1)
      real M0ah(0:nzm+1,0:nym+1,0:nxm+1)
      real M0rh(0:nzm+1,0:nym+1,0:nxm+1)
      real M0pt(0:nzm+1,0:nym+1,0:nxm+1)
      real M0temp(0:nzm+1,0:nym+1,0:nxm+1)
      real M0pr(0:nzm+1,0:nym+1,0:nxm+1)
      real M0us(nym,nxm),M0al(nym,nxm),M0ws(nym,nxm)
      
      real M0fax(nzm,nym,nxm+1),M0fay(nzm,nym+1,nxm)
      real M0faz(nzm+1,nym,nxm)
      real M0dax(nzm,nym,nxm+1),M0day(nzm,nym+1,nxm)
      real M0daz(nzm+1,nym,nxm)
      real M0cdz(nzm+1,nym,nxm)
      
      real M1u(0:nzm+1,0:nym+1,0:nxm+1)
      real M1v(0:nzm+1,0:nym+1,0:nxm+1)
      real M1w(0:nzm+1,0:nym+1,0:nxm+1)
      real M1da(0:nzm+1,0:nym+1,0:nxm+1)
      real M1ah(0:nzm+1,0:nym+1,0:nxm+1)
      real M1rh(0:nzm+1,0:nym+1,0:nxm+1)
      real M1pt(0:nzm+1,0:nym+1,0:nxm+1)
      real M1temp(0:nzm+1,0:nym+1,0:nxm+1)
      real M1pr(0:nzm+1,0:nym+1,0:nxm+1)
      real M1us(nym,nxm),M1al(nym,nxm),M1ws(nym,nxm)
      
      real M1fax(nzm,nym,nxm+1),M1fay(nzm,nym+1,nxm)
      real M1faz(nzm+1,nym,nxm)
      real M1dax(nzm,nym,nxm+1),M1day(nzm,nym+1,nxm)
      real M1daz(nzm+1,nym,nxm)
      real M1cdz(nzm+1,nym,nxm)
      
c -- Local:
       integer ix,iy,iz


      do ix=0,nx+1
         do iy=0,ny+1
            if (ix.ne.0.and.ix.ne.nx+1.and.
     &           iy.ne.0.and.iy.ne.ny+1) then
               M0us(iy,ix)=M1us(iy,ix)
               M0al(iy,ix)=M1al(iy,ix)
               M0ws(iy,ix)=M1ws(iy,ix)
            endif
            do iz=0,nz+1
               M0da(iz,iy,ix)=M1da(iz,iy,ix)
               M0ah(iz,iy,ix)=M1ah(iz,iy,ix)
               M0rh(iz,iy,ix)=M1rh(iz,iy,ix)
               M0temp(iz,iy,ix)=M1temp(iz,iy,ix)
               M0pr(iz,iy,ix)=M1pr(iz,iy,ix)
               M0u(iz,iy,ix)=M1u(iz,iy,ix)
               M0v(iz,iy,ix)=M1v(iz,iy,ix)
               M0w(iz,iy,ix)=M1w(iz,iy,ix)
               M0pt(iz,iy,ix)=M1pt(iz,iy,ix)
               if (ix.ne.0.and.ix.ne.nx+1.and.
     &              iy.ne.0.and.iy.ne.ny+1.and.
     &              iz.ne.0) then
                   M0cdz(iz,iy,ix)=M1cdz(iz,iy,ix)
                   M0daz(iz,iy,ix)=M1daz(iz,iy,ix)
                   M0faz(iz,iy,ix)=M1faz(iz,iy,ix)
                endif
                if (ix.ne.0.and.
     &               iy.ne.0.and.iy.ne.ny+1.and.
     &               iz.ne.0.and.iz.ne.nz+1) then
                   M0dax(iz,iy,ix)=M1dax(iz,iy,ix)
                   M0fax(iz,iy,ix)=M1fax(iz,iy,ix)
                endif
                if (ix.ne.0.and.ix.ne.nx+1.and.
     &               iy.ne.0.and.
     &               iz.ne.0.and.iz.ne.nz+1) then
                   M0day(iz,iy,ix)=M1day(iz,iy,ix)
                   M0fay(iz,iy,ix)=M1fay(iz,iy,ix)
                endif
             enddo
          enddo
       enddo

       return
       end

c ===6=8===============================================================72

      subroutine meteoint(nx,ny,nz,dt,it,dtext,
     &                    M0u,M0v,M0w,M0da,M0ah,M0rh,M0pt,M0temp,M0pr,
     &                    M0us,M0al,M0ws,M0fax,M0fay,M0faz,M0dax,M0day,
     &                    M0daz,M0cdz,M1u,M1v,M1w,M1da,M1ah,M1rh,M1pt,
     &                    M1temp,M1pr,M1us,M1al,M1ws,M1fax,M1fay,M1faz,
     &                    M1dax,M1day,M1daz,M1cdz)
c
c     Interpolate the meteorological data between it and it+1 at every 
c     time step:
c     
c     M0 = M0 + dt*dmdt
c
      implicit none
 
      include 'dim.h'

       real M0u(0:nzm+1,0:nym+1,0:nxm+1)
       real M0v(0:nzm+1,0:nym+1,0:nxm+1)
       real M0w(0:nzm+1,0:nym+1,0:nxm+1)
       real M0da(0:nzm+1,0:nym+1,0:nxm+1)
       real M0ah(0:nzm+1,0:nym+1,0:nxm+1)
       real M0rh(0:nzm+1,0:nym+1,0:nxm+1)
       real M0pt(0:nzm+1,0:nym+1,0:nxm+1)
       real M0temp(0:nzm+1,0:nym+1,0:nxm+1)
       real M0pr(0:nzm+1,0:nym+1,0:nxm+1)
       real M0us(nym,nxm),M0al(nym,nxm),M0ws(nym,nxm)
       
       real M0fax(nzm,nym,nxm+1),M0fay(nzm,nym+1,nxm)
       real M0faz(nzm+1,nym,nxm)
       real M0dax(nzm,nym,nxm+1),M0day(nzm,nym+1,nxm)
       real M0daz(nzm+1,nym,nxm)
       real M0cdz(nzm+1,nym,nxm)

       real M1u(0:nzm+1,0:nym+1,0:nxm+1)
       real M1v(0:nzm+1,0:nym+1,0:nxm+1)
       real M1w(0:nzm+1,0:nym+1,0:nxm+1)
       real M1da(0:nzm+1,0:nym+1,0:nxm+1)
       real M1ah(0:nzm+1,0:nym+1,0:nxm+1)
       real M1rh(0:nzm+1,0:nym+1,0:nxm+1)
       real M1pt(0:nzm+1,0:nym+1,0:nxm+1)
       real M1temp(0:nzm+1,0:nym+1,0:nxm+1)
       real M1pr(0:nzm+1,0:nym+1,0:nxm+1)
       real M1us(nym,nxm),M1al(nym,nxm),M1ws(nym,nxm)
       
       real M1fax(nzm,nym,nxm+1),M1fay(nzm,nym+1,nxm)
       real M1faz(nzm+1,nym,nxm)
       real M1dax(nzm,nym,nxm+1),M1day(nzm,nym+1,nxm)
       real M1daz(nzm+1,nym,nxm)
       real M1cdz(nzm+1,nym,nxm)

c -- Input:
       integer nx,ny,nz,it
       real dt,dtext

c -- Local:
       integer ix,iy,iz
       real alfa

       alfa=dt/(dtext-(dt*(it-1)))

       do ix=0,nx+1
          do iy=0,ny+1
             if (ix.ne.0.and.ix.ne.nx+1.and.
     &            iy.ne.0.and.iy.ne.ny+1) then
                M0us(iy,ix) = (1-alfa)*M0us(iy,ix) + alfa*M1us(iy,ix)
                M0al(iy,ix) = (1-alfa)*M0al(iy,ix) + alfa*M1al(iy,ix)
                M0ws(iy,ix) = (1-alfa)*M0ws(iy,ix) + alfa*M1ws(iy,ix)
             endif
             do iz=0,nz+1
                M0da(iz,iy,ix) = 
     &             (1-alfa)*M0da(iz,iy,ix) + alfa*M1da(iz,iy,ix)
                M0ah(iz,iy,ix) = 
     &             (1-alfa)*M0ah(iz,iy,ix) + alfa*M1ah(iz,iy,ix)
                M0rh(iz,iy,ix) = 
     &             (1-alfa)*M0rh(iz,iy,ix) + alfa*M1rh(iz,iy,ix)
                M0temp(iz,iy,ix) = 
     &             (1-alfa)*M0temp(iz,iy,ix) + alfa*M1temp(iz,iy,ix)
                M0pr(iz,iy,ix) = 
     &             (1-alfa)*M0pr(iz,iy,ix) + alfa*M1pr(iz,iy,ix)
                M0u(iz,iy,ix) = 
     &             (1-alfa)*M0u(iz,iy,ix) + alfa*M1u(iz,iy,ix)
                M0v(iz,iy,ix) = 
     &             (1-alfa)*M0v(iz,iy,ix) + alfa*M1v(iz,iy,ix)
                M0w(iz,iy,ix) = 
     &             (1-alfa)*M0w(iz,iy,ix) + alfa*M1w(iz,iy,ix)
                M0pt(iz,iy,ix) = 
     &             (1-alfa)*M0pt(iz,iy,ix) + alfa*M1pt(iz,iy,ix)
                if (ix.ne.0.and.ix.ne.nx+1.and.
     &               iy.ne.0.and.iy.ne.ny+1.and.
     &               iz.ne.0) then
                   M0cdz(iz,iy,ix) = 
     &                (1-alfa)*M0cdz(iz,iy,ix) + alfa*M1cdz(iz,iy,ix)
                   M0daz(iz,iy,ix) =
     &                (1-alfa)*M0daz(iz,iy,ix) + alfa*M1daz(iz,iy,ix)
                   M0faz(iz,iy,ix) = 
     &                (1-alfa)*M0faz(iz,iy,ix) + alfa*M1faz(iz,iy,ix)
                endif
                if (ix.ne.0.and.
     &               iy.ne.0.and.iy.ne.ny+1.and.
     &               iz.ne.0.and.iz.ne.nz+1) then
                   M0dax(iz,iy,ix) = 
     &                (1-alfa)*M0dax(iz,iy,ix) + alfa*M1dax(iz,iy,ix)
                   M0fax(iz,iy,ix) = 
     &                (1-alfa)*M0fax(iz,iy,ix) + alfa*M1fax(iz,iy,ix)
                endif
                if (ix.ne.0.and.ix.ne.nx+1.and.
     &               iy.ne.0.and.
     &               iz.ne.0.and.iz.ne.nz+1) then
                   M0day(iz,iy,ix) = 
     &                (1-alfa)*M0day(iz,iy,ix) + alfa*M1day(iz,iy,ix)
                   M0fay(iz,iy,ix) = 
     &                (1-alfa)*M0fay(iz,iy,ix) + alfa*M1fay(iz,iy,ix)
                endif
             enddo
           enddo
        enddo
        
        return
        end

c ===6=8===============================================================72


       subroutine rpmet (lpar,metfile)

c ---------------------------------------------------------------------
c              Read the input parameters for the meteorology
c ---------------------------------------------------------------------
c
c Input:  - lpar     : logical unit of the parameter file
c	  - lmes     : logical unit of the message file
c
c Output: - metfile  : name of the meteorological file
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

c ---------------------------------------------------------------------

       integer lpar,nsub
       
       character*100 metfile,line,name,sub

c ---------------------------------------------------------------------
       
       dimension sub(nsm)

c ---------------------------------------------------------------------


c Read the command file
c ---------------------

 10   read(lpar,'(A100)',END=20) line

      if (index(line,'Forcing file name').ne.0) then
       read(lpar,'(A100)') name
       call ckisub(name,sub,nsub)
       if (nsub.gt.1.or.nsub.le.0) then
        write(6,*)'Program stopped'
        write(6,*)'Error reading the meteorological file name'
        write(6,*)'No space character should be included in the name'
        stop
       end if
       metfile=sub(1)
      end if
       
      go to 10
      
 20   continue
      
      rewind(lpar)


      return
      end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine calcflu1 (lmes,nx,ny,nz,snx,sny,snz,vc,u,v,w,da,
     &                      drhodt,dax,day,daz,fax,fay,faz)

c ---------------------------------------------------------------------
c            Calculate the fluxes & the density at the face
c ---------------------------------------------------------------------
c
c Input:  - lmes        : logical unit of the message file
c	  - nx,ny,nz    : number of grid points
c         - snx,sny,snz : suface*normal of the control volumes
c         - vc          : volume of the control volumes
c         - u,v,w       : velocity at the center of the volume
c         - da          : air density at the center of the volume
c         - drhodt      : time derivative of the density
c
c Output: - dax,day,daz : air density at the face of the volumes
c         - fax,fay,faz : air masse fluxes at the face
c
c ---------------------------------------------------------------------

       integer lmes,ix,iy,iz,nx,ny,nz

       real u,v,w,da,snx,sny,snz,vc,divh,div,drhodt,alfa
       
       real dax,day,daz,fax,fay,faz
       
c ---------------------------------------------------------------------

       include 'dim.h'
       
       dimension u(0:nzm+1,0:nym+1,0:nxm+1),v(0:nzm+1,0:nym+1,0:nxm+1)
       dimension w(0:nzm+1,0:nym+1,0:nxm+1),da(0:nzm+1,0:nym+1,0:nxm+1)
       dimension drhodt(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dax(nzm,nym,nxm+1),day(nzm,nym+1,nxm)
       dimension daz(nzm+1,nym,nxm)
       dimension fax(nzm,nym,nxm+1),fay(nzm,nym+1,nxm)
       dimension faz(nzm+1,nym,nxm)

       dimension snx(3,nzm,nym,nxm+1),sny(3,nzm,nym+1,nxm)
       dimension snz(3,nzm+1,nym,nxm)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)

       dimension divh(nzm,nym,nxm),div(nzm,nym,nxm)
       
c ---------------------------------------------------------------------


c     Fill the border of the domain for the density (value at the 
c     center of the volume), and interpolation at the face
c     -----------------------------------------------------------
       
       
       call filbor (nx,ny,nz,da)
       call cenfac (nx,ny,nz,vc,da,dax,day,daz)


c     Calculate the fluxes at the face and the vertical velocity
c     ----------------------------------------------------------
       
       do ix=2,nx
       do iy=1,ny
       do iz=1,nz
        alfa=vc(iz,iy,ix)/(vc(iz,iy,ix)+vc(iz,iy,ix-1))
        fax(iz,iy,ix)=
     &   (1.-alfa)*(u(iz,iy,ix-1)*snx(1,iz,iy,ix-1)
     &             +v(iz,iy,ix-1)*snx(2,iz,iy,ix-1)
     &             +w(iz,iy,ix-1)*snx(3,iz,iy,ix-1))*dax(iz,iy,ix-1)
     &       +alfa*(u(iz,iy,ix)*snx(1,iz,iy,ix)
     &             +v(iz,iy,ix)*snx(2,iz,iy,ix)
     &             +w(iz,iy,ix)*snx(3,iz,iy,ix))*dax(iz,iy,ix)
       end do
       end do
       end do

       do iy=1,ny
       do iz=1,nz
        fax(iz,iy,1)=(u(iz,iy,1)*snx(1,iz,iy,1)
     &               +v(iz,iy,1)*snx(2,iz,iy,1)
     &               +w(iz,iy,1)*snx(3,iz,iy,1))*dax(iz,iy,1)
        fax(iz,iy,nx+1)=(u(iz,iy,nx)*snx(1,iz,iy,nx)
     &                  +v(iz,iy,nx)*snx(2,iz,iy,nx)
     &                  +w(iz,iy,nx)*snx(3,iz,iy,nx))*dax(iz,iy,nx)
       end do
       end do

       do ix=1,nx
       do iy=2,ny
       do iz=1,nz
        alfa=vc(iz,iy,ix)/(vc(iz,iy,ix)+vc(iz,iy-1,ix))
        fay(iz,iy,ix)=
     &   (1.-alfa)*(u(iz,iy-1,ix)*sny(1,iz,iy-1,ix)
     &             +v(iz,iy-1,ix)*sny(2,iz,iy-1,ix)
     &             +w(iz,iy-1,ix)*sny(3,iz,iy-1,ix))*day(iz,iy-1,ix)
     &       +alfa*(u(iz,iy,ix)*sny(1,iz,iy,ix)
     &             +v(iz,iy,ix)*sny(2,iz,iy,ix)
     &             +w(iz,iy,ix)*sny(3,iz,iy,ix))*day(iz,iy,ix)
       end do
       end do
       end do

       do ix=1,nx
       do iz=1,nz
        fay(iz,1,ix)=(u(iz,1,ix)*sny(1,iz,1,ix)
     &               +v(iz,1,ix)*sny(2,iz,1,ix)
     &               +w(iz,1,ix)*sny(3,iz,1,ix))*day(iz,1,ix)
        fay(iz,ny+1,ix)=(u(iz,ny,ix)*sny(1,iz,ny,ix)
     &                  +v(iz,ny,ix)*sny(2,iz,ny,ix)
     &                  +w(iz,ny,ix)*sny(3,iz,ny,ix))*day(iz,ny,ix)
       end do
       end do

       do ix=1,nx
       do iy=1,ny
       do iz=1,nz
        divh(iz,iy,ix)=fax(iz,iy,ix+1)-fax(iz,iy,ix)
     &                +fay(iz,iy+1,ix)-fay(iz,iy,ix)     
       end do
       end do
       end do
       
       do ix=1,nx
       do iy=1,ny
        faz(1,iy,ix)=0.
        do iz=1,nz
         faz(iz+1,iy,ix)=faz(iz,iy,ix)-divh(iz,iy,ix)+drhodt(iz,iy,ix)
        end do
       end do
       end do

       do ix=1,nx
       do iy=1,ny
       do iz=1,nz
        div(iz,iy,ix)=fax(iz,iy,ix+1)-fax(iz,iy,ix)
     &               +fay(iz,iy+1,ix)-fay(iz,iy,ix)
     &               +faz(iz+1,iy,ix)-faz(iz,iy,ix)
     &               -drhodt(iz,iy,ix)
        if (div(iz,iy,ix).gt.1e-5.or.div(iz,iy,ix).lt.-1e-5) then
         write(lmes,*) 'Warning: divergence not equal to zero!'
         write(lmes,*) 'div(',iz,',',iy,',',ix,') =',div(iz,iy,ix)
        end if   
       end do
       end do
       end do

                       
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine calmet (lpar,lmes,nx,ny,nz,z,zc,dxc,dyc,dzc,snx,sny,
     &                    snz,vc,time,alati,along,idate,rair,cp,
     &                    grav,p0,fracgrid,tprint,dtext,da,ah,rh,
     &                    temp,pr,u,v,w,cdz,us,al,ws)

c ---------------------------------------------------------------------
c                 Calculation of a simple meteorology
c ---------------------------------------------------------------------
c
c Input:  - lpar        : logical unit of the parameter file
c         - lmes        : logical unit of the message file
c         - nx,ny,nz    : number of grid points
c         - z           : z-coordinates of the volume corners
c         - dxc,dyc,dzc : space step in the 3 directions
c         - snx,sny,snz : suface*normal of the control volumes
c         - zc          : z-coordinate of the volume center
c         - vc          : volume of the control volumes
c         - time        : starting GMT time [s]
c         - alati       : latitude of the calculation domain [°]
c         - along       : longitude of the calculation domain [°]
c         - idate       : date of start (YYMMDD)
c         - rair        : gas constant for dry air
c         - cp          : specific heat capacity by constant pressure
c         - p0          : pressure at the reference level
c         - grav        : gravitation
c         - fracgrid    : landuse
c         - tprint      : print time correction (usually GMT - Local time)
c         - dtext       : external (user's) time step
c
c Output: - da          : air density at the center of the volume
c         - ah          : absolute humidity at the center of the volume
c         - rh          : relative humidity at the center of the volume
c         - temp        : temperature
c         - pr          : pressure
c         - cdz         : diffusion coefficient
c         - us          : friction velocity
c         - al          : inverse of the Monin-Obukhov lenght
c         - ws          : convective velocity scale
c
c Local:  - swhumtyp    : =1: calculation of the relative humidity
c                         =2: calculation of the absolute humidity
c         - ltcorr      : local time correction (GMT - Local time)
c         
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

c ---------------------------------------------------------------------

       integer lpar,lmes,nx,ny,nz,idate,swhumtyp,nprof,ix,iy,iz
       integer celltype

       real z,dxc,dyc,dzc,snx,sny,snz,vc,zc,cdz,us,al,ws,ltcorr,tprint
       real time,alati,along,rair,cp,p0,grav,degrad,rcp,dtext
       real da,ah,rh,pt,temp,pr
       real pt0,dptdz,zsl,utop,wd,z0,zml,mixonsur,dptday,dptnight
       real pttop,ptgrd,u,v,w,rhprof,zrhprof,mixlay,fracgrid
       real prtime

       logical swprmet/.true./
c ---------------------------------------------------------------------

       parameter (degrad=0.01745329251994)
       
       dimension z(nzm+1,nym+1,nxm+1)
       dimension dxc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dyc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension dzc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension snx(3,nzm,nym,nxm+1),sny(3,nzm,nym+1,nxm)
       dimension snz(3,nzm+1,nym,nxm)       
       dimension zc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension vc(0:nzm+1,0:nym+1,0:nxm+1)

       dimension da(0:nzm+1,0:nym+1,0:nxm+1)
       dimension ah(0:nzm+1,0:nym+1,0:nxm+1)
       dimension rh(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pt(0:nzm+1,0:nym+1,0:nxm+1)
       dimension temp(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pr(0:nzm+1,0:nym+1,0:nxm+1)

       dimension u(0:nzm+1,0:nym+1,0:nxm+1),v(0:nzm+1,0:nym+1,0:nxm+1)
       dimension w(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pttop(0:nym+1,0:nxm+1)
       dimension ptgrd(0:nym+1,0:nxm+1)
       dimension cdz(nzm+1,nym,nxm)
       dimension rhprof(npm),zrhprof(npm)
       dimension mixlay(0:nym+1,0:nxm+1)
       dimension us(nym,nxm),al(nym,nxm),ws(nym,nxm)
       dimension fracgrid(nxm,nym,nlumax),celltype(nym,nxm)

c ---------------------------------------------------------------------

       rcp=rair/cp
       

c     Identify gridcells with dominance of water at the surface
c     (celltype=0) and land (celltype=1)
c     ---------------------------------------------------------

       do iy=1,ny
       do ix=1,nx
        if(fracgrid(ix,iy,19).gt.0.5.or.fracgrid(ix,iy,20).gt.0.5.
     &     or.fracgrid(ix,iy,21).gt.0.5.
     &     or.fracgrid(ix,iy,22).gt.0.5.
     &     or.fracgrid(ix,iy,23).gt.0.5) then
         celltype(iy,ix)=0
        else
         celltype(iy,ix)=1
        end if
       end do
       end do


c     Read the general parameter
c     --------------------------

       call rpcalmet (lpar,lmes,time,pt0,dptdz,zml,utop,wd,z0,ltcorr,
     &                mixonsur,dptday,dptnight,nprof,rhprof,zrhprof,
     &                swhumtyp,swprmet)


c     Calculate a potential temperature "wave" (24h cycle)
c     ----------------------------------------------------
       
       call ptwave (nx,ny,nz,z,alati,along,idate,time,pt0,dptdz,
     &              celltype,dptday,dptnight,pttop,ptgrd,ltcorr)


c     Calculate wind velocity and turbulent diffusion coefficient
c     -----------------------------------------------------------

       call dyna3D (nx,ny,nz,dzc,grav,ptgrd,pttop,zml,utop,wd,z0,
     &              mixonsur,u,v,cdz,zsl,mixlay,us,al,ws)


c     Calculation and interpolation of hydrostatic initial conditions
c     ---------------------------------------------------------------

       call hydr (lmes,nx,ny,nz,zc,rair,cp,p0,grav,pt0,dptdz,da,pt,pr)

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        temp(iz,iy,ix)=pt(iz,iy,ix)*(pr(iz,iy,ix)/p0)**rcp
       end do
       end do
       end do


c     Calculation of the absolute or relative humidity
c     ------------------------------------------------

       if (swhumtyp.eq.1) then   !calculate the absolute humidity

        call rel_abs (lmes,nx,ny,nz,zc,nprof,rhprof,zrhprof,pt,pr,
     &                rh,p0,rair,cp,ah)

       else                      !calculate the relative humidity
  
        call abs_rel (lmes,nx,ny,nz,zc,nprof,rhprof,zrhprof,pt,pr,
     &                ah,p0,rair,cp,rh)

       end if

       call filbor (nx,ny,nz,u)
       call filbor (nx,ny,nz,v)
       call filbor (nx,ny,nz,w)
       call filbor (nx,ny,nz,da)
       call filbor (nx,ny,nz,ah)
       call filbor (nx,ny,nz,rh)

       if (swprmet) then
c -- Printing at the middle of the time step for better correspondance with
c    tapom general output.
          prtime = time + dtext/2
          call prmeteocdf(lpar,nx,ny,nz,dxc,dyc,dzc,tprint,prtime,idate,
     &                    u,v,pt,rh,ah,pr,cdz,mixlay,pttop,ptgrd,pt0,
     &                    dptdz,zsl,celltype,us,al,ws)
       endif

       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

      subroutine prmeteocdf(lpar,nx,ny,nz,dxc,dyc,dzc,tprint,time,idate,
     &                      u,v,pt,rh,ah,pr,cdz,mixlay,pttop,ptgrd,pt0,
     &                      dptdz,zsl,celltype,us,al,ws)
     
      implicit none

      include 'dim.h'
      include 'netcdf.inc'

C input:
      integer nx,ny,nz,lpar,idate
      integer celltype(nym,nxm)
      real time,tprint,timeatt
      real dxc(0:nzm+1,0:nym+1,0:nxm+1),dyc(0:nzm+1,0:nym+1,0:nxm+1)
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)
      real u(0:nzm+1,0:nym+1,0:nxm+1),v(0:nzm+1,0:nym+1,0:nxm+1)
      real pt(0:nzm+1,0:nym+1,0:nxm+1),rh(0:nzm+1,0:nym+1,0:nxm+1)
      real ah(0:nzm+1,0:nym+1,0:nxm+1),pr(0:nzm+1,0:nym+1,0:nxm+1)
      real mixlay(0:nym+1,0:nxm+1),cdz(nzm+1,nym,nxm)
      real us(nym,nxm),al(nym,nxm),ws(nym,nxm)
      real pttop(0:nym+1,0:nxm+1),ptgrd(0:nym+1,0:nxm+1)
      real pt0,dptdz,zsl
      real utmp(nxm*nym*nzm),vtmp(nxm*nym*nzm),pttmp(nxm*nym*nzm)
      real rhtmp(nxm*nym*nzm),ahtmp(nxm*nym*nzm),prtmp(nxm*nym*nzm)
      real mixlaytmp(nxm*nym),pttoptmp(nxm*nym),ptgrdtmp(nxm*nym)
      real cdztmp(nxm*nym*nzm),ustmp(nxm*nym),altmp(nxm*nym)
      real wstmp(nxm*nym)

C output:

C netCDF:
      integer ncid,tdimid(1),timeid,Xdimid(1),Ydimid(1),Zdimid(1),Xid,Yid,Zid
      integer Yid, Zid
      integer xyztdimids(4),xytdimids(3),xyzdimids(3),xydimids(2)
      integer uid,vid,ptid,rhid,ahid,prid,mlid,pttopid,ptgrdid,cdzid
      integer pt0id,dptdzid,zslid,cellid,usid,alid,wsid
      integer indx1(1),start4(4),count4(4),start3(3),count3(3),indx2(2)

C local:
      integer ix,iy,iz,ntime,ipos,tol/0.5/
      real x,dx(nxm),yy,dy(nym),z,tstart,cdftime
      logical first
      save first,tstart
      character*40 tunits
      character*100 metout
      character*15 where/'prmeteocdf'/

      save metout
      data first /.true./
      data z /0./, x /0./, yy /0./

      
      if (first) then
       call getmetout(lpar,metout)
       call checkfilename(metout)
       call cdf(nf_create(metout,NF_NOCLOBBER,ncid),where)
       call cdf(nf_def_dim(ncid,'time',NF_UNLIMITED,tdimid),where)
       call cdf(nf_def_var
     &          (ncid,'time',NF_REAL,1,tdimid,timeid),where)
       tstart=time
       timeatt=time-tprint
       if (timeatt.lt.0.) timeatt=timeatt+86400.
       if (timeatt.gt.86400.) timeatt=timeatt-86400.
       call mktunits(idate,timeatt,tunits)
       call cdf(nf_put_att_text
     &          (ncid,timeid,'units',33,tunits),where)
       call cdf(nf_def_dim(ncid,'X',nx,Xdimid),where)
       call cdf(nf_def_var(ncid,'X',NF_REAL,1,Xdimid,Xid),where)
       call cdf(nf_put_att_text(ncid,Xid,'units',2,'km'),where)
       call cdf(nf_def_dim(ncid,'Y',ny,Ydimid),where)
       call cdf(nf_def_var(ncid,'Y',NF_REAL,1,Ydimid,Yid),where)
       call cdf(nf_put_att_text(ncid,Yid,'units',2,'km'),where)
       call cdf(nf_def_dim(ncid,'Z',nz,Zdimid),where)
       call cdf(nf_def_var(ncid,'Z',NF_REAL,1,Zdimid,Zid),where)
       call cdf(nf_put_att_text(ncid,Zid,'units',1,'m'),where)

       call ivect4(Xdimid(1),Ydimid(1),Zdimid(1),tdimid(1),xyztdimids)
       call ivect3(Xdimid(1),Ydimid(1),tdimid(1),xytdimids)
       call ivect3(Xdimid(1),Ydimid(1),Zdimid(1),xyzdimids)
       call ivect2(Xdimid(1),Ydimid(1),xydimids)
          
       call cdf(nf_def_var(ncid,'u',NF_REAL,4,xyztdimids,uid),where)
       call cdf(nf_put_att_text(ncid,uid,'units',5,'m*s¯¹'),where)
       call cdf(nf_def_var(ncid,'v',NF_REAL,4,xyztdimids,vid),where)
       call cdf(nf_put_att_text(ncid,vid,'units',5,'m*s¯¹'),where)
       call cdf(nf_def_var(ncid,'pt',NF_REAL,4,xyztdimids,ptid),where)
       call cdf(nf_put_att_text(ncid,ptid,'units',1,'K'),where)
       call cdf(nf_def_var(ncid,'rh',NF_REAL,4,xyztdimids,rhid),where)
       call cdf(nf_put_att_text(ncid,rhid,'units',1,'%'),where)
       call cdf(nf_def_var(ncid,'ah',NF_REAL,4,xyztdimids,ahid),where)
       call cdf(nf_put_att_text(ncid,ahid,'units',6,'kg*m¯³'),where)
       call cdf(nf_def_var(ncid,'pr',NF_REAL,4,xyztdimids,prid),where)
       call cdf(nf_put_att_text(ncid,prid,'units',2,'Pa'),where)
       call cdf(nf_def_var(ncid,'cdz',NF_REAL,4,xyztdimids,cdzid),where)
       call cdf(nf_put_att_text(ncid,cdzid,'units',6,'m²*s¯¹'),where)

       call cdf(nf_def_var(ncid,'mixlay',NF_REAL,3,xytdimids,mlid),
     &      where)
       call cdf(nf_put_att_text(ncid,mlid,'units',1,'m'),where)
       call cdf(nf_def_var(ncid,'pttop',NF_REAL,3,xytdimids,pttopid),
     &      where)
       call cdf(nf_put_att_text(ncid,pttopid,'units',1,'K'),where)
       call cdf(nf_def_var(ncid,'ptgrd',NF_REAL,3,xytdimids,ptgrdid),
     &      where)
       call cdf(nf_put_att_text(ncid,ptgrdid,'units',1,'K'),where)
       call cdf(nf_def_var(ncid,'us',NF_REAL,3,xytdimids,usid),where)
       call cdf(nf_put_att_text(ncid,usid,'units',3,'m/s'),where)
       call cdf(nf_def_var(ncid,'al',NF_REAL,3,xytdimids,alid),where)
       call cdf(nf_put_att_text(ncid,alid,'units',3,'1/m'),where)
       call cdf(nf_def_var(ncid,'ws',NF_REAL,3,xytdimids,wsid),where)
       call cdf(nf_put_att_text(ncid,wsid,'units',3,'m/s'),where)

       call cdf(nf_def_var(ncid,'celltype',NF_INT,2,xydimids,cellid),
     &      where)
       call cdf(nf_put_att_text(ncid,cellid,'units',1,'-'),where)

       call cdf(nf_def_var(ncid,'pt0',NF_REAL,1,tdimid,pt0id),where)
       call cdf(nf_put_att_text(ncid,pt0id,'units',1,'K'),where)
       call cdf(nf_def_var(ncid,'dptdz',NF_REAL,1,tdimid,dptdzid),where)
       call cdf(nf_put_att_text(ncid,dptdzid,'units',5,'K*m¯¹'),where)
       call cdf(nf_def_var(ncid,'zsl',NF_REAL,1,tdimid,zslid),where)
       call cdf(nf_put_att_text(ncid,zslid,'units',1,'m'),where)
         
       call cdf(nf_enddef(ncid),where)

C -- Pour les cas simples!!
       do iz=1,nz
        z = z + dzc(iz,1,1)
               indx1(1) = iz
        call cdf(nf_put_var1_real(ncid,Zid,indx1,z),where)
       enddo
       call rexy(lpar,dx,dy)
       do ix=1,nx
        x = x + dx(ix)
               indx1(1) = ix
        call cdf(nf_put_var1_real(ncid,Xid,indx1,x),where)
       enddo
       do iy=1,ny
        yy = yy + dy(iy)
               indx1(1) = iy
        call cdf(nf_put_var1_real(ncid,Yid,indx1,yy),where)
       enddo

       call cdf(nf_inq_varid(ncid,'celltype',cellid),where)

       do ix=1,nx
       do iy=1,ny
        call ivect2(ix,iy,indx2)
        call cdf(nf_put_var1_int(ncid,cellid,indx2,celltype(iy,ix)),
     &       where)
       end do
       end do

       first = .false.
       
      else
       call cdf(nf_open(metout,NF_WRITE,ncid),where)
       call cdf(nf_inq_dimid(ncid,'time',tdimid),where)
       call cdf(nf_inq_dimlen(ncid,tdimid,ntime),where)
       call cdf(nf_inq_varid(ncid,'time',timeid),where)
       call cdf(nf_inq_dimid(ncid,'X',Xdimid),where)
       call cdf(nf_inq_varid(ncid,'X',Xid),where)
       call cdf(nf_inq_dimid(ncid,'Y',Ydimid),where)
       call cdf(nf_inq_varid(ncid,'Y',Yid),where)
       call cdf(nf_inq_dimid(ncid,'Z',Zdimid),where)
       call cdf(nf_inq_varid(ncid,'Z',Zid),where)
          
       call cdf(nf_inq_varid(ncid,'u',uid),where)
       call cdf(nf_inq_varid(ncid,'v',vid),where)
       call cdf(nf_inq_varid(ncid,'pt',ptid),where)
       call cdf(nf_inq_varid(ncid,'rh',rhid),where)
       call cdf(nf_inq_varid(ncid,'ah',ahid),where)
       call cdf(nf_inq_varid(ncid,'pr',prid),where)
       call cdf(nf_inq_varid(ncid,'cdz',cdzid),where)
       call cdf(nf_inq_varid(ncid,'mixlay',mlid),where)
       call cdf(nf_inq_varid(ncid,'pttop',pttopid),where)
       call cdf(nf_inq_varid(ncid,'ptgrd',ptgrdid),where)
       call cdf(nf_inq_varid(ncid,'us',usid),where)
       call cdf(nf_inq_varid(ncid,'al',alid),where)
       call cdf(nf_inq_varid(ncid,'ws',wsid),where)
       call cdf(nf_inq_varid(ncid,'pt0',pt0id),where)
       call cdf(nf_inq_varid(ncid,'dptdz',dptdzid),where)
       call cdf(nf_inq_varid(ncid,'zsl',zslid),where)
      endif

C -- Time:
      cdftime = int(time + tol - tstart)
               indx1(1) = ntime+1
      call cdf(nf_put_var1_real(ncid,timeid,indx1,cdftime),where)

      call ivect4(1,1,1,ntime+1,start4)
      call ivect4(nx,ny,nz,1,count4)

      do ix=1,nx
      do iy=1,ny
      do iz=1,nz
       ipos = ix+(iy-1)*nx+(iz-1)*nx*ny
       utmp(ipos)=u(iz,iy,ix)
       vtmp(ipos)=v(iz,iy,ix)
       pttmp(ipos)=pt(iz,iy,ix)
       rhtmp(ipos)=rh(iz,iy,ix)
       ahtmp(ipos)=ah(iz,iy,ix)
       prtmp(ipos)=pr(iz,iy,ix)
       cdztmp(ipos)=cdz(iz,iy,ix)
      end do
      end do
      end do

      call cdf(nf_put_vara_real(ncid,uid,start4,count4,utmp),where)
      call cdf(nf_put_vara_real(ncid,vid,start4,count4,vtmp),where)
      call cdf(nf_put_vara_real(ncid,ptid,start4,count4,pttmp),where)
      call cdf(nf_put_vara_real(ncid,rhid,start4,count4,rhtmp),where)
      call cdf(nf_put_vara_real(ncid,ahid,start4,count4,ahtmp),where)
      call cdf(nf_put_vara_real(ncid,prid,start4,count4,prtmp),where)
      call cdf(nf_put_vara_real(ncid,cdzid,start4,count4,cdztmp),where)
      
      call ivect3(1,1,ntime+1,start3)
      call ivect3(nx,ny,1,count3)

      do ix=1,nx
      do iy=1,ny
       ipos = ix+(iy-1)*nx
       mixlaytmp(ipos)=mixlay(iy,ix)
       pttoptmp(ipos)=pttop(iy,ix)
       ptgrdtmp(ipos)=ptgrd(iy,ix)
       ustmp(ipos)=us(iy,ix)
       altmp(ipos)=al(iy,ix)
       wstmp(ipos)=ws(iy,ix)
      end do
      end do

      call cdf(nf_put_vara_real(ncid,mlid,start3,count3,mixlaytmp),
     &     where)
      call cdf(nf_put_vara_real(ncid,pttopid,start3,count3,pttoptmp),
     &     where)
      call cdf(nf_put_vara_real(ncid,ptgrdid,start3,count3,ptgrdtmp),
     &     where)
      call cdf(nf_put_vara_real(ncid,usid,start3,count3,ustmp),where)
      call cdf(nf_put_vara_real(ncid,alid,start3,count3,altmp),where)
      call cdf(nf_put_vara_real(ncid,wsid,start3,count3,wstmp),where)

               indx1(1) = ntime+1
      call cdf(nf_put_var1_real(ncid,pt0id,indx1,pt0),where)
               indx1(1) = ntime+1
      call cdf(nf_put_var1_real(ncid,dptdzid,indx1,dptdz),where)
               indx1(1) = ntime+1
      call cdf(nf_put_var1_real(ncid,zslid,indx1,zsl),where)

      
      call cdf(nf_close(ncid),where)


      return
      end

C-------------------------------------------------------------------------

         subroutine rexy(lpar,dx,dy)

         implicit none

         include 'dim.h'


c -- input:
         integer lpar

c -- output:         
         real dx(nxm),dy(nym)

c -- local:
         integer nx,ny,ix,iy,nr,dr
         character*100 line

 10      read(lpar,'(a100)',END=60) line
         if (index
     &        (line,'Grid cell dimensions in X direction').ne.0) then
            nx = 0         
 30         read(lpar,*,ERR=40) nr,dr
            nx=nx+nr
            do ix=nx-nr+1,nx
               dx(ix) = dr
            end do
            go to 30
 40      end if 
         if (index
     &        (line,'Grid cell dimensions in Y direction').ne.0) then
            ny=0
 50         read(lpar,*,ERR=60) nr,dr
            ny=ny+nr       
            do iy=ny-nr+1,ny
               dy(iy)=dr
            end do
            go to 50
         else
            goto 10
         endif

 60       continue
          
          rewind(lpar)
          
         return
         end
C---------------------------------------------------------------------------
      subroutine getmetout(lpar,metout)
      
      implicit none

C -- input:
      integer lpar

C -- output:
      character*100 metout

C -- local:
      character*100 line,sub(2)
      integer nsub

c Read the command file
c ---------------------
       
 10   read(lpar,'(A100)',END=20) line
      if (index(line,'Name of the output meteo').ne.0) then
         read(lpar,'(A100)') metout
         call ckisub(metout,sub,nsub)
            if (nsub.gt.2) then
               print*, 'Error reading the meteo output file name'
               print*, 'The name must not contain any space'//
     &              ' character'
               stop
            end if
            metout = sub(1)
       end if
      go to 10
      
 20   continue
      rewind(lpar)

      return
      end

c ===6=8===============================================================72
c ===6=8===============================================================72

      subroutine rpcalmet (lpar,lmes,time,pt0,dptdz,zml,utop,wd,
     &                      z0,ltcorr,mixonsur,dptday,dptnight,nprof,
     &                      rhprof,zrhprof,swhumtyp,swprmet)

c ---------------------------------------------------------------------
c   Read the input parameters for the calculation of the meteorology
c ---------------------------------------------------------------------
c
c Input:  - lpar     : logical unit of the parameter file
c	  - lmes     : logical unit of the message file
c         - time     : time since the beginning of the simulation [s]
c Output: - pt0      : potential temperature at the reference level
c         - dptdz    : gradient of the potential temperature
c         - zml      : height of the mixing layer
c         - utop     : wind velocity above surface layer
c         - wd       : wind direction
c         - z0       : surface roughness
c         - ltcorr   : local time correction (GMT - local time)
c         - mixonsur : Mixing layer / surface layer heights ratio 
c         - dptday   : max. deviation of the pot.temp. at the ground from 
c                      the value at the top of the surface layer during day
c         - dptnight : max. deviation of the pot.temp. at the ground from 
c                      the value at the top of the SL during night
c         - swhumtyp : =1: calculation of the relative humidity
c                      =2: calculation of the absolute humidity
c
c ---------------------------------------------------------------------

      implicit none

      include 'dim.h'

c ---------------------------------------------------------------------

      integer lpar,lmes
      real time,ltcorr,nhour,nmin
       
      real z0,mixonsur,dptday,dptnight,pt0,dptdz,zml,utop,wd
       
      integer istep,iprof,nstep,nprof,hhtime,swhumtyp
      real rtime,rpt0,rdptdz,rzml,rutop,rwd,alfa,timeloc,rz,relhum
      real timemet,pot,tgrad,mixlay,topvel,windir,rhprof,zrhprof

      character*100 line
      character*200 name

      logical swprmet
c ---------------------------------------------------------------------
       
      dimension timemet(nhm),pot(nhm),tgrad(nhm)
      dimension mixlay(nhm),topvel(nhm),windir(nhm)
      dimension rhprof(npm),zrhprof(npm)

c ---------------------------------------------------------------------


c Read the command file
c ---------------------

 10   read(lpar,'(A100)',END=20) line
      
      if (index(line,'Name of the output meteo').ne.0) then
         read(lpar,*) line
         if (index(line,'nothing').ne.0) swprmet = .false.
      else if (index(line,'Roughness lenght').ne.0) then
         read(lpar,*) z0
      elseif (index(line,'Mixing layer / surface layer').ne.0) then
         read(lpar,*) mixonsur
      elseif 
     &  (index(line,'Maximum daytime deviation of the pot').ne.0) then
         read(lpar,*) dptday
      elseif (index(line,'Maximum nighttime deviation').ne.0) then
         read(lpar,*) dptnight
      elseif (index(line,'Local time correction').ne.0) then
         read(lpar,*) nhour,nmin
         if (nhour.lt.0) then
            ltcorr=nhour*3600.-nmin*60.
         else
            ltcorr=nhour*3600.+nmin*60.
         endif
      elseif (index(line,'Time dependant parameters').ne.0) then
         read(lpar,'(A200)') name
         istep=0
 30      istep=istep+1
         if (istep.le.nhm+1) then
            read(lpar,*,ERR=40) rtime,rpt0,rdptdz,rzml,rutop,rwd
            hhtime=int(rtime/100)
            timemet(istep)=real(hhtime*3600+(rtime-hhtime*100)*60)
            pot(istep)=rpt0
            tgrad(istep)=rdptdz
            mixlay(istep)=rzml
            topvel(istep)=rutop
            windir(istep)=rwd
         else
            write(lmes,*) 'Error in the number of time steps'
            write(lmes,*) 'nhm in "dim.h" must be at least',istep
            stop
         end if
         go to 30
 40      nstep=istep-1
         
         timeloc=MOD(time,86400.)-ltcorr
         if(timeloc.lt.0.) timeloc=timeloc+86400.
         if(timeloc.gt.86400.) timeloc=timeloc-86400.
         
         
         if (timeloc.ge.timemet(nstep)) then !from timemet(nstep) to 23:59
            alfa=(timeloc-timemet(nstep))
     &           /(timemet(1)+86400.-timemet(nstep))
            pt0=alfa*pot(1)+(1.-alfa)*pot(nstep)
            dptdz=alfa*tgrad(1)+(1.-alfa)*tgrad(nstep)
            zml=alfa*mixlay(1)+(1.-alfa)*mixlay(nstep)
            utop=alfa*topvel(1)+(1.-alfa)*topvel(nstep)
            if (abs(windir(nstep)-windir(1)).gt.180.) then
               wd=(alfa*windir(1)+(1.-alfa)*windir(nstep))-180.
            else
               wd=alfa*windir(1)+(1.-alfa)*windir(nstep)
            end if
            
         else if (timeloc.le.timemet(1)) then !from 00:00 to timemet(1)
            alfa=(timeloc+86400.-timemet(nstep))
     &           /(timemet(1)+86400.-timemet(nstep))
            pt0=alfa*pot(1)+(1.-alfa)*pot(nstep)
            dptdz=alfa*tgrad(1)+(1.-alfa)*tgrad(nstep)
            zml=alfa*mixlay(1)+(1.-alfa)*mixlay(nstep)
            utop=alfa*topvel(1)+(1.-alfa)*topvel(nstep)
            if (abs(windir(nstep)-windir(1)).gt.180.) then
               wd=(alfa*windir(1)+(1.-alfa)*windir(nstep))-180.
            else
               wd=alfa*windir(1)+(1.-alfa)*windir(nstep)
            end if
            
         else                   !from timemet(1) to timemet(nstep)
            do istep=1,nstep-1
               if (timeloc.gt.timemet(istep).and.
     &              timeloc.le.timemet(istep+1)) then
                  alfa=(timeloc-timemet(istep))
     &                 /(timemet(istep+1)-timemet(istep))
                  pt0=alfa*pot(istep+1)+(1.-alfa)*pot(istep)
                  dptdz=alfa*tgrad(istep+1)+(1.-alfa)*tgrad(istep)
                  zml=alfa*mixlay(istep+1)+(1.-alfa)*mixlay(istep)
                  utop=alfa*topvel(istep+1)+(1.-alfa)*topvel(istep)
                  if (abs(windir(istep+1)-windir(istep)).gt.180.) then
                     wd=(alfa*windir(istep)+(1.-alfa)
     &                  *windir(istep+1))-180.
                  else
                     wd=alfa*windir(istep)+(1.-alfa)*windir(istep+1)
                  end if
               end if
            end do
         end if
      end if
      if (index(line,'Altitude dependant parameters').ne.0) then
         read(lpar,'(A200)') name
         if (index(name,'Relative Humidity').ne.0) then
            swhumtyp=1
         else if (index(name,'Absolute Humidity').ne.0) then
            swhumtyp=2
         else
            write(lmes,*) 'Error in file trpchem.par: precise if the'
            write(lmes,*) ' humidity is Absolute or Relative!'
            stop
         end if
         iprof=0
 60      iprof=iprof+1
         if (iprof.le.npm+1) then
            read(lpar,*,ERR=70) rz,relhum
            rhprof(iprof)=relhum
            zrhprof(iprof)=rz
         else
            write(lmes,*) 'Error in the number of profile steps'
            write(lmes,*) 'npm in "dim.h" must be at least',iprof
            stop
         end if
         go to 60
 70      nprof=iprof-1
      end if
      
      go to 10
      
 20   continue

      rewind(lpar)


      return
      end
       
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine ptwave (nx,ny,nz,z,alati,along,idate,time,pt0,dptdz,
     &                    celltype,dptday,dptnight,pttop,ptgrd,
     &                    ltcorr)


c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +       Subroutine prepared by Y.-A. Roulet and A. Clappier       +
c     +            Ecole Polytechnique Federale de Lausanne             +
c     +    DGR - IGE - Laboratoire de Pollution de l'Air et des Sols    +
c     +                   tel.: ++41 21-693-61-60                       +
c     +    Email: yves-alain.roulet@epfl.ch, alain.clappier@epfl.ch     + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c
c -----------------------------------------------------------------------
c           Calculation of a 24h potential temperature evolution
c -----------------------------------------------------------------------
c
c Input:  - nx,ny,nz : number of grid cells
c         - z        : z-coordinates of the volume corners
c         - along    : longitude of the calculation domain [°]
c         - alati    : latitude of the calculation domain [°]
c         - idate    : date of start (YYMMDD)
c         - time     : starting local time [s]
c         - pt0      : potential temperature at the reference level
c         - dptdz    : gradient of the potential temperature
c         - dptday   : max. deviation of the pot.temp. at the ground from 
c                      the value at the top of the surface layer during day
c         - dptnight : max. deviation of the pot.temp. at the ground from 
c                      the value at the top of the surface layer during night
c         - celltype : =1: cell=land, =0: cell=sea/lake
c         - ltcorr   : local time correction (GMT - Local time)
c
c Output: - pttop    : potential temperature at the top of the surface layer
c         - ptgrd    : potential temperature at the ground
c
c Local:  - timeloc  : time [s], varies from 0 to 86400
c         - srise    : sunrise [s], calculated with ut (output from zenith)
c         - sset     : sunset [s], calculated with ut (output from zenith)
c         - factor   : variation of the pot.temp. at the ground
c                      relative to the pot.temp. at the surf.layer top
c         - ut       : local time in decimal UT (e.g. 16.25 means 16h15)
c         - azim     : azimuth (degrees)
c         - zen      : solar zenith angle (degrees)
c         - zr       : solar zenith angle (rad)
c
c -----------------------------------------------------------------------
       
       implicit none
       
       include 'dim.h'

c -----------------------------------------------------------------------
       integer nx,ny,nz,idate,i,celltype,ix,iy,itime,it0,it1

       real z,along,alati,time,pt0,dptdz,dptday,dptnight
       real timeloc,dtref1,dtref2,srise,sset,alfa,ltcorr,solang
       real factday,factnight,ut,azim,zen,zr,topo,pttop,ptgrd

       logical first

       save first,srise,sset,dtref1,dtref2,solang

c -----------------------------------------------------------------------

       dimension z(nzm+1,nym+1,nxm+1)
       
       dimension pttop(0:nym+1,0:nxm+1),ptgrd(0:nym+1,0:nxm+1)
       dimension factday(12),factnight(12),solang(96)
       dimension celltype(nym,nxm)

       data first /.true./
       
       save factnight,factday
c -----------------------------------------------------------------------
c      Factor for the potential temperature evolution over 24h
c      factnight(1)=sunset, factnight(12)=sunrise-1
        data (factnight(i),i=1,12) /0.19,0.01,-0.15,-0.30,-0.44,-0.57,
     &   -0.59,-0.61,-0.71,-0.80,-0.88,-0.95/
     
c      factday(1)=sunrise, factday(12)=sunset-1
        data (factday(i),i=1,12) /-1.00,-0.42,0.29,0.59,0.79,0.96,0.97,
     &   1.00,0.96,0.90,0.75,0.52/
c -----------------------------------------------------------------------

     
c      Potential temperature at the surface layer top
c      ----------------------------------------------

       do ix=1,nx
       do iy=1,ny
        topo=(z(1,iy,ix)+z(1,iy,ix+1)+z(1,iy+1,ix+1)+z(1,iy+1,ix))/4
        pttop(iy,ix)=dptdz*(topo)+pt0
       end do
       end do


c     Calculation of the sunrise and sunset time using subroutine zenith
c     ------------------------------------------------------------------


       if (first) then

          do itime=1,96
             ut=real(itime/4.)  !calling zenith every fifteen minutes
             call zenith(alati,along,idate,ut,azim,zen,zr)
             solang(itime)=zen
          end do
          
          do itime=1,95
             if(solang(itime).le.90.and.solang(itime+1).gt.90.) then
                sset=real((itime+1)/4.)*3600.
                if(sset.gt.86400.) sset=sset-86400.
             endif
             if(solang(itime).ge.90.and.solang(itime+1).lt.90.) then
                srise=real((itime+1)/4.)*3600.
                if(srise.gt.86400.) srise=srise-86400.
             endif
          end do

          srise=srise-ltcorr
          sset=sset-ltcorr
          
          if(sset.lt.0.) sset=sset+86400.
          if(sset.gt.86400.) sset=sset-86400.
          if(srise.lt.0.) srise=srise+86400.
          if(srise.gt.86400.) srise=srise-86400.
          
          dtref1=(sset-srise)/12.
          dtref2=(86400.-sset+srise)/12.
          
          do i=1,12
             if(factday(i).gt.0) factday(i)=factday(i)*dptday
             if(factday(i).lt.0) factday(i)=factday(i)*-1*dptnight
             if(factnight(i).gt.0) factnight(i)=factnight(i)*dptday
             if(factnight(i).lt.0) factnight(i)=factnight(i)*-1*dptnight
          enddo
          
          first=.false.
          
       end if


c      Potential temperature at the ground
c      -----------------------------------

       timeloc=MOD(time,86400.)-ltcorr
       if(timeloc.lt.0.) timeloc=timeloc+86400.
       if(timeloc.gt.86400.) timeloc=timeloc-86400.
               
       if (timeloc.ge.sset) then           !from sunset to 23:59
        it0=int((timeloc-sset)/dtref2)+1
        it1=it0+1
        alfa=(timeloc-(sset+(it0-1)*dtref2))/dtref2
        do ix=1,nx
        do iy=1,ny
         if (celltype(iy,ix).ne.0) then
          ptgrd(iy,ix)=pttop(iy,ix)+
     &                (alfa*factnight(it1)+(1.-alfa)*factnight(it0))
         else
          ptgrd(iy,ix)=pttop(iy,ix)
         end if
        end do
        end do

       else if (timeloc.lt.srise) then     !from 00:00 to sunrise-1
        it0=int((timeloc+86400.-sset)/dtref2)+1
        it1=it0+1
        if (it1.le.12) then
         alfa=(timeloc-((it0-1)*dtref2-(86400.-sset)))/dtref2
         do ix=1,nx
         do iy=1,ny
          if (celltype(iy,ix).ne.0) then
           ptgrd(iy,ix)=pttop(iy,ix)+
     &                 (alfa*factnight(it1)+(1.-alfa)*factnight(it0))
          else
           ptgrd(iy,ix)=pttop(iy,ix)
          end if
         end do
         end do
        else
         alfa=(timeloc-((it0-1)*dtref2-(86400.-sset)))/dtref2
         do ix=1,nx
         do iy=1,ny
          if (celltype(iy,ix).ne.0) then
           ptgrd(iy,ix)=pttop(iy,ix)+
     &                 (alfa*factday(1)+(1.-alfa)*factnight(it0))
          else
           ptgrd(iy,ix)=pttop(iy,ix)
          end if
         end do
         end do
        end if  

       else                                !from sunrise to sunset-1
        it0=int((timeloc-srise)/dtref1)+1
        it1=it0+1
        if (it1.le.12) then
         alfa=(timeloc-(srise+(it0-1)*dtref1))/dtref1
         do ix=1,nx
         do iy=1,ny
          if (celltype(iy,ix).ne.0) then
           ptgrd(iy,ix)=pttop(iy,ix)+
     &                 (alfa*factday(it1)+(1.-alfa)*factday(it0))
          else
           ptgrd(iy,ix)=pttop(iy,ix)
          end if
         end do
         end do
        else
         alfa=(timeloc-(srise+(it0-1)*dtref1))/dtref1
         do ix=1,nx
         do iy=1,ny
          if (celltype(iy,ix).ne.0) then
           ptgrd(iy,ix)=pttop(iy,ix)+
     &                 (alfa*factnight(1)+(1.-alfa)*factday(it0))
          else
           ptgrd(iy,ix)=pttop(iy,ix)
          end if
         end do
         end do
        end if

       end if
        
            
       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine hydr(lmes,nx,ny,nz,zc,rair,cp,p0,grav,pt0,dptdz,
     &                 da,pt,pr)


c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c     +           Subroutine prepared by A. Clappier                    +
c     +        Ecole Polytechnique Federale de Lausanne                 +
c     +   DGR - IGE - Laboratoire de Pollution de l'Air et des Sols     +
c     +            tel.: (021)-693-61-60                                +
c     +            Email: alain.clappier@dgr.epfl.ch                    + 
c     +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c
c -----------------------------------------------------------------------
c      Calculation and interpolation of hydrostatic initial conditions
c -----------------------------------------------------------------------
c
c Input:  - lmes     : unit number of the message file
c         - nx,ny,nz : number of the grid point
c         - zc       : z-coordinate of the volume center
c         - rair     : gas constant for dry air
c         - cp       : specific heat capacity by constant pressure
c         - p0       : pressure at the reference level
c         - grav     : gravity
c         - pt0      : potential temperature at the reference level
c         - dptdz    : gradient of the potential temperature
c
c Output: - da       : air density perturbation
c         - pt       : potential temperature
c         - pr       : pressure
c
c -----------------------------------------------------------------------
       
       implicit none
       
       include 'dim.h'

c -----------------------------------------------------------------------
       integer lmes,nx,ny,nz,ix,iy,iz,nref,iref

       real zc,rair,cp,p0,grav,pt0,dptdz,da,pt,pr,degrad
       
       real prhref,dahref,pthref,zref,dzref
       real zmax,rcp,cpr,zcenter

c -----------------------------------------------------------------------
       
       parameter (nref=300)
       parameter (degrad=0.01745329251994)

       dimension zc(0:nzm+1,0:nym+1,0:nxm+1)
 
       dimension da(0:nzm+1,0:nym+1,0:nxm+1)       
       dimension pt(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pr(0:nzm+1,0:nym+1,0:nxm+1)
   
       dimension prhref(nref),dahref(nref),pthref(nref),zref(nref)
       
c -----------------------------------------------------------------------
       
       
       zmax=30000.

       rcp=rair/cp
       cpr=cp/rair


c Calculation of the hydrostatic reference
c ----------------------------------------

       dzref=zmax/(nref-1)
              
        do iref=1,nref
         zref(iref)=(iref-1)*dzref
         pthref(iref)=pt0+dptdz*zref(iref)
        end do
     
        prhref(1)=p0
        do iref=2,nref
         prhref(iref)=(prhref(iref-1)**rcp
     &               -abs(grav)*p0**rcp/cp*dzref/2.
     &                *(1./pthref(iref)+1./pthref(iref-1)))**cpr
        end do

        do iref=1,nref
         dahref(iref)=prhref(iref)/rair
     &              /pthref(iref)/(prhref(iref)/p0)**rcp
        end do        
       
       
c Interpolation of the hydrostatic state
c --------------------------------------

       do iy=0,ny+1
       do ix=0,nx+1
       do iz=0,nz+1
        zcenter=zc(iz,iy,ix)
        call intpro(zcenter,nref,dahref,zref,da(iz,iy,ix))
        call intpro(zcenter,nref,pthref,zref,pt(iz,iy,ix))
       end do
       end do
       end do

       do iy=0,ny+1
       do ix=0,nx+1
       do iz=0,nz+1
        pr(iz,iy,ix)=(da(iz,iy,ix)*rair
     &                *pt(iz,iy,ix)*p0**(-rcp))
     &                **(1./(1.-rcp))
       end do
       end do
       end do
       
       
       return
       end


c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine rel_abs (lmes,nx,ny,nz,zc,nprof,rhprof,zrhprof,pt,pr,
     &                     rh,p0,rair,cp,ah)

c ---------------------------------------------------------------------
c                Calculation of the absolute humidity
c ---------------------------------------------------------------------
c
c Input:  - lmes     : logical unit of the message file
c	  - nx,ny,nz : number of grid points
c         - zc       : z-coordinate of the volume center
c         - nprof    : number of level in the profile
c         - rhprof   : relative humidity at each level of the profile
c         - zrhprof  : space step between two level of the profile
c         - pt       : potential temperature
c         - pr       : pressure
c         - rh       : relative humidity
c         - p0       : pressure at the reference level
c         - rair     : gas constant for dry air
c         - cp       : specific heat capacity by constant pressure
c
c Output: - ah       : absolute humidity
c
c ---------------------------------------------------------------------

       implicit none
       
       include 'dim.h'

c -----------------------------------------------------------------------
       integer lmes,ix,iy,iz,nx,ny,nz,nprof

       real zc,rhprof,zrhprof,pt,pr,rh,p0,rair,cp
       real ah,temp,rcp,esat,qsat,zcenter
       
c ---------------------------------------------------------------------
       
       dimension zc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pt(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pr(0:nzm+1,0:nym+1,0:nxm+1)
       dimension rh(0:nzm+1,0:nym+1,0:nxm+1)

       dimension ah(0:nzm+1,0:nym+1,0:nxm+1)
       dimension rhprof(npm),zrhprof(npm)

c ---------------------------------------------------------------------


       rcp=rair/cp


       do ix=1,nx
       do iy=1,ny
       do iz=1,nz


c     Calculation of the absolute humidity ah in [kg*m-3] using the 
c     relative humidity rh in [%]
c     -------------------------------------------------------------
   
        zcenter=zc(iz,iy,ix)
        call intpro(zcenter,nprof,rhprof,zrhprof,rh(iz,iy,ix))

        temp=pt(iz,iy,ix)*(pr(iz,iy,ix)/p0)**rcp
        esat=(0.61078e+3)*exp(17.2694*(temp-273.16)/(temp-35.86))
cc        esat=0.6112e+3*exp(17.67*(temp-273.16)/(temp-29.66))   !Stull p.276
        qsat=0.622*esat/(pr(iz,iy,ix)-esat)
        ah(iz,iy,ix)=qsat*rh(iz,iy,ix)/100.
       
       end do
       end do
       end do
       
       
       return
       end
       
c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine abs_rel (lmes,nx,ny,nz,zc,nprof,rhprof,zrhprof,pt,pr,
     &                     ah,p0,rair,cp,rh)

c ---------------------------------------------------------------------
c            Calculation of the relative humidity
c ---------------------------------------------------------------------
c
c Input:  - lmes     : logical unit of the message file
c	  - nx,ny,nz : number of grid points
c         - zc       : z-coordinate of the volume center
c         - nprof    : number of level in the profile
c         - rhprof   : relative humidity at each level of the profile
c         - zrhprof  : space step between two level of the profile
c         - pt       : potential temperature
c         - pr       : pressure
c         - p0       : pressure at the reference level
c         - rair     : gas constant for dry air
c         - cp       : specific heat capacity by constant pressure
c
c Output: - ah       : absolute humidity
c         - rh       : relative humidity
c
c ---------------------------------------------------------------------

       implicit none
       
       include 'dim.h'

c -----------------------------------------------------------------------
       integer lmes,ix,iy,iz,nx,ny,nz,nprof

       real zc,rhprof,zrhprof,pt,pr,ah,p0,rair,cp
       real rh,temp,rcp,esat,qsat,zcenter
  
c ---------------------------------------------------------------------
     
       dimension zc(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pt(0:nzm+1,0:nym+1,0:nxm+1)
       dimension pr(0:nzm+1,0:nym+1,0:nxm+1)
       dimension ah(0:nzm+1,0:nym+1,0:nxm+1)

       dimension rh(0:nzm+1,0:nym+1,0:nxm+1)
       dimension rhprof(npm),zrhprof(npm)

c ---------------------------------------------------------------------


       rcp=rair/cp


       do ix=1,nx
       do iy=1,ny
       do iz=1,nz


c     Calculation of the relative humidity rh in [%] using the abolute
c     humidity ah [kg*m-3]
c     ----------------------------------------------------------------

        zcenter=zc(iz,iy,ix)
        call intpro(zcenter,nprof,rhprof,zrhprof,ah(iz,iy,ix))

        temp=pt(iz,iy,ix)*(pr(iz,iy,ix)/p0)**rcp
        esat=(0.61078e+3)*exp(17.2694*(temp-273.16)/(temp-35.86))
cc        esat=0.6112e+3*exp(17.67*(temp-273.16)/(temp-29.66))   !Stull p.276
        qsat=0.622*esat/(pr(iz,iy,ix)-esat)
        rh(iz,iy,ix)=100.*ah(iz,iy,ix)/qsat

       end do
       end do
       end do
       
       
       return
       end
       
c ===6=8===============================================================72
