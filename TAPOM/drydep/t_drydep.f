
      subroutine drydep(nx,ny,ns,dt,dzc,rs,Ustar,Rmol,Z0,
     &                  nlands,fracgrid,surfres,Slist,swaero,depvel)

      implicit none

      include 'dim.h'

c     input:
      integer nx,ny,ns
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)
      real rs(nym,nxm),dt
      real ustar(nym,nxm),rmol(nym,nxm),z0(nym,nxm)
      integer nlands
      real fracgrid(nxm,nym,nlumax),surfres(nlumax,5,nsm)
      character*5 slist(nsm)
      logical swaero

c     output
      real depvel(nsm,nym,nxm)

c     local:
      integer ix,iy,is,il,i
      double precision frac(nlumax)
      double precision dz1,Ustar0D,Rmol0D,Rad,Z00D
      double precision srfres(nlumax,5,nsm)
      double precision vgs(nsm,nlumax)
      double precision vg(nsm)
      logical first

      save first,srfres

      data first /.true./

      if (first) then
         do is=1,ns
            do i=1,5
               do il=1,nlands
                  srfres(il,i,is) = dble(surfres(il,i,is))
               enddo
            enddo
         enddo
         
         first = .false.
         
      endif
      
      do ix=1,nx
         do iy=1,ny

            do il=1,nlands
               frac(il) = dble(fracgrid(ix,iy,il))
            enddo
            dz1 = dble(dzc(1,iy,ix))
c -- test preventing a division by zero in cellvg.
            if (dz1.lt.11.) then
               print*, 'Warning: t_drydep.f/drydep, dz1 < 11,'//
     &                 ' setting dz1=11'
               dz1=11.
            endif
            ustar0D = dble(ustar(iy,ix))
            rmol0D = dble(rmol(iy,ix))
            Rad = dble(rs(iy,ix))
            Z00D = dble(Z0(iy,ix))
            
c     Deposition velocities
c     같같같같같같같같같같�
            call landusevg(Ustar0D,Rmol0D,Rad,Z00D,ns,nlands,
     &           frac,DZ1,SrfRes,Slist,VgS,Vg,swaero)
            
            do is=1,ns
               depvel(is,iy,ix) = real(Vg(is))
            enddo
            
         enddo
      enddo
      
      return
      end
C -----------------------------------------------------------------------
      subroutine subsddep(nx,ny,ns,dt,depvel,dzc,cc)

      implicit none

      include 'dim.h'

c -- Input:
      integer nx,ny,ns
      real dt,dzc(0:nzm+1,0:nym+1,0:nxm+1)
      real depvel(nsm,nym,nxm)

c -- Input/output:
      real cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)

c -- Local:
      integer ix,iy,is
      
      
c     New concentrations
c     같같같같같같같같같   dC/dt=-kC -> Cn+1=Cn*exp(-dt*k), k=depvel/dz
      do ix=1,nx
         do iy=1,ny
            do is=1,ns
               cc(is,1,iy,ix) = cc(is,1,iy,ix) *
     &               exp(-dt*(depvel(is,iy,ix)/dzc(1,iy,ix)))
            enddo
         enddo
      enddo
      
      return
      end
C -----------------------------------------------------------------------
      subroutine refraccdf(lpar, Nx, Ny, Nlands, Fracgrid)
C
C    This subroutine reads the fractional landuse from a netcdf file.
C
C    Inputs:
C          lpar     - The input unit for reading the fraction of
C                     each landuse in each grid.
C          Nx       - Number of columns
C          NY       - Number of rows
C
C    Outputs:
C          Fracgrid - Array (NX,NY,Nlands) of the fraction of each
C                     grid with a particular landuse.
C          Nlands   - Number of landuse categories
C

      implicit none

      INCLUDE 'dim.h'
      include 'netcdf.inc'

c -- input:
      integer nx,ny,lpar

c -- output:
      real Fracgrid(ngmx, ngmy, nlumax)
      integer nlands
      
c -- local
      integer ncid,classid
      integer ix,iy,ic,indx(2),Xid,Yid
      character*100 landfile
      character*8 class
      character*15 where/'refraccdf'/

c -- initialisation of all fractionnal landuse to zero.
      do ic=1,nlumax
         do iy=1,ngmy
            do  ix=1,ngmx
               Fracgrid(ix,iy,ic) = 0.0
            enddo
         enddo
      enddo
      
      call getlandfile(lpar,landfile)

      if (landfile(1:7).ne.'nothing') then

         call cdf(nf_open(landfile,NF_NOWRITE,ncid),where)
      
         call cdf(nf_inq_nvars(ncid,nlands),where)

         if ((nf_inq_varid(ncid,'X',Xid).eq.0).and.
     &       (nf_inq_varid(ncid,'Y',Yid).eq.0)) then
            nlands = nlands-2
         endif

         do ic=1,nlands
            if (ic.lt.10) then
               write(class,'(a7,i1)') 'class_0',ic
            else
               write(class,'(a6,i2)') 'class_',ic
            endif
            call cdf(nf_inq_varid(ncid,class,classid),where)
            do iy=1,ny
               indx(2) = iy
               do ix=1,nx
                  indx(1) = ix
                  call cdf(nf_get_var1_real
     &                 (ncid,classid,indx,fracgrid(ix,iy,ic)),where)
               enddo
            enddo
         enddo

      endif
      return
      end


c-----------------------------------------------------------------------------
      subroutine getlandfile(lpar,landfile)
c-----------------------------------------------------------------------------
c Read the name of the landuse netcdf file
c-----------------------------------------------------------------------------

      implicit none

c -- Input:
      integer lpar

c -- Output:
      character*100 landfile

c -- Local:
      integer nsub
      character*100 line,tmp,sub(10)

 10   read(lpar,'(A100)',END=20) line

      if (index(line,'Name of the landuse netcdf file').ne.0) then
         read(lpar,'(A100)') tmp
         call ckisub(tmp,sub,nsub)
         landfile = sub(1)
         goto 20
       end if
       
      go to 10
      
 20   continue
      
      rewind(lpar)

      return
      end
C-------------------------------------------------------------------------
      subroutine roughness (nx,ny,nlands,fracgrid,z0)

      include 'dim.h'

c -- input:
      integer nx,ny,nlands
      real fracgrid(ngmx, ngmy, nlumax)
      
c -- output:
      real z0(nym,nxm)

c -- local:
      integer ix,iy,ic
      real rough(nlumax)

C - Z0 data for CIT's 32 landuse classes:
      data rough /5, 2, 3, 3, .3, 3, 2.5, 2.5, .1, .45, .3, .1, .1, .25,
     &      .25, 1, 1, 1, .0001, .002, .0001, .0001, .0001, 1, .15,
     &      .00004, .0004, .0004, .1, .1, .002, .002/

c Initalisation

      do ix=1,nx
         do iy=1,ny
            z0(iy,ix) = 0.
         enddo
      enddo

c Perform an average of z0 weighted by the surface,
c provided that sum(fracgrid(ix,iy,*)) = 1.

      do ic=1,nlands
         do ix=1,nx
            do iy=1,ny
               z0(iy,ix) = z0(iy,ix) + rough(ic)*fracgrid(ix,iy,ic)
            enddo
         enddo
      enddo

      return
      end
C-------------------------------------------------------------------------
