module mod_MESH

!-----------------------------------------------------------------------
!     Modules
!-----------------------------------------------------------------------

use constants, only: &
      ireals

use mod_GENEPAR, only: &
      lpar, &            ! parameter file unit number
      lmes, &            ! message file unit number
      ckisub             ! subroutine ...

use mod_phys_const, only: &
      erad               ! earth radius [m]

!-----------------------------------------------------------------------
!     Default declaration
!-----------------------------------------------------------------------

implicit none
private      

!-----------------------------------------------------------------------
!     Public arrays
!-----------------------------------------------------------------------
     
      integer, public :: nx,ny,nz                                   ! number of grid points

      real (kind=ireals), public, allocatable :: altc(:,:,:)        ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real (kind=ireals), public, allocatable :: latc(:,:)          ! latitude at the volume center [-90°,90°]
      real (kind=ireals), public, allocatable :: lonc(:,:)          ! longiude at the volume center [-180°,180°]
      real (kind=ireals), public, allocatable :: latn(:,:)          ! latitude at the volume nodes [-90°,90°]
      real (kind=ireals), public, allocatable :: lonn(:,:)          ! longitude at the volume nodes [-180°,180°]
      real (kind=ireals), public, allocatable :: xc(:,:,:)                  
      real (kind=ireals), public, allocatable :: yc(:,:,:)                  
      real (kind=ireals), public, allocatable :: zc(:,:,:)          ! volume center coordinates
      real (kind=ireals), public, allocatable :: xn(:,:,:)
      real (kind=ireals), public, allocatable :: yn(:,:,:)
      real (kind=ireals), public, allocatable :: zn(:,:,:)          ! volume nodes coordinates
      real (kind=ireals), public, allocatable :: snx(:,:,:,:)
      real (kind=ireals), public, allocatable :: sny(:,:,:,:)
      real (kind=ireals), public, allocatable :: snz(:,:,:,:)       ! surface * normal of the control volumes
      real (kind=ireals), public, allocatable :: sx(:,:,:)
      real (kind=ireals), public, allocatable :: sy(:,:,:)
      real (kind=ireals), public, allocatable :: sz(:,:,:)          ! surface of the control volumes
      real (kind=ireals), public, allocatable :: vc(:,:,:)          ! volume of the control volumes
      real (kind=ireals), public, allocatable :: dxc(:,:,:)                  
      real (kind=ireals), public, allocatable :: dyc(:,:,:)                  
      real (kind=ireals), public, allocatable :: dzc(:,:,:)         ! space step of the control volumes
      real (kind=ireals), public, allocatable :: topo(:,:)          ! altitude of the topograhy

      integer, public, allocatable :: ibc(:,:,:)                    ! boundary conditions switch
      integer, public, parameter :: ibcfix=1                        ! fixed boundary test value (fixed pressure, zero gradient velocity)
      integer, public, parameter :: ibczgr=2                        ! zero gradient boundary test value (zero gradient pressure, fixed velocity)
      integer, public, parameter :: ibcwal=3                        ! wall boundary test value (zero gradient pressure, zero flux velocity)
      integer, public, parameter :: ibcope=4                        ! open boundary test value (zero gradient pressure, zero gradient velocity)


!-----------------------------------------------------------------------
!     Public routines
!-----------------------------------------------------------------------

      public :: MESH_FVM
      
!-----------------------------------------------------------------------
!     Private arrays
!-----------------------------------------------------------------------

      integer, private :: ibcsou                                    ! boundary condition switch for the south border
      integer, private :: ibcnor                                    ! boundary condition switch for the north border
      integer, private :: ibcwes                                    ! boundary condition switch for the west border
      integer, private :: ibceas                                    ! boundary condition switch for the east border
      integer, private :: ibcbot                                    ! boundary condition switch for the bottom border
      integer, private :: ibctop                                    ! boundary condition switch for the top border
      real (kind=ireals), private :: rlati                          ! latitude of the bottom-left grid corner  [°]
      real (kind=ireals), private :: rlong                          ! longitude of the bottom-left grid corner  [°]
      real (kind=ireals), private :: dxcart(1000)
      real (kind=ireals), private :: dycart(1000)
      real (kind=ireals), private :: dzcart(1000)                   ! cartesian space step in X, Y and Z
      character*256, private :: topofile                            ! name of the topography file


!-----------------------------------------------------------------------
!     Private routines
!-----------------------------------------------------------------------
 
      private :: rpmesh,retopo,retopocdf,defmes,mescha, &
                 spaste,volume,surfac,cencoo,volloc,surloc,ckisub
      
!-----------------------------------------------------------------------
!     Routines
!-----------------------------------------------------------------------
 contains

! ===6=================================================================72
! ===6=================================================================72

       subroutine MESH_FVM (swtopo,swini)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! -----------------------------------------------------------------------
!                 Calculation of the mesh parameters
! -----------------------------------------------------------------------

      implicit none


! Input:
! ------
      integer swini                                         ! initialisation swich
      integer swtopo                                        ! reading topography swich
!      erad            ! earth radius [m]
!      lpar            ! unit number of the parameter file
!      lmes            ! unit number of the message file

! Output
! ------
!      nx,ny,nz        ! number of grid points
!      altc            ! altitude at the volume center (but altc(0,iy,ix)=ground)
!      latc            ! latitude at the volume center [-90°,90°]
!      lonc            ! longiude at the volume center [-180°,180°]
!      latn            ! latitude at the volume nodes [-90°,90°]
!      lonn            ! longitude at the volume nodes [-180°,180°]
!      xn              ! volume nodes coordinates
!      yn              ! volume nodes coordinates
!      zn              ! volume nodes coordinates
!      xc              ! volume center coordinates                 
!      yc              ! volume center coordinates                  
!      zc              ! volume center coordinates
!      snx             ! surface * normal of the control volumes
!      sny             ! surface * normal of the control volumes
!      snz             ! surface * normal of the control volumes
!      sx              ! surface of the control volumes
!      sy              ! surface of the control volumes
!      sz              ! surface of the control volumes
!      vc              ! volume of the control volumes
!      dxc             ! space step of the control volumes                  
!      dyc             ! space step of the control volumes                  
!      dzc             ! space step of the control volumes
!      topo            ! altitude of the topograhy
!      ibc             ! boundary conditions switch


! Local
! -----

! -----------------------------------------------------------------------


! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------

      if (swini.eq.1) then


!      Read the input parameter file
!      -----------------------------

        call rpmesh

        allocate(latc(0:ny+1,0:nx+1))
        allocate(lonc(0:ny+1,0:nx+1))
        allocate(latn(1:ny+1,1:nx+1))
        allocate(lonn(ny+1,nx+1))
        allocate(altc(0:nz+1,0:ny+1,0:	nx+1))
        allocate(xc(0:nz+1,0:ny+1,0:nx+1))
        allocate(yc(0:nz+1,0:ny+1,0:nx+1))
        allocate(zc(0:nz+1,0:ny+1,0:nx+1))
        allocate(xn(nz+1,ny+1,nx+1))
        allocate(yn(nz+1,ny+1,nx+1))
        allocate(zn(nz+1,ny+1,nx+1))
        allocate(snx(3,nz,ny,nx+1))
        allocate(sny(3,nz,ny+1,nx))
        allocate(snz(3,nz+1,ny,nx))
        allocate(sx(nz,ny,nx+1))
        allocate(sy(nz,ny+1,nx))
        allocate(sz(nz+1,ny,nx))
        allocate(vc(0:nz+1,0:ny+1,0:nx+1))
        allocate(dxc(0:nz+1,0:ny+1,0:nx+1))
        allocate(dyc(0:nz+1,0:ny+1,0:nx+1))
        allocate(dzc(0:nz+1,0:ny+1,0:nx+1))
        allocate(topo(0:ny+1,0:nx+1))
        allocate(ibc(0:nz+1,0:ny+1,0:nx+1))

        topo=0.
	
        if (index(topofile,'.topo').ne.0..and.swtopo.ne.0) then
         call retopo
	end if
        if (index(topofile,'.cdf').ne.0..and.swtopo.ne.0) then
       	 call retopocdf
	end if


!      Default mesh generation (calculation of the grid nodes coordinates xn, yn, zn)
!      -----------------------
	
        call defmes


!      Calculation of the mesh characteristics (cell volumes, cell surfaces,...)
!      ---------------------------------------

        call mescha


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
      end subroutine MESH_FVM

! ===6=================================================================72
! ===6=================================================================72

      subroutine rpmesh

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

! Input
!      lpar            ! unit number of the parameter file
!      lmes            ! unit number of the message file

! Output
!      nx,ny,nz        ! number of grid points
!      rlati           ! latitude of the bottom-left grid corner  [°]
!      rlong           ! longitude of the bottom-left grid corner  [°]
!      dxcart
!      dycart
!      dzcart          ! cartesian space step in X, Y and Z
!      topofile        ! topography file name
!      ibcsou          ! boundary condition switch for the south border
!      ibcnor          ! boundary condition switch for the north border
!      ibcwes          ! boundary condition switch for the west border
!      ibceas          ! boundary condition switch for the east border
!      ibcbot          ! boundary condition switch for the bottom border
!      ibctop          ! boundary condition switch for the top border

! Local
      integer nr,ix,iy,iz,nsub
      real (kind=ireals) dr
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
         do ix=nx-nr+1,nx
          dxcart(ix)=dr
         end do
        go to 30
 40    continue
       end if
       if (index(line,'Grid cell dimensions in Y').ne.0) then
        ny=0
 50     read(lpar,*,ERR=60) nr,dr
         ny=ny+nr
         do iy=ny-nr+1,ny
          dycart(iy)=dr
         end do
        go to 50
 60     continue
       end if
       if (index(line,'Grid cell dimensions in Z').ne.0) then
        nz=0
 70     read(lpar,*,ERR=80) nr,dr
         nz=nz+nr
         do iz=nz-nr+1,nz
          dzcart(iz)=dr
         end do
        go to 70
 80     continue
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
      end subroutine rpmesh

! ===6=================================================================72
! ===6=================================================================72
      subroutine filbor(nx,ny,nz,r)
     
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!         Fill the "borders" of an array located at the cell center
! ----------------------------------------------------------------------

      implicit none
       
!      include 'dim.h'
       
! Input
      integer nx,ny,nz                   ! number of grid points

! Input-Output
     real (kind=ireals) :: r(0:nz+1,0:ny+1,0:nx+1)    ! values at the cell center
 
! Local
      integer ix,iy,iz
                  
! ----------------------------------------------------------------------
       
      do ix=1,nx
      do iy=1,ny
       r(0,iy,ix)=r(1,iy,ix)
       r(nz+1,iy,ix)=r(nz,iy,ix)
      end do
      end do
      do ix=1,nx
      do iz=1,nz
       r(iz,0,ix)=r(iz,1,ix)
       r(iz,ny+1,ix)=r(iz,ny,ix)
      end do
      end do
      do iy=1,ny
      do iz=1,nz
       r(iz,iy,0)=r(iz,iy,1)
       r(iz,iy,nx+1)=r(iz,iy,nx)
      end do
      end do
      
      do ix=1,nx
       r(0,0,ix)=r(1,1,ix)
       r(0,ny+1,ix)=r(1,ny,ix)
       r(nz+1,0,ix)=r(nz,1,ix)
       r(nz+1,ny+1,ix)=r(nz,ny,ix)
      end do
      do iy=1,ny
       r(0,iy,0)=r(1,iy,1)
       r(0,iy,nx+1)=r(1,iy,nx)
       r(nz+1,iy,0)=r(nz,iy,1)
       r(nz+1,iy,nx+1)=r(nz,iy,nx)
      end do
      do iz=1,nz
       r(iz,0,0)=r(iz,1,1)
       r(iz,0,nx+1)=r(iz,1,nx)
       r(iz,ny+1,0)=r(iz,ny,1)
       r(iz,ny+1,nx+1)=r(iz,ny,nx)
      end do

      r(0,0,0)=r(1,1,1)
      r(0,0,nx+1)=r(1,1,nx)
      r(0,ny+1,0)=r(1,ny,1)
      r(nz+1,0,0)=r(nz,1,1)
      r(0,ny+1,nx+1)=r(1,ny,nx)
      r(nz+1,0,nx+1)=r(nz,1,nx)
      r(nz+1,ny+1,0)=r(nz,ny,1)
      r(nz+1,ny+1,nx+1)=r(nz,ny,nx)
       
      return
      end subroutine filbor
 
! ===6================================================================72
! ===6================================================================72

      subroutine retopo

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!                    Read the topography
! -------------------------------------------------------------------------

      implicit none

!  Input:
!  -----
!      lpar            ! unit number of the parameter file
!      lmes            ! unit number of the message file
!      topofile        ! topography file name
!      nx,ny,nz        ! number of grid points

! Output
! ------
!      topo            ! altitude of the topograhy

! Local
! -----
      integer ltopo                                         ! unit number of the topography file
      integer nxr,nyr,ix,iy
      character*256 line

! --------------------------------------------------------------------------
	
	
       ltopo=50
       open (unit=ltopo,file=topofile,status='old')

 10    read(ltopo,'(A256)') line
        if (index(line,'*').ne.1) go to 10

       read(ltopo,*) nxr,nyr

       if (nx.ne.nxr.or.ny.ne.nyr) then
        write(lmes,*) &
          'Error in the number of point of the topography,'
        write(lmes,*) &
          'check the topography file and the number points.'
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
       end subroutine retopo

! ===6=================================================================72
! ===6=================================================================72

	subroutine retopocdf

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +                                                                +
!     + O. Fuhrer, 22.6.2006                                           +
!     + LPAS - EPFL - Lausanne - Switzerland                           +
!     + Email: oliver.fuhrer@epfl.ch                                   +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!   Read the original topography
! ----------------------------------------------------------------------

      use cdf
      implicit none


!Inputs
!------
!      lpar            ! unit number of the parameter file
!      lmes            ! unit number of the message file
!     topofile         ! topography file name
!     nx,ny,nz         ! number of grid points

! Outputs
!---------
!      topo            ! altitude of the topograhy

! Local
!------
       integer ix,iy

!--------------------------------------------------------

!     open NetCDF session

      call cdfbegin(topofile,caller='retopo', &
      	create=.false.,readonly=.true.)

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
      end subroutine retopocdf

! ===6=================================================================72
! ===6=================================================================72

      subroutine defmes

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!                       Default mesh generation
! -------------------------------------------------------------------------

      implicit none


! Input
! -----
!      erad            ! earth radius [m]
!      lpar            ! unit number of the parameter file
!      lmes            ! unit number of the message file
!      nx,ny,nz        ! number of grid points
!      rlati           ! latitude of the bottom-left grid corner  [°]
!      rlong           ! longitude of the bottom-left grid corner  [°]
!      dxcart
!      dycart
!      dzcart          ! cartesian space step in X, Y and Z
!      topo            ! altitude of the topograhy
!      ibcsou          ! boundary condition switch for the south border
!      ibcnor          ! boundary condition switch for the north border
!      ibcwes          ! boundary condition switch for the west border
!      ibceas          ! boundary condition switch for the east border
!      ibcbot          ! boundary condition switch for the bottom border
!      ibctop          ! boundary condition switch for the top border

! Output:
! -------
!      altc            ! altitude at the volume center (but altc(0,iy,ix)=ground)
!      latc            ! latitude at the volume center [-90°,90°]
!      lonc            ! longiude at the volume center [-180°,180°]
!      latn            ! latitude at the volume nodes [-90°,90°]
!      lonn            ! longitude at the volume nodes [-180°,180°]
!      xn              ! volume nodes coordinates
!      yn              ! volume nodes coordinates
!      zn              ! volume nodes coordinates
!      ibc             ! boundary conditions switch

! Local:
! ------
      integer ix,iy,iz
      integer ix0,iy0,ix1,iy1
      integer nzconst
      real (kind=ireals) dx,dy
      real (kind=ireals) xlocal,ylocal
      real (kind=ireals) f00,f01,f10,f11
      real (kind=ireals) zconst,zavg
      real (kind=ireals) dlat(ny)
      real (kind=ireals) dlon(ny+1,nx)
      real (kind=ireals) pi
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
	
!surf        s00=dxcart(ix-1)*dycart(iy-1)/4.
!surf        s10=dxcart(ix)*dycart(iy-1)/4.
!surf        s01=dxcart(ix-1)*dycart(iy)/4.
!surf        s11=dxcart(ix)*dycart(iy)/4.
!surf        stot=s00+s10+s01+s11
!surf        f00=s00/stot
!surf        f10=s10/stot
!surf        f01=s01/stot
!surf        f11=s11/stot

       dx=(dxcart(ix0)+dxcart(ix1))/2.
       dy=(dycart(iy0)+dycart(iy1))/2.
       xlocal=dxcart(ix0)/2.
       ylocal=dycart(iy1)/2.
       f00=(dx-xlocal)*(dy-ylocal)/dx/dy
       f10=xlocal*(dy-ylocal)/dx/dy
       f01=(dx-xlocal)*ylocal/dx/dy
       f11=xlocal*ylocal/dx/dy

       zn(1,iy,ix)=f00*topo(iy0,ix0)+f10*topo(iy0,ix1) &
                  +f01*topo(iy1,ix0)+f11*topo(iy1,ix1)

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
         zn(iz,iy,ix)=zn(1,iy,ix) &
                     +zn(iz,iy,ix)*(zconst-zn(1,iy,ix))/zconst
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
        altc(iz,iy,ix)=(zn(iz,iy,ix)+zn(iz,iy+1,ix+1) &
                       +zn(iz,iy+1,ix)+zn(iz,iy,ix+1) &
                       +zn(iz+1,iy,ix)+zn(iz+1,iy+1,ix+1) &
                       +zn(iz+1,iy+1,ix)+zn(iz+1,iy,ix+1))/8.
       end do
       iz=0
       altc(iz,iy,ix)=(zn(iz+1,iy,ix)+zn(iz+1,iy+1,ix+1) &
                      +zn(iz+1,iy+1,ix)+zn(iz+1,iy,ix+1))/4.
       iz=nz+1
       zavg=(zn(iz,iy,ix)+zn(iz,iy+1,ix+1) &
              +zn(iz,iy+1,ix)+zn(iz,iy,ix+1))/4.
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
       dlon(iy,ix)=dxcart(ix) &
                 /cos((latn(iy,ix+1)+latn(iy,ix)/2.)*2.*pi/360.) &
                 /erad*360./2./pi
      end do ! iy
      end do ! ix

      do iy=1,ny+1
       lonn(iy,1)=rlong
       do ix=2,nx+1
        lonn(iy,ix)=lonn(iy,ix-1)+dlon(iy,ix-1)/2.
       end do ! iy
      end do ! ix

      do ix=1,nx
      do iy=1,ny
       dlon(iy,ix)=dxcart(ix)/cos(latc(iy,ix)*2.*pi/360.) &
                             /erad*360./2./pi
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
      end subroutine defmes


! ===6=================================================================72
! ===6=================================================================72

      subroutine mescha

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!                Calculation of the mesh characteristics
! -------------------------------------------------------------------------

      implicit none


!  Input:
!      nx,ny,nz        ! number of grid points
!      xn              ! volume nodes coordinates
!      yn              ! volume nodes coordinates
!      zn              ! volume nodes coordinates


!  Output:
!      xc              ! volume center coordinates                 
!      yc              ! volume center coordinates                  
!      zc              ! volume center coordinates
!      snx             ! surface * normal of the control volumes
!      sny             ! surface * normal of the control volumes
!      snz             ! surface * normal of the control volumes
!      sx              ! surface of the control volumes
!      sy              ! surface of the control volumes
!      sz              ! surface of the control volumes
!      vc              ! volume of the control volumes
!      dxc             ! space step of the control volumes                  
!      dyc             ! space step of the control volumes                  
!      dzc             ! space step of the control volumes
 

!  Local

! --------------------------------------------------------------------------


!     Calculation of the coordinate at the center of the cells
!     --------------------------------------------------------

       call cencoo

!     Calculation of the space step at the center of the volume
!     ---------------------------------------------------------

       call spaste


!     Calculation of the volumes
!     ---------------------------

       call volume

!     Calculation of the surfaces and the normal
!     ------------------------------------------

       call surfac

      return
      end subroutine mescha

! ===6=================================================================72
! ===6=================================================================72

      subroutine spaste

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!       Calculation of the space step at the center of the volume
! -------------------------------------------------------------------------

      implicit none


! Input:
! ------
!      nx,ny,nz        ! number of grid points
!      xn              ! volume nodes coordinates
!      yn              ! volume nodes coordinates
!      zn              ! volume nodes coordinates

! Output:
! -------
!      dxc             ! space step of the control volumes                  
!      dyc             ! space step of the control volumes                  
!      dzc             ! space step of the control volumes

! Local
! -----
      integer ix,iy,iz
      real (kind=ireals) zsup,zinf,ysup,yinf,xsup,xinf

! --------------------------------------------------------------------------

       do iy=1,ny
       do ix=1,nx
       do iz=1,nz
        zsup=(zn(iz+1,iy,ix)+zn(iz+1,iy+1,ix+1) &
             +zn(iz+1,iy+1,ix)+zn(iz+1,iy,ix+1))/4.
        zinf=(zn(iz,iy,ix)+zn(iz,iy+1,ix+1) &
             +zn(iz,iy+1,ix)+zn(iz,iy,ix+1))/4.
         dzc(iz,iy,ix)=zsup-zinf
        end do
       end do
       end do

       do iy=1,ny
       do ix=1,nx
       do iz=1,nz
        ysup=(yn(iz,iy+1,ix)+yn(iz+1,iy+1,ix+1) &
             +yn(iz+1,iy+1,ix)+yn(iz,iy+1,ix+1))/4.
        yinf=(yn(iz,iy,ix)+yn(iz+1,iy,ix+1) &
             +yn(iz+1,iy,ix)+yn(iz,iy,ix+1))/4.
        dyc(iz,iy,ix)=ysup-yinf
       end do
       end do
       end do

       do iy=1,ny
       do ix=1,nx
       do iz=1,nz
        xsup=(xn(iz,iy,ix+1)+xn(iz+1,iy+1,ix+1) &
             +xn(iz+1,iy,ix+1)+xn(iz,iy+1,ix+1))/4.
        xinf=(xn(iz,iy,ix)+xn(iz+1,iy+1,ix) &
             +xn(iz+1,iy,ix)+xn(iz,iy+1,ix))/4.
        dxc(iz,iy,ix)=xsup-xinf
       end do
       end do
       end do

       call filbor(nx,ny,nz,dxc)
       call filbor(nx,ny,nz,dyc)
       call filbor(nx,ny,nz,dzc)

       return
       end subroutine spaste

! ===6=================================================================72
! ===6=================================================================72

      subroutine volume 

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


! Input
! -----
!      nx,ny,nz        ! number of grid points
!      xn              ! volume nodes coordinates
!      yn              ! volume nodes coordinates
!      zn              ! volume nodes coordinates

! Output
! ------
!      vc              ! volume of the control volumes

! Local
! -----
      integer ix,iy,iz,i
      real (kind=ireals) xtmp(8),ytmp(8),ztmp(8)
      real (kind=ireals) ixv(8),iyv(8),izv(8)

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
      end subroutine volume

! ===6=================================================================72
! ===6=================================================================72

      subroutine surfac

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

      implicit none

! Input
! -----
!      nx,ny,nz        ! number of grid points
!      xn              ! volume nodes coordinates
!      yn              ! volume nodes coordinates
!      zn              ! volume nodes coordinates

! Output:
! -------
!      snx             ! surface * normal of the control volumes
!      sny             ! surface * normal of the control volumes
!      snz             ! surface * normal of the control volumes
!      sx              ! surface of the control volumes
!      sy              ! surface of the control volumes
!      sz              ! surface of the control volumes

! Local
! -----
       integer ix,iy,iz,i
       real (kind=ireals) xtmp(8),ytmp(8),ztmp(8)
       real (kind=ireals) stmp,sntmp(3)
       real (kind=ireals) ixs(4),iys(4),izs(4)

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
       end subroutine surfac

! ===6=================================================================72
! ===6=================================================================72

      subroutine cencoo

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! -------------------------------------------------------------------------
!            Calculation of the coordinate at the volume center
! -------------------------------------------------------------------------

      implicit none


! Input:
! ------
!      nx,ny,nz        ! number of grid points
!      xn              ! volume nodes coordinates
!      yn              ! volume nodes coordinates
!      zn              ! volume nodes coordinates


! Output:
! -------
!      xc              ! volume center coordinates                 
!      yc              ! volume center coordinates                  
!      zc              ! volume center coordinates

! Local
! -----
      integer ix,iy,iz

! --------------------------------------------------------------------------

       do iy=1,ny
       do ix=1,nx
       do iz=1,nz
        xc(iz,iy,ix)=(xn(iz,iy,ix)+xn(iz,iy+1,ix+1) &
                     +xn(iz,iy+1,ix)+xn(iz,iy,ix+1) &
                     +xn(iz+1,iy,ix)+xn(iz+1,iy+1,ix+1) &
                     +xn(iz+1,iy+1,ix)+xn(iz+1,iy,ix+1))/8.
        yc(iz,iy,ix)=(yn(iz,iy,ix)+yn(iz,iy+1,ix+1) &
                     +yn(iz,iy+1,ix)+yn(iz,iy,ix+1) &
                     +yn(iz+1,iy,ix)+yn(iz+1,iy+1,ix+1) &
                     +yn(iz+1,iy+1,ix)+yn(iz+1,iy,ix+1))/8.
        zc(iz,iy,ix)=(zn(iz,iy,ix)+zn(iz,iy+1,ix+1) &
                     +zn(iz,iy+1,ix)+zn(iz,iy,ix+1) &
                     +zn(iz+1,iy,ix)+zn(iz+1,iy+1,ix+1) &
                     +zn(iz+1,iy+1,ix)+zn(iz+1,iy,ix+1))/8.
       end do
       end do
       end do

      return
      end subroutine cencoo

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
      real (kind=ireals) xn(8),yn(8),zn(8)         ! coordinate of the volume nodes

! Output
      real (kind=ireals) voltot                    ! volume of the control volume

!Local
      real (kind=ireals) xl1,yl1,zl1,xl2,yl2,zl2,curlx,curly,curlz
      real (kind=ireals) vol1,vol2,vol3,vol4,vol5,vol6
      real (kind=ireals) alfa,beta,gama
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
      end subroutine volloc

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
      real (kind=ireals) xn(4),yn(4),zn(4)             ! coordinate of the four points

! Output
      real (kind=ireals) surf                          ! surface
      real (kind=ireals) snor(3)                       ! normale*surface

! Local
      real (kind=ireals) xl1,yl1,zl1,xl2,yl2,zl2,curlx,curly,curlz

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
      end subroutine surloc

! ===6=================================================================72
! ===6=================================================================72

end module mod_MESH


