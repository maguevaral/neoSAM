! ===6================================================================72
! ===6================================================================72

      subroutine DYNAMIC (swini,lpar,lmes,nhourday,                   &
                          nx,ny,nz,ixs,ixe,iys,iye,izs,ize,           &
                          dt,                                         &
                          latc,altc,vc,snx,sny,snz,sx,sy,sz,xc,yc,zc, &
                          ibc,ibcfix,ibczgr,ibcwal,ibcope,ibccol,     &
                          grav,omega,                                 &
                          v1geo,v2geo,pthyd,rhohyd,prfor,prhyd,       &
                          rho,v1,v2,v3,pt,hum,dp,pr,fax,fay,faz,      &
                          v1for,v2for,v3for,ptfor,humfor,forrat,diva,divb)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                       Dynamic
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer swini                            ! initialisation switch
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      integer ibcfix                           ! fixed boundary test value (fixed pressure, zero gradient velocity)
      integer ibczgr                           ! zero gradient boundary test value (zero gradient pressure, fixed velocity)
      integer ibcwal                           ! wall boundary test value (zero gradient pressure, zero flux velocity)
      integer ibcope                           ! open boundary test value (zero gradient pressure, zero gradient velocity)
      integer ibccol                           ! column boundary test value (zero gradient pressure, fixed values computed by a column)

      real nhourday			       ! Number of hours from the beginning of the day

      real omega                               ! earth angular velocity  in rg.s-1
      real grav                                ! gravity acceleration in m.s-2
      real dt                                  ! time step
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at te volume center
      real xc(0:nzm+1,0:nym+1,0:nxm+1)         ! control volume center coordinates
      real yc(0:nzm+1,0:nym+1,0:nxm+1)         ! control volume center coordinates
      real zc(0:nzm+1,0:nym+1,0:nxm+1)         ! control volume center coordinates
      real snx(3,0:nzm+1,0:nym+1,nxm+1)        ! surface * normal of the control volumes
      real sny(3,0:nzm+1,nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real sx(0:nzm+1,0:nym+1,nxm+1)           ! surface of the control volumes
      real sy(0:nzm+1,nym+1,0:nxm+1)           ! surface of the control volumes
      real sz(nzm+1,0:nym+1,0:nxm+1)           ! surface of the control volumes
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real rhohyd(0:nzm+1,0:nym+1,0:nxm+1)     ! hydrostatic air density
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real v1geo(0:nzm+1,0:nym+1,0:nxm+1)      ! geostrophic wind
      real v2geo(0:nzm+1,0:nym+1,0:nxm+1)      ! geostrophic wind
      real v1for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v2for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v3for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real ptfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing potential temperature
      real prfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing air pressure
      real humfor(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing absolute air humidity
      real forrat(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing ratio
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure

! Input -Output
! -------------
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real dp(0:nzm+1,0:nym+1,0:nxm+1)         ! pressure perturbation
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! absolute air humidity
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)          ! air mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)

! Output
! ------
      real pr(0:nzm+1,0:nym+1,0:nxm+1)         ! air pressure
      real diva(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence
      real divb(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence

! Local
! -----
      integer iter
      real dtmax                               ! maximum possible time step [s]
      real dtmin                               ! minimum possible time step [s]

      save dtmax
      save dtmin

! ----------------------------------------------------------------------


! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then


!      Read the parameter file
        call rpdyna (lpar,lmes,dtmax,dtmin)

               !! call icbulle (nx,ny,nz,xc,yc,zc,pt)     !initialise the "cold bubble"
               !! call icadvec(nx,ny,nz,pt)
               !! call icdif(nx,ny,nz,pt)

        call equcen (nx,ny,nz,0,nx+1,0,ny+1,0,nz+1,rhohyd,rho)
        call equcen (nx,ny,nz,0,nx+1,0,ny+1,0,nz+1,v1for,v1)
        call equcen (nx,ny,nz,0,nx+1,0,ny+1,0,nz+1,v2for,v2)
        call equcen (nx,ny,nz,0,nx+1,0,ny+1,0,nz+1,v3for,v3)
        call equcen (nx,ny,nz,0,nx+1,0,ny+1,0,nz+1,ptfor,pt)
        call equcen (nx,ny,nz,0,nx+1,0,ny+1,0,nz+1,humfor,hum)

		
!      Initialise the air flux at the face
        call pressure (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,nhourday, &
                       dtmax,ibc,ibcfix,ibczgr,ibcwal,ibcope,ibccol,   &
                       vc,snx,sny,snz,sx,sy,sz,                        &
                       dp,rho,v1,v2,v3,pr,prfor,prhyd,                 &
                       fax,fay,faz,iter,diva,divb,rhohyd)
	

!      Compute the time steps
        dt=dtmax  !initialisation of the time step
        call deltdyna (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                       dtmin,dtmax,grav,vc,snx,sny,snz, &
                       pt,pthyd,fax,fay,faz,rho,dt)

        write(lmes,'(A15,F8.1)') 'Time step [s]: ',dt
        write(lmes,'(A23)') '-----------------------'



      endif ! swini


! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then

!      Momentum source terms
        call buoyan (nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                     dt,v1,v2,v3,rho,pt,pthyd,rhohyd,grav)

        call coriol (nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                     dt,omega,latc,v1geo,v2geo,v1,v2)

!      Pressure    	  	
        call pressure (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,nhourday, &
                       dt,ibc,ibcfix,ibczgr,ibcwal,ibcope,ibccol,      &
                       vc,snx,sny,snz,sx,sy,sz,                        &
                       dp,rho,v1,v2,v3,pr,prfor,prhyd,                 &
                       fax,fay,faz,iter,diva,divb,rhohyd)


!      Compute the time steps
       dt=dtmax  !initialisation of the time step

        call deltdyna (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                       dtmin,dtmax,grav,vc,snx,sny,snz, &
                       pt,pthyd,fax,fay,faz,rho,dt)

        write(lmes,'(A15,F8.1)') 'Time step [s]: ',dt
        write(lmes,'(A23)') '-----------------------'

       v1=(1.-forrat)*v1+forrat*v1for
       v2=(1.-forrat)*v2+forrat*v2for
       v3=(1.-forrat)*v3+forrat*v3for
       pt=(1.-forrat)*pt+forrat*ptfor
       hum=(1.-forrat)*hum+forrat*humfor
 	
      end if ! swini


! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini


      return
      end ! DYNAMIC

! ===6================================================================72
! ===6================================================================72

      subroutine rpdyna (lpar,lmes,dtmax,dtmin)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!      Read the general input parameters for dynamic initialisation
! ----------------------------------------------------------------------

      include 'dim.h'

! Input
       integer lpar,lmes

! Output
      real dtmax                               ! maximum possible time step [s]
      real dtmin                               ! minimum possible time step [s]

! Local
      character*256 line

! ----------------------------------------------------------------------
! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line

       if (index(line,'Maximum possible time step').ne.0) then
        read(lpar,*) dtmax
       end if
       if (index(line,'Minimum possible time step').ne.0) then
        read(lpar,*) dtmin
       end if
	
      go to 10

 20   continue

      rewind(lpar)

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine deltbuoy (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,dtmin, &
                           dtext,fax,fay,faz,rho,cbuoy,nt,dt, &
                           pt,pthyd,grav,vc,snx,sny,snz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!-----------------------------------------------------------------------
!                      Calculation of time step
!-----------------------------------------------------------------------


!-----------------------------------------------------------------------
       implicit none

       include 'dim.h'
!-----------------------------------------------------------------------

!Input:
      integer lmes
      integer ixs,ixe                          ! starting and ending loop indices
      integer iys,iye                          ! starting and ending loop indices
      integer izs,ize                          ! starting and ending loop indices
      integer nx,ny,nz                         ! number of grid points
      real dtmin                               ! minimum possible time step
      real dtext                               ! maximal possible time step
      real cbuoy                               ! Maximum courant number for buoyancy time step
      real grav                                ! gravity accelaration
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)          ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real snx(3,0:nzm+1,0:nym+1,nxm+1)
      real sny(3,0:nzm+1,nym+1,0:nxm+1)
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes

!Output:
      integer nt                               ! number of transport time step to reach dtext
      real dt

!Local:
      integer ix,iy,iz
      real gradpt,gradmax
      real tol
      real ptz(nzm+1,0:nym+1,0:nxm+1)          ! potential temperature at the face

!-----------------------------------------------------------------------

      tol=0.001

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize+1
       if (faz(iz,iy,ix).le.0) then
        ptz(iz,iy,ix)=pt(iz,iy,ix)
       else
        ptz(iz,iy,ix)=pt(iz-1,iy,ix)
       end if
      end do
      end do
      end do

      gradmax=0.
      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       gradpt=(snz(3,iz+1,iy,ix)*ptz(iz+1,iy,ix) &
              -snz(3,iz,iy,ix)*ptz(iz,iy,ix))/vc(iz,iy,ix)
       gradmax=max(gradmax,gradpt*grav/pthyd(iz,iy,ix))
      end do
      end do
      end do

      if (gradmax.ne.0) then
       dt=cbuoy/gradmax**0.5
      end if

      nt=max(1,int(dtext/dt+1-tol))

      dt=dtext/nt


!      if (nt.ne.1) then
!       write(lmes,'(A15,1P,E10.3)') 'New time step: ',dt
!      end if

      if (dt.le.dtmin) then
       write(lmes,'(A)') 'The time step is less than'
       write(lmes,'(A)') 'the minimum prescribed'
       stop
      end if

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine buoyan (nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                         dt,v1,v2,v3,rho,pt,pthyd,rhohyd,grav)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!-----------------------------------------------------------------------
!                    Compute the effect of the buoyancy
!-----------------------------------------------------------------------

      implicit none

      include 'dim.h'

!-----------------------------------------------------------------------
! Input:

      integer nx,ny,nz                                 ! number of grid points
      integer ixs,iys,izs                              ! starting loop indices
      integer ixe,iye,ize                              ! ending loop indices
      real dt                                          ! time step
      real rho(0:nzm+1,0:nym+1,0:nxm+1)                ! air density
      real pt(0:nzm+1,0:nym+1,0:nxm+1)                 ! potential temperature
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)              ! hydrostatic potential temperature
      real rhohyd(0:nzm+1,0:nym+1,0:nxm+1)             ! hydrostatic air density
      real grav

! Input-Output:
      real v1(0:nzm+1,0:nym+1,0:nxm+1)                 ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)                 ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)                 ! wind velocity

! Local:
      integer ix,iy,iz
      real sv1(0:nzm+1,0:nym+1,0:nxm+1)
      real sv2(0:nzm+1,0:nym+1,0:nxm+1)                 ! motion source at the center
      real sv3(0:nzm+1,0:nym+1,0:nxm+1)

!-----------------------------------------------------------------------

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       sv1(iz,iy,ix)=0.
       sv2(iz,iy,ix)=0.
       sv3(iz,iy,ix)=(pt(iz,iy,ix)-pthyd(iz,iy,ix)) &
                    /pthyd(iz,iy,ix)*grav &
                    *rhohyd(iz,iy,ix)/rho(iz,iy,ix)
      end do
      end do
      end do

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       v3(iz,iy,ix)=v3(iz,iy,ix)+dt*sv3(iz,iy,ix)
      end do
      end do
      end do

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine coriol (nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                         dt,omega,latc,v1geo,v2geo,v1,v2)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!-----------------------------------------------------------------------
!                Compute the effect of the Coriolis force
!-----------------------------------------------------------------------

      implicit none

      include 'dim.h'

!-----------------------------------------------------------------------
! Input:
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      real dt                                  ! time step
      real omega                               ! earth angular velocity  in rg.s-1
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real v1geo(0:nzm+1,0:nym+1,0:nxm+1)      ! geostrophic wind
      real v2geo(0:nzm+1,0:nym+1,0:nxm+1)      ! geostrophic wind

! Input-Output:
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity

! Local:
      integer ix,iy,iz
      real fcor
      real u,v,f

!----------------------------------------------------------------------

      do ix=ixs-1,ixe+1
      do iy=iys-1,iye+1
      do iz=izs-1,ize+1

       fcor=2.*omega*sin(latc(iy,ix)*3.1416/180.)

       u=v1(iz,iy,ix)-dt*fcor*v2geo(iz,iy,ix)
       v=v2(iz,iy,ix)+dt*fcor*v1geo(iz,iy,ix)
       f=dt*fcor

       v1(iz,iy,ix)=(u+f*v)/(1.+f*f)
       v2(iz,iy,ix)=(v-f*u)/(1.+f*f)

      end do ! iz
      end do ! iy
      end do ! ix

      return
      end   ! coriol

! ===6================================================================72
! ===6================================================================72

      subroutine pressure (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,nhourday, &
                           dt,ibc,ibcfix,ibczgr,ibcwal,ibcope,ibccol,      &
                           vc,snx,sny,snz,sx,sy,sz,                        &
                           dp,rho,v1,v2,v3,pr,prfor,prhyd,                 &
                           fax,fay,faz,iter,diva,divb,rhohyd)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!             Calculation of the pressure effects
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer lmes                             ! message file unit
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      integer ibcfix                           ! fixed boundary test value (fixed pressure, zero gradient velocity)
      integer ibczgr                           ! zero gradient boundary test value
      integer ibcwal                           ! wall boundary test value
      integer ibcope                           ! open boundary test value (zero gradient pressure, zero gradient velocity)
      integer ibccol                           ! column boundary test value (zero gradient pressure, fixed values computed by a column)
      real dt
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real snx(3,0:nzm+1,0:nym+1,nxm+1)
      real sny(3,0:nzm+1,nym+1,0:nxm+1)
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real sx(0:nzm+1,0:nym+1,nxm+1)
      real sy(0:nzm+1,nym+1,0:nxm+1)
      real sz(nzm+1,0:nym+1,0:nxm+1)           ! surface of the control volumes
      real prfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing air pressure
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real rhohyd(0:nzm+1,0:nym+1,0:nxm+1)     ! hydrostatic air density 
      real nhourday			       ! Number of hours from the beginning of the day


! Input - Output
      real dp(0:nzm+1,0:nym+1,0:nxm+1)         ! pressure perturbation
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real fax(0:nzm+1,0:nym+1,nxm+1)          ! air fluxes at the faces (surface*normal*velocity*density)
      real fay(0:nzm+1,nym+1,0:nxm+1)
      real faz(nzm+1,0:nym+1,0:nxm+1)

! Output
      real pr(0:nzm+1,0:nym+1,0:nxm+1)         ! air pressure
      real diva(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence
      real divb(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence

! Local
      integer iter
      integer ini
      integer ix,iy,iz
      integer ibcpres(0:nzm+1,0:nym+1,0:nxm+1) ! boundary conditions switch for pressure
      integer ibcflux(0:nzm+1,0:nym+1,0:nxm+1) ! boundary conditions switch for flux interpolation
      real divmax,divmin                       ! min and max divergence
      real rho0(0:nzm+1,0:nym+1,0:nxm+1)       ! air density at time n
      real v10(0:nzm+1,0:nym+1,0:nxm+1)        ! wind velocity at time n
      real v20(0:nzm+1,0:nym+1,0:nxm+1)        ! wind velocity at time n
      real v30(0:nzm+1,0:nym+1,0:nxm+1)        ! wind velocity at time n
      real div(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence
      real du(0:nzm+1,0:nym+1,0:nxm+1)         !
      real dv(0:nzm+1,0:nym+1,0:nxm+1)         !
      real dw(0:nzm+1,0:nym+1,0:nxm+1)         !
      real fdux(0:nzm+1,0:nym+1,nxm+1)         !
      real fduy(0:nzm+1,nym+1,0:nxm+1)
      real fduz(nzm+1,0:nym+1,0:nxm+1)
      real cx(0:nzm+1,0:nym+1,nxm+1)           !
      real cy(0:nzm+1,nym+1,0:nxm+1)
      real cz(nzm+1,0:nym+1,0:nxm+1)
      real grdpx(0:nzm+1,0:nym+1,nxm+1)        !
      real grdpy(0:nzm+1,nym+1,0:nxm+1)
      real grdpz(nzm+1,0:nym+1,0:nxm+1)

      real rhov1(0:nzm+1,0:nym+1,0:nxm+1)      ! density * wind velocity
      real rhov2(0:nzm+1,0:nym+1,0:nxm+1)      ! density * wind velocity
      real rhov3(0:nzm+1,0:nym+1,0:nxm+1)      ! density * wind velocity
      real sfax(0:nzm+1,0:nym+1,nxm+1)         ! smothed air fluxes at the faces (surface*normal*velocity*density)
      real sfay(0:nzm+1,nym+1,0:nxm+1)
      real sfaz(nzm+1,0:nym+1,0:nxm+1)
      real epsmax
      integer jter
      real alfa
      real dph(0:nzm+1,0:nym+1,0:nxm+1)        ! pressure perturbation due to vertical effects
      integer ixm1,ixp1,iym1,iyp1
      real tol
      real divz(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence
      real dp0(0:nzm+1,0:nym+1,0:nxm+1)
      real dph0(0:nzm+1,0:nym+1,0:nxm+1)
      save rho0,v10,v20,v30,dp0,dph0

      save ini
      save div

      data ini/1/

!-----------------------------------------------------------------------

!     Initialisation
!     --------------

      if (ini.eq.1) then

       ini=0

       v10=0. ; v20=0. ; v30=0.; rho0=rho

       div=0. ; dp=0. ; dp0=0.; dph0=0.

       fax=0. ; fay=0. ; faz=0.
       
      end if


!     Attribute the boundary condition switch values
!     ----------------------------------------------



      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1

	ibcpres(iz,iy,ix)=0
	if (ibc(iz,iy,ix).eq.ibczgr) then
         ibcpres(iz,iy,ix)=1                   ! zero gradient of pressure
	end if
	if (ibc(iz,iy,ix).eq.ibccol) then
         ibcpres(iz,iy,ix)=1                   ! zero gradient of pressure
	end if
	if (ibc(iz,iy,ix).eq.ibcwal) then
         ibcpres(iz,iy,ix)=1                   ! zero gradient of pressure
	end if
	if (ibc(iz,iy,ix).eq.ibcope) then
         ibcpres(iz,iy,ix)=1                   ! zero gradient of pressure
	end if
	if (ibc(iz,iy,ix).eq.ibcfix) then
	 ibcpres(iz,iy,ix)=2                   ! fixed pressure
	end if

	ibcflux(iz,iy,ix)=0
	if (ibc(iz,iy,ix).eq.ibcfix) then
	 ibcflux(iz,iy,ix)=1                   ! zero gradient velocity
	end if
	if (ibc(iz,iy,ix).eq.ibcope) then
	 ibcflux(iz,iy,ix)=1                   ! zero gradient velocity
	end if
	if (ibc(iz,iy,ix).eq.ibczgr) then
	 ibcflux(iz,iy,ix)=2                   ! fixed velocity
	end if
	if (ibc(iz,iy,ix).eq.ibccol) then
	 ibcflux(iz,iy,ix)=2                   ! fixed velocity
	end if
	if (ibc(iz,iy,ix).eq.ibcwal) then
	 ibcflux(iz,iy,ix)=3                   ! wall: zero flux at the face
	end if

      end do
      end do
      end do


!     Pressure boundary
!     -----------------

      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1
       if (ibcpres(iz,iy,ix).eq.2) &
!!           dp(iz,iy,ix)=prfor(iz,iy,ix)-prhyd(iz,iy,ix)
            dp(iz,iy,ix)=0.

      end do
      end do
      end do


!     Momentum contribution
!     ---------------------

      du=(rho*v1-rho0*v10)/dt                                       ! compute the momentum contribution at the center
      dv=(rho*v2-rho0*v20)/dt
      dw=(rho*v3-rho0*v30)/dt

      call vecflu(nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &               ! interpolate the momentum contribution at the face
                  ibcflux,vc,snx,sny,snz,du,dv,dw,fdux,fduy,fduz)

        
!     Air fluxes without pressure effects
!     -----------------------------------


      fax=fax+dt*fdux
      fay=fay+dt*fduy
      faz=faz+dt*fduz


      call velfil(lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                  ibcflux,vc,sx,sy,sz,snx,sny,snz, &
                  rho,v1,v2,v3,fax,fay,faz)


      call diverg('XYZ',nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                  fax,fay,faz,vc,div)	

      call minmax(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,div, &
                  divmin,divmax)
      write(lmes,'(A32)') 'Min and max density variation'	
      write(lmes,'(2E12.3)') divmin,divmax



      
!     Pressure effects
!     ----------------

        	
      call diverg('XYZ',nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                  fax,fay,faz,vc,div)
		
      write(lmes,'(A32)') 'Min and max density variation'	
      write(lmes,'(2E12.3)') divmin,divmax
      

      cx=1. ; cy=1. ; cz=1.
      call acoustic('XYZ',lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,dt,iter, &
                    ibcpres,cx,cy,cz,vc,snx,sny,snz,div,dp)

      call grad('XYZ',nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                ibcpres,vc,snx,sny,snz,dp,cx,cy,cz, &
                grdpx,grdpy,grdpz)
  

!     Air fluxes with pressure effects
!     --------------------------------
 
      fax=fax-dt*grdpx
      fay=fay-dt*grdpy
      faz=faz-dt*grdpz 

      call diverg('XYZ',nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                  fax,fay,faz,vc,div)

      call minmax(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,div, &
                  divmin,divmax)
      write(lmes,'(A32)') 'Min and max density variation'	
      write(lmes,'(2E12.3)') divmin,divmax

 
      write(lmes,'(A)') '======================'
      write(lmes,'(A)') 
     
      pr=prhyd+dp


!     Air density evolution
!     ----------------------

!      rho=rho0-dt*div
       rho=rhohyd+dp/(300*300)

!     Velocity at the center
!     ----------------------

      call fluvec(lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &             ! interpolate the velocity at the center
                  snx,sny,snz,sx,sy,sz,fax,fay,faz,v1,v2,v3)

        
      v1(izs:ize,iys:iye,ixs:ixe)=v1(izs:ize,iys:iye,ixs:ixe)/rho(izs:ize,iys:iye,ixs:ixe)
      v2(izs:ize,iys:iye,ixs:ixe)=v2(izs:ize,iys:iye,ixs:ixe)/rho(izs:ize,iys:iye,ixs:ixe)
      v3(izs:ize,iys:iye,ixs:ixe)=v3(izs:ize,iys:iye,ixs:ixe)/rho(izs:ize,iys:iye,ixs:ixe)

! Store the density and the velocity after the pressure calculation
! -----------------------------------------------------------------

      rho0=rho ; v10=v1 ; v20=v2 ; v30=v3 ; dp0=dp ; dph0=dph
      
      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine acoustic (swdir,lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,dt, &
                           iter,ibc,cx,cy,cz,vc,snx,sny,snz,div,dp)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                     Acoustic equation resolution
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      character*3 swdir                               ! direction swich
      integer lmes                                    ! unit number of the message file
      integer nx,ny,nz                                ! number of grid points
      integer ixs,iys,izs                             ! starting loop indices
      integer ixe,iye,ize                             ! ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)            ! boundary conditions switch
      real dt
      real vc(0:nzm+1,0:nym+1,0:nxm+1)                ! volume of the control volumes
      real snx(3,0:nzm+1,0:nym+1,nxm+1)
      real sny(3,0:nzm+1,nym+1,0:nxm+1)
      real snz(3,nzm+1,0:nym+1,0:nxm+1)               ! surface * normal of the control volumes
      real div(0:nzm+1,0:nym+1,0:nxm+1)               ! velocity divergence
      real cx(0:nzm+1,0:nym+1,nxm+1)                  ! coefficient at the cell faces
      real cy(0:nzm+1,nym+1,0:nxm+1)
      real cz(nzm+1,0:nym+1,0:nxm+1)


! Input - Output
      real dp(0:nzm+1,0:nym+1,0:nxm+1)                ! pressure


! Local
      integer ix,iy,iz
      integer ini
      integer iter
      integer itmax
      integer itol
      real err
      real tol
      real b(0:nzm+1,0:nym+1,0:nxm+1)
      real am(-1:1,-1:1,-1:1,0:nzm+1,0:nym+1,0:nxm+1) ! matrix of the Laplacien
      real gx(-1:1,-1:1,-1:0,0:nzm+1,0:nym+1,nxm+1)   ! coefficient for the gradient * normal calculation
      real gy(-1:1,-1:0,-1:1,0:nzm+1,nym+1,0:nxm+1)   !
      real gz(-1:0,-1:1,-1:1,nzm+1,0:nym+1,0:nxm+1)   !
      real csound
      integer lnblnk                                  ! intrinsic function: gives the last non-blank position in a character chain

      save ini,gx,gy,gz

      data ini/1/
! ----------------------------------------------------------------------


      if (ini.eq.1) then

       call grdcoef3D(nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                      ibc,vc,snx,sny,snz,gx,gy,gz)
 
       ini=0
        
      end if
	

      call matlap(swdir,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                  ibc,vc,snx,sny,snz,cx,cy,cz,gx,gy,gz,am)



      call secterm(lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                   ibc,dt,div,dp,b)
	


!       if (ini.ne.1) then

!        csound=300.
!
!       do ix=0,nx+1
!       do iy=0,ny+1
!       do iz=0,nz+1
!        b(iz,iy,ix)=b(iz,iy,ix)                        &
!                  +dp(iz,iy,ix)/csound/csound/dt/dt
!        am(0,0,0,iz,iy,ix)=am(0,0,0,iz,iy,ix)          &
!                         +1./csound/csound/dt/dt
!       end do
!       end do
!       end do!
!
!       end if

	

      if (index(swdir,'X').eq.0.and.index(swdir,'Y').eq.0) then

       call asolve(1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,b, &
                   am,dp)
      
      else	

       itol=2
       tol=0.001
       itmax=500
       
       call linbcg(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,b,am,dp, &
                   itol,tol,itmax,iter,err)


      end if


!      if (ini.ne.1) then
!
!       do ix=0,nx+1
!       do iy=0,ny+1
!       do iz=0,nz+1
!        am(0,0,0,iz,iy,ix)=am(0,0,0,iz,iy,ix)      &
!                        -1./csound/csound/dt/dt
!       end do
!       end do
!       end do
!
!      end if



      write (lmes,*) 'iter=',iter

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine secterm (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                          ibc,dt,div,dp,b)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!  Calculation of the second term for the acoustic equation resolution
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
      integer lmes                             ! unit number of the message file
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      real dt
      real div(0:nzm+1,0:nym+1,0:nxm+1)        ! velocity divergence
      real dp(0:nzm+1,0:nym+1,0:nxm+1)         ! pressure


! Output
      real b(0:nzm+1,0:nym+1,0:nxm+1)          ! second term of the acoustic equation


! Local
      integer ix,iy,iz

! ----------------------------------------------------------------------

! Initialisation
! --------------

      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1
        b(iz,iy,ix)=0.
      end do
      end do
      end do


! Inside points
! -------------

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       if (ibc(iz,iy,ix).eq.0) then
        b(iz,iy,ix)=div(iz,iy,ix)/dt
       end if
      end do  ! iz
      end do  ! iy
      end do  ! ix

! Fixed values
! ------------

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize
       if (ibc(iz,iy,ix).eq.2) then
        b(iz,iy,ix)=dp(iz,iy,ix)
       end if
      end do  ! iz
      end do  ! iy
      end do  ! ix

      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine deltdyna (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                            dtmin,dtmax,grav,vc,snx,sny,snz, &
                            pt,pthyd,fax,fay,faz,rho,dt)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!-----------------------------------------------------------------------
!             Calculation of time step for the dynamic
!
! Find the minimum time step between advection and buoyancy time steps
!-----------------------------------------------------------------------


!-----------------------------------------------------------------------
       implicit none

       include 'dim.h'
!-----------------------------------------------------------------------

!Input:
      integer lmes
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer nx,ny,nz                         ! number of grid points
      real grav                                ! gravity accelaration
      real dtmin                               ! minimum possible time step
      real dtmax                               ! maximal possible time step
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)          ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real snx(3,0:nzm+1,0:nym+1,nxm+1)
      real sny(3,0:nzm+1,nym+1,0:nxm+1)
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes

!Output:
      real dt                                  ! time step requiered for the simulation

!Local:
      integer nt
      real dtlim                               ! maximum possible time step for numerical stability
      real ctrp                                ! maximum courant number for transport time step
      parameter (ctrp=1.)
      real cbuoy                               ! maximum courant number for buoyancy time step
      parameter (cbuoy=.8)

!-----------------------------------------------------------------------

      call deltadve (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                     dtmin,dtmax,fax,fay,faz,rho,vc,ctrp,nt,dtlim)

      if (dt.gt.dtlim) then
       dt=dtlim
      end if

!!      call deltbuoy (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize,
!!     &               dtmin,dtmax,fax,fay,faz,rho,cbuoy,nt,dtlim,
!!     &               pt,pthyd,grav,vc,snx,sny,snz)

      if (dt.gt.dtlim) then
       dt=dtlim
      end if

      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine velfil(lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                         ibc,vc,sx,sy,sz,snx,sny,snz, &
                         rho,v1,v2,v3,fax,fay,faz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!-----------------------------------------------------------------------
!                      Velocity filter
!-----------------------------------------------------------------------


!-----------------------------------------------------------------------
       implicit none

       include 'dim.h'
!-----------------------------------------------------------------------

!Input:
      integer lmes
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer nx,ny,nz                         ! number of grid points
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real sx(0:nzm+1,0:nym+1,nxm+1)           ! surface of the control volumes
      real sy(0:nzm+1,nym+1,0:nxm+1)           ! surface of the control volumes
      real sz(nzm+1,0:nym+1,0:nxm+1)           ! surface of the control volumes
      real snx(3,0:nzm+1,0:nym+1,nxm+1)        ! surface * normal of the control volumes
      real sny(3,0:nzm+1,nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity

!Input-Output:
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)          ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)

!Local:
      integer ix,iy,iz
      real rhov1(0:nzm+1,0:nym+1,0:nxm+1)      ! density * wind velocity
      real rhov2(0:nzm+1,0:nym+1,0:nxm+1)      ! density * wind velocity
      real rhov3(0:nzm+1,0:nym+1,0:nxm+1)      ! density * wind velocity
      real sfax(0:nzm+1,0:nym+1,nxm+1)
      real sfay(0:nzm+1,nym+1,0:nxm+1)         ! smoothed air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real sfaz(nzm+1,0:nym+1,0:nxm+1)
      real vn(nmax+1)
      real epsilon(nmax+1)
      real der(nmax)
      real epsmax

!-----------------------------------------------------------------------

        epsmax=1.
!       epsmax=0.5
!       epsmax=0.25
!      epsmax=0.125
!      epsmax=0.0625  ! OK (everywhere filtred)
!      epsmax=0.03125 ! pas OK (everywhere filtred)
!      epsmax=0.015625
!      epsmax=0.0078125
!      epsmax=0.00390625
!       epsmax=0.0

! interpolate the momentum at the face

      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1
       rhov1(iz,iy,ix)=rho(iz,iy,ix)*v1(iz,iy,ix)
       rhov2(iz,iy,ix)=rho(iz,iy,ix)*v2(iz,iy,ix)
       rhov3(iz,iy,ix)=rho(iz,iy,ix)*v3(iz,iy,ix)
      end do
      end do
      end do
      call vecflu(nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                  ibc,vc,snx,sny,snz,rhov1,rhov2,rhov3, &
                  sfax,sfay,sfaz)


! estimate the filter intensity

! X-direction

      do iy=iys,iye
      do iz=izs,ize
       do ix=ixs,ixe+1
        vn(ix)=fax(iz,iy,ix)/sx(iz,iy,ix)
       end do
       do ix=ixs,ixe
        der(ix)=vn(ix+1)-vn(ix)
       end do
       do ix=ixs,ixe+1
        epsilon(ix)=0.
        epsilon(ix)=epsmax
       end do
       epsilon(ixs)=epsmax
       epsilon(ixe+1)=epsmax
!       do ix=ixs+1,ixe-1
!        if (der(ix-1)*der(ix).lt.0. &
!            .and.der(ix)*der(ix+1).lt.0.) then
!        if (fax(iz,iy,ix-1)*fax(iz,iy,ix).lt.0. &
!            .and.fax(iz,iy,ix)*fax(iz,iy,ix+1).lt.0.) then
!         epsilon(ix)=max(epsmax,epsilon(ix))
!         epsilon(ix+1)=max(epsmax,epsilon(ix+1))
!	end if
!       end do
       do ix=ixs,ixe+1
         fax(iz,iy,ix)=(1.-epsilon(ix))*fax(iz,iy,ix) &
                      +epsilon(ix)*sfax(iz,iy,ix)
       end do
      end do ! iz
      end do ! iy
   

! Y-direction

      do iz=izs,ize
      do ix=ixs,ixe
       do iy=iys,iye+1
        vn(iy)=fay(iz,iy,ix)/sy(iz,iy,ix)
       end do
       do iy=iys,iye
        der(iy)=vn(iy+1)-vn(iy)
       end do
       do iy=iys,iye+1
        epsilon(iy)=0.
        epsilon(iy)=epsmax
       end do
       epsilon(iys)=epsmax
       epsilon(iye+1)=epsmax
!       do iy=iys+1,iye-1
!        if (der(iy-1)*der(iy).lt.0. &
!            .and.der(iy)*der(iy+1).lt.0.) then
!        if (fay(iz,iy-1,ix)*fay(iz,iy,ix).lt.0. &
!            .and.fay(iz,iy,ix)*fay(iz,iy+1,ix).lt.0.) then
!         epsilon(iy)=max(epsmax,epsilon(iy))
!         epsilon(iy+1)=max(epsmax,epsilon(iy+1))
!	end if
!       end do
       do iy=iys,iye+1
         fay(iz,iy,ix)=(1.-epsilon(iy))*fay(iz,iy,ix) &
                      +epsilon(iy)*sfay(iz,iy,ix)
       end do
      end do ! ix
      end do ! iz

! Z-direction

      do ix=ixs,ixe
      do iy=iys,iye
       do iz=izs,ize+1
        vn(iz)=faz(iz,iy,ix)/sz(iz,iy,ix)
       end do
       do iz=izs,ize
        der(iz)=vn(iz+1)-vn(iz)
       end do
       do iz=izs,ize+1
        epsilon(iz)=0.
        epsilon(iz)=epsmax
       end do
       epsilon(izs)=epsmax
       epsilon(ize+1)=epsmax
!       do iz=izs+1,ize-1
!        if (der(iz-1)*der(iz).lt.0. &
!            .and.der(iz)*der(iz+1).lt.0.) then
!        if (faz(iz-1,iy,ix)*faz(iz,iy,ix).lt.0. &
!            .and.faz(iz,iy,ix)*faz(iz+1,iy,ix).lt.0.) then
!         epsilon(iz)=max(epsmax,epsilon(iz))
!         epsilon(iz+1)=max(epsmax,epsilon(iz+1))
!	end if
 !       end do
       do iz=izs,ize+1
         faz(iz,iy,ix)=(1.-epsilon(iz))*faz(iz,iy,ix) &
                      +epsilon(iz)*sfaz(iz,iy,ix)
       end do
      end do ! iz
      end do ! ix


      return
      end

! ===6================================================================72
! ===6================================================================72

       subroutine grdtol(lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                         tol,dt,fax,fay,faz,grdpx,grdpy,grdpz)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!-----------------------------------------------------------------------
!                    Tolerence for pressure gradient
!-----------------------------------------------------------------------


!-----------------------------------------------------------------------
       implicit none

       include 'dim.h'
!-----------------------------------------------------------------------

!Input:
      integer lmes
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer nx,ny,nz                         ! number of grid points
      real tol                                 ! tolerence
      real dt                                  ! time step
      real fax(0:nzm+1,0:nym+1,nxm+1)
      real fay(0:nzm+1,nym+1,0:nxm+1)          ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)
      


!Input-Output:
      real grdpx(0:nzm+1,0:nym+1,nxm+1)        !
      real grdpy(0:nzm+1,nym+1,0:nxm+1)
      real grdpz(nzm+1,0:nym+1,0:nxm+1)

!Local:
      integer ix,iy,iz


!-----------------------------------------------------------------------

! X-direction

      do iy=iys,iye
      do iz=izs,ize
      do ix=ixs,ixe+1
       if (fax(iz,iy,ix).ne.0.) then
	if (abs(dt*grdpx(iz,iy,ix)/fax(iz,iy,ix)).le.tol) grdpx(iz,iy,ix)=0.
       end if
      end do
      end do ! iz
      end do ! iy

! Y-direction

      do iz=izs,ize
      do ix=ixs,ixe
      do iy=iys,iye+1
       if (fay(iz,iy,ix).ne.0.) then
	if (abs(dt*grdpy(iz,iy,ix)/fay(iz,iy,ix)).le.tol) grdpy(iz,iy,ix)=0.
       end if
      end do
      end do ! ix
      end do ! iz

! Z-direction

      do ix=ixs,ixe
      do iy=iys,iye
      do iz=izs,ize+1
       if (faz(iz,iy,ix).ne.0.) then
	if (abs(dt*grdpz(iz,iy,ix)/faz(iz,iy,ix)).le.tol) grdpz(iz,iy,ix)=0.
       end if
      end do
      end do ! iz
      end do ! ix


     return
     end

! ===6================================================================72
! ===6================================================================72
