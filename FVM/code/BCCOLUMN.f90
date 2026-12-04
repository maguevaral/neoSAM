! ===6================================================================72
! ===6================================================================72

        subroutine BCCOLUMN(swini,lpar,lmes, &
                            nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                            ibc,ibcfix,ibczgr,ibcwal,ibcope,ibccol, &
			    dt,snx,sny,snz,vc,cdz,srim_v1,srim_v2, &
			    srim_v3,srim_pt,srim_hum,srim_tke, &
			    srex_v1,srex_v2,srex_v3,srex_pt, &
			    srex_hum,srex_tke, &
			    rho,v1,v2,v3,pt,hum,tke, &
                            v1for,v2for,v3for,ptfor,humfor,forrat)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                       Column calculation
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

      real dt                                  ! time step
      real snx(3,0:nzm+1,0:nym+1,nxm+1)        ! surface * normal of the control volumes
      real sny(3,0:nzm+1,nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real cdz(nzm+1,0:nym+1,0:nxm+1)          ! diffusion coefficent on the face in the Z-direction
      real srim_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for potential temperature
      real srim_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for humidity
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for turbulent kinetic energy
      real srex_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for potential temperature
      real srex_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for humidity
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for turbulent kinetic energy
      real v1for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v2for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v3for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real ptfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing potential temperature
      real humfor(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing absolute air humidity
      real forrat(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing ratio



! Input -Output
! -------------
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! absolute air humidity
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy

! Local
! -----
      integer swcol
      integer ns
      integer i
      integer ix,iy,iz
      integer ibc1D(0:nzm+1)
      real rt(nsm,0:nzm+1)                       ! mixing ratio
      real srim(nsm,0:nzm+1)                     ! implicit source for wind velocity
      real srex(nsm,0:nzm+1)                     ! explicit source for wind velocity


! ----------------------------------------------------------------------


! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then
     	
      endif ! swini


! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------
 

      if (swini.eq.0) then
      
	do iy=iys-1,iye+1
        do i=0,1
         ix=i*(ixe+1-ixs+1)+ixs-1 
         swcol=1
         do iz=1,nz
	  if (ibc(iz,iy,ix).ne.ibccol) swcol=0
	 end do

         if (swcol.eq.1) then

          ns=6
          rt(1,:)=v1(:,iy,ix)
          rt(2,:)=v2(:,iy,ix)
          rt(3,:)=pt(:,iy,ix)
          rt(4,:)=hum(:,iy,ix)
          rt(5,:)=tke(:,iy,ix)
	  rt(6,:)=v3(:,iy,ix)
          srex(1,:)=srex_v1(:,iy,ix)
          srex(2,:)=srex_v2(:,iy,ix)
          srex(3,:)=srex_pt(:,iy,ix)
          srex(4,:)=srex_hum(:,iy,ix)
          srex(5,:)=srex_tke(:,iy,ix)
          srex(6,:)=srex_v3(:,iy,ix)
	  srim(1,:)=srim_v1(:,iy,ix)
          srim(2,:)=srim_v2(:,iy,ix)
          srim(3,:)=srim_pt(:,iy,ix)
          srim(4,:)=srim_hum(:,iy,ix)
          srim(5,:)=srim_tke(:,iy,ix)
	  srim(6,:)=srim_v3(:,iy,ix)
 
          ibc1D=0
	  ibc1D(0)=1
	  ibc1D(nz+1)=1

	
          call column (lpar,lmes,ns,nz,izs,ize,ibc1D, &
                       dt,snz(:,:,iy,ix),vc(:,iy,ix),cdz(:,iy,ix), &
		       srim,srex,rho(:,iy,ix),rt)


          v1(:,iy,ix)=rt(1,:)
          v2(:,iy,ix)=rt(2,:)
          pt(:,iy,ix)=rt(3,:)
          hum(:,iy,ix)=rt(4,:)
          tke(:,iy,ix)=rt(5,:)
          v3(:,iy,ix)=rt(6,:)
         end if
	 	 	  
        end do ! ix
        end do ! iy
	 
	do ix=ixs,ixe
        do i=0,1
         iy=i*(iye+1-iys+1)+iys-1

         swcol=1
         do iz=1,nz
	  if (ibc(iz,iy,ix).ne.ibccol) swcol=0
	 end do

         if (swcol.eq.1) then

          ns=6
          rt(1,:)=v1(:,iy,ix)
          rt(2,:)=v2(:,iy,ix)
          rt(3,:)=pt(:,iy,ix)
          rt(4,:)=hum(:,iy,ix)
          rt(5,:)=tke(:,iy,ix)
	  rt(6,:)=v3(:,iy,ix)
	  srex(1,:)=srex_v1(:,iy,ix)
          srex(2,:)=srex_v2(:,iy,ix)
          srex(3,:)=srex_pt(:,iy,ix)
          srex(4,:)=srex_hum(:,iy,ix)
          srex(5,:)=srex_tke(:,iy,ix)
          srex(6,:)=srex_v3(:,iy,ix)
	  srim(1,:)=srim_v1(:,iy,ix)
          srim(2,:)=srim_v2(:,iy,ix)
          srim(3,:)=srim_pt(:,iy,ix)
          srim(4,:)=srim_hum(:,iy,ix)
          srim(5,:)=srim_tke(:,iy,ix)
          srim(6,:)=srim_v3(:,iy,ix)
 
          ibc1D=0
	  ibc1D(0)=1
	  ibc1D(nz+1)=1
	
	
          call column (lpar,lmes,ns,nz,izs,ize,ibc1D, &
                       dt,snz(:,:,iy,ix),vc(:,iy,ix),cdz(:,iy,ix), &
		       srim,srex,rho(:,iy,ix),rt)
		 
     
	  v1(:,iy,ix)=rt(1,:)
          v2(:,iy,ix)=rt(2,:)
          pt(:,iy,ix)=rt(3,:)
	  hum(:,iy,ix)=rt(4,:)
          tke(:,iy,ix)=rt(5,:)
          v3(:,iy,ix)=rt(6,:) 
	 end if	 
	
        end do ! ix
        end do ! iy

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
      end ! COLUMN

! ===6================================================================72
! ===6================================================================72


      subroutine rpbccolumn (lpar,lmes,forfile)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!      Read the forcing file name
! ----------------------------------------------------------------------

      implicit none
      include 'dim.h'

! Input
      integer lpar
      integer lmes

! Output
      character*256 forfile                    ! forcing file name

! Local
      character*256 line
      character*256 name
      integer nsub
      character*256 sub(256)

! ----------------------------------------------------------------------
! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line

        if (index(line,'Forcing file').ne.0) then
         read(lpar,'(A256)') name
         call ckisub(name,sub,nsub)
         if (nsub.gt.1.or.nsub.le.0) then
          write(lmes,*)'Program stop'
          write(lmes,*)'Error reading the forcing file name'
          write(lmes,*)'No spaces must be included in the name'
           stop
         end if
         forfile=sub(1)
	end if

      go to 10

 20   continue

      rewind(lpar)

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine column (lpar,lmes,ns,nz,izs,ize,ibc, &
                         dt,snz,vc,cdz,srim,srex,rho,rt)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                       Column calculation
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer ns                               ! number of species
      integer nz                               ! number of grid points
      integer izs,ize                          ! loop indices
      integer ibc(0:nzm+1)                     ! boundary conditions switch

      real dt                                  ! time step
      real snz(3,nzm+1)                        ! surface * normal of the control volumes
      real vc(0:nzm+1)                         ! volume of the control volumes
      real cdz(nzm+1)                          ! diffusion coefficent on the face in the Z-direction
      real srim(nsm,0:nzm+1)                   ! implicit source for wind velocity
      real srex(nsm,0:nzm+1)                   ! explicit source for wind velocity
      real rho(0:nzm+1)                        ! air density



! Input -Output
! -------------
      real rt(nsm,0:nzm+1)                      ! mixing ratio


! Local
! -----
      integer i
      integer is
      integer iz,jz
      integer l
      real vf
      real snc(3,0:nzm+1)
      real gz(-1:0,nzm+1)                      !
 
      real rt1D(nz)                       ! mixing ratio
      real b(nz)                          ! second (explicit) term of the diffusion equation
      real am(-1:1,nz)                    ! matrix of the Laplacien
      real a(-1:1,nz)                    ! matrix of the Laplacien


! ----------------------------------------------------------------------
	
!    Compute the gradient coefficient for the colomn resolution
      
      do iz=izs,ize+1
      
       do jz=-1,0
	gz(jz,iz)=0.
       end do

       if (ibc(iz-1).ne.1.and.ibc(iz).ne.1) then

        vf=(vc(iz-1)+vc(iz))/2.
	
        do l=1,3
         snc(l,iz-1)=(snz(l,iz-1)+snz(l,iz))/2.
         snc(l,iz)=(snz(l,iz)+snz(l,iz+1))/2.
        end do
        
	
        do l=1,3
         gz(-1,iz)=gz(-1,iz)-snz(l,iz)*snc(l,iz-1)
        end do
        gz(-1,iz)=gz(-1,iz)/vf

        do l=1,3
         gz(0,iz)=gz(0,iz)+snz(l,iz)*snc(l,iz)
        end do
        gz(0,iz)=gz(0,iz)/vf

       end if 
      end do  ! iz

!    Compute the diffusion matrix

      am=0.
      
      do iz=izs,ize      
        do jz=0,1
         am(jz,iz)=am(jz,iz)+(gz(jz-1,iz+1)*cdz(iz+1))/vc(iz)
        end do
        do jz=-1,0
         am(jz,iz)=am(jz,iz)-(gz(jz,iz)*cdz(iz))/vc(iz)
        end do
      end do  ! iz
      
     
!    Solve the diffusion on the column
    
      do is=1,ns
        
       do iz=1,nz  
	am(0,iz)=am(0,iz)+(rho(iz)*srim(is,iz)-rho(iz)/dt)              ! implicit source term                          
       end do  ! iz
      
       do iz=1,nz  
        rt1D(iz)=rt(is,iz)
        b(iz)=(-rho(iz)*srex(is,iz)-rho(iz)*rt1D(iz)/dt)                ! explicit source term                     
       end do  ! iz
 

        a=am 
        
	call tridia(nz,a,b,rt1D)


       do iz=1,nz  
        am(0,iz)=am(0,iz)-(rho(iz)*srim(is,iz)-rho(iz)/dt)              ! implicit source term                           
       end do  ! iz

       do iz=izs,ize
        rt(is,iz)=rt1D(iz)
       end do  ! iz

      end do ! is
	            
      return
      end

! ===6================================================================72
! ===6================================================================72
