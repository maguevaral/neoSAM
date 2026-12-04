! ===6================================================================72
! ===6================================================================72

       subroutine adv1D (swdir,ns,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                         fax,fay,faz,sx,sy,sz,vc,dxc,dyc,dzc, &
                         dt,isteep,nord,rho,rt)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!    --------------------------------------------------------------------
!           Calculation of the transport in one of the three directions
!    --------------------------------------------------------------------


       implicit none

       include 'dim.h'


! Input:
      integer swdir
      integer ixs,iys,izs                       ! starting loop indices
      integer ixe,iye,ize                       ! ending loop indices
      integer nx,ny,nz                          ! number of grid points
      integer ns                                ! number of specie
      integer isteep                            ! steepening switch (0 -> no steepening)
      integer nord                              ! interpolation order switch (from 0 to 3)
      real dt                                   ! time step
      real fax(0:nzm+1,0:nym+1,nxm+1)           ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real fay(0:nzm+1,nym+1,0:nxm+1)           ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real faz(nzm+1,0:nym+1,0:nxm+1)           ! air (or water...) mass /Dt crossing the faces (sur*nor*vel*den)
      real dxc(0:nzm+1,0:nym+1,0:nxm+1)         ! space steps
      real dyc(0:nzm+1,0:nym+1,0:nxm+1)         ! space steps
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)         ! space steps
      real sx(0:nzm+1,0:nym+1,nxm+1)            ! surface of the control volumes
      real sy(0:nzm+1,nym+1,0:nxm+1)            ! surface of the control volumes
      real sz(nzm+1,0:nym+1,0:nxm+1)            ! surface of the control volumes
      real vc(0:nzm+1,0:nym+1,0:nxm+1)          ! volumes of the elements

! Input-Output:
      real rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)      ! mixing ratio
      real rho(0:nzm+1,0:nym+1,0:nxm+1)         ! air (or water...) density


! Local:
      integer ix,iy,iz,is
      real rtmp(nsm,0:nmax+1)
      real rftmp(nsm,nmax+1)
      real frtmp(nsm,nmax+1)
      real fatmp(nmax+1)
      real vftmp(nmax+1)
      real vctmp(0:nmax+1)
      real rhotmp(0:nmax+1)


!    --------------------------------------------------------------------


      call cenfac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,ibc,vc,v1, &
                  v1x,v1y,v1z)
      call cenfac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,ibc,vc,v2, &
                  v2x,v2y,v2z)
      call cenfac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,ibc,vc,v3, &
                  v3x,v3y,v3z)
      call cenfac(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,ibc,vc,rho, &
                  rhox,rhoy,rhoz)

      do iy=iys,iye
      do iz=izs,ize

       do ix=ixs,ixe+1
        v1x(iz,iy,ix)=(fax(iz,iy,ix)/rhox(iz,iy,ix) &
                       -snx(2,iz,iy,ix)*v2x(iz,iy,ix) &
                       -snx(3,iz,iy,ix)*v3x(iz,iy,ix)) &
                      /snx(1,iz,iy,ix)
       end do

       do ix=ixs,ixe
        fc(iz,iy,ix)=(snx(1,iz,iy,ix)+snx(1,iz,iy,ix+1))/2. &
                       *rho(iz,iy,ix)*v1(iz,iy,ix) &
                     +(snx(2,iz,iy,ix)+snx(2,iz,iy,ix+1))/2. &
                       *rho(iz,iy,ix)*v2(iz,iy,ix) &
                     +(snx(3,iz,iy,ix)+snx(3,iz,iy,ix+1))/2. &
                       *rho(iz,iy,ix)*v3(iz,iy,ix)
       end do
       fc(iz,iy,ixs-1)=
       fc(iz,iy,ixe+1)=

       do ix=ixs,ixe
        fcy(iz,iy,ix)=(fay(iz,iy,ix-1)+fay(iz,iy,ix))/2.
        if (ibc(iz,iy,ix).eq.1) fcy(iz,iy,ix)=(fay(iz,iy,ix-1))/2.
        if (ibc(iz,iy,ix-1).eq.1) fcy(iz,iy,ix)=(fay(iz,iy,ix))/2.
       end do

       do ix=ixs,ixe
        fcz(iz,iy,ix)=(faz(iz,iy,ix-1)+faz(iz,iy,ix))/2.
        if (ibc(iz,iy,ix).eq.1) fcz(iz,iy,ix)=(faz(iz,iy,ix-1))/2.
        if (ibc(iz,iy,ix-1).eq.1) fcz(iz,iy,ix)=(faz(iz,iy,ix))/2.
       end do

       do ix=ixs-1,ixe
        vx(iz,iy,ix)=(vc(iz,iy,ix-1)+vc(iz,iy,ix))/2.
        if (ibc(iz,iy,ix).eq.1) vx(iz,iy,ix)=vc(iz,iy,ix-1)/2.
        if (ibc(iz,iy,ix-1).eq.1) vx(iz,iy,ix)=vc(iz,iy,ix)/2.
       end do

      end do
      end do



      do ix=ixs,ixe
      do iy=iys,iye+1
      do iz=izs,ize
       v2y(iz,iy,ix)=(fay(iz,iy,ix)/rhoy(iz,iy,ix) &
                      -sny(1,iz,iy,ix)*v1y(iz,iy,ix) &
                      -sny(3,iz,iy,ix)*v3y(iz,iy,ix)) &
                     /sny(2,iz,iy,ix)
      end do
      end do
      end do

      do ix=ixs,ixe
      do iy=iys,iye+1
      do iz=izs,ize
       v3z(iz,iy,ix)=(faz(iz,iy,ix)/rhoz(iz,iy,ix) &
                      -snz(1,iz,iy,ix)*v1z(iz,iy,ix) &
                      -snz(2,iz,iy,ix)*v2z(iz,iy,ix)) &
                     /snz(3,iz,iy,ix)
      end do
      end do
      end do

! X-direction
! -----------

       if (swdir.eq.1.and.nx.gt.1) then

        do iy=1,ny
        do iz=1,nz

         do ix=0,nx+1
         do is=1,ns
          rtmp(is,ix)=rt(is,iz,iy,ix)
         end do
	 end do
	 	
	 do ix=0,nx+1
          rhotmp(ix)=rho(iz,iy,ix)
          vctmp(ix)=vc(iz,iy,ix)
         end do
	
	 do ix=1,nx+1
          fatmp(ix)=dt*fax(iz,iy,ix)
         end do
        	
	 do ix=1,nx+1
          vftmp(ix)=0.
          if (fatmp(ix).gt.0..and.rhotmp(ix-1).ne.0.) then
           vftmp(ix)=fatmp(ix)/rhotmp(ix-1)/vctmp(ix-1)
          end if
          if (fatmp(ix).lt.0..and.rhotmp(ix).ne.0.) then
           vftmp(ix)=fatmp(ix)/rhotmp(ix)/vctmp(ix)
          end if
         end do
	
         call crowley (ns,nx,ixs,ixe,rtmp,vftmp,rftmp, &
                       isteep,nord)

	 do ix=1,nx+1
         do is=1,ns
          frtmp(is,ix)=fatmp(ix)*rftmp(is,ix)
         end do
         end do

	 call unilim (ns,nx,ixs,ixe,rtmp,rhotmp,fatmp,vctmp,frtmp)
	  	
	 do ix=1,nx
         do is=1,ns
          rtmp(is,ix)=rtmp(is,ix)*rhotmp(ix) &
                     -(frtmp(is,ix+1)-frtmp(is,ix))/vctmp(ix)
	 end do
         end do
	       	
	 do ix=1,nx
          rho(iz,iy,ix)=rhotmp(ix) &
                      -(fatmp(ix+1)-fatmp(ix))/vctmp(ix)
         end do
	
	 do ix=1,nx
         do is=1,ns
          if (rho(iz,iy,ix).ne.0) then
           rt(is,iz,iy,ix)=rtmp(is,ix)/rho(iz,iy,ix)
	  else
          rt(is,iz,iy,ix)=0.
	  end if
         	
	 end do
         end do

        end do    ! iz
        end do    ! iy

       end if			

! Y-direction
! -----------

       if (swdir.eq.2.and.ny.gt.1) then

        do ix=1,nx
        do iz=1,nz

         do iy=0,ny+1
         do is=1,ns
          rtmp(is,iy)=rt(is,iz,iy,ix)
         end do
         end do

         do iy=0,ny+1
          rhotmp(iy)=rho(iz,iy,ix)
          vctmp(iy)=vc(iz,iy,ix)
         end do
	
         do iy=1,ny+1
          fatmp(iy)=dt*fay(iz,iy,ix)
         end do

	 do iy=1,ny+1
          vftmp(iy)=0.
          if (fatmp(iy).gt.0..and.rhotmp(iy-1).ne.0.) then
	   vftmp(iy)=fatmp(iy)/rhotmp(iy-1)/vctmp(iy-1)
          end if
          if (fatmp(iy).lt.0..and.rhotmp(iy).ne.0.) then
	   vftmp(iy)=fatmp(iy)/rhotmp(iy)/vctmp(iy)
          end if
         end do
        	
         call crowley (ns,ny,iys,iye,rtmp,vftmp,rftmp, &
                       isteep,nord)

         do iy=1,ny+1
         do is=1,ns
          frtmp(is,iy)=fatmp(iy)*rftmp(is,iy)
         end do
         end do

         call unilim (ns,ny,iys,iye,rtmp,rhotmp,fatmp,vctmp,frtmp)

         do iy=1,ny
         do is=1,ns
          rtmp(is,iy)=rtmp(is,iy)*rhotmp(iy) &
                     -(frtmp(is,iy+1)-frtmp(is,iy))/vctmp(iy)
         end do
         end do

         do iy=1,ny
          rho(iz,iy,ix)=rhotmp(iy) &
                      -(fatmp(iy+1)-fatmp(iy))/vctmp(iy)
         end do

         do iy=1,ny
         do is=1,ns
          if (rho(iz,iy,ix).ne.0) then
           rt(is,iz,iy,ix)=rtmp(is,iy)/rho(iz,iy,ix)
          else
           rt(is,iz,iy,ix)=0.
          end if
         end do
         end do

        end do    ! iz
        end do    ! ix

       end if

! Z-direction
! -----------

       if (swdir.eq.3.and.nz.gt.1) then

        do ix=1,nx
        do iy=1,ny

         do iz=0,nz+1
         do is=1,ns
          rtmp(is,iz)=rt(is,iz,iy,ix)
         end do
         end do

         do iz=0,nz+1
          rhotmp(iz)=rho(iz,iy,ix)
          vctmp(iz)=vc(iz,iy,ix)
         end do
	
         do iz=1,nz+1		
          fatmp(iz)=dt*faz(iz,iy,ix)
         end do
         	
	 do iz=1,nz+1
          vftmp(iz)=0.
	  if (fatmp(iz).gt.0..and.rhotmp(iz-1).ne.0.) then
	   vftmp(iz)=fatmp(iz)/rhotmp(iz-1)/vctmp(iz-1)
          end if
	  if (fatmp(iz).le.0..and.rhotmp(iz).ne.0.) then
	   vftmp(iz)=fatmp(iz)/rhotmp(iz)/vctmp(iz)
	  end if
	 end do

         call crowley (ns,nz,izs,ize,rtmp,vftmp,rftmp, &
                       isteep,nord)
	
         do iz=1,nz+1
         do is=1,ns
          frtmp(is,iz)=fatmp(iz)*rftmp(is,iz)
         end do
         end do

         call unilim (ns,nz,izs,ize,rtmp,rhotmp,fatmp,vctmp,frtmp)

	 do iz=1,nz
         do is=1,ns
          rtmp(is,iz)=rtmp(is,iz)*rhotmp(iz) &
                     -(frtmp(is,iz+1)-frtmp(is,iz))/vctmp(iz)
         end do
         end do

         do iz=1,nz
          rho(iz,iy,ix)=rhotmp(iz) &
                      -(fatmp(iz+1)-fatmp(iz))/vctmp(iz)
         end do

         do iz=1,nz
         do is=1,ns
          if (rho(iz,iy,ix).ne.0) then
           rt(is,iz,iy,ix)=rtmp(is,iz)/rho(iz,iy,ix)
          else
           rt(is,iz,iy,ix)=0.
          end if	
         end do
         end do
	
        end do    ! iy
        end do    ! ix

       end if	     	

       return
       end

! ===6================================================================72
! ===6================================================================72
