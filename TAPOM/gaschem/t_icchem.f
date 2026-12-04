c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine icchem (lpar,lmes,nx,ny,nz,ns,ngas,swgas,swaero,
     &                    siltindex,spname,cc)

c ---------------------------------------------------------------------
c         Initialisation for the gas phase and aerosol chemistry
c ---------------------------------------------------------------------
c
c Input:  - lpar      : logical unit of the parameter file
c	  - lmes      : logical unit of the message file
c	  - nx,ny,nz  : number of grid points in the x-,y-,z-direction
c
c Output: - siltindex : index for the separation clay-silt (section)
c	  - spname    : name of the species (gas phase + aerosols)
c         - cc        : initial masses of the species
c	  - ns	      : number of species (gas phase + aerosols)
c         - ngas      : number of gas phase species (in subsname)
c
c Local:  - gasname   : name of the gas phase species (dim=nsubst)
c         - aname     : name of the aerosol species (dim=naspec*nsect)
c                       => ns=nsubst+(naspec*nsect)
c         - dpmax     : maximal diameter
c         - dpmin     : minimal diameter
c         - ratio     : =(dpmax/dpmin)**(1./float(nsect))
c         - ngas      : number of gas phase species (in subsname)
c
c ---------------------------------------------------------------------

       integer lpar,lmes,nx,ny,nz,ns,siltindex,is,isect,i
       real cc
       character*5 spname

       integer ngas,nreac
       real dpmax,dpmin,ratio
       character*12 gasname,aname
       logical swgas,swaero
       data dpmax /10.0/, dpmin /0.039062/
             
c ---------------------------------------------------------------------

       include 'dim.h'
       include 'nsect.inc'       ! aerosol calculation
       include 'param.inc'       ! aerosol calculation
       include 'gongcho.inc'     ! gas chemistry calculation

       dimension cc(nsm,0:nzm+1,0:nym+1,0:nxm+1)
              
       dimension spname(nsm),gasname(nsubst),aname(naspec*nsect)

c ---------------------------------------------------------------------
       

c     Definition of the gas phase species name
c     ----------------------------------------

       call subsname(ngas,nreac,gasname)
       
       if (ngas.ne.nsubst) then
        write(lmes,'(A)') 'Error in the number of gas phase species:'
        write(lmes,'(A)') 'maximum number of species defined in '
        write(lmes,'(A,I4)') 'gongcho.inc is',nsubst
        write(lmes,'(A)') 'and number of species found in '
        write(lmes,'(A,I4)') 'subsname is',ngas
        stop
       end if
       
       do is=1,ngas
        spname(is)=gasname(is)
       end do


       if (swaero) then

c      Definition of the aerosol species name
c      --------------------------------------


          call aeroname(naspec,nsect,aname)
          
          do is=1,naspec*nsect
             spname(is+ngas)=aname(is)
          end do

c     Set the total number of chemical species (gas phase + aerosols)
c     ---------------------------------------------------------------
          ns=ngas+(nsect*naspec)
       else
          ns = ngas

       endif



       if (ns.gt.nsm) then
        write (lmes,'(A)') 'The maximum number of species, nsm,'
        write (lmes,'(A)') 'is too small, it should be at least:'
        write (lmes,'(I5)') ns
        stop
       end if


c     Read the initial concentrations for gas and aerosols species
c     ------------------------------------------------------------

       call reicchem(lpar,lmes,nx,ny,nz,ns,spname,cc)


c     Set the aerosol bins cutpoints
c     ------------------------------

       ratio=(dpmax/dpmin)**(1./float(nsect))
       do isect=1,nsect+1
        dpb(isect)=dpmin*ratio**(isect-1)
       end do
       dpb(nsect+2)=20.

       i=1
       do while (dpb(i).lt.1)
        i = i+1
       end do
       siltindex = i-1


       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72

      subroutine reicchem (lpar,lmes,nx,ny,nz,ns,spname,cc)

c ---------------------------------------------------------------------
c     Read the initial concentrations of the gas and aerosol species
c ---------------------------------------------------------------------
c
c Input:  - lpar     : logical unit of the parameter file
c	  - lmes     : logical unit of the message file
c	  - nx,ny,nz : number of grid points in the x-,y-,z-direction
c	  - ns	     : number of species (gas phase + aerosols)
c	  - spname   : name of the species (gas phase + aerosols)
c
c Output: - cc       : mixing ratio of the species [ppm]
c
c ---------------------------------------------------------------------

      implicit none
      
      include 'dim.h'
      include 'nsect.inc'       ! aerosol calculation
      include 'param.inc'       ! aerosol calculation
      
      integer lpar,lmes,nx,ny,nz,ns
      integer is,nsub,itest,isic,ix,iy,iz,nsic,notdef/0/,i
      real cc(nsm,0:nzm+1,0:nym+1,0:nxm+1),spic(nsm)
      character*5 spname(nsm),ndefsp(nsm)
      character*12 nameic(nsm)
      character*100 name,sub(nsm),line
      

c Read the command file
c ---------------------

 10   read(lpar,'(A100)',END=20) line
      
      if (index(line,'Initial conditions for the chemical').ne.0) 
     &     then
         is=0
 30      read(lpar,'(A)') name
         is=is+1 
         call ckisub(name,sub,nsub)
         if (nsub.ne.0) then
            nameic(is)=sub(1)
            name=sub(2)
            read(name,*) spic(is)
            goto 30
         endif      
         nsic=is-1
         if (nsic.gt.ns) then
            print*,'Warning: too many species in the initial'//
     &           ' conditions list.'
            print*,' > I will only use the ones maching with the'//
     &           ' chemical mechanism.'
         endif
         do isic=1,nsic
            itest=0
            do is=1,ns
               if (nameic(isic).eq.spname(is)) then
                  itest=1
                  do ix=0,nx+1
                     do iy=0,ny+1
                        do iz=0,nz+1
                           cc(is,iz,iy,ix)=spic(isic)
                        enddo
                     enddo
                  enddo
               endif
            enddo
            if (itest.eq.0) then
               notdef = notdef+1
               ndefsp(notdef)=nameic(isic)
            endif
         enddo

      endif

      goto 10

 20   continue
      
      if (notdef.ne.0) then
         print*,'Warning: the following species are not defined in '//
     &        'the chemical mechanism:'
         write(6,'(10a7)') (ndefsp(i),i=1,notdef)
      endif
      rewind(lpar)
      
      return
      end
       
c ===6=8===============================================================72
c ===6=8===============================================================72
