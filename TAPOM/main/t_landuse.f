c ===6=8===============================================================72
c ===6=8===============================================================72

       subroutine relanduse (lmes,topofile,nx,ny,landuse)

c ---------------------------------------------------------------------
c          Read the topography file for the landuse definition
c ---------------------------------------------------------------------
c
c Input:  - lmes     : logical unit of the message file
c         - topofile : name of the emission files
c         - nx,ny    : number of grid cells in the x-, y-directions
c
c Output: - landuse  : =1: cell=land, =0: cell=sea/lake
c
c ---------------------------------------------------------------------

       implicit none

       include 'dim.h'
       include 'netcdf.inc'

       integer lmes,nx,ny,landuse,ix,iy

       character*100 topofile
       character*15 where/'relanduse'/
c ---------------------------------------------------------------------

       integer nfid,varid,start,count,tmp

c ---------------------------------------------------------------------

       dimension start(2),count(2)
       dimension landuse(nym,nxm)
       dimension tmp(nxm*nym)

c ---------------------------------------------------------------------
       

       do ix=1,nx
       do iy=1,ny
        landuse(iy,ix) = 0.
       enddo
       enddo

       call ivect2(1,1,start)
       call ivect2(nx,ny,count)

       call cdf(nf_open(topofile,NF_NOWRITE,nfid),where)
       call cdf(nf_inq_varid(nfid,'topo',varid),where)
       call cdf(nf_get_vara_int(nfid,varid,start,count,tmp),where)

       
c     Altitude of the Lake of Geneva is 372m
c     Cells over the lake -> 0
c     Land-cells -> 1

       do ix=1,nx
       do iy=1,ny
        landuse(iy,ix)=tmp(((iy-1)*nx)+ix)-372
        if (landuse(iy,ix).ne.0) then
         landuse(iy,ix)=1
        end if
       enddo
       enddo
       
       
       call cdf(nf_close(nfid),where)


       return
       end

c ===6=8===============================================================72
c ===6=8===============================================================72
