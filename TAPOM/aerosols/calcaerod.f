      subroutine calcaerod(nz,dz,siltindex,naspec,nsectmax,aeroz,aerod)

c----------------------------------------------------------------------------
C -- Calcultate optical thickness (od) of aerosol in each defined level for a
c -- reference wavelength of 550 nm:
c --     od = B*m
c --   with:
c --     B: specific extinction cross section [m^2*g-1]
c --     m: mass load (column mass per surface area) [g*m^2]
c
c -- Values of B are from Tegen et al., 1997.
c --     Soil dust (1-10 um - silts): Bsds  = 0.3
c --     Soil dust (<1 um - clay):    Bsdc  = 1.5
c --     Sulfate:                     Bsul  = 6.0
c --     Sea Salts (Na+ + Cl-):       Bnacl = 0.3
c --     Carboneous aerosol:          Bcar  = 8.0
c-----------------------------------------------------------------------------

      implicit none
      include 'params'

c -- input:
      integer nz,siltindex
      integer naspec,nsectmax 
      real dz(nz+1)
      real aeroz(naspec,nsectmax,nz) 

c -- output:
      real aerod(nz)

c -- local:
      real mlsds,mlsdc,mlsul,mlnacl,mlcar
      real Bsds,Bsdc,Bsul,Bnacl,Bcar
      integer iz,iaspec,isect
      
      parameter (Bsds=0.3, Bsdc=1.5, Bsul=6.0, Bnacl=0.3, Bcar=8.0)

c -- Initialisation:
      do iz=1,nz
         aerod(iz) = 0
      enddo

      do iz=1,nz
         mlsds = 0.
         mlsdc = 0.
         mlsul = 0.
         mlcar = 0.
         
         do isect=1,nsectmax

            if (isect.le.siltindex) then            
               mlsds = mlsds + aeroz(10,isect,iz)*1E-9*dz(iz)
            else
               mlsdc = mlsdc + aeroz(10,isect,iz)*1E-9*dz(iz)
            endif

            mlsul = aeroz(6,isect,iz)*1E-9*dz(iz)

            mlnacl = (aeroz(1,isect,iz)+aeroz(5,isect,iz))*1E-9*dz(iz)
           
            do iaspec=8,9
               mlcar = mlcar + aeroz(iaspec,isect,iz)*1E-9*dz(iz)
            enddo

         enddo
         aerod(iz) = mlsds*Bsds + mlsdc*Bsdc + mlsul*Bsul + 
     &               mlnacl*Bnacl + mlcar*Bcar
      enddo

      return
      end
