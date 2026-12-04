c...........................................................................
C---------------------------------------------------------------------------
C       ***The following routines come from the CIT airshed model***
C---------------------------------------------------------------------------
c

      subroutine LanduseVG(Ustar, Rmol, Rad, Z0, Nspec,Nlands,
     &                   Frac, DZ1, SrfRes, Slist, VgS, Vg, swaero)
C
C     This subroutine calculates the species specific deposition velocity
C     as a function of the local meteorology and land use.  The deposition
C     Velocity is also landuse specific.
C
C     Reference: Shieh, C.M., Wesely, M.L. and Walcek, C.J. (1986)
C                A Dry Deposition Module for Regional Acid Deposition
C                EPA report under agreement DW89930060-01
C
C     Revised version by Darrell Winner (January 1991)
C        Environmental Engineering Science 138-78
C           California Institute of Technology
C              Pasadena, CA  91125
C
C     Inputs:
C        Ustar  : The grid average friction velocity (m/s)
c        Rmol   : Reciprocal of the Monin-Obukhov length (1/m)
C        Rad    : Radiation flux (Watts per m**2)
C        Nspec  : Number of species
C        Nlands : Number of land use categories
C        Frac   : Fractional area assigned to each landuse
C        Z0     : Surface roughness height for the grid square (m)
C        SrfRes : Array of landuse/atmospheric/species resistances (s/cm)
C        Slist  : Array of chemical species codes
C
C     Outputs:
C        Vgs    : Array of species and landuse specific deposition
C                 velocities (m/s)
C        Vg     : Cell-average deposition velocity by species (m/s)
C
C     Variables used:
C        SCPR23  : (Schmidt #/Prandtl #)**(2/3) Diffusion correction factor
C        Zr      : Reference Height (m)
C        Iatmo   : Parameter specifying the stabilty class (Function of Rad)
C        Z0      : Surface roughness height (m)
C        Vk      : Von Karman's constant
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      IMPLICIT integer (i-n)
      INCLUDE 'dim.h'
      include 'nsect.inc' ! for nsect, # of aerosols size bins.
      integer isect !size bin counter

      Dimension VgS(nsmax, nlumax), Vg(nsmax)                
      Dimension Fgrass(8), SrfRes(nlumax, 5, nsmax), Frac(Nlands)
      character*5 Slist(nsmax), stemp  
      logical swaero ! true if calculating aerosols.
C
C  Put in the fraction of the urban landuses not covered by building
C  or pavement
C
      Data Fgrass / 0.25, 0.44, 0.34, 0.47, 0.55, 0.40, 0.43, 0.43 /
      Nurban = 8
      Igrass = 9
      stemp = 'HNO3'
      Ihno3  = Locate(stemp, Slist, Nspec)
      if (swaero) then
         stemp = 'aNIT1'
         Iaersl = Locate(stemp, Slist, Nspec)
      endif
C
C  Set the reference height (10.0 m)
C
      Zr = 10.0
C
C  Calculate the diffusion correction factor
C  SCPR23 is calculated as (SC/PR)**0.667 using SC = 1.15 and PR = 1.0
C
      SCPR23 = 1.10
      Vk = 0.4
C
C  Set the atmospheric condition switch based on the radiation flux
C  Atmospheric class 5 now corresponds to a wetted surface, and is
C  not currently used.
C
      IF (RAD .GE. 400.0) THEN
        IATMO = 1
      ELSEIF (RAD .GE. 200.0) THEN
        IATMO = 2
      ELSEIF (RAD .GE. 1.0) THEN
        IATMO = 3
      ELSE
        IATMO = 4
      ENDIF
C
C   CALCULATE THE DEPOSITION VELOCITY without any surface
C   resistance term, i.e. 1 / (ra + rb)
C
      Vgspec = DEPVEL(RMOL, ZR, Z0, Ustar)
C
C   Calculate the deposition velocity for each species and
C   land use by looping through all the possibile combinations
C   of the two
C
      Do 200 Iland = 1, Nlands
         Do 50 jspec = 1, Nspec
           VgS(jspec, iland) = 0.0
 50      Continue
         IF (Iland .eq. Igrass .or. Frac(iland) .gt. 0.0) THEN
C
C   Loop through the various species
C
           Do 100 Jspec = 1, Nspec
C
C   Add in the surace resistance term, rc (SrfRes)
C   The factor of 100 converts rc from sec/cm to sec/m
C
             Vgs(jspec, iland) = 
     &          1.0/(1.0/vgspec + SrfRes(iland, iatmo, jspec)*100.0)
C
  100      Continue
C
C   The Wesely et al scheme for nitrate particle deposition has been   
C   replaced by a ratio to the nitric acid deposition velocity per 
C   experiments of Pierson et al (1988) at Claremont.
C
C   Set the nitrate particle deposition velocity to 18.2% 
C   of that of nitric acid.
C
           if (swaero) then
              do isect=0,nsect-1
                 Vgs(Iaersl+isect, Iland) = 0.182 * Vgs(Ihno3, Iland)
              enddo
           endif
         ENDIF
C
C   End of loop for a single landuse type
C
  200 Continue
C
C   Account for the fraction of the urban area not covered by building
C   or pavement
C
      Do 300 Ispec = 1, Nspec
         Do 300 Iland2 = 1, Nurban
            VgS(Ispec,Iland2) = Fgrass(Iland2) * Vgs(ispec,Igrass) +
     1         (1.0 - Fgrass(Iland2)) * VgS(ispec,Iland2)
C
  300 Continue
C
C     Calculate the cell average deposition velocity by species
C     using landuse fractions as the weighting factors
C
      Call VgAve(VgS, Frac, Nlands, Nspec, Vg)
C
C     Now correct for the vertical size of the ground-level computational
C     cell. This is to insure that the surface removal flux is independent 
C     of vertical cell size.   Vgs has units of m/sec
C
      Do 400 Ispec = 1, Nspec
        Vg(Ispec) = CELLVG(Vg(Ispec), USTAR, DZ1, ZR, RMOL)
  400 Continue
C
C     End of the Subroutine
C
      Return
      End


c-------------------------------------------------------------------------

      FUNCTION CELLVG(VgTemp, USTAR, DZ, ZR, RMOL)
C
C     THIS PROGRAM HAS BEEN DESIGNED TO CALCULATE THE CELL AVERAGE
C     DEPOSITION VELOCITY GIVEN THE VALUE OF VG AT SOME REFERENCE
C     HEIGHT ZR WHICH IS MUCH SMALLER THAN THE CELL HEIGHT DZ.
C
C       PROGRAM WRITTEN BY GREGORY J.MCRAE (NOVEMBER 1977)
C         Modified by Darrell A. Winner    (February 1991)
C
C.....PROGRAM VARIABLES...
C
C     VgTemp   - DEPOSITION VELOCITY AT THE REFERENCE HEIGHT
C     USTAR    - FRICTION VELOCITY
C     RMOL     - RECIPROCAL OF THE MONIN-OBUKHOV LENGTH
C     ZR       - REFERENCE HEIGHT
C     DZ       - CELL HEIGHT
C     CELLVG   - CELL AVERAGE DEPOSITION VELOCITY
C     VK       - VON KARMAN CONSTANT
C
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
C
C     Set the von Karman constant
C
      Vk = 0.4
C
C     DETERMINE THE STABILITY BASED ON THE CONDITIONS
C             1/L < 0 UNSTABLE
C             1/L = 0 NEUTRAL
C             1/L > 0 STABLE
C
      IF (RMOL .LT. 0) THEN
        PDZ = SQRT( 1.0 - 9.0*DZ*Rmol )
        PZR = SQRT( 1.0 - 9.0*ZR*Rmol )
        FAC = ((PDZ-1.0) / (PZR-1.0)) * ((PZR+1.0) / (PDZ+1.0))
        A   = 0.74*DZ*DLOG( FAC ) + (0.164 / Rmol)*(PDZ - PZR)
      ELSEIF (RMOL .EQ. 0) THEN
        A = 0.74*( DZ*DLOG(DZ/ZR) - DZ+ ZR )
      ELSE
        A = 0.74*( DZ*DLOG(DZ/ZR) - DZ + ZR) + (2.35*Rmol)*(DZ-ZR)**2
      ENDIF
C
C     CALCULATE THE DEPOSITION VELOCITIY
C
      CELLVG  =            VgTemp /
     &          ( 1.0 + VgTemp*A /(Vk*USTAR*(DZ-ZR)) )
C
      RETURN
      END


c-------------------------------------------------------------------------

      FUNCTION DEPVEL(RMOL, ZR, Z0, UStar)
C
C     THIS FUNCTION HAS BEEN DESIGNED TO EVALUATE AN UPPER LIMIT
C     FOR THE POLLUTANT DEPOSITION VELOCITY AS A FUNCTION OF THE
C     SURFACE ROUGHNESS AND METEOROLOGICAL CONDITIONS.
C
C     PROGRAM WRITTEN BY GREGORY J.MCRAE (NOVEMBER 1977)
C         Modified by Darrell A. Winner  (Feb. 1991)
C
C.....PROGRAM VARIABLES...
C
C     RMOL     - RECIPROCAL OF THE MONIN-OBUKHOV LENGTH
C     ZR       - REFERENCE HEIGHT
C     Z0       - SURFACE ROUGHNESS HEIGHT
C     SCPR23   - (Schmidt #/Prandtl #)**(2/3) Diffusion correction fact
C     DEPVEL   - POLLUTANT DEPOSITION VELOCITY
C     Vk       - VON KARMAN CONSTANT
C     USTAR    - FRICTION VELOCITY U*
C     POLINT   - POLLUTANT INTEGRAL
C
C.....REFERENCES...
C
C     MCRAE, G.J. ET AL. (1983) MATHEMATICAL MODELING OF PHOTOCHEMICAL
C       AIR POLLUTION, ENVIRONMENTAL QUALITY LABORATORY REPORT 18,
C       CALIFORNIA INSTITUTE OF TECHNOLOGY, PASADENA, CALIFORNIA.
C
C.....RESTRICTIONS...
C
C     1. THE MODEL EDDY DIFFUSIVITIES ARE BASED ON MONIN-OBUKHOV
C        SIMILARITY THEORY AND SO ARE ONLY APPLICABLE IN THE
C        SURFACE LAYER, A HEIGHT OF O(30M).
C
C     2. ALL INPUT UNITS MUST BE CONSISTENT
C
C     3. THE PHI FUNCTIONS USED TO CALCULATE THE FRICTION
C        VELOCITY U* AND THE POLLUTANT INTEGRALS ARE BASED
C        ON THE WORK OF BUSINGER ET AL.(1971).
C
C     4. THE MOMENTUM AND POLLUTANT DIFFUSIVITIES ARE NOT
C        THE SAME FOR THE CASES L<0 AND L>0.
C
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
C
C     Set the von Karman constant
C
      Vk = 0.4
C
C     Calculate the diffusion correction factor
C     SCPR23 is calculated as (Sc/Pr)**(2/3) using Sc= 1.15 and Pr= 1.0
C
      SCPR23 = 1.10
C
C     DETERMINE THE STABILITY BASED ON THE CONDITIONS
C             1/L < 0 UNSTABLE
C             1/L = 0 NEUTRAL
C             1/L > 0 STABLE
C
      IF (RMOL .LT. 0) THEN
        AR = ( (1.0 - 9.0*ZR*RMOL)**(0.25) + 0.001 )**2
        AO = ( (1.0 - 9.0*Z0*RMOL)**(0.25) + 0.001 )**2
        POLINT = 0.74*(  DLOG((AR-1.0) / (AR+1.0))
     &                 -DLOG((AO-1.0) / (AO+1.0)) )
      ELSEIF (RMOL .EQ. 0) THEN
        POLINT = 0.74*DLOG(ZR/Z0)
      ELSE
        POLINT = 0.74*DLOG(ZR/Z0) + 4.7*RMOL*(ZR-Z0)
      ENDIF
C
C     CALCULATE THE Maximum DEPOSITION VELOCITY
C
      DEPVEL = USTAR * Vk / ( 2.0*ScPr23 + POLINT )
C
      RETURN
      END


c-------------------------------------------------------------------------

      subroutine VgAve(VgS, Frac, Nlands, Nspec, Vg)
C
C     This subroutine takes the landuse specific deposition velocities
C     to derive the grid-average deposition velocity
C
C     Inputs:
C          VgS   : array of landuse and species specific deposition
C                  velocities
C          Frac  : Fraction of land in grid of each landuse
C          Nlands: Number of landuse categories
C          Nspec : Number of species
C
C     Outputs:
C          Vg    : array of species specific, grid average deposition
C                  velocities
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      IMPLICIT integer (i-n)
      INCLUDE 'dim.h'
      Dimension VgS(nsmax, nlumax), Frac(Nlands), Vg(Nspec)
C
C     Zero the average deposition velocities
C
      Do 10 ispec = 1, Nspec
        Vg(ispec) = 0.0
   10 Continue
C
C     Sum up the deposition velocities times the land use fraction
C
      Do 30 iland = 1, Nlands
        If (Frac(iland) .gt. 0.0) then
          Do 20 ispec = 1, Nspec
            Vg(ispec) = VgS(ispec, iland)*Frac(iland) + Vg(ispec)
   20     Continue
        Endif
   30 Continue
C
C     End of routine
C
      Return
      End

C

c-------------------------------------------------------------------------

      subroutine Resist(Iresis, Nlands, Nspec, Slist, Iprint, SrfRes)
C
C     This subroutine reads the surface resistances from a data file
C
C     Subroutine written by Robert Harley (January 1991)
C        Environmental Engineering Science 138-78
C           California Institute of Technology
C              Pasadena, CA  91125
C
C     Inputs:
C            Iresis  : Unit number for datafile
C            Nlands  : Number of land use categories
C            Nspec   : Number of species
C            Slist   : Array of chemical species names
C            Iprint  : Unit number for message output
C
C     Outputs:
C            SrfRes  : array of species specific resistances for
C                      all landuses and atmospheric classes
C
      IMPLICIT real (A-H,O-Z)
      IMPLICIT integer (i-n)
      INCLUDE 'dim.h'
      Dimension SrfRes(nlumax, 5, nsmax)
      Dimension resSO2(nlumax, 5), resO3(nlumax, 5)
      Character*5 Slist(Nspec), stemp, sname, basespec
      Character*1 char
      character*100 resistfile/'INPUT/srfres.dat'/
C
C     Assign all entries of SrfRes to the resELSE (s/cm) value
C
      resELSE = 50.0
      Do 5 iland=1, Nlands
        Do 5 iatmo=1, 5
          Do 5 ispec=1, Nspec
            SrfRes(iland, iatmo, ispec) = resELSE
  5   Continue
C
C     Output a title for the surface resistance documentation
C
      Write (Iprint, 7)
  7   Format (//' Surface Resistance Data for Dry Deposition:'
     &         /' =========================================='/)

      open(Iresis,
     &     file=resistfile,
     &     status='old')
C
C     Read the header from the surface resistance data file
C
  10  Read(Iresis, '(A1)') char
      If (char .ne. '*') goto 10
C
C     Read the SO2 surface resistances
C
      Do 20 Iland=1, Nlands
        Read (Iresis, '(33X, 5F5.2)') (resSO2(Iland, j), j=1, 5)
  20  Continue

      stemp = 'SO2 '
      ISO2 = Locate(stemp, Slist, Nspec)        
      If (ISO2 .gt. 0) then
        Do 25 iland = 1, Nlands
          Do 25 iatmo = 1, 5
            SrfRes(iland, iatmo, ISO2) = resSO2(iland, iatmo)
  25    Continue
      Endif

  30  Read(Iresis, '(A1)') char
      If (char .ne. '*') goto 30
C
C     Read the O3 surface resistances
C
      Do 40 Iland=1, Nlands
        Read (Iresis, '(33X, 5F5.2)') (resO3(Iland, j), j=1, 5)
  40  Continue

      stemp = 'O3  '
      IO3 = Locate(stemp, Slist, Nspec)        
      If (IO3 .gt. 0) then
        Do 45 iland = 1, Nlands
          Do 45 iatmo = 1, 5
            SrfRes(iland, iatmo, IO3) = resO3(iland, iatmo)
  45    Continue
      Endif
C
  50  Read(Iresis, '(A1)') char
      If (char .ne. '*') goto 50
C
C     Read relative (or absolute) surface resistance values for other
C     chemical species
C
  60  Read(Iresis, '(A4, 4X, F5.1, 1X, A4)') sname, value, basespec
      If (sname .ne. '*   ') then
        ispec = Locate(sname, slist, nspec)        
        if (ispec .gt. 0) then
          if (basespec .eq. 'SO2 ') then
            write (iprint, 61) sname, value, basespec
            Do 651 iland = 1, Nlands
              Do 651 iatmo = 1, 5
                SrfRes(iland, iatmo, ispec) = 
     &                             value * resSO2(iland, iatmo)
 651        Continue
          elseif (basespec .eq. 'O3  ') then
            write (iprint, 61) sname, value, basespec
            Do 652 iland = 1, Nlands
              Do 652 iatmo = 1, 5
                SrfRes(iland, iatmo, ispec) = 
     &                             value * resO3(iland, iatmo)
 652        Continue
          else 
            write (iprint, 62) sname, value          
            Do 653 iland = 1, Nlands
              Do 653 iatmo = 1, 5
                SrfRes(iland, iatmo, ispec) = value     
 653        Continue
          endif
        else
          write (iprint, 63) sname, resistfile(1:lnblnk(resistfile))
        endif
        goto 60
      Endif

 61   Format(' Resistance of ', A4, ' is ', F5.2, ' times ', A3,
     &                                                 ' resistance')
 62   Format(' Resistance of ', A4, ' is ', F5.2, ' s/cm')
 63   Format(' Specie ', A4, 'in ', a,
     &                              ' is not a valid specie name')

  70  Read(Iresis, '(A1)') char
      If (char .ne. '*') goto 70
C
C     Read absolute surface resistance values over water.
C     Land use indices 19-23 are the water surface covers
C
  80  Read(Iresis, '(A4, 4X, F5.1)', end=90) sname, value
      If (sname .ne. '*   ') then
        ispec = Locate(sname, slist, nspec)        
        if (ispec .gt. 0) then
          Do 85 iland = 19, 23
            Do 85 iatmo = 1, 5
              SrfRes(iland, iatmo, ispec) = value
  85      Continue
        Endif
        goto 80
      Endif

      close (iresis)

  90  Return
      End
C
C
C -----------------------------------------------------------------------
      subroutine Findxy(Icolm, ily, ileft, iright, nrows, ix1, iy1)
C -----------------------------------------------------------------------
C
C     This subroutine translates the pointer location (Icolm) into
C     the appropriate x and y locations of the global grid.  In this
C     way it is the inverse of function Iposn of the old airshed model.
C
C     Inputs:
C           Icolm   - Location of the pointer in the string array format
C           Ily     - The Global Y coordinate of the bottom row of the
C                     modeling region
C           Ileft   - The array of the left hand column indices
C           Iright  - The array of indices of the right hand column indices
C           Nrows   - Number of rows in the modelilng region
C
C      Outputs:
C           Ix1      - The global X coordinate
C           Iy1      - The global Y coordinate
C
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
C
C     Dimension the arrays
C
      dimension Ileft(nrows), Iright(nrows)
C
C     Initialize the variables for the calculation to the
C     lower left hand of the modeling region.  That is
C     find the X and Y locations of the bottom left corner.
C
      Ix1  = Ileft(1)
      Iy1  = Ily
C
C     Set the reduced Y coordinate starting at the bottom of
C     the modeling region (i.e. the bottom of the modeling region, not
C     the global map is Y = 1)
C
      Iys = 1
C
C     Subtract one from the pointer position for looping
C
      Icolmm1 = Icolm - 1
C
C     Loop through the map locations until the proper x and y location
C     is reached  (Start at the lower left corner, and go horizontally
C     until either the correct location is reached or you get to the
C     end of that row, in which case you start at the beginning of the next
C     row.)
C
      Do 100 Istep = 1, icolmm1
C
C        Save the old Y position
C
         Iycount = Iys
C
C        Add 1 to the old x position and test if its past the end of the
C        current row
C
         Ix1 = Ix1 + 1
C
C        Test...
C           If it is past the end of the current row,
C
C               1.   bump up to the next row (increase the y location by 1,
C
         If(Ix1 .gt. Iright(iycount))Iys = Iys + 1
C
C          and
C               2.   Move the x position to the beginning of the next row
C
         If(Ix1 .gt. Iright(iycount))Ix1 = Ileft(iys)
C
C        Step to the next location
C
  100 continue
      Iy1 = Iys + Ily  - 1
C
C     Return with the new Ix1 and Iy1
C
      return
      end
C
C
C -----------------------------------------------------------------------
      subroutine refracland(Ilndus, Iprin, Nx, Ny, Nlands, Fracgrid)
C -----------------------------------------------------------------------
C
C    This subroutine reads the fractional landuse
C
C    Inputs:
C          Ilndus   - The input unit for reading the fraction of
C                     each landuse in each grid.
C          Nx       - Number of columns
C          NY       - Number of rows
C
C    Outputs:
C          Fracgrid - Array (NX,NY,Nlands) of the fraction of each
C                     grid with a particular landuse.
C          Nlands   - Number of landuse categories
C
      IMPLICIT real (A-H,O-Z)
      IMPLICIT integer (i-n)
      INCLUDE 'dim.h'
      Dimension Fracgrid(ngmx, ngmy, nlumax)
      Character*80 hdtext
      
      open(Ilndus,file='INPUT/landuse_la.dat',status='old')
C
C    Read the number of land use categories off of the first record
C
    5 Read(Ilndus, '(A80)') hdtext
      If (hdtext(1:1) .ne. '*') then
c        Write (Iprin, '(1X, A80)') hdtext
        Goto 5
      Endif

      read(Ilndus, '(I3)') i
      if (i .ne. 12) write (Iprin, 6)
    6 format (' Landuse field does not show correct type.')

      read(Ilndus, '(2I5)') nxsqr, nysqr
      if (nxsqr .ne. nx .or. nysqr .ne. ny) write (Iprin, 7)
    7 format (' Number of grid squares does not match landuse field.')

      Read(Ilndus,'(1X,I2)') Nlanduse
      If (Nlanduse .gt. nlumax) then
        Write(Iprin, 15) Nlanduse, nlumax
   15   Format(' *** Number of land use categories exceeds maximum ***'
     &        /' Input value = ', I3, '   Maximum allowed = ', I3)
        Stop 15
      Endif
      Nlands = Nlanduse
C
C     Read the fractional land use for each category
C      
      Do 50 Iland = 1, Nlands
         Read(Ilndus, '(16F5.1)', end=100, err=100)
     1     ((Fracgrid(Ix1, Iy1, Iland), ix1 = 1, Nx), iy1=1, Ny)
C
C        Divide by 100 to get fractions from percents
C
         DO 30 Ix1=1, Nx
           DO 30 Iy1=1, Ny
             Fracgrid(Ix1,Iy1,Iland)=Fracgrid(Ix1,Iy1,Iland)/100.0
   30    CONTINUE

   50 Continue

      close (ilndus)

      Return
  100 Write(Iprin, 110) Iland, Iy1, Ix1, Nlands, Ny, Nx
  110 format(' Error in reading landuse file ',8I8)
      End




c-------------------------------------------------------------------------

      SUBROUTINE HRLYDEP(Nspec, Nsteps, Lenavg, Icolm, CNT, Vg, Deptot)
C
C     THIS SUBROUTINE CALCULATES THE HOURLY-AVERAGED
C     DEPOSITION FLUX FOR ALL SPECIES IN A SINGLE CELL.   
C
C     Inputs:
C        Nspec    - number of chemical species
C        Nsteps   - number of timesteps per hour
C        Lenavg   - number of surface-level cells * number of species
C        Icolm    - pointer to current cell 
C        CNT      - vector of instantaneous species concentrations (ppm)
C                   (have a complete vertical stack of values, but only 
C                    use ground level values)
C        Vg       - species deposition velocities (m/s)
C
C     Output:
C        Deptot   - array of hourly net deposition flux for each species
C                   (ppm*meter/hour)
C
C     Local Variables: 
C        CDEP     - current deposition rate (ppm*meter/hour)
C
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      IMPLICIT integer (i-n)
      INCLUDE 'dim.h'
      DIMENSION Deptot(LAVG), CNT(NSPEC), Vg(NSPEC)
C
C     LOOP THROUGH EACH SPECIES AND CALCULATE THE DEPOSITION FLUX FOR EACH AS:
C     CURRENT DEPOSITION RATE = CONC * DEPVEL * 3600
C               PPM*MET/HR      PPM    MET/SEC  SECONDS/HOUR
C
C     AVERAGE DEP = SUM ((CURRENT DEPOSITION RATES)/(NSTEPS HOUR))
C
      DO 10 ISPEC = 1, NSPEC
        ICOUNT = (ICOLM-1)*NSPEC + ISPEC
        CDEP = CNT(ISPEC) * Vg(ISPEC) * 3600 
        Deptot(Icount) = Deptot(Icount) + CDEP/Nsteps
  10  CONTINUE
      RETURN
      END

      FUNCTION LOCATE(SNAME, SLIST, NSPEC)        
C
C     USED TO SEARCH IN AN ARRAY OF NAMES (SLIST) FOR A SPECIFIC
C     NAME, SNAME.  IF THE NAME IS NOT FOUND, AN ERROR MESSAGE
C     IS OUTPUT TO UNIT IPRINT, AND ZERO IS RETURNED.
C
C     IF SNAME IS 'END', A VALUE OF ZERO WILL ALSO BE RETURNED.
C
C     PROGRAM WRITTEN BY:- ROBERT A. HARLEY (AUGUST 1990)  
C        ENVIRONMENTAL ENGINEERING SCIENCE 138-78
C           CALIFORNIA INSTITUTE OF TECHNOLOGY
C              PASADENA, CALIFORNIA, 91125
C
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
C
      character*5 SLIST(NSPEC), sname
C
      IF (SNAME .EQ. 'END ') THEN
        LOCATE = 0
        RETURN
      ENDIF

      DO 10 I=1, NSPEC
        IF (SNAME .EQ. SLIST(I)) THEN
          LOCATE = I
          RETURN
        ENDIF
 10   CONTINUE
C
C     COULD NOT FIND SNAME, SET LOCATE TO ZERO AND RETURN
C
      LOCATE = 0
      RETURN
      END

