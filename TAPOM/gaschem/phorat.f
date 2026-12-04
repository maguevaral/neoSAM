      double precision function phorat(kphot,swrad,sun,ij)

      implicit none

      include 'dim.h' !for njm

c -- input:
      double precision kphot(njm),sun
      logical swrad
c -- local:
      integer ij,corresp(23)

      if(swrad) then

c Photolysis reactions (SUN = COSINE OF THE SOLAR ZENITH ANGLE)
c NO2 -> O3P + NO
         corresp( 1) = 1
c O3 -> O1D + O2
         corresp( 2) = 2
c O3 -> O3P + O2
         corresp( 3) = 3
c HONO -> HO + NO
         corresp( 4) = 4
c HNO3 -> HO + NO2
         corresp( 5) = 5
c HNO4 -> 0.65 HO2 + 0.65 NO2 + 0.35 HO + 0.35 NO3
         corresp( 6) = 6
c NO3 -> NO + O2
         corresp( 7) = 7
c NO3 -> NO2 + O3P
         corresp( 8) = 8
c H2O2 -> HO + HO
         corresp( 9) = 9
c HCHO -> H2 + CO
         corresp(10) = 10
c HCHO -> 2 HO2 + CO
         corresp(11) = 11
c RCHO -> products
         corresp(12) = 12
c ROOH -> products
         corresp(13) = 13
c OP2 -> ALD + HO2 + HO
         corresp(14) = 14
c PAA -> MO2 + HO
         corresp(15) = 15
c RC(O)R -> products
         corresp(16) = 16
c GYL -> 0.13 HCHO + 1.87 CO + 0.87 H2
         corresp(17) = 17
c GLY -> 0.45 HCHO + 1.55 CO + 0.80 HO2 + 0.15 H2
         corresp(18) = 18
c RC(O)CHO -> products
         corresp(19) = 19
c RC(O)-C=C-C(O)R -> products
         corresp(20) = 20
c org. nitrate -> products
         corresp(21) = 21
c methacrolein -> products
         corresp(22) = 22
c HKET -> HCHO + HO2 + ACO3
         corresp(23) = 23

         if(ij.ge.1) then
            phorat = kphot(corresp(ij))
         elseif(ij.eq.-17) then
c GLY -> 2 CO + 2 HO2
            phorat = 0.4*kphot(18)
         elseif(ij.eq.-18) then
c GLY -> CO + HCHO
            phorat = 0.13*kphot(17)+0.45*kphot(18)
c GLY -> 2 CO + H2
         elseif(ij.eq.-24) then
            phorat = 0.87*kphot(17)+0.15*kphot(18)
         endif

      else

         if(ij.eq. 1) phorat = 4.62d-2*exp(-1.6 /SUN**0.45)
         if(ij.eq. 2) phorat = 2.07d-2*exp(-6.4 /SUN**0.40)
         if(ij.eq. 3) phorat = 4.43d-3*exp(-2.2 /SUN**0.25)
         if(ij.eq. 4) phorat = 1.05d-2*exp(-1.65/SUN**0.45)
         if(ij.eq. 5) phorat = 6.67d-4*exp(-6.8 /SUN**0.25)
         if(ij.eq. 6) phorat = 3.67d-3*exp(-6.6 /SUN**0.25)
         if(ij.eq. 7) phorat = 7.83d-2*exp(-1.08/SUN**0.40)
         if(ij.eq. 8) phorat = 6.67d-1*exp(-1.15/SUN**0.40)
         if(ij.eq. 9) phorat = 4.13d-4*exp(-3.9 /SUN**0.30)
         if(ij.eq.10) phorat = 5.13d-4*exp(-2.4 /SUN**0.40)
         if(ij.eq.11) phorat = 1.17d-3*exp(-3.6 /SUN**0.35)
         if(ij.eq.12) phorat = 1.80d-3*exp(-5.7 /SUN**0.30)
         if(ij.eq.13) phorat = 2.80d-4*exp(-3.9 /SUN**0.30)
         if(ij.eq.14) phorat = 2.80d-4*exp(-3.9 /SUN**0.30)
         if(ij.eq.15) phorat = 1.08d-4*exp(-3.9 /SUN**0.30)
         if(ij.eq.16) phorat = 2.35d-4*exp(-5.4 /SUN**0.30)
         if(ij.eq.17) phorat = 2.00d-4*exp(-1.09/SUN**0.50)
         if(ij.eq.18) phorat = 6.77d-4*exp(-3.2 /SUN**0.35)
         if(ij.eq.19) phorat = 9.78d-4*exp(-2.1 /SUN**0.40)
         if(ij.eq.20) phorat = 5.50d-3*exp(-2.3 /SUN**0.40)
         if(ij.eq.21) phorat = 1.63d-3*exp(-6.2 /SUN**0.25)
         if(ij.eq.22) phorat = 9.67d-5*exp(-4.0 /SUN**0.25)
         if(ij.eq.23) phorat = 2.35d-4*exp(-5.4 /SUN**0.30)
      endif

      return
      end

