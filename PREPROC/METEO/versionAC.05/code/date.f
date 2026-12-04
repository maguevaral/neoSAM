! ===6================================================================72
! ===6================================================================72

      subroutine finddate (lmes,time,date0,hour0,
     &                     year,month,day,hour,min,second)
              
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!    Find the current simulation year, month, day, hour, minute and
!     second from the simulated time and the starting date and hour. 
! ----------------------------------------------------------------------

      implicit none

! Input: 
      integer lmes                             ! message file unit number
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time 
      real time                                ! simulation time in [s] (= 0 the starts)

! Output
      integer year                             ! current simulation year
      integer month                            ! current simulation month
      integer day                              ! current simulation day
      integer hour                             ! current simulation hour
      integer min                              ! current simulation minute
      integer second                           ! current simulation second


! Local
      integer year0                            ! year of the starting time
      integer month0                           ! month of the run starting time
      integer day0                             ! day of the month of the run starting time
      integer nday(12)                         ! number of day in each month of the year
      integer test
      integer tbmonth                          ! time at the beginning of the month [s]
      integer temonth                          ! time at the end of the month [s]
      integer tbday                            ! time at the beginning of the day [s]
      integer tbhour                           ! time at the beginning of the hour [s]
      integer tbmin                            ! time at the beginning of the minutes [s]
      integer iyear
      integer imonth
      integer imstart
      
! ----------------------------------------------------------------------

! Find the starting simulation year, month, day
! ---------------------------------------------

      year0=int(date0/10000)
      month0=int(date0/100)-year0*100
      day0=date0-year0*10000-month0*100


! Find the current simulation year, month, day, hour and minutes
! --------------------------------------------------------------

      test=0            
      iyear=year0
      
      
 10   if (iyear.eq.year0) then      
       imstart=month0      
      else      
       imstart=1      
      end if

       call daymonth (iyear,nday)
      
       do imonth=imstart,12
       
        if (iyear.eq.year0.and.imonth.eq.month0) then	
         tbmonth=-(day0-1)*24*3600-hour0*3600
 	else
         tbmonth=temonth 
	end if

        temonth=tbmonth+nday(imonth)*24*3600
	
        if (temonth.ge.time.and.test.ne.1) then

         test=1

         year=iyear
         month=imonth

         day=int((time-tbmonth)/24/3600)+1
	 tbday=tbmonth+(day-1)*24*3600
	 hour=int((time-tbday)/3600)
	 tbhour=tbday+hour*3600
	 min=int((time-tbhour)/60) 
	 tbmin=tbhour+min*60
	 second=int(time-tbmin)

        end if
	
       end do ! imonth
	
       iyear=iyear+1
	
      if (test.ne.1) go to 10

      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine daymonth (year,nday)
              
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


! ----------------------------------------------------------------------
!      Find the number of days of each monthe of the current year
! ----------------------------------------------------------------------

      implicit none

! Input: 
      integer year                             ! current year

! Output
      integer nday(12)                         ! number of day in each month of the year

! Local
      integer leap
      
! ----------------------------------------------------------------------

      nday(1)=31
      nday(2)=28
      nday(3)=31
      nday(4)=30
      nday(5)=31
      nday(6)=30
      nday(7)=31
      nday(8)=31
      nday(9)=30
      nday(10)=31
      nday(11)=30
      nday(12)=31

      leap=mod((2008-year),4)
      if (leap.eq.0) nday(2)=29
      
      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine finddayhour (lmes,time,date0,hour0,ndayyear,nhourday)
              
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


! ----------------------------------------------------------------------
!        Find the number of days from the beginning of the year and
!         the number of hours from the begenning of the day
! ----------------------------------------------------------------------

      implicit none

! Input
! -----
      integer lmes                             ! message file unit number
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time 
      real time                                ! simulation time in [s] (= 0 the starts)

! Output
! ------
      integer ndayyear                         ! number of day from the beginning of the year
      real nhourday                            ! number of hours from the beginning of the day in UTC      


! Local
! -----
      integer year                             ! current simulation year
      integer month                            ! current simulation month
      integer day                              ! current simulation day
      integer hour                             ! current simulation hour
      integer min                              ! current simulation minute
      integer second                           ! current simulation second
      integer nday(12)                         ! number of day in each month of the year
      integer imonth
            
! ----------------------------------------------------------------------


! Find the current simulation year, month, day, hour and minutes
! --------------------------------------------------------------

      call finddate (lmes,time,date0,hour0,
     &               year,month,day,hour,min,second)

! Find the number of day in each month of the current year
! --------------------------------------------------------

      call daymonth (year,nday)

! Find the number of days from the beginning of the current year
! --------------------------------------------------------------

      ndayyear=0
      do imonth=1,month
       ndayyear=ndayyear+nday(imonth)
      end do
      ndayyear=ndayyear-nday(month)+day


! Find the number of hours from the beginning of the current day
! ----------------------------------------------------------------

      nhourday=(hour*3600.+min*60.+second)/3600.


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine deltadate(lmes,time1,date01,hour01,
     &                     time2,date02,hour02,deltasecond)
              
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


! ----------------------------------------------------------------------
!             Find the number of second between two dates
! ----------------------------------------------------------------------

      implicit none

! Input
! -----
      integer lmes                             ! message file unit number
      integer date01                           ! first date (yyyymmdd)
      integer hour01                           ! first hour 
      real time1                               ! first time in [s] (= 0 the starts)
      integer date02                           ! second date (yyyymmdd)
      integer hour02                           ! second hour 
      real time2                               ! second time in [s] (= 0 the starts)

! Output
! ------
      real deltasecond                         ! number of seconde between the two input dates      


! Local
! -----
      integer year1                            ! year of the first date
      integer month1                           ! month of the first date
      integer day1                             ! day of the first date
      integer hour1                            ! hour of the first date
      integer min1                             ! minute of the first date
      integer second1                          ! second of the first date
      integer ndayyear1                        ! number of day from the beginning of the year for the first date
      real nhourday1                           ! number of hours from the beginning of the day in UTC for the first date      

      integer year2                            ! year of the second date
      integer month2                           ! month of the second date
      integer day2                             ! day of the second date
      integer hour2                            ! hour of the second date
      integer min2                             ! minute of the second date
      integer second2                          ! second of the second date
      integer ndayyear2                        ! number of day from the beginning of the year for the second date
      real nhourday2                           ! number of hours from the beginning of the day in UTC for the second date      

      integer datemax
      integer year           
      integer yearmin           
      integer nday(12)                         ! number of day in each month of the year
      integer deltayear
      integer ndayyearmin
      integer ndayyearmax
      real nhourdaymin      
      real nhourdaymax      
      real deltaday
      real deltahour
      integer iyear,imonth
      
! ----------------------------------------------------------------------

! Find the dates (year, month, day, hour, minutes, seconds)
! ---------------------------------------------------------

      call finddate (lmes,time1,date01,hour01,
     &               year1,month1,day1,hour1,min1,second1)
      call finddate (lmes,time2,date02,hour02,
     &               year2,month2,day2,hour2,min2,second2)

      call finddayhour (lmes,time1,date01,hour01,ndayyear1,nhourday1)
      call finddayhour (lmes,time2,date02,hour02,ndayyear2,nhourday2)


! Find the maximum and minimum date
! ---------------------------------
      datemax=2
      if (year1.gt.year2) datemax=1
      if (year1.eq.year2.and.month1.gt.month2) datemax=1
      if (year1.eq.year2.and.month1.eq.month2
     &                  .and.day1.gt.day2) datemax=1
      if (year1.eq.year2.and.month1.eq.month2
     &                  .and.day1.eq.day2
     &                  .and.hour1.gt.hour2) datemax=1
      if (year1.eq.year2.and.month1.eq.month2
     &                  .and.day1.eq.day2
     &                  .and.hour1.eq.hour2
     &                  .and.min1.gt.min2) datemax=1
      if (year1.eq.year2.and.month1.eq.month2
     &                  .and.day1.eq.day2
     &                  .and.hour1.eq.hour2
     &                  .and.min1.eq.min2
     &                  .and.second1.gt.second2) datemax=1
             
      if (datemax.eq.2) then
       yearmin=year1
       ndayyearmin=ndayyear1
       ndayyearmax=ndayyear2
       nhourdaymin=nhourday1
       nhourdaymax=nhourday2
      end if
      if (datemax.eq.1) then
       yearmin=year2
       ndayyearmin=ndayyear2
       ndayyearmax=ndayyear1
       nhourdaymin=nhourday2
       nhourdaymax=nhourday1
      end if

! Find the difference of number of days
! -------------------------------------
      deltaday=0
      
      deltayear=abs(year1-year2)
      
      if (deltayear.gt.0) then                
       do iyear=0,deltayear-1
        year=yearmin+iyear
        call daymonth (year,nday)
        do imonth=1,12
         deltaday=deltaday+nday(imonth)
        end do ! imonth
       end do ! iyear
      end if
      
      deltaday=deltaday+ndayyearmax-ndayyearmin

 
! Find the difference of number of hours
! --------------------------------------
      
      deltahour=deltaday*24.+nhourdaymax-nhourdaymin

! Find the difference of number of seconds
! ----------------------------------------

      deltasecond=deltahour*3600.

     
      if (datemax.eq.1) deltasecond=-deltasecond
     
      return
      end

! ===6================================================================72
! ===6================================================================72
             
