c ===6=8===============================================================72
c ===6=8===============================================================72

      subroutine ckisub (line, sub, nsub)

c ---------------------------------------------------------------
c
c     generates an array of char*(*) substrings from a char*(*) 
c     string, using blanks or tabs as delimiters
c
c     input:  line  - a char*(*) line
c     output: sub   - a char*(*) array of substrings
c             nsub  - number of substrings found
c     a '!' will comment out a line, or remainder of the line.
c                                  f. rupley, div. 8245, 5/15/86
c-----------------------------------------------------------------

       integer nsub,n,ipplen,ilen,ilasch,nstart,istart,ilast,ifirch
       integer i,i1,i2,nend,ind
       
       character*(*) sub(*), line
       
c-----------------------------------------------------------------
             
      nsub = 0
c
      do 5 n = 1, len(line)
        if (ichar(line(n:n)) .eq. 9) line(n:n) = ' '
    5 continue
c
      if (ipplen(line) .le. 0) return
c
      ilen = ilasch(line)
c
      nstart = ifirch(line)
   10 continue
      istart = nstart
      nsub = nsub + 1
      sub(nsub) = ' '
c
      do 100 i = istart, ilen
         ilast = index(line(istart:),' ') - 1
         if (ilast .gt. 0) then
            ilast = istart + ilast - 1
         else
            ilast = ilen
         endif
         sub(nsub) = line(istart:ilast)
         if (ilast .eq. ilen) return
c
         nstart = ilast + ifirch(line(ilast+1:))
c
c        does sub have any slashes?
c
c         i1 = index(sub(nsub),'/')
         i1=0
         if (i1 .le. 0) then
            if (line(nstart:nstart) .ne. '/') go to 10
            nend = nstart + index(line(nstart+1:),'/')
            ind = index(sub(nsub),' ')
            sub(nsub)(ind:) = line(nstart:nend)
            if (nend .eq. ilen) return
            nstart = nend + ifirch(line(nend+1:))
            go to 10
         endif
c
c        does sub have 2 slashes?
c
         i2 = index(sub(nsub)(i1+1:),'/')
         if (i2 .gt. 0) go to 10
c
         nend = nstart + index(line(nstart+1:),'/')
         ind = index(sub(nsub),' ') + 1
         sub(nsub)(ind:) = line(nstart:nend)
         if (nend .eq. ilen) return
         nstart = nend + ifirch(line(nend+1:))
         go to 10
  100 continue
	write(6,*)'final nsub',nsub
      return
      end

c ===6=8===============================================================72
c ===6=8===============================================================72

      function ifirch(string)

c   begin prologue  ifirch
c   date written   850626
c   revision date  850626
c   category no.  m4.
c   keywords  character strings,significant characters
c   author  clark,g.l.,group c-3 los alamos nat'l lab
c   purpose  determines first significant (non-blank) character
c            in character variable
c   description
c
c-----------------------------------------------------------------------
c  ifirch locates the first non-blank character in a string of
c  arbitrary length.  if no characters are found, ifirch is set = 0.
c  when used with the companion routine ilasch, the length of a string
c  can be determined, and/or a concatenated substring containing the
c  significant characters produced.
c-----------------------------------------------------------------------

       integer i,nloop,ifirch
       
       character* (*)string
       
c-----------------------------------------------------------------
      
c
c   first executable statement ifirch
      nloop = len(string)
c
      if (nloop .eq. 0) then
         ifirch = 0
         return
      endif
c
      do 100 i = 1, nloop
         if (string(i:i) .ne. ' ') go to 120
100   continue
c
      ifirch = 0
      return
120   continue
      ifirch = i
      end

c ===6=8===============================================================72
c ===6=8===============================================================72

      function ilasch(string)

c   begin prologue  ilasch
c   date written   850626
c   revision date  850626
c   category no.  m4.
c   keywords  character strings,significant characters
c   author  clark,g.l.,group c-3 los alamos nat'l lab
c   purpose  determines last significant (non-blank) character
c            in character variable
c   description
c
c-----------------------------------------------------------------------
c  ifirch locates the last non-blank character in a string of
c  arbitrary length.  if no characters are found, ilasch is set = 0.
c  when used with the companion routine ifirch, the length of a string
c  can be determined, and/or a concatenated substring containing the
c  significant characters produced.
c  note that the fortran intrinsic function len returns the length
c  of a character string as declared, rather than as filled.  the
c  declared length includes leading and trailing blanks, and thus is
c  not useful in generating 'significant' substrings.
c-----------------------------------------------------------------------

       integer i,nloop,ilasch
       
       character* (*)string
       
c-----------------------------------------------------------------

c***first executable statement ilasch
      nloop = len(string)
      if (nloop.eq.0) then
         ilasch = 0
         return
      endif
c
      do 100 i = nloop, 1, -1
         if (string(i:i) .ne. ' ') go to 120
100   continue
c
120   continue
      ilasch = i
      end

c ===6=8===============================================================72
c ===6=8===============================================================72

      integer function ipplen (line)

c  begin prologue
c
c  function ipplen (line)
c     returns the effective length of a character string, i.e.,
c     the index of the last character before an exclamation mark (!)
c     indicating a comment.
c
c  input
c     line  - a character string.
c
c  output
c     ipplen - the effective length of the character string.
c
c  end prologue
c
c-----------------------------------------------------------------

       integer ifirch,ilasch,in
       character line*(*)
       
c-----------------------------------------------------------------
       
      in = ifirch(line)
      if (in.eq.0 .or. line(in:in).eq.'!') then
         ipplen = 0
      else
         in = index(line,'!')
         if (in .eq. 0) then
            ipplen = ilasch(line)
         else
            ipplen = ilasch(line(:in-1))
         endif
      endif
      return
      end

c ===6=8===============================================================72
c ===6=8===============================================================72
