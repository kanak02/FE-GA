C	High fidelity GA vKK02
C	v22 June 2018
C	one seed at a time
C	Automated input all except seed value
C	Seperate outputs files for
C	               -  All clubed output
C	               -  Average fitness
C	               -  Best fitness
C	               -  Maximum fitness
C	one presentation format file with append for multiple seed
C     -----------------------------------------------------------------
      program sga
      parameter (max1=50000,max2=100000,max3=50000)
      integer*1 a(max2)
      dimension b(max1)
      integer   c(max3)
c.............. common blocks .........................
c.....for GA parameters
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
c.....for statistical results
      common/statist/igen,avg,amax,amin,sumfitness
c.....for random variables routines
      common/randvar/oldrand,jrand
c.....for best individual
      common/bestpt/ibest,bestfit,igenbst
c.....for other constant
      common/consts/fix
c........ fixed array for random number generator .....
      real oldrand(55), fix
      integer jrand
c........ read all GA input parameters first ..........
      call initdata
c............. dynamic memory allocation ..............
c.....array for all old chromosomes
      na1 = 1
c.....array for all new chromosomes
      na2 = na1 + ipopsize * lchrom
c.....array for a dummy chromosome
      na3 = na2 + ipopsize * lchrom
c.....total memory for chormosomes
      na4 = na3 + lchrom
      if (na4 .gt. max1) then
         write(*,9010) max1,na4
 9010    format(' Allocated memory of ',i8,
     -    ' is not enough',/,' Increase to at least',i8)
         stop
      endif
c.....array for all x parameters of oldpop
      nb1 = 1
c.....array for all x parameters of newpop
      nb2 = nb1 + ipopsize * nparam
c.....array for all fitness values of oldpop
      nb3 = nb2 + ipopsize * nparam
c.....array for all fitness values of newpop
      nb4 = nb3 + ipopsize
c.....array for fraction (used in selection)
      nb5 = nb4 + ipopsize
c.....array for factor (total points in each x)
      nb6 = nb5 + ipopsize
c.....array for a dummy x vector
      nb7 = nb6 + ipopsize
c.....array for lower bound of variables
      nb8 = nb7 + ipopsize
c.....array for upper bound of variables
      nb9 = nb8 + nparam
c.....array for best solution
      nb10 = nb9 + nparam
c.....total memory for real variables
      nb11 = nb10 + nparam
      if (nb11 .gt. max2) then
         write(*,9010) max2,nb11
         stop
      endif
c.....array for lsubstr (each string length)
      nc1 = 1
c.....array for choices (used in selection)
      nc2 = nc1 + nparam
c.....total memory for integer variables
      nc3 = nc2 + ipopsize
      if (nc3 .gt. max3) then
         write(*,9010) max3,nc3
         stop
      endif
c............. main program begins here ................
      igen = 0
c.....create initial population and evaluate ====
      call initialize(a(na1),b(nb1),b(nb3),b(nb6),
     -     c(nc1),b(nb8),b(nb9),b(nb7),a(na3),b(nb10))
c.....main generation loop begins   =====
  10  igen = igen + 1
c.....perform one generation of GA operators ====
c       contains reproduction, crossover and mutation
      call generation(a(na1),a(na2),b(nb2),b(nb3),
     -         b(nb4),c(nc2),b(nb5),b(nb7),b(nb6),
     -         c(nc1),b(nb8),b(nb9),a(na3))
c.....calculate statistics of the new population ===
      call stats(b(nb4))
c.....print the simulation results  =====
      call report(b(nb1),b(nb2),b(nb3),b(nb4),b(nb10))
c.....finally copy new population to old population ==
      call copynewtoold(a(na1),a(na2),b(nb1),b(nb2),
     -         b(nb3),b(nb4))
c.....put your termination criteria  =====
      if (igen .lt. maxgen) go to 10
      stop
      end
c................. end of main program .................

c     ***** objective function for optimization  *****
c      function funct(x)
c      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
c     -                nmute,pcross,pmute,nparam
c      real x(nparam)
c.....code your function here
c      obj = (x(1)**2+x(2)-11)**2+(x(1)+x(2)**2-7)**2
c.....this transformation is for minimization problems
c      obj = 1.0/(1.0+obj)
c      funct = obj
c      return
c      end

c     *****   initializes GA parameters  *****
      subroutine initdata
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      write(*,*)'  '
      write(*,*)'         Genetic Algorithms in FORTRAN'
      write(*,*)'  '
c.....read all GA parameters
	OPEN(7,FILE='GA_Input.txt')
	OPEN(9,FILE='GA_Bounds.txt')						
							OPEN(6001,FILE='GA_Max Fit.txt')
							OPEN(6002,FILE='GA_Avg Fit.txt')
							OPEN(6003,FILE='GA_Best Fit.txt')

	OPEN(6005,FILE='GA_summary.txt',Status='old',
     >ACCESS='append',action='write')

  
  	READ(7,*)nparam
	write(*,*) 'No. of parameters',nparam
	READ(7,*)lchrom
	write(*,*) 'Chromosome length',lchrom
	READ(7,*)ipopsize
      write(*,*) 'Population size',ipopsize
	READ(7,*)maxgen
     	write(*,*) 'Maximum generations',maxgen
  	READ(7,*)pcross
	write(*,*) 'Crossover probaility',pcross
   	READ(7,*)pmute
	write(*,*) 'Mutation probability',pmute
      nmute = 0
      ncross = 0
      return
      end

c     ***** initializes the data, population and
c           statistics variables                  ****
      subroutine initialize(oldchrom,oldx,oldfit,factor,
     -       lsubstr,alow,ahigh,dummyx,dummychr,bestsol)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      common/consts/fix
      common/bestpt/ibest,bestfit,igenbst
      integer*1 oldchrom(ipopsize,lchrom)
      integer*1 dummychr(lchrom)
      real oldx(ipopsize,nparam),oldfit(ipopsize)
      real factor(nparam), dummyx(nparam)
      real alow(nparam), ahigh(nparam)
      real bestsol(nparam)
      integer lsubstr(nparam)
      lchrom = 0
c.....read the string coding information
      do 10 i = 1,nparam
      read(9,*) lsubstr(i)
	write(*,*) 'string length for variable',i, lsubstr(i)
	read(9,*) alow(i),ahigh(i)
	write(*,*) 'minimum and maximum bound',i, alow(i),ahigh(i)

         
      factor(i) = 2.0**float(lsubstr(i))-1.0
      lchrom = lchrom + lsubstr(i)
 10   continue
c.....initialize the random number generator
      call randomize
c.....create the initial population
      call initpop(oldchrom,oldx,oldfit,dummyx,dummychr,
     -         lsubstr,alow,ahigh,factor)
c.....calculate initial population statistics
      call stats(oldfit)
c.....assign the best individual
      bestfit = oldfit(ibest)
      do 12 j = 1,nparam
 12      bestsol(j) = oldx(ibest,j)
      igenbst = 0
c.....report the initial population statistics
      call initreport
c.....initialize format specification
      return
      end

c     *****   prints report of initial population  *****
      subroutine initreport
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      common/statist/igen,avg,amax,amin,sumfitness
      common/consts/fix
c.....print the GA parameters
      write(*,9050) ipopsize
      write(*,9051) lchrom
      write(*,9052) maxgen
      write(*,9053) pcross
      write(*,9054) pmute
      write(*,9055) fix
      write(*,*) '  '
c.....print the initial statistics
      write(*,9056) amax
      write(*,9057) avg
      write(*,9058) amin
      write(*,*) '  '
 9050 format(' population size       = ',i4)
 9051 format(' chromosome length     = ',i4)
 9052 format(' max. # of generations = ',i4)
 9053 format(' crossover probability = ',f8.3)
 9054 format(' mutation probabilty   = ',f8.3)
 9055 format(' seed random number    = ',f8.3)
 9056 format(' maximum fitness       = ',f10.5)
 9057 format(' average fitness       = ',f10.5)
 9058 format(' minimum fitness       = ',f10.5)
      return
      end

c.....*****  generates initial random population  *****
      subroutine initpop(chrom,oldx,fitness,x,chr,
     -         lsubstr,alow,ahigh,factor)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      integer*1 chrom(ipopsize,lchrom), chr(lchrom)
      real oldx(ipopsize,nparam), fitness(ipopsize)
      real alow(nparam), ahigh(nparam), factor(nparam)
      integer lsubstr(nparam)
      real x(nparam)
      do 121 j = 1,ipopsize
         do 122 j1 = 1,lchrom
c.......... create random strings of 1 and 0
            chr(j1) = iflip(0.5)
            chrom(j,j1) = chr(j1)
 122     continue
c........ calculate x values from the string
         call decodevars(chr,x,lsubstr,alow,ahigh,
     -           factor)
         do 123 j1 = 1,nparam
            oldx(j,j1) = x(j1)
 123     continue
c........ calculate the fitness of the string
						!		print '(a\)', 'Enter funct...'
         fitness(j) = funct(x)
						!		print '(a,i3)', '-> exit ::',j
 121  continue
      return
      end

c     ***** update statistics (avg, min, max, sum) *****
      subroutine stats(fitness)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      common/statist/igen,avg,amax,amin,sumfitness
      common/bestpt/ibest,bestfit,igenbst
      real fitness(ipopsize)
c.....assign first individual as min, max, and best
      sumfitness = fitness(1)
      amin = fitness(1)
      amax = fitness(1)
      ibest= 1
      do 10 j = 2,ipopsize
         sumfitness = sumfitness + fitness(j)
c....... then check if any other is better
         if(fitness(j) .gt. amax) then
            amax = fitness(j)
            ibest= j
         endif
c....... keep a track of the minimum fitness
         if(fitness(j) .lt. amin) amin = fitness(j)
 10   continue
c.....compute the average fitness of the population
      avg = sumfitness/float(ipopsize)
      return
      end

c     ***** perform one generation of reproduction,
c           crossover and mutation operations      *****
      subroutine generation(oldchr,newchr,newx,oldfit,
     -         newfit,choices,fraction,x,factor,lsubstr,
     -         alow,ahigh,chr)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      integer*1 oldchr(ipopsize,lchrom)
      integer*1 newchr(ipopsize,lchrom), chr(lchrom)
      real newx(ipopsize,nparam), x(nparam)
      real oldfit(ipopsize), newfit(ipopsize)
      integer choices(ipopsize), lsubstr(nparam)
      real fraction(ipopsize)
      real alow(nparam), ahigh(nparam), factor(nparam)
c.....primer for the stochastic remainder
c................roulette wheel selection
      call preselect(oldfit,choices,fraction,nremain)
c.....initialize the individual counter
      j = 1
c.....select mates for reproduction
 181  mate1 = iselect2(choices,nremain)
      mate2 = iselect2(choices,nremain)
c.....perform crossover using the selected mates
      call crossover(j,mate1,mate2,oldchr,newchr)
c.....compute real values of the first child string
      do 20 j1 = 1,lchrom
         chr(j1) = newchr(j,j1)
 20   continue
      call decodevars(chr,x,lsubstr,alow,ahigh,factor)
      do 10 j1 = 1,nparam
         newx(j,j1) = x(j1)
 10   continue
c.....compute fitness of the first child string
      newfit(j) = funct(x)
c.....compute real values of the second child string
      do 22 j1 = 1,lchrom
         chr(j1) = newchr(j+1,j1)
 22   continue
      call decodevars(chr,x,lsubstr,alow,ahigh,factor)
      do 11 j1 = 1,nparam
         newx(j+1,j1) = x(j1)
 11   continue
c.....compute fitness of the second child string
      newfit(j+1) = funct(x)
c.....update the individial count in the population
      j = j + 2
c.....if the population is already filled up, quit
      if(j .le. ipopsize) go to 181
      return
      end

c     *** primer for the stochastic rem. RW selection
c         updates array 'choices' (mate pool)    ******
      subroutine preselect(oldfit,choices,fraction,
     -         nremain)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      common/statist/igen,avg,amax,amin,sumfitness
      real oldfit(ipopsize)
      integer choices(ipopsize)
      real fraction(ipopsize)
      integer*1 winner
      j=0
      k=0
 141  j=j+1
      expected = oldfit(j) / avg
c.....assign mantissa number of copies first
      jassign = ifix(expected)
c.....do roulette wheel operation with decimals
      fraction(j) = expected - jassign
 142  if(jassign .lt. 0)  go to 143
      k = k + 1
      jassign = jassign - 1
      choices(k) = j
      go to 142
 143  if(j .lt. ipopsize) go to 141
      j = 0
 144  if(k .ge. ipopsize) go to 145
      j = j + 1
      if(j .gt. ipopsize) j = 1
      if(fraction(j) .gt. 0.0) then
c....... check if the wheel points to the individual
         winner = iflip(fraction(j))
         if(winner .eq. 1) then
             k = k + 1
             choices(k) = j
             fraction(j) = fraction(j) - 1.0
         endif
      endif
      go to 144
c.....set nremain as the population size
 145  nremain = ipopsize
      return
      end

c     *** Stochastic remaindar roulette wheel selection
c         selects individuals from mating pool      ***
      function iselect2(choices,nremain)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      integer choices(ipopsize)
      jpick = irnd(1,nremain)
      iselect2 = choices(jpick)
      choices(jpick) = choices(nremain)
      nremain = nremain - 1
      return
      end

c     *****  simple roulette wheel selection *****
c                    (not used here)
      function select(fitness)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      common/statist/igen,avg,amax,amin,sumfitness
      real fitness(ipopsize)
      partsum = 0.0
      j = 0
      rand = random() * sumfitness
 151  j = j + 1
      partsum = partsum + fitness(j)
c.....check if the wheel points to the individual j
      if((partsum.ge.rand).or.(j.eq.ipopsize)) go to 151
      select = j
      return
      end

c     *** performs single-point crossover
c         between mate1 and mate2        ***
      subroutine crossover(ipop,mate1,mate2,oldchr,
     -         newchr)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      integer*1 oldchr(ipopsize,lchrom)
      integer*1 newchr(ipopsize,lchrom)
c.....check if a crossover is to be performed
      if(iflip(pcross) .eq. 1) then
c.....if yes, create a random cross site
         jcross = irnd(1,lchrom-1)
         ncross = ncross + 1
      else  jcross = lchrom
      endif
c.....copy till the cross site as it is
      do 171 j = 1,jcross
         newchr(ipop,  j) = mutation(oldchr(mate1,j))
         newchr(ipop+1,j) = mutation(oldchr(mate2,j))
 171  continue
      if(jcross .eq. lchrom) go to 173
c.....swap from the cross site till the end of string
      do 172 j = jcross + 1,lchrom
         newchr(ipop,  j) = mutation(oldchr(mate2,j))
         newchr(ipop+1,j) = mutation(oldchr(mate1,j))
 172  continue
 173  return
      end

c     **** returns 1 if ivalue = 0 and vice versa ****
      function logicalnot(ivalue)
      integer*1 ivalue
      logicalnot = 0
      if(ivalue .eq. 0) logicalnot = 1
      return
      end

c     *** mutates ivalue with probability 'pmute' ***
      function mutation(ivalue)
      integer*1 ivalue
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      mutation = ivalue
c.....check if a mutation is to be performed
      if(iflip(pmute) .eq. 1) then
c....... if yes, perform mutation
         mutation = logicalnot(ivalue)
         nmute = nmute + 1
      endif
      return
      end

c     ***** prints report of a generation *****
      subroutine report(oldx,newx,oldfit,newfit,bestsol)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      common/statist/igen,avg,amax,amin,sumfitness
      common/bestpt/ibest,bestfit,igenbst
      real oldx(ipopsize,nparam), newx(ipopsize,nparam)
      real oldfit(ipopsize), newfit(ipopsize)
      real bestsol(nparam)
      write (*,9150) igen
      write (*,*) '  '
      write (*,9151)
      write (*,*) '  '
c.....report the old population
      do 131 j = 1,ipopsize
         write(*,201) j
         do 132 i = 1,nparam
 132        write(*,202) oldx(j,i)
         write(*,203) oldfit(j)
         write(*,205)
c.....report the new population
         do 133 i = 1,nparam
 133        write(*,202) newx(j,i)
         write(*,204) newfit(j)
 131  continue
c.....update the best solution by the new best solution
      if (newfit(ibest) .gt. bestfit) then
         bestfit = newfit(ibest)
         igenbst = igen
         do 134 j = 1,nparam
 134        bestsol(j) = newx(ibest,j)
      endif
      write (*,*) '  '
c.....print the best solution
      write (*,206)
		do 135 j = 1,nparam
 135		write (*,202) bestsol(j)
		write (*,9159) bestfit,igenbst

						do 136 j = 1,nparam
 136						write (6003,202) bestsol(j)
						write (6003,9159) bestfit,igenbst

		if (igen .eq. maxgen) then
		do 137 j = 1,nparam
 137			write (6005,202) bestsol(j)
			write (6005,9159) bestfit,igenbst
		endif


 201  format(1x,i3,')',$)
 202  format(f7.3, $)
 203  format(f9.5, $)
 204  format(f9.5)
 205  format('  |  ',$)
 206  format(1x,'Best solution so far --> ',$)
 9159 format(/,1x,'Fitness = ',f10.5,
     -          ' found at generation = ',i4,/)
c.....print the populaion statistics
      write (*,*)
     - 'Population statistics at this generation'
      write (*,9153) amax
      write (*,9154) avg
      write (*,9155) amin
      write (*,9156) ncross
      write (*,9157) nmute
      write (*,*) '  '
												write (6001,9153) amax
												write (6002,9154) avg
      return
 9150 format(1x,'Accumulated statistics for generation',
     -         '-->  ',i4)
 9151 format(1x,'            x       fitness  |',
     -            '          x       fitness')
 9153 format(1x,'maximum fitness      =  ',f10.5)
 9154 format(1x,'average fitness      =  ',f10.5)
 9155 format(1x,'minimum fitness      =  ',f10.5)
 9156 format(1x,'number of crossovers =  ',i6)
 9157 format(1x,'number of mutations  =  ',i6)
      end
	

c     *****  decodes a substring of length lstr *****
      function decode(chrom,id,lstr)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      integer*1 chrom(lchrom)
      acc = 0.0
c.....multiplier is one for the first bit position
      powof2 = 1.0
      do 71 j = 1,lstr
c....... accumulate the bit value times the multiplier
         if(chrom(id+j) .eq. 1) acc = acc + powof2
c....... update multiplier for next bit position
         powof2 = powof2 * 2
 71   continue
      decode = acc
      return
      end

c     * map the decoded value in the specified region *
      function xmap(y,alo,ahi,denom)
c.....linear mapping
      xmap = alo + (ahi-alo)*y/denom
      return
      end

c     ** calculate the parameter value from a string **
      subroutine decodevars(chrom,x,lsubstr,alow,ahigh,
     -         factor)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      integer*1 chrom(lchrom)
      integer lsubstr(nparam)
      real alow(nparam),ahigh(nparam),factor(nparam)
      real x(nparam)
      jpos = 0
      do 10 j = 1,nparam
c.......get the decoded value of the substring
        y = decode(chrom,jpos,lsubstr(j))
c...... map in the specified range for real value
        x(j) = xmap(y,alow(j),ahigh(j),factor(j))

	! for 5 degree incremental search
		x(:) = ceiling( x(:) )
      IF ((x(j).GE.0).and.(x(j).LT.2.5)) then  	
		x(j)=0
	ELSE IF ((x(j).GE.2.5).and.(x(j).LT.7.5)) then 
		x(j)=5
	ELSE IF ((x(j).GE.7.5).and.(x(j).LT.12.5)) then 
		x(j)=10
	ELSE IF ((x(j).GE.12.5).and.(x(j).LT.17.5)) then 
		x(j)=15
	ELSE IF ((x(j).GE.17.5).and.(x(j).LT.22.5)) then 
		x(j)=20
	ELSE IF ((x(j).GE.22.5).and.(x(j).LT.27.5)) then 
		x(j)=25
	ELSE IF ((x(j).GE.27.5).and.(x(j).LT.32.5)) then 
		x(j)=30
	ELSE IF ((x(j).GE.32.5).and.(x(j).LT.37.5)) then 
		x(j)=35
	ELSE IF ((x(j).GE.37.5).and.(x(j).LT.42.5)) then 
		x(j)=40
	ELSE IF ((x(j).GE.42.5).and.(x(j).LT.47.5)) then 
		x(j)=45
	ELSE IF ((x(j).GE.47.5).and.(x(j).LT.52.5)) then 
		x(j)=50
	ELSE IF ((x(j).GE.52.5).and.(x(j).LT.57.5)) then 
		x(j)=55
	ELSE IF ((x(j).GE.57.5).and.(x(j).LT.62.5)) then 
		x(j)=60
	ELSE IF ((x(j).GE.62.5).and.(x(j).LT.67.5)) then 
		x(j)=65
	ELSE IF ((x(j).GE.67.5).and.(x(j).LT.72.5)) then 
		x(j)=70
	ELSE IF ((x(j).GE.72.5).and.(x(j).LT.77.5)) then 
		x(j)=75
	ELSE IF ((x(j).GE.77.5).and.(x(j).LT.82.5)) then 
		x(j)=80
	ELSE IF ((x(j).GE.82.5).and.(x(j).LT.87.5)) then 
		x(j)=85
	ELSE IF ((x(j).GE.87.5).and.(x(j).LE.90)) then 
		x(j)=90
	ELSEIF ((x(j).LE.0).and.(x(j).GT.-2.5)) then  	
		x(j)=0
	ELSE IF ((x(j).LE.-2.5).and.(x(j).GT.-7.5)) then 
		x(j)=-5
	ELSE IF ((x(j).LE.-7.5).and.(x(j).GT.-12.5)) then 
		x(j)=-10
	ELSE IF ((x(j).LE.-12.5).and.(x(j).GT.-17.5)) then 
		x(j)=-15
	ELSE IF ((x(j).LE.-17.5).and.(x(j).GT.-22.5)) then 
		x(j)=-20
	ELSE IF ((x(j).LE.-22.5).and.(x(j).GT.-27.5)) then 
		x(j)=-25
	ELSE IF ((x(j).LE.-27.5).and.(x(j).GT.-32.5)) then 
		x(j)=-30
	ELSE IF ((x(j).LE.-32.5).and.(x(j).GT.-37.5)) then 
		x(j)=-35
	ELSE IF ((x(j).LE.-37.5).and.(x(j).GT.-42.5)) then 
		x(j)=-40
	ELSE IF ((x(j).LE.-42.5).and.(x(j).GT.-47.5)) then 
		x(j)=-45
	ELSE IF ((x(j).LE.-47.5).and.(x(j).GT.-52.5)) then 
		x(j)=-50
	ELSE IF ((x(j).LE.-52.5).and.(x(j).GT.-57.5)) then 
		x(j)=-55
	ELSE IF ((x(j).LE.-57.5).and.(x(j).GT.-62.5)) then 
		x(j)=-60	
	ELSE IF ((x(j).LE.-62.5).and.(x(j).GT.-67.5)) then 
		x(j)=-65
	ELSE IF ((x(j).LE.-67.5).and.(x(j).GT.-72.5)) then 
		x(j)=-70
	ELSE IF ((x(j).LE.-72.5).and.(x(j).GT.-77.5)) then 
		x(j)=-75
	ELSE IF ((x(j).LE.-77.5).and.(x(j).GT.-82.5)) then 
		x(j)=-80
	ELSE IF ((x(j).LE.-82.5).and.(x(j).GT.-87.5)) then 
		x(j)=-85
	ELSE IF ((x(j).LE.-87.5).and.(x(j).GE.-90)) then 
		x(j)=-90
	ENDIF




c...... bit position for the next variable in the string
        jpos = jpos + lsubstr(j)
  10  continue
      return
      end

c     *****  copy new population to old population *****
      subroutine copynewtoold(oldchr,newchr,oldx,newx,
     -         oldfit,newfit)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -         nmute,pcross,pmute,nparam
      integer*1 oldchr(ipopsize,lchrom)
      integer*1 newchr(ipopsize,lchrom)
      real oldx(ipopsize,nparam), newx(ipopsize,nparam)
      real oldfit(ipopsize), newfit(ipopsize)
      do 191 i = 1,ipopsize
c....... copy the strings
         do 192 j = 1,lchrom
            oldchr(i,j) = newchr(i,j)
 192     continue
c....... copy the variables
         do 193 j = 1,nparam
            oldx(i,j) = newx(i,j)
 193     continue
c....... finally, copy the fitness
         oldfit(i) = newfit(i)
 191  continue
      return
      end

c.............. utility subroutines ...................
c     *****   function to find i mod j *****
      function modop(i,j)
      modop = i - j*ifix(float(i)/float(j))
      return
      end

c     *** random number initialization routines ***
      subroutine advance_random
      common /randvar/ oldrand,jrand
      real oldrand(55)
      do 11 j1 = 1,24
         rand_new = oldrand(j1) - oldrand(j1+31)
         if(rand_new.lt.0.0) rand_new = rand_new + 1.0
         oldrand(j1) = rand_new
 11   continue
      do 12 j1 = 25,55
         rand_new = oldrand(j1)-oldrand(j1-24)
         if(rand_new.lt.0.0)  rand_new = rand_new+1.0
         oldrand(j1) = rand_new
 12   continue
      return
      end

      subroutine warmup_random(random_seed)
      real oldrand(55)
      common/randvar/oldrand,jrand
      oldrand(55) = random_seed
      rand_new = 1.0e-9
      prev_rand = random_seed
      do 21 j1 = 1,54
         ii = modop(21*j1,55)
         oldrand(ii) = rand_new
         rand_new = prev_rand - rand_new
         if(rand_new.lt.0.0) rand_new = rand_new + 1.0
         prev_rand = oldrand(ii)
 21   continue
      call advance_random
      call advance_random
      call advance_random
      jrand = 0
      return
      end

c     ***** create a random number between 0 and 1 *****
      function random()
      real oldrand(55)
      common/randvar/oldrand,jrand
      jrand = jrand + 1
      if(jrand.gt.55) then
         jrand = 1
         call advance_random
      endif
      random = oldrand(jrand)
      return
      end

c     ***** flip a coin with a probability prob *****
      function iflip(prob)
      iflip = 0
      if ((prob.eq.1.0).or.(random().le.prob)) iflip = 1
      return
      end

c     * create a random integer between ilow and ihigh *
      function irnd(ilow,ihigh)
      if(ilow.ge.ihigh) then
         i = ilow
      else
         i = ifix(random()*(ihigh-ilow+1)+ilow)
         if(i.gt.ihigh) i = ihigh
      endif
      irnd = i
      return
      end

c     ***** initiate the random number generator *****
      subroutine randomize
      common/consts/fix
 61   write(*,*)'enter seed random number (0.0 to 1.0)>'
      read (*,*) randomseed
	write(6005,*) randomseed
      if ((randomseed.lt.0) .or. (randomseed.gt.1.0))
     -   go to 61
      call warmup_random(randomseed)
      fix = randomseed
      return
      end

