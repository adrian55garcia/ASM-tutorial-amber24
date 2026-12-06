program wham

  real*8,  parameter :: T = 300.      !Temperature
!  real*8,  parameter :: R = 0.0083144621 !Gas constant
  real*8,  parameter :: R = 0.0083144621 / 4.184 !Gas constant
  
  real*8,  parameter :: bin_width = 0.1  !Width of the bins (in the same units as the coordinate)
  real*8,  parameter :: threshold = 0.000001  !Threshold for convergence to be achieved (kcal/mol)
  integer, parameter :: niter     = 100000  !Maximum number of iterations
  integer, parameter :: minidx    = 0      !Lowest index of input file (for example, dat.0)
  integer, parameter :: maxidx    = 1000   !Highest index of input file (for example, dat.1000)
  
  character(len=*), parameter :: filename = ".dat"  ! Postfix for the input filenames


  integer :: nsims, nbins ! Number of simulations, number of bins

  real*8, dimension(:), allocatable :: Kf   ! force constant in each simulation
  real*8, dimension(:), allocatable :: f, ftmp ! Normalizing constant for each simulation
  real*8, dimension(:), allocatable :: x0   ! reference value for each simulation
  real*8, dimension(:), allocatable :: x    ! Coordinate values in each bin 
  real*8, dimension(:), allocatable :: P    ! probabilities in each bin
  real*8, dimension(:), allocatable :: PMF  ! PMF in each bin

  integer, dimension(:), allocatable :: Ns  ! Number of points in each simulation
  integer, dimension(:), allocatable :: Nb  ! Total number of points in each bin

  real*8, dimension(:,:), allocatable :: c  ! biasing factors

  integer :: i, j, k, bin
  real*8  :: tmp, RT, thr, min_x, max_x, maxPMF, minPMF
  logical, dimension(minidx:maxidx) :: exist
  character*40 :: si
  
  !---Figuring out which input files exist and counting them---
  do i = minidx, maxidx
    write(si,*) i
    si = adjustl( si )
    inquire( file = trim( si )//filename, exist = exist(i) )
  end do
  nsims = count( exist )
  !------------------------------------------------------------
  
  allocate( Kf(nsims), f(nsims), ftmp(nsims), x0(nsims), Ns(nsims) )  
  
  !---Determining force constants, reference values, largest and---
  !----smallest x values and number of data points in each file----
  max_x = -huge( 0.0_8 )
  min_x = huge( 0.0_8 )
  j = 0
  do i = minidx, maxidx
    if ( exist(i) ) then
    
      j = j + 1
      k = 0
      write(si,*) i
      si = adjustl( si )
      open( unit = 10, file = trim( si )//filename, status = "old" )
      read(10,*) Kf(j), x0(j)  
      do
	read(10,*, end=10) tmp
	min_x = min( tmp, min_x )
	max_x = max( tmp, max_x )
	k = k + 1
      end do
      10 continue        
      Ns(j) = k
    end if
  end do
  !---------------------------------------------------------------

  nbins = int( (max_x - min_x)/bin_width ) + 1
  allocate( x(nbins), P(nbins), PMF(nbins), Nb(nbins) )

  !---Finally, obtaining number of points in each bin---
  Nb = 0
  j = 0
  do i = minidx, maxidx
    if ( exist(i) ) then
    
      j = j + 1
      write(si,*) i
      si = adjustl( si )
      open( unit = 10, file = trim( si )//filename, status = "old" )
      read(10,*) tmp, tmp
      
      do k = 1, Ns(j)
	read(10,*) tmp
	bin = int( (tmp - min_x)/bin_width ) + 1
	Nb(bin) = Nb(bin) + 1
      end do
      
    end if
  end do
  !-----------------------------------------------------

  !---Calculating x values in the center of each bin---
  do i = 1, nbins
    x(i) = min_x+( real(i, kind = 8 ) - 0.5)*bin_width
  end do
  !----------------------------------------------------
  
  !---Calculating the biasing factors---
  allocate( c(nsims,nbins) )
  RT = R*T
  do i = 1, nsims
    c(i,:) = exp(-0.5_8*Kf(i)*(x-x0(i))**2/RT) ! c(i,j)=exp(-Vi(xj)/RT)    
  end do
  !-------------------------------------

  f = 1.
  thr = threshold/RT  ! converting threshold

  !---WHAM!---
  do i = 1, niter
    ftmp = f
    do j = 1, nbins
      P(j) = real( Nb(j), kind = 8 )/sum( real( Ns, kind = 8 )*f*c(:,j) )
    end do
    f = 1._8/matmul( c, P )
    if ( maxval( abs( log(f/ftmp) ) ) < thr ) then
      write(*,"(A,i6,A)") "#converged in ",i," iterations"
      exit
    end if
    if (i == niter) write(*,"(A)") "#not converged!"
  end do
  !-----------
  
  !---Calculating the PMF---
  P = P / sum( P )
  do i = 1, nbins
    if( P(i) > 0 ) then
      PMF(i) = -R*T*log(P(i))
    else
      PMF(i) = huge( 0.0_8 )
    end if
  end do
  PMF = PMF
  !-------------------------
  
  !---Determining the barrier height---
  maxPMF = maxval( PMF(10:nbins-10) )   !First and last 10 bins are ignored
  i = 10
  do while ( PMF(i) < maxPMF )
    i = i + 1
  end do
  minPMF = PMF(i)
  do j = 10, i-1
    minPMF = min( minPMF, PMF(j) )
  end do
  write(*,"(A17,F23.10)") "#Barrier height: ", maxPMF-minPMF
  !------------------------------------
  
  write(*,"(A)") "#PMF:"
  PMF = PMF - minPMF  
  do i = 1, nbins
    write(*,"(I20,2F20.10)") Nb(i), x(i), PMF(i)
  end do
  
  close( 10 )
  
  deallocate( Kf, f, ftmp, x0, Ns, x, P, PMF, Nb, c )

end program
