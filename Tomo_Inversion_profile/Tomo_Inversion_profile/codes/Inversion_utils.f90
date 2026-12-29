! Provides numerical and data-handling utilities for the tomography programs.
! Reference: https://doi.org/10.26443/seismica.v5i2.3245

   function Cauchy(idum,xo,b)
   implicit none
   integer idum
   real xo,b
   real Cauchy
   real pi
   real ran1
   pi = 3.14159
   
   Cauchy = xo + (b*tan(pi*(ran1(idum)-0.5)))
   return
   end
   function Gasdev(idum)
      implicit none
      integer, intent(inout) :: idum
      real :: Gasdev, ran1, u1, u2
      real, parameter :: pi = 3.14159265358979

      u1 = ran1(idum)
      u2 = ran1(idum)
      Gasdev = sqrt(-2.0*log(u1))*cos(2.0*pi*u2)

   end function Gasdev
   function Ran1(idum)
      implicit none
      integer, intent(inout) :: idum
      integer, parameter :: i8 = selected_int_kind(18)
      integer(i8), parameter :: multiplier = 48271_i8, modulus = 2147483647_i8
      real :: Ran1

      if (idum <= 0) idum = int(modulo(abs(int(idum,i8)), modulus-1_i8)) + 1
      idum = int(modulo(multiplier*int(idum,i8), modulus))
      Ran1 = min(real(idum)/real(modulus), nearest(1.0,-1.0))

   end function Ran1
   subroutine get_chain_seeds(iseed,nchain,chain_seeds)
      implicit none
      integer, intent(in)  :: iseed, nchain
      integer, intent(out) :: chain_seeds(nchain)
      integer, parameter :: i8 = selected_int_kind(18)
      integer(i8), parameter :: multiplier = 48271_i8, modulus = 2147483647_i8
      integer(i8) :: jump, base, power, state
      integer :: ichain

      jump = 1_i8
      base = multiplier
      power = (modulus-1_i8)/int(nchain+1,i8)
      do while (power > 0_i8)
         if (modulo(power,2_i8) == 1_i8) jump = modulo(jump*base, modulus)
         base = modulo(base*base, modulus)
         power = power/2_i8
      enddo

      state = int(iseed,i8)
      do ichain = 1,nchain
         state = modulo(state*jump, modulus)
         chain_seeds(ichain) = int(state)
      enddo

   end subroutine get_chain_seeds
   subroutine linspace(d1,d2,n,grid)
      implicit none
      integer, intent(in) :: n
      real, intent(in) :: d1, d2
      real, dimension(n), intent(out) :: grid
      integer :: indxi

      grid(1) = d1
      do indxi= 0,n-2
         grid(indxi+1) = d1+(DBLE(indxi)*(d2-d1))/DBLE(n-1)
      enddo
      grid(n) = d2

   end subroutine
   subroutine period_space(d1,d2,n,grid)
      implicit none
      integer, intent(in) :: n
      real, intent(in) :: d1, d2
      real, dimension(n), intent(out) :: grid
      real, dimension(n) :: grid2
      integer :: indxi

      call linspace(1./d1,1./d2,n,grid2)

      do indxi= 1,n
         grid(indxi) = 1./grid2(indxi)
      enddo

   end subroutine
   subroutine log10space(d1,d2,n,grid)
      implicit none
      integer, intent(in) :: n
      real, intent(in) :: d1, d2
      real, dimension(n), intent(out) :: grid
      real, dimension(n) :: grid2
      integer :: indxi

      call linspace(log10(d1),log10(d2),n,grid2)

      do indxi= 1,n
         grid(indxi) = 10**grid2(indxi)
      enddo

   end subroutine
   function factorial (n) result (res)
      implicit none
      integer, intent (in)  :: n
      real*8                :: res
      integer :: i
      res = 1.0
      do i = 1,n
         res = res*i
      enddo
   end function factorial
   function choose (n, k) result (res)
      implicit none
      integer, intent (in)  :: n
      integer, intent (in)  :: k
      real*8                :: factorial
      real*8                :: res
      res = factorial (n) / (factorial (k) * factorial (n - k))
   end function choose
   subroutine get_grid_size(topo_file,nx,ny)
      implicit none
      character(LEN=*), intent(in)  :: topo_file
      integer, intent(out) :: nx, ny
      integer dummy 

      open(unit=31,file=trim(adjustl(topo_file)) )
      read(31,*) dummy
      read(31,*) nx
      read(31,*) ny
      close(31)

   end subroutine
   subroutine get_grid(nx,ny,topo_file,ice,water,earth,igrid)
      implicit none
      integer, intent(in)           :: nx, ny 
      character(LEN=*), intent(in)  :: topo_file
      real, intent(out)             :: ice(nx,ny), water(nx,ny), earth(nx,ny) 
      integer, intent(out)          :: igrid(nx,ny,2)
      integer dummy, ix, iy, xt, yt
      real topot, icet, watert, eartht, dummyr
      

      open(unit=31,file=trim(adjustl(topo_file)) )
      read(31,*) dummy
      read(31,*) dummy
      read(31,*) dummy
      read(31,*) dummyr

      do ix = 1,nx
         do iy = 1,ny
            read(31,*) dummyr, dummyr, topot, icet, watert, eartht, xt, yt
            igrid(ix,iy,1) = xt 
            igrid(ix,iy,2) = yt

            ice(xt,yt)   = icet
            water(xt,yt) = watert
            earth(xt,yt) = eartht

         enddo
      enddo

      close(31)

   end subroutine
   subroutine read_paths(nfreq,freqs,nx,ny,npath,&
                         observed,data_directory,igrid)
      use Mod_Env
      use omp_lib
      implicit none

      real percent
      integer nx, ny,ix ,iy, igrid(nx,ny,2)
      integer ipath, i, reason, npath, ngrid, nxt, nyt, nfreq, ifreq
      character(LEN=*) data_directory
      character(LEN=512) path_directory, path_file
      character(LEN=512), dimension(:), allocatable :: filenames
      real, intent(in) :: freqs
      real dummyr

      integer temp_nfreq
      
      type(dispersion_path) observed(npath), temp_observed
      integer npath_keep, manifest_unit

      temp_observed = observed(1)

      write(6,'(a)') 'Reading data from ' // data_directory

      path_directory = trim(adjustl(data_directory))
      i = len_trim(path_directory)
      if (i > 0) then
         if (path_directory(i:i) /= '/') path_directory = trim(path_directory) // '/'
      endif

      allocate(filenames(npath))
      open(newunit=manifest_unit,file=trim(path_directory)//'contents.txt', &
           status='old',action='read',iostat=reason)
      if (reason /= 0) then
         write(6,*) "ERROR: Cannot open path manifest: ", trim(path_directory)//'contents.txt'
         stop 1
      endif
      do i = 1,npath
         filenames(i) = ''
         read(manifest_unit,'(A)',iostat=reason) filenames(i)
         if (reason /= 0) then
            write(6,*) "ERROR: Path manifest has fewer than the configured number of entries."
            stop 1
         endif
         if (len_trim(filenames(i)) == 0) then
            write(6,*) "ERROR: Path manifest has fewer than the configured number of entries."
            stop 1
         endif
      enddo
      read(manifest_unit,'(A)',iostat=reason) path_file
      if (reason == 0) then
         write(6,*) "ERROR: Path manifest has more entries than configured."
         stop 1
      endif
      close(manifest_unit)
      write(6,'(a,I0)') "Number of data files listed: " , npath
 
      npath_keep = 0
      do ipath=1,npath
         path_file = trim(adjustl(filenames(ipath)))
         open(unit=31,file=trim(path_directory) // trim(path_file),status="old",action="read",iostat=reason)
         if (reason /= 0) then
            write(6,*) "ERROR: Cannot open path data file: ", trim(path_directory) // trim(path_file)
            stop 1
         endif
         
         read(31,*) dummyr, dummyr, dummyr, dummyr

         read(31,*) ngrid
         read(31,*) nxt
         read(31,*) nyt

         read(31,*) temp_observed%nfreq
         if (temp_observed%nfreq /= nfreq) then
            write(6,*) "ERROR: Frequency count in " // trim(path_file) // &
                       " does not match the configuration."
            stop 1
         endif
         do ifreq = 1,temp_observed%nfreq
            
            read(31,*) temp_observed%freqs(ifreq), temp_observed%vels(ifreq), temp_observed%err(ifreq)

         enddo

         if ((nxt .ne. nx) .or. (nyt .ne. ny)) then
            write(6,*) "ERROR: Unexpected number of grids in " // trim(path_file)
            stop
         endif
            
         do ix = 1,nx
            do iy = 1,ny

               read(31,*) dummyr, dummyr, temp_observed%pl_weights( (igrid(ix,iy,1)-1)*ny + igrid(ix,iy,2) ), dummyr

            enddo
         enddo

         close(31)
         
         npath_keep = npath_keep + 1
         observed(npath_keep) = temp_observed

         percent = 100.0*real(ipath)/real(npath)
         write(*,'(1a1,F5.0,A,$)') char(13), percent, "% files loaded..."

      enddo
      
      npath = npath_keep
   
      write(6,*) ''
      write(6,'(a)') "SWD Data read successful!"

   end subroutine
   subroutine build_forward_mask(bounds,observed)
      use Mod_Env
      implicit none
      integer ipath, ix, iy, nnz, ii

      type(Mbounds)                       :: bounds
      type(dispersion_path)               :: observed(bounds%max_npath)

      real temp_pl_weights(bounds%nx*bounds%ny), temp_pl_az(bounds%nx*bounds%ny)
      integer temp_index(bounds%nx*bounds%ny)

      do ipath = 1,bounds%npath
         do ix=1,bounds%nx
            do iy=1,bounds%ny
               if (observed(ipath)%pl_weights( (ix-1)*bounds%ny + iy ) .gt. 0.0) then
                  
                  bounds%forward_mask(ix,iy) = 1
               
               endif
            enddo
         enddo
      enddo

      do ipath = 1,bounds%npath

         nnz = 0
         temp_pl_weights = 0.0
         temp_pl_az = 0.0

         temp_index = 0

         do ii=1,bounds%nx*bounds%ny

            if (observed(ipath)%pl_weights(ii) .gt. 0.0) then
               nnz = nnz + 1

               temp_pl_weights(nnz) = observed(ipath)%pl_weights(ii)

               temp_index(nnz)      = ii 

            endif
         enddo

         observed(ipath)%pl_weights(1:nnz) = temp_pl_weights(1:nnz)
         observed(ipath)%pl_index(1:nnz)   = temp_index(1:nnz)
         observed(ipath)%nnz               = nnz 

         observed(ipath)%sum_weight = sum(temp_pl_weights(1:nnz))

      enddo


   end subroutine build_forward_mask
   subroutine draw_new_par(par,sig,min,max,iseed,Tstar,temp_par)
      implicit none
      real par, sig, min, max, Tstar, temp_par
      integer iseed
      real Gasdev, ran1
      
      if (min .eq. max) then
         return
      endif

      temp_par = par + sig*Gasdev(iseed)*Tstar
      
      if ( (temp_par .gt. max) .or. &
           (temp_par .lt. min) ) then
         temp_par = par
      endif

   end subroutine draw_new_par
   subroutine update_mean_data(bounds,observed)
      use Mod_Env
      implicit none
      integer idataset, ipath
      integer ifreq

      real vel_mean, vel_count

      type(Mbounds)                       :: bounds
      type(dispersion_path)               :: observed(bounds%max_npath)

      do ifreq = 1, bounds%nfreq

         vel_mean = 0.0
         vel_count = 0.0

         do ipath = 1,bounds%npath

            if (observed(ipath)%nfreq .gt. 0 .and. observed(ipath)%vels(ifreq) .gt. 0.0) then

               vel_mean = vel_mean + observed(ipath)%sum_weight/observed(ipath)%vels(ifreq)
               vel_count = vel_count + 1.0
            
            endif

         enddo

         if (vel_count <= 0.0) then
            write(6,*) "ERROR: No paths passed QC at frequency index ", ifreq
            stop 1
         endif
         vel_mean = vel_mean/vel_count
         bounds%mean_data(ifreq) = vel_mean

      enddo

   end subroutine update_mean_data















