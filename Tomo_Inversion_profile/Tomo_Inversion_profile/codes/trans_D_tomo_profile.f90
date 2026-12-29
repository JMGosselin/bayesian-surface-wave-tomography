! Runs the trans-dimensional profile tomography inversion.
! Reference: https://doi.org/10.26443/seismica.v5i2.3245

program tomo
   use Mod_Env
   use omp_lib
   implicit none

   integer synth, ndepth_int, max_itr, ibern, cutoff
   integer iseed, verbose, ntemp, itemp, istep
   integer, dimension(:), allocatable :: chain_seeds
   
   real, dimension(:), allocatable :: Tstar

   real, dimension(:), allocatable :: depth_int_min, depth_int_max, depth_int_d

   character(LEN=512)                                 :: data_directory
   character(LEN=512)                                 :: topo_file
   character(LEN=512)                                 :: config_file
   character(LEN=512)                                 :: results_directory

   CHARACTER(LEN=20) :: buffer

   character(LEN=512) misfit_file, model_file, par_file, index_file, residual_file
   character(LEN=100) eq_term_file

   type(Mbounds)                                      :: bounds  
   type(dispersion_path), dimension(:), allocatable   :: observed
   type(model), dimension(:), allocatable             :: current

   real, dimension(:,:), allocatable                  :: cm
   real, dimension(:), allocatable                    :: W

   integer ii, jj, ipath, ierr, start_try, inode, inode2, index_flag, dummy, iperiod, ifreq
   integer ix, iy, iz, ipar, itr, ndat_total, iminx, iminy
   real ran1, temp_fact, min_range, range, xscale, yscale, dummyr
   real start, finish, ishift1, ishift2, moho
   real x_basis, y_basis, z_basis
   real x_offset, y_offset, z_offset, noise
   real temp_par, bernstein_basis, temp_input(5)
   integer*8 count1, count2, count_rate, count_max

   integer ncpu, rank, mpi_err

   rank = 0

   buffer = ""

   write(6,*) "Opening input file..."
   write(6,*) "-------------------------"

   config_file = "tomo_input.dat"
   if (command_argument_count() >= 1) call get_command_argument(1, config_file)
   open(unit=11,file=trim(config_file),status="old",action="read",iostat=ierr)
   if (ierr /= 0) then
      write(6,*) "ERROR: Cannot open configuration file: ", trim(config_file)
      stop 1
   endif
   read(11,*) max_itr
   read(11,*) bounds%write
   read(11,*) ntemp
   read(11,*) temp_fact
   allocate(Tstar(ntemp))
   
   do ii=1,ntemp
      Tstar(ii) = temp_fact**(ii-1)
   enddo


   read(11,*) bounds%nthread
   read(11,*) iseed


   bounds%npar = 1
   allocate(bounds%min_par(bounds%npar),&
            bounds%max_par(bounds%npar),&
            bounds%sig_par(bounds%npar))

   allocate(bounds%min_err(3),&
            bounds%max_err(3),&
            bounds%sig_err(3))

   read(11,*) bounds%min_par(1), bounds%max_par(1), bounds%sig_par(1)  

   read(11,*) bounds%err_type
   read(11,*) bounds%min_err(1), bounds%max_err(1), bounds%sig_err(1)  
   read(11,*) bounds%min_err(2), bounds%max_err(2), bounds%sig_err(2)  
   read(11,*) bounds%min_err(3), bounds%max_err(3), bounds%sig_err(3)  

   read(11,*) bounds%min_move,   bounds%max_move,   bounds%sig_move
   read(11,*) bounds%min_nodes, bounds%max_nodes

   read(11,"(A)") topo_file
   read(11,*) bounds%gridspace
   call get_grid_size(topo_file,bounds%nx,bounds%ny)
   

   bounds%nz = 1
   
   allocate(bounds%ice(bounds%nx,bounds%ny),&
            bounds%water(bounds%nx,bounds%ny),&
            bounds%earth(bounds%nx,bounds%ny),&
            bounds%igrid(bounds%nx,bounds%ny,2))

   call get_grid(bounds%nx,bounds%ny,topo_file,bounds%ice,bounds%water,bounds%earth,bounds%igrid)
   
   bounds%ndataset = 1

   read(11,"(A)") data_directory
   read(11,*) bounds%npath
   read(11,*) bounds%nfreq 
   if (bounds%max_nodes > bounds%nfreq*bounds%ny) then
      write(6,*) "ERROR: Maximum node count exceeds the number of unique model-grid locations."
      stop 1
   endif
   allocate(bounds%mean_data(bounds%nfreq))


   read(11,*) cutoff
   results_directory = "results"
   read(11,'(A)',iostat=ierr) results_directory
   if (ierr /= 0 .or. len_trim(results_directory) == 0) results_directory = "results"

   close(11)


   ndat_total = 0
   bounds%max_npath = bounds%npath
   allocate(observed(bounds%max_npath))
   allocate(bounds%forward_mask(bounds%nx,bounds%ny))

   bounds%forward_mask = 0

   do ipath=1,bounds%npath
      allocate(observed(ipath)%pl_weights(bounds%nx*bounds%ny),&
               observed(ipath)%pl_index(bounds%nx*bounds%ny) )
      allocate(observed(ipath)%freqs(bounds%nfreq),&
         observed(ipath)%vels(bounds%nfreq),&
         observed(ipath)%err(bounds%nfreq))
   enddo


   call read_paths(bounds%nfreq,bounds%freqs,bounds%nx,bounds%ny,&
                bounds%npath,observed,data_directory,bounds%igrid)
   

   call build_forward_mask(bounds,observed)

   do ipath=1,bounds%npath
      do ifreq=1,observed(ipath)%nfreq
         if (observed(ipath)%vels(ifreq) > 0.0) ndat_total = ndat_total + 1
      enddo
   enddo

   bounds%ndata = ndat_total

   write(6,*) 
   write(6,"(I6,A)") bounds%ndata, " total data points in inversion..."
   write(6,*)

   if (bounds%ndata .eq. 0) then
      write(6,*) "ERROR: no data at this period"
      stop
   endif

   call update_mean_data(bounds,observed)


   allocate(current(ntemp))

   do itemp=1,ntemp

      allocate(current(itemp)%sigma_par(3))
      allocate(current(itemp)%background(bounds%nfreq))
      allocate(current(itemp)%par(bounds%npar,bounds%max_nodes),&
               current(itemp)%index(bounds%max_nodes,2),&
               current(itemp)%predicted(bounds%nx*bounds%ny,bounds%nfreq),&
               current(itemp)%forward_mask(bounds%nx,bounds%ny),&
               current(itemp)%residuals(bounds%max_npath,bounds%nfreq,3))

      current(itemp)%attempt    = 0.0
      current(itemp)%success    = 0.0
      current(itemp)%predicted  = 0.0

   enddo


   CALL SYSTEM_CLOCK(count1, count_rate, count_max)
   bounds%forward_time = 0.0
   bounds%misfit_time = 0.0


   write(6,*) "Searching for Random Starting Models..."   

   do itemp=1,ntemp
      start_try = 1
	   do    
         
         current(itemp)%predicted = 0.0
         current(itemp)%par = 0.0
         current(itemp)%index = 0

         current(itemp)%nodes = ceiling(ran1(iseed)*(bounds%max_nodes-bounds%min_nodes)) + &
                                bounds%min_nodes

         if (current(itemp)%nodes .lt. 4) then
            write(6,*) 'Min nodes must be greater than 4'
            stop 
         endif

         current(itemp)%background = bounds%mean_data

         do inode = 1, current(itemp)%nodes

            do 

               ix = ceiling(ran1(iseed)*bounds%nfreq)
               iy = ceiling(ran1(iseed)*bounds%ny)

               index_flag = 0
               if (inode .gt. 1) then 
                  do inode2 = 1, inode

                     if ( (ix .eq. current(itemp)%index(inode2,1)) .and. &
                          (iy .eq. current(itemp)%index(inode2,2)) ) then

                        index_flag = 1

                     endif

                  enddo  
               endif    

               if (index_flag .eq. 0) then
                  exit
               endif

            enddo

            current(itemp)%par(1,inode) = 0

            do ifreq = 1, bounds%nfreq
               current(itemp)%par(1,inode) = current(itemp)%par(1,inode) + bounds%mean_data(ifreq)
            enddo

            current(itemp)%par(1,inode) = current(itemp)%par(1,inode) / bounds%nfreq

            current(itemp)%index(inode,1) = ix
            current(itemp)%index(inode,2) = iy

         enddo


         if (bounds%err_type .eq. 0) then
            current(itemp)%sigma_par(1) = 0.0
            current(itemp)%sigma_par(2) = ran1(iseed)*(bounds%max_err(2)-bounds%min_err(2)) + bounds%min_err(2)
            current(itemp)%sigma_par(3) = 0.0           
         else
            current(itemp)%sigma_par(1) = 0.0
            current(itemp)%sigma_par(2) = 0.0     
            current(itemp)%sigma_par(3) = 0.0           

         endif



         ierr = 0
         call forward_calc(current(itemp),bounds,observed,iseed,ierr,1)

	      if ((ierr == 0)) then
            write(6,"(F5.1,F15.1,I6)") Tstar(itemp),current(itemp)%misfit,start_try
            exit
	      endif
         start_try = start_try + 1
	   enddo
   enddo

   CALL SYSTEM_CLOCK(count2, count_rate, count_max)

   write(6,*) " "
   write(6,'(A,F12.5,A)') "Time = ",real(real(count2-count1)/count_rate), " seconds total"
   write(6,'(A,F12.5,A)') "Time = ",bounds%forward_time, " seconds total of forward modelling"
   write(6,'(A,F12.5,A)') "Time = ",bounds%misfit_time, " seconds total of calculating misfit"

   write(6,*) " "
   write(6,*) "Starting inversion..."
   write(6,*) " "


   write(misfit_file,'(A)') trim(results_directory) // '/misfit.out'
   write(model_file,'(A)') trim(results_directory) // '/model.out'
   write(par_file,'(A)') trim(results_directory) // '/par.out'
   write(index_file,'(A)') trim(results_directory) // '/index.out'
   write(residual_file,'(A)') trim(results_directory) // '/residual.out'


   open(unit=77,file=trim(misfit_file),status='replace',form='formatted') 
   open(unit=66,file=trim(model_file),status='replace',form='unformatted')
   open(unit=55,file=trim(par_file),status='replace',form='unformatted')
   open(unit=44,file=trim(index_file),status='replace',form='unformatted')
   open(unit=33,file=trim(residual_file),status='replace',form='unformatted')


   allocate(chain_seeds(ntemp))
   call get_chain_seeds(iseed,ntemp,chain_seeds)

   itr = 1
   bounds%itr = 1
   do while (itr .lt. max_itr)

      CALL OMP_SET_NUM_THREADS(bounds%nthread)
!$OMP PARALLEL DEFAULT(NONE), SHARED(current,bounds,observed,Tstar,chain_seeds,ntemp,itr), &
!$OMP PRIVATE(itemp)

!$OMP DO

      do itemp=1,ntemp 

         call perturb_one(current(itemp),bounds,observed,Tstar(itemp),chain_seeds(itemp))  
         call move(current(itemp),bounds,observed,Tstar(itemp),chain_seeds(itemp))

         select case(ceiling(ran1(chain_seeds(itemp))*2))
            case(1)
               call birth(current(itemp),bounds,observed,Tstar(itemp),chain_seeds(itemp))   

            case(2)
               call death(current(itemp),bounds,observed,Tstar(itemp),chain_seeds(itemp))
         end select
         
         if (mod(itr,1) == 0) then
            call perturb_sigma(current(itemp),bounds,observed,Tstar(itemp),chain_seeds(itemp))
         endif

      enddo

!$OMP END DO 
!$OMP END PARALLEL


      if (mod(itr,200) == 0) then
         write(6,*) " "
         write(6,*) "Iteration  |   Temp  |    Misfit    | Nodes  |",&
         " sigma1 | sigma2 | sigma3 |  Pert  | Birth  | Death  |  Move  |", &
         "  Swap  | Sigma  | Fail"

         do itemp = 1,ntemp
            write(6,"(I10,F10.3,F13.3,I12,10F9.4)") &
                                      itr, &
                                      Tstar(itemp), &
                                      current(itemp)%misfit, &
                                      current(itemp)%nodes, &
                                      current(itemp)%sigma_par(1), &
                                      current(itemp)%sigma_par(2), &
                                      current(itemp)%sigma_par(3), &
                                     (current(itemp)%success(1)/current(itemp)%attempt(1)), &
                                     (current(itemp)%success(2)/current(itemp)%attempt(2)), &
                                     (current(itemp)%success(3)/current(itemp)%attempt(3)), &
                                     (current(itemp)%success(4)/current(itemp)%attempt(4)), &
                                     (current(itemp)%success(6)/current(itemp)%attempt(6)),&
                                     (current(itemp)%success(8)/current(itemp)%attempt(8)),&
                                     (current(itemp)%success(5)/current(itemp)%attempt(5))

         enddo
      endif

      if (mod(itr,bounds%write) == 0) then

         itemp = 1
         do ifreq = 1, bounds%nfreq
            call grid_interpolate_gv(current(itemp),bounds,iseed,ierr,0, ifreq)
         enddo
         write(77,*) current(itemp)%misfit, current(itemp)%nodes, current(itemp)%sigma_par(1), &
                                                                  current(itemp)%sigma_par(2), &
                                                                  current(itemp)%sigma_par(3)
         write(66) 1./current(itemp)%predicted
         write(55) current(itemp)%par 
         write(44) current(itemp)%index 
         write(33) current(itemp)%residuals

      endif

      if (mod(itr,2) == 0) then
         call tswap(current,bounds,ntemp,iseed,Tstar,1)
      endif

      itr = itr + 1
      bounds%itr = itr

   enddo

   close(77)
   close(66)
   close(55)
   close(44)
   close(33)

end program tomo

subroutine forward_calc(current,bounds,observed,iseed,errout,update)
      use Mod_Env
      implicit none
      integer errout, update
      type(model)                         :: current
      type(Mbounds)                       :: bounds
      type(dispersion_path)               :: observed(bounds%max_npath)

      integer ii ,ix,iy,isamp,itest,iseed,ifreq
      real lppd, sigma_prod
      integer*8 count1, count2, count_rate, count_max

      if (update == 1) then
         do ifreq=1, bounds%nfreq
            call grid_interpolate_gv(current,bounds,iseed,errout,1,ifreq)
         enddo
      endif

      if (errout .ne. 0) then  
         lppd = huge(lppd)
         current%misfit = lppd
         return
      endif


      lppd = 0.0
      sigma_prod = 0.0
      CALL SYSTEM_CLOCK(count1, count_rate, count_max)
      do ifreq = 1, bounds%nfreq

         call misfit_calc(current,bounds,observed,lppd,sigma_prod,errout,ifreq)
      
      enddo
      CALL SYSTEM_CLOCK(count2, count_rate, count_max)
      bounds%misfit_time = bounds%misfit_time + real(real(count2-count1)/count_rate)

      if (errout .eq. 1) then
         lppd = huge(lppd)
         current%misfit = lppd
         return
      endif

      current%misfit = lppd
      current%sigma_prod = sigma_prod

      errout = 0
         
   end subroutine forward_calc
   subroutine grid_interpolate_gv(current,bounds, iseed, error, mask, ifreq)
      use Mod_Env    
      implicit none
 
      type(model)                         :: current
      type(Mbounds)                       :: bounds  

      logical mk(current%nodes)

      integer iseed, mask, index, isort, ix, iy, ifreq, inode

      integer*8 count1, count2, count_rate, count_max

      integer error

      real distances(current%nodes)

      CALL SYSTEM_CLOCK(count1, count_rate, count_max)

      mk = .true.

      do index = 1, bounds%nx*bounds%ny

         distances = 0.0
         ix = (index-1)/bounds%ny + 1
         iy = index - (ix-1)*bounds%ny 

         if ( (bounds%forward_mask(ix,iy) .eq. 0) .and. (mask .eq. 1) ) cycle

         do inode = 1, current%nodes

            distances(inode) = (real(iy - current%index(inode,2))/real(bounds%ny))**2. + &
            (real(ifreq - current%index(inode,1))/real(bounds%nfreq))**2.

         enddo

         isort = MINLOC(distances,1,mk)
         current%predicted(index,ifreq) = 1./current%par(1,isort)

      enddo

      CALL SYSTEM_CLOCK(count2, count_rate, count_max)
      bounds%forward_time = bounds%forward_time + real(real(count2-count1)/count_rate)

   end subroutine
   subroutine misfit_calc(current,bounds,observed,lppd,sigma_prod,errout,ifreq)
      use Mod_Env
      implicit none
      integer errout,idataset
      real lppd

      type(model)                         :: current
      type(Mbounds)                       :: bounds   
      type(dispersion_path)               :: observed(bounds%max_npath)

      integer ipath, ifreq, ix, iy, ii, ndata, ndata_temp
      real travel_time, lppd_sum
      real lppd_temp,resid,sum_weight,velocity

      real sigma_prod, sigma_prod_temp, sigma, sigma_prod_sum


      real AA, BB, mag, theta, theta_diff
      real AA2, BB2, mag2, theta2


      ndata = 0
      lppd_sum = 0.0
      sigma_prod_sum = 0.0

      lppd_temp = 0.0
      sigma_prod_temp = 0.0
      ndata_temp = 0

      if (bounds%err_type .eq. 0) then

         do ipath = 1,bounds%npath

            if (observed(ipath)%vels(ifreq) < 0.) then
               cycle
            endif

            travel_time = 0.0
            do ii = 1,observed(ipath)%nnz
               travel_time = travel_time + observed(ipath)%pl_weights(ii)*current%predicted( observed(ipath)%pl_index(ii),ifreq ) 
            enddo

            resid = ( observed(ipath)%vels(ifreq) - travel_time )
            
            sigma = current%sigma_par(2) + &
                    current%sigma_par(1)*observed(ipath)%sum_weight + &
                    current%sigma_par(3)*observed(ipath)%freqs(ifreq)
            
            lppd_temp = lppd_temp + (abs(resid)/sigma)
            sigma_prod_temp = sigma_prod_temp + log(1./(2*sigma)) 

            current%residuals(ipath,ifreq,1) = travel_time
            current%residuals(ipath,ifreq,2) = observed(ipath)%vels(ifreq)
            current%residuals(ipath,ifreq,3) = resid/sigma
            ndata_temp = ndata_temp + 1      

         enddo

      else

         do ipath = 1,bounds%npath

            if (observed(ipath)%vels(ifreq) < 0.) then
               cycle
            endif

            travel_time = 0.0
            do ii = 1,observed(ipath)%nnz
               travel_time = travel_time + observed(ipath)%pl_weights(ii)*current%predicted( observed(ipath)%pl_index(ii),ifreq ) 
            enddo

            resid = ( observed(ipath)%vels(ifreq) - travel_time )
            
            sigma = observed(ipath)%err(ifreq)

            lppd_temp = lppd_temp + (abs(resid)/sigma)
            sigma_prod_temp = sigma_prod_temp + log(1./(2*sigma)) 

            current%residuals(ipath,ifreq,1) = travel_time
            current%residuals(ipath,ifreq,2) = observed(ipath)%vels(ifreq)
            current%residuals(ipath,ifreq,3) = resid/sigma
            ndata_temp = ndata_temp + 1      

         enddo

      endif 

      lppd_sum = lppd_sum + lppd_temp 

      ndata = ndata + ndata_temp 

      sigma_prod_sum = sigma_prod_sum + sigma_prod_temp 

      lppd = lppd + lppd_sum

      sigma_prod = sigma_prod + sigma_prod_sum

      errout = 0

   end subroutine
   subroutine perturb_one(current,bounds,observed,Tstar,iseed)      
      use Mod_Env
      implicit none

      integer ii, jj, kk, errout, ndataset, npath, case
      integer iseed
      real Gasdev,ran1,prior,Cauchy,ratio,ratio2,ratio3,gauss1,gauss2, prob1, sig_scale

      integer ix, iy, iz, index, inode, ipar
      integer ispreadx, ispready, ispreadz
      real Tstar, temp_par, temp_par2, par_diff, lppd
      real temp_sig, temp_min, temp_max

      type(model)                          :: current
      type(model)                          :: proposed1
      type(model)                          :: proposed2

      type(Mbounds)                        :: bounds
      type(dispersion_path)                :: observed(bounds%max_npath)

      integer*8 count1, count2, count_rate, count_max

      current%attempt(1) = current%attempt(1) + 1
      
      inode = ceiling(ran1(iseed)*current%nodes)

      ipar = 1

      proposed1 = current 


      call draw_new_par(current%par(ipar,inode),&
                        bounds%sig_par(ipar),&
                        bounds%min_par(ipar),&
                        bounds%max_par(ipar),iseed,1.0,&
                        temp_par)

      proposed1%par(ipar,inode) = temp_par
   
      if ( current%par(ipar,inode) .eq. proposed1%par(ipar,inode) ) then
         return
      endif

      errout = 0
      call forward_calc(proposed1,bounds,observed,iseed,errout,1)
      current%attempt(5) = current%attempt(5) + 1       
      if (errout .eq. 1) then
         current%success(5) = current%success(5) + 1
         return
      endif  

      ratio = exp( (current%misfit - proposed1%misfit)*(1./Tstar) )

      if (ipar /= 1) then
         ratio = ratio*exp( (1./(2.*(1.0*bounds%sig_par(ipar))**2.))*( current%par(ipar,inode)**2. - temp_par**2. ))
      endif


      if (ran1(iseed) .lt. ratio) then
         current%par                  = proposed1%par
         current%misfit               = proposed1%misfit
         current%predicted            = proposed1%predicted

         current%sigma_par            = proposed1%sigma_par

         current%residuals            = proposed1%residuals

         current%success(1)           = current%success(1) + 1

      endif

   end subroutine
   subroutine birth(current,bounds,observed,Tstar,iseed)      
      use Mod_Env
      implicit none

      integer ii, jj, kk, errout, ndataset, npath
      integer iseed
      real Gasdev,ran1,prior,Cauchy,ratio,ratio2,ratio3,gauss1,gauss2,prob1

      integer ix, iy, iz, index, inode, index_flag, ipar
      integer ispreadx, ispready, ispreadz
      real Tstar, temp_par, temp_par2, par_diff, lppd
      real temp_sig, temp_min, temp_max

      type(model)                          :: current
      type(model)                          :: proposed1
      type(model)                          :: proposed2

      type(Mbounds)                        :: bounds
      type(dispersion_path)                :: observed(bounds%max_npath)

      integer*8 count1, count2, count_rate, count_max

      if (current%nodes .eq. bounds%max_nodes) return 

      current%attempt(2) = current%attempt(2) + 1

      proposed1 = current 

      proposed1%nodes = proposed1%nodes + 1

      ix = ceiling(ran1(iseed)*bounds%nfreq)
      iy = ceiling(ran1(iseed)*bounds%ny)

      index_flag = 0
      do inode = 1, current%nodes

         if ( (ix .eq. current%index(inode,1)) .and. &
              (iy .eq. current%index(inode,2)) ) then

            index_flag = 1

         endif

      enddo

      if (index_flag .eq. 0) then

         proposed1%par(1,proposed1%nodes) = (bounds%max_par(1) - bounds%min_par(1))*ran1(iseed) + bounds%min_par(1)
    
         proposed1%index(proposed1%nodes,1) = ix
         proposed1%index(proposed1%nodes,2) = iy


         errout = 0
         call forward_calc(proposed1,bounds,observed,iseed,errout,1)
         current%attempt(5) = current%attempt(5) + 1       
         if (errout .eq. 1) then
            current%success(5) = current%success(5) + 1
            return
         endif  

         ratio = exp( (current%misfit - proposed1%misfit)*(1./Tstar) )

         ratio = ratio*real(current%nodes)/real(proposed1%nodes)

         if (ran1(iseed) .lt. ratio) then

            current%par                  = proposed1%par
            current%misfit               = proposed1%misfit
            current%predicted            = proposed1%predicted

            current%sigma_par            = proposed1%sigma_par

            current%residuals            = proposed1%residuals

            current%nodes                = proposed1%nodes
            current%index                = proposed1%index

            current%success(2)           = current%success(2) + 1

         endif

      endif


   end subroutine
   subroutine death(current,bounds,observed,Tstar,iseed)      
      use Mod_Env
      implicit none

      integer ii, jj, kk, errout, ndataset, npath
      integer iseed
      real Gasdev,ran1,prior,Cauchy,ratio,ratio2,ratio3,gauss1,gauss2,prob1

      integer ix, iy, iz, index, inode, index_flag, ipar
      integer ispreadx, ispready, ispreadz
      real Tstar, temp_par, temp_par2, par_diff, lppd
      real temp_sig, temp_min, temp_max

      type(model)                          :: current
      type(model)                          :: proposed1
      type(model)                          :: proposed2

      type(Mbounds)                        :: bounds
      type(dispersion_path)                :: observed(bounds%max_npath)

      integer*8 count1, count2, count_rate, count_max

      if (current%nodes .eq. bounds%min_nodes) return 


      current%attempt(3) = current%attempt(3) + 1

      proposed1 = current 

      proposed1%nodes = proposed1%nodes - 1

      inode = ceiling(ran1(iseed)*current%nodes)

      proposed1%par(1,inode) = proposed1%par(1,current%nodes)
            
      proposed1%index(inode,1) = proposed1%index(current%nodes,1)
      proposed1%index(inode,2) = proposed1%index(current%nodes,2)

      errout = 0
      call forward_calc(proposed1,bounds,observed,iseed,errout,1)
      current%attempt(5) = current%attempt(5) + 1       
      if (errout .eq. 1) then
         current%success(5) = current%success(5) + 1
         return
      endif  

      ratio = exp( (current%misfit - proposed1%misfit)*(1./Tstar) )

      ratio = ratio*real(current%nodes)/real(proposed1%nodes)

      if (ran1(iseed) .lt. ratio) then
         
         current%par                  = proposed1%par
         current%misfit               = proposed1%misfit
         current%predicted            = proposed1%predicted

         current%sigma_par            = proposed1%sigma_par


         current%residuals            = proposed1%residuals

         current%nodes                = proposed1%nodes
         current%index                = proposed1%index

         current%success(3)           = current%success(3) + 1

      endif

   end subroutine
   subroutine move(current,bounds,observed,Tstar,iseed)      
      use Mod_Env
      implicit none

      integer ii, jj, kk, errout, ndataset, npath
      integer iseed
      real Gasdev,ran1,prior,Cauchy,ratio,ratio2,ratio3,gauss1,gauss2,prob1

      integer ix, iy, iz, index, inode, index_flag, dist, dir, ipar
      integer ispreadx, ispready, ispreadz, in
      real Tstar, temp_par, temp_par2, par_diff, lppd
      real temp_sig, temp_min, temp_max

      type(model)                          :: current
      type(model)                          :: proposed1
      type(model)                          :: proposed2

      type(Mbounds)                        :: bounds
      type(dispersion_path)                :: observed(bounds%max_npath)

      integer*8 count1, count2, count_rate, count_max

      current%attempt(4) = current%attempt(4) + 1

      proposed1 = current 

      inode = ceiling(ran1(iseed)*current%nodes)

      do dir = 1,2

         call draw_new_par(0.0,&
                  bounds%sig_move,&
                  bounds%min_move,&
                  bounds%max_move,iseed,1.0,&
                  temp_par)

         dist = floor(temp_par)   

         select case(ceiling(ran1(iseed)*2))
            case(1)
               proposed1%index(inode,dir) = proposed1%index(inode,dir) + dist

            case(2)
               proposed1%index(inode,dir) = proposed1%index(inode,dir) - dist
         end select

      enddo


      index_flag = 0
      do in = 1, current%nodes

         if ( (proposed1%index(inode,1) .eq. current%index(in,1)) .and. &
              (proposed1%index(inode,2) .eq. current%index(in,2)) ) then

            index_flag = 1

         endif

      enddo


      if ( ( (proposed1%index(inode,1) .gt. 0) .and. (proposed1%index(inode,1) .le. bounds%nfreq) ) .and. &
           ( (proposed1%index(inode,2) .gt. 0) .and. (proposed1%index(inode,2) .le. bounds%ny) ) .and. &
           (index_flag .eq. 0) ) then

         errout = 0
         call forward_calc(proposed1,bounds,observed,iseed,errout,1)
         current%attempt(5) = current%attempt(5) + 1       
         if (errout .eq. 1) then
            current%success(5) = current%success(5) + 1
            return
         endif  

         ratio = exp( (current%misfit - proposed1%misfit)*(1./Tstar) ) 

         if (ran1(iseed) .lt. ratio) then

            current%misfit               = proposed1%misfit
            current%predicted            = proposed1%predicted

            current%sigma_par            = proposed1%sigma_par


            current%residuals            = proposed1%residuals

            current%index                = proposed1%index

            current%success(4)           = current%success(4) + 1

         endif


      endif
   

   end subroutine
   subroutine tswap(current,bounds,nT,iseed,Tstar,group)
      use Mod_Env
      implicit none

      integer ii, first, second, group
      integer iseed, nT
      real ran1, ratio
      real Tstar(nT)

      type(model), dimension(nT)           :: current
      type(model)                          :: holder
      type(Mbounds)                        :: bounds


      first  = ceiling(ran1(iseed)*nT) 
      second = ceiling(ran1(iseed)*nT) 

      if (first .ne. second) then
            
            ratio = exp( ( current(second)%sigma_prod - current(first)%sigma_prod + &
                           current(first)%misfit      - current(second)%misfit )* &
                          ( (1./Tstar(first)) - (1./Tstar(second)) ) )


            if (ran1(iseed) .lt. ratio) then
                 holder          = current(first)
                 current(first)  = current(second)
                 current(second) = holder

                 holder%attempt          = current(first)%attempt
                 holder%success          = current(first)%success
                 current(first)%attempt  = current(second)%attempt
                 current(first)%success  = current(second)%success
                 current(second)%attempt = holder%attempt
                 current(second)%success = holder%success

                 current(first)%success(6)  = current(first)%success(6) + 1
                 current(second)%success(6) = current(second)%success(6) + 1
            endif
            current(first)%attempt(6) = current(first)%attempt(6) + 1
            current(second)%attempt(6) = current(second)%attempt(6) + 1
      endif

   end subroutine    
   subroutine perturb_sigma(current,bounds,observed,Tstar,iseed)      
      use Mod_Env
      implicit none

      integer ii, jj, kk, errout, ndataset, npath, ifreq
      integer iseed
      real Gasdev,ran1,prior,Cauchy,ratio,ratio2,ratio3,gauss1,gauss2, prob1, sig_scale

      integer ix, iy, iz, index, inode, ipar
      integer ispreadx, ispready, ispreadz
      real Tstar, temp_par, temp_par2, par_diff, lppd
      real temp_sig, temp_min, temp_max, prop_rat

      type(model)                          :: current
      type(model)                          :: proposed1

      type(Mbounds)                        :: bounds
      type(dispersion_path)                :: observed(bounds%max_npath)

      current%attempt(8) = current%attempt(8) + 1

      proposed1 = current 


      ipar = ceiling(ran1(iseed)*3)

      call draw_new_par(current%sigma_par(ipar),&
                              bounds%sig_err(ipar),&
                              bounds%min_err(ipar),&
                              bounds%max_err(ipar),iseed,1.0,&
                              temp_par)

      proposed1%sigma_par(ipar) = temp_par



      errout = 0
      call forward_calc(proposed1,bounds,observed,iseed,errout,0)
      current%attempt(5) = current%attempt(5) + 1       
      if (errout .eq. 1) then
         current%success(5) = current%success(5) + 1
         return
      endif  

      ratio = exp( (proposed1%sigma_prod - current%sigma_prod + current%misfit - proposed1%misfit)*(1./Tstar) )




      if (ran1(iseed) .lt. ratio) then

         current%sigma_par            = proposed1%sigma_par
         current%sigma_prod           = proposed1%sigma_prod
         current%misfit               = proposed1%misfit
         current%predicted            = proposed1%predicted

         current%residuals            = proposed1%residuals


         current%success(8)           = current%success(8) + 1

      endif

   end subroutine





