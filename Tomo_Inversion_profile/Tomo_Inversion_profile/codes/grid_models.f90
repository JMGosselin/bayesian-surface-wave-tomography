! Summarizes inversion outputs on the model grid.
! Reference: https://doi.org/10.26443/seismica.v5i2.3245

program grid
   use Mod_Env
   use omp_lib
   implicit none
   integer synth, ndepth_int, max_itr, reason, iperiod
   integer iseed, verbose, ntemp, itemp, istep, cutoff
   real, dimension(:), allocatable :: Tstar
   real, dimension(:), allocatable :: depth_int_min, depth_int_max, depth_int_d
   character(LEN=512) :: data_directory, topo_file, config_file, results_directory
   character(LEN=20) :: buffer
   character(LEN=512) :: misfit_file, model_file, par_file, index_file, residual_file
   character(LEN=512) :: grid_model_file
   character(LEN=100) :: eq_term_file, eq_term_out
   type(Mbounds) :: bounds
   type(dispersion_path), dimension(:), allocatable :: observed
   type(model), dimension(:), allocatable :: current
   real, dimension(:,:), allocatable :: cm
   real, dimension(:), allocatable :: W
   real, dimension(:), allocatable :: vel_hist
   integer, dimension(:,:,:), allocatable :: model_hist
   integer ii, jj, ipath, ierr, start_try, inode, dummy, cm_n
   integer ix, iy, iz, ipar, itr, ndat_total, iminx, iminy
   real ran1, temp_fact, min_range, range, xscale, yscale, dummyr, imean
   real start, finish, ishift1, ishift2, moho
   real x_basis, y_basis, z_basis
   real x_offset, y_offset, z_offset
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
   allocate(bounds%mean_data(bounds%nfreq))


   read(11,*) cutoff
   results_directory = "results"
   read(11,'(A)',iostat=ierr) results_directory
   if (ierr /= 0 .or. len_trim(results_directory) == 0) results_directory = "results"

   close(11)



   bounds%max_npath = bounds%npath
   allocate(observed(bounds%max_npath))
   allocate(bounds%forward_mask(bounds%nx,bounds%ny))

   do ipath=1,bounds%npath
      allocate(observed(ipath)%pl_weights(bounds%nx*bounds%ny),&
               observed(ipath)%pl_index(bounds%nx*bounds%ny) )
      allocate(observed(ipath)%freqs(bounds%nfreq),&
         observed(ipath)%vels(bounds%nfreq),&
         observed(ipath)%err(bounds%nfreq))
   enddo



   allocate(current(4))

   do itemp=1,4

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


   allocate( vel_hist(200), model_hist(bounds%nx,bounds%ny,200) )

   call linspace(bounds%min_par(1),bounds%max_par(1),200,vel_hist)

   model_hist = 0

   write(misfit_file,'(A)') trim(results_directory) // '/misfit.out'
   write(model_file,'(A)') trim(results_directory) // '/model.out'
   write(index_file,'(A)') trim(results_directory) // '/index.out'
   write(residual_file,'(A)') trim(results_directory) // '/residual.out'

   open(unit=77,file=trim(misfit_file),form='formatted') 
   open(unit=66,file=trim(model_file),form='unformatted')
   open(unit=44,file=trim(index_file),form='unformatted')
   open(unit=33,file=trim(residual_file),form='unformatted')

   write(6,*) " "
   write(6,*) "Reading ... ",model_file 
   write(6,*) " "

   itr = 1
   imean = 0.0
   do 

      read(66,iostat=reason) current(1)%predicted 
      if (reason < 0) exit

      read(33,iostat=reason) current(1)%residuals
      if (reason < 0) exit

      read(77,*,iostat=reason) current(1)%misfit, current(1)%nodes, current(1)%sigma_par(1), &
                                                                    current(1)%sigma_par(2), &
                                                                    current(1)%sigma_par(3)
      if (reason < 0) exit

      read(44,iostat=reason) current(1)%index 
      if (reason < 0) exit

      if ( (itr .gt. cutoff) ) then      

         imean = imean+1.0

         if (imean .eq. 1.) then
            current(2)%predicted = current(1)%predicted
            current(2)%residuals = current(1)%residuals
         else
            current(2)%predicted = ( (imean-1.)*current(2)%predicted + current(1)%predicted )/(imean)
            current(2)%residuals = ( (imean-1.)*current(2)%residuals + current(1)%residuals )/(imean)
         endif

         if (imean .eq. 1.) then
            current(4) = current(1) 
         else
            if (current(1)%misfit .lt. current(4)%misfit) then
               current(4) = current(1)
            endif
         endif

      endif

      write(6,*) itr
      itr = itr + 1

   enddo

   close(66)
   close(77)
   close(44)
   close(33)
   open(unit=66,file=trim(model_file),form='unformatted')
   open(unit=33,file=trim(residual_file),form='unformatted')

   write(6,*) " "
   write(6,*) "Computing standard deviations ... " 
   write(6,*) " "

   itr = 1
   imean = 0.0
   do 

      read(66,iostat=reason) current(1)%predicted 
      if (reason < 0) exit
      read(33,iostat=reason) current(1)%residuals
      if (reason < 0) exit

      if ( (itr .gt. cutoff) ) then      

         imean = imean+1.0

         current(3)%predicted = ( (imean-1.)*current(3)%predicted + (current(1)%predicted - current(2)%predicted)**2 )/(imean)
         current(3)%residuals = ( (imean-1.)*current(3)%residuals + (current(1)%residuals - current(2)%residuals)**2 )/(imean)

      endif

      itr = itr + 1

   enddo

   close(66)
   close(33)





   write(grid_model_file,'(A)') trim(results_directory) // '/grid_model.out'


   open(unit=66,file=trim(grid_model_file),status='replace',form='formatted')

   write(66,*) bounds%nfreq, bounds%ny

   do ix = 1, bounds%nfreq
      do iy = 1, bounds%ny

         write(66,*) current(2)%predicted(iy,ix), sqrt( current(3)%predicted(iy,ix) )

      enddo
   enddo

   close(66)

   write(grid_model_file,'(A)') trim(results_directory) // '/residuals_model.out'

   open(unit=66,file=trim(grid_model_file),status='replace',form='formatted')

   do ix = 1, bounds%npath
      write(66,*) current(4)%residuals(ix,:,3), sqrt( current(3)%residuals(ix,:,3) )
   enddo

   close(66)

   write(grid_model_file,'(A)') trim(results_directory) // '/travel_time.out'

   open(unit=66,file=trim(grid_model_file),status='replace',form='formatted')

   do ix = 1, bounds%npath
      write(66,*) current(4)%residuals(ix,:,1), sqrt( current(3)%residuals(ix,:,1) )
   enddo

   close(66)

   write(grid_model_file,'(A)') trim(results_directory) // '/observed_travel_time.out'

   open(unit=66,file=trim(grid_model_file),status='replace',form='formatted')

   do ix = 1, bounds%npath
      write(66,*) current(4)%residuals(ix,:,2)
   enddo

   close(66)

end program grid







