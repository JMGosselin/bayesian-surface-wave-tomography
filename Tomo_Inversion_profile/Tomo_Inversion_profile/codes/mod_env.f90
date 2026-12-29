! Defines the model and inversion environment data types.
! Reference: https://doi.org/10.26443/seismica.v5i2.3245
module Mod_Env 
      implicit none 

      type :: model 
            real                                   :: misfit
            integer                                :: nodes 
            real, dimension(:,:), allocatable      :: par
            integer, dimension(:,:), allocatable   :: index        
            real, dimension(:), allocatable      :: background

            real*8, dimension(10)                  :: attempt
            real*8, dimension(10)                  :: success
            real, dimension(:,:), allocatable      :: predicted
            
            real, dimension(:,:), allocatable      :: profiles
 
            integer, dimension(:,:), allocatable   :: forward_mask

            real, dimension(:,:,:), allocatable    :: residuals

            real, dimension(:  ), allocatable      :: sigma_par
            real                                   :: sigma_prod

      end type model

      type :: Mbounds
            integer                              :: npar  

            integer                              :: itr
            integer                              :: write 


            integer                              :: iperiod
            real                                 :: period  
            real,    dimension(:), allocatable   :: mean_data

            integer                              :: ndepth
            real,    dimension(:), allocatable   :: depths
            real,    dimension(:), allocatable   :: thickness 
            integer                              :: geopsy
            integer                              :: nmode
            integer                              :: group

            integer                              :: nx, ny, nz
            real                                 :: gridspace
            
            real, dimension(:,:), allocatable    :: water
            real, dimension(:,:), allocatable    :: ice
            real, dimension(:,:), allocatable    :: earth

            integer, dimension(:,:,:), allocatable :: igrid



            integer, dimension(:,:), allocatable :: forward_mask
            real                                 :: min_topo

            integer                              :: ndataset
            integer                              :: ndata
            integer                              :: npath
            integer                              :: nfreq
            real                                 :: freqs
            integer                              :: max_npath

            real                                 :: forward_time
            real                                 :: misfit_time
            integer                              :: nthread
            
            integer                              :: min_nodes
            integer                              :: max_nodes
            real, dimension(:),   allocatable    :: min_par
            real, dimension(:),   allocatable    :: max_par
            real, dimension(:),   allocatable    :: sig_par

            real, dimension(:),   allocatable    :: min_err
            real, dimension(:),   allocatable    :: max_err
            real, dimension(:),   allocatable    :: sig_err
            integer                              :: err_type

            real                                 :: min_move
            real                                 :: max_move
            real                                 :: sig_move


      end type Mbounds   

      type :: dispersion_path
            integer                              :: nfreq
            real, dimension(:),     allocatable  :: freqs
            real, dimension(:),     allocatable  :: vels
            real, dimension(:),     allocatable  :: err
            real,  dimension(:),     allocatable :: pl_weights
            integer, dimension(:),   allocatable :: pl_index
            integer                              :: nnz
            real                                 :: sum_weight

      end type dispersion_path

end module Mod_Env
