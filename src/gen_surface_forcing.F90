MODULE g_sbf
   !!===========================================================================
   !! Ocean forcing:
   !!===========================================================================
   !! History: 0.1 ! 07/2015 I. Kuznetsov
   !!
   !! WARNING: in getcoeffld;nc_readTimeGrid
   !!   module will flip data in infiles for lat from -90 to 90 (NCEP-DOE Reanalysis 2 standart)
   !!   if you are going to use other coordinates in input files, please rewrite getcoeffld and nc_readTimeGrid functions.
   !!! WARNING : for now reading only files were time counts in hours from 1800 year; nc_readTimeGrid ; done FOR NCEP data
   !!! WARNING : move time forward for dt/2 , last is a last+dt from last -1 ; nc_readTimeGrid ; done FOR NCEP data

   !! Description:
   !!   read and interpolate atmpospheric forcing on model grid,
   !!     or use constants from namelist each time step
   !!
   !!   first initialization before first time step
   !!     model will read namelist, made some checks and prepare first interpolation coeficients
   !!   during model time steping, each time step sb_do is calling
   !!     during run model check if there is a time to read new data and construct new interpolation coefients
   !!     and interpolate data for new time step
   !!
   !!   taux and tuay defined and allocated outside of this module, but will be changed in this module
   !!   qns - Downward Non Solar heat flux over the ocean defined here and changed here, to use it outside:
   !!   USE fv_sbc
   !!   emp - evaporation minus precipitation defined here and changed here, to use it outside:
   !!   USE fv_sbc
   !!
   !!   Only NetCDF format is supported!
   !!   we assume that all NetCDF files have identical grid and time variable
   !!
   !! public:
   !!   sbc_ini  -- initialization atmpospheric forcing
   !!   sbc_do   -- provide a sbc (surface boundary conditions) each time step
   !!
   USE iso_fortran_env, only: error_unit, real64
   USE MOD_MESH
   USE MOD_PARTIT
   use par_support_module, only: par_abort
   USE o_ARRAYS
   USE o_PARAM
   USE g_comm_auto
   USE g_support
   USE g_rotate_grid
   USE g_config, only: dummy, ClimateDataPath, ForcingDataPath, dt, flag_debug
   USE g_clock,  only: timeold, timenew, dayold, daynew, yearold, yearnew, cyearnew
   USE g_forcing_arrays,    only: runoff, chl
#if defined (__recom)
   use recom_config
   use recom_declarations, only: is_erosioninput, is_riverinput
#endif
   USE g_read_other_NetCDF, only: read_other_NetCDF, read_2ddata_on_grid_netcdf

   USE netcdf
   use io_redistribute, only: redist_scatter_type, redist_build_scatter, redist_scatter_r4, redist_scatter_p2p_r4, &
                              redist_p2p_xfer, redist_p2p_post, redist_p2p_complete
   use forcing_provider_netcdf_module, only: netcdf_reader_handle

   IMPLICIT NONE
   
   include 'netcdf.inc'

   public  sbc_ini  ! routine called before 1st time step (open files, read namelist,...)
   public  sbc_do   ! routine called each time step to provide a sbc fileds (wind,...)
#if defined (__recom)
   public  sbc_ini_recom
   public  sbc_do_recom ! routine called each time step to provide a sbc fileds for REcoM
   public  nm_hydrothermal_file, nm_hydrothermal_varname, make_clim_path
#endif
   public  sbc_end  ! routine called after last time step
   public  RUNOFF_MAPPER
   public  julday   ! get julian day from date
   public  atmdata
   public  i_totfl, i_xwind, i_ywind, i_xstre, i_ystre, i_humi, i_qsr, i_qlw, i_tair, i_prec, i_mslp, i_cloud, i_snow
   public  l_xwind, l_ywind, l_xstre, l_ystre, l_humi, l_qsr, l_qlw, l_tair, l_prec, l_mslp, l_cloud, l_snow
   private

   integer :: i_totfl = 12 ! total number of fluxes
   integer :: i_xwind = 1  ! index of 10m wind velocity (x-component) [m/s]
   integer :: i_ywind = 2  ! index of 10m wind velocity (y-component) [m/s]
   integer :: i_xstre = 3  ! index of surface wind stress (x-component) [N/m2]
   integer :: i_ystre = 4  ! index of surface wind stress (y-component) [N/m2]
   integer :: i_humi  = 5  ! index of specific humidity               [kg/kg]
   integer :: i_qsr   = 6  ! index of solar heat                      [W/m2]
   integer :: i_qlw   = 7  ! index of Long wave                       [W/m2]
   integer :: i_tair  = 8  ! index of 2m air temperature              [degK]
   integer :: i_prec  = 9  ! index of total precipitation (rain+snow) [Kg/m^2/s]
   integer :: i_mslp  = 10 ! index of mean sea level pressure         [Pascals]
   integer :: i_cloud = 11 ! index of mean sea level pressure         [0-1]
   integer :: i_snow  = 12 ! index of mean sea level pressure         [Kg/m^2/s]

   logical :: l_totfl = .false. 
   logical :: l_xwind = .false. 
   logical :: l_ywind = .false. 
   logical :: l_xstre = .false.
   logical :: l_ystre = .false.
   logical :: l_humi  = .false.
   logical :: l_qsr   = .false.
   logical :: l_qlw   = .false.
   logical :: l_tair  = .false.
   logical :: l_prec  = .false.
   logical :: l_mslp  = .false.
   logical :: l_cloud = .false.
   logical :: l_snow  = .false.

   character(10),           save   :: runoff_data_source   ='CORE2'
   character(len=MAX_PATH), save   :: nm_runoff_file       ='runoff.nc'

   character(10),           save   :: sss_data_source      ='CORE2'
   character(len=MAX_PATH), save   :: nm_sss_data_file     ='PHC2_salx.nc'

   character(10),           save   :: chl_data_source      ='None' ! 'Sweeney' Chlorophyll climatology Sweeney et al. 2005
   character(len=MAX_PATH), save   :: nm_chl_data_file     ='/work/ollie/dsidoren/input/forcing/Sweeney_2005.nc'
   real(wp),                save   :: chl_const            = 0.1

#if defined (__recom)
   character(10),           save   :: fe_data_source       ='Albani'
   character(len=MAX_PATH), save   :: nm_fe_data_file      ='DustClimMonthlyAlbani.nc'

   character(len=MAX_PATH), save   :: nm_aen_data_file     ='AeolianNitrogenDep.nc '

   character(len=MAX_PATH), save   :: nm_river_data_file   ='River.nc'
   character(len=MAX_PATH), save   :: nm_erosion_data_file ='Erosion.nc'

   character(len=MAX_PATH), save   :: nm_co2_data_file     ='MonthlyAtmCO2_gcb2021.nc'

   character(len=MAX_PATH), save   :: nm_sed_data_file     ='medusa_flux2fesom.nc'

   character(len=MAX_PATH), save   :: nm_hydrothermal_file    ='he3flux_DeVries_Holzer_2021.nc'
   character(len=MAX_PATH), save   :: nm_hydrothermal_varname ='he3flux'

#endif

   logical                         :: use_runoff_mapper = .false.               !runof mapper to be used in the coupled mode with IFS
   character(len=MAX_PATH), save   :: runoff_basins_file='runoff_basins.nc'     ! definition file for runoff basins
   real(wp)                        :: runoff_radius     =500000._WP             !smoothing radius for runoff mapper (in meters)
   type(sparse_matrix)             :: RUNOFF_MAPPER

   logical :: runoff_climatology =.false.

   ! Ocean-only forcing: use only ocean points from forcing data, extrapolate into land
   logical                         :: use_ocean_only_forcing = .false.
   character(len=MAX_PATH), save   :: nm_ocean_mask_file     = ''
   character(len=34),       save   :: nm_ocean_mask_var      = 'sftof'
   real(wp),                save   :: ocean_mask_threshold   = 90.0_WP  ! ocean where sftof > threshold (%)
   ! .true.: original land-fill sweeps instead of the replay (same result; reference for tests)
   logical,                 save   :: ocean_fill_reference   = .false.

   real(wp), allocatable, save, dimension(:), public     :: qns   ! downward non solar heat over the ocean [W/m2]
   real(wp), allocatable, save, dimension(:), public     :: qsr   ! downward solar heat over the ocean [W/m2]
   real(wp), allocatable, save, dimension(:), public     :: emp   ! evaporation minus precipitation        [kg/m2/s]
   real(4), allocatable, dimension(:,:),     private, save, target     :: sbcdata1_,sbcdata2_
!   real(wp), allocatable, save, dimension(:), public     :: qns_2   ! downward non solar heat over the ocean [W/m2]
!   real(wp), allocatable, save, dimension(:), public     :: qsr_2   ! downward solar heat over the ocean [W/m2]
!   real(wp), allocatable, save, dimension(:), public     :: emp_2   ! evaporation minus precipitation        [kg/m2/s]

!   real(wp), allocatable, save, dimension(:), public     :: taux_node_2 ! wind at 10m        [m/s]
!   real(wp), allocatable, save, dimension(:), public     :: tauy_node_2 ! wind at 10m        [m/s]

!   windx and windy are defined in fv_var and allocated in main
!   real(wp), allocatable, save, dimension(:), public     :: windx ! wind at 10m        [m/s]
!   real(wp), allocatable, save, dimension(:), public     :: windy ! wind at 10m        [m/s]
!   mslp now defined in fv_var and allocated in main module
!   real(wp), allocatable, save, dimension(:), public     :: mslp  ! mean sea level pressure [Pascals]
!


   ! namelists
   integer, save  :: nm_sbc_unit     = 103       ! unit to open namelist file, skip 100-102 for cray fortran
   logical        :: ic_cyclic=.true.
  !============== namelistatmdata variables ================
   character(len=10), save    :: forcing_distribution = 'bcast' ! 'bcast', 'scatter' (each rank receives only its interpolation box)
                                                             ! or 'redist' (row slabs read by several ranks, a fixed schedule
                                                             ! delivers each rank the cells its stencils use)
   integer, save              :: n_forcing_readers = 0       ! 'redist' only: ranks reading forcing; 0 = one per node,
                                                             ! -1 = one reader per field, each field on a different rank
   character(len=10), save    :: forcing_exchange = 'alltoallv' ! 'redist' only: 'alltoallv' (one MPI_Alltoallv over all ranks)
                                                             ! or 'p2p' (messages only between ranks that exchange cells)
                                                             ! or 'p2p_ahead' ('p2p', and each refresh reads and sends the
                                                             ! next record, which the next refresh only has to receive)
   character(len=256), save   :: nm_xwind_file = 'xwind.dat' ! name of file with winds, if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_ywind_file = 'ywind.dat' ! name of file with winds, if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_xstre_file = 'xstre.dat' ! name of file with stress, if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_ystre_file = 'ystre.dat' ! name of file with stress, if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_humi_file  = 'humidity.dat' ! name of file with humidity,  if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_qsr_file   = 'qsr.dat'   ! name of file with solar heat,   if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_qlw_file   = 'qlw.dat'   ! name of file with Long wave,    if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_tair_file  = 'tair.dat'  ! name of file with 2m air temperature, if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_prec_file  = 'prec.dat'  ! name of file with total precipitation, if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_snow_file  = 'snow.dat'  ! name of file with snow  precipitation, if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_mslp_file  = 'mslp.dat'  ! name of file with mean sea level pressure, if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model
   character(len=256), save   :: nm_cloud_file = 'cloud.dat' ! name of file with clouds, if netcdf file then provide only name from "nameyyyy.nc" yyyy.nc will be added by model

   character(len=34), save   :: nm_xwind_var = 'uwnd' ! name of variable in file with wind
   character(len=34), save   :: nm_ywind_var = 'vwnd' ! name of variable in file with wind
   character(len=34), save   :: nm_xstre_var = 'xstr' ! name of variable in file with wind stress
   character(len=34), save   :: nm_ystre_var = 'ystr' ! name of variable in file with wind stress
   character(len=34), save   :: nm_humi_var  = 'shum' ! name of variable in file with humidity
   character(len=34), save   :: nm_qsr_var   = 'dswrf'! name of variable in file with solar heat
   character(len=34), save   :: nm_qlw_var   = 'dlwrf'! name of variable in file with Long wave
   character(len=34), save   :: nm_tair_var  = 'air'  ! name of variable in file with 2m air temperature
   character(len=34), save   :: nm_prec_var  = 'prate'! name of variable in file with total precipitation
   character(len=34), save   :: nm_snow_var  = 'snow' ! name of variable in file with snow  precipitation
   character(len=34), save   :: nm_mslp_var  = 'mslp' ! name of variable in file with mean sea level pressure
   character(len=34), save   :: nm_cloud_var = 'cloud'! name of variable in file with clouds

   ! ========== netCDF time param
   integer, save :: nm_nc_iyear = 1948    ! initial year of time axis in netCDF (1948 like CoastDat,1800 NCEP)
   integer, save :: nm_nc_imm   = 1       ! initial month of time axis in netCDF
   integer, save :: nm_nc_idd   = 1       ! initial day of time axis in netCDF
   real,    save :: nm_nc_freq  = 86400.0 ! time units coef (86400 CoastDat, 24 NCEP)
   integer, save :: nm_nc_tmid  = 1       ! 1 if the time stamps are given at the mid points of the netcdf file, 0 otherwise!
   logical, save :: y_perpetual=.false.

   integer,save            :: warn       ! warning switch node/element coordinate out of forcing bounds

   ! Time interpolation uses the point-slope (offset) form
   !    atmdata = coef_b + (rdate - time_t0)*coef_a
   ! coef_b holds the field VALUE at the bracket start (data-scale, WP is fine and
   ! keeps the vector rotation in vector_g2r WP-compatible); coef_a is the slope.
   ! time_t0 is the bracket-start time (an absolute Julian day ~2.4e6) held in
   ! real64 -- see the note on nc_time below. The earlier form stored coef_b as the
   ! affine intercept (data1 - coef_a*nc_time), which put a ~2.4e6-magnitude value
   ! into a WP array and lost ~7 digits to cancellation in single precision.
   real(wp),     allocatable, save, dimension(:,:) :: coef_b ! interp base value  (x = b + (t-t0)*a)
   real(wp),     allocatable, save, dimension(:,:) :: coef_a ! interp slope        (x = b + (t-t0)*a)
   real(real64), allocatable, save, dimension(:)   :: time_t0 ! per-field bracket-start time t0 [days]

   real(wp), allocatable, save, dimension(:,:)   :: atmdata ! atmosperic data for current time step

   type, public ::   flfi_type    !flux file informations
      character(len = MAX_PATH)                 :: file_name ! file name
      character(len = 34)                  :: var_name  ! variable name in the NetCDF file
      character(len = 34)                  :: calendar  ! variable name in the NetCDF file
      integer                              :: year_orig ! year according to original time axis 
      integer                              :: year      ! year according to filename year!=year_orig in case of linked forcing 
      integer                              :: nc_Nlon
      integer                              :: nc_Nlat
      integer                              :: nc_Ntime
      real(wp),     allocatable, dimension(:)  :: nc_lon, nc_lat
      ! The time axis holds an ABSOLUTE Julian day (~2.4e6 for modern dates). Its
      ! float32 ulp at that magnitude is 0.25 d = 6 h, which collapses sub-6-hourly
      ! forcing records onto a common grid (delta_t=0 -> division blow-up) and
      ! quantises the model forcing-clock to 6 h (a silent staircase in the
      ! interpolation). Time must therefore be real64 regardless of the working
      ! precision WP; only the interpolated field VALUE is narrowed to WP.
      real(real64), allocatable, dimension(:)  :: nc_time
      ! time index for NC time array
      integer                              :: t_indx    ! now time index in nc_time array
      integer                              :: t_indx_p1 ! now time index +1 in nc_time array
      integer read_forcing_rootrank
      logical async_netcdf_allowed
      real(4), allocatable, dimension(:,:)     :: sbcdata_a
      integer sbcdata_a_t_index
      real(4), allocatable, dimension(:,:)     :: sbcdata_b
      integer sbcdata_b_t_index
      ! ========== forcing_distribution='scatter': sbcdata_a/b are allocated with the box bounds
      integer :: box(4) = (/1, 0, 1, 0/)                 ! i0, i1, j0, j1
      integer,  allocatable, dimension(:,:)    :: all_box      ! (4, 0:npes-1), I/O rank only
      integer,  allocatable, dimension(:)      :: scat_counts, scat_displs ! I/O rank only
      real(4),  allocatable, dimension(:)      :: scat_pack    ! I/O rank only
      real(4),  allocatable, dimension(:,:)    :: readbuf      ! full grid, I/O rank only
      ! ========== forcing_distribution='redist': box arrays as for 'scatter', filled through a fixed schedule
      type(redist_scatter_type)                :: rsched
      integer,  allocatable, dimension(:,:)    :: rwant        ! (2, nwant) box cell (i, j) of each request
      real(4),  allocatable, dimension(:)      :: rslab        ! rows this reader reads, file order
      real(4),  allocatable, dimension(:)      :: rout         ! (nwant) received cells
      integer                                  :: rrow0 = 0, rnrow = 0, roff = 1 ! slab rows, block offset in slab
      type(netcdf_reader_handle)               :: rfile
      integer                                  :: rfile_year = -1
      ! forcing_exchange='p2p_ahead': the next record's exchange, posted at the previous refresh
      type(redist_p2p_xfer)                    :: rx_ahead
      real(4),  allocatable, dimension(:)      :: rslab_ahead  ! slab of that record (readers)
      integer                                  :: rahead_index = -1, rahead_year = -1
      ! ocean-only with 'redist': rwant/rout are the raw cells the stencil cells' fill reads;
      ! fsrc(:,k) operands of filled cell k (>0 raw cell in rout, <0 filled cell), fout box cells
      integer,  allocatable, dimension(:,:)    :: fsrc
      integer,  allocatable, dimension(:)      :: fcnt
      real(4),  allocatable, dimension(:)      :: fval
      integer,  allocatable, dimension(:,:)    :: fout
      integer                                  :: nfev = 0, nout = 0
      ! ========== interpolation coeficients
   end type flfi_type
   type(flfi_type), allocatable, save, target :: sbc_flfi(:)  !array for information about flux files
   integer,  allocatable, dimension(:,:)     :: bilin_indx_i ! indexs i for interpolation
   integer,  allocatable, dimension(:,:)     :: bilin_indx_j ! indexs j for interpolation
   ! bilinear stencil of each node (sbc_geom_setup)
   integer,  allocatable, dimension(:,:)     :: bilin_i0, bilin_i1, bilin_j0, bilin_j1, bilin_extrp
   real(wp), allocatable, dimension(:,:)     :: bilin_x, bilin_y
   ! last refresh's second record on the nodes, reused when the next refresh starts from it
   real(wp), allocatable, dimension(:,:)     :: data2_node
   integer,  allocatable, dimension(:)       :: data2_node_t_index
   ! Ocean-only forcing mask on the forcing grid (1=ocean, 0=land)
   integer,  allocatable, save, dimension(:,:) :: forcing_ocean_mask
   ! land-fill recipe from the mask (fill_build_recipe): fill_iter = sweep filling a cell (0 ocean,
   ! -1 never); fill_code bits 0-3 = neighbour W,E,S,N averaged, bits 4-7 = it enters filled;
   ! fill_order = land cells by sweep
   integer,  allocatable, save, dimension(:,:) :: fill_iter, fill_code, fill_order
   integer,  save                              :: fill_nland = 0
   logical,  save                              :: fill_checked = .false.
   !flip latitude from infiles (for example  NCEP-DOE Reanalysis 2 standart)
   integer, save              :: flip_lat ! 1 if we need to flip
!============== NETCDF ==========================================


CONTAINS
   SUBROUTINE nc_readTimeGrid(flf, partit)
   ! Read time array and grid from nc file
      IMPLICIT NONE 
      type(flfi_type),intent(inout)         :: flf
      type(t_partit), intent(inout), target :: partit
      integer                               :: iost !I/O status     
      integer                               :: ncid      ! netcdf file id
      integer                               :: i
      ! ID dimensions and variables:
      integer                               :: id_lon
      integer                               :: id_lat
      integer                               :: id_lond
      integer                               :: id_latd
      integer                               :: id_time
      integer                               :: id_timed      
      integer                               :: nf_start(4)
      integer                               :: nf_edges(4)         
      integer                               :: ierror              ! return error code
      character(len=20)                     :: aux_calendar
      integer                               :: aux_len
      integer                               :: yyyy, mm, dd

      !open file
      if (partit%mype==0) then
         iost = nf90_open(trim(flf%file_name), NF90_NOWRITE, ncid)
      end if

      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit)

      ! get dimensions
      if (partit%mype==0) then
         iost = nf90_inq_dimid(ncid, "LAT", id_latd)
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_dimid(ncid, "lat", id_latd)
         end if
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_dimid(ncid, "latitude", id_latd)
         end if
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_dimid(ncid, "LAT1", id_latd)
         end if
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit)  

      if (partit%mype==0) then 
         iost = nf90_inq_dimid(ncid, "LON", id_lond)
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_dimid(ncid, "lon", id_lond)
         end if
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_dimid(ncid, "longitude", id_lond)
         end if
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_dimid(ncid, "LON1", id_lond)
         end if
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit) 

      if (partit%mype==0) then   
         iost = nf90_inq_dimid(ncid, "TIME", id_timed)
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_dimid(ncid, "time", id_timed)
         end if
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_dimid(ncid, "TIME1", id_timed)
         end if
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit)  

      ! get variable id
      if (partit%mype==0) then
         iost = nf90_inq_varid(ncid, "LAT", id_lat)
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_varid(ncid, "lat", id_lat)
         end if
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_varid(ncid, "latitude", id_lat)
         end if
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_varid(ncid, "LAT1", id_lat)
         end if
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit)
      if (partit%mype==0) then
         iost = nf90_inq_varid(ncid, "LON", id_lon)
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_varid(ncid, "longitude", id_lon)
         end if
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_varid(ncid, "lon", id_lon)
         end if
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_varid(ncid, "LON1", id_lon)
         end if
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit)

      if (partit%mype==0) then
         iost = nf90_inq_varid(ncid, "TIME", id_time)
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_varid(ncid, "time", id_time)
         end if
         if (iost .ne. NF90_NOERR) then
            iost = nf90_inq_varid(ncid, "TIME1", id_time)
         end if
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit)   
      ! get dimensions size
      if (partit%mype==0) then
         iost = nf90_inquire_dimension(ncid, id_latd, len=flf%nc_Nlat)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit)
      if (partit%mype==0) then      
         iost = nf90_inquire_dimension(ncid, id_lond, len=flf%nc_Nlon)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit)   
      if (partit%mype==0) then      
         iost = nf90_inquire_dimension(ncid, id_timed, len=flf%nc_Ntime)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit) 
      flf%nc_Nlon=flf%nc_Nlon+2 !for the halo in case of periodic boundary
      call MPI_BCast(flf%nc_Nlon,   1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call MPI_BCast(flf%nc_Nlat,   1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call MPI_BCast(flf%nc_Ntime,  1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
         
      if (.not. allocated(flf%nc_time)) then
         allocate( flf%nc_lon(flf%nc_Nlon), flf%nc_lat(flf%nc_Nlat),&
                &       flf%nc_time(flf%nc_Ntime))
      else
      ! only the temporal axis is allowed to vary between the files
         deallocate(flf%nc_time)
           allocate(flf%nc_time(flf%nc_Ntime))
      end if  
    !____________________________________________________________________________   
    !read variables from file
    ! read lat
      if (partit%mype==0) then
         iost = nf90_get_var(ncid, id_lat, flf%nc_lat, start=(/1/), count=(/flf%nc_Nlat/))
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,flf%file_name,partit)
      
    ! read lon  
      if (partit%mype==0) then
         iost = nf90_get_var(ncid, id_lon, flf%nc_lon(2:flf%nc_Nlon-1), start=(/1/), count=(/flf%nc_Nlon-2/))
         flf%nc_lon(1)        =flf%nc_lon(flf%nc_Nlon-1)
         flf%nc_lon(flf%nc_Nlon)  =flf%nc_lon(2)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)      
      call check_nferr(iost,flf%file_name,partit)
    !____________________________________________________________________________
    ! read time axis from file
    if (partit%mype==0) then
        iost = nf90_get_var(ncid, id_time, flf%nc_time, start=(/1/), count=(/flf%nc_Ntime/))
        ! digg for calendar attribute in time axis variable         
    end if
    ! nc_time is real64 (see its declaration) -> broadcast as double, not MPI_WP.
    call MPI_BCast(flf%nc_time, flf%nc_Ntime, MPI_DOUBLE_PRECISION, 0, partit%MPI_COMM_FESOM, ierror)
    call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
    call check_nferr(iost,flf%file_name,partit)
      
    ! digg for calendar attribute in time axis variable
    if (partit%mype==0) then
        iost = nf90_inquire_attribute(ncid, id_time, 'calendar', len=aux_len)
        iost = nf90_get_att(ncid, id_time, 'calendar', aux_calendar)
        aux_calendar = aux_calendar(1:aux_len)
        if (iost .ne. NF90_NOERR) then
            flf%calendar='none'
            write(*,*) ' --> could not find/read calendar attribute in the time axis'
            write(*,*) '     of the forcing file (Is this right?). I assume there is'
            write(*,*) '     none and proceed in CORE2 style without leap years!'
        else
            flf%calendar=lowercase(aux_calendar)
            write(*,*) ' --> found calendar attr. in time axis: |',trim(flf%calendar),'|' 
        end if 
    end if ! --> if (partit%mype==0) then
    ! distribute calender option to other cpus 
    call MPI_BCast(flf%calendar, len(flf%calendar), MPI_CHARACTER, 0, partit%MPI_COMM_FESOM, ierror)
      
    if (partit%mype==0 .and. use_flpyrcheck) then
        ! check for calendar and include_fleapyear consistency
        if ((trim(flf%calendar).eq.'none')   .or. &
            (trim(flf%calendar).eq.'noleap') .or. &
            (trim(flf%calendar).eq.'365_days')) then
            if (include_fleapyear .eqv. .true.) then
                write(error_unit,*) achar(27)//'[33m'
                write(error_unit,*) '____________________________________________________________'
                write(error_unit,*) ' WARNING: It looks like you want to use CORE forcing, Right?'
                write(error_unit,*) '          but setted include_fleapyear=.true.. CORE forcing '
                write(error_unit,*) '          does not contain any leap years or particular '
                write(error_unit,*) '          calender option (julian, gregorian). So if im right,'
                write(error_unit,*) '          please go to namelist.config and set '
                write(error_unit,*) '          include_fleapyear=.false. otherwise comment this '
                write(error_unit,*) '          message block in gen_surface_forcing.F90.'
                write(error_unit,*) '____________________________________________________________'
                write(error_unit,*) achar(27)//'[0m'
                call par_abort(partit%MPI_COMM_FESOM, partit%mype)
            end if
        elseif ((trim(flf%calendar).eq.'julian')    .or. &
                (trim(flf%calendar).eq.'gregorian') .or. &
                (trim(flf%calendar).eq.'proleptic_gregorian') .or. &
                (trim(flf%calendar).eq.'standard')) then
            if (include_fleapyear .eqv. .false.) then
                write(error_unit,*) achar(27)//'[33m'
                write(error_unit,*) '____________________________________________________________'
                write(error_unit,*) ' WARNING: It looks like you want to use either JRA55, ERA,'
                write(error_unit,*) '          NCEP or a similar forcing, Right?, but setted '
                write(error_unit,*) '          include_fleapyear=.false. JRA55, ERA or NCEP contain'
                write(error_unit,*) '          all fleapyears and use a specific calendar option '
                write(error_unit,*) '          (julian, gregorian). So that the calendars in FESOM2.0'
                write(error_unit,*) '          work properly, when using these forcings '
                write(error_unit,*) '          include_fleapyear must be true. So if im right, please go'
                write(error_unit,*) '          to namelist.config and set include_fleapyear=.true. '
                write(error_unit,*) '          otherwise comment this message block in'
                write(error_unit,*) '          gen_surface_forcing.F90'
                write(error_unit,*) '____________________________________________________________'
                write(error_unit,*) achar(27)//'[0m'
                call par_abort(partit%MPI_COMM_FESOM, partit%mype)
            end if 
        else
            write(error_unit,*) achar(27)//'[31m'
            write(error_unit,*) '____________________________________________________________'
            write(error_unit,*) ' ERROR: I am not familiar with the found calendar option,'
            write(error_unit,*) '        dont know what to do. Either talk to the FESOM2 developers'
            write(error_unit,*) '        or add the calendar option by your self in ...'
            write(error_unit,*) '        gen_surface_forcing.F90, line:364-367'
            write(error_unit,*) '                                                            '
            write(error_unit,*) '        elseif ((trim(flf%calendar).eq."julian")      .or. &'
            write(error_unit,*) '                (trim(flf%calendar).eq."gregorian")   .or. &'
            write(error_unit,*) '                (trim(flf%calendar).eq."NEW_CALENDAR").or. &'
            write(error_unit,*) '                (trim(flf%calendar).eq."standard")) then    '
            write(error_unit,*) '                                                            '
            write(error_unit,*) '        The time axis calendar attribute can be checked for '
            write(error_unit,*) '        example with ncdump -h forcing_file.nc '
            write(error_unit,*) '____________________________________________________________'
            write(error_unit,*) achar(27)//'[0m'
            call par_abort(partit%MPI_COMM_FESOM, partit%mype)
        end if ! --> if ((trim(flf%calendar).eq.'none')   .or. & ...
    end if !--> if (partit%mype==0 .and. use_flpyrcheck) then
      
    ! transfer time-axis of the forcing files in units of days 
    flf%nc_time = flf%nc_time / nm_nc_freq

    ! add the original reference period (1900-01-01(JRA55) to 0000-01-01)  of the 
    ! forcing file in units of days --> new reference period 0001-01-01
    flf%nc_time = flf%nc_time + julday(nm_nc_iyear, nm_nc_imm, nm_nc_idd, trim(flf%calendar))
    
    ! Solve special problem here: Ozgurs wants to repeat only part of the JRA55
    ! forcing periodically (e.g repeat the period 1958-1967) through re-linking 
    ! of the original forcing files. 
    ! 
    ! 1st problem: This will mess up the leap year cycle of the entire forcing, so 
    !              the model has to run best without leapyear although the calendar 
    !              system of the forcing remains gregorian (so with leapyear)
    !              This can be solved by makeing the treatment of the time-axes
    !              depending on the calendar of the forcing files, not alone from
    !              the include_fleapyear flag
    !               
    ! 2nd problem: In the case of a periodically repeated forcing period through
    !              re-linking of the original files it happens that e.g. the year
    !              1968 is linked to the file 1958 in that case time axis of the 
    !              1968 forcing file remains that of the original 1958 file. So
    !              axis needs to be resetted properly            
    call calendar_date(int(flf%nc_time(1)), yyyy, mm, dd, trim(flf%calendar))

    ! remove the reference period of the original file
    flf%year_orig = yyyy
    flf%nc_time   = flf%nc_time - julday(yyyy   , 1, 1, trim(flf%calendar))

    ! reset the reference period to the proper year it should represent
    flf%year      = yearnew
    flf%nc_time   = flf%nc_time + julday(yearnew, 1, 1, trim(flf%calendar))
      
    if (nm_nc_tmid/=1) then
        if (flf%nc_Ntime > 1) then
            do i = 1, flf%nc_Ntime-1
               flf%nc_time(i) = (flf%nc_time(i+1) + flf%nc_time(i))/2.0_WP
            end do
           flf%nc_time(flf%nc_Ntime) = flf%nc_time(flf%nc_Ntime) + (flf%nc_time(flf%nc_Ntime) - flf%nc_time(flf%nc_Ntime-1))/2.0
        end if
    end if
    call MPI_BCast(flf%nc_lon,   flf%nc_Nlon,   MPI_WP, 0, partit%MPI_COMM_FESOM, ierror)
    call MPI_BCast(flf%nc_lat,   flf%nc_Nlat,   MPI_WP, 0, partit%MPI_COMM_FESOM, ierror)
    
    !___________________________________________________________________________
    !flip lat and data in case of lat from -90 to 90
    !!!! WARNING this is temporal solution, needs some more checks
    flip_lat = 0
    if ( flf%nc_Nlat > 1 ) then
        if ( flf%nc_lat(1) > flf%nc_lat(flf%nc_Nlat) ) then
            flip_lat = 1
            flf%nc_lat=flf%nc_lat(flf%nc_Nlat:1:-1)
            if (partit%mype==0) write(*,*) "fv_sbc: nc_readTimeGrid: FLIP lat and data while lat from -90 to 90"
        endif
    endif

    if (partit%mype==0) then
         iost = nf90_close(ncid)
    end if
    call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
    call check_nferr(iost,flf%file_name,partit)

    if (ic_cyclic) then
        flf%nc_lon(1)      =flf%nc_lon(1)-360._WP
        flf%nc_lon(flf%nc_Nlon)=flf%nc_lon(flf%nc_Nlon)+360._WP
    end if 
   END SUBROUTINE nc_readTimeGrid

   SUBROUTINE nc_sbc_ini_fillnames(yyyy)
      integer, intent(in)         :: yyyy
      character(len=4)            :: yyear

      write(yyear,"(I4)") yyyy
      if (y_perpetual)    yyear = ''

      !! ** Purpose : Fill names of sbc_flfi array (file names and variable names)

      !prepare proper nc file (add year and .nc to the end of the file name from namelist
      if (l_xwind) write(sbc_flfi(i_xwind)%file_name, *) trim(make_full_path(nm_xwind_file)),trim(yyear),'.nc'
      if (l_ywind) write(sbc_flfi(i_ywind)%file_name, *) trim(make_full_path(nm_ywind_file)),trim(yyear),'.nc'
      if (l_xstre) write(sbc_flfi(i_xstre)%file_name, *) trim(make_full_path(nm_xstre_file)),trim(yyear),'.nc'
      if (l_ystre) write(sbc_flfi(i_ystre)%file_name, *) trim(make_full_path(nm_ystre_file)),trim(yyear),'.nc'
      if (l_humi)  write(sbc_flfi(i_humi)%file_name,  *) trim(make_full_path(nm_humi_file)), trim(yyear),'.nc'
      if (l_qsr)   write(sbc_flfi(i_qsr)%file_name,   *) trim(make_full_path(nm_qsr_file)),  trim(yyear),'.nc'
      if (l_qlw)   write(sbc_flfi(i_qlw)%file_name,   *) trim(make_full_path(nm_qlw_file)),  trim(yyear),'.nc'
      if (l_tair)  write(sbc_flfi(i_tair)%file_name,  *) trim(make_full_path(nm_tair_file)), trim(yyear),'.nc'
      if (l_prec)  write(sbc_flfi(i_prec)%file_name,  *) trim(make_full_path(nm_prec_file)), trim(yyear),'.nc'
      if (l_snow)  write(sbc_flfi(i_snow)%file_name,  *) trim(make_full_path(nm_snow_file)), trim(yyear),'.nc'
      if (l_mslp)  write(sbc_flfi(i_mslp)%file_name,  *) trim(make_full_path(nm_mslp_file)), trim(yyear),'.nc'
      if (l_cloud) write(sbc_flfi(i_cloud)%file_name, *) trim(make_full_path(nm_cloud_file)),trim(yyear),'.nc'

      if (l_xwind) sbc_flfi(i_xwind)%file_name=ADJUSTL(trim(sbc_flfi(i_xwind)%file_name))
      if (l_ywind) sbc_flfi(i_ywind)%file_name=ADJUSTL(trim(sbc_flfi(i_ywind)%file_name))
      if (l_xstre) sbc_flfi(i_xstre)%file_name=ADJUSTL(trim(sbc_flfi(i_xstre)%file_name))
      if (l_ystre) sbc_flfi(i_ystre)%file_name=ADJUSTL(trim(sbc_flfi(i_ystre)%file_name))
      if (l_humi)  sbc_flfi(i_humi)%file_name=ADJUSTL(trim(sbc_flfi(i_humi)%file_name))
      if (l_qsr)   sbc_flfi(i_qsr)%file_name=ADJUSTL(trim(sbc_flfi(i_qsr)%file_name))
      if (l_qlw)   sbc_flfi(i_qlw)%file_name=ADJUSTL(trim(sbc_flfi(i_qlw)%file_name))
      if (l_tair)  sbc_flfi(i_tair)%file_name=ADJUSTL(trim(sbc_flfi(i_tair)%file_name))
      if (l_prec)  sbc_flfi(i_prec)%file_name=ADJUSTL(trim(sbc_flfi(i_prec)%file_name))
      if (l_snow)  sbc_flfi(i_snow)%file_name=ADJUSTL(trim(sbc_flfi(i_snow)%file_name))
      if (l_mslp)  sbc_flfi(i_mslp)%file_name=ADJUSTL(trim(sbc_flfi(i_mslp)%file_name))
      if (l_cloud) sbc_flfi(i_cloud)%file_name=ADJUSTL(trim(sbc_flfi(i_cloud)%file_name))

      if (l_xwind) sbc_flfi(i_xwind)%var_name=ADJUSTL(trim(nm_xwind_var))
      if (l_ywind) sbc_flfi(i_ywind)%var_name=ADJUSTL(trim(nm_ywind_var))
      if (l_xstre) sbc_flfi(i_xstre)%var_name=ADJUSTL(trim(nm_xstre_var))
      if (l_ystre) sbc_flfi(i_ystre)%var_name=ADJUSTL(trim(nm_ystre_var))
      if (l_humi)  sbc_flfi(i_humi)%var_name=ADJUSTL(trim(nm_humi_var))
      if (l_qsr)   sbc_flfi(i_qsr)%var_name=ADJUSTL(trim(nm_qsr_var))
      if (l_qlw)   sbc_flfi(i_qlw)%var_name=ADJUSTL(trim(nm_qlw_var))
      if (l_tair)  sbc_flfi(i_tair)%var_name=ADJUSTL(trim(nm_tair_var))
      if (l_prec)  sbc_flfi(i_prec)%var_name=ADJUSTL(trim(nm_prec_var))
      if (l_snow)  sbc_flfi(i_snow)%var_name=ADJUSTL(trim(nm_snow_var))
      if (l_mslp)  sbc_flfi(i_mslp)%var_name=ADJUSTL(trim(nm_mslp_var))
      if (l_cloud) sbc_flfi(i_cloud)%var_name=ADJUSTL(trim(nm_cloud_var))
   END SUBROUTINE nc_sbc_ini_fillnames

   function prepend_path(base, filename) result(full_path)
      character(len=*), intent(in) :: base, filename
      character(len=MAX_PATH) :: full_path

      if (len_trim(filename) > 0 .and. filename(1:1) /= '/') then
         ! Relative path - prepend the given base directory
         full_path = trim(base) // trim(filename)
      else
         ! Absolute path or empty - use as is
         full_path = filename
      endif
   end function prepend_path

   ! Resolve a file name from the nam_sbc group of namelist.forcing, i.e. part
   ! of an atmospheric forcing dataset. Relative names are taken from
   ! ForcingDataPath.
   function make_full_path(filename) result(full_path)
      character(len=*), intent(in) :: filename
      character(len=MAX_PATH) :: full_path

      full_path = prepend_path(ForcingDataPath, filename)
   end function make_full_path

   ! Resolve a file name from the nam_rsbc group of namelist.recom. These are
   ! REcoM climatologies (dust, aeolian nitrogen, atmospheric CO2), not part of
   ! the forcing dataset, so relative names stay on ClimateDataPath.
   function make_clim_path(filename) result(full_path)
      character(len=*), intent(in) :: filename
      character(len=MAX_PATH) :: full_path

      full_path = prepend_path(ClimateDataPath, filename)
   end function make_clim_path

   SUBROUTINE nc_sbc_ini(partit, mesh)
      !!---------------------------------------------------------------------
      !! ** Purpose : initialization of ocean forcing from NETCDF file
      !!----------------------------------------------------------------------

      IMPLICIT NONE
      real(real64)        :: rdate ! initialization date (absolute Julian day, must be real64)
      real(real64)        :: dbg_dt_hours, dbg_dd ! [debug] inferred forcing dt reporting
      integer             :: yyyy,mm,dd

      integer                  :: i
      integer                  :: sbc_alloc
      logical, save            :: lfirst=.true.
      integer                  :: elnodes(4) !4 nodes from one element
      integer                  :: numnodes   ! nu,ber of nodes in elem (3 for triangle, 4 for ... )
      real(wp)                 :: x, y       ! coordinates of elements
      integer                  :: fld_idx
      type(flfi_type), pointer :: flf
      type(t_mesh),   intent(in),    target :: mesh
      type(t_partit), intent(inout), target :: partit

! used for interpolate on elements
!      ALLOCATE( bilin_indx_i(elem2D),bilin_indx_j(elem2D), &
!              & qns(elem2D), emp(elem2D), qsr(elem2D),     &
!                   &      STAT=sbc_alloc )
! used to inerpolate on nodes
      warn     = 0

      ! get ini year; Fill names of sbc_flfi
      call nc_sbc_ini_fillnames(yearnew)
      
      ! we assume that all NetCDF files have identical grid and time variable
      do fld_idx = 1, i_totfl
         call nc_readTimeGrid(sbc_flfi(fld_idx), partit)
      end do

      ! [debug] Report the temporal resolution inferred from each forcing file's
      ! time axis (finest spacing between records). Printed once at setup (nc_sbc_ini
      ! is called once per run) on the root rank only, gated by flag_debug -- matches
      ! the "say what routine I'm in" debug convention. Useful to confirm e.g. JRA55
      ! resolves as 3 h and CORE2 as 6 h, and that the axis is not float32-collapsed.
      if (flag_debug .and. partit%mype==0) then
         write(*,*) ' --> [forcing] inferred temporal resolution per variable:'
         do fld_idx = 1, i_totfl
            flf => sbc_flfi(fld_idx)
            ! Representative record spacing from the first interior interval. The
            ! nm_nc_tmid midpoint shift (see nc_readTimeGrid) leaves interior spacings
            ! intact but perturbs the very last one, so avoid min/last; the first
            ! interval reflects the native cadence (e.g. 3 h JRA55, 6 h CORE2).
            dbg_dt_hours = -1.0_real64
            if (flf%nc_Ntime >= 2) &
               dbg_dt_hours = ( flf%nc_time(2) - flf%nc_time(1) )*24.0_real64
            write(*,'(a,a12,a,i6,a,f9.3,a)') '       var = ', adjustl(trim(flf%var_name)), &
               '   records = ', flf%nc_Ntime, '   dt = ', dbg_dt_hours, ' h'
         end do
      end if

      ! compute model rdate at initial moment
      ! Build in real64: in an SP build default real is real32, so casting every
      ! term keeps the ~2.4e6 Julian day and the sub-day fraction from collapsing
      ! onto the float32 6-hour grid. In a DP build (default real = real64) these
      ! casts are no-ops, so the result is bit-identical.
      rdate = real(julday(yearnew, 1, 1, sbc_flfi(1)%calendar ), real64)
      rdate = rdate + real(daynew-1,real64) + real(timenew,real64)/86400._real64
      
      if (lfirst) then
      do fld_idx = 1, i_totfl
         flf=>sbc_flfi(fld_idx)
         ! prepare nearest coordinates in INfile , save to bilin_indx_i/j
!$OMP PARALLEL DEFAULT(SHARED) PRIVATE(i, x, y)
!$OMP DO REDUCTION(max: warn)
         do i = 1, partit%myDim_nod2D+partit%eDim_nod2D
            x  = mesh%geo_coord_nod2D(1,i)/rad
            if (x < 0) x=x+360._WP
            y  = mesh%geo_coord_nod2D(2,i)/rad

            ! find nearest
            if ( x < flf%nc_lon(flf%nc_Nlon) .and. x >= flf%nc_lon(1) ) then
               call binarysearch(flf%nc_Nlon, flf%nc_lon, x, bilin_indx_i(fld_idx, i))
            else ! NO extrapolation in space
               if ( x < flf%nc_lon(1) ) then
                  bilin_indx_i(fld_idx, i)=-1
               else
                  bilin_indx_i(fld_idx, i)=0
               end if
            end if
            if ( y < flf%nc_lat(flf%nc_Nlat) .and. y >= flf%nc_lat(1) ) then
               call binarysearch(flf%nc_Nlat, flf%nc_lat, y, bilin_indx_j(fld_idx, i))
            else ! NO extrapolation in space
               if ( y < flf%nc_lat(1) ) then
                  bilin_indx_j(fld_idx, i)=-1
               else
                  bilin_indx_j(fld_idx, i)=0
               end if
            end if
            if (warn == 0) then
               if (bilin_indx_i(fld_idx, i) < 1 .or. bilin_indx_j(fld_idx, i) < 1) then
!                 WRITE(*,*) '     WARNING:  node/element coordinate out of forcing bounds,'
!                 WRITE(*,*) '        nearest value will be used as a constant field'
                  warn = 1
               end if
            end if
         end do
!$OMP END DO
!$OMP END PARALLEL
         call sbc_box_setup(fld_idx, partit)
         call sbc_geom_setup(fld_idx, partit, mesh)
      end do
      lfirst=.false.
      end if

      ! Read ocean mask for ocean-only forcing (once at initialization)
      if (use_ocean_only_forcing .and. .not. allocated(forcing_ocean_mask)) then
         call read_forcing_ocean_mask(partit)
         call fill_build_recipe(sbc_flfi(1)%nc_Nlon, sbc_flfi(1)%nc_Nlat)
         if (partit%mype==0) write(*,*) 'Ocean-only forcing: ', fill_nland, ' land cells filled in ', &
                                 maxval(fill_iter), ' sweeps'
      end if

      do fld_idx = 1, i_totfl
         ! get first coefficients for time interpolation on model grid for all data
         call getcoeffld(fld_idx, rdate, partit, mesh)
      end do

      ! On a rotated grid, rotate the INITIAL wind/stress interpolation
      ! coefficients into the rotated frame. sbc_do applies this g2r rotation
      ! only when coefficients are refreshed (do_rotation_wind, set inside the
      ! getcoeffld branch). The first set loaded here was never rotated, so the
      ! first forcing window's wind stress on BOTH ocean and ice stayed in the
      ! geographic frame, mis-directed by the local g2r angle at cold start.
      ! Magnitude-preserving, hence invisible to |stress|-based diagnostics
      ! (u*, fluxes); it shows up in the ice/ocean momentum direction at the
      ! first steps. Mirror the sbc_do rotation here.
      if (l_xwind .and. rotated_grid) then
!$OMP PARALLEL DO
         do i=1, partit%myDim_nod2D+partit%eDim_nod2D
            call vector_g2r(coef_a(i_xwind,i), coef_a(i_ywind,i), mesh%coord_nod2D(1,i), mesh%coord_nod2D(2,i), 0)
            call vector_g2r(coef_b(i_xwind,i), coef_b(i_ywind,i), mesh%coord_nod2D(1,i), mesh%coord_nod2D(2,i), 0)
         end do
!$OMP END PARALLEL DO
      end if
      if (l_xstre .and. rotated_grid) then
!$OMP PARALLEL DO
         do i=1, partit%myDim_nod2D+partit%eDim_nod2D
            call vector_g2r(coef_a(i_xstre,i), coef_a(i_ystre,i), mesh%coord_nod2D(1,i), mesh%coord_nod2D(2,i), 0)
            call vector_g2r(coef_b(i_xstre,i), coef_b(i_ystre,i), mesh%coord_nod2D(1,i), mesh%coord_nod2D(2,i), 0)
         end do
!$OMP END PARALLEL DO
      end if
         ! interpolate in time
         
      !!PS if (partit%mype==0) then 
      !!PS  write(*,*) 'sbc_do --> mstep:',mstep, ' rdate=', rdate
      !!PS end if 

      call data_timeinterp(rdate, partit)
   END SUBROUTINE nc_sbc_ini

   SUBROUTINE getcoeffld(fld_idx, rdate, partit, mesh)
      use forcing_provider_async_module
      use fesom_profiler, only: fesom_profiler_start, fesom_profiler_end
      use io_netcdf_workaround_module
      use g_clock
      !!---------------------------------------------------------------------
      !!                    ***  ROUTINE getcoeffld ***
      !!
      !! ** Purpose : read fields from files, interpolate on model mesh and prepare interpolation coefficients
      !! ** Method  :
      !! ** Action  :
      !!----------------------------------------------------------------------
      IMPLICIT NONE
      type(t_mesh),   intent(in),    target :: mesh
      type(t_partit), intent(inout), target :: partit
      integer, intent(in)  :: fld_idx
      real(real64),intent(in)  :: rdate ! initialization date (absolute Julian day)
      integer              :: iost  !I/O status
      integer              :: ncid      ! netcdf file id
      ! ID dimensions and variables:
      integer              :: id_data
      integer              :: nf_start(4)
      integer              :: nf_edges(4)
!      integer              :: zero_year,yyyy,mm,dd
!      character(len = 256) :: att_string ! attribute
      integer              :: i,j,ii, ip1, jp1, extrp
      integer              :: sbc_alloc, itot

      real(wp)             :: denom, x1, x2, y1, y2, x, y
      real(real64)         :: now_date

!     real(wp), allocatable, dimension(:,:)  :: sbcdata1,sbcdata2
      real(wp)             :: data1,data2
      real(real64)         :: delta_t   ! time(t_indx) - time(t_indx+1)
      real(real64)         :: rdatep1 ! time(t_indx) - time(t_indx+1)
      
      integer              :: elnodes(4) !4 nodes from one element
      integer              :: numnodes   ! nu,ber of nodes in elem (3 for triangle, 4 for ... )

      integer              :: yyyy, mm, dd, flag_flpyr=0
      integer              :: ierror              ! return error code
      integer,   pointer   :: nc_Ntime, nc_Nlon, nc_Nlat, t_indx, t_indx_p1
      character(len=MAX_PATH), pointer   :: file_name
      character(len=34) , pointer   :: var_name
      real(real64), pointer :: nc_time(:)
      real(wp),  pointer   :: nc_lon(:), nc_lat(:)
      real(4), dimension(:,:), pointer :: sbcdata1, sbcdata2
      logical sbcdata1_from_cache, sbcdata2_from_cache
      logical data1_from_node    ! first record already interpolated by the previous refresh
      integer rootrank

      ! fld_idx determines which ouf our forcing fields we use here
      nc_Ntime =>sbc_flfi(fld_idx)%nc_Ntime
      nc_Nlon  =>sbc_flfi(fld_idx)%nc_Nlon
      nc_Nlat  =>sbc_flfi(fld_idx)%nc_Nlat
      t_indx   =>sbc_flfi(fld_idx)%t_indx
      t_indx_p1=>sbc_flfi(fld_idx)%t_indx_p1
      file_name=>sbc_flfi(fld_idx)%file_name
      var_name =>sbc_flfi(fld_idx)%var_name
      nc_time  =>sbc_flfi(fld_idx)%nc_time
      nc_lon   =>sbc_flfi(fld_idx)%nc_lon
      nc_lat   =>sbc_flfi(fld_idx)%nc_lat

      if(.not. allocated(sbc_flfi(fld_idx)%sbcdata_a)) then
        sbc_flfi(fld_idx)%read_forcing_rootrank = next_io_rank(partit%MPI_COMM_FESOM, sbc_flfi(fld_idx)%async_netcdf_allowed, partit)
        if (trim(forcing_distribution)=='scatter') then
          call sbc_box_alloc(fld_idx, partit)
        else if (trim(forcing_distribution)=='redist') then
          call sbc_redist_alloc(fld_idx, partit)
        else
          allocate(sbc_flfi(fld_idx)%sbcdata_a(nc_Nlon,nc_Nlat))
          allocate(sbc_flfi(fld_idx)%sbcdata_b(nc_Nlon,nc_Nlat))
        end if
        sbc_flfi(fld_idx)%sbcdata_a_t_index = -1
        sbc_flfi(fld_idx)%sbcdata_b_t_index = -1
      end if
      rootrank = sbc_flfi(fld_idx)%read_forcing_rootrank

      ! no initialization of sbcdata required, the whole array will be overwritten anyway

      ! find time index in files
      now_date = rdate
      call binarysearch_r8(nc_Ntime,nc_time,now_date,t_indx)
      if ( (t_indx < nc_Ntime) .and. (t_indx > 0) ) then
      
        t_indx_p1 = t_indx + 1   
        delta_t   = nc_time(t_indx_p1) - nc_time(t_indx)

        !_______________________________________________________________________
        ! if include_fleapyear==.False. and forcing file of year contains a fleap
        ! year, try to step over the 29.Feb so it is not used for temporal 
        ! interpolation
        if ((include_fleapyear .eqv. .False.) .and.  &
            ((trim(sbc_flfi(fld_idx)%calendar).eq.'julian'             ) .or. &
             (trim(sbc_flfi(fld_idx)%calendar).eq.'gregorian'          ) .or. &
             (trim(sbc_flfi(fld_idx)%calendar).eq.'proleptic_gregorian') .or. &
             (trim(sbc_flfi(fld_idx)%calendar).eq.'standard'           ))) then

            ! Need to know what is the original year of the forcing file. In case of 
            ! ozgures problem where forcing files get re-linked it can happen that 
            ! non-leapyears are represented by a leapyear file thus the indexing 
            ! and counting needs to be adapted
            ! --> sbc_flfi(fld_idx)%year_orig ... year according to original time axis 
            ! --> sbc_flfi(fld_idx)%year      ... year according to filename 
            call is_fleapyr(sbc_flfi(fld_idx)%year_orig, flag_flpyr)

            ! here skip the 29.Feb in the counting 
            ! go from 28.Feb directly to 1.Mar for the case the forcing file contains 
            ! a leapyear.
            if (flag_flpyr==1) then 
                ! skip the 29. Feb if the model finds one in the forcing data
                call calendar_date(int(nc_time(t_indx_p1)), yyyy, mm, dd, sbc_flfi(fld_idx)%calendar )
                if (mm==2 .and. dd==29) then 
                    ! --> go directly to the first time slice what represents the
                    !     1. March
                    rdatep1 = real(julday(yearnew,1,1, sbc_flfi(fld_idx)%calendar ),real64)
                    rdatep1 = rdatep1+real(60,real64) + delta_t*0.5_real64
                    call binarysearch_r8(nc_Ntime, nc_time, rdatep1, t_indx_p1)
                    delta_t   = nc_time(t_indx_p1) - nc_time(t_indx)
                    if (partit%mype==0 .and. fld_idx==1) then 
                        call calendar_date(int(nc_time(t_indx_p1)), yyyy, mm, dd, sbc_flfi(fld_idx)%calendar )
                        write(*,*) ' --> jump over 29. Feb, now : yy, mm, dd  = ', yyyy, mm, dd            
                    end if 
                end if 
            end if 
        end if

      elseif (t_indx > 0) then ! NO extrapolation to future
         t_indx    = nc_Ntime
         t_indx_p1 = t_indx
         delta_t = 1.0_real64
         if (partit%mype==0) then
            write(error_unit,*) 'WARNING: no temporal extrapolation into future (nearest neighbour is used): ', trim(var_name), ' !'
            write(error_unit,*) trim(file_name)
            write(error_unit,*) nc_time(1), nc_time(nc_Ntime), now_date
            flush(error_unit)
         end if
      elseif (t_indx < 1) then ! NO extrapolation back in time
         t_indx = 1
         t_indx_p1 = t_indx
         delta_t = 1.0_real64
         if (partit%mype==0) then 
            write(error_unit,*) 'WARNING: no temporal extrapolation back in time (nearest neighbour is used): ', trim(var_name), ' !'
            write(error_unit,*) trim(file_name)
            write(error_unit,*) nc_time(1), nc_time(nc_Ntime), now_date
            flush(error_unit)
         end if
      end if

      ! Record the bracket-start time t0 for this field (same for all nodes). Held in
      ! real64 and subtracted from rdate at evaluation time so no absolute ~2.4e6 day
      ! ever enters the WP interpolation.
      time_t0(fld_idx) = nc_time(t_indx)

      ! determine if we can use the broadcast cache
      if(yearold == yearnew) then ! todo: simplify if clause
        if(sbc_flfi(fld_idx)%sbcdata_a_t_index == t_indx) then
          sbcdata1_from_cache = .true.
          sbcdata1 => sbc_flfi(fld_idx)%sbcdata_a
          sbcdata2 => sbc_flfi(fld_idx)%sbcdata_b
          sbc_flfi(fld_idx)%sbcdata_b_t_index = t_indx_p1
        else if(sbc_flfi(fld_idx)%sbcdata_b_t_index == t_indx) then
          sbcdata1_from_cache = .true.
          sbcdata1 => sbc_flfi(fld_idx)%sbcdata_b
        
          sbcdata2 => sbc_flfi(fld_idx)%sbcdata_a ! 
          sbc_flfi(fld_idx)%sbcdata_a_t_index = t_indx_p1
        else
          sbcdata1_from_cache = .false.
          sbcdata1 => sbc_flfi(fld_idx)%sbcdata_a
          sbc_flfi(fld_idx)%sbcdata_a_t_index = t_indx

          sbcdata2_from_cache = .false.
          sbcdata2 => sbc_flfi(fld_idx)%sbcdata_b
          sbc_flfi(fld_idx)%sbcdata_b_t_index = t_indx_p1
        end if
      else
          sbcdata1_from_cache = .false.
          sbcdata1 => sbc_flfi(fld_idx)%sbcdata_a
          sbc_flfi(fld_idx)%sbcdata_a_t_index = t_indx

          sbcdata2_from_cache = .false.
          sbcdata2 => sbc_flfi(fld_idx)%sbcdata_b
          sbc_flfi(fld_idx)%sbcdata_b_t_index = t_indx_p1
      end if
      sbcdata2_from_cache = .false.         
      ! the cached grid is the last refresh's second record, already on the nodes
      data1_from_node = sbcdata1_from_cache .and. data2_node_t_index(fld_idx) == t_indx

      iost = 0
      !open file sbc_flfi
      if (partit%mype==0) then
         !write(*,*) 'check: ', trim(file_name)
      end if

      call fesom_profiler_start("sbc_read_distribute")
      if (trim(forcing_distribution)=='scatter') then
        if (.not. sbcdata1_from_cache) call sbc_box_distribute(fld_idx, t_indx,    sbcdata1, partit)
        if (.not. sbcdata2_from_cache) call sbc_box_distribute(fld_idx, t_indx_p1, sbcdata2, partit)
      else if (trim(forcing_distribution)=='redist') then
        if (.not. sbcdata1_from_cache) call sbc_redist_distribute(fld_idx, t_indx,    sbcdata1, partit)
        if (.not. sbcdata2_from_cache) call sbc_redist_distribute(fld_idx, t_indx_p1, sbcdata2, partit)
      else
      !read data from file
      ! profiler sections are entered on every rank
      if (.not. sbcdata1_from_cache) call fesom_profiler_start("sbc_ioread")
      if (partit%mype==rootrank) then
         nf_start(1)=1
         nf_edges(1)=nc_Nlon-2
         nf_start(2)=1
         nf_edges(2)=nc_Nlat
         nf_start(3)=t_indx
         nf_edges(3)=1
         if(.not. sbcdata1_from_cache) then
           call forcing_provider%get_forcingdata(i_totfl, fld_idx, sbc_flfi(fld_idx)%async_netcdf_allowed, trim(file_name), yearnew, trim(var_name), t_indx, sbcdata1(2:nc_Nlon-1,1:nc_Nlat))
         end if
         iost = 0
      end if
      if (.not. sbcdata1_from_cache) call fesom_profiler_end("sbc_ioread")

      if(partit%mype == rootrank) then
        if(.not. sbcdata1_from_cache) then
           sbcdata1(1, 1:nc_Nlat)       = sbcdata1(nc_Nlon-1, 1:nc_Nlat)
           sbcdata1(nc_Nlon,1:nc_Nlat) = sbcdata1(2, 1:nc_Nlat)
        end if
      end if
      if(sbcdata1_from_cache) then ! use the cache instead of bcast
      else
        call fesom_profiler_start("sbc_bcast")
        call MPI_BCast(sbcdata1(1:nc_Nlon,1:nc_Nlat), nc_Nlon*nc_Nlat, MPI_REAL, rootrank, partit%MPI_COMM_FESOM, ierror)
        call fesom_profiler_end("sbc_bcast")
     end if

       ! read next time step in file (check for +1 done before)
      if (.not. sbcdata2_from_cache) call fesom_profiler_start("sbc_ioread")
      if (partit%mype==rootrank) then
        nf_start(3)=t_indx_p1
        nf_edges(3)=1
        if(.not. sbcdata2_from_cache) then
        call forcing_provider%get_forcingdata(i_totfl, fld_idx, sbc_flfi(fld_idx)%async_netcdf_allowed, trim(file_name), yearnew, trim(var_name), t_indx_p1, sbcdata2(2:nc_Nlon-1,1:nc_Nlat))
      end if
      iost = 0
      end if
      if (.not. sbcdata2_from_cache) call fesom_profiler_end("sbc_ioread")

      if (partit%mype==rootrank) then
        if(.not. sbcdata2_from_cache) then
         sbcdata2(1, 1:nc_Nlat)       = sbcdata2(nc_Nlon-1, 1:nc_Nlat)
         sbcdata2(nc_Nlon, 1:nc_Nlat) = sbcdata2(2, 1:nc_Nlat)
        end if
      end if
     if(sbcdata2_from_cache) then ! use the cache instead of bcast
      !
     else
       call fesom_profiler_start("sbc_bcast")
       call MPI_BCast(sbcdata2(1:nc_Nlon,1:nc_Nlat), nc_Nlon*nc_Nlat, MPI_REAL, rootrank, partit%MPI_COMM_FESOM, ierror)
       call fesom_profiler_end("sbc_bcast")
     end if

!      !flip data in case of lat from -90 to 90
!      !!!! WARNING
!      if ( flip_lat == 1 ) then
!         sbcdata1=sbcdata1(1:nc_Nlon,nc_Nlat:1:-1)
!         sbcdata2=sbcdata2(1:nc_Nlon,nc_Nlat:1:-1)
!      end if

      ! Ocean-only forcing: fill land cells with extrapolated ocean values
      if (use_ocean_only_forcing) then
         ! fresh records only: a cached grid is already filled and the fill is not idempotent
         call fesom_profiler_start("sbc_fill_land")
         if (.not. sbcdata1_from_cache) call fill_land(sbcdata1, nc_Nlon, nc_Nlat)
         if (.not. sbcdata2_from_cache) call fill_land(sbcdata2, nc_Nlon, nc_Nlat)
         call fesom_profiler_end("sbc_fill_land")
      end if
      end if

      call fesom_profiler_end("sbc_read_distribute")
      call fesom_profiler_start("sbc_interp")
      ! bilinear space interpolation, and time interpolation ,
      ! data is assumed to be sampled on a regular grid
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ii, i, j, ip1, jp1, x, y, extrp, x1, x2, y1, y2, denom, data1, data2)
      do ii = 1, partit%myDim_nod2D+partit%eDim_nod2D
         i     = bilin_i0(fld_idx, ii)
         ip1   = bilin_i1(fld_idx, ii)
         j     = bilin_j0(fld_idx, ii)
         jp1   = bilin_j1(fld_idx, ii)
         extrp = bilin_extrp(fld_idx, ii)
         x     = bilin_x(fld_idx, ii)
         y     = bilin_y(fld_idx, ii)
         x1 = nc_lon(i)
         x2 = nc_lon(ip1)
         y1 = nc_lat(j)
         y2 = nc_lat(jp1)
         if (data1_from_node) data1 = data2_node(fld_idx, ii)
         if ( extrp == 0 ) then
         ! if point inside forcing domain
            denom = (x2 - x1)*(y2 - y1)
            if (.not. data1_from_node) &
            data1 = ( sbcdata1(i,j)   * (x2-x)*(y2-y)   + sbcdata1(ip1,j)    * (x-x1)*(y2-y) + &
                    sbcdata1(i,jp1) * (x2-x)*(y-y1)   + sbcdata1(ip1, jp1) * (x-x1)*(y-y1)     ) / denom
            data2 = ( sbcdata2(i,j)   * (x2-x)*(y2-y)   + sbcdata2(ip1,j)    * (x-x1)*(y2-y) + &
                    sbcdata2(i,jp1) * (x2-x)*(y-y1)   + sbcdata2(ip1, jp1) * (x-x1)*(y-y1)     ) / denom
         else if ( extrp == 1 ) then !  "extrapolation" in x direction
            denom = (y2 - y1)
            if (.not. data1_from_node) &
            data1 = ( sbcdata1(i,j)   * (y2-y)   + sbcdata1(ip1, jp1) * (y-y1) ) / denom
            data2 = ( sbcdata2(i,j)   * (y2-y)   + sbcdata2(ip1, jp1) * (y-y1) ) / denom
         else if ( extrp == 2 ) then !  "extrapolation" in y direction
            denom = (x2 - x1)
            if (.not. data1_from_node) &
            data1 = ( sbcdata1(i,j)   * (x2-x)   + sbcdata1(ip1, jp1) * (x-x1) ) / denom
            data2 = ( sbcdata2(i,j)   * (x2-x)   + sbcdata2(ip1, jp1) * (x-x1) ) / denom
         else if ( extrp == 3 ) then !  "extrapolation" in x and y direction
            if (.not. data1_from_node) &
            data1 = sbcdata1(i,j)
            data2 = sbcdata2(i,j)
         end if
         data2_node(fld_idx, ii) = data2
         ! calculate new coefficients for interpolations
         ! Point-slope (offset) form: store the slope and the base VALUE data1, and
         ! evaluate later as coef_b + (rdate - time_t0)*coef_a. This keeps the huge
         ! absolute time out of the WP coefficient arrays; delta_t is real64 so the
         ! slope is formed in double.
         coef_a(fld_idx, ii) = ( data2 - data1 ) / delta_t !( nc_time(t_indx+1) - nc_time(t_indx) )
         coef_b(fld_idx, ii) = data1

      end do
!$OMP END PARALLEL DO
      data2_node_t_index(fld_idx) = t_indx_p1
      call fesom_profiler_end("sbc_interp")
   END SUBROUTINE getcoeffld

   SUBROUTINE data_timeinterp(rdate, partit)
      !!---------------------------------------------------------------------
      !!                    ***  ROUTINE data_timeinterp ***
      !!
      !! ** Purpose : interpolation of fields(interpolated on model grid) from IN files in time
      !! ** Method  :
      !! ** Action  :
      !!----------------------------------------------------------------------
#ifdef FESOM_PROFILING
      use fesom_profiler, only: fesom_profiler_start, fesom_profiler_end
#endif
      IMPLICIT NONE
      type(t_partit), intent(inout), target :: partit
      real(real64),   intent(in)            :: rdate  ! absolute Julian day (real64)

     ! assign data from interpolation to taux and tauy
      integer            :: fld_idx, i,j,ii
      real(wp)           :: dt_elapsed(i_totfl) ! elapsed time since bracket start [days], WP

      ! Accumulated over the whole run (start/end sums into the named section on
      ! every call), so the report shows total time-interpolation cost, not one step.
#ifdef FESOM_PROFILING
      call fesom_profiler_start("sbc_time_interp")
#endif
      do fld_idx = 1, i_totfl
         ! Elapsed time since this field's bracket start. Formed once per field: the
         ! subtraction is done in real64 (so no absolute ~2.4e6 Julian day enters WP)
         ! and narrowed to WP here -- (rdate - time_t0) <= one record interval, so it
         ! is tiny and exact in WP. Hoisting it out of the node loop keeps the inner
         ! loop a single fused multiply-add (coef_b + dt_elapsed*coef_a), identical in
         ! cost to the previous rdate*coef_a + coef_b.
         dt_elapsed(fld_idx) = real(rdate - time_t0(fld_idx), WP)
      end do
      ! one parallel region for all fields; fields are the fast index
!$OMP PARALLEL DO PRIVATE(i, fld_idx)
      do i = 1, partit%myDim_nod2D+partit%eDim_nod2D
         do fld_idx = 1, i_totfl
            ! store processed forcing data for fesom computation (point-slope form)
            atmdata(fld_idx,i) = coef_b(fld_idx,i) + dt_elapsed(fld_idx) * coef_a(fld_idx,i)
         end do
      end do !nod2D
!$OMP END PARALLEL DO
#ifdef FESOM_PROFILING
      call fesom_profiler_end("sbc_time_interp")
#endif
   END SUBROUTINE data_timeinterp

   SUBROUTINE sbc_ini(partit, mesh)
      !!---------------------------------------------------------------------
      !!                    ***  ROUTINE sbc_ini ***
      !!
      !! ** Purpose : initialization of ocean forcing
      !! ** Method  :
      !! ** Action  :
      !!----------------------------------------------------------------------
      IMPLICIT NONE

      integer            :: iost  ! I/O status
      integer            :: sbc_alloc                   !: allocation status

      real(wp)           :: tx, ty
      type(t_mesh),   intent(in)   , target :: mesh
      type(t_partit), intent(inout), target :: partit
      logical            :: file_exist=.false.

      namelist /nam_sbc/ nm_xwind_file, nm_ywind_file, nm_xstre_file, nm_ystre_file, nm_humi_file, nm_qsr_file, &
                        nm_qlw_file, nm_tair_file, nm_prec_file, nm_snow_file, &
                        nm_mslp_file, nm_xwind_var, nm_ywind_var, nm_xstre_var, nm_ystre_var, nm_humi_var, &
                        nm_qsr_var, nm_qlw_var, nm_tair_var, nm_prec_var, nm_snow_var, &
                        nm_mslp_var, nm_cloud_var, nm_cloud_file, nm_nc_iyear, nm_nc_imm, nm_nc_idd, nm_nc_freq, nm_nc_tmid, y_perpetual, &
                        forcing_distribution, n_forcing_readers, forcing_exchange, &
                        l_xwind, l_ywind, l_xstre, l_ystre, l_humi, l_qsr, l_qlw, l_tair, l_prec, l_mslp, l_cloud, l_snow, &
                        nm_runoff_file, runoff_data_source, runoff_climatology, nm_sss_data_file, sss_data_source, &
                        chl_data_source, nm_chl_data_file, chl_const, use_runoff_mapper, runoff_basins_file, runoff_radius, &
                        use_ocean_only_forcing, nm_ocean_mask_file, nm_ocean_mask_var, ocean_mask_threshold, &
                        ocean_fill_reference

!#if defined(__recom)
!      namelist /nam_rsbc/ fe_data_source, nm_fe_data_file, nm_aen_data_file, nm_river_data_file, nm_erosion_data_file, nm_co2_data_file
!#endif


      ! OPEN and read namelist for SBC
      open(unit=nm_sbc_unit, file='namelist.forcing', action='read', form='formatted', access='sequential', status='old', iostat=iost )
      if (iost == 0) then
         if (partit%mype==0) WRITE(*,*) '     file   : ', 'namelist.forcing',' open ok'
      else
         if (partit%mype==0) WRITE(error_unit,*) 'ERROR: --> bad opening file   : ', 'namelist.forcing',' ; iostat=',iost
         call par_abort(partit%MPI_COMM_FESOM, partit%mype)
      endif
      READ( nm_sbc_unit, nml=nam_sbc, iostat=iost )
      close( nm_sbc_unit )

      if (trim(forcing_distribution)=='redist' .and. use_ocean_only_forcing .and. ocean_fill_reference) then
         if (partit%mype==0) write(*,*) "  ocean_fill_reference needs the whole grid on one rank, not supported with 'redist'"
         call par_abort(partit%MPI_COMM_FESOM, partit%mype)
      end if
      if (trim(forcing_exchange)/='alltoallv' .and. trim(forcing_exchange)/='p2p' .and. trim(forcing_exchange)/='p2p_ahead') then
         if (partit%mype==0) write(*,*) "  forcing_exchange must be 'alltoallv', 'p2p' or 'p2p_ahead', got '", trim(forcing_exchange), "'"
         call par_abort(partit%MPI_COMM_FESOM, partit%mype)
      end if
      
      if (partit%mype==0) then
         write(*,*) "Start: Ocean forcing initialization."
         write(*,*) "Surface boundary conditions parameters:"
         if (use_ocean_only_forcing) then
            write(*,*) "  Ocean-only forcing ENABLED"
            write(*,*) "    nm_ocean_mask_file   = ", trim(nm_ocean_mask_file)
            write(*,*) "    nm_ocean_mask_var    = ", trim(nm_ocean_mask_var)
            write(*,*) "    ocean_mask_threshold = ", ocean_mask_threshold
         end if
      end if

#if !defined __ifsinterface

      i_totfl=0
      if (l_xwind) then
         if (partit%mype==0) then
            write(*,*) "      nm_xwind_file = ", trim(nm_xwind_file) ," ! name of file with X winds"
            write(*,*) "      nm_xwind_var  = ", trim(nm_xwind_var)  ," ! name of variable in file with wind "
         end if
         i_totfl=i_totfl+1
         i_xwind=i_totfl
      end if

      if (l_ywind) then
         if (partit%mype==0) then
            write(*,*) "      nm_ywind_file = ", trim(nm_ywind_file) ," ! name of file with Y winds"
            write(*,*) "      nm_ywind_var  = ", trim(nm_ywind_var)  ," ! name of variable in file with wind "
         end if
         i_totfl=i_totfl+1
         i_ywind=i_totfl
      end if

      if (l_xstre) then
         if (partit%mype==0) then
            write(*,*) "      nm_xstre_file = ", trim(nm_xstre_file) ," ! name of file with X stress"
            write(*,*) "      nm_xstre_var  = ", trim(nm_xstre_var)  ," ! name of variable in file with wind stress "
         end if
         i_totfl=i_totfl+1
         i_xstre=i_totfl
      end if

      if (l_ystre) then
         if (partit%mype==0) then
            write(*,*) "      nm_ystre_file = ", trim(nm_ystre_file) ," ! name of file with Y stress"
            write(*,*) "      nm_ystre_var  = ", trim(nm_ystre_var)  ," ! name of variable in file with wind stress "
         end if
         i_totfl=i_totfl+1
         i_ystre=i_totfl
      end if

      if (l_humi) then
         if (partit%mype==0) then
            write(*,*) "      nm_humi_file = ", trim(nm_humi_file) ," ! name of file with humidity"
            write(*,*) "      nm_humi_var   = ", trim(nm_humi_var) ," ! name of variable in file with humidity  "
         end if
         i_totfl=i_totfl+1
         i_humi =i_totfl
      end if

      if (l_qsr) then
         if (partit%mype==0) then
            write(*,*) "      nm_qsr_file = ", trim(nm_qsr_file) ," ! name of file with solar heat "
            write(*,*) "      nm_qsr_var  = ", trim(nm_qsr_var)  ," ! name of variable in file with solar heat "
         end if
         i_totfl=i_totfl+1
         i_qsr  =i_totfl
      end if

      if (l_qlw) then
         if (partit%mype==0) then
            write(*,*) "      nm_qlw_file   = ", trim(nm_qlw_file) ," ! name of file with Long wave "
            write(*,*) "      nm_qlw_var    = ", trim(nm_qlw_var)  ," ! name of variable in file with Long wave "
         end if
         i_totfl=i_totfl+1
         i_qlw =i_totfl     
      end if

      if (l_tair) then
         if (partit%mype==0) then
            write(*,*) "      nm_tair_file  = ", trim(nm_tair_file) ," ! name of file with 2m air temperature "
            write(*,*) "      nm_tair_var   = ", trim(nm_tair_var)  ," ! name of variable in file with 2m air temperature "
         end if
         i_totfl=i_totfl+1
         i_tair  =i_totfl
      end if

      if (l_prec) then
         if (partit%mype==0) then
            write(*,*) "      nm_prec_file  = ", trim(nm_prec_file) ," ! name of file with total precipitation "
            write(*,*) "      nm_prec_var   = ", trim(nm_prec_var)  ," ! name of variable in file with total precipitation  "
         end if
         i_totfl =i_totfl+1
         i_prec  =i_totfl
      end if

      if (l_snow) then
         if (partit%mype==0) then
            write(*,*) "      nm_snow_file  = ", trim(nm_snow_file) ," ! name of file with snow precipitation "
            write(*,*) "      nm_snow_var   = ", trim(nm_snow_var) , " !name of variable in file with air_pressure_at_sea_level "
         end if
         i_totfl =i_totfl+1
         i_snow  =i_totfl
      end if

      if (l_mslp) then
         if (partit%mype==0) then
            write(*,*) "      nm_mslp_file  = ", trim(nm_mslp_file)," !air_pressure_at_sea_level "
            write(*,*) "      nm_mslp_var   = ", trim(nm_mslp_var) ," !name of variable in file with air_pressure_at_sea_level "
         end if
         i_totfl =i_totfl+1
         i_mslp  =i_totfl
      end if

      if (partit%mype==0) then
         write(*,*) 'total fluxes to read: ', i_totfl
      end if

      ALLOCATE( coef_a(i_totfl,partit%myDim_nod2D+partit%eDim_nod2D), coef_b(i_totfl,partit%myDim_nod2D+partit%eDim_nod2D), &
              & atmdata(i_totfl,partit%myDim_nod2D+partit%eDim_nod2D), time_t0(i_totfl), &
                   &      STAT=sbc_alloc )
      coef_a       = 0.0_WP
      coef_b       = 0.0_WP
      atmdata      = 0.0_WP
      time_t0      = 0.0_real64

      ALLOCATE( bilin_indx_i(i_totfl, partit%myDim_nod2D+partit%eDim_nod2D), bilin_indx_j(i_totfl, partit%myDim_nod2D+partit%eDim_nod2D), &
              & qns(partit%myDim_nod2D+partit%eDim_nod2D), emp(partit%myDim_nod2D+partit%eDim_nod2D), qsr(partit%myDim_nod2D+partit%eDim_nod2D),  &
                   &      STAT=sbc_alloc )
      bilin_indx_i = 0.0_WP
      bilin_indx_j = 0.0_WP
      ALLOCATE( bilin_i0(i_totfl, partit%myDim_nod2D+partit%eDim_nod2D), bilin_i1(i_totfl, partit%myDim_nod2D+partit%eDim_nod2D), &
              & bilin_j0(i_totfl, partit%myDim_nod2D+partit%eDim_nod2D), bilin_j1(i_totfl, partit%myDim_nod2D+partit%eDim_nod2D), &
              & bilin_extrp(i_totfl, partit%myDim_nod2D+partit%eDim_nod2D), &
              & bilin_x(i_totfl, partit%myDim_nod2D+partit%eDim_nod2D), bilin_y(i_totfl, partit%myDim_nod2D+partit%eDim_nod2D), &
              & data2_node(i_totfl, partit%myDim_nod2D+partit%eDim_nod2D), data2_node_t_index(i_totfl))
      data2_node         = 0.0_WP
      data2_node_t_index = -1
      qns          = 0.0_WP
      emp          = 0.0_WP
      qsr          = 0.0_WP
      ALLOCATE(sbc_flfi(i_totfl))
      
      !_________________________________________________________________________
      ! initialise interpolations coefficients
      call nc_sbc_ini(partit, mesh)
      
      !==========================================================================
#endif
    
    !___________________________________________________________________________
    ! check sea surface salinity for restoring --> only check here if the files do 
    ! realy exist
    if (surf_relax_S > 0._WP) then
        if (sss_data_source=='CORE1' .or. sss_data_source=='CORE2') then
            if (partit%mype==0) then 
                write(*,*)
                write(*,*) ' --> using total monthly SSS climatology for restoring'
                write(*,*) '     sss_data_source  = ', sss_data_source
                write(*,*) '     nm_sss_data_file = ', trim(make_full_path(nm_sss_data_file))
                write(*,*)
            end if     
            
            file_exist=.false.
            inquire(file=make_full_path(nm_sss_data_file), exist=file_exist) 
            if ( .not. file_exist) then   
                if (partit%mype==0) then
                    write(error_unit,*)
                    write(error_unit,*) achar(27)//'[33m'
                    write(error_unit,*) '____________________________________________________________________'
                    write(error_unit,*) ' ERROR: file not found: ', trim(make_full_path(nm_sss_data_file))
                    write(error_unit,*) '        --> check your namelist.focing'
                    write(error_unit,*) '            ...'
                    write(error_unit,*) '            nm_sss_data_file    =...'
                    write(error_unit,*) '            ...'
                    write(error_unit,*) '____________________________________________________________________'
                    write(error_unit,*) achar(27)//'[0m'
                    write(error_unit,*)
                end if
                call par_abort(partit%MPI_COMM_FESOM, partit%mype)
            end if
            
        else
            if (partit%mype==0) then
            write(error_unit,*)
                write(error_unit,*) achar(27)//'[33m'
                write(error_unit,*) '____________________________________________________________________'
                write(error_unit,*) ' ERROR: you choose an unknown sss_data_source ! '
                write(error_unit,*) '        currently supported is only sss_data_soure=:'
                write(error_unit,*) '        - ''CORE1'' or ''CORE2'': for monthly SSS climatology'
                write(error_unit,*) ''
                write(error_unit,*) '        --> please check your namelist.forcing'
                write(error_unit,*) '            ...'
                write(error_unit,*) '            sss_data_source=...'
                write(error_unit,*) '            nm_sss_file    =...'
                write(error_unit,*) '            ...'
                write(error_unit,*) '____________________________________________________________________'
                write(error_unit,*) achar(27)//'[0m'
                write(error_unit,*)
            end if
            call par_abort(partit%MPI_COMM_FESOM, partit%mype)
        
        end if 
    end if     
    
    !___________________________________________________________________________
    ! check river runoff
    ! when used runoff_data_source='CORE1' or 'CORE2' we use a total climatological 
    ! runoff, so only one runoff time slice for the entire simulation is used. 
    ! This part is only read ones when the forcing is first time initialized
    if (runoff_data_source=='NONE') then
        if (partit%mype==0) then
            write(*,*) ' --> river runoff is switched off (runoff_data_source=''NONE'') '
            write(*,*)
        end if
        ! runoff was allocated and set to zero in forcing_array_setup, nothing to read

    elseif (runoff_data_source=='CORE1' .or. runoff_data_source=='CORE2' ) then
        if (partit%mype==0) then 
            write(*,*) ' --> using total longterm runoff climatology (only 1 time slice) '
            write(*,*) '     runoff_data_source = ', runoff_data_source
            write(*,*) '     nm_runoff_file     = ', trim(make_full_path(nm_runoff_file))
            write(*,*)
        end if     
            
        ! runoff in CORE is constant in time
        ! Warning: For a global mesh, conservative scheme is to be updated!!
        file_exist=.false.
        inquire(file=make_full_path(nm_runoff_file), exist=file_exist) 
        if (file_exist) then   
            call read_other_NetCDF(make_full_path(nm_runoff_file), 'Foxx_o_roff', 1, runoff, .false., .true., partit, mesh) 
            runoff=runoff/1000.0_WP  ! Kg/s/m2 --> m/s
            
        else
            if (partit%mype==0) then
                write(error_unit,*)
                write(error_unit,*) achar(27)//'[31m'
                write(error_unit,*) '____________________________________________________________________'
                write(error_unit,*) ' ERROR: runoff file not found: ', trim(make_full_path(nm_runoff_file))
                write(error_unit,*) '        --> check your namelist.forcing'
                write(error_unit,*) '            runoff_data_source = ', trim(runoff_data_source)
                write(error_unit,*) '            nm_runoff_file     = ', trim(nm_runoff_file)
                write(error_unit,*) '        a nm_runoff_file without a leading ''/'' is taken as relative and gets'
                write(error_unit,*) '        ForcingDataPath prepended, so check that it points at your forcing tree'
                write(error_unit,*) '        above. give an absolute path to avoid this.'
                write(error_unit,*) '____________________________________________________________________'
                write(error_unit,*) achar(27)//'[0m'
                write(error_unit,*)
            end if
            call par_abort(partit%MPI_COMM_FESOM, partit%mype)

        end if

    elseif (runoff_data_source=='Dai09' .or. runoff_data_source=='JRA55') then 
        if (partit%mype==0) then 
            write(*,*) ' --> using monthly runoff climatology (12 time slices) '
            write(*,*) '     runoff_data_source = ', runoff_data_source
            write(*,*) '     nm_runoff_file     = ', trim(make_full_path(nm_runoff_file))
            write(*,*)
        end if     
            
        ! nothing happens here, for this option things happen in subroutine sbc_do(...)
        ! since they need to be dynamically updated depending on the model time step
        ! only check if monthly climatology file exist
        
        file_exist=.false.
        inquire(file=make_full_path(nm_runoff_file), exist=file_exist) 
        if ( .not. file_exist .and. runoff_climatology) then   
            if (partit%mype==0) then
                write(error_unit,*)
                write(error_unit,*) achar(27)//'[31m'
                write(error_unit,*) '____________________________________________________________________'
                write(error_unit,*) ' ERROR: runoff file not found: ', trim(make_full_path(nm_runoff_file))
                write(error_unit,*) '        --> check your namelist.forcing'
                write(error_unit,*) '            runoff_data_source = ', trim(runoff_data_source)
                write(error_unit,*) '            nm_runoff_file     = ', trim(nm_runoff_file)
                write(error_unit,*) '        a nm_runoff_file without a leading ''/'' is taken as relative and gets'
                write(error_unit,*) '        ForcingDataPath prepended, so check that it points at your forcing tree'
                write(error_unit,*) '        above. give an absolute path to avoid this.'
                write(error_unit,*) '____________________________________________________________________'
                write(error_unit,*) achar(27)//'[0m'
                write(error_unit,*)
            end if
            call par_abort(partit%MPI_COMM_FESOM, partit%mype)

        end if

    else
        if (partit%mype==0) then
            write(error_unit,*)
            write(error_unit,*) achar(27)//'[31m'
            write(error_unit,*) '____________________________________________________________________'
            write(error_unit,*) ' ERROR: you choose an unknown runoff_data_source ! '
            write(error_unit,*) '        supported is only runoff_data_soure=:'
            write(error_unit,*) '        - ''CORE1'' or ''CORE2'': for longterm climatology (only one timeslice for the entire simulation)  '
            write(error_unit,*) '        - ''JRA55'' or ''Dai09'': for monthly climatology (each month has a different runoff timeslice,    '
            write(error_unit,*) '                                  this can be done as a monthly climatology (runoff_climatology=.true.) or '
            write(error_unit,*) '                                  as a transient monthly climatology (runoff_climatology=.false.) than each'
            write(error_unit,*) '                                  month and each year have differnt runoff'
            write(error_unit,*) '        - ''NONE''             : no river runoff is applied                                 '
            write(error_unit,*) ''
            write(error_unit,*) '        --> please check your namelist.forcing'
            write(error_unit,*) '            ...'
            write(error_unit,*) '            runoff_data_source=...'
            write(error_unit,*) '            nm_runoff_file    =...'
            write(error_unit,*) '            ...'
            write(error_unit,*) '____________________________________________________________________'
            write(error_unit,*) achar(27)//'[0m'
            write(error_unit,*)
        end if
        call par_abort(partit%MPI_COMM_FESOM, partit%mype)

    end if   
    
    !___________________________________________________________________________
    ! check Sweeney chlorophyl climatology or just constant value
    if (use_sw_pene) then
        if (chl_data_source == 'Sweeney') then
            file_exist=.false.
            inquire(file=make_full_path(nm_chl_data_file), exist=file_exist) 
            if (file_exist) then 
                if (partit%mype==0) then 
                    ! print *, achar(27)//'[30m'
                    write(*,*) ' --> you will use short-wave penetration with the Sweeny chlorophyll climatology: '
                    write(*,*) '     chl_data_source  =', trim(chl_data_source)
                    write(*,*) '     nm_chl_data_file =', trim(nm_chl_data_file)
                    write(*,*)
                    !print *, achar(27)//'[0m'
                end if    
            else 
                if (partit%mype==0) then
                    write(error_unit,*)
                    write(error_unit,*) achar(27)//'[31m'
                    write(error_unit,*) '____________________________________________________________________'
                    write(error_unit,*) ' ERROR: file not found: ', make_full_path(nm_chl_data_file)
                    write(error_unit,*) '        --> check your namelist.focing'
                    write(error_unit,*) '            ...'
                    write(error_unit,*) '            chl_data_source  =...'
                    write(error_unit,*) '            nm_chl_data_file =...'
                    write(error_unit,*) '            ...'
                    write(error_unit,*) '____________________________________________________________________'
                    write(error_unit,*) achar(27)//'[0m'
                    write(error_unit,*)
                end if
                call par_abort(partit%MPI_COMM_FESOM, partit%mype)
                
            end if 
        elseif (chl_data_source == 'Const.' .or. chl_data_source == 'None') then
            if (partit%mype==0) then 
                write(error_unit,*) achar(27)//'[33m'
                write(error_unit,*) ' --> you will use short-wave penetration with constant chlorophyll concentration: ', chl_const
                write(error_unit,*) '     Are you sure about this??? Usually the shortwave penetration will run better with Sweeney'
                write(error_unit,*) '     heterogenous chlorophyl climatology. So set chl_data_source=''Sweeney'' and nm_chl_data_file=... '
                write(error_unit,*) '     chl_data_source =', trim(chl_data_source)
                write(error_unit,*) achar(27)//'[0m'
                flush(error_unit)
            end if     
            chl=chl_const
            
        else
            if (partit%mype==0) then
                write(error_unit,*)
                write(error_unit,*) achar(27)//'[31m'
                write(error_unit,*) '____________________________________________________________________'
                write(error_unit,*) ' ERROR: you choose an unknown chl_data_source ! '
                write(error_unit,*) '        supported is only chl_data_source=:'
                write(error_unit,*) '        - ''Sweeney''            : use Sweeney chlorophyl climatology'
                write(error_unit,*) '        - ''Const.'' or ''None'' : use constant chlorophyl value of chl_const=',chl_const
                write(error_unit,*) ''
                write(error_unit,*) '        --> please check your namelist.forcing'
                write(error_unit,*) '            ...'
                write(error_unit,*) '            chl_data_source=...'
                write(error_unit,*) '            ...'
                write(error_unit,*) '____________________________________________________________________'
                write(error_unit,*) achar(27)//'[0m'
                write(error_unit,*)
            end if
            call par_abort(partit%MPI_COMM_FESOM, partit%mype)
            
        end if ! --> if (chl_data_source == 'Sweeney') then
    end if ! --> if (use_sw_pene) then

    !___________________________________________________________________________
    if (partit%mype==0) write(*,*) "DONE:  Ocean forcing initialization."
    if (partit%mype==0) write(*,*) 'Parts of forcing data (only constant in time fields) are read'

!#if defined(__recom)
!        ! OPEN and read namelist for SBC REcoM
!        open( unit=nm_sbc_unit+1, file='namelist.recom', form='formatted', access='sequential', status='old', iostat=iost )
!        if (iost == 0) then
!#if defined(__usetp)
!        if (partit%my_fesom_group==0) then
!#endif
!            if (mype==0) WRITE(*,*) '     file   : ', 'namelist.recom for sbc',' open ok'
!#if defined(__usetp)
!        endif !(partit%my_fesom_group==0) then
!#endif
!        else
!#if defined(__usetp)
!        if (partit%my_fesom_group==0) then
!#endif
!
!            if (mype==0) WRITE(*,*) 'ERROR: --> bad opening file   : ', 'namelist.recom for sbc',' ; iostat=',iost
!#if defined(__usetp)
!        endif !(partit%my_fesom_group==0) then
!#endif
!            call par_abort(partit%MPI_COMM_FESOM, partit%mype)
!            stop
!        endif
!        READ( nm_sbc_unit+1, nml=nam_rsbc, iostat=iost )
!        close( nm_sbc_unit+1 )
!#endif

      if (use_runoff_mapper) call read_runoff_mapper(make_full_path(runoff_basins_file), "arrival_point_id", runoff_radius, partit, mesh)

   END SUBROUTINE sbc_ini

#if defined (__recom)
   SUBROUTINE sbc_ini_recom(partit)
      !!---------------------------------------------------------------------
      !!                    ***  ROUTINE recom_sbc_ini ***
      !!
      !! ** Purpose : read the REcoM surface boundary condition namelist
      !!              (namelist.recom / nam_rsbc). Split out of sbc_ini so it
      !!              can be called independently from the REcoM init sequence.
      !!----------------------------------------------------------------------
      IMPLICIT NONE
      type(t_partit), intent(inout), target :: partit
      integer            :: iost  ! I/O status

      namelist /nam_rsbc/ fe_data_source, nm_fe_data_file, nm_aen_data_file, &
                           nm_river_data_file, nm_erosion_data_file, nm_co2_data_file, &
                           nm_hydrothermal_file, nm_hydrothermal_varname

      ! OPEN and read namelist for SBC REcoM
      open( unit=nm_sbc_unit+1, file='namelist.recom', form='formatted', access='sequential', status='old', iostat=iost )
      if (iost == 0) then
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
          if (partit%mype==0) WRITE(*,*) '     file   : ', 'namelist.recom for sbc',' open ok'
#if defined(__usetp)
        endif !(partit%my_fesom_group==0) then
#endif
      else
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
          if (partit%mype==0) WRITE(*,*) 'ERROR: --> bad opening file   : ', 'namelist.recom for sbc',' ; iostat=',iost
#if defined(__usetp)
        endif !(partit%my_fesom_group==0) then
#endif
          call par_abort(partit%MPI_COMM_FESOM, partit%mype)
          stop
      endif

      READ( nm_sbc_unit+1, nml=nam_rsbc, iostat=iost )
      close( nm_sbc_unit+1 )
   END SUBROUTINE sbc_ini_recom
#endif

   SUBROUTINE sbc_do(partit, mesh)
      use fesom_profiler, only: fesom_profiler_start, fesom_profiler_end
      !!---------------------------------------------------------------------
      !!                    ***  ROUTINE sbc_do ***
      !!
      !! ** Purpose : provide at each time-step: wind stress, ...
      !! ** Method  :
      !! ** Action  :
      !!----------------------------------------------------------------------
      use g_clock
!#if defined (__recom)
!      use recom_config
!      use recom_glovar
!      use REcoM_ciso
!#endif
      IMPLICIT NONE

      include 'netcdf.inc'
      real(real64) :: rdate ! date (absolute Julian day, must be real64)
      integer      :: fld_idx, i
      logical      :: do_rotation_wind, do_rotation_stre, force_newcoeff, update_monthly_flag
      integer      :: yyyy, dd, mm, flag_flpyr=0
      integer,   pointer   :: nc_Ntime, t_indx, t_indx_p1
      real(real64), pointer :: nc_time(:)
      character(len=MAX_PATH)               :: filename
      logical                               :: file_exist=.false.
!#if defined (__recom)
!      character(15)             :: CO2vari, Nvari
!      integer                   :: firstyearofcurrentCO2cycle, totnumyear, currentCO2year
!      character(4)              :: currentCO2year_char
!      real(kind=8), allocatable :: ncdata(:)
!      integer                   :: CO2start, CO2count
!      integer	                :: status, ncid, varid
!      logical                   :: do_read=.false.
!      integer                   :: n_lb
!      integer, dimension(2)     :: istart, icount
!      real(kind=8)              :: total_runoff
!#endif
      type(t_partit), intent(inout), target :: partit
      type(t_mesh),   intent(in),    target :: mesh
      

      force_newcoeff=.false.
      if (yearnew/=yearold) then
         ! use next set of forcing files
         call nc_sbc_ini_fillnames(yearnew)
         
         ! we assume that all NetCDF files have identical grid and time variable
         do fld_idx = 1, i_totfl
            call nc_readTimeGrid(sbc_flfi(fld_idx), partit)            
         end do
         force_newcoeff=.true.
      end if
      
      do_rotation_wind=.false.
      do_rotation_stre=.false.

      do fld_idx = 1, i_totfl
        ! compute model rdate based on the calendar option of the forcing file so
        ! match up
        rdate = real(julday(yearnew,1,1, sbc_flfi(fld_idx)%calendar ),real64)
        rdate = rdate+real(daynew-1,real64)+real(timenew,real64)/86400._real64-real(dt,real64)/86400._real64/2._real64

        !_______________________________________________________________________
        ! special case if include_fleapyear==False but the calendar of the forcing 
        ! is julian or gregorian, so has the potential to contain a fleapyear value 
        if ((include_fleapyear .eqv. .False.) .and.  &
            ((trim(sbc_flfi(fld_idx)%calendar).eq.'julian'             ) .or. &
             (trim(sbc_flfi(fld_idx)%calendar).eq.'gregorian'          ) .or. &
             (trim(sbc_flfi(fld_idx)%calendar).eq.'proleptic_gregorian') .or. &
             (trim(sbc_flfi(fld_idx)%calendar).eq.'standard'           ))) then

            ! Need to know what is the original year of the forcing file. In case of 
            ! ozgures problem where forcing files get re-linked it can happen that 
            ! non-leapyears are represented by a leapyear file thus the indexing 
            ! and counting needs to be adapted
            ! --> sbc_flfi(fld_idx)%year_orig ... year according to original time axis 
            ! --> sbc_flfi(fld_idx)%year      ... year according to filename 
            call is_fleapyr(sbc_flfi(fld_idx)%year_orig, flag_flpyr)

            ! here skip the 29.Feb (28 Feb is the 59 day in year) in the counting 
            ! go from 28.Feb directly to 1.Mar for the case the forcing file contains 
            ! a leapyear.
            if (flag_flpyr==1 .and. daynew>59) then 
                rdate = real(julday(yearnew,1,1, sbc_flfi(fld_idx)%calendar ),real64)
                rdate = rdate+real(daynew-1+1,real64)+real(timenew,real64)/86400._real64-real(dt,real64)/86400._real64/2._real64
            end if 
        end if 

        !_______________________________________________________________________ 
         nc_time  =>sbc_flfi(fld_idx)%nc_time
         t_indx_p1=>sbc_flfi(fld_idx)%t_indx_p1
         t_indx   =>sbc_flfi(fld_idx)%t_indx
         nc_Ntime =>sbc_flfi(fld_idx)%nc_Ntime
         if ( ((rdate > nc_time(t_indx_p1)) .and. (nc_time(t_indx) < nc_time(nc_Ntime))) .or. force_newcoeff) then
            ! get new coefficients for time interpolation on model grid for all data
            call fesom_profiler_start("sbc_getcoeff")
            call getcoeffld(fld_idx, rdate, partit, mesh)
            call fesom_profiler_end("sbc_getcoeff")
            if ((l_xwind .and. (fld_idx==i_xwind)) .and. rotated_grid) do_rotation_wind=.true.
            if ((l_xstre .and. (fld_idx==i_xstre)) .and. rotated_grid) do_rotation_stre=.true.
         endif
      end do

      if (do_rotation_wind) then
!$OMP PARALLEL DO
         do i=1, partit%myDim_nod2D+partit%eDim_nod2D
            call vector_g2r(coef_a(i_xwind,i), coef_a(i_ywind,i), mesh%coord_nod2D(1,i), mesh%coord_nod2D(2,i), 0)
            call vector_g2r(coef_b(i_xwind,i), coef_b(i_ywind,i), mesh%coord_nod2D(1,i), mesh%coord_nod2D(2,i), 0)
         end do
!$OMP END PARALLEL DO
      end if

      if (do_rotation_stre) then
!$OMP PARALLEL DO
         do i=1, partit%myDim_nod2D+partit%eDim_nod2D
            call vector_g2r(coef_a(i_xstre,i), coef_a(i_ystre,i), mesh%coord_nod2D(1,i), mesh%coord_nod2D(2,i), 0)
            call vector_g2r(coef_b(i_xstre,i), coef_b(i_ystre,i), mesh%coord_nod2D(1,i), mesh%coord_nod2D(2,i), 0)
         end do
!$OMP END PARALLEL DO
      end if
      
    !===========================================================================

    ! prepare a flag which checks whether to update monthly data (SSS, river runoff)
     update_monthly_flag=( (day_in_month==num_day_in_month(fleapyear,month) .AND. timenew==86400._WP) .OR. mstep==1  )

    !___________________________________________________________________________ 
    ! read in SSS for applying SSS restoring
    if (surf_relax_S > 0._WP) then
        if (sss_data_source=='CORE1' .or. sss_data_source=='CORE2') then
            if (update_monthly_flag) then
                i=month
                if (mstep > 1) i=i+1 
                if (i > 12) i=1
                if (partit%mype==0) write(*,*) 'Updating SSS restoring data for month     ', i 
                call read_other_NetCDF(make_full_path(nm_sss_data_file), 'SALT', i, Ssurf, .true., .true., partit, mesh) 
            end if
        end if
    end if

    !___________________________________________________________________________
    ! read in CHL for applying shortwave penetration
    if (use_sw_pene) then
        if (chl_data_source=='Sweeney') then
            if (update_monthly_flag) then
                i=month
                if (mstep > 1) i=i+1 
                if (i > 12) i=1
                if (partit%mype==0) write(*,*) 'Updating chlorophyll climatology for month ', i 
                call read_other_NetCDF(make_full_path(nm_chl_data_file), 'chl', i, chl, .true., .true., partit, mesh) 
            end if
        end if
    end if
     
    !___________________________________________________________________________
    ! runoff --> depends on simulated month
    if(runoff_data_source=='Dai09' .or. runoff_data_source=='JRA55') then
        ! its the time point for reading the runoff, always at the beginning of 
        ! a new month
        if(update_monthly_flag) then
        
            ! runnoff can be a monthly climatology
            if(runoff_climatology) then
                !climatology monthly mean
                i=month
                if (mstep > 1) i=i+1 
                if (i > 12) i=1
                if (partit%mype==0) write(*,*) 'Updating monthly climatology runoff for month ', i 
                filename=trim(make_full_path(nm_runoff_file))
                
                ! file existence has here been already checked in sbc_ini
                
            ! runnoff can be a monthly transient field over years
            else
                !monthly data
                i=month
                if (mstep > 1) i=i+1 
                if (i > 12) i=1
                if (partit%mype==0) write(*,*) 'Updating monthly runoff for month             ', i 
                filename=trim(make_full_path(nm_runoff_file))//cyearnew//'.nc' 
                
                ! check here if transient climatology file exists, quit model if 
                ! not 
                file_exist=.false.
                inquire(file=filename, exist=file_exist) 
                if (.not. file_exist) then   
                    if (partit%mype==0) then
                        write(error_unit,*)
                        write(error_unit,*) achar(27)//'[31m'
                        write(error_unit,*) '____________________________________________________________________'
                        write(error_unit,*) ' ERROR: file not found: ',trim(filename)
                        write(error_unit,*) '        --> check your namelist.focing'
                        write(error_unit,*) '            ...'
                        write(error_unit,*) '            nm_runoff_file    =...'
                        write(error_unit,*) '            ...'
                        write(error_unit,*) '____________________________________________________________________'
                        write(error_unit,*) achar(27)//'[0m'
                        write(error_unit,*)
                    end if
                    call par_abort(partit%MPI_COMM_FESOM, partit%mype)
                end if 
            
            end if ! --> if(runoff_climatology) then
            
            call read_2ddata_on_grid_NetCDF(filename,'runoff', i, runoff, partit, mesh)
            !kg/m2/s -> m/s
            runoff=runoff/1000.0_WP
            
        end if ! --> if(update_monthly_flag) then
    end if ! --> if(runoff_data_source=='Dai09' .or. ... 

      call data_timeinterp(rdate, partit)
   END SUBROUTINE sbc_do

#if defined (__recom)
SUBROUTINE sbc_do_recom(partit, mesh)
! ============================================================
!  Read surface atmospheric deposition for Fe, N, CO2
! ============================================================
    !!---------------------------------------------------------------------
    !!                    ***  ROUTINE sbc_do_recom ***
    !!
    !! ** Purpose : provide at each time-step: REcoM atmospheric and
    !!              riverine boundary conditions (CO2, Fe, N, rivers,
    !!              erosion)
    !! ** Method  :
    !! ** Action  :
    !!----------------------------------------------------------------------
    use g_clock
    use recom_config
    use recom_glovar
    use REcoM_ciso
    IMPLICIT NONE

    integer      :: i
    logical      :: update_monthly_flag
    integer      :: flag_flpyr=0
    character(len=MAX_PATH)               :: filename
    character(15)             :: CO2vari, Nvari
    integer                   :: firstyearofcurrentCO2cycle, totnumyear, currentCO2year
    character(4)              :: currentCO2year_char
    real(kind=8), allocatable :: ncdata(:)
    integer                   :: CO2start, CO2count
    integer                   :: status, ncid, varid, ierror, n
    integer                   :: n_lb
    integer, dimension(2)     :: istart, icount
    real(kind=8)              :: total_runoff
    type(t_partit), intent(inout), target :: partit
    type(t_mesh),   intent(in),    target :: mesh


        update_monthly_flag=( (day_in_month==num_day_in_month(fleapyear,month) .AND. timenew==86400._WP) .OR. mstep==1)

    ! ----------------------------------------------------------------
    !  Atmospheric CO2: read at the first step of the job and of 
    !  each new year
    ! ----------------------------------------------------------------

    if (mstep == 1 .or. yearnew /= yearold) then

        ! --- Source: Atmospheric box model ---
        if (use_atbox) then  
            AtmCO2(:) = x_co2atm(1)

            if (ciso) then 
                AtmCO2_13(:) = x_co2atm_13(1)
                if (ciso_14) AtmCO2_14(:,1) = x_co2atm_14(1)
            end if

        ! --- Source: Prescribed CO2 values ---
        else

            if (constant_CO2) then
                AtmCO2(:) = CO2_for_spinup
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
                if (partit%mype == 0) then
                    write(*,*) 'Constant_CO2   = ', CO2_for_spinup
                    write(*,*) 'Atm CO2        = ', AtmCO2
            end if
#if defined(__usetp)
        endif
#endif

                if (ciso) then
                    AtmCO2_13 = CO2_for_spinup * (1. + 0.001 * delta_co2_13)

                    if (ciso_14) then
                        ! Atmospheric 14C varies with latitude
                        do i=1, partit%myDim_nod2D
                            lat_val = mesh%geo_coord_nod2D(2,i) / rad

                            if (ciso_organic_14) then
!                               Convert Delta_14C to delta_14C
                                delta_co2_14 = (big_delta_co2_14(lat_zone(lat_val)) &
                                                + 2. * delta_co2_13 + 50.) &
                                                 / (0.95 - 0.002 * delta_co2_13)
                            else
!                               "Inorganic" 14C approximation: delta_14C := Delta_14C 
                                delta_co2_14 = big_delta_co2_14(lat_zone(lat_val))
                            end if

                            AtmCO2_14(lat_zone(lat_val),:) = CO2_for_spinup * (1. + 0.001 * delta_co2_14)
                        end do
                    end if
                end if

        else !Transient CO2 from file        
            filename=trim(make_clim_path(nm_co2_data_file))
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif

            if (partit%mype==0) write(*,*) 'Updating atmospheric CO2 for year ', yearnew,' from ', trim(filename)
#if defined(__usetp)
        endif !(partit%my_fesom_group==0) then
#endif

            ! Compute the CO2 year corresponding to the current FESOM cycle
            totnumyear                 = lastyearoffesomcycle-firstyearoffesomcycle+1
            firstyearofcurrentCO2cycle = lastyearoffesomcycle-numofCO2cycles*totnumyear+(currentCO2cycle-1)*totnumyear
    
            currentCO2year = firstyearofcurrentCO2cycle + (yearnew-firstyearoffesomcycle)+1

#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif    
            if(partit%mype==0) write(*,*) currentCO2year, firstyearofcurrentCO2cycle, yearnew, firstyearoffesomcycle
#if defined(__usetp)
        endif !(partit%my_fesom_group==0) then
#endif
            write(currentCO2year_char,'(i4)') currentCO2year
            CO2vari     = 'AtmCO2_'//currentCO2year_char

            ! open file
            status=nf90_open(filename, nf90_nowrite, ncid)
            if (status.ne.nf90_noerr)then
                write(error_unit,*) 'ERROR: CANNOT READ CO2 FILE CORRECTLY !!!!!'
                write(error_unit,*) 'Error in opening netcdf file '//filename
                call par_abort(partit%MPI_COMM_FESOM, partit%mype)
                stop
            endif
	
            ! Read 12-month CO2 array
            allocate(ncdata(12))
            status=nf90_inq_varid(ncid, CO2vari, varid)
            if (status /= nf90_noerr) then
                write(error_unit,*) 'ERROR: cannot read ', trim(CO2vari), ' from ', &
                                    trim(filename), ': ', trim(nf90_strerror(status))
                call par_abort(partit%MPI_COMM_FESOM, partit%mype)
                stop
            end if
            CO2start = 1
            CO2count = 12
            status=nf90_get_var(ncid, varid, ncdata, start=(/CO2start/), count=(/CO2count/))
            if (status /= nf90_noerr) then
                write(error_unit,*) 'ERROR: cannot read ', trim(CO2vari), ' from ', &
                                    trim(filename), ': ', trim(nf90_strerror(status))
                call par_abort(partit%MPI_COMM_FESOM, partit%mype)
                stop
            end if
            AtmCO2(:)=ncdata(:)
            deallocate(ncdata)
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
            if (partit%mype==0) write(*,*) 'Current carbon year=',currentCO2year
            if (partit%mype==0) write(*,*) 'Atm CO2=', AtmCO2
#if defined(__usetp)
        endif !(partit%my_fesom_group==0) then
#endif
            status=nf90_close(ncid)
        end if ! constant_CO2 / transient CO2
    end if   ! atmospheric box model or prescribed CO2 values   

!   Control output of atmospheric CO2 values
    if (partit%mype==0) then !OG
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
      print *,                "In atm_input: AtmCO2    = ", AtmCO2(1)
      if (ciso) then
        print *,              "              AtmCO2_13 = ", AtmCO2_13(1)
        if (ciso_14) print *, "              AtmCO2_14 = ", AtmCO2_14(:,1)
      end if
      if (use_atbox) print *, "              use_atbox = .true."
#if defined(__usetp)
        endif !(partit%my_fesom_group==0) then
#endif
    end if
  end if ! mstep == 1 .or. new year

    ! ----------------------------------------------------------------
    !  Iron (Fe) deposition
    ! ----------------------------------------------------------------
    if (fe_data_source=='Albani') then
        if (update_monthly_flag) then
            i=month
            if (mstep > 1) i=i+1
            if (i > 12) i=1
            filename=trim(make_clim_path(nm_fe_data_file))
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif 
            if (partit%mype==0) write(*,*) 'Updating iron climatology for month       ', i,' from ', trim(filename)
#if defined(__usetp)
        endif
#endif
            call read_2ddata_on_grid_NetCDF(filename,'DustClim', i, GloFeDust, partit, mesh)
        end if
    else
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif 
        if (partit%mype==0) write(*,*) 'Albani is switched off --> Check namelist.recom'
#if defined(__usetp)
        endif
#endif
    end if

    ! ----------------------------------------------------------------
    !  Nitrogen (N) deposition
    ! ----------------------------------------------------------------
    if (useAeolianN) then
! NDep<year> is one annual field (nod2d, no time dimension): read record 1
        if (mstep==1 .or. yearnew /= yearold) then ! first step of the job or of a new year
            i=1
!            if (mstep > 1) i=i+1 
!            if (i > 12) i=1
!            if (mype==0) write(*,*) 'Updating iron climatology for month ', i 
            filename=trim(make_clim_path(nm_aen_data_file))
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif

            if (partit%mype==0) write(*,*) 'Updating aeolian N deposition for year ', yearnew,' from ', trim(filename)
#if defined(__usetp)
        endif
#endif
            if (yearnew .gt. 2009) then
                Nvari = 'NDep2009'
            else if (yearnew .lt. 1850) then
                Nvari = 'NDep1850'
            else
                Nvari = 'NDep'//cyearnew
            endif

            call read_2ddata_on_grid_NetCDF(filename, Nvari, 1, GloNDust, partit, mesh)
        end if
    else
        GloNDust = 0.0_WP
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
        if (mstep==1 .and. partit%mype==0) write(*,*) 'useAeolianN is switched off'
#if defined(__usetp)
        endif
#endif
    end if

    !-----------------------------------------------------------------------------
    ! Configure river nutrient inputs
    !-----------------------------------------------------------------------------
    if (useRivers) then
!<  read riverine input
    ! *** River inputs are in mmol/m2/s ***
    ! add river nutrients as surface boundary condition (surface_bc function in oce_ale_tracers)
        if (recom_debug .and. partit%mype==0) print *, achar(27)//'[36m'//'   --> River_input'//achar(27)//'[0m'

        is_riverinput = 1.0d0

        if (update_monthly_flag) then
            i=month
            if (mstep > 1) i=i+1
            if (i > 12) i=1
            filename=trim(nm_river_data_file)
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
            if (partit%mype==0) write(*,*) 'Updating riverine restoring data for month', i,' from ', trim(filename)
#if defined(__usetp)
        endif
#endif
            call read_2ddata_on_grid_NetCDF(filename,'Alkalinity', i, RiverAlk2D, partit, mesh)
            ! write(*,*) mype, 'RiverAlk2D', maxval(RiverAlk2D(:)), minval(RiverAlk2D(:))        
            ! molar convertion of [CaCo3] * 2  -> [total Alkalinity]   
            RiverAlk2D = RiverAlk2D * 2

            call read_2ddata_on_grid_NetCDF(filename, 'DIC', i, RiverDIC2D, partit, mesh)
            ! write(*,*) mype, 'RiverDIC2D', maxval(RiverDIC2D(:)), minval(RiverDIC2D(:))     

            call read_2ddata_on_grid_NetCDF(filename, 'DIN', i, RiverDIN2D, partit, mesh)
            ! write(*,*) mype, 'RiverDIN2D', maxval(RiverDIN2D(:)), minval(RiverDIN2D(:))     

            call read_2ddata_on_grid_NetCDF(filename, 'DOC', i, RiverDOC2D, partit, mesh)
            ! write(*,*) mype, 'RiverDOC2D', maxval(RiverDOC2D(:)), minval(RiverDOC2D(:))     

            call read_2ddata_on_grid_NetCDF(filename, 'DON', i, RiverDON2D, partit, mesh)
            ! write(*,*) mype, 'RiverDON2D', maxval(RiverDON2D(:)), minval(RiverDON2D(:))     

            RiverDSi2D = RiverDIN2D * 16.0_WP / 15.0_WP
        end if
    else
        is_riverinput = 0.0d0
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
        if (partit%mype==0 .and. mstep==1) write(*,*) 'No riverine input'
#if defined(__usetp)
        endif
#endif
    end if

    !-----------------------------------------------------------------------------
    ! Riverine iron input
    !-----------------------------------------------------------------------------
    if (useRivFe) then
    ! River runoff (m/s) is multiplied with Fe concentration * muemolFe/m3 -> muemolFe/m2/s
    ! add river nutrients as surface boundary condition (surface_bc function in
    ! oce_ale_tracers)
        RiverFe = runoff * RiverFeConc
    else
        RiverFe = 0.0d0
    end if

! ******** Erosion (Nutrients) *********
    if (useErosion) then
!<  read erosion input
    ! *** River inputs are in mmol/m2/s ***
    ! add erosion nutrients as surface boundary condition (surface_bc function in oce_ale_tracers)
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
    if (recom_debug .and. partit%mype==0) print *, achar(27)//'[36m'//' --> Erosion_input'//achar(27)//'[0m'
#if defined(__usetp)
        endif
#endif

    is_erosioninput = 1.0d0

        if (update_monthly_flag) then
            i=month
            if (mstep > 1) i=i+1
            if (i > 12) i=1
            filename=trim(nm_erosion_data_file)
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
            if (partit%mype==0) write(*,*) 'Updating erosion restoring data for month ', i,' from ', trim(filename)
#if defined(__usetp)
        endif
#endif
            call read_2ddata_on_grid_NetCDF(filename,'POC', i, ErosionTOC2D, partit, mesh)
            ! write(*,*) mype, 'ErosionTOC2D', maxval(ErosionTOC2D(:)), minval(ErosionTOC2D(:))    

            call read_2ddata_on_grid_NetCDF(filename,'PON', i, ErosionTON2D, partit, mesh)
            ! write(*,*) mype, 'ErosionTON2D', maxval(ErosionTON2D(:)), minval(ErosionTON2D(:))        

            ! No silicates in erosion, we convert from nitrogen with redfieldian ratio     
            ErosionTSi2D=ErosionTON2D * 16.0_WP / 15.0_WP
        end if
    else
        is_erosioninput = 0.0d0
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
        if (partit%mype==0 .and. mstep==1) write(*,*) 'No erosion input'
#if defined(__usetp)
        endif
#endif
    end if

    !-----------------------------------------------------------------------------
    ! Sedimentary input
    !-----------------------------------------------------------------------------
!-Checking if files need to be opened---------------------------------------------
    if(use_MEDUSA .and. (sedflx_num .ne. 0)) then
        if (mstep == 1) then
            ! MEDUSA input needs to be renamed via jobscript
            nm_sed_data_file  = trim(ResultPath)//'medusa_flux2fesom.nc'
            allocate(ncdata(9))
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
            if (recom_debug .and. partit%mype==0) print *, achar(27)//'[36m'//'     --> Sed_input'//achar(27)//'[0m'
            if (partit%mype==0) write(*,*) 'Updating sedimentary input first time from', nm_sed_data_file
#if defined(__usetp)
        endif
#endif

!-Opening files--------------------------------------------------------------------

            call read_2ddata_on_grid_NetCDF(nm_sed_data_file, 'df_din', 1, GloSed(:,1), partit,mesh)
!      if (mype==0) write(*,*) mype, 'sediment DIN flux:', maxval(GloSed(:,1)), minval(GloSed(:,1))

            call read_2ddata_on_grid_NetCDF(nm_sed_data_file, 'df_dic', 1, GloSed(:,2), partit, mesh)
!      if (mype==0) write(*,*) mype, 'sediment DIC flux:', maxval(GloSed(:,2)), minval(GloSed(:,2))

            call read_2ddata_on_grid_NetCDF(nm_sed_data_file, 'df_alk', 1, GloSed(:,3), partit, mesh)
!      if (mype==0) write(*,*) mype, 'sediment Alk flux:', maxval(GloSed(:,3)), minval(GloSed(:,3))

            call read_2ddata_on_grid_NetCDF(nm_sed_data_file, 'df_dsi', 1, GloSed(:,4), partit, mesh)
!      if (mype==0) write(*,*) mype, 'sediment DSi flux:', maxval(GloSed(:,4)), minval(GloSed(:,4))

            call read_2ddata_on_grid_NetCDF(nm_sed_data_file, 'df_o2', 1, GloSed(:,5), partit, mesh)
!      if (mype==0) write(*,*) mype, 'sediment O2 flux:', maxval(GloSed(:,5)), minval(GloSed(:,5))

            if(ciso) then
                call read_2ddata_on_grid_NetCDF(nm_sed_data_file, 'df_dic13', 1, GloSed(:,6), partit, mesh)
!        if (mype==0) write(*,*) mype, 'sediment DIC13 flux:', maxval(GloSed(:,6)), minval(GloSed(:,6))
                if(ciso_14) then
                    call read_2ddata_on_grid_NetCDF(nm_sed_data_file, 'df_dic14', 1, GloSed(:,7), partit, mesh)
!        if (mype==0) write(*,*) mype, 'sediment DIC14 flux:', maxval(GloSed(:,7)), minval(GloSed(:,7))
                end if ! ciso_14
            end if ! ciso

! unit conversion
      GloSed(:,:)=GloSed(:,:)/86400

! read loopback fluxes from the same file
      if(add_loopback) then

#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
        if (partit%mype==0) write(*,*) 'adding loopback fluxes through runoff for the first time' !OG
#if defined(__usetp)
        endif
#endif

        istart = (/1,1/)
        icount = (/1,1/)
        ncdata = 0.d0

        total_runoff = 8.76d5*86400

        status=nf_open(nm_sed_data_file, nf_nowrite, ncid)
        if(status.ne.nf_noerr) call handle_err(status)

        status=nf_inq_varid(ncid, 'loopback_orgm_din', varid)
        if(status.ne.nf_noerr) call handle_err(status)
        status=nf_get_vara_double(ncid,varid,istart,icount,ncdata(1))
        if(status.ne.nf_noerr) call handle_err(status)
        if (recom_debug .and. partit%mype==0) write(*,*) partit%mype, 'loopback_orgm_din (mmolN/day):', ncdata(1) !OG

        status=nf_inq_varid(ncid, 'loopback_orgm_dic', varid)
        if(status.ne.nf_noerr) call handle_err(status)
        status=nf_get_vara_double(ncid,varid,istart,icount,ncdata(2))
        if(status.ne.nf_noerr) call handle_err(status)
        if (recom_debug .and. partit%mype==0) write(*,*) partit%mype, 'loopback_orgm_dic (mmolC/day):', ncdata(2) !OG

        status=nf_inq_varid(ncid, 'loopback_orgm_alk', varid)
        if(status.ne.nf_noerr) call handle_err(status)
        status=nf_get_vara_double(ncid,varid,istart,icount,ncdata(3))
        if(status.ne.nf_noerr) call handle_err(status)
        if (recom_debug .and. partit%mype==0) write(*,*) partit%mype, 'loopback_orgm_alk (mmolAlk/day):', ncdata(3) !OG

        status=nf_inq_varid(ncid, 'loopback_opal', varid)
        if(status.ne.nf_noerr) call handle_err(status)
        status=nf_get_vara_double(ncid,varid,istart,icount,ncdata(4))
        if(status.ne.nf_noerr) call handle_err(status)
        if (recom_debug .and. partit%mype==0) write(*,*) partit%mype, 'loopback_opal (mmolSi/day):', ncdata(4) !OG

        status=nf_inq_varid(ncid, 'loopback_caco3', varid)
        if(status.ne.nf_noerr) call handle_err(status)
        status=nf_get_vara_double(ncid,varid,istart,icount,ncdata(5))
        if(status.ne.nf_noerr) call handle_err(status)
        if (recom_debug .and. partit%mype==0) write(*,*) partit%mype, 'loopback_caco3 (mmolC/day):', ncdata(5) !OG

      if(ciso) then
        status=nf_inq_varid(ncid, 'loopback_orgm_dic13', varid)
        if(status.ne.nf_noerr) call handle_err(status)
        status=nf_get_vara_double(ncid,varid,istart,icount,ncdata(6))
        if(status.ne.nf_noerr) call handle_err(status)
        if (recom_debug .and. partit%mype==0) write(*,*) partit%mype, 'loopback_dic13:', ncdata(6)      !OG

        status=nf_inq_varid(ncid, 'loopback_caco313', varid)
        if(status.ne.nf_noerr) call handle_err(status)
        status=nf_get_vara_double(ncid,varid,istart,icount,ncdata(7))
        if(status.ne.nf_noerr) call handle_err(status)
        if (recom_debug .and. partit%mype==0) write(*,*) partit%mype, 'loopback_caco313:', ncdata(7)!OG

       if(ciso_14 .and. ciso_organic_14) then
        status=nf_inq_varid(ncid, 'loopback_orgm_dic14', varid)
        if(status.ne.nf_noerr) call handle_err(status)
        status=nf_get_vara_double(ncid,varid,istart,icount,ncdata(8))
        if(status.ne.nf_noerr) call handle_err(status)
        if (recom_debug .and. partit%mype==0) write(*,*) partit%mype, 'loopback_dic14:', ncdata(8) !OG

        status=nf_inq_varid(ncid, 'loopback_caco314', varid)
        if(status.ne.nf_noerr) call handle_err(status)
        status=nf_get_vara_double(ncid,varid,istart,icount,ncdata(9))
        if(status.ne.nf_noerr) call handle_err(status)
        if (recom_debug .and. partit%mype==0) write(*,*) partit%mype, 'loopback_caco314:', ncdata(9) !OG

       end if ! ciso_14 .and. ciso_organic_14
      end if ! ciso
        status=nf_close(ncid)

! calculating fluxes back to ocean surface through rivers (mmol/m2/s)
! converting from fluxes out of sediment to fluxes into the ocean
        do n_lb = 1,9
           lb_flux(:,n_lb) = -runoff*ncdata(n_lb)/total_runoff*lb_tscale
        end do

      end if ! add_loopback
      deallocate(ncdata)
        end if ! mstep == 1
    else ! if not use_MEDUSA or sedflx_num = 0
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
            if (mstep == 1) then
                if (partit%mype==0) write(*,*) 'sedimentary input from MEDUSA not used!' !OG
            endif
#if defined(__usetp)
        endif
#endif

    end if ! use_MEDUSA and sedflx_num not 0


END SUBROUTINE sbc_do_recom
#endif !defined(__recom)

   FUNCTION julday(yyyy, mm, dd, calendar)

   IMPLICIT NONE
      integer, INTENT(IN) :: mm, dd, yyyy
      integer             :: julday
      ! In this routine julday returns the Julian Day Number that begins at noon of the calendar     
      !    date specified by month mm, day dd , and year yyyy, all integer variables. Positive year
      !    signifies A.D.; negative, B.C. Remember that the year after 1 B.C. was 1 A.D. (from Num. Rec.)
      integer, PARAMETER  :: IGREG=15+31*(10+12*1582)
      ! Gregorian Calendar adopted Oct. 15, 1582.
      integer             :: ja,jm,jy
      character(len=*) :: calendar
      
      if (y_perpetual) then !to work with COREI forcing
         julday=0
         return
      end if
      if ((trim(calendar).eq.'julian'             ) .or. &
          (trim(calendar).eq.'gregorian'          ) .or. &
          (trim(calendar).eq.'proleptic_gregorian') .or. &
          (trim(calendar).eq.'standard'           )) then
         jy = yyyy
         if (jy == 0) STOP 'julday: there is no year zero'
         if (jy < 0) jy=jy+1
         if (mm > 2) then
            jm=mm+1
         else
            jy=jy-1
            jm=mm+13
         endif
         julday=int(365.25_WP*jy)+int(30.6001_WP*jm)+dd+1720995
         !Test whether to change to Gregorian Calendar.
         if (dd+31*(mm+12*yyyy) >= IGREG) then
            ja=int(0.01_WP*jy)
            julday=julday+2-ja+int(0.25_wp*ja)
         end if
       else
         julday=365*yyyy
       end if
   END FUNCTION julday


   SUBROUTINE calendar_date(julian, yyyy, mm, dd, calendar)

!  Converts a Julian day to a calendar date (year, month and day). Numerical Recipes
   IMPLICIT NONE
!
      integer,intent(in)  :: julian
      integer,intent(out) :: yyyy,mm,dd

      integer, parameter :: IGREG=2299161
      integer            :: ja,jb,jc,jd,je
      real(wp)           :: x
      character(len = *) :: calendar
      
      !
      !-----------------------------------------------------------------------
      if ((trim(calendar).eq.'julian'             ) .or. &
          (trim(calendar).eq.'gregorian'          ) .or. &
          (trim(calendar).eq.'proleptic_gregorian') .or. &
          (trim(calendar).eq.'standard'           )) then
         if (julian >= IGREG ) then
            x = ((julian-1867216)-0.25_WP)/36524.25_WP
            ja = julian+1+int(x)-int(0.25*x)
         else
            ja = julian
         end if

         jb = ja+1524
         jc = int(6680 + ((jb-2439870)-122.1_WP)/365.25_WP)
         jd = int(365*jc+(0.25_WP*jc))
         je = int((jb-jd)/30.6001_WP)

         dd = jb-jd-int(30.6001_WP*je)
         mm = je-1
         if (mm > 12) mm = mm-12
         yyyy = jc - 4715
         if (mm > 2) yyyy = yyyy-1
         if (yyyy <= 0) yyyy = yyyy-1
      else
         yyyy=int((real(julian)+1.e-12_WP)/365._WP)
         mm=-1 !not supported (no need so far)
         dd=-1 !not supported (no need so far)
      end if
      return
   END SUBROUTINE calendar_date

   SUBROUTINE sbc_end
      IMPLICIT NONE
      integer      :: fld_idx      
      do fld_idx = 1, i_totfl     
         DEALLOCATE( sbc_flfi(fld_idx)%nc_lon, sbc_flfi(fld_idx)%nc_lat, sbc_flfi(fld_idx)%nc_time)
      end do
      DEALLOCATE( sbc_flfi )
      DEALLOCATE( coef_a, coef_b, atmdata, time_t0, &
                  &  bilin_indx_i, bilin_indx_j,  &
                  &  qns, emp, qsr)
   END SUBROUTINE sbc_end

   SUBROUTINE check_nferr(iost,fname, partit)
   IMPLICIT NONE
      type(t_partit),          intent(inout), target :: partit
      character(len=MAX_PATH), intent(in)            :: fname
      integer, intent(in)                            :: iost

      if (iost .ne. NF90_NOERR) then
         write(error_unit,*) 'ERROR: I/O status= "',trim(nf90_strerror(iost)),'";',iost,' file= ',fname
         call par_abort(partit%MPI_COMM_FESOM, partit%mype)
         stop
      endif
   END SUBROUTINE check_nferr

   !=========================================================================
   ! Ocean-only forcing: read mask and fill land cells
   !=========================================================================
   SUBROUTINE read_forcing_ocean_mask(partit)
      !! Read ocean fraction mask from a separate NetCDF file and convert
      !! to integer mask (1=ocean, 0=land) based on ocean_mask_threshold.
      !! The mask file must have the same lon/lat grid as the forcing files.
      IMPLICIT NONE
      type(t_partit), intent(inout), target :: partit
      integer :: ncid, varid, dimid_lon, dimid_lat
      integer :: nlon, nlat, iost, ierror
      integer :: i, j
      real(4), allocatable :: sftof(:,:)
      real(4) :: miss
      logical :: has_missing

      ! Use grid dimensions from the first forcing field (all share the same grid)
      nlon = sbc_flfi(1)%nc_Nlon   ! includes +2 halo
      nlat = sbc_flfi(1)%nc_Nlat

      if (.not. allocated(forcing_ocean_mask)) then
         allocate(forcing_ocean_mask(nlon, nlat))
      end if
      forcing_ocean_mask = 1  ! default: all ocean (safe fallback)

      allocate(sftof(nlon, nlat))
      sftof = 0.0

      if (partit%mype == 0) then
         write(*,*) 'Ocean-only forcing: reading mask from ', trim(nm_ocean_mask_file)
         write(*,*) '  variable: ', trim(nm_ocean_mask_var), '  threshold: ', ocean_mask_threshold, '%'

         iost = nf90_open(trim(nm_ocean_mask_file), NF90_NOWRITE, ncid)
         if (iost /= NF90_NOERR) then
            write(*,*) 'ERROR: cannot open ocean mask file: ', trim(nm_ocean_mask_file)
            write(*,*) '       NetCDF error: ', trim(nf90_strerror(iost))
         end if
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      if (iost /= NF90_NOERR) then
         call par_abort(partit%MPI_COMM_FESOM, partit%mype)
      end if

      if (partit%mype == 0) then
         iost = nf90_inq_varid(ncid, trim(nm_ocean_mask_var), varid)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      if (iost /= NF90_NOERR) then
         if (partit%mype == 0) write(*,*) 'ERROR: variable not found in mask file: ', trim(nm_ocean_mask_var)
         call par_abort(partit%MPI_COMM_FESOM, partit%mype)
      end if

      ! Read the data (nlon-2 x nlat, excluding halo columns)
      if (partit%mype == 0) then
         ! Note: sftof in file is (lat, lon) but nf90_get_var maps to Fortran column-major
         ! The forcing grid reading convention in this module uses (lon, lat) with halos at columns 1 and nlon
         iost = nf90_get_var(ncid, varid, sftof(2:nlon-1, 1:nlat), &
                             start=(/1, 1/), count=(/nlon-2, nlat/))

         ! Check for missing_value attribute
         has_missing = (nf90_get_att(ncid, varid, 'missing_value', miss) == NF90_NOERR)
         if (.not. has_missing) then
            has_missing = (nf90_get_att(ncid, varid, '_FillValue', miss) == NF90_NOERR)
         end if

         ! Apply periodic boundary halos (same as nc_readTimeGrid does for lon)
         sftof(1, 1:nlat)    = sftof(nlon-1, 1:nlat)
         sftof(nlon, 1:nlat) = sftof(2, 1:nlat)

         iost = nf90_close(ncid)
      end if

      call MPI_BCast(sftof, nlon*nlat, MPI_REAL, 0, partit%MPI_COMM_FESOM, ierror)
      call MPI_BCast(has_missing, 1, MPI_LOGICAL, 0, partit%MPI_COMM_FESOM, ierror)
      if (has_missing) then
         call MPI_BCast(miss, 1, MPI_REAL, 0, partit%MPI_COMM_FESOM, ierror)
      end if

      ! Convert to integer mask: 1=ocean, 0=land
      do j = 1, nlat
         do i = 1, nlon
            if (has_missing .and. sftof(i,j) == miss) then
               forcing_ocean_mask(i,j) = 0
            else if (sftof(i,j) > real(ocean_mask_threshold, 4)) then
               forcing_ocean_mask(i,j) = 1
            else
               forcing_ocean_mask(i,j) = 0
            end if
         end do
      end do

      if (partit%mype == 0) then
         write(*,*) 'Ocean-only forcing: mask loaded.'
         write(*,*) '  Grid size (with halos): ', nlon, ' x ', nlat
         write(*,*) '  Ocean points: ', sum(forcing_ocean_mask), ' / ', nlon*nlat
      end if

      deallocate(sftof)
   END SUBROUTINE read_forcing_ocean_mask

   SUBROUTINE sbc_geom_setup(fld_idx, partit, mesh)
      ! stencil corners, extrapolation case and node position for getcoeffld, set once
      IMPLICIT NONE
      integer,        intent(in)            :: fld_idx
      type(t_partit), intent(inout), target :: partit
      type(t_mesh),   intent(in),    target :: mesh
      integer  :: ii, i, j, ip1, jp1, extrp, nlon, nlat
      real(wp) :: x, y
      nlon = sbc_flfi(fld_idx)%nc_Nlon
      nlat = sbc_flfi(fld_idx)%nc_Nlat
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ii, i, j, ip1, jp1, extrp, x, y)
      do ii = 1, partit%myDim_nod2D+partit%eDim_nod2D
         i = bilin_indx_i(fld_idx, ii)
         j = bilin_indx_j(fld_idx, ii)
         ip1 = i + 1
         jp1 = j + 1
         x  = mesh%geo_coord_nod2D(1,ii)/rad
         if (x < 0.0_WP) x=x+360._WP
         y  = mesh%geo_coord_nod2D(2,ii)/rad
         extrp = 0
         if ( i == 0 ) then
            i   = nlon
            ip1 = i
            extrp = extrp + 1
         end if
         if ( i == -1 ) then
            i   = 1
            ip1 = i
            extrp = extrp + 1
         end if
         if ( j == 0 ) then
            j   = nlat
            jp1 = j
            extrp = extrp + 2
         end if
         if ( j == -1 ) then
            j   = 1
            jp1 = j
            extrp = extrp + 2
         end if
         bilin_i0(fld_idx, ii) = i;   bilin_i1(fld_idx, ii) = ip1
         bilin_j0(fld_idx, ii) = j;   bilin_j1(fld_idx, ii) = jp1
         bilin_extrp(fld_idx, ii) = extrp
         bilin_x(fld_idx, ii) = x;    bilin_y(fld_idx, ii) = y
      end do
!$OMP END PARALLEL DO
   END SUBROUTINE sbc_geom_setup

   SUBROUTINE sbc_box_setup(fld_idx, partit)
      ! bounding box of the forcing cells the bilinear interpolation in getcoeffld touches on this rank
      IMPLICIT NONE
      integer,        intent(in)            :: fld_idx
      type(t_partit), intent(inout), target :: partit
      integer :: ii, i, j, ip1, jp1, i0, i1, j0, j1, nlon, nlat
      nlon = sbc_flfi(fld_idx)%nc_Nlon
      nlat = sbc_flfi(fld_idx)%nc_Nlat
      i0 = nlon; i1 = 1; j0 = nlat; j1 = 1
      do ii = 1, partit%myDim_nod2D+partit%eDim_nod2D
         i = bilin_indx_i(fld_idx, ii); j = bilin_indx_j(fld_idx, ii)
         ip1 = i + 1; jp1 = j + 1
         if (i ==  0) then; i = nlon; ip1 = i; end if
         if (i == -1) then; i = 1;    ip1 = i; end if
         if (j ==  0) then; j = nlat; jp1 = j; end if
         if (j == -1) then; j = 1;    jp1 = j; end if
         i0 = min(i0, i); i1 = max(i1, ip1); j0 = min(j0, j); j1 = max(j1, jp1)
      end do
      sbc_flfi(fld_idx)%box = (/i0, i1, j0, j1/)
   END SUBROUTINE sbc_box_setup

   SUBROUTINE sbc_box_alloc(fld_idx, partit)
      IMPLICIT NONE
      integer,        intent(in)            :: fld_idx
      type(t_partit), intent(inout), target :: partit
      type(flfi_type), pointer :: flf
      integer :: r, ierror, b(4)
      flf => sbc_flfi(fld_idx)
      b = flf%box
      allocate(flf%sbcdata_a(b(1):b(2), b(3):b(4)))
      allocate(flf%sbcdata_b(b(1):b(2), b(3):b(4)))
      if (partit%mype == flf%read_forcing_rootrank) then
         allocate(flf%all_box(4, 0:partit%npes-1))
      else
         allocate(flf%all_box(4, 0:0), flf%scat_counts(0:0), flf%scat_displs(0:0), flf%scat_pack(1))
      end if
      call MPI_Gather(b, 4, MPI_INTEGER, flf%all_box, 4, MPI_INTEGER, flf%read_forcing_rootrank, partit%MPI_COMM_FESOM, ierror)
      if (partit%mype == flf%read_forcing_rootrank) then
         allocate(flf%scat_counts(0:partit%npes-1), flf%scat_displs(0:partit%npes-1))
         do r = 0, partit%npes-1
            flf%scat_counts(r) = (flf%all_box(2,r)-flf%all_box(1,r)+1)*(flf%all_box(4,r)-flf%all_box(3,r)+1)
         end do
         flf%scat_displs(0) = 0
         do r = 1, partit%npes-1
            flf%scat_displs(r) = flf%scat_displs(r-1) + flf%scat_counts(r-1)
         end do
         allocate(flf%scat_pack(sum(flf%scat_counts)))
         allocate(flf%readbuf(flf%nc_Nlon, flf%nc_Nlat))
         if (partit%mype==0 .and. flag_debug) write(*,*) ' --> [forcing] box scatter: field ', fld_idx, ' cells sent per record ', &
                                                   sum(flf%scat_counts), ' of ', flf%nc_Nlon*flf%nc_Nlat*partit%npes, ' broadcast'
      end if
   END SUBROUTINE sbc_box_alloc

   SUBROUTINE sbc_box_distribute(fld_idx, time_index, boxdata, partit)
      use forcing_provider_async_module
      use fesom_profiler, only: fesom_profiler_start, fesom_profiler_end
      IMPLICIT NONE
      integer,        intent(in)            :: fld_idx, time_index
      real(4), dimension(:,:), pointer      :: boxdata
      type(t_partit), intent(inout), target :: partit
      type(flfi_type), pointer :: flf
      integer :: r, ii, jj, p, nlon, nlat, ierror, nbox
      flf => sbc_flfi(fld_idx)
      nlon = flf%nc_Nlon; nlat = flf%nc_Nlat
      call fesom_profiler_start("sbc_ioread")
      if (partit%mype == flf%read_forcing_rootrank) then
         call forcing_provider%get_forcingdata(i_totfl, fld_idx, flf%async_netcdf_allowed, trim(flf%file_name), yearnew, &
                                               trim(flf%var_name), time_index, flf%readbuf(2:nlon-1, 1:nlat))
      end if
      call fesom_profiler_end("sbc_ioread")
      if (partit%mype == flf%read_forcing_rootrank) then
         flf%readbuf(1,    1:nlat) = flf%readbuf(nlon-1, 1:nlat)
         flf%readbuf(nlon, 1:nlat) = flf%readbuf(2,      1:nlat)
      end if
      ! entered on every rank; only the reader fills
      call fesom_profiler_start("sbc_fill_land")
      if (partit%mype == flf%read_forcing_rootrank .and. use_ocean_only_forcing) call fill_land(flf%readbuf, nlon, nlat)
      call fesom_profiler_end("sbc_fill_land")
      if (partit%mype == flf%read_forcing_rootrank) then
         p = 0
         do r = 0, partit%npes-1
            do jj = flf%all_box(3,r), flf%all_box(4,r)
               do ii = flf%all_box(1,r), flf%all_box(2,r)
                  p = p + 1
                  flf%scat_pack(p) = flf%readbuf(ii, jj)
               end do
            end do
         end do
      end if
      nbox = size(boxdata)
      call fesom_profiler_start("sbc_scatterv")
      call MPI_Scatterv(flf%scat_pack, flf%scat_counts, flf%scat_displs, MPI_REAL, boxdata, nbox, MPI_REAL, &
                        flf%read_forcing_rootrank, partit%MPI_COMM_FESOM, ierror)
      call fesom_profiler_end("sbc_scatterv")
   END SUBROUTINE sbc_box_distribute

   SUBROUTINE sbc_redist_alloc(fld_idx, partit)
      ! schedule, built once, that brings each rank the cells its bilinear stencils use.
      ! Global index: file column + (row-1)*file columns; sbcdata(1) and sbcdata(nlon) are wrap columns.
      IMPLICIT NONE
      integer,        intent(in)            :: fld_idx
      type(t_partit), intent(inout), target :: partit
      type(flfi_type), pointer :: flf
      integer :: ii, i, j, k, c, b(4), nlon, nlat, nlon_f, nwant, nreq, ierr
      integer :: nodecomm, noderank, isroot, nnodes, shift
      logical, allocatable :: used(:,:)
      integer, allocatable :: gwant(:)
      flf => sbc_flfi(fld_idx)
      nlon = flf%nc_Nlon; nlat = flf%nc_Nlat; nlon_f = nlon - 2
      b = flf%box
      allocate(flf%sbcdata_a(b(1):b(2), b(3):b(4)), flf%sbcdata_b(b(1):b(2), b(3):b(4)))
      flf%sbcdata_a = 0.0; flf%sbcdata_b = 0.0

      allocate(used(b(1):b(2), b(3):b(4)))
      used = .false.
      do ii = 1, partit%myDim_nod2D+partit%eDim_nod2D
         used(bilin_i0(fld_idx,ii), bilin_j0(fld_idx,ii)) = .true.
         used(bilin_i1(fld_idx,ii), bilin_j0(fld_idx,ii)) = .true.
         used(bilin_i0(fld_idx,ii), bilin_j1(fld_idx,ii)) = .true.
         used(bilin_i1(fld_idx,ii), bilin_j1(fld_idx,ii)) = .true.
      end do
      if (use_ocean_only_forcing) then
         call sbc_redist_fill_setup(flf, used, b, nlon, nlat, nlon_f, gwant, nwant)
      else
      nwant = count(used)
      allocate(flf%rwant(2, max(1,nwant)), gwant(max(1,nwant)), flf%rout(max(1,nwant)))
      k = 0
      do j = b(3), b(4)
         do i = b(1), b(2)
            if (.not. used(i,j)) cycle
            k = k + 1
            c = i - 1
            if (i == 1)    c = nlon_f
            if (i == nlon) c = 1
            flf%rwant(:,k) = (/i, j/)
            gwant(k) = c + (j-1)*nlon_f
         end do
      end do
      end if
      deallocate(used)

      nreq = n_forcing_readers
      if (nreq == 0) then ! one reader per node
         call MPI_Comm_split_type(partit%MPI_COMM_FESOM, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, nodecomm, ierr)
         call MPI_Comm_rank(nodecomm, noderank, ierr)
         isroot = merge(1, 0, noderank == 0)
         call MPI_Allreduce(isroot, nnodes, 1, MPI_INTEGER, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
         call MPI_Comm_free(nodecomm, ierr)
         nreq = nnodes
      end if
      ! one reader per field, fields on different ranks (one decompression per reader and refresh)
      shift = 0
      if (n_forcing_readers == -1) then
         nreq  = 1
         shift = ((fld_idx-1) * partit%npes) / max(1, i_totfl)
      end if
      call redist_build_scatter(flf%rsched, gwant, nwant, nlon_f*nlat, nreq, partit%MPI_COMM_FESOM, flag_debug, ierr, &
                                min_block=nlon_f, reader_shift=shift)
      if (ierr /= 0) then
         write(error_unit,*) 'ERROR: forcing redist schedule failed for field ', fld_idx, ' on rank ', partit%mype, ' ierr=', ierr
         call par_abort(partit%MPI_COMM_FESOM, partit%mype)
      end if
      deallocate(gwant)

      ! whole rows covering this reader's block [first, last]
      if (flf%rsched%count > 0) then
         flf%rrow0 = (flf%rsched%first - 1)/nlon_f + 1
         flf%rnrow = (flf%rsched%last  - 1)/nlon_f + 1 - flf%rrow0 + 1
         flf%roff  = flf%rsched%first - (flf%rrow0 - 1)*nlon_f
      end if
      allocate(flf%rslab(max(1, nlon_f*flf%rnrow)))
      if (partit%mype==0) write(*,*) ' --> [forcing] redist: field ', fld_idx, ' readers ', flf%rsched%n_readers, &
                              ' cells received on rank 0 ', nwant, ' of ', nlon_f*nlat
   END SUBROUTINE sbc_redist_alloc

   SUBROUTINE sbc_redist_distribute(fld_idx, time_index, boxdata, partit)
      use fesom_profiler, only: fesom_profiler_start, fesom_profiler_end
      IMPLICIT NONE
      integer,        intent(in)            :: fld_idx, time_index
      real(4), dimension(:,:), pointer      :: boxdata
      type(t_partit), intent(inout), target :: partit
      type(flfi_type), pointer :: flf
      type(netcdf_reader_handle) :: fresh
      integer :: k, ierr
      logical :: ahead, hit
      flf => sbc_flfi(fld_idx)
      ! every rank takes the same branches: they depend on time_index, nc_Ntime and the year only
      ahead = trim(forcing_exchange)=='p2p_ahead'
      hit = ahead .and. flf%rx_ahead%active .and. flf%rahead_index == time_index .and. flf%rahead_year == yearnew
      call fesom_profiler_start("sbc_ioread")
      if (flf%rsched%count > 0) then
         if (flf%rfile_year /= yearnew) then
            if (flf%rfile%is_open()) then
               call flf%rfile%finalize()
               flf%rfile = fresh
            end if
            call flf%rfile%initialize(trim(flf%file_name), trim(flf%var_name))
            flf%rfile_year = yearnew
         end if
         if (.not. hit) call flf%rfile%read_netcdf_rows(time_index, flf%rrow0, flf%rnrow, flf%rslab)
      end if
      call fesom_profiler_end("sbc_ioread")
      call fesom_profiler_start("sbc_alltoallv")
      if (hit) then
         call redist_p2p_complete(flf%rsched, flf%rx_ahead, 1, ierr, flf%rout)
      else
         ! a record sent ahead that is not the one asked for is received and dropped
         if (flf%rx_ahead%active) call redist_p2p_complete(flf%rsched, flf%rx_ahead, 1, ierr)
         if (trim(forcing_exchange)=='alltoallv') then
            call redist_scatter_r4(flf%rsched, 1, flf%rslab(flf%roff:), flf%rout, partit%MPI_COMM_FESOM, ierr)
         else
            call redist_scatter_p2p_r4(flf%rsched, 1, flf%rslab(flf%roff:), flf%rout, partit%MPI_COMM_FESOM, ierr)
         end if
      end if
      call fesom_profiler_end("sbc_alltoallv")
      ! boxdata is a pointer dummy, so it keeps the box bounds
      if (use_ocean_only_forcing) then
         call fesom_profiler_start("sbc_fill_land")
         call sbc_redist_fill_apply(flf, boxdata)
         call fesom_profiler_end("sbc_fill_land")
      else
         do k = 1, flf%rsched%nwant
            boxdata(flf%rwant(1,k), flf%rwant(2,k)) = flf%rout(k)
         end do
      end if

      ! read the next record of this year's file and send it now; the next refresh only receives it
      if (ahead .and. time_index < flf%nc_Ntime) then
         call fesom_profiler_start("sbc_ioread")
         if (flf%rsched%count > 0) then
            if (.not. allocated(flf%rslab_ahead)) allocate(flf%rslab_ahead(size(flf%rslab)))
            call flf%rfile%read_netcdf_rows(time_index+1, flf%rrow0, flf%rnrow, flf%rslab_ahead)
         end if
         call fesom_profiler_end("sbc_ioread")
         call fesom_profiler_start("sbc_alltoallv")
         if (flf%rsched%count > 0) then
            call redist_p2p_post(flf%rsched, flf%rx_ahead, 1, flf%rslab_ahead(flf%roff:), partit%MPI_COMM_FESOM, 7400+fld_idx, ierr)
         else
            call redist_p2p_post(flf%rsched, flf%rx_ahead, 1, flf%rout, partit%MPI_COMM_FESOM, 7400+fld_idx, ierr)
         end if
         call fesom_profiler_end("sbc_alltoallv")
         flf%rahead_index = time_index + 1
         flf%rahead_year  = yearnew
      end if
   END SUBROUTINE sbc_redist_distribute

   SUBROUTINE fill_land(data, nlon, nlat)
      ! replayed land fill, checked once per rank against the original sweeps
      IMPLICIT NONE
      integer, intent(in)    :: nlon, nlat
      real(4), intent(inout) :: data(nlon, nlat)
      real(4), allocatable   :: ref(:,:)
      integer :: nbad
      if (nlon /= size(fill_iter,1) .or. nlat /= size(fill_iter,2)) then
         write(error_unit,*) 'ERROR: ocean-only forcing: field grid ', nlon, nlat, &
                             ' differs from the mask grid ', size(fill_iter,1), size(fill_iter,2)
         stop 1
      end if
      if (ocean_fill_reference) then
         call fill_land_from_ocean(data, forcing_ocean_mask, nlon, nlat)
         return
      end if
      if (.not. fill_checked) then
         allocate(ref(nlon, nlat))
         ref = data
         call fill_land_from_ocean(ref, forcing_ocean_mask, nlon, nlat)
      end if
      call fill_land_fast(data, nlon, nlat)
      if (.not. fill_checked) then
         nbad = count(transfer(data, 1, nlon*nlat) /= transfer(ref, 1, nlon*nlat))
         if (nbad /= 0) then
            write(error_unit,*) 'ERROR: ocean-only forcing: replayed land fill differs from the sweep in ', &
                                nbad, ' cells'
            stop 1
         end if
         write(*,*) 'Ocean-only forcing: replayed land fill checked against the sweep, bit-identical'
         deallocate(ref)
         fill_checked = .true.
      end if
   END SUBROUTINE fill_land

   SUBROUTINE fill_build_recipe(nlon, nlat)
      ! run fill_land_from_ocean's sweeps on the mask and record which neighbours each land
      ! cell averages, and whether each enters with its filled or its raw value
      IMPLICIT NONE
      integer, intent(in)  :: nlon, nlat
      integer, allocatable :: filled(:,:), first(:)
      integer :: iter, i, j, code, unfilled, max_iter, it, nit
      allocate(fill_iter(nlon, nlat), fill_code(nlon, nlat), filled(nlon, nlat))
      filled    = forcing_ocean_mask
      fill_iter = merge(0, -1, filled == 1)
      fill_code = 0
      max_iter  = max(nlon, nlat)
      do iter = 1, max_iter
         unfilled = 0
         do j = 1, nlat
            do i = 1, nlon
               if (filled(i,j) == 1) cycle
               code = 0
               if (i > 1    .and. filled(i-1,j) == 1) code = ior(code, nb_bits(fill_iter(i-1,j), 0))
               if (i < nlon .and. filled(i+1,j) == 1) code = ior(code, nb_bits(fill_iter(i+1,j), 1))
               if (j > 1    .and. filled(i,j-1) == 1) code = ior(code, nb_bits(fill_iter(i,j-1), 2))
               if (j < nlat .and. filled(i,j+1) == 1) code = ior(code, nb_bits(fill_iter(i,j+1), 3))
               if (code /= 0) then
                  fill_iter(i,j) = iter
                  fill_code(i,j) = code
                  filled(i,j)    = 1
               else
                  unfilled = unfilled + 1
               end if
            end do
         end do
         if (unfilled == 0) exit
      end do
      ! land cells in sweep order (bucket sort by sweep)
      nit = max(0, maxval(fill_iter))
      fill_nland = count(fill_iter >= 1)
      allocate(first(nit+1), fill_order(2, max(1, fill_nland)))
      first = 0
      do j = 1, nlat
         do i = 1, nlon
            if (fill_iter(i,j) >= 1) first(fill_iter(i,j)+1) = first(fill_iter(i,j)+1) + 1
         end do
      end do
      first(1) = 1
      do it = 2, nit+1
         first(it) = first(it) + first(it-1)
      end do
      do j = 1, nlat
         do i = 1, nlon
            it = fill_iter(i,j)
            if (it < 1) cycle
            fill_order(:, first(it)) = (/i, j/)
            first(it) = first(it) + 1
         end do
      end do
      deallocate(filled, first)
   CONTAINS
      integer function nb_bits(nb_iter, k)
         ! neighbour k is averaged; it enters filled if it was filled in an earlier sweep
         integer, intent(in) :: nb_iter, k
         nb_bits = ibset(0, k)
         if (nb_iter >= 1 .and. nb_iter < iter) nb_bits = ibset(nb_bits, k+4)
      end function nb_bits
   END SUBROUTINE fill_build_recipe

   SUBROUTINE fill_land_fast(data, nlon, nlat)
      ! fill_land_from_ocean's result in one pass: same operands, same order
      IMPLICIT NONE
      integer, intent(in)    :: nlon, nlat
      real(4), intent(inout) :: data(nlon, nlat)
      real(4), allocatable   :: raw(:,:)
      real(4)  :: sum_val
      integer  :: n, i, j, code, cnt
      allocate(raw(nlon, nlat))
      raw = data
      do n = 1, fill_nland
         i = fill_order(1,n); j = fill_order(2,n); code = fill_code(i,j)
         sum_val = 0.0
         cnt = 0
         if (btest(code,0)) then
            if (btest(code,4)) then
               sum_val = sum_val + data(i-1,j)
            else
               sum_val = sum_val + raw(i-1,j)
            end if
            cnt = cnt + 1
         end if
         if (btest(code,1)) then
            if (btest(code,5)) then
               sum_val = sum_val + data(i+1,j)
            else
               sum_val = sum_val + raw(i+1,j)
            end if
            cnt = cnt + 1
         end if
         if (btest(code,2)) then
            if (btest(code,6)) then
               sum_val = sum_val + data(i,j-1)
            else
               sum_val = sum_val + raw(i,j-1)
            end if
            cnt = cnt + 1
         end if
         if (btest(code,3)) then
            if (btest(code,7)) then
               sum_val = sum_val + data(i,j+1)
            else
               sum_val = sum_val + raw(i,j+1)
            end if
            cnt = cnt + 1
         end if
         data(i,j) = sum_val / real(cnt)
      end do
      deallocate(raw)
   END SUBROUTINE fill_land_fast

   SUBROUTINE sbc_redist_fill_setup(flf, used, b, nlon, nlat, nlon_f, gwant, nwant)
      ! raw cells the land fill of this rank's stencil cells reads, and the replay for those cells
      IMPLICIT NONE
      type(flfi_type),      intent(inout) :: flf
      integer,              intent(in)    :: b(4), nlon, nlat, nlon_f
      logical,              intent(in)    :: used(b(1):b(2), b(3):b(4))
      integer, allocatable, intent(out)   :: gwant(:)
      integer,              intent(out)   :: nwant
      logical, allocatable :: needraw(:,:)
      integer, allocatable :: fidx(:,:), ridx(:,:), stack(:,:)
      integer :: i, j, k, n, m, sp, code, ni, nj, c
      integer, parameter :: di(0:3) = (/-1, 1, 0, 0/), dj(0:3) = (/0, 0, -1, 1/)
      allocate(needraw(nlon, nlat), fidx(nlon, nlat), ridx(nlon, nlat), stack(2, max(1, fill_nland)))
      needraw = .false.; fidx = 0; ridx = 0
      ! closure: fidx marks land cells to fill (1 for now), needraw raw cells to receive
      sp = 0
      do j = b(3), b(4)
         do i = b(1), b(2)
            if (.not. used(i,j)) cycle
            if (fill_iter(i,j) >= 1) then
               if (fidx(i,j) == 0) then
                  fidx(i,j) = 1; sp = sp + 1; stack(:,sp) = (/i, j/)
               end if
            else
               needraw(i,j) = .true.
            end if
         end do
      end do
      do while (sp > 0)
         i = stack(1,sp); j = stack(2,sp); sp = sp - 1
         code = fill_code(i,j)
         do k = 0, 3
            if (.not. btest(code,k)) cycle
            ni = i + di(k); nj = j + dj(k)
            if (btest(code,k+4)) then
               if (fidx(ni,nj) == 0) then
                  fidx(ni,nj) = 1; sp = sp + 1; stack(:,sp) = (/ni, nj/)
               end if
            else
               needraw(ni,nj) = .true.
            end if
         end do
      end do
      deallocate(stack)
      ! raw cells: what this rank receives, in grid order
      nwant = count(needraw)
      allocate(flf%rwant(2, max(1,nwant)), gwant(max(1,nwant)), flf%rout(max(1,nwant)))
      k = 0
      do j = 1, nlat
         do i = 1, nlon
            if (.not. needraw(i,j)) cycle
            k = k + 1
            c = i - 1
            if (i == 1)    c = nlon_f
            if (i == nlon) c = 1
            flf%rwant(:,k) = (/i, j/)
            gwant(k) = c + (j-1)*nlon_f
            ridx(i,j) = k
         end do
      end do
      ! cells to fill, in sweep order: a filled operand always comes from an earlier sweep
      n = 0
      do m = 1, fill_nland
         i = fill_order(1,m); j = fill_order(2,m)
         if (fidx(i,j) == 0) cycle
         n = n + 1
         fidx(i,j) = n
      end do
      flf%nfev = n
      allocate(flf%fsrc(4, max(1,n)), flf%fcnt(max(1,n)), flf%fval(max(1,n)))
      flf%fsrc = 0
      do m = 1, fill_nland
         i = fill_order(1,m); j = fill_order(2,m)
         if (fidx(i,j) == 0) cycle
         n = fidx(i,j)
         code = fill_code(i,j)
         flf%fcnt(n) = 0
         do k = 0, 3
            if (.not. btest(code,k)) cycle
            ni = i + di(k); nj = j + dj(k)
            flf%fcnt(n) = flf%fcnt(n) + 1
            if (btest(code,k+4)) then
               flf%fsrc(flf%fcnt(n), n) = -fidx(ni,nj)
            else
               flf%fsrc(flf%fcnt(n), n) = ridx(ni,nj)
            end if
         end do
      end do
      ! stencil cells and where their value comes from
      flf%nout = count(used)
      allocate(flf%fout(3, max(1, flf%nout)))
      m = 0
      do j = b(3), b(4)
         do i = b(1), b(2)
            if (.not. used(i,j)) cycle
            m = m + 1
            if (fill_iter(i,j) >= 1) then
               flf%fout(:,m) = (/i, j, -fidx(i,j)/)
            else
               flf%fout(:,m) = (/i, j, ridx(i,j)/)
            end if
         end do
      end do
      deallocate(needraw, fidx, ridx)
   END SUBROUTINE sbc_redist_fill_setup

   SUBROUTINE sbc_redist_fill_apply(flf, boxdata)
      ! replay the land fill for this rank's cells from the received raw cells, as fill_land_fast
      IMPLICIT NONE
      type(flfi_type),                  intent(inout) :: flf
      real(4), dimension(:,:), pointer                :: boxdata
      real(4) :: sum_val
      integer :: k, m, s
      do k = 1, flf%nfev
         sum_val = 0.0
         do m = 1, flf%fcnt(k)
            s = flf%fsrc(m,k)
            if (s > 0) then
               sum_val = sum_val + flf%rout(s)
            else
               sum_val = sum_val + flf%fval(-s)
            end if
         end do
         flf%fval(k) = sum_val / real(flf%fcnt(k))
      end do
      do m = 1, flf%nout
         s = flf%fout(3,m)
         if (s > 0) then
            boxdata(flf%fout(1,m), flf%fout(2,m)) = flf%rout(s)
         else
            boxdata(flf%fout(1,m), flf%fout(2,m)) = flf%fval(-s)
         end if
      end do
   END SUBROUTINE sbc_redist_fill_apply

   SUBROUTINE fill_land_from_ocean(data, mask, nlon, nlat)
      !! Iteratively fill land cells with extrapolated ocean values.
      !! Each iteration, unfilled land cells that border filled cells
      !! receive the average of their filled neighbors (4-connectivity).
      !! Repeats until all cells are filled or max iterations reached.
      IMPLICIT NONE
      real(4),  intent(inout) :: data(nlon, nlat)
      integer,  intent(in)    :: mask(nlon, nlat)  ! 1=ocean, 0=land
      integer,  intent(in)    :: nlon, nlat

      integer  :: filled(nlon, nlat)
      real(4)  :: data_new(nlon, nlat)
      integer  :: iter, i, j, cnt, max_iter, unfilled_count
      real(4)  :: sum_val

      max_iter = max(nlon, nlat)  ! upper bound, enough to fill any grid
      filled = mask               ! initially, ocean cells are "filled"

      do iter = 1, max_iter
         unfilled_count = 0
         data_new = data
         do j = 1, nlat
            do i = 1, nlon
               if (filled(i,j) == 1) cycle  ! already has valid data
               sum_val = 0.0
               cnt = 0
               ! 4-connected neighbors
               if (i > 1    .and. filled(i-1,j) == 1) then
                  sum_val = sum_val + data(i-1,j)
                  cnt = cnt + 1
               end if
               if (i < nlon .and. filled(i+1,j) == 1) then
                  sum_val = sum_val + data(i+1,j)
                  cnt = cnt + 1
               end if
               if (j > 1    .and. filled(i,j-1) == 1) then
                  sum_val = sum_val + data(i,j-1)
                  cnt = cnt + 1
               end if
               if (j < nlat .and. filled(i,j+1) == 1) then
                  sum_val = sum_val + data(i,j+1)
                  cnt = cnt + 1
               end if
               if (cnt > 0) then
                  data_new(i,j) = sum_val / real(cnt)
                  filled(i,j) = 1
               else
                  unfilled_count = unfilled_count + 1
               end if
            end do
         end do
         data = data_new
         if (unfilled_count == 0) exit
      end do
   END SUBROUTINE fill_land_from_ocean

   SUBROUTINE binarysearch(length, array, value, ind)!, delta)
      ! Given an array and a value, returns the index of the element that
      ! is closest to, but less than, the given value.
      ! Uses a binary search algorithm.
      ! "delta" is the tolerance used to determine if two values are equal
      ! if ( abs(x1 - x2) <= delta) then
      !    assume x1 = x2
      ! endif
      !org. source from: https://github.com/cfinch/Shocksolution_Examples/blob/master/FORTRAN/BilinearInterpolation/interpolation.f90

      IMPLICIT NONE
      integer,  intent(in) :: length
      real(wp), dimension(length), intent(in) :: array
      real(wp), intent(in) :: value
   !   real, intent(in), optional :: delta

   !   integer :: binarysearch
      integer, intent(out) :: ind

      integer :: left, middle, right
      real(wp):: d

   !   if (present(delta) .eqv. .true.) then
   !      d = delta
   !   else
      d = 1e-9_WP
   !   endif
      left = 1
      right = length
      do
         if (left > right) then
            exit
         endif
         middle = nint((left+right) / 2.0_WP)
         if ( abs(array(middle) - value) <= d) then
            ind = middle
            return
         else if (array(middle) > value) then
            right = middle - 1
         else
            left = middle + 1
         end if
      end do
      ind = right
   END SUBROUTINE binarysearch

   SUBROUTINE binarysearch_r8(length, array, value, ind)
      ! real64 counterpart of binarysearch(), used for the forcing TIME axis.
      ! The time axis must stay double (an absolute Julian day loses 6 h of
      ! resolution in float32), so the search over it needs a real64 signature.
      ! A generic interface cannot be used because in a DP build WP == real64 and
      ! the two module procedures would be ambiguous; hence a distinct name.
      IMPLICIT NONE
      integer,      intent(in)  :: length
      real(real64), dimension(length), intent(in) :: array
      real(real64), intent(in)  :: value
      integer,      intent(out) :: ind
      integer :: left, middle, right
      real(real64) :: d
      d = 1e-9_real64
      left = 1
      right = length
      do
         if (left > right) then
            exit
         endif
         middle = nint((left+right) / 2.0_real64)
         if ( abs(array(middle) - value) <= d) then
            ind = middle
            return
         else if (array(middle) > value) then
            right = middle - 1
         else
            left = middle + 1
         end if
      end do
      ind = right
   END SUBROUTINE binarysearch_r8

!-----------------------------------------------------------------------
! This subroutine taken from GOTM src, used to compare with our old fluxes,
!   original code from (see description of code)
!BOP
!
! !ROUTINE: Heat and momentum fluxes according to Fairall et al.
!
! !INTERFACE:
   subroutine fairall(sst,airt,u10,v10,precip,qs,qa,rhoa,evap,taux,tauy,qe,qh)
!
! !DESCRIPTION:
!  The surface momentum flux vector, $(\tau_x^s,\tau_y^s)$,
!  in [N\,m$^{-2}$],
!  the latent heat flux, $Q_e$,
!  and the sensible heat flux, $Q_h$, both in [W\,m$^{-2}$]
!  are calculated here according to the \cite{Fairalletal96a} bulk
!  formulae, which are build on the Liu-Katsaros-Businger
!  (\cite{Liuetal79}) method.
!  Cool skin and warm layer effects are considered according to the
!  suggestions of \cite{Fairalletal96b}.
!
!  The air temperature {\tt airt} and the sea surface temperature
!  {\tt sst} may be given in Kelvin or Celsius:
!  if they are $>$ 100 - Kelvin is assumed.
!
!  This piece of code has been adapted from the COARE code originally
!  written by David Rutgers and Frank Bradley - see
!  http://www.coaps.fsu.edu/COARE/flux\_algor/flux.html.
!
! !USES:
!   use airsea_variables, only: const06,rgas,rho_0,g,rho_0,kappa
!   use airsea_variables, only: qs,qa,rhoa
!   use airsea_variables, only: cpa,cpw
!   use airsea, only: rain_impact,calc_evaporation
   IMPLICIT NONE
!
! !INPUT PARAMETERS:
   real(wp), intent(in)                :: sst,airt,u10,v10,precip
   real(wp), intent(in)                :: qa ! specific humidity (kg/kg)
   real(wp), intent(in)                :: qs ! saturation specific humidity
   real(wp), intent(in)                :: rhoa ! air density
!
! !INPUT/OUTPUT PARAMETERS:
   real(wp), intent(out)               :: evap
!
! !OUTPUT PARAMETERS:
   real(wp), intent(out)               :: taux,tauy,qe,qh
!
! !REVISION HISTORY:
!  Original author(s): Adolf Stips
!
! !DEFINED PARAMETERS:
!  Fairall LKB roughness Reynolds number to Von Karman
   real(wp),parameter        :: fdg = 1.0          ! non-dimensional

!  Beta parameter evaluated from Fairall low windspeed turbulence data.
   real(wp),parameter        :: beta = 1.2         ! non-dimensional

!  Zabl      Height (m) of atmospheric boundary layer.
   real(wp),parameter        :: Zabl = 600.0       ! in [m]

   real(wp), parameter       :: r3 = 1.0/3.0
!
!  Liu et al. (1979) look-up table coefficients to compute roughness
!  Reynolds number for temperature (rt) and moisture (rq) as a
!  function of wind Reynolds number (rr):
!
!       rt = Liu_a(:,1) * Rr   ** Liu_b(:,1)    temperature
!       rq = Liu_a(:,2) * Rr   ** Liu_b(:,2)    moisture
!
   real(wp),parameter, dimension(8,2) :: Liu_a = reshape ( &
                 (/ 0.177,  1.376,    1.026,      1.625,   &
                    4.661, 34.904, 1667.190, 588000.0,     &
                    0.292,  1.808,    1.393,      1.956,   &
                    4.994, 30.709, 1448.680, 298000.0 /),  &
                 (/ 8, 2 /) )

   real(wp),parameter, dimension(8,2) :: Liu_b = reshape ( &
                 (/  0.0,    0.929, -0.599, -1.018,        &
                    -1.475, -2.067, -2.907, -3.935,        &
                     0.0,    0.826, -0.528, -0.870,        &
                    -1.297, -1.845, -2.682, -3.616 /),     &
                 (/ 8, 2 /) )

   real(wp),parameter, dimension(9) :: Liu_Rr =            &
                 (/    0.0,  0.11,   0.825,   3.0,         &
                      10.0, 30.0,  100.0,   300.0,         &
                    1000.0 /)
!
!  Height (m) of surface air temperature measurement.
   real(wp), parameter       ::  zt= 2.0
!  Height (m) of surface air humidity measurement
   real(wp), parameter       ::  zq= 2.0
!  Height (m) of surface winds measurement
   real(wp), parameter       ::  zw= 10.0
   integer,  parameter       :: itermax = 20

   real(wp), parameter       :: wgust=0.0


!   real(wp)                    :: psi

   real(wp), parameter         :: cpa=1008.
   real(wp), parameter         :: cpw=3985.
   real(wp), parameter         :: emiss=0.97
   real(wp), parameter         :: bolz=5.67e-8
   real(wp), parameter         :: kelvin=273.16
   real(wp), parameter         :: const06=0.62198
   real(wp), parameter         :: rgas = 287.1    !
   real(wp), parameter         :: g = 9.81        ! [m/s2]
   real(wp), parameter         :: rho_0 = 1025.   ! [kg/m3]
   real(wp), parameter         :: kappa = 0.41    ! von Karman
   logical                     :: rain_impact = .true.
   logical                     :: calc_evaporation =.true.

! !LOCAL VARIABLES:
   real(wp)                  :: tmp,cff,wgus
   real(wp)                  :: L
   real(wp)                  :: Cd
   real(wp)                  :: ta,ta_k,tw,tw_k
   integer                   :: ier,iter,k
   real(wp)                  :: vis_air
   real(wp)                  :: tpsi,qpsi,wpsi,ZWoL,oL,ZToL,ZQoL,ZoW,ZoT, ZoQ
   real(wp)                  :: Wstar,Tstar, Qstar, delQ, delT, rr,rt,rq
   real(wp)                  :: TVstar,Bf, upvel,delw,Wspeed, w
   real(wp)                  :: ri,cd_rain
   real(wp)                  :: x1,x2,x3
   real(wp)                  :: x
   real(wp)                  :: rainfall
   real(wp), parameter       :: eps=1.0e-12
!EOP
!-----------------------------------------------------------------------
!BOC
   evap = 0.0_wp
   w = sqrt(u10*u10+v10*v10)

   if (sst .lt. 100._WP) then
      tw  = sst
      tw_k= sst+kelvin
   else
      tw  = sst-kelvin
      tw_k= sst
   end if

   if (airt .lt. 100._WP) then
      ta_k  = airt + kelvin
      ta = airt
   else
      ta  = airt - kelvin
      ta_k = airt
   end if

!
!  Initialize.
!
   qe   = 0.0_wp
   qh   = 0.0_wp
   taux = 0.0_wp
   tauy = 0.0_wp
   delw=sqrt(w*w+wgust*wgust)
   if (delw .ne. 0.0_WP) then
!-----------------------------------------------------------------------
!     Compute Monin-Obukhov similarity parameters for wind (Wstar),
!     heat (Tstar), and moisture (Qstar), Liu et al. (1979).
!-----------------------------------------------------------------------

!     Kinematic viscosity of dry air (m2/s), Andreas (1989).
      vis_air=1.326e-5_WP*(1.0_WP+ta*(6.542e-3_WP+ta*(8.301e-6_WP-4.84e-9_WP*ta)))

!     Compute latent heat of vaporization (J/kg) at sea surface
      L = (2.501_WP-0.00237_WP*tw)*1.e6_WP
!
!     Assume that wind is measured relative to sea surface and include
!     gustiness.
!     Initialize.
      ier = 0
      delq=qa-qs
      delt=ta-tw

!     Initial guesses for Monin-Obukhov similarity scales.
      ZWoL=0.0_WP
      ZoW=0.0005_WP
      Wstar=0.04_WP*delw
      Tstar=0.04_WP*delt
      Qstar=0.04_WP*delq
      TVstar=Tstar*(1.0_WP+0.61_WP*qa)+0.61_WP*ta_k*Qstar

!     Compute Richardson number.
      ri=g*zw*(delt+0.61_WP*ta_k*delq)/(ta_k*delw*delw)

!     Fairall computes turbulent fluxes only if Ri< 0.25
      if ( ri .le. 0.25_WP) then
!        Iterate until convergence or when IER is negative.  It usually
!        converges within four iterations.
         do iter=1,itermax
            if ( ier .ge. 0 ) then
!              Compute Monin-Obukhov stability parameter, Z/L.
               oL=g*kappa*TVstar/(ta_k*(1.0_WP+0.61_WP*qa)*Wstar*Wstar)
               ZWoL=zw*oL
               ZToL=zt*oL
               ZQoL=zq*oL

!              Evaluate stability functions at Z/L.
               wpsi=psi(1,ZWoL)
               tpsi=psi(2,ZToL)
               qpsi=psi(2,ZQoL)

!              Compute wind scaling parameters, Wstar.
               ZoW=0.011_WP*Wstar*Wstar/g+0.11_WP*vis_air/Wstar
               Wstar=delw*kappa/(log(zw/ZoW)-wpsi)

!              Computes roughness Reynolds number for wind (Rr), heat (Rt),
!              and moisture (Rq). Use Liu et al. (1976) look-up table to
!              compute "Rt" and "Rq" as function of "Rr".
               rr=ZoW*Wstar/vis_air
               if ((rr .ge. 0.0_WP).and.(rr .lt. 1000.0_WP)) then
                  do k=1,8
                     if ((liu_rr(k).le.rr).and.(rr .lt. liu_rr(k+1))) then
                        rt=liu_a(k,1)*rr**liu_b(k,1)
                        rq=liu_a(k,2)*rr**liu_b(k,2)
                     end if
                  end do

!                Compute heat and moisture scaling parameters,
!                Tstar and Qstar.
                  cff=vis_air/Wstar
                  ZoT=rt*cff
                  ZoQ=rq*cff
                  cff=kappa*fdg
                  Tstar=(delt)*cff/(log(zt/ZoT)-tpsi)
                  Qstar=(delq)*cff/(log(zq/ZoQ)-qpsi)

!                 Compute gustiness in wind speed.
                  TVstar=Tstar*(1.0_WP+0.61_WP*qa)+0.61_WP*ta_k*Qstar
                  bf=-g/ta_k*Wstar*TVstar
                  if (bf .gt. 0) then
                     wgus=beta*(bf*Zabl)**r3
                  else
                     wgus=0.0_wp
                  end if
                  delw=sqrt(w*w+wgus*wgus)
               else
                  ier = -2
               end if
            end if
         end do

!        Compute transfer coefficients for momentun (Cd), heat (Ch),
!        and moisture (Ce).
         if (ier .ge. 0) then
            Wspeed=sqrt(w*w+wgus*wgus)
            Cd=Wstar*Wstar/(Wspeed*Wspeed)

!           Compute turbulent sensible heat flux (W/m2), qe.
!           out of ocean is negative
            qe=cpa*rhoa*Wstar*Tstar

!           compute sensible heatflux due to rain fall
            if (rain_impact) then
!              units of qs and qa - should be kg/kg
               rainfall=precip * 1000._WP ! (convert from m/s to kg/m2/s)
               x1 = 2.11e-5_WP*(ta_k/kelvin)**1.94_WP
               x2 = 0.02411_WP*(1.0_WP+ta*(3.309e-3_WP-1.44e-6_WP*ta))/(rhoa*cpa)
               x3 = qa * L /(rgas * ta_K * ta_K)
               cd_rain = 1.0_WP/(1.0_WP+const06*(x3*L*x1)/(cpa*x2))
               cd_rain = cd_rain*cpw*((tw-ta) + (qs-qa)*L/cpa)
               qe = qe - rainfall * cd_rain
            end if

!           Compute turbulent latent heat flux (W/m2), qh.
            qh=L*rhoa*Wstar*Qstar

!           Compute Webb correction (Webb effect) to latent heat flux
            upvel=-1.61_WP*Wstar*Qstar-(1.0_WP+1.61_WP*qa)*Wstar*Tstar/ta_k
            qh=qh-rhoa*L*upvel*qa

!           calculation of evaporation/condensation in m/s
            if (rain_impact .and. calc_evaporation) then
               evap = rhoa/rho_0*Wstar*Qstar
            else
               evap = 0.0_WP
            end if

!           Compute wind stress components (N/m2), Tau.
            cff=rhoa*Cd*Wspeed
            taux=(cff*u10)
            tauy=(cff*v10)

!           Compute momentum flux (N/m2) due to rainfall (kg/m2/s).
!           according to Caldwell and Elliott (1971, JPO)
            if ( rain_impact ) then
               tmp  = 0.85_WP * rainfall
               taux  = taux + tmp * u10
               tauy  = tauy + tmp * v10
            end if

         end if ! ier >0
      end if ! Ri < 0.25
      end if  !delw != 0.0

   return
   end subroutine fairall
!-----------------------------------------------------------------------
!BOP
!
! !ROUTINE: Calculate the humidity \label{sec:humidity}
!
! !INTERFACE:
   subroutine humidity(hum_method,hum,airp,tw,ta,qa,qs,rhoa,ea,es)
!
! !DESCRIPTION:
!
! This routine calculated the saturation vapour pressure at SST and at
! air temperature, as well as the saturation specific humidty and the
! specific humidity. For the latter, four methods are implemented,
! and the method has to be chosen in the namelist file {\tt airsea.nml}
! as parameter {\tt hum\_method}, see \sect{sec:init-air-sea} for details.
!
!
! !USES:
!   use airsea_variables, only: kelvin,const06,rgas
!   use airsea_variables, only: es,ea,qs,qa,rhoa
   IMPLICIT NONE
!
! !INPUT PARAMETERS:
   integer, intent(in)                 :: hum_method
   real(wp), intent(in)                :: hum,airp,tw,ta

   real(wp), intent(out)               :: qa ! specific humidity (kg/kg)
   real(wp), intent(out)               :: ea ! actual water vapor pressure in Pascal
   real(wp), intent(out)               :: es ! saturation vapor pressure
   real(wp), intent(out)               :: qs ! saturation specific humidity
   real(wp), intent(out)               :: rhoa ! air density
!
! !OUTPUT PARAMETERS:
!
! !REVISION HISTORY:
!  Original author(s): Adolf Stips, Hans Burchard & Karsten Bolding
!
! !DEFINED PARAMETERS:
   real(wp), parameter         :: kelvin=273.16
   real(wp), parameter         :: const06=0.62198
   real(wp), parameter         :: rgas = 287.1
!  Note shift of indices for coefficients compared to Lowe (1977, J. Appl. Met.)
   real(wp), parameter       :: a1=6.107799961
   real(wp), parameter       :: a2=4.436518521e-1
   real(wp), parameter       :: a3=1.428945805e-2
   real(wp), parameter       :: a4=2.650648471e-4
   real(wp), parameter       :: a5=3.031240396e-6
   real(wp), parameter       :: a6=2.034080948e-8
   real(wp), parameter       :: a7=6.136820929e-11
!
! !LOCAL VARIABLES:
   real(wp)        :: rh,twet,twet_k,dew,dew_k
!EOP
!-----------------------------------------------------------------------
!BOC
!  saturation vapor pressure - using SST
   es = a1 +tw*(a2+tw*(a3+tw*(a4+tw*(a5+tw*(a6+tw*a7)))))
   es = es * 100.0_WP ! Conversion millibar --> Pascal

!  correction for seawater, following Kraus 1972
!  correcting for salt water assuming 98% RH
   es=0.98_WP * es
!  saturation specific humidity
   qs = const06*es/(airp-0.377_WP*es)

!  must be also calcuated for airtemperature, depending on humidity input
!  see ../ncdf/ncdf_meteo.F90 for defined constants
   select case (hum_method)
      case (1) ! relative humidity in % given
         rh = 0.01_WP * hum
!        saturation vapor pressure at that air temperature
         ea = a1 +ta*(a2+ta*(a3+ta*(a4+ta*(a5+ta*(a6+ta*a7)))))
         ea = ea * 100.0_WP ! Conversion millibar --> Pascal
!        get actual vapor pressure
         ea = rh * ea
!        convert to specific humidity
         qa = const06*ea/(airp-0.377_WP*ea)
      case (2)  ! Specific humidity from wet bulb temperature
!        calculate the SVP at wet bulb temp then
!        use the psychrometer formula to get vapour pressure
!        See Smithsonian Met tables 6th Edition pg 366 eqn 3
!        Make sure this is in degC
         if (hum .lt. 100.0_WP ) then
            twet_k=hum + kelvin
            twet=hum
         else
            twet=hum - kelvin
            twet_k=hum
         end if
!        saturation vapor pressure at wet bulb temperature
         ea = a1 +twet*(a2+twet*(a3+twet*(a4+twet*(a5+twet*(a6+twet*a7)))))
         ea = ea * 100.0_WP ! Conversion millibar --> Pascal
!        actual vapor pressure
         ea = ea - 6.6e-4_WP*(1+1.15e-3_WP*twet)*airp*(ta-twet)
!        specific humidity in kg/kg
         qa = const06*ea/(airp-0.377_WP*ea)
      case (3)  ! Specific humidity from dew point temperature
         if (hum .lt. 100._WP) then
            dew = hum
            dew_k = hum + kelvin
         else
            dew = hum - kelvin
            dew_k = hum
         end if
         ea = a1 +dew*(a2+dew*(a3+dew*(a4+dew*(a5+dew*(a6+dew*a7)))))
         ea = ea * 100.0_WP ! Conversion millibar --> Pascal
         qa = const06*ea/(airp-0.377_WP*ea)
      case (4)
!        specific humidity in kg/kg is given
         qa = hum
!        actual water vapor pressure in Pascal
         ea = qa *airp/(const06+0.378_WP*qa)
      case default
         stop 'not a valid hum_method bulk_fluxes()'
   end select

   rhoa = airp/(rgas*(ta+kelvin)*(1.0_WP+const06*qa))

   return
   end subroutine humidity
!EOC

!-----------------------------------------------------------------------
! Copyright by the GOTM-team under the GNU Public License - www.gnu.org
!-----------------------------------------------------------------------


   function psi(iflag, ZoL)
!=======================================================================
!                                                                      !
!  This function evaluates the stability function, PSI, for wind       !
!  speed (iflag=1) or for air temperature and moisture (iflag=2)       !
!  profiles as function of the stability parameter, ZoL (z/L).         !
!                                                                      !
!  Reference:                                                          !
!                                                                      !
!    Liu, W.T., K.B. Katsaros, and J.A. Businger, 1979:  Bulk          !
!        parameterization of the air-sea exchange of heat and          !
!        water vapor including the molecular constraints at            !
!        the interface, J. Atmos. Sci, 36, 1722-1735.                  !
!                                                                      !
!=======================================================================
!
      real(wp)  :: psi
!
!  Imported variable declarations.
!
   integer,  intent(in) :: iflag
   real(wp), intent(in) :: ZoL
!
!  Local variable declarations.
!
   real(wp), parameter :: r3 = 1.0/3.0
   real(wp), parameter :: sqr3 = 1.7320508
   real(wp)            :: Fw, chic, chik, psic, psik

!  Initialize for the zero "ZoL" case.
!
   psi=0.0_WP
!
!  Unstable conditions.
!
   if (ZoL .lt. 0.0_WP) then
      chik=(1.0_WP-16.0_WP*ZoL)**0.25_WP
      if (iflag .eq. 1) then
         psik=2.0_WP*LOG(0.5_WP*(1.0_WP+chik))+LOG(0.5_WP*(1.0_WP+chik*chik))-   &
              2.0_WP*ATAN(chik)+ 0.5_WP*pi
      else if (iflag .eq. 2) then
            psik=2.0_WP*LOG(0.5_WP*(1.0_WP+chik*chik))
      end if
!
!  For very unstable conditions, use free-convection (Fairall).
!
      chic=(1.0_WP-12.87_WP*ZoL)**r3
      psic=1.5_WP*LOG(r3*(1.0_WP+chic+chic*chic))-                    &
         sqr3*ATAN((1.0_WP+2.0_WP*chic)/sqr3)+ pi/sqr3
!
!  Match Kansas and free-convection forms with weighting Fw.
!
      Fw=1.0_WP/(1.0_WP+ZoL*ZoL)
      psi=Fw*psik+(1.0_WP-Fw)*psic
!
!  Stable conditions.
!
   else if (ZoL .gt. 0.0_WP) then
      psi=-4.7_WP*ZoL
   end if

   return
   end function psi

!EOC
!-----------------------------------------------------------------------
!Copyright (C) 2007 - Adolf Stips
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!BOP
!
! !ROUTINE: Calculate the long-wave back radiation \label{sec:back-rad}
!
! !INTERFACE:
   subroutine back_radiation(method,dlat,tw,ta,cloud,ea,qa,qb)
!
! !DESCRIPTION:
!
! Here, the long-wave back radiation is calculated by means of one out
! of four methods, which depend on the value given to the parameter
! {\tt method}:
! {\tt method}=1: \cite{Clarketal74},
! {\tt method}=2: \cite{HastenrathLamb78},
! {\tt method}=3: \cite{Bignamietal95},
! {\tt method}=4: \cite{BerliandBerliand52}.
! It should ne noted that the latitude must here be given in degrees.
!
! !USES:
!   use airsea_variables, only: emiss,bolz
!   use airsea_variables, only: ea,qa
   IMPLICIT NONE
!
! !INPUT PARAMETERS:
   integer, intent(in)                 :: method
   real(wp), intent(in)                :: dlat,tw,ta,cloud
   real(wp), intent(in)                :: qa ! specific humidity (kg/kg)
   real(wp), intent(in)                :: ea ! actual water vapor pressure in Pascal
!
! !OUTPUT PARAMETERS:
   real(wp), intent(out)               :: qb
!
! !REVISION HISTORY:
!  Original author(s): Adols Stips, Hans Burchard & Karsten Bolding
!   real(wp), public, parameter         :: cpw=3985.
   real(wp), parameter         :: emiss=0.97
   real(wp), parameter         :: bolz=5.67e-8

! !LOCAL VARIABLES:

   integer, parameter   :: clark=1      ! Clark et al, 1974
   integer, parameter   :: hastenrath=2 ! Hastenrath and Lamb, 1978
   integer, parameter   :: bignami=3    ! Bignami et al., 1995 - Medsea
   integer, parameter   :: berliand=4   ! Berliand and Berliand, 1952 - ROMS


   real(wp), parameter, dimension(91)  :: cloud_correction_factor = (/ &
     0.497202,     0.501885,     0.506568,     0.511250,     0.515933, &
     0.520616,     0.525299,     0.529982,     0.534665,     0.539348, &
     0.544031,     0.548714,     0.553397,     0.558080,     0.562763, &
     0.567446,     0.572129,     0.576812,     0.581495,     0.586178, &
     0.590861,     0.595544,     0.600227,     0.604910,     0.609593, &
     0.614276,     0.618959,     0.623641,     0.628324,     0.633007, &
     0.637690,     0.642373,     0.647056,     0.651739,     0.656422, &
     0.661105,     0.665788,     0.670471,     0.675154,     0.679837, &
     0.684520,     0.689203,     0.693886,     0.698569,     0.703252, &
     0.707935,     0.712618,     0.717301,     0.721984,     0.726667, &
     0.731350,     0.736032,     0.740715,     0.745398,     0.750081, &
     0.754764,     0.759447,     0.764130,     0.768813,     0.773496, &
     0.778179,     0.782862,     0.787545,     0.792228,     0.796911, &
     0.801594,     0.806277,     0.810960,     0.815643,     0.820326, &
     0.825009,     0.829692,     0.834375,     0.839058,     0.843741, &
     0.848423,     0.853106,     0.857789,     0.862472,     0.867155, &
     0.871838,     0.876521,     0.881204,     0.885887,     0.890570, &
     0.895253,     0.899936,     0.904619,     0.909302,     0.913985, &
     0.918668 /)

   real(wp)                  :: ccf
   real(wp)                  :: x1,x2,x3
!
!EOP
!-----------------------------------------------------------------------
!BOC
!  calculate cloud correction factor,fortran counts from 1 !
   ccf= cloud_correction_factor(nint(abs(dlat))+1)

   select case(method)
      case(clark)
!        Clark et al. (1974) formula.
!        unit of ea is Pascal, must hPa
!        Black body defect term, clouds, water vapor correction
         x1=(1.0_WP-ccf*cloud*cloud)*(tw**4)
         x2=(0.39_WP-0.05_WP*sqrt(ea*0.01_WP))
!        temperature jump term
         x3=4.0_WP*(tw**3)*(tw-ta)
         qb=-emiss*bolz*(x1*x2+x3)
      case(hastenrath) ! qa in g(water)/kg(wet air)
!        Hastenrath and Lamb (1978) formula.
         x1=(1.0_WP-ccf*cloud*cloud)*(tw**4)
         x2=(0.39_WP-0.056_WP*sqrt(1000.0_WP*qa))
         x3=4.0_WP*(tw**3)*(tw-ta)
         qb=-emiss*bolz*(x1*x2+x3)
      case(bignami)
!        Bignami et al. (1995) formula (Med Sea).
!        unit of ea is Pascal, must hPa
         ccf=0.1762_WP
         x1=(1.0_WP+ccf*cloud*cloud)*ta**4
         x2=(0.653_WP+0.00535_WP*(ea*0.01_WP))
         x3= emiss*(tw**4)
         qb=-bolz*(-x1*x2+x3)
      case(berliand)
!        Berliand & Berliand (1952) formula (ROMS).
         x1=(1.0_WP-0.6823_WP*cloud*cloud)*ta**4
         x2=(0.39_WP-0.05_WP*sqrt(0.01_WP*ea))
         x3=4.0_WP*ta**3*(tw-ta)
         qb=-emiss*bolz*(x1*x2+x3)
      case default
   end select

   return
   end subroutine back_radiation
!EOC

!-----------------------------------------------------------------------
! Copyright by the GOTM-team under the GNU Public License - www.gnu.org
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!BOP
!
! !ROUTINE: Calculate the solar zenith angle \label{sec:swr}
!
! !INTERFACE:
   function solar_zenith_angle(yday,hh,dlon,dlat)
!
! !DESCRIPTION:
!  This subroutine calculates the solar zenith angle as being used both
!  in albedo_water() and short_wave_radiation(). The result is in degrees.
!
! !USES:
   IMPLICIT NONE
!
! !INPUT PARAMETERS:
   integer, intent(in)                 :: yday
   real(wp), intent(in)                :: hh
   real(wp), intent(in)                :: dlon,dlat
!
! !REVISION HISTORY:
!  Original author(s): Karsten Bolding
!
! !LOCAL VARIABLES:
   real(wp), parameter       :: deg2rad=pi/180.
   real(wp), parameter       :: rad2deg=180./pi

   real(wp)                  :: rlon,rlat
   real(wp)                  :: yrdays
   real(wp)                  :: th0,th02,th03,sundec
   real(wp)                  :: thsun,coszen

   real(wp)                  :: solar_zenith_angle
!EOP
!-----------------------------------------------------------------------
!BOC
!  from now on everything in radians
   rlon = deg2rad*dlon
   rlat = deg2rad*dlat

   yrdays=365.25_WP

   th0 = 2._WP*pi*yday/yrdays
   th02 = 2._WP*th0
   th03 = 3._WP*th0
!  sun declination :
   sundec = 0.006918_WP - 0.399912_WP*cos(th0) + 0.070257_WP*sin(th0)         &
           - 0.006758_WP*cos(th02) + 0.000907_WP*sin(th02)                 &
           - 0.002697_WP*cos(th03) + 0.001480_WP*sin(th03)
!  sun hour angle :
   thsun = (hh-12._WP)*15._WP*deg2rad + rlon

!  cosine of the solar zenith angle :
   coszen =sin(rlat)*sin(sundec)+cos(rlat)*cos(sundec)*cos(thsun)
   if (coszen .lt. 0.0_wp) coszen = 0.0_wp

   solar_zenith_angle = rad2deg*acos(coszen)

   return
   end function solar_zenith_angle
!EOC

!-----------------------------------------------------------------------
! Copyright by the GOTM-team under the GNU Public License - www.gnu.org
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!BOP
!
! !ROUTINE: Calculate the short--wave radiation \label{sec:swr}
!
! !INTERFACE:
   function short_wave_radiation(zenith_angle,yday,dlon,dlat,cloud)
!
! !DESCRIPTION:
!  This subroutine calculates the short--wave net radiation based on
!  solar zenith angle, year day, longitude, latitude, and fractional cloud cover.
!  No corrections for albedo - must be done by calls to albedo\_water() and
!  if ice is included albedo\_ice().
!  The basic formula for the short-wave radiation at the surface, $Q_s$,
!  has been taken from \cite{RosatiMiyacoda88}, who adapted the work
!  of \cite{Reed77} and \cite{SimpsonPaulson99}:
!
!  \begin{equation}
!  Q_s=Q_{tot} (1-0.62 C + 0.0019 \beta) (1-\alpha),
!  \end{equation}
!
!  with the total radiation reaching the surface under clear skies,
!  $Q_{tot}$, the fractional cloud cover, $C$, the solar noon altitude,
!  $\beta$, and the albedo, $\alpha$.
!  This piece of code has been taken the MOM-I (Modular Ocean Model)
!  version at the INGV (Istituto Nazionale di Geofisica e Vulcanologia,
!  see {\tt http://www.bo.ingv.it/}).
!
! !USES:
   IMPLICIT NONE
!
! !INPUT PARAMETERS:
   real(wp), intent(in)                :: zenith_angle
   integer, intent(in)                 :: yday
   real(wp), intent(in)                :: dlon,dlat
   real(wp), intent(in)                :: cloud
!
! !REVISION HISTORY:
!  Original author(s): Karsten Bolding & Hans Burchard
!
! !LOCAL VARIABLES:
   real(wp), parameter       :: deg2rad=pi/180.
   real(wp), parameter       :: rad2deg=180./pi

   real(wp), parameter       :: solar=1350.
   real(wp), parameter       :: eclips=23.439*deg2rad
   real(wp), parameter       :: tau=0.7
   real(wp), parameter       :: aozone=0.09

   real(wp)                  :: coszen,sunbet
   real(wp)                  :: qatten,qzer,qdir,qdiff,qtot,qshort
   real(wp)                  :: rlon,rlat,eqnx
   real(wp)                  :: yrdays

   real(wp)                  :: short_wave_radiation
!EOP
!-----------------------------------------------------------------------
!BOC
   coszen = cos(deg2rad*zenith_angle)
   if (coszen .le. 0.0_WP) then
      coszen = 0.0_WP
      qatten = 0.0_WP
   else
      qatten = tau**(1.0_wp/coszen)
   end if

   qzer  = coszen * solar
   qdir  = qzer * qatten
   qdiff = ((1.0_wp-aozone)*qzer - qdir) * 0.5_WP
   qtot  =  qdir + qdiff

!  from now on everything in radians
   rlon = deg2rad*dlon
   rlat = deg2rad*dlat

   yrdays=365._WP
   eqnx = (yday-81._WP)/yrdays*2._WP*pi
!  sin of the solar noon altitude in radians :
   sunbet=sin(rlat)*sin(eclips*sin(eqnx))+cos(rlat)*cos(eclips*sin(eqnx))
!  solar noon altitude in degrees :
   sunbet = asin(sunbet)*rad2deg

!  radiation as from Reed(1977), Simpson and Paulson(1979)
!  calculates SHORT WAVE FLUX ( watt/m*m )
!  Rosati,Miyakoda 1988 ; eq. 3.8
!  clouds from COADS perpetual data set
!#if 1
   qshort  = qtot*(1.0_WP-0.62_WP*cloud + .0019_WP*sunbet)
   if(qshort .gt. qtot ) then
      qshort  = qtot
   end if
!#else
!  original implementation
!   if(cloud .lt. 0.3) then
!      qshort  = qtot
!   else
!      qshort  = qtot*(1-0.62*cloud + 0.0019*sunbet)
!   endif
!#endif
   short_wave_radiation = qshort

   return
   end function short_wave_radiation
!EOC

    !___________________________________________________________________________
    ! make inserted string all in lower case and kick out weired mystery characters
    ! --> replaces 'space', '-' character with '_'
    function lowercase(string)
        implicit none
        character(len=:),allocatable :: lowercase, aux_string
        character(len=*)             :: string 
        character(len=48)            :: aux_string_end=''
        character(len=26)            :: cap  ='ABCDEFGHIJKLMNOPQRSTUVWXYZ'
        character(len=38)            :: small='abcdefghijklmnopqrstuvwxyz1234567890_'
        character(len=2)             :: replace='- '
        integer                      :: i, i1 ,pos_c, pos_s, pos_r
        i1 = 0
        aux_string = trim(string)
        do i=1,len_trim(aux_string)
            pos_c = index(cap,string(i:i))
            pos_s = index(small,string(i:i))
            pos_r = index(replace,string(i:i))
            ! there is problem in the JRA55 calendar attribut string, at the end of
            ! that string there is a character which is not seeable, which is no letter 
            ! and also no whitespace and which can not be removed with trim() --> 
            ! to get rid of that lowercase will use only character that are 
            ! found in either cap or small otherwise the sring comparison fails 
            if (pos_r .ne. 0) then
                ! replaces 'space', '-' character with '_'
                i1=i1+1
                aux_string_end(i1:i1)='_'
            elseif (pos_c .ne. 0 .and. pos_s .eq. 0) then
                i1=i1+1
                aux_string_end(i1:i1)=small(pos_c:pos_c)
            elseif (pos_c .eq. 0 .and. pos_s .ne. 0) then
                i1=i1+1
                aux_string_end(i1:i1)=aux_string(i:i)
            end if
        end do
        lowercase=trim(aux_string_end)
        return
    end function lowercase 

subroutine read_runoff_mapper(file, vari, R, partit, mesh)
   ! 1. Read arrival points from the runoff mapper
   ! 2. Create conservative remapping A*X=runoff:
   ! A=remapping operator; X=runoff into drainage basins (in Sv); runoff= runoff im [m/s] to be put into the ocean
   use g_config
   use o_param
   USE MOD_MESH
   USE MOD_PARTIT
   use par_support_module, only: par_abort
   USE g_forcing_arrays,    only: runoff
   use g_support
   use netcdf
 
   implicit none
   character(*),   intent(in) :: file
   character(*),   intent(in) :: vari
   real(kind=WP),   intent(in):: R
   type(t_mesh),   intent(in),    target :: mesh
   type(t_partit), intent(inout), target :: partit
   integer                    :: i, j, n, num, cnt, number_arrival_points, offset
   real(kind=WP)              :: dist, W
   integer                    :: itime, latlen, lonlen
   integer                    :: status, ncid, varid
   integer                    :: lonid, latid, drain_num
   integer                    :: istart(2), icount(2)
   real(kind=WP), allocatable :: lon(:), lat(:)
   integer, allocatable       :: ncdata(:,:)
   real(kind=WP), allocatable :: lon_sparse(:), lat_sparse(:), dist_min(:), dist_min_glo(:)
   real(kind=WP), allocatable :: arrival_area(:)
   integer, allocatable       :: data_sparse(:), dist_ind(:)
   integer                    :: ierror           ! return error code
!  type(sparse_matrix)        :: RUNOFF_MAPPER
 
 
   if (partit%mype==0) write(*,*) 'building RUNOFF MAPPER with radius of smoothing= ', R*1.e-3, ' km'
   if (partit%mype==0) then
      ! open file
      status=nf90_open(trim(file), nf90_nowrite, ncid)
   end if
 
   call MPI_BCast(status, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
   if (status.ne.nf90_noerr)then
      write(error_unit,*) 'ERROR: CANNOT READ 2D netCDF FILE CORRECTLY !!!!!'
      write(error_unit,*) 'Error in opening netcdf file '//file
      call par_abort(partit%MPI_COMM_FESOM, partit%mype)
      stop
   endif

   if (partit%mype==0) then
      ! lat
      status=nf90_inq_dimid(ncid, 'lat', latid)
      status=nf90_inquire_dimension(ncid, latid, len=latlen)
      ! lon
      status=nf90_inq_dimid(ncid, 'lon', lonid)
      status=nf90_inquire_dimension(ncid, lonid, len=lonlen)
   end if
   call MPI_BCast(latlen, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
   call MPI_BCast(lonlen, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
 
   ! lat
   if (partit%mype==0) then
      allocate(lat(latlen))
      status=nf90_inq_varid(ncid, 'lat', varid)
      status=nf90_get_var(ncid, varid, lat, start=(/1/), count=(/latlen/))
   end if

   ! lon
   if (partit%mype==0) then
      allocate(lon(lonlen))
      status=nf90_inq_varid(ncid, 'lon', varid)
      status=nf90_get_var(ncid, varid, lon, start=(/1/), count=(/lonlen/))
   ! make sure range 0. - 360.
   do n=1,lonlen
      if (lon(n)<0.0_WP) then
         lon(n)=lon(n)+360._WP
      end if
   end do
   end if

   if (partit%mype==0) then
      allocate(ncdata(lonlen,latlen))
      ncdata = 0.0_WP
     ! data
      status=nf90_inq_varid(ncid, trim(vari), varid)
      istart = (/1,1/)
      icount= (/lonlen,latlen/)
      status=nf90_get_var(ncid, varid, ncdata, start=istart, count=icount)
     ! close file
     status=nf90_close(ncid)
     number_arrival_points=0
     do i=1, lonlen
        do j=1, latlen
           if (ncdata(i,j)>0) then
            number_arrival_points=number_arrival_points+1
           end if
        end do
     end do
   end if

   call MPI_BCast(number_arrival_points, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
   allocate(lon_sparse(number_arrival_points), lat_sparse(number_arrival_points))
   allocate(dist_min(number_arrival_points), dist_min_glo(number_arrival_points), dist_ind(number_arrival_points))
   allocate(data_sparse(number_arrival_points))

   if (partit%mype==0) then
      cnt=1
      do i=1, lonlen
         do j=1, latlen
            if (ncdata(i,j)>0) then
               lon_sparse(cnt)=lon(i)
               lat_sparse(cnt)=lat(j)
               data_sparse(cnt)=ncdata(i,j)
               cnt=cnt+1
            end if
         end do
      end do
      deallocate(ncdata, lon, lat)
   end if
   call MPI_BCast(lon_sparse,  number_arrival_points, MPI_WP, 0, partit%MPI_COMM_FESOM, ierror)
   call MPI_BCast(lat_sparse,  number_arrival_points, MPI_WP, 0, partit%MPI_COMM_FESOM, ierror)
   call MPI_BCast(data_sparse, number_arrival_points, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
   drain_num=maxval(data_sparse)
   ALLOCATE(arrival_area(drain_num))
   arrival_area=0.0_WP ! will be used further to normalize the total flux
   lon_sparse=lon_sparse-360.0_WP
   lon_sparse=lon_sparse*rad
   lat_sparse=lat_sparse*rad

   do n=1, number_arrival_points
      do i=1, partit%myDim_nod2d
         dist=distance_on_sphere(lon_sparse(n), lat_sparse(n), mesh%geo_coord_nod2D(1,i), mesh%geo_coord_nod2D(2,i))
         if (i==1) then
            dist_min(n)=dist
            dist_ind(n)=1
         end if
         if (dist<dist_min(n)) then
             dist_min(n)=dist
             dist_ind(n)=i
         end if
      end do
   end do
   do i=1, number_arrival_points
      dist_min_glo(i)=dist_min(i)
   end do
   call MPI_AllREDUCE(MPI_IN_PLACE , dist_min_glo , number_arrival_points, MPI_WP, MPI_MIN, partit%MPI_COMM_FESOM, partit%MPIerr)

   lon_sparse=0.0_WP
   lat_sparse=0.0_WP
   status=0
   do i=1, number_arrival_points
      n=dist_ind(i)
      if ((dist_min(i)==dist_min_glo(i)) .AND. (n<=partit%myDim_nod2d)) then
           lon_sparse(i)=mesh%geo_coord_nod2D(1, n)
           lat_sparse(i)=mesh%geo_coord_nod2D(2, n)
           status=status+1
      end if
   end do
   call MPI_AllREDUCE(MPI_IN_PLACE , lon_sparse , number_arrival_points, MPI_WP, MPI_SUM, partit%MPI_COMM_FESOM, partit%MPIerr)
   call MPI_AllREDUCE(MPI_IN_PLACE , lat_sparse , number_arrival_points, MPI_WP, MPI_SUM, partit%MPI_COMM_FESOM, partit%MPIerr)
   call MPI_AllREDUCE(MPI_IN_PLACE , status ,     1, MPI_INTEGER, MPI_SUM, partit%MPI_COMM_FESOM, partit%MPIerr)

   if (status/=number_arrival_points) then
      if (partit%mype==0) then
         write(error_unit,*) 'RUNOFF MAPPER ERROR: total number of arrival points does not sum up among partitions: ', status, number_arrival_points
         write(error_unit,*) 'two different grid points have same distance to a target point!'
      end if
      call par_abort(partit%MPI_COMM_FESOM, partit%mype)
      STOP
   end if
   RUNOFF_MAPPER%dim=partit%myDim_nod2d+partit%eDim_nod2D
   ALLOCATE(RUNOFF_MAPPER%rowptr(RUNOFF_MAPPER%dim+1))
   
   RUNOFF_MAPPER%rowptr(1) = 1
   
   DO n=1, partit%myDim_nod2d+partit%eDim_nod2D
      cnt=0
      DO i=1, number_arrival_points
         dist=distance_on_sphere(lon_sparse(i), lat_sparse(i), mesh%geo_coord_nod2D(1,n), mesh%geo_coord_nod2D(2,n))
         if (dist < R) cnt=cnt+1
      END DO
      RUNOFF_MAPPER%rowptr(n+1)=RUNOFF_MAPPER%rowptr(n)+max(cnt,1)
   END DO
   
   ALLOCATE(RUNOFF_MAPPER%colind(RUNOFF_MAPPER%rowptr(RUNOFF_MAPPER%dim+1)-1))
   ALLOCATE(RUNOFF_MAPPER%values(RUNOFF_MAPPER%rowptr(RUNOFF_MAPPER%dim+1)-1))
   DO n=1, partit%myDim_nod2d+partit%eDim_nod2D
      offset=RUNOFF_MAPPER%rowptr(n)
      cnt=0
      W=mesh%areasvol(mesh%ulevels_nod2D(n),n)
      DO i=1, number_arrival_points
         j=data_sparse(i)
         if ((j<0) .OR. (j>drain_num)) then
            if (partit%mype==0) then
               write(error_unit,*) 'RUNOFF MAPPER ERROR: arrival point has an index outside of permitted range', j, drain_num
               write(error_unit,*) 'two different grid points have same distance to a target point!'
            end if
            call par_abort(partit%MPI_COMM_FESOM, partit%mype)
            STOP
         end if
         dist=distance_on_sphere(lon_sparse(i), lat_sparse(i), mesh%geo_coord_nod2D(1,n), mesh%geo_coord_nod2D(2,n))
         if (dist < R) then
            RUNOFF_MAPPER%values(offset+cnt)=(1.0-dist/R)
            RUNOFF_MAPPER%colind(offset+cnt)=j
            if (n<=partit%myDim_nod2d) then
               arrival_area(j)=arrival_area(j)+(1.0-dist/R)*W
            end if
            cnt=cnt+1
         end if
      END DO
      if (cnt==0) then
         RUNOFF_MAPPER%values(offset)=0.0_WP
         RUNOFF_MAPPER%colind(offset)=1
      end if
   END DO

   call MPI_AllREDUCE(MPI_IN_PLACE , arrival_area, drain_num, MPI_WP, MPI_SUM, partit%MPI_COMM_FESOM, partit%MPIerr)

   DO i=1, drain_num
      where (RUNOFF_MAPPER%colind==i)
            RUNOFF_MAPPER%values=RUNOFF_MAPPER%values/arrival_area(i)
      end where
   END DO

   deallocate(lon_sparse, lat_sparse, dist_min, dist_min_glo)
   deallocate(arrival_area)
   deallocate(data_sparse, dist_ind)

do n=1, partit%myDim_nod2D+partit%eDim_nod2D
   i=RUNOFF_MAPPER%rowptr(n)
   j=RUNOFF_MAPPER%rowptr(n+1)-1
   runoff(n)=sum(RUNOFF_MAPPER%values(i:j))
end do

call integrate_nod(runoff, W, partit, mesh)

if (partit%mype==0) write(*,*) 'RUNOFF MAPPER check (total amount of basins):', drain_num
if (partit%mype==0) write(*,*) 'RUNOFF MAPPER check (input of 1Sv from each basin results in runoff of):', W, ' Sv'

!allocate(BASIN_RUNOFF(drain_num))
!BASIN_RUNOFF=0.0_WP
end subroutine read_runoff_mapper

real(kind=WP) function distance_on_sphere(lon1, lat1, lon2, lat2)
!   use, intrinsic :: ISO_FORTRAN_ENV
    use o_param
    use g_config
    implicit none    
!lons & lats are in radians
    real(kind=WP), intent(in) :: lon1, lat1, lon2, lat2
    real(kind=WP)             :: r, delta_lon, delta_lat
    
   delta_lon=abs(lon1-lon2)
   if (delta_lon > cyclic_length/2.0_WP) delta_lon=delta_lon-cyclic_length
   delta_lat=(lat1-lat2)
   r = sin(delta_lat/2.0)**2 + cos(lat1) * cos(lat2) * sin(delta_lon/2.0)**2
   distance_on_sphere=2.0 * atan2(sqrt(r), sqrt(1.0 - r))*r_earth
end function distance_on_sphere
END MODULE g_sbf
