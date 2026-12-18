
MODULE g_ic3d
   !!===========================================================================
   !! Initial conditions for tracers:
   !!===========================================================================
   !! History: 0.1 ! 03/2016 I. Kuznetsov
   
   !! Description:
   !!   read and interpolate initial conditions for tracers on model grid,
   !!       
   !! public: 
   !!   do_ic3d   -- provides an initial 3D boundary conditions
   !!
   USE o_ARRAYS
   USE MOD_MESH
   USE MOD_PARTIT
   use par_support_module, only: par_abort
   USE MOD_TRACER
   USE o_PARAM, only: mstep, pi
   USE g_comm_auto
   USE g_support
   USE g_config, only: dummy, ClimateDataPath, use_cavity
   USE g_clock, only: r_restart
   USE io_netcdf_nf_interface, only: nf_get_vara_x
   
   IMPLICIT NONE

   include 'netcdf.inc'

   public  do_ic3d, &
           n_ic3d, idlist, filelist, varlist, tracer_init3d, &
           t_insitu, ic_extrap_det, ic_extrap_tol, &
           oce_perturb, lperturb, perturb_mode, perturb_method, perturb_seed, temp_perturb, salt_perturb
#if defined (__recom)
   public  ini_hydrothermal
#endif
   private

! namelists
   integer, save  :: nm_ic_unit     = 103       ! unit to open namelist file
!============== namelistatmdata variables ================
   integer, parameter                           :: ic_max=10
   logical                                      :: ic_cyclic=.true.
   logical                                      :: t_insitu =.true.
   integer,        save                         :: n_ic3d
   integer,        save,  dimension(ic_max)     :: idlist
   character(MAX_PATH), save, dimension(ic_max) :: filelist
   character(50),  save,  dimension(ic_max)     :: varlist

   namelist / tracer_init3d / n_ic3d, idlist, filelist, varlist, t_insitu, ic_extrap_det, ic_extrap_tol

!============= perturbation to IC variables ================
   logical                                      :: lperturb = .false.
   character(20)                                :: perturb_mode = 'initial_only'  ! 'initial_only', 'first_step'
   character(20)                                :: perturb_method = 'uniform'     ! 'uniform', 'gaussian'
   integer                                      :: perturb_seed = -1              ! Random seed (-1 = use system time)
   type perturb_entry
   real(WP)                 :: min_val          ! For uniform: min value
   real(WP)                 :: max_val          ! For uniform: max value / For gaussian: std deviation
   end type
   type(perturb_entry),save   :: temp_perturb = perturb_entry(0.0,0.0)
   type(perturb_entry),save   :: salt_perturb = perturb_entry(0.0,0.0)
   namelist / oce_perturb / lperturb, perturb_mode, perturb_method, perturb_seed, temp_perturb, salt_perturb
!==========================================================

   character(MAX_PATH), save                    :: filename
   character(50),  save                         :: varname
   integer,        save                         :: current_tracer
   integer,        save                         :: warn       ! warning switch node/element coordinate out of forcing bounds

   ! ========== interpolation coeficients
   integer,  allocatable, save, dimension(:)     :: bilin_indx_i ! indexs i for interpolation
   integer,  allocatable, save, dimension(:)     :: bilin_indx_j ! indexs j for interpolation
!============== NETCDF ==========================================

  ! arrays of time, lon and lat in INfiles
   real(wp), allocatable, save, dimension(:)  :: nc_lon
   real(wp), allocatable, save, dimension(:)  :: nc_lat
   real(wp), allocatable, save, dimension(:)  :: nc_depth! depth (z) in netcdf file [m] , assume we have z-coordinate system

  ! lenght of arrays in INfiles 
   integer,save              :: nc_Nlon
   integer,save              :: nc_Nlat
   integer,save              :: nc_Ndepth   

!============== NETCDF ==========================================
CONTAINS
   SUBROUTINE nc_readGrid(partit)
   ! Read time array and grid from nc file
      IMPLICIT NONE
      type(t_partit), intent(inout) :: partit 
      integer                       :: iost !I/O status     
      integer                       :: ncid      ! netcdf file id
      integer                       :: i
      ! ID dimensions and variables:
      integer                       :: id_lon
      integer                       :: id_lat
      integer                       :: id_lond
      integer                       :: id_latd
      integer                       :: id_depth
      integer                       :: id_depthd      
      integer                       :: nf_start(4)
      integer                       :: nf_edges(4)         
      integer                       :: ierror              ! return error code
    
      !open file
      if (partit%mype==0) then
         iost = nf_open(trim(filename),NF_NOWRITE,ncid)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)

      ! get dimensions
      if (partit%mype==0) then
         iost = nf_inq_dimid(ncid,    "LAT",      id_latd)
         if (iost .ne. NF_NOERR) then
            iost = nf_inq_dimid(ncid, "lat",      id_latd)
         end if
         if (iost .ne. NF_NOERR) then
            iost = nf_inq_dimid(ncid, "latitude", id_latd)
         end if
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)
      if (partit%mype==0) then 
         iost = nf_inq_dimid(ncid,    "LON",       id_lond)
         if      (iost .ne. NF_NOERR) then
            iost = nf_inq_dimid(ncid, "longitude", id_lond)
         end if
         if (iost .ne. NF_NOERR) then
            iost = nf_inq_dimid(ncid, "lon",       id_lond)
         end if
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit) 
      if (partit%mype==0) then   
         iost = nf_inq_dimid(ncid, "depth", id_depthd)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)  

      ! get variable id
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)
      if (partit%mype==0) then
         iost = nf_inq_varid(ncid,    "LAT",      id_lat)
         if     (iost .ne. NF_NOERR) then
            iost = nf_inq_varid(ncid, "lat",      id_lat)
         end if
         if (iost .ne. NF_NOERR) then
            iost = nf_inq_varid(ncid, "latitude", id_lat)
         end if
      end if
      if (partit%mype==0) then
         iost = nf_inq_varid(ncid,    "LON",       id_lon)
         if      (iost .ne. NF_NOERR) then
            iost = nf_inq_varid(ncid, "longitude", id_lon)
         end if
         if (iost .ne. NF_NOERR) then
            iost = nf_inq_varid(ncid, "lon",       id_lon)
         end if
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)  
      if (partit%mype==0) then   
         iost = nf_inq_varid(ncid, "depth", id_depth)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)   
      
      ! get dimensions size
      if (partit%mype==0) then
         iost = nf_inq_dimlen(ncid, id_latd, nc_Nlat)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)   
      if (partit%mype==0) then      
         iost = nf_inq_dimlen(ncid, id_lond, nc_Nlon)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)   
      if (partit%mype==0) then      
         iost = nf_inq_dimlen(ncid, id_depthd, nc_Ndepth)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit) 
      nc_Nlon=nc_Nlon+2 !for the halo in case of periodic boundary
      call MPI_BCast(nc_Nlon,   1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call MPI_BCast(nc_Nlat,   1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call MPI_BCast(nc_Ndepth, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
         

      ALLOCATE( nc_lon(nc_Nlon), nc_lat(nc_Nlat),&
                &       nc_depth(nc_Ndepth))
   !read variables from file
   ! coordinates
      if (partit%mype==0) then
         nf_start(1)=1
         nf_edges(1)=nc_Nlat
         iost = nf_get_vara_x(ncid, id_lat, nf_start, nf_edges, nc_lat)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)
      if (partit%mype==0) then
         nf_start(1)=1
         nf_edges(1)=nc_Nlon-2
         iost = nf_get_vara_x(ncid, id_lon, nf_start, nf_edges, nc_lon(2:nc_Nlon-1))
         nc_lon(1)        =nc_lon(nc_Nlon-1)
         nc_lon(nc_Nlon)  =nc_lon(2)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)      
      call check_nferr(iost,filename,partit)
   ! depth
      if (partit%mype==0) then
         nf_start(1)=1
         nf_edges(1)=nc_Ndepth
         iost = nf_get_vara_x(ncid, id_depth, nf_start, nf_edges,nc_depth)
         if (nc_depth(2) < 0.) nc_depth=-nc_depth
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)      
      call check_nferr(iost,filename,partit)

      call MPI_BCast(nc_lon,   nc_Nlon,   MPI_WP, 0, partit%MPI_COMM_FESOM, ierror)
      call MPI_BCast(nc_lat,   nc_Nlat,   MPI_WP, 0, partit%MPI_COMM_FESOM, ierror)
      call MPI_BCast(nc_depth, nc_Ndepth, MPI_WP, 0, partit%MPI_COMM_FESOM, ierror)

      if (partit%mype==0) then
         iost = nf_close(ncid)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)

      if (ic_cyclic) then
         nc_lon(1)      =nc_lon(1)-360.
         nc_lon(nc_Nlon)=nc_lon(nc_Nlon)+360.
      end if 
   END SUBROUTINE nc_readGrid

   
   SUBROUTINE nc_ic3d_ini(partit, mesh)
      !!---------------------------------------------------------------------
      !! ** Purpose : inizialization of ocean forcing from NETCDF file
      !!----------------------------------------------------------------------
      IMPLICIT NONE
      type(t_mesh),   intent(in) ,    target    :: mesh
      type(t_partit), intent(inout),  target    :: partit 
      integer                                   :: i
      integer                                   :: elnodes(3)
      real(wp)                                  :: x, y       ! coordinates of elements
      real(kind=WP), allocatable,dimension(:,:) :: cav_nrst_xyz
      
      warn = 0

      if (partit%mype==0) then
         write(*,*) 'variable ', trim(varname)
         write(*,*) 'from     ', trim(filename)
      end if
      
      call nc_readGrid(partit)

      ! prepare nearest coordinates in INfile , save to bilin_indx_i/j
      !_________________________________________________________________________
      ! cavity case
      if (use_cavity) then
        ! compute bilinear index
        do i = 1, partit%myDim_nod2d
    !       ! its a cavity node use extrapolation points of closest cavity line point
            ! exchange the coordinates of the cavity node with the coordinates of the 
            ! closest cavity-line point --> use than these coordinates to estimate 
            ! bilinear interpolation index
            if (mesh%ulevels_nod2D(i)>1) then
                x = mesh%cavity_nrst_cavlpnt_xyz(1,i)/rad
                y = mesh%cavity_nrst_cavlpnt_xyz(2,i)/rad
                !!PS if (mype==0) write(*,*) 'xold, yold, xnew, ynew = ',geo_coord_nod2D(1,i),geo_coord_nod2D(2,i),mesh%cavity_nrst_cavlpnt_xyz(1,i),mesh%cavity_nrst_cavlpnt_xyz(2,i)
            ! its no cavity use normal vertice points    
            else
                x = mesh%geo_coord_nod2D(1,i)/rad
                y = mesh%geo_coord_nod2D(2,i)/rad
            end if 
            if (x<0.)   x=x+360.
            if (x>360.) x=x-360.
            ! find nearest
            if ( x <= nc_lon(nc_Nlon) .and. x >= nc_lon(1) ) then               
                call binarysearch(nc_Nlon, nc_lon, x, bilin_indx_i(i))
            else ! NO extrapolation in space
                bilin_indx_i(i)=-1         
            end if
            if ( y <= nc_lat(nc_Nlat) .and. y >= nc_lat(1) ) then      
                call binarysearch(nc_Nlat, nc_lat, y, bilin_indx_j(i))
            else ! NO extrapolation in space
                bilin_indx_j(i)=-1         
            end if
        end do
       
      !_________________________________________________________________________ 
      ! standard non-cavity case
      else ! use_cavity==.false.
        do i = 1, partit%myDim_nod2d
    !       ! get coordinates of elements
            x  = mesh%geo_coord_nod2D(1,i)/rad
            y  = mesh%geo_coord_nod2D(2,i)/rad
            if (x<0.)   x=x+360.
            if (x>360.) x=x-360.
            ! find nearest
            if ( x <= nc_lon(nc_Nlon) .and. x >= nc_lon(1) ) then               
                call binarysearch(nc_Nlon, nc_lon, x, bilin_indx_i(i))
            else ! NO extrapolation in space
                bilin_indx_i(i)=-1         
            end if
            if ( y <= nc_lat(nc_Nlat) .and. y >= nc_lat(1) ) then      
                call binarysearch(nc_Nlat, nc_lat, y, bilin_indx_j(i))
            else ! NO extrapolation in space
                bilin_indx_j(i)=-1         
            end if
        end do
      end if   
   END SUBROUTINE nc_ic3d_ini

   SUBROUTINE getcoeffld(tracers, partit, mesh, target_field)
      !!---------------------------------------------------------------------
      !!                    ***  ROUTINE getcoeffld ***
      !!              
      !! ** Purpose : read fields from files, inetrpolate on model mesh and prepare interpolation coeffients 
      !! ** Method  : 
      !! ** Action  : 
      !!----------------------------------------------------------------------

      USE ieee_arithmetic
      IMPLICIT NONE      
      type(t_mesh),   intent(in),    target   :: mesh
      type(t_partit), intent(inout), target   :: partit 
      type(t_tracer), intent(inout), target, optional :: tracers
      real(kind=WP),  intent(inout), target, optional :: target_field(:,:) ! result goes here instead of into the current tracer
      real(kind=WP),  pointer                 :: fld(:,:)
      integer                                 :: iost !I/O status     
      integer                                 :: ncid      ! netcdf file id
      ! ID dimensions and variables:
      integer                                 :: id_data
      integer                                 :: nf_start(4)
      integer                                 :: nf_edges(4)         
      integer                                 :: fld_idx, i,j,ii, ip1, jp1, k
      integer                                 :: d_indx, d_indx_p1  ! index of neares      
      real(wp)                                :: cf_a, cf_b, delta_d
      integer                                 :: nl1, ul1
      real(wp)                                :: denom, x1, x2, y1, y2, x, y, d1,d2, aux_z           
      real(wp), allocatable, dimension(:,:,:) :: ncdata
      real(wp), allocatable, dimension(:)     :: ncdata_inner ! rank-1 read buffer (generic nf_get_vara_x only resolves rank-1 actuals)
      real(wp), allocatable, dimension(:)     :: data1d      
      integer                                 :: elnodes(3)
      integer                                 :: ierror              ! return error code
      integer				      :: NO_FILL	     ! 0=no fillval, 1=fillval
      real(wp)				      :: FILL_VALUE
      real(8)				      :: FILL_VALUE_r8   ! double temp: file stores fill/missing as double

      ALLOCATE(ncdata(nc_Nlon,nc_Nlat,nc_Ndepth), data1d(nc_Ndepth))
      ncdata=0.0_WP
      data1d=0.0_WP
      if (present(target_field)) then
         fld => target_field
      else
         fld => tracers%data(current_tracer)%values
      end if
      fld(:,:)=dummy
      !open NETCDF file on 0 core     
      if (partit%mype==0) then
         iost = nf_open(filename,NF_NOWRITE,ncid)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)
      ! get variable id
      if (partit%mype==0) then
         iost = nf_inq_varid(ncid, varname, id_data)
         iost = nf_inq_var_fill(ncid, id_data, NO_FILL, FILL_VALUE_r8) ! FillValue defined?
         if (NO_FILL==1) then
            ! No _FillValue attribute found, try missing_value attribute
            iost = nf_get_att_double(ncid, id_data, 'missing_value', FILL_VALUE_r8)
            if (iost /= NF_NOERR) then
               ! Neither _FillValue nor missing_value found, use NetCDF default fill value
               FILL_VALUE_r8 = NF_FILL_DOUBLE  ! 9.9692099683868690e+36
               print *, 'No _FillValue or missing_value in ', trim(filename), ', using NetCDF default:', FILL_VALUE_r8
            else
               print *, 'Using missing_value from ', trim(filename), ':', FILL_VALUE_r8
            end if
         else
            print *, 'Using _FillValue from ', trim(filename), ':', FILL_VALUE_r8
         end if
         ! cast to working precision; comparison below uses the same WP rounding as the data read
         FILL_VALUE = real(FILL_VALUE_r8, WP)
      end if
      call MPI_BCast(FILL_VALUE, 1, MPI_WP, 0, partit%MPI_COMM_FESOM, ierror)
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)   
      !read data from file
      if (partit%mype==0) then
         nf_start(1)=1
         nf_edges(1)=nc_Nlon-2
         nf_start(2)=1
         nf_edges(2)=nc_Nlat
         nf_start(3)=1
         nf_edges(3)=nc_Ndepth         
         ! read into a contiguous rank-1 WP buffer, then reshape into the strided destination
         ! (generic nf_get_vara_x only resolves rank-1 actuals; NetCDF Fortran order has the first dim fastest)
         ! Keep the contiguous buffer. Passing ncdata(2:nc_Nlon-1,:,:) directly makes the compiler
         ! build a copy-in/copy-out temporary of the whole field, which ifort puts on the stack:
         ! EN4 (1440x720x42 doubles = 332 MiB) then overflows the 200 MiB stack our run scripts set
         ! and segfaults on rank 0, while PHC (16 MiB) fits. gfortran heap-allocates it and survives.
         allocate(ncdata_inner((nc_Nlon-2)*nc_Nlat*nc_Ndepth))
         iost = nf_get_vara_x(ncid, id_data, nf_start, nf_edges, ncdata_inner)
         ncdata(2:nc_Nlon-1,:,:) = reshape(ncdata_inner, [nc_Nlon-2, nc_Nlat, nc_Ndepth])
         deallocate(ncdata_inner)
         ncdata(1,:,:)      =ncdata(nc_Nlon-1,:,:)
         ncdata(nc_Nlon,:,:)=ncdata(2,:,:)

         ! replace nan (or fillvalue) by dummy value
         do k=1,nc_Ndepth
            do j=1,nc_Nlat
               do i=1,nc_Nlon
                  if (ieee_is_nan(ncdata(i,j,k)) .or. (ncdata(i,j,k)==FILL_VALUE)) then
                     ncdata(i,j,k) = dummy
                  elseif (ncdata(i,j,k) < -0.99_WP*dummy .or. ncdata(i,j,k) > dummy) then 
                     ! and in case the input data has other conventions on missing values:
                     ncdata(i,j,k) = dummy
                  endif
               end do
            end do
         end do
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      call check_nferr(iost,filename,partit)
      call MPI_BCast(ncdata, nc_Nlon*nc_Nlat*nc_Ndepth, MPI_WP, 0, partit%MPI_COMM_FESOM, ierror)
      ! bilinear space interpolation,  
      ! data is assumed to be sampled on a regular grid
      do ii = 1, partit%myDim_nod2d
         nl1 = mesh%nlevels_nod2D(ii)-1
         ul1 = mesh%ulevels_nod2D(ii)
         i = bilin_indx_i(ii)
         j = bilin_indx_j(ii)
         ip1 = i + 1   
         jp1 = j + 1
         !______________________________________________________________________
         ! its a cavity node use extrapolation points of closest cavity line point
         ! exchange the coordinates of the cavity node with the coordinates of the 
         ! closest cavity-line point --> use than these coordinates to estimate 
         ! bilinear interpolation index
         if (ul1>1) then
            x = mesh%cavity_nrst_cavlpnt_xyz(1,ii)/rad
            y = mesh%cavity_nrst_cavlpnt_xyz(2,ii)/rad
         ! its no cavity use normal vertice points    
         else
            x = mesh%geo_coord_nod2D(1,ii)/rad
            y = mesh%geo_coord_nod2D(2,ii)/rad
         end if 
         if (x<0.)   x=x+360.
         if (x>360.) x=x-360.
         if ( min(i,j)>0 ) then
         ! CAVITY FIX: Check for NaN in climatology data which can occur near cavity regions
         if (any(ncdata(i:ip1,j:jp1,1) > dummy*0.99_WP) .or. &
             any(.not. ieee_is_finite(ncdata(i:ip1,j:jp1,1)))) cycle
            x1 = nc_lon(i)
            x2 = nc_lon(ip1)
            y1 = nc_lat(j)
            y2 = nc_lat(jp1)
                    
            ! if point inside forcing domain
            denom = (x2 - x1)*(y2 - y1)
            data1d(:) = ( ncdata(i,j,:)   * (x2-x)*(y2-y)   + ncdata(ip1,j,:)     * (x-x1)*(y2-y) + &
                        ncdata(i,jp1,:) * (x2-x)*(y-y1)   + ncdata(ip1, jp1, :) * (x-x1)*(y-y1)     ) / denom
            where (ncdata(i,j,:)   > 0.99_WP*dummy .OR. ncdata(ip1,j,:)   > 0.99_WP*dummy .OR. &
                    ncdata(i,jp1,:) > 0.99_WP*dummy .OR. ncdata(ip1,jp1,:) > 0.99_WP*dummy .OR. &
                    .not. ieee_is_finite(ncdata(i,j,:)) .OR. .not. ieee_is_finite(ncdata(ip1,j,:)) .OR. &
                    .not. ieee_is_finite(ncdata(i,jp1,:)) .OR. .not. ieee_is_finite(ncdata(ip1,jp1,:)))
                data1d(:)=dummy
            end where   
            
            !___________________________________________________________________
            ! In case of cavity --> do vertical cavity extrapolation for init TS
            if (use_cavity) then
                !!PS do k= 1, nl1
                do k= ul1, nl1
                    if (ul1>1 .and. mesh%Z_3d_n(k,ii)<mesh%cavity_nrst_cavlpnt_xyz(3,ii)) then
                        aux_z = mesh%cavity_nrst_cavlpnt_xyz(3,ii)
                    else
                        aux_z = mesh%Z_3d_n(k,ii)
                    end if 
                    call binarysearch(nc_Ndepth,nc_depth,-aux_z,d_indx)
                    
                    if ( d_indx < nc_Ndepth .and. d_indx > 0) then
                        d_indx_p1 = d_indx+1
                        delta_d = nc_depth(d_indx+1)-nc_depth(d_indx)
                        ! values from OB data for nearest depth           
                        d1 = data1d(d_indx)
                        d2 = data1d(d_indx_p1)
                        if ((d1<0.99_WP*dummy) .and. (d2<0.99_WP*dummy)) then
                            ! line a*z+b coefficients calculation
                            cf_a  = (d2 - d1)/ delta_d
                            ! value of interpolated OB data on Z from model
                            cf_b  = d1 - cf_a * nc_depth(d_indx)
                            !!PS tracers%data(current_tracer)%values(k,ii) = -cf_a * Z_3d_n(k,ii) + cf_b
                            fld(k,ii) = -cf_a * aux_z + cf_b
                        end if
                    elseif (d_indx==0) then
                        fld(k,ii)=data1d(1)
                    end if
                enddo
            !___________________________________________________________________
            ! normal non-cavity case
            else
                !!PS do k= 1, nl1
                do k= ul1, nl1
                    call binarysearch(nc_Ndepth,nc_depth,-mesh%Z_3d_n(k,ii),d_indx)
                    if ( d_indx < nc_Ndepth .and. d_indx > 0) then
                        d_indx_p1 = d_indx+1
                        delta_d = nc_depth(d_indx+1)-nc_depth(d_indx)
                        ! values from OB data for nearest depth           
                        d1 = data1d(d_indx)
                        d2 = data1d(d_indx_p1)
                        if ((d1<0.99_WP*dummy) .and. (d2<0.99_WP*dummy)) then
                            ! line a*z+b coefficients calculation
                            cf_a  = (d2 - d1)/ delta_d
                            ! value of interpolated OB data on Z from model
                            cf_b  = d1 - cf_a * nc_depth(d_indx)
                            fld(k,ii) = -cf_a * mesh%Z_3d_n(k,ii) + cf_b
                        end if
                    elseif (d_indx==0) then
                        fld(k,ii)=data1d(1)
                    end if
                enddo
            end if ! --> if (use_cavity) then
         else
            ! CAVITY FIX: If bilinear interpolation fails (missing data), set fallback values
            ! This prevents NaN tracers when climatology has dummy values near cavity regions
            do k= ul1, nl1
               if (.not. ieee_is_finite(fld(k,ii))) then
                  fld(k,ii) = 0.0_WP
               endif
            enddo
         end if ! --> if ( min(i,j)>0 ) then
      end do !ii
      if (partit%mype==0) then
         iost = nf_close(ncid)
      end if
      call MPI_BCast(iost, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierror)
      DEALLOCATE( ncdata, data1d )
   END SUBROUTINE getcoeffld  
   
   SUBROUTINE do_ic3d(tracers, partit, mesh)
      !!---------------------------------------------------------------------
      !!                    ***  ROUTINE do_ic3d ***
      !!              
      !! ** Purpose : read 3D initial conditions for tracers from netcdf and interpolate on model grid
      !!----------------------------------------------------------------------
      use oce_ale_pressure_bv_module, only: insitu2pot
      USE ieee_arithmetic
      IMPLICIT NONE
      type(t_mesh),   intent(in),    target   :: mesh
      type(t_partit), intent(inout), target   :: partit 
      type(t_tracer), intent(inout), target   :: tracers  
      integer                                 :: n, i, id
      real(kind=WP)                           :: locTmax, locTmin, locSmax, locSmin, glo   
      real(kind=WP)                           :: locDINmax, locDINmin, locDICmax, locDICmin, locAlkmax !OG
      real(kind=WP)                           :: locAlkmin, locDSimax, locDSimin, locDFemax, locDFemin
      real(kind=WP)                           :: locO2min,  locO2max


      if (partit%mype==0) write(*,*) "Start: Initial conditions  for tracers"

      ALLOCATE(bilin_indx_i(partit%myDim_nod2d+partit%eDim_nod2D), bilin_indx_j(partit%myDim_nod2d+partit%eDim_nod2D))
      DO n=1, n_ic3d
      filename=trim(ClimateDataPath)//trim(filelist(n))
      varname =trim(varlist(n))
      DO current_tracer=1, tracers%num_tracers
         if (tracers%data(current_tracer)%ID==idlist(n)) then
            ! read initial conditions for current tracer
            call nc_ic3d_ini(partit, mesh)
            ! get first coeficients for time inerpolation on model grid for all datas
            call getcoeffld(tracers, partit, mesh)
            call nc_end ! deallocate arrqays associated with netcdf file
            ! CAVITY FIX: Initialize to 0.0 before extrapolation to prevent NaN
      where (.not. ieee_is_finite(tracers%data(current_tracer)%values(:,:)))
         tracers%data(current_tracer)%values(:,:) = 0.0_WP
      end where
      call extrap_nod(tracers%data(current_tracer)%values(:,:), partit, mesh)
            exit
         elseif (current_tracer==tracers%num_tracers) then
            if (partit%mype==0) write(*,*) "idlist contains tracer which is not listed in tracer_id!"
            if (partit%mype==0) write(*,*) "check your namelists!"
            call par_abort(partit%MPI_COMM_FESOM, partit%mype)
            stop
         end if
      END DO
      END DO
      DEALLOCATE(bilin_indx_i, bilin_indx_j)

      do current_tracer=1, tracers%num_tracers
         !_________________________________________________________________________
         ! CAVITY FIX: Clean up any remaining NaN values before dummy check
         where (.not. ieee_is_finite(tracers%data(current_tracer)%values(:,:)))
               tracers%data(current_tracer)%values(:,:) = 0.0_WP
         end where
         !_________________________________________________________________________
         ! set remaining dummy values from bottom topography to 0.0_WP
         where (tracers%data(current_tracer)%values > 0.9_WP*dummy)
               tracers%data(current_tracer)%values=0.0_WP
         end where

         !_________________________________________________________________________
         ! eliminate values within cavity that result from the extrapolation of 
         ! initialisation
         ! set remaining dummy values and NaN from interpolation to 0.0_WP
         do n=1,partit%myDim_nod2d + partit%eDim_nod2D
            do i=1, mesh%nl-1
               if (tracers%data(current_tracer)%values(i,n) > 0.9_WP*dummy .or. &
                   ieee_is_nan(tracers%data(current_tracer)%values(i,n))) then
                  tracers%data(current_tracer)%values(i,n) = 0.0_WP
               end if
            end do
            ! ensure cavity is zero
            if (use_cavity) tracers%data(current_tracer)%values(1:mesh%ulevels_nod2D(n)-1,n)=0.0_WP
            ! ensure bottom is zero
            tracers%data(current_tracer)%values(mesh%nlevels_nod2D(n):mesh%nl-1,n)=0.0_WP
         end do
      end do
      !_________________________________________________________________________
      ! convert temperature from Kelvin --> °C
      where (tracers%data(1)%values(:,:) > 100._WP)
             tracers%data(1)%values(:,:) = tracers%data(1)%values(:,:)-273.15_WP
      end where
      
      !_________________________________________________________________________
      if (t_insitu) then
         if (partit%mype==0) write(*,*) "converting insitu temperature to potential..."
         call insitu2pot(tracers, partit, mesh)
      end if
      if (partit%mype==0) write(*,*) "DONE:  Initial conditions for tracers"
      !_________________________________________________________________________
      ! check initial fields
      locTmax = -6666
      locTmin = 6666
      locSmax = locTmax
      locSmin = locTmin
      do n=1, partit%myDim_nod2d
        locTmax = max(locTmax,maxval(tracers%data(1)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
        locTmin = min(locTmin,minval(tracers%data(1)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
        locSmax = max(locSmax,maxval(tracers%data(2)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
        locSmin = min(locSmin,minval(tracers%data(2)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
      end do
      call MPI_AllREDUCE(locTmax , glo  , 1, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal max init. temp. =', glo
      call MPI_AllREDUCE(locTmin , glo  , 1, MPI_WP, MPI_MIN, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal min init. temp. =', glo
      call MPI_AllREDUCE(locSmax , glo  , 1, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal max init. salt. =', glo
      call MPI_AllREDUCE(locSmin , glo  , 1, MPI_WP, MPI_MIN, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  `-> gobal min init. salt. =', glo      

#if defined(__recom)
      locDINmax = -66666
      locDINmin = 66666
      locDICmax = locDINmax
      locDICmin = locDINmin
      locAlkmax = locDINmax
      locAlkmin = locDINmin
      locDSimax = locDINmax
      locDSimin = locDINmin
      locDFemax = locDINmax
      locDFemin = locDINmin
      locO2max  = locDINmax
      locO2min  = locDINmin
      do i=3, tracers%num_tracers
        id=tracers%data(i)%ID
        SELECT CASE (id)
          CASE (1001) ! din
            do n=1, partit%myDim_nod2d
              locDINmax = max(locDINmax,maxval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
              locDINmin = min(locDINmin,minval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
            end do
          CASE (1002) ! dic
            do n=1, partit%myDim_nod2d
              locDICmax = max(locDICmax,maxval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
              locDICmin = min(locDICmin,minval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
            end do
          CASE (1003) ! alk
            do n=1, partit%myDim_nod2d
              locAlkmax = max(locAlkmax,maxval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
              locAlkmin = min(locAlkmin,minval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
            end do
          CASE (1018) ! si
            do n=1, partit%myDim_nod2d
              locDSimax = max(locDSimax,maxval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
              locDSimin = min(locDSimin,minval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
            end do
          CASE (1019) ! fe
            do n=1, partit%myDim_nod2d
              locDFemax = max(locDFemax,maxval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
              locDFemin = min(locDFemin,minval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
            end do
          CASE (1022) ! o2
            do n=1, partit%myDim_nod2d
              locO2max  = max(locO2max,maxval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
              locO2min  = min(locO2min,minval(tracers%data(i)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n)) )
            end do
        END SELECT
      end do ! i num_tracers
#if defined(__usetp)
        if (partit%my_fesom_group==0) then
#endif
      if (partit%mype==0) write(*,*) "Sanity check for REcoM variables"
      call MPI_AllREDUCE(locDINmax , glo  , 1, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal max init. DIN. =', glo
      call MPI_AllREDUCE(locDINmin , glo  , 1, MPI_WP, MPI_MIN, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal min init. DIN. =', glo

      call MPI_AllREDUCE(locDICmax , glo  , 1, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal max init. DIC. =', glo
      call MPI_AllREDUCE(locDICmin , glo  , 1, MPI_WP, MPI_MIN, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal min init. DIC. =', glo
      call MPI_AllREDUCE(locAlkmax , glo  , 1, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal max init. Alk. =', glo
      call MPI_AllREDUCE(locAlkmin , glo  , 1, MPI_WP, MPI_MIN, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal min init. Alk. =', glo
      call MPI_AllREDUCE(locDSimax , glo  , 1, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal max init. DSi. =', glo
      call MPI_AllREDUCE(locDSimin , glo  , 1, MPI_WP, MPI_MIN, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal min init. DSi. =', glo
      call MPI_AllREDUCE(locDFemax , glo  , 1, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal max init. DFe. =', glo
      call MPI_AllREDUCE(locDFemin , glo  , 1, MPI_WP, MPI_MIN, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  `-> gobal min init. DFe. =', glo
      call MPI_AllREDUCE(locO2max , glo  , 1, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  |-> gobal max init. O2. =', glo
      call MPI_AllREDUCE(locO2min , glo  , 1, MPI_WP, MPI_MIN, partit%MPI_COMM_FESOM, partit%MPIerr)
      if (partit%mype==0) write(*,*) '  `-> gobal min init. O2. =', glo
#if defined(__usetp)
        endif !(partit%my_fesom_group==0) then
#endif
#endif
      
      ! Apply perturbations based on selected mode
      if (lperturb) then 
         select case (trim(perturb_mode))
         case ('initial_only')
            if (.not. r_restart) then 
               if (partit%mype==0) then
                   write(*,*) ''
                   write(*,*) '*** FESOM2 PERTURBATION TRIGGER ***'
                   write(*,*) 'Mode: INITIAL_ONLY - Applying perturbations (initial run detected)'
                   write(*,*) ''
               end if
               call do_perturb(tracers, partit, mesh)
            else
               if (partit%mype==0) then
                   write(*,*) ''
                   write(*,*) '*** FESOM2 PERTURBATION SKIP ***'
                   write(*,*) 'Mode: INITIAL_ONLY - Skipping perturbations (restart run detected)'
                   write(*,*) ''
               end if
            end if
         case ('first_step')
            ! For first_step mode, apply perturbations during initialization (mstep=0) 
            ! or during the actual first time step (mstep=1)
            if (mstep <= 1) then
               if (partit%mype==0) then
                   write(*,*) ''
                   write(*,*) '*** FESOM2 PERTURBATION TRIGGER ***'
                   if (mstep == 0) then
                       write(*,*) 'Mode: FIRST_STEP - Applying perturbations (initialization phase, mstep=0)'
                   else
                       write(*,*) 'Mode: FIRST_STEP - Applying perturbations (first time step, mstep=1)'
                   end if
                   write(*,*) ''
               end if
               call do_perturb(tracers, partit, mesh)
            else
               if (partit%mype==0) then
                   write(*,*) ''
                   write(*,*) '*** FESOM2 PERTURBATION SKIP ***'
                   write(*,*) 'Mode: FIRST_STEP - Skipping perturbations (not first time step, mstep=', mstep, ')'
                   write(*,*) ''
               end if
            end if
         case default
            if (partit%mype==0) then
                write(*,*) ''
                write(*,*) '*** FESOM2 PERTURBATION WARNING ***'
                write(*,*) 'Unknown perturb_mode: ', trim(perturb_mode), ' - defaulting to INITIAL_ONLY'
                write(*,*) ''
            end if
            if (.not. r_restart) then 
               if (partit%mype==0) then
                   write(*,*) '*** FESOM2 PERTURBATION TRIGGER ***'
                   write(*,*) 'Mode: DEFAULT (initial_only) - Applying perturbations (initial run detected)'
                   write(*,*) ''
               end if
               call do_perturb(tracers, partit, mesh)
            end if
         end select
      else
         if (partit%mype==0) then
             write(*,*) ''
             write(*,*) '*** FESOM2 PERTURBATION DISABLED ***'
             write(*,*) 'lperturb = .false. - No perturbations will be applied'
             write(*,*) ''
         end if
      end if
   END SUBROUTINE do_ic3d

#if defined (__recom)
   SUBROUTINE ini_hydrothermal(partit, mesh)
      !!---------------------------------------------------------------------
      !!                    ***  ROUTINE ini_hydrothermal ***
      !!
      !! ** Purpose : read the 3D mantle 3He flux (forcing file of the hydrothermal Fe input)
      !!              and interpolate it on the model grid
      !!----------------------------------------------------------------------
      USE ieee_arithmetic
      use recom_config, only: UseHydrothermalFe
      use recom_glovar, only: hydrothermal_3he_flux
      use g_sbf, only: nm_hydrothermal_file, nm_hydrothermal_varname, make_clim_path
      IMPLICIT NONE
      type(t_mesh),   intent(in),    target   :: mesh
      type(t_partit), intent(inout), target   :: partit
      integer                                 :: n, i
      real(kind=WP), allocatable              :: he3flux(:,:)

      if (.not. UseHydrothermalFe) return
      if (partit%mype==0) write(*,*) "Reading 3d field of hydrothermal 3He flux"

      ALLOCATE(he3flux(mesh%nl-1, partit%myDim_nod2d+partit%eDim_nod2D))
      ALLOCATE(bilin_indx_i(partit%myDim_nod2d+partit%eDim_nod2D), bilin_indx_j(partit%myDim_nod2d+partit%eDim_nod2D))
      filename = trim(make_clim_path(nm_hydrothermal_file))
      varname  = trim(nm_hydrothermal_varname)
      call nc_ic3d_ini(partit, mesh)
      call getcoeffld(partit=partit, mesh=mesh, target_field=he3flux)
      call nc_end
      DEALLOCATE(bilin_indx_i, bilin_indx_j)
      call extrap_nod(he3flux, partit, mesh)

      !_________________________________________________________________________
      ! set remaining dummy values and NaN from interpolation to 0.0_WP
      do n=1, partit%myDim_nod2d + partit%eDim_nod2D
         do i=1, mesh%nl-1
            if (he3flux(i,n) > 0.9_WP*dummy .or. he3flux(i,n) < 0.0_WP &
                .or. .not. ieee_is_finite(he3flux(i,n))) then
               he3flux(i,n) = 0.0_WP
            end if
         end do
         ! ensure cavity is zero
         if (use_cavity) he3flux(1:mesh%ulevels_nod2D(n)-1,n)=0.0_WP
         ! ensure bottom is zero
         he3flux(mesh%nlevels_nod2D(n):mesh%nl-1,n)=0.0_WP
      end do
      hydrothermal_3he_flux = real(he3flux, kind(hydrothermal_3he_flux))
      DEALLOCATE(he3flux)
      if (partit%mype==0) write(*,*) "DONE:  hydrothermal 3He flux"
   END SUBROUTINE ini_hydrothermal
#endif
   
   SUBROUTINE do_perturb(tracers, partit, mesh)
        IMPLICIT NONE
        type(t_tracer), intent(inout), target :: tracers
        type(t_partit), intent(inout), target :: partit
        type(t_mesh), intent(in), target :: mesh
        integer                          :: n,ii,i
        real(WP)                         :: rnum, min_val, max_val
        integer                          :: seed_size, clock_time
        integer, allocatable             :: seed_array(:)

        ! Initialize random seed for reproducible perturbations
        call random_seed(size=seed_size)
        allocate(seed_array(seed_size))
        
        if (perturb_seed == -1) then
            ! Use system time for random seed (different each run)
            call system_clock(clock_time)
            do i = 1, seed_size
                seed_array(i) = clock_time + 37 * i
            end do
            if (partit%mype==0) write(*,*) 'Using system time-based random seed for perturbations'
        else
            ! Use specified seed for reproducible perturbations
            do i = 1, seed_size
                seed_array(i) = perturb_seed + partit%mype + 37 * i
            end do
            if (partit%mype==0) write(*,*) 'Using specified random seed for perturbations: ', perturb_seed
        end if
        
        call random_seed(put=seed_array)
        deallocate(seed_array)

        ! ================================================================
        ! PERTURBATION REPORTING - START
        ! ================================================================
        if (partit%mype==0) then
            write(*,*) ''
            write(*,*) '========================================================'
            write(*,*) 'FESOM2 INITIAL CONDITION PERTURBATION REPORT'
            write(*,*) '========================================================'
            write(*,*) 'Perturbation Status    : ENABLED (lperturb = .true.)'
            write(*,*) 'Perturbation Mode      : ', trim(perturb_mode)
            write(*,*) 'Perturbation Method    : ', trim(perturb_method)
            if (perturb_seed == -1) then
                write(*,*) 'Random Seed            : SYSTEM TIME (non-reproducible)'
            else
                write(*,*) 'Random Seed            : ', perturb_seed, ' (reproducible)'
            end if
            write(*,*) '--------------------------------------------------------'
        end if
        
        if (trim(perturb_method) == 'uniform') then
            if (partit%mype==0) then
                write(*,*) 'UNIFORM DISTRIBUTION PARAMETERS:'
                write(*,'(A,E15.8,A,E15.8,A)') '  Temperature Range    : [', temp_perturb%min_val, ', ', temp_perturb%max_val, '] K'
                write(*,'(A,E15.8,A,E15.8,A)') '  Salinity Range       : [', salt_perturb%min_val, ', ', salt_perturb%max_val, '] PSU'
                write(*,*) '  Distribution Type    : Flat (equal probability)'
            end if
        else if (trim(perturb_method) == 'gaussian') then
            if (partit%mype==0) then
                write(*,*) 'GAUSSIAN DISTRIBUTION PARAMETERS:'
                write(*,'(A,E15.8,A,E15.8,A)') '  Temperature          : mean=', temp_perturb%min_val, ', σ=', temp_perturb%max_val, ' K'
                write(*,'(A,E15.8,A,E15.8,A)') '  Salinity             : mean=', salt_perturb%min_val, ', σ=', salt_perturb%max_val, ' PSU'
                write(*,*) '  Distribution Type    : Bell curve (68% within ±1σ, 95% within ±2σ)'
            end if
        else
            if (partit%mype==0) then
                write(*,*) 'WARNING: Unknown perturbation method: ', trim(perturb_method)
                write(*,*) 'DEFAULTING TO UNIFORM DISTRIBUTION:'
                write(*,'(A,E15.8,A,E15.8,A)') '  Temperature Range    : [', temp_perturb%min_val, ', ', temp_perturb%max_val, '] K'
                write(*,'(A,E15.8,A,E15.8,A)') '  Salinity Range       : [', salt_perturb%min_val, ', ', salt_perturb%max_val, '] PSU'
            end if
        end if
        
        if (partit%mype==0) then
            write(*,*) '--------------------------------------------------------'
            write(*,*) 'APPLYING PERTURBATIONS TO ALL VERTICAL LEVELS...'
        end if

        do ii=1, 2
          do n=1,partit%myDim_nod2d
            if (ii==1) then
              min_val = temp_perturb%min_val
              max_val = temp_perturb%max_val
            else
              if (ii==2) then
               min_val = salt_perturb%min_val
               max_val = salt_perturb%max_val
              end if
            end if
            call gen_perturbation(rnum, perturb_method, min_val, max_val)
            tracers%data(ii)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n) = &
                                                tracers%data(ii)%values(mesh%ulevels_nod2D(n):mesh%nlevels_nod2D(n)-1,n) + rnum
          end do
        end do
        ! sync halos
        !call exchange_nod3D(tracers%data(1)%values, partit)
        !call exchange_nod3D(tracers%data(2)%values, partit)

        ! ================================================================
        ! PERTURBATION REPORTING - COMPLETION
        ! ================================================================
        if (partit%mype==0) then
            write(*,*) 'PERTURBATION APPLICATION COMPLETED SUCCESSFULLY'
            write(*,*) '--------------------------------------------------------'
            write(*,'(A,I0,A)') '  Horizontal nodes processed : ', partit%myDim_nod2d, ' (per MPI process)'
            write(*,*) '  Vertical levels            : ALL active levels per node'
            write(*,*) '  Tracers perturbed          : Temperature and Salinity'
            write(*,*) '  Perturbation applied to    : Initial field values'
            write(*,*) '========================================================'
            write(*,*) 'PERTURBATION REPORT COMPLETE'
            write(*,*) '========================================================'
            write(*,*) ''
        end if
   END SUBROUTINE do_perturb
    
   SUBROUTINE nc_end

    IMPLICIT NONE
 
    DEALLOCATE(nc_lon, nc_lat, nc_depth)

   END SUBROUTINE nc_end

   SUBROUTINE check_nferr(iost,fname, partit)
   IMPLICIT NONE
      type(t_partit),          intent(inout) :: partit 
      character(len=MAX_PATH), intent(in)    :: fname
      integer, intent(in)                    :: iost
      if (iost .ne. NF_NOERR) then
         write(*,*) 'ERROR: I/O status= "',trim(nf_strerror(iost)),'";',iost,' file= ', trim(fname)
         call par_abort(partit%MPI_COMM_FESOM, partit%mype)
         stop
      endif
   end subroutine check_nferr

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
      integer,  intent(in)                    :: length
      real(wp), dimension(length), intent(in) :: array
      real(wp), intent(in)                    :: value
      integer, intent(out)                    :: ind
      integer                                 :: left, middle, right
      real(wp)                                :: d

      d = 1e-9_WP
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

   SUBROUTINE gen_perturbation(rnum, method, param1, param2)
     real(WP), intent(out)     :: rnum
     character(*), intent(in)  :: method
     real(WP), intent(in)      :: param1, param2
     real(WP)                  :: rtemp1, rtemp2
     
     select case (trim(method))
     case ('uniform')
         ! Uniform distribution: param1=min_val, param2=max_val
         call random_number(rtemp1)
         rnum = (param2 - param1) * rtemp1 + param1
         
     case ('gaussian')
         ! Gaussian distribution: param1=mean (always 0), param2=std_dev
         ! Box-Muller transformation for Gaussian random numbers
         call random_number(rtemp1)
         call random_number(rtemp2)
         
         ! Avoid log(0) by ensuring rtemp1 > 0
         if (rtemp1 < 1.0e-10_WP) rtemp1 = 1.0e-10_WP
         
         ! Box-Muller: generate standard normal, then scale by std_dev
         rnum = param2 * sqrt(-2.0_WP * log(rtemp1)) * cos(2.0_WP * pi * rtemp2)
         
     case default
         ! Default to uniform if unknown method
         call random_number(rtemp1)
         rnum = (param2 - param1) * rtemp1 + param1
     end select
     
   END SUBROUTINE gen_perturbation

   ! Keep old gen_uniform for backward compatibility
   SUBROUTINE gen_uniform(rnum, min_val, max_val )
     real(WP), intent(out) :: rnum
     real(WP), intent(in)  :: min_val, max_val
     call gen_perturbation(rnum, 'uniform', min_val, max_val)
   END SUBROUTINE gen_uniform

END MODULE g_ic3d
