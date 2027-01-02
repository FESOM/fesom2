!==========================================================
! CMOR Variables Diagnostics Module for CMIP6/CMIP7 output
! Ported from FESOM 1.4, adapted for FESOM 2 level-based grid
!==========================================================
module cmor_variables_diag
  use o_PARAM
  use MOD_MESH
  use MOD_PARTIT
  use MOD_TRACER
  use MOD_DYN
  use MOD_ICE
  use o_ARRAYS
  use g_config
  use g_comm_auto
  
  implicit none
  
  public :: init_cmor_diag, compute_cmor_diag, reset_cmor_acc, ldiag_cmor
  public :: save_cmor_advection
  public :: volo, opottemptend, pbo, soga, thetaoga, tos, sos
  public :: siarean, siareas, siextentn, siextents, sivoln, sivols
  ! New CMOR tendency and shortwave diagnostics
  public :: osalttend, opottemprmadvect, opottempdiff
  public :: osaltrmadvect, osaltdiff
  public :: rsdoabsorb
  ! Vertically integrated u*T and v*T on elements (CMIP7 hfx/hfy, depth-integrated)
  public :: utemp_int, vtemp_int, ldiag_cmor_trflx_int, compute_cmor_trflx_int

  private

  ! Control flag for CMOR diagnostics
  logical :: ldiag_cmor = .false.

  ! CMOR diagnostic variables
  logical, save :: initialized = .false.
  logical, save :: first_call = .true.
  real(kind=WP), save :: volo                            ! Ocean volume [m^3]
  real(kind=WP), save, allocatable :: opottemptend(:)    ! Ocean potential temperature tendency [W/m^2] - 2D field
  real(kind=WP), save, allocatable :: pbo(:)             ! Sea water pressure at sea floor [Pa] - 2D field
  real(kind=WP), save, allocatable :: tos(:)             ! Sea surface temperature [degC] - 2D field
  real(kind=WP), save, allocatable :: sos(:)             ! Sea surface salinity [psu] - 2D field
  real(kind=WP), save :: soga, thetaoga                  ! Global mean salinity and temperature
  real(kind=WP), save :: siarean, siareas                ! Sea ice area north/south [10^12 m^2]
  real(kind=WP), save :: siextentn, siextents            ! Sea ice extent north/south [10^12 m^2]
  real(kind=WP), save :: sivoln, sivols                  ! Sea ice volume north/south [10^9 m^3]

  ! Accumulators for FESOM-side time-averaging before XIOS send (reset each output period).
  ! WP_full like the sums over the mesh in compute_cmor_diag: in a single-precision
  ! build a sum over millions of cells or a month of time steps is larger than its next
  ! terms by more than real32 can hold, and soga stood still for decades and then jumped.
  integer,       save :: n_cmor_acc    = 0
  real(kind=WP_full), save :: soga_acc      = 0.0_WP_full
  real(kind=WP_full), save :: thetaoga_acc  = 0.0_WP_full
  real(kind=WP_full), save :: siarean_acc   = 0.0_WP_full
  real(kind=WP_full), save :: siareas_acc   = 0.0_WP_full
  real(kind=WP_full), save :: siextentn_acc = 0.0_WP_full
  real(kind=WP_full), save :: siextents_acc = 0.0_WP_full
  real(kind=WP_full), save :: sivoln_acc    = 0.0_WP_full
  real(kind=WP_full), save :: sivols_acc    = 0.0_WP_full

  ! New CMOR diagnostic variables
  real(kind=WP), save, allocatable :: osalttend(:)          ! Salinity tendency [psu*m/s] - 2D column-integrated
  real(kind=WP), save, allocatable :: opottemprmadvect(:)   ! Temp tendency from advection [W/m^2] - 2D
  real(kind=WP), save, allocatable :: opottempdiff(:)       ! Temp tendency from diffusion [W/m^2] - 2D
  real(kind=WP), save, allocatable :: osaltrmadvect(:)      ! Salt tendency from advection [psu*m/s] - 2D
  real(kind=WP), save, allocatable :: osaltdiff(:)          ! Salt tendency from diffusion [psu*m/s] - 2D
  real(kind=WP), save, allocatable :: rsdoabsorb(:,:)       ! Shortwave absorption per layer [W/m^2] - 3D (nl-1, nod2D)

  ! Column integrals of u*T and v*T on elements [m2 s-1 degC], eastward and northward.
  ! Computed only when an output stream uses them: ini_mean_io sets
  ! ldiag_cmor_trflx_int when it defines utemp_int or vtemp_int.
  logical,       save              :: ldiag_cmor_trflx_int = .false.
  real(kind=WP), save, allocatable :: utemp_int(:)          ! (myDim_elem2D)
  real(kind=WP), save, allocatable :: vtemp_int(:)          ! (myDim_elem2D)
  ! rotated-to-geographic coefficients per element: (u,v)_geo = (r1*u+r2*v, r3*u+r4*v)
  real(kind=WP), save, allocatable :: trflx_int_r2g(:,:)    ! (4, myDim_elem2D)

  ! Auxiliary arrays for tendency tracking
  ! FESOM 2 uses (level, nod2D) indexing
  ! layer contents hnode*T and hnode*S of the previous call, so that the tendencies
  ! include the change of the layer thickness (zlevel, zstar)
  real(kind=WP), save, allocatable :: previous_temp(:,:)  ! (nl-1, myDim_nod2D)
  real(kind=WP), save, allocatable :: previous_salt(:,:)  ! (nl-1, myDim_nod2D)

  ! Snapshots of advection del_ttf saved by oce_ale_tracer.F90
  real(kind=WP), save, allocatable :: cmor_del_ttf_adv_temp(:,:)  ! (nl-1, myDim_nod2D)
  real(kind=WP), save, allocatable :: cmor_del_ttf_adv_salt(:,:)  ! (nl-1, myDim_nod2D)
  
contains

  !=================================================================
  ! Initialize CMOR diagnostics
  !=================================================================
  subroutine init_cmor_diag(partit, mesh)
    implicit none
    type(t_partit), intent(inout), target :: partit
    type(t_mesh),   intent(in),    target :: mesh
    integer :: n2, k, ierr
    real(kind=WP_full) :: volo_local, volo_sum

    if (partit%mype == 0) then
        write(*,*) '____________________________________________________________'
        write(*,*) ' --> Initializing CMOR diagnostics for CMIP6/CMIP7'
    end if

    ! Compute ocean volume by summing over all levels and 2D nodes
    ! FESOM 2: loop over (level, nod2D), not nod3D
    ! Use areasvol which accounts for ice shelf cavities (uses bottom face area
    ! for first wet cell under cavity instead of top face)
    volo_local = 0.0_WP_full
    do n2 = 1, partit%myDim_nod2D
       do k = mesh%ulevels_nod2D(n2), mesh%nlevels_nod2D(n2)-1
          volo_local = volo_local + real(mesh%areasvol(k, n2), WP_full) * mesh%hnode(k, n2)
       end do
    end do
    call MPI_AllREDUCE(volo_local, volo_sum, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
    volo = real(volo_sum, WP)
  
    ! Allocate 2D arrays (indexed by nod2D)
    allocate(opottemptend(partit%myDim_nod2D))
    allocate(pbo(partit%myDim_nod2D))
    allocate(tos(partit%myDim_nod2D))
    allocate(sos(partit%myDim_nod2D))

    ! Allocate new tendency and shortwave diagnostic arrays
    allocate(osalttend(partit%myDim_nod2D))
    allocate(opottemprmadvect(partit%myDim_nod2D))
    allocate(opottempdiff(partit%myDim_nod2D))
    allocate(osaltrmadvect(partit%myDim_nod2D))
    allocate(osaltdiff(partit%myDim_nod2D))
    allocate(rsdoabsorb(mesh%nl-1, partit%myDim_nod2D))
    allocate(utemp_int(partit%myDim_elem2D), vtemp_int(partit%myDim_elem2D))
    utemp_int = 0.0_WP
    vtemp_int = 0.0_WP

    ! Allocate previous tracer arrays (level, nod2D)
    allocate(previous_temp(mesh%nl-1, partit%myDim_nod2D))
    allocate(previous_salt(mesh%nl-1, partit%myDim_nod2D))

    ! Allocate advection snapshot arrays
    allocate(cmor_del_ttf_adv_temp(mesh%nl-1, partit%myDim_nod2D))
    allocate(cmor_del_ttf_adv_salt(mesh%nl-1, partit%myDim_nod2D))

    opottemptend = 0.0_WP
    pbo = 0.0_WP
    tos = 0.0_WP
    sos = 0.0_WP
    osalttend = 0.0_WP
    opottemprmadvect = 0.0_WP
    opottempdiff = 0.0_WP
    osaltrmadvect = 0.0_WP
    osaltdiff = 0.0_WP
    rsdoabsorb = 0.0_WP
    previous_temp = 0.0_WP
    previous_salt = 0.0_WP
    cmor_del_ttf_adv_temp = 0.0_WP
    cmor_del_ttf_adv_salt = 0.0_WP

    n_cmor_acc    = 0
    soga_acc      = 0.0_WP_full
    thetaoga_acc  = 0.0_WP_full
    siarean_acc   = 0.0_WP_full
    siareas_acc   = 0.0_WP_full
    siextentn_acc = 0.0_WP_full
    siextents_acc = 0.0_WP_full
    sivoln_acc    = 0.0_WP_full
    sivols_acc    = 0.0_WP_full

    initialized = .true.
    first_call = .true.
    
    if (partit%mype == 0) then
        write(*,*) '    Global ocean volume = ', volo, ' m^3'
        write(*,*) '    CMOR diagnostics initialized'
    end if
    
  end subroutine init_cmor_diag


  !=================================================================
  ! Compute CMOR diagnostics
  !=================================================================
  subroutine compute_cmor_diag(tracers, ice, dynamics, partit, mesh)
    use g_forcing_arrays, only: sw_3d
    implicit none
    type(t_tracer), intent(in),    target :: tracers
    type(t_ice),    intent(in),    target :: ice
    type(t_dyn),    intent(in),    target :: dynamics
    type(t_partit), intent(inout), target :: partit
    type(t_mesh),   intent(in),    target :: mesh

    integer :: n2, k, ierr, ku, kl
    real(kind=WP) :: z_up, z_lo, dens_val, dz
    ! sums over the mesh, always double
    real(kind=WP_full) :: volo_sum, soga_sum, thetaoga_sum, vol
    real(kind=WP_full) :: siarean_sum, siareas_sum, siextentn_sum, siextents_sum, sivoln_sum, sivols_sum
    real(kind=WP), dimension(:,:), pointer :: temp, salt
    real(kind=WP), dimension(:),   pointer :: eta_n
    

    if (.not. initialized) call init_cmor_diag(partit, mesh)
    
    ! Point to tracer data: FESOM 2 uses (level, nod2D) indexing
    temp => tracers%data(1)%values(:,:)
    salt => tracers%data(2)%values(:,:)
    eta_n => dynamics%eta_n(:)
    
    ! Initialize previous tracer arrays on first call
    if (first_call) then
        do n2 = 1, partit%myDim_nod2D
            do k = mesh%ulevels_nod2D(n2), mesh%nlevels_nod2D(n2)-1
                previous_temp(k, n2) = temp(k, n2) * mesh%hnode(k, n2)
                previous_salt(k, n2) = salt(k, n2) * mesh%hnode(k, n2)
            end do
        end do
        first_call = .false.
    end if

    ! Initialize arrays
    opottemptend = 0.0_WP
    osalttend = 0.0_WP
    opottemprmadvect = 0.0_WP
    osaltrmadvect = 0.0_WP
    pbo = 0.0_WP
    
    !=================================================================
    ! Compute bottom pressure and temperature tendency
    ! FESOM 2: loop over 2D nodes, then levels
    !=================================================================
    do n2 = 1, partit%myDim_nod2D
        ku = mesh%ulevels_nod2D(n2)  ! Upper level (surface or cavity)
        kl = mesh%nlevels_nod2D(n2)  ! Bottom level + 1
        
        ! Bottom pressure: SSH contribution. With zlevel and zstar the layer
        ! thicknesses below already contain the surface elevation, except under
        ! ice-shelf cavities, where they are fixed.
        if (trim(which_ALE)=='linfs' .or. ku>1) pbo(n2) = eta_n(n2) * density_0 * g
        
        ! Loop through water column levels
        z_up = mesh%zbar_3d_n(ku, n2)  ! Top of first layer
        
        do k = ku, kl-1
            z_lo = mesh%zbar_3d_n(k+1, n2)  ! Bottom of current layer
            dz = abs(z_up - z_lo)
            
            ! Use density_m_rho0 if available, else use density_0
            if (allocated(density_m_rho0)) then
                dens_val = density_0 + density_m_rho0(k, n2)
            else
                dens_val = density_0
            end if
            
            ! Bottom pressure: steric contribution (accumulate through column)
            pbo(n2) = pbo(n2) + g * dz * dens_val
            
            ! Temperature tendency: d(T*dz)/dt * rho * Cp
            ! Tendency is expressed as rate of change of heat content per unit area
            opottemptend(n2) = opottemptend(n2) + &
                (temp(k, n2) * mesh%hnode(k, n2) - previous_temp(k, n2)) / dt * vcpw

            ! Salinity tendency: d(S*dz)/dt [psu*m/s]
            osalttend(n2) = osalttend(n2) + &
                (salt(k, n2) * mesh%hnode(k, n2) - previous_salt(k, n2)) / dt

            ! Advection tendency from saved del_ttf snapshots
            ! del_ttf_adv has units [tracer*m], divide by dt to get [tracer*m/s]
            ! For temperature: multiply by vcpw to get W/m^2
            opottemprmadvect(n2) = opottemprmadvect(n2) + &
                cmor_del_ttf_adv_temp(k, n2) / dt * vcpw

            ! For salinity: keep in [psu*m/s]
            osaltrmadvect(n2) = osaltrmadvect(n2) + &
                cmor_del_ttf_adv_salt(k, n2) / dt

            z_up = z_lo
        end do
    end do

    !=================================================================
    ! Diffusion tendency = total tendency - advection tendency
    !=================================================================
    do n2 = 1, partit%myDim_nod2D
        opottempdiff(n2) = opottemptend(n2) - opottemprmadvect(n2)
        osaltdiff(n2) = osalttend(n2) - osaltrmadvect(n2)
    end do

    !=================================================================
    ! Shortwave absorption per layer from sw_3d
    ! sw_3d is temperature flux at level interfaces [K*m/s]
    ! Absorption in layer k = (sw_3d(k) - sw_3d(k+1)) * vcpw [W/m^2]
    !=================================================================
    ! sw_3d is only allocated with shortwave penetration (use_sw_pene)
    rsdoabsorb = 0.0_WP
    if (allocated(sw_3d)) then
        do n2 = 1, partit%myDim_nod2D
            ku = mesh%ulevels_nod2D(n2)
            kl = mesh%nlevels_nod2D(n2)
            do k = ku, kl-1
                rsdoabsorb(k, n2) = (sw_3d(k, n2) - sw_3d(k+1, n2)) * vcpw
            end do
        end do
    end if
    
    !=================================================================
    ! Compute global mean salinity and temperature
    ! Volume-weighted average over all levels
    ! Use areasvol for proper cavity handling
    !=================================================================
    ! volo is recomputed with the current layer thicknesses, like the numerators
    soga_sum = 0.0_WP_full
    thetaoga_sum = 0.0_WP_full
    volo_sum = 0.0_WP_full
    do n2 = 1, partit%myDim_nod2D
        do k = mesh%ulevels_nod2D(n2), mesh%nlevels_nod2D(n2)-1
            vol = real(mesh%areasvol(k, n2), WP_full) * mesh%hnode(k, n2)
            soga_sum = soga_sum + salt(k, n2) * vol
            thetaoga_sum = thetaoga_sum + temp(k, n2) * vol
            volo_sum = volo_sum + vol
        end do
    end do
    call MPI_AllREDUCE(MPI_IN_PLACE, volo_sum, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
    call MPI_AllREDUCE(MPI_IN_PLACE, soga_sum, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
    call MPI_AllREDUCE(MPI_IN_PLACE, thetaoga_sum, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
    soga_sum = soga_sum / volo_sum
    thetaoga_sum = thetaoga_sum / volo_sum
    volo = real(volo_sum, WP)
  
    !=================================================================
    ! Compute sea surface temperature and salinity
    ! Use uppermost wet level for each node
    !=================================================================
    do n2 = 1, partit%myDim_nod2D
        k = mesh%ulevels_nod2D(n2)  ! Surface level (or first wet level in cavity)
        tos(n2) = temp(k, n2)
        sos(n2) = salt(k, n2)
    end do
    
    !=================================================================
    ! Compute sea ice diagnostics
    !=================================================================
    siarean_sum = 0.0_WP_full
    siareas_sum = 0.0_WP_full
    siextentn_sum = 0.0_WP_full
    siextents_sum = 0.0_WP_full
    sivoln_sum = 0.0_WP_full
    sivols_sum = 0.0_WP_full
    
    do n2 = 1, partit%myDim_nod2D
        ! geographical latitude; coord_nod2D is on the rotated grid
        if (mesh%geo_coord_nod2D(2, n2) > 0.0_WP) then
            ! Northern hemisphere
            siarean_sum = siarean_sum + real(ice%data(1)%values(n2), WP_full) * mesh%area(1, n2)
            if (ice%data(1)%values(n2) >= 0.15_WP) then
                siextentn_sum = siextentn_sum + mesh%area(1, n2)
            end if
            sivoln_sum = sivoln_sum + real(ice%data(2)%values(n2), WP_full) * mesh%area(1, n2)
        else
            ! Southern hemisphere
            siareas_sum = siareas_sum + real(ice%data(1)%values(n2), WP_full) * mesh%area(1, n2)
            if (ice%data(1)%values(n2) >= 0.15_WP) then
                siextents_sum = siextents_sum + mesh%area(1, n2)
            end if
            sivols_sum = sivols_sum + real(ice%data(2)%values(n2), WP_full) * mesh%area(1, n2)
        end if
    end do
    
    call MPI_AllREDUCE(MPI_IN_PLACE, siarean_sum, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
    call MPI_AllREDUCE(MPI_IN_PLACE, siareas_sum, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
    call MPI_AllREDUCE(MPI_IN_PLACE, siextentn_sum, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
    call MPI_AllREDUCE(MPI_IN_PLACE, siextents_sum, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
    call MPI_AllREDUCE(MPI_IN_PLACE, sivoln_sum, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
    call MPI_AllREDUCE(MPI_IN_PLACE, sivols_sum, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
    
    ! Convert to proper units
    siarean_sum = siarean_sum / 1.0e12_WP_full      ! to 10^12 m^2
    siareas_sum = siareas_sum / 1.0e12_WP_full      ! to 10^12 m^2
    siextentn_sum = siextentn_sum / 1.0e12_WP_full  ! to 10^12 m^2
    siextents_sum = siextents_sum / 1.0e12_WP_full  ! to 10^12 m^2
    sivoln_sum = sivoln_sum / 1.0e9_WP_full         ! to 10^9 m^3
    sivols_sum = sivols_sum / 1.0e9_WP_full         ! to 10^9 m^3

    ! NOTE: XIOS send for these scalars happens in fesom_module.F90 right
    ! after compute_diagnostics returns. Placing it here would create a
    ! circular module dependency: io_xios → diagnostics → cmor_variables_diag
    ! → io_xios.

    ! Accumulate instantaneous 0D scalars; overwrite public vars with running
    ! mean so the XIOS send sees a proper time-average. Reset is triggered
    ! from fesom_module.F90 via monthly_event (calendar-based, independent of
    ! XIOS field name configuration).
    n_cmor_acc    = n_cmor_acc    + 1
    soga_acc      = soga_acc      + soga_sum
    thetaoga_acc  = thetaoga_acc  + thetaoga_sum
    siarean_acc   = siarean_acc   + siarean_sum
    siareas_acc   = siareas_acc   + siareas_sum
    siextentn_acc = siextentn_acc + siextentn_sum
    siextents_acc = siextents_acc + siextents_sum
    sivoln_acc    = sivoln_acc    + sivoln_sum
    sivols_acc    = sivols_acc    + sivols_sum
    soga      = real(soga_acc      / n_cmor_acc, WP)
    thetaoga  = real(thetaoga_acc  / n_cmor_acc, WP)
    siarean   = real(siarean_acc   / n_cmor_acc, WP)
    siareas   = real(siareas_acc   / n_cmor_acc, WP)
    siextentn = real(siextentn_acc / n_cmor_acc, WP)
    siextents = real(siextents_acc / n_cmor_acc, WP)
    sivoln    = real(sivoln_acc    / n_cmor_acc, WP)
    sivols    = real(sivols_acc    / n_cmor_acc, WP)

    if (ldiag_cmor_trflx_int) call compute_cmor_trflx_int(tracers, dynamics, partit, mesh)

    ! Update previous tracer values for next time step
    do n2 = 1, partit%myDim_nod2D
        do k = mesh%ulevels_nod2D(n2), mesh%nlevels_nod2D(n2)-1
            previous_temp(k, n2) = temp(k, n2) * mesh%hnode(k, n2)
            previous_salt(k, n2) = salt(k, n2) * mesh%hnode(k, n2)
        end do
    end do

  end subroutine compute_cmor_diag


  !=================================================================
  ! Column integrals of the heat transport velocity product on elements:
  !   utemp_int = sum_k u_k * T_k * h_k,  vtemp_int = sum_k v_k * T_k * h_k   [m2 s-1 degC]
  ! u, v are the element velocities plus the GM bolus velocity (Fer_GM), and T_k
  ! is the mean of the three vertex temperatures, as in diag_trflx (utemp/vtemp).
  ! h_k is the mean of the three vertex layer thicknesses hnode of this step, so a
  ! time mean of the integral is the time mean of the transport, also when hnode
  ! changes (zlevel, zstar). Multiply by rho_0*cp and a face width to get W.
  ! The pair is rotated to geographic east/north here, at the element centroid,
  ! as io_r2g does for utemp/vtemp in the native output.
  ! Does not need ldiag_trflx.
  !=================================================================
  subroutine compute_cmor_trflx_int(tracers, dynamics, partit, mesh)
    use g_rotate_grid, only: vector_r2g
    implicit none
    type(t_tracer), intent(in),    target :: tracers
    type(t_dyn),    intent(in),    target :: dynamics
    type(t_partit), intent(inout), target :: partit
    type(t_mesh),   intent(in),    target :: mesh

    integer       :: elem, nz, k, elnodes(3)
    real(kind=WP) :: su, sv, uu, vv, tc, hc, x(3), xmin, xc, yc, a, b
    real(kind=WP), dimension(:,:,:), pointer :: UV, fer_UV
    real(kind=WP), dimension(:,:),   pointer :: temp

    if (.not. allocated(utemp_int)) return
    UV   => dynamics%uv(:,:,:)
    temp => tracers%data(1)%values(:,:)
    if (Fer_GM) fer_UV => dynamics%fer_uv(:,:,:)

    if (.not. allocated(trflx_int_r2g)) then
        allocate(trflx_int_r2g(4, partit%myDim_elem2D))
        do elem = 1, partit%myDim_elem2D
            if (rotated_grid .or. force_rotation) then
                elnodes = mesh%elem2D_nodes(:, elem)
                ! centroid in rotated coordinates, across the cyclic seam as elem_center
                x    = mesh%coord_nod2D(1, elnodes)
                xmin = minval(x)
                do k = 1, 3
                    if (x(k)-xmin >= cyclic_length/2.0_WP) x(k) = x(k) - cyclic_length
                    if (x(k)-xmin < -cyclic_length/2.0_WP) x(k) = x(k) + cyclic_length
                end do
                xc = sum(x)/3.0_WP
                yc = sum(mesh%coord_nod2D(2, elnodes))/3.0_WP
                a = 1.0_WP; b = 0.0_WP
                call vector_r2g(a, b, xc, yc, 0)
                trflx_int_r2g(1, elem) = a
                trflx_int_r2g(3, elem) = b
                a = 0.0_WP; b = 1.0_WP
                call vector_r2g(a, b, xc, yc, 0)
                trflx_int_r2g(2, elem) = a
                trflx_int_r2g(4, elem) = b
            else
                trflx_int_r2g(:, elem) = (/ 1.0_WP, 0.0_WP, 0.0_WP, 1.0_WP /)
            end if
        end do
    end if

    do elem = 1, partit%myDim_elem2D
        elnodes = mesh%elem2D_nodes(:, elem)
        su = 0.0_WP
        sv = 0.0_WP
        do nz = mesh%ulevels(elem), mesh%nlevels(elem)-1
            uu = UV(1, nz, elem)
            vv = UV(2, nz, elem)
            if (Fer_GM) then
                uu = uu + fer_UV(1, nz, elem)
                vv = vv + fer_UV(2, nz, elem)
            end if
            tc = sum(temp(nz, elnodes))/3.0_WP
            hc = sum(mesh%hnode(nz, elnodes))/3.0_WP
            su = su + uu*tc*hc
            sv = sv + vv*tc*hc
        end do
        utemp_int(elem) = trflx_int_r2g(1, elem)*su + trflx_int_r2g(2, elem)*sv
        vtemp_int(elem) = trflx_int_r2g(3, elem)*su + trflx_int_r2g(4, elem)*sv
    end do
  end subroutine compute_cmor_trflx_int


  !=================================================================
  ! Save advection del_ttf snapshot for tendency decomposition.
  ! Called from oce_ale_tracer.F90 after advection, before diffusion.
  !=================================================================
  subroutine save_cmor_advection(tr_num, del_ttf, local_nod2D, nlev)
    implicit none
    integer, intent(in) :: tr_num, local_nod2D, nlev
    real(kind=WP_full), intent(in) :: del_ttf(nlev, local_nod2D)

    if (.not. initialized) return

    if (tr_num == 1) then
        ! Temperature (tracer 1)
        cmor_del_ttf_adv_temp(1:nlev, 1:local_nod2D) = del_ttf(1:nlev, 1:local_nod2D)
    else if (tr_num == 2) then
        ! Salinity (tracer 2)
        cmor_del_ttf_adv_salt(1:nlev, 1:local_nod2D) = del_ttf(1:nlev, 1:local_nod2D)
    end if

  end subroutine save_cmor_advection

  ! Reset 0D accumulators after the monthly send. Called from fesom_module.F90
  ! gated on monthly_event (not xios_field_is_active) so it fires regardless
  ! of XIOS field name configuration.
  subroutine reset_cmor_acc()
    n_cmor_acc    = 0
    soga_acc      = 0.0_WP_full
    thetaoga_acc  = 0.0_WP_full
    siarean_acc   = 0.0_WP_full
    siareas_acc   = 0.0_WP_full
    siextentn_acc = 0.0_WP_full
    siextents_acc = 0.0_WP_full
    sivoln_acc    = 0.0_WP_full
    sivols_acc    = 0.0_WP_full
  end subroutine reset_cmor_acc

end module cmor_variables_diag
