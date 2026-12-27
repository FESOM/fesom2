MODULE io_RESTART
  use restart_file_group_module
  use io_fesom_file_module, only: parallel_write_enabled, set_parallel_write, fesom_file_type
  use restart_derivedtype_module
  use g_clock
  use g_config
  use o_arrays
  use g_backscatter
  use MOD_TRACER
  use MOD_ICE
  use MOD_DYN
  use MOD_MESH
  use MOD_PARTIT
  use fortran_utils
  use mpi
#if defined(__oasis)
  use cpl_driver, only: nsend, cpl_send, cplsnd, o2a_count_nod, cpl_o2a_restart_read
#endif
#if defined(__icepack)
  use icedrv_main
#endif 
#if defined (__cvmix)
  use g_cvmix_tke
  use g_cvmix_idemix
  use g_cvmix_idemix2
#endif  
#if defined(__recom)
  use recom_glovar
  use recom_config
  use recom_ciso
#endif
#if defined(__recom) && defined(__usetp)
  use oce_ale_tracer_module, only: calc_slice
#endif
  
  implicit none
  public :: read_initial_conditions, write_initial_conditions, finalize_restart
  private

  integer,       save       :: globalstep=0 ! todo: remove this from module scope as it will mess things up if we use async read/write from the same process
  real(kind=WP)             :: ctime !current time in seconds from the beginning of the year

  type(restart_file_group) , save :: oce_files
  
  type(restart_file_group) , save :: ice_files
  
#if defined(__icepack)
  type(restart_file_group) , save, public :: icepack_files
#endif  

#if defined(__recom)
  ! REcoM's restart fields are real64 (REcoM's own WP), also in a single-precision
  ! build, and the restart keeps them at that precision
  type(restart_file_group) , save :: bio_files
#endif

  integer, parameter :: RAW_RESTART_METADATA_RANK = 0


  contains

!--------------------------------------------------------------------------------------------
! Helper functions for constructing restart file paths
!--------------------------------------------------------------------------------------------

! Build NetCDF restart file path: one restart instant per file, stamped with the
! date of that instant (see calendar_stamp in fortran_utils for how the clock
! state is turned into that stamp, and why the writer and a later reader agree
! on it). The ".nc" suffix is chopped off again by the read and write routines to
! get the directory that holds the per-variable files; it is kept here because
! that is the name the rest of the code and the user see.
function nc_restart_path(component, root_path) result(path)
  use fortran_utils, only: calendar_stamp
  implicit none
  character(len=*), intent(in) :: component, root_path
  character(:), allocatable :: path

  path = trim(root_path) // trim(runid) // '.' // &
         calendar_stamp(yearnew, daynew, nint(timenew), 365+fleapyear) // &
         '.' // trim(component) // '.restart.nc'
end function nc_restart_path

! Pre-2.8 name of a restart file: one file per year, holding every restart
! record written during that year. Only used to keep reading restarts written by
! an older FESOM; nothing writes this layout any more.
pure function nc_restart_path_legacy(component, year, root_path) result(path)
  implicit none
  character(len=*), intent(in) :: component, root_path
  integer, intent(in) :: year
  character(:), allocatable :: path
  character(4) :: cyear

  write(cyear, '(i4)') year
  path = trim(root_path) // trim(runid) // '.' // cyear // '.' // trim(component) // '.restart.nc'
end function nc_restart_path_legacy

! Build raw restart directory path
pure function build_raw_restart_dirpath(root_path) result(path)
  implicit none
  character(len=*), intent(in) :: root_path
  character(:), allocatable :: path
  
  path = trim(root_path) // trim(runid) // '_raw_restart'
end function build_raw_restart_dirpath

! Build raw restart info file path
pure function build_raw_restart_infopath(root_path) result(path)
  implicit none
  character(len=*), intent(in) :: root_path
  character(:), allocatable :: path
  
  path = trim(root_path) // trim(runid) // '_raw_restart'
end function build_raw_restart_infopath

! Build binary restart directory path
pure function build_bin_restart_dirpath(root_path) result(path)
  implicit none
  character(len=*), intent(in) :: root_path
  character(:), allocatable :: path
  
  path = trim(root_path) // trim(runid) // '_bin_restart'
end function build_bin_restart_dirpath

! Build binary restart info file path
pure function build_bin_restart_infopath(root_path) result(path)
  implicit none
  character(len=*), intent(in) :: root_path
  character(:), allocatable :: path
  
  path = trim(root_path) // trim(runid) // '_bin_restart'
end function build_bin_restart_infopath

!
!--------------------------------------------------------------------------------------------
! ini_ocean_io initializes ocean_file datatype which contains information of all variables need to be written into 
! the ocean restart file. This is the only place need to be modified if a new variable is added!
subroutine ini_ocean_io(dynamics, tracers, partit, mesh)
#ifdef ENABLE_NVHPC_WORKAROUNDS
  use nvfortran_subarray_workaround_module
#endif
  integer                   :: j, id
  character(500)            :: longname
  character(500)            :: trname, units
  type(t_mesh), target :: mesh
  type(t_partit), intent(inout), target :: partit
  type(t_tracer), target :: tracers
  type(t_dyn), target :: dynamics
  logical, save :: has_been_called = .false.
#if defined(__recom)
  logical :: is_recom_tracer
#endif

  if(has_been_called) return
  has_been_called = .true.

  ! Select the write path before any restart file is initialised: fesom_file's
  ! init builds the redistribution schedules and the writer communicator, and
  ! both must exist before the first collective create.
  call set_parallel_write(parallel_write, n_writers_restart, n_readers_restart)

  !===========================================================================
  !===================== Definition part =====================================
  !===========================================================================
  !___Define the netCDF variables for 2D fields_______________________________
  !___SSH_____________________________________________________________________
  call oce_files%def_node_var('ssh', 'sea surface elevation', 'm',   dynamics%eta_n, mesh, partit)
  !___ALE related fields______________________________________________________
  call oce_files%def_node_var('hbar', 'ALE surface elevation', 'm',   mesh%hbar, mesh, partit)
!!PS   call oce_files%def_node_var('ssh_rhs', 'RHS for the elevation', '?',   ssh_rhs, mesh, partit)
  call oce_files%def_node_var('ssh_rhs_old', 'RHS for the elevation', '?',   dynamics%ssh_rhs_old, mesh, partit)
  ! d_eta is passed to ssh_solve_cg as X: it is the CG initial guess as well as the solution.
  ! The CG stops on a relative residual (soltol), not at machine precision, so the result
  ! depends on the guess -> prognostic.
  ! Not allocated with split-explicit subcycling (use_ssh_se_subcycl), which does not use the CG solver.
  if (allocated(dynamics%d_eta)) &
  call oce_files%def_node_var_optional('d_eta', 'SSH increment / CG initial guess', 'm', dynamics%d_eta, mesh, partit)
  ! hnode and hnode_new are real64 also in a single-precision build, and are restarted as such
  call oce_files%def_node_var('hnode', 'nodal layer thickness', 'm',   mesh%hnode, mesh, partit)
  ! hnode_new is filled by vert_vel_ale, but fer_solve_Gamma and init_Redi_GM run EARLIER in
  ! the step and read it (oce_fer_gm.F90:82, :266), so with Fer_GM they consume the previous
  ! step's value -> prognostic across the step boundary. Also written by the binary path
  ! (MOD_MESH.F90, write_bin_array(mesh%hnode_new)).
  call oce_files%def_node_var_optional('hnode_new', 'nodal layer thickness, next step', 'm', mesh%hnode_new, mesh, partit)
  
  !___Define the netCDF variables for 3D fields_______________________________
#ifdef ENABLE_NVHPC_WORKAROUNDS
  dynamics_workaround => dynamics
  tracers_workaround  => tracers
  if (allocated(tracer_restart_name)) deallocate(tracer_restart_name)
  allocate(tracer_restart_name(tracers%num_tracers))
  tracer_restart_name = ''
#endif
  call oce_files%def_elem_var('u', 'zonal velocity',        'm/s', dynamics%uv(1,:,:), mesh, partit)
  call oce_files%def_elem_var('v', 'meridional velocity',   'm/s', dynamics%uv(2,:,:), mesh, partit)
  call oce_files%def_elem_var('urhs_AB', 'Adams-Bashforth for u (n-1 for AB2 and n-2 for AB3)', 'm/s', dynamics%uv_rhsAB(1,1,:,:), mesh, partit)
  call oce_files%def_elem_var('vrhs_AB', 'Adams-Bashforth for v (n-1 for AB2 and n-2 for AB3)', 'm/s', dynamics%uv_rhsAB(1,2,:,:), mesh, partit)
  if (dynamics%AB_order==3) then
       call oce_files%def_elem_var_optional('urhs_AB3', 'Adams-Bashforth for u (n-1) for AB3', 'm/s', dynamics%uv_rhsAB(2,1,:,:), mesh, partit)
       call oce_files%def_elem_var_optional('vrhs_AB3', 'Adams-Bashforth for v (n-1) for AB3', 'm/s', dynamics%uv_rhsAB(2,2,:,:), mesh, partit)
  end if
  
!___Save restart variables for TKE and IDEMIX_________________________________
!   if (trim(mix_scheme)=='cvmix_TKE' .or. trim(mix_scheme)=='cvmix_TKE+IDEMIX') then
#if defined (__cvmix)
  if (mix_scheme_nmb==5 .or. mix_scheme_nmb==56) then
        call oce_files%def_node_var_optional('tke', 'Turbulent Kinetic Energy', 'm2/s2', tke(:,:), mesh, partit)
  endif
  if (mix_scheme_nmb==6 .or. mix_scheme_nmb==56) then
        call oce_files%def_elem_var_optional('iwe', 'Internal Wave Energy'    , 'm2/s2', iwe(:,:), mesh, partit)
  endif
  if (mod(mix_scheme_nmb,10)==7) then
        call oce_files%def_node_var_optional('iwe2_Eiw'     , 'IDEMIX2 low-mode IW energy'     , 'm2/s2', iwe2_E_iw(:,:,1),       mesh, partit)
        if (idemix2_enable_M2) then
            call oce_files%def_node_var_optional('iwe2_EM2'     , 'IDEMIX2 M2 spectral energy'      , 'm2/s2', iwe2_E_M2(:,:,1),      mesh, partit, nfbin=idemix2_nfbin)
            call oce_files%def_node_var_optional('iwe2_EM2divh' , 'IDEMIX2 M2 horiz div (AB2 prev)' , 'm2/s3', iwe2_E_M2_divh(:,:,1), mesh, partit, nfbin=idemix2_nfbin)
            call oce_files%def_node_var_optional('iwe2_EM2divs' , 'IDEMIX2 M2 spec  div (AB2 prev)' , 'm2/s3', iwe2_E_M2_divs(:,:,1), mesh, partit, nfbin=idemix2_nfbin)
        end if
        if (idemix2_enable_niw) then
            call oce_files%def_node_var_optional('iwe2_Eniw'    , 'IDEMIX2 NIW spectral energy'     , 'm2/s2', iwe2_E_niw(:,:,1),      mesh, partit, nfbin=idemix2_nfbin)
            call oce_files%def_node_var_optional('iwe2_Eniwdivh', 'IDEMIX2 NIW horiz div (AB2 prev)', 'm2/s3', iwe2_E_niw_divh(:,:,1), mesh, partit, nfbin=idemix2_nfbin)
            call oce_files%def_node_var_optional('iwe2_Eniwdivs', 'IDEMIX2 NIW spec  div (AB2 prev)', 'm2/s3', iwe2_E_niw_divs(:,:,1), mesh, partit, nfbin=idemix2_nfbin)
        end if
  endif
#endif  
  if (dynamics%opt_visc==8) then
        call oce_files%def_elem_var_optional('uke', 'unresolved kinetic energy', 'm2/s2', uke(:,:), mesh, partit)
        call oce_files%def_elem_var_optional('uke_rhs', 'unresolved kinetic energy rhs', 'm2/s2', uke_rhs(:,:), mesh, partit)
  endif
  
  do j=1,tracers%num_tracers
     id=tracers%data(j)%ID  !MB: Avoid hard-wired tracer assignments like SELECT CASE(j)

     ! Determine if this tracer belongs to REcoM.
     ! Physical/passive tracers with known IDs (1,2,6,11,12,14,39,101-103) are
     ! never REcoM tracers. All others in the DEFAULT branch below are treated
     ! as REcoM tracers when __recom is defined.
#if defined(__recom)
     SELECT CASE (id)
       CASE(1,2,6,11,12,14,39,101,102,103)
         is_recom_tracer = .false.
       CASE DEFAULT
         is_recom_tracer = .true.
     END SELECT
#endif

     SELECT CASE (id)
       CASE(1)
         trname='temp'
         longname='potential temperature'
         units='degC'
       CASE(2)
         trname='salt'
         longname='salinity'
         units='psu'
       CASE(6)
         trname='sf6'
         longname='sulfur hexafluoride'
         units='mol / m**3'
       CASE(11)
         trname='cfc11'
         longname='chlorofluorocarbon CFC-11'
         units='mol / m**3'
       CASE(12)
         trname='cfc12'
         longname='chlorofluorocarbon CFC-12'
         units='mol / m**3'
       CASE(14)
         trname='r14c'
         longname='14C / C ratio of DIC'
         units='none'
       CASE(39)
         trname='r39ar'
         longname='39Ar / Ar ratio'
         units='none'
       CASE(101)
         trname='h2o18'
         longname='h2o18 concentration'
         units='kmol/m**3'
       CASE(102)
         trname='hDo16'
         longname='hDo16 concentration'
         units='kmol/m**3'
       CASE(103)
         trname='h2o16'
         longname='h2o16 concentration'
         units='kmol/m**3'
       CASE DEFAULT
         write(trname,'(A3,i4.4)') 'tra_', j
         write(longname,'(A15,i4.4)') 'passive tracer ', j
         units='none'
     END SELECT
#ifdef ENABLE_NVHPC_WORKAROUNDS
     tracer_restart_name(j) = trname
#endif
     if ((tracers%data(j)%ID==101) .or. (tracers%data(j)%ID==102) .or. (tracers%data(j)%ID==103) .or. (tracers%data(j)%ID==304)) then
        call oce_files%def_node_var_optional(trim(trname), trim(longname), trim(units), tracers%data(j)%values(:,:), mesh, partit)
#if defined(__recom)
     else if (is_recom_tracer .and. .not. REcoM_restart) then
        ! REcoM tracer in a non-REcoM run: register as optional, i.e. the field is
        ! still written and still read, but a restart file that does not contain it
        ! is tolerated instead of aborting. See issue on making this a real mute.
        if (partit%mype == RAW_RESTART_METADATA_RANK) then
           write(*,'(A,A,A)') ' --> ini_ocean_io: REcoM tracer "', &
                trim(trname), '" not required on restart read (REcoM_restart=false)'
        end if
        call oce_files%def_node_var_optional(trim(trname), trim(longname), trim(units), tracers%data(j)%values(:,:), mesh, partit)
#endif
     else
        call oce_files%def_node_var(trim(trname), trim(longname), trim(units), tracers%data(j)%values(:,:), mesh, partit)
     endif
     ! NOTE: valuesAB is not part of the restart. init_tracers_AB recomputes it
     ! from values and valuesold at the start of every tracer solve, before any
     ! consumer reads it, so a restarted run reconstructs it from _M1 (and _M2).
     longname=trim(longname)//', Adams-Bashforth'
     call oce_files%def_node_var_optional(trim(trname)//'_M1', trim(longname), trim(units), tracers%data(j)%valuesold(1,:,:), mesh, partit)
     if (tracers%data(j)%AB_order==3) &
     call oce_files%def_node_var_optional(trim(trname)//'_M2', trim(longname), trim(units), tracers%data(j)%valuesold(2,:,:), mesh, partit)
     ! single precision: the content below the WP resolution of the tracer, which the
     ! next tracer update adds (carry, see diff_tracers_ale). Optional: without it the
     ! carry starts from zero.
     if (use_tracer_carry) &
     call oce_files%def_node_var_optional(trim(trname)//'_carry', 'rounding carry of '//trim(trname)//' times layer thickness', &
                                          trim(units)//' m', tracers%work%carry(:,:,j), mesh, partit)
  end do
  call oce_files%def_node_var('w', 'vertical velocity', 'm/s', dynamics%w, mesh, partit)
  call oce_files%def_node_var('w_expl', 'vertical velocity', 'm/s', dynamics%w_e, mesh, partit)
  call oce_files%def_node_var('w_impl', 'vertical velocity', 'm/s', dynamics%w_i, mesh, partit)
#if defined(__oasis)
  ! Ocean-to-atmosphere send: the sum of each field over the ocean steps since the
  ! last put, and the number of those steps (cpl_oasis3mct_send). Without them the
  ! first put after a restart is the instantaneous state instead of the mean over
  ! the coupling interval (#1274). Optional: an older restart leaves both at zero.
  ! Not allocated on the ranks that do not couple (REcoM tracer groups other than 0).
  if (allocated(cplsnd)) then
     do j=1, nsend
        call oce_files%def_node_var_optional('cpl_sum_'//trim(cpl_send(j)), &
             'ocean-to-atmosphere send '//trim(cpl_send(j))//', sum since the last put', 'none', &
             cplsnd(:,j), mesh, partit)
     end do
     call oce_files%def_node_var_optional('cpl_sum_count', 'ocean steps summed in cpl_sum_*', 'none', &
          o2a_count_nod, mesh, partit)
  end if
#endif
end subroutine ini_ocean_io
!
!--------------------------------------------------------------------------------------------
! ini_ice_io initializes ice_file datatype which contains information of all variables need to be written into
! the ice restart file. This is the only place need to be modified if a new variable is added!
subroutine ini_ice_io(ice, partit, mesh)
  type(t_mesh), intent(in) , target :: mesh
  type(t_partit), intent(inout), target :: partit
  type(t_ice), target :: ice
  logical, save :: has_been_called = .false.


  if(has_been_called) return
  has_been_called = .true.

  !===========================================================================
  !===================== Definition part =====================================
  !===========================================================================
  !___Define the netCDF variables for 2D fields_______________________________
  call ice_files%def_node_var('area', 'ice concentration [0 to 1]', '%',   ice%data(1)%values(:), mesh, partit)
  call ice_files%def_node_var('hice', 'effective ice thickness',    'm',   ice%data(2)%values(:), mesh, partit)
  call ice_files%def_node_var('hsnow', 'effective snow thickness',  'm',   ice%data(3)%values(:), mesh, partit)
  call ice_files%def_node_var('uice', 'zonal velocity',             'm/s', ice%uice, mesh, partit)
  call ice_files%def_node_var('vice', 'meridional velocity',        'm',   ice%vice, mesh, partit)
  ! EVP/mEVP carry the internal stress across time steps (ice_maEVP.F90:
  ! sigma12 = det1*sigma12 + det2*r3), so the stress tensor is prognostic, not diagnostic.
  ! Without it a restart re-spins the stresses from zero. Written by the binary path already.
  call ice_files%def_elem_var_optional('sigma11', 'EVP internal stress sigma11', 'N/m', ice%work%sigma11, mesh, partit)
  call ice_files%def_elem_var_optional('sigma12', 'EVP internal stress sigma12', 'N/m', ice%work%sigma12, mesh, partit)
  call ice_files%def_elem_var_optional('sigma22', 'EVP internal stress sigma22', 'N/m', ice%work%sigma22, mesh, partit)
  ! ice_thermo_oce.F90 seeds its Newton-Raphson solve for the ice surface temperature from
  ! t_skin (:280, stored back at :321) and runs a fixed imax=5 iterations with no convergence
  ! test (:713, :741), so the result depends on the seed -> prognostic. Binary path saves it.
  call ice_files%def_node_var_optional('t_skin', 'ice skin temperature (Newton-Raphson seed)', 'C', ice%thermo%t_skin, mesh, partit)
#if defined (__oifs) || defined (__ifsinterface)
  call ice_files%def_node_var_optional('ice_albedo', 'ice albedo',    '-',   ice%atmcoupl%ice_alb, mesh, partit)
  call ice_files%def_node_var_optional('ice_temp', 'ice surface temperature',  'K',   ice%data(4)%values, mesh, partit)
#endif /* (__oifs) */
  ! Melt ponds carry over from step to step (ice_thermo_cpl) and set the ice albedo.
  ! Without them the ponds restart from zero (#1274). The binary restart holds them.
  if (ice%thermo%use_meltponds) then
     call ice_files%def_node_var_optional('apnd', 'melt pond area fraction',     'frac', ice%thermo%apnd, mesh, partit)
     call ice_files%def_node_var_optional('hpnd', 'melt pond depth',             'm',    ice%thermo%hpnd, mesh, partit)
     call ice_files%def_node_var_optional('ipnd', 'melt pond ice lid thickness', 'm',    ice%thermo%ipnd, mesh, partit)
  end if
#if defined (__oasis)
  !---wiso-code
  if (lwiso) then
    call ice_files%def_node_var_optional('h2o18_ice', 'h2o18 concentration in sea ice', 'kmol/m**3', tr_arr_ice(:,1), mesh, partit)
    call ice_files%def_node_var_optional('hDo16_ice', 'hDo16 concentration in sea ice', 'kmol/m**3', tr_arr_ice(:,2), mesh, partit)
    call ice_files%def_node_var_optional('h2o16_ice', 'h2o16 concentration in sea ice', 'kmol/m**3', tr_arr_ice(:,3), mesh, partit)
  end if
  !---wiso-code-end
#endif

end subroutine ini_ice_io
!
!--------------------------------------------------------------------------------------------
!

! ini_bio_io initializes bid datatype which contains information of all variables need to be written into
! the bio restart file. This is the only place need to be modified if a new variable is added!
#if defined(__recom)
subroutine ini_bio_io(tracers, partit, mesh)
    integer                   :: j
    character(500)            :: longname
    character(500)            :: trname, units

    type(t_mesh), intent(in) , target :: mesh
    type(t_partit), intent(inout), target :: partit
    type(t_tracer), target :: tracers
    logical, save :: has_been_called = .false.


    if(has_been_called) return
    has_been_called = .true.

    !===========================================================================
    !===================== Definition part =====================================
    !===========================================================================
    !___Define the netCDF variables for 2D fields_______________________________
    call bio_files%def_node_var('BenN',    'Benthos Nitrogen', 'mmol/m3',   Benthos(:,1), mesh, partit)
    call bio_files%def_node_var('BenC',    'Benthos Carbon',   'mmol/m3',   Benthos(:,2), mesh, partit)
    call bio_files%def_node_var('BenSi',   'Benthos Silicate', 'mmol/m3',   Benthos(:,3), mesh, partit)
    call bio_files%def_node_var('BenCalc', 'Benthos Calcite',  'mmol/m3',   Benthos(:,4), mesh, partit)
    call bio_files%def_node_var('HPlus',   'Conc. of H-plus ions in the surface water', 'mol/kg',   GloHplus, mesh, partit)
    ! The 3D carbonate chemistry is updated only every 7 or 30 days (REcoM's
    ! calculate_carbonate_chemistry) and used in between. Optional: without it REcoM
    ! recomputes it on the first step, as before.
    call bio_files%def_node_var_optional('CO2_3D',    'aqueous CO2',                'mol/m3',     CO23D,    mesh, partit)
    call bio_files%def_node_var_optional('pH_3D',     'pH, total scale',            '-',          pH3D,     mesh, partit)
    call bio_files%def_node_var_optional('pCO2_3D',   'CO2 partial pressure',       'uatm',       pCO23D,   mesh, partit)
    call bio_files%def_node_var_optional('HCO3_3D',   'bicarbonate',                'mol/m3',     HCO33D,   mesh, partit)
    call bio_files%def_node_var_optional('CO3_3D',    'carbonate ion',              'mol/m3',     CO33D,    mesh, partit)
    call bio_files%def_node_var_optional('OmegaC_3D', 'calcite saturation state',   '-',          OmegaC3D, mesh, partit)
    call bio_files%def_node_var_optional('OmegaA_3D', 'aragonite saturation state', '-',          OmegaA3D, mesh, partit)
    call bio_files%def_node_var_optional('kspc_3D',   'calcite solubility product', 'mol2/kg2',   kspc3D,   mesh, partit)
    call bio_files%def_node_var_optional('rhoSW_3D',  'in-situ seawater density',   'kg/m3',      rhoSW3D,  mesh, partit)
  if (ciso) then
    call bio_files%def_node_var('BenC_13', 'Benthos Carbon-13', 'mmol/m3',   Benthos(:,5), mesh, partit)
    call bio_files%def_node_var('BenCalc_13', 'Benthos Calcite-13', 'mmol/m3',   Benthos(:,6), mesh, partit) 
    if (ciso_14 .and. ciso_organic_14) then
      call bio_files%def_node_var('BenC_14', 'Benthos Carbon-14',  'mmol/m3',   Benthos(:,7), mesh, partit)
      call bio_files%def_node_var('BenCalc_14', 'Benthos Calcite-14', 'mmol/m3',   Benthos(:,8), mesh, partit) 
    end if ! ciso_14
  end if   ! ciso
  if (use_atbox) then
    call bio_files%def_node_var('xCO2', 'Atm. CO2 mixing ratio', 'mol / mol', x_co2atm(:), mesh, partit)
    if (ciso) then
      call bio_files%def_node_var('xCO2_13', 'Atm. 13CO2 mixing ratio', 'mol / mol', x_co2atm_13(:), mesh, partit)
      if (ciso_14) then
        call bio_files%def_node_var('xCO2_14', 'Atm. 14CO2 mixing ratio', 'mol / mol', x_co2atm_14(:), mesh, partit)
        call bio_files%def_node_var('cosmic_14', 'Cosmic 14C production', 'mol / s', cosmic_14(:), mesh, partit)
      end if
    end if
  end if  ! use_atbox

end subroutine ini_bio_io
#endif

!--------------------------------------------------------------------------------------------
! Separate subroutine for reading restart files (initial conditions)
subroutine read_initial_conditions(which_readr, ice, dynamics, tracers, partit, mesh)
  use fortran_utils
  implicit none
  
  ! Parameters
  type(t_mesh)  , intent(inout), target :: mesh
  type(t_partit), intent(inout), target :: partit
  type(t_tracer), intent(inout), target :: tracers
  type(t_dyn)   , intent(inout), target :: dynamics
  type(t_ice)   , intent(inout), target :: ice
  integer, intent(out) :: which_readr
  
  ! Local variables
  logical :: rawfiles_exist, binfiles_exist
  integer :: mpierr
  character(:), allocatable :: read_raw_dirpath, read_raw_infopath
  character(:), allocatable :: read_bin_dirpath, read_bin_infopath
  character(:), allocatable :: read_oce_path, read_ice_path, read_bio_path
  character(:), allocatable :: legacy_oce_path, legacy_ice_path, legacy_bio_path
  
  ! Build paths for reading using RestartInPath
  read_raw_dirpath = build_raw_restart_dirpath(RestartInPath)//"/np"//int_to_txt(partit%npes)
  read_raw_infopath = build_raw_restart_infopath(RestartInPath)//"/np"//int_to_txt(partit%npes)//".info"
  read_bin_dirpath = build_bin_restart_dirpath(RestartInPath)//"/np"//int_to_txt(partit%npes)
  read_bin_infopath = build_bin_restart_infopath(RestartInPath)//"/np"//int_to_txt(partit%npes)//".info"
  ! Restart to read: the file stamped with the instant the clock file points at.
  ! yearold, not yearnew, addresses the legacy fallback, because a pre-2.8 restart
  ! file is named after the year the record was written in, which for a restart at
  ! a year boundary is the year that just ended.
  read_oce_path = nc_restart_path('oce', RestartInPath)
  read_ice_path = nc_restart_path('ice', RestartInPath)
  read_bio_path = nc_restart_path('bio', RestartInPath)
  legacy_oce_path = nc_restart_path_legacy('oce', yearold, RestartInPath)
  legacy_ice_path = nc_restart_path_legacy('ice', yearold, RestartInPath)
  legacy_bio_path = nc_restart_path_legacy('bio', yearold, RestartInPath)

  ! Initialize file groups for reading
  call ini_ocean_io(dynamics, tracers, partit, mesh)
  if (use_ice) then
#if defined(__icepack)    
      call ini_icepack_io(yearold, partit, mesh)
#else
      call ini_ice_io  (ice, partit, mesh)
#endif        
  end if     
#if defined(__recom)
  if (REcoM_restart) call ini_bio_io(tracers, partit, mesh)
#endif
  
  ! Check for raw restart files
  if(partit%mype == RAW_RESTART_METADATA_RANK) then
    inquire(file=read_raw_infopath, exist=rawfiles_exist)
  end if
  call MPI_Bcast(rawfiles_exist, 1, MPI_LOGICAL, RAW_RESTART_METADATA_RANK, partit%MPI_COMM_FESOM, mpierr)
  
  ! Check for binary restart files
  if(partit%mype == RAW_RESTART_METADATA_RANK) then
    inquire(file=read_bin_infopath, exist=binfiles_exist)
  end if
  call MPI_Bcast(binfiles_exist, 1, MPI_LOGICAL, RAW_RESTART_METADATA_RANK, partit%MPI_COMM_FESOM, mpierr)

  ! Read restart files in order of preference
  if(rawfiles_exist .and. raw_restart_length_unit /= "off") then
    ! Read raw/core dump restart
    which_readr = 1
    ! Note: This will need to be updated once we have read functions that accept paths
    call read_all_raw_restarts(read_raw_dirpath, read_raw_infopath, partit%MPI_COMM_FESOM, partit%mype)
    
  elseif(binfiles_exist .and. bin_restart_length_unit /= "off") then
    ! Read binary restart
    which_readr = 2
    if (use_ice) then 
        call read_all_bin_restarts(read_bin_dirpath, &
                                   partit   = partit,   &
                                   mesh     = mesh,     &
                                   ice      = ice,      &
                                   dynamics = dynamics, &
                                   tracers  = tracers   )
    else
        call read_all_bin_restarts(read_bin_dirpath, &
                                   partit   = partit,   &
                                   mesh     = mesh,     &                    
                                   dynamics = dynamics, &
                                   tracers  = tracers   )
    end if     
    
  else
    ! Read NetCDF restart
    which_readr = 0
    
    ! Read OCEAN restart
    if (partit%mype==RAW_RESTART_METADATA_RANK) print *, achar(27)//'[1;33m'//' --> read restarts from netcdf file: ocean'//achar(27)//'[0m'
    call read_netcdf_restarts(read_oce_path, legacy_oce_path, oce_files, partit%MPI_COMM_FESOM, partit%mype)
    
    ! Read ICE/ICEPACK restart
    if (use_ice) then
#if defined(__icepack)   
        if (partit%mype==RAW_RESTART_METADATA_RANK) print *, achar(27)//'[1;33m'//' --> read restarts from netcdf file: icepack'//achar(27)//'[0m'
        call read_netcdf_restarts(nc_restart_path('icepack', RestartInPath), &
                                  nc_restart_path_legacy('icepack', yearold, RestartInPath), &
                                  icepack_files, partit%MPI_COMM_FESOM, partit%mype)
#else            
        if (partit%mype==RAW_RESTART_METADATA_RANK) print *, achar(27)//'[1;33m'//' --> read restarts from netcdf file: ice'//achar(27)//'[0m'
        call read_netcdf_restarts(read_ice_path, legacy_ice_path, ice_files, partit%MPI_COMM_FESOM, partit%mype)
#endif
    end if 

#if defined(__recom)
    ! Read RECOM restarts
    if (REcoM_restart) then
        if (partit%mype==RAW_RESTART_METADATA_RANK) print *, achar(27)//'[1;33m'//' --> read restarts from netcdf file: bio'//achar(27)//'[0m'
        call read_netcdf_restarts(read_bio_path, legacy_bio_path, bio_files, partit%MPI_COMM_FESOM, partit%mype)
    end if
#endif

#if defined (__cvmix)
    if (mod(mix_scheme_nmb,10)==7) call apply_idemix2_restart()
#endif
#if defined(__oasis)
    if (allocated(cplsnd)) call cpl_o2a_restart_read()
#endif

  end if

end subroutine read_initial_conditions

!--------------------------------------------------------------------------------------------
! Separate subroutine for writing restart files
subroutine write_initial_conditions(istep, nstart, ntotal, which_readr, ice, dynamics, tracers, partit, mesh)
  use fortran_utils
  implicit none
  
  ! Parameters
  integer :: istep, nstart, ntotal
  type(t_mesh)  , intent(inout), target :: mesh
  type(t_partit), intent(inout), target :: partit
  type(t_tracer), intent(inout), target :: tracers
  type(t_dyn)   , intent(inout), target :: dynamics
  type(t_ice)   , intent(inout), target :: ice
  integer, intent(in) :: which_readr

  ! Local variables
  logical :: is_portable_restart_write, is_raw_restart_write, is_bin_restart_write
#ifdef ENABLE_OPENACC
  integer :: tr_num_acc
#endif
  logical, save :: initialized_raw = .false.
  logical, save :: initialized_bin = .false.
  logical, save :: initialized_io = .false.

  character(:), allocatable :: write_raw_dirpath, write_raw_infopath
  character(:), allocatable :: write_bin_dirpath, write_bin_infopath
  character(:), allocatable :: write_oce_path, write_ice_path
  character(:), allocatable :: write_icepack_path, write_bio_path
  
#if defined(__recom) && defined(__usetp)
  integer :: tr_arr_slice_count_fix_1
  integer :: group_i
  integer :: tr_num_start
  integer :: tr_num_end
  integer :: tr_num_in_group
  logical :: has_one_added_tracer
  integer :: num_tracers
  integer :: tr_num
#endif

  integer :: mpierr

#if defined(__recom) && defined(__usetp)
  num_tracers = tracers%num_tracers
#endif

  ! Build paths for reading using RestartInPath
  write_raw_dirpath = build_raw_restart_dirpath(RestartOutPath)//"/np"//int_to_txt(partit%npes)
  write_raw_infopath = build_raw_restart_infopath(RestartOutPath)//"/np"//int_to_txt(partit%npes)//".info"
  write_bin_dirpath = build_bin_restart_dirpath(RestartOutPath)//"/np"//int_to_txt(partit%npes)
  write_bin_infopath = build_bin_restart_infopath(RestartOutPath)//"/np"//int_to_txt(partit%npes)//".info"
  
  !_____________________________________________________________________________
  ! Initialize output directories on first call
  if(.not. initialized_raw) then
    initialized_raw = .true.
    if(raw_restart_length_unit /= "off") then

#if defined(__recom) && defined(__usetp)
      if(partit%my_fesom_group == 0) then ! master rank creates the folder 
#endif
          if(partit%mype == RAW_RESTART_METADATA_RANK) then
              call mkdir(build_raw_restart_dirpath(RestartOutPath))
              call mkdir(write_raw_dirpath)
          end if
#if defined(__recom) && defined(__usetp)
      end if
#endif
      call MPI_Barrier(partit%MPI_COMM_FESOM, mpierr) 
    end if
  end if

  if(.not. initialized_bin) then
    initialized_bin = .true.
    if(bin_restart_length_unit /= "off") then

#if defined(__recom) && defined(__usetp)
      if(partit%my_fesom_group == 0) then 
#endif
          if(partit%mype == RAW_RESTART_METADATA_RANK) then
              call mkdir(build_bin_restart_dirpath(RestartOutPath))
              call mkdir(write_bin_dirpath)
          end if
#if defined(__recom) && defined(__usetp)
      end if 
#endif
      call MPI_Barrier(partit%MPI_COMM_FESOM, mpierr)
    end if
  end if
  
  ! Initialize file groups for writing on first call
  if(.not. initialized_io) then
    initialized_io = .true.
    call ini_ocean_io(dynamics, tracers, partit, mesh)
    if (use_ice) then
#if defined(__icepack)
        call ini_icepack_io(yearnew, partit, mesh)
#else        
        call ini_ice_io(ice, partit, mesh)        
#endif        
    end if     
#if defined(__recom)
    if (use_REcoM .or. REcoM_restart) call ini_bio_io(tracers, partit, mesh)  ! fix OG 23.04.2026
#endif
  end if 

  ! Skip writing on step 0
  if (istep==0) return
  
  ! Calculate current time from clock (seconds from beginning of year)
  ctime = timeold + (dayold - 1.0_WP) * 86400.0_WP
  
  ! Check whether portable (NetCDF) restart will be written
  if(restart_length_unit /= "off") then
    is_portable_restart_write = is_due(trim(restart_length_unit), restart_length, istep) .OR. (istep==ntotal)
  else
    is_portable_restart_write = .false.
  end if

  ! Should write core dump restart?
  ! Gate the segment-end fallback on the raw restart being configured at all;
  ! otherwise we trigger a write into a directory that was never mkdir'd
  ! (the init block is skipped when raw_restart_length_unit == "off").
  if(is_portable_restart_write .and. (raw_restart_length_unit /= "off")) then
    is_raw_restart_write = .true. ! always write a raw restart together with the portable restart
  else if(raw_restart_length_unit /= "off") then
    is_raw_restart_write = is_due(trim(raw_restart_length_unit), raw_restart_length, istep) .OR. (istep==ntotal)
  else
    is_raw_restart_write = .false.
  end if

  ! Should write derived type binary restart?
  if(is_portable_restart_write .and. (bin_restart_length_unit /= "off")) then
    is_bin_restart_write = .true. ! always write a binary restart together with the portable restart
  else if(bin_restart_length_unit /= "off") then
    is_bin_restart_write = is_due(trim(bin_restart_length_unit), bin_restart_length, istep) .OR. (istep==ntotal)
  else
    is_bin_restart_write = .false.
  end if

#ifdef ENABLE_OPENACC
  ! The Adams-Bashforth fields are kept on the device (init_tracers_AB); bring them
  ! to the host before any restart that writes them.
  if (is_portable_restart_write .or. is_raw_restart_write .or. is_bin_restart_write) then
    do tr_num_acc=1, tracers%num_tracers
      !$ACC UPDATE HOST(tracers%data(tr_num_acc)%valuesold, tracers%data(tr_num_acc)%valuesAB)
    end do
    !$ACC UPDATE HOST(dynamics%uv_rhsAB) ! momentum AB history (compute_vel_rhs on the device)
    if (uvnode_on_device) then
        !$ACC UPDATE HOST(dynamics%uvnode)
    end if
  end if
#endif
  ! Write restart files
  if(is_portable_restart_write) then

    ! Built here rather than once at the top of the routine: the stamp moves with
    ! the clock, so every restart event in a run gets its own set of files, and
    ! this is the only branch that needs them.
    write_oce_path     = nc_restart_path('oce',     RestartOutPath)
    write_ice_path     = nc_restart_path('ice',     RestartOutPath)
    write_icepack_path = nc_restart_path('icepack', RestartOutPath)
    write_bio_path     = nc_restart_path('bio',     RestartOutPath)

  ! --> synchronizes tracer data within fesom groups

! kh 09.01.26 merging of valuesold between all fesom groups is only necessary here, immediately before writing the corresponding restart files
! this will give better performance than merging valuesold in each simulation step in the main loop over all tracers in solve_tracers_ale in oce_ale_tracers.F90

#if defined(__recom) && defined(__usetp)
    if(num_fesom_groups > 1) then
        tr_arr_slice_count_fix_1 = 1 * (mesh%nl - 1) * (partit%myDim_nod2D + partit%eDim_nod2D)

        do group_i = 0, num_fesom_groups - 1
            call calc_slice(num_tracers, num_fesom_groups, group_i, tr_num_start, tr_num_end, tr_num_in_group, has_one_added_tracer)

! kh 09.01.26 tracers%data(:)%valuesold(:,:,:) is not contigous in memory, so an explicit inner loop over the tracers of each group is required
            do tr_num = tr_num_start, tr_num_end

! kh 09.01.26 also handle additional dimension of valuesold for AB_order
                call MPI_Bcast(tracers%data(tr_num)%valuesold(:,:,:), tr_arr_slice_count_fix_1 * (tracers%data(tr_num)%AB_order - 1), MPI_WP, group_i, partit%MPI_COMM_FESOM_SAME_RANK_IN_GROUPS, partit%mpierr)
            end do
        end do
    end if
#endif

    ! write OCEAN restart
#if defined(__recom) && defined(__usetp)
    if(partit%my_fesom_group == 0) then
#endif
#if defined (__cvmix)
        if (mod(mix_scheme_nmb,10)==7) call prepare_idemix2_restart()
#endif
        if (partit%mype==RAW_RESTART_METADATA_RANK) print *, achar(27)//'[1;33m'//' --> write restarts to netcdf file: ocean'//achar(27)//'[0m'
        call write_netcdf_restarts(write_oce_path, oce_files, istep)
#if defined(__recom) && defined(__usetp)
    endif !(partit%my_fesom_group == 0) then
#endif

    ! write ICE/ICEPACK restart
    if(use_ice) then
#if defined(__recom) && defined(__usetp)
        if(partit%my_fesom_group == 0) then
#endif
#if defined(__icepack)        
            if (partit%mype==RAW_RESTART_METADATA_RANK) print *, achar(27)//'[1;33m'//' --> write restarts to netcdf file: icepack'//achar(27)//'[0m'
            call write_netcdf_restarts(write_icepack_path, icepack_files, istep)
#else
            if (partit%mype==RAW_RESTART_METADATA_RANK) print *, achar(27)//'[1;33m'//' --> write restarts to netcdf file: ice'//achar(27)//'[0m'
            call write_netcdf_restarts(write_ice_path, ice_files, istep)
#endif
#if defined(__recom) && defined(__usetp)
        endif !(partit%my_fesom_group == 0) then
#endif
    end if
    
    ! write RECOM restart
#if defined(__recom)
        if (REcoM_restart .or. use_REcoM) then
#if defined(__usetp)
            if(partit%my_fesom_group == 0) then
#endif
                if (partit%mype==RAW_RESTART_METADATA_RANK) print *, achar(27)//'[1;33m'//' --> write restarts to netcdf file: bio'//achar(27)//'[0m'
                call write_netcdf_restarts(write_bio_path, bio_files, istep)
#if defined(__usetp)
            endif 
#endif 
        end if
#endif

  end if !is_portable_restart_write

  ! Write core dump
  if(is_raw_restart_write) then
#if defined(__recom) && defined(__usetp)
        if(partit%my_fesom_group == 0) then
#endif
    call write_all_raw_restarts(write_raw_dirpath, write_raw_infopath, istep, partit%MPI_COMM_FESOM, partit%mype)
#if defined(__recom) && defined(__usetp)
        endif !(partit%my_fesom_group == 0) then
#endif
  end if

  ! Write derived type binary
  if(is_bin_restart_write) then
#if defined(__recom) && defined(__usetp)
        if(partit%my_fesom_group == 0) then
#endif
    call write_all_bin_restarts((/globalstep+istep, int(ctime), yearnew/), &
                                write_bin_dirpath,                   &
                                write_bin_infopath,                  &
                                partit,                              &
                                mesh,                                &                                
                                ice,                                 &
                                dynamics,                            &
                                tracers                              )

#if defined(__recom) && defined(__usetp)
        endif !(partit%my_fesom_group == 0) then
#endif
  end if

  ! Update clock file to latest restart point
  if (partit%mype==0) then
    if(is_portable_restart_write .or. is_raw_restart_write .or. is_bin_restart_write) then
#if defined(__recom) && defined(__usetp)
        if(partit%my_fesom_group == 0) then
#endif
            write(*,*) ' --> actualize clock file to latest restart point'
            call clock_finish
#if defined(__recom) && defined(__usetp)
        end if
#endif
    end if
  end if

end subroutine write_initial_conditions
!
!
!_______________________________________________________________________________
! One restart instant per file: `path` is stamped with the date of the instant
! being written, so a set of files is created fresh on every restart event and
! holds exactly one record. There is no create-versus-append decision left --
! the only way to arrive at a file that already exists is to rerun the same
! instant, which must overwrite. That is also why open_write_create clobbers:
! a run resubmitted over the wreckage of a crashed one has to be able to write.
subroutine write_netcdf_restarts(path, filegroup, istep)
  use fortran_utils
  character(len=*), intent(in) :: path
  type(restart_file_group), intent(inout) :: filegroup
  integer,  intent(in)          :: istep
  ! EO parameters
  integer cstep
  integer i
  character(:), allocatable :: dirpath
  character(:), allocatable :: filepath
  integer mpierr_par

  cstep = globalstep+istep
  
  ! Calculate current time from clock (seconds from beginning of year)
  ctime = timeold + (dayold - 1.0_WP) * 86400.0_WP
  
  do i=1, filegroup%nfiles
    call filegroup%files(i)%join() ! join the previous write (if required)

    if(parallel_write_enabled()) then
      ! Collective path. Everything below that the serial path does under
      ! is_iorank() has to be done by every WRITER instead, because they all
      ! take part in the create and in every put_var. Non-writers skip it and
      ! only join the redistribution inside the write call.
      !
      ! mkdir is idempotent and only rank 0 calls it, with a barrier afterwards
      ! so no writer races ahead to create inside a directory that does not
      ! exist yet.
      if(filegroup%files(i)%is_writer()) then
        if(filegroup%files(i)%is_attached()) call filegroup%files(i)%close_file()
      end if

      dirpath = path(1:len(path)-3)
      filepath = dirpath//"/"//filegroup%files(i)%varname//".nc"

      if(filegroup%files(i)%is_lead_writer()) call mkdir(dirpath)
      if(filegroup%files(i)%is_writer()) &
         call MPI_Barrier(filegroup%files(i)%writer_comm(), mpierr_par)

      if(filegroup%files(i)%is_writer()) then
        filegroup%files(i)%path = filepath
        call filegroup%files(i)%open_write_create_par(filegroup%files(i)%path, &
                                                      filegroup%files(i)%writer_comm())

        ! iter and time are per-record scalars, but they are in COLLECTIVE access
        ! mode like every other variable, and writing them extends the unlimited
        ! time dimension -- which is a collective operation. So EVERY writer must
        ! issue them, all writing the same value to the same record. Restricting
        ! this to the lead writer deadlocked the other writers, which is what hung
        ! core2 at 8 writers while pi (one writer) passed. Same rule as the output
        ! path in io_meandata.F90.
        call filegroup%files(i)%write_var(filegroup%files(i)%iter_varindex, &
                                          [filegroup%files(i)%rec_count()+1], [1], [cstep])
        call filegroup%files(i)%write_var(filegroup%files(i)%time_varindex(), &
                                          [filegroup%files(i)%rec_count()+1], [1], [ctime])
      end if

      call filegroup%files(i)%async_gather_and_write_variables()
      cycle
    end if

    if(filegroup%files(i)%is_iorank()) then
      if(filegroup%files(i)%is_attached()) call filegroup%files(i)%close_file() ! close the file from previous write
            
      dirpath = path(1:len(path)-3) ! chop of the ".nc" suffix
      filepath = dirpath//"/"//filegroup%files(i)%varname//".nc"

      ! execute_command_line with mkdir sometimes fails, use a custom implementation around mkdir from C instead
      call mkdir(dirpath)
      filegroup%files(i)%path = filepath
      call filegroup%files(i)%open_write_create(filegroup%files(i)%path)

      write(*,*) 'writing restart to ', filegroup%files(i)%path
      call filegroup%files(i)%write_var(filegroup%files(i)%iter_varindex, [filegroup%files(i)%rec_count()+1], [1], [cstep])
      ! todo: write time via the fesom_file_type
      call filegroup%files(i)%write_var(filegroup%files(i)%time_varindex(), [filegroup%files(i)%rec_count()+1], [1], [ctime])
    end if

    call filegroup%files(i)%async_gather_and_write_variables()
  end do
  
end subroutine write_netcdf_restarts
!
!
!_______________________________________________________________________________
subroutine write_all_raw_restarts(dirpath, infopath, istep, mpicomm, mype)
  character(len=*), intent(in) :: dirpath
  character(len=*), intent(in) :: infopath
  integer,  intent(in):: istep
  integer, intent(in) :: mpicomm
  integer, intent(in) :: mype
  ! EO parameters
  integer cstep
  integer fileunit

  open(newunit = fileunit, file = dirpath//'/'//mpirank_to_txt(mpicomm)//'.dump', form = 'unformatted')
  call write_raw_restart_group(oce_files, fileunit)
  if(use_ice) call write_raw_restart_group(ice_files, fileunit)
#if defined(__recom)
  call write_raw_restart_group(bio_files, fileunit)
#endif
  close(fileunit)

  if(mype == RAW_RESTART_METADATA_RANK) then
    print *,"writing raw restart to "//dirpath
    ! store metadata about the raw restart
    cstep = globalstep+istep
    open(newunit = fileunit, file = infopath)
    write(fileunit, '(g0)') cstep
    write(fileunit, '(g0)') ctime
    write(fileunit, '(2(g0))') "! year: ",yearnew
    write(fileunit, '(3(g0))') "! oce: ", oce_files%nfiles, " variables"
    if(use_ice) write(fileunit, '(3(g0))') "! ice: ", ice_files%nfiles, " variables"
#if defined(__recom)
    write(fileunit, '(3(g0))') "! bio: ", bio_files%nfiles, " variables"
#endif
    close(fileunit)
  end if
end subroutine write_all_raw_restarts
!
!
!_______________________________________________________________________________
subroutine write_raw_restart_group(filegroup, fileunit)
  type(restart_file_group), intent(inout) :: filegroup
  integer, intent(in) :: fileunit
  ! EO parameters
  integer i
  
  do i=1, filegroup%nfiles
    call filegroup%files(i)%write_variables_raw(fileunit)
  end do
end subroutine write_raw_restart_group

subroutine read_all_raw_restarts(dirpath, infopath, mpicomm, mype)
  character(len=*), intent(in) :: dirpath
  character(len=*), intent(in) :: infopath
  integer, intent(in) :: mpicomm
  integer, intent(in) :: mype
  ! EO parameters
  integer rstep
  real(kind=WP) rtime
  integer fileunit
  integer status
  integer mpierr

  if(mype == RAW_RESTART_METADATA_RANK) then
    ! read metadata info for the raw restart
    print *,"trying to open ", infopath
    open(newunit = fileunit, status = 'old', iostat = status, file = infopath)
    if(status == 0) then
      read(fileunit,*) rstep
      read(fileunit,*) rtime
      close(fileunit)
    else
      print *,"can not open ", infopath
      stop 1
    end if
    
    
    ! compare the restart time with our actual time
    if(int(ctime) /= int(rtime)) then
        write(*,*)
        print *, achar(27)//'[5,33m'  
        write(*,*) '____________________________________________________________________'
        write(*,*) "WARNING: raw restart time ",rtime," does not match current clock time",ctime
        write(*,*) "         If you restart with a different time step this might be ok!"
        write(*,*) "         If that is not the case, check your fesom.clock file and"
        write(*,*) "         the time information of your restart file, make sure they "
        write(*,*) "         are not messed up!!!"
        write(*,*) '____________________________________________________________________'
        print *, achar(27)//'[0m'
        write(*,*)
    end if
    globalstep = rstep
    print *,"reading raw restart from " // dirpath
  end if
  ! sync globalstep with the other processes to let all processes writing portable restart files know the globalstep
  call MPI_Bcast(globalstep, 1, MPI_INTEGER, RAW_RESTART_METADATA_RANK, mpicomm, mpierr)

  open(newunit = fileunit, status = 'old', iostat = status, file = dirpath//'/'//mpirank_to_txt(mpicomm)//'.dump', form = 'unformatted')
  if(status == 0) then
    call read_raw_restart_group(oce_files, fileunit)
    if(use_ice) call read_raw_restart_group(ice_files, fileunit)
#if defined(__recom)
    if (use_REcoM .or. REcoM_restart) then  !fix OG:23.04.2026
      call read_raw_restart_group(bio_files, fileunit)
    end if
#endif
    close(fileunit)
  else
    print *,"can not open ",dirpath//'/'//mpirank_to_txt(mpicomm)//'.dump'
    stop 1
  end if
end subroutine read_all_raw_restarts
!
!
!_______________________________________________________________________________
subroutine read_raw_restart_group(filegroup, fileunit)
  type(restart_file_group), intent(inout) :: filegroup
  integer, intent(in) :: fileunit
  ! EO parameters
  integer i
  
  do i=1, filegroup%nfiles
    call filegroup%files(i)%read_variables_raw(fileunit)
  end do  
end subroutine read_raw_restart_group
!
!
!_______________________________________________________________________________
! join remaining threads and close all open files
subroutine finalize_restart()
  integer i

  ! join all previous writes
  ! close all restart files
  !
  ! nf_close is COLLECTIVE in parallel netCDF-4, so in the collective path every
  ! writer must close, not just the iorank. Closing on one rank only left the
  ! other writers blocked after the restart had been written correctly -- the run
  ! produced complete restart files and then hung in finalisation.

  do i=1, oce_files%nfiles
    call oce_files%files(i)%join()
    if(merge(oce_files%files(i)%is_writer(), oce_files%files(i)%is_iorank(), parallel_write_enabled())) then
      if(oce_files%files(i)%is_attached()) call oce_files%files(i)%close_file()
    end if
  end do

  if(use_ice) then
    do i=1, ice_files%nfiles
      call ice_files%files(i)%join()
      if(merge(ice_files%files(i)%is_writer(), ice_files%files(i)%is_iorank(), parallel_write_enabled())) then
        if(ice_files%files(i)%is_attached()) call ice_files%files(i)%close_file()
      end if
    end do
  end if
#if defined(__recom)
  if (use_REcoM .or. REcoM_restart) then  !fix OG:23.04.2026
  do i=1, bio_files%nfiles
    call bio_files%files(i)%join()
    if(merge(bio_files%files(i)%is_writer(), bio_files%files(i)%is_iorank(), parallel_write_enabled())) then
      if(bio_files%files(i)%is_attached()) call bio_files%files(i)%close_file()
    end if
  end do
  end if !fix OG:23.04.2026
#endif
end subroutine finalize_restart
!
!
!_______________________________________________________________________________
! Which of the two restart layouts is actually on disk.
!
! Preferred is the date-stamped one this version writes. A restart directory
! left behind by an older FESOM is named after the year instead and holds every
! restart record of that year in one file per variable; those are still read, so
! a chain of runs does not have to be broken to upgrade. Nothing writes that
! layout any more.
!
! One rank inspects the filesystem and tells the others, rather than every rank
! inquiring: the answer selects a collective open further down, so all ranks
! have to agree on it even if the filesystem hands out different answers to
! different clients while a directory is being created.
function resolve_read_path(path, legacy_path, filegroup, mpicomm, mype) result(read_path)
  character(len=*), intent(in) :: path, legacy_path
  type(restart_file_group), intent(in) :: filegroup
  integer, intent(in) :: mpicomm, mype
  character(:), allocatable :: read_path
  ! EO parameters

  if(restart_group_exists(path, filegroup, mpicomm, mype)) then
    read_path = path
  else if(restart_group_exists(legacy_path, filegroup, mpicomm, mype)) then
    read_path = legacy_path
    if(mype == RAW_RESTART_METADATA_RANK) then
      ! Report the directories, not the internal ".nc"-suffixed handles: what is
      ! on disk, and what the user would look for, is the directory.
      write(*,*) 'restart: no ', path(1:len(path)-3)
      write(*,*) 'restart: falling back to the pre-2.8 yearly restart ', legacy_path(1:len(legacy_path)-3)
    end if
  else
    ! Neither is there. Hand back the preferred name so the per-file handling
    ! below reports the miss against the name the run actually asked for.
    read_path = path
  end if
end function resolve_read_path
!
!_______________________________________________________________________________
! Is a restart for this file group sitting at `path`?
!
! Probed with a file that has to be there if the restart is there at all: an
! optional variable may legitimately be missing, and treating that as a missing
! restart would send the run off to the wrong source. One rank inspects and
! tells the others, for the reason given on resolve_read_path.
function restart_group_exists(path, filegroup, mpicomm, mype) result(exists)
  character(len=*), intent(in) :: path
  type(restart_file_group), intent(in) :: filegroup
  integer, intent(in) :: mpicomm, mype
  logical :: exists
  ! EO parameters
  integer :: probe, i, mpierr, found
  logical :: file_exists

  probe = 0
  do i=1, filegroup%nfiles
    if(filegroup%files(i)%must_exist_on_read) then
      probe = i
      exit
    end if
  end do

  found = 0
  if(probe > 0 .and. mype == RAW_RESTART_METADATA_RANK) then
    inquire(file=path(1:len(path)-3)//"/"//filegroup%files(probe)%varname//".nc", exist=file_exists)
    if(file_exists) found = 1
  end if
  call MPI_Bcast(found, 1, MPI_INTEGER, RAW_RESTART_METADATA_RANK, mpicomm, mpierr)
  exists = (found == 1)
end function restart_group_exists
!
!_______________________________________________________________________________
! Pin the record this file is read from: the one whose time stamp matches the
! clock, searched from the back.
!
! A restart file written by this version holds a single record and the search
! ends immediately. A pre-2.8 file holds every restart of its year, and the read
! used to take the last record unconditionally -- so setting the clock back to
! an earlier restart point silently loaded the state of the latest one instead.
! Falling back to the last record when nothing matches keeps that old behaviour
! for the case it was tolerable in, restarting with a changed time step, but
! says so.
subroutine pin_restart_record(f, varname, report)
  class(fesom_file_type), intent(inout) :: f
  character(len=*), intent(in) :: varname
  logical, intent(in) :: report
  ! EO parameters
  integer :: k
  real(kind=WP) :: rtime

  do k=f%rec_count(), 1, -1
    call f%read_var1(f%time_varindex(), [k], rtime)
    if(int(rtime) == int(ctime)) then
      call f%set_read_record(k)
      return
    end if
  end do

  call f%set_read_record(f%rec_count())
  if(report) then
    write(*,*) 'restart '//trim(varname)//' WARNING: no record matches the clock time', ctime
    write(*,*) '         using the last of ', f%rec_count(), ' records instead'
  end if
end subroutine pin_restart_record
!
!_______________________________________________________________________________
subroutine read_netcdf_restarts(path, legacy_path, filegroup, mpicomm, mype)
  character(len=*), intent(in) :: path        !< date-stamped restart, one instant per file
  character(len=*), intent(in) :: legacy_path !< pre-2.8 name, tried only if `path` is not there
  type(restart_file_group), intent(inout) :: filegroup
  integer, intent(in) :: mpicomm
  integer, intent(in) :: mype
  ! EO parameters
  real(kind=WP) rtime
  integer i
  character(:), allocatable :: dirpath
  character(:), allocatable :: read_path
  integer mpistatus(MPI_STATUS_SIZE)
  logical file_exists
  logical, allocatable :: skip_file(:)
  integer current_iorank_snd, current_iorank_rcv
  integer max_globalstep
  integer mpierr
  
  ! Calculate current time from clock (seconds from beginning of year)
  ctime = timeold + (dayold - 1.0_WP) * 86400.0_WP

  read_path = resolve_read_path(path, legacy_path, filegroup, mpicomm, mype)
  
  allocate(skip_file(filegroup%nfiles))
  skip_file = .false.
  
  do i=1, filegroup%nfiles
    current_iorank_snd = 0
    current_iorank_rcv = 0
    if( filegroup%files(i)%is_iorank() ) then
      dirpath = read_path(1:len(read_path)-3) ! chop of the ".nc" suffix
      if(filegroup%files(i)%path .ne. dirpath//"/"//filegroup%files(i)%varname//".nc") then
        filegroup%files(i)%path = dirpath//"/"//filegroup%files(i)%varname//".nc"

        ! determine if the file should be skipped
        if(.not. filegroup%files(i)%must_exist_on_read) then
          current_iorank_snd = mype
          inquire(file=filegroup%files(i)%path, exist=file_exists)
          if(.not. file_exists) skip_file(i) = .true.
        end if

        if(.not. skip_file(i)) then
          write(*,*) 'reading restart for ', filegroup%files(i)%varname, ' at ', filegroup%files(i)%path
        else
          write(*,*) 'skipping reading restart for ', filegroup%files(i)%varname, ' at ', filegroup%files(i)%path
        end if
        
        ! On the collective path the open is done below by every reader, not
        ! here by one CPU: each get_var is collective over the reader
        ! communicator, and a file opened serially on one rank cannot take part.
        if(.not. skip_file(i) .and. .not. parallel_write_enabled()) &
             call filegroup%files(i)%open_read(filegroup%files(i)%path) ! do we need to bother with read-only access?
        ! todo: print a reasonable error message if the file does not exist
      end if
    end if

    ! iorank already knows if we skip the file, tell the others
    if(.not. filegroup%files(i)%must_exist_on_read) then
      call MPI_Allreduce(current_iorank_snd, current_iorank_rcv, 1, MPI_INTEGER, MPI_SUM, mpicomm, mpierr)
      call MPI_Bcast(skip_file(i), 1, MPI_LOGICAL, current_iorank_rcv, mpicomm, mpierr)
    end if

    ! Collective read: every reader opens the file for itself. The path is
    ! derived from `read_path` and the file's own varname, both of which every
    ! rank holds, so the readers agree without a broadcast.
    if(parallel_write_enabled() .and. .not. skip_file(i)) then
      dirpath = read_path(1:len(read_path)-3)             ! chop the ".nc" suffix
      filegroup%files(i)%path = dirpath//"/"//filegroup%files(i)%varname//".nc"
      if(filegroup%files(i)%is_reader()) then
        if(filegroup%files(i)%is_attached()) call filegroup%files(i)%close_file()
        call filegroup%files(i)%open_read_par(filegroup%files(i)%path, filegroup%files(i)%reader_comm())
      end if
    end if

    ! ========================================================================!
    !                           _____________________                         !
    !                          /                     \                        !
    !                         /                       \                       !
    !                        |      .-----------.      |                      !
    !                        |     /             \     |                      !
    !                        |    |               |    |                      !
    !                        |    |    R.I.P.     |    |                      !
    !                        |    |               |    |                      !
    !                        |    | MULTITHREADED |    |                      !
    !                        |    |    RESTART    |    |                      !
    !                        |    |    READING    |    |                      !
    !                        |    |               |    |                      !
    !                        |    |  2021 - 2025  |    |                      !
    !                        |    |               |    |                      !
    !                        |    | "You had to   |    |                      !
    !                        |    |  be worked    |    |                      !
    !                        |    |  around on    |    |                      !
    !                        |    |  every        |    |                      !
    !                        |    |  machine"     |    |                      !
    !                        |    |               |    |                      !
    !                        |     \             /     |                      !
    !                        |      '-----------'      |                      !
    !                        |                         |                      !
    !                        |_________________________|                      !
    !                                                                         !
    !  Cause of death: MPI threading issues, deadlocks, and performance       !
    !                  degradation on Levante, Albedo, Aleph, Juwels          !
    !                                                                         !
    !  Survived by: Sequential file reading (simple, reliable, boring)        !
    !                                                                         !
    !  For more info and a possible resurrection see:                         !
    !  https://github.com/FESOM/fesom2/pull/801                               !
    ! ========================================================================!

    ! Choose the record BEFORE reading, on exactly the ranks that hold the file
    ! open. They all inspect the same file and reach the same answer, so this
    ! needs no broadcast -- the same argument the reader set uses for the record
    ! count.
    if(.not. skip_file(i)) then
      if(merge(filegroup%files(i)%is_reader(), filegroup%files(i)%is_iorank(), &
               parallel_write_enabled())) then
        ! Report from the first file only: the record layout is the same for
        ! every variable of a group, and a group has hundreds of them.
        call pin_restart_record(filegroup%files(i), filegroup%files(i)%varname, i == 1)
      end if
    end if

    if(.not. skip_file(i)) then
      call filegroup%files(i)%read_and_scatter_variables()
    end if

    if(skip_file(i)) cycle

    ! ⛔ On the collective path this block MUST NOT be selected by is_iorank().
    ! That rank comes from the next_io_rank pool, which hands out one rank per
    ! host in round robin -- on a single node it gives 1, 2, 3, ... -- while the
    ! readers are chosen by redist_writer_rank, a fixed stride: 0, 4, 8, ... on
    ! 128 ranks with 30 readers. The two sets barely overlap, so the iorank has
    ! no file open and every call below fails with "NetCDF: Not a valid ID"
    ! (job 26825609, rank 9). The lead reader is rank 0 by construction, and the
    ! reader set is its own set now that n_readers_restart is separate from
    ! n_writers_restart -- so this must be is_lead_reader, not is_lead_writer.
    if(merge(filegroup%files(i)%is_lead_reader(), filegroup%files(i)%is_iorank(), &
             parallel_write_enabled())) then
      write(*,*) 'restart from record ', filegroup%files(i)%read_record(), ' of ', &
                 filegroup%files(i)%rec_count(), filegroup%files(i)%path

      ! read the selected record's iter variable
      call filegroup%files(i)%read_var1(filegroup%files(i)%iter_varindex, [filegroup%files(i)%read_record()], globalstep)

      ! read the selected record's time variable
      call filegroup%files(i)%read_var1(filegroup%files(i)%time_varindex(), [filegroup%files(i)%read_record()], rtime)
      ! On the collective path the close is done below by the whole reader set.
      if(.not. parallel_write_enabled()) call filegroup%files(i)%close_file()

     if (int(ctime)/=int(rtime)) then
        print *, achar(27)//'[33m'    //'____________________________________________________________'//achar(27)//'[0m'
        print *, achar(27)//'[5;33m'  //' --> WARNING: RESTART TIMESTAMP MISMATCH !!!               '//achar(27)//'[0m'
        write(*,*) 'WARNING: timestamps in restart and in clock files do not match for ', filegroup%files(i)%varname
        write(*,*) '         at path: ', trim(filegroup%files(i)%path)
        write(*,*) '         clock time  =', ctime
        write(*,*) '         restart time=', rtime
        write(*,*) 'WARNING: This mismatch will be ignored and the model will continue running.'
        write(*,*) 'WARNING: Please verify that this is the intended behavior for your simulation.'
        print *, achar(27)//'[33m'    //'____________________________________________________________'//achar(27)//'[0m'
      end if
    end if

    ! ⛔ nc_close on a file opened with nf_open_par is COLLECTIVE over the
    ! communicator it was opened on. Leaving the close inside the is_iorank
    ! block above is what hung job 26825509: one CPU entered nc_close and waited
    ! for the other 29 readers, those 29 went on to open the next restart file
    ! -- also collective -- and every non-reader piled up in the redistribution
    ! Alltoallv behind them. No error, no message, just a stack trace pointing at
    ! MPI_Alltoallv, which is nowhere near the actual mistake.
    !
    ! Same rule as the write path: on the collective path every netCDF operation
    ! on a shared file belongs to exactly the reader set, never to one CPU.
    if(parallel_write_enabled()) then
      ! Only the lead reader read the record scalars, so globalstep has to be
      ! spread before anything downstream uses it. Broadcasting from rank 0 is
      ! valid because is_lead_writer is rank 0 by construction. The gather path
      ! propagates globalstep only as far as RAW_RESTART_METADATA_RANK; giving it
      ! to everyone here is a superset, so the send/recv below still works.
      call MPI_Bcast(globalstep, 1, MPI_INTEGER, 0, mpicomm, mpierr)
      if(filegroup%files(i)%is_reader()) call filegroup%files(i)%close_file()
    end if
  end do

  ! sync globalstep with processes which may have skipped a restart upon reading and thus need to know the globalstep when writing their restart 
  if( any(skip_file .eqv. .true.) ) then
    call MPI_Allreduce(globalstep, max_globalstep, 1, MPI_INTEGER, MPI_MAX, mpicomm, mpierr)
    globalstep = max_globalstep
  end if

  ! sync globalstep with the process responsible for raw restart metadata
  if(filegroup%nfiles >= 1) then
    ! use the first restart I/O process to send the globalstep
    if( filegroup%files(1)%is_iorank() .and. (mype .ne. RAW_RESTART_METADATA_RANK)) then
      call MPI_Send(globalstep, 1, MPI_INTEGER, RAW_RESTART_METADATA_RANK, 42, mpicomm, mpierr)
    else if((mype == RAW_RESTART_METADATA_RANK) .and. (.not. filegroup%files(1)%is_iorank())) then
      call MPI_Recv(globalstep, 1, MPI_INTEGER, MPI_ANY_SOURCE, 42, mpicomm, mpistatus, mpierr)
    end if
  end if
end subroutine read_netcdf_restarts
!
!
!_______________________________________________________________________________
  function is_due(unit, frequency, istep) result(d)
    character(len=*), intent(in) :: unit
    integer, intent(in) :: frequency
    integer, intent(in) :: istep
    logical d
    ! EO parameters
    d = .false.
    
    if(unit.eq.'y') then
      call annual_event(d, frequency)
    else if(unit.eq.'m') then 
      call monthly_event(d, frequency) 
    else if(unit.eq.'d') then
      call daily_event(d, frequency)
    else if(unit.eq.'h') then
      call hourly_event(d, frequency)
    else if(unit.eq.'s') then
      call step_event(d, istep, frequency)
    else if(unit.eq.'off') then
      d = .false.
    else
      write(*,*) 'You did not specify a supported outputflag.'
      write(*,*) 'The program will stop to give you opportunity to do it.'
      stop 1
    stop
    end if
  end function
! !
! !
! !_______________________________________________________________________________
!   function mpirank_to_txt(mpicomm) result(txt)
!     use fortran_utils
!     integer, intent(in) :: mpicomm
!     character(:), allocatable :: txt
!     ! EO parameters
!     integer mype
!     integer npes
!     integer mpierr
!   
!     call MPI_Comm_Rank(mpicomm, mype, mpierr)
!     call MPI_Comm_Size(mpicomm, npes, mpierr)
!     txt = int_to_txt_pad(mype,int(log10(real(npes)))+1) ! pad to the width of the number of processes
!   end function
!!PS --> move this function also to fortran_utils.F90 

end module
