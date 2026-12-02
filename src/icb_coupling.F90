module iceberg_ocean_coupling
 USE MOD_MESH
 use MOD_PARTIT
 use MOD_ICE
 USE MOD_DYN
 use iceberg_params

 public :: reset_ib_fluxes
 public :: prepare_icb2fesom
 public :: icb2fesom
 public :: cap_ibhf_n
 public :: icb_deposit_handover

 contains


! Freshwater handed over by prepare_icb2fesom (summed over all ranks in
! iceberg_calculation): each rank adds it to the listed global nodes it owns.
subroutine icb_deposit_handover(mesh, partit, buf)
    use iceberg_params
    use g_config, only: use_icb_iron
    implicit none
    type(t_mesh),   intent(in)   , target :: mesh
    type(t_partit), intent(inout), target :: partit
    real, dimension(:), intent(in) :: buf
    integer, dimension(:), allocatable, save :: glob2loc_nod
    integer :: ib, i, k, n, g

    if (.not. allocated(glob2loc_nod)) then
        allocate(glob2loc_nod(mesh%nod2D))
        glob2loc_nod = 0
        do n=1, partit%myDim_nod2D
            glob2loc_nod(partit%myList_nod2D(n)) = n
        end do
    end if

    do ib=1, size(buf)/8
        k = 8*(ib-1)
        do i=1,3
            g = nint(buf(k+i))
            if (g <= 0) cycle
            n = glob2loc_nod(g)
            if (n <= 0) cycle
            ibfwbv(n) = ibfwbv(n) + buf(k+4)
            ibfwb(n)  = ibfwb(n)  + buf(k+5)
            ibfwl(n)  = ibfwl(n)  + buf(k+6)
            ibfwe(n)  = ibfwe(n)  + buf(k+7)
            if (use_icb_iron) ibiron(n) = ibiron(n) + buf(k+8)
        end do
    end do
end subroutine icb_deposit_handover


subroutine reset_ib_fluxes()
    use o_param

! kh 18.03.21 not really used here
    use g_config
    use iceberg_params

    wave_erosion_potential  = 0.0
    linit_wave_erosion_pot  = .true.
    ibfwbv  = 0.0
    ibfwb   = 0.0
    ibfwl   = 0.0
    ibfwe   = 0.0
    ibiron  = 0.0
    ibhf    = 0.0
    ibhf_n  = 0.0_WP
end subroutine reset_ib_fluxes


subroutine prepare_icb2fesom(mesh, partit, ib,i_have_element,localelement,depth_ib,height_ib_single)
    !transmits the relevant fields from the iceberg to the ocean model
    !Lars Ackermann, 17.03.2020

    use o_param
    use MOD_MESH
    use g_config
    use MOD_PARTIT
    use iceberg_params

    implicit none

    logical                 :: i_have_element
    real, intent(in)        :: depth_ib, height_ib_single
    real                    :: lev_low, lev_up
    integer                 :: localelement
    integer                 :: iceberg_node  
    integer, dimension(3)   :: ib_nods_in_ib_elem
    integer                 :: num_ib_nods_in_ib_elem
    real                    :: dz, asum_open
    real, dimension(:), allocatable      :: tot_area_nods_in_ib_elem
    integer                 :: i, j, k, ib
    integer, dimension(3)   :: idx_d
type(t_mesh), intent(in) , target :: mesh
type(t_partit), intent(inout), target :: partit
#include "associate_part_def.h"
#include "associate_mesh_def.h"
#include "associate_part_ass.h"
#include "associate_mesh_ass.h"

    ! Also guard localelement: when an iceberg crosses a PE boundary during
    ! iceberg_step1, i_have_element can remain .true. while local_idx_of()
    ! returned 0 for the new element.  elem2d_nodes(i, 0) is an out-of-bounds
    ! read that produces a garbage node index and may divide by zero area -> NaN.
    if(i_have_element .and. localelement > 0) then
        dz = 0.0
        allocate(tot_area_nods_in_ib_elem(mesh%nl))

        num_ib_nods_in_ib_elem=0                                ! number of nodes in this element ???
        tot_area_nods_in_ib_elem=0.0                            ! total area associated to nodes of iceberg element
        idx_d = 0                                               ! index of level directly below or at iceberg base

        ! loop over all three nodes of element
        do i=1,3
            
            ! assign node to iceberg_node
            iceberg_node=elem2d_nodes(i,localelement)

            ! loop over all levels of iceberg_node
            do k=1, nlevels_nod2D(iceberg_node)
                
                idx_d(i) = k                                    ! idx_d holds current level index until ...
                                                                ! ... end of iceberg or bottom topography is reached
                lev_up  = mesh%zbar_3d_n(k, iceberg_node)       ! upper level

                if( k==nlevels_nod2D(iceberg_node) ) then       ! if lower most level is reached ...
                    lev_low = mesh%zbar_n_bot(iceberg_node)     ! ... lower level is equal to bottom topography
                else
                    lev_low = mesh%zbar_3d_n(k+1, iceberg_node) ! ... otherwise, lower level is one level below upper one
                end if

                if( abs(lev_low)==abs(lev_up) ) then            ! if upper level is equal to lower level - when should this happen?
                    idx_d(i) = idx_d(i) - 1                     ! level index is set back by one and exit loop
                    exit
                else if( abs(lev_low)>=abs(depth_ib) ) then     ! if lower level is below iceberg ...
                                                                ! ... i.e. end of iceberg is reached, exit loop
                    exit
                else
                    cycle
                end if
            end do
            ! at the end of the loop, idx_n holds the index of the level ...
            ! ... directly below the iceberg or at iceberg base
            ! -------------------------------------------------------------------

            if (iceberg_node<=mydim_nod2d) then
                ib_nods_in_ib_elem(i)           = iceberg_node
                num_ib_nods_in_ib_elem          = num_ib_nods_in_ib_elem + 1
                ! areasvol, not area: the ocean takes water_flux*areasvol(ulevel) (oce_ale),
                ! and next to a cavity area(1,n) is smaller than areasvol(1,n)
                tot_area_nods_in_ib_elem        = tot_area_nods_in_ib_elem + mesh%areasvol(:,iceberg_node)
            else
                ib_nods_in_ib_elem(i)           = 0                             ! ... otherwise, add zero to list ib_nods_in_ib_elem
            end if
        end do
        ! at the then of the loop, ib_nods_in_ib_elem holds the nodes of the iceberg elemen - why so complicated?
        ! ... num_ib_nods_in_ib_elem holds the number of nodes assigned to PE
        ! ... tot_area_nods_in_ib_elem holds the total area of the (up to three) nodes assigned to iceberg_elem
        ! -------------------------------------------------------------------

        ! loop over (up to three) nodes of iceberg_elem
        do i=1, 3
            iceberg_node=ib_nods_in_ib_elem(i)
            ! freshwater only on open-ocean nodes (cavity nodes have no surface area)
            if (iceberg_node <= 0) cycle   ! halo node; no short-circuit in Fortran
            if (ulevels_nod2d(iceberg_node) /= 1) cycle

            ! if iceberg_node in PE, convert freshwater flux to flux density by dividing with tot_area_nods_in_ib_elem ...
            ! ... of upper most level. The total iceberg flux is distributed among up to three nodes and only applied to the ...
            ! ... surface layer.
            if (iceberg_node>0) then
                ! Guard: tot_area at level 1 is zero when all element nodes are cavity nodes
                ! (mesh%areasvol(1,cavity_node)==0), which would give division by zero / NaN.
                if (tot_area_nods_in_ib_elem(1) > 0.0) then
                    ibfwbv(iceberg_node) = ibfwbv(iceberg_node) - fwbv_flux_ib(ib) / tot_area_nods_in_ib_elem(1)
                    ibfwb(iceberg_node) = ibfwb(iceberg_node) - fwb_flux_ib(ib) / tot_area_nods_in_ib_elem(1)
                    ibfwl(iceberg_node) = ibfwl(iceberg_node) - fwl_flux_ib(ib) / tot_area_nods_in_ib_elem(1)
                    ibfwe(iceberg_node) = ibfwe(iceberg_node) - fwe_flux_ib(ib) / tot_area_nods_in_ib_elem(1)
                    ! LA 2026 -- iron released with the meltwater, distributed over
                    ! the element nodes exactly like the freshwater [mol m-2 s-1]
                    if (use_icb_iron) then
                        ibiron(iceberg_node) = ibiron(iceberg_node) - iron_flux_ib(ib) / tot_area_nods_in_ib_elem(1)
                    end if
                end if
            end if
        end do

        ! No open-ocean node of this element is owned by this rank, but the
        ! element has open-ocean nodes on other ranks (cavity front cut by a
        ! partition boundary): hand the freshwater over to them through
        ! fw_handover_block, summed in iceberg_calculation and deposited by
        ! icb_deposit_handover with the same per-area density as above.
        if (tot_area_nods_in_ib_elem(1) <= 0.0) then
            k = 8*(ib-1)
            asum_open = 0.0
            do i=1,3
                iceberg_node=elem2d_nodes(i,localelement)
                if (iceberg_node <= mydim_nod2d) cycle
                if (ulevels_nod2d(iceberg_node) /= 1) cycle
                if (mesh%areasvol(1,iceberg_node) <= 0.0) cycle
                asum_open = asum_open + mesh%areasvol(1,iceberg_node)
                fw_handover_block(k+i) = real(myList_nod2D(iceberg_node))
            end do
            if (asum_open > 0.0) then
                fw_handover_block(k+4) = -fwbv_flux_ib(ib) / asum_open
                fw_handover_block(k+5) = -fwb_flux_ib(ib)  / asum_open
                fw_handover_block(k+6) = -fwl_flux_ib(ib)  / asum_open
                fw_handover_block(k+7) = -fwe_flux_ib(ib)  / asum_open
                if (use_icb_iron) fw_handover_block(k+8) = -iron_flux_ib(ib) / asum_open
            end if
        end if

        ! heat: lateral per layer, basal half in the keel layer and half above,
        ! wave erosion at the surface of open-ocean nodes
        do j=1, size(hfl_flux_ib,2)
            call deposit_heat(hfbv_flux_ib(ib,j)+hfl_flux_ib(ib,j), (/j,j,j/), .false.)
        end do
        call deposit_heat(0.5*hfb_flux_ib(ib), idx_d, .false.)
        call deposit_heat(0.5*hfb_flux_ib(ib), idx_d-1, .false.)
        if (height_ib_single .ne. 0.0) call deposit_heat(hfe_flux_ib(ib), (/1,1,1/), .true.)
    end if

contains

    ! Spread heat flux Q [W] over the owned nodes of the element, node i at
    ! layer lev(i) clamped into its water column, weighted by mesh%area there.
    ! oce_ale_tracer applies ibhf_n*area, so the total is conserved.
    subroutine deposit_heat(Q, lev, open_ocean_only)
        real,    intent(in) :: Q
        integer, intent(in) :: lev(3)
        logical, intent(in) :: open_ocean_only
        integer :: ii, nn, kk(3)
        real    :: asum
        if (Q == 0.0) return
        asum = 0.0
        kk   = 0
        do ii=1,3
            nn = ib_nods_in_ib_elem(ii)
            if (nn <= 0) cycle
            if (ulevels_nod2d(nn) == 0) cycle
            if (open_ocean_only .and. ulevels_nod2d(nn) > 1) cycle
            kk(ii) = max(min(lev(ii), nlevels_nod2D(nn)-1), ulevels_nod2d(nn))
            asum = asum + mesh%area(kk(ii), nn)
        end do
        if (asum <= 0.0) return
        do ii=1,3
            nn = ib_nods_in_ib_elem(ii)
            if (kk(ii) > 0) ibhf_n(kk(ii),nn) = ibhf_n(kk(ii),nn) - Q/asum
        end do
    end subroutine deposit_heat

end subroutine prepare_icb2fesom

subroutine icb2fesom(mesh, partit, ice)
    !transmits the relevant fields from the iceberg to the ocean model
    !Lars Ackermann, 17.03.2020

    use o_param

! kh 18.03.21 specification of structure used
    use o_arrays, only: water_flux, heat_flux, wiso_flux_oce, Tclim_ib, is_nonlinfs
    use MOD_MESH
    use g_config
    use MOD_PARTIT
    use MOD_ICE
    use iceberg_params
    integer                                 :: n
    real(kind=WP), dimension(:)  , pointer :: fresh_wa_flux, net_heat_flux
type(t_ice)   , intent(inout), target :: ice
type(t_mesh), intent(in) , target :: mesh
type(t_partit), intent(inout), target :: partit
#include "associate_part_def.h"
#include "associate_mesh_def.h"
#include "associate_part_ass.h"
#include "associate_mesh_ass.h"

  if (use_cavity) then
!$OMP PARALLEL DO
    do n=1, myDim_nod2d+eDim_nod2D
        if (ulevels_nod2d(n) > 1) cycle
        if (.not.turn_off_fw) then
                ! LA add heat fluxes here...
                water_flux(n)  = water_flux(n) - (ibfwb(n)+ibfwl(n)+ibfwe(n)+ibfwbv(n)) !* steps_per_ib_step
        end if
    end do
!$OMP END PARALLEL DO
  else
!$OMP PARALLEL DO
    do n=1, myDim_nod2d+eDim_nod2D
        if (.not.turn_off_fw) then
                water_flux(n)  = water_flux(n) - (ibfwb(n)+ibfwl(n)+ibfwe(n)+ibfwbv(n)) !* steps_per_ib_step
        end if
    end do
!$OMP END PARALLEL DO
  end if

!---enthalpy-correction-begin
! The ALE kinematic boundary condition in oce_ale_tracer.F90:
!   bc_surface = -dt*(heat_flux(n)/vcpw + sval*water_flux(n)*is_nonlinfs)
! uses sval=T_ocean for the entire water_flux, including the iceberg FW
! contribution. Iceberg meltwater enters at T_melt~=0 degC, not T_ocean.
! When T_ocean < 0 degC the wrong sign of the kinematic FW term creates
! spurious cooling: d(T*h)/dt includes T_ocean*dh instead of T_melt*dh=0.
!
! Fix: add vcpw*T_ocean*fw_iceberg to heat_flux. This cancels the erroneous
! T_ocean*fw_ib term in bc_surface, leaving a net contribution of zero
! (correct for T_melt=0 degC). The sign ensures warming for T_ocean<0 and
! cooling for T_ocean>0, matching the physics of mixing with 0-degC water.
  if (.not. (turn_off_hf .or. turn_off_fw)) then
!$OMP PARALLEL DO
    do n=1, myDim_nod2d+eDim_nod2D
        if (use_cavity .and. ulevels_nod2d(n) > 1) cycle
        heat_flux(n) = heat_flux(n) + vcpw * is_nonlinfs * Tclim_ib(1, n) &
                       * (ibfwb(n) + ibfwl(n) + ibfwe(n) + ibfwbv(n))
    end do
!$OMP END PARALLEL DO
  end if
!---enthalpy-correction-end

!---wiso-code-begin
    if(lwiso) then
      do n=1, myDim_nod2D+eDim_nod2D
      wiso_flux_oce(n,1)=wiso_flux_oce(n,1)+(ibfwb(n)+ibfwl(n)+ibfwe(n)+ibfwbv(n))*1000.0*wiso_smow(1)*(1-30.0/1000.0)
      wiso_flux_oce(n,2)=wiso_flux_oce(n,2)+(ibfwb(n)+ibfwl(n)+ibfwe(n)+ibfwbv(n))*1000.0*wiso_smow(2)*(1-240.0/1000.0)
      wiso_flux_oce(n,3)=wiso_flux_oce(n,3)+(ibfwb(n)+ibfwl(n)+ibfwe(n)+ibfwbv(n))*1000.0
      end do
    end if
!---wiso-code-end
end subroutine icb2fesom

!_______________________________________________________________________________
! Cap the per-layer iceberg heat flux (ibhf_n) so it cannot cool a layer below
! a safe seawater threshold in a single timestep.  Without this cap, shallow
! shelves with several (or a slow-creeping / grounded) icebergs can drive a
! cell's temperature below freezing over many timesteps and trip the
! temperature blow-up check (cf. Chukchi Sea grounding case).
!
! Deliberate trade-off: this caps heat only, not the paired freshwater flux
! (ibfwb/ibfwl/ibfwe/ibfwbv) -- icb2fesom has already consumed those into
! water_flux/heat_flux by the time this runs (it's called right after
! icb2fesom, since ibhf_n itself is only consumed later, in
! oce_ale_tracer.F90). So when the cap binds, the ocean receives the
! iceberg's full freshwater but pays less than the full latent-heat cost for
! it: a bounded, rare-case energy leak rather than a mass leak. Capping the
! freshwater to match would instead leak mass, since the iceberg's own volume
! update in iceberg_newdimensions has already consumed the uncapped melt
! rates by this point -- closing both gaps at once would require moving the
! cap before that commit, per-iceberg rather than per-cell, which cannot see
! multiple icebergs hitting one node in the same step and would still need
! this aggregate cap as a backstop. The diagnostic below quantifies the
! energy leak so it's monitored rather than silently ignored.
!
! Toggle via namelist /icebergs/ l_cap_ibhf_n (default .false.).
!_______________________________________________________________________________
subroutine cap_ibhf_n(tracers, mesh, partit)
    use o_param
    use g_config
    use MOD_MESH
    use MOD_PARTIT
    use MOD_TRACER
    use iceberg_params
    implicit none
    type(t_tracer), intent(in), target :: tracers
    type(t_mesh)  , intent(in), target :: mesh
    type(t_partit), intent(in), target :: partit
    integer        :: n, nz, nzmin, nzmax, ierr_mpi
    real(kind=WP)  :: t_now, hloc, ibhf_n_min, dheat_cell
    ! Conservation diagnostic: heat [W] discarded by the cap this step,
    ! local-PE-only accumulator (n <= myDim_nod2D guard avoids double-counting
    ! halo nodes), then MPI-summed and logged on PE 0.
    real(kind=WP)  :: heat_disc_loc, heat_disc_glob
    integer        :: cells_capped_loc, cells_capped_glob
    ! Lowest temperature we allow iceberg cooling to drive a cell to:
    ! local freezing point Tf(S,z) (as in the 3-eq. solver) + 0.02 K
    real(kind=WP)  :: ibhf_n_t_threshold
#include "associate_part_def.h"
#include "associate_mesh_def.h"
#include "associate_part_ass.h"
#include "associate_mesh_ass.h"

    if (turn_off_hf .or. .not. l_cap_ibhf_n) return

    heat_disc_loc    = 0.0_WP
    cells_capped_loc = 0

!$OMP PARALLEL DO PRIVATE(n, nz, nzmin, nzmax, t_now, hloc, ibhf_n_min, dheat_cell, ibhf_n_t_threshold) &
!$OMP             REDUCTION(+: heat_disc_loc, cells_capped_loc)
    do n = 1, myDim_nod2D + eDim_nod2D
        nzmin = ulevels_nod2D(n)
        nzmax = nlevels_nod2D(n)
        do nz = nzmin, nzmax - 1
            if (ibhf_n(nz, n) >= 0.0_WP) cycle   ! only cooling (negative) needs capping
            hloc = hnode(nz, n)
            if (hloc <= 0.0_WP) cycle
            t_now = tracers%data(1)%values(nz, n)
            ibhf_n_t_threshold = -0.0575_WP*tracers%data(2)%values(nz, n) + 0.0901_WP &
                                 + 7.61e-4_WP*mesh%Z_3d_n(nz, n) + 0.02_WP
            if (t_now <= ibhf_n_t_threshold) then
                ! Water already at/below the safe threshold; disallow further
                ! iceberg-driven cooling entirely.
                if (n <= myDim_nod2D) then
                    heat_disc_loc    = heat_disc_loc    + (-ibhf_n(nz, n)) * areasvol(nz, n)
                    cells_capped_loc = cells_capped_loc + 1
                end if
                ibhf_n(nz, n) = 0.0_WP
            else
                ! Cooling allowed up to bringing T down to the threshold in
                ! a single timestep:
                !   dT = ibhf_n * dt / (vcpw * h)   (vcpw = rho_w * cp_w)
                ! Most negative ibhf_n that keeps T_new >= T_thresh:
                ibhf_n_min = (ibhf_n_t_threshold - t_now) * vcpw * hloc / dt
                if (ibhf_n(nz, n) < ibhf_n_min) then
                    if (n <= myDim_nod2D) then
                        dheat_cell       = (ibhf_n_min - ibhf_n(nz, n)) * areasvol(nz, n)
                        heat_disc_loc    = heat_disc_loc    + dheat_cell
                        cells_capped_loc = cells_capped_loc + 1
                    end if
                    ibhf_n(nz, n) = ibhf_n_min
                end if
            end if
        end do
    end do
!$OMP END PARALLEL DO

    call MPI_AllReduce(heat_disc_loc,    heat_disc_glob,    1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_FESOM, ierr_mpi)
    call MPI_AllReduce(cells_capped_loc, cells_capped_glob, 1, MPI_INTEGER,          MPI_SUM, MPI_COMM_FESOM, ierr_mpi)

    if (mype == 0 .and. cells_capped_glob > 0) then
        write(*, '(A, I7, A, ES12.4, A)') &
              " * cap_ibhf_n: capped ", cells_capped_glob, &
              " cells; discarded heat = ", heat_disc_glob * dt, " J/step"
    end if
end subroutine cap_ibhf_n
end module iceberg_ocean_coupling
