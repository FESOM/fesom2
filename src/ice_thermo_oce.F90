module ice_thermo_oce_module
    USE o_param
    USE MOD_MESH
    USE MOD_PARTIT
    USE MOD_ICE
    USE g_config
    USE o_arrays, only: fw_ice, fw_snw
    USE g_forcing_param
    USE g_forcing_arrays
    USE g_comm_auto
    USE g_sbf, only: l_snow
    USE g_clock
#if defined (__seaice_tracers)
    USE recom_config, only: sitr_frac_from_freezing
#endif /* (__seaice_tracers) */

    implicit none

    private
    public :: cut_off
#if !defined (__oasis) && !defined (__ifsinterface) && !defined (__yac)
    public :: thermodynamics, therm_ice, budget, obudget, flooding, &
              TFrez, compute_solar_zenith_angle, albw_taylor, &
              albw_briegleb, open_water_albedo_at
#ifdef ENABLE_OPENACC
    public :: thermodynamics_acc, thermo_device_ok
    logical, save :: thermo_data_created = .false.
#endif
#endif

contains

!
!
!_______________________________________________________________________________
subroutine cut_off(ice, partit, mesh)
    implicit none
    type(t_mesh),   intent(in),    target :: mesh
    type(t_partit), intent(inout), target :: partit
    type(t_ice),    intent(inout), target :: ice
    integer                               :: n
#if defined (__oifs)
    integer                               :: n_coldice
    integer, save                         :: n_coldwarn = 0
#endif
    !___________________________________________________________________________
    ! pointer on necessary derived types
    real(kind=WP), dimension(:), pointer  :: a_ice, m_ice, m_snow
#if defined (__oifs) || defined (__ifsinterface)
    real(kind=WP), dimension(:), pointer  :: ice_temp
#endif /* (__oifs) */
#if defined (__seaice_tracers)
    real(kind=WP), dimension(:), pointer  :: tr_ice
#endif /* (__seaice_tracers) */
    a_ice    => ice%data(1)%values(:)
    m_ice    => ice%data(2)%values(:)
    m_snow   => ice%data(3)%values(:)
#if defined (__oifs) || defined (__ifsinterface)
    ice_temp => ice%data(4)%values(:)
#endif /* (__oifs) */
#if defined (__seaice_tracers)
    tr_ice   => ice%data(7)%values(:)
#endif /* (__seaice_tracers) */

#if defined (__oifs)
    n_coldice = 0
#endif

    !___________________________________________________________________________
    ! upper cutoff: a_ice
#if defined (__oifs)
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(n) REDUCTION(+:n_coldice)
#else
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(n)
#endif
DO n=1, partit%myDim_nod2D+partit%eDim_nod2D
   if (a_ice(n) > 1.0_WP)   a_ice(n)=1.0_WP
    ! lower cutoff: a_ice
   if (a_ice(n) < .1e-8_WP) then
       a_ice(n)=0.0_WP
       m_ice(n)   =0.0_WP
       m_snow(n)  =0.0_WP
#if defined (__oifs) || defined (__ifsinterface)
        
        ice_temp(n)=273.15_WP
#endif /* (__oifs) */
#if defined (__seaice_tracers)
        tr_ice(n)  =0.0_WP
#endif /* (__seaice_tracers) */
   end if
    !___________________________________________________________________________
    ! lower cutoff: m_ice
   if (m_ice(n) < .1e-8_WP) then
        m_ice(n)=0.0_WP 
        m_snow(n)  =0.0_WP
        a_ice(n)   =0.0_WP
#if defined (__oifs) || defined (__ifsinterface)
        ice_temp(n)=273.15_WP
#endif /* (__oifs) */
#if defined (__seaice_tracers)
        tr_ice(n)  =0.0_WP
#endif /* (__seaice_tracers) */
   end if
     
    !___________________________________________________________________________
#if defined (__oifs) || defined (__ifsinterface)
    if (ice_temp(n) > 273.15_WP) ice_temp(n)=273.15_WP
#endif /* (__oifs) */

#if defined (__oifs)
    ! No lower clamp. A surface temperature this far below anything physical
    ! means the skin solve has diverged, and silently resetting it to the
    ! seawater freezing point hides the divergence instead of reporting it.
    ! Count and report below.
    if (ice_temp(n) < 173.15_WP .and. a_ice(n) >= 0.1e-8_WP) n_coldice = n_coldice + 1
#elif defined (__ifsinterface)
    ! Preserve the 2.6.7.1 IFS-FESOM safeguard while its legacy surface
    ! temperature scheme is in use.
    if (ice_temp(n) < 173.15_WP .and. a_ice(n) >= 0.1e-8_WP) ice_temp(n)=271.35_WP
#endif /* (__oifs) */
END DO
!$OMP END PARALLEL DO

#if defined (__oifs)
    ! Rate limited: a diverging skin solve usually diverges every step.
    if (n_coldice > 0) then
        n_coldwarn = n_coldwarn + 1
        if (n_coldwarn <= 5 .or. mod(n_coldwarn, 100) == 0) then
            write(*,*) 'WARNING: ice_temp below 173.15 K on ', n_coldice, &
                       ' node(s), rank ', partit%mype, ', occurrence ', n_coldwarn
        end if
    end if
#endif /* (__oifs) */
end subroutine cut_off

#if !defined (__oasis) && !defined (__ifsinterface) && !defined (__yac)
!_______________________________________________________________________________
! Sea-ice thermodynamics routines
!
! Coded by N. Yakovlev and S. Danilov.
! Adjusted for upgraded model physics (NCEP forcing data; parameterization
! of ice-ocean heat flux considering friction velocity, etc) 
! by Ralph Timmermann.
! Adjusted for general forcing data and NlFs option, cleaned up, bug fixing,
! by Qiang Wang, 13.01.2009
!_______________________________________________________________________________
subroutine thermodynamics(ice, partit, mesh)
  !
  ! For every surface node, this subroutine extracts the information
  ! needed for computation of thermodydnamics, calls the relevant
  ! subroutine, and returns the information to the vectors of prognostic
  ! variables.
  !------------------------------------------------------------------------
  
    implicit none
    type(t_ice)   , intent(inout), target :: ice
    type(t_mesh)  , intent(in)   , target :: mesh
    type(t_partit), intent(inout), target :: partit
    !_____________________________________________________________________________
    integer        :: i, j, elem
    real(kind=WP)  :: h,hsn,A,fsh,flo,Ta,qa,rain,snow,runo,rsss,rsf,evap_in
    real(kind=WP)  :: ug,ustar,T_oc,S_oc,h_ml,t,ch,ce,ch_i,ce_i,fw,fwice,fwsnw,ehf,evap
    real(kind=WP)  :: ithdgr, ithdgrsn, ithdgra, iflice, hflatow, hfsenow, hflwrdout, subli, hfswrow, hflwrow, hfradow
    real(kind=WP)  :: lid_clo, o2ihf
    real(kind=WP)  :: lat
    real(kind=WP)  :: geolon, geolat
#if defined (__seaice_tracers)
    real(kind=WP)  :: tr_in_ice, tr_in_oce, tr_flx_atmice, tr_flx_iceocn
    real(kind=WP)  :: sitr_from_freezing
#endif /* (__seaice_tracers) */
    
    !_____________________________________________________________________________
    ! pointer on necessary derived types
    integer                      , pointer :: myDim_nod2D, eDim_nod2D
    integer      , dimension(:)  , pointer :: ulevels_nod2D
    real(kind=WP), dimension(:,:), pointer :: geo_coord_nod2D
    real(kind=WP), dimension(:)  , pointer :: u_ice, v_ice
    real(kind=WP), dimension(:)  , pointer :: a_ice, m_ice, m_snow
    real(kind=WP), dimension(:)  , pointer :: a_ice_old, m_ice_old, m_snow_old
    real(kind=WP), dimension(:)  , pointer :: thdgr, thdgrsn, thdgra, thdgr_old, t_skin, ustar_aux
    real(kind=WP), dimension(:)  , pointer :: S_oc_array, T_oc_array, u_w, v_w
    real(kind=WP), dimension(:)  , pointer :: fresh_wa_flux, net_heat_flux
#if defined (__seaice_tracers)
    real(kind=WP), dimension(:)  , pointer :: tr_ice, tr_ice_old
    real(kind=WP), dimension(:)  , pointer :: flx_atmice, flx_iceocn, Fe_oc_array
#endif /* (__seaice_tracers) */
    myDim_nod2d   => partit%myDim_nod2D
    eDim_nod2D    => partit%eDim_nod2D
    ulevels_nod2D  (1    :myDim_nod2D+eDim_nod2D) => mesh%ulevels_nod2D(:)
    geo_coord_nod2D(1:2,1:myDim_nod2D+eDim_nod2D) => mesh%geo_coord_nod2D(:,:)    
    u_ice         => ice%uice(:)
    v_ice         => ice%vice(:)
    a_ice         => ice%data(1)%values(:)
    m_ice         => ice%data(2)%values(:)
    m_snow        => ice%data(3)%values(:)
    a_ice_old     => ice%data(1)%values_old(:)
    m_ice_old     => ice%data(2)%values_old(:)
    m_snow_old    => ice%data(3)%values_old(:)
#if defined (__seaice_tracers)
    tr_ice        => ice%data(7)%values(:)
    tr_ice_old    => ice%data(7)%values_old(:)
    flx_atmice    => ice%tr_flx_atmice(:)
    flx_iceocn    => ice%tr_flx_iceocn(:)
    Fe_oc_array   => ice%srfoce_fe(:)
#endif /* (__seaice_tracers) */
    thdgr         => ice%thermo%thdgr
    thdgrsn       => ice%thermo%thdgrsn
    thdgra        => ice%thermo%thdgra
    thdgr_old     => ice%thermo%thdgr_old
    t_skin        => ice%thermo%t_skin
    ustar_aux     => ice%thermo%ustar
    u_w           => ice%srfoce_u(:)
    v_w           => ice%srfoce_v(:)
    T_oc_array    => ice%srfoce_temp(:)
    S_oc_array    => ice%srfoce_salt(:)
    net_heat_flux => ice%flx_h(:)
    fresh_wa_flux => ice%flx_fw(:)
  
    !___________________________________________________________________________
    rsss=ref_sss
    
    ! u_ice and v_ice are at nodes
    ! u_w, v_w are at nodes (interpolated from elements)
    ! u_wind and v_wind are always at nodes
    !___________________________________________________________________________
    ! Friction velocity 
!$OMP PARALLEL DEFAULT(SHARED) PRIVATE(i, j, elem, h, hsn, A, fsh, flo, Ta, qa, rain, snow, runo, rsss, rsf, evap_in, ug, ustar, T_oc, S_oc, &
!$OMP                                  h_ml, t, ch, ce, ch_i, ce_i, fw, ehf, evap, ithdgr, ithdgrsn, iflice, hflatow, hfsenow, hflwrdout,    &
!$OMP                                  subli, lid_clo, lat, geolon, geolat, o2ihf, fwice, fwsnw, ithdgra, &
#if defined (__seaice_tracers)
!$OMP                                  hfswrow, hflwrow, hfradow, tr_in_ice, tr_in_oce, tr_flx_atmice, tr_flx_iceocn, sitr_from_freezing)
#else
!$OMP                                  hfswrow, hflwrow, hfradow)
#endif /* (__seaice_tracers) */
!$OMP DO
    do i=1, myDim_nod2D
        ustar=0.0_WP
        if(ulevels_nod2d(i)>1) cycle 
        ustar=((u_ice(i)-u_w(i))**2 + (v_ice(i)-v_w(i))**2)
        ustar_aux(i)=sqrt(ustar*ice%cd_oce_ice)
    end do
!$OMP END DO
!$OMP MASTER
    call exchange_nod(ustar_aux, partit)
!$OMP END MASTER
!$OMP BARRIER

    !___________________________________________________________________________
!$OMP DO
    do i=1, myDim_nod2d+eDim_nod2D
        !_______________________________________________________________________
        ! if there is a cavity no sea ice thermodynamics is apllied
        if(ulevels_nod2d(i)>1) cycle 
        
        !_______________________________________________________________________
        ! prepare inputs for ice thermodynamics step
        h       = m_ice(i)
        hsn     = m_snow(i)
        A       = a_ice(i)
        fsh     = shortwave(i)
        flo     = longwave(i)
        Ta      = Tair(i)
        qa      = shum(i)

           
        if (.not. l_snow) then
            if (Ta>=0.0_WP) then
            rain=prec_rain(i)
            snow=0.0_WP
            else
            rain=0.0_WP
            snow=prec_rain(i)
            endif
            evap_in=evaporation(i) !evap_in: positive up
        else
            rain = prec_rain(i)
            snow = prec_snow(i)
            evap_in=0.0_WP
        end if
        runo    = runoff(i)
        ug      = sqrt(u_wind(i)**2+v_wind(i)**2)
        ustar   = ustar_aux(i)
        T_oc    = T_oc_array(i)      
        S_oc    = S_oc_array(i)
        if(ref_sss_local) rsss = S_oc
        t       = t_skin(i)   
        ch	    = Ch_atm_oce_arr(i)
        ce	    = Ce_atm_oce_arr(i)
        ch_i    = Ch_atm_ice
        ce_i    = Ce_atm_ice
        h_ml    = ice%thermo%h_ml               ! 10.0 or 30. used previously
        fw      = 0.0_WP
        fwice   = 0.0_WP
        fwsnw   = 0.0_WP
        ithdgra = 0.0_WP
        ehf     = 0.0_WP
        geolon = geo_coord_nod2D(1, i)
        geolat = geo_coord_nod2D(2, i)
        
        if (geolat>0) then !TODO 2 separate pars for each hemisphere
            lid_clo=ice%thermo%h0
        else
            lid_clo=ice%thermo%h0_s
        endif
        
#if defined (__seaice_tracers)
        tr_in_ice          = tr_ice(i)                            ! tracer concentration in sea ice
        tr_in_oce          = Fe_oc_array(i)                       ! tracer concentration in seawater
        tr_flx_atmice      = flx_atmice(i)                        ! tracer flux atmosphere -> ice
        tr_flx_iceocn      = 0.0_WP                               ! tracer flux ice -> ocean, zero before thermodynamics
        sitr_from_freezing = tr_in_oce * sitr_frac_from_freezing  ! tracer concentration in newly formed ice
#endif /* (__seaice_tracers) */

        !_______________________________________________________________________
        ! do ice thermodynamics
        call therm_ice(ice%thermo, h, hsn, A, fsh, flo, Ta, qa, rain, snow, runo, rsss, &
                      ug, ustar, T_oc, S_oc, h_ml, t, ice%ice_dt, ch, ce, ch_i, ce_i, &
                      evap_in, fw, fwice, fwsnw, ehf, evap, rsf, ithdgr, ithdgrsn, ithdgra, iflice, &
                      hflatow, hfsenow, hflwrdout, hfswrow, hflwrow, hfradow, lid_clo, geolon, geolat, subli &
#if defined (__seaice_tracers)
                      , tr_in_ice, sitr_from_freezing, tr_flx_iceocn &
#endif /* (__seaice_tracers) */
                      )
        
        !_______________________________________________________________________
        ! write ice thermodyn. results into arrays
        ! backup of old values
        m_ice_old(i)      = m_ice(i) !PS
        m_snow_old(i)     = m_snow(i) !PS
        a_ice_old(i)      = a_ice(i) !PS
        thdgr_old(i)      = thdgr(i) !PS
        
        ! new values
        m_ice(i)          = h
        m_snow(i)         = hsn
        a_ice(i)          = A
        
        t_skin(i)         = t
        fresh_wa_flux(i)  = fw      !positive down
        net_heat_flux(i)  = ehf     !positive down
        evaporation(i)    = evap    !negative up
        ice_sublimation(i)= subli 
        
        thdgr(i)          = ithdgr
        thdgrsn(i)        = ithdgrsn
        thdgra(i)         = ithdgrA
        flice(i)          = iflice
        
        
        ! Add minus sign to make from ... 
        !           ^(-)                      ^(+)
        !    |      |                  |      |
        ! ~~~|~~~~~~|~~~    to      ~~~|~~~~~~|~~~
        !    |      |                  |      | 
        !    v(+)                      v(-)   
        fw_ice(i)         = - fwice    ! freshwater flux from ice
        fw_snw(i)         = - fwsnw    ! freshwater flux from snow 
        
        hf_Qlat(i)        = - hflatow  ! latent heat flux
        hf_Qsen(i)        = - hfsenow  ! sensible heat flux 
        hf_Qradtot(i)     = - hfradow  ! total radiation heat flux
        hf_Qswr(i)        = - hfswrow  ! shortwave radiation heat flux incoming
        hf_Qlwr(i)        = - hflwrow  ! longwave radiation heatflux incoming 
        hf_Qlwrout(i)     = - hflwrdout! longwave radiation heat flux outgoing
        ! --> the minus sign for net_heat_flux and fresh_wa_flux is added in 
        !     ice_oce_coupling.F90 in subroutine oce_fluxes(...=)
        
        ! real salt flux due to salinity that is contained in the sea ice 4-5 psu
        real_salt_flux(i) = rsf !PS
        
        ! if snow file is not given snow computed from prec_rain --> but prec_snow 
        ! array needs to be filled --> so that the freshwater balancing adds up
        if (.not. l_snow) then
            prec_rain(i)     = rain
            prec_snow(i)     = snow
        end if
#if defined (__seaice_tracers)
        ! tr_in_ice (after melting/freezing) + atmosphere flux
        tr_ice_old(i) = tr_ice(i)
        tr_ice(i)     = tr_in_ice + tr_flx_atmice * ice%ice_dt / max(h, ice%thermo%hmin) ! prevent overflow
        ! tracer flux ice -> ocean to global array
        flx_iceocn(i) = tr_flx_iceocn
#endif /* (__seaice_tracers) */
    end do
!$OMP END DO
!$OMP END PARALLEL 
end subroutine thermodynamics
!
!
!_______________________________________________________________________________
subroutine therm_ice(ithermp, h, hsn, A, fsh, flo, Ta, qa, rain, snow, runo, rsss, &
                    ug, ustar, T_oc, S_oc, H_ML, t, ice_dt, ch, ce, ch_i, ce_i,    &
                    evap_in, fw, fwice, fwsnw, ehf, evap, rsf, dhgrowth, dhsngrowth, dAgrowth, iflice,     &
                    hflatow, hfsenow, hflwrdout, hfswrow, hflwrow, hfradow, lid_clo, geolon, geolat, subli &
#if defined (__seaice_tracers)
                    , tr_in_ice, sitr_from_freezing, tr_flx_iceocn &
#endif /* (__seaice_tracers) */
                    )
    ! Ice Thermodynamic growth model     
    !
    ! Input parameters:
    !------------------
    ! h - ice mass [m]
    ! hsn - snow mass [m]
    ! A - ice compactness
    ! fsh - shortwave radiation
    ! flo - longwave radiation
    ! Ta - air temperature
    ! qa - specific humidity
    ! rain - precipitation rain
    ! snow - precipitation snow
    ! runo - runoff
    ! ug - wind speed
    ! ustar - friction velocity
    ! T_oc, S_oc - ocean temperature and salinity beneath the ice (mixed layer)
    ! H_ML - mixed layer depth - should be specified.
    ! t - temperature of snow/ice top surface
    ! ice_dt - time step [s]
    ! ch - transfer coefficient for sensible heat (for open ocean)
    ! ce - transfer coefficient for evaporation   (for open ocean)
    ! ch_i - transfer coefficient for sensible heat (for ice)
    ! ce_i - transfer coefficient for evaporation   (for ice)  
    ! lid_clo - lid closing parameter
#if defined (__seaice_tracers)
    ! tr_in_ice - tracer concentration in ice, before being changed by melting and freezing
    ! sitr_from_freezing - tracer concentration in fresh new ice from normal freezing
#endif /* (__seaice_tracers) */
    ! geolon - geographical longitude
    ! geolat - geographical latitude
    ! Output parameters:
    !-------------------
    ! h - ice mass
    ! hsn - snow mass
    ! A - ice compactness
    ! t - temperature of snow/ice top surface
    ! fw    - total freshwater flux precip+evap+runoff+ice+snw [m water/ice_dt]
    ! fwice - freshwater flux due to ice melting [m water/ice_dt]
    ! fwsnw - freshwater flux due to snow melting [m water/ice_dt]
    ! ehf   - net heat flux at the ocean surface [W/m2]        !RTnew
#if defined (__seaice_tracers)
    ! tr_in_ice - tracer concentration in ice after taking into account melting and freezing
    ! tr_flx_iceocn - ice-ocean flux of tracer from melting and freezing
#endif /* (__seaice_tracers) */
    ! hflatow   - latent heat flux 
    ! hfsenow   - sensible heat flux 
    ! hflwrdout - outgoing radiation 
    ! hfswrow   - short wave radiation   
    ! hflwrow   - long wave radiation 
    ! hfradow   - total radiation 
    ! subli - sublimatione over ice
    ! o2ihf - ocean to ice heat flux [W/m2] 

    implicit none
    type(t_ice_thermo), intent(in), target :: ithermp
    integer k
    real(kind=WP)  h,hsn,A,Aold,fsh,flo,Ta,qa,rain,snow,runo,rsss,evap_in
    real(kind=WP)  ug,ustar,T_oc,S_oc,H_ML,t,ice_dt,ch,ce,ch_i,ce_i,fw,fwice,fwsnw,ehf
    real(kind=WP)  dhgrowth,dhsngrowth,dAgrowth,ahf,prec,subli,subli_i,rsf
    real(kind=WP)  rhow,show,rhice,shice,sh,snthick,thick,thact,lat
    real(kind=WP)  rh,rA,qhst,sn,hsntmp,o2ihf,evap
    real(kind=WP)  iflice, hflatow, hfsenow, hflwrdout, hfswrow, hflwrow, hfradow
    real(kind=WP)  lid_clo, geolon, geolat
#if defined (__seaice_tracers)
    real(kind=WP)  tr_in_ice, tr_flx_iceocn, sitr_from_freezing
    real(kind=WP)  growfac, meltpart
#endif /* (__seaice_tracers) */
    !___________________________________________________________________________
    logical      , pointer :: snowdist, new_iclasses
    integer      , pointer :: iclasses, open_water_albedo
    real(kind=WP), pointer :: hmin, Sice, Armin, cc, cl, con, consn, rhosno, rhoice, inv_rhowat, inv_rhosno, c_melt, h_cutoff
    real(kind=WP), pointer, dimension (:) :: hpdf
    snowdist          => ithermp%snowdist
    new_iclasses      => ithermp%new_iclasses
    iclasses          => ithermp%iclasses
    open_water_albedo => ithermp%open_water_albedo
    hmin       => ithermp%hmin
    Armin      => ithermp%Armin
    Sice       => ithermp%Sice
    cc         => ithermp%cc
    cl         => ithermp%cl
    con        => ithermp%con
    consn      => ithermp%consn
    iclasses   => ithermp%iclasses
    rhosno     => ithermp%rhosno
    rhoice     => ithermp%rhoice
    inv_rhowat => ithermp%inv_rhowat
    inv_rhosno => ithermp%inv_rhosno
    c_melt            => ithermp%c_melt
    h_cutoff          => ithermp%h_cutoff
    hpdf              => ithermp%hpdf
    
    !___________________________________________________________________________
    ! Store ice thickness at start of growth routine
    dhgrowth=h  	  

    ! determine h(i,j)/a(i,j) = actual ice thickness.
    ! if snow layer is present, add hsn weighted with quotient
    ! of conductivities of ice and snow, according to 0-layer approach
    ! of Semtner (1976).   	    
    ! thickness at the ice covered part
    snthick=hsn*(con/consn)/max(A,Armin)  ! Effective snow thickness
    thick=h/max(A,Armin)            ! Effective ice thickness
    if (snowdist) thick=snthick+thick   ! Effective ice and ice thickness

    ! Growth rate for ice in open ocean
    rhow=0.0_WP
    evap=0.0_WP
    call obudget(ithermp, qa,fsh,flo,T_oc,ug,ta,ch,ce,geolon, geolat, rhow, evap, &
                 hflatow, hfsenow, hflwrdout, hfswrow, hflwrow, hfradow) 
    hflatow  = hflatow  *(1.0_WP-A)   ! latent heatflux 
    hfsenow  = hfsenow  *(1.0_WP-A)   ! sensible heatflux 
    hfradow  = hfradow  *(1.0_WP-A)   ! total radiation hfswrow+hflwrow+hflwrdout
    hfswrow  = hfswrow  *(1.0_WP-A)   ! incoming shortwave radiation
    hflwrow  = hflwrow  *(1.0_WP-A)   ! incoming longwave radiation
    hflwrdout= hflwrdout*(1.0_WP-A)   ! outgoing long wave radiation 
    
    ! add heat loss at open ocean due to melting snow fall
    !rhow=rhow+snow*1000.0/rhoice !qiang
    ! ice_dt and (1-A) will be multiplied afterwards

    ! growth rate of ice in ice covered part
    ! following Hibler 1984
    ! assuming ice thickness has an euqal, 7-level distribution from zero to two times h 
    rhice=0.0_WP                      
    subli=0.0_WP
    if (thick.gt.hmin) then
        do k=1,iclasses
            thact = real((2*k-1),WP)*thick/real(iclasses,WP) ! Thicknesses of actual ice class
            if(new_iclasses) thact=h_cutoff/2.*thact       ! h_cutoff is variable (originally hcutoff was 2*h => factor 2 singles out)
            if(.not. snowdist) thact=thact+snthick         ! if snowdist=.true. snow depth is the same on every ice class
            call budget(ithermp, thact, hsn,t,Ta,qa,fsh,flo,ug,S_oc,ch_i,ce_i,shice,subli_i) 
            !Thick ice K-class growth rate
            if(new_iclasses) then
                rhice=rhice+shice*hpdf(k)
                subli=subli+subli_i*hpdf(k)
             else
                rhice=rhice+shice
                subli=subli+subli_i
             end if
        end do
        if(.not. new_iclasses) then
            rhice=rhice/real(iclasses,WP)      	! Add to average heat flux
            subli=subli/real(iclasses,WP)
        end if
    end if
    
    ! Convert growth rates [m ice/sec] into growth per time step DT.
    rhow=rhow*ice_dt
    rhice=rhice*ice_dt

    ! Multiply ice growth of open water and ice
    ! with the corresponding areal fractions of grid cell
    show =rhow*(1.0_WP-A)
    shice=rhice*A
    sh   =show+shice

    ! Store atmospheric heat flux, average over grid cell [W/m**2]
    ahf=-cl*sh/ice_dt   

    ! precipitation (into the ocean)
    prec=rain+runo+snow*(1.0_WP-A)  	        ! m water/s

    ! snow fall above ice
    hsn=hsn+snow*ice_dt*A*1000.0_WP*inv_rhosno	! Add snow fall to temporary snow thickness    !!!
    dhsngrowth=hsn   		        ! Store snow thickness after snow fall 

    evap=evap*(1.0_WP-A)    		! m water/s
    subli=subli*A

    ! If there is atmospheric melting, first melt any snow that is present.
    ! Atmospheric heat flux available for melting
    ! sh = MINUS atm. heat flux / specific latent heat of sea ice
    ! Note: (sh<0) for melting, (sh>0) for freezing
    hsntmp= -min(sh,0.0_WP)*rhoice*inv_rhosno

    ! hsntmp is the decrease in snow thickness due to atmospheric melting
    ! [m/DT]. Do not melt more snow than available
    hsntmp=min(hsntmp,hsn)
    hsn=hsn-hsntmp  ! Update snow thickness after atmospheric snow melt

    ! Negative atmospheric heat flux left after melting of snow
    ! Note: (sh<0) and (hsntmp>0) for melting conditions
    ! hsntmp=0 for non-snow-melting conditions
    rh=sh+hsntmp*rhosno/rhoice
    h=max(h,0.0_WP)

    ! Compute heat content qhst of mixed layer - sea ice system
    !
    ! Total heat content is the sum of
    !	h	ice thickness after calculation of dynamic effects
    !	178418rh	change in ice thickness due to atmospheric forcing
    ! and heat available in mixed layer, with
    !	T_oc	temperature of ocean surface layer
    !	Tfrez	freezing point of sea water
    !	H_ML	thickness of uppermost layer
    !
    !RT:
    ! There are three possibilities to do this.
    ! 1.: Assume an instantaneous adjustment of mixed layer heat content.
    !     Any heat available is then instantaneously used to melt ice.
    !     (so-called ice-bath approach)
    !     This is what used to be used in the Lemke sea ice-mixed layer model.
    ! rh=rh-(T_oc-TFrez(S_oc))*H_ML*cc/cl
    ! qhst=h+rh 
    !
    ! 2.: Parameterize the ocean-to-ice heat flux (o2ihf)
    !     as a function of temperature difference. For a first step 
    !     we can assume a constant exchange coefficient gamma_t:
    ! o2ihf= (T_oc-TFrez(S_oc))*gamma_t*cc*A     &
    !        +(T_oc-Tfrez(S_oc))*H_ML/ice_dt*cc*(1.0-A) ! [W/m2]
    ! rh=rh-o2ihf*ice_dt/cl
    ! qhst=h+rh		                      	! [m]
    !
    ! 3.  Parameterize the ocean-to-ice heat flux (o2ihf)
    !     as a function of temperature difference and the
    !     friction velocity:
    o2ihf= (T_oc-TFrez(S_oc))*0.006_WP*ustar*cc*A  &
        +(T_oc-Tfrez(S_oc))*H_ML/ice_dt*cc*(1.0_WP-A)  	! [W/m2]
    rh=rh-o2ihf*ice_dt/cl
    qhst=h+rh		              		! [m]

    ! Melt snow if there is any ML heat content left (qhst<0).
    ! This may be the case if advection moves ice (with snow) to regions
    ! with a warm mixed layer.
    sn=hsn+min(qhst,0.0_WP)*rhoice*inv_rhosno

    ! New temporary snow thickness must not be negative:
    sn=max(sn,0.0_WP)

    ! Update snow and ice depth
    hsn=sn
    h=max(qhst,0.0_WP)
    if (h.lt.1E-6_WP) h=0._WP        ! Avoid very small ice thicknesses

    ! heat and fresh water fluxes
    dhgrowth=h-dhgrowth        ! Change in ice thickness due to thermodynamic effects
    dhsngrowth=hsn-dhsngrowth  ! Change in snow thickness due to thermodynamic melting

    ! (without snow fall). This is a negative value (MINUS snow melt)

#if defined (__seaice_tracers)
    ! formulation from MITgcm
    growfac = 1.0_WP
    meltpart = 0.0_WP
    if (dhgrowth.gt.0.0_WP) growfac = (h - dhgrowth) / h  ! h=0 cannot happen, since dhgrowth>0
    if (dhgrowth.lt.0.0_WP) meltpart = -dhgrowth
    ! new ice mixes in; melting leaves concentration unchanged
    tr_in_ice = tr_in_ice * growfac + sitr_from_freezing * (1.0_WP - growfac)
    ! tracer flux ice -> ocean: melting minus freezing
    tr_flx_iceocn = tr_flx_iceocn + meltpart * tr_in_ice &
       - sitr_from_freezing * (1.0_WP - growfac) * h
    tr_flx_iceocn = tr_flx_iceocn / ice_dt  ! Conversion: 'per time step' -> 'per second'
#endif /* (__seaice_tracers) */

    dhgrowth=dhgrowth/ice_dt       ! Conversion: 'per time step' -> 'per second'
    dhsngrowth=dhsngrowth/ice_dt   ! Conversion: 'per time step' -> 'per second'
    ! (radiation+turbulent) + freezing(-melting) sea-ice&snow 

    ehf = ahf + cl*(dhgrowth+(rhosno/rhoice)*dhsngrowth)
        
    ! (prec+runoff)+evap - freezing(+melting) ice&snow
    if (.not. use_virt_salt) then
        fwice = - dhgrowth*rhoice*inv_rhowat
        fwsnw = - dhsngrowth*rhosno*inv_rhowat
        fw= prec + evap + fwice + fwsnw
        rsf= fwice*Sice
    else
        fwice = - dhgrowth*rhoice*inv_rhowat*(rsss-Sice)/rsss
        fwsnw = - dhsngrowth*rhosno*inv_rhowat  
        fw= prec + evap + fwice + fwsnw
        rsf = 0.0_WP
    end if
    
    ! Changes in compactnesses (equation 16 of Hibler 1979)
    rh=-min(h,-rh)   ! Make sure we do not try to melt more ice than is available
    rA= rhow - o2ihf*ice_dt/cl !Qiang: it was -(T_oc-TFrez(S_oc))*H_ML*cc/cl, changed in June 2010
    !rA= rhow - (T_oc-TFrez(S_oc))*H_ML*cc/cl*(1.0-A)
    Aold = A
    A=A + c_melt*min(rh,0.0_WP)*A/max(h,hmin) + max(rA,0.0_WP)*(1._WP-A)/lid_clo  !/h0   
    !meaning:           melting                         freezing
    
    A=min(A,h*1.e6_WP)     ! A -> 0 for h -> 0
    A=min(max(A,0.0_WP),1._WP) ! A >= 0, A <= 1
    dAgrowth = (A-Aold)/ice_dt
    
    
    ! Flooding (snow to ice conversion)
    iflice=h
    call flooding(ithermp, h, hsn)     
    iflice=(h-iflice)/ice_dt
    
    ! to maintain salt conservation for the current model version
    !(a way to avoid producing net salt from snow-type-ice) 
    if (.not. use_virt_salt) then
        rsf=rsf-iflice*rhoice*inv_rhowat*Sice
    else
        fw=fw+iflice*rhoice*inv_rhowat*Sice/rsss
    end if
    
    evap=evap+subli
    
end subroutine therm_ice
!
!
!_______________________________________________________________________________
subroutine budget (ithermp, hice,hsn,t,ta,qa,fsh,flo,ug,S_oc,ch_i,ce_i,fh,subli)
    ! Thick ice growth rate [m ice/sec]
    !
    ! INPUT:
    ! hice - actual ice thickness [m]
    ! hsn - snow thickness, used for albedo parameterization [m]
    ! t - temperature of snow/ice surface [C]
    ! ta - air temperature [C]
    ! qa - specific humidity [Kg/Kg]
    ! fsh - shortwave radiation [W/m**2]
    ! flo - longwave radiation  [W/m**2]
    ! ug - wind speed [m/sec]
    ! S_oc - ocean salinity for the temperature of the ice base calculation [ppt]
    ! ch_i - transfer coefficient for sensible heat (for ice)
    ! ce_i - transfer coefficient for evaporation   (for ice) 
    !
    ! OUTPUT: fh - growth rate
    !
    ! qiang: The formular for saturated humidity was modified according to Large/Yeager2004
    ! to allow direct comparison with the CORE results (Griffies et al. 2009). The new
    ! formular does not require sea level pressure.
    ! A similar change was also made for the obudget routine.
    ! It was found through experiments that the results are quite similar to that from the
    ! original code, and the simulated ice volume is only slightly larger after modification. 
    implicit none
    type(t_ice_thermo), intent(in), target :: ithermp
    integer iter, imax      ! Number of iterations
    real(kind=WP)  hice,hsn,t,ta,qa,fsh,flo,ug,S_oc,ch_i,ce_i,fh
    real(kind=WP)  hfsen,hfrad,hflat,hftot,subli         
    real(kind=WP)  alb             ! Albedo of sea ice
    real(kind=WP)  q1, q2	  ! coefficients for saturated specific humidity
    real(kind=WP)  A1,A2,A3,B,C, d1, d2, d3   
    !___________________________________________________________________________
    real(kind=WP), pointer :: boltzmann, emiss_ice, tmelt, cl, clhi, con, cpair, &
                              inv_rhowat, inv_rhoair, rhoair, albim, albi, albsn, albsnm
    boltzmann  => ithermp%boltzmann
    emiss_ice  => ithermp%emiss_ice
    tmelt      => ithermp%tmelt
    cl         => ithermp%cl
    clhi       => ithermp%clhi
    con        => ithermp%con
    cpair      => ithermp%cpair
    inv_rhowat => ithermp%inv_rhowat
    inv_rhoair => ithermp%inv_rhoair
    rhoair     => ithermp%rhoair
    albim      => ithermp%albim
    albi       => ithermp%albi
    albsn      => ithermp%albsn
    albsnm     => ithermp%albsnm
    
    !___________________________________________________________________________
    q1   = 11637800.0_WP
    q2   = -5897.8_WP
    imax = 5
    
    !___________________________________________________________________________
    ! set albedo
    ! ice and snow, freezing and melting conditions are distinguished.
    if (t<0.0_WP) then ! --> freezing condition    
        if (hsn.gt.0.0_WP) then ! --> snow cover present  
            alb=albsn         
        else                    ! --> no snow cover       
            alb=albi      
        endif
    else               ! --> melting condition     
        if (hsn.gt.0.0_WP) then ! --> snow cover present  
            alb=albsnm	    
        else                    ! --> no snow cover       
            alb=albim
        endif
    endif

    !___________________________________________________________________________
    d1=rhoair*cpair*Ch_i
    d2=rhoair*Ce_i
    d3=d2*clhi

    ! total incoming atmospheric heat flux
    A1=(1.0_WP-alb)*fsh + flo + d1*ug*ta + d3*ug*qa   ! in LY2004 emiss is multiplied wiht flo
    ! NEWTON-RHAPSON TO GET TEMPERATURE AT THE TOP OF THE ICE LAYER

    do iter=1,imax
        B=q1*inv_rhoair*exp(q2/(t+tmelt))       ! (saturated) specific humidity over ice
        A2=-d1*ug*t-d3*ug*B &
            -emiss_ice*boltzmann*((t+tmelt)**4) ! sensible and latent heat,and outward radiation
        A3=-d3*ug*B*q2/((t+tmelt)**2)           ! gradient coefficient for the latent heat part
        C=con/hice                              ! gradient coefficient for downward heat conductivity
        A3=A3+C+d1*ug &                         ! gradient coefficient for sensible heat and radiation 
            +4.0_WP*emiss_ice*boltzmann*((t+tmelt)**3)    
        C=C*(TFrez(S_oc)-t)                     ! downward conductivity term
        
        t=t+(A1+A2+C)/A3                        ! NEW ICE TEMPERATURE AS THE SUM OF ALL COMPONENTS
    end do
    t=min(0.0_WP,t)
    
    !___________________________________________________________________________
    ! heat fluxes [W/m**2]:
    hfrad= (1.0_WP-alb)*fsh &               ! absorbed short wave radiation
        +flo &                              ! long wave radiation coming in  ! in LY2004 emiss is multiplied
        -emiss_ice*boltzmann*((t+tmelt)**4) ! long wave radiation going out

    hfsen=d1*ug*(ta-t)                    ! sensible heat 
    subli=d2*ug*(qa-B)                    ! sublimation
    hflat=clhi*subli                      ! latent heat

    hftot=hfrad+hfsen+hflat               ! total heat

    fh= -hftot/cl                         ! growth rate [m ice/sec]
                                          ! +: ML gains energy, ice melts
                                          ! -: ML loses energy, ice grows
    subli=subli*inv_rhowat                ! negative upward

    return
end subroutine budget
!
!
!_______________________________________________________________________________
subroutine obudget (ithermp, qa,fsh,flo,t,ug,ta,ch,ce,geolon, geolat, fh, evap, & 
                    hflatow, hfsenow, hflwrdout, hfswrow, hflwrow, hfradow)  
    ! Ice growth rate for open ocean [m ice/sec]
    !
    ! INPUT:
    ! t - temperature of open water [C]
    ! fsh - shortwave radiation
    ! flo - longwave radiation
    ! ta - air temperature [C]
    ! qa  - specific humidity             
    ! ug - wind speed [m/sec]
    ! ch - transfer coefficient for sensible heat
    ! ce - transfer coefficient for evaporation
    ! geolon - geographical longitude
    ! geolat - geographical latitude
    !
    ! OUTPUT: fh - growth rate
    !         evap - evaporation
    implicit none
    type(t_ice_thermo), intent(in), target :: ithermp
    real(kind=WP) qa,t,ta,fsh,flo,ug,ch,ce,fh,evap
    real(kind=WP) hfsenow, hfswrow, hflwrow, hfradow, hflatow, hftotow, hflwrdout,b
    real(kind=WP) q1, q2 		! coefficients for saturated specific humidity
    real(kind=WP) c1, c4, c5, geolon, geolat
    logical :: standard_saturation_shum_formula = .true.
    integer :: ii
    !___________________________________________________________________________
    integer, pointer :: open_water_albedo
    real(kind=WP), pointer :: boltzmann, emiss_wat, inv_rhowat, inv_rhoair, rhoair, &
                              tmelt, cl, clhw, cpair
    real(kind=WP)          :: albw
    boltzmann  => ithermp%boltzmann
    emiss_wat  => ithermp%emiss_wat
    inv_rhowat => ithermp%inv_rhowat
    inv_rhoair => ithermp%inv_rhoair
    rhoair     => ithermp%rhoair
    tmelt      => ithermp%tmelt
    cl         => ithermp%cl
    clhw       => ithermp%clhw
    cpair      => ithermp%cpair
    open_water_albedo => ithermp%open_water_albedo
    
    !___________________________________________________________________________
    c1 = 3.8e-3_WP    
    c4 = 17.27_WP
    c5 = 237.3_WP
    q1 = 640380._WP
    q2 = -5107.4_WP
    ! open water albedo of this vertex, kept local: ithermp is shared by all
    ! vertices and threads
    albw = open_water_albedo_at(ithermp, geolon, geolat)

    ! (saturated) surface specific humidity
    if(standard_saturation_shum_formula) then
        b=c1*exp(c4*t/(t+c5))                      ! a standard one
    else
        b=0.98_WP*q1*inv_rhoair*exp(q2/(t+tmelt)) 	! LY2004 NCAR version 
    end if
    
    ! radiation heat fluxe [W/m**2]:
    hfswrow  = (1.0_WP-albw)*fsh
    hflwrow  = flo             	                        ! long wave radiation coming in !put emiss/check
    hflwrdout= -emiss_wat*boltzmann*((t+tmelt)**4) ! long wave radiation going out !in LY2004 emiss=1
    hfradow  = hfswrow + hflwrow + hflwrdout

    ! sensible heat fluxe [W/m**2]:
    hfsenow  = rhoair*cpair*ch*ug*(ta-t)             ! sensible heat 
    
    ! latent heat fluxe [W/m**2]:
    evap     = rhoair*ce*ug*(qa-b)  ! evaporation kg/m2/s
    hflatow  = clhw*evap                             ! latent heat W/m2

    ! total heat fluxe [W/m**2]:
    hftotow  = hfradow+hfsenow+hflatow               ! total heat W/m2
    
    fh= -hftotow/cl                             	! growth rate [m ice/sec]
    !                                           	+: ML gains energy, ice melts
    !                                           	-: ML loses energy, ice grows
    evap=evap*inv_rhowat 	 			! evaporation rate [m water/s],negative up !!!

    return
end subroutine obudget
!
!
!_______________________________________________________________________________
subroutine flooding (ithermp, h, hsn)
    type(t_ice_thermo), intent(in), target :: ithermp
    real(kind=WP) h,hsn,hdraft,hflood
    !___________________________________________________________________________
    real(kind=WP), pointer :: inv_rhowat, inv_rhosno, rhoice, rhosno
    inv_rhowat => ithermp%inv_rhowat
    inv_rhosno => ithermp%inv_rhosno
    rhoice     => ithermp%rhoice
    rhosno     => ithermp%rhosno

    !___________________________________________________________________________
    hdraft=(rhosno*hsn+h*rhoice)*inv_rhowat ! Archimedes: displaced water
    hflood=hdraft-min(hdraft,h)         ! Increase in mean ice thickness due to flooding
    h=h+hflood                          ! Add converted snow to ice volume
    hsn=hsn-hflood*rhoice*inv_rhosno        ! Subtract snow from snow layer

    !RT   This is what all AWI sea ice models do, but
    !RT   I wonder whether it really is correct for the heat budget.
    !RT   I suggest we initially keep it to allow for a comparison with BRIOS results
    !RT   and rethink it at a later stage.

    return
end subroutine flooding
!
!
!_______________________________________________________________________________
function TFrez(S)
    !$ACC ROUTINE SEQ
    ! Nonlinear correlation for the water freezing temperature.
    ! Millero (1978) - UNESCO. Reference - See A. Gill, 1982.
    implicit none
    real(kind=WP) :: S, TFrez

    TFrez= -0.0575_WP*S+1.7105e-3_WP *sqrt(S**3)-2.155e-4_WP *S*S

end function TFrez


! Open water albedo at one vertex: the namelist value albw, or a value that
! depends on the solar zenith angle if open_water_albedo>0. Used for the surface
! heat flux (obudget) and for the shortwave penetration (cal_shortwave_rad), which
! have to agree.
function open_water_albedo_at(ithermp, geolon, geolat) result(alb)
    type(t_ice_thermo), intent(in) :: ithermp
    real(kind=WP)     , intent(in) :: geolon, geolat   ! geographical coordinates [rad]
    real(kind=WP)                  :: alb, coszen
    alb = ithermp%albw
    if (ithermp%open_water_albedo > 0) then
        coszen = compute_solar_zenith_angle(daynew, timenew/3600., geolon, geolat)
        if (ithermp%open_water_albedo > 1) then
            alb = albw_briegleb(coszen)
        else
            alb = albw_taylor(coszen)
        end if
    end if
end function open_water_albedo_at
!
!
!_______________________________________________________________________________
function compute_solar_zenith_angle(day_of_year, hour_utc, longitude, latitude) result(cos_zenith)
    !-----------------------------------------------------------------------
    ! Purpose: Compute the cosine of the solar zenith angle given the day of the year,
    !          time in UTC, and geographic coordinates.
    !
    ! Inputs:
    !   - day_of_year: Integer, day of the year (1 to 365 or 366)
    !   - hour_utc: Real, time in UTC (decimal hours)
    !   - longitude: Real, longitude in radians
    !   - latitude: Real, latitude in radians
    !
    ! Output:
    !   - cos_zenith: Real, cosine of the solar zenith angle
    !
    ! Notes:
    !   - Based on standard solar position calculations
    !   - Uses an approximation for solar declination
    !
    ! Written for Apache 2.0 licensed projects.
    !-----------------------------------------------------------------------


    implicit none

    ! Input variables
    integer, intent(in)        :: day_of_year
    real(kind=WP), intent(in)  :: hour_utc
    real(kind=WP), intent(in)  :: longitude, latitude

    ! Output variable
    real(kind=WP)              :: cos_zenith

    ! Constants
    real(kind=WP), parameter   :: DEG_TO_RAD = PI / 180.0_WP
    real(kind=WP), parameter   :: RAD_TO_DEG = 180.0_WP / PI
    real(kind=WP), parameter   :: DAYS_PER_YEAR = 365.25_WP

    ! Computed values
    real(kind=WP)              :: solar_declination, hour_angle
    real(kind=WP)              :: solar_fraction

    ! Compute solar position parameters
    solar_fraction = 2.0_WP * PI * day_of_year / DAYS_PER_YEAR

    ! Approximate solar declination using Fourier terms
    solar_declination = 0.006918_WP - 0.399912_WP * cos(solar_fraction) &
                      + 0.070257_WP * sin(solar_fraction) &
                      - 0.006758_WP * cos(2.0_WP * solar_fraction) &
                      + 0.000907_WP * sin(2.0_WP * solar_fraction) &
                      - 0.002697_WP * cos(3.0_WP * solar_fraction) &
                      + 0.001480_WP * sin(3.0_WP * solar_fraction)

    ! Compute hour angle (relative to noon, converted to radians)
    hour_angle = (hour_utc - 12.0_WP) * 15.0_WP * DEG_TO_RAD + longitude

    ! Compute cosine of the solar zenith angle
    cos_zenith = sin(latitude) * sin(solar_declination) &
               + cos(latitude) * cos(solar_declination) * cos(hour_angle)

    ! Ensure cosine is non-negative (no below-horizon values)
    if (cos_zenith < 0.0_WP) cos_zenith = 0.0_WP

    return
end function compute_solar_zenith_angle

  
  function albw_taylor(coszen)
    !     purpose:  zenith depending open water albedo
    !     method:   taylor et al. (1996)
    !     author:   frank kauker
    !     date:     26. april 2017
    implicit none
  
    real(kind=WP), intent(in)  :: coszen
    real(kind=WP) :: albw_taylor
  
    albw_taylor = 0.037_WP/(1.1_WP * coszen**1.4_WP + 0.15_WP)
  
    return
  end function albw_taylor
  
  function albw_briegleb(coszen)
    !     purpose:  zenith depending open water albedo
    !     method:   briegleb et al. (1986)
    !     author:   frank kauker
    !     date:     26. april 2017
    
    implicit none
  
    real(kind=WP), intent(in)  :: coszen
    real(kind=WP)              :: albw_briegleb
  
    albw_briegleb = 0.026_WP/(1.1_WP * coszen**1.7_WP + 0.065_WP) + 0.15_WP * (coszen-1._WP)**2 * (coszen-0.5_WP)
  
    return
  end function albw_briegleb
  !
!
!
!_______________________________________________________________________________
#ifdef ENABLE_OPENACC
!
!
!_______________________________________________________________________________
! configurations thermodynamics_acc covers: constant open-water albedo, no observed thickness distribution
logical function thermo_device_ok(ice)
    type(t_ice), intent(in) :: ice
#if defined (__seaice_tracers)
    ! thermodynamics_acc has no sea-ice tracer: use host thermodynamics
    thermo_device_ok = .false.
#else
    thermo_device_ok = ice%thermo%open_water_albedo == 0 .and. .not. ice%thermo%new_iclasses
#endif /* (__seaice_tracers) */
end function thermo_device_ok
!
!
!_______________________________________________________________________________
! budget for the device: the parameters of ice%thermo passed as scalars
subroutine budget_acc(hice,hsn,t,ta,qa,fsh,flo,ug,S_oc,ch_i,ce_i,fh,subli, &
                      boltzmann, emiss_ice, tmelt, cl, clhi, con, cpair, inv_rhowat, inv_rhoair, rhoair, &
                      albim, albi, albsn, albsnm)
    !$ACC ROUTINE SEQ
    implicit none
    real(kind=WP), intent(in)    :: hice,hsn,ta,qa,fsh,flo,ug,S_oc,ch_i,ce_i
    real(kind=WP), intent(inout) :: t
    real(kind=WP), intent(out)   :: fh, subli
    real(kind=WP), intent(in)    :: boltzmann, emiss_ice, tmelt, cl, clhi, con, cpair, inv_rhowat, inv_rhoair, rhoair, &
                                    albim, albi, albsn, albsnm
    integer        :: iter, imax
    real(kind=WP)  :: hfsen,hfrad,hflat,hftot,alb,q1,q2,A1,A2,A3,B,C,d1,d2,d3
    q1   = 11637800.0_WP
    q2   = -5897.8_WP
    imax = 5
    if (t<0.0_WP) then
        if (hsn.gt.0.0_WP) then
            alb=albsn
        else
            alb=albi
        endif
    else
        if (hsn.gt.0.0_WP) then
            alb=albsnm
        else
            alb=albim
        endif
    endif
    d1=rhoair*cpair*Ch_i
    d2=rhoair*Ce_i
    d3=d2*clhi
    A1=(1.0_WP-alb)*fsh + flo + d1*ug*ta + d3*ug*qa
    do iter=1,imax
        B=q1*inv_rhoair*exp(q2/(t+tmelt))
        A2=-d1*ug*t-d3*ug*B &
            -emiss_ice*boltzmann*((t+tmelt)**4)
        A3=-d3*ug*B*q2/((t+tmelt)**2)
        C=con/hice
        A3=A3+C+d1*ug &
            +4.0_WP*emiss_ice*boltzmann*((t+tmelt)**3)
        C=C*(TFrez(S_oc)-t)
        t=t+(A1+A2+C)/A3
    end do
    t=min(0.0_WP,t)
    hfrad= (1.0_WP-alb)*fsh &
        +flo &
        -emiss_ice*boltzmann*((t+tmelt)**4)
    hfsen=d1*ug*(ta-t)
    subli=d2*ug*(qa-B)
    hflat=clhi*subli
    hftot=hfrad+hfsen+hflat
    fh= -hftot/cl
    subli=subli*inv_rhowat
end subroutine budget_acc
!
!
!_______________________________________________________________________________
! thermodynamics on the device (thermo_device_ok): the same per-node computation as thermodynamics,
! therm_ice, obudget and flooding; forcing and ice state are uploaded, the results brought back.
subroutine thermodynamics_acc(ice, partit, mesh)
    implicit none
    type(t_ice)   , intent(inout), target :: ice
    type(t_mesh)  , intent(in)   , target :: mesh
    type(t_partit), intent(inout), target :: partit
    integer        :: i, k, nod_size, myDim_nod2D, iclasses
    real(kind=WP)  :: h,hsn,A,fsh,flo,Ta,qa,rain,snow,runo,rsss,rsf,evap_in
    real(kind=WP)  :: ug,ustar,T_oc,S_oc,h_ml,t,ch,ce,ch_i,ce_i,fw,fwice,fwsnw,ehf,evap
    real(kind=WP)  :: ithdgr, ithdgrsn, ithdgra, iflice, hflatow, hfsenow, hflwrdout, subli, hfswrow, hflwrow, hfradow
    real(kind=WP)  :: lid_clo, o2ihf, Aold, dhgrowth, dhsngrowth, dAgrowth, ahf, prec, subli_i
    real(kind=WP)  :: rhow, show, rhice, shice, sh, snthick, thick, thact, rh, rA, qhst, sn, hsntmp
    real(kind=WP)  :: b, hftotow, hdraft, hflood
    real(kind=WP)  :: hmin, Sice, Armin, cc, cl, con, consn, rhosno, rhoice, inv_rhowat, inv_rhosno, c_melt
    real(kind=WP)  :: boltzmann, emiss_ice, emiss_wat, tmelt, clhi, clhw, cpair, inv_rhoair, rhoair
    real(kind=WP)  :: albim, albi, albsn, albsnm, albw, h0, h0_s, ice_dt, cd_oce_ice, l_ref_sss
    logical        :: snowdist, l_virt_salt, l_ref_local, l_l_snow
    real(kind=WP), parameter :: c1 = 3.8e-3_WP, c4 = 17.27_WP, c5 = 237.3_WP
    real(kind=WP), dimension(:)  , pointer :: u_ice, v_ice, a_ice, m_ice, m_snow, a_ice_old, m_ice_old, m_snow_old
    real(kind=WP), dimension(:)  , pointer :: thdgr, thdgrsn, thdgra, thdgr_old, t_skin, ustar_aux
    real(kind=WP), dimension(:)  , pointer :: S_oc_array, T_oc_array, u_w, v_w, fresh_wa_flux, net_heat_flux

    myDim_nod2D = partit%myDim_nod2D
    nod_size    = partit%myDim_nod2D+partit%eDim_nod2D
    u_ice         => ice%uice(:)
    v_ice         => ice%vice(:)
    a_ice         => ice%data(1)%values(:)
    m_ice         => ice%data(2)%values(:)
    m_snow        => ice%data(3)%values(:)
    a_ice_old     => ice%data(1)%values_old(:)
    m_ice_old     => ice%data(2)%values_old(:)
    m_snow_old    => ice%data(3)%values_old(:)
    thdgr         => ice%thermo%thdgr
    thdgrsn       => ice%thermo%thdgrsn
    thdgra        => ice%thermo%thdgra
    thdgr_old     => ice%thermo%thdgr_old
    t_skin        => ice%thermo%t_skin
    ustar_aux     => ice%thermo%ustar
    u_w           => ice%srfoce_u(:)
    v_w           => ice%srfoce_v(:)
    T_oc_array    => ice%srfoce_temp(:)
    S_oc_array    => ice%srfoce_salt(:)
    net_heat_flux => ice%flx_h(:)
    fresh_wa_flux => ice%flx_fw(:)
    ! parameters
    hmin=ice%thermo%hmin;  Sice=ice%thermo%Sice;  Armin=ice%thermo%Armin;  cc=ice%thermo%cc;  cl=ice%thermo%cl
    con=ice%thermo%con;  consn=ice%thermo%consn;  rhosno=ice%thermo%rhosno;  rhoice=ice%thermo%rhoice
    inv_rhowat=ice%thermo%inv_rhowat;  inv_rhosno=ice%thermo%inv_rhosno;  c_melt=ice%thermo%c_melt
    boltzmann=ice%thermo%boltzmann;  emiss_ice=ice%thermo%emiss_ice;  emiss_wat=ice%thermo%emiss_wat;  tmelt=ice%thermo%tmelt
    clhi=ice%thermo%clhi;  clhw=ice%thermo%clhw;  cpair=ice%thermo%cpair;  inv_rhoair=ice%thermo%inv_rhoair;  rhoair=ice%thermo%rhoair
    albim=ice%thermo%albim;  albi=ice%thermo%albi;  albsn=ice%thermo%albsn;  albsnm=ice%thermo%albsnm;  albw=ice%thermo%albw
    h0=ice%thermo%h0;  h0_s=ice%thermo%h0_s;  h_ml=ice%thermo%h_ml;  iclasses=ice%thermo%iclasses;  snowdist=ice%thermo%snowdist
    ice_dt=ice%ice_dt;  cd_oce_ice=ice%cd_oce_ice
    ch_i=Ch_atm_ice;  ce_i=Ce_atm_ice
    l_virt_salt=use_virt_salt;  l_ref_local=ref_sss_local;  l_ref_sss=ref_sss;  l_l_snow=l_snow

    if (.not. thermo_data_created) then
        !$ACC ENTER DATA CREATE(shortwave, longwave, tair, shum, prec_rain, prec_snow, evaporation, runoff, u_wind, v_wind) &
        !$ACC CREATE(ice_sublimation, flice, fw_ice, fw_snw, hf_Qlat, hf_Qsen, hf_Qradtot, hf_Qswr, hf_Qlwr, hf_Qlwrout) &
        !$ACC CREATE(real_salt_flux, ch_atm_oce_arr, ce_atm_oce_arr, u_ice, v_ice, a_ice, m_ice, m_snow, a_ice_old, m_ice_old, m_snow_old) &
        !$ACC CREATE(thdgr, thdgrsn, thdgra, thdgr_old, t_skin, ustar_aux, u_w, v_w, T_oc_array, S_oc_array, net_heat_flux, fresh_wa_flux) &
        !$ACC COPYIN(mesh%geo_coord_nod2D)
        thermo_data_created = .true.
    end if
    ! state and forcing of this step (computed or read on the host)
    !$ACC UPDATE DEVICE(shortwave, longwave, tair, shum, prec_rain, prec_snow, evaporation, runoff, u_wind, v_wind) &
    !$ACC DEVICE(ch_atm_oce_arr, ce_atm_oce_arr, u_ice, v_ice, a_ice, m_ice, m_snow, thdgr, t_skin, u_w, v_w, T_oc_array, S_oc_array)

    !$ACC PARALLEL LOOP GANG VECTOR DEFAULT(PRESENT) PRIVATE(ustar)
    do i=1, myDim_nod2D
        ustar=0.0_WP
        if(mesh%ulevels_nod2d(i)>1) cycle
        ustar=((u_ice(i)-u_w(i))**2 + (v_ice(i)-v_w(i))**2)
        ustar_aux(i)=sqrt(ustar*cd_oce_ice)
    end do
    !$ACC END PARALLEL LOOP
    call exchange_nod(ustar_aux, partit, luse_g2g=.true.)

    !$ACC PARALLEL LOOP GANG VECTOR DEFAULT(PRESENT) &
    !$ACC PRIVATE(k, h,hsn,A,fsh,flo,Ta,qa,rain,snow,runo,rsss,rsf,evap_in,ug,ustar,T_oc,S_oc,t,ch,ce,fw,fwice,fwsnw,ehf,evap) &
    !$ACC PRIVATE(ithdgr, ithdgrsn, ithdgra, iflice, hflatow, hfsenow, hflwrdout, subli, hfswrow, hflwrow, hfradow) &
    !$ACC PRIVATE(lid_clo, o2ihf, Aold, dhgrowth, dhsngrowth, dAgrowth, ahf, prec, subli_i) &
    !$ACC PRIVATE(rhow, show, rhice, shice, sh, snthick, thick, thact, rh, rA, qhst, sn, hsntmp, b, hftotow, hdraft, hflood)
    do i=1, nod_size
        if(mesh%ulevels_nod2d(i)>1) cycle
        rsss    = l_ref_sss
        h       = m_ice(i)
        hsn     = m_snow(i)
        A       = a_ice(i)
        fsh     = shortwave(i)
        flo     = longwave(i)
        Ta      = Tair(i)
        qa      = shum(i)
        if (.not. l_l_snow) then
            if (Ta>=0.0_WP) then
            rain=prec_rain(i)
            snow=0.0_WP
            else
            rain=0.0_WP
            snow=prec_rain(i)
            endif
            evap_in=evaporation(i)
        else
            rain = prec_rain(i)
            snow = prec_snow(i)
            evap_in=0.0_WP
        end if
        runo    = runoff(i)
        ug      = sqrt(u_wind(i)**2+v_wind(i)**2)
        ustar   = ustar_aux(i)
        T_oc    = T_oc_array(i)
        S_oc    = S_oc_array(i)
        if(l_ref_local) rsss = S_oc
        t       = t_skin(i)
        ch      = Ch_atm_oce_arr(i)
        ce      = Ce_atm_oce_arr(i)
        fw      = 0.0_WP
        fwice   = 0.0_WP
        fwsnw   = 0.0_WP
        ithdgra = 0.0_WP
        ehf     = 0.0_WP
        if (mesh%geo_coord_nod2D(2, i)>0) then
            lid_clo=h0
        else
            lid_clo=h0_s
        endif
        ! therm_ice
        dhgrowth=h
        snthick=hsn*(con/consn)/max(A,Armin)
        thick=h/max(A,Armin)
        if (snowdist) thick=snthick+thick
        rhow=0.0_WP
        evap=0.0_WP
        ! obudget (open_water_albedo = 0, standard saturation formula)
        b=c1*exp(c4*T_oc/(T_oc+c5))
        hfswrow  = (1.0_WP-albw)*fsh
        hflwrow  = flo
        hflwrdout= -emiss_wat*boltzmann*((T_oc+tmelt)**4)
        hfradow  = hfswrow + hflwrow + hflwrdout
        hfsenow  = rhoair*cpair*ch*ug*(ta-T_oc)
        evap     = rhoair*ce*ug*(qa-b)
        hflatow  = clhw*evap
        hftotow  = hfradow+hfsenow+hflatow
        rhow     = -hftotow/cl
        evap     = evap*inv_rhowat
        ! back in therm_ice
        hflatow  = hflatow  *(1.0_WP-A)
        hfsenow  = hfsenow  *(1.0_WP-A)
        hfradow  = hfradow  *(1.0_WP-A)
        hfswrow  = hfswrow  *(1.0_WP-A)
        hflwrow  = hflwrow  *(1.0_WP-A)
        hflwrdout= hflwrdout*(1.0_WP-A)
        rhice=0.0_WP
        subli=0.0_WP
        if (thick.gt.hmin) then
            do k=1,iclasses
                thact = real((2*k-1),WP)*thick/real(iclasses,WP)
                if(.not. snowdist) thact=thact+snthick
                call budget_acc(thact, hsn,t,Ta,qa,fsh,flo,ug,S_oc,ch_i,ce_i,shice,subli_i, &
                                boltzmann, emiss_ice, tmelt, cl, clhi, con, cpair, inv_rhowat, inv_rhoair, rhoair, &
                                albim, albi, albsn, albsnm)
                rhice=rhice+shice
                subli=subli+subli_i
            end do
            rhice=rhice/real(iclasses,WP)
            subli=subli/real(iclasses,WP)
        end if
        rhow=rhow*ice_dt
        rhice=rhice*ice_dt
        show =rhow*(1.0_WP-A)
        shice=rhice*A
        sh   =show+shice
        ahf=-cl*sh/ice_dt
        prec=rain+runo+snow*(1.0_WP-A)
        hsn=hsn+snow*ice_dt*A*1000.0_WP*inv_rhosno
        dhsngrowth=hsn
        evap=evap*(1.0_WP-A)
        subli=subli*A
        hsntmp= -min(sh,0.0_WP)*rhoice*inv_rhosno
        hsntmp=min(hsntmp,hsn)
        hsn=hsn-hsntmp
        rh=sh+hsntmp*rhosno/rhoice
        h=max(h,0.0_WP)
        o2ihf= (T_oc-TFrez(S_oc))*0.006_WP*ustar*cc*A  &
            +(T_oc-Tfrez(S_oc))*H_ML/ice_dt*cc*(1.0_WP-A)
        rh=rh-o2ihf*ice_dt/cl
        qhst=h+rh
        sn=hsn+min(qhst,0.0_WP)*rhoice*inv_rhosno
        sn=max(sn,0.0_WP)
        hsn=sn
        h=max(qhst,0.0_WP)
        if (h.lt.1E-6_WP) h=0._WP
        dhgrowth=h-dhgrowth
        dhsngrowth=hsn-dhsngrowth
        dhgrowth=dhgrowth/ice_dt
        dhsngrowth=dhsngrowth/ice_dt
        ehf = ahf + cl*(dhgrowth+(rhosno/rhoice)*dhsngrowth)
        if (.not. l_virt_salt) then
            fwice = - dhgrowth*rhoice*inv_rhowat
            fwsnw = - dhsngrowth*rhosno*inv_rhowat
            fw= prec + evap + fwice + fwsnw
            rsf= fwice*Sice
        else
            fwice = - dhgrowth*rhoice*inv_rhowat*(rsss-Sice)/rsss
            fwsnw = - dhsngrowth*rhosno*inv_rhowat
            fw= prec + evap + fwice + fwsnw
            rsf = 0.0_WP
        end if
        rh=-min(h,-rh)
        rA= rhow - o2ihf*ice_dt/cl
        Aold = A
        A=A + c_melt*min(rh,0.0_WP)*A/max(h,hmin) + max(rA,0.0_WP)*(1._WP-A)/lid_clo
        A=min(A,h*1.e6_WP)
        A=min(max(A,0.0_WP),1._WP)
        dAgrowth = (A-Aold)/ice_dt
        iflice=h
        ! flooding
        hdraft=(rhosno*hsn+h*rhoice)*inv_rhowat
        hflood=hdraft-min(hdraft,h)
        h=h+hflood
        hsn=hsn-hflood*rhoice*inv_rhosno
        iflice=(h-iflice)/ice_dt
        if (.not. l_virt_salt) then
            rsf=rsf-iflice*rhoice*inv_rhowat*Sice
        else
            fw=fw+iflice*rhoice*inv_rhowat*Sice/rsss
        end if
        evap=evap+subli
        ithdgr   = dhgrowth
        ithdgrsn = dhsngrowth
        ithdgra  = dAgrowth
        ! back in thermodynamics
        m_ice_old(i)      = m_ice(i)
        m_snow_old(i)     = m_snow(i)
        a_ice_old(i)      = a_ice(i)
        thdgr_old(i)      = thdgr(i)
        m_ice(i)          = h
        m_snow(i)         = hsn
        a_ice(i)          = A
        t_skin(i)         = t
        fresh_wa_flux(i)  = fw
        net_heat_flux(i)  = ehf
        evaporation(i)    = evap
        ice_sublimation(i)= subli
        thdgr(i)          = ithdgr
        thdgrsn(i)        = ithdgrsn
        thdgra(i)         = ithdgrA
        flice(i)          = iflice
        fw_ice(i)         = - fwice
        fw_snw(i)         = - fwsnw
        hf_Qlat(i)        = - hflatow
        hf_Qsen(i)        = - hfsenow
        hf_Qradtot(i)     = - hfradow
        hf_Qswr(i)        = - hfswrow
        hf_Qlwr(i)        = - hflwrow
        hf_Qlwrout(i)     = - hflwrdout
        real_salt_flux(i) = rsf
        if (.not. l_l_snow) then
            prec_rain(i)     = rain
            prec_snow(i)     = snow
        end if
    end do
    !$ACC END PARALLEL LOOP
    !$ACC UPDATE HOST(m_ice, m_snow, a_ice, m_ice_old, m_snow_old, a_ice_old, thdgr_old, t_skin, fresh_wa_flux, net_heat_flux) &
    !$ACC HOST(evaporation, ice_sublimation, thdgr, thdgrsn, thdgra, flice, fw_ice, fw_snw, hf_Qlat, hf_Qsen, hf_Qradtot) &
    !$ACC HOST(hf_Qswr, hf_Qlwr, hf_Qlwrout, real_salt_flux, ustar_aux)
    if (.not. l_l_snow) then
        !$ACC UPDATE HOST(prec_rain, prec_snow)
    end if
end subroutine thermodynamics_acc
#endif
#endif /* #if !defined (__coupled) && !defined (__ifsinterface) */

end module ice_thermo_oce_module
