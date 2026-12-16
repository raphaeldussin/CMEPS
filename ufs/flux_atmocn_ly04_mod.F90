module flux_atmocn_ly04_mod
  !-------------------------------------------------------------------------------
  ! PURPOSE:
  !   Computes atmosphere-ocean surface fluxes over open ocean using the
  !   multi-level Large and Yeager (2004) bulk formulation ported from
  !   FMScoupler (ncar_ocean_fluxes_multilevel), allowing independent
  !   measurement heights for wind (zu), temperature (zt), and specific
  !   humidity (zq) (e.g., ERA5 10 m winds with 2 m temperature and humidity).
  !
  ! NOTES:
  !   o All output fluxes follow CMEPS convention (positive downward into ocean):
  !       net heat flux = net sw + lwup + lwdn + sen + lat
  !   o Surface saturation specific humidity qsat(Ts, psfc) is evaluated from
  !     the Goff-Gratch (1946) saturation vapor pressure over liquid water and
  !     surface pressure psfc (matching FMS fms_sat_vapor_pres_escomp), with
  !     optional 0.98 seawater salinity reduction (loc_raoult_sat_vap).
  !   o Atmospheric potential temperature uses surface pressure as reference
  !     (consistent with FMScoupler surface_flux_mod for surface forcing).
  !-------------------------------------------------------------------------------

  use ESMF,          only : ESMF_SUCCESS
  use ufs_kind_mod,  only : R8 => SHR_KIND_R8, IN => SHR_KIND_IN
  use ufs_const_mod, only : shr_const_rdair, shr_const_rwv
  use ufs_flux_mod,  only : flux_con_max_iter
  use ufs_flux_mod,  only : loc_cpdair, loc_cpvir, loc_karman, loc_g, loc_zvir
  use ufs_flux_mod,  only : loc_latvap, loc_stebol
  use ufs_flux_mod,  only : loc_raoult_sat_vap, loc_use_dry_cp

  implicit none

  private
  public :: flux_atmocn_ly04_multilevel

  real(R8), parameter :: d622 = shr_const_rdair / shr_const_rwv
  real(R8), parameter :: d378 = 1.0_R8 - d622

contains

  !=============================================================================
  subroutine flux_atmocn_ly04_multilevel(logunit, nMax, mask, &
       zu, zt, zq, ubot, vbot, qbot, tbot, psfc, ts, us, vs, spval, &
       sen, lat, lwup, taux, tauy, evap, tref, qref, duu10n, &
       ustar_sv, re_sv, ssq_sv, rc)

    !--- input arguments --------------------------------
    integer,     intent(in) :: logunit
    integer(IN), intent(in) :: nMax         ! data vector length
    integer(IN), intent(in) :: mask(nMax)   ! ocn domain mask: 0 <=> out of domain
    real(R8),    intent(in) :: zu           ! reference height for wind (m)
    real(R8),    intent(in) :: zt           ! reference height for temperature (m)
    real(R8),    intent(in) :: zq           ! reference height for specific humidity (m)
    real(R8),    intent(in) :: ubot(nMax)   ! atm zonal wind at height zu (m/s)
    real(R8),    intent(in) :: vbot(nMax)   ! atm meridional wind at height zu (m/s)
    real(R8),    intent(in) :: qbot(nMax)   ! atm specific humidity at height zq (kg/kg)
    real(R8),    intent(in) :: tbot(nMax)   ! atm temperature at height zt (K)
    real(R8),    intent(in) :: psfc(nMax)   ! surface pressure (Pa)
    real(R8),    intent(in) :: ts(nMax)     ! ocean surface temperature (K)
    real(R8),    intent(in) :: us(nMax)     ! ocean surface u-velocity (m/s)
    real(R8),    intent(in) :: vs(nMax)     ! ocean surface v-velocity (m/s)
    real(R8),    intent(in) :: spval        ! masked value

    !--- output arguments -------------------------------
    real(R8),    intent(out) :: sen(nMax)    ! sensible heat flux (W/m^2, positive down)
    real(R8),    intent(out) :: lat(nMax)    ! latent heat flux   (W/m^2, positive down)
    real(R8),    intent(out) :: lwup(nMax)   ! upward longwave    (W/m^2, negative = cooling)
    real(R8),    intent(out) :: taux(nMax)   ! zonal stress       (N/m^2, positive east into ocn)
    real(R8),    intent(out) :: tauy(nMax)   ! meridional stress  (N/m^2, positive north into ocn)
    real(R8),    intent(out) :: evap(nMax)   ! evaporative water flux (kg/m^2/s, negative = evap)
    real(R8),    intent(out) :: tref(nMax)   ! diag: 2m ref temperature (K)
    real(R8),    intent(out) :: qref(nMax)   ! diag: 2m ref specific humidity (kg/kg)
    real(R8),    intent(out) :: duu10n(nMax) ! diag: 10m neutral wind speed squared (m/s)^2
    real(R8),    intent(out), optional :: ustar_sv(nMax) ! diag: friction velocity (m/s)
    real(R8),    intent(out), optional :: re_sv(nMax)    ! diag: moisture transfer scale ce/sqrt(cd)
    real(R8),    intent(out), optional :: ssq_sv(nMax)   ! diag: sea surface humidity (kg/kg)
    integer,     intent(out) :: rc

    !--- local constants --------------------------------
    real(R8), parameter :: umin  = 0.5_R8  ! minimum wind speed floor (m/s)
    real(R8), parameter :: zref  = 10.0_R8 ! neutral drag coefficient reference height (m)
    real(R8), parameter :: ztref = 2.0_R8  ! diagnostic reference height for tref/qref (m)

    !--- local variables --------------------------------
    integer  :: n, kiter, n_itts
    real(R8) :: vmag, u_dif, v_dif
    real(R8) :: q_atm, tv_atm, rho, cp
    real(R8) :: es, ssq
    real(R8) :: u10, t10, q10, tv
    real(R8) :: cd_n10, cd_n10_rt, ce_n10, ch_n10, stab
    real(R8) :: cd, ch, ce, cd_rt
    real(R8) :: ustar, tstar, qstar, bstar
    real(R8) :: zeta_zu, zeta_zt, zeta_zq, zeta_2m
    real(R8) :: psi_m_zu, psi_h_zu, psi_h_zt, psi_h_zq, psi_h_2m
    real(R8) :: xx, ln_zu10, ln_ztzu, ln_zqzu, ln_2zu
    !---------------------------------------------------------------------------

    rc = ESMF_SUCCESS

    ! Avoid unused dummy argument warning
    if (.false.) write(logunit,*) nMax

    ! Multi-level height shifting requires at least 2 iterations so that
    ! T(zt)->T(zu) and Q(zq)->Q(zu) feed back into tstar, qstar, and bstar.
    n_itts = max(2, flux_con_max_iter)

    ln_zu10 = log(zu / zref)
    ln_ztzu = log(zt / zu)
    ln_zqzu = log(zq / zu)
    ln_2zu  = log(ztref / zu)

    do n = 1, nMax
       if (mask(n) /= 0) then

          !--- relative wind speed with 0.5 m/s floor ---
          u_dif = ubot(n) - us(n)
          v_dif = vbot(n) - vs(n)
          vmag  = max(umin, sqrt(u_dif * u_dif + v_dif * v_dif))

          !--- specific humidity guard and surface air density ---
          q_atm  = max(qbot(n), 0.0_R8)
          tv_atm = tbot(n) * (1.0_R8 + loc_zvir * q_atm)
          rho    = psfc(n) / (shr_const_rdair * tv_atm)

          !--- surface saturation specific humidity at Ts and psfc ---
          es  = esat_water_goff_gratch(ts(n))
          ssq = d622 * es / (psfc(n) - d378 * es)
          if (loc_raoult_sat_vap) ssq = 0.98_R8 * ssq

          !--- first guess: 10m neutral coefficients and unshifted T, Q ---
          u10 = vmag
          t10 = tbot(n)
          q10 = q_atm

          cd_n10    = (2.7_R8 / u10 + 0.142_R8 + 0.0764_R8 * u10) * 1.0e-3_R8 ! LY04 eq. 6a
          cd_n10_rt = sqrt(cd_n10)
          ce_n10    = 34.6_R8 * cd_n10_rt * 1.0e-3_R8                          ! LY04 eq. 6b
          stab      = 0.5_R8 + sign(0.5_R8, t10 - ts(n))
          ch_n10    = (18.0_R8 * stab + 32.7_R8 * (1.0_R8 - stab)) * cd_n10_rt * 1.0e-3_R8 ! LY04 eq. 6c

          cd = cd_n10
          ch = ch_n10
          ce = ce_n10

          !--- Monin-Obukhov multi-level iteration (FMScoupler ncar_ocean_fluxes_multilevel) ---
          do kiter = 1, n_itts
             tv    = t10 * (1.0_R8 + loc_zvir * q10)
             cd_rt = sqrt(cd)
             ustar = cd_rt * vmag                                              ! LY04 eq. 7a
             tstar = (ch / cd_rt) * (t10 - ts(n))                              ! LY04 eq. 7b
             qstar = (ce / cd_rt) * (q10 - ssq)                                ! LY04 eq. 7c
             bstar = loc_g * (tstar / tv + qstar / (q10 + 1.0_R8 / loc_zvir))

             ! Stability parameters at each measurement height (LY04 eq. 8a)
             zeta_zu = sign(min(abs(loc_karman * bstar * zu / (ustar * ustar)), 10.0_R8), &
                            loc_karman * bstar * zu / (ustar * ustar))
             zeta_zt = sign(min(abs(loc_karman * bstar * zt / (ustar * ustar)), 10.0_R8), &
                            loc_karman * bstar * zt / (ustar * ustar))
             zeta_zq = sign(min(abs(loc_karman * bstar * zq / (ustar * ustar)), 10.0_R8), &
                            loc_karman * bstar * zq / (ustar * ustar))

             ! Flux profile stability functions (LY04 eq. 8b-8e)
             call ly04_psi(zeta_zu, psi_m_zu, psi_h_zu)
             call ly04_psi_h(zeta_zt, psi_h_zt)
             call ly04_psi_h(zeta_zq, psi_h_zq)

             ! Shift neutral wind to 10m and T(zt), Q(zq) to wind height zu (LY04 eq. 9a-9c)
             u10 = vmag / (1.0_R8 + cd_n10_rt * (ln_zu10 - psi_m_zu) / loc_karman)
             t10 = tbot(n) - (tstar / loc_karman) * (ln_ztzu + psi_h_zu - psi_h_zt)
             q10 = q_atm   - (qstar / loc_karman) * (ln_zqzu + psi_h_zu - psi_h_zq)

             ! Update neutral 10m transfer coefficients (LY04 eq. 6a-6c)
             cd_n10    = (2.7_R8 / u10 + 0.142_R8 + 0.0764_R8 * u10) * 1.0e-3_R8
             cd_n10_rt = sqrt(cd_n10)
             ce_n10    = 34.6_R8 * cd_n10_rt * 1.0e-3_R8
             stab      = 0.5_R8 + sign(0.5_R8, zeta_zu)
             ch_n10    = (18.0_R8 * stab + 32.7_R8 * (1.0_R8 - stab)) * cd_n10_rt * 1.0e-3_R8

             ! Shift transfer coefficients to zu (LY04 eq. 10a-10c)
             xx = (ln_zu10 - psi_m_zu) / loc_karman
             cd = cd_n10 / (1.0_R8 + cd_n10_rt * xx)**2
             xx = (ln_zu10 - psi_h_zu) / loc_karman
             ch = ch_n10 / (1.0_R8 + ch_n10 * xx / cd_n10_rt) * sqrt(cd / cd_n10)
             ce = ce_n10 / (1.0_R8 + ce_n10 * xx / cd_n10_rt) * sqrt(cd / cd_n10)
          end do

          !--- compute fluxes (CMEPS convention: positive downward into ocean) ---
          if (loc_use_dry_cp) then
             cp = loc_cpdair
          else
             cp = loc_cpdair * (1.0_R8 + loc_cpvir * ssq)
          end if

          taux(n) = rho * cd * vmag * u_dif
          tauy(n) = rho * cd * vmag * v_dif
          sen(n)  = rho * cp * ch * vmag * (t10 - ts(n))
          evap(n) = rho * ce * vmag * (q10 - ssq)
          lat(n)  = loc_latvap * evap(n)
          lwup(n) = -loc_stebol * ts(n)**4

          !--- diagnostics ---
          duu10n(n) = u10 * u10
          if (abs(zt - ztref) < 1.0e-6_R8 .and. abs(zq - ztref) < 1.0e-6_R8) then
             tref(n) = tbot(n)
             qref(n) = q_atm
          else
             zeta_2m = sign(min(abs(loc_karman * bstar * ztref / (ustar * ustar)), 10.0_R8), &
                            loc_karman * bstar * ztref / (ustar * ustar))
             call ly04_psi_h(zeta_2m, psi_h_2m)
             tref(n) = t10 + (tstar / loc_karman) * (ln_2zu + psi_h_zu - psi_h_2m)
             qref(n) = q10 + (qstar / loc_karman) * (ln_2zu + psi_h_zu - psi_h_2m)
          end if

          if (present(ustar_sv)) ustar_sv(n) = sqrt(cd) * vmag
          if (present(re_sv))    re_sv(n)    = ce / sqrt(cd)
          if (present(ssq_sv))   ssq_sv(n)   = ssq

       else
          !--- masked point ---
          sen(n)    = spval
          lat(n)    = spval
          lwup(n)   = spval
          evap(n)   = spval
          taux(n)   = spval
          tauy(n)   = spval
          tref(n)   = spval
          qref(n)   = spval
          duu10n(n) = spval
          if (present(ustar_sv)) ustar_sv(n) = spval
          if (present(re_sv))    re_sv(n)    = spval
          if (present(ssq_sv))   ssq_sv(n)   = spval
       end if
    end do

  end subroutine flux_atmocn_ly04_multilevel

  !=============================================================================
  pure subroutine ly04_psi(zeta, psi_m, psi_h)
    real(R8), intent(in)  :: zeta
    real(R8), intent(out) :: psi_m
    real(R8), intent(out) :: psi_h
    real(R8) :: x2, x

    if (zeta >= 0.0_R8) then
       psi_m = -5.0_R8 * zeta
       psi_h = -5.0_R8 * zeta
    else
       x2    = max(sqrt(abs(1.0_R8 - 16.0_R8 * zeta)), 1.0_R8)
       x     = sqrt(x2)
       psi_m = log((1.0_R8 + 2.0_R8 * x + x2) * (1.0_R8 + x2) / 8.0_R8) &
               - 2.0_R8 * (atan(x) - atan(1.0_R8))
       psi_h = 2.0_R8 * log((1.0_R8 + x2) / 2.0_R8)
    end if
  end subroutine ly04_psi

  !=============================================================================
  pure subroutine ly04_psi_h(zeta, psi_h)
    real(R8), intent(in)  :: zeta
    real(R8), intent(out) :: psi_h
    real(R8) :: x2

    if (zeta >= 0.0_R8) then
       psi_h = -5.0_R8 * zeta
    else
       x2    = max(sqrt(abs(1.0_R8 - 16.0_R8 * zeta)), 1.0_R8)
       psi_h = 2.0_R8 * log((1.0_R8 + x2) / 2.0_R8)
    end if
  end subroutine ly04_psi_h

  !=============================================================================
  pure real(R8) function esat_water_goff_gratch(tk) result(es)
    ! Goff-Gratch (1946) saturation vapor pressure over liquid water (Pa).
    ! Matches FMS fms_sat_vapor_pres_escomp lookup table across seawater SSTs.
    real(R8), intent(in) :: tk
    real(R8), parameter  :: tsteam = 373.16_R8
    real(R8) :: r, log10_e

    r = tsteam / max(tk, 173.15_R8)
    log10_e = -7.90298_R8 * (r - 1.0_R8) &
              + 5.02808_R8 * log10(r) &
              - 1.3816e-7_R8 * (10.0_R8**(11.344_R8 * (1.0_R8 - 1.0_R8 / r)) - 1.0_R8) &
              + 8.1328e-3_R8 * (10.0_R8**(-3.49149_R8 * (r - 1.0_R8)) - 1.0_R8) &
              + log10(1013.246_R8)
    es = 100.0_R8 * (10.0_R8**log10_e)
  end function esat_water_goff_gratch

end module flux_atmocn_ly04_mod
