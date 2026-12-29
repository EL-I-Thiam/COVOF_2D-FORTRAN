!===============================================================================
! Module        : module_eos
! Description   : Équations d'état (EOS) et propriétés thermodynamiques
!                 pour la formulation All-Mach / Compressible diphasique.
!                 Référence : Fluids 2024, 9, 90 (El Ouafa et al.)
! Auteur        : Elhadji Ibrahima Thiam
! Standard      : Fortran 2018
!===============================================================================
module module_eos
  use module_precision, only: dp
  use module_constants, only: EOS_INCOMPRESSIBLE, EOS_LINEAR, EOS_IDEAL_GAS, EOS_NASG
  implicit none
  private

  public :: eos_parse_type, eos_compute_chi_T, eos_compute_density, &
            eos_compute_temperature, eos_compute_sound_speed, eos_compute_beta_thermal

contains

  !-----------------------------------------------------------------------------
  ! Convertit une chaîne de caractères en entier d'énumération EOS
  !-----------------------------------------------------------------------------
  pure function eos_parse_type(str) result(t)
    character(len=*), intent(in) :: str
    integer :: t

    if (trim(str) == "LINEAR" .or. trim(str) == "ACOUSTIC") then
       t = EOS_LINEAR
    else if (trim(str) == "IDEAL_GAS" .or. trim(str) == "PERFECT_GAS") then
       t = EOS_IDEAL_GAS
    else if (trim(str) == "NASG" .or. trim(str) == "STIFFENED_GAS") then
       t = EOS_NASG
    else
       t = EOS_INCOMPRESSIBLE
    end if
  end function eos_parse_type

  !-----------------------------------------------------------------------------
  ! Calcule la compressibilité isotherme chi_T = (1/rho)*(drho/dp)_T [1/Pa]
  !-----------------------------------------------------------------------------
  pure function eos_compute_chi_T(eos_type, chi_T_param, p, rho, p_inf, b_nasg) result(chi_T)
    integer,  intent(in) :: eos_type
    real(dp), intent(in) :: chi_T_param, p, rho
    real(dp), intent(in), optional :: p_inf, b_nasg
    real(dp) :: chi_T
    real(dp) :: p_pos, rho_pos, p_tot, b_val

    select case (eos_type)
    case (EOS_INCOMPRESSIBLE)
       chi_T = 0.0_dp
    case (EOS_LINEAR)
       chi_T = chi_T_param
    case (EOS_IDEAL_GAS)
       p_pos = max(1.0e-12_dp, p)
       chi_T = 1.0_dp / p_pos
    case (EOS_NASG)
       p_tot = p
       if (present(p_inf)) p_tot = p_tot + p_inf
       p_tot = max(1.0e-12_dp, p_tot)
       rho_pos = max(1.0e-12_dp, rho)
       b_val = 0.0_dp
       if (present(b_nasg)) b_val = b_nasg
       chi_T = max(0.0_dp, 1.0_dp - rho_pos * b_val) / p_tot
    case default
       chi_T = 0.0_dp
    end select
  end function eos_compute_chi_T

  !-----------------------------------------------------------------------------
  ! Calcule la masse volumique rho(p, T) [kg/m^3]
  !-----------------------------------------------------------------------------
  pure function eos_compute_density(eos_type, rho0, chi_T_param, p, T, r_gas, p_ref, &
                                    p_inf, b_nasg, gamma, cv) result(rho)
    integer,  intent(in) :: eos_type
    real(dp), intent(in) :: rho0, chi_T_param, p, T
    real(dp), intent(in), optional :: r_gas, p_ref, p_inf, b_nasg, gamma, cv
    real(dp) :: rho
    real(dp) :: pref, rgas, T_pos, pinf, bval, gam, cv_val, r_eff, p_num, denom

    pref = 1.01325e5_dp
    if (present(p_ref)) pref = p_ref
    rgas = 287.05_dp
    if (present(r_gas)) then
       if (r_gas > 0.0_dp) rgas = r_gas
    end if

    select case (eos_type)
    case (EOS_INCOMPRESSIBLE)
       rho = rho0
    case (EOS_LINEAR)
       rho = rho0 * (1.0_dp + chi_T_param * (p - pref))
    case (EOS_IDEAL_GAS)
       T_pos = max(1.0e-12_dp, T)
       rho = p / (rgas * T_pos)
    case (EOS_NASG)
       pinf = 0.0_dp
       if (present(p_inf)) pinf = p_inf
       bval = 0.0_dp
       if (present(b_nasg)) bval = b_nasg
       gam = 1.4_dp
       if (present(gamma)) then
          if (gamma > 1.0_dp) gam = gamma
       end if
       cv_val = 0.0_dp
       if (present(cv)) cv_val = cv
       if (cv_val > 0.0_dp) then
          r_eff = (gam - 1.0_dp) * cv_val
       else if (present(r_gas) .and. rgas > 0.0_dp) then
          r_eff = rgas
       else
          r_eff = (gam - 1.0_dp) * 717.5_dp
       end if
       T_pos = max(1.0e-12_dp, T)
       p_num = p + pinf
       denom = r_eff * T_pos + bval * p_num
       if (denom > 1.0e-30_dp .and. p_num > 0.0_dp) then
          rho = p_num / denom
       else
          rho = rho0
       end if
    case default
       rho = rho0
    end select
  end function eos_compute_density

  !-----------------------------------------------------------------------------
  ! Calcule la dilatabilite thermique EOS beta_EOS = (1/rho)*(drho/dT)_p [1/K]
  !-----------------------------------------------------------------------------
  pure function eos_compute_beta_thermal(eos_type, p, T, rho, gamma, cv, r_gas, p_inf) result(beta_th)
    integer,  intent(in) :: eos_type
    real(dp), intent(in) :: p, T, rho
    real(dp), intent(in), optional :: gamma, cv, r_gas, p_inf
    real(dp) :: beta_th
    real(dp) :: T_pos, gam, cv_val, pinf, p_tot, rho_pos

    select case (eos_type)
    case (EOS_IDEAL_GAS)
       T_pos = max(1.0e-12_dp, T)
       beta_th = -1.0_dp / T_pos
    case (EOS_NASG)
       gam = 1.4_dp
       if (present(gamma)) then
          if (gamma > 1.0_dp) gam = gamma
       end if
       cv_val = 717.5_dp
       if (present(cv)) then
          if (cv > 0.0_dp) then
             cv_val = cv
          else if (present(r_gas)) then
             if (r_gas > 0.0_dp) cv_val = r_gas / (gam - 1.0_dp)
          end if
       else if (present(r_gas)) then
          if (r_gas > 0.0_dp) cv_val = r_gas / (gam - 1.0_dp)
       end if
       pinf = 0.0_dp
       if (present(p_inf)) pinf = p_inf
       p_tot = max(1.0e-12_dp, p + pinf)
       rho_pos = max(1.0e-12_dp, rho)
       beta_th = -rho_pos * (gam - 1.0_dp) * cv_val / p_tot
    case default
       beta_th = 0.0_dp
    end select
  end function eos_compute_beta_thermal

  !-----------------------------------------------------------------------------
  ! Calcule la température à partir de l'énergie spécifique et vitesse [K]
  !-----------------------------------------------------------------------------
  pure function eos_compute_temperature(eos_type, e, v_sq, gamma, r_gas, cv, p_inf, b_nasg, q_nasg, rho) result(T)
    integer,  intent(in) :: eos_type
    real(dp), intent(in) :: e, v_sq, gamma, r_gas
    real(dp), intent(in), optional :: cv, p_inf, b_nasg, q_nasg, rho
    real(dp) :: T
    real(dp) :: u, gam, rgas, cv_val, pinf, bval, qval, covol, e_int

    if (eos_type == EOS_INCOMPRESSIBLE .or. eos_type == EOS_LINEAR) then
       T = 300.0_dp
       return
    end if

    gam = 1.4_dp
    if (gamma > 1.0_dp) gam = gamma
    rgas = 287.05_dp
    if (r_gas > 0.0_dp) rgas = r_gas

    e_int = e - 0.5_dp * v_sq
    if (eos_type == EOS_NASG) then
       cv_val = rgas / (gam - 1.0_dp)
       if (present(cv)) then
          if (cv > 0.0_dp) cv_val = cv
       end if
       pinf = 0.0_dp; if (present(p_inf)) pinf = p_inf
       bval = 0.0_dp; if (present(b_nasg)) bval = b_nasg
       qval = 0.0_dp; if (present(q_nasg)) qval = q_nasg
       covol = 0.0_dp
       if (present(rho)) then
          if (rho > 1.0e-12_dp) covol = max(0.0_dp, 1.0_dp / rho - bval)
       end if
       T = max(1.0e-12_dp, (e_int - qval - pinf * covol) / cv_val)
       return
    end if

    u = max(1.0e-12_dp, e_int)
    T = (gam - 1.0_dp) / rgas * u
  end function eos_compute_temperature

  !-----------------------------------------------------------------------------
  ! Calcule la vitesse du son c_s [m/s]
  !-----------------------------------------------------------------------------
  pure function eos_compute_sound_speed(eos_type, rho, chi_T_param, p, T, gamma, r_gas, p_inf, b_nasg) result(cs)
    integer,  intent(in) :: eos_type
    real(dp), intent(in) :: rho, chi_T_param, p, T, gamma, r_gas
    real(dp), intent(in), optional :: p_inf, b_nasg
    real(dp) :: cs
    real(dp) :: gam, rgas, pinf, bval, rho_pos, p_tot, denom

    select case (eos_type)
    case (EOS_INCOMPRESSIBLE)
       cs = 1.0e5_dp
    case (EOS_LINEAR)
       if (chi_T_param > 0.0_dp .and. rho > 0.0_dp) then
          cs = 1.0_dp / sqrt(rho * chi_T_param)
       else
          cs = 1500.0_dp
       end if
    case (EOS_IDEAL_GAS)
       gam = 1.4_dp
       if (gamma > 1.0_dp) gam = gamma
       rgas = 287.05_dp
       if (r_gas > 0.0_dp) rgas = r_gas
       cs = sqrt(gam * rgas * max(1.0e-12_dp, T))
    case (EOS_NASG)
       gam = 1.4_dp
       if (gamma > 1.0_dp) gam = gamma
       pinf = 0.0_dp; if (present(p_inf)) pinf = p_inf
       bval = 0.0_dp; if (present(b_nasg)) bval = b_nasg
       rho_pos = max(1.0e-12_dp, rho)
       p_tot = max(1.0e-12_dp, p + pinf)
       denom = max(1.0e-12_dp, rho_pos * max(1.0e-6_dp, 1.0_dp - bval * rho_pos))
       cs = sqrt(gam * p_tot / denom)
    case default
       cs = 1500.0_dp
    end select
  end function eos_compute_sound_speed

end module module_eos
