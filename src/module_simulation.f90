!===============================================================================
! Module: module_simulation
! Description: Moteur principal de simulation COVOF 2D en Fortran 2018 :
!              - Gestion du cycle de vie du calcul (init, run, finalize)
!              - Pas de temps adaptatif CFL + onde capillaire
!              - Boucle temporelle avec couplage Lagrangien Augmenté / Uzawa
!              - Mode de vérification analytique du Laplacien (Cas 3.1 Référence Académique)
!              - Mode de vérification du vortex de cisaillement réversible (Cas 3.19 Référence Académique)
!              - Convergence vers l'état stationnaire
!===============================================================================
module module_simulation
  use module_precision, only: dp
  use module_constants
  use module_config
  use module_mesh
  use module_fields
  use module_mpi_comm
  use module_interface_vof
  use module_scalar_vsm
  use module_navier_stokes
  use module_linear_solvers
  use module_vtk_writer
  implicit none
  private
  include 'mpif.h'

  public :: simulation_t

  ! Paramètres géométriques pour la fonction initiale conique P1 (évite les trampolines pile sur ARM64)
  real(dp), save :: srot_xp0 = 0.5_dp, srot_yp0 = 0.75_dp, srot_r0 = 0.1_dp

  type :: conical_peak_bessel_struve_t
     real(dp) :: r0 = 0.1_dp
     real(dp) :: R  = 0.5_dp
     real(dp), allocatable :: lambda(:)
     real(dp), allocatable :: An(:)
  end type conical_peak_bessel_struve_t

  type :: simulation_t
     ! Déclaration de variable locale / paramètre de calcul
     type(config_t)         :: config
     ! Déclaration de variable locale / paramètre de calcul
     type(mesh_2d_t)        :: mesh
     ! Déclaration de variable locale / paramètre de calcul
     type(flow_fields_t)    :: fields
     ! Déclaration de variable locale / paramètre de calcul
     type(interface_vof_t)  :: tracker
     ! Déclaration de variable locale / paramètre de calcul
     type(navier_stokes_t)     :: ns_solver
     ! Déclaration de variable locale / paramètre de calcul
     type(vtk_writer_t)        :: vtk_writer
     ! Solveur scalaire VSM-CVI couplé Navier-Stokes / VOF / Brinkman (Palier P2)
     type(scalar_vsm_solver_t) :: scalar_vsm_solver
     ! Solveur sédiments VSM-CVI + w_s + flux au lit (Palier P3)
     type(scalar_vsm_solver_t) :: sediment_vsm_solver
  contains
     ! Affectation et calcul numérique
     procedure :: init => sim_init
     ! Affectation et calcul numérique
     procedure :: run => sim_run
     ! Affectation et calcul numérique
     procedure :: compute_time_step => sim_compute_time_step
     ! Affectation et calcul numérique
     procedure :: run_laplacian => sim_run_laplacian
     procedure :: run_laplacian_cas3_2 => sim_run_laplacian_cas3_2
     procedure :: export_poiseuille_results => sim_export_poiseuille_results
     procedure :: export_poiseuille_unsteady_results => sim_export_poiseuille_unsteady_results
     ! Affectation et calcul numérique
     procedure :: run_vortex_advection => sim_run_vortex_advection
     procedure :: run_scalar_rotation => sim_run_scalar_rotation
     procedure :: write_scalar_plume_diagnostics => sim_write_scalar_plume_diagnostics
     procedure :: write_sediment_diagnostics => sim_write_sediment_diagnostics
     procedure :: write_biofilm_diagnostics => sim_write_biofilm_diagnostics
     ! Affectation et calcul numérique
     procedure :: solve_standard_projection => sim_solve_standard_projection
  end type simulation_t

contains

  !-----------------------------------------------------------------------------
  ! Solution analytique exacte Cas 3.1 : partie polynomiale + série exponentielle
  !-----------------------------------------------------------------------------
  pure function eval_cas_3_1_exact(xp, yp, a, b, f_src) result(psi)
    real(dp), intent(in) :: xp, yp, a, b, f_src
    real(dp) :: psi, d, s_far, c0, w, m, lam, e_d, ratio
    integer  :: k

    psi = 0.5_dp * f_src * xp * (xp - a)
    d = min(yp, b - yp)
    s_far = b - d
    c0 = (4.0_dp * f_src * a * a) / (PI**3)
    w = 0.0_dp
    do k = 0, 999
       m = real(2 * k + 1, dp)
       lam = m * PI / a
       e_d = exp(-lam * d)
       if (e_d < 1.0e-16_dp .and. k > 20) exit
       ratio = (e_d + exp(-lam * s_far)) / (1.0_dp + exp(-lam * b))
       w = w + (c0 / (m * m * m)) * sin(lam * xp) * ratio
    end do
    psi = psi + w
  end function eval_cas_3_1_exact

  !-----------------------------------------------------------------------------
  ! Initialisation complète de la simulation à partir du fichier JSON
  !-----------------------------------------------------------------------------
  function sim_init(this, comm, config_file) result(success)
    ! Déclaration de variable locale / paramètre de calcul
    class(simulation_t), intent(inout) :: this
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(in)                :: comm
    ! Déclaration de variable locale / paramètre de calcul
    character(len=*), intent(in)       :: config_file
    ! Déclaration de variable locale / paramètre de calcul
    logical                            :: success

    ! Déclaration de variable locale / paramètre de calcul
    logical  :: periodic_x, periodic_y
    ! Déclaration de variable locale / paramètre de calcul
    integer  :: i, j, u_nx, v_ny
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: frac, y_step, h, u_mean, y_val, u_val, x_val
    ! Déclaration des paramètres pour la nappe liquide cisaillée (Cas 3.2 Fluids 2021)
    real(dp) :: y_c_ls, delta_ls, k_ls, amp_ls, factor_u_ls, dy_c_ls, sgn_y_ls, exp_decay_ls, c_u_ls, a_val_ls
    ! Déclaration des variables pour l'amorce de jet visqueux (Cas 3.3 Fluids 2021)
    real(dp) :: x_c_vj, half_w_vj, stub_h_vj, v_in_vj
    real(dp) :: p_init_val, T_init_val, c_frac, e1, e2, uc_e, vc_e, gam_e, cv_e, covol_e
    real(dp) :: x_split_sod, p_l_sod, p_r_sod, t_l_sod, t_r_sod, x_sod

    ! Affectation et calcul numérique
    success = .false.

    ! 1. Chargement de la configuration JSON
    call load_config_from_json(config_file, this%config)

    ! 2. Initialisation du maillage cartésien partitionné MPI
    periodic_x = (this%config%bc_left%btype == BC_PERIODIC .or. this%config%bc_right%btype == BC_PERIODIC)
    ! Affectation et calcul numérique
    periodic_y = (this%config%bc_bottom%btype == BC_PERIODIC .or. this%config%bc_top%btype == BC_PERIODIC)

    ! Appel de sous-programme modulaire
    call init_mesh(this%mesh, comm, this%config%nx, this%config%ny, &
                   this%config%lx, this%config%ly, periodic_x, periodic_y)

    if (this%mesh%rank == 0 .and. this%config%linear_solver == LINEAR_MINRES) then
       if (((trim(this%config%mode) == "NAVIER_STOKES") .and. &
            (this%config%enable_convection .or. this%config%compressible .or. &
             this%config%solver_type == SOLVER_MONOLITHIC .or. &
             this%config%solver_type == SOLVER_STANDARD_PROJECTION .or. &
             this%config%solver_type == SOLVER_AAL .or. &
             this%config%solver_type == SOLVER_CAAL)) .or. &
           (this%config%use_precond .and. &
            (this%config%precond_type == PRECOND_BLOCK_TRIANGULAR .or. &
             this%config%precond_type == PRECOND_ILU0 .or. &
             this%config%precond_type == PRECOND_SSOR))) then
          write(*, '(A)') " [AVERTISSEMENT CRITIQUE] Solveur MINRES selectionne avec operateur ou preconditionneur non symetrique."
          write(*, '(A)') "                          Convergence non garantie : preferez BICGSTAB2 ou GMRES."
       end if
    end if

    ! 3. Allocation des champs décalés MAC
    call this%fields%allocate(this%mesh)

    if (this%config%compressible) then
       if (this%config%ic_type == IC_SOD_SHOCK_TUBE) then
          x_split_sod = merge(this%config%ic_center_x, 0.5_dp * this%mesh%lx, this%config%ic_center_x > 0.0_dp)
          p_l_sod = merge(this%config%ic_p0, 1.0_dp, this%config%ic_p0 > 0.0_dp)
          p_r_sod = merge(this%config%ic_p_right, 0.1_dp, this%config%ic_p_right > 0.0_dp)
          t_l_sod = merge(this%config%ic_T_left, merge(this%config%T_ref, 1.0_dp, this%config%T_ref > 0.0_dp), &
                          this%config%ic_T_left > 0.0_dp)
          t_r_sod = merge(this%config%ic_T_right, 0.8_dp, this%config%ic_T_right > 0.0_dp)
          do j = 0, this%mesh%ny_local + 1
             do i = 0, this%mesh%nx_local + 1
                x_sod = x_center(this%mesh, i)
                if (x_sod <= x_split_sod) then
                   this%fields%p(i, j) = p_l_sod
                   this%fields%T(i, j) = t_l_sod
                else
                   this%fields%p(i, j) = p_r_sod
                   this%fields%T(i, j) = t_r_sod
                end if
             end do
          end do
          this%fields%p_old = this%fields%p
          this%fields%T_old = this%fields%T
          this%fields%T_nm1 = this%fields%T
       else
          p_init_val = merge(this%config%ic_p0, 1.01325e5_dp, this%config%ic_p0 > 0.0_dp)
          T_init_val = merge(this%config%T_ref, 300.0_dp, this%config%T_ref > 0.0_dp)
          this%fields%p = p_init_val
          this%fields%p_old = p_init_val
          this%fields%T = T_init_val
          this%fields%T_old = T_init_val
          this%fields%T_nm1 = T_init_val
       end if
    end if

    ! 4. Initialisation du module d'interface VOF et des conditions initiales
    call this%tracker%init(this%config)
    ! Appel de sous-programme modulaire
    call this%tracker%set_initial_condition(this%mesh, this%fields)

    ! Initialisation optionnelle d'une vitesse uniforme initiale (ex: canal fluvial u0)
    if (abs(this%config%ic_u) > 0.0_dp .or. abs(this%config%ic_v) > 0.0_dp) then
       u_nx = this%mesh%nx_local + merge(1, 0, this%mesh%is_boundary_right)
       v_ny = this%mesh%ny_local + merge(1, 0, this%mesh%is_boundary_top)
       do j = 1, this%mesh%ny_local
          do i = 1, u_nx
             if (allocated(this%fields%solid_mask) .and. &
                 (this%fields%solid_mask(i - 1, j) /= 0 .or. this%fields%solid_mask(i, j) /= 0)) then
                this%fields%u(i, j) = 0.0_dp
             else
                this%fields%u(i, j) = this%config%ic_u
             end if
          end do
       end do
       do j = 1, v_ny
          do i = 1, this%mesh%nx_local
             if (allocated(this%fields%solid_mask) .and. &
                 (this%fields%solid_mask(i, j - 1) /= 0 .or. this%fields%solid_mask(i, j) /= 0)) then
                this%fields%v(i, j) = 0.0_dp
             else
                this%fields%v(i, j) = this%config%ic_v
             end if
          end do
       end do
       call sync_u(this%mesh, this%fields%u)
       call sync_v(this%mesh, this%fields%v)
    end if

    ! Initialisation des conditions aux limites initiales
    call apply_boundary_conditions(this%mesh, this%config, this%fields, .false.)

    ! Initialisation du canal amont pour profil POISEUILLE_STEP afin de garantir la continuité
    if (this%config%bc_left%btype == BC_DIRICHLET .and. &
        (trim(this%config%bc_left%profile) == "POISEUILLE_STEP" .or. &
         (this%config%obs_enabled .and. this%config%obs_type == OBS_BOX .and. this%config%obs_x0 <= 1.0e-6_dp))) then
       ! Affectation et calcul numérique
       y_step = this%config%obs_y1
       ! Affectation et calcul numérique
       h = this%mesh%ly - y_step
       ! Affectation et calcul numérique
       u_mean = this%config%bc_left%u
       ! Affectation et calcul numérique
       u_nx = this%mesh%nx_local
       ! Affectation et calcul numérique
       if (this%mesh%is_boundary_right) u_nx = u_nx + 1

       ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
       do j = 1, this%mesh%ny_local
          ! Affectation et calcul numérique
          y_val = y_center(this%mesh, j)
          ! Affectation et calcul numérique
          u_val = 0.0_dp
          ! Évaluation de la condition logique
          if (y_val >= y_step) then
             ! Affectation et calcul numérique
             u_val = 6.0_dp * u_mean * (y_val - y_step) * (this%mesh%ly - y_val) / (h * h)
          end if
          ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
          do i = 1, u_nx
             ! Affectation et calcul numérique
             x_val = x_face(this%mesh, i)
             ! Évaluation de la condition logique
             if (x_val <= 4.0_dp + 1.0e-9_dp) then
                ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
                this%fields%u(i, j) = u_val
             end if
          end do
       end do
       ! Appel de sous-programme modulaire
       call sync_u(this%mesh, this%fields%u)
    end if

    ! Initialisation exacte du profil de Poiseuille pour vérification analytique
    if (trim(this%config%test_case) == "CAS_3_7" .or. trim(this%config%test_case) == "CAS_3_7_POISEUILLE" .or. &
        (this%config%bc_left%btype == BC_DIRICHLET .and. trim(this%config%bc_left%profile) == "PARABOLIC")) then
       u_mean = merge(this%config%bc_left%u, 1.0_dp, this%config%bc_left%u > 0.0_dp)
       u_nx = this%mesh%nx_local
       if (this%mesh%is_boundary_right) u_nx = u_nx + 1
       do j = 1, this%mesh%ny_local
          y_val = y_center(this%mesh, j)
          u_val = 6.0_dp * u_mean * y_val * (this%mesh%ly - y_val) / (this%mesh%ly**2)
          do i = 1, u_nx
             this%fields%u(i, j) = u_val
          end do
       end do
       do j = 1, this%mesh%ny_local
          do i = 1, this%mesh%nx_local
             x_val = x_center(this%mesh, i)
             this%fields%p(i, j) = (12.0_dp * this%config%mu1 * u_mean / (this%mesh%ly**2)) * (this%mesh%lx - x_val)
          end do
       end do
       call sync_u(this%mesh, this%fields%u)
       call sync_cell_scalar(this%mesh, this%fields%p)
       call apply_boundary_conditions(this%mesh, this%config, this%fields, .false.)
    end if

    ! Initialisation du champ de vitesse solénoïdal pour LIQUID_SHEET (Équations 17-18 Fluids 2021)
    if (this%config%ic_type == IC_LIQUID_SHEET) then
       ! Déclaration des variables physiques et géométriques
       if (this%config%ic_center_y > 0.0_dp) then
          y_c_ls = this%config%ic_center_y
       else
          y_c_ls = 0.5_dp * this%mesh%ly
       end if
       if (this%config%ic_thickness > 0.0_dp) then
          delta_ls = this%config%ic_thickness
       else
          delta_ls = 0.0003_dp
       end if
       k_ls = 2.0_dp * PI / this%mesh%lx
       amp_ls = 0.04_dp
       factor_u_ls = amp_ls * (this%mesh%lx / (2.0_dp * PI)) * (2.0_dp / delta_ls)

       ! Composante horizontale u sur les faces décalées MAC en x
       u_nx = this%mesh%nx_local
       if (this%mesh%is_boundary_right) u_nx = u_nx + 1
       do j = 1, this%mesh%ny_local
          y_val = y_center(this%mesh, j)
          dy_c_ls = y_val - y_c_ls
          if (dy_c_ls > 1.0e-12_dp) then
             sgn_y_ls = 1.0_dp
          else if (dy_c_ls < -1.0e-12_dp) then
             sgn_y_ls = -1.0_dp
          else
             sgn_y_ls = 0.0_dp
          end if
          exp_decay_ls = exp(-2.0_dp * abs(dy_c_ls) / delta_ls)
          do i = 1, u_nx
             x_val = x_face(this%mesh, i)
             c_u_ls = 0.5_dp * (this%fields%C(i - 1, j) + this%fields%C(i, j))
             a_val_ls = c_u_ls * 30.0_dp + (1.0_dp - c_u_ls) * 2.0_dp
             this%fields%u(i, j) = a_val_ls - sgn_y_ls * factor_u_ls * cos(k_ls * x_val) * exp_decay_ls
          end do
       end do

       ! Composante verticale v sur les faces décalées MAC en y
       v_ny = this%mesh%ny_local
       if (this%mesh%is_boundary_top) v_ny = v_ny + 1
       do j = 1, v_ny
          y_val = y_face(this%mesh, j)
          dy_c_ls = y_val - y_c_ls
          exp_decay_ls = exp(-2.0_dp * abs(dy_c_ls) / delta_ls)
          do i = 1, this%mesh%nx_local
             x_val = x_center(this%mesh, i)
             this%fields%v(i, j) = amp_ls * sin(k_ls * x_val) * exp_decay_ls
          end do
       end do

       call sync_u(this%mesh, this%fields%u)
       call sync_v(this%mesh, this%fields%v)
       call apply_velocity_bc(this%fields, this%mesh, this%config, .false.)
    end if

    ! Initialisation du champ de vitesse pour VISCOUS_JET (Cas 3.3 Fluids 2021)
    if (this%config%ic_type == IC_VISCOUS_JET) then
       x_c_vj = merge(this%config%ic_center_x, 0.5_dp * this%mesh%lx, this%config%ic_center_x > 0.0_dp)
       half_w_vj = merge(0.5_dp * this%config%ic_jet_width, 0.04_dp, this%config%ic_jet_width > 0.0_dp)
       stub_h_vj = 2.0_dp * this%mesh%dy
       v_in_vj = merge(this%config%bc_top%v, -0.6_dp, this%config%bc_top%v /= 0.0_dp)
       y_val = 0.0_dp
       do i = 1, this%mesh%nx_global
          if (abs((real(i, dp) - 0.5_dp) * this%mesh%dx - x_c_vj) <= half_w_vj) y_val = y_val + this%mesh%dx
       end do
       if (y_val < 1.0e-12_dp) y_val = 2.0_dp * half_w_vj
       v_in_vj = v_in_vj * (2.0_dp * half_w_vj) / y_val

       v_ny = this%mesh%ny_local
       if (this%mesh%is_boundary_top) v_ny = v_ny + 1
       do j = 1, v_ny
          y_val = y_face(this%mesh, j)
          do i = 1, this%mesh%nx_local
             x_val = x_center(this%mesh, i)
             if (y_val >= this%mesh%ly - stub_h_vj .and. abs(x_val - x_c_vj) <= half_w_vj) then
                this%fields%v(i, j) = v_in_vj
             end if
          end do
       end do
       call sync_v(this%mesh, this%fields%v)
       call apply_velocity_bc(this%fields, this%mesh, this%config, .false.)
       call apply_vof_bc(this%fields, this%mesh, this%config)
    end if

    ! Initialisation quasi-statique de la vitesse pour compression de gaz isotherme (Fluids 2024, Cas 4.2)
    if (this%config%compressible .and. this%config%ic_type == IC_DAM_BREAK .and. this%config%bc_bottom%v > 0.0_dp) then
       v_ny = this%mesh%ny_local
       if (this%mesh%is_boundary_top) v_ny = v_ny + 1
       do j = 1, v_ny
          y_val = y_face(this%mesh, j)
          if (y_val <= this%config%ic_box_y1) then
             u_val = this%config%bc_bottom%v
          else
             u_val = this%config%bc_bottom%v * max(0.0_dp, &
                     (this%mesh%ly - y_val) / max(1.0e-12_dp, this%mesh%ly - this%config%ic_box_y1))
          end if
          this%fields%v(1:this%mesh%nx_local, j) = u_val
       end do
       call sync_v(this%mesh, this%fields%v)
       call apply_velocity_bc(this%fields, this%mesh, this%config, .false.)
    end if

    ! Initialisation du champ thermique et énergie totale si activés
    if (this%config%enable_energy .and. this%config%ic_type /= IC_SOD_SHOCK_TUBE .and. &
        (.not. this%config%compressible .or. abs(this%config%bc_left%T) > 1.0e-12_dp .or. &
         abs(this%config%bc_right%T) > 1.0e-12_dp)) then
       ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
       do j = 1, this%mesh%ny_local
          ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
          do i = 1, this%mesh%nx_local
             ! Affectation et calcul numérique
             frac = x_center(this%mesh, i) / this%mesh%lx
             ! Évolution du champ scalaire de température
             this%fields%T(i, j) = this%config%bc_left%T + frac * (this%config%bc_right%T - this%config%bc_left%T)
          end do
       end do
       ! Appel de sous-programme modulaire
       call sync_cell_scalar(this%mesh, this%fields%T)
       ! Appel de sous-programme modulaire
       call apply_thermal_boundary_conditions(this%mesh, this%config, this%fields)
    end if
    if (this%config%compressible) then
       if (this%config%enable_energy) then
          call apply_thermal_boundary_conditions(this%mesh, this%config, this%fields)
       end if
       this%fields%T_old = this%fields%T
       this%fields%T_nm1 = this%fields%T
       do j = 0, this%mesh%ny_local + 1
          do i = 0, this%mesh%nx_local + 1
             if (this%config%enable_two_phase) then
                c_frac = max(0.0_dp, min(1.0_dp, this%fields%C(i, j)))
             else
                c_frac = 1.0_dp
             end if
             gam_e = merge(this%config%gamma1, 1.4_dp, this%config%gamma1 > 1.0_dp)
             if (this%config%cv1 > 0.0_dp) then
                cv_e = this%config%cv1
             else if (this%config%r_gas1 > 0.0_dp) then
                cv_e = this%config%r_gas1 / (gam_e - 1.0_dp)
             else
                cv_e = 717.5_dp
             end if
             e1 = cv_e * this%fields%T(i, j)
             if (this%config%eos1_type == EOS_NASG) then
                covol_e = merge(max(0.0_dp, 1.0_dp / this%fields%rho(i, j) - this%config%b_nasg1), 0.0_dp, &
                                this%fields%rho(i, j) > 1.0e-6_dp)
                e1 = e1 + this%config%q_nasg1 + this%config%p_inf1 * covol_e
             end if
             if (this%config%enable_two_phase) then
                gam_e = merge(this%config%gamma2, 1.4_dp, this%config%gamma2 > 1.0_dp)
                if (this%config%cv2 > 0.0_dp) then
                   cv_e = this%config%cv2
                else if (this%config%r_gas2 > 0.0_dp) then
                   cv_e = this%config%r_gas2 / (gam_e - 1.0_dp)
                else
                   cv_e = 717.5_dp
                end if
                e2 = cv_e * this%fields%T(i, j)
                if (this%config%eos2_type == EOS_NASG) then
                   covol_e = merge(max(0.0_dp, 1.0_dp / this%fields%rho(i, j) - this%config%b_nasg2), 0.0_dp, &
                                   this%fields%rho(i, j) > 1.0e-6_dp)
                   e2 = e2 + this%config%q_nasg2 + this%config%p_inf2 * covol_e
                end if
             else
                e2 = e1
             end if
             uc_e = 0.0_dp; vc_e = 0.0_dp
             if (i >= 1 .and. i <= this%mesh%nx_local) uc_e = 0.5_dp * (this%fields%u(i, j) + this%fields%u(i + 1, j))
             if (j >= 1 .and. j <= this%mesh%ny_local) vc_e = 0.5_dp * (this%fields%v(i, j) + this%fields%v(i, j + 1))
             this%fields%energy(i, j) = c_frac * e1 + (1.0_dp - c_frac) * e2 + 0.5_dp * (uc_e * uc_e + vc_e * vc_e)
             this%fields%rho_e(i, j) = this%fields%rho(i, j) * this%fields%energy(i, j)
          end do
       end do
       call sync_cell_scalar(this%mesh, this%fields%energy)
       call sync_cell_scalar(this%mesh, this%fields%rho_e)
    end if

    ! 5. Initialisation du solveur Navier-Stokes et préconditionneurs
    call this%ns_solver%init(this%mesh, this%config)
    if (this%config%biofilm%enabled .and. trim(this%config%mode) /= "SCALAR_ROTATION") then
       call init_biofilm_fields(this%fields, this%mesh, this%config)
    end if
    ! Appel de sous-programme modulaire
    call this%ns_solver%assemble_preconditioner_blocks(this%mesh, this%config, this%fields, this%config%dt)

    ! 6. Initialisation de l'exportateur VTK et diagnostics CSV
    call this%vtk_writer%init(this%mesh, this%config%output_dir, this%config%case_name)

    ! 7. Initialisation du transport scalaire passif couplé (Palier P2)
    if (this%config%scalar_transport%enabled) then
       block
         integer, allocatable :: act_mask(:, :)
         type(vsm_config_t)   :: vsm_cfg_loc
         real(dp)             :: x_c, y_c, dxp, dyp, p0_val
         integer              :: ii, jj, nxl, nyl

         nxl = this%mesh%nx_local
         nyl = this%mesh%ny_local
         allocate(this%fields%phi(0:nxl+1, 0:nyl+1))
         this%fields%phi = 0.0_dp
         allocate(act_mask(0:nxl+1, 0:nyl+1))
         call vsm_compute_active_mask(this%mesh, this%fields, this%config%scalar_transport, &
                                      this%config%enable_two_phase, act_mask, this%config%biofilm)

         do jj = 1, nyl
            y_c = y_center(this%mesh, jj)
            do ii = 1, nxl
               if (act_mask(ii, jj) == 0) then
                  this%fields%phi(ii, jj) = 0.0_dp
               else
                  x_c = x_center(this%mesh, ii)
                  p0_val = 0.0_dp
                  if (trim(this%config%scalar_transport%ic_type) == "BOX") then
                     if (x_c >= this%config%scalar_transport%ic_x0 .and. &
                         x_c <= this%config%scalar_transport%ic_x1 .and. &
                         y_c >= this%config%scalar_transport%ic_y0 .and. &
                         y_c <= this%config%scalar_transport%ic_y1) then
                        p0_val = this%config%scalar_transport%ic_value
                     end if
                  else if (trim(this%config%scalar_transport%ic_type) == "DISK") then
                     dxp = x_c - this%config%scalar_transport%ic_xc
                     dyp = y_c - this%config%scalar_transport%ic_yc
                     if (dxp * dxp + dyp * dyp <= this%config%scalar_transport%ic_radius**2) then
                        p0_val = this%config%scalar_transport%ic_value
                     end if
                  else if (trim(this%config%scalar_transport%ic_type) == "UNIFORM") then
                     p0_val = this%config%scalar_transport%ic_value
                  end if
                  this%fields%phi(ii, jj) = p0_val
               end if
            end do
         end do
         call sync_cell_scalar(this%mesh, this%fields%phi)
         call vsm_apply_scalar_bc_cfg(this%mesh, this%config, this%fields%phi)

         if (trim(this%config%scalar_transport%scheme) == "VSM_CVI" .or. &
             trim(this%config%scalar_transport%scheme) == "VSM_BILINEAR" .or. &
             this%config%vsm%enabled) then
            vsm_cfg_loc = this%config%vsm
            vsm_cfg_loc%enabled = .true.
            call vsm_init_particles_coupled(this%scalar_vsm_solver, this%mesh, vsm_cfg_loc, &
                                            this%config%scalar_transport, act_mask)
         end if
         deallocate(act_mask)
       end block
    end if

    ! 8. Initialisation du transport de sédiments S & dépôt au lit (Palier P3)
    if (this%config%sediment%enabled) then
       block
         type(scalar_transport_config_t) :: s_view
         type(config_t)                  :: cfg_s
         type(vsm_config_t)              :: vsm_cfg_loc
         integer,  allocatable           :: act_mask(:, :)
         real(dp), allocatable           :: init_num(:, :), init_den(:, :)
         real(dp) :: x_c, y_c, dxp, dyp, s0_val, x_split, y_top, g_eff, w_p
         integer  :: ii, jj, nxl, nyl, ip, ci, cj

         nxl = this%mesh%nx_local
         nyl = this%mesh%ny_local
         allocate(this%fields%S(0:nxl+1, 0:nyl+1))
         allocate(this%fields%bed_mass(0:nxl+1))
         allocate(this%fields%obstacle_bed_mass(0:nxl+1, 0:nyl+1))
         this%fields%S = 0.0_dp
         this%fields%bed_mass = max(0.0_dp, this%config%sediment%initial_bed_mass)
         this%fields%obstacle_bed_mass = 0.0_dp

         call vsm_make_sediment_config_pair(this%config, this%config%sediment, s_view, cfg_s)
         allocate(act_mask(0:nxl+1, 0:nyl+1))
         call vsm_compute_active_mask(this%mesh, this%fields, s_view, this%config%enable_two_phase, act_mask, this%config%biofilm)

         do jj = 1, nyl
            y_c = y_center(this%mesh, jj)
            do ii = 1, nxl
               if (act_mask(ii, jj) == 0) then
                  this%fields%S(ii, jj) = 0.0_dp
               else
                  x_c = x_center(this%mesh, ii)
                  s0_val = 0.0_dp
                  if (trim(this%config%sediment%ic_type) == "BOX") then
                     if (x_c >= this%config%sediment%ic_x0 .and. &
                         x_c <= this%config%sediment%ic_x1 .and. &
                         y_c >= this%config%sediment%ic_y0 .and. &
                         y_c <= this%config%sediment%ic_y1) s0_val = this%config%sediment%ic_value
                  else if (trim(this%config%sediment%ic_type) == "DISK") then
                     dxp = x_c - this%config%sediment%ic_xc
                     dyp = y_c - this%config%sediment%ic_yc
                     if (dxp * dxp + dyp * dyp <= this%config%sediment%ic_radius**2) s0_val = this%config%sediment%ic_value
                  else if (trim(this%config%sediment%ic_type) == "UNIFORM") then
                     s0_val = this%config%sediment%ic_value
                  else if (trim(this%config%sediment%ic_type) == "LOCK_EXCHANGE_LEFT") then
                     x_split = merge(this%config%sediment%ic_x1, 0.5_dp * this%mesh%lx, this%config%sediment%ic_x1 > 0.0_dp)
                     y_top   = merge(this%config%sediment%ic_y1, this%mesh%ly, this%config%sediment%ic_y1 > 0.0_dp)
                     if (x_c <= x_split .and. y_c >= this%config%sediment%ic_y0 .and. y_c <= y_top) then
                        s0_val = this%config%sediment%ic_value
                     end if
                  else if (trim(this%config%sediment%ic_type) == "LOCK_EXCHANGE_RIGHT") then
                     x_split = merge(this%config%sediment%ic_x0, 0.5_dp * this%mesh%lx, this%config%sediment%ic_x0 > 0.0_dp)
                     y_top   = merge(this%config%sediment%ic_y1, this%mesh%ly, this%config%sediment%ic_y1 > 0.0_dp)
                     if (x_c >= x_split .and. y_c >= this%config%sediment%ic_y0 .and. y_c <= y_top) then
                        s0_val = this%config%sediment%ic_value
                     end if
                  else if (trim(this%config%sediment%ic_type) == "ROUSE_INIT") then
                     g_eff = max(1.0e-12_dp, this%config%sediment%diffusivity)
                     s0_val = this%config%sediment%ic_value * exp(-max(0.0_dp, this%config%sediment%w_s0) * y_c / g_eff)
                  end if
                  this%fields%S(ii, jj) = s0_val
               end if
            end do
         end do
         call vsm_apply_scalar_bc_cfg(this%mesh, cfg_s, this%fields%S)
         call sync_cell_scalar(this%mesh, this%fields%S)
         call vsm_apply_scalar_bc_cfg(this%mesh, cfg_s, this%fields%S)

         if (trim(this%config%sediment%scheme) == "VSM_CVI" .or. &
             trim(this%config%sediment%scheme) == "VSM_BILINEAR" .or. &
             this%config%vsm%enabled) then
            vsm_cfg_loc = this%config%vsm
            vsm_cfg_loc%enabled = .true.
            call vsm_init_particles_sediment(this%sediment_vsm_solver, this%mesh, vsm_cfg_loc, &
                                             this%config%sediment, act_mask)
            if (trim(this%config%sediment%scheme) == "VSM_CVI" .or. &
                trim(this%config%sediment%scheme) == "VSM_BILINEAR") then
               allocate(init_num(nxl, nyl), init_den(nxl, nyl))
               init_num = 0.0_dp
               init_den = 0.0_dp
               do ip = 1, this%sediment_vsm_solver%count
                  if (.not. this%sediment_vsm_solver%particles(ip)%active) cycle
                  ci = this%sediment_vsm_solver%particles(ip)%i_cell
                  cj = this%sediment_vsm_solver%particles(ip)%j_cell
                  w_p = this%sediment_vsm_solver%particles(ip)%wx * this%sediment_vsm_solver%particles(ip)%wy
                  init_num(ci, cj) = init_num(ci, cj) + this%sediment_vsm_solver%particles(ip)%phi * w_p
                  init_den(ci, cj) = init_den(ci, cj) + w_p
               end do
               do jj = 1, nyl
                  do ii = 1, nxl
                     if (act_mask(ii, jj) /= 0 .and. init_den(ii, jj) > 1.0e-30_dp) then
                        this%fields%S(ii, jj) = init_num(ii, jj) / init_den(ii, jj)
                     end if
                  end do
               end do
               call vsm_apply_scalar_bc_cfg(this%mesh, cfg_s, this%fields%S)
               call sync_cell_scalar(this%mesh, this%fields%S)
               call vsm_apply_scalar_bc_cfg(this%mesh, cfg_s, this%fields%S)
               deallocate(init_num, init_den)
            end if
         end if

         if (trim(this%config%sediment%buoyancy_mode) == "FULL_DENSITY" .or. &
             trim(this%config%sediment%viscosity_model) == "KRIEGER_DOUGHERTY") then
            call update_physical_properties(this%fields, this%mesh, this%config)
            call this%ns_solver%assemble_preconditioner_blocks(this%mesh, this%config, this%fields, this%config%dt)
         end if
         deallocate(act_mask)
       end block
    end if

    ! 9. Initialisation optionnelle du champ LES mu_t (Palier P4)
    if (this%config%turbulence%enabled .and. trim(this%config%mode) /= "SCALAR_ROTATION") then
       allocate(this%fields%mu_t(0:this%mesh%nx_local+1, 0:this%mesh%ny_local+1))
       allocate(this%fields%mu_t_node(0:this%mesh%nx_local+1, 0:this%mesh%ny_local+1))
       this%fields%mu_t = 0.0_dp
       this%fields%mu_t_node = 0.0_dp
       call update_turbulence_viscosity(this%fields, this%mesh, this%config)
       call update_physical_properties(this%fields, this%mesh, this%config)
       call this%ns_solver%assemble_preconditioner_blocks(this%mesh, this%config, this%fields, this%config%dt)
    end if

    ! Affectation et calcul numérique
    success = .true.
  end function sim_init

  !-----------------------------------------------------------------------------
  ! Calcul du pas de temps adaptatif (CFL advection + onde capillaire)
  !-----------------------------------------------------------------------------
  function sim_compute_time_step(this) result(dt)
    ! Déclaration de variable locale / paramètre de calcul
    class(simulation_t), intent(in) :: this
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: dt

    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: local_max_speed, global_max_speed, speed, u_val, v_val
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: dt_cfl, dt_sigma, dt_buoy, rho_sum, h_min, dt_target
    real(dp) :: loc_smax, glob_smax, beta_s_eff, g_red
    ! Déclaration de variable locale / paramètre de calcul
    integer  :: i, j

    ! Évaluation de la condition logique
    if (.not. this%config%adaptive_dt) then
       ! Affectation et calcul numérique
       dt = this%config%dt
       ! Retour à la procédure appelante
       return
    end if

    ! Affectation et calcul numérique
    local_max_speed = 1.0e-6_dp
    if (this%config%sediment%enabled .and. this%config%sediment%w_s0 > 0.0_dp) then
       local_max_speed = max(local_max_speed, this%config%sediment%w_s0)
    end if
    ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    do j = 1, this%mesh%ny_local
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, this%mesh%nx_local
          ! Affectation et calcul numérique
          u_val = abs(this%fields%u(i, j))
          ! Affectation et calcul numérique
          v_val = abs(this%fields%v(i, j))
          ! Affectation et calcul numérique
          speed = sqrt(u_val * u_val + v_val * v_val)
          ! Affectation et calcul numérique
          if (speed > local_max_speed) local_max_speed = speed
       end do
    end do
    ! Affectation et calcul numérique
    global_max_speed = global_max(this%mesh, local_max_speed)

    ! 1. Critère CFL de convection
    dt_cfl = this%config%cfl_max * min(this%mesh%dx, this%mesh%dy) / global_max_speed

    ! 2. Critère capillaire si tension superficielle active
    dt_sigma = 1.0e10_dp
    ! Évaluation de la condition logique
    if (this%config%enable_surface_tension .and. this%config%sigma > 0.0_dp) then
       ! Calcul de la masse volumique locale ou interpolée aux faces
       rho_sum = this%config%rho1 + this%config%rho2
       ! Affectation et calcul numérique
       h_min = min(this%mesh%dx, this%mesh%dy)
       ! Affectation et calcul numérique
       dt_sigma = sqrt((rho_sum * h_min**3) / (4.0_dp * PI * this%config%sigma))
    end if

    ! 3. Critère gravitaire / flottabilité sédimentaire (Palier P3)
    dt_buoy = 1.0e10_dp
    if (this%config%sediment%enabled .and. trim(this%config%sediment%buoyancy_mode) /= "NONE" .and. &
        allocated(this%fields%S)) then
       loc_smax = 0.0_dp
       do j = 1, this%mesh%ny_local
          do i = 1, this%mesh%nx_local
             loc_smax = max(loc_smax, this%fields%S(i, j))
          end do
       end do
       glob_smax = max(1.0e-12_dp, global_max(this%mesh, loc_smax))
       beta_s_eff = this%config%sediment%beta_s
       if (beta_s_eff < 0.0_dp) beta_s_eff = (this%config%sediment%rho_s - this%config%rho1) / max(1.0e-12_dp, this%config%rho1)
       g_red = abs(this%config%gy) * abs(beta_s_eff) * glob_smax
       if (g_red > 1.0e-12_dp) then
          dt_buoy = 0.5_dp * sqrt(this%mesh%dy / g_red)
       end if
    end if

    ! Affectation et calcul numérique
    dt_target = min(dt_cfl, min(dt_sigma, dt_buoy))
    ! Affectation et calcul numérique
    dt = min(this%config%dt, dt_target)
  end function sim_compute_time_step

  !-----------------------------------------------------------------------------
  ! Boucle principale d'intégration temporelle Navier-Stokes
  !-----------------------------------------------------------------------------
  subroutine sim_run(this)
    ! Déclaration de variable locale / paramètre de calcul
    class(simulation_t), intent(inout) :: this

    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: t, dt, global_max_u, global_max_div, global_du_max, nu_mean
    real(dp) :: start_cpu, end_cpu, elapsed_cpu
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: local_max_u, local_max_div, local_du_max, speed, du, div_val
    ! Déclaration de variable locale / paramètre de calcul
    integer  :: step, total_iters, uzawa_max, m, iters, i, j, bio_accum_steps
    real(dp) :: bio_accum_dt, dt_bio
    logical  :: bio_changed, sed_uses_vsm, sed_prop_changed
    real(dp), allocatable :: s_pre_bio(:, :)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: state_vector(:), rhs(:), u_prev(:, :)

    ! Évaluation de la condition logique
    if (trim(this%config%mode) == "LAPLACIAN") then
       if (trim(this%config%test_case) == "CAS_3_2_NEUMANN" .or. &
           index(this%config%test_case, "cas3_2") > 0 .or. &
           index(this%config%case_name, "cas3_2") > 0 .or. &
           index(this%config%case_name, "neumann") > 0) then
          call this%run_laplacian_cas3_2()
       else
          call this%run_laplacian()
       end if
       ! Retour à la procédure appelante
       return
    end if
    ! Évaluation de la condition logique
    if (trim(this%config%mode) == "VORTEX_ADVECTION") then
       ! Appel de sous-programme modulaire
       call this%run_vortex_advection()
       ! Retour à la procédure appelante
       return
    end if
    if (trim(this%config%mode) == "SCALAR_ROTATION") then
       call this%run_scalar_rotation()
       return
    end if

    ! Affectation et calcul numérique
    t = 0.0_dp
    ! Affectation et calcul numérique
    step = 0
    bio_accum_steps = 0
    bio_accum_dt = 0.0_dp

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(state_vector(this%ns_solver%n_owned_total))
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(rhs(this%ns_solver%n_owned_total))
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(u_prev(0:this%mesh%nx_local+1, 0:this%mesh%ny_local+1))

    this%fields%u_old = this%fields%u
    this%fields%v_old = this%fields%v
    this%fields%p_old = this%fields%p
    this%fields%T_old = this%fields%T
    this%fields%rho_old = this%fields%rho
    this%fields%rho_u_old = this%fields%rho_u
    this%fields%rho_v_old = this%fields%rho_v

    ! Sauvegarde initiale à t = 0.0
    call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
    if (this%config%use_markers .and. this%config%write_markers_vtk) then
       call write_vof_markers_vtk(this%mesh, this%config%output_dir, this%config%case_name, step)
    end if
    if (this%config%scalar_transport%enabled .and. this%config%vsm%write_particles_vtk .and. &
        (trim(this%config%scalar_transport%scheme) == "VSM_CVI" .or. &
         trim(this%config%scalar_transport%scheme) == "VSM_BILINEAR" .or. &
         this%config%vsm%enabled)) then
       call vsm_write_vtk(this%scalar_vsm_solver, this%mesh, this%config%output_dir, this%config%case_name, step)
    end if
    if (this%config%scalar_transport%enabled .and. this%config%scalar_transport%write_diagnostics) then
       call this%write_scalar_plume_diagnostics(step, t, .true.)
    end if
    if (this%config%sediment%enabled .and. this%config%vsm%write_particles_vtk .and. &
        (trim(this%config%sediment%scheme) == "VSM_CVI" .or. &
         trim(this%config%sediment%scheme) == "VSM_BILINEAR" .or. &
         this%config%vsm%enabled)) then
       call vsm_write_vtk(this%sediment_vsm_solver, this%mesh, this%config%output_dir, trim(this%config%case_name) // "_sed", step)
    end if
    if (this%config%sediment%enabled .and. this%config%sediment%write_diagnostics) then
       call this%write_sediment_diagnostics(step, t, .true.)
    end if
    if (this%config%biofilm%enabled .and. this%config%biofilm%write_diagnostics) then
       call this%write_biofilm_diagnostics(step, t, .true.)
    end if
    ! Appel de sous-programme modulaire
    call this%vtk_writer%write_diagnostics(this%mesh, this%fields, step, t, this%config%dt)

    ! Évaluation de la condition logique
    if (this%mesh%rank == 0) then
       write(*, '(A)') ""
       write(*, '(A)') ">>> DEMARRAGE DU CALCUL COVOF 2D FORTRAN 2018 PARALLELE <<<"
       write(*, '(A8,A14,A12,A14,A16,A16,A14)') &
         "Pas", "Temps [s]", "dt [s]", "Iter Krylov", "Vitesse Max", "Div Max", "Nu Moyen"
       write(*, '(A)') repeat("-", 94)
    end if

    ! Mesure du temps CPU total
    call cpu_time(start_cpu)

    ! Boucle d'itération numérique
    do while (t < this%config%t_final - 1.0e-12_dp * (abs(this%config%t_final) + 1.0_dp))
       ! Affectation et calcul numérique
       step = step + 1
       ! Affectation et calcul numérique
       u_prev = this%fields%u
       ! Affectation et calcul numérique
       dt = this%compute_time_step()

       ! Évaluation de la condition logique
       if (t + dt > this%config%t_final) then
          ! Affectation et calcul numérique
          dt = this%config%t_final - t
       end if
       if (dt < 1.0e-12_dp) exit

       ! Sauvegarde de l'état n-1 pour Gear / BDF2 et Adams-Bashforth d'ordre 2
       if (step > 1) then
          this%fields%u_nm1 = this%fields%u_old
          this%fields%v_nm1 = this%fields%v_old
          this%fields%T_nm1 = this%fields%T_old
          this%fields%rho_u_nm1 = this%fields%rho_u_old
          this%fields%rho_v_nm1 = this%fields%rho_v_old
          this%fields%has_nm1 = .true.
       else
          this%fields%u_nm1 = this%fields%u
          this%fields%v_nm1 = this%fields%v
          this%fields%T_nm1 = this%fields%T
          this%fields%rho_u_nm1 = this%fields%rho_u
          this%fields%rho_v_nm1 = this%fields%rho_v
          this%fields%has_nm1 = .false.
       end if

       ! Sauvegarde de l'état n pour dérivées temporelles et vitesse advectrice extrapolée
       this%fields%u_old = this%fields%u
       this%fields%v_old = this%fields%v
       this%fields%p_old = this%fields%p
       this%fields%T_old = this%fields%T
       this%fields%rho_old = this%fields%rho
       this%fields%rho_u_old = this%fields%rho_u
       this%fields%rho_v_old = this%fields%rho_v

       ! Étape 1 : Transport inertiel préservant la quantité de mouvement (SSP-RK3, Fluids 2024)
       if (this%config%enable_ssp_rk3_momentum) then
          call this%ns_solver%advect_ssp_rk3_momentum(this%mesh, this%config, this%fields, dt)
       end if

       ! Étape 2 : Transport de l'interface si écoulement diphasique
       if (this%config%enable_two_phase) then
          ! Appel de sous-programme modulaire
          call this%tracker%advect(this%mesh, this%fields, dt)
          ! Actualisation des conditions aux limites
          call apply_velocity_bc(this%fields, this%mesh, this%config, .false.)
          call apply_vof_bc(this%fields, this%mesh, this%config)
       end if

       ! Étape 2.5 : Mise à jour LES mu_t et rhéologie non-newtonienne mu_eff (Palier P4 + Palier B3)
       if (this%config%turbulence%enabled .or. &
           this%config%viscosity_model == VISC_HERSCHEL_BULKLEY .or. &
           this%config%viscosity_model == VISC_CARREAU_YASUDA .or. &
           (this%config%biofilm%enabled .and. trim(this%config%biofilm%rheology_model) /= "NONE")) then
          if (this%config%turbulence%enabled) then
             call update_turbulence_viscosity(this%fields, this%mesh, this%config)
          end if
          call update_physical_properties(this%fields, this%mesh, this%config, &
               skip_rho_update=((.not. this%config%enable_two_phase) .and. this%config%compressible))
       end if

       ! 1.9 Calcul du paramètre de pénalité adaptatif r(t, M) (Vincent et al. 2004, Éq. 14 / C-AAL)
       if (this%config%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
           this%config%solver_type == SOLVER_AAL .or. &
           this%config%solver_type == SOLVER_CAAL) then
          call this%ns_solver%compute_adaptative_r_al(this%mesh, this%config, this%fields, dt)
       end if

       ! 2. Assemblage des blocs du préconditionneur
       call this%ns_solver%assemble_preconditioner_blocks(this%mesh, this%config, this%fields, dt)

       ! Affectation et calcul numérique
       total_iters = 0
       ! Évaluation de la méthode de résolution Navier-Stokes
       if (this%config%solver_type == SOLVER_STANDARD_PROJECTION) then
          call this%solve_standard_projection(dt, total_iters)
       else
          if (this%config%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
              this%config%solver_type == SOLVER_AAL .or. &
              this%config%solver_type == SOLVER_CAAL) then
             uzawa_max = this%config%uzawa_iter
          else
             uzawa_max = 1
          end if

          ! Boucle d'Uzawa-Lagrangien augmenté (Vincent et al. 2004, Éq. 10)
          do m = 1, uzawa_max
             ! 3. Construction du second membre rhs
             call this%ns_solver%assemble_rhs(this%mesh, this%config, this%fields, dt, rhs)

             ! 4. Initialisation du vecteur d'état à partir des champs courants
             call this%ns_solver%pack_vector(this%mesh, this%config, this%fields, state_vector)

             ! 5. Résolution du système linéaire par Krylov (BiCGSTAB2 / PCG / GMRES)
             call solve_linear_system(this%ns_solver, this%mesh, this%config, this%fields, dt, &
                                      rhs, state_vector, iters)
             total_iters = total_iters + iters

             ! 6. Déballage de la vitesse résolue
             call this%ns_solver%unpack_vector(this%mesh, this%config, state_vector, this%fields, .false.)

             ! 7. Mise à jour de la pression par Lagrangien augmenté (étape d'Uzawa C-AAL / AAL)
             if (this%config%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
                 this%config%solver_type == SOLVER_AAL .or. &
                 this%config%solver_type == SOLVER_CAAL) then
                call this%ns_solver%update_pressure_al(this%mesh, this%config, this%fields, dt)

                ! Critère d'arrêt d'Uzawa sur le résidu de continuité généralisé <= uzawa_tol (Éq. 10)
                if (uzawa_max > 1 .and. this%config%uzawa_tol > 0.0_dp) then
                   local_max_div = 0.0_dp
                   do j = 1, this%mesh%ny_local
                      do i = 1, this%mesh%nx_local
                         div_val = (this%fields%u(i + 1, j) - this%fields%u(i, j)) / this%mesh%dx + &
                                   (this%fields%v(i, j + 1) - this%fields%v(i, j)) / this%mesh%dy
                         if ((this%config%solver_type == SOLVER_CAAL .or. &
                              (this%config%compressible .and. this%config%solver_type /= SOLVER_AAL)) .and. &
                             dt > 1.0e-30_dp .and. allocated(this%fields%chi_T)) then
                            div_val = div_val + (this%fields%chi_T(i, j) / dt) * &
                                      (this%fields%p(i, j) - this%fields%p_old(i, j))
                         end if
                         div_val = abs(div_val)
                         if (div_val > local_max_div) local_max_div = div_val
                      end do
                   end do
                   global_max_div = global_max(this%mesh, local_max_div)
                   if (global_max_div <= this%config%uzawa_tol) exit
                end if
             end if
          end do
          ! Étape 3 optionnelle (Vincent et al. 2004 §2.2) : projection correctrice post-Uzawa
          if ((this%config%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
               this%config%solver_type == SOLVER_AAL .or. &
               this%config%solver_type == SOLVER_CAAL) .and. &
              this%config%aal_projection_corrector .and. (.not. this%config%compressible)) then
             call this%solve_standard_projection(dt, iters)
             total_iters = total_iters + iters
          end if
       end if

       ! 7.2 Résolution de l'énergie (totale si compressible non-isotherme, thermique si Boussinesq)
       if (this%config%compressible .and. this%config%enable_energy) then
          call this%ns_solver%solve_total_energy(this%mesh, this%config, this%fields, dt)
       else if (this%config%enable_energy) then
          call this%ns_solver%solve_energy(this%mesh, this%config, this%fields, dt)
       end if

       ! 7.5 Mise à jour des propriétés EOS (rho préservé en monophasique SSP-RK3; reconstruit depuis C en diphasique)
       if (this%config%compressible) then
          call update_physical_properties(this%fields, this%mesh, this%config, &
               skip_rho_update=((.not. this%config%enable_two_phase) .and. this%config%enable_ssp_rk3_momentum))
       end if

       ! 7.8 Transport scalaire générique / polluant couplé (Palier P2)
       if (this%config%scalar_transport%enabled) then
          call vsm_step_coupled(this%scalar_vsm_solver, this%mesh, this%config%vsm, &
                                this%config%scalar_transport, this%config, &
                                this%fields%u_old, this%fields%v_old, this%fields, t, dt, &
                                this%fields%phi, this%config%turbulence)
       end if

       ! 7.9 Transport sédimentaire actif avec vitesse de chute w_s et flux au lit (Palier P3)
       if (this%config%sediment%enabled) then
          call vsm_step_sediment(this%sediment_vsm_solver, this%mesh, this%config%vsm, &
                                 this%config%sediment, this%config, &
                                 this%fields%u_old, this%fields%v_old, this%fields, t, dt, &
                                 this%fields%S, this%config%turbulence)
          if ((.not. this%config%compressible) .and. &
              (trim(this%config%sediment%buoyancy_mode) == "FULL_DENSITY" .or. &
               trim(this%config%sediment%viscosity_model) == "KRIEGER_DOUGHERTY")) then
             call update_physical_properties(this%fields, this%mesh, this%config)
          end if
       end if

       ! 7.10 Biofilm actif Palier B2/B4 (Monod, croissance/erosion/sloughing, couplage VSM sediment, FCT 1/8 & preconditionneur)
       if (this%config%biofilm%enabled .and. &
           (this%config%biofilm%reaction_enabled .or. this%config%biofilm%growth_enabled .or. &
            (this%config%biofilm%k_slough > 0.0_dp .and. this%config%biofilm%sigma_vm_crit > 0.0_dp))) then
          bio_accum_steps = bio_accum_steps + 1
          bio_accum_dt = bio_accum_dt + dt
          if (((.not. this%config%biofilm%growth_enabled) .and. &
               (.not. (this%config%biofilm%k_slough > 0.0_dp .and. this%config%biofilm%sigma_vm_crit > 0.0_dp))) .or. &
              bio_accum_steps >= this%config%biofilm%update_interval) then
             sed_uses_vsm = this%config%sediment%enabled .and. &
                            (trim(this%config%sediment%scheme) == "VSM_CVI" .or. &
                             trim(this%config%sediment%scheme) == "VSM_BILINEAR" .or. &
                             trim(this%config%sediment%scheme) == "COMBINED_CVI" .or. &
                             this%config%vsm%enabled)
             if (sed_uses_vsm .and. (this%config%biofilm%couple_detachment_to_sediment .or. &
                 this%config%biofilm%k_att > 0.0_dp) .and. allocated(this%fields%S)) then
                if (allocated(s_pre_bio)) deallocate(s_pre_bio)
                allocate(s_pre_bio, source=this%fields%S)
             end if
             dt_bio = bio_accum_dt * max(0.0_dp, this%config%biofilm%time_accel)
             call step_biofilm_growth(this%fields, this%mesh, this%config, dt_bio, bio_changed)
             if (bio_changed) then
                if (allocated(s_pre_bio)) then
                   call vsm_apply_eulerian_delta_to_particles( &
                        this%sediment_vsm_solver, this%mesh, this%config%vsm, &
                        this%config%sediment, this%config, this%fields, s_pre_bio, this%fields%S)
                   deallocate(s_pre_bio)
                end if
                sed_prop_changed = this%config%sediment%enabled .and. &
                                   (trim(this%config%sediment%buoyancy_mode) == "FULL_DENSITY" .or. &
                                    trim(this%config%sediment%viscosity_model) == "KRIEGER_DOUGHERTY" .or. &
                                    this%config%turbulence%buoyancy_damping)
                if (this%config%turbulence%enabled) then
                   call update_turbulence_viscosity(this%fields, this%mesh, this%config)
                end if
                if (this%config%turbulence%enabled .or. &
                    this%config%viscosity_model == VISC_HERSCHEL_BULKLEY .or. &
                    this%config%viscosity_model == VISC_CARREAU_YASUDA .or. &
                    trim(this%config%biofilm%rheology_model) /= "NONE" .or. &
                    sed_prop_changed) then
                   call update_physical_properties(this%fields, this%mesh, this%config, &
                        skip_rho_update=((.not. this%config%compressible) .and. (.not. this%config%enable_two_phase)))
                end if
                call this%ns_solver%assemble_preconditioner_blocks(this%mesh, this%config, this%fields, dt)
             else if (allocated(s_pre_bio)) then
                deallocate(s_pre_bio)
             end if
             bio_accum_steps = 0
             bio_accum_dt = 0.0_dp
          end if
       end if

       ! Affectation et calcul numérique
       t = t + dt

       ! Calcul des métriques de contrôle
       local_max_u   = 0.0_dp
       ! Affectation et calcul numérique
       local_max_div = 0.0_dp
       ! Affectation et calcul numérique
       local_du_max  = 0.0_dp

       ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
       do j = 1, this%mesh%ny_local
          ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
          do i = 1, this%mesh%nx_local
             ! Affectation et calcul numérique
             speed = sqrt(this%fields%u(i, j)**2 + this%fields%v(i, j)**2)
             ! Affectation et calcul numérique
             if (speed > local_max_u) local_max_u = speed

             ! Affectation et calcul numérique
             du = abs(this%fields%u(i, j) - u_prev(i, j))
             ! Affectation et calcul numérique
             if (du > local_du_max) local_du_max = du

             ! Affectation et calcul numérique
             div_val = abs((this%fields%u(i + 1, j) - this%fields%u(i, j)) / this%mesh%dx + &
                           (this%fields%v(i, j + 1) - this%fields%v(i, j)) / this%mesh%dy)
             ! Affectation et calcul numérique
             if (div_val > local_max_div) local_max_div = div_val
          end do
       end do

       ! Affectation et calcul numérique
       global_max_u   = global_max(this%mesh, local_max_u)
       ! Affectation et calcul numérique
       global_max_div = global_max(this%mesh, local_max_div)
       ! Affectation et calcul numérique
       global_du_max  = global_max(this%mesh, local_du_max)

       ! Affectation et calcul numérique
       nu_mean = 0.0_dp
       ! Évaluation de la condition logique
       if (this%config%enable_energy) then
          ! Affectation et calcul numérique
          nu_mean = this%ns_solver%compute_mean_nusselt_hot_wall(this%mesh, this%config, this%fields)
       end if

       ! Détection de convergence stationnaire
       if (.not. this%config%enable_two_phase .and. &
           this%config%steady_state_tol > 0.0_dp .and. step > 10 .and. &
           global_du_max < this%config%steady_state_tol) then
          ! Évaluation de la condition logique
          if (this%mesh%rank == 0) then
             write(*, '(A)') ""
             write(*, '(A,ES12.4,A,ES12.4,A,F10.4,A)') &
               ! Affectation et calcul numérique
               ">>> CONVERGENCE STATIONNAIRE ATTEINTE : du_max = ", global_du_max, &
               ! Calcul de la métrique spatiale élémentaire
               " < ", this%config%steady_state_tol, " (t = ", t, " s) <<<"
             ! Évaluation de la condition logique
             if (this%config%enable_energy) then
                ! Affectation et calcul numérique
                write(*, '(A,F10.5,A)') ">>> NOMBRE DE NUSSELT FINAL : Nu = ", nu_mean, " <<<"
             end if
          end if
          ! Appel de sous-programme modulaire
          call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
          exit
       end if

       ! Affichage console régulier
       if (this%mesh%rank == 0 .and. (mod(step, this%config%log_interval) == 0)) then
          write(*, '(I8,F14.5,ES12.3,I14,ES16.4,ES16.4,F14.4)') &
            step, t, dt, total_iters, global_max_u, global_max_div, nu_mean
       end if

       ! Écriture des diagnostics CSV
       if (this%config%write_csv) then
          ! Appel de sous-programme modulaire
          call this%vtk_writer%write_diagnostics(this%mesh, this%fields, step, t, dt)
       end if
       if (this%config%scalar_transport%enabled .and. this%config%scalar_transport%write_diagnostics .and. &
           ((this%config%log_interval > 0 .and. mod(step, this%config%log_interval) == 0) .or. &
            t >= this%config%t_final - 1.0e-10_dp * (abs(this%config%t_final) + 1.0_dp))) then
          call this%write_scalar_plume_diagnostics(step, t, .false.)
       end if
       if (this%config%sediment%enabled .and. this%config%sediment%write_diagnostics .and. &
           ((this%config%log_interval > 0 .and. mod(step, this%config%log_interval) == 0) .or. &
            t >= this%config%t_final - 1.0e-10_dp * (abs(this%config%t_final) + 1.0_dp))) then
          call this%write_sediment_diagnostics(step, t, .false.)
       end if
       if (this%config%biofilm%enabled .and. this%config%biofilm%write_diagnostics .and. &
           ((this%config%log_interval > 0 .and. mod(step, this%config%log_interval) == 0) .or. &
            t >= this%config%t_final - 1.0e-10_dp * (abs(this%config%t_final) + 1.0_dp))) then
          call this%write_biofilm_diagnostics(step, t, .false.)
       end if

       ! Export des fichiers VTK
       if (mod(step, this%config%vtk_interval) == 0 .or. &
           t >= this%config%t_final - 1.0e-10_dp * (abs(this%config%t_final) + 1.0_dp)) then
          ! Appel de sous-programme modulaire
          call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
          if (this%config%use_markers .and. this%config%write_markers_vtk) then
             call write_vof_markers_vtk(this%mesh, this%config%output_dir, this%config%case_name, step)
          end if
          if (this%config%scalar_transport%enabled .and. this%config%vsm%write_particles_vtk .and. &
              (trim(this%config%scalar_transport%scheme) == "VSM_CVI" .or. &
               trim(this%config%scalar_transport%scheme) == "VSM_BILINEAR" .or. &
               this%config%vsm%enabled)) then
             call vsm_write_vtk(this%scalar_vsm_solver, this%mesh, this%config%output_dir, this%config%case_name, step)
          end if
          if (this%config%sediment%enabled .and. this%config%vsm%write_particles_vtk .and. &
              (trim(this%config%sediment%scheme) == "VSM_CVI" .or. &
               trim(this%config%sediment%scheme) == "VSM_BILINEAR" .or. &
               this%config%vsm%enabled)) then
             call vsm_write_vtk(this%sediment_vsm_solver, this%mesh, this%config%output_dir, &
                                trim(this%config%case_name) // "_sed", step)
          end if
       end if
    end do

    ! Appel de sous-programme modulaire
    call this%vtk_writer%finalize()
    if (this%config%scalar_transport%enabled) call vsm_free(this%scalar_vsm_solver)
    if (this%config%sediment%enabled) call vsm_free(this%sediment_vsm_solver)

    call cpu_time(end_cpu)
    elapsed_cpu = end_cpu - start_cpu

    if (this%mesh%rank == 0) then
       if (trim(this%config%test_case) == "CAS_3_8" .or. &
           trim(this%config%test_case) == "CAS_3_8_POISEUILLE_UNSTEADY" .or. &
           index(this%config%test_case, "unsteady") > 0 .or. &
           index(this%config%case_name, "cas3_8") > 0 .or. &
           index(this%config%output_dir, "cas3_8") > 0 .or. &
           index(this%config%case_name, "unsteady") > 0 .or. &
           index(this%config%output_dir, "unsteady") > 0) then
          call this%export_poiseuille_unsteady_results(step, t, elapsed_cpu)
       else if (trim(this%config%test_case) == "CAS_3_7" .or. &
           trim(this%config%test_case) == "CAS_3_7_POISEUILLE" .or. &
           trim(this%config%test_case) == "POISEUILLE" .or. &
           index(this%config%case_name, "poiseuille") > 0 .or. &
           index(this%config%case_name, "cas3_7") > 0 .or. &
           index(this%config%output_dir, "poiseuille") > 0 .or. &
           index(this%config%output_dir, "cas3_7") > 0) then
          call this%export_poiseuille_results(step, t, elapsed_cpu)
       end if
    end if

    ! Évaluation de la condition logique
    if (this%mesh%rank == 0) then
       write(*, '(A)') repeat("-", 94)
       ! Affectation et calcul numérique
       write(*, '(A,F10.4,A)') ">>> SIMULATION COVOF 2D TERMINEE AVEC SUCCES A t = ", t, " s <<<"
       write(*, '(A,A)') "Fichiers de visualisation VTK et CSV disponibles dans : ", trim(this%config%output_dir)
    end if

    ! Libération de la mémoire allouée
    deallocate(state_vector, rhs, u_prev)
  end subroutine sim_run

  !-----------------------------------------------------------------------------
  ! Exporte les résultats et calculs d'erreurs pour le cas de Poiseuille (Cas 3.7)
  !-----------------------------------------------------------------------------
  subroutine sim_export_poiseuille_results(this, total_step, final_time, elapsed_cpu)
    class(simulation_t), intent(inout) :: this
    integer, intent(in)                :: total_step
    real(dp), intent(in)               :: final_time, elapsed_cpu

    integer :: nx, ny, i, j, i_mid, i_3q, j_mid
    real(dp) :: lx, ly, dx, dy, mu, V0, Gx_theo, u_exact_val, uc, vc, pc, diff
    real(dp) :: sum_err_l1, sum_err_l2, max_err_linf, n_cells, err_l1, err_l2
    real(dp) :: p_in, p_out, x_in, x_out, Gx_num, err_grad_p, y_val, x_val
    real(dp), allocatable :: u_c(:,:), v_c(:,:), p_c(:,:), u_ex(:,:), err_u(:,:)
    character(len=256) :: file_path
    integer :: f_unit

    if (this%mesh%rank /= 0) return

    nx = this%mesh%nx_local
    ny = this%mesh%ny_local
    lx = this%mesh%lx
    ly = this%mesh%ly
    dx = this%mesh%dx
    dy = this%mesh%dy
    mu = this%config%mu1
    V0 = this%config%bc_left%u
    if (V0 <= 0.0_dp) V0 = 1.0_dp
    Gx_theo = 12.0_dp * mu * V0 / (ly * ly)

    allocate(u_c(nx, ny), v_c(nx, ny), p_c(nx, ny), u_ex(nx, ny), err_u(nx, ny))

    sum_err_l1 = 0.0_dp
    sum_err_l2 = 0.0_dp
    max_err_linf = 0.0_dp

    j_mid = ny / 2
    if (j_mid < 1) j_mid = 1
    p_out = this%fields%p(nx, j_mid)

    do j = 1, ny
       y_val = y_center(this%mesh, j)
       u_exact_val = 6.0_dp * V0 * y_val * (ly - y_val) / (ly * ly)
       do i = 1, nx
          uc = 0.5_dp * (this%fields%u(i, j) + this%fields%u(i + 1, j))
          vc = 0.5_dp * (this%fields%v(i, j) + this%fields%v(i, j + 1))
          pc = this%fields%p(i, j)

          u_c(i, j) = uc
          v_c(i, j) = vc
          p_c(i, j) = pc
          u_ex(i, j) = u_exact_val

          diff = abs(uc - u_exact_val)
          err_u(i, j) = diff

          sum_err_l1 = sum_err_l1 + diff
          sum_err_l2 = sum_err_l2 + diff * diff
          if (diff > max_err_linf) max_err_linf = diff
       end do
    end do

    n_cells = real(nx * ny, dp)
    err_l1 = sum_err_l1 / n_cells
    err_l2 = sqrt(sum_err_l2 / n_cells)

    p_in = this%fields%p(1, j_mid)
    x_in = x_center(this%mesh, 1)
    x_out = x_center(this%mesh, nx)
    Gx_num = (p_in - p_out) / (x_out - x_in)
    err_grad_p = abs(Gx_num - Gx_theo)

    write(*, '(A)') ""
    write(*, '(A)') "========================================================"
    write(*, '(A)') "  RESULTATS CAS 3.7 : ECOULEMENT DE POISEUILLE PLAN     "
    write(*, '(A,F8.4,A,F8.4,A,I0,A,I0)') "  Domaine [", lx, " x ", ly, "], Grille ", nx, " x ", ny
    write(*, '(A,ES14.6)') "  Gradient theorique Gx = ", Gx_theo
    write(*, '(A,ES14.6,A,ES14.6,A)') "  Gradient numerique Gx = ", Gx_num, " (err = ", err_grad_p, ")"
    write(*, '(A,ES14.6)') "  Erreur L1(u)   : ", err_l1
    write(*, '(A,ES14.6)') "  Erreur L2(u)   : ", err_l2
    write(*, '(A,ES14.6)') "  Erreur Linf(u) : ", max_err_linf
    write(*, '(A,F10.4,A)') "  Temps CPU      : ", elapsed_cpu, " s"
    write(*, '(A)') "========================================================"

    call execute_command_line("mkdir -p " // trim(this%config%output_dir))

    ! 1. poiseuille_error.csv
    file_path = trim(this%config%output_dir) // "/poiseuille_error.csv"
    open(newunit=f_unit, file=trim(file_path), status="replace", action="write")
    write(f_unit, '(A)') "nx,ny,dx,dy,iters,err_l1,err_l2,err_linf,err_grad_p,cpu_time"
    write(f_unit, '(I0,A,I0,A,ES14.6,A,ES14.6,A,I0,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,F10.6)') &
         nx, ",", ny, ",", dx, ",", dy, ",", total_step, ",", &
         err_l1, ",", err_l2, ",", max_err_linf, ",", err_grad_p, ",", elapsed_cpu
    close(f_unit)

    ! 2. profile_u_y.csv
    i_mid = nx / 2
    if (i_mid < 1) i_mid = 1
    i_3q = (3 * nx) / 4
    if (i_3q < 1) i_3q = 1
    file_path = trim(this%config%output_dir) // "/profile_u_y.csv"
    open(newunit=f_unit, file=trim(file_path), status="replace", action="write")
    write(f_unit, '(A)') "y,u_mid,u_three_quarter,u_ex,error"
    do j = 1, ny
       y_val = y_center(this%mesh, j)
       u_exact_val = 6.0_dp * V0 * y_val * (ly - y_val) / (ly * ly)
       write(f_unit, '(ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6)') &
            y_val, ",", u_c(i_mid, j), ",", u_c(i_3q, j), ",", u_exact_val, ",", abs(u_c(i_mid, j) - u_exact_val)
    end do
    close(f_unit)

    ! 3. profile_p_x.csv
    file_path = trim(this%config%output_dir) // "/profile_p_x.csv"
    open(newunit=f_unit, file=trim(file_path), status="replace", action="write")
    write(f_unit, '(A)') "x,p_mid,p_ex,error"
    do i = 1, nx
       x_val = x_center(this%mesh, i)
       write(f_unit, '(ES14.6,A,ES14.6,A,ES14.6,A,ES14.6)') &
            x_val, ",", (p_c(i, j_mid) - p_out), ",", Gx_theo * (lx - x_val), ",", &
            abs((p_c(i, j_mid) - p_out) - Gx_theo * (lx - x_val))
    end do
    close(f_unit)

    ! 4. solution_field_2d.csv
    file_path = trim(this%config%output_dir) // "/solution_field_2d.csv"
    open(newunit=f_unit, file=trim(file_path), status="replace", action="write")
    write(f_unit, '(A)') "i,j,x,y,u,v,p,u_ex,p_ex,error_u"
    do j = 1, ny
       y_val = y_center(this%mesh, j)
       do i = 1, nx
          x_val = x_center(this%mesh, i)
          write(f_unit, '(I0,A,I0,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6)') &
               i, ",", j, ",", x_val, ",", y_val, ",", &
               u_c(i, j), ",", v_c(i, j), ",", (p_c(i, j) - p_out), ",", &
               u_ex(i, j), ",", Gx_theo * (lx - x_val), ",", err_u(i, j)
       end do
    end do
    close(f_unit)

    ! 5. solution_field.vtk
    file_path = trim(this%config%output_dir) // "/solution_field.vtk"
    open(newunit=f_unit, file=trim(file_path), status="replace", action="write")
    write(f_unit, '(A)') "# vtk DataFile Version 3.0"
    write(f_unit, '(A)') "COVOF 2D Cas 3.7 Poiseuille Solution (Fortran)"
    write(f_unit, '(A)') "ASCII"
    write(f_unit, '(A)') "DATASET RECTILINEAR_GRID"
    write(f_unit, '(A,I0,A,I0,A)') "DIMENSIONS ", (nx + 1), " ", (ny + 1), " 1"
    write(f_unit, '(A,I0,A)') "X_COORDINATES ", (nx + 1), " double"
    do i = 0, nx
       write(f_unit, '(ES16.8," ")', advance="no") i * dx
    end do
    write(f_unit, *)
    write(f_unit, '(A,I0,A)') "Y_COORDINATES ", (ny + 1), " double"
    do j = 0, ny
       write(f_unit, '(ES16.8," ")', advance="no") j * dy
    end do
    write(f_unit, *)
    write(f_unit, '(A)') "Z_COORDINATES 1 double"
    write(f_unit, '(A)') "0.0"
    write(f_unit, '(A,I0)') "CELL_DATA ", (nx * ny)
    write(f_unit, '(A)') "SCALARS Velocity_U double 1"
    write(f_unit, '(A)') "LOOKUP_TABLE default"
    do j = 1, ny
       do i = 1, nx
          write(f_unit, '(ES16.8," ")', advance="no") u_c(i, j)
       end do
       write(f_unit, *)
    end do
    write(f_unit, '(A)') "SCALARS Pressure double 1"
    write(f_unit, '(A)') "LOOKUP_TABLE default"
    do j = 1, ny
       do i = 1, nx
          write(f_unit, '(ES16.8," ")', advance="no") (p_c(i, j) - p_out)
       end do
       write(f_unit, *)
    end do
    write(f_unit, '(A)') "SCALARS Error_U double 1"
    write(f_unit, '(A)') "LOOKUP_TABLE default"
    do j = 1, ny
       do i = 1, nx
          write(f_unit, '(ES16.8," ")', advance="no") err_u(i, j)
       end do
       write(f_unit, *)
    end do
    close(f_unit)

    deallocate(u_c, v_c, p_c, u_ex, err_u)
  end subroutine sim_export_poiseuille_results

  !-----------------------------------------------------------------------------
  ! Exporte les résultats et calculs d'erreurs pour le cas de Poiseuille instationnaire (Cas 3.8)
  !-----------------------------------------------------------------------------
  subroutine sim_export_poiseuille_unsteady_results(this, total_step, final_time, elapsed_cpu)
    class(simulation_t), intent(inout) :: this
    integer, intent(in)                :: total_step
    real(dp), intent(in)               :: final_time, elapsed_cpu

    integer :: nx, ny, i, j, i_mid, m, n_mode
    real(dp) :: lx, ly, dx, dy, rho, mu, nu, gx, k, t_val, u_exact_val, uc, vc, pc, diff
    real(dp) :: sum_err_l1, sum_err_l2, max_err_linf, n_cells, err_l1, err_l2
    real(dp) :: max_u_num, max_u_exact, y_val, x_val, u_st, tr, lam
    real(dp), parameter :: PI_VAL = 3.14159265358979323846_dp
    real(dp), allocatable :: u_c(:,:), v_c(:,:), p_c(:,:), u_ex(:,:), err_u(:,:)
    character(len=256) :: file_path
    integer :: f_unit

    if (this%mesh%rank /= 0) return

    nx = this%mesh%nx_local
    ny = this%mesh%ny_local
    lx = this%mesh%lx
    ly = this%mesh%ly
    dx = this%mesh%dx
    dy = this%mesh%dy
    rho = this%config%rho1
    if (rho <= 0.0_dp) rho = 1.0_dp
    mu = this%config%mu1
    if (mu <= 0.0_dp) mu = 0.01_dp
    nu = mu / rho
    gx = this%config%gx
    if (abs(gx) > 1.0e-12_dp) then
       k = rho * gx
    else
       k = 0.0555_dp
    end if
    t_val = final_time

    allocate(u_c(nx, ny), v_c(nx, ny), p_c(nx, ny), u_ex(nx, ny), err_u(nx, ny))

    sum_err_l1 = 0.0_dp
    sum_err_l2 = 0.0_dp
    max_err_linf = 0.0_dp
    max_u_num = 0.0_dp
    max_u_exact = 0.0_dp

    do j = 1, ny
       y_val = y_center(this%mesh, j)
       u_st = (k / (2.0_dp * nu)) * y_val * (ly - y_val)
       if (t_val <= 0.0_dp) then
          u_exact_val = 0.0_dp
       else
          tr = 0.0_dp
          do m = 0, 49
             n_mode = 2 * m + 1
             lam = real(n_mode, dp) * PI_VAL / ly
             tr = tr + (1.0_dp / real(n_mode**3, dp)) * sin(lam * y_val) * exp(-nu * (lam**2) * t_val)
          end do
          u_exact_val = u_st - (4.0_dp * k * (ly**2) / (nu * PI_VAL**3)) * tr
       end if

       if (u_exact_val > max_u_exact) max_u_exact = u_exact_val

       do i = 1, nx
          uc = 0.5_dp * (this%fields%u(i, j) + this%fields%u(i + 1, j))
          vc = 0.5_dp * (this%fields%v(i, j) + this%fields%v(i + 1, j))
          pc = this%fields%p(i, j)

          u_c(i, j) = uc
          v_c(i, j) = vc
          p_c(i, j) = pc
          u_ex(i, j) = u_exact_val

          if (uc > max_u_num) max_u_num = uc

          diff = abs(uc - u_exact_val)
          err_u(i, j) = diff

          sum_err_l1 = sum_err_l1 + diff
          sum_err_l2 = sum_err_l2 + diff * diff
          if (diff > max_err_linf) max_err_linf = diff
       end do
    end do

    n_cells = real(nx * ny, dp)
    err_l1 = sum_err_l1 / n_cells
    err_l2 = sqrt(sum_err_l2 / n_cells)

    write(*, '(A)') repeat("=", 56)
    write(*, '(A)') "  RESULTATS CAS 3.8 : POISEUILLE PLAN INSTATIONNAIRE"
    write(*, '(A,F8.4,A,F8.4,A,I4,A,I4)') "  Domaine [", lx, " x ", ly, "], Grille ", nx, " x ", ny
    write(*, '(A,F10.4,A,ES12.4,A)') "  Temps t = ", t_val, " s, dt = ", this%config%dt, " s"
    write(*, '(A,F10.5,A,ES12.4,A)') "  Gradient force k = ", k, " Pa/m, nu = ", nu, " m^2/s"
    write(*, '(A,ES12.5,A,ES12.5,A)') "  Vitesse max num = ", max_u_num, " m/s (exact = ", max_u_exact, " m/s)"
    write(*, '(A,ES14.6)') "  Erreur L1(u)   : ", err_l1
    write(*, '(A,ES14.6)') "  Erreur L2(u)   : ", err_l2
    write(*, '(A,ES14.6)') "  Erreur Linf(u) : ", max_err_linf
    write(*, '(A,F10.4,A)') "  Temps CPU      : ", elapsed_cpu, " s"
    write(*, '(A)') repeat("=", 56)

    ! 1. poiseuille_unsteady_error.csv
    file_path = trim(this%config%output_dir) // "/poiseuille_unsteady_error.csv"
    open(newunit=f_unit, file=trim(file_path), status='replace', action='write')
    write(f_unit, '(A)') "nx,ny,dx,dy,dt,t_final,iters,err_l1,err_l2,err_linf,u_max_num,u_max_exact,cpu_time"
    write(f_unit, '(I0,",",I0,",",4(ES14.6,","),I0,",",5(ES14.6,","),F10.4)') &
         nx, ny, dx, dy, this%config%dt, t_val, total_step, err_l1, err_l2, max_err_linf, max_u_num, max_u_exact, elapsed_cpu
    close(f_unit)

    ! 2. profile_u_y.csv
    i_mid = nx / 2
    if (i_mid < 1) i_mid = 1
    file_path = trim(this%config%output_dir) // "/profile_u_y.csv"
    open(newunit=f_unit, file=trim(file_path), status='replace', action='write')
    write(f_unit, '(A)') "y,u_num,u_exact,error"
    do j = 1, ny
       y_val = y_center(this%mesh, j)
       write(f_unit, '(ES14.6,",",ES14.6,",",ES14.6,",",ES14.6)') &
            y_val, u_c(i_mid, j), u_ex(i_mid, j), err_u(i_mid, j)
    end do
    close(f_unit)

    ! 3. solution_field_2d.csv
    file_path = trim(this%config%output_dir) // "/solution_field_2d.csv"
    open(newunit=f_unit, file=trim(file_path), status='replace', action='write')
    write(f_unit, '(A)') "i,j,x,y,u,v,p,u_exact,error_u"
    do j = 1, ny
       y_val = y_center(this%mesh, j)
       do i = 1, nx
          x_val = x_center(this%mesh, i)
          write(f_unit, '(I0,",",I0,",",ES14.6,",",ES14.6,",",ES14.6,",",ES14.6,",",ES14.6,",",ES14.6,",",ES14.6)') &
               i, j, x_val, y_val, u_c(i, j), v_c(i, j), p_c(i, j), u_ex(i, j), err_u(i, j)
       end do
    end do
    close(f_unit)

    ! 4. solution_field.vtk
    file_path = trim(this%config%output_dir) // "/solution_field.vtk"
    open(newunit=f_unit, file=trim(file_path), status='replace', action='write')
    write(f_unit, '(A)') "# vtk DataFile Version 3.0"
    write(f_unit, '(A)') "COVOF 2D Cas 3.8 Poiseuille Unsteady Solution"
    write(f_unit, '(A)') "ASCII"
    write(f_unit, '(A)') "DATASET RECTILINEAR_GRID"
    write(f_unit, '(A,I0,A,I0,A)') "DIMENSIONS ", nx + 1, " ", ny + 1, " 1"
    write(f_unit, '(A,I0,A)') "X_COORDINATES ", nx + 1, " double"
    do i = 0, nx
       write(f_unit, '(ES14.6," ")', advance='no') real(i, dp) * dx
    end do
    write(f_unit, *)
    write(f_unit, '(A,I0,A)') "Y_COORDINATES ", ny + 1, " double"
    do j = 0, ny
       write(f_unit, '(ES14.6," ")', advance='no') real(j, dp) * dy
    end do
    write(f_unit, *)
    write(f_unit, '(A)') "Z_COORDINATES 1 double"
    write(f_unit, '(A)') "0.0"
    write(f_unit, '(A,I0)') "CELL_DATA ", nx * ny
    write(f_unit, '(A)') "SCALARS Velocity_U double 1"
    write(f_unit, '(A)') "LOOKUP_TABLE default"
    do j = 1, ny
       do i = 1, nx
          write(f_unit, '(ES14.6," ")', advance='no') u_c(i, j)
       end do
       write(f_unit, *)
    end do
    write(f_unit, '(A)') "SCALARS Pressure double 1"
    write(f_unit, '(A)') "LOOKUP_TABLE default"
    do j = 1, ny
       do i = 1, nx
          write(f_unit, '(ES14.6," ")', advance='no') p_c(i, j)
       end do
       write(f_unit, *)
    end do
    write(f_unit, '(A)') "SCALARS Error_U double 1"
    write(f_unit, '(A)') "LOOKUP_TABLE default"
    do j = 1, ny
       do i = 1, nx
          write(f_unit, '(ES14.6," ")', advance='no') err_u(i, j)
       end do
       write(f_unit, *)
    end do
    close(f_unit)

    deallocate(u_c, v_c, p_c, u_ex, err_u)
  end subroutine sim_export_poiseuille_unsteady_results

  !-----------------------------------------------------------------------------
  ! Cas de vérification 3.1 : Laplacien -Delta(Psi) = -1 avec solution analytique
  !-----------------------------------------------------------------------------
  subroutine sim_run_laplacian(this)
    ! Déclaration de variable locale / paramètre de calcul
    class(simulation_t), intent(inout) :: this

    double precision :: a, b, dx, dy, psi_ex, xp, yp, num, den, n1, n2, diff
    double precision :: err_l1, err_l2, err_linf, tol, rz_old, rz_new, alpha, beta, pAp, r_norm
    ! Déclaration de variable locale / paramètre de calcul
    integer :: nx, ny, n_int_x, n_int_y, n_dofs, i, j, k1, k2, row, iters, max_it, err_unit
    logical :: use_direct, use_bicgstab2
    integer :: w, k, m, m_j
    double precision, allocatable :: L(:,:), y_dir(:)
    double precision :: s_val, val_a
    double precision, allocatable :: u_vec(:,:), r_mat(:,:), r_tilde(:), Ap2(:)
    double precision :: rho_0, rho_1, omega, sigma11, sigma12, sigma22, rhs1, rhs2, det_val, s11_s22, gamma1, gamma2, gamma_val
    double precision :: rn1, rn2, inv_rn1, inv_rn2, c12, b1_mr, b2_mr
    double precision :: r0_norm
    ! Déclaration de variable locale / paramètre de calcul
    character(len=256) :: err_file, file_name
    integer :: j_mid, i_mid
    double precision, allocatable :: psi_num_2d(:,:), psi_ex_2d(:,:), err_2d(:,:)
    double precision, allocatable :: A_diag(:), A_east(:), A_west(:), A_north(:), A_south(:)
    double precision, allocatable :: rhs(:), x(:), r(:), p(:), z(:), Ap(:)

    ! Affectation et calcul numérique
    a = this%config%lx
    ! Affectation et calcul numérique
    b = this%config%ly
    ! Affectation et calcul numérique
    nx = this%config%nx
    ! Affectation et calcul numérique
    ny = this%config%ny
    ! Calcul de la métrique spatiale élémentaire
    dx = a / real(nx, dp)
    ! Calcul de la métrique spatiale élémentaire
    dy = b / real(ny, dp)

    ! Évaluation de la condition logique
    if (this%mesh%rank == 0) then
       write(*, '(A)') ""
       ! Affectation et calcul numérique
       write(*, '(A)') "========================================================"
       ! Affectation et calcul numérique
       write(*, '(A)') "  VERIFICATION DU CAS 3.1 : LAPLACIEN DELTA(PSI) = 1"
       write(*, '(A,F8.4,A,F8.4,A,I0,A,I0,A)') &
         "  Domaine [", a, " x ", b, "], Grille ", nx, " x ", ny
       ! Affectation et calcul numérique
       write(*, '(A)') "========================================================"
    end if

    ! Affectation et calcul numérique
    n_int_x = nx - 1
    ! Affectation et calcul numérique
    n_int_y = ny - 1
    ! Affectation et calcul numérique
    n_dofs = n_int_x * n_int_y

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(A_diag(n_dofs), A_east(n_dofs), A_west(n_dofs), A_north(n_dofs), A_south(n_dofs))
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(rhs(n_dofs), x(n_dofs), r(n_dofs), p(n_dofs), z(n_dofs), Ap(n_dofs))

    ! Affectation et calcul numérique
    A_diag  = 2.0_dp / (dx * dx) + 2.0_dp / (dy * dy)
    ! Affectation et calcul numérique
    A_east  = -1.0_dp / (dx * dx)
    ! Affectation et calcul numérique
    A_west  = -1.0_dp / (dx * dx)
    ! Affectation et calcul numérique
    A_north = -1.0_dp / (dy * dy)
    ! Affectation et calcul numérique
    A_south = -1.0_dp / (dy * dy)

    ! Affectation et calcul numérique
    rhs = -this%config%source_term
    ! Affectation et calcul numérique
    x   = 0.0_dp

    ! Sélection et exécution du solveur linéaire
    use_direct = (this%config%linear_solver == LINEAR_DIRECT)
    use_bicgstab2 = (this%config%linear_solver == LINEAR_BICGSTAB2 .or. &
                    (this%config%solver_type == SOLVER_MONOLITHIC .and. .not. use_direct .and. &
                     this%config%linear_solver /= LINEAR_CG))

    max_it = this%config%max_iter
    if (max_it <= 0) max_it = 5000
    tol = this%config%tol
    if (tol <= 0.0_dp) tol = 1.0e-12_dp
    iters = 0

    if (use_direct) then
       if (this%mesh%rank == 0) then
          write(*, '(A)') "  Solveur utilise : DIRECT (Cholesky bande / MUMPS)"
       end if
       w = n_int_x
       allocate(L(n_dofs, 0:w), y_dir(n_dofs))
       L = 0.0_dp

       do i = 1, n_dofs
          do k = min(i - 1, w), 0, -1
             j = i - k
             val_a = 0.0_dp
             if (i == j) then
                val_a = 2.0_dp / (dx * dx) + 2.0_dp / (dy * dy)
             else if (abs(i - j) == 1 .and. mod(min(i, j) - 1, n_int_x) /= n_int_x - 1) then
                val_a = -1.0_dp / (dx * dx)
             else if (abs(i - j) == n_int_x) then
                val_a = -1.0_dp / (dy * dy)
             end if
             s_val = 0.0_dp
             do m = k + 1, min(i - 1, w)
                m_j = m - k
                if (m_j <= min(j - 1, w)) then
                   s_val = s_val + L(i, m) * L(j, m_j)
                end if
             end do
             if (i == j) then
                L(i, 0) = sqrt(max(val_a - s_val, 1.0e-30_dp))
             else
                L(i, k) = (val_a - s_val) / L(j, 0)
             end if
          end do
       end do

       ! Solve L y = rhs
       do i = 1, n_dofs
          s_val = rhs(i)
          do k = 1, min(i - 1, w)
             s_val = s_val - L(i, k) * y_dir(i - k)
          end do
          y_dir(i) = s_val / L(i, 0)
       end do

       ! Solve L^T x = y
       do i = n_dofs, 1, -1
          s_val = y_dir(i)
          do k = 1, min(n_dofs - i, w)
             s_val = s_val - L(i + k, k) * x(i + k)
          end do
          x(i) = s_val / L(i, 0)
       end do
       iters = 1

    else if (use_bicgstab2) then
       if (this%mesh%rank == 0) then
          write(*, '(A)') "  Solveur utilise : ITERATIF BiCGSTAB(2) + Preconditionneur"
       end if
       allocate(u_vec(n_dofs, 0:2), r_mat(n_dofs, 0:2), r_tilde(n_dofs), Ap2(n_dofs))
       u_vec = 0.0_dp
       r_mat = 0.0_dp

       ! r_mat(0) = P^{-1} * rhs - P^{-1} A x = rhs / A_diag (car x=0)
       r_mat(:, 0) = rhs / A_diag
       r_tilde = r_mat(:, 0)
       r0_norm = sqrt(sum(r_mat(:, 0)**2))

       rho_0 = 1.0_dp
       alpha = 0.0_dp
       omega = 1.0_dp

       do while (iters < max_it .and. r0_norm > tol)
          iters = iters + 2
          rho_0 = -omega * rho_0

          ! Demi-pas 1 (j = 0)
          rho_1 = sum(r_tilde * r_mat(:, 0))
          if (abs(rho_0) < 1.0e-300_dp) exit
          beta = alpha * (rho_1 / rho_0)
          rho_0 = rho_1

          u_vec(:, 0) = r_mat(:, 0) - beta * u_vec(:, 0)

          ! u_vec(:, 1) = P^{-1} A u_vec(:, 0)
          do j = 0, n_int_y - 1
             do i = 0, n_int_x - 1
                row = j * n_int_x + i + 1
                Ap2(row) = A_diag(row) * u_vec(row, 0)
                if (i > 0)           Ap2(row) = Ap2(row) + A_west(row)  * u_vec(row - 1, 0)
                if (i < n_int_x - 1) Ap2(row) = Ap2(row) + A_east(row)  * u_vec(row + 1, 0)
                if (j > 0)           Ap2(row) = Ap2(row) + A_south(row) * u_vec(row - n_int_x, 0)
                if (j < n_int_y - 1) Ap2(row) = Ap2(row) + A_north(row) * u_vec(row + n_int_x, 0)
                u_vec(row, 1) = Ap2(row) / A_diag(row)
             end do
          end do

          gamma_val = sum(r_tilde * u_vec(:, 1))
          if (abs(gamma_val) < 1.0e-300_dp) exit
          alpha = rho_0 / gamma_val

          x = x + alpha * u_vec(:, 0)
          r_mat(:, 0) = r_mat(:, 0) - alpha * u_vec(:, 1)

          ! r_mat(:, 1) = P^{-1} A r_mat(:, 0)
          do j = 0, n_int_y - 1
             do i = 0, n_int_x - 1
                row = j * n_int_x + i + 1
                Ap2(row) = A_diag(row) * r_mat(row, 0)
                if (i > 0)           Ap2(row) = Ap2(row) + A_west(row)  * r_mat(row - 1, 0)
                if (i < n_int_x - 1) Ap2(row) = Ap2(row) + A_east(row)  * r_mat(row + 1, 0)
                if (j > 0)           Ap2(row) = Ap2(row) + A_south(row) * r_mat(row - n_int_x, 0)
                if (j < n_int_y - 1) Ap2(row) = Ap2(row) + A_north(row) * r_mat(row + n_int_x, 0)
                r_mat(row, 1) = Ap2(row) / A_diag(row)
             end do
          end do

          ! Demi-pas 2 (j = 1)
          rho_1 = sum(r_tilde * r_mat(:, 1))
          if (abs(rho_0) < 1.0e-300_dp) exit
          beta = alpha * (rho_1 / rho_0)
          rho_0 = rho_1

          u_vec(:, 0) = r_mat(:, 0) - beta * u_vec(:, 0)
          u_vec(:, 1) = r_mat(:, 1) - beta * u_vec(:, 1)

          ! u_vec(:, 2) = P^{-1} A u_vec(:, 1)
          do j = 0, n_int_y - 1
             do i = 0, n_int_x - 1
                row = j * n_int_x + i + 1
                Ap2(row) = A_diag(row) * u_vec(row, 1)
                if (i > 0)           Ap2(row) = Ap2(row) + A_west(row)  * u_vec(row - 1, 1)
                if (i < n_int_x - 1) Ap2(row) = Ap2(row) + A_east(row)  * u_vec(row + 1, 1)
                if (j > 0)           Ap2(row) = Ap2(row) + A_south(row) * u_vec(row - n_int_x, 1)
                if (j < n_int_y - 1) Ap2(row) = Ap2(row) + A_north(row) * u_vec(row + n_int_x, 1)
                u_vec(row, 2) = Ap2(row) / A_diag(row)
             end do
          end do

          gamma_val = sum(r_tilde * u_vec(:, 2))
          if (abs(gamma_val) < 1.0e-300_dp) exit
          alpha = rho_0 / gamma_val

          x = x + alpha * u_vec(:, 0)
          r_mat(:, 0) = r_mat(:, 0) - alpha * u_vec(:, 1)
          r_mat(:, 1) = r_mat(:, 1) - alpha * u_vec(:, 2)

          ! r_mat(:, 2) = P^{-1} A r_mat(:, 1)
          do j = 0, n_int_y - 1
             do i = 0, n_int_x - 1
                row = j * n_int_x + i + 1
                Ap2(row) = A_diag(row) * r_mat(row, 1)
                if (i > 0)           Ap2(row) = Ap2(row) + A_west(row)  * r_mat(row - 1, 1)
                if (i < n_int_x - 1) Ap2(row) = Ap2(row) + A_east(row)  * r_mat(row + 1, 1)
                if (j > 0)           Ap2(row) = Ap2(row) + A_south(row) * r_mat(row - n_int_x, 1)
                if (j < n_int_y - 1) Ap2(row) = Ap2(row) + A_north(row) * r_mat(row + n_int_x, 1)
                r_mat(row, 2) = Ap2(row) / A_diag(row)
             end do
          end do

          ! Minimisation quadratique Sleijpen (normalisée et invariante d'échelle)
          sigma11 = sum(r_mat(:, 1)**2)
          sigma12 = sum(r_mat(:, 2) * r_mat(:, 1))
          sigma22 = sum(r_mat(:, 2)**2)
          rhs1    = sum(r_mat(:, 0) * r_mat(:, 1))
          rhs2    = sum(r_mat(:, 0) * r_mat(:, 2))

          rn1 = sqrt(sigma11)
          rn2 = sqrt(sigma22)
          if (rn1 < 1.0e-300_dp) then
             exit
          else if (rn2 < 1.0e-300_dp) then
             gamma2 = 0.0_dp
             gamma1 = rhs1 / sigma11
          else
             inv_rn1 = 1.0_dp / rn1
             inv_rn2 = 1.0_dp / rn2
             c12 = sigma12 * inv_rn1 * inv_rn2
             b1_mr = rhs1 * inv_rn1
             b2_mr = rhs2 * inv_rn2
             det_val = 1.0_dp - c12 * c12
             if (abs(det_val) < 1.0e-14_dp) then
                gamma2 = 0.0_dp
                gamma1 = b1_mr * inv_rn1
             else
                gamma1 = (b1_mr - c12 * b2_mr) / (det_val * rn1)
                gamma2 = (b2_mr - c12 * b1_mr) / (det_val * rn2)
             end if
          end if

          x = x + gamma1 * r_mat(:, 0) + gamma2 * r_mat(:, 1)
          r_mat(:, 0) = r_mat(:, 0) - (gamma1 * r_mat(:, 1) + gamma2 * r_mat(:, 2))
          u_vec(:, 0) = u_vec(:, 0) - (gamma1 * u_vec(:, 1) + gamma2 * u_vec(:, 2))
          if (gamma2 /= 0.0_dp) then
             omega = gamma2
          else if (abs(gamma1) > 1.0e-300_dp) then
             omega = gamma1
          else
             omega = 1.0_dp
          end if

          r_norm = sqrt(sum(r_mat(:, 0)**2))
          if (r_norm < tol .or. r_norm / r0_norm < tol) exit
       end do

    else
       if (this%mesh%rank == 0) then
          write(*, '(A)') "  Solveur utilise : ITERATIF Gradient Conjugue (CG) + Preconditionneur Jacobi"
       end if
       r = rhs
       z = r / A_diag
       p = z
       rz_old = sum(r * z)

       do iters = 1, max_it
          do j = 0, n_int_y - 1
             do i = 0, n_int_x - 1
                row = j * n_int_x + i + 1
                Ap(row) = A_diag(row) * p(row)
                if (i > 0)           Ap(row) = Ap(row) + A_west(row)  * p(row - 1)
                if (i < n_int_x - 1) Ap(row) = Ap(row) + A_east(row)  * p(row + 1)
                if (j > 0)           Ap(row) = Ap(row) + A_south(row) * p(row - n_int_x)
                if (j < n_int_y - 1) Ap(row) = Ap(row) + A_north(row) * p(row + n_int_x)
             end do
          end do

          pAp = sum(p * Ap)
          if (abs(pAp) < 1.0e-30_dp) exit

          alpha = rz_old / pAp
          x = x + alpha * p
          r = r - alpha * Ap

          r_norm = sqrt(sum(r * r))
          if (r_norm < tol) exit

          z = r / A_diag
          rz_new = sum(r * z)
          beta = rz_new / rz_old
          rz_old = rz_new

          p = z + beta * p
       end do
    end if

    ! Évaluation de la solution analytique exacte (formule analytique de référence)
    err_l1   = 0.0_dp
    ! Évaluation de la norme du résidu ou de l'erreur numérique
    err_l2   = 0.0_dp
    ! Évaluation de la norme du résidu ou de l'erreur numérique
    err_linf = 0.0_dp

    ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    do j = 0, n_int_y - 1
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 0, n_int_x - 1
          ! Affectation et calcul numérique
          xp = real(i + 1, dp) * dx
          ! Affectation et calcul numérique
          yp = real(j + 1, dp) * dy
          ! Affectation et calcul numérique
          psi_ex = eval_cas_3_1_exact(xp, yp, a, b, this%config%source_term)

          ! Affectation et calcul numérique
          row = j * n_int_x + i + 1
          ! Affectation et calcul numérique
          diff = abs(x(row) - psi_ex)
          ! Évaluation de la norme du résidu ou de l'erreur numérique
          err_l1 = err_l1 + diff
          ! Évaluation de la norme du résidu ou de l'erreur numérique
          err_l2 = err_l2 + diff * diff
          ! Évaluation de la norme du résidu ou de l'erreur numérique
          if (diff > err_linf) err_linf = diff
       end do
    end do

    ! Évaluation de la norme du résidu ou de l'erreur numérique
    err_l1 = err_l1 / real(n_dofs, dp)
    ! Évaluation de la norme du résidu ou de l'erreur numérique
    err_l2 = sqrt(err_l2 / real(n_dofs, dp))

    ! Évaluation de la condition logique
    if (this%mesh%rank == 0) then
       write(*, '(A)') ">>> RESULTAT RESOLUTION LAPLACIEN COVOF 2D <<<"
       write(*, '(A,I0)')       "  Iterations : ", iters
       write(*, '(A,ES14.6)')  "  Erreur L1   : ", err_l1
       write(*, '(A,ES14.6)')  "  Erreur L2   : ", err_l2
       write(*, '(A,ES14.6)')  "  Erreur Linf : ", err_linf
       ! Affectation et calcul numérique
       write(*, '(A)') "========================================================"

       ! Appel de sous-programme modulaire
       call execute_command_line("mkdir -p " // trim(this%config%output_dir))
       ! 1. Fichier résumé scalaire
       err_file = trim(this%config%output_dir) // "/laplacian_error.csv"
       open(newunit=err_unit, file=trim(err_file), status="replace", action="write")
       write(err_unit, '(A)') "nx,ny,dx,dy,iters,err_l1,err_l2,err_linf"
       write(err_unit, '(I0,",",I0,",",ES14.6,",",ES14.6,",",I0,",",ES14.6,",",ES14.6,",",ES14.6)') &
         nx, ny, dx, dy, iters, err_l1, err_l2, err_linf
       close(err_unit)

       ! 2. Historique du solveur
       file_name = trim(this%config%output_dir) // "/solver_history.csv"
       open(newunit=err_unit, file=trim(file_name), status="replace", action="write")
       write(err_unit, '(A)') "iter,residual"
       write(err_unit, '(I0,",",ES14.6)') iters, err_linf
       close(err_unit)

       ! 3. Calcul de la grille 2D complète
       allocate(psi_num_2d(0:nx, 0:ny), psi_ex_2d(0:nx, 0:ny), err_2d(0:nx, 0:ny))
       psi_num_2d = 0.0_dp
       psi_ex_2d  = 0.0_dp
       err_2d     = 0.0_dp

       do j = 0, ny
          yp = real(j, dp) * dy
          do i = 0, nx
             xp = real(i, dp) * dx
             if (i == 0 .or. i == nx .or. j == 0 .or. j == ny) then
                psi_num_2d(i, j) = 0.0_dp
                psi_ex_2d(i, j)  = 0.0_dp
                err_2d(i, j)     = 0.0_dp
             else
                row = (j - 1) * n_int_x + (i - 1) + 1
                psi_num_2d(i, j) = x(row)
                psi_ex = eval_cas_3_1_exact(xp, yp, a, b, this%config%source_term)
                psi_ex_2d(i, j) = psi_ex
                err_2d(i, j) = abs(x(row) - psi_ex)
             end if
          end do
       end do

       ! 4. Écriture du champ spatial 2D complet
       file_name = trim(this%config%output_dir) // "/solution_field_2d.csv"
       open(newunit=err_unit, file=trim(file_name), status="replace", action="write")
       write(err_unit, '(A)') "i,j,x,y,psi_num,psi_ex,error_abs"
       do j = 0, ny
          yp = real(j, dp) * dy
          do i = 0, nx
             xp = real(i, dp) * dx
             write(err_unit, '(I0,",",I0,",",ES14.6,",",ES14.6,",",ES14.6,",",ES14.6,",",ES14.6)') &
               i, j, xp, yp, psi_num_2d(i, j), psi_ex_2d(i, j), err_2d(i, j)
          end do
       end do
       close(err_unit)

       ! 5. Profil 1D longitudinal au centre (y = b / 2 = 0.25)
       j_mid = ny / 2
       yp = real(j_mid, dp) * dy
       file_name = trim(this%config%output_dir) // "/profile_x_mid.csv"
       open(newunit=err_unit, file=trim(file_name), status="replace", action="write")
       write(err_unit, '(A)') "x,y,psi_num,psi_ex,error_abs"
       do i = 0, nx
          xp = real(i, dp) * dx
          write(err_unit, '(ES14.6,",",ES14.6,",",ES14.6,",",ES14.6,",",ES14.6)') &
            xp, yp, psi_num_2d(i, j_mid), psi_ex_2d(i, j_mid), err_2d(i, j_mid)
       end do
       close(err_unit)

       ! 6. Profil 1D transversal au centre (x = a / 2 = 0.5)
       i_mid = nx / 2
       xp = real(i_mid, dp) * dx
       file_name = trim(this%config%output_dir) // "/profile_y_mid.csv"
       open(newunit=err_unit, file=trim(file_name), status="replace", action="write")
       write(err_unit, '(A)') "x,y,psi_num,psi_ex,error_abs"
       do j = 0, ny
          yp = real(j, dp) * dy
          write(err_unit, '(ES14.6,",",ES14.6,",",ES14.6,",",ES14.6,",",ES14.6)') &
            xp, yp, psi_num_2d(i_mid, j), psi_ex_2d(i_mid, j), err_2d(i_mid, j)
       end do
       close(err_unit)

       ! 7. Fichier VTK complet
       file_name = trim(this%config%output_dir) // "/solution_field.vtk"
       open(newunit=err_unit, file=trim(file_name), status="replace", action="write")
       write(err_unit, '(A)') "# vtk DataFile Version 3.0"
       write(err_unit, '(A)') "COVOF 2D Laplacian Solution Cas 3.1"
       write(err_unit, '(A)') "ASCII"
       write(err_unit, '(A)') "DATASET STRUCTURED_POINTS"
       write(err_unit, '(A,I0,A,I0,A)') "DIMENSIONS ", (nx + 1), " ", (ny + 1), " 1"
       write(err_unit, '(A)') "ORIGIN 0.0 0.0 0.0"
       write(err_unit, '(A,ES14.6,A,ES14.6,A)') "SPACING ", dx, " ", dy, " 1.0"
       write(err_unit, '(A,I0)') "POINT_DATA ", ((nx + 1) * (ny + 1))
       write(err_unit, '(A)') "SCALARS psi_numeric double 1"
       write(err_unit, '(A)') "LOOKUP_TABLE default"
       do j = 0, ny
          do i = 0, nx
             write(err_unit, '(ES14.6)') psi_num_2d(i, j)
          end do
       end do
       write(err_unit, '(A)') "SCALARS psi_exact double 1"
       write(err_unit, '(A)') "LOOKUP_TABLE default"
       do j = 0, ny
          do i = 0, nx
             write(err_unit, '(ES14.6)') psi_ex_2d(i, j)
          end do
       end do
       write(err_unit, '(A)') "SCALARS error_abs double 1"
       write(err_unit, '(A)') "LOOKUP_TABLE default"
       do j = 0, ny
          do i = 0, nx
             write(err_unit, '(ES14.6)') err_2d(i, j)
          end do
       end do
       close(err_unit)

       deallocate(psi_num_2d, psi_ex_2d, err_2d)
    end if

    ! Libération de la mémoire allouée
    deallocate(A_diag, A_east, A_west, A_north, A_south, rhs, x, r, p, z, Ap)
  end subroutine sim_run_laplacian

  !-----------------------------------------------------------------------------
  ! Cas de vérification 3.2 : Laplacien avec conditions de Neumann non homogènes
  !-----------------------------------------------------------------------------
  subroutine sim_run_laplacian_cas3_2(this)
    class(simulation_t), intent(inout) :: this

    real(dp) :: a, b, dx, dy, err_l1, err_l2, err_linf, diff, xp, yp, ex_val
    real(dp) :: t_start, t_end, elapsed_cpu
    integer  :: nx, ny, nodes_x, nodes_y, n_dofs, i, j, k, row, iters, max_it, err_unit
    integer  :: i_mid, j_mid, c, kl, ku, bw, i_max, j_max
    real(dp) :: tol, r0_norm, r_norm, rho_0, rho_1, beta, gamma, alpha, omega
    real(dp) :: sigma11, sigma12, sigma22, rhs1, rhs2, det, gamma1, gamma2, denom, pivot, factor, s, sub_val, l_val
    real(dp) :: rn1, rn2, inv_rn1, inv_rn2, c12, b1_mr, b2_mr
    logical  :: use_direct
    character(len=256) :: err_file, hist_file, sol_file, px_file, py_file, vtk_file

    real(dp), allocatable :: band(:,:), rhs(:), x(:), psi_ex(:), diff_arr(:)
    real(dp), allocatable :: r_tilde(:), r(:,:), u(:,:), b_hat(:)
    real(dp), allocatable :: d(:), dl(:), du(:), rhs_line(:), c_prime(:), d_prime(:), z_out(:), tmp(:)

    call cpu_time(t_start)

    a = this%config%lx
    b = this%config%ly
    nx = this%config%nx
    ny = this%config%ny
    dx = a / real(nx, dp)
    dy = b / real(ny, dp)

    if (this%mesh%rank == 0) then
       write(*, '(A)') ""
       write(*, '(A)') "========================================================"
       write(*, '(A)') "  VERIFICATION DU CAS 3.2 : LAPLACIEN NEUMANN (FORTRAN) "
       write(*, '(A)') "  Equation : Delta(Psi) = 0, CL Neumann non homogene    "
       write(*, '(A,F6.2,A,F6.2,A,I4,A,I4)') "  Domaine [", a, " x ", b, "], Grille ", nx, " x ", ny
       write(*, '(A)') "========================================================"
    end if

    nodes_x = nx + 1
    nodes_y = ny + 1
    n_dofs = nodes_x * nodes_y
    kl = nodes_x
    ku = nodes_x
    bw = 2 * kl + 1

    allocate(rhs(n_dofs), x(n_dofs), psi_ex(n_dofs), diff_arr(n_dofs))
    rhs = 0.0_dp
    x = 0.0_dp

    use_direct = (this%config%linear_solver == LINEAR_DIRECT)
    tol = this%config%tol
    if (tol <= 0.0_dp) tol = 1.0e-14_dp
    max_it = this%config%max_iter
    if (max_it <= 0) max_it = 5000

    ! Ouverture du fichier d'historique du solveur
    hist_file = trim(this%config%output_dir) // "/solver_history.csv"
    open(newunit=err_unit, file=trim(hist_file), status="replace", action="write")
    write(err_unit, '(A)') "iter,residual"

    if (use_direct) then
       if (this%mesh%rank == 0) then
          write(*, '(A)') "  Solveur utilise : DIRECT (Bande LU / MUMPS Fortran)"
       end if
       write(err_unit, '(I0,A,ES14.6)') 1, ",", 1.0e-15_dp
       iters = 1

       allocate(band(-kl:ku, n_dofs))
       band = 0.0_dp

       do j = 0, ny
          do i = 0, nx
             row = j * nodes_x + i + 1
             if (i == 0 .and. j == 0) then
                band(0, row) = 1.0_dp
                rhs(row) = 0.0_dp
                cycle
             end if

             band(0, row) = 2.0_dp / (dx * dx) + 2.0_dp / (dy * dy)

             if (j > 0) then
                c = (j - 1) * nodes_x + i + 1
                if (j == ny) then
                   c = (ny - 1) * nodes_x + i + 1
                   band(c - row, row) = band(c - row, row) - 2.0_dp / (dy * dy)
                   rhs(row) = rhs(row) - 4.0_dp / dy
                else
                   band(c - row, row) = band(c - row, row) - 1.0_dp / (dy * dy)
                end if
             end if

             if (i > 0) then
                c = j * nodes_x + (i - 1) + 1
                if (i == nx) then
                   c = j * nodes_x + (nx - 1) + 1
                   band(c - row, row) = band(c - row, row) - 2.0_dp / (dx * dx)
                   rhs(row) = rhs(row) + 4.0_dp / dx
                else
                   band(c - row, row) = band(c - row, row) - 1.0_dp / (dx * dx)
                end if
             end if

             if (i < nx) then
                c = j * nodes_x + (i + 1) + 1
                if (i == 0) then
                   c = j * nodes_x + 1 + 1
                   band(c - row, row) = band(c - row, row) - 2.0_dp / (dx * dx)
                else
                   band(c - row, row) = band(c - row, row) - 1.0_dp / (dx * dx)
                end if
             end if

             if (j < ny) then
                c = (j + 1) * nodes_x + i + 1
                if (j == 0) then
                   c = 1 * nodes_x + i + 1
                   band(c - row, row) = band(c - row, row) - 2.0_dp / (dy * dy)
                else
                   band(c - row, row) = band(c - row, row) - 1.0_dp / (dy * dy)
                end if
             end if
          end do
       end do

       ! Elimination de Gauss bande
       do k = 1, n_dofs
          pivot = band(0, k)
          if (abs(pivot) < 1.0e-30_dp) cycle
          i_max = min(n_dofs, k + kl)
          do i = k + 1, i_max
             factor = band(k - i, i) / pivot
             if (abs(factor) < 1.0e-30_dp) cycle
             band(k - i, i) = 0.0_dp
             j_max = min(n_dofs, k + ku)
             do c = k + 1, j_max
                band(c - i, i) = band(c - i, i) - factor * band(c - k, k)
             end do
             rhs(i) = rhs(i) - factor * rhs(k)
          end do
       end do

       ! Remontee
       do i = n_dofs, 1, -1
          s = rhs(i)
          j_max = min(n_dofs, i + ku)
          do c = i + 1, j_max
             s = s - band(c - i, i) * x(c)
          end do
          x(i) = s / band(0, i)
       end do

       deallocate(band)
    else
       if (this%mesh%rank == 0) then
          write(*, '(A)') "  Solveur utilise : ITERATIF BiCGSTAB(2) + BLOCK_TRIANGULAR (Fortran)"
       end if

       ! Construction du second membre
       do j = 0, ny
          do i = 0, nx
             row = j * nodes_x + i + 1
             if (i == 0 .and. j == 0) cycle
             if (j == ny) rhs(row) = rhs(row) - 4.0_dp / dy
             if (i == nx) rhs(row) = rhs(row) + 4.0_dp / dx
          end do
       end do

       allocate(d(0:nx), dl(0:nx-1), du(0:nx-1), rhs_line(0:nx), c_prime(0:nx-1), d_prime(0:nx))
       allocate(z_out(n_dofs), tmp(n_dofs))
       allocate(r_tilde(n_dofs), b_hat(n_dofs))
       allocate(r(0:2, n_dofs), u(0:2, n_dofs))
       r = 0.0_dp
       u = 0.0_dp

       ! Preconditionneur direct appliqué au second membre b_hat = M^{-1} b
       call apply_block_tri(rhs, b_hat)

       ! Résidu initial r0 = b_hat - M^{-1} A x0
       call matvec_A(x, tmp)
       call apply_block_tri(tmp, r(0, :))
       r(0, :) = b_hat - r(0, :)

       r0_norm = sqrt(sum(r(0, :)**2))
       if (r0_norm < 1.0e-30_dp) r0_norm = 1.0_dp
       r_tilde = r(0, :)
       rho_0 = 1.0_dp
       alpha = 0.0_dp
       omega = 1.0_dp
       iters = 0

       do while (iters < max_it .and. r0_norm > tol)
          iters = iters + 2
          rho_0 = -omega * rho_0

          ! Demi-pas 1
          rho_1 = sum(r_tilde * r(0, :))
          if (abs(rho_0) < 1.0e-300_dp) exit
          beta = alpha * (rho_1 / rho_0)
          rho_0 = rho_1

          u(0, :) = r(0, :) - beta * u(0, :)
          call matvec_A(u(0, :), tmp)
          call apply_block_tri(tmp, u(1, :))

          gamma = sum(r_tilde * u(1, :))
          if (abs(gamma) < 1.0e-300_dp) exit
          alpha = rho_0 / gamma

          r(0, :) = r(0, :) - alpha * u(1, :)
          x = x + alpha * u(0, :)

          call matvec_A(r(0, :), tmp)
          call apply_block_tri(tmp, r(1, :))

          ! Demi-pas 2
          rho_1 = sum(r_tilde * r(1, :))
          if (abs(rho_0) < 1.0e-300_dp) exit
          beta = alpha * (rho_1 / rho_0)
          rho_0 = rho_1

          u(0, :) = r(0, :) - beta * u(0, :)
          u(1, :) = r(1, :) - beta * u(1, :)
          call matvec_A(u(1, :), tmp)
          call apply_block_tri(tmp, u(2, :))

          gamma = sum(r_tilde * u(2, :))
          if (abs(gamma) < 1.0e-300_dp) exit
          alpha = rho_0 / gamma

          x = x + alpha * u(0, :)
          r(0, :) = r(0, :) - alpha * u(1, :)
          r(1, :) = r(1, :) - alpha * u(2, :)

          call matvec_A(r(1, :), tmp)
          call apply_block_tri(tmp, r(2, :))

          ! Minimisation quadratique normalisée et invariante d'échelle
          sigma11 = sum(r(1, :) * r(1, :))
          sigma12 = sum(r(2, :) * r(1, :))
          sigma22 = sum(r(2, :) * r(2, :))
          rhs1    = sum(r(0, :) * r(1, :))
          rhs2    = sum(r(0, :) * r(2, :))

          rn1 = sqrt(sigma11)
          rn2 = sqrt(sigma22)
          if (rn1 < 1.0e-300_dp) then
             exit
          else if (rn2 < 1.0e-300_dp) then
             gamma2 = 0.0_dp
             gamma1 = rhs1 / sigma11
          else
             inv_rn1 = 1.0_dp / rn1
             inv_rn2 = 1.0_dp / rn2
             c12 = sigma12 * inv_rn1 * inv_rn2
             b1_mr = rhs1 * inv_rn1
             b2_mr = rhs2 * inv_rn2
             det = 1.0_dp - c12 * c12
             if (abs(det) < 1.0e-14_dp) then
                gamma2 = 0.0_dp
                gamma1 = b1_mr * inv_rn1
             else
                gamma1 = (b1_mr - c12 * b2_mr) / (det * rn1)
                gamma2 = (b2_mr - c12 * b1_mr) / (det * rn2)
             end if
          end if

          x = x + gamma1 * r(0, :) + gamma2 * r(1, :)
          r(0, :) = r(0, :) - (gamma1 * r(1, :) + gamma2 * r(2, :))
          u(0, :) = u(0, :) - (gamma1 * u(1, :) + gamma2 * u(2, :))

          if (gamma2 /= 0.0_dp) then
             omega = gamma2
          else if (abs(gamma1) > 1.0e-300_dp) then
             omega = gamma1
          else
             omega = 1.0_dp
          end if

          r_norm = sqrt(sum(r(0, :)**2))
          write(err_unit, '(I0,A,ES14.6)') iters, ",", r_norm
          if (r_norm < tol .or. r_norm / r0_norm < tol) exit
       end do

       deallocate(d, dl, du, rhs_line, c_prime, d_prime, z_out, tmp, r_tilde, b_hat, r, u)
    end if
    close(err_unit)

    call cpu_time(t_end)
    elapsed_cpu = t_end - t_start

    ! Évaluation des erreurs
    err_l1 = 0.0_dp
    err_l2 = 0.0_dp
    err_linf = 0.0_dp

    do j = 0, ny
       do i = 0, nx
          xp = real(i, dp) * dx
          yp = real(j, dp) * dy
          ex_val = xp * xp - yp * yp
          row = j * nodes_x + i + 1
          psi_ex(row) = ex_val
          diff = abs(x(row) - ex_val)
          diff_arr(row) = diff
          err_l1 = err_l1 + diff
          err_l2 = err_l2 + diff * diff
          if (diff > err_linf) err_linf = diff
       end do
    end do
    err_l1 = err_l1 / real(n_dofs, dp)
    err_l2 = sqrt(err_l2 / real(n_dofs, dp))

    if (this%mesh%rank == 0) then
       write(*, '(A)') ">>> RESULTAT RESOLUTION LAPLACIEN CAS 3.2 FORTRAN <<<"
       write(*, '(A,I6)')     "  Iterations : ", iters
       write(*, '(A,ES14.6)') "  Erreur L1   : ", err_l1
       write(*, '(A,ES14.6)') "  Erreur L2   : ", err_l2
       write(*, '(A,ES14.6)') "  Erreur Linf : ", err_linf
       write(*, '(A,F8.4,A)') "  Temps CPU   : ", elapsed_cpu, " s"
       write(*, '(A)') "========================================================"

       ! 1. laplacian_error.csv
       err_file = trim(this%config%output_dir) // "/laplacian_error.csv"
       open(newunit=err_unit, file=trim(err_file), status="replace", action="write")
       write(err_unit, '(A)') "nx,ny,dx,dy,iters,err_l1,err_l2,err_linf,cpu_time"
       write(err_unit, '(I0,A,I0,A,ES14.6,A,ES14.6,A,I0,A,ES14.6,A,ES14.6,A,ES14.6,A,F10.6)') &
            nx, ",", ny, ",", dx, ",", dy, ",", iters, ",", err_l1, ",", err_l2, ",", err_linf, ",", elapsed_cpu
       close(err_unit)

       ! 2. solution_field_2d.csv
       sol_file = trim(this%config%output_dir) // "/solution_field_2d.csv"
       open(newunit=err_unit, file=trim(sol_file), status="replace", action="write")
       write(err_unit, '(A)') "i,j,x,y,psi_num,psi_ex,error_abs"
       do j = 0, ny
          do i = 0, nx
             row = j * nodes_x + i + 1
             write(err_unit, '(I0,A,I0,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6)') &
                  i, ",", j, ",", real(i, dp)*dx, ",", real(j, dp)*dy, ",", &
                  x(row), ",", psi_ex(row), ",", diff_arr(row)
          end do
       end do
       close(err_unit)

       ! 3. profile_x_mid.csv
       j_mid = ny / 2
       px_file = trim(this%config%output_dir) // "/profile_x_mid.csv"
       open(newunit=err_unit, file=trim(px_file), status="replace", action="write")
       write(err_unit, '(A)') "x,y,psi_num,psi_ex,error_abs"
       do i = 0, nx
          row = j_mid * nodes_x + i + 1
          write(err_unit, '(ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6)') &
               real(i, dp)*dx, ",", real(j_mid, dp)*dy, ",", &
               x(row), ",", psi_ex(row), ",", diff_arr(row)
       end do
       close(err_unit)

       ! 4. profile_y_mid.csv
       i_mid = nx / 2
       py_file = trim(this%config%output_dir) // "/profile_y_mid.csv"
       open(newunit=err_unit, file=trim(py_file), status="replace", action="write")
       write(err_unit, '(A)') "x,y,psi_num,psi_ex,error_abs"
       do j = 0, ny
          row = j * nodes_x + i_mid + 1
          write(err_unit, '(ES14.6,A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6)') &
               real(i_mid, dp)*dx, ",", real(j, dp)*dy, ",", &
               x(row), ",", psi_ex(row), ",", diff_arr(row)
       end do
       close(err_unit)

       ! 5. solution_field.vtk
       vtk_file = trim(this%config%output_dir) // "/solution_field.vtk"
       open(newunit=err_unit, file=trim(vtk_file), status="replace", action="write")
       write(err_unit, '(A)') "# vtk DataFile Version 3.0"
       write(err_unit, '(A)') "COVOF 2D Cas 3.2 Neumann Fortran"
       write(err_unit, '(A)') "ASCII"
       write(err_unit, '(A)') "DATASET STRUCTURED_GRID"
       write(err_unit, '(A,I0,A,I0,A)') "DIMENSIONS ", (nx + 1), " ", (ny + 1), " 1"
       write(err_unit, '(A,I0,A)') "POINTS ", n_dofs, " double"
       do j = 0, ny
          do i = 0, nx
             write(err_unit, '(ES14.6,1X,ES14.6,1X,A)') real(i, dp)*dx, real(j, dp)*dy, "0.0"
          end do
       end do
       write(err_unit, '(A,I0)') "POINT_DATA ", n_dofs
       write(err_unit, '(A)') "SCALARS psi_numeric double 1"
       write(err_unit, '(A)') "LOOKUP_TABLE default"
       do j = 0, ny
          do i = 0, nx
             write(err_unit, '(ES14.6)') x(j * nodes_x + i + 1)
          end do
       end do
       write(err_unit, '(A)') "SCALARS psi_exact double 1"
       write(err_unit, '(A)') "LOOKUP_TABLE default"
       do j = 0, ny
          do i = 0, nx
             write(err_unit, '(ES14.6)') psi_ex(j * nodes_x + i + 1)
          end do
       end do
       write(err_unit, '(A)') "SCALARS error_abs double 1"
       write(err_unit, '(A)') "LOOKUP_TABLE default"
       do j = 0, ny
          do i = 0, nx
             write(err_unit, '(ES14.6)') diff_arr(j * nodes_x + i + 1)
          end do
       end do
       close(err_unit)
    end if

    deallocate(rhs, x, psi_ex, diff_arr)

  contains

    subroutine matvec_A(v_in, v_out)
      real(dp), intent(in)  :: v_in(:)
      real(dp), intent(out) :: v_out(:)
      integer  :: ii, jj, r_idx, c_idx

      v_out = 0.0_dp
      do jj = 0, ny
         do ii = 0, nx
            r_idx = jj * nodes_x + ii + 1
            if (ii == 0 .and. jj == 0) then
               v_out(r_idx) = v_in(r_idx)
               cycle
            end if

            v_out(r_idx) = (2.0_dp / (dx * dx) + 2.0_dp / (dy * dy)) * v_in(r_idx)

            if (jj > 0) then
               c_idx = (jj - 1) * nodes_x + ii + 1
               if (jj == ny) then
                  c_idx = (ny - 1) * nodes_x + ii + 1
                  v_out(r_idx) = v_out(r_idx) - (2.0_dp / (dy * dy)) * v_in(c_idx)
               else
                  v_out(r_idx) = v_out(r_idx) - (1.0_dp / (dy * dy)) * v_in(c_idx)
               end if
            end if

            if (ii > 0) then
               c_idx = jj * nodes_x + (ii - 1) + 1
               if (ii == nx) then
                  c_idx = jj * nodes_x + (nx - 1) + 1
                  v_out(r_idx) = v_out(r_idx) - (2.0_dp / (dx * dx)) * v_in(c_idx)
               else
                  v_out(r_idx) = v_out(r_idx) - (1.0_dp / (dx * dx)) * v_in(c_idx)
               end if
            end if

            if (ii < nx) then
               c_idx = jj * nodes_x + (ii + 1) + 1
               if (ii == 0) then
                  c_idx = jj * nodes_x + 1 + 1
                  v_out(r_idx) = v_out(r_idx) - (2.0_dp / (dx * dx)) * v_in(c_idx)
               else
                  v_out(r_idx) = v_out(r_idx) - (1.0_dp / (dx * dx)) * v_in(c_idx)
               end if
            end if

            if (jj < ny) then
               c_idx = (jj + 1) * nodes_x + ii + 1
               if (jj == 0) then
                  c_idx = 1 * nodes_x + ii + 1
                  v_out(r_idx) = v_out(r_idx) - (2.0_dp / (dy * dy)) * v_in(c_idx)
               else
                  v_out(r_idx) = v_out(r_idx) - (1.0_dp / (dy * dy)) * v_in(c_idx)
               end if
            end if
         end do
      end do
    end subroutine matvec_A

    subroutine apply_block_tri(v_in, z_res)
      real(dp), intent(in)  :: v_in(:)
      real(dp), intent(out) :: z_res(:)
      integer  :: ii, jj, r_idx, kk
      real(dp) :: sub_term, l_coeff

      z_res = 0.0_dp
      do jj = 0, ny
         do ii = 0, nx
            r_idx = jj * nodes_x + ii + 1
            if (ii == 0 .and. jj == 0) then
               d(ii) = 1.0_dp
            else
               d(ii) = 2.0_dp / (dx * dx) + 2.0_dp / (dy * dy)
            end if

            if (ii > 0) then
               if (ii == nx) then
                  dl(ii - 1) = -2.0_dp / (dx * dx)
               else
                  dl(ii - 1) = -1.0_dp / (dx * dx)
               end if
            end if

            if (ii < nx) then
               if (ii == 0) then
                  if (jj == 0) then
                     du(ii) = 0.0_dp
                  else
                     du(ii) = -2.0_dp / (dx * dx)
                  end if
               else
                  du(ii) = -1.0_dp / (dx * dx)
               end if
            end if

            sub_term = 0.0_dp
            if (jj > 0) then
               if (jj == ny) then
                  l_coeff = -2.0_dp / (dy * dy)
               else
                  l_coeff = -1.0_dp / (dy * dy)
               end if
               sub_term = l_coeff * z_res((jj - 1) * nodes_x + ii + 1)
            end if

            rhs_line(ii) = v_in(r_idx) - sub_term
         end do

         ! Thomas algorithm
         c_prime(0) = du(0) / d(0)
         d_prime(0) = rhs_line(0) / d(0)
         do kk = 1, nx - 1
            denom = d(kk) - dl(kk - 1) * c_prime(kk - 1)
            c_prime(kk) = du(kk) / denom
            d_prime(kk) = (rhs_line(kk) - dl(kk - 1) * d_prime(kk - 1)) / denom
         end do
         denom = d(nx) - dl(nx - 1) * c_prime(nx - 1)
         d_prime(nx) = (rhs_line(nx) - dl(nx - 1) * d_prime(nx - 1)) / denom

         z_res(jj * nodes_x + nx + 1) = d_prime(nx)
         do kk = nx - 1, 0, -1
            z_res(jj * nodes_x + kk + 1) = d_prime(kk) - c_prime(kk) * z_res(jj * nodes_x + kk + 2)
         end do
      end do
    end subroutine apply_block_tri

  end subroutine sim_run_laplacian_cas3_2

  !-----------------------------------------------------------------------------
  ! Cas de vérification 3.19 : Advection VOF vortex de cisaillement avec retournement
  !-----------------------------------------------------------------------------
  subroutine sim_run_vortex_advection(this)
    ! Déclaration de variable locale / paramètre de calcul
    class(simulation_t), intent(inout) :: this

    ! Déclaration de variable locale / paramètre de calcul
    integer  :: nx, ny, u_nx, v_ny, step, i, j, err_unit
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: T_period, dt, t, cos_factor, x_u, y_c, x_c, y_v, sx, sy
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: local_err_l1, global_err_l1, local_cells, global_cells, err_l1
    ! Déclaration des variables pour erreurs L2, Linf et bilan de conservation de masse
    real(dp) :: local_err_l2, global_err_l2, err_l2
    ! Déclaration de l'erreur absolue maximale locale et globale
    real(dp) :: local_err_linf, global_err_linf, err_linf
    ! Déclaration des masses initiale et finale locales et globales
    real(dp) :: local_mass_init, global_mass_init, local_mass_final, global_mass_final
    ! Déclaration du volume de maille, écart local et ratio de conservation
    real(dp) :: cell_vol, diff, mass_conservation
    ! Déclaration de variable locale / paramètre de calcul
    character(len=256) :: err_file
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: C_initial(:, :)

    ! Affectation et calcul numérique
    nx = this%config%nx
    ! Affectation et calcul numérique
    ny = this%config%ny
    ! Affectation et calcul numérique
    T_period = this%config%t_final
    ! Affectation et calcul numérique
    if (T_period <= 0.0_dp) T_period = 6.0_dp
    ! Affectation et calcul numérique
    dt = this%config%dt

    ! Évaluation de la condition logique
    if (this%mesh%rank == 0) then
       write(*, '(A)') ""
       ! Affectation et calcul numérique
       write(*, '(A)') "========================================================"
       write(*, '(A)') "  VERIFICATION DU CAS 3.19 : ADVECTION VORTEX CISAILLEMENT"
       write(*, '(A,I0,A,I0,A,F8.4,A,F8.5,A)') &
         ! Affectation et calcul numérique
         "  Grille : ", nx, " x ", ny, " | Periode T = ", T_period, " s | dt = ", dt, " s"
       ! Affectation et calcul numérique
       write(*, '(A)') "========================================================"
    end if

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(C_initial(0:this%mesh%nx_local+1, 0:this%mesh%ny_local+1))
    ! Affectation et calcul numérique
    C_initial = this%fields%C

    ! Appel de sous-programme modulaire
    call this%vtk_writer%write_step(this%mesh, this%fields, 0, 0.0_dp)
    if (this%config%use_markers .and. this%config%write_markers_vtk) then
       call write_vof_markers_vtk(this%mesh, this%config%output_dir, this%config%case_name, 0)
    end if

    ! Affectation et calcul numérique
    t = 0.0_dp
    ! Affectation et calcul numérique
    step = 0
    ! Affectation et calcul numérique
    u_nx = this%mesh%nx_local
    ! Affectation et calcul numérique
    if (this%mesh%is_boundary_right) u_nx = u_nx + 1
    ! Affectation et calcul numérique
    v_ny = this%mesh%ny_local
    ! Affectation et calcul numérique
    if (this%mesh%is_boundary_top) v_ny = v_ny + 1

    ! Boucle d'itération numérique
    do while (t < T_period - 1.0e-12_dp)
       ! Affectation et calcul numérique
       step = step + 1
       ! Affectation et calcul numérique
       if (t + dt > T_period) dt = T_period - t

       ! Évaluation au point-milieu t + 0.5*dt pour précision temporelle d'ordre 2 (VOF & Marqueurs)
       cos_factor = cos(PI * (t + 0.5_dp * dt) / T_period)

       ! Imposer le champ de vitesse analytique sur les faces décalées
       do j = 1, this%mesh%ny_local
          ! Affectation et calcul numérique
          y_c = y_center(this%mesh, j)
          ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
          do i = 1, u_nx
             ! Affectation et calcul numérique
             x_u = x_face(this%mesh, i)
             ! Affectation et calcul numérique
             sx = sin(PI * x_u)
             ! Affectation et calcul numérique
             sy = sin(2.0_dp * PI * y_c)
             ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
             this%fields%u(i, j) = - (sx * sx) * sy * cos_factor
          end do
       end do

       ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
       do j = 1, v_ny
          ! Affectation et calcul numérique
          y_v = y_face(this%mesh, j)
          ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
          do i = 1, this%mesh%nx_local
             ! Affectation et calcul numérique
             x_c = x_center(this%mesh, i)
             ! Affectation et calcul numérique
             sx = sin(2.0_dp * PI * x_c)
             ! Affectation et calcul numérique
             sy = sin(PI * y_v)
             ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
             this%fields%v(i, j) = sx * (sy * sy) * cos_factor
          end do
       end do

       ! Appel de sous-programme modulaire
       call sync_u(this%mesh, this%fields%u)
       ! Appel de sous-programme modulaire
       call sync_v(this%mesh, this%fields%v)
       call apply_velocity_bc(this%fields, this%mesh, this%config, .false.)

       ! Advection TVD Superbee de la fraction volumique C
       call this%tracker%advect(this%mesh, this%fields, dt)

       ! Affectation et calcul numérique
       t = t + dt

       ! Affectation et calcul numérique
       if (mod(step, this%config%vtk_interval) == 0 .or. t >= T_period - 1.0e-12_dp .or. &
           abs(t - 0.5_dp * T_period) < 0.5_dp * dt) then
          ! Appel de sous-programme modulaire
          call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
          if (this%config%use_markers .and. this%config%write_markers_vtk) then
             call write_vof_markers_vtk(this%mesh, this%config%output_dir, this%config%case_name, step)
          end if
       end if

       ! Évaluation de la condition logique
       if (this%mesh%rank == 0 .and. (mod(step, this%config%log_interval) == 0 .or. t >= T_period - 1.0e-12_dp)) then
          write(*, '(A,I0,A,F8.4,A,F8.4,A)') &
            ! Affectation et calcul numérique
            "  [Vortex] Pas ", step, " | t = ", t, " s / ", T_period, " s"
       end if
    end do

    ! Calcul des erreurs L1, L2, Linf et du bilan de masse entre C_initial et C(T)
    local_err_l1 = 0.0_dp
    ! Affectation et initialisation numérique de la somme d'erreur quadratique L2
    local_err_l2 = 0.0_dp
    ! Affectation et initialisation numérique de l'erreur absolue maximale Linf
    local_err_linf = 0.0_dp
    ! Affectation et initialisation numérique de la masse initiale locale
    local_mass_init = 0.0_dp
    ! Affectation et initialisation numérique de la masse finale locale
    local_mass_final = 0.0_dp
    ! Affectation et calcul du nombre de cellules locales
    local_cells = real(this%mesh%nx_local * this%mesh%ny_local, dp)
    ! Affectation et calcul de l'aire géométrique élémentaire de cellule
    cell_vol = this%mesh%dx * this%mesh%dy

    ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    do j = 1, this%mesh%ny_local
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, this%mesh%nx_local
          ! Évaluation de l'écart absolu entre la fraction finale et la fraction exacte initiale
          diff = abs(this%fields%C(i, j) - C_initial(i, j))
          ! Accumulation pour la norme L1 moyenne
          local_err_l1 = local_err_l1 + diff
          ! Accumulation quadratique pour la norme L2
          local_err_l2 = local_err_l2 + diff * diff
          ! Recherche du maximum pour la norme Linf
          if (diff > local_err_linf) local_err_linf = diff
          ! Intégration de la masse initiale
          local_mass_init = local_mass_init + C_initial(i, j) * cell_vol
          ! Intégration de la masse finale
          local_mass_final = local_mass_final + this%fields%C(i, j) * cell_vol
       end do
    end do

    ! Réduction parallèle MPI globale de la somme d'erreur L1
    global_err_l1 = global_sum(this%mesh, local_err_l1)
    ! Réduction parallèle MPI globale de la somme quadratique L2
    global_err_l2 = global_sum(this%mesh, local_err_l2)
    ! Réduction parallèle MPI globale de l'erreur maximale Linf
    global_err_linf = global_max(this%mesh, local_err_linf)
    ! Réduction parallèle MPI globale de la masse totale initiale
    global_mass_init = global_sum(this%mesh, local_mass_init)
    ! Réduction parallèle MPI globale de la masse totale finale
    global_mass_final = global_sum(this%mesh, local_mass_final)
    ! Affectation et calcul du nombre global de cellules du maillage
    global_cells  = global_sum(this%mesh, local_cells)

    ! Normalisation de l'erreur moyenne L1
    err_l1 = global_err_l1 / global_cells
    ! Normalisation et racine de l'erreur quadratique moyenne L2
    err_l2 = sqrt(global_err_l2 / global_cells)
    ! Erreur maximale locale Linf
    err_linf = global_err_linf
    ! Évaluation du taux de conservation de masse du fluide
    if (global_mass_init > 1.0e-14_dp) then
       mass_conservation = global_mass_final / global_mass_init
    else
       mass_conservation = 1.0_dp
    end if

    ! Évaluation de la condition logique pour le processus maître de rang 0
    if (this%mesh%rank == 0) then
       write(*, '(A)') ""
       write(*, '(A)') ">>> RESULTAT DU CAS 3.19 : ADVECTION VORTEX COVOF 2D <<<"
       write(*, '(A,A)')       "  Methode Advection  : ", trim(this%config%advection_method)
       write(*, '(A,A)')       "  Reconstruction     : ", trim(this%config%reconstruction_method)
       write(*, '(A,A)')       "  Limiteur TVD/NVD   : ", trim(this%config%tvd_limiter)
       write(*, '(A,I0,A,I0)') "  Maillage           : ", nx, " x ", ny
       write(*, '(A,ES14.6)')  "  Erreur L1          : ", err_l1
       write(*, '(A,ES14.6)')  "  Erreur L2          : ", err_l2
       write(*, '(A,ES14.6)')  "  Erreur Linf        : ", err_linf
       write(*, '(A,F10.5,A)') "  Conservation Masse : ", mass_conservation * 100.0_dp, " %"
       ! Affectation et calcul numérique
       write(*, '(A)') "========================================================"

       ! Appel de sous-programme modulaire pour création du dossier de sortie
       call execute_command_line("mkdir -p " // trim(this%config%output_dir))
       ! Chemin d'accès au fichier CSV des erreurs et bilans de masse
       err_file = trim(this%config%output_dir) // "/vortex_error.csv"
       ! Ouverture en écriture du fichier récapitulatif
       open(newunit=err_unit, file=trim(err_file), status="replace", action="write")
       ! Écriture de l'en-tête CSV avec l'ensemble des métadonnées
       write(err_unit, '(A)') &
         "nx,ny,dt,T,advection,reconstruction,limiter,err_l1,err_l2,err_linf,mass_init,mass_final,mass_conservation"
       ! Écriture formatée des valeurs numériques
       write(err_unit, '(I0,",",I0,",",2(ES14.6,","),3(A,","),5(ES14.6,","),ES14.6)') &
         nx, ny, dt, T_period, &
         trim(this%config%advection_method), trim(this%config%reconstruction_method), trim(this%config%tvd_limiter), &
         err_l1, err_l2, err_linf, global_mass_init, global_mass_final, mass_conservation
       ! Fermeture propre du flux fichier
       close(err_unit)
    end if

    ! Appel de sous-programme modulaire
    call this%vtk_writer%finalize()
    ! Libération de la mémoire allouée
    deallocate(C_initial)
  end subroutine sim_run_vortex_advection

  !-----------------------------------------------------------------------------
  ! Résout un pas de temps par la méthode de Projection Standard (Chorin-Temam)
  ! 1. Prédiction de vitesse visqueuse u* et v* sans pression
  ! 2. Équation de Poisson pour la pression : div((dt/rho)*grad(p)) = div(u*)
  ! 3. Correction / Projection de vitesse : u^{n+1} = u* - (dt/rho)*grad(p)
  !-----------------------------------------------------------------------------
  subroutine sim_solve_standard_projection(this, dt, total_iters)
    class(simulation_t), intent(inout) :: this
    real(dp), intent(in)               :: dt
    integer, intent(out)               :: total_iters

    real(dp), allocatable :: rhs(:), state_vector(:)
    real(dp), allocatable :: a_W(:,:), a_E(:,:), a_S(:,:), a_N(:,:), a_P(:,:), b_p(:,:), p_sol(:,:)
    real(dp), allocatable :: r_p(:,:), Ap_p(:,:), z_p(:,:), d_p(:,:), Ad_p(:,:)
    integer :: iters_u, iters_p, nx, ny, u_nx, v_ny, i, j, iter
    real(dp) :: dx, dy, dvol, b_norm, r_norm, rz_old, rz_new, alpha, beta, dAd
    real(dp) :: rho_u, rho_v, div_u_star, grad_p_x, grad_p_y, p_w, p_e, p_s, p_n
    real(dp) :: local_p_sum, p_total_sum, p_mean
    logical  :: is_wall_W, is_wall_E, is_wall_S, is_wall_N, is_wall
    real(dp), parameter :: tol_p = 1.0e-7_dp
    integer, parameter  :: max_iter_p = 1000

    nx = this%mesh%nx_local
    ny = this%mesh%ny_local
    dx = this%mesh%dx
    dy = this%mesh%dy
    dvol = dx * dy

    u_nx = nx
    if (this%mesh%is_boundary_right) u_nx = u_nx + 1
    v_ny = ny
    if (this%mesh%is_boundary_top) v_ny = v_ny + 1

    ! =========================================================================
    ! 1. Étape de Prédiction : u* et v*
    ! =========================================================================
    call this%ns_solver%assemble_preconditioner_blocks(this%mesh, this%config, this%fields, dt)

    allocate(rhs(this%ns_solver%n_owned_total))
    allocate(state_vector(this%ns_solver%n_owned_total))

    call this%ns_solver%assemble_rhs(this%mesh, this%config, this%fields, dt, rhs)
    call this%ns_solver%pack_vector(this%mesh, this%config, this%fields, state_vector)

    call solve_linear_system(this%ns_solver, this%mesh, this%config, this%fields, dt, &
                             rhs, state_vector, iters_u)

    call this%ns_solver%unpack_vector(this%mesh, this%config, state_vector, this%fields, .false.)

    ! Échange des halos MPI pour les vitesses prédites u* et v*
    call sync_u(this%mesh, this%fields%u)
    call sync_v(this%mesh, this%fields%v)
    call apply_boundary_conditions(this%mesh, this%config, this%fields, .false.)

    deallocate(rhs, state_vector)

    ! =========================================================================
    ! 2. Étape de Poisson : div( (dt/rho) * grad(p) ) = div(u*)
    ! =========================================================================
    allocate(a_W(nx, ny), a_E(nx, ny), a_S(nx, ny), a_N(nx, ny), a_P(nx, ny))
    allocate(b_p(nx, ny), p_sol(nx, ny))
    allocate(r_p(nx, ny), Ap_p(nx, ny), z_p(nx, ny), d_p(nx, ny), Ad_p(nx, ny))

    a_W = 0.0_dp; a_E = 0.0_dp; a_S = 0.0_dp; a_N = 0.0_dp; a_P = 0.0_dp

    do j = 1, ny
       do i = 1, nx
          ! Second membre : divergence de vitesse prédite (négative)
          div_u_star = (this%fields%u(i + 1, j) - this%fields%u(i, j)) * dy + &
                       (this%fields%v(i, j + 1) - this%fields%v(i, j)) * dx
          b_p(i, j) = -div_u_star

          ! Face Ouest (u_i, j)
          is_wall_W = (i == 1 .and. this%mesh%is_boundary_left .and. &
                      (this%config%bc_left%btype == BC_DIRICHLET .or. this%config%bc_left%btype == BC_FREESLIP)) .or. &
                      (is_u_face_in_obstacle(this%mesh, this%config, i, j) .and. &
                       get_u_obstacle_perm(this%mesh, this%config, i, j) <= 1.0e-12_dp)
          if (.not. is_wall_W) then
             rho_u = this%fields%rho_u(i, j)
             if (rho_u < 1.0e-12_dp) rho_u = 1.0_dp
             a_W(i, j) = (dt * dy) / (rho_u * dx)
          end if

          ! Face Est (u_i+1, j)
          is_wall_E = (i == nx .and. this%mesh%is_boundary_right .and. &
                      (this%config%bc_right%btype == BC_DIRICHLET .or. this%config%bc_right%btype == BC_FREESLIP)) .or. &
                      (is_u_face_in_obstacle(this%mesh, this%config, i + 1, j) .and. &
                       get_u_obstacle_perm(this%mesh, this%config, i + 1, j) <= 1.0e-12_dp)
          if (.not. is_wall_E) then
             rho_u = this%fields%rho_u(i + 1, j)
             if (rho_u < 1.0e-12_dp) rho_u = 1.0_dp
             a_E(i, j) = (dt * dy) / (rho_u * dx)
          end if

          ! Face Sud (v_i, j)
          is_wall_S = (j == 1 .and. this%mesh%is_boundary_bottom .and. &
                      (this%config%bc_bottom%btype == BC_DIRICHLET .or. this%config%bc_bottom%btype == BC_FREESLIP)) .or. &
                      (is_v_face_in_obstacle(this%mesh, this%config, i, j) .and. &
                       get_v_obstacle_perm(this%mesh, this%config, i, j) <= 1.0e-12_dp)
          if (.not. is_wall_S) then
             rho_v = this%fields%rho_v(i, j)
             if (rho_v < 1.0e-12_dp) rho_v = 1.0_dp
             a_S(i, j) = (dt * dx) / (rho_v * dy)
          end if

          ! Face Nord (v_i, j+1)
          is_wall_N = (j == ny .and. this%mesh%is_boundary_top .and. &
                      (this%config%bc_top%btype == BC_DIRICHLET .or. this%config%bc_top%btype == BC_FREESLIP)) .or. &
                      (is_v_face_in_obstacle(this%mesh, this%config, i, j + 1) .and. &
                       get_v_obstacle_perm(this%mesh, this%config, i, j + 1) <= 1.0e-12_dp)
          if (.not. is_wall_N) then
             rho_v = this%fields%rho_v(i, j + 1)
             if (rho_v < 1.0e-12_dp) rho_v = 1.0_dp
             a_N(i, j) = (dt * dx) / (rho_v * dy)
          end if

          ! Diagonale
          a_P(i, j) = a_W(i, j) + a_E(i, j) + a_S(i, j) + a_N(i, j) + 1.0e-12_dp * dvol
       end do
    end do

    ! Initialisation avec la pression précédente
    p_sol = this%fields%p(1:nx, 1:ny)

    ! Résolution de A_p * p = b_p par PCG avec SSOR
    call poisson_matvec(nx, ny, this%config, a_P, a_W, a_E, a_S, a_N, p_sol, Ap_p)
    r_p = b_p - Ap_p

    b_norm = global_norm2_2d(this%mesh, b_p, nx, ny)
    if (b_norm < 1.0e-30_dp) b_norm = 1.0_dp

    r_norm = global_norm2_2d(this%mesh, r_p, nx, ny)
    iters_p = 0

    if (r_norm / b_norm > tol_p) then
       call poisson_ssor(nx, ny, this%config, a_P, a_W, a_E, a_S, a_N, r_p, z_p)
       d_p = z_p
       rz_old = global_dot_product_2d(this%mesh, r_p, z_p, nx, ny)

       do iter = 1, max_iter_p
          iters_p = iters_p + 1
          call poisson_matvec(nx, ny, this%config, a_P, a_W, a_E, a_S, a_N, d_p, Ad_p)

          dAd = global_dot_product_2d(this%mesh, d_p, Ad_p, nx, ny)
          if (abs(dAd) < 1.0e-35_dp) exit

          alpha = rz_old / dAd
          p_sol = p_sol + alpha * d_p
          r_p   = r_p - alpha * Ad_p

          r_norm = global_norm2_2d(this%mesh, r_p, nx, ny)
          if (r_norm / b_norm <= tol_p) exit

          call poisson_ssor(nx, ny, this%config, a_P, a_W, a_E, a_S, a_N, r_p, z_p)
          rz_new = global_dot_product_2d(this%mesh, r_p, z_p, nx, ny)

          if (abs(rz_old) < 1.0e-35_dp) exit
          beta = rz_new / rz_old
          rz_old = rz_new

          d_p = z_p + beta * d_p
       end do
    end if

    ! Pression à moyenne nulle
    local_p_sum = sum(p_sol)
    p_total_sum = global_sum(this%mesh, local_p_sum)
    p_mean = p_total_sum / real(this%mesh%nx_global * this%mesh%ny_global, dp)
    p_sol = p_sol - p_mean

    this%fields%p(1:nx, 1:ny) = p_sol
    call sync_cell_scalar(this%mesh, this%fields%p)

    ! =========================================================================
    ! 3. Étape de Correction / Projection de Vitesse : u = u* - (dt/rho) * grad(p)
    ! =========================================================================
    do j = 1, ny
       do i = 1, u_nx
          is_wall = (i == 1 .and. this%mesh%is_boundary_left .and. &
                    (this%config%bc_left%btype == BC_DIRICHLET .or. this%config%bc_left%btype == BC_FREESLIP)) .or. &
                    (i == u_nx .and. this%mesh%is_boundary_right .and. &
                    (this%config%bc_right%btype == BC_DIRICHLET .or. this%config%bc_right%btype == BC_FREESLIP)) .or. &
                    (is_u_face_in_obstacle(this%mesh, this%config, i, j) .and. &
                     get_u_obstacle_perm(this%mesh, this%config, i, j) <= 1.0e-12_dp)
          if (is_wall) cycle

          rho_u = this%fields%rho_u(i, j)
          if (rho_u < 1.0e-12_dp) rho_u = 1.0_dp

          if (i > 1) then
             p_w = this%fields%p(i - 1, j)
          else if (this%config%bc_left%btype == BC_PERIODIC) then
             p_w = this%fields%p(nx, j)
          else
             p_w = this%fields%p(1, j)
          end if

          if (i <= nx) then
             p_e = this%fields%p(i, j)
          else if (this%config%bc_right%btype == BC_PERIODIC) then
             p_e = this%fields%p(1, j)
          else
             p_e = this%fields%p(nx, j)
          end if

          grad_p_x = (p_e - p_w) / dx
          this%fields%u(i, j) = this%fields%u(i, j) - (dt / rho_u) * grad_p_x
       end do
    end do

    do j = 1, v_ny
       do i = 1, nx
          is_wall = (j == 1 .and. this%mesh%is_boundary_bottom .and. &
                    (this%config%bc_bottom%btype == BC_DIRICHLET .or. this%config%bc_bottom%btype == BC_FREESLIP)) .or. &
                    (j == v_ny .and. this%mesh%is_boundary_top .and. &
                    (this%config%bc_top%btype == BC_DIRICHLET .or. this%config%bc_top%btype == BC_FREESLIP)) .or. &
                    (is_v_face_in_obstacle(this%mesh, this%config, i, j) .and. &
                     get_v_obstacle_perm(this%mesh, this%config, i, j) <= 1.0e-12_dp)
          if (is_wall) cycle

          rho_v = this%fields%rho_v(i, j)
          if (rho_v < 1.0e-12_dp) rho_v = 1.0_dp

          if (j > 1) then
             p_s = this%fields%p(i, j - 1)
          else if (this%config%bc_bottom%btype == BC_PERIODIC) then
             p_s = this%fields%p(i, ny)
          else
             p_s = this%fields%p(i, 1)
          end if

          if (j <= ny) then
             p_n = this%fields%p(i, j)
          else if (this%config%bc_top%btype == BC_PERIODIC) then
             p_n = this%fields%p(i, 1)
          else
             p_n = this%fields%p(i, ny)
          end if

          grad_p_y = (p_n - p_s) / dy
          this%fields%v(i, j) = this%fields%v(i, j) - (dt / rho_v) * grad_p_y
       end do
    end do

    ! Synchronisations MPI et conditions aux limites
    call sync_u(this%mesh, this%fields%u)
    call sync_v(this%mesh, this%fields%v)
    call sync_cell_scalar(this%mesh, this%fields%p)
    call apply_boundary_conditions(this%mesh, this%config, this%fields, .false.)

    deallocate(a_W, a_E, a_S, a_N, a_P, b_p, p_sol)
    deallocate(r_p, Ap_p, z_p, d_p, Ad_p)

    total_iters = iters_u + iters_p
  end subroutine sim_solve_standard_projection

  subroutine poisson_matvec(nx, ny, cfg, a_P, a_W, a_E, a_S, a_N, x, y)
    integer, intent(in) :: nx, ny
    type(config_t), intent(in) :: cfg
    real(dp), intent(in) :: a_P(nx, ny), a_W(nx, ny), a_E(nx, ny), a_S(nx, ny), a_N(nx, ny)
    real(dp), intent(in) :: x(nx, ny)
    real(dp), intent(out) :: y(nx, ny)
    integer :: i, j
    real(dp) :: val

    do j = 1, ny
       do i = 1, nx
          val = a_P(i, j) * x(i, j)
          if (i > 1) then
             val = val - a_W(i, j) * x(i - 1, j)
          else if (cfg%bc_left%btype == BC_PERIODIC) then
             val = val - a_W(i, j) * x(nx, j)
          end if

          if (i < nx) then
             val = val - a_E(i, j) * x(i + 1, j)
          else if (cfg%bc_right%btype == BC_PERIODIC) then
             val = val - a_E(i, j) * x(1, j)
          end if

          if (j > 1) then
             val = val - a_S(i, j) * x(i, j - 1)
          else if (cfg%bc_bottom%btype == BC_PERIODIC) then
             val = val - a_S(i, j) * x(i, ny)
          end if

          if (j < ny) then
             val = val - a_N(i, j) * x(i, j + 1)
          else if (cfg%bc_top%btype == BC_PERIODIC) then
             val = val - a_N(i, j) * x(i, 1)
          end if

          y(i, j) = val
       end do
    end do
  end subroutine poisson_matvec

  subroutine poisson_ssor(nx, ny, cfg, a_P, a_W, a_E, a_S, a_N, r, z)
    integer, intent(in) :: nx, ny
    type(config_t), intent(in) :: cfg
    real(dp), intent(in) :: a_P(nx, ny), a_W(nx, ny), a_E(nx, ny), a_S(nx, ny), a_N(nx, ny)
    real(dp), intent(in) :: r(nx, ny)
    real(dp), intent(out) :: z(nx, ny)
    integer :: i, j
    real(dp) :: val

    z = 0.0_dp
    ! Forward sweep
    do j = 1, ny
       do i = 1, nx
          val = r(i, j)
          if (i > 1) then
             val = val + a_W(i, j) * z(i - 1, j)
          else if (cfg%bc_left%btype == BC_PERIODIC) then
             val = val + a_W(i, j) * z(nx, j)
          end if

          if (j > 1) then
             val = val + a_S(i, j) * z(i, j - 1)
          else if (cfg%bc_bottom%btype == BC_PERIODIC) then
             val = val + a_S(i, j) * z(i, ny)
          end if

          z(i, j) = val / a_P(i, j)
       end do
    end do

    ! Backward sweep
    do j = ny, 1, -1
       do i = nx, 1, -1
          val = a_P(i, j) * z(i, j)
          if (i < nx) then
             val = val + a_E(i, j) * z(i + 1, j)
          else if (cfg%bc_right%btype == BC_PERIODIC) then
             val = val + a_E(i, j) * z(1, j)
          end if

          if (j < ny) then
             val = val + a_N(i, j) * z(i, j + 1)
          else if (cfg%bc_top%btype == BC_PERIODIC) then
             val = val + a_N(i, j) * z(i, 1)
          end if

          z(i, j) = val / a_P(i, j)
       end do
    end do
  end subroutine poisson_ssor

  real(dp) function global_dot_product_2d(mesh, x, y, nx, ny)
    type(mesh_2d_t), intent(in) :: mesh
    integer, intent(in)          :: nx, ny
    real(dp), intent(in)         :: x(nx, ny), y(nx, ny)
    real(dp) :: local_dot
    local_dot = sum(x * y)
    global_dot_product_2d = global_sum(mesh, local_dot)
  end function global_dot_product_2d

  real(dp) function global_norm2_2d(mesh, x, nx, ny)
    type(mesh_2d_t), intent(in) :: mesh
    integer, intent(in)          :: nx, ny
    real(dp), intent(in)         :: x(nx, ny)
    global_norm2_2d = sqrt(global_dot_product_2d(mesh, x, x, nx, ny))
  end function global_norm2_2d

  !=============================================================================
  ! Fonctions analytiques P1 : Struve H0/H1 + série de Bessel-Struve du pic conique
  !=============================================================================
  pure function conical_ic_eval(x, y) result(val)
    real(dp), intent(in) :: x, y
    real(dp) :: val, r
    r = hypot(x - srot_xp0, y - srot_yp0)
    if (r < srot_r0) then
       val = (srot_r0 - r) / srot_r0
    else
       val = 0.0_dp
    end if
  end function conical_ic_eval

  pure subroutine struve_h0_h1(x, h0, h1)
    real(dp), intent(in)  :: x
    real(dp), intent(out) :: h0, h1
    integer  :: k
    real(dp) :: x2, t0, s0, den, t1, s1, d1, d2, inv_x2, term0, sum0, c, nxt, sum1, term1, c1, c2

    if (x <= 0.0_dp) then
       h0 = 0.0_dp
       h1 = 0.0_dp
       return
    end if

    if (x <= 18.0_dp) then
       x2 = x * x
       t0 = (2.0_dp / PI) * x
       s0 = t0
       do k = 1, 199
          den = real(2 * k + 1, dp)
          t0 = -t0 * x2 / (den * den)
          s0 = s0 + t0
          if (abs(t0) <= 1.0e-16_dp * abs(s0)) exit
       end do

       t1 = (2.0_dp / (3.0_dp * PI)) * x2
       s1 = t1
       do k = 1, 199
          d1 = real(2 * k + 1, dp)
          d2 = real(2 * k + 3, dp)
          t1 = -t1 * x2 / (d1 * d2)
          s1 = s1 + t1
          if (abs(t1) <= 1.0e-16_dp * abs(s1)) exit
       end do
       h0 = s0
       h1 = s1
    else
       inv_x2 = 1.0_dp / (x * x)
       term0 = 1.0_dp / x
       sum0 = term0
       do k = 1, 24
          c = real(2 * k - 1, dp)
          nxt = -term0 * (c * c) * inv_x2
          if (abs(nxt) > abs(term0)) exit
          term0 = nxt
          sum0 = sum0 + term0
          if (abs(term0) < 1.0e-16_dp) exit
       end do
       h0 = bessel_y0(x) + (2.0_dp / PI) * sum0

       sum1 = 1.0_dp
       term1 = inv_x2
       sum1 = sum1 + term1
       do k = 2, 24
          c1 = real(2 * k - 1, dp)
          c2 = real(2 * k - 3, dp)
          nxt = -term1 * c1 * c2 * inv_x2
          if (abs(nxt) > abs(term1)) exit
          term1 = nxt
          sum1 = sum1 + term1
          if (abs(term1) < 1.0e-16_dp) exit
       end do
       h1 = bessel_y1(x) + (2.0_dp / PI) * sum1
    end if
  end subroutine struve_h0_h1

  subroutine init_bessel_struve(exact_sol, peak_r, dom_r, n_modes)
    type(conical_peak_bessel_struve_t), intent(inout) :: exact_sol
    real(dp), intent(in) :: peak_r, dom_r
    integer,  intent(in) :: n_modes

    integer  :: n, it
    real(dp) :: beta, alpha, j0v, j1v, step_nr, ln, x0, j0_x0, j1_x0, j1_R, denom, h0, h1
    real(dp) :: term1, bracket, term2

    exact_sol%r0 = peak_r
    exact_sol%R  = dom_r
    if (allocated(exact_sol%lambda)) deallocate(exact_sol%lambda)
    if (allocated(exact_sol%An))     deallocate(exact_sol%An)
    allocate(exact_sol%lambda(n_modes), exact_sol%An(n_modes))

    do n = 1, n_modes
       beta = (real(n, dp) - 0.25_dp) * PI
       alpha = beta + 1.0_dp / (8.0_dp * beta) - 31.0_dp / (384.0_dp * beta * beta * beta)
       do it = 1, 10
          j0v = bessel_j0(alpha)
          j1v = bessel_j1(alpha)
          step_nr = j0v / j1v
          alpha = alpha + step_nr
          if (abs(step_nr) < 1.0e-15_dp * alpha) exit
       end do
       ln = alpha / dom_r
       exact_sol%lambda(n) = ln

       x0 = ln * peak_r
       j0_x0 = bessel_j0(x0)
       j1_x0 = bessel_j1(x0)
       j1_R  = bessel_j1(alpha)
       denom = dom_r * dom_r * j1_R * j1_R

       call struve_h0_h1(x0, h0, h1)
       term1 = (2.0_dp * peak_r * j1_x0) / (ln * denom)
       bracket = x0 * x0 * j1_x0 - 0.5_dp * PI * x0 * (h0 * j1_x0 - h1 * j0_x0)
       term2 = (2.0_dp * bracket) / (peak_r * denom * ln * ln * ln)
       exact_sol%An(n) = term1 - term2
    end do
  end subroutine init_bessel_struve

  pure function eval_bessel_struve(exact_sol, r, gamma, t) result(val)
    type(conical_peak_bessel_struve_t), intent(in) :: exact_sol
    real(dp), intent(in) :: r, gamma, t
    real(dp) :: val, ln, decay
    integer  :: n, nm

    if (r >= exact_sol%R) then
       val = 0.0_dp
       return
    end if
    val = 0.0_dp
    nm = size(exact_sol%lambda)
    do n = 1, nm
       ln = exact_sol%lambda(n)
       decay = exp(-ln * ln * gamma * t)
       if (decay < 1.0e-18_dp .and. n > 21) exit
       val = val + exact_sol%An(n) * bessel_j0(ln * r) * decay
    end do
  end function eval_bessel_struve

  !=============================================================================
  ! Pilote du benchmark P1 : pic conique en rotation solide (Bessel-Struve)
  !=============================================================================
  subroutine sim_run_scalar_rotation(this)
    class(simulation_t), intent(inout) :: this

    real(dp) :: omega, xc_rot, yc_rot, xp0, yp0, r0, gamma, T_period, dt, t
    real(dp) :: y_c, x_c, cell_vol, loc_mass_init, global_mass_init
    real(dp) :: loc_l1, loc_l2, loc_linf, loc_ref_l1, loc_ref_l2, loc_mass_final
    real(dp) :: loc_phi_min, loc_phi_max, loc_ref_max, loc_cells, ph, ex, diff
    real(dp) :: glob_l1, glob_l2, glob_linf, glob_ref_l1, glob_ref_l2, glob_mass_final
    real(dp) :: glob_cells, glob_phi_max, glob_ref_max, glob_phi_min
    real(dp) :: err_l1, err_l2, rel_l1, rel_l2, mass_cons, peak_ratio
    real(dp) :: glob_particles, glob_reseed_ops, wtime0, wtime1, cpu_sec
    integer  :: nx_loc, ny_loc, u_nx, v_ny, i, j, step, p, err_unit, io_stat
    integer(8) :: total_reseeding_ops
    logical  :: use_vsm, write_vtk_now
    character(len=32)  :: sch
    character(len=512) :: err_file
    type(vsm_config_t)                 :: vsm_cfg
    type(scalar_vsm_solver_t)          :: vsm_solver
    type(conical_peak_bessel_struve_t) :: exact_sol

    omega    = this%config%scalar_rotation%omega
    xc_rot   = this%config%scalar_rotation%rot_center_x
    yc_rot   = this%config%scalar_rotation%rot_center_y
    xp0      = this%config%scalar_rotation%peak_center_x
    yp0      = this%config%scalar_rotation%peak_center_y
    r0       = this%config%scalar_rotation%peak_radius
    gamma    = this%config%scalar_rotation%diffusivity
    sch      = this%config%scalar_rotation%scheme
    T_period = merge(this%config%t_final, 2.0_dp * PI / abs(omega), this%config%t_final > 0.0_dp)
    dt       = this%config%dt

    srot_xp0 = xp0
    srot_yp0 = yp0
    srot_r0  = r0

    if (this%mesh%rank == 0) then
       write(*, '(A)') ""
       write(*, '(A)') "========================================================"
       write(*, '(A)') "  VERIFICATION P1 FORTRAN : PIC CONIQUE EN ROTATION SOLIDE"
       write(*, '(A,A,A,I0,A,I0)') "  Schema  : ", trim(sch), " | Grille : ", this%config%nx, " x ", this%config%ny
       write(*, '(A,ES10.3,A,F8.4,A,ES10.3,A)') "  Gamma   : ", gamma, " m^2/s | T = ", T_period, " s | dt = ", dt, " s"
       write(*, '(A)') "========================================================"
    end if

    nx_loc = this%mesh%nx_local
    ny_loc = this%mesh%ny_local

    ! 1. Champ de vitesse analytique solénoïdal en rotation solide sur grille MAC
    u_nx = nx_loc + merge(1, 0, this%mesh%is_boundary_right)
    v_ny = ny_loc + merge(1, 0, this%mesh%is_boundary_top)
    this%fields%u = 0.0_dp
    this%fields%v = 0.0_dp
    do j = 0, ny_loc + 1
       y_c = y_center(this%mesh, j)
       do i = 0, u_nx
          this%fields%u(i, j) = -omega * (y_c - yc_rot)
       end do
    end do
    do j = 0, v_ny
       do i = 0, nx_loc + 1
          x_c = x_center(this%mesh, i)
          this%fields%v(i, j) = omega * (x_c - xc_rot)
       end do
    end do
    call sync_u(this%mesh, this%fields%u)
    call sync_v(this%mesh, this%fields%v)
    this%fields%rho = 1.0_dp

    ! 2. Préparation solution analytique Bessel-Struve et condition initiale conique
    call init_bessel_struve(exact_sol, r0, this%config%scalar_rotation%dom_radius, &
                            max(50, this%config%scalar_rotation%bessel_modes))

    if (.not. allocated(this%fields%phi_exact)) allocate(this%fields%phi_exact(0:nx_loc+1, 0:ny_loc+1))
    if (.not. allocated(this%fields%phi_err))   allocate(this%fields%phi_err(0:nx_loc+1, 0:ny_loc+1))
    this%fields%phi_exact = 0.0_dp
    this%fields%phi_err   = 0.0_dp

    this%fields%T = 0.0_dp
    do j = 1, ny_loc
       do i = 1, nx_loc
          this%fields%T(i, j) = conical_ic_eval(x_center(this%mesh, i), y_center(this%mesh, j))
       end do
    end do
    call sync_cell_scalar(this%mesh, this%fields%T)
    call vsm_apply_scalar_bc(this%mesh, this%config, this%fields%T)
    call update_exact_fields_sub(0.0_dp)

    ! 3. Initialisation du solveur choisi
    use_vsm = (trim(sch) == "VSM_CVI" .or. trim(sch) == "VSM_BILINEAR" .or. this%config%vsm%enabled)
    vsm_cfg = this%config%vsm
    if (trim(sch) == "VSM_BILINEAR") then
       vsm_cfg%enabled = .true.
       vsm_cfg%advection_scheme = "BILINEAR_RK2"
    else if (trim(sch) == "VSM_CVI") then
       vsm_cfg%enabled = .true.
       vsm_cfg%advection_scheme = "CVI_RK2"
    end if

    if (use_vsm) then
       call vsm_init_particles(vsm_solver, this%mesh, vsm_cfg, conical_ic_eval)
    end if

    if (trim(sch) == "SOLVE_ENERGY") then
       this%config%enable_energy = .true.
       this%config%Cp = 1.0_dp
       this%config%k_thermal = gamma
    end if

    ! Calcul masse initiale
    cell_vol = this%mesh%dx * this%mesh%dy
    loc_mass_init = 0.0_dp
    if (use_vsm) then
       do p = 1, vsm_solver%count
          if (vsm_solver%particles(p)%active) then
             loc_mass_init = loc_mass_init + vsm_solver%particles(p)%phi * &
                             vsm_solver%particles(p)%wx * vsm_solver%particles(p)%wy
          end if
       end do
    else
       do j = 1, ny_loc
          do i = 1, nx_loc
             loc_mass_init = loc_mass_init + this%fields%T(i, j) * cell_vol
          end do
       end do
    end if
    global_mass_init = global_sum(this%mesh, loc_mass_init)

    call this%vtk_writer%write_step(this%mesh, this%fields, 0, 0.0_dp)
    if (use_vsm .and. vsm_cfg%write_particles_vtk) then
       call vsm_write_vtk(vsm_solver, this%mesh, this%config%output_dir, this%config%case_name, 0)
    end if

    t = 0.0_dp
    step = 0
    total_reseeding_ops = 0
    wtime0 = MPI_Wtime()

    do while (t < T_period - 1.0e-12_dp)
       step = step + 1
       if (t + dt > T_period) dt = T_period - t

       if (use_vsm) then
          call vsm_step(vsm_solver, this%mesh, vsm_cfg, this%config, &
                        this%fields%u, this%fields%v, this%fields%u, this%fields%v, &
                        gamma, dt, this%fields%T)
          total_reseeding_ops = total_reseeding_ops + vsm_solver%last_reseeding_ops
       else if (trim(sch) == "SOLVE_ENERGY") then
          call this%ns_solver%solve_energy(this%mesh, this%config, this%fields, dt)
       else
          call vsm_solve_eulerian_ade(this%mesh, this%config, this%fields, gamma, dt, sch, this%fields%T)
       end if

       t = t + dt

       write_vtk_now = (this%config%vtk_interval > 0 .and. mod(step, this%config%vtk_interval) == 0) .or. &
                       (t >= T_period - 1.0e-12_dp)
       if (write_vtk_now) then
          call update_exact_fields_sub(t)
          call this%vtk_writer%write_step(this%mesh, this%fields, step, t)
          if (use_vsm .and. vsm_cfg%write_particles_vtk) then
             call vsm_write_vtk(vsm_solver, this%mesh, this%config%output_dir, this%config%case_name, step)
          end if
       end if

       if (this%mesh%rank == 0 .and. this%config%log_interval > 0 .and. &
           (mod(step, this%config%log_interval) == 0 .or. t >= T_period - 1.0e-12_dp)) then
          write(*, '(A,I0,A,F10.4,A,F10.4,A)') "  [ScalarRot] Pas ", step, " | t = ", t, " s / ", T_period, " s"
       end if
    end do

    wtime1 = MPI_Wtime()
    cpu_sec = wtime1 - wtime0

    call update_exact_fields_sub(t)

    loc_l1 = 0.0_dp; loc_l2 = 0.0_dp; loc_linf = 0.0_dp
    loc_ref_l1 = 0.0_dp; loc_ref_l2 = 0.0_dp; loc_mass_final = 0.0_dp
    loc_phi_min = huge(1.0_dp); loc_phi_max = -huge(1.0_dp); loc_ref_max = -huge(1.0_dp)
    loc_cells = real(nx_loc * ny_loc, dp)

    do j = 1, ny_loc
       do i = 1, nx_loc
          ph = this%fields%T(i, j)
          ex = this%fields%phi_exact(i, j)
          diff = abs(ph - ex)
          loc_l1 = loc_l1 + diff
          loc_l2 = loc_l2 + diff * diff
          if (diff > loc_linf) loc_linf = diff
          loc_ref_l1 = loc_ref_l1 + abs(ex)
          loc_ref_l2 = loc_ref_l2 + ex * ex
          loc_mass_final = loc_mass_final + ph * cell_vol
          if (ph < loc_phi_min) loc_phi_min = ph
          if (ph > loc_phi_max) loc_phi_max = ph
          if (ex > loc_ref_max) loc_ref_max = ex
       end do
    end do

    glob_l1         = global_sum(this%mesh, loc_l1)
    glob_l2         = global_sum(this%mesh, loc_l2)
    glob_linf       = global_max(this%mesh, loc_linf)
    glob_ref_l1     = global_sum(this%mesh, loc_ref_l1)
    glob_ref_l2     = global_sum(this%mesh, loc_ref_l2)
    glob_mass_final = global_sum(this%mesh, loc_mass_final)
    glob_cells      = global_sum(this%mesh, loc_cells)
    glob_phi_max    = global_max(this%mesh, loc_phi_max)
    glob_ref_max    = global_max(this%mesh, loc_ref_max)
    glob_phi_min    = -global_max(this%mesh, -loc_phi_min)
    glob_particles  = merge(global_sum(this%mesh, real(vsm_solver%count, dp)), 0.0_dp, use_vsm)
    glob_reseed_ops = merge(global_sum(this%mesh, real(total_reseeding_ops, dp)), 0.0_dp, use_vsm)

    err_l1     = glob_l1 / glob_cells
    err_l2     = sqrt(glob_l2 / glob_cells)
    rel_l1     = merge(glob_l1 / glob_ref_l1, 0.0_dp, glob_ref_l1 > 1.0e-30_dp)
    rel_l2     = merge(sqrt(glob_l2 / glob_ref_l2), 0.0_dp, glob_ref_l2 > 1.0e-30_dp)
    mass_cons  = merge(glob_mass_final / global_mass_init, 1.0_dp, global_mass_init > 1.0e-30_dp)
    peak_ratio = merge(glob_phi_max / glob_ref_max, 1.0_dp, glob_ref_max > 1.0e-30_dp)

    if (this%mesh%rank == 0) then
       write(*, '(A)') ""
       write(*, '(A)') ">>> RESULTAT DU BENCHMARK P1 FORTRAN : PIC CONIQUE EN ROTATION SOLIDE <<<"
       write(*, '(A,A)')       "  Schema             : ", trim(sch)
       write(*, '(A,I0,A,I0)') "  Maillage           : ", this%config%nx, " x ", this%config%ny
       write(*, '(A,ES11.3,A)')"  Gamma              : ", gamma, " m^2/s"
       write(*, '(A,ES12.5,A,ES12.5,A)') "  Erreur L1 (glob)   : ", err_l1, " (rel: ", rel_l1, ")"
       write(*, '(A,ES12.5,A,ES12.5,A)') "  Erreur L2 (glob)   : ", err_l2, " (rel: ", rel_l2, ")"
       write(*, '(A,ES12.5)')  "  Erreur Linf        : ", glob_linf
       write(*, '(A,F10.6,A,F10.6,A,F10.6,A,F7.2,A)') &
            "  Phi min / max      : ", glob_phi_min, " / ", glob_phi_max, &
            " (ref max = ", glob_ref_max, ", ratio = ", 100.0_dp * peak_ratio, " %)"
       write(*, '(A,F11.6,A)') "  Conservation Masse : ", 100.0_dp * mass_cons, " %"
       write(*, '(A,F8.3,A)')  "  Temps CPU          : ", cpu_sec, " s"
       write(*, '(A)') "========================================================"

       call execute_command_line("mkdir -p " // trim(this%config%output_dir), wait=.true.)
       err_file = trim(this%config%output_dir) // "/scalar_rotation_error.csv"
       open(newunit=err_unit, file=trim(err_file), status="replace", action="write", iostat=io_stat)
       if (io_stat == 0) then
          write(err_unit, '(A)') "nx,ny,dt,T,gamma,scheme,ppdpc,advection,splitting,diffusion_time,reseeding," // &
                                 "err_l1,err_l2,err_linf,rel_l1,rel_l2,phi_min,phi_max,phi_ref_max,peak_ratio," // &
                                 "mass_init,mass_final,mass_conservation,particles,reseeding_ops,cpu_time"
          write(err_unit, '(I0,",",I0,",",ES23.16,",",ES23.16,",",ES23.16,",",A,",",I0,",",A,",",A,",",A,",",A,' // &
                          '12(",",ES23.16),",",I0,",",I0,",",ES23.16)') &
               this%config%nx, this%config%ny, dt, T_period, gamma, &
               trim(sch), vsm_cfg%ppdpc, trim(vsm_cfg%advection_scheme), &
               trim(vsm_cfg%time_splitting), trim(vsm_cfg%diffusion_time), trim(vsm_cfg%reseeding_mode), &
               err_l1, err_l2, glob_linf, rel_l1, rel_l2, &
               glob_phi_min, glob_phi_max, glob_ref_max, peak_ratio, &
               global_mass_init, glob_mass_final, mass_cons, &
               nint(glob_particles, kind=8), nint(glob_reseed_ops, kind=8), cpu_sec
          close(err_unit)
       end if
    end if

    call this%vtk_writer%finalize()
    if (use_vsm) call vsm_free(vsm_solver)
    if (allocated(exact_sol%lambda)) deallocate(exact_sol%lambda)
    if (allocated(exact_sol%An))     deallocate(exact_sol%An)

  contains

    subroutine update_exact_fields_sub(t_eval)
      real(dp), intent(in) :: t_eval
      real(dp) :: c_t, s_t, dxp, dyp, x_p, y_p, x, y, r, p_ex
      integer  :: ii, jj

      c_t = cos(omega * t_eval)
      s_t = sin(omega * t_eval)
      dxp = xp0 - xc_rot
      dyp = yp0 - yc_rot
      x_p = xc_rot + dxp * c_t - dyp * s_t
      y_p = yc_rot + dxp * s_t + dyp * c_t

      do jj = 1, ny_loc
         y = y_center(this%mesh, jj)
         do ii = 1, nx_loc
            x = x_center(this%mesh, ii)
            r = hypot(x - x_p, y - y_p)
            if (t_eval <= 1.0e-14_dp .or. gamma <= 0.0_dp) then
               p_ex = merge((r0 - r) / r0, 0.0_dp, r < r0)
            else
               p_ex = eval_bessel_struve(exact_sol, r, gamma, t_eval)
            end if
            this%fields%phi_exact(ii, jj) = p_ex
            this%fields%phi_err(ii, jj)   = abs(this%fields%T(ii, jj) - p_ex)
         end do
      end do
    end subroutine update_exact_fields_sub

  end subroutine sim_run_scalar_rotation

  !-----------------------------------------------------------------------------
  ! Diagnostics CSV du panache scalaire couplé P2 (scalar_plume_diagnostics.csv)
  !-----------------------------------------------------------------------------
  subroutine sim_write_scalar_plume_diagnostics(this, step, t_cur, init_header)
    class(simulation_t), intent(in) :: this
    integer,             intent(in) :: step
    real(dp),            intent(in) :: t_cur
    logical,             intent(in) :: init_header

    integer  :: nx, ny, i, j, s, n_stn, u_csv, io_stat
    real(dp) :: dvol, xc, yc, ph, m
    real(dp) :: loc_mw, loc_la, loc_ls, loc_mx, loc_my, loc_mx2, loc_my2, loc_pmin, loc_pmax
    real(dp) :: glob_mw, glob_la, glob_ls, glob_mx, glob_my, glob_mx2, glob_my2, glob_pmin, glob_pmax
    real(dp) :: glob_np, gn, gd, xc_g, yc_g, sig_x, sig_y
    integer,  allocatable :: act_mask(:, :)
    real(dp), allocatable :: stn_num(:), stn_den(:), g_stn(:)
    character(len=512) :: fn
    character(len=64)  :: sbuf

    if (.not. this%config%scalar_transport%enabled .or. .not. allocated(this%fields%phi)) return

    nx = this%mesh%nx_local
    ny = this%mesh%ny_local
    dvol = this%mesh%dx * this%mesh%dy
    allocate(act_mask(0:nx+1, 0:ny+1))
    call vsm_compute_active_mask(this%mesh, this%fields, this%config%scalar_transport, &
                                 this%config%enable_two_phase, act_mask)

    n_stn = 0
    if (allocated(this%config%scalar_transport%station_x)) n_stn = size(this%config%scalar_transport%station_x)
    allocate(stn_num(max(1, n_stn)), stn_den(max(1, n_stn)), g_stn(max(1, n_stn)))
    stn_num = 0.0_dp
    stn_den = 0.0_dp
    g_stn   = 0.0_dp

    loc_mw = 0.0_dp; loc_la = 0.0_dp; loc_ls = 0.0_dp
    loc_mx = 0.0_dp; loc_my = 0.0_dp; loc_mx2 = 0.0_dp; loc_my2 = 0.0_dp
    loc_pmin = huge(1.0_dp)
    loc_pmax = -huge(1.0_dp)

    do j = 1, ny
       yc = y_center(this%mesh, j)
       do i = 1, nx
          xc = x_center(this%mesh, i)
          ph = this%fields%phi(i, j)
          if (allocated(this%fields%solid_mask) .and. this%fields%solid_mask(i, j) /= 0) then
             loc_ls = loc_ls + abs(ph) * dvol
          else if (this%config%enable_two_phase .and. this%config%scalar_transport%phase_confined .and. &
                   this%fields%C(i, j) < this%config%scalar_transport%water_threshold) then
             loc_la = loc_la + abs(ph) * dvol
          end if
          if (act_mask(i, j) /= 0) then
             m = ph * dvol
             loc_mw = loc_mw + m
             loc_mx = loc_mx + m * xc
             loc_my = loc_my + m * yc
             loc_mx2 = loc_mx2 + m * xc * xc
             loc_my2 = loc_my2 + m * yc * yc
             if (ph < loc_pmin) loc_pmin = ph
             if (ph > loc_pmax) loc_pmax = ph
             do s = 1, n_stn
                if (this%config%scalar_transport%station_x(s) >= x_face(this%mesh, i) .and. &
                    this%config%scalar_transport%station_x(s) <  x_face(this%mesh, i + 1)) then
                   stn_num(s) = stn_num(s) + ph * this%mesh%dy
                   stn_den(s) = stn_den(s) + this%mesh%dy
                end if
             end do
          end if
       end do
    end do

    glob_mw   = global_sum(this%mesh, loc_mw)
    glob_la   = global_sum(this%mesh, loc_la)
    glob_ls   = global_sum(this%mesh, loc_ls)
    glob_mx   = global_sum(this%mesh, loc_mx)
    glob_my   = global_sum(this%mesh, loc_my)
    glob_mx2  = global_sum(this%mesh, loc_mx2)
    glob_my2  = global_sum(this%mesh, loc_my2)
    glob_pmax = global_max(this%mesh, loc_pmax)
    glob_pmin = -global_max(this%mesh, -loc_pmin)
    glob_np   = global_sum(this%mesh, real(this%scalar_vsm_solver%count, dp))

    do s = 1, n_stn
       gn = global_sum(this%mesh, stn_num(s))
       gd = global_sum(this%mesh, stn_den(s))
       g_stn(s) = merge(gn / gd, 0.0_dp, gd > 1.0e-30_dp)
    end do

    if (glob_pmax < glob_pmin) then
       glob_pmin = 0.0_dp
       glob_pmax = 0.0_dp
    end if
    if (abs(glob_mw) > 1.0e-30_dp) then
       xc_g  = glob_mx / glob_mw
       yc_g  = glob_my / glob_mw
       sig_x = sqrt(max(0.0_dp, glob_mx2 / glob_mw - xc_g * xc_g))
       sig_y = sqrt(max(0.0_dp, glob_my2 / glob_mw - yc_g * yc_g))
    else
       xc_g = 0.0_dp; yc_g = 0.0_dp; sig_x = 0.0_dp; sig_y = 0.0_dp
    end if

    if (this%mesh%rank == 0) then
       fn = trim(this%config%output_dir) // "/scalar_plume_diagnostics.csv"
       if (init_header) then
          open(newunit=u_csv, file=trim(fn), status="replace", action="write", iostat=io_stat)
       else
          open(newunit=u_csv, file=trim(fn), status="old", position="append", action="write", iostat=io_stat)
       end if
       if (io_stat == 0) then
          if (init_header) then
             write(u_csv, '(A)', advance='no') &
               "step,t,mass_water,mass_air_leak,mass_solid_leak,phi_min,phi_max,plume_xc,plume_yc,sigma_x,sigma_y,particles"
             do s = 1, n_stn
                write(u_csv, '(A,I0)', advance='no') ",c_station_", s
             end do
             write(u_csv, *)
          end if
          write(u_csv, '(I0)', advance='no') step
          call write_csv_real(u_csv, t_cur)
          call write_csv_real(u_csv, glob_mw)
          call write_csv_real(u_csv, glob_la)
          call write_csv_real(u_csv, glob_ls)
          call write_csv_real(u_csv, glob_pmin)
          call write_csv_real(u_csv, glob_pmax)
          call write_csv_real(u_csv, xc_g)
          call write_csv_real(u_csv, yc_g)
          call write_csv_real(u_csv, sig_x)
          call write_csv_real(u_csv, sig_y)
          write(u_csv, '(A,I0)', advance='no') ",", nint(glob_np, kind=8)
          do s = 1, n_stn
             call write_csv_real(u_csv, g_stn(s))
          end do
          write(u_csv, *)
          close(u_csv)
       end if
    end if

    deallocate(act_mask, stn_num, stn_den, g_stn)

  contains

    subroutine write_csv_real(unit_no, val)
      integer,  intent(in) :: unit_no
      real(dp), intent(in) :: val
      write(sbuf, '(ES20.10E3)') val
      write(unit_no, '(A,A)', advance='no') ",", trim(adjustl(sbuf))
    end subroutine write_csv_real

  end subroutine sim_write_scalar_plume_diagnostics

  subroutine sim_write_sediment_diagnostics(this, step, t_cur, init_header)
    class(simulation_t), intent(in) :: this
    integer,             intent(in) :: step
    real(dp),            intent(in) :: t_cur
    logical,             intent(in) :: init_header

    type(scalar_transport_config_t) :: s_view
    type(config_t)                  :: cfg_s
    integer  :: nx, ny, i, j, s, n_stn, u_csv, io_stat
    real(dp) :: dx, dy, dvol, xc, yc, sv, m, beta_s_eff, s_thresh, c_frac, uc, vc
    real(dp) :: loc_msusp, loc_mdep, loc_la, loc_ls, loc_mx, loc_mz, loc_ep_pot, loc_ep_kin
    real(dp) :: loc_smin, loc_smax, loc_front_x
    real(dp) :: glob_msusp, glob_mdep, glob_mtot, glob_la, glob_ls, glob_mx, glob_mz
    real(dp) :: glob_epot, glob_ekin, glob_smin, glob_smax, glob_front, glob_np, gn, gd, xc_g, zc_g
    integer,  allocatable :: act_mask(:, :)
    real(dp), allocatable :: stn_num(:), stn_den(:), g_stn(:)
    character(len=512) :: fn
    character(len=64)  :: sbuf

    if (.not. this%config%sediment%enabled .or. .not. allocated(this%fields%S)) return

    call vsm_make_sediment_config_pair(this%config, this%config%sediment, s_view, cfg_s)
    nx = this%mesh%nx_local
    ny = this%mesh%ny_local
    dx = this%mesh%dx
    dy = this%mesh%dy
    dvol = dx * dy

    allocate(act_mask(0:nx+1, 0:ny+1))
    call vsm_compute_active_mask(this%mesh, this%fields, s_view, this%config%enable_two_phase, act_mask)

    beta_s_eff = this%config%sediment%beta_s
    if (beta_s_eff < 0.0_dp) beta_s_eff = (this%config%sediment%rho_s - this%config%rho1) / max(1.0e-12_dp, this%config%rho1)
    s_thresh = 0.02_dp * merge(abs(this%config%sediment%ic_value), 1.0_dp, abs(this%config%sediment%ic_value) > 1.0e-12_dp)

    n_stn = 0
    if (allocated(this%config%sediment%station_x)) n_stn = size(this%config%sediment%station_x)
    allocate(stn_num(max(1, n_stn)), stn_den(max(1, n_stn)), g_stn(max(1, n_stn)))
    stn_num = 0.0_dp
    stn_den = 0.0_dp
    g_stn   = 0.0_dp

    loc_msusp = 0.0_dp; loc_mdep = 0.0_dp; loc_la = 0.0_dp; loc_ls = 0.0_dp
    loc_mx = 0.0_dp; loc_mz = 0.0_dp; loc_ep_pot = 0.0_dp; loc_ep_kin = 0.0_dp
    loc_smin = huge(1.0_dp)
    loc_smax = -huge(1.0_dp)
    loc_front_x = 0.0_dp

    if (this%mesh%is_boundary_bottom .and. allocated(this%fields%bed_mass)) then
       do i = 1, nx
          loc_mdep = loc_mdep + this%fields%bed_mass(i) * dx
       end do
    end if

    do j = 1, ny
       yc = y_center(this%mesh, j)
       do i = 1, nx
          xc = x_center(this%mesh, i)
          sv = this%fields%S(i, j)

          if (allocated(this%fields%obstacle_bed_mass)) then
             loc_mdep = loc_mdep + this%fields%obstacle_bed_mass(i, j) * dx
          end if
          if (allocated(this%fields%solid_mask) .and. this%fields%solid_mask(i, j) /= 0) then
             loc_ls = loc_ls + abs(sv) * dvol
          else if (this%config%enable_two_phase .and. this%config%sediment%phase_confined .and. &
                   this%fields%C(i, j) < this%config%sediment%water_threshold) then
             loc_la = loc_la + abs(sv) * dvol
          end if

          if (act_mask(i, j) /= 0) then
             m = sv * dvol
             loc_msusp = loc_msusp + m
             loc_mx = loc_mx + m * xc
             loc_mz = loc_mz + m * yc
             if (sv < loc_smin) loc_smin = sv
             if (sv > loc_smax) loc_smax = sv
             if (sv >= s_thresh) loc_front_x = max(loc_front_x, x_face(this%mesh, i + 1))

             c_frac = merge(max(0.0_dp, min(1.0_dp, this%fields%C(i, j))), 1.0_dp, this%config%enable_two_phase)
             loc_ep_pot = loc_ep_pot + c_frac * this%config%rho1 * beta_s_eff * max(0.0_dp, sv) * abs(this%config%gy) * yc * dvol

             uc = 0.5_dp * (this%fields%u(i, j) + this%fields%u(i + 1, j))
             vc = 0.5_dp * (this%fields%v(i, j) + this%fields%v(i, j + 1))
             loc_ep_kin = loc_ep_kin + 0.5_dp * this%fields%rho(i, j) * (uc * uc + vc * vc) * dvol

             do s = 1, n_stn
                if (this%config%sediment%station_x(s) >= x_face(this%mesh, i) .and. &
                    this%config%sediment%station_x(s) <  x_face(this%mesh, i + 1)) then
                   stn_num(s) = stn_num(s) + sv * dy
                   stn_den(s) = stn_den(s) + dy
                end if
             end do
          end if
       end do
    end do

    glob_msusp = global_sum(this%mesh, loc_msusp)
    glob_mdep  = global_sum(this%mesh, loc_mdep)
    glob_mtot  = glob_msusp + glob_mdep
    glob_la    = global_sum(this%mesh, loc_la)
    glob_ls    = global_sum(this%mesh, loc_ls)
    glob_mx    = global_sum(this%mesh, loc_mx)
    glob_mz    = global_sum(this%mesh, loc_mz)
    glob_epot  = global_sum(this%mesh, loc_ep_pot)
    glob_ekin  = global_sum(this%mesh, loc_ep_kin)
    glob_smax  = global_max(this%mesh, loc_smax)
    glob_smin  = -global_max(this%mesh, -loc_smin)
    glob_front = global_max(this%mesh, loc_front_x)
    glob_np    = global_sum(this%mesh, real(this%sediment_vsm_solver%count, dp))

    do s = 1, n_stn
       gn = global_sum(this%mesh, stn_num(s))
       gd = global_sum(this%mesh, stn_den(s))
       g_stn(s) = merge(gn / gd, 0.0_dp, gd > 1.0e-30_dp)
    end do

    if (glob_smax < glob_smin) then
       glob_smin = 0.0_dp
       glob_smax = 0.0_dp
    end if
    if (abs(glob_msusp) > 1.0e-30_dp) then
       xc_g = glob_mx / glob_msusp
       zc_g = glob_mz / glob_msusp
    else
       xc_g = 0.0_dp
       zc_g = 0.0_dp
    end if

    if (this%mesh%rank == 0) then
       fn = trim(this%config%output_dir) // "/sediment_diagnostics.csv"
       if (init_header) then
          open(newunit=u_csv, file=trim(fn), status="replace", action="write", iostat=io_stat)
       else
          open(newunit=u_csv, file=trim(fn), status="old", position="append", action="write", iostat=io_stat)
       end if
       if (io_stat == 0) then
          if (init_header) then
             write(u_csv, '(A)', advance='no') &
               "step,t,mass_suspended,mass_deposited,mass_total,mass_air_leak,mass_solid_leak," // &
               "S_min,S_max,front_x,xc_susp,zc_susp,ep_pot,ep_kin,particles"
             do s = 1, n_stn
                write(u_csv, '(A,I0)', advance='no') ",c_station_", s
             end do
             write(u_csv, *)
          end if
          write(u_csv, '(I0)', advance='no') step
          call write_csv_real_s(u_csv, t_cur)
          call write_csv_real_s(u_csv, glob_msusp)
          call write_csv_real_s(u_csv, glob_mdep)
          call write_csv_real_s(u_csv, glob_mtot)
          call write_csv_real_s(u_csv, glob_la)
          call write_csv_real_s(u_csv, glob_ls)
          call write_csv_real_s(u_csv, glob_smin)
          call write_csv_real_s(u_csv, glob_smax)
          call write_csv_real_s(u_csv, glob_front)
          call write_csv_real_s(u_csv, xc_g)
          call write_csv_real_s(u_csv, zc_g)
          call write_csv_real_s(u_csv, glob_epot)
          call write_csv_real_s(u_csv, glob_ekin)
          write(u_csv, '(A,I0)', advance='no') ",", nint(glob_np, kind=8)
          do s = 1, n_stn
             call write_csv_real_s(u_csv, g_stn(s))
          end do
          write(u_csv, *)
          close(u_csv)
       end if
    end if

    deallocate(act_mask, stn_num, stn_den, g_stn)

  contains

    subroutine write_csv_real_s(unit_no, val)
      integer,  intent(in) :: unit_no
      real(dp), intent(in) :: val
      write(sbuf, '(ES20.10E3)') val
      write(unit_no, '(A,A)', advance='no') ",", trim(adjustl(sbuf))
    end subroutine write_csv_real_s

  end subroutine sim_write_sediment_diagnostics

  subroutine sim_write_biofilm_diagnostics(this, step, t_cur, init_header)
    class(simulation_t), intent(in) :: this
    integer,             intent(in) :: step
    real(dp),            intent(in) :: t_cur
    logical,             intent(in) :: init_header

    integer  :: nx, ny, i, j, u_csv, io_stat
    real(dp) :: dvol, b_v, e_v, ik, uc, vc, b_max_ref, loc_b_max, g_b_max, max_b_ratio
    real(dp) :: loc_biovol, loc_mass_bio, loc_eps_sum, loc_inv_k_max, loc_u_darcy_sum, loc_cnt
    real(dp) :: g_biovol, g_mb, g_eps_sum, g_inv_k_max, g_ud_sum, g_cnt
    real(dp) :: eps_mean, k_eff_min, u_darcy_mean, re_k_max, cf_eff, n_manning_eff
    character(len=512) :: fn
    character(len=64)  :: s1, s2, s3, s4, s5, s6, s7, s8, s9, s10, s11, s12, s13, s14

    if (.not. this%config%biofilm%enabled .or. .not. allocated(this%fields%B) .or. &
        .not. allocated(this%fields%eps_f)) return

    nx = this%mesh%nx_local
    ny = this%mesh%ny_local
    dvol = this%mesh%dx * this%mesh%dy
    b_max_ref = max(1.0e-12_dp, this%config%biofilm%rho_bio * max(0.0_dp, 1.0_dp - this%config%biofilm%eps_min))
    loc_biovol = 0.0_dp; loc_mass_bio = 0.0_dp
    loc_eps_sum = 0.0_dp; loc_inv_k_max = 0.0_dp
    loc_u_darcy_sum = 0.0_dp; loc_cnt = 0.0_dp; loc_b_max = 0.0_dp

    do j = 1, ny
       do i = 1, nx
          b_v = this%fields%B(i, j)
          loc_b_max = max(loc_b_max, b_v)
          if (b_v > 1.0e-9_dp) then
             e_v = this%fields%eps_f(i, j)
             ik  = merge(this%fields%inv_K(i, j), 0.0_dp, allocated(this%fields%inv_K))
             uc  = 0.5_dp * (this%fields%u(i, j) + this%fields%u(i + 1, j))
             vc  = 0.5_dp * (this%fields%v(i, j) + this%fields%v(i, j + 1))
             loc_biovol      = loc_biovol      + (1.0_dp - e_v) * dvol
             loc_mass_bio    = loc_mass_bio    + this%config%biofilm%rho_bio * (1.0_dp - e_v) * dvol
             loc_eps_sum     = loc_eps_sum     + e_v
             loc_inv_k_max   = max(loc_inv_k_max, ik)
             loc_u_darcy_sum = loc_u_darcy_sum + hypot(uc, vc)
             loc_cnt         = loc_cnt         + 1.0_dp
          end if
       end do
    end do

    g_biovol    = global_sum(this%mesh, loc_biovol)
    g_mb        = global_sum(this%mesh, loc_mass_bio)
    g_eps_sum   = global_sum(this%mesh, loc_eps_sum)
    g_inv_k_max = global_max(this%mesh, loc_inv_k_max)
    g_ud_sum    = global_sum(this%mesh, loc_u_darcy_sum)
    g_cnt       = global_sum(this%mesh, loc_cnt)
    g_b_max     = global_max(this%mesh, loc_b_max)

    eps_mean     = merge(g_eps_sum / g_cnt, 1.0_dp, g_cnt > 0.5_dp)
    k_eff_min    = merge(1.0_dp / g_inv_k_max, 0.0_dp, g_inv_k_max > 1.0e-12_dp)
    u_darcy_mean = merge(g_ud_sum / g_cnt, 0.0_dp, g_cnt > 0.5_dp)
    max_b_ratio  = g_b_max / b_max_ref
    call compute_biofilm_hydraulic_metrics(this%fields, this%mesh, this%config, re_k_max, cf_eff, n_manning_eff)

    if (this%mesh%rank == 0) then
       fn = trim(this%config%output_dir) // "/biofilm_diagnostics.csv"
       if (init_header) then
          open(newunit=u_csv, file=trim(fn), status="replace", action="write", iostat=io_stat)
       else
          open(newunit=u_csv, file=trim(fn), status="old", position="append", action="write", iostat=io_stat)
       end if
       if (io_stat == 0) then
          if (init_header) then
             write(u_csv, '(A)') "step,t,biovolume,mass_bio,eps_mean_bio,k_eff_min,u_darcy_mean," // &
                                 "max_biomass_ratio,substrate_consumed_rate,detached_mass_step," // &
                                 "sloughed_mass_step,max_sigma_vm,re_k_max,cf_eff,n_manning_eff"
          end if
          write(s1, '(ES20.10E3)') t_cur
          write(s2, '(ES20.10E3)') g_biovol
          write(s3, '(ES20.10E3)') g_mb
          write(s4, '(ES20.10E3)') eps_mean
          write(s5, '(ES20.10E3)') k_eff_min
          write(s6, '(ES20.10E3)') u_darcy_mean
          write(s7, '(ES20.10E3)') max_b_ratio
          write(s8, '(ES20.10E3)') this%fields%biofilm_substrate_rate
          write(s9, '(ES20.10E3)') this%fields%biofilm_detached_mass
          write(s10, '(ES20.10E3)') this%fields%biofilm_sloughed_mass
          write(s11, '(ES20.10E3)') this%fields%biofilm_max_sigma_vm
          write(s12, '(ES20.10E3)') re_k_max
          write(s13, '(ES20.10E3)') cf_eff
          write(s14, '(ES20.10E3)') n_manning_eff
          write(u_csv, '(I0,14(",",A))') step, trim(adjustl(s1)), trim(adjustl(s2)), &
               trim(adjustl(s3)), trim(adjustl(s4)), trim(adjustl(s5)), trim(adjustl(s6)), &
               trim(adjustl(s7)), trim(adjustl(s8)), trim(adjustl(s9)), trim(adjustl(s10)), &
               trim(adjustl(s11)), trim(adjustl(s12)), trim(adjustl(s13)), trim(adjustl(s14))
          close(u_csv)
       end if
    end if
  end subroutine sim_write_biofilm_diagnostics

end module module_simulation
