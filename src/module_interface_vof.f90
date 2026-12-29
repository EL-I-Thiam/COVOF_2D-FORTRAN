! [Procédure/Module] module module_interface_vof
module module_interface_vof
  use module_precision, only: dp
  use module_constants
  use module_mesh, only: mesh_2d_t, x_center, y_center, x_face, y_face, is_in_obstacle, &
                         rough_sinus_bed_y, point_obstacle_distance, nikuradse_log_coeff
  use module_fields, only: flow_fields_t, ensure_tensorial_allocated
  use module_config, only: config_t, kozeny_carman_inv_k, biofilm_les_factor, monod_consumption_coeff, &
                         eval_herschel_bulkley_mu, eval_carreau_yasuda_mu, eval_von_mises_stress_2d
  use module_mpi_comm, only: exchange_halos_scalar, apply_vof_bc, sync_u, sync_v, &
                             sync_cell_scalar, apply_velocity_bc, accumulate_cell_halo, global_sum, global_max
  use module_eos, only: eos_compute_chi_T, eos_compute_density
  use module_interface_reconstruction, only: interface_segment_t, cut_box_area, compute_alpha, &
                                            reconstruct_interface, evaluate_limiter
  use module_markers, only: marker_cloud_t, init_markers_from_vof, advect_markers_rk2, &
                            migrate_markers_mpi, prune_and_reseed_markers, &
                            compute_curvature_from_markers, write_markers_vtk
  implicit none
  private

  public :: interface_vof_t
  public :: set_initial_conditions
  public :: advect_vof
  public :: update_physical_properties
  public :: compute_tensorial_viscosities
  public :: update_turbulence_viscosity
  public :: compute_curvature_and_csf
  public :: smooth_svof_helmholtz
  public :: write_vof_markers_vtk
  public :: init_biofilm_fields
  public :: update_biofilm_porous_fields
  public :: step_biofilm_growth
  public :: compute_biofilm_hydraulic_metrics

  ! Compteur de pas pour Strang splitting alterné
  integer, save :: vof_step_count = 0

  ! Nuage global de marqueurs Lagrangiens non-connectés (CVI)
  type(marker_cloud_t), save :: global_marker_cloud

  type :: interface_vof_t
     ! Déclaration de variable locale / paramètre de calcul
     type(config_t) :: cfg
  contains
     ! Affectation et calcul numérique
     procedure :: init => vof_init
     ! Affectation et calcul numérique
     procedure :: set_initial_condition => vof_set_ic
     ! Affectation et calcul numérique
     procedure :: advect => vof_advect_step
  end type interface_vof_t

contains

  ! [Procédure/Module] subroutine set_initial_conditions
  subroutine set_initial_conditions(fields, mesh, cfg)
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in) :: cfg

    ! Déclaration de variable locale / paramètre de calcul
    integer :: i, j, nx, ny, si, sj, count_out
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: x, y, dist, eps, int_y, x_c_jet, half_w_jet, stub_h_jet
    real(dp) :: x_min, x_max, y_min, y_max, d00, d10, d01, d11, d_mid, diag, xs, ys

    ! Affectation et calcul numérique
    nx = mesh%nx_local
    ! Affectation et calcul numérique
    ny = mesh%ny_local
    ! Affectation et calcul numérique
    eps = 1.5_dp * max(mesh%dx, mesh%dy)

    ! 1. Initialisation des vitesses (par défaut 0 ou imposé)
    fields%u = cfg%ic_u
    ! Affectation et calcul numérique
    fields%v = cfg%ic_v

    ! 2. Initialisation de la fraction volumique C
    do j = 0, ny + 1
       ! Affectation et calcul numérique
       y = y_center(mesh, j)
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 0, nx + 1
          ! Affectation et calcul numérique
          x = x_center(mesh, i)

          select case (cfg%ic_type)
          case (IC_UNIFORM)
             ! Transport / actualisation de la fraction volumique VOF
             fields%C(i, j) = 1.0_dp

          case (IC_DROPLET)
             if (cfg%use_markers .or. (cfg%ic_axis_a > 0.0_dp .and. cfg%ic_axis_b > 0.0_dp)) then
                x_min = x_face(mesh, i)
                x_max = x_face(mesh, i + 1)
                y_min = y_face(mesh, j)
                y_max = y_face(mesh, j + 1)
                count_out = 0
                do sj = 0, 15
                   ys = y_min + (real(sj, dp) + 0.5_dp) * (mesh%dy / 16.0_dp)
                   do si = 0, 15
                      xs = x_min + (real(si, dp) + 0.5_dp) * (mesh%dx / 16.0_dp)
                      if (cfg%ic_axis_a > 0.0_dp .and. cfg%ic_axis_b > 0.0_dp) then
                         if (((xs - cfg%ic_center_x)/cfg%ic_axis_a)**2 + ((ys - cfg%ic_center_y)/cfg%ic_axis_b)**2 <= 1.0_dp) then
                            count_out = count_out + 1
                         end if
                      else
                         if (hypot(xs - cfg%ic_center_x, ys - cfg%ic_center_y) <= cfg%ic_radius) then
                            count_out = count_out + 1
                         end if
                      end if
                   end do
                end do
                fields%C(i, j) = real(count_out, dp) / 256.0_dp
             else
                ! Affectation et calcul numérique
                dist = sqrt((x - cfg%ic_center_x)**2 + (y - cfg%ic_center_y)**2) - cfg%ic_radius
                ! Évaluation de la condition logique
                if (dist < -eps) then
                   ! Transport / actualisation de la fraction volumique VOF
                   fields%C(i, j) = 1.0_dp
                ! Branche conditionnelle alternative
                else if (dist > eps) then
                   ! Transport / actualisation de la fraction volumique VOF
                   fields%C(i, j) = 0.0_dp
                ! Branche par défaut si condition non satisfaite
                else
                   ! Transport / actualisation de la fraction volumique VOF
                   fields%C(i, j) = 0.5_dp - dist / (2.0_dp * eps) - (1.0_dp / (2.0_dp * PI)) * sin(PI * dist / eps)
                end if
             end if

          case (IC_CYLINDER, IC_BUBBLE)
             if (cfg%use_markers .or. cfg%ic_type == IC_CYLINDER .or. trim(cfg%reconstruction_method) == "PLIC" .or. &
                 (cfg%ic_axis_a > 0.0_dp .and. cfg%ic_axis_b > 0.0_dp)) then
                x_min = x_face(mesh, i)
                x_max = x_face(mesh, i + 1)
                y_min = y_face(mesh, j)
                y_max = y_face(mesh, j + 1)

                count_out = 0
                do sj = 0, 15
                   ys = y_min + (real(sj, dp) + 0.5_dp) * (mesh%dy / 16.0_dp)
                   do si = 0, 15
                      xs = x_min + (real(si, dp) + 0.5_dp) * (mesh%dx / 16.0_dp)
                      if (cfg%ic_axis_a > 0.0_dp .and. cfg%ic_axis_b > 0.0_dp) then
                         if (((xs - cfg%ic_center_x)/cfg%ic_axis_a)**2 + ((ys - cfg%ic_center_y)/cfg%ic_axis_b)**2 > 1.0_dp) then
                            count_out = count_out + 1
                         end if
                      else
                         if (hypot(xs - cfg%ic_center_x, ys - cfg%ic_center_y) > cfg%ic_radius) then
                            count_out = count_out + 1
                         end if
                      end if
                   end do
                end do
                fields%C(i, j) = real(count_out, dp) / 256.0_dp
             else
                ! Évaluation de la condition logique diffuse standard
                dist = sqrt((x - cfg%ic_center_x)**2 + (y - cfg%ic_center_y)**2) - cfg%ic_radius
                if (dist < -eps) then
                   fields%C(i, j) = 0.0_dp
                else if (dist > eps) then
                   fields%C(i, j) = 1.0_dp
                else
                   fields%C(i, j) = 0.5_dp + dist / (2.0_dp * eps) + (1.0_dp / (2.0_dp * PI)) * sin(PI * dist / eps)
                end if
             end if

          case (IC_DAM_BREAK)
             if (cfg%use_markers) then
                x_min = x_face(mesh, i)
                y_min = y_face(mesh, j)
                count_out = 0
                do sj = 0, 15
                   ys = y_min + (real(sj, dp) + 0.5_dp) * (mesh%dy / 16.0_dp)
                   do si = 0, 15
                      xs = x_min + (real(si, dp) + 0.5_dp) * (mesh%dx / 16.0_dp)
                      if (xs >= cfg%ic_box_x0 .and. xs <= cfg%ic_box_x1 .and. &
                          ys >= cfg%ic_box_y0 .and. ys <= cfg%ic_box_y1) then
                         count_out = count_out + 1
                      end if
                   end do
                end do
                fields%C(i, j) = real(count_out, dp) / 256.0_dp
             else
                ! Affectation et calcul numérique
                if (x >= cfg%ic_box_x0 .and. x <= cfg%ic_box_x1 .and. &
                    ! Affectation et calcul numérique
                    y >= cfg%ic_box_y0 .and. y <= cfg%ic_box_y1) then
                   ! Transport / actualisation de la fraction volumique VOF
                   fields%C(i, j) = 1.0_dp
                ! Branche par défaut si condition non satisfaite
                else
                   ! Transport / actualisation de la fraction volumique VOF
                   fields%C(i, j) = 0.0_dp
                end if
             end if

          case (IC_LIQUID_SHEET)
             ! Nappe liquide cisaillée (Cas 3.2 de l'article Fluids 2021)
             if (cfg%ic_center_y > 0.0_dp) then
                ! Calcul de distance à l'axe de la nappe
                dist = abs(y - cfg%ic_center_y) - 0.5_dp * cfg%ic_thickness
             else
                ! Calcul de distance au plan médian
                dist = abs(y - 0.5_dp * mesh%ly) - 0.5_dp * cfg%ic_thickness
             end if
             ! Évaluation de l'indicatrice C
             if (dist < -eps) then
                fields%C(i, j) = 0.0_dp ! Intérieur nappe liquide (fluide 2)
             else if (dist > eps) then
                fields%C(i, j) = 1.0_dp ! Gaz ambiant (fluide 1)
             else
                fields%C(i, j) = 0.5_dp + dist / (2.0_dp * eps) + &
                     (1.0_dp / (2.0_dp * PI)) * sin(PI * dist / eps)
             end if

          case (IC_VISCOUS_JET)
             ! Jet liquide visqueux injecté (Cas 3.3 de l'article Fluids 2021)
             if (cfg%ic_center_x > 0.0_dp) then
                x_c_jet = cfg%ic_center_x
             else
                x_c_jet = 0.5_dp * mesh%lx
             end if
             if (cfg%ic_jet_width > 0.0_dp) then
                half_w_jet = 0.5_dp * cfg%ic_jet_width
             else
                half_w_jet = 0.04_dp
             end if
             stub_h_jet = 2.0_dp * mesh%dy
             if (cfg%use_markers) then
                x_min = x_face(mesh, i)
                y_min = y_face(mesh, j)
                count_out = 0
                do sj = 0, 15
                   ys = y_min + (real(sj, dp) + 0.5_dp) * (mesh%dy / 16.0_dp)
                   do si = 0, 15
                      xs = x_min + (real(si, dp) + 0.5_dp) * (mesh%dx / 16.0_dp)
                      if (.not. (ys >= mesh%ly - stub_h_jet .and. abs(xs - x_c_jet) <= half_w_jet)) then
                         count_out = count_out + 1
                      end if
                   end do
                end do
                fields%C(i, j) = real(count_out, dp) / 256.0_dp
             else
                if (y >= mesh%ly - stub_h_jet .and. abs(x - x_c_jet) <= half_w_jet) then
                   fields%C(i, j) = 0.0_dp ! Amorce liquide (fluide 2)
                else
                   fields%C(i, j) = 1.0_dp ! Cavité de gaz (fluide 1)
                end if
             end if

          case (IC_VORTEX_SHEAR)
             if (cfg%use_markers) then
                x_min = x_face(mesh, i)
                x_max = x_face(mesh, i + 1)
                y_min = y_face(mesh, j)
                y_max = y_face(mesh, j + 1)
                d_mid = hypot(x - cfg%ic_center_x, y - cfg%ic_center_y)
                diag = 0.5_dp * hypot(mesh%dx, mesh%dy)
                if (d_mid + diag <= cfg%ic_radius) then
                   fields%C(i, j) = 1.0_dp
                else if (d_mid - diag >= cfg%ic_radius) then
                   fields%C(i, j) = 0.0_dp
                else
                   count_out = 0
                   do sj = 0, 15
                      ys = y_min + (real(sj, dp) + 0.5_dp) * (mesh%dy / 16.0_dp)
                      do si = 0, 15
                         xs = x_min + (real(si, dp) + 0.5_dp) * (mesh%dx / 16.0_dp)
                         if (hypot(xs - cfg%ic_center_x, ys - cfg%ic_center_y) <= cfg%ic_radius) then
                            count_out = count_out + 1
                         end if
                      end do
                   end do
                   fields%C(i, j) = real(count_out, dp) / 256.0_dp
                end if
             else
                ! Affectation et calcul numérique
                dist = sqrt((x - cfg%ic_center_x)**2 + (y - cfg%ic_center_y)**2) - cfg%ic_radius
                ! Évaluation de la condition logique
                if (dist < -eps) then
                   ! Transport / actualisation de la fraction volumique VOF
                   fields%C(i, j) = 1.0_dp
                ! Branche conditionnelle alternative
                else if (dist > eps) then
                   ! Transport / actualisation de la fraction volumique VOF
                   fields%C(i, j) = 0.0_dp
                ! Branche par défaut si condition non satisfaite
                else
                   ! Transport / actualisation de la fraction volumique VOF
                   fields%C(i, j) = 0.5_dp - dist / (2.0_dp * eps) - (1.0_dp / (2.0_dp * PI)) * sin(PI * dist / eps)
                end if
             end if

          case (IC_RAYLEIGH_TAYLOR)
             if (cfg%use_markers) then
                x_min = x_face(mesh, i)
                y_min = y_face(mesh, j)
                count_out = 0
                do sj = 0, 15
                   ys = y_min + (real(sj, dp) + 0.5_dp) * (mesh%dy / 16.0_dp)
                   do si = 0, 15
                      xs = x_min + (real(si, dp) + 0.5_dp) * (mesh%dx / 16.0_dp)
                      int_y = cfg%ic_center_y + cfg%ic_pert_amp * cos(2.0_dp * PI * cfg%ic_pert_k * xs / mesh%lx)
                      if (ys >= int_y) then
                         count_out = count_out + 1
                      end if
                   end do
                end do
                fields%C(i, j) = real(count_out, dp) / 256.0_dp
             else
                ! Affectation et calcul numérique
                int_y = cfg%ic_center_y + cfg%ic_pert_amp * cos(2.0_dp * PI * cfg%ic_pert_k * x / mesh%lx)
                ! Évaluation de la condition logique
                if (y >= int_y) then
                   ! Transport / actualisation de la fraction volumique VOF
                   fields%C(i, j) = 1.0_dp ! Fluide lourd au-dessus
                ! Branche par défaut si condition non satisfaite
                else
                   ! Transport / actualisation de la fraction volumique VOF
                   fields%C(i, j) = 0.0_dp ! Fluide léger en dessous
                end if
             end if

          case (IC_LAPLACIAN_TEST)
             ! Transport / actualisation de la fraction volumique VOF
             fields%C(i, j) = 1.0_dp

          case default
             ! Transport / actualisation de la fraction volumique VOF
             fields%C(i, j) = 1.0_dp
          end select
       end do
    end do

    ! 3. Détection des obstacles solides pour la pénalisation de Brinkman (multi-obstacles P2 + fallback)
    fields%solid_mask = 0
    if (allocated(cfg%obstacles) .and. size(cfg%obstacles) > 0) then
       do j = 0, ny + 1
          y = y_center(mesh, j)
          do i = 0, nx + 1
             x = x_center(mesh, i)
             block
               integer :: ko
               do ko = 1, size(cfg%obstacles)
                  if (is_in_obstacle(x, y, cfg%obstacles(ko)%obs_type, cfg%obstacles(ko)%x0, &
                                     cfg%obstacles(ko)%y0, cfg%obstacles(ko)%x1, cfg%obstacles(ko)%y1, &
                                     cfg%obstacles(ko)%xc, cfg%obstacles(ko)%yc, cfg%obstacles(ko)%radius, &
                                     cfg%obstacles(ko)%amplitude, cfg%obstacles(ko)%wavelength, &
                                     cfg%obstacles(ko)%phase)) then
                     fields%solid_mask(i, j) = 1
                     exit
                  end if
               end do
             end block
          end do
       end do
    else if (cfg%obs_enabled) then
       do j = 0, ny + 1
          y = y_center(mesh, j)
          do i = 0, nx + 1
             x = x_center(mesh, i)
             if (is_in_obstacle(x, y, cfg%obs_type, cfg%obs_x0, cfg%obs_y0, cfg%obs_x1, cfg%obs_y1, &
                                cfg%obs_xc, cfg%obs_yc, cfg%obs_radius)) then
                fields%solid_mask(i, j) = 1
             end if
          end do
       end do
    end if

    ! Appel de sous-programme modulaire
    call exchange_halos_scalar(fields%C, mesh)
    ! Appel de sous-programme modulaire
    call apply_vof_bc(fields, mesh, cfg)
    if (cfg%compressible .and. cfg%ic_type /= IC_SOD_SHOCK_TUBE) then
       if (cfg%ic_p0 > 0.0_dp) then
          fields%p = cfg%ic_p0
          fields%p_old = cfg%ic_p0
       else
          fields%p = 1.01325e5_dp
          fields%p_old = 1.01325e5_dp
       end if
    end if
    ! Appel de sous-programme modulaire
    if (cfg%enable_svof_smoothing) then
       call smooth_svof_helmholtz(fields, mesh, cfg)
    end if
    if (cfg%enable_diffusion_smoothing) then
       call vof_smooth_diffusion(fields, mesh, cfg)
    end if
    call update_physical_properties(fields, mesh, cfg)
    if (cfg%use_markers) then
       call init_markers_from_vof(global_marker_cloud, mesh, cfg, fields)
    end if
    ! Appel de sous-programme modulaire
    call compute_curvature_and_csf(fields, mesh, cfg)
  end subroutine set_initial_conditions

  !=============================================================================
  ! Routine : smooth_svof_helmholtz
  ! Rôle    : Lissage SVOF de la fonction indicatrice par filtre de Helmholtz
  !           (I - D Delta) C_s = C avec dC_s/dn = 0 sur les frontières (Fluids 2021, Éq. 4-5)
  !=============================================================================
  subroutine smooth_svof_helmholtz(fields, mesh, cfg)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t), intent(in)        :: mesh
    type(config_t), intent(in)         :: cfg

    integer  :: i, j, iter, nx, ny
    real(dp) :: dx, dy, k_width, D, wx, wy, a_E, a_W, a_N, a_S, a_P, sum_nb

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy

    if (.not. allocated(fields%C_s)) then
       allocate(fields%C_s(0:nx+1, 0:ny+1))
    end if

    k_width = cfg%svof_filter_width
    if (k_width <= 0.0_dp) k_width = 1.0_dp
    D = k_width * dx * dy
    wx = D / (dx * dx)
    wy = D / (dy * dy)

    fields%C_s = fields%C

    do iter = 1, 25
       ! Conditions aux limites de Neumann homogènes dC_s/dn = 0
       do j = 1, ny
          if (mesh%is_boundary_left)  fields%C_s(0, j)    = fields%C_s(1, j)
          if (mesh%is_boundary_right) fields%C_s(nx+1, j) = fields%C_s(nx, j)
       end do
       do i = 1, nx
          if (mesh%is_boundary_bottom) fields%C_s(i, 0)    = fields%C_s(i, 1)
          if (mesh%is_boundary_top)    fields%C_s(i, ny+1) = fields%C_s(i, ny)
       end do
       call exchange_halos_scalar(fields%C_s, mesh)

       ! Balayage avant
       do j = 1, ny
          do i = 1, nx
             a_E = merge(0.0_dp, wx, i == nx .and. mesh%is_boundary_right)
             a_W = merge(0.0_dp, wx, i == 1  .and. mesh%is_boundary_left)
             a_N = merge(0.0_dp, wy, j == ny .and. mesh%is_boundary_top)
             a_S = merge(0.0_dp, wy, j == 1  .and. mesh%is_boundary_bottom)
             a_P = 1.0_dp + a_E + a_W + a_N + a_S

             sum_nb = a_E * fields%C_s(i+1, j) + a_W * fields%C_s(i-1, j) + &
                      a_N * fields%C_s(i, j+1) + a_S * fields%C_s(i, j-1)
             fields%C_s(i, j) = (fields%C(i, j) + sum_nb) / a_P
          end do
       end do

       ! Balayage arrière symétrique
       do j = ny, 1, -1
          do i = nx, 1, -1
             a_E = merge(0.0_dp, wx, i == nx .and. mesh%is_boundary_right)
             a_W = merge(0.0_dp, wx, i == 1  .and. mesh%is_boundary_left)
             a_N = merge(0.0_dp, wy, j == ny .and. mesh%is_boundary_top)
             a_S = merge(0.0_dp, wy, j == 1  .and. mesh%is_boundary_bottom)
             a_P = 1.0_dp + a_E + a_W + a_N + a_S

             sum_nb = a_E * fields%C_s(i+1, j) + a_W * fields%C_s(i-1, j) + &
                      a_N * fields%C_s(i, j+1) + a_S * fields%C_s(i, j-1)
             fields%C_s(i, j) = (fields%C(i, j) + sum_nb) / a_P
          end do
       end do
    end do

    ! Bornage physique strict dans [0, 1]
    do j = 1, ny
       do i = 1, nx
          fields%C_s(i, j) = max(0.0_dp, min(1.0_dp, fields%C_s(i, j)))
       end do
    end do

    ! Synchronisation finale
    do j = 1, ny
       if (mesh%is_boundary_left)  fields%C_s(0, j)    = fields%C_s(1, j)
       if (mesh%is_boundary_right) fields%C_s(nx+1, j) = fields%C_s(nx, j)
    end do
    do i = 1, nx
       if (mesh%is_boundary_bottom) fields%C_s(i, 0)    = fields%C_s(i, 1)
       if (mesh%is_boundary_top)    fields%C_s(i, ny+1) = fields%C_s(i, ny)
    end do
    fields%C_s(0, 0)       = fields%C_s(1, 1)
    fields%C_s(nx+1, 0)    = fields%C_s(nx, 1)
    fields%C_s(0, ny+1)    = fields%C_s(1, ny)
    fields%C_s(nx+1, ny+1) = fields%C_s(nx, ny)
    call exchange_halos_scalar(fields%C_s, mesh)
  end subroutine smooth_svof_helmholtz

  ! [Procédure/Module] subroutine update_physical_properties
  subroutine update_physical_properties(fields, mesh, cfg, skip_rho_update)
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in) :: cfg
    logical, optional, intent(in) :: skip_rho_update

    ! Déclaration de variable locale / paramètre de calcul
    integer :: i, j, nx, ny
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: c, y, z, mu_val, m_sw, m_se, m_nw, m_ne, chi1, chi2, rho1, rho2, c_node, denom
    real(dp) :: beta_s_eff, s_loc, rho1_eff, mu1_eff, kd_exp, kd_fac, dx, dy, b_max_ref
    logical :: skip_rho, use_sed_rho, use_sed_visc, has_phys_rheo, has_bio_rheo

    skip_rho = .false.
    if (present(skip_rho_update)) skip_rho = skip_rho_update
    use_sed_rho = cfg%sediment%enabled .and. (.not. cfg%compressible) .and. &
                  (trim(cfg%sediment%buoyancy_mode) == "FULL_DENSITY") .and. allocated(fields%S)
    use_sed_visc = cfg%sediment%enabled .and. &
                   (trim(cfg%sediment%viscosity_model) == "KRIEGER_DOUGHERTY") .and. allocated(fields%S)
    has_phys_rheo = (cfg%viscosity_model == VISC_HERSCHEL_BULKLEY .or. cfg%viscosity_model == VISC_CARREAU_YASUDA)
    has_bio_rheo  = (cfg%biofilm%enabled .and. trim(cfg%biofilm%rheology_model) /= "NONE" .and. allocated(fields%B))
    beta_s_eff = cfg%sediment%beta_s
    if (beta_s_eff < 0.0_dp) beta_s_eff = (cfg%sediment%rho_s - cfg%rho1) / max(1.0e-12_dp, cfg%rho1)
    kd_exp = -2.5_dp * max(0.1_dp, cfg%sediment%S_max)

    ! Affectation et calcul numérique
    nx = mesh%nx_local
    ! Affectation et calcul numérique
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy
    b_max_ref = max(1.0e-12_dp, cfg%biofilm%rho_bio * max(0.0_dp, 1.0_dp - cfg%biofilm%eps_min))
    if (has_phys_rheo .or. has_bio_rheo) then
       call sync_u(mesh, fields%u)
       call sync_v(mesh, fields%v)
       call apply_velocity_bc(fields, mesh, cfg, .false.)
       if (has_bio_rheo) call sync_cell_scalar(mesh, fields%B)
    end if

    ! Évaluation de la condition logique
    if (.not. cfg%enable_two_phase) then
       if (.not. cfg%compressible) then
          if (use_sed_rho) then
             do j = 0, ny + 1
                do i = 0, nx + 1
                   s_loc = max(0.0_dp, fields%S(i, j))
                   fields%rho(i, j) = cfg%rho1 * (1.0_dp + beta_s_eff * s_loc)
                end do
             end do
             call exchange_halos_scalar(fields%rho, mesh)
             if (mesh%is_boundary_left)   fields%rho(0, :)    = fields%rho(1, :)
             if (mesh%is_boundary_right)  fields%rho(nx+1, :) = fields%rho(nx, :)
             if (mesh%is_boundary_bottom) fields%rho(:, 0)    = fields%rho(:, 1)
             if (mesh%is_boundary_top)    fields%rho(:, ny+1) = fields%rho(:, ny)
             do j = 1, ny
                do i = 1, nx + 1
                   fields%rho_u(i, j) = 0.5_dp * (fields%rho(i - 1, j) + fields%rho(i, j))
                end do
             end do
             do j = 1, ny + 1
                do i = 1, nx
                   fields%rho_v(i, j) = 0.5_dp * (fields%rho(i, j - 1) + fields%rho(i, j))
                end do
             end do
          else
             ! Calcul de la masse volumique locale ou interpolée aux faces
             fields%rho = cfg%rho1
             ! Calcul de la masse volumique locale ou interpolée aux faces
             fields%rho_u = cfg%rho1
             ! Calcul de la masse volumique locale ou interpolée aux faces
             fields%rho_v = cfg%rho1
          end if
       else
          do j = 0, ny + 1
             do i = 0, nx + 1
                if (.not. skip_rho) then
                   fields%rho(i, j) = eos_compute_density(cfg%eos1_type, cfg%rho1, cfg%chi_T1, fields%p(i, j), fields%T(i, j), &
                                                          r_gas=cfg%r_gas1, p_inf=cfg%p_inf1, b_nasg=cfg%b_nasg1, &
                                                          gamma=cfg%gamma1, cv=cfg%cv1)
                end if
                fields%chi_T(i, j) = eos_compute_chi_T(cfg%eos1_type, cfg%chi_T1, fields%p(i, j), fields%rho(i, j), &
                                                       cfg%p_inf1, cfg%b_nasg1)
             end do
          end do
          call exchange_halos_scalar(fields%rho, mesh)
          call exchange_halos_scalar(fields%chi_T, mesh)
          if (mesh%is_boundary_left) then
             fields%rho(0, :) = fields%rho(1, :)
             fields%chi_T(0, :) = fields%chi_T(1, :)
          end if
          if (mesh%is_boundary_right) then
             fields%rho(nx+1, :) = fields%rho(nx, :)
             fields%chi_T(nx+1, :) = fields%chi_T(nx, :)
          end if
          if (mesh%is_boundary_bottom) then
             fields%rho(:, 0) = fields%rho(:, 1)
             fields%chi_T(:, 0) = fields%chi_T(:, 1)
          end if
          if (mesh%is_boundary_top) then
             fields%rho(:, ny+1) = fields%rho(:, ny)
             fields%chi_T(:, ny+1) = fields%chi_T(:, ny)
          end if
          do j = 1, ny
             do i = 1, nx + 1
                fields%rho_u(i, j) = 0.5_dp * (fields%rho(i - 1, j) + fields%rho(i, j))
             end do
          end do
          do j = 1, ny + 1
             do i = 1, nx
                fields%rho_v(i, j) = 0.5_dp * (fields%rho(i, j - 1) + fields%rho(i, j))
             end do
          end do
       end if
       ! Viscosité de base (Exponentielle / Constante)
       if (cfg%viscosity_model == VISC_EXPONENTIAL) then
          ! Loi de viscosité exponentielle : mu(z) = mu0 * exp(a * (z/e)^2) avec z = y - e
          do j = 0, ny + 1
             y = y_center(mesh, j)
             z = y - cfg%visc_e
             mu_val = cfg%visc_mu0 * exp(cfg%visc_a * (z / cfg%visc_e)**2)
             fields%mu(:, j) = mu_val
          end do
          do j = 0, ny + 1
             y = y_face(mesh, j)
             z = y - cfg%visc_e
             mu_val = cfg%visc_mu0 * exp(cfg%visc_a * (z / cfg%visc_e)**2)
             fields%mu_node(:, j) = mu_val
          end do
       else if (has_phys_rheo .or. has_bio_rheo) then
          do j = 1, ny
             do i = 1, nx
                fields%mu(i, j) = eval_fluid_rheo_f90(i, j, cfg%mu1)
             end do
          end do
          call exchange_halos_scalar(fields%mu, mesh)
          if (mesh%is_boundary_left)   fields%mu(0, :)    = fields%mu(1, :)
          if (mesh%is_boundary_right)  fields%mu(nx+1, :) = fields%mu(nx, :)
          if (mesh%is_boundary_bottom) fields%mu(:, 0)    = fields%mu(:, 1)
          if (mesh%is_boundary_top)    fields%mu(:, ny+1) = fields%mu(:, ny)
          do j = 1, ny + 1
             do i = 1, nx + 1
                m_sw = fields%mu(i-1, j-1); m_se = fields%mu(i, j-1)
                m_nw = fields%mu(i-1, j);   m_ne = fields%mu(i, j)
                fields%mu_node(i, j) = 4.0_dp / (1.0_dp / m_sw + 1.0_dp / m_se + 1.0_dp / m_nw + 1.0_dp / m_ne)
             end do
          end do
       else
          fields%mu = cfg%mu1
          fields%mu_node = cfg%mu1
       end if

       ! Facteur multiplicatif rhéologique sédimentaire de Krieger-Dougherty (cumulable)
       if (use_sed_visc) then
          do j = 0, ny + 1
             do i = 0, nx + 1
                s_loc = max(0.0_dp, min(0.95_dp * cfg%sediment%S_max, fields%S(i, j)))
                kd_fac = max(0.05_dp, 1.0_dp - s_loc / max(1.0e-12_dp, cfg%sediment%S_max))**kd_exp
                fields%mu(i, j) = fields%mu(i, j) * kd_fac
             end do
          end do
          call exchange_halos_scalar(fields%mu, mesh)
          if (mesh%is_boundary_left)   fields%mu(0, :)    = fields%mu(1, :)
          if (mesh%is_boundary_right)  fields%mu(nx+1, :) = fields%mu(nx, :)
          if (mesh%is_boundary_bottom) fields%mu(:, 0)    = fields%mu(:, 1)
          if (mesh%is_boundary_top)    fields%mu(:, ny+1) = fields%mu(:, ny)
          do j = 1, ny + 1
             do i = 1, nx + 1
                m_sw = fields%mu(i-1, j-1); m_se = fields%mu(i, j-1)
                m_nw = fields%mu(i-1, j);   m_ne = fields%mu(i, j)
                fields%mu_node(i, j) = 4.0_dp / (1.0_dp / m_sw + 1.0_dp / m_se + 1.0_dp / m_nw + 1.0_dp / m_ne)
             end do
          end do
       end if
       if (cfg%turbulence%enabled .and. allocated(fields%mu_t)) then
          do j = 0, ny + 1
             do i = 0, nx + 1
                fields%mu(i, j) = fields%mu(i, j) + fields%mu_t(i, j)
             end do
          end do
          call exchange_halos_scalar(fields%mu, mesh)
          if (mesh%is_boundary_left)   fields%mu(0, :)    = fields%mu(1, :)
          if (mesh%is_boundary_right)  fields%mu(nx+1, :) = fields%mu(nx, :)
          if (mesh%is_boundary_bottom) fields%mu(:, 0)    = fields%mu(:, 1)
          if (mesh%is_boundary_top)    fields%mu(:, ny+1) = fields%mu(:, ny)
          do j = 1, ny + 1
             do i = 1, nx + 1
                m_sw = fields%mu(i-1, j-1); m_se = fields%mu(i, j-1)
                m_nw = fields%mu(i-1, j);   m_ne = fields%mu(i, j)
                if (m_sw <= 1.0e-30_dp .or. m_se <= 1.0e-30_dp .or. m_nw <= 1.0e-30_dp .or. m_ne <= 1.0e-30_dp) then
                   fields%mu_node(i, j) = 0.25_dp * (m_sw + m_se + m_nw + m_ne)
                else
                   fields%mu_node(i, j) = 4.0_dp / (1.0_dp / m_sw + 1.0_dp / m_se + 1.0_dp / m_nw + 1.0_dp / m_ne)
                end if
             end do
          end do
       end if
       call compute_tensorial_viscosities(fields, mesh, cfg)
       ! Retour à la procédure appelante
       return
    end if

    ! Coins physiques de C (sans écraser les coins diagonaux MPI)
    if (mesh%is_boundary_left  .and. mesh%is_boundary_bottom) fields%C(0, 0)       = fields%C(1, 1)
    if (mesh%is_boundary_right .and. mesh%is_boundary_bottom) fields%C(nx+1, 0)    = fields%C(nx, 1)
    if (mesh%is_boundary_left  .and. mesh%is_boundary_top)    fields%C(0, ny+1)    = fields%C(1, ny)
    if (mesh%is_boundary_right .and. mesh%is_boundary_top)    fields%C(nx+1, ny+1) = fields%C(nx, ny)

    ! 1. Masse volumique arithmétique et viscosité au centre
    do j = 0, ny + 1
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 0, nx + 1
          ! Affectation et calcul numérique
          if (cfg%enable_svof_smoothing .and. allocated(fields%C_s)) then
             c = max(0.0_dp, min(1.0_dp, fields%C_s(i, j)))
          else
             c = max(0.0_dp, min(1.0_dp, fields%C(i, j)))
          end if
          if (.not. cfg%compressible) then
             rho1_eff = cfg%rho1
             if (use_sed_rho) then
                s_loc = max(0.0_dp, fields%S(i, j))
                rho1_eff = cfg%rho1 * (1.0_dp + beta_s_eff * s_loc)
             end if
             fields%rho(i, j) = c * rho1_eff + (1.0_dp - c) * cfg%rho2
          else
             rho1 = eos_compute_density(cfg%eos1_type, cfg%rho1, cfg%chi_T1, fields%p(i, j), fields%T(i, j), &
                                        r_gas=cfg%r_gas1, p_inf=cfg%p_inf1, b_nasg=cfg%b_nasg1, gamma=cfg%gamma1, cv=cfg%cv1)
             rho2 = eos_compute_density(cfg%eos2_type, cfg%rho2, cfg%chi_T2, fields%p(i, j), fields%T(i, j), &
                                        r_gas=cfg%r_gas2, p_inf=cfg%p_inf2, b_nasg=cfg%b_nasg2, gamma=cfg%gamma2, cv=cfg%cv2)
             if (.not. skip_rho) then
                fields%rho(i, j) = c * rho1 + (1.0_dp - c) * rho2
             end if
             chi1 = eos_compute_chi_T(cfg%eos1_type, cfg%chi_T1, fields%p(i, j), rho1, cfg%p_inf1, cfg%b_nasg1)
             chi2 = eos_compute_chi_T(cfg%eos2_type, cfg%chi_T2, fields%p(i, j), rho2, cfg%p_inf2, cfg%b_nasg2)
             fields%chi_T(i, j) = c * chi1 + (1.0_dp - c) * chi2
          end if
          if (has_phys_rheo .or. has_bio_rheo) then
             mu1_eff = eval_fluid_rheo_f90(i, j, cfg%mu1)
          else
             mu1_eff = cfg%mu1
          end if
          if (use_sed_visc) then
             s_loc = max(0.0_dp, min(0.95_dp * cfg%sediment%S_max, fields%S(i, j)))
             kd_fac = max(0.05_dp, 1.0_dp - s_loc / max(1.0e-12_dp, cfg%sediment%S_max))**kd_exp
             mu1_eff = mu1_eff * kd_fac
          end if
          fields%mu(i, j)  = c * mu1_eff  + (1.0_dp - c) * cfg%mu2
          if (cfg%turbulence%enabled .and. allocated(fields%mu_t)) then
             fields%mu(i, j) = fields%mu(i, j) + fields%mu_t(i, j)
          end if
       end do
    end do

    call exchange_halos_scalar(fields%rho, mesh)
    call exchange_halos_scalar(fields%mu, mesh)
    if (cfg%compressible) call exchange_halos_scalar(fields%chi_T, mesh)

    if (mesh%is_boundary_left) then
       fields%mu(0, 0:ny+1)  = fields%mu(1, 0:ny+1)
       fields%rho(0, 0:ny+1) = fields%rho(1, 0:ny+1)
    end if
    if (mesh%is_boundary_right) then
       fields%mu(nx+1, 0:ny+1)  = fields%mu(nx, 0:ny+1)
       fields%rho(nx+1, 0:ny+1) = fields%rho(nx, 0:ny+1)
    end if
    if (mesh%is_boundary_bottom) then
       fields%mu(0:nx+1, 0)  = fields%mu(0:nx+1, 1)
       fields%rho(0:nx+1, 0) = fields%rho(0:nx+1, 1)
    end if
    if (mesh%is_boundary_top) then
       fields%mu(0:nx+1, ny+1)  = fields%mu(0:nx+1, ny)
       fields%rho(0:nx+1, ny+1) = fields%rho(0:nx+1, ny)
    end if

    ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
    fields%mu(0, 0)        = fields%mu(1, 1)
    fields%mu(nx+1, 0)     = fields%mu(nx, 1)
    fields%mu(0, ny+1)     = fields%mu(1, ny)
    fields%mu(nx+1, ny+1)  = fields%mu(nx, ny)
    fields%rho(0, 0)       = fields%rho(1, 1)
    fields%rho(nx+1, 0)    = fields%rho(nx, 1)
    fields%rho(0, ny+1)    = fields%rho(1, ny)
    fields%rho(nx+1, ny+1) = fields%rho(nx, ny)

    ! 2. Masse volumique sur les faces u
    do j = 1, ny
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, nx + 1
          ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
          fields%rho_u(i, j) = 0.5_dp * (fields%rho(i - 1, j) + fields%rho(i, j))
       end do
    end do

    ! 3. Masse volumique sur les faces v
    do j = 1, ny + 1
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, nx
          ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
          fields%rho_v(i, j) = 0.5_dp * (fields%rho(i, j - 1) + fields%rho(i, j))
       end do
    end do

    ! 4. Viscosité harmonique aux nœuds (coins de mailles)
    do j = 1, ny + 1
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, nx + 1
          if (cfg%enable_svof_smoothing .and. allocated(fields%C_s) .and. &
              (.not. has_phys_rheo) .and. (.not. has_bio_rheo) .and. (.not. use_sed_visc)) then
             c_node = 0.25_dp * (fields%C_s(i-1, j-1) + fields%C_s(i, j-1) + fields%C_s(i-1, j) + fields%C_s(i, j))
             c_node = max(0.0_dp, min(1.0_dp, c_node))
             denom = cfg%mu2 * c_node + cfg%mu1 * (1.0_dp - c_node)
             fields%mu_node(i, j) = (cfg%mu1 * cfg%mu2) / max(1.0e-30_dp, denom)
             if (cfg%turbulence%enabled .and. allocated(fields%mu_t_node)) then
                fields%mu_node(i, j) = fields%mu_node(i, j) + fields%mu_t_node(i, j)
             end if
          else
             ! Affectation et calcul numérique
             m_sw = fields%mu(i-1, j-1)
             ! Affectation et calcul numérique
             m_se = fields%mu(i, j-1)
             ! Affectation et calcul numérique
             m_nw = fields%mu(i-1, j)
             ! Affectation et calcul numérique
             m_ne = fields%mu(i, j)
             ! Calcul de la viscosité dynamique locale (harmonique aux nœuds)
             if (m_sw <= 1.0e-30_dp .or. m_se <= 1.0e-30_dp .or. m_nw <= 1.0e-30_dp .or. m_ne <= 1.0e-30_dp) then
                fields%mu_node(i, j) = 0.25_dp * (m_sw + m_se + m_nw + m_ne)
             else
                fields%mu_node(i, j) = 4.0_dp / (1.0_dp / m_sw + 1.0_dp / m_se + 1.0_dp / m_nw + 1.0_dp / m_ne)
             end if
          end if
       end do
    end do
    call compute_tensorial_viscosities(fields, mesh, cfg)
  contains
    real(dp) function eval_fluid_rheo_f90(ic, jc, base_mu)
      integer,  intent(in) :: ic, jc
      real(dp), intent(in) :: base_mu
      integer  :: ii, jj
      real(dp) :: g11, g22, g12, g21, s_ij_sq, s_mag, b_v, omega_b, mu_eps

      ii = max(1, min(nx, ic))
      jj = max(1, min(ny, jc))
      s_mag = 0.0_dp
      if (has_phys_rheo .or. has_bio_rheo) then
         call compute_cell_vel_grad(mesh, fields, ii, jj, dx, dy, g11, g22, g12, g21, s_ij_sq, s_mag)
      end if
      eval_fluid_rheo_f90 = base_mu
      if (cfg%viscosity_model == VISC_HERSCHEL_BULKLEY) then
         eval_fluid_rheo_f90 = eval_herschel_bulkley_mu(s_mag, cfg%hb_K, cfg%hb_n, cfg%hb_tau_y, &
                                                        cfg%hb_m_reg, cfg%hb_gamma_min, cfg%hb_mu_max)
      else if (cfg%viscosity_model == VISC_CARREAU_YASUDA) then
         eval_fluid_rheo_f90 = eval_carreau_yasuda_mu(s_mag, cfg%cy_mu0, cfg%cy_mu_inf, &
                                                      cfg%cy_lambda, cfg%cy_n, cfg%cy_a)
      end if
      if (has_bio_rheo) then
         b_v = fields%B(ii, jj)
         if (b_v > 1.0e-15_dp) then
            omega_b = max(0.0_dp, min(1.0_dp, b_v / b_max_ref))
            mu_eps = eval_fluid_rheo_f90
            if (trim(cfg%biofilm%rheology_model) == "HERSCHEL_BULKLEY") then
               mu_eps = eval_herschel_bulkley_mu(s_mag, cfg%biofilm%eps_hb_K, cfg%biofilm%eps_hb_n, cfg%biofilm%eps_hb_tau_y, &
                                                 cfg%biofilm%eps_hb_m_reg, cfg%biofilm%eps_hb_gamma_min, cfg%biofilm%eps_hb_mu_max)
            else if (trim(cfg%biofilm%rheology_model) == "CARREAU_YASUDA") then
               mu_eps = eval_carreau_yasuda_mu(s_mag, cfg%biofilm%eps_cy_mu0, cfg%biofilm%eps_cy_mu_inf, &
                                               cfg%biofilm%eps_cy_lambda, cfg%biofilm%eps_cy_n, cfg%biofilm%eps_cy_a)
            end if
            eval_fluid_rheo_f90 = (1.0_dp - omega_b) * eval_fluid_rheo_f90 + omega_b * mu_eps
         end if
      end if
    end function eval_fluid_rheo_f90
  end subroutine update_physical_properties

  ! [Procédure/Module] pure real
  pure real(dp) function superbee(r)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in) :: r
    ! Affectation et calcul numérique
    superbee = max(0.0_dp, max(min(2.0_dp * r, 1.0_dp), min(r, 2.0_dp)))
  end function superbee

  ! [Procédure/Module] subroutine compute_curvature_and_csf
  subroutine compute_curvature_and_csf(fields, mesh, cfg)
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in) :: cfg

    ! Déclaration de variable locale / paramètre de calcul
    integer :: i, j, nx, ny
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: dx, dy, dc_dx, dc_dy, grad_mag, kap_avg, grad_c
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: norm_x(:, :), norm_y(:, :)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: kappa(:, :)

    ! Évaluation de la condition logique
    if (.not. cfg%enable_surface_tension .or. cfg%sigma <= 0.0_dp) then
       ! Affectation et calcul numérique
       fields%fx_sigma = 0.0_dp
       ! Affectation et calcul numérique
       fields%fy_sigma = 0.0_dp
       ! Affectation et calcul numérique
       fields%curvature = 0.0_dp
       ! Retour à la procédure appelante
       return
    end if

    ! Affectation et calcul numérique
    nx = mesh%nx_local
    ! Affectation et calcul numérique
    ny = mesh%ny_local
    ! Calcul de la métrique spatiale élémentaire
    dx = mesh%dx
    ! Calcul de la métrique spatiale élémentaire
    dy = mesh%dy

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(norm_x(0:nx+1, 0:ny+1), norm_y(0:nx+1, 0:ny+1))
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(kappa(0:nx+1, 0:ny+1))
    ! Évaluation de la norme du résidu ou de l'erreur numérique
    norm_x = 0.0_dp
    ! Évaluation de la norme du résidu ou de l'erreur numérique
    norm_y = 0.0_dp
    ! Affectation et calcul numérique
    kappa = 0.0_dp

    ! 1. Gradient et normale unitaire aux centres
    do j = 1, ny
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, nx
          ! Calcul de la métrique spatiale élémentaire
          if (cfg%enable_diffusion_smoothing .and. allocated(fields%C_tilde)) then
             dc_dx = (fields%C_tilde(i+1, j) - fields%C_tilde(i-1, j)) / (2.0_dp * dx)
             dc_dy = (fields%C_tilde(i, j+1) - fields%C_tilde(i, j-1)) / (2.0_dp * dy)
          else if (cfg%enable_svof_smoothing .and. allocated(fields%C_s)) then
             dc_dx = (fields%C_s(i+1, j) - fields%C_s(i-1, j)) / (2.0_dp * dx)
             dc_dy = (fields%C_s(i, j+1) - fields%C_s(i, j-1)) / (2.0_dp * dy)
          else
             dc_dx = (fields%C(i+1, j) - fields%C(i-1, j)) / (2.0_dp * dx)
             dc_dy = (fields%C(i, j+1) - fields%C(i, j-1)) / (2.0_dp * dy)
          end if
          ! Affectation et calcul numérique
          grad_mag = sqrt(dc_dx * dc_dx + dc_dy * dc_dy)
          ! Évaluation de la condition logique
          if (grad_mag > 1.0e-3_dp / dx) then
             ! Évaluation de la norme du résidu ou de l'erreur numérique
             norm_x(i, j) = dc_dx / grad_mag
             ! Évaluation de la norme du résidu ou de l'erreur numérique
             norm_y(i, j) = dc_dy / grad_mag
          end if
       end do
    end do

    ! Appel de sous-programme modulaire
    call exchange_halos_scalar(norm_x, mesh)
    ! Appel de sous-programme modulaire
    call exchange_halos_scalar(norm_y, mesh)

    ! 2. Courbure kappa = -div(n)
    do j = 1, ny
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, nx
          ! Évaluation de la condition logique
          if (norm_x(i, j) /= 0.0_dp .or. norm_y(i, j) /= 0.0_dp) then
             ! Affectation et calcul numérique
             kappa(i, j) = - ((norm_x(i+1, j) - norm_x(i-1, j)) / (2.0_dp * dx) + &
                              (norm_y(i, j+1) - norm_y(i, j-1)) / (2.0_dp * dy))
          end if
       end do
    end do

    ! Appel de sous-programme modulaire
    call exchange_halos_scalar(kappa, mesh)

    if (cfg%use_markers .and. cfg%marker_curvature) then
       do j = 0, ny + 1
          do i = 0, nx + 1
             if (fields%has_marker_kappa(i, j)) then
                kappa(i, j) = fields%marker_kappa(i, j)
             end if
          end do
       end do
    end if

    ! Affectation et calcul numérique
    fields%curvature = kappa

    ! 3. Forces de tension superficielle CSF (Balanced-Force)
    do j = 1, ny
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, nx + 1
          if (cfg%use_markers .and. cfg%marker_curvature) then
             if (fields%has_marker_kappa(i-1, j) .and. fields%has_marker_kappa(i, j)) then
                kap_avg = 0.5_dp * (fields%marker_kappa(i-1, j) + fields%marker_kappa(i, j))
             else if (fields%has_marker_kappa(i-1, j)) then
                kap_avg = fields%marker_kappa(i-1, j)
             else if (fields%has_marker_kappa(i, j)) then
                kap_avg = fields%marker_kappa(i, j)
             else
                kap_avg = 0.5_dp * (kappa(i-1, j) + kappa(i, j))
             end if
          else
             ! Affectation et calcul numérique
             kap_avg = 0.5_dp * (kappa(i-1, j) + kappa(i, j))
          end if
          ! Affectation et calcul numérique
          grad_c  = (fields%C(i, j) - fields%C(i-1, j)) / dx
          ! Affectation et calcul numérique
          fields%fx_sigma(i, j) = cfg%sigma * kap_avg * grad_c
       end do
    end do

    ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    do j = 1, ny + 1
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, nx
          if (cfg%use_markers .and. cfg%marker_curvature) then
             if (fields%has_marker_kappa(i, j-1) .and. fields%has_marker_kappa(i, j)) then
                kap_avg = 0.5_dp * (fields%marker_kappa(i, j-1) + fields%marker_kappa(i, j))
             else if (fields%has_marker_kappa(i, j-1)) then
                kap_avg = fields%marker_kappa(i, j-1)
             else if (fields%has_marker_kappa(i, j)) then
                kap_avg = fields%marker_kappa(i, j)
             else
                kap_avg = 0.5_dp * (kappa(i, j-1) + kappa(i, j))
             end if
          else
             ! Affectation et calcul numérique
             kap_avg = 0.5_dp * (kappa(i, j-1) + kappa(i, j))
          end if
          ! Affectation et calcul numérique
          grad_c  = (fields%C(i, j) - fields%C(i, j-1)) / dy
          ! Affectation et calcul numérique
          fields%fy_sigma(i, j) = cfg%sigma * kap_avg * grad_c
       end do
    end do

    ! Libération de la mémoire allouée
    deallocate(norm_x, norm_y, kappa)
  end subroutine compute_curvature_and_csf

  ! [Procédure/Module] subroutine advect_vof
  subroutine advect_vof(fields, mesh, cfg, dt)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t), intent(in) :: mesh
    type(config_t), intent(in) :: cfg
    real(dp), intent(in) :: dt

    select case (trim(cfg%advection_method))
    case ("CIAM")
       call advect_vof_ciam(fields, mesh, cfg, dt)
    case ("WEYMOUTH_YUE")
       call advect_vof_weymouth_yue(fields, mesh, cfg, dt)
    case default
       call advect_vof_tvd(fields, mesh, cfg, dt)
    end select

    vof_step_count = vof_step_count + 1

    call exchange_halos_scalar(fields%C, mesh)
    call apply_vof_bc(fields, mesh, cfg)
    if (cfg%enable_svof_smoothing) then
       call smooth_svof_helmholtz(fields, mesh, cfg)
    end if
    call update_physical_properties(fields, mesh, cfg, &
         skip_rho_update=(cfg%compressible .and. cfg%enable_ssp_rk3_momentum))
    if (cfg%enable_diffusion_smoothing) then
       call vof_smooth_diffusion(fields, mesh, cfg)
    end if
    if (cfg%use_markers) then
       call advect_markers_rk2(global_marker_cloud, mesh, cfg, fields, dt)
       call migrate_markers_mpi(global_marker_cloud, mesh, cfg)
       call prune_and_reseed_markers(global_marker_cloud, mesh, cfg, fields)
       call compute_curvature_from_markers(global_marker_cloud, mesh, cfg, fields)
    end if
    call compute_curvature_and_csf(fields, mesh, cfg)
  end subroutine advect_vof

  ! [Procédure/Module] subroutine advect_vof_tvd
  subroutine advect_vof_tvd(fields, mesh, cfg, dt)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t), intent(in) :: mesh
    type(config_t), intent(in) :: cfg
    real(dp), intent(in) :: dt

    integer :: i, j, nx, ny, i_up, i_down, j_up, j_down
    real(dp) :: dx, dy, u_face, v_face, c_l, c_r, c_b, c_t, c_u
    real(dp) :: dc_up, dc_loc, r, phi, fx_in, fx_out, fy_in, fy_out
    real(dp), allocatable :: flux_x(:, :), flux_y(:, :), c_new(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy

    allocate(flux_x(0:nx+1, 0:ny+1), flux_y(0:nx+1, 0:ny+1))
    allocate(c_new(0:nx+1, 0:ny+1))
    flux_x = 0.0_dp
    flux_y = 0.0_dp
    c_new = fields%C

    ! Flux selon X
    do j = 1, ny
       do i = 1, nx + 1
          u_face = fields%u(i, j)
          c_l = fields%C(i-1, j)
          c_r = fields%C(i, j)

          if (u_face >= 0.0_dp) then
             i_up = max(0, i - 2)
             c_u = fields%C(i_up, j)
             dc_up = c_l - c_u
             dc_loc = c_r - c_l
             if (abs(dc_loc) > 1.0e-12_dp) then
                r = dc_up / dc_loc
             else
                r = 0.0_dp
             end if
             phi = evaluate_limiter(cfg%tvd_limiter, r, c_l, c_u, c_r)
             flux_x(i, j) = u_face * (c_l + 0.5_dp * phi * (1.0_dp - min(1.0_dp, abs(u_face) * dt / dx)) * dc_loc)
          else
             i_down = min(nx + 1, i + 1)
             c_u = fields%C(i_down, j)
             dc_up = c_u - c_r
             dc_loc = c_r - c_l
             if (abs(dc_loc) > 1.0e-12_dp) then
                r = dc_up / dc_loc
             else
                r = 0.0_dp
             end if
             phi = evaluate_limiter(cfg%tvd_limiter, r, c_r, c_u, c_l)
             flux_x(i, j) = u_face * (c_r - 0.5_dp * phi * (1.0_dp - min(1.0_dp, abs(u_face) * dt / dx)) * dc_loc)
          end if
       end do
    end do

    ! Flux selon Y
    do j = 1, ny + 1
       do i = 1, nx
          v_face = fields%v(i, j)
          c_b = fields%C(i, j-1)
          c_t = fields%C(i, j)

          if (v_face >= 0.0_dp) then
             j_up = max(0, j - 2)
             c_u = fields%C(i, j_up)
             dc_up = c_b - c_u
             dc_loc = c_t - c_b
             if (abs(dc_loc) > 1.0e-12_dp) then
                r = dc_up / dc_loc
             else
                r = 0.0_dp
             end if
             phi = evaluate_limiter(cfg%tvd_limiter, r, c_b, c_u, c_t)
             flux_y(i, j) = v_face * (c_b + 0.5_dp * phi * (1.0_dp - min(1.0_dp, abs(v_face) * dt / dy)) * dc_loc)
          else
             j_down = min(ny + 1, j + 1)
             c_u = fields%C(i, j_down)
             dc_up = c_u - c_t
             dc_loc = c_t - c_b
             if (abs(dc_loc) > 1.0e-12_dp) then
                r = dc_up / dc_loc
             else
                r = 0.0_dp
             end if
             phi = evaluate_limiter(cfg%tvd_limiter, r, c_t, c_u, c_b)
             flux_y(i, j) = v_face * (c_t - 0.5_dp * phi * (1.0_dp - min(1.0_dp, abs(v_face) * dt / dy)) * dc_loc)
          end if
       end do
    end do

    ! Mise à jour conservative
    do j = 1, ny
       do i = 1, nx
          fx_in  = flux_x(i, j)
          fx_out = flux_x(i+1, j)
          fy_in  = flux_y(i, j)
          fy_out = flux_y(i, j+1)

          c_new(i, j) = fields%C(i, j) - (dt / dx) * (fx_out - fx_in) - (dt / dy) * (fy_out - fy_in)
          c_new(i, j) = max(0.0_dp, min(1.0_dp, c_new(i, j)))
       end do
    end do

    fields%C = c_new
    deallocate(flux_x, flux_y, c_new)
  end subroutine advect_vof_tvd

  ! [Procédure/Module] subroutine advect_vof_ciam
  subroutine advect_vof_ciam(fields, mesh, cfg, dt)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t), intent(in) :: mesh
    type(config_t), intent(in) :: cfg
    real(dp), intent(in) :: dt

    integer :: i, j, nx, ny, donor_idx
    real(dp) :: dx, dy, delta_x, delta_y, u_face, v_face
    real(dp) :: x_pos, y_pos, b_xmin, b_xmax, b_ymin, b_ymax, denom
    type(interface_segment_t), allocatable :: segments(:, :)
    real(dp), allocatable :: flux_vol(:, :), c_star(:, :), c_final(:, :)
    logical :: x_first

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy

    allocate(segments(0:nx+1, 0:ny+1))
    allocate(flux_vol(0:nx+1, 0:ny+1))
    allocate(c_star(0:nx+1, 0:ny+1))
    allocate(c_final(0:nx+1, 0:ny+1))

    x_first = (mod(vof_step_count, 2) == 0)

    if (x_first) then
       ! 1. Passe X
       call reconstruct_interface(cfg%reconstruction_method, mesh, fields%C, segments)
       call apply_marker_normals_to_segments(mesh, cfg, fields, fields%C, segments)
       flux_vol = 0.0_dp
       do j = 1, ny
          do i = 1, nx + 1
             u_face = fields%u(i, j)
             delta_x = abs(u_face) * dt
             if (delta_x <= 1.0e-14_dp) cycle
             x_pos = x_face(mesh, i)
             if (u_face > 0.0_dp) then
                b_xmin = x_pos - delta_x; b_xmax = x_pos
                b_ymin = y_face(mesh, j); b_ymax = y_face(mesh, j + 1)
                flux_vol(i, j) = cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                             segments(i-1, j)%nx, segments(i-1, j)%ny, segments(i-1, j)%alpha)
             else
                b_xmin = x_pos; b_xmax = x_pos + delta_x
                b_ymin = y_face(mesh, j); b_ymax = y_face(mesh, j + 1)
                flux_vol(i, j) = -cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                              segments(i, j)%nx, segments(i, j)%ny, segments(i, j)%alpha)
             end if
          end do
       end do
       if (cfg%bc_left%btype == BC_PERIODIC .and. mesh%px == 1) then
          do j = 1, ny
             if (fields%u(1, j) >= 0.0_dp) then
                flux_vol(1, j) = flux_vol(nx + 1, j)
             else
                flux_vol(nx + 1, j) = flux_vol(1, j)
             end if
          end do
       end if

       c_star = fields%C
       do j = 1, ny
          do i = 1, nx
             denom = dx - dt * (fields%u(i + 1, j) - fields%u(i, j))
             if (denom > 1.0e-12_dp) then
                c_star(i, j) = (fields%C(i, j) * dx - (flux_vol(i + 1, j) - flux_vol(i, j)) / dy) / denom
             else
                c_star(i, j) = fields%C(i, j) - (flux_vol(i + 1, j) - flux_vol(i, j)) / (dx * dy)
             end if
             c_star(i, j) = max(0.0_dp, min(1.0_dp, c_star(i, j)))
          end do
       end do
       call exchange_halos_scalar(c_star, mesh)
       fields%C = c_star
       call apply_vof_bc(fields, mesh, cfg)
       c_star = fields%C

       ! 2. Passe Y
       call reconstruct_interface(cfg%reconstruction_method, mesh, c_star, segments)
       call apply_marker_normals_to_segments(mesh, cfg, fields, c_star, segments)
       flux_vol = 0.0_dp
       do j = 1, ny + 1
          do i = 1, nx
             v_face = fields%v(i, j)
             delta_y = abs(v_face) * dt
             if (delta_y <= 1.0e-14_dp) cycle
             y_pos = y_face(mesh, j)
             if (v_face > 0.0_dp) then
                b_xmin = x_face(mesh, i); b_xmax = x_face(mesh, i + 1)
                b_ymin = y_pos - delta_y; b_ymax = y_pos
                flux_vol(i, j) = cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                             segments(i, j-1)%nx, segments(i, j-1)%ny, segments(i, j-1)%alpha)
             else
                b_xmin = x_face(mesh, i); b_xmax = x_face(mesh, i + 1)
                b_ymin = y_pos; b_ymax = y_pos + delta_y
                flux_vol(i, j) = -cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                              segments(i, j)%nx, segments(i, j)%ny, segments(i, j)%alpha)
             end if
          end do
       end do
       if (cfg%bc_bottom%btype == BC_PERIODIC .and. mesh%py == 1) then
          do i = 1, nx
             if (fields%v(i, 1) >= 0.0_dp) then
                flux_vol(i, 1) = flux_vol(i, ny + 1)
             else
                flux_vol(i, ny + 1) = flux_vol(i, 1)
             end if
          end do
       end if

       c_final = c_star
       do j = 1, ny
          do i = 1, nx
             denom = dy - dt * (fields%v(i, j + 1) - fields%v(i, j))
             if (denom > 1.0e-12_dp) then
                c_final(i, j) = (c_star(i, j) * dy - (flux_vol(i, j + 1) - flux_vol(i, j)) / dx) / denom
             else
                c_final(i, j) = c_star(i, j) - (flux_vol(i, j + 1) - flux_vol(i, j)) / (dx * dy)
             end if
             c_final(i, j) = max(0.0_dp, min(1.0_dp, c_final(i, j)))
          end do
       end do
    else
       ! 1. Passe Y
       call reconstruct_interface(cfg%reconstruction_method, mesh, fields%C, segments)
       call apply_marker_normals_to_segments(mesh, cfg, fields, fields%C, segments)
       flux_vol = 0.0_dp
       do j = 1, ny + 1
          do i = 1, nx
             v_face = fields%v(i, j)
             delta_y = abs(v_face) * dt
             if (delta_y <= 1.0e-14_dp) cycle
             y_pos = y_face(mesh, j)
             if (v_face > 0.0_dp) then
                b_xmin = x_face(mesh, i); b_xmax = x_face(mesh, i + 1)
                b_ymin = y_pos - delta_y; b_ymax = y_pos
                flux_vol(i, j) = cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                             segments(i, j-1)%nx, segments(i, j-1)%ny, segments(i, j-1)%alpha)
             else
                b_xmin = x_face(mesh, i); b_xmax = x_face(mesh, i + 1)
                b_ymin = y_pos; b_ymax = y_pos + delta_y
                flux_vol(i, j) = -cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                              segments(i, j)%nx, segments(i, j)%ny, segments(i, j)%alpha)
             end if
          end do
       end do
       if (cfg%bc_bottom%btype == BC_PERIODIC .and. mesh%py == 1) then
          do i = 1, nx
             if (fields%v(i, 1) >= 0.0_dp) then
                flux_vol(i, 1) = flux_vol(i, ny + 1)
             else
                flux_vol(i, ny + 1) = flux_vol(i, 1)
             end if
          end do
       end if

       c_star = fields%C
       do j = 1, ny
          do i = 1, nx
             denom = dy - dt * (fields%v(i, j + 1) - fields%v(i, j))
             if (denom > 1.0e-12_dp) then
                c_star(i, j) = (fields%C(i, j) * dy - (flux_vol(i, j + 1) - flux_vol(i, j)) / dx) / denom
             else
                c_star(i, j) = fields%C(i, j) - (flux_vol(i, j + 1) - flux_vol(i, j)) / (dx * dy)
             end if
             c_star(i, j) = max(0.0_dp, min(1.0_dp, c_star(i, j)))
          end do
       end do
       call exchange_halos_scalar(c_star, mesh)
       fields%C = c_star
       call apply_vof_bc(fields, mesh, cfg)
       c_star = fields%C

       ! 2. Passe X
       call reconstruct_interface(cfg%reconstruction_method, mesh, c_star, segments)
       call apply_marker_normals_to_segments(mesh, cfg, fields, c_star, segments)
       flux_vol = 0.0_dp
       do j = 1, ny
          do i = 1, nx + 1
             u_face = fields%u(i, j)
             delta_x = abs(u_face) * dt
             if (delta_x <= 1.0e-14_dp) cycle
             x_pos = x_face(mesh, i)
             if (u_face > 0.0_dp) then
                b_xmin = x_pos - delta_x; b_xmax = x_pos
                b_ymin = y_face(mesh, j); b_ymax = y_face(mesh, j + 1)
                flux_vol(i, j) = cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                             segments(i-1, j)%nx, segments(i-1, j)%ny, segments(i-1, j)%alpha)
             else
                b_xmin = x_pos; b_xmax = x_pos + delta_x
                b_ymin = y_face(mesh, j); b_ymax = y_face(mesh, j + 1)
                flux_vol(i, j) = -cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                              segments(i, j)%nx, segments(i, j)%ny, segments(i, j)%alpha)
             end if
          end do
       end do
       if (cfg%bc_left%btype == BC_PERIODIC .and. mesh%px == 1) then
          do j = 1, ny
             if (fields%u(1, j) >= 0.0_dp) then
                flux_vol(1, j) = flux_vol(nx + 1, j)
             else
                flux_vol(nx + 1, j) = flux_vol(1, j)
             end if
          end do
       end if

       c_final = c_star
       do j = 1, ny
          do i = 1, nx
             denom = dx - dt * (fields%u(i + 1, j) - fields%u(i, j))
             if (denom > 1.0e-12_dp) then
                c_final(i, j) = (c_star(i, j) * dx - (flux_vol(i + 1, j) - flux_vol(i, j)) / dy) / denom
             else
                c_final(i, j) = c_star(i, j) - (flux_vol(i + 1, j) - flux_vol(i, j)) / (dx * dy)
             end if
             c_final(i, j) = max(0.0_dp, min(1.0_dp, c_final(i, j)))
          end do
       end do
    end if

    fields%C = c_final
    deallocate(segments, flux_vol, c_star, c_final)
  end subroutine advect_vof_ciam

  ! [Procédure/Module] subroutine advect_vof_weymouth_yue
  subroutine advect_vof_weymouth_yue(fields, mesh, cfg, dt)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t), intent(in) :: mesh
    type(config_t), intent(in) :: cfg
    real(dp), intent(in) :: dt

    integer :: i, j, nx, ny
    real(dp) :: dx, dy, cell_area, u_face, v_face, delta_x, delta_y
    real(dp) :: x_pos, y_pos, b_xmin, b_xmax, b_ymin, b_ymax
    logical :: x_first, use_adv2
    type(interface_segment_t), allocatable :: segments(:, :)
    real(dp), allocatable :: flux_vol(:, :), c_star(:, :), c_final(:, :), c_d(:, :), u_adv(:, :), v_adv(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy
    cell_area = dx * dy
    x_first = (mod(vof_step_count, 2) == 0)

    allocate(segments(0:nx+1, 0:ny+1))
    allocate(flux_vol(0:nx+1, 0:ny+1))
    allocate(c_star(0:nx+1, 0:ny+1))
    allocate(c_final(0:nx+1, 0:ny+1))
    allocate(c_d(0:nx+1, 0:ny+1))
    allocate(u_adv(0:nx+1, 0:ny+1))
    allocate(v_adv(0:nx+1, 0:ny+1))

    use_adv2 = (cfg%compressible .and. cfg%enable_ssp_rk3_momentum .and. fields%has_nm1 .and. &
                allocated(fields%u_nm1) .and. allocated(fields%v_nm1))
    if (use_adv2) then
       u_adv = 1.5_dp * fields%u - 0.5_dp * fields%u_nm1
       v_adv = 1.5_dp * fields%v - 0.5_dp * fields%v_nm1
    else
       u_adv = fields%u
       v_adv = fields%v
    end if

    ! Fonction indicatrice de dilatation C_d figée au temps n :
    ! - Incompressible : binaire (Weymouth & Yue, JCP 2010, Eq. 14)
    ! - Compressible   : continue C^n (El Ouafa et al., Fluids 2024, Eq. 8)
    do j = 0, ny + 1
       do i = 0, nx + 1
          if (cfg%compressible) then
             c_d(i, j) = max(0.0_dp, min(1.0_dp, fields%C(i, j)))
          else
             if (fields%C(i, j) >= 0.5_dp) then
                c_d(i, j) = 1.0_dp
             else
                c_d(i, j) = 0.0_dp
             end if
          end if
       end do
    end do

    if (x_first) then
       if (cfg%bc_left%water_height >= 0.0_dp .or. trim(cfg%bc_bottom%profile) == "JET_INLET") then
          call fill_ghost_c_wy(fields%C)
       end if
       ! 1. Passe X (Eq. 15 Weymouth & Yue 2010)
       call reconstruct_interface(cfg%reconstruction_method, mesh, fields%C, segments)
       call apply_marker_normals_to_segments(mesh, cfg, fields, fields%C, segments)
       flux_vol = 0.0_dp
       do j = 1, ny
          do i = 1, nx + 1
             u_face = u_adv(i, j)
             delta_x = abs(u_face) * dt
             if (delta_x <= 1.0e-14_dp) cycle
             x_pos = x_face(mesh, i)
             if (u_face > 0.0_dp) then
                b_xmin = x_pos - delta_x; b_xmax = x_pos
                b_ymin = y_face(mesh, j); b_ymax = y_face(mesh, j + 1)
                flux_vol(i, j) = cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                             segments(i-1, j)%nx, segments(i-1, j)%ny, segments(i-1, j)%alpha)
             else
                b_xmin = x_pos; b_xmax = x_pos + delta_x
                b_ymin = y_face(mesh, j); b_ymax = y_face(mesh, j + 1)
                flux_vol(i, j) = -cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                              segments(i, j)%nx, segments(i, j)%ny, segments(i, j)%alpha)
             end if
          end do
       end do
       if (cfg%bc_left%btype == BC_PERIODIC .and. mesh%px == 1) then
          do j = 1, ny
             if (u_adv(1, j) >= 0.0_dp) then
                flux_vol(1, j) = flux_vol(nx + 1, j)
             else
                flux_vol(nx + 1, j) = flux_vol(1, j)
             end if
          end do
       end if

       c_star = fields%C
       do j = 1, ny
          do i = 1, nx
             c_star(i, j) = fields%C(i, j) - (flux_vol(i + 1, j) - flux_vol(i, j)) / cell_area + &
                            c_d(i, j) * (dt / dx) * (u_adv(i + 1, j) - u_adv(i, j))
          end do
       end do
       call exchange_halos_scalar(c_star, mesh)
       if (cfg%bc_left%water_height >= 0.0_dp .or. trim(cfg%bc_bottom%profile) == "JET_INLET") then
          call fill_ghost_c_wy(c_star)
       else
          fields%C = c_star
          call apply_vof_bc(fields, mesh, cfg)
          c_star = fields%C
       end if

       ! 2. Passe Y (Eq. 16 Weymouth & Yue 2010)
       call reconstruct_interface(cfg%reconstruction_method, mesh, c_star, segments)
       call apply_marker_normals_to_segments(mesh, cfg, fields, c_star, segments)
       flux_vol = 0.0_dp
       do j = 1, ny + 1
          do i = 1, nx
             v_face = v_adv(i, j)
             delta_y = abs(v_face) * dt
             if (delta_y <= 1.0e-14_dp) cycle
             y_pos = y_face(mesh, j)
             if (v_face > 0.0_dp) then
                b_xmin = x_face(mesh, i); b_xmax = x_face(mesh, i + 1)
                b_ymin = y_pos - delta_y; b_ymax = y_pos
                flux_vol(i, j) = cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                             segments(i, j-1)%nx, segments(i, j-1)%ny, segments(i, j-1)%alpha)
             else
                b_xmin = x_face(mesh, i); b_xmax = x_face(mesh, i + 1)
                b_ymin = y_pos; b_ymax = y_pos + delta_y
                flux_vol(i, j) = -cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                              segments(i, j)%nx, segments(i, j)%ny, segments(i, j)%alpha)
             end if
          end do
       end do
       if (cfg%bc_bottom%btype == BC_PERIODIC .and. mesh%py == 1) then
          do i = 1, nx
             if (v_adv(i, 1) >= 0.0_dp) then
                flux_vol(i, 1) = flux_vol(i, ny + 1)
             else
                flux_vol(i, ny + 1) = flux_vol(i, 1)
             end if
          end do
       end if

       c_final = c_star
       do j = 1, ny
          do i = 1, nx
             c_final(i, j) = c_star(i, j) - (flux_vol(i, j + 1) - flux_vol(i, j)) / cell_area + &
                             c_d(i, j) * (dt / dy) * (v_adv(i, j + 1) - v_adv(i, j))
             c_final(i, j) = max(0.0_dp, min(1.0_dp, c_final(i, j)))
          end do
       end do
    else
       if (cfg%bc_left%water_height >= 0.0_dp .or. trim(cfg%bc_bottom%profile) == "JET_INLET") then
          call fill_ghost_c_wy(fields%C)
       end if
       ! 1. Passe Y (Eq. 16 Weymouth & Yue 2010)
       call reconstruct_interface(cfg%reconstruction_method, mesh, fields%C, segments)
       call apply_marker_normals_to_segments(mesh, cfg, fields, fields%C, segments)
       flux_vol = 0.0_dp
       do j = 1, ny + 1
          do i = 1, nx
             v_face = v_adv(i, j)
             delta_y = abs(v_face) * dt
             if (delta_y <= 1.0e-14_dp) cycle
             y_pos = y_face(mesh, j)
             if (v_face > 0.0_dp) then
                b_xmin = x_face(mesh, i); b_xmax = x_face(mesh, i + 1)
                b_ymin = y_pos - delta_y; b_ymax = y_pos
                flux_vol(i, j) = cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                             segments(i, j-1)%nx, segments(i, j-1)%ny, segments(i, j-1)%alpha)
             else
                b_xmin = x_face(mesh, i); b_xmax = x_face(mesh, i + 1)
                b_ymin = y_pos; b_ymax = y_pos + delta_y
                flux_vol(i, j) = -cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                              segments(i, j)%nx, segments(i, j)%ny, segments(i, j)%alpha)
             end if
          end do
       end do
       if (cfg%bc_bottom%btype == BC_PERIODIC .and. mesh%py == 1) then
          do i = 1, nx
             if (v_adv(i, 1) >= 0.0_dp) then
                flux_vol(i, 1) = flux_vol(i, ny + 1)
             else
                flux_vol(i, ny + 1) = flux_vol(i, 1)
             end if
          end do
       end if

       c_star = fields%C
       do j = 1, ny
          do i = 1, nx
             c_star(i, j) = fields%C(i, j) - (flux_vol(i, j + 1) - flux_vol(i, j)) / cell_area + &
                            c_d(i, j) * (dt / dy) * (v_adv(i, j + 1) - v_adv(i, j))
          end do
       end do
       call exchange_halos_scalar(c_star, mesh)
       if (cfg%bc_left%water_height >= 0.0_dp .or. trim(cfg%bc_bottom%profile) == "JET_INLET") then
          call fill_ghost_c_wy(c_star)
       else
          fields%C = c_star
          call apply_vof_bc(fields, mesh, cfg)
          c_star = fields%C
       end if

       ! 2. Passe X (Eq. 15 Weymouth & Yue 2010)
       call reconstruct_interface(cfg%reconstruction_method, mesh, c_star, segments)
       call apply_marker_normals_to_segments(mesh, cfg, fields, c_star, segments)
       flux_vol = 0.0_dp
       do j = 1, ny
          do i = 1, nx + 1
             u_face = u_adv(i, j)
             delta_x = abs(u_face) * dt
             if (delta_x <= 1.0e-14_dp) cycle
             x_pos = x_face(mesh, i)
             if (u_face > 0.0_dp) then
                b_xmin = x_pos - delta_x; b_xmax = x_pos
                b_ymin = y_face(mesh, j); b_ymax = y_face(mesh, j + 1)
                flux_vol(i, j) = cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                             segments(i-1, j)%nx, segments(i-1, j)%ny, segments(i-1, j)%alpha)
             else
                b_xmin = x_pos; b_xmax = x_pos + delta_x
                b_ymin = y_face(mesh, j); b_ymax = y_face(mesh, j + 1)
                flux_vol(i, j) = -cut_box_area(b_xmin, b_xmax, b_ymin, b_ymax, &
                                              segments(i, j)%nx, segments(i, j)%ny, segments(i, j)%alpha)
             end if
          end do
       end do
       if (cfg%bc_left%btype == BC_PERIODIC .and. mesh%px == 1) then
          do j = 1, ny
             if (u_adv(1, j) >= 0.0_dp) then
                flux_vol(1, j) = flux_vol(nx + 1, j)
             else
                flux_vol(nx + 1, j) = flux_vol(1, j)
             end if
          end do
       end if

       c_final = c_star
       do j = 1, ny
          do i = 1, nx
             c_final(i, j) = c_star(i, j) - (flux_vol(i + 1, j) - flux_vol(i, j)) / cell_area + &
                             c_d(i, j) * (dt / dx) * (u_adv(i + 1, j) - u_adv(i, j))
             c_final(i, j) = max(0.0_dp, min(1.0_dp, c_final(i, j)))
          end do
       end do
    end if

    fields%C = c_final
    deallocate(segments, flux_vol, c_star, c_final, c_d, u_adv, v_adv)

  contains

    subroutine fill_ghost_c_wy(c_arr)
      real(dp), intent(inout) :: c_arr(0:nx+1, 0:ny+1)
      integer  :: ii, jj
      real(dp) :: xc_top, half_w_top

      call exchange_halos_scalar(c_arr, mesh)
      if (mesh%is_boundary_left) then
         do jj = 1, ny
            c_arr(0, jj) = c_arr(1, jj)
         end do
      end if
      if (mesh%is_boundary_right) then
         do jj = 1, ny
            c_arr(nx + 1, jj) = c_arr(nx, jj)
         end do
      end if
      if (mesh%is_boundary_bottom) then
         do ii = 1, nx
            c_arr(ii, 0) = c_arr(ii, 1)
         end do
      end if
      if (mesh%is_boundary_top) then
         if (trim(cfg%bc_top%profile) == "JET_INLET") then
            xc_top = merge(cfg%bc_top%jet_center, 0.5_dp * mesh%lx, cfg%bc_top%jet_center > 0.0_dp)
            half_w_top = merge(0.5_dp * cfg%bc_top%jet_width, 0.04_dp, cfg%bc_top%jet_width > 0.0_dp)
            do ii = 1, nx
               if (abs(x_center(mesh, ii) - xc_top) <= half_w_top) then
                  c_arr(ii, ny + 1) = 0.0_dp
               else
                  c_arr(ii, ny + 1) = 1.0_dp
               end if
            end do
         else
            do ii = 1, nx
               c_arr(ii, ny + 1) = c_arr(ii, ny)
            end do
         end if
      end if
      if (mesh%is_boundary_left  .and. mesh%is_boundary_bottom) c_arr(0, 0)       = c_arr(1, 1)
      if (mesh%is_boundary_right .and. mesh%is_boundary_bottom) c_arr(nx + 1, 0)  = c_arr(nx, 1)
      if (mesh%is_boundary_left  .and. mesh%is_boundary_top)    c_arr(0, ny + 1)  = c_arr(1, ny)
      if (mesh%is_boundary_right .and. mesh%is_boundary_top)    c_arr(nx + 1, ny + 1) = c_arr(nx, ny)
    end subroutine fill_ghost_c_wy

  end subroutine advect_vof_weymouth_yue

  ! [Procédure/Module] subroutine vof_init
  subroutine vof_init(this, cfg)
    ! Déclaration de variable locale / paramètre de calcul
    class(interface_vof_t), intent(inout) :: this
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in) :: cfg
    ! Affectation et calcul numérique
    this%cfg = cfg
  end subroutine vof_init

  ! [Procédure/Module] subroutine vof_set_ic
  subroutine vof_set_ic(this, mesh, fields)
    ! Déclaration de variable locale / paramètre de calcul
    class(interface_vof_t), intent(in) :: this
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Appel de sous-programme modulaire
    call set_initial_conditions(fields, mesh, this%cfg)
  end subroutine vof_set_ic

  ! [Procédure/Module] subroutine vof_advect_step
  subroutine vof_advect_step(this, mesh, fields, dt)
    ! Déclaration de variable locale / paramètre de calcul
    class(interface_vof_t), intent(in) :: this
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in) :: dt
    ! Appel de sous-programme modulaire
    call advect_vof(fields, mesh, this%cfg, dt)
  end subroutine vof_advect_step

  ! [Procédure/Module] subroutine vof_smooth_diffusion
  subroutine vof_smooth_diffusion(fields, mesh, cfg)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t),     intent(in)    :: mesh
    type(config_t),      intent(in)    :: cfg

    integer  :: i, j, s, nx, ny, steps
    real(dp) :: dx, dy, dtau, lap_x, lap_y
    real(dp), allocatable :: c_next(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy

    fields%C_tilde = fields%C
    dtau = 0.2_dp * min(dx * dx, dy * dy)
    steps = cfg%diffusion_smoothing_steps
    if (steps < 1) steps = 3

    allocate(c_next(0:nx+1, 0:ny+1))

    do s = 1, steps
       call exchange_halos_scalar(fields%C_tilde, mesh)
       if (mesh%is_boundary_left)   fields%C_tilde(0, 1:ny)    = fields%C_tilde(1, 1:ny)
       if (mesh%is_boundary_right)  fields%C_tilde(nx+1, 1:ny) = fields%C_tilde(nx, 1:ny)
       if (mesh%is_boundary_bottom) fields%C_tilde(0:nx+1, 0)  = fields%C_tilde(0:nx+1, 1)
       if (mesh%is_boundary_top)    fields%C_tilde(0:nx+1, ny+1) = fields%C_tilde(0:nx+1, ny)
       c_next = fields%C_tilde

       do j = 1, ny
          do i = 1, nx
             lap_x = (fields%C_tilde(i+1, j) - 2.0_dp * fields%C_tilde(i, j) + fields%C_tilde(i-1, j)) / (dx * dx)
             lap_y = (fields%C_tilde(i, j+1) - 2.0_dp * fields%C_tilde(i, j) + fields%C_tilde(i, j-1)) / (dy * dy)
             c_next(i, j) = fields%C_tilde(i, j) + dtau * (lap_x + lap_y)
          end do
       end do
       fields%C_tilde = c_next
    end do

    call exchange_halos_scalar(fields%C_tilde, mesh)
    if (mesh%is_boundary_left)   fields%C_tilde(0, 1:ny)    = fields%C_tilde(1, 1:ny)
    if (mesh%is_boundary_right)  fields%C_tilde(nx+1, 1:ny) = fields%C_tilde(nx, 1:ny)
    if (mesh%is_boundary_bottom) fields%C_tilde(0:nx+1, 0)  = fields%C_tilde(0:nx+1, 1)
    if (mesh%is_boundary_top)    fields%C_tilde(0:nx+1, ny+1) = fields%C_tilde(0:nx+1, ny)
    deallocate(c_next)
  end subroutine vof_smooth_diffusion

  ! [Procédure/Module] subroutine apply_marker_normals_to_segments
  subroutine apply_marker_normals_to_segments(mesh, cfg, fields, c_field, segments)
    type(mesh_2d_t),           intent(in)    :: mesh
    type(config_t),            intent(in)    :: cfg
    type(flow_fields_t),       intent(in)    :: fields
    real(dp),                  intent(in)    :: c_field(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(interface_segment_t), intent(inout) :: segments(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: i, j, nx, ny
    real(dp) :: xmin, xmax, ymin, ymax, c_val
    real(dp) :: snx, sny, nrm, gx, gy, g_mag, dot_prod
    real(dp) :: c_mm, c_0m, c_pm, c_m0, c_p0, c_mp, c_0p, c_pp
    logical  :: coherent
    real(dp), allocatable :: seg_nx(:, :), seg_ny(:, :)

    if (.not. (cfg%use_markers .and. cfg%marker_normals_plic)) return

    nx = mesh%nx_local
    ny = mesh%ny_local

    do j = 1, ny
       ymin = y_face(mesh, j)
       ymax = y_face(mesh, j + 1)
       do i = 1, nx
          c_val = c_field(i, j)
          if (c_val > 1.0e-4_dp .and. c_val < 1.0_dp - 1.0e-4_dp) then
             if (fields%has_marker_normal(i, j)) then
                snx = -fields%marker_nx(i, j)
                sny = -fields%marker_ny(i, j)
                nrm = sqrt(snx**2 + sny**2)
                if (nrm > 1.0e-12_dp) then
                   snx = snx / nrm
                   sny = sny / nrm

                   ! Contrôle de cohérence angulaire avec le gradient volumique de C
                   c_mm = c_field(i-1, j-1); c_0m = c_field(i, j-1); c_pm = c_field(i+1, j-1)
                   c_m0 = c_field(i-1, j  );                         c_p0 = c_field(i+1, j  )
                   c_mp = c_field(i-1, j+1); c_0p = c_field(i, j+1); c_pp = c_field(i+1, j+1)

                   gx = -((c_pp + 2.0_dp*c_p0 + c_pm) - (c_mp + 2.0_dp*c_m0 + c_mm)) / (8.0_dp * mesh%dx)
                   gy = -((c_pp + 2.0_dp*c_0p + c_mp) - (c_pm + 2.0_dp*c_0m + c_mm)) / (8.0_dp * mesh%dy)
                   g_mag = sqrt(gx**2 + gy**2)

                   coherent = .true.
                   if (g_mag > 1.0e-3_dp / min(mesh%dx, mesh%dy)) then
                      dot_prod = (snx * gx + sny * gy) / g_mag
                      if (dot_prod < 0.5_dp) coherent = .false.
                   end if

                   if (coherent) then
                      xmin = x_face(mesh, i)
                      xmax = x_face(mesh, i + 1)
                      segments(i, j)%nx    = snx
                      segments(i, j)%ny    = sny
                      segments(i, j)%alpha = compute_alpha(xmin, xmax, ymin, ymax, snx, sny, c_val)
                   end if
                end if
             end if
          end if
       end do
    end do

    ! Synchronisation MPI / periodique des segments vers les mailles fantomes
    allocate(seg_nx(0:nx+1, 0:ny+1), seg_ny(0:nx+1, 0:ny+1))
    seg_nx = 0.0_dp
    seg_ny = 0.0_dp
    seg_nx(1:nx, 1:ny) = segments(1:nx, 1:ny)%nx
    seg_ny(1:nx, 1:ny) = segments(1:nx, 1:ny)%ny
    call exchange_halos_scalar(seg_nx, mesh)
    call exchange_halos_scalar(seg_ny, mesh)

    if (mesh%is_boundary_left) then
       seg_nx(0, 1:ny) = seg_nx(1, 1:ny)
       seg_ny(0, 1:ny) = seg_ny(1, 1:ny)
    end if
    if (mesh%is_boundary_right) then
       seg_nx(nx+1, 1:ny) = seg_nx(nx, 1:ny)
       seg_ny(nx+1, 1:ny) = seg_ny(nx, 1:ny)
    end if
    if (mesh%is_boundary_bottom) then
       seg_nx(0:nx+1, 0) = seg_nx(0:nx+1, 1)
       seg_ny(0:nx+1, 0) = seg_ny(0:nx+1, 1)
    end if
    if (mesh%is_boundary_top) then
       seg_nx(0:nx+1, ny+1) = seg_nx(0:nx+1, ny)
       seg_ny(0:nx+1, ny+1) = seg_ny(0:nx+1, ny)
    end if

    do j = 1, ny
       c_val = c_field(0, j)
       if (c_val > 1.0e-6_dp .and. c_val < 1.0_dp - 1.0e-6_dp) then
          snx = seg_nx(0, j); sny = seg_ny(0, j); nrm = hypot(snx, sny)
          if (nrm > 1.0e-12_dp) then
             snx = snx / nrm; sny = sny / nrm
             segments(0, j)%nx = snx; segments(0, j)%ny = sny
             segments(0, j)%alpha = compute_alpha(x_face(mesh, 0), x_face(mesh, 1), &
                                                  y_face(mesh, j), y_face(mesh, j + 1), snx, sny, c_val)
          end if
       end if
       c_val = c_field(nx + 1, j)
       if (c_val > 1.0e-6_dp .and. c_val < 1.0_dp - 1.0e-6_dp) then
          snx = seg_nx(nx + 1, j); sny = seg_ny(nx + 1, j); nrm = hypot(snx, sny)
          if (nrm > 1.0e-12_dp) then
             snx = snx / nrm; sny = sny / nrm
             segments(nx + 1, j)%nx = snx; segments(nx + 1, j)%ny = sny
             segments(nx + 1, j)%alpha = compute_alpha(x_face(mesh, nx + 1), x_face(mesh, nx + 2), &
                                                       y_face(mesh, j), y_face(mesh, j + 1), snx, sny, c_val)
          end if
       end if
    end do

    do i = 0, nx + 1
       c_val = c_field(i, 0)
       if (c_val > 1.0e-6_dp .and. c_val < 1.0_dp - 1.0e-6_dp) then
          snx = seg_nx(i, 0); sny = seg_ny(i, 0); nrm = hypot(snx, sny)
          if (nrm > 1.0e-12_dp) then
             snx = snx / nrm; sny = sny / nrm
             segments(i, 0)%nx = snx; segments(i, 0)%ny = sny
             segments(i, 0)%alpha = compute_alpha(x_face(mesh, i), x_face(mesh, i + 1), &
                                                  y_face(mesh, 0), y_face(mesh, 1), snx, sny, c_val)
          end if
       end if
       c_val = c_field(i, ny + 1)
       if (c_val > 1.0e-6_dp .and. c_val < 1.0_dp - 1.0e-6_dp) then
          snx = seg_nx(i, ny + 1); sny = seg_ny(i, ny + 1); nrm = hypot(snx, sny)
          if (nrm > 1.0e-12_dp) then
             snx = snx / nrm; sny = sny / nrm
             segments(i, ny + 1)%nx = snx; segments(i, ny + 1)%ny = sny
             segments(i, ny + 1)%alpha = compute_alpha(x_face(mesh, i), x_face(mesh, i + 1), &
                                                       y_face(mesh, ny + 1), y_face(mesh, ny + 2), snx, sny, c_val)
          end if
       end if
    end do
    deallocate(seg_nx, seg_ny)
  end subroutine apply_marker_normals_to_segments

  ! [Procédure/Module] subroutine write_vof_markers_vtk
  subroutine write_vof_markers_vtk(mesh, output_dir, case_name, step)
    type(mesh_2d_t),  intent(in) :: mesh
    character(len=*), intent(in) :: output_dir, case_name
    integer,          intent(in) :: step

    call write_markers_vtk(global_marker_cloud, mesh, output_dir, case_name, step)
  end subroutine write_vof_markers_vtk

  ! [Procédure/Module] subroutine update_turbulence_viscosity (Palier P4 : LES & Parabolic-Rouse)
  subroutine update_turbulence_viscosity(fields, mesh, cfg)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t),     intent(in)    :: mesh
    type(config_t),      intent(in)    :: cfg

    integer  :: i, j, nx, ny, di, dj, in_n, jn_n, ko
    real(dp) :: dx, dy, delta, cs_d2, cw_d2, cv_val, h_ch, b_s_mix
    real(dp) :: xc, yc, rho_c, g11, g22, g12_sum, g21_sum, g12, g21
    real(dp) :: s11, s22, s12, s_ij_sq, s_mag, nu_t, ustar
    real(dp) :: g2_11, g2_22, g2_12, g2_21, tr_third, sd11, sd22, sd33, sd12, sd_sq, denom
    real(dp) :: b11, b22, b12, b_beta, g_sq
    real(dp) :: f_w, d_wall, dist, nu_lam, u_star_eff, y_plus
    real(dp) :: dS_dy, ri_g, mt_sw, mt_se, mt_nw, mt_ne

    if (.not. cfg%turbulence%enabled) return

    nx = mesh%nx_local
    ny = mesh%ny_local
    if (.not. allocated(fields%mu_t))      allocate(fields%mu_t(0:nx+1, 0:ny+1))
    if (.not. allocated(fields%mu_t_node)) allocate(fields%mu_t_node(0:nx+1, 0:ny+1))
    fields%mu_t      = 0.0_dp
    fields%mu_t_node = 0.0_dp

    call sync_u(mesh, fields%u)
    call sync_v(mesh, fields%v)
    call apply_velocity_bc(fields, mesh, cfg, .false.)
    if (cfg%turbulence%buoyancy_damping .and. cfg%sediment%enabled .and. allocated(fields%S)) then
       call sync_cell_scalar(mesh, fields%S)
    end if

    dx      = mesh%dx
    dy      = mesh%dy
    delta   = sqrt(dx * dy)
    cs_d2   = (cfg%turbulence%C_s * delta)**2
    cw_d2   = (cfg%turbulence%C_w * delta)**2
    cv_val  = cfg%turbulence%C_v
    h_ch    = merge(cfg%turbulence%channel_height, mesh%ly, cfg%turbulence%channel_height > 0.0_dp)
    if (cfg%sediment%beta_s >= 0.0_dp) then
       b_s_mix = cfg%sediment%beta_s
    else if (cfg%rho1 > 0.0_dp) then
       b_s_mix = (cfg%sediment%rho_s - cfg%rho1) / cfg%rho1
    else
       b_s_mix = 0.0_dp
    end if

    do j = 1, ny
       yc = y_center(mesh, j)
       do i = 1, nx
          if (allocated(fields%solid_mask)) then
             if (fields%solid_mask(i, j) /= 0) then
                fields%mu_t(i, j) = 0.0_dp
                cycle
             end if
          end if
          if (cfg%enable_two_phase .and. cfg%turbulence%two_phase_water_only) then
             if (fields%C(i, j) < 0.5_dp) then
                fields%mu_t(i, j) = 0.0_dp
                cycle
             end if
          end if

          rho_c = max(1.0e-12_dp, fields%rho(i, j))

          ! Tenseur gradient des vitesses sur grille décalée MAC
          call compute_cell_vel_grad(mesh, fields, i, j, dx, dy, g11, g22, g12, g21, s_ij_sq, s_mag)

          nu_t = 0.0_dp
          if (trim(cfg%turbulence%model) == "PARABOLIC_ROUSE") then
             ustar = max(0.0_dp, cfg%turbulence%u_star)
             nu_t  = 0.41_dp * ustar * max(0.0_dp, yc) * max(0.0_dp, 1.0_dp - yc / max(1.0e-12_dp, h_ch))
          else if (trim(cfg%turbulence%model) == "WALE") then
             ! Extension 2D->3D pour préserver la trace nulle de S^d (Cayley-Hamilton en 2D pur sinon)
             g2_11    = g11 * g11 + g12 * g21
             g2_22    = g21 * g12 + g22 * g22
             g2_12    = g12 * (g11 + g22)
             g2_21    = g21 * (g11 + g22)
             tr_third = (g2_11 + g2_22) / 3.0_dp
             sd11     = g2_11 - tr_third
             sd22     = g2_22 - tr_third
             sd33     = -tr_third
             sd12     = 0.5_dp * (g2_12 + g2_21)
             sd_sq    = sd11 * sd11 + sd22 * sd22 + sd33 * sd33 + 2.0_dp * sd12 * sd12
             denom    = (s_ij_sq ** 2.5_dp) + (sd_sq ** 1.25_dp)
             if (denom > 1.0e-30_dp .and. sd_sq > 1.0e-30_dp) then
                nu_t = cw_d2 * (sd_sq ** 1.5_dp) / denom
             end if
          else if (trim(cfg%turbulence%model) == "VREMAN") then
             b11    = dx * dx * g11 * g11 + dy * dy * g12 * g12
             b22    = dx * dx * g21 * g21 + dy * dy * g22 * g22
             b12    = dx * dx * g11 * g21 + dy * dy * g12 * g22
             b_beta = max(0.0_dp, b11 * b22 - b12 * b12)
             g_sq   = g11 * g11 + g12 * g12 + g21 * g21 + g22 * g22
             if (g_sq > 1.0e-30_dp) then
                nu_t = cv_val * sqrt(b_beta / g_sq)
             end if
          else
             ! SMAGORINSKY par défaut (+ amortissement de Van Driest optionnel)
             f_w = 1.0_dp
             if (trim(cfg%turbulence%wall_damping) == "VAN_DRIEST") then
                xc     = x_center(mesh, i)
                d_wall = 1.0e10_dp
                if (cfg%bc_left%btype   == BC_DIRICHLET) d_wall = min(d_wall, xc)
                if (cfg%bc_right%btype  == BC_DIRICHLET) d_wall = min(d_wall, mesh%lx - xc)
                if (cfg%bc_bottom%btype == BC_DIRICHLET) d_wall = min(d_wall, yc)
                if (cfg%bc_top%btype    == BC_DIRICHLET) d_wall = min(d_wall, mesh%ly - yc)
                if (allocated(cfg%obstacles) .and. size(cfg%obstacles) > 0) then
                   do ko = 1, size(cfg%obstacles)
                      if (cfg%obstacles(ko)%obs_type == OBS_SINUS .and. &
                          (xc < cfg%obstacles(ko)%x0 - 1.0e-9_dp .or. xc > cfg%obstacles(ko)%x1 + 1.0e-9_dp)) cycle
                      dist = point_obstacle_distance(xc, yc, cfg%obstacles(ko)%obs_type, cfg%obstacles(ko)%x0, &
                                                     cfg%obstacles(ko)%y0, cfg%obstacles(ko)%x1, cfg%obstacles(ko)%y1, &
                                                     cfg%obstacles(ko)%xc, cfg%obstacles(ko)%yc, cfg%obstacles(ko)%radius, &
                                                     cfg%obstacles(ko)%amplitude, cfg%obstacles(ko)%wavelength, &
                                                     cfg%obstacles(ko)%phase)
                      if (dist > 0.0_dp) d_wall = min(d_wall, dist)
                   end do
                else if (cfg%obs_enabled) then
                   if (.not. (cfg%obs_type == OBS_SINUS .and. &
                       (xc < cfg%obs_x0 - 1.0e-9_dp .or. xc > cfg%obs_x1 + 1.0e-9_dp))) then
                      dist = point_obstacle_distance(xc, yc, cfg%obs_type, cfg%obs_x0, cfg%obs_y0, &
                                                     cfg%obs_x1, cfg%obs_y1, cfg%obs_xc, cfg%obs_yc, cfg%obs_radius)
                      if (dist > 0.0_dp) d_wall = min(d_wall, dist)
                   end if
                end if
                if (d_wall < 1.0e9_dp) then
                   nu_lam     = max(1.0e-15_dp, cfg%mu1 / rho_c)
                   u_star_eff = merge(cfg%turbulence%u_star, sqrt(nu_lam * s_mag), cfg%turbulence%u_star > 0.0_dp)
                   y_plus     = d_wall * u_star_eff / nu_lam
                   f_w        = 1.0_dp - exp(-y_plus / 26.0_dp)
                end if
             end if
             nu_t = cs_d2 * (f_w * f_w) * s_mag
          end if

          if (cfg%turbulence%buoyancy_damping .and. cfg%sediment%enabled .and. allocated(fields%S)) then
             block
               logical :: has_bot_s, has_top_s
               has_bot_s = (j > 1 .or. .not. mesh%is_boundary_bottom)
               has_top_s = (j < ny .or. .not. mesh%is_boundary_top)
               dS_dy = 0.0_dp
               if (has_bot_s .and. has_top_s) then
                  dS_dy = (fields%S(i, j + 1) - fields%S(i, j - 1)) / (2.0_dp * dy)
               else if (has_top_s) then
                  dS_dy = (fields%S(i, j + 1) - fields%S(i, j)) / dy
               else if (has_bot_s) then
                  dS_dy = (fields%S(i, j) - fields%S(i, j - 1)) / dy
               end if
             end block
             ri_g = (abs(cfg%gy) * b_s_mix * (-dS_dy)) / (2.0_dp * s_ij_sq + 1.0e-12_dp)
             nu_t = nu_t * ((1.0_dp + 10.0_dp * max(0.0_dp, ri_g)) ** (-0.25_dp))
          end if

          if (cfg%biofilm%enabled .and. allocated(fields%eps_f)) then
             nu_t = nu_t * biofilm_les_factor(fields%eps_f(i, j), cfg%biofilm)
          end if

          fields%mu_t(i, j) = max(0.0_dp, rho_c * nu_t)
       end do
    end do

    call sync_cell_scalar(mesh, fields%mu_t)
    if (mesh%is_boundary_left)   fields%mu_t(0, :)    = fields%mu_t(1, :)
    if (mesh%is_boundary_right)  fields%mu_t(nx+1, :) = fields%mu_t(nx, :)
    if (mesh%is_boundary_bottom) fields%mu_t(:, 0)    = fields%mu_t(:, 1)
    if (mesh%is_boundary_top)    fields%mu_t(:, ny+1) = fields%mu_t(:, ny)

    do j = 1, ny + 1
       do i = 1, nx + 1
          mt_sw = fields%mu_t(i - 1, j - 1)
          mt_se = fields%mu_t(i,     j - 1)
          mt_nw = fields%mu_t(i - 1, j)
          mt_ne = fields%mu_t(i,     j)
          fields%mu_t_node(i, j) = 0.25_dp * (mt_sw + mt_se + mt_nw + mt_ne)
       end do
    end do
  end subroutine update_turbulence_viscosity

  ! [Procédure/Module] subroutine init_biofilm_fields (Palier B1 : Biofilm poreux DBS)
  subroutine init_biofilm_fields(fields, mesh, cfg)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t),     intent(in)    :: mesh
    type(config_t),      intent(in)    :: cfg

    integer  :: i, j, nx, ny, ko
    real(dp) :: eps0, b0, delta, xc, yc, b_val, blend, dxp, dyp, d_bed, d_obs

    if (.not. cfg%biofilm%enabled) return

    nx = mesh%nx_local
    ny = mesh%ny_local
    if (.not. allocated(fields%B))     allocate(fields%B(0:nx+1, 0:ny+1))
    if (.not. allocated(fields%eps_f)) allocate(fields%eps_f(0:nx+1, 0:ny+1))
    if (.not. allocated(fields%inv_K)) allocate(fields%inv_K(0:nx+1, 0:ny+1))
    fields%B     = 0.0_dp
    fields%eps_f = 1.0_dp
    fields%inv_K = 0.0_dp

    eps0  = min(1.0_dp, max(cfg%biofilm%eps_min, cfg%biofilm%ic_eps0))
    b0    = cfg%biofilm%rho_bio * (1.0_dp - eps0)
    delta = max(1.0e-9_dp, cfg%biofilm%ic_smooth_delta)

    do j = 1, ny
       yc = y_center(mesh, j)
       do i = 1, nx
          if (allocated(fields%solid_mask)) then
             if (fields%solid_mask(i, j) /= 0) cycle
          end if
          if (cfg%enable_two_phase .and. fields%C(i, j) < 0.5_dp) cycle

          xc = x_center(mesh, i)
          b_val = 0.0_dp
          if (trim(cfg%biofilm%ic_type) == "BOX") then
             if (xc >= cfg%biofilm%ic_x0 - 1.0e-9_dp .and. xc <= cfg%biofilm%ic_x1 + 1.0e-9_dp .and. &
                 yc >= cfg%biofilm%ic_y0 - 1.0e-9_dp .and. yc <= cfg%biofilm%ic_y1 + 1.0e-9_dp) then
                b_val = b0
             end if
          else if (trim(cfg%biofilm%ic_type) == "SMOOTH_BOX") then
             if (xc >= cfg%biofilm%ic_x0 - 1.0e-9_dp .and. xc <= cfg%biofilm%ic_x1 + 1.0e-9_dp .and. &
                 yc >= cfg%biofilm%ic_y0 - 1.0e-9_dp) then
                blend = 0.5_dp * (1.0_dp - tanh((yc - cfg%biofilm%ic_y1) / delta))
                b_val = b0 * blend
             end if
          else if (trim(cfg%biofilm%ic_type) == "DISK") then
             dxp = xc - cfg%biofilm%ic_xc
             dyp = yc - cfg%biofilm%ic_yc
             if (dxp * dxp + dyp * dyp <= cfg%biofilm%ic_radius**2) b_val = b0
          else if (trim(cfg%biofilm%ic_type) == "CONFORMAL_BED") then
             d_bed = yc
             if (allocated(cfg%obstacles) .and. size(cfg%obstacles) > 0) then
                do ko = 1, size(cfg%obstacles)
                   d_obs = point_obstacle_distance(xc, yc, cfg%obstacles(ko)%obs_type, cfg%obstacles(ko)%x0, &
                                                   cfg%obstacles(ko)%y0, cfg%obstacles(ko)%x1, cfg%obstacles(ko)%y1, &
                                                   cfg%obstacles(ko)%xc, cfg%obstacles(ko)%yc, cfg%obstacles(ko)%radius, &
                                                   cfg%obstacles(ko)%amplitude, cfg%obstacles(ko)%wavelength, &
                                                   cfg%obstacles(ko)%phase)
                   d_bed = min(d_bed, d_obs)
                end do
             else if (cfg%obs_enabled) then
                d_obs = point_obstacle_distance(xc, yc, cfg%obs_type, cfg%obs_x0, cfg%obs_y0, &
                                                cfg%obs_x1, cfg%obs_y1, cfg%obs_xc, cfg%obs_yc, cfg%obs_radius)
                d_bed = min(d_bed, d_obs)
             end if
             if (d_bed >= 0.0_dp .and. d_bed <= cfg%biofilm%ic_layer_thickness + 1.0e-9_dp) then
                b_val = b0
             end if
          end if
          fields%B(i, j) = b_val
       end do
    end do

    call update_biofilm_porous_fields(fields, mesh, cfg)
  end subroutine init_biofilm_fields

  ! [Procédure/Module] subroutine update_biofilm_porous_fields (Palier B1 : Kozeny-Carman & halos MPI)
  subroutine update_biofilm_porous_fields(fields, mesh, cfg)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t),     intent(in)    :: mesh
    type(config_t),      intent(in)    :: cfg

    integer  :: i, j, nx, ny
    real(dp) :: inv_rho_bio, b_val, eps_val

    if (.not. cfg%biofilm%enabled .or. .not. allocated(fields%B)) return

    nx = mesh%nx_local
    ny = mesh%ny_local
    inv_rho_bio = 1.0_dp / max(1.0e-12_dp, cfg%biofilm%rho_bio)

    do j = 1, ny
       do i = 1, nx
          if (allocated(fields%solid_mask)) then
             if (fields%solid_mask(i, j) /= 0) then
                fields%B(i, j)     = 0.0_dp
                fields%eps_f(i, j) = 1.0_dp
                fields%inv_K(i, j) = 0.0_dp
                cycle
             end if
          end if
          b_val   = max(0.0_dp, fields%B(i, j))
          eps_val = min(1.0_dp, max(cfg%biofilm%eps_min, 1.0_dp - b_val * inv_rho_bio))
          fields%B(i, j)     = b_val
          fields%eps_f(i, j) = eps_val
          fields%inv_K(i, j) = kozeny_carman_inv_k(b_val, eps_val, cfg%biofilm)
       end do
    end do

    call sync_biofilm_neumann(fields%B)
    call sync_biofilm_neumann(fields%eps_f)
    call sync_biofilm_neumann(fields%inv_K)

  contains

    subroutine sync_biofilm_neumann(arr)
      real(dp), intent(inout) :: arr(0:nx+1, 0:ny+1)
      call sync_cell_scalar(mesh, arr)
      if (mesh%is_boundary_left)   arr(0, :)    = arr(1, :)
      if (mesh%is_boundary_right)  arr(nx+1, :) = arr(nx, :)
      if (mesh%is_boundary_bottom) arr(:, 0)    = arr(:, 1)
      if (mesh%is_boundary_top)    arr(:, ny+1) = arr(:, ny)
    end subroutine sync_biofilm_neumann

  end subroutine update_biofilm_porous_fields

  subroutine compute_cell_vel_grad(mesh, fields, i, j, dx, dy, g11, g22, g12, g21, s_ij_sq, s_mag)
    type(mesh_2d_t),     intent(in)  :: mesh
    type(flow_fields_t), intent(in)  :: fields
    integer,             intent(in)  :: i, j
    real(dp),            intent(in)  :: dx, dy
    real(dp),            intent(out) :: g11, g22, g12, g21, s_ij_sq, s_mag
    integer  :: di, dj, in_n, jn_n
    real(dp) :: g12_sum, g21_sum, s12

    g11 = (fields%u(i + 1, j) - fields%u(i, j)) / dx
    g22 = (fields%v(i, j + 1) - fields%v(i, j)) / dy
    g12_sum = 0.0_dp
    g21_sum = 0.0_dp
    do dj = 0, 1
       do di = 0, 1
          in_n = i + di
          jn_n = j + dj
          g12_sum = g12_sum + (fields%u(in_n, jn_n) - fields%u(in_n, jn_n - 1)) / dy
          g21_sum = g21_sum + (fields%v(in_n, jn_n) - fields%v(in_n - 1, jn_n)) / dx
       end do
    end do
    g12     = 0.25_dp * g12_sum
    g21     = 0.25_dp * g21_sum
    s12     = 0.5_dp * (g12 + g21)
    s_ij_sq = g11 * g11 + g22 * g22 + 2.0_dp * s12 * s12
    s_mag   = sqrt(2.0_dp * s_ij_sq)
  end subroutine compute_cell_vel_grad

  ! [Procédure/Module] subroutine step_biofilm_growth (Palier B2 : Monod, croissance/erosion, FCT 1/8)
  subroutine step_biofilm_growth(fields, mesh, cfg, dt_bio, bio_changed)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t),     intent(in)    :: mesh
    type(config_t),      intent(in)    :: cfg
    real(dp),            intent(in)    :: dt_bio
    logical,             intent(out)   :: bio_changed

    integer  :: i, j, nx, ny, di, dj, ni, nj, pass_id, n_passes, n_elig
    real(dp) :: dx, dy, dvol, loc_sub_rate, phi_pos, lam
    real(dp) :: b_max, b_surf_thresh, c_log, loc_det_mass, loc_slough_mass, loc_max_sigma_vm
    real(dp) :: b_old, uc, du, mu_tot, tau_w, sigma_vm, r_slough, r_tot, dm_att
    real(dp) :: g11, g22, g12, g21, s_ij_sq, s_mag, g_monod, denom, shear_inh, g_net, r_det
    real(dp) :: exponent, b_new, dm, loc_excess, glob_excess, ex, cap_sum, cap, move_amt, share
    logical  :: use_log_bottom, has_att, is_surface, has_anchor, slough_active
    real(dp), allocatable :: B_work(:, :), delta_recv(:, :)

    bio_changed = .false.
    slough_active = (cfg%biofilm%k_slough > 0.0_dp .and. cfg%biofilm%sigma_vm_crit > 0.0_dp)
    if ((.not. cfg%biofilm%enabled) .or. (.not. allocated(fields%B))) return
    if ((.not. cfg%biofilm%reaction_enabled) .and. (.not. cfg%biofilm%growth_enabled) .and. (.not. slough_active)) return

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy
    dvol = dx * dy

    if (cfg%biofilm%reaction_enabled .and. allocated(fields%phi)) then
       loc_sub_rate = 0.0_dp
       do j = 1, ny
          do i = 1, nx
             if (allocated(fields%solid_mask)) then
                if (fields%solid_mask(i, j) /= 0) cycle
             end if
             if (cfg%enable_two_phase .and. fields%C(i, j) < 0.5_dp) cycle
             phi_pos = max(0.0_dp, fields%phi(i, j))
             lam = monod_consumption_coeff(phi_pos, fields%B(i, j), cfg%biofilm)
             loc_sub_rate = loc_sub_rate + lam * phi_pos * dvol
          end do
       end do
       fields%biofilm_substrate_rate = global_sum(mesh, loc_sub_rate)
    else
       fields%biofilm_substrate_rate = 0.0_dp
    end if

    if ((.not. cfg%biofilm%growth_enabled .and. (.not. slough_active)) .or. dt_bio <= 0.0_dp) then
       fields%biofilm_detached_mass = 0.0_dp
       fields%biofilm_sloughed_mass = 0.0_dp
       fields%biofilm_max_sigma_vm  = 0.0_dp
       return
    end if

    call sync_u(mesh, fields%u)
    call sync_v(mesh, fields%v)
    call apply_velocity_bc(fields, mesh, cfg, .false.)
    call sync_cell_scalar(mesh, fields%B)
    if (allocated(fields%phi)) call sync_cell_scalar(mesh, fields%phi)
    if (allocated(fields%S))   call sync_cell_scalar(mesh, fields%S)

    b_max = max(1.0e-12_dp, cfg%biofilm%rho_bio * max(0.0_dp, 1.0_dp - cfg%biofilm%eps_min))
    b_surf_thresh = 0.05_dp * b_max
    use_log_bottom = (cfg%turbulence%enabled .and. trim(cfg%turbulence%wall_stress_model) == "LOG_LAW" .and. &
                      cfg%turbulence%roughness_ks > 0.0_dp)
    c_log = merge(nikuradse_log_coeff(dy, cfg%turbulence%roughness_ks), 0.0_dp, use_log_bottom)

    allocate(B_work(0:nx+1, 0:ny+1), delta_recv(0:nx+1, 0:ny+1))
    B_work = fields%B
    loc_det_mass = 0.0_dp
    loc_slough_mass = 0.0_dp
    loc_max_sigma_vm = 0.0_dp

    do j = 1, ny
       do i = 1, nx
          if (allocated(fields%solid_mask)) then
             if (fields%solid_mask(i, j) /= 0) then
                B_work(i, j) = 0.0_dp
                cycle
             end if
          end if
          if (cfg%enable_two_phase .and. fields%C(i, j) < 0.5_dp) then
             B_work(i, j) = 0.0_dp
             cycle
          end if

          b_old = max(0.0_dp, fields%B(i, j))
          has_att = .false.
          if (cfg%biofilm%growth_enabled .and. cfg%biofilm%k_att > 0.0_dp .and. allocated(fields%S)) then
             if (fields%S(i, j) > 1.0e-15_dp) has_att = .true.
          end if
          if (b_old <= 1.0e-15_dp .and. (.not. has_att)) cycle

          call compute_cell_vel_grad(mesh, fields, i, j, dx, dy, g11, g22, g12, g21, s_ij_sq, s_mag)
          mu_tot = max(1.0e-12_dp, fields%mu(i, j))
          tau_w = mu_tot * s_mag
          if (use_log_bottom .and. j == 1 .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_DIRICHLET) then
             uc = 0.5_dp * (fields%u(i, 1) + fields%u(i + 1, 1))
             du = abs(uc - cfg%bc_bottom%u)
             tau_w = max(tau_w, fields%rho(i, j) * c_log * du * du)
          end if

          sigma_vm = 0.0_dp
          if (b_old > 1.0e-15_dp) then
             sigma_vm = eval_von_mises_stress_2d(mu_tot, g11, g22, g12, g21)
             loc_max_sigma_vm = max(loc_max_sigma_vm, sigma_vm)
          end if

          g_net = 0.0_dp
          if (cfg%biofilm%growth_enabled) then
             g_monod = max(0.0_dp, cfg%biofilm%mu_max)
             if (allocated(fields%phi) .and. cfg%biofilm%reaction_enabled) then
                phi_pos = max(0.0_dp, fields%phi(i, j))
                denom = cfg%biofilm%Ks + phi_pos
                g_monod = merge(g_monod * phi_pos / denom, 0.0_dp, denom > 1.0e-30_dp)
             end if
             shear_inh = merge(1.0_dp / (1.0_dp + tau_w / cfg%biofilm%tau_in), 1.0_dp, cfg%biofilm%tau_in > 0.0_dp)
             g_net = (g_monod - max(0.0_dp, cfg%biofilm%kd)) * shear_inh
          end if

          r_det = 0.0_dp
          if (cfg%biofilm%growth_enabled .and. cfg%biofilm%k_det > 0.0_dp .and. cfg%biofilm%tau_ce_bio > 0.0_dp .and. &
              tau_w > cfg%biofilm%tau_ce_bio .and. b_old > 1.0e-15_dp) then
             is_surface = .false.
             outer_surf: do dj = -1, 1
                do di = -1, 1
                   if (di == 0 .and. dj == 0) cycle
                   if (is_fluid_cell_bio(i + di, j + dj)) then
                      if (fields%B(i + di, j + dj) < b_surf_thresh) then
                         is_surface = .true.
                         exit outer_surf
                      end if
                   end if
                end do
             end do outer_surf
             if (is_surface) r_det = cfg%biofilm%k_det * (tau_w / cfg%biofilm%tau_ce_bio - 1.0_dp)
          end if

          r_slough = 0.0_dp
          if (slough_active .and. sigma_vm > cfg%biofilm%sigma_vm_crit .and. b_old > 1.0e-15_dp) then
             r_slough = cfg%biofilm%k_slough * (sigma_vm / cfg%biofilm%sigma_vm_crit - 1.0_dp)
          end if
          r_tot = r_det + r_slough

          exponent = max(-50.0_dp, min(50.0_dp, (g_net - r_tot) * dt_bio))
          b_new = b_old * exp(exponent)
          if (has_att) then
             has_anchor = (j == 1 .and. mesh%is_boundary_bottom)
             if (.not. has_anchor) then
                outer_att: do dj = -1, 1
                   do di = -1, 1
                      ni = i + di; nj = j + dj
                      if (ni < 0 .or. ni > nx + 1 .or. nj < 0 .or. nj > ny + 1) cycle
                      if (allocated(fields%solid_mask)) then
                         if (fields%solid_mask(ni, nj) /= 0) then
                            has_anchor = .true.; exit outer_att
                         end if
                      end if
                      if (fields%B(ni, nj) > 1.0e-9_dp) then
                         has_anchor = .true.; exit outer_att
                      end if
                   end do
                end do outer_att
             end if
             if (has_anchor) then
                dm_att = min(dt_bio * cfg%biofilm%k_att * max(0.0_dp, fields%S(i, j)), &
                             max(0.0_dp, fields%S(i, j)) * max(1.0_dp, cfg%biofilm%rho_bio))
                b_new = b_new + dm_att
                if (cfg%biofilm%couple_detachment_to_sediment .and. cfg%sediment%enabled .and. allocated(fields%S)) then
                   fields%S(i, j) = max(0.0_dp, fields%S(i, j) - dm_att / max(1.0_dp, cfg%biofilm%rho_bio))
                end if
             end if
          end if
          B_work(i, j) = max(0.0_dp, b_new)

          if (r_tot > 0.0_dp) then
             dm = b_old * (1.0_dp - exp(-min(50.0_dp, r_tot * dt_bio)))
             loc_det_mass = loc_det_mass + dm * dvol
             if (r_slough > 0.0_dp) then
                loc_slough_mass = loc_slough_mass + dm * (r_slough / r_tot) * dvol
             end if
             if (cfg%biofilm%couple_detachment_to_sediment .and. cfg%sediment%enabled .and. allocated(fields%S)) then
                fields%S(i, j) = max(0.0_dp, fields%S(i, j) + dm / max(1.0_dp, cfg%biofilm%rho_bio))
             end if
          end if
       end do
    end do

    ! Redistribution conservative FCT / Jacobi 1/8 pour garantir B <= B_max
    n_passes = max(1, cfg%biofilm%fct_max_passes)
    do pass_id = 1, n_passes
       loc_excess = 0.0_dp
       do j = 1, ny
          do i = 1, nx
             loc_excess = max(loc_excess, B_work(i, j) - b_max)
          end do
       end do
       glob_excess = global_max(mesh, loc_excess)
       if (glob_excess <= 1.0e-13_dp * b_max) exit

       call sync_cell_scalar(mesh, B_work)
       delta_recv = 0.0_dp

       do j = 1, ny
          do i = 1, nx
             ex = B_work(i, j) - b_max
             if (ex <= 1.0e-15_dp * b_max) cycle

             n_elig = 0
             cap_sum = 0.0_dp
             do dj = -1, 1
                do di = -1, 1
                   if (di == 0 .and. dj == 0) cycle
                   ni = i + di; nj = j + dj
                   if (.not. is_fluid_cell_bio(ni, nj)) cycle
                   n_elig = n_elig + 1
                   cap_sum = cap_sum + max(0.0_dp, b_max - B_work(ni, nj))
                end do
             end do

             if (cap_sum > 1.0e-30_dp) then
                move_amt = min(ex, cap_sum)
                delta_recv(i, j) = delta_recv(i, j) - move_amt
                do dj = -1, 1
                   do di = -1, 1
                      if (di == 0 .and. dj == 0) cycle
                      ni = i + di; nj = j + dj
                      if (.not. is_fluid_cell_bio(ni, nj)) cycle
                      cap = max(0.0_dp, b_max - B_work(ni, nj))
                      if (cap > 0.0_dp) delta_recv(ni, nj) = delta_recv(ni, nj) + move_amt * (cap / cap_sum)
                   end do
                end do
             else if (n_elig > 0) then
                move_amt = ex * (real(n_elig, dp) / real(n_elig + 1, dp))
                delta_recv(i, j) = delta_recv(i, j) - move_amt
                share = move_amt / real(n_elig, dp)
                do dj = -1, 1
                   do di = -1, 1
                      if (di == 0 .and. dj == 0) cycle
                      ni = i + di; nj = j + dj
                      if (.not. is_fluid_cell_bio(ni, nj)) cycle
                      delta_recv(ni, nj) = delta_recv(ni, nj) + share
                   end do
                end do
             end if
          end do
       end do

       call accumulate_cell_halo(mesh, delta_recv)
       do j = 1, ny
          do i = 1, nx
             B_work(i, j) = max(0.0_dp, B_work(i, j) + delta_recv(i, j))
          end do
       end do
    end do

    fields%B = B_work
    deallocate(B_work, delta_recv)
    call update_biofilm_porous_fields(fields, mesh, cfg)
    fields%biofilm_detached_mass = global_sum(mesh, loc_det_mass)
    fields%biofilm_sloughed_mass = global_sum(mesh, loc_slough_mass)
    fields%biofilm_max_sigma_vm  = global_max(mesh, loc_max_sigma_vm)
    if (cfg%biofilm%couple_detachment_to_sediment .and. cfg%sediment%enabled .and. allocated(fields%S)) then
       call sync_cell_scalar(mesh, fields%S)
    end if
    bio_changed = .true.

  contains

    pure logical function is_fluid_cell_bio(ii, jj)
      integer, intent(in) :: ii, jj
      is_fluid_cell_bio = .false.
      if (ii < 0 .or. ii > nx + 1 .or. jj < 0 .or. jj > ny + 1) return
      if (ii == 0 .and. mesh%is_boundary_left) return
      if (ii == nx + 1 .and. mesh%is_boundary_right) return
      if (jj == 0 .and. mesh%is_boundary_bottom) return
      if (jj == ny + 1 .and. mesh%is_boundary_top) return
      if (allocated(fields%solid_mask)) then
         if (fields%solid_mask(ii, jj) /= 0) return
      end if
      if (cfg%enable_two_phase .and. fields%C(ii, jj) < 0.5_dp) return
      is_fluid_cell_bio = .true.
    end function is_fluid_cell_bio

  end subroutine step_biofilm_growth

  subroutine compute_biofilm_hydraulic_metrics(fields, mesh, cfg, re_k_max, cf_eff, n_manning_eff)
    type(flow_fields_t), intent(in)  :: fields
    type(mesh_2d_t),     intent(in)  :: mesh
    type(config_t),      intent(in)  :: cfg
    real(dp),            intent(out) :: re_k_max, cf_eff, n_manning_eff

    integer  :: nx, ny, i, j
    real(dp) :: dx, dy, dvol, c_log, c_w, uc, vc, g11, g22, g12, g21, s_ij_sq, s_mag
    real(dp) :: mu_tot, rho_c, tau_w, du, k_eff, u_tau, nu_lam
    real(dp) :: loc_rek, loc_tau_s, loc_tau_c, loc_u_s, loc_w_s
    real(dp) :: g_tau_s, g_tau_c, g_u_s, g_w_s, tau_b_mean, u_bulk, h_water, g_ref
    logical  :: use_log_bottom

    nx = mesh%nx_local; ny = mesh%ny_local
    dx = mesh%dx; dy = mesh%dy; dvol = dx * dy
    use_log_bottom = (cfg%turbulence%enabled .and. trim(cfg%turbulence%wall_stress_model) == "LOG_LAW" .and. &
                      cfg%turbulence%roughness_ks > 0.0_dp)
    c_log = merge(nikuradse_log_coeff(dy, cfg%turbulence%roughness_ks), 0.0_dp, use_log_bottom)

    loc_rek = 0.0_dp; loc_tau_s = 0.0_dp; loc_tau_c = 0.0_dp
    loc_u_s = 0.0_dp; loc_w_s = 0.0_dp

    do j = 1, ny
       do i = 1, nx
          if (allocated(fields%solid_mask)) then
             if (fields%solid_mask(i, j) /= 0) cycle
          end if
          c_w = merge(max(0.0_dp, min(1.0_dp, fields%C(i, j))), 1.0_dp, cfg%enable_two_phase)
          if (cfg%enable_two_phase .and. c_w < 0.5_dp) cycle

          uc = 0.5_dp * (fields%u(i, j) + fields%u(i + 1, j))
          vc = 0.5_dp * (fields%v(i, j) + fields%v(i, j + 1))
          loc_u_s = loc_u_s + hypot(uc, vc) * c_w * dvol
          loc_w_s = loc_w_s + c_w * dvol

          call compute_cell_vel_grad(mesh, fields, i, j, dx, dy, g11, g22, g12, g21, s_ij_sq, s_mag)
          mu_tot = max(1.0e-12_dp, fields%mu(i, j))
          rho_c  = max(1.0e-12_dp, fields%rho(i, j))
          tau_w  = mu_tot * s_mag
          if (use_log_bottom .and. j == 1 .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_DIRICHLET) then
             du = abs(uc - cfg%bc_bottom%u)
             tau_w = max(tau_w, rho_c * c_log * du * du)
          end if
          if (j == 1 .and. mesh%is_boundary_bottom) then
             loc_tau_s = loc_tau_s + tau_w
             loc_tau_c = loc_tau_c + 1.0_dp
          end if
          if (allocated(fields%B) .and. allocated(fields%eps_f) .and. allocated(fields%inv_K)) then
             if (fields%eps_f(i, j) <= 0.95_dp .and. fields%inv_K(i, j) > 1.0_dp) then
                k_eff  = 1.0_dp / fields%inv_K(i, j)
                u_tau  = sqrt(tau_w / rho_c)
                nu_lam = max(1.0e-12_dp, cfg%mu1 / rho_c)
                loc_rek = max(loc_rek, sqrt(k_eff) * u_tau / nu_lam)
             end if
          end if
       end do
    end do

    re_k_max = global_max(mesh, loc_rek)
    g_tau_s  = global_sum(mesh, loc_tau_s)
    g_tau_c  = global_sum(mesh, loc_tau_c)
    g_u_s    = global_sum(mesh, loc_u_s)
    g_w_s    = global_sum(mesh, loc_w_s)

    tau_b_mean = merge(g_tau_s / g_tau_c, 0.0_dp, g_tau_c > 0.5_dp)
    u_bulk     = merge(g_u_s / g_w_s, 0.0_dp, g_w_s > 1.0e-12_dp)
    h_water    = g_w_s / max(1.0e-12_dp, mesh%lx)
    g_ref      = max(9.81_dp, abs(cfg%gy))
    cf_eff        = (2.0_dp * tau_b_mean) / max(1.0e-12_dp, cfg%rho1 * u_bulk * u_bulk)
    n_manning_eff = sqrt(0.5_dp * max(0.0_dp, cf_eff)) * (max(1.0e-12_dp, h_water) ** (1.0_dp / 6.0_dp)) / sqrt(g_ref)
  end subroutine compute_biofilm_hydraulic_metrics

  pure real(dp) function eval_nvl_mu(c_val, mu1, mu2, nvl_mode, is_elongation)
    real(dp), intent(in) :: c_val, mu1, mu2
    integer,  intent(in) :: nvl_mode
    logical,  intent(in) :: is_elongation
    real(dp) :: c_cl, den

    c_cl = min(1.0_dp, max(0.0_dp, c_val))
    select case (nvl_mode)
    case (NVL_DISCONTINUOUS)
       if (c_cl >= 0.5_dp) then
          eval_nvl_mu = mu1
       else
          eval_nvl_mu = mu2
       end if
    case (NVL_ARITHMETIC)
       eval_nvl_mu = (1.0_dp - c_cl) * mu2 + c_cl * mu1
    case (NVL_MIXED)
       if (is_elongation) then
          eval_nvl_mu = (1.0_dp - c_cl) * mu2 + c_cl * mu1
       else
          den = c_cl * mu2 + (1.0_dp - c_cl) * mu1
          eval_nvl_mu = (mu1 * mu2) / max(1.0e-30_dp, den)
       end if
    case default
       den = c_cl * mu2 + (1.0_dp - c_cl) * mu1
       eval_nvl_mu = (mu1 * mu2) / max(1.0e-30_dp, den)
    end select
  end function eval_nvl_mu

  subroutine compute_tensorial_viscosities(fields, mesh, cfg)
    type(flow_fields_t), intent(inout) :: fields
    type(mesh_2d_t),     intent(in)    :: mesh
    type(config_t),      intent(in)    :: cfg

    integer  :: i, j, nx, ny
    real(dp) :: lam_rat, c_loc, c_mu, mu_c, mu_e, mt_loc
    logical  :: has_mut, has_mut_nd, use_cs

    if (cfg%viscous_model /= VISCOUS_TENSORIAL) return
    nx = mesh%nx_local; ny = mesh%ny_local
    call ensure_tensorial_allocated(fields, nx, ny)

    has_mut    = cfg%turbulence%enabled .and. allocated(fields%mu_t)
    has_mut_nd = cfg%turbulence%enabled .and. allocated(fields%mu_t_node)
    use_cs     = cfg%enable_two_phase .and. cfg%enable_svof_smoothing .and. allocated(fields%C_s)
    if (cfg%has_lambda_ratio) then
       lam_rat = cfg%lambda_ratio
    else if (cfg%compressible) then
       lam_rat = -2.0_dp / 3.0_dp
    else
       lam_rat = 0.0_dp
    end if

    if (cfg%enable_two_phase) then
       if (use_cs) then
          call exchange_halos_scalar(fields%C_s, mesh)
          if (mesh%is_boundary_left)   fields%C_s(0,    :) = fields%C_s(1,  :)
          if (mesh%is_boundary_right)  fields%C_s(nx+1, :) = fields%C_s(nx, :)
          if (mesh%is_boundary_bottom) fields%C_s(:,    0) = fields%C_s(:,  1)
          if (mesh%is_boundary_top)    fields%C_s(:, ny+1) = fields%C_s(:, ny)
          if (mesh%is_boundary_left  .and. mesh%is_boundary_bottom) fields%C_s(0,    0)    = fields%C_s(1,  1)
          if (mesh%is_boundary_right .and. mesh%is_boundary_bottom) fields%C_s(nx+1, 0)    = fields%C_s(nx, 1)
          if (mesh%is_boundary_left  .and. mesh%is_boundary_top)    fields%C_s(0,    ny+1) = fields%C_s(1,  ny)
          if (mesh%is_boundary_right .and. mesh%is_boundary_top)    fields%C_s(nx+1, ny+1) = fields%C_s(nx, ny)
       else
          call exchange_halos_scalar(fields%C, mesh)
          if (mesh%is_boundary_left)   fields%C(0,    :) = fields%C(1,  :)
          if (mesh%is_boundary_right)  fields%C(nx+1, :) = fields%C(nx, :)
          if (mesh%is_boundary_bottom) fields%C(:,    0) = fields%C(:,  1)
          if (mesh%is_boundary_top)    fields%C(:, ny+1) = fields%C(:, ny)
          if (mesh%is_boundary_left  .and. mesh%is_boundary_bottom) fields%C(0,    0)    = fields%C(1,  1)
          if (mesh%is_boundary_right .and. mesh%is_boundary_bottom) fields%C(nx+1, 0)    = fields%C(nx, 1)
          if (mesh%is_boundary_left  .and. mesh%is_boundary_top)    fields%C(0,    ny+1) = fields%C(1,  ny)
          if (mesh%is_boundary_right .and. mesh%is_boundary_top)    fields%C(nx+1, ny+1) = fields%C(nx, ny)
       end if

       do j = 0, ny + 1
          do i = 0, nx + 1
             if (use_cs) then
                c_loc = fields%C_s(i, j)
             else
                c_loc = fields%C(i, j)
             end if
             mt_loc = 0.0_dp
             if (has_mut) mt_loc = fields%mu_t(i, j)
             mu_c = eval_nvl_mu(c_loc, cfg%mu1, cfg%mu2, cfg%tensorial_nvl, .true.) + mt_loc
             fields%kappa_v(i, j)  = cfg%kappa_ratio * mu_c
             fields%lambda_v(i, j) = lam_rat * mu_c
          end do
       end do

       do j = 1, ny + 1
          do i = 1, nx + 1
             if (use_cs) then
                c_mu = 0.25_dp * (fields%C_s(i-1, j-1) + fields%C_s(i, j-1) + &
                                  fields%C_s(i-1, j)   + fields%C_s(i, j))
             else
                c_mu = 0.25_dp * (fields%C(i-1, j-1) + fields%C(i, j-1) + &
                                  fields%C(i-1, j)   + fields%C(i, j))
             end if
             mt_loc = 0.0_dp
             if (has_mut_nd) mt_loc = fields%mu_t_node(i, j)
             mu_e = eval_nvl_mu(c_mu, cfg%mu1, cfg%mu2, cfg%tensorial_nvl, .false.) + mt_loc
             fields%zeta_node(i, j) = cfg%zeta_ratio * mu_e
             fields%eta_node(i, j)  = cfg%eta_ratio  * mu_e
          end do
       end do
    else
       fields%kappa_v   = cfg%kappa_ratio * fields%mu
       fields%lambda_v  = lam_rat * fields%mu
       fields%zeta_node = cfg%zeta_ratio * fields%mu_node
       fields%eta_node  = cfg%eta_ratio  * fields%mu_node
    end if
  end subroutine compute_tensorial_viscosities

end module module_interface_vof
