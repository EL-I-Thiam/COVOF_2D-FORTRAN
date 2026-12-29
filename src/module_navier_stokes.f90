!===============================================================================
! Module: module_navier_stokes
! Description: Solveur Navier-Stokes 2D incompressible diphasique et thermique
!              selon l'architecture Fortran 2018 de COVOF 2D.
!              - Discrétisation spatiale MAC décalée (Harlow & Welch 1965)
!              - Couplage Vitesse-Pression par Lagrangien Augmenté (Fortin & Glowinski)
!              - Algorithme d'Uzawa pour la pression
!              - Viscosités harmonique aux nœuds et arithmétique aux mailles
!              - Équation de l'énergie thermique couplée (Boussinesq)
!              - Pénalisation volumique d'obstacles (Brinkman)
!===============================================================================
module module_navier_stokes
  use module_precision, only: dp, ip
  use module_constants
  use module_config, only: config_t
  use module_mesh
  use module_fields
  use module_mpi_comm
  use module_eos, only: eos_compute_temperature, eos_compute_beta_thermal
  use module_multigrid_2d, only: mg_2d_t, mg_init_2d, mg_update_operator_2d, mg_destroy_2d
  implicit none
  private

  public :: navier_stokes_t
  public :: is_u_face_in_obstacle, is_v_face_in_obstacle
  public :: get_u_obstacle_perm, get_v_obstacle_perm
  public :: get_cell_brinkman_inv_perm, get_u_brinkman_coeff, get_v_brinkman_coeff
  public :: apply_Fuv_2d, apply_Np_2d

  type :: navier_stokes_t
    ! Déclaration de variable locale / paramètre de calcul
    integer :: n_owned_u = 0
    ! Déclaration de variable locale / paramètre de calcul
    integer :: n_owned_v = 0
    ! Déclaration de variable locale / paramètre de calcul
    integer :: n_owned_p = 0
    ! Déclaration de variable locale / paramètre de calcul
    integer :: n_owned_total = 0

    ! Diagonales précalculées pour le préconditionneur Jacobi
    real(dp), allocatable :: diag_u(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: diag_v(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: diag_p(:)

    ! Complément de Schur 5-points pour le préconditionneur par blocs triangulaires (M. El Ouafa 2022/2023)
    real(dp), allocatable :: schur_aE(:, :)
    real(dp), allocatable :: schur_aW(:, :)
    real(dp), allocatable :: schur_aN(:, :)
    real(dp), allocatable :: schur_aS(:, :)
    real(dp), allocatable :: schur_aP(:, :)

    ! Stencils 5-points pour blocs vitesse Fu et Fv (M. El Ouafa 2022/2023)
    real(dp), allocatable :: u_aE(:), u_aW(:), u_aN(:), u_aS(:), u_aP(:)
    real(dp), allocatable :: v_aE(:), v_aW(:), v_aN(:), v_aS(:), v_aP(:)

    ! Opérateur PCD A_p^(1/rho) (El Ouafa C&F 2023 Éq. 20) et buffers Multigrille 2D
    real(dp), allocatable :: pcd_aE(:, :), pcd_aW(:, :), pcd_aN(:, :), pcd_aS(:, :), pcd_aP(:, :)
    real(dp), allocatable :: mg_aE(:, :),  mg_aW(:, :),  mg_aN(:, :),  mg_aS(:, :),  mg_aP(:, :)
    type(mg_2d_t)         :: schur_mg, pcd_mg, u_mg, v_mg
    real(dp), allocatable :: u_ilu_inv(:), v_ilu_inv(:), schur_ilu_inv(:)
  contains
    ! Affectation et calcul numérique
    procedure :: init => ns_init
    ! Affectation et calcul numérique
    procedure :: pack_vector => ns_pack_vector
    ! Affectation et calcul numérique
    procedure :: unpack_vector => ns_unpack_vector
    ! Affectation et calcul numérique
    procedure :: apply_system_matrix => ns_apply_system_matrix
    ! Affectation et calcul numérique
    procedure :: assemble_rhs => ns_assemble_rhs
    procedure :: compute_adaptative_r_al => ns_compute_adaptative_r_al
    ! Évaluation de la norme du résidu ou de l'erreur numérique
    procedure :: update_pressure_al => ns_update_pressure_al
    ! Affectation et calcul numérique
    procedure :: assemble_preconditioner_blocks => ns_assemble_preconditioner_blocks
    ! Affectation et calcul numérique
    procedure :: solve_energy => ns_solve_energy
    procedure :: advect_ssp_rk3_momentum => ns_advect_ssp_rk3_momentum
    procedure :: solve_total_energy => ns_solve_total_energy
    ! Affectation et calcul numérique
    procedure :: compute_mean_nusselt_hot_wall => ns_compute_mean_nusselt_hot_wall
  end type navier_stokes_t

contains

  !-----------------------------------------------------------------------------
  ! Interrogation uniforme des obstacles Brinkman en (x, y)
  !-----------------------------------------------------------------------------
  pure subroutine query_obstacle_at_point(cfg, x, y, in_obs, perm)
    type(config_t), intent(in)  :: cfg
    real(dp),       intent(in)  :: x, y
    logical,        intent(out) :: in_obs
    real(dp),       intent(out) :: perm
    integer :: ko

    in_obs = .false.
    perm = 0.0_dp
    if (allocated(cfg%obstacles) .and. size(cfg%obstacles) > 0) then
       do ko = 1, size(cfg%obstacles)
          if (is_in_obstacle(x, y, cfg%obstacles(ko)%obs_type, cfg%obstacles(ko)%x0, &
                             cfg%obstacles(ko)%y0, cfg%obstacles(ko)%x1, cfg%obstacles(ko)%y1, &
                             cfg%obstacles(ko)%xc, cfg%obstacles(ko)%yc, cfg%obstacles(ko)%radius, &
                             cfg%obstacles(ko)%amplitude, cfg%obstacles(ko)%wavelength, &
                             cfg%obstacles(ko)%phase)) then
             in_obs = .true.
             perm = cfg%obstacles(ko)%permeability
             return
          end if
       end do
       return
    end if
    if (.not. cfg%obs_enabled) return
    if (is_in_obstacle(x, y, cfg%obs_type, cfg%obs_x0, cfg%obs_y0, &
                       cfg%obs_x1, cfg%obs_y1, cfg%obs_xc, cfg%obs_yc, cfg%obs_radius)) then
       in_obs = .true.
       perm = cfg%obs_perm
    end if
  end subroutine query_obstacle_at_point

  !-----------------------------------------------------------------------------
  ! Détection si une face de vitesse normale u(i, j) est dans un obstacle solide
  !-----------------------------------------------------------------------------
  pure function is_u_face_in_obstacle(mesh, cfg, i, j) result(in_obs)
    type(mesh_2d_t), intent(in)   :: mesh
    type(config_t), intent(in)    :: cfg
    integer, intent(in)           :: i, j
    logical                       :: in_obs
    real(dp) :: perm_dummy

    call query_obstacle_at_point(cfg, x_face(mesh, i), y_center(mesh, j), in_obs, perm_dummy)
  end function is_u_face_in_obstacle

  !-----------------------------------------------------------------------------
  ! Perméabilité de Darcy-Brinkman associée à une face u(i, j)
  !-----------------------------------------------------------------------------
  pure function get_u_obstacle_perm(mesh, cfg, i, j) result(perm)
    type(mesh_2d_t), intent(in) :: mesh
    type(config_t), intent(in)  :: cfg
    integer, intent(in)         :: i, j
    real(dp)                    :: perm
    logical :: in_obs

    call query_obstacle_at_point(cfg, x_face(mesh, i), y_center(mesh, j), in_obs, perm)
  end function get_u_obstacle_perm

  !-----------------------------------------------------------------------------
  ! Détection si une face de vitesse normale v(i, j) est dans un obstacle solide
  !-----------------------------------------------------------------------------
  pure function is_v_face_in_obstacle(mesh, cfg, i, j) result(in_obs)
    type(mesh_2d_t), intent(in)   :: mesh
    type(config_t), intent(in)    :: cfg
    integer, intent(in)           :: i, j
    logical                       :: in_obs
    real(dp) :: perm_dummy

    call query_obstacle_at_point(cfg, x_center(mesh, i), y_face(mesh, j), in_obs, perm_dummy)
  end function is_v_face_in_obstacle

  !-----------------------------------------------------------------------------
  ! Perméabilité de Darcy-Brinkman associée à une face v(i, j)
  !-----------------------------------------------------------------------------
  pure function get_v_obstacle_perm(mesh, cfg, i, j) result(perm)
    type(mesh_2d_t), intent(in) :: mesh
    type(config_t), intent(in)  :: cfg
    integer, intent(in)         :: i, j
    real(dp)                    :: perm
    logical :: in_obs

    call query_obstacle_at_point(cfg, x_center(mesh, i), y_face(mesh, j), in_obs, perm)
  end function get_v_obstacle_perm

  pure real(dp) function get_cell_brinkman_inv_perm(mesh, cfg, fields, i, j)
    type(mesh_2d_t),     intent(in) :: mesh
    type(config_t),      intent(in) :: cfg
    type(flow_fields_t), intent(in) :: fields
    integer,             intent(in) :: i, j
    real(dp) :: inv_k, perm_cell
    logical  :: in_cell_obs

    inv_k = 0.0_dp
    if (cfg%obs_enabled .or. (allocated(cfg%obstacles) .and. size(cfg%obstacles) > 0)) then
       call query_obstacle_at_point(cfg, x_center(mesh, i), y_center(mesh, j), in_cell_obs, perm_cell)
       if (in_cell_obs .and. perm_cell > 1.0e-12_dp) inv_k = 1.0_dp / perm_cell
    end if
    if (cfg%biofilm%enabled .and. allocated(fields%inv_K)) then
       inv_k = inv_k + fields%inv_K(i, j)
    end if
    get_cell_brinkman_inv_perm = inv_k
  end function get_cell_brinkman_inv_perm

  pure real(dp) function get_u_brinkman_coeff(mesh, cfg, fields, i, j, dvol)
    type(mesh_2d_t),     intent(in) :: mesh
    type(config_t),      intent(in) :: cfg
    type(flow_fields_t), intent(in) :: fields
    integer,             intent(in) :: i, j
    real(dp),            intent(in) :: dvol
    real(dp) :: inv_k, perm_obs, mu_lam

    inv_k = 0.0_dp
    if (is_u_face_in_obstacle(mesh, cfg, i, j)) then
       perm_obs = get_u_obstacle_perm(mesh, cfg, i, j)
       if (perm_obs > 1.0e-12_dp) inv_k = 1.0_dp / perm_obs
    end if
    if (cfg%biofilm%enabled .and. allocated(fields%inv_K)) then
       inv_k = inv_k + 0.5_dp * (fields%inv_K(i - 1, j) + fields%inv_K(i, j))
    end if
    if (inv_k > 0.0_dp) then
       mu_lam = 0.5_dp * (laminar_mu_cell(fields, i - 1, j) + laminar_mu_cell(fields, i, j))
       get_u_brinkman_coeff = mu_lam * inv_k * dvol
    else
       get_u_brinkman_coeff = 0.0_dp
    end if
  end function get_u_brinkman_coeff

  pure real(dp) function get_v_brinkman_coeff(mesh, cfg, fields, i, j, dvol)
    type(mesh_2d_t),     intent(in) :: mesh
    type(config_t),      intent(in) :: cfg
    type(flow_fields_t), intent(in) :: fields
    integer,             intent(in) :: i, j
    real(dp),            intent(in) :: dvol
    real(dp) :: inv_k, perm_obs, mu_lam

    inv_k = 0.0_dp
    if (is_v_face_in_obstacle(mesh, cfg, i, j)) then
       perm_obs = get_v_obstacle_perm(mesh, cfg, i, j)
       if (perm_obs > 1.0e-12_dp) inv_k = 1.0_dp / perm_obs
    end if
    if (cfg%biofilm%enabled .and. allocated(fields%inv_K)) then
       inv_k = inv_k + 0.5_dp * (fields%inv_K(i, j - 1) + fields%inv_K(i, j))
    end if
    if (inv_k > 0.0_dp) then
       mu_lam = 0.5_dp * (laminar_mu_cell(fields, i, j - 1) + laminar_mu_cell(fields, i, j))
       get_v_brinkman_coeff = mu_lam * inv_k * dvol
    else
       get_v_brinkman_coeff = 0.0_dp
    end if
  end function get_v_brinkman_coeff

  pure logical function has_bottom_rough_log_wall(cfg)
    type(config_t), intent(in) :: cfg

    has_bottom_rough_log_wall = (cfg%turbulence%enabled .and. &
                                 trim(cfg%turbulence%wall_stress_model) == "LOG_LAW" .and. &
                                 cfg%turbulence%roughness_ks > 0.0_dp)
  end function has_bottom_rough_log_wall

  pure real(dp) function bottom_rough_log_coeff(mesh, cfg, f_ref, i)
    type(mesh_2d_t),     intent(in) :: mesh
    type(config_t),      intent(in) :: cfg
    type(flow_fields_t), intent(in) :: f_ref
    integer,             intent(in) :: i
    real(dp) :: rho_u, du

    rho_u = f_ref%rho_u(i, 1)
    du = abs(f_ref%u(i, 1) - cfg%bc_bottom%u)
    bottom_rough_log_coeff = rho_u * nikuradse_log_coeff(mesh%dy, cfg%turbulence%roughness_ks) * du * mesh%dx
  end function bottom_rough_log_coeff

  !-----------------------------------------------------------------------------
  ! Initialisation du solveur Navier-Stokes et comptage des DDLs possédés
  !-----------------------------------------------------------------------------
  subroutine ns_init(this, mesh, cfg)
    ! Déclaration de variable locale / paramètre de calcul
    class(navier_stokes_t), intent(inout) :: this
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)           :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)            :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    integer :: u_nx, v_ny

    ! Affectation et calcul numérique
    u_nx = mesh%nx_local
    ! Affectation et calcul numérique
    if (mesh%is_boundary_right) u_nx = u_nx + 1
    ! Affectation et calcul numérique
    this%n_owned_u = u_nx * mesh%ny_local

    ! Affectation et calcul numérique
    v_ny = mesh%ny_local
    ! Affectation et calcul numérique
    if (mesh%is_boundary_top) v_ny = v_ny + 1
    ! Affectation et calcul numérique
    this%n_owned_v = mesh%nx_local * v_ny

    ! Affectation et calcul numérique
    this%n_owned_p = mesh%nx_local * mesh%ny_local

    ! Évaluation de la condition logique
    if (cfg%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
        cfg%solver_type == SOLVER_AAL .or. &
        cfg%solver_type == SOLVER_CAAL .or. &
        cfg%solver_type == SOLVER_STANDARD_PROJECTION) then
      ! Affectation et calcul numérique
      this%n_owned_total = this%n_owned_u + this%n_owned_v
    ! Branche par défaut si condition non satisfaite
    else
      ! Affectation et calcul numérique
      this%n_owned_total = this%n_owned_u + this%n_owned_v + this%n_owned_p
    end if

    if (allocated(this%diag_u)) deallocate(this%diag_u)
    if (allocated(this%diag_v)) deallocate(this%diag_v)
    if (allocated(this%diag_p)) deallocate(this%diag_p)
    if (allocated(this%schur_aE)) deallocate(this%schur_aE)
    if (allocated(this%schur_aW)) deallocate(this%schur_aW)
    if (allocated(this%schur_aN)) deallocate(this%schur_aN)
    if (allocated(this%schur_aS)) deallocate(this%schur_aS)
    if (allocated(this%schur_aP)) deallocate(this%schur_aP)
    if (allocated(this%u_aE)) deallocate(this%u_aE)
    if (allocated(this%u_aW)) deallocate(this%u_aW)
    if (allocated(this%u_aN)) deallocate(this%u_aN)
    if (allocated(this%u_aS)) deallocate(this%u_aS)
    if (allocated(this%u_aP)) deallocate(this%u_aP)
    if (allocated(this%v_aE)) deallocate(this%v_aE)
    if (allocated(this%v_aW)) deallocate(this%v_aW)
    if (allocated(this%v_aN)) deallocate(this%v_aN)
    if (allocated(this%v_aS)) deallocate(this%v_aS)
    if (allocated(this%v_aP)) deallocate(this%v_aP)
    if (allocated(this%pcd_aE)) deallocate(this%pcd_aE)
    if (allocated(this%pcd_aW)) deallocate(this%pcd_aW)
    if (allocated(this%pcd_aN)) deallocate(this%pcd_aN)
    if (allocated(this%pcd_aS)) deallocate(this%pcd_aS)
    if (allocated(this%pcd_aP)) deallocate(this%pcd_aP)
    if (allocated(this%mg_aE)) deallocate(this%mg_aE)
    if (allocated(this%mg_aW)) deallocate(this%mg_aW)
    if (allocated(this%mg_aN)) deallocate(this%mg_aN)
    if (allocated(this%mg_aS)) deallocate(this%mg_aS)
    if (allocated(this%mg_aP)) deallocate(this%mg_aP)
    if (allocated(this%u_ilu_inv)) deallocate(this%u_ilu_inv)
    if (allocated(this%v_ilu_inv)) deallocate(this%v_ilu_inv)
    if (allocated(this%schur_ilu_inv)) deallocate(this%schur_ilu_inv)

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(this%diag_u(this%n_owned_u))
    allocate(this%diag_v(this%n_owned_v))
    allocate(this%diag_p(this%n_owned_p))

    allocate(this%schur_aE(mesh%nx_local, mesh%ny_local))
    allocate(this%schur_aW(mesh%nx_local, mesh%ny_local))
    allocate(this%schur_aN(mesh%nx_local, mesh%ny_local))
    allocate(this%schur_aS(mesh%nx_local, mesh%ny_local))
    allocate(this%schur_aP(mesh%nx_local, mesh%ny_local))

    allocate(this%pcd_aE(mesh%nx_local, mesh%ny_local), source=0.0_dp)
    allocate(this%pcd_aW(mesh%nx_local, mesh%ny_local), source=0.0_dp)
    allocate(this%pcd_aN(mesh%nx_local, mesh%ny_local), source=0.0_dp)
    allocate(this%pcd_aS(mesh%nx_local, mesh%ny_local), source=0.0_dp)
    allocate(this%pcd_aP(mesh%nx_local, mesh%ny_local), source=1.0_dp)
    allocate(this%mg_aE(mesh%nx_local, mesh%ny_local),  source=0.0_dp)
    allocate(this%mg_aW(mesh%nx_local, mesh%ny_local),  source=0.0_dp)
    allocate(this%mg_aN(mesh%nx_local, mesh%ny_local),  source=0.0_dp)
    allocate(this%mg_aS(mesh%nx_local, mesh%ny_local),  source=0.0_dp)
    allocate(this%mg_aP(mesh%nx_local, mesh%ny_local),  source=1.0_dp)

    allocate(this%u_aE(this%n_owned_u), this%u_aW(this%n_owned_u), &
             this%u_aN(this%n_owned_u), this%u_aS(this%n_owned_u), &
             this%u_aP(this%n_owned_u))
    allocate(this%v_aE(this%n_owned_v), this%v_aW(this%n_owned_v), &
             this%v_aN(this%n_owned_v), this%v_aS(this%n_owned_v), &
             this%v_aP(this%n_owned_v))
    allocate(this%u_ilu_inv(this%n_owned_u),     source=1.0_dp)
    allocate(this%v_ilu_inv(this%n_owned_v),     source=1.0_dp)
    allocate(this%schur_ilu_inv(this%n_owned_p), source=1.0_dp)

    ! Affectation et calcul numérique
    this%diag_u = 1.0_dp
    this%diag_v = 1.0_dp
    this%diag_p = 1.0_dp

    this%schur_aE = 0.0_dp
    this%schur_aW = 0.0_dp
    this%schur_aN = 0.0_dp
    this%schur_aS = 0.0_dp
    this%schur_aP = 1.0_dp

    this%u_aE = 0.0_dp; this%u_aW = 0.0_dp; this%u_aN = 0.0_dp; this%u_aS = 0.0_dp; this%u_aP = 1.0_dp
    this%v_aE = 0.0_dp; this%v_aW = 0.0_dp; this%v_aN = 0.0_dp; this%v_aS = 0.0_dp; this%v_aP = 1.0_dp

    call mg_destroy_2d(this%schur_mg)
    call mg_destroy_2d(this%pcd_mg)
    call mg_destroy_2d(this%u_mg)
    call mg_destroy_2d(this%v_mg)
    if (cfg%solver_type == SOLVER_MONOLITHIC .and. &
        (cfg%precond_type == PRECOND_BT_SBP_GMG .or. cfg%precond_type == PRECOND_BT_PCD_GMG)) then
      call mg_init_2d(this%schur_mg, mesh, cfg%mg_max_levels, cfg%mg_nu_pre, cfg%mg_nu_post, &
                      cfg%mg_coarse_sweeps, cfg%mg_omega, (.not. cfg%compressible))
      if (cfg%precond_type == PRECOND_BT_PCD_GMG) then
        call mg_init_2d(this%pcd_mg, mesh, cfg%mg_max_levels, cfg%mg_nu_pre, cfg%mg_nu_post, &
                        cfg%mg_coarse_sweeps, cfg%mg_omega, (.not. cfg%compressible))
      end if
      call mg_init_2d(this%u_mg, mesh, cfg%mg_max_levels, 1, 1, 8, cfg%mg_omega, .false.)
      call mg_init_2d(this%v_mg, mesh, cfg%mg_max_levels, 1, 1, 8, cfg%mg_omega, .false.)
    end if
  end subroutine ns_init

  !-----------------------------------------------------------------------------
  ! Empaquette les champs physiques 2D dans un vecteur 1D contigu
  !-----------------------------------------------------------------------------
  subroutine ns_pack_vector(this, mesh, cfg, fields, vec)
    ! Déclaration de variable locale / paramètre de calcul
    class(navier_stokes_t), intent(in) :: this
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(in)    :: fields
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(out)              :: vec(:)

    ! Déclaration de variable locale / paramètre de calcul
    integer :: i, j, dof, u_nx, v_ny, v_offset, p_offset

    ! Affectation et calcul numérique
    u_nx = mesh%nx_local
    ! Affectation et calcul numérique
    if (mesh%is_boundary_right) u_nx = u_nx + 1

    ! 1. Pack u
    do j = 1, mesh%ny_local
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, u_nx
        ! Affectation et calcul numérique
        dof = (j - 1) * u_nx + i
        ! Affectation et calcul numérique
        vec(dof) = fields%u(i, j)
      end do
    end do

    ! 2. Pack v
    v_offset = this%n_owned_u
    ! Affectation et calcul numérique
    v_ny = mesh%ny_local
    ! Affectation et calcul numérique
    if (mesh%is_boundary_top) v_ny = v_ny + 1

    ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    do j = 1, v_ny
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, mesh%nx_local
        ! Affectation et calcul numérique
        dof = v_offset + (j - 1) * mesh%nx_local + i
        ! Affectation et calcul numérique
        vec(dof) = fields%v(i, j)
      end do
    end do

    ! 3. Pack p (si monolithique)
    if (cfg%solver_type == SOLVER_MONOLITHIC) then
      ! Affectation et calcul numérique
      p_offset = this%n_owned_u + this%n_owned_v
      ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
      do j = 1, mesh%ny_local
        ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
        do i = 1, mesh%nx_local
          ! Affectation et calcul numérique
          dof = p_offset + (j - 1) * mesh%nx_local + i
          ! Affectation et calcul numérique
          vec(dof) = fields%p(i, j)
        end do
      end do
    end if
  end subroutine ns_pack_vector

  !-----------------------------------------------------------------------------
  ! Dépaquette le vecteur 1D dans les champs 2D et synchronise les halos MPI
  !-----------------------------------------------------------------------------
  subroutine ns_unpack_vector(this, mesh, cfg, vec, fields, homogeneous)
    ! Déclaration de variable locale / paramètre de calcul
    class(navier_stokes_t), intent(in) :: this
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: vec(:)
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Déclaration de variable locale / paramètre de calcul
    logical, intent(in)                :: homogeneous

    ! Déclaration de variable locale / paramètre de calcul
    integer :: i, j, dof, u_nx, v_ny, v_offset, p_offset

    ! Affectation et calcul numérique
    u_nx = mesh%nx_local
    ! Affectation et calcul numérique
    if (mesh%is_boundary_right) u_nx = u_nx + 1

    ! 1. Unpack u
    do j = 1, mesh%ny_local
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, u_nx
        ! Affectation et calcul numérique
        dof = (j - 1) * u_nx + i
        ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
        fields%u(i, j) = vec(dof)
      end do
    end do

    ! 2. Unpack v
    v_offset = this%n_owned_u
    ! Affectation et calcul numérique
    v_ny = mesh%ny_local
    ! Affectation et calcul numérique
    if (mesh%is_boundary_top) v_ny = v_ny + 1

    ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    do j = 1, v_ny
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, mesh%nx_local
        ! Affectation et calcul numérique
        dof = v_offset + (j - 1) * mesh%nx_local + i
        ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
        fields%v(i, j) = vec(dof)
      end do
    end do

    ! 3. Unpack p (si monolithique)
    if (cfg%solver_type == SOLVER_MONOLITHIC) then
      ! Affectation et calcul numérique
      p_offset = this%n_owned_u + this%n_owned_v
      ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
      do j = 1, mesh%ny_local
        ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
        do i = 1, mesh%nx_local
          ! Affectation et calcul numérique
          dof = p_offset + (j - 1) * mesh%nx_local + i
          ! Actualisation de la pression statique au centre de la maille
          fields%p(i, j) = vec(dof)
        end do
      end do
      ! Appel de sous-programme modulaire
      call sync_cell_scalar(mesh, fields%p)
    end if

    ! Synchronisation des mailles fantômes et conditions aux limites
    call sync_u(mesh, fields%u)
    ! Appel de sous-programme modulaire
    call sync_v(mesh, fields%v)
    ! Appel de sous-programme modulaire
    call apply_boundary_conditions(mesh, cfg, fields, homogeneous)
  end subroutine ns_unpack_vector

  !-----------------------------------------------------------------------------
  ! Application de l'opérateur matriciel complet y = A * x
  !-----------------------------------------------------------------------------
  subroutine ns_apply_system_matrix(this, mesh, cfg, fields_old, dt, x, y)
    ! Déclaration de variable locale / paramètre de calcul
    class(navier_stokes_t), intent(in) :: this
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(in)    :: fields_old
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: dt
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: x(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(out)              :: y(:)

    ! Objet FlowFields persistant pré-alloué une seule fois (élimine 52000 allocations par pas de temps)
    type(flow_fields_t), save :: tf
    logical, save :: tf_allocated = .false.
    integer, save :: tf_cached_nx = -1, tf_cached_ny = -1
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: dx, dy, dvol
    ! Déclaration de variable locale / paramètre de calcul
    integer :: i, j, dof, u_nx, v_ny, v_offset, p_offset
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: div_cell(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: rho_u, rho_v, diag_bc, val
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: u_n, u_n_E, u_n_W, v_n_N, v_n_S
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: conv_E, conv_W, conv_N, conv_S
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: mu_cell_E, mu_cell_W, diff_elong_E, diff_elong_W
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: mu_node_N, mu_node_S, shear_N, shear_S
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: grad_div_x, grad_div_y, grad_p, r_E, r_W, r_N, r_S
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: v_n, v_n_S_val
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: mu_cell_N, mu_cell_S, diff_elong_N, diff_elong_S
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: mu_node_E, mu_node_W, shear_E, shear_W
    real(dp) :: alpha_time, du_dx, du_dy, tf_v_face, dv_dx, dv_dy, tf_u_face
    real(dp) :: v_nm1_N, v_nm1_S, u_nm1_E, u_nm1_W
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: div_val, diag_p_term
    real(dp) :: chi, u_c, v_c, dp_dx, dp_dy, dT_dx, dT_dy, beta_th, b1, b2, c_frac
    ! Déclaration de variable locale / paramètre de calcul
    logical  :: is_wall_bot, is_wall_top, in_obs, is_solid_obs, has_ee, has_ww, has_nn, has_ss, use_conv, use_gear, use_tens
    logical  :: r_has_l, r_has_r, r_has_b, r_has_t
    real(dp) :: phi_E, phi_W, phi_N, phi_S, q_ee, q_ww, q_nn, q_ss, perm_obs
    real(dp) :: mu_rot_N, mu_sh_N, mu_rot_S, mu_sh_S, mu_rot_E, mu_sh_E, mu_rot_W, mu_sh_W
    real(dp), allocatable :: u_m1_y(:), u_p2_y(:), u_m1_x(:), u_p2_x(:)
    real(dp), allocatable :: v_m1_y(:), v_p2_y(:), v_m1_x(:), v_p2_x(:)

    use_conv = cfg%enable_convection .and. (.not. (cfg%compressible .and. cfg%enable_ssp_rk3_momentum))
    use_gear = (.not. cfg%enable_ssp_rk3_momentum) .and. (cfg%time_scheme == TIME_SCHEME_GEAR) .and. fields_old%has_nm1
    use_tens = (cfg%viscous_model == VISCOUS_TENSORIAL) .and. allocated(fields_old%kappa_v) .and. allocated(fields_old%zeta_node)
    r_has_l = .false.; r_has_r = .false.; r_has_b = .false.; r_has_t = .false.
    if (use_conv .and. cfg%convective_scheme /= CONV_CENTERED .and. cfg%convective_scheme /= CONV_UPWIND) then
       allocate(u_m1_y(0:mesh%ny_local+1), u_p2_y(0:mesh%ny_local+1), u_m1_x(0:mesh%nx_local+1), u_p2_x(0:mesh%nx_local+1))
       allocate(v_m1_y(0:mesh%ny_local+1), v_p2_y(0:mesh%ny_local+1), v_m1_x(0:mesh%nx_local+1), v_p2_x(0:mesh%nx_local+1))
       call exchange_tvd_vel_second_ring(mesh, fields_old%u, fields_old%v, &
                                         u_m1_y, u_p2_y, u_m1_x, u_p2_x, &
                                         v_m1_y, v_p2_y, v_m1_x, v_p2_x, &
                                         r_has_l, r_has_r, r_has_b, r_has_t)
    end if

    ! Calcul de la métrique spatiale élémentaire
    dx = mesh%dx
    ! Calcul de la métrique spatiale élémentaire
    dy = mesh%dy
    ! Affectation et calcul numérique
    dvol = dx * dy

    ! Affectation et calcul numérique
    u_nx = mesh%nx_local
    ! Affectation et calcul numérique
    if (mesh%is_boundary_right) u_nx = u_nx + 1

    ! Affectation et calcul numérique
    v_ny = mesh%ny_local
    ! Affectation et calcul numérique
    if (mesh%is_boundary_top) v_ny = v_ny + 1

    ! Allocation de tf une seule fois (élimine les allocations à chaque MatVec)
    if (.not. tf_allocated .or. tf_cached_nx /= mesh%nx_local .or. tf_cached_ny /= mesh%ny_local) then
       if (tf_allocated) call tf%free()
       call tf%allocate(mesh)
       tf_allocated = .true.
       tf_cached_nx = mesh%nx_local
       tf_cached_ny = mesh%ny_local
    end if
    call this%unpack_vector(mesh, cfg, x, tf, .true.)

    ! Précalcul de la divergence sur chaque cellule locale + halo (dans les bornes allouées 0:nx+1, 0:ny+1)
    div_cell = 0.0_dp
    do j = 0, mesh%ny_local
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 0, mesh%nx_local
        ! Affectation et calcul numérique
        div_cell(i, j) = (tf%u(i + 1, j) - tf%u(i, j)) / dx + &
                         (tf%v(i, j + 1) - tf%v(i, j)) / dy
      end do
    end do

    ! =========================================================================
    ! 1. Équation de Quantité de Mouvement en u (Faces verticales)
    ! =========================================================================
    do j = 1, mesh%ny_local
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, u_nx
        ! Affectation et calcul numérique
        dof = (j - 1) * u_nx + i
        ! Calcul de la masse volumique locale ou interpolée aux faces
        rho_u = fields_old%rho_u(i, j)
        alpha_time = merge(1.5_dp, 1.0_dp, use_gear)
        ! Affectation et calcul numérique
        diag_bc = (alpha_time * rho_u / dt) * dvol

        ! Condition aux limites physique sur les parois gauche / droite
        if (i == 1 .and. mesh%is_boundary_left) then
          ! Évaluation de la condition logique
          if (cfg%bc_left%btype == BC_NEUMANN) then
            ! Affectation et calcul numérique
            y(dof) = diag_bc * (tf%u(1, j) - tf%u(2, j))
          ! Branche par défaut si condition non satisfaite
          else
            ! Affectation et calcul numérique
            y(dof) = diag_bc * tf%u(1, j)
          end if
          cycle
        end if

        ! Évaluation de la condition logique
        if (i == u_nx .and. mesh%is_boundary_right) then
          ! Évaluation de la condition logique
          if (cfg%bc_right%btype == BC_NEUMANN) then
            ! Affectation et calcul numérique
            y(dof) = diag_bc * (tf%u(u_nx, j) - tf%u(u_nx - 1, j))
          ! Branche par défaut si condition non satisfaite
          else
            ! Affectation et calcul numérique
            y(dof) = diag_bc * tf%u(u_nx, j)
          end if
          cycle
        end if

        ! Face dans un obstacle solide (adhérence nulle si imperméable)
        if (is_u_face_in_obstacle(mesh, cfg, i, j)) then
          perm_obs = get_u_obstacle_perm(mesh, cfg, i, j)
          if (perm_obs <= 1.0e-12_dp) then
            y(dof) = diag_bc * tf%u(i, j)
            cycle
          end if
        end if

        ! Terme instationnaire (Euler ou Gear / BDF2)
        val = (alpha_time * rho_u / dt) * tf%u(i, j) * dvol

        ! Terme convectif semi-implicite F_uu (forme advective non-conservative a densite harmonique)
        if (use_conv) then
          call compute_u_conv_fluxes(mesh, cfg, fields_old, i, j, dx, dy, conv_E, conv_W, conv_N, conv_S)

          has_ee = (i + 2 <= mesh%nx_local + 1) .or. (i + 2 == mesh%nx_local + 2 .and. r_has_r)
          has_ww = (i - 2 >= 0) .or. (i - 2 == -1 .and. r_has_l)
          has_nn = (j + 2 <= mesh%ny_local + 1) .or. (j + 2 == mesh%ny_local + 2 .and. r_has_t)
          has_ss = (j - 2 >= 0) .or. (j - 2 == -1 .and. r_has_b)
          if (i + 2 <= mesh%nx_local + 1) then
             q_ee = fields_old%u(i + 2, j)
          else if (has_ee) then
             q_ee = u_p2_y(j)
          else
             q_ee = 0.0_dp
          end if
          if (i - 2 >= 0) then
             q_ww = fields_old%u(i - 2, j)
          else if (has_ww) then
             q_ww = u_m1_y(j)
          else
             q_ww = 0.0_dp
          end if
          if (j + 2 <= mesh%ny_local + 1) then
             q_nn = fields_old%u(i, j + 2)
          else if (has_nn) then
             q_nn = u_p2_x(i)
          else
             q_nn = 0.0_dp
          end if
          if (j - 2 >= 0) then
             q_ss = fields_old%u(i, j - 2)
          else if (has_ss) then
             q_ss = u_m1_x(i)
          else
             q_ss = 0.0_dp
          end if

          phi_E = conv_face_flux(cfg%convective_scheme, conv_E, tf%u(i, j), tf%u(i + 1, j), &
                                 fields_old%u(i - 1, j), fields_old%u(i, j), fields_old%u(i + 1, j), q_ee, .true., has_ee)
          phi_W = conv_face_flux(cfg%convective_scheme, conv_W, tf%u(i - 1, j), tf%u(i, j), &
                                 q_ww, fields_old%u(i - 1, j), fields_old%u(i, j), fields_old%u(i + 1, j), has_ww, .true.)
          phi_N = conv_face_flux(cfg%convective_scheme, conv_N, tf%u(i, j), tf%u(i, j + 1), &
                                 fields_old%u(i, j - 1), fields_old%u(i, j), fields_old%u(i, j + 1), q_nn, .true., has_nn)
          phi_S = conv_face_flux(cfg%convective_scheme, conv_S, tf%u(i, j - 1), tf%u(i, j), &
                                 q_ss, fields_old%u(i, j - 1), fields_old%u(i, j), fields_old%u(i, j + 1), has_ss, .true.)

          val = val + rho_u * (phi_E - phi_W + phi_N - phi_S)

          if (cfg%convective_linearization == CONV_LIN_NEWTON) then
             du_dx = (fields_old%u(i + 1, j) - fields_old%u(i - 1, j)) / (2.0_dp * dx)
             du_dy = (fields_old%u(i, j + 1) - fields_old%u(i, j - 1)) / (2.0_dp * dy)
             tf_v_face = 0.25_dp * (tf%v(i - 1, j) + tf%v(i, j) + tf%v(i - 1, j + 1) + tf%v(i, j + 1))
             val = val + rho_u * (tf%u(i, j) * du_dx + tf_v_face * du_dy) * dvol
          end if
        end if

        ! Termes visqueux implicites d'ordre 2 (Newtonien ou Tensoriel en 4 viscosités)
        if (use_tens) then
          diff_elong_E = (fields_old%kappa_v(i, j) * (tf%u(i + 1, j) - tf%u(i, j)) / dx + &
                          fields_old%lambda_v(i, j) * div_cell(i, j)) * dy
          diff_elong_W = (fields_old%kappa_v(i - 1, j) * (tf%u(i, j) - tf%u(i - 1, j)) / dx + &
                          fields_old%lambda_v(i - 1, j) * div_cell(i - 1, j)) * dy
          mu_rot_N = fields_old%eta_node(i, j + 1)
          mu_sh_N  = fields_old%zeta_node(i, j + 1) - mu_rot_N
          mu_rot_S = fields_old%eta_node(i, j)
          mu_sh_S  = fields_old%zeta_node(i, j) - mu_rot_S
          shear_N = (mu_sh_N * (tf%u(i, j + 1) - tf%u(i, j)) / dy + &
                     mu_rot_N * (tf%v(i, j + 1) - tf%v(i - 1, j + 1)) / dx) * dx
          if (j == 1 .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_DIRICHLET .and. &
              has_bottom_rough_log_wall(cfg) .and. (.not. is_u_face_in_obstacle(mesh, cfg, i, j))) then
            shear_S = bottom_rough_log_coeff(mesh, cfg, fields_old, i) * tf%u(i, j)
          else
            shear_S = (mu_sh_S * (tf%u(i, j) - tf%u(i, j - 1)) / dy + &
                       mu_rot_S * (tf%v(i, j) - tf%v(i - 1, j)) / dx) * dx
          end if
        else
          mu_cell_E = fields_old%mu(i, j)
          mu_cell_W = fields_old%mu(i - 1, j)
          diff_elong_E = 2.0_dp * mu_cell_E * (tf%u(i + 1, j) - tf%u(i, j)) / dx * dy
          diff_elong_W = 2.0_dp * mu_cell_W * (tf%u(i, j) - tf%u(i - 1, j)) / dx * dy
          if (cfg%compressible) then
             diff_elong_E = diff_elong_E - (2.0_dp / 3.0_dp) * mu_cell_E * div_cell(i, j) * dy
             diff_elong_W = diff_elong_W - (2.0_dp / 3.0_dp) * mu_cell_W * div_cell(i - 1, j) * dy
          end if
          mu_node_N = fields_old%mu_node(i, j + 1)
          mu_node_S = fields_old%mu_node(i, j)
          shear_N = mu_node_N * ((tf%u(i, j + 1) - tf%u(i, j)) / dy + &
                                 (tf%v(i, j + 1) - tf%v(i - 1, j + 1)) / dx) * dx
          if (j == 1 .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_DIRICHLET .and. &
              has_bottom_rough_log_wall(cfg) .and. (.not. is_u_face_in_obstacle(mesh, cfg, i, j))) then
            shear_S = bottom_rough_log_coeff(mesh, cfg, fields_old, i) * tf%u(i, j)
          else
            shear_S = mu_node_S * ((tf%u(i, j) - tf%u(i, j - 1)) / dy + &
                                   (tf%v(i, j) - tf%v(i - 1, j)) / dx) * dx
          end if
        end if
        val = val - (diff_elong_E - diff_elong_W)
        val = val - (shear_N - shear_S)

        ! Lagrangien augmenté (adaptatif Éq. 15 : -d(r*div)/dx * dvol)
        if (cfg%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
            cfg%solver_type == SOLVER_AAL .or. &
            cfg%solver_type == SOLVER_CAAL) then
          if (cfg%adaptative_al .and. allocated(fields_old%r_aal)) then
            r_E = fields_old%r_aal(i, j)
            r_W = fields_old%r_aal(i - 1, j)
          else
            r_E = cfg%r_al
            r_W = cfg%r_al
          end if
          val = val - (r_E * div_cell(i, j) - r_W * div_cell(i - 1, j)) * dy
        end if

        ! Gradient de pression discret B_u^T (si monolithique)
        if (cfg%solver_type == SOLVER_MONOLITHIC) then
          ! Affectation et calcul numérique
          grad_p = (tf%p(i, j) - tf%p(i - 1, j)) * dy
          ! Affectation et calcul numérique
          val = val + grad_p
        end if

        ! Traînée poreuse de Darcy-Brinkman (obstacle perméable + biofilm Kozeny-Carman)
        val = val + get_u_brinkman_coeff(mesh, cfg, fields_old, i, j, dvol) * tf%u(i, j)

        ! Affectation et calcul numérique
        y(dof) = val
      end do
    end do

    ! =========================================================================
    ! 2. Équation de Quantité de Mouvement en v (Faces horizontales)
    ! =========================================================================
    v_offset = this%n_owned_u
    ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    do j = 1, v_ny
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, mesh%nx_local
        ! Affectation et calcul numérique
        dof = v_offset + (j - 1) * mesh%nx_local + i
        ! Calcul de la masse volumique locale ou interpolée aux faces
        rho_v = fields_old%rho_v(i, j)
        alpha_time = merge(1.5_dp, 1.0_dp, use_gear)
        ! Affectation et calcul numérique
        diag_bc = (alpha_time * rho_v / dt) * dvol

        ! Affectation et calcul numérique
        is_wall_bot = (j == 1 .and. mesh%is_boundary_bottom .and. &
                       ! Affectation et calcul numérique
                       (cfg%bc_bottom%btype == BC_DIRICHLET .or. cfg%bc_bottom%btype == BC_FREESLIP))
        ! Affectation et calcul numérique
        is_wall_top = (j == v_ny .and. mesh%is_boundary_top .and. &
                       ! Affectation et calcul numérique
                       (cfg%bc_top%btype == BC_DIRICHLET .or. cfg%bc_top%btype == BC_FREESLIP))
        ! Affectation et calcul numérique
        in_obs = is_v_face_in_obstacle(mesh, cfg, i, j)
        is_solid_obs = in_obs .and. (get_v_obstacle_perm(mesh, cfg, i, j) <= 1.0e-12_dp)

        ! Évaluation de la condition logique
        if (is_wall_bot .or. is_wall_top .or. is_solid_obs) then
          ! Affectation et calcul numérique
          y(dof) = diag_bc * tf%v(i, j)
          cycle
        end if

        ! Terme instationnaire (Euler ou Gear / BDF2)
        val = (alpha_time * rho_v / dt) * tf%v(i, j) * dvol

        ! Évaluation de la condition logique
        if (use_conv) then
          call compute_v_conv_fluxes(mesh, cfg, fields_old, i, j, dx, dy, conv_E, conv_W, conv_N, conv_S)

          has_ee = (i + 2 <= mesh%nx_local + 1) .or. (i + 2 == mesh%nx_local + 2 .and. r_has_r)
          has_ww = (i - 2 >= 0) .or. (i - 2 == -1 .and. r_has_l)
          has_nn = (j + 2 <= mesh%ny_local + 1) .or. (j + 2 == mesh%ny_local + 2 .and. r_has_t)
          has_ss = (j - 2 >= 0) .or. (j - 2 == -1 .and. r_has_b)
          if (i + 2 <= mesh%nx_local + 1) then
             q_ee = fields_old%v(i + 2, j)
          else if (has_ee) then
             q_ee = v_p2_y(j)
          else
             q_ee = 0.0_dp
          end if
          if (i - 2 >= 0) then
             q_ww = fields_old%v(i - 2, j)
          else if (has_ww) then
             q_ww = v_m1_y(j)
          else
             q_ww = 0.0_dp
          end if
          if (j + 2 <= mesh%ny_local + 1) then
             q_nn = fields_old%v(i, j + 2)
          else if (has_nn) then
             q_nn = v_p2_x(i)
          else
             q_nn = 0.0_dp
          end if
          if (j - 2 >= 0) then
             q_ss = fields_old%v(i, j - 2)
          else if (has_ss) then
             q_ss = v_m1_x(i)
          else
             q_ss = 0.0_dp
          end if

          phi_E = conv_face_flux(cfg%convective_scheme, conv_E, tf%v(i, j), tf%v(i + 1, j), &
                                 fields_old%v(i - 1, j), fields_old%v(i, j), fields_old%v(i + 1, j), q_ee, .true., has_ee)
          phi_W = conv_face_flux(cfg%convective_scheme, conv_W, tf%v(i - 1, j), tf%v(i, j), &
                                 q_ww, fields_old%v(i - 1, j), fields_old%v(i, j), fields_old%v(i + 1, j), has_ww, .true.)
          phi_N = conv_face_flux(cfg%convective_scheme, conv_N, tf%v(i, j), tf%v(i, j + 1), &
                                 fields_old%v(i, j - 1), fields_old%v(i, j), fields_old%v(i, j + 1), q_nn, .true., has_nn)
          phi_S = conv_face_flux(cfg%convective_scheme, conv_S, tf%v(i, j - 1), tf%v(i, j), &
                                 q_ss, fields_old%v(i, j - 1), fields_old%v(i, j), fields_old%v(i, j + 1), has_ss, .true.)

          val = val + rho_v * (phi_E - phi_W + phi_N - phi_S)

          if (cfg%convective_linearization == CONV_LIN_NEWTON) then
             dv_dx = (fields_old%v(i + 1, j) - fields_old%v(i - 1, j)) / (2.0_dp * dx)
             dv_dy = (fields_old%v(i, j + 1) - fields_old%v(i, j - 1)) / (2.0_dp * dy)
             tf_u_face = 0.25_dp * (tf%u(i, j - 1) + tf%u(i + 1, j - 1) + tf%u(i, j) + tf%u(i + 1, j))
             val = val + rho_v * (tf_u_face * dv_dx + tf%v(i, j) * dv_dy) * dvol
          end if
        end if

        if (use_tens) then
          diff_elong_N = (fields_old%kappa_v(i, j) * (tf%v(i, j + 1) - tf%v(i, j)) / dy + &
                          fields_old%lambda_v(i, j) * div_cell(i, j)) * dx
          diff_elong_S = (fields_old%kappa_v(i, j - 1) * (tf%v(i, j) - tf%v(i, j - 1)) / dy + &
                          fields_old%lambda_v(i, j - 1) * div_cell(i, j - 1)) * dx
          mu_rot_E = fields_old%eta_node(i + 1, j)
          mu_sh_E  = fields_old%zeta_node(i + 1, j) - mu_rot_E
          mu_rot_W = fields_old%eta_node(i, j)
          mu_sh_W  = fields_old%zeta_node(i, j) - mu_rot_W
          shear_E = (mu_sh_E * (tf%v(i + 1, j) - tf%v(i, j)) / dx + &
                     mu_rot_E * (tf%u(i + 1, j) - tf%u(i + 1, j - 1)) / dy) * dy
          shear_W = (mu_sh_W * (tf%v(i, j) - tf%v(i - 1, j)) / dx + &
                     mu_rot_W * (tf%u(i, j) - tf%u(i, j - 1)) / dy) * dy
        else
          mu_cell_N = fields_old%mu(i, j)
          mu_cell_S = fields_old%mu(i, j - 1)
          diff_elong_N = 2.0_dp * mu_cell_N * (tf%v(i, j + 1) - tf%v(i, j)) / dy * dx
          diff_elong_S = 2.0_dp * mu_cell_S * (tf%v(i, j) - tf%v(i, j - 1)) / dy * dx
          if (cfg%compressible) then
             diff_elong_N = diff_elong_N - (2.0_dp / 3.0_dp) * mu_cell_N * div_cell(i, j) * dx
             diff_elong_S = diff_elong_S - (2.0_dp / 3.0_dp) * mu_cell_S * div_cell(i, j - 1) * dx
          end if
          mu_node_E = fields_old%mu_node(i + 1, j)
          mu_node_W = fields_old%mu_node(i, j)
          shear_E = mu_node_E * ((tf%v(i + 1, j) - tf%v(i, j)) / dx + &
                                 (tf%u(i + 1, j) - tf%u(i + 1, j - 1)) / dy) * dy
          shear_W = mu_node_W * ((tf%v(i, j) - tf%v(i - 1, j)) / dx + &
                                 (tf%u(i, j) - tf%u(i, j - 1)) / dy) * dy
        end if
        val = val - (diff_elong_N - diff_elong_S)
        val = val - (shear_E - shear_W)

        ! Lagrangien augmenté (adaptatif Éq. 15 : -d(r*div)/dy * dvol)
        if (cfg%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
            cfg%solver_type == SOLVER_AAL .or. &
            cfg%solver_type == SOLVER_CAAL) then
          if (cfg%adaptative_al .and. allocated(fields_old%r_aal)) then
            r_N = fields_old%r_aal(i, j)
            r_S = fields_old%r_aal(i, j - 1)
          else
            r_N = cfg%r_al
            r_S = cfg%r_al
          end if
          val = val - (r_N * div_cell(i, j) - r_S * div_cell(i, j - 1)) * dx
        end if

        ! Évaluation de la condition logique
        if (cfg%solver_type == SOLVER_MONOLITHIC) then
          ! Affectation et calcul numérique
          grad_p = (tf%p(i, j) - tf%p(i, j - 1)) * dx
          ! Affectation et calcul numérique
          val = val + grad_p
        end if

        ! Traînée poreuse de Darcy-Brinkman (obstacle perméable + biofilm Kozeny-Carman)
        val = val + get_v_brinkman_coeff(mesh, cfg, fields_old, i, j, dvol) * tf%v(i, j)

        ! Affectation et calcul numérique
        y(dof) = val
      end do
    end do

    ! =========================================================================
    ! 3. Équation de Continuité (si monolithique régularisé ou compressible)
    ! =========================================================================
    if (cfg%solver_type == SOLVER_MONOLITHIC) then
      ! Affectation et calcul numérique
      p_offset = this%n_owned_u + this%n_owned_v
      ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
      do j = 1, mesh%ny_local
        ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
        do i = 1, mesh%nx_local
          ! Affectation et calcul numérique
          dof = p_offset + (j - 1) * mesh%nx_local + i
          ! Affectation et calcul numérique
          ! Régularisation minimale du mode constant de pression sans briser la contrainte d'incompressibilité
          if (mesh%rank == 0 .and. i == 1 .and. j == 1 .and. .not. cfg%compressible) then
             div_val = div_cell(i, j) * dvol + 1.0e-10_dp * tf%p(1, 1) * dvol
          else
             div_val = div_cell(i, j) * dvol
             if (cfg%compressible) then
                chi = fields_old%chi_T(i, j)
                dp_dx = (fields_old%p(i + 1, j) - fields_old%p(i - 1, j)) / (2.0_dp * dx)
                dp_dy = (fields_old%p(i, j + 1) - fields_old%p(i, j - 1)) / (2.0_dp * dy)
                u_c = 0.5_dp * (tf%u(i, j) + tf%u(i + 1, j))
                v_c = 0.5_dp * (tf%v(i, j) + tf%v(i, j + 1))
                div_val = div_val + (chi / dt) * tf%p(i, j) * dvol + chi * (u_c * dp_dx + v_c * dp_dy) * dvol
                if (cfg%enable_energy) then
                   c_frac = merge(max(0.0_dp, min(1.0_dp, fields_old%C(i, j))), 1.0_dp, cfg%enable_two_phase)
                   b1 = eos_compute_beta_thermal(cfg%eos1_type, fields_old%p(i, j), fields_old%T(i, j), fields_old%rho(i, j), &
                                                 cfg%gamma1, cfg%cv1, cfg%r_gas1, cfg%p_inf1)
                   if (cfg%enable_two_phase) then
                      b2 = eos_compute_beta_thermal(cfg%eos2_type, fields_old%p(i, j), fields_old%T(i, j), fields_old%rho(i, j), &
                                                    cfg%gamma2, cfg%cv2, cfg%r_gas2, cfg%p_inf2)
                   else
                      b2 = b1
                   end if
                   beta_th = c_frac * b1 + (1.0_dp - c_frac) * b2
                   dT_dx = (fields_old%T(i + 1, j) - fields_old%T(i - 1, j)) / (2.0_dp * dx)
                   dT_dy = (fields_old%T(i, j + 1) - fields_old%T(i, j - 1)) / (2.0_dp * dy)
                   div_val = div_val + beta_th * (u_c * dT_dx + v_c * dT_dy) * dvol
                end if
             end if
          end if

          y(dof) = div_val
        end do
      end do
    end if
  end subroutine ns_apply_system_matrix

  !-----------------------------------------------------------------------------
  ! Assemblage du second membre rhs pour le système linéaire
  !-----------------------------------------------------------------------------
  subroutine ns_assemble_rhs(this, mesh, cfg, fields, dt, rhs)
    ! Déclaration de variable locale / paramètre de calcul
    class(navier_stokes_t), intent(in) :: this
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(in)    :: fields
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: dt
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(out)              :: rhs(:)

    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: dx, dy, dvol
    ! Déclaration de variable locale / paramètre de calcul
    integer :: i, j, dof, u_nx, v_ny, v_offset, p_offset
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: rho_u, rho_v, diag_bc, val, u_bc, v_bc, y_pos, h_step, grad_p
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: mu_N, mu_S, mu_W, mu_E, T_v, s_v, beta_s_eff, c_dn, c_up, c_v
    real(dp) :: alpha_time, u_inertial, v_inertial, u_face, v_face, du_dx, du_dy, dv_dx, dv_dy
    ! Déclaration des variables pour l'injecteur JET_INLET (Cas 3.3 Fluids 2021)
    real(dp) :: xc_jet, half_w_jet
    logical  :: use_conv, use_gear, use_caal_comp, use_tens
    real(dp) :: chi, r_eff, uc, vc, dp_dx, dp_dy, dT_dx, dT_dy, beta_th, b1, b2, c_frac, s_val, T_prev
    real(dp), allocatable :: s_caal(:, :)

    ! Calcul de la métrique spatiale élémentaire
    dx = mesh%dx
    ! Calcul de la métrique spatiale élémentaire
    dy = mesh%dy
    ! Affectation et calcul numérique
    dvol = dx * dy

    use_conv = cfg%enable_convection .and. (.not. (cfg%compressible .and. cfg%enable_ssp_rk3_momentum))
    use_gear = (.not. cfg%enable_ssp_rk3_momentum) .and. (cfg%time_scheme == TIME_SCHEME_GEAR) .and. fields%has_nm1
    use_tens = (cfg%viscous_model == VISCOUS_TENSORIAL) .and. allocated(fields%zeta_node) .and. allocated(fields%eta_node)
    alpha_time = merge(1.5_dp, 1.0_dp, use_gear)
    use_caal_comp = (cfg%solver_type == SOLVER_CAAL .or. &
                     (cfg%compressible .and. (cfg%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
                                              cfg%solver_type == SOLVER_CAAL))) .and. (dt > 1.0e-30_dp)

    if (use_caal_comp) then
       allocate(s_caal(0:mesh%nx_local+1, 0:mesh%ny_local+1))
       s_caal = 0.0_dp
       do j = 1, mesh%ny_local
          do i = 1, mesh%nx_local
             chi = fields%chi_T(i, j)
             if (cfg%adaptative_al .and. allocated(fields%r_aal)) then
                r_eff = fields%r_aal(i, j)
             else
                r_eff = cfg%r_al
             end if
             uc = 0.5_dp * (fields%u(i, j) + fields%u(i + 1, j))
             vc = 0.5_dp * (fields%v(i, j) + fields%v(i, j + 1))
             dp_dx = (fields%p_old(i + 1, j) - fields%p_old(i - 1, j)) / (2.0_dp * dx)
             dp_dy = (fields%p_old(i, j + 1) - fields%p_old(i, j - 1)) / (2.0_dp * dy)
             s_val = (chi / dt) * (fields%p(i, j) - fields%p_old(i, j)) + chi * (uc * dp_dx + vc * dp_dy)
             if (cfg%enable_energy) then
                c_frac = merge(max(0.0_dp, min(1.0_dp, fields%C(i, j))), 1.0_dp, cfg%enable_two_phase)
                b1 = eos_compute_beta_thermal(cfg%eos1_type, fields%p_old(i, j), fields%T(i, j), fields%rho(i, j), &
                                              cfg%gamma1, cfg%cv1, cfg%r_gas1, cfg%p_inf1)
                if (cfg%enable_two_phase) then
                   b2 = eos_compute_beta_thermal(cfg%eos2_type, fields%p_old(i, j), fields%T(i, j), fields%rho(i, j), &
                                                 cfg%gamma2, cfg%cv2, cfg%r_gas2, cfg%p_inf2)
                else
                   b2 = b1
                end if
                beta_th = c_frac * b1 + (1.0_dp - c_frac) * b2
                T_prev = fields%T_nm1(i, j)
                dT_dx = (fields%T(i + 1, j) - fields%T(i - 1, j)) / (2.0_dp * dx)
                dT_dy = (fields%T(i, j + 1) - fields%T(i, j - 1)) / (2.0_dp * dy)
                s_val = s_val + beta_th * ((fields%T(i, j) - T_prev) / dt + uc * dT_dx + vc * dT_dy)
             end if
             s_caal(i, j) = r_eff * s_val
          end do
       end do
       call sync_cell_scalar(mesh, s_caal)
       if (mesh%is_boundary_left)   s_caal(0, 0:mesh%ny_local+1)               = s_caal(1, 0:mesh%ny_local+1)
       if (mesh%is_boundary_right)  s_caal(mesh%nx_local+1, 0:mesh%ny_local+1) = s_caal(mesh%nx_local, 0:mesh%ny_local+1)
       if (mesh%is_boundary_bottom) s_caal(0:mesh%nx_local+1, 0)               = s_caal(0:mesh%nx_local+1, 1)
       if (mesh%is_boundary_top)    s_caal(0:mesh%nx_local+1, mesh%ny_local+1) = s_caal(0:mesh%nx_local+1, mesh%ny_local)
    end if

    ! Affectation et calcul numérique
    u_nx = mesh%nx_local
    ! Affectation et calcul numérique
    if (mesh%is_boundary_right) u_nx = u_nx + 1

    ! Affectation et calcul numérique
    v_ny = mesh%ny_local
    ! Affectation et calcul numérique
    if (mesh%is_boundary_top) v_ny = v_ny + 1

    ! Affectation et calcul numérique
    rhs = 0.0_dp

    ! =========================================================================
    ! 1. Second membre pour u
    ! =========================================================================
    do j = 1, mesh%ny_local
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, u_nx
        ! Affectation et calcul numérique
        dof = (j - 1) * u_nx + i
        ! Calcul de la masse volumique locale ou interpolée aux faces
        rho_u = fields%rho_u(i, j)
        ! Affectation et calcul numérique
        diag_bc = (alpha_time * rho_u / dt) * dvol

        ! Évaluation de la condition logique
        if (is_u_face_in_obstacle(mesh, cfg, i, j)) then
          if (get_u_obstacle_perm(mesh, cfg, i, j) <= 1.0e-12_dp) then
            rhs(dof) = 0.0_dp
            cycle
          end if
        end if

        ! Évaluation de la condition logique
        if (i == 1 .and. mesh%is_boundary_left) then
          ! Affectation et calcul numérique
          u_bc = 0.0_dp
          ! Évaluation de la condition logique
          if (cfg%bc_left%btype == BC_DIRICHLET) then
            if (trim(cfg%bc_left%profile) == "PARABOLIC") then
              y_pos = y_center(mesh, j)
              u_bc = 6.0_dp * cfg%bc_left%u * y_pos * (mesh%ly - y_pos) / (mesh%ly * mesh%ly)
            else if (trim(cfg%bc_left%profile) == "JET_INLET") then
              xc_jet = merge(cfg%bc_left%jet_center, 0.5_dp * mesh%ly, cfg%bc_left%jet_center > 0.0_dp)
              half_w_jet = merge(0.5_dp * cfg%bc_left%jet_width, 0.04_dp, cfg%bc_left%jet_width > 0.0_dp)
              u_bc = merge(cfg%bc_left%u, 0.0_dp, abs(y_center(mesh, j) - xc_jet) <= half_w_jet)
            else if (trim(cfg%bc_left%profile) == "POISEUILLE_STEP" .or. &
                     (cfg%obs_enabled .and. cfg%obs_type == OBS_BOX .and. cfg%obs_x0 <= 1.0e-6_dp)) then
              y_pos = y_center(mesh, j)
              if (y_pos >= cfg%obs_y1) then
                h_step = mesh%ly - cfg%obs_y1
                u_bc = 6.0_dp * cfg%bc_left%u * (y_pos - cfg%obs_y1) * (mesh%ly - y_pos) / (h_step * h_step)
              end if
            else
              u_bc = cfg%bc_left%u
            end if
          end if
          ! Affectation et calcul numérique
          rhs(dof) = diag_bc * u_bc
          cycle
        end if

        ! Évaluation de la condition logique
        if (i == u_nx .and. mesh%is_boundary_right) then
          ! Affectation et calcul numérique
          u_bc = 0.0_dp
          ! Évaluation de la condition logique
          if (cfg%bc_right%btype == BC_DIRICHLET) then
            ! Affectation et calcul numérique
            u_bc = cfg%bc_right%u
          end if
          ! Affectation et calcul numérique
          rhs(dof) = diag_bc * u_bc
          cycle
        end if

        ! Affectation et calcul numérique
        if (use_gear) then
          u_inertial = rho_u * (2.0_dp * fields%u_old(i, j) - 0.5_dp * fields%u_nm1(i, j))
          val = (u_inertial / dt) * dvol
        else if (cfg%enable_ssp_rk3_momentum .and. allocated(fields%rhou_star)) then
          val = (fields%rhou_star(i, j) / dt) * dvol
        else
          val = (rho_u / dt) * fields%u_old(i, j) * dvol
        end if
        ! Affectation et calcul numérique
        val = val + rho_u * cfg%gx * dvol
        ! Affectation et calcul numérique
        val = val + fields%fx_sigma(i, j) * dvol

        if (use_conv .and. cfg%convective_linearization == CONV_LIN_NEWTON) then
          du_dx = (fields%u(i + 1, j) - fields%u(i - 1, j)) / (2.0_dp * dx)
          du_dy = (fields%u(i, j + 1) - fields%u(i, j - 1)) / (2.0_dp * dy)
          v_face = 0.25_dp * (fields%v(i - 1, j) + fields%v(i, j) + fields%v(i - 1, j + 1) + fields%v(i, j + 1))
          val = val + rho_u * (fields%u(i, j) * du_dx + v_face * du_dy) * dvol
        end if

        ! Évaluation de la condition logique
        if (cfg%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
            cfg%solver_type == SOLVER_AAL .or. &
            cfg%solver_type == SOLVER_CAAL) then
          ! Affectation et calcul numérique
          grad_p = (fields%p(i, j) - fields%p(i - 1, j)) * dy
          ! Affectation et calcul numérique
          val = val - grad_p
          if (use_caal_comp) then
            val = val + (s_caal(i, j) - s_caal(i - 1, j)) * dy
          end if
        end if

        ! Évaluation de la condition logique (cohérente avec l'extrapolation quadratique 3 points dans module_mpi_comm)
        if (j == mesh%ny_local .and. mesh%is_boundary_top .and. cfg%bc_top%btype == BC_DIRICHLET) then
          if (use_tens) then
             mu_N = fields%zeta_node(i, j + 1) - fields%eta_node(i, j + 1)
          else
             mu_N = fields%mu_node(i, j + 1)
          end if
          if (mesh%ny_local >= 2) then
             val = val + mu_N * ((8.0_dp / 3.0_dp) * cfg%bc_top%u / dy) * dx
          else
             val = val + mu_N * (2.0_dp * cfg%bc_top%u / dy) * dx
          end if
        end if
        ! Évaluation de la condition logique
        if (j == 1 .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_DIRICHLET) then
          if (has_bottom_rough_log_wall(cfg) .and. (.not. is_u_face_in_obstacle(mesh, cfg, i, j))) then
             val = val + bottom_rough_log_coeff(mesh, cfg, fields, i) * cfg%bc_bottom%u
          else
             if (use_tens) then
                mu_S = fields%zeta_node(i, j) - fields%eta_node(i, j)
             else
                mu_S = fields%mu_node(i, j)
             end if
             if (mesh%ny_local >= 2) then
                val = val + mu_S * ((8.0_dp / 3.0_dp) * cfg%bc_bottom%u / dy) * dx
             else
                val = val + mu_S * (2.0_dp * cfg%bc_bottom%u / dy) * dx
             end if
          end if
        end if

        ! Affectation et calcul numérique
        rhs(dof) = val
      end do
    end do

    ! =========================================================================
    ! 2. Second membre pour v
    ! =========================================================================
    v_offset = this%n_owned_u
    ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    do j = 1, v_ny
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, mesh%nx_local
        ! Affectation et calcul numérique
        dof = v_offset + (j - 1) * mesh%nx_local + i
        ! Calcul de la masse volumique locale ou interpolée aux faces
        rho_v = fields%rho_v(i, j)
        ! Affectation et calcul numérique
        diag_bc = (alpha_time * rho_v / dt) * dvol

        ! Évaluation de la condition logique
        if (is_v_face_in_obstacle(mesh, cfg, i, j)) then
          if (get_v_obstacle_perm(mesh, cfg, i, j) <= 1.0e-12_dp) then
            rhs(dof) = 0.0_dp
            cycle
          end if
        end if

        ! Affectation et calcul numérique
        if (j == 1 .and. mesh%is_boundary_bottom .and. &
            ! Affectation et calcul numérique
            (cfg%bc_bottom%btype == BC_DIRICHLET .or. cfg%bc_bottom%btype == BC_FREESLIP)) then
          ! Affectation et calcul numérique
          v_bc = 0.0_dp
          ! Affectation et calcul numérique
          if (cfg%bc_bottom%btype == BC_DIRICHLET) then
            if (trim(cfg%bc_bottom%profile) == "JET_INLET") then
              xc_jet = merge(cfg%bc_bottom%jet_center, 0.5_dp * mesh%lx, cfg%bc_bottom%jet_center > 0.0_dp)
              half_w_jet = merge(0.5_dp * cfg%bc_bottom%jet_width, 0.04_dp, cfg%bc_bottom%jet_width > 0.0_dp)
              v_bc = merge(cfg%bc_bottom%v, 0.0_dp, abs(x_center(mesh, i) - xc_jet) <= half_w_jet)
            else
              v_bc = cfg%bc_bottom%v
            end if
          end if
          ! Affectation et calcul numérique
          rhs(dof) = diag_bc * v_bc
          cycle
        end if

        ! Affectation et calcul numérique
        if (j == v_ny .and. mesh%is_boundary_top .and. &
            ! Affectation et calcul numérique
            (cfg%bc_top%btype == BC_DIRICHLET .or. cfg%bc_top%btype == BC_FREESLIP)) then
          ! Affectation et calcul numérique
          v_bc = 0.0_dp
          ! Évaluation du profil d'injecteur JET_INLET (Cas 3.3 Fluids 2021)
          if (trim(cfg%bc_top%profile) == "JET_INLET") then
             xc_jet = merge(cfg%bc_top%jet_center, 0.5_dp * mesh%lx, cfg%bc_top%jet_center > 0.0_dp)
             half_w_jet = merge(0.5_dp * cfg%bc_top%jet_width, 0.04_dp, cfg%bc_top%jet_width > 0.0_dp)
             T_v = 0.0_dp
             do p_offset = 1, mesh%nx_global
                if (abs((real(p_offset, dp) - 0.5_dp) * mesh%dx - xc_jet) <= half_w_jet) T_v = T_v + mesh%dx
             end do
             if (T_v < 1.0e-12_dp) T_v = 2.0_dp * half_w_jet
             if (abs(x_center(mesh, i) - xc_jet) <= half_w_jet) then
                v_bc = cfg%bc_top%v * (2.0_dp * half_w_jet) / T_v
             else
                v_bc = -cfg%bc_top%v * (2.0_dp * half_w_jet) / (mesh%lx - T_v)
             end if
          else if (cfg%bc_top%btype == BC_DIRICHLET) then
             v_bc = cfg%bc_top%v
          end if
          ! Affectation et calcul numérique
          rhs(dof) = diag_bc * v_bc
          cycle
        end if

        ! Affectation et calcul numérique
        if (use_gear) then
          v_inertial = rho_v * (2.0_dp * fields%v_old(i, j) - 0.5_dp * fields%v_nm1(i, j))
          val = (v_inertial / dt) * dvol
        else if (cfg%enable_ssp_rk3_momentum .and. allocated(fields%rhov_star)) then
          val = (fields%rhov_star(i, j) / dt) * dvol
        else
          val = (rho_v / dt) * fields%v_old(i, j) * dvol
        end if
        ! Affectation et calcul numérique
        val = val + rho_v * cfg%gy * dvol

        ! Poussée d'Archimède Boussinesq (incompressible uniquement ; déjà incluse via rho(p,T) en compressible)
        if (cfg%enable_energy .and. .not. cfg%compressible) then
          ! Affectation et calcul numérique
          T_v = 0.5_dp * (fields%T(i, j) + fields%T(i, j - 1))
          ! Affectation et calcul numérique
          val = val + merge(-1.0_dp, 1.0_dp, cfg%turbulence%fix_thermal_boussinesq_sign) * &
                      rho_v * cfg%beta * (T_v - cfg%T_ref) * cfg%gy * dvol
        end if

        ! Poussée d'Archimède sédimentaire Boussinesq (Palier P3, confinée à la phase eau si diphasique)
        if (cfg%sediment%enabled .and. .not. cfg%compressible .and. &
            trim(cfg%sediment%buoyancy_mode) == "BOUSSINESQ" .and. allocated(fields%S)) then
          c_v = 1.0_dp
          if (cfg%enable_two_phase .and. cfg%sediment%phase_confined) then
             c_dn = max(0.0_dp, min(1.0_dp, fields%C(i, j - 1)))
             c_up = max(0.0_dp, min(1.0_dp, fields%C(i, j)))
             if (min(c_dn, c_up) >= cfg%sediment%water_threshold) then
                c_v = 0.5_dp * (c_dn + c_up)
             else
                c_v = 0.0_dp
             end if
          end if
          if (c_v > 0.0_dp) then
             beta_s_eff = cfg%sediment%beta_s
             if (beta_s_eff < 0.0_dp) beta_s_eff = (cfg%sediment%rho_s - cfg%rho1) / max(1.0e-12_dp, cfg%rho1)
             s_v = 0.5_dp * (fields%S(i, j) + fields%S(i, j - 1))
             val = val + c_v * cfg%rho1 * beta_s_eff * (s_v - cfg%sediment%S_ref) * cfg%gy * dvol
          end if
        end if

        ! Affectation et calcul numérique
        val = val + fields%fy_sigma(i, j) * dvol

        if (use_conv .and. cfg%convective_linearization == CONV_LIN_NEWTON) then
          dv_dx = (fields%v(i + 1, j) - fields%v(i - 1, j)) / (2.0_dp * dx)
          dv_dy = (fields%v(i, j + 1) - fields%v(i, j - 1)) / (2.0_dp * dy)
          u_face = 0.25_dp * (fields%u(i, j - 1) + fields%u(i + 1, j - 1) + fields%u(i, j) + fields%u(i + 1, j))
          val = val + rho_v * (u_face * dv_dx + fields%v(i, j) * dv_dy) * dvol
        end if

        ! Évaluation de la condition logique
        if (cfg%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
            cfg%solver_type == SOLVER_AAL .or. &
            cfg%solver_type == SOLVER_CAAL) then
          ! Affectation et calcul numérique
          grad_p = (fields%p(i, j) - fields%p(i, j - 1)) * dx
          ! Affectation et calcul numérique
          val = val - grad_p
          if (use_caal_comp) then
            val = val + (s_caal(i, j) - s_caal(i, j - 1)) * dx
          end if
        end if

        ! Évaluation de la condition logique
        if (i == 1 .and. mesh%is_boundary_left .and. cfg%bc_left%btype == BC_DIRICHLET) then
          if (use_tens) then
             mu_W = fields%zeta_node(i, j) - fields%eta_node(i, j)
          else
             mu_W = fields%mu_node(i, j)
          end if
          val = val + mu_W * (2.0_dp * cfg%bc_left%v / dx) * dy
        end if
        ! Évaluation de la condition logique
        if (i == mesh%nx_local .and. mesh%is_boundary_right .and. cfg%bc_right%btype == BC_DIRICHLET) then
          if (use_tens) then
             mu_E = fields%zeta_node(i + 1, j) - fields%eta_node(i + 1, j)
          else
             mu_E = fields%mu_node(i + 1, j)
          end if
          val = val + mu_E * (2.0_dp * cfg%bc_right%v / dx) * dy
        end if

        ! Affectation et calcul numérique
        rhs(dof) = val
      end do
    end do

    ! =========================================================================
    ! 3. Second membre pour p (si monolithique)
    ! =========================================================================
    if (cfg%solver_type == SOLVER_MONOLITHIC) then
      ! Affectation et calcul numérique
      p_offset = this%n_owned_u + this%n_owned_v
      ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
      do j = 1, mesh%ny_local
        ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
        do i = 1, mesh%nx_local
          ! Affectation et calcul numérique
          dof = p_offset + (j - 1) * mesh%nx_local + i
          if (cfg%compressible) then
             rhs(dof) = (fields%chi_T(i, j) / dt) * fields%p(i, j) * dvol
             if (cfg%enable_energy) then
                c_frac = merge(max(0.0_dp, min(1.0_dp, fields%C(i, j))), 1.0_dp, cfg%enable_two_phase)
                b1 = eos_compute_beta_thermal(cfg%eos1_type, fields%p(i, j), fields%T(i, j), fields%rho(i, j), &
                                              cfg%gamma1, cfg%cv1, cfg%r_gas1, cfg%p_inf1)
                if (cfg%enable_two_phase) then
                   b2 = eos_compute_beta_thermal(cfg%eos2_type, fields%p(i, j), fields%T(i, j), fields%rho(i, j), &
                                                 cfg%gamma2, cfg%cv2, cfg%r_gas2, cfg%p_inf2)
                else
                   b2 = b1
                end if
                beta_th = c_frac * b1 + (1.0_dp - c_frac) * b2
                T_prev = fields%T_nm1(i, j)
                rhs(dof) = rhs(dof) - beta_th * ((fields%T(i, j) - T_prev) / dt) * dvol
             end if
          else
             rhs(dof) = 0.0_dp
          end if
        end do
      end do
    end if
    if (allocated(s_caal)) deallocate(s_caal)
  end subroutine ns_assemble_rhs

  !-----------------------------------------------------------------------------
  ! Calcul du champ de pénalité adaptatif r(t, M) (Vincent et al. 2004, Éq. 14 + C-AAL)
  !-----------------------------------------------------------------------------
  subroutine ns_compute_adaptative_r_al(this, mesh, cfg, fields, dt)
    class(navier_stokes_t), intent(in) :: this
    type(mesh_2d_t), intent(in)        :: mesh
    type(config_t), intent(in)         :: cfg
    type(flow_fields_t), intent(inout) :: fields
    real(dp), intent(in)               :: dt

    integer  :: i, j, i_w, i_e, j_s, j_n
    real(dp) :: dx, dy, h_min, L0, t0, u0, g_norm, sigma_val, mu_max, u_grav, u_cap
    real(dp) :: loc_u_max, u_max, uc, vc, spd, u_loc, dt_safe
    real(dp) :: dx_span, dy_span, gp_x, gp_y, gp_mag
    real(dp) :: c_loc, c_min_nb, c_max_nb
    real(dp) :: rho_M, mu_M, t_unsteady, t_inert, t_grav, t_press, t_visc, t_cap, t_brinkman, r_loc
    real(dp) :: a_in, a_conv, a_visc, a_brink, a_loc, geom_al, visc_fac
    real(dp) :: alpha_time, dvol
    logical  :: is_iface, use_conv, use_tens

    if (.not. allocated(fields%r_aal)) then
      allocate(fields%r_aal(0:mesh%nx_local+1, 0:mesh%ny_local+1))
    end if

    if (.not. cfg%adaptative_al) then
      do j = 0, mesh%ny_local + 1
        do i = 0, mesh%nx_local + 1
          r_loc = cfg%r_al
          if ((cfg%solver_type == SOLVER_CAAL .or. (cfg%compressible .and. cfg%solver_type /= SOLVER_AAL)) .and. &
              dt > 1.0e-30_dp .and. allocated(fields%chi_T)) then
            if (fields%chi_T(i, j) > 1.0e-15_dp) then
              r_loc = r_loc / (1.0_dp + r_loc * (fields%chi_T(i, j) / dt))
            end if
          end if
          fields%r_aal(i, j) = r_loc
        end do
      end do
      return
    end if

    dx = mesh%dx; dy = mesh%dy
    h_min = min(dx, dy)
    dt_safe = max(dt, 1.0e-15_dp)
    L0 = merge(cfg%l0_ref, min(mesh%lx, mesh%ly), cfg%l0_ref > 0.0_dp)
    t0 = merge(cfg%t0_ref, dt_safe, cfg%t0_ref > 0.0_dp)
    g_norm = sqrt(cfg%gx**2 + cfg%gy**2)
    sigma_val = merge(cfg%sigma, 0.0_dp, cfg%enable_two_phase .and. cfg%enable_surface_tension)
    alpha_time = merge(1.5_dp, 1.0_dp, &
                       (.not. cfg%enable_ssp_rk3_momentum) .and. &
                       cfg%time_scheme == TIME_SCHEME_GEAR .and. fields%has_nm1)
    dvol = dx * dy

    call sync_cell_scalar(mesh, fields%p)
    if (sigma_val > 0.0_dp) call sync_cell_scalar(mesh, fields%C)

    loc_u_max = 0.0_dp
    do j = 1, mesh%ny_local
      do i = 1, mesh%nx_local
        uc = 0.5_dp * (fields%u(i, j) + fields%u(i + 1, j))
        vc = 0.5_dp * (fields%v(i, j) + fields%v(i, j + 1))
        spd = sqrt(uc * uc + vc * vc)
        if (spd > loc_u_max) loc_u_max = spd
      end do
    end do
    u_max = global_max(mesh, loc_u_max)

    if (cfg%u0_ref > 0.0_dp) then
      u0 = cfg%u0_ref
    else
      if (g_norm > 0.0_dp) then
        u_grav = 1.0e-7_dp * max(1.0_dp, sqrt(g_norm * L0))
      else
        u_grav = 1.0e-12_dp
      end if
      if (u_max > u_grav) then
        u0 = max(0.1_dp * u_max, 1.0e-6_dp)
      else
        u_grav = merge(sqrt(g_norm * L0), 0.0_dp, g_norm > 0.0_dp)
        mu_max = max(cfg%mu1, cfg%mu2)
        u_cap  = merge(sigma_val / mu_max, 0.0_dp, sigma_val > 0.0_dp .and. mu_max > 1.0e-30_dp)
        u0 = max(u_grav, u_cap, L0 / max(t0, 1.0e-12_dp), 1.0e-6_dp)
      end if
    end if

    use_tens = (cfg%viscous_model == VISCOUS_TENSORIAL) .and. allocated(fields%kappa_v) .and. allocated(fields%zeta_node)
    if (cfg%aal_mode == AAL_ALGEBRAIC) then
      ! 3AL algébrique (Vincent et al., JCP 256, 2014, §2.3.2 Éq. 10)
      geom_al  = max(1.0e-30_dp, dvol / (h_min * h_min))
      visc_fac = merge(4.0_dp / 3.0_dp, 2.0_dp, cfg%compressible)
      use_conv = cfg%enable_convection .and. (.not. (cfg%compressible .and. cfg%enable_ssp_rk3_momentum))
      do j = 1, mesh%ny_local
        do i = 1, mesh%nx_local
          rho_M = fields%rho(i, j)
          mu_M  = fields%mu(i, j)
          uc = 0.5_dp * (fields%u(i, j) + fields%u(i + 1, j))
          vc = 0.5_dp * (fields%v(i, j) + fields%v(i, j + 1))
          spd = sqrt(uc * uc + vc * vc)
          a_in   = alpha_time * rho_M * dvol / dt_safe
          a_conv = merge(rho_M * spd * max(dx, dy), 0.0_dp, use_conv)
          if (use_tens) then
            a_visc = max(abs(fields%kappa_v(i, j) + fields%lambda_v(i, j)) * max(dy / dx, dx / dy), &
                         abs(fields%zeta_node(i, j) - fields%eta_node(i, j)) * max(dy / dx, dx / dy), &
                         abs(fields%eta_node(i, j)) * max(dy / dx, dx / dy))
          else
            a_visc = visc_fac * mu_M * max(dy / dx, dx / dy)
          end if
          a_brink = max(get_u_brinkman_coeff(mesh, cfg, fields, i, j, dvol), &
                        get_u_brinkman_coeff(mesh, cfg, fields, i + 1, j, dvol), &
                        get_v_brinkman_coeff(mesh, cfg, fields, i, j, dvol), &
                        get_v_brinkman_coeff(mesh, cfg, fields, i, j + 1, dvol))
          a_loc = max(a_in, a_conv, a_visc, a_brink)
          r_loc = max(1.0e-12_dp, cfg%k_aal * a_loc / geom_al)
          if ((cfg%solver_type == SOLVER_CAAL .or. (cfg%compressible .and. cfg%solver_type /= SOLVER_AAL)) .and. &
              dt > 1.0e-30_dp .and. allocated(fields%chi_T)) then
            if (fields%chi_T(i, j) > 1.0e-15_dp) then
              r_loc = r_loc / (1.0_dp + r_loc * (fields%chi_T(i, j) / dt))
            end if
          end if
          fields%r_aal(i, j) = r_loc
        end do
      end do
    else
      ! AAL Physique (Vincent et al., C&F 33, 2004, Éq. 14) : gradient local de p et capillarité bandée
      do j = 1, mesh%ny_local
        j_s = merge(1, j - 1, j == 1 .and. mesh%is_boundary_bottom)
        j_n = merge(mesh%ny_local, j + 1, j == mesh%ny_local .and. mesh%is_boundary_top)
        dy_span = max(dy, real(j_n - j_s, dp) * dy)
        do i = 1, mesh%nx_local
          i_w = merge(1, i - 1, i == 1 .and. mesh%is_boundary_left)
          i_e = merge(mesh%nx_local, i + 1, i == mesh%nx_local .and. mesh%is_boundary_right)
          dx_span = max(dx, real(i_e - i_w, dp) * dx)
          rho_M = fields%rho(i, j)
          mu_M  = fields%mu(i, j)
          uc = 0.5_dp * (fields%u(i, j) + fields%u(i + 1, j))
          vc = 0.5_dp * (fields%v(i, j) + fields%v(i, j + 1))
          u_loc = merge(cfg%u0_ref, max(sqrt(uc * uc + vc * vc), u0), cfg%u0_ref > 0.0_dp)

          t_unsteady = alpha_time * rho_M * (L0 * L0) / max(t0, 1.0e-30_dp)
          t_inert    = rho_M * u_loc * L0
          t_grav     = rho_M * (L0 * L0 / u_loc) * g_norm
          if (cfg%p0_ref > 0.0_dp) then
            t_press = (cfg%p0_ref * L0) / u_loc
          else
            gp_x = (fields%p(i_e, j) - fields%p(i_w, j)) / dx_span
            gp_y = (fields%p(i, j_n) - fields%p(i, j_s)) / dy_span
            gp_mag = sqrt(gp_x * gp_x + gp_y * gp_y)
            t_press = gp_mag * (L0 * L0) / u_loc
          end if
          t_visc = mu_M
          if (use_tens) then
            t_visc = max(t_visc, 0.5_dp * abs(fields%kappa_v(i, j)), abs(fields%lambda_v(i, j)), &
                         0.5_dp * abs(fields%zeta_node(i, j)), abs(fields%eta_node(i, j)))
          end if
          t_cap  = 0.0_dp
          if (sigma_val > 0.0_dp) then
            c_loc = fields%C(i, j)
            c_min_nb = min(c_loc, fields%C(i_w, j), fields%C(i_e, j), fields%C(i, j_s), fields%C(i, j_n))
            c_max_nb = max(c_loc, fields%C(i_w, j), fields%C(i_e, j), fields%C(i, j_s), fields%C(i, j_n))
            is_iface = (c_max_nb - c_min_nb > 1.0e-3_dp) .or. (c_loc > 1.0e-3_dp .and. c_loc < 1.0_dp - 1.0e-3_dp)
            if (is_iface) t_cap = sigma_val / u_loc
          end if
          t_brinkman = 0.0_dp
          block
            real(dp) :: inv_k_cell
            inv_k_cell = get_cell_brinkman_inv_perm(mesh, cfg, fields, i, j)
            if (inv_k_cell > 0.0_dp) then
              t_brinkman = laminar_mu_cell(fields, i, j) * (L0 * L0) * inv_k_cell
            end if
          end block

          r_loc = max(1.0e-12_dp, cfg%k_aal * max(t_unsteady, t_inert, t_grav, t_press, t_visc, t_brinkman, t_cap))
          if ((cfg%solver_type == SOLVER_CAAL .or. (cfg%compressible .and. cfg%solver_type /= SOLVER_AAL)) .and. &
              dt > 1.0e-30_dp .and. allocated(fields%chi_T)) then
            if (fields%chi_T(i, j) > 1.0e-15_dp) then
              r_loc = r_loc / (1.0_dp + r_loc * (fields%chi_T(i, j) / dt))
            end if
          end if
          fields%r_aal(i, j) = r_loc
        end do
      end do
    end if

    call sync_cell_scalar(mesh, fields%r_aal)
  end subroutine ns_compute_adaptative_r_al

  !-----------------------------------------------------------------------------
  ! Mise à jour de la pression par l'étape d'Uzawa du Lagrangien augmenté (C-AAL / AAL)
  !-----------------------------------------------------------------------------
  subroutine ns_update_pressure_al(this, mesh, cfg, fields, dt)
    class(navier_stokes_t), intent(in) :: this
    type(mesh_2d_t), intent(in)        :: mesh
    type(config_t), intent(in)         :: cfg
    type(flow_fields_t), intent(inout) :: fields
    real(dp), intent(in), optional     :: dt

    integer  :: i, j
    real(dp) :: dx, dy, div_val, r_loc, dt_val, chi_dt, resid_comp
    real(dp) :: uc, vc, dp_dx, dp_dy, dT_dx, dT_dy, beta_th, b1, b2, c_frac, T_prev

    dx = mesh%dx
    dy = mesh%dy
    dt_val = 0.0_dp
    if (present(dt)) dt_val = dt

    do j = 1, mesh%ny_local
      do i = 1, mesh%nx_local
        div_val = (fields%u(i + 1, j) - fields%u(i, j)) / dx + &
                  (fields%v(i, j + 1) - fields%v(i, j)) / dy
        if (cfg%adaptative_al .and. allocated(fields%r_aal)) then
          r_loc = fields%r_aal(i, j)
        else
          r_loc = cfg%r_al
        end if
        if ((cfg%solver_type == SOLVER_CAAL .or. (cfg%compressible .and. cfg%solver_type /= SOLVER_AAL)) .and. &
            dt_val > 1.0e-30_dp .and. allocated(fields%chi_T)) then
          if (fields%chi_T(i, j) > 1.0e-15_dp) then
            chi_dt = fields%chi_T(i, j) / dt_val
            uc = 0.5_dp * (fields%u(i, j) + fields%u(i + 1, j))
            vc = 0.5_dp * (fields%v(i, j) + fields%v(i, j + 1))
            dp_dx = (fields%p_old(i + 1, j) - fields%p_old(i - 1, j)) / (2.0_dp * dx)
            dp_dy = (fields%p_old(i, j + 1) - fields%p_old(i, j - 1)) / (2.0_dp * dy)
            resid_comp = div_val + chi_dt * (fields%p(i, j) - fields%p_old(i, j)) + &
                         fields%chi_T(i, j) * (uc * dp_dx + vc * dp_dy)
            if (cfg%enable_energy) then
               c_frac = merge(max(0.0_dp, min(1.0_dp, fields%C(i, j))), 1.0_dp, cfg%enable_two_phase)
               b1 = eos_compute_beta_thermal(cfg%eos1_type, fields%p_old(i, j), fields%T(i, j), fields%rho(i, j), &
                                             cfg%gamma1, cfg%cv1, cfg%r_gas1, cfg%p_inf1)
               if (cfg%enable_two_phase) then
                  b2 = eos_compute_beta_thermal(cfg%eos2_type, fields%p_old(i, j), fields%T(i, j), fields%rho(i, j), &
                                                cfg%gamma2, cfg%cv2, cfg%r_gas2, cfg%p_inf2)
               else
                  b2 = b1
               end if
               beta_th = c_frac * b1 + (1.0_dp - c_frac) * b2
               T_prev = fields%T_nm1(i, j)
               dT_dx = (fields%T(i + 1, j) - fields%T(i - 1, j)) / (2.0_dp * dx)
               dT_dy = (fields%T(i, j + 1) - fields%T(i, j - 1)) / (2.0_dp * dy)
               resid_comp = resid_comp + beta_th * ((fields%T(i, j) - T_prev) / dt_val + uc * dT_dx + vc * dT_dy)
            end if
            fields%p(i, j) = fields%p(i, j) - r_loc * resid_comp
          else
            fields%p(i, j) = fields%p(i, j) - r_loc * div_val
          end if
        else
          fields%p(i, j) = fields%p(i, j) - r_loc * div_val
        end if
      end do
    end do

    call sync_cell_scalar(mesh, fields%p)
  end subroutine ns_update_pressure_al

  !-----------------------------------------------------------------------------
  ! Assemblage des diagonales pour le préconditionnement Jacobi
  !-----------------------------------------------------------------------------
  subroutine ns_assemble_preconditioner_blocks(this, mesh, cfg, fields, dt)
    class(navier_stokes_t), intent(inout) :: this
    type(mesh_2d_t), intent(in)           :: mesh
    type(config_t), intent(in)            :: cfg
    type(flow_fields_t), intent(in)       :: fields
    real(dp), intent(in)                  :: dt

    real(dp) :: dx, dy, dvol, dt_safe, rho_u, rho_v, alpha_time, du_dx, dv_dy
    real(dp) :: Du, Dv, mu_e, mu_w, mu_n, mu_s
    real(dp) :: cE, cW, cN, cS, cN_raw, cS_raw, cN_visc, cS_visc, diag_wall_y, cN_extra, cS_extra
    real(dp) :: cE_raw, cW_raw, cE_visc, cW_visc, diag_wall_x
    real(dp) :: F_E, F_W, F_N, F_S, conv_diag, conv_W, conv_E, conv_S, conv_N
    real(dp) :: al_E, al_W, al_N, al_S, r_E, r_W, r_N, r_S, brink, newt, mu_avg_obs, aP, perm_obs
    real(dp) :: reg_p, diag_comp, visc_elong_coeff
    real(dp) :: u_aP_2d(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp) :: v_aP_2d(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    integer  :: i, j, dof, u_nx, v_ny, nx, ny, dof_u, dof_v
    logical  :: is_wall, is_solid_obs, is_al, use_conv, use_tens

    dt_safe = merge(dt, 1.0_dp, dt > 1.0e-30_dp)
    use_conv = cfg%enable_convection .and. (.not. (cfg%compressible .and. cfg%enable_ssp_rk3_momentum))
    use_tens = (cfg%viscous_model == VISCOUS_TENSORIAL) .and. allocated(fields%kappa_v) .and. allocated(fields%zeta_node)
    if ((.not. cfg%enable_ssp_rk3_momentum) .and. cfg%time_scheme == TIME_SCHEME_GEAR .and. fields%has_nm1) then
      alpha_time = 1.5_dp
    else
      alpha_time = 1.0_dp
    end if
    visc_elong_coeff = merge(4.0_dp / 3.0_dp, 2.0_dp, cfg%compressible)
    is_al = (cfg%solver_type == SOLVER_AUGMENTED_LAGRANGIAN .or. &
             cfg%solver_type == SOLVER_AAL .or. &
             cfg%solver_type == SOLVER_CAAL)

    dx = mesh%dx
    dy = mesh%dy
    dvol = dx * dy
    nx = mesh%nx_local
    ny = mesh%ny_local

    u_nx = nx
    if (mesh%is_boundary_right) u_nx = u_nx + 1

    v_ny = ny
    if (mesh%is_boundary_top) v_ny = v_ny + 1

    u_aP_2d = 1.0_dp
    v_aP_2d = 1.0_dp

    ! 1. Diagonale et Stencil Bloc u (viscosite harmonique aux noeuds + convection M-matrice)
    do j = 1, ny
      do i = 1, u_nx
        dof = (j - 1) * u_nx + i
        rho_u = fields%rho_u(i, j)
        Du = (alpha_time * rho_u / dt_safe) * dvol
        if (Du <= 1.0e-30_dp) Du = 1.0_dp

        is_solid_obs = is_u_face_in_obstacle(mesh, cfg, i, j) .and. (get_u_obstacle_perm(mesh, cfg, i, j) <= 1.0e-12_dp)
        if (i == 1 .and. mesh%is_boundary_left) then
          this%diag_u(dof) = Du
          u_aP_2d(i, j) = Du
          this%u_aW(dof) = 0.0_dp; this%u_aN(dof) = 0.0_dp; this%u_aS(dof) = 0.0_dp
          this%u_aE(dof) = merge(Du, 0.0_dp, cfg%bc_left%btype == BC_NEUMANN .and. u_nx >= 2)
          this%u_aP(dof) = Du
          cycle
        end if
        if (i == u_nx .and. mesh%is_boundary_right) then
          this%diag_u(dof) = Du
          u_aP_2d(i, j) = Du
          this%u_aE(dof) = 0.0_dp; this%u_aN(dof) = 0.0_dp; this%u_aS(dof) = 0.0_dp
          this%u_aW(dof) = merge(Du, 0.0_dp, cfg%bc_right%btype == BC_NEUMANN .and. u_nx >= 2)
          this%u_aP(dof) = Du
          cycle
        end if
        if (is_solid_obs) then
          this%diag_u(dof) = Du
          u_aP_2d(i, j) = Du
          this%u_aE(dof) = 0.0_dp; this%u_aW(dof) = 0.0_dp
          this%u_aN(dof) = 0.0_dp; this%u_aS(dof) = 0.0_dp
          this%u_aP(dof) = Du
          cycle
        end if

        if (use_tens) then
          cE     = max(0.0_dp, fields%kappa_v(i, j)     + fields%lambda_v(i, j))     * (dy / dx)
          cW     = max(0.0_dp, fields%kappa_v(i - 1, j) + fields%lambda_v(i - 1, j)) * (dy / dx)
          cN_raw = max(0.0_dp, fields%zeta_node(i, j + 1) - fields%eta_node(i, j + 1)) * (dx / dy)
          cS_raw = max(0.0_dp, fields%zeta_node(i, j)     - fields%eta_node(i, j))     * (dx / dy)
        else
          mu_e = fields%mu(i, j)
          mu_w = fields%mu(i - 1, j)
          cE = visc_elong_coeff * mu_e * (dy / dx)
          cW = visc_elong_coeff * mu_w * (dy / dx)
          cN_raw = fields%mu_node(i, j + 1) * (dx / dy)
          cS_raw = fields%mu_node(i, j)     * (dx / dy)
        end if

        cN_visc = cN_raw
        cS_visc = cS_raw
        diag_wall_y = 0.0_dp
        cN_extra = 0.0_dp
        cS_extra = 0.0_dp

        if (j == 1 .and. mesh%is_boundary_bottom) then
          if (cfg%bc_bottom%btype == BC_DIRICHLET) then
            if (has_bottom_rough_log_wall(cfg) .and. (.not. is_u_face_in_obstacle(mesh, cfg, i, j))) then
              diag_wall_y = diag_wall_y + bottom_rough_log_coeff(mesh, cfg, fields, i)
            else if (ny >= 2) then
              diag_wall_y = diag_wall_y + 3.0_dp * cS_raw
              cN_extra    = cN_extra + cS_raw / 3.0_dp
            else
              diag_wall_y = diag_wall_y + 2.0_dp * cS_raw
            end if
          end if
          cS_visc = 0.0_dp
        end if
        if (j == ny .and. mesh%is_boundary_top) then
          if (cfg%bc_top%btype == BC_DIRICHLET) then
            if (ny >= 2) then
              diag_wall_y = diag_wall_y + 3.0_dp * cN_raw
              cS_extra    = cS_extra + cN_raw / 3.0_dp
            else
              diag_wall_y = diag_wall_y + 2.0_dp * cN_raw
            end if
          end if
          cN_visc = 0.0_dp
        end if

        conv_diag = 0.0_dp; conv_W = 0.0_dp; conv_E = 0.0_dp; conv_S = 0.0_dp; conv_N = 0.0_dp
        if (use_conv) then
          call compute_u_conv_fluxes(mesh, cfg, fields, i, j, dx, dy, F_E, F_W, F_N, F_S)
          conv_diag = rho_u * (max(F_E, 0.0_dp) + max(-F_W, 0.0_dp) + max(F_N, 0.0_dp) + max(-F_S, 0.0_dp))
          conv_E = rho_u * max(-F_E, 0.0_dp)
          conv_W = rho_u * max(F_W, 0.0_dp)
          conv_N = merge(0.0_dp, rho_u * max(-F_N, 0.0_dp), j == ny .and. mesh%is_boundary_top)
          conv_S = merge(0.0_dp, rho_u * max(F_S, 0.0_dp), j == 1  .and. mesh%is_boundary_bottom)
        end if

        al_E = 0.0_dp; al_W = 0.0_dp
        if (is_al) then
          if (cfg%adaptative_al .and. allocated(fields%r_aal)) then
            r_E = fields%r_aal(i, j); r_W = fields%r_aal(i - 1, j)
          else
            r_E = cfg%r_al; r_W = cfg%r_al
          end if
          al_E = r_E * (dy / dx)
          al_W = r_W * (dy / dx)
        end if

        brink = get_u_brinkman_coeff(mesh, cfg, fields, i, j, dvol)

        newt = 0.0_dp
        if (use_conv .and. cfg%convective_linearization == CONV_LIN_NEWTON) then
          du_dx = (fields%u(i + 1, j) - fields%u(i - 1, j)) / (2.0_dp * dx)
          newt = rho_u * max(0.0_dp, du_dx) * dvol
        end if

        this%u_aW(dof) = cW + conv_W + al_W
        this%u_aE(dof) = cE + conv_E + al_E
        this%u_aS(dof) = cS_visc + conv_S + cS_extra
        this%u_aN(dof) = cN_visc + conv_N + cN_extra

        aP = Du + diag_wall_y + conv_diag + brink + newt + cW + cE + cS_visc + cN_visc + al_W + al_E
        if (aP <= 1.0e-15_dp) aP = 1.0_dp

        this%diag_u(dof) = aP
        this%u_aP(dof) = aP
        u_aP_2d(i, j) = aP
      end do
    end do
    call sync_u(mesh, u_aP_2d)

    ! 2. Diagonale et Stencil Bloc v
    do j = 1, v_ny
      do i = 1, nx
        dof = (j - 1) * nx + i
        rho_v = fields%rho_v(i, j)
        Dv = (alpha_time * rho_v / dt_safe) * dvol
        if (Dv <= 1.0e-30_dp) Dv = 1.0_dp

        is_solid_obs = is_v_face_in_obstacle(mesh, cfg, i, j) .and. (get_v_obstacle_perm(mesh, cfg, i, j) <= 1.0e-12_dp)
        is_wall = (j == 1 .and. mesh%is_boundary_bottom .and. &
                   (cfg%bc_bottom%btype == BC_DIRICHLET .or. cfg%bc_bottom%btype == BC_FREESLIP)) .or. &
                  (j == v_ny .and. mesh%is_boundary_top .and. &
                   (cfg%bc_top%btype == BC_DIRICHLET .or. cfg%bc_top%btype == BC_FREESLIP)) .or. &
                  is_solid_obs
        if (is_wall) then
          this%diag_v(dof) = Dv
          v_aP_2d(i, j) = Dv
          this%v_aE(dof) = 0.0_dp; this%v_aW(dof) = 0.0_dp
          this%v_aN(dof) = 0.0_dp; this%v_aS(dof) = 0.0_dp
          this%v_aP(dof) = Dv
          cycle
        end if
        if (j == 1 .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_NEUMANN .and. v_ny >= 2) then
          this%diag_v(dof) = Dv
          v_aP_2d(i, j) = Dv
          this%v_aE(dof) = 0.0_dp; this%v_aW(dof) = 0.0_dp; this%v_aS(dof) = 0.0_dp
          this%v_aN(dof) = Dv
          this%v_aP(dof) = Dv
          cycle
        end if
        if (j == v_ny .and. mesh%is_boundary_top .and. cfg%bc_top%btype == BC_NEUMANN .and. v_ny >= 2) then
          this%diag_v(dof) = Dv
          v_aP_2d(i, j) = Dv
          this%v_aE(dof) = 0.0_dp; this%v_aW(dof) = 0.0_dp; this%v_aN(dof) = 0.0_dp
          this%v_aS(dof) = Dv
          this%v_aP(dof) = Dv
          cycle
        end if

        if (use_tens) then
          cN     = max(0.0_dp, fields%kappa_v(i, j)     + fields%lambda_v(i, j))     * (dx / dy)
          cS     = max(0.0_dp, fields%kappa_v(i, j - 1) + fields%lambda_v(i, j - 1)) * (dx / dy)
          cE_raw = max(0.0_dp, fields%zeta_node(i + 1, j) - fields%eta_node(i + 1, j)) * (dy / dx)
          cW_raw = max(0.0_dp, fields%zeta_node(i, j)     - fields%eta_node(i, j))     * (dy / dx)
        else
          mu_n = fields%mu(i, j)
          mu_s = fields%mu(i, j - 1)
          cN = visc_elong_coeff * mu_n * (dx / dy)
          cS = visc_elong_coeff * mu_s * (dx / dy)
          cE_raw = fields%mu_node(i + 1, j) * (dy / dx)
          cW_raw = fields%mu_node(i, j)     * (dy / dx)
        end if

        cE_visc = cE_raw
        cW_visc = cW_raw
        diag_wall_x = 0.0_dp

        if (i == 1 .and. mesh%is_boundary_left) then
          if (cfg%bc_left%btype == BC_DIRICHLET) diag_wall_x = diag_wall_x + 2.0_dp * cW_raw
          cW_visc = 0.0_dp
        end if
        if (i == nx .and. mesh%is_boundary_right) then
          if (cfg%bc_right%btype == BC_DIRICHLET) diag_wall_x = diag_wall_x + 2.0_dp * cE_raw
          cE_visc = 0.0_dp
        end if

        conv_diag = 0.0_dp; conv_W = 0.0_dp; conv_E = 0.0_dp; conv_S = 0.0_dp; conv_N = 0.0_dp
        if (use_conv) then
          call compute_v_conv_fluxes(mesh, cfg, fields, i, j, dx, dy, F_E, F_W, F_N, F_S)
          conv_diag = rho_v * (max(F_E, 0.0_dp) + max(-F_W, 0.0_dp) + max(F_N, 0.0_dp) + max(-F_S, 0.0_dp))
          conv_E = merge(0.0_dp, rho_v * max(-F_E, 0.0_dp), i == nx .and. mesh%is_boundary_right)
          conv_W = merge(0.0_dp, rho_v * max(F_W, 0.0_dp),  i == 1  .and. mesh%is_boundary_left)
          conv_N = rho_v * max(-F_N, 0.0_dp)
          conv_S = rho_v * max(F_S, 0.0_dp)
        end if

        al_N = 0.0_dp; al_S = 0.0_dp
        if (is_al) then
          if (cfg%adaptative_al .and. allocated(fields%r_aal)) then
            r_N = fields%r_aal(i, j); r_S = fields%r_aal(i, j - 1)
          else
            r_N = cfg%r_al; r_S = cfg%r_al
          end if
          al_N = r_N * (dx / dy)
          al_S = r_S * (dx / dy)
        end if

        brink = get_v_brinkman_coeff(mesh, cfg, fields, i, j, dvol)

        newt = 0.0_dp
        if (use_conv .and. cfg%convective_linearization == CONV_LIN_NEWTON) then
          dv_dy = (fields%v(i, j + 1) - fields%v(i, j - 1)) / (2.0_dp * dy)
          newt = rho_v * max(0.0_dp, dv_dy) * dvol
        end if

        this%v_aW(dof) = cW_visc + conv_W
        this%v_aE(dof) = cE_visc + conv_E
        this%v_aS(dof) = cS + conv_S + al_S
        this%v_aN(dof) = cN + conv_N + al_N

        aP = Dv + diag_wall_x + conv_diag + brink + newt + cW_visc + cE_visc + cS + cN + al_S + al_N
        if (aP <= 1.0e-15_dp) aP = 1.0_dp

        this%diag_v(dof) = aP
        this%v_aP(dof) = aP
        v_aP_2d(i, j) = aP
      end do
    end do
    call sync_v(mesh, v_aP_2d)

    ! 3 & 4. Diagonale p et Complément de Schur S + PCD A_p^(1/rho)
    if (cfg%solver_type == SOLVER_MONOLITHIC .and. allocated(this%schur_aP)) then
      this%schur_aE = 0.0_dp; this%schur_aW = 0.0_dp; this%schur_aN = 0.0_dp; this%schur_aS = 0.0_dp
      this%pcd_aE   = 0.0_dp; this%pcd_aW   = 0.0_dp; this%pcd_aN   = 0.0_dp; this%pcd_aS   = 0.0_dp

      do j = 1, ny
        do i = 1, nx
          dof = (j - 1) * nx + i

          is_wall = (i == 1 .and. mesh%is_boundary_left .and. &
                     (cfg%bc_left%btype == BC_DIRICHLET .or. cfg%bc_left%btype == BC_FREESLIP)) .or. &
                    (is_u_face_in_obstacle(mesh, cfg, i, j) .and. get_u_obstacle_perm(mesh, cfg, i, j) <= 1.0e-12_dp)
          if (.not. is_wall) then
            Du = u_aP_2d(i, j)
            this%schur_aW(i, j) = (dy * dy) / max(1.0e-30_dp, Du)
            this%pcd_aW(i, j)   = (dy / dx) / max(1.0e-12_dp, fields%rho_u(i, j))
          end if

          is_wall = (i == nx .and. mesh%is_boundary_right .and. &
                     (cfg%bc_right%btype == BC_DIRICHLET .or. cfg%bc_right%btype == BC_FREESLIP)) .or. &
                    (is_u_face_in_obstacle(mesh, cfg, i + 1, j) .and. get_u_obstacle_perm(mesh, cfg, i + 1, j) <= 1.0e-12_dp)
          if (.not. is_wall) then
            Du = u_aP_2d(i + 1, j)
            this%schur_aE(i, j) = (dy * dy) / max(1.0e-30_dp, Du)
            this%pcd_aE(i, j)   = (dy / dx) / max(1.0e-12_dp, fields%rho_u(i + 1, j))
          end if

          is_wall = (j == 1 .and. mesh%is_boundary_bottom .and. &
                     (cfg%bc_bottom%btype == BC_DIRICHLET .or. cfg%bc_bottom%btype == BC_FREESLIP)) .or. &
                    (is_v_face_in_obstacle(mesh, cfg, i, j) .and. get_v_obstacle_perm(mesh, cfg, i, j) <= 1.0e-12_dp)
          if (.not. is_wall) then
            Dv = v_aP_2d(i, j)
            this%schur_aS(i, j) = (dx * dx) / max(1.0e-30_dp, Dv)
            this%pcd_aS(i, j)   = (dx / dy) / max(1.0e-12_dp, fields%rho_v(i, j))
          end if

          is_wall = (j == ny .and. mesh%is_boundary_top .and. &
                     (cfg%bc_top%btype == BC_DIRICHLET .or. cfg%bc_top%btype == BC_FREESLIP)) .or. &
                    (is_v_face_in_obstacle(mesh, cfg, i, j + 1) .and. get_v_obstacle_perm(mesh, cfg, i, j + 1) <= 1.0e-12_dp)
          if (.not. is_wall) then
            Dv = v_aP_2d(i, j + 1)
            this%schur_aN(i, j) = (dx * dx) / max(1.0e-30_dp, Dv)
            this%pcd_aN(i, j)   = (dx / dy) / max(1.0e-12_dp, fields%rho_v(i, j + 1))
          end if

          diag_comp = merge((fields%chi_T(i, j) / dt_safe) * dvol, 0.0_dp, cfg%compressible)
          reg_p = merge(1.0e-10_dp * dvol, 1.0e-12_dp * dvol, mesh%rank == 0 .and. i == 1 .and. j == 1 .and. .not. cfg%compressible)

          this%schur_aP(i, j) = this%schur_aW(i, j) + this%schur_aE(i, j) + &
                                this%schur_aS(i, j) + this%schur_aN(i, j) + diag_comp + reg_p
          this%pcd_aP(i, j)   = this%pcd_aW(i, j) + this%pcd_aE(i, j) + &
                                this%pcd_aS(i, j) + this%pcd_aN(i, j) + max(1.0e-12_dp * dvol, reg_p)
          this%diag_p(dof) = this%schur_aP(i, j)
        end do
      end do

      if (this%schur_mg%is_init) then
        call mg_update_operator_2d(this%schur_mg, this%schur_aW, this%schur_aE, this%schur_aS, this%schur_aN, this%schur_aP)
      end if
      if (this%pcd_mg%is_init) then
        call mg_update_operator_2d(this%pcd_mg, this%pcd_aW, this%pcd_aE, this%pcd_aS, this%pcd_aN, this%pcd_aP)
      end if
      if (this%u_mg%is_init .and. this%v_mg%is_init) then
        do j = 1, ny
          do i = 1, nx
            dof_u = (j - 1) * u_nx + i
            this%mg_aW(i, j) = this%u_aW(dof_u); this%mg_aE(i, j) = this%u_aE(dof_u)
            this%mg_aS(i, j) = this%u_aS(dof_u); this%mg_aN(i, j) = this%u_aN(dof_u)
            this%mg_aP(i, j) = this%u_aP(dof_u)
            if (i == nx .and. mesh%is_boundary_right) then
              if (cfg%bc_right%btype == BC_NEUMANN) then
                this%mg_aP(nx, j) = max(1.0e-15_dp, this%mg_aP(nx, j) - this%mg_aE(nx, j))
              end if
              this%mg_aE(nx, j) = 0.0_dp
            end if
          end do
        end do
        call mg_update_operator_2d(this%u_mg, this%mg_aW, this%mg_aE, this%mg_aS, this%mg_aN, this%mg_aP)

        do j = 1, ny
          do i = 1, nx
            dof_v = (j - 1) * nx + i
            this%mg_aW(i, j) = this%v_aW(dof_v); this%mg_aE(i, j) = this%v_aE(dof_v)
            this%mg_aS(i, j) = this%v_aS(dof_v); this%mg_aN(i, j) = this%v_aN(dof_v)
            this%mg_aP(i, j) = this%v_aP(dof_v)
            if (j == ny .and. mesh%is_boundary_top) then
              if (cfg%bc_top%btype == BC_NEUMANN) then
                this%mg_aP(i, ny) = max(1.0e-15_dp, this%mg_aP(i, ny) - this%mg_aN(i, ny))
              end if
              this%mg_aN(i, ny) = 0.0_dp
            end if
          end do
        end do
        call mg_update_operator_2d(this%v_mg, this%mg_aW, this%mg_aE, this%mg_aS, this%mg_aN, this%mg_aP)
      end if
    else if (cfg%solver_type == SOLVER_MONOLITHIC) then
      this%diag_p = 1.0_dp
    end if

    if (cfg%precond_type == PRECOND_ILU0) then
      call compute_5pt_ilu0_inv_1d(u_nx, ny, this%u_aW, this%u_aS, this%u_aN, this%u_aE, this%u_aP, this%u_ilu_inv)
      call compute_5pt_ilu0_inv_1d(nx, v_ny, this%v_aW, this%v_aS, this%v_aN, this%v_aE, this%v_aP, this%v_ilu_inv)
      if (cfg%solver_type == SOLVER_MONOLITHIC .and. allocated(this%schur_aP)) then
        call compute_5pt_ilu0_inv_2d(nx, ny, this%schur_aW, this%schur_aS, this%schur_aN, &
                                     this%schur_aE, this%schur_aP, this%schur_ilu_inv)
      end if
    end if
  end subroutine ns_assemble_preconditioner_blocks

  !-----------------------------------------------------------------------------
  ! Résolution de l'énergie thermique (Boussinesq)
  !-----------------------------------------------------------------------------
  subroutine ns_solve_energy(this, mesh, cfg, fields, dt)
    ! Déclaration de variable locale / paramètre de calcul
    class(navier_stokes_t), intent(in) :: this
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: dt

    ! Déclaration de variable locale / paramètre de calcul
    integer :: nx, ny, n_cells, i, j, c_dof, iter, max_it
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: dx, dy, dvol, rho, Cp, k_th, inv_prt, rho_loc, rho_e, rho_w, rho_n, rho_s
    logical  :: use_turb_k
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: u_e, u_w, v_n, v_s
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: d_e, d_w, d_n, d_s, conv_e, conv_w, conv_n, conv_s
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: a_c, val
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: a_diag(:), a_east(:), a_west(:), a_north(:), a_south(:), k_eff(:, :)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: rhs(:), T_sol(:), r(:), p(:), v_vec(:), s_vec(:), t_vec(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: r0_hat(:), y_prec(:), z_prec(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: rho_old, alpha, omega, rho_new, r0v, s_norm, tt, ts, r_norm, res_init

    if (.not. cfg%enable_energy) return

    ! Échange des halos MPI pour les champs transportés et physiques
    call sync_u(mesh, fields%u)
    call sync_v(mesh, fields%v)
    call sync_cell_scalar(mesh, fields%rho)
    call sync_cell_scalar(mesh, fields%T)
    call apply_thermal_boundary_conditions(mesh, cfg, fields)

    ! Affectation et calcul numérique
    nx = mesh%nx_local
    ! Affectation et calcul numérique
    ny = mesh%ny_local
    ! Affectation et calcul numérique
    n_cells = nx * ny

    ! Calcul de la métrique spatiale élémentaire
    dx = mesh%dx
    ! Calcul de la métrique spatiale élémentaire
    dy = mesh%dy
    ! Affectation et calcul numérique
    dvol = dx * dy
    ! Calcul de la masse volumique locale ou interpolée aux faces
    rho = fields%rho(1, 1)
    ! Affectation et calcul numérique
    Cp = cfg%Cp
    ! Affectation et calcul numérique
    k_th = cfg%k_thermal
    use_turb_k = cfg%turbulence%enabled .and. allocated(fields%mu_t)
    if (use_turb_k) then
      allocate(k_eff(0:nx+1, 0:ny+1))
      inv_prt = 1.0_dp / max(1.0e-6_dp, cfg%turbulence%Pr_t)
      k_eff = k_th + Cp * fields%mu_t * inv_prt
      call sync_cell_scalar(mesh, k_eff)
      if (mesh%is_boundary_left)   k_eff(0, :)    = k_eff(1, :)
      if (mesh%is_boundary_right)  k_eff(nx+1, :) = k_eff(nx, :)
      if (mesh%is_boundary_bottom) k_eff(:, 0)    = k_eff(:, 1)
      if (mesh%is_boundary_top)    k_eff(:, ny+1) = k_eff(:, ny)
    end if

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(a_diag(n_cells), a_east(n_cells), a_west(n_cells), a_north(n_cells), a_south(n_cells))
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(rhs(n_cells), T_sol(n_cells), r(n_cells), p(n_cells), v_vec(n_cells), s_vec(n_cells), t_vec(n_cells))
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(r0_hat(n_cells), y_prec(n_cells), z_prec(n_cells))

    ! Affectation et calcul numérique
    a_diag = 0.0_dp
    ! Affectation et calcul numérique
    a_east = 0.0_dp
    ! Affectation et calcul numérique
    a_west = 0.0_dp
    ! Affectation et calcul numérique
    a_north = 0.0_dp
    ! Affectation et calcul numérique
    a_south = 0.0_dp
    ! Affectation et calcul numérique
    rhs = 0.0_dp

    ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    do j = 1, ny
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, nx
        ! Affectation et calcul numérique
        c_dof = (j - 1) * nx + i
        ! Affectation et calcul numérique
        T_sol(c_dof) = fields%T(i, j)

        rho_loc = fields%rho(i, j)
        a_c = (rho_loc * Cp / dt) * dvol
        rhs(c_dof) = a_c * fields%T(i, j)

        u_e = fields%u(i + 1, j)
        if (use_turb_k) then
           d_e = face_harmonic_k(k_eff(i, j), k_eff(i + 1, j)) * dy / dx
        else
           d_e = k_th * dy / dx
        end if
        if (i < nx) then
           rho_e = 0.5_dp * (rho_loc + fields%rho(i + 1, j))
        else
           rho_e = rho_loc
        end if
        conv_e = rho_e * Cp * u_e * dy * 0.5_dp

        u_w = fields%u(i, j)
        if (use_turb_k) then
           d_w = face_harmonic_k(k_eff(i, j), k_eff(i - 1, j)) * dy / dx
        else
           d_w = k_th * dy / dx
        end if
        if (i > 1) then
           rho_w = 0.5_dp * (fields%rho(i - 1, j) + rho_loc)
        else
           rho_w = rho_loc
        end if
        conv_w = rho_w * Cp * u_w * dy * 0.5_dp

        v_n = fields%v(i, j + 1)
        if (use_turb_k) then
           d_n = face_harmonic_k(k_eff(i, j), k_eff(i, j + 1)) * dx / dy
        else
           d_n = k_th * dx / dy
        end if
        if (j < ny) then
           rho_n = 0.5_dp * (rho_loc + fields%rho(i, j + 1))
        else
           rho_n = rho_loc
        end if
        conv_n = rho_n * Cp * v_n * dx * 0.5_dp

        v_s = fields%v(i, j)
        if (use_turb_k) then
           d_s = face_harmonic_k(k_eff(i, j), k_eff(i, j - 1)) * dx / dy
        else
           d_s = k_th * dx / dy
        end if
        if (j > 1) then
           rho_s = 0.5_dp * (fields%rho(i, j - 1) + rho_loc)
        else
           rho_s = rho_loc
        end if
        conv_s = rho_s * Cp * v_s * dx * 0.5_dp

        ! Évaluation de la condition logique
        if (i < nx) then
          ! Affectation et calcul numérique
          a_c = a_c + d_e + conv_e
          ! Affectation et calcul numérique
          a_east(c_dof) = -d_e + conv_e
        ! Branche conditionnelle alternative
        else if (mesh%is_boundary_right) then
          ! Évaluation de la condition logique
          if (cfg%bc_right%thermal_type == THERMAL_DIRICHLET) then
            ! Affectation et calcul numérique
            a_c = a_c + 2.0_dp * d_e
            ! Affectation et calcul numérique
            rhs(c_dof) = rhs(c_dof) + 2.0_dp * d_e * cfg%bc_right%T
          end if
        ! Branche par défaut si condition non satisfaite
        else
          ! Affectation et calcul numérique
          a_c = a_c + d_e + conv_e
          ! Affectation et calcul numérique
          rhs(c_dof) = rhs(c_dof) - (-d_e + conv_e) * fields%T(nx + 1, j)
        end if

        ! Évaluation de la condition logique
        if (i > 1) then
          ! Affectation et calcul numérique
          a_c = a_c + d_w - conv_w
          ! Affectation et calcul numérique
          a_west(c_dof) = -d_w - conv_w
        ! Branche conditionnelle alternative
        else if (mesh%is_boundary_left) then
          ! Évaluation de la condition logique
          if (cfg%bc_left%thermal_type == THERMAL_DIRICHLET) then
            ! Affectation et calcul numérique
            a_c = a_c + 2.0_dp * d_w
            ! Affectation et calcul numérique
            rhs(c_dof) = rhs(c_dof) + 2.0_dp * d_w * cfg%bc_left%T
          end if
        ! Branche par défaut si condition non satisfaite
        else
          ! Affectation et calcul numérique
          a_c = a_c + d_w - conv_w
          ! Affectation et calcul numérique
          rhs(c_dof) = rhs(c_dof) - (-d_w - conv_w) * fields%T(0, j)
        end if

        ! Évaluation de la condition logique
        if (j < ny) then
          ! Affectation et calcul numérique
          a_c = a_c + d_n + conv_n
          ! Affectation et calcul numérique
          a_north(c_dof) = -d_n + conv_n
        ! Branche conditionnelle alternative
        else if (mesh%is_boundary_top) then
          ! Évaluation de la condition logique
          if (cfg%bc_top%thermal_type == THERMAL_DIRICHLET) then
            ! Affectation et calcul numérique
            a_c = a_c + 2.0_dp * d_n
            ! Affectation et calcul numérique
            rhs(c_dof) = rhs(c_dof) + 2.0_dp * d_n * cfg%bc_top%T
          end if
        ! Branche par défaut si condition non satisfaite
        else
          ! Affectation et calcul numérique
          a_c = a_c + d_n + conv_n
          ! Affectation et calcul numérique
          rhs(c_dof) = rhs(c_dof) - (-d_n + conv_n) * fields%T(i, ny + 1)
        end if

        ! Évaluation de la condition logique
        if (j > 1) then
          ! Affectation et calcul numérique
          a_c = a_c + d_s - conv_s
          ! Affectation et calcul numérique
          a_south(c_dof) = -d_s - conv_s
        ! Branche conditionnelle alternative
        else if (mesh%is_boundary_bottom) then
          ! Évaluation de la condition logique
          if (cfg%bc_bottom%thermal_type == THERMAL_DIRICHLET) then
            ! Affectation et calcul numérique
            a_c = a_c + 2.0_dp * d_s
            ! Affectation et calcul numérique
            rhs(c_dof) = rhs(c_dof) + 2.0_dp * d_s * cfg%bc_bottom%T
          end if
        ! Branche par défaut si condition non satisfaite
        else
          ! Affectation et calcul numérique
          a_c = a_c + d_s - conv_s
          ! Affectation et calcul numérique
          rhs(c_dof) = rhs(c_dof) - (-d_s - conv_s) * fields%T(i, 0)
        end if

        ! Affectation et calcul numérique
        a_diag(c_dof) = a_c
      end do
    end do

    ! Résolution itérative BiCGSTAB avec préconditionnement Jacobi
    do j = 1, ny
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, nx
        ! Affectation et calcul numérique
        c_dof = (j - 1) * nx + i
        ! Affectation et calcul numérique
        val = a_diag(c_dof) * T_sol(c_dof)
        ! Affectation et calcul numérique
        if (i < nx) val = val + a_east(c_dof) * T_sol(c_dof + 1)
        ! Affectation et calcul numérique
        if (i > 1)  val = val + a_west(c_dof) * T_sol(c_dof - 1)
        ! Affectation et calcul numérique
        if (j < ny) val = val + a_north(c_dof) * T_sol(c_dof + nx)
        ! Affectation et calcul numérique
        if (j > 1)  val = val + a_south(c_dof) * T_sol(c_dof - nx)
        ! Affectation et calcul numérique
        r(c_dof) = rhs(c_dof) - val
      end do
    end do

    ! Affectation et calcul numérique
    r0_hat = r
    ! Affectation et calcul numérique
    p = r
    ! Calcul de la masse volumique locale ou interpolée aux faces
    rho_old = 1.0_dp
    ! Affectation et calcul numérique
    alpha = 1.0_dp
    ! Affectation et calcul numérique
    omega = 1.0_dp

    ! Évaluation de la norme du résidu ou de l'erreur numérique
    res_init = global_norm2(mesh, r, n_cells)
    ! Évaluation de la condition logique
    if (res_init > 1.0e-13_dp) then
      ! Affectation et calcul numérique
      max_it = 500
      ! Boucle d'itération numérique
      do iter = 1, max_it
        ! Calcul de la masse volumique locale ou interpolée aux faces
        rho_new = global_dot_product(mesh, r0_hat, r, n_cells)
        if (abs(rho_new) < 1.0e-30_dp) exit

        ! Évaluation de la condition logique
        if (iter > 1) then
          ! Affectation et calcul numérique
          p = r + (rho_new / rho_old) * (alpha / omega) * (p - omega * v_vec)
        ! Branche par défaut si condition non satisfaite
        else
          ! Affectation et calcul numérique
          p = r
        end if

        ! Affectation et calcul numérique
        y_prec = p / a_diag

        ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        do j = 1, ny
          ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
          do i = 1, nx
            ! Affectation et calcul numérique
            c_dof = (j - 1) * nx + i
            ! Affectation et calcul numérique
            val = a_diag(c_dof) * y_prec(c_dof)
            ! Affectation et calcul numérique
            if (i < nx) val = val + a_east(c_dof) * y_prec(c_dof + 1)
            if (i > 1)  val = val + a_west(c_dof) * y_prec(c_dof - 1)
            if (j < ny) val = val + a_north(c_dof) * y_prec(c_dof + nx)
            if (j > 1)  val = val + a_south(c_dof) * y_prec(c_dof - nx)
            v_vec(c_dof) = val
          end do
        end do

        ! Affectation et calcul numérique
        r0v = global_dot_product(mesh, r0_hat, v_vec, n_cells)
        if (abs(r0v) < 1.0e-30_dp) exit
        ! Affectation et calcul numérique
        alpha = rho_new / r0v

        ! Affectation et calcul numérique
        s_vec = r - alpha * v_vec
        ! Évaluation de la norme du résidu ou de l'erreur numérique
        s_norm = global_norm2(mesh, s_vec, n_cells)
        ! Évaluation de la condition logique
        if (s_norm / res_init < 1.0e-8_dp) then
          ! Affectation et calcul numérique
          T_sol = T_sol + alpha * y_prec
          exit
        end if

        ! Affectation et calcul numérique
        z_prec = s_vec / a_diag

        ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
        do j = 1, ny
          ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
          do i = 1, nx
            ! Affectation et calcul numérique
            c_dof = (j - 1) * nx + i
            ! Affectation et calcul numérique
            val = a_diag(c_dof) * z_prec(c_dof)
            ! Affectation et calcul numérique
            if (i < nx) val = val + a_east(c_dof) * z_prec(c_dof + 1)
            if (i > 1)  val = val + a_west(c_dof) * z_prec(c_dof - 1)
            if (j < ny) val = val + a_north(c_dof) * z_prec(c_dof + nx)
            if (j > 1)  val = val + a_south(c_dof) * z_prec(c_dof - nx)
            t_vec(c_dof) = val
          end do
        end do

        ! Affectation et calcul numérique
        tt = global_dot_product(mesh, t_vec, t_vec, n_cells)
        ts = global_dot_product(mesh, t_vec, s_vec, n_cells)
        ! Évaluation de la condition logique
        if (tt > 1.0e-30_dp) then
          ! Affectation et calcul numérique
          omega = ts / tt
        ! Branche par défaut si condition non satisfaite
        else
          ! Affectation et calcul numérique
          omega = 0.0_dp
        end if

        ! Affectation et calcul numérique
        T_sol = T_sol + alpha * y_prec + omega * z_prec
        ! Affectation et calcul numérique
        r = s_vec - omega * t_vec
        ! Calcul de la masse volumique locale ou interpolée aux faces
        rho_old = rho_new

        ! Évaluation de la norme du résidu ou de l'erreur numérique
        r_norm = global_norm2(mesh, r, n_cells)
        if (r_norm / res_init < 1.0e-8_dp) exit
      end do
    end if

    ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
    do j = 1, ny
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, nx
        ! Évolution du champ scalaire de température
        fields%T(i, j) = T_sol((j - 1) * nx + i)
      end do
    end do

    ! Appel de sous-programme modulaire
    call sync_cell_scalar(mesh, fields%T)
    ! Appel de sous-programme modulaire
    call apply_thermal_boundary_conditions(mesh, cfg, fields)

    ! Libération de la mémoire allouée
    deallocate(a_diag, a_east, a_west, a_north, a_south)
    if (allocated(k_eff)) deallocate(k_eff)
    ! Libération de la mémoire allouée
    deallocate(rhs, T_sol, r, p, v_vec, s_vec, t_vec, r0_hat, y_prec, z_prec)
  end subroutine ns_solve_energy

  !-----------------------------------------------------------------------------
  ! Calcul du nombre de Nusselt moyen sur la paroi chaude (gauche)
  !-----------------------------------------------------------------------------
  function ns_compute_mean_nusselt_hot_wall(this, mesh, cfg, fields) result(nu_mean)
    ! Déclaration de variable locale / paramètre de calcul
    class(navier_stokes_t), intent(in) :: this
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(in)    :: fields
    ! Déclaration de variable locale / paramètre de calcul
    real(dp)                           :: nu_mean

    ! Déclaration de variable locale / paramètre de calcul
    integer :: j, count_loc
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: local_nu_sum, global_nu_sum, global_count
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: T_w, T_1, delta_T, nu_local

    ! Affectation et calcul numérique
    local_nu_sum = 0.0_dp
    ! Affectation et calcul numérique
    count_loc = 0

    ! Évaluation de la condition logique
    if (mesh%is_boundary_left) then
      ! Affectation et calcul numérique
      delta_T = abs(cfg%bc_left%T - cfg%bc_right%T)
      ! Affectation et calcul numérique
      if (delta_T < 1.0e-12_dp) delta_T = 1.0_dp

      ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
      do j = 1, mesh%ny_local
        ! Affectation et calcul numérique
        T_w = cfg%bc_left%T
        ! Affectation et calcul numérique
        T_1 = fields%T(1, j)
        ! Affectation et calcul numérique
        nu_local = 2.0_dp * (T_w - T_1) / mesh%dx * (mesh%lx / delta_T)
        ! Affectation et calcul numérique
        local_nu_sum = local_nu_sum + nu_local
        ! Affectation et calcul numérique
        count_loc = count_loc + 1
      end do
    end if

    ! Affectation et calcul numérique
    global_nu_sum = global_sum(mesh, local_nu_sum)
    ! Affectation et calcul numérique
    global_count = global_sum(mesh, real(count_loc, dp))

    ! Évaluation de la condition logique
    if (global_count > 0.0_dp) then
      ! Affectation et calcul numérique
      nu_mean = global_nu_sum / global_count
    ! Branche par défaut si condition non satisfaite
    else
      ! Affectation et calcul numérique
      nu_mean = 1.0_dp
    end if
  end function ns_compute_mean_nusselt_hot_wall

  !-----------------------------------------------------------------------------
  ! Transport inertiel SSP-RK3 préservant la quantité de mouvement (Fluids 2024, Étape 1)
  !-----------------------------------------------------------------------------
  subroutine ns_advect_ssp_rk3_momentum(this, mesh, cfg, fields, dt)
    class(navier_stokes_t), intent(in) :: this
    type(mesh_2d_t),        intent(in) :: mesh
    type(config_t),         intent(in) :: cfg
    type(flow_fields_t),    intent(inout) :: fields
    real(dp),               intent(in) :: dt

    integer  :: i, j, nx, ny, u_nx, v_ny, i_min_w, i_max_e, j_min_s, j_max_n
    logical  :: use_cui
    real(dp) :: dx, dy
    real(dp), allocatable :: u_adv1(:, :), v_adv1(:, :), u_adv2(:, :), v_adv2(:, :)
    real(dp), allocatable :: rho_n(:, :), rho_1(:, :), rho_2(:, :), div_rho(:, :)
    real(dp), allocatable :: rhou_n(:, :), rhou_1(:, :), rhou_2(:, :), div_u_k(:, :)
    real(dp), allocatable :: rhov_n(:, :), rhov_1(:, :), rhov_2(:, :), div_v_k(:, :)
    real(dp), allocatable :: rhoe_n(:, :), rhoe_1(:, :), rhoe_2(:, :), div_e(:, :)
    real(dp) :: u_e, u_w, v_n, v_s, phi_e, phi_w, phi_n, phi_s
    real(dp) :: u_c, v_c, v_node_n, v_node_s, u_node_e, u_node_w, val_e, val_w, val_n, val_s

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy
    u_nx = nx + merge(1, 0, mesh%is_boundary_right)
    v_ny = ny + merge(1, 0, mesh%is_boundary_top)
    i_min_w = merge(1, 0, mesh%is_boundary_left)
    i_max_e = merge(u_nx, nx + 1, mesh%is_boundary_right)
    j_min_s = merge(1, 0, mesh%is_boundary_bottom)
    j_max_n = merge(ny, ny + 1, mesh%is_boundary_top)
    use_cui = .not. cfg%enable_two_phase

    allocate(u_adv1(0:nx+1, 0:ny+1), v_adv1(0:nx+1, 0:ny+1))
    allocate(u_adv2(0:nx+1, 0:ny+1), v_adv2(0:nx+1, 0:ny+1))

    ! Vitesses advectrices extrapolées (Fluids 2024 : v_adv^(1) = 2 v^n - v^{n-1}, v_adv^(2) = 1.5 v^n - 0.5 v^{n-1})
    if (fields%has_nm1 .and. allocated(fields%u_nm1) .and. allocated(fields%v_nm1)) then
       u_adv1 = 2.0_dp * fields%u - fields%u_nm1
       v_adv1 = 2.0_dp * fields%v - fields%v_nm1
       u_adv2 = 1.5_dp * fields%u - 0.5_dp * fields%u_nm1
       v_adv2 = 1.5_dp * fields%v - 0.5_dp * fields%v_nm1
    else
       u_adv1 = fields%u
       v_adv1 = fields%v
       u_adv2 = fields%u
       v_adv2 = fields%v
    end if

    ! 1. Advection SSP-RK3 pour rho
    allocate(rho_n(0:nx+1, 0:ny+1), rho_1(0:nx+1, 0:ny+1), rho_2(0:nx+1, 0:ny+1), div_rho(0:nx+1, 0:ny+1))
    rho_n = fields%rho

    ! Étape 1a
    call div_flux_cell_cui(mesh, rho_n, fields%u, fields%v, dx, dy, use_cui, div_rho)
    rho_1 = rho_n - dt * div_rho
    call exchange_halos_scalar(rho_1, mesh)
    if (mesh%is_boundary_left)   rho_1(0, 0:ny+1)    = rho_1(1, 0:ny+1)
    if (mesh%is_boundary_right)  rho_1(nx+1, 0:ny+1) = rho_1(nx, 0:ny+1)
    if (mesh%is_boundary_bottom) rho_1(0:nx+1, 0)    = rho_1(0:nx+1, 1)
    if (mesh%is_boundary_top)    rho_1(0:nx+1, ny+1) = rho_1(0:nx+1, ny)

    ! Étape 1b
    call div_flux_cell_cui(mesh, rho_1, u_adv1, v_adv1, dx, dy, use_cui, div_rho)
    rho_2 = 0.75_dp * rho_n + 0.25_dp * rho_1 - 0.25_dp * dt * div_rho
    call exchange_halos_scalar(rho_2, mesh)
    if (mesh%is_boundary_left)   rho_2(0, 0:ny+1)    = rho_2(1, 0:ny+1)
    if (mesh%is_boundary_right)  rho_2(nx+1, 0:ny+1) = rho_2(nx, 0:ny+1)
    if (mesh%is_boundary_bottom) rho_2(0:nx+1, 0)    = rho_2(0:nx+1, 1)
    if (mesh%is_boundary_top)    rho_2(0:nx+1, ny+1) = rho_2(0:nx+1, ny)

    allocate(rhou_n(0:nx+1, 0:ny+1), rhou_1(0:nx+1, 0:ny+1), rhou_2(0:nx+1, 0:ny+1), div_u_k(0:nx+1, 0:ny+1))
    allocate(rhov_n(0:nx+1, 0:ny+1), rhov_1(0:nx+1, 0:ny+1), rhov_2(0:nx+1, 0:ny+1), div_v_k(0:nx+1, 0:ny+1))
    rhou_n = fields%rho_u * fields%u
    rhov_n = fields%rho_v * fields%v

    ! Étape 1c
    call div_flux_cell_cui(mesh, rho_2, u_adv2, v_adv2, dx, dy, use_cui, div_rho)
    fields%rho = (1.0_dp / 3.0_dp) * rho_n + (2.0_dp / 3.0_dp) * rho_2 - (2.0_dp / 3.0_dp) * dt * div_rho
    call exchange_halos_scalar(fields%rho, mesh)
    if (mesh%is_boundary_left)   fields%rho(0, 0:ny+1)    = fields%rho(1, 0:ny+1)
    if (mesh%is_boundary_right)  fields%rho(nx+1, 0:ny+1) = fields%rho(nx, 0:ny+1)
    if (mesh%is_boundary_bottom) fields%rho(0:nx+1, 0)    = fields%rho(0:nx+1, 1)
    if (mesh%is_boundary_top)    fields%rho(0:nx+1, ny+1) = fields%rho(0:nx+1, ny)

    ! Actualiser rho_u et rho_v (rho^*)
    do j = 0, ny + 1
       do i = 1, nx + 1
          fields%rho_u(i, j) = 0.5_dp * (fields%rho(i - 1, j) + fields%rho(i, j))
       end do
    end do
    do j = 1, ny + 1
       do i = 0, nx + 1
          fields%rho_v(i, j) = 0.5_dp * (fields%rho(i, j - 1) + fields%rho(i, j))
       end do
    end do
    call exchange_halos_velocity(fields%rho_u, fields%rho_v, mesh)

    ! 2. Advection SSP-RK3 pour rhou
    call div_flux_u_cui(mesh, rhou_n, fields%u, fields%v, dx, dy, u_nx, i_min_w, i_max_e, j_min_s, j_max_n, use_cui, div_u_k)
    rhou_1 = rhou_n - dt * div_u_k
    call exchange_halos_scalar(rhou_1, mesh)

    call div_flux_u_cui(mesh, rhou_1, u_adv1, v_adv1, dx, dy, u_nx, i_min_w, i_max_e, j_min_s, j_max_n, use_cui, div_u_k)
    rhou_2 = 0.75_dp * rhou_n + 0.25_dp * rhou_1 - 0.25_dp * dt * div_u_k
    call exchange_halos_scalar(rhou_2, mesh)

    call div_flux_u_cui(mesh, rhou_2, u_adv2, v_adv2, dx, dy, u_nx, i_min_w, i_max_e, j_min_s, j_max_n, use_cui, div_u_k)
    fields%rhou_star = (1.0_dp / 3.0_dp) * rhou_n + (2.0_dp / 3.0_dp) * rhou_2 - (2.0_dp / 3.0_dp) * dt * div_u_k

    ! 3. Advection SSP-RK3 pour rhov
    call div_flux_v_cui(mesh, rhov_n, fields%u, fields%v, dx, dy, v_ny, j_min_s, use_cui, div_v_k)
    rhov_1 = rhov_n - dt * div_v_k
    call exchange_halos_velocity(rhou_1, rhov_1, mesh)

    call div_flux_v_cui(mesh, rhov_1, u_adv1, v_adv1, dx, dy, v_ny, j_min_s, use_cui, div_v_k)
    rhov_2 = 0.75_dp * rhov_n + 0.25_dp * rhov_1 - 0.25_dp * dt * div_v_k
    call exchange_halos_velocity(rhou_2, rhov_2, mesh)

    call div_flux_v_cui(mesh, rhov_2, u_adv2, v_adv2, dx, dy, v_ny, j_min_s, use_cui, div_v_k)
    fields%rhov_star = (1.0_dp / 3.0_dp) * rhov_n + (2.0_dp / 3.0_dp) * rhov_2 - (2.0_dp / 3.0_dp) * dt * div_v_k
    call exchange_halos_velocity(fields%rhou_star, fields%rhov_star, mesh)

    ! 4. Advection SSP-RK3 pour rhoe si compressible (avec rho_n avant mise à jour rho_star)
    if (cfg%compressible) then
       allocate(rhoe_n(0:nx+1, 0:ny+1), rhoe_1(0:nx+1, 0:ny+1), rhoe_2(0:nx+1, 0:ny+1), div_e(0:nx+1, 0:ny+1))
       rhoe_n = rho_n * fields%energy
       call exchange_halos_scalar(rhoe_n, mesh)
       if (mesh%is_boundary_left)   rhoe_n(0, 0:ny+1)    = rhoe_n(1, 0:ny+1)
       if (mesh%is_boundary_right)  rhoe_n(nx+1, 0:ny+1) = rhoe_n(nx, 0:ny+1)
       if (mesh%is_boundary_bottom) rhoe_n(0:nx+1, 0)    = rhoe_n(0:nx+1, 1)
       if (mesh%is_boundary_top)    rhoe_n(0:nx+1, ny+1) = rhoe_n(0:nx+1, ny)

       call div_flux_cell_cui(mesh, rhoe_n, fields%u, fields%v, dx, dy, use_cui, div_e)
       rhoe_1 = rhoe_n - dt * div_e
       call exchange_halos_scalar(rhoe_1, mesh)
       if (mesh%is_boundary_left)   rhoe_1(0, 0:ny+1)    = rhoe_1(1, 0:ny+1)
       if (mesh%is_boundary_right)  rhoe_1(nx+1, 0:ny+1) = rhoe_1(nx, 0:ny+1)
       if (mesh%is_boundary_bottom) rhoe_1(0:nx+1, 0)    = rhoe_1(0:nx+1, 1)
       if (mesh%is_boundary_top)    rhoe_1(0:nx+1, ny+1) = rhoe_1(0:nx+1, ny)

       call div_flux_cell_cui(mesh, rhoe_1, u_adv1, v_adv1, dx, dy, use_cui, div_e)
       rhoe_2 = 0.75_dp * rhoe_n + 0.25_dp * rhoe_1 - 0.25_dp * dt * div_e
       call exchange_halos_scalar(rhoe_2, mesh)
       if (mesh%is_boundary_left)   rhoe_2(0, 0:ny+1)    = rhoe_2(1, 0:ny+1)
       if (mesh%is_boundary_right)  rhoe_2(nx+1, 0:ny+1) = rhoe_2(nx, 0:ny+1)
       if (mesh%is_boundary_bottom) rhoe_2(0:nx+1, 0)    = rhoe_2(0:nx+1, 1)
       if (mesh%is_boundary_top)    rhoe_2(0:nx+1, ny+1) = rhoe_2(0:nx+1, ny)

       call div_flux_cell_cui(mesh, rhoe_2, u_adv2, v_adv2, dx, dy, use_cui, div_e)
       fields%rhoe_star = (1.0_dp / 3.0_dp) * rhoe_n + (2.0_dp / 3.0_dp) * rhoe_2 - (2.0_dp / 3.0_dp) * dt * div_e
       call exchange_halos_scalar(fields%rhoe_star, mesh)
       if (mesh%is_boundary_left)   fields%rhoe_star(0, 0:ny+1)    = fields%rhoe_star(1, 0:ny+1)
       if (mesh%is_boundary_right)  fields%rhoe_star(nx+1, 0:ny+1) = fields%rhoe_star(nx, 0:ny+1)
       if (mesh%is_boundary_bottom) fields%rhoe_star(0:nx+1, 0)    = fields%rhoe_star(0:nx+1, 1)
       if (mesh%is_boundary_top)    fields%rhoe_star(0:nx+1, ny+1) = fields%rhoe_star(0:nx+1, ny)
       deallocate(rhoe_n, rhoe_1, rhoe_2, div_e)
    end if

    deallocate(u_adv1, v_adv1, u_adv2, v_adv2)
    deallocate(rho_n, rho_1, rho_2, div_rho)
    deallocate(rhou_n, rhou_1, rhou_2, div_u_k)
    deallocate(rhov_n, rhov_1, rhov_2, div_v_k)
  end subroutine ns_advect_ssp_rk3_momentum

  !-----------------------------------------------------------------------------
  ! Résolution de l'équation de l'énergie totale (Fluids 2024, Étape 7, Éq. 13)
  !-----------------------------------------------------------------------------
  subroutine ns_solve_total_energy(this, mesh, cfg, fields, dt)
    class(navier_stokes_t), intent(in) :: this
    type(mesh_2d_t),        intent(in) :: mesh
    type(config_t),         intent(in) :: cfg
    type(flow_fields_t),    intent(inout) :: fields
    real(dp),               intent(in) :: dt

    integer  :: i, j, nx, ny
    real(dp) :: dx, dy, u_e, u_w, v_n, v_s, p_e, p_w, p_n, p_s, div_vp
    real(dp) :: uc, vc, v_sq, grav_work, visc_work, cap_work, rhoe_star_val, rhoe_new, rho_new, e_new
    real(dp) :: du_dx_c, dv_dy_c, div_c, du_dy_nd, dv_dx_nd
    real(dp) :: v_e, v_w, u_n, u_s, txx_e, txx_w, txy_e, txy_w, tyy_n, tyy_s, txy_n, txy_s
    real(dp) :: tv_e, tv_w, tv_n, tv_s, fx_c, fy_c
    real(dp) :: c_frac, gam1, gam2, cv1, cv2, cv_eff, q_eff, pinf_eff, b_eff, covol, mu_rot, mu_sh, t_val
    logical  :: use_tens
    real(dp), allocatable :: tau_xx(:, :), tau_yy(:, :), tau_xy(:, :), tau_yx(:, :)

    if (.not. cfg%compressible) return

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy
    use_tens = (cfg%viscous_model == VISCOUS_TENSORIAL) .and. allocated(fields%kappa_v) .and. allocated(fields%zeta_node)

    allocate(tau_xx(0:nx+1, 0:ny+1), tau_yy(0:nx+1, 0:ny+1), tau_xy(0:nx+1, 0:ny+1), tau_yx(0:nx+1, 0:ny+1))
    tau_xx = 0.0_dp; tau_yy = 0.0_dp; tau_xy = 0.0_dp; tau_yx = 0.0_dp

    do j = 1, ny
       do i = 1, nx
          du_dx_c = (fields%u(i + 1, j) - fields%u(i, j)) / dx
          dv_dy_c = (fields%v(i, j + 1) - fields%v(i, j)) / dy
          div_c = du_dx_c + dv_dy_c
          if (use_tens) then
             tau_xx(i, j) = fields%kappa_v(i, j) * du_dx_c + fields%lambda_v(i, j) * div_c
             tau_yy(i, j) = fields%kappa_v(i, j) * dv_dy_c + fields%lambda_v(i, j) * div_c
          else
             tau_xx(i, j) = fields%mu(i, j) * (2.0_dp * du_dx_c - (2.0_dp / 3.0_dp) * div_c)
             tau_yy(i, j) = fields%mu(i, j) * (2.0_dp * dv_dy_c - (2.0_dp / 3.0_dp) * div_c)
          end if
       end do
    end do
    call exchange_halos_scalar(tau_xx, mesh)
    call exchange_halos_scalar(tau_yy, mesh)
    if (mesh%is_boundary_left)   then; tau_xx(0, 0:ny+1)    = tau_xx(1, 0:ny+1);  tau_yy(0, 0:ny+1)    = tau_yy(1, 0:ny+1);  end if
    if (mesh%is_boundary_right)  then; tau_xx(nx+1, 0:ny+1) = tau_xx(nx, 0:ny+1); tau_yy(nx+1, 0:ny+1) = tau_yy(nx, 0:ny+1); end if
    if (mesh%is_boundary_bottom) then; tau_xx(0:nx+1, 0)    = tau_xx(0:nx+1, 1);  tau_yy(0:nx+1, 0)    = tau_yy(0:nx+1, 1);  end if
    if (mesh%is_boundary_top)    then; tau_xx(0:nx+1, ny+1) = tau_xx(0:nx+1, ny); tau_yy(0:nx+1, ny+1) = tau_yy(0:nx+1, ny); end if

    do j = 1, ny + 1
       do i = 1, nx + 1
          du_dy_nd = (fields%u(i, j) - fields%u(i, j - 1)) / dy
          dv_dx_nd = (fields%v(i, j) - fields%v(i - 1, j)) / dx
          if (use_tens) then
             mu_rot = fields%eta_node(i, j)
             mu_sh  = fields%zeta_node(i, j) - mu_rot
             tau_xy(i, j) = mu_sh * du_dy_nd + mu_rot * dv_dx_nd
             tau_yx(i, j) = mu_sh * dv_dx_nd + mu_rot * du_dy_nd
          else
             t_val = fields%mu_node(i, j) * (du_dy_nd + dv_dx_nd)
             tau_xy(i, j) = t_val
             tau_yx(i, j) = t_val
          end if
       end do
    end do

    do j = 1, ny
       do i = 1, nx
          u_e = fields%u(i + 1, j)
          u_w = fields%u(i, j)
          v_n = fields%v(i, j + 1)
          v_s = fields%v(i, j)

          p_e = 0.5_dp * (fields%p(i, j) + fields%p(i + 1, j))
          p_w = 0.5_dp * (fields%p(i, j) + fields%p(i - 1, j))
          p_n = 0.5_dp * (fields%p(i, j) + fields%p(i, j + 1))
          p_s = 0.5_dp * (fields%p(i, j) + fields%p(i, j - 1))

          div_vp = (u_e * p_e - u_w * p_w) / dx + (v_n * p_n - v_s * p_s) / dy

          v_e = 0.25_dp * (fields%v(i, j) + fields%v(i + 1, j) + fields%v(i, j + 1) + fields%v(i + 1, j + 1))
          v_w = 0.25_dp * (fields%v(i - 1, j) + fields%v(i, j) + fields%v(i - 1, j + 1) + fields%v(i, j + 1))
          u_n = 0.25_dp * (fields%u(i, j) + fields%u(i + 1, j) + fields%u(i, j + 1) + fields%u(i + 1, j + 1))
          u_s = 0.25_dp * (fields%u(i, j - 1) + fields%u(i + 1, j - 1) + fields%u(i, j) + fields%u(i + 1, j))

          txx_e = 0.5_dp * (tau_xx(i, j) + tau_xx(i + 1, j))
          txx_w = 0.5_dp * (tau_xx(i - 1, j) + tau_xx(i, j))
          txy_e = 0.5_dp * (tau_yx(i + 1, j) + tau_yx(i + 1, j + 1))
          txy_w = 0.5_dp * (tau_yx(i, j) + tau_yx(i, j + 1))
          tyy_n = 0.5_dp * (tau_yy(i, j) + tau_yy(i, j + 1))
          tyy_s = 0.5_dp * (tau_yy(i, j - 1) + tau_yy(i, j))
          txy_n = 0.5_dp * (tau_xy(i, j + 1) + tau_xy(i + 1, j + 1))
          txy_s = 0.5_dp * (tau_xy(i, j) + tau_xy(i + 1, j))

          tv_e = u_e * txx_e + v_e * txy_e
          tv_w = u_w * txx_w + v_w * txy_w
          tv_n = u_n * txy_n + v_n * tyy_n
          tv_s = u_s * txy_s + v_s * tyy_s
          visc_work = (tv_e - tv_w) / dx + (tv_n - tv_s) / dy

          uc = 0.5_dp * (u_e + u_w)
          vc = 0.5_dp * (v_n + v_s)
          v_sq = uc * uc + vc * vc

          grav_work = fields%rho(i, j) * (cfg%gx * uc + cfg%gy * vc)
          cap_work = 0.0_dp
          if (cfg%enable_two_phase) then
             fx_c = 0.5_dp * (fields%fx_sigma(i, j) + fields%fx_sigma(i + 1, j))
             fy_c = 0.5_dp * (fields%fy_sigma(i, j) + fields%fy_sigma(i, j + 1))
             cap_work = fx_c * uc + fy_c * vc
          end if

          rhoe_star_val = fields%rho(i, j) * fields%energy(i, j)
          if (cfg%enable_ssp_rk3_momentum .and. allocated(fields%rhoe_star)) then
             rhoe_star_val = fields%rhoe_star(i, j)
          end if
          rhoe_new = rhoe_star_val + dt * (-div_vp + visc_work + grav_work + cap_work)

          rho_new = max(1.0e-6_dp, fields%rho(i, j))
          e_new = rhoe_new / rho_new

          fields%rho_e(i, j) = rhoe_new
          fields%energy(i, j) = e_new

          if (.not. cfg%enable_two_phase) then
             fields%T(i, j) = eos_compute_temperature(cfg%eos1_type, e_new, v_sq, cfg%gamma1, cfg%r_gas1, &
                                                      cfg%cv1, cfg%p_inf1, cfg%b_nasg1, cfg%q_nasg1, rho_new)
          else
             c_frac = max(0.0_dp, min(1.0_dp, fields%C(i, j)))
             if ((cfg%eos1_type == EOS_INCOMPRESSIBLE .or. cfg%eos1_type == EOS_LINEAR) .and. &
                 (cfg%eos2_type == EOS_INCOMPRESSIBLE .or. cfg%eos2_type == EOS_LINEAR)) then
                fields%T(i, j) = 300.0_dp
             else
                gam1 = merge(cfg%gamma1, 1.4_dp, cfg%gamma1 > 1.0_dp)
                gam2 = merge(cfg%gamma2, 1.4_dp, cfg%gamma2 > 1.0_dp)
                if (cfg%cv1 > 0.0_dp) then; cv1 = cfg%cv1
                else if (cfg%r_gas1 > 0.0_dp) then; cv1 = cfg%r_gas1 / (gam1 - 1.0_dp)
                else; cv1 = 717.5_dp; end if
                if (cfg%cv2 > 0.0_dp) then; cv2 = cfg%cv2
                else if (cfg%r_gas2 > 0.0_dp) then; cv2 = cfg%r_gas2 / (gam2 - 1.0_dp)
                else; cv2 = 717.5_dp; end if
                cv_eff = c_frac * cv1 + (1.0_dp - c_frac) * cv2
                q_eff = c_frac * cfg%q_nasg1 + (1.0_dp - c_frac) * cfg%q_nasg2
                pinf_eff = c_frac * cfg%p_inf1 + (1.0_dp - c_frac) * cfg%p_inf2
                b_eff = c_frac * cfg%b_nasg1 + (1.0_dp - c_frac) * cfg%b_nasg2
                covol = max(0.0_dp, 1.0_dp / rho_new - b_eff)
                fields%T(i, j) = max(1.0e-12_dp, (e_new - 0.5_dp * v_sq - q_eff - pinf_eff * covol) / max(1.0e-12_dp, cv_eff))
             end if
          end if
       end do
    end do

    call exchange_halos_scalar(fields%rho_e, mesh)
    call exchange_halos_scalar(fields%energy, mesh)
    call exchange_halos_scalar(fields%T, mesh)
    call apply_thermal_boundary_conditions(mesh, cfg, fields)
    deallocate(tau_xx, tau_yy, tau_xy, tau_yx)
  end subroutine ns_solve_total_energy

  !-----------------------------------------------------------------------------
  ! Helpers privés partagés pour la discrétisation convective (UPWIND / CENTERED / TVD_SUPERBEE)
  !-----------------------------------------------------------------------------
  pure real(dp) function conv_face_flux(scheme_id, flux, phi_L, phi_R, &
                                        q_LL, q_L, q_R, q_RR, has_LL, has_RR) result(res)
    integer, intent(in)  :: scheme_id
    real(dp), intent(in) :: flux, phi_L, phi_R, q_LL, q_L, q_R, q_RR
    logical, intent(in)  :: has_LL, has_RR
    real(dp) :: dq, r_lim, psi

    if (scheme_id == CONV_CENTERED) then
      res = 0.5_dp * flux * (phi_L + phi_R)
    else if (scheme_id == CONV_UPWIND) then
      res = merge(flux * phi_L, flux * phi_R, flux >= 0.0_dp)
    else
      dq = q_R - q_L
      psi = 0.0_dp
      if (flux >= 0.0_dp) then
        if (has_LL .and. abs(dq) > 1.0e-14_dp) then
          r_lim = (q_L - q_LL) / dq
          psi = max(0.0_dp, min(2.0_dp * r_lim, 1.0_dp), min(r_lim, 2.0_dp))
        end if
        res = flux * (phi_L + 0.5_dp * psi * (phi_R - phi_L))
      else
        if (has_RR .and. abs(dq) > 1.0e-14_dp) then
          r_lim = (q_RR - q_R) / dq
          psi = max(0.0_dp, min(2.0_dp * r_lim, 1.0_dp), min(r_lim, 2.0_dp))
        end if
        res = flux * (phi_R + 0.5_dp * psi * (phi_L - phi_R))
      end if
    end if
  end function conv_face_flux

  pure subroutine compute_u_conv_fluxes(mesh, cfg, fields, i, j, dx, dy, F_E, F_W, F_N, F_S)
    type(mesh_2d_t), intent(in)     :: mesh
    type(config_t), intent(in)      :: cfg
    type(flow_fields_t), intent(in) :: fields
    integer, intent(in)             :: i, j
    real(dp), intent(in)            :: dx, dy
    real(dp), intent(out)           :: F_E, F_W, F_N, F_S
    real(dp) :: u_n, u_n_E, u_n_W, v_n_N, v_n_S, v_nm1_N, v_nm1_S

    if (cfg%convective_linearization == CONV_LIN_ADAMS_BASHFORTH .and. allocated(fields%u_old)) then
      u_n   = fields%u_old(i, j)
      u_n_E = fields%u_old(i + 1, j)
      u_n_W = fields%u_old(i - 1, j)
      v_n_N = 0.5_dp * (fields%v_old(i - 1, j + 1) + fields%v_old(i, j + 1))
      v_n_S = 0.5_dp * (fields%v_old(i - 1, j)     + fields%v_old(i, j))
    else
      u_n   = fields%u(i, j)
      u_n_E = fields%u(i + 1, j)
      u_n_W = fields%u(i - 1, j)
      v_n_N = 0.5_dp * (fields%v(i - 1, j + 1) + fields%v(i, j + 1))
      v_n_S = 0.5_dp * (fields%v(i - 1, j)     + fields%v(i, j))
    end if

    if (cfg%convective_linearization == CONV_LIN_ADAMS_BASHFORTH .and. fields%has_nm1 .and. &
        allocated(fields%u_nm1) .and. allocated(fields%v_nm1)) then
      u_n   = 2.0_dp * u_n   - fields%u_nm1(i, j)
      u_n_E = 2.0_dp * u_n_E - fields%u_nm1(i + 1, j)
      u_n_W = 2.0_dp * u_n_W - fields%u_nm1(i - 1, j)

      v_nm1_N = 0.5_dp * (fields%v_nm1(i - 1, j + 1) + fields%v_nm1(i, j + 1))
      v_nm1_S = 0.5_dp * (fields%v_nm1(i - 1, j)     + fields%v_nm1(i, j))
      v_n_N = 2.0_dp * v_n_N - v_nm1_N
      v_n_S = 2.0_dp * v_n_S - v_nm1_S
    end if

    F_E = 0.5_dp * (u_n + u_n_E) * dy
    F_W = 0.5_dp * (u_n_W + u_n) * dy
    F_N = v_n_N * dx
    F_S = v_n_S * dx
  end subroutine compute_u_conv_fluxes

  pure subroutine compute_v_conv_fluxes(mesh, cfg, fields, i, j, dx, dy, F_E, F_W, F_N, F_S)
    type(mesh_2d_t), intent(in)     :: mesh
    type(config_t), intent(in)      :: cfg
    type(flow_fields_t), intent(in) :: fields
    integer, intent(in)             :: i, j
    real(dp), intent(in)            :: dx, dy
    real(dp), intent(out)           :: F_E, F_W, F_N, F_S
    real(dp) :: v_n, v_n_N, v_n_S_val, u_n_E, u_n_W, u_nm1_E, u_nm1_W

    if (cfg%convective_linearization == CONV_LIN_ADAMS_BASHFORTH .and. allocated(fields%v_old)) then
      v_n       = fields%v_old(i, j)
      v_n_N     = fields%v_old(i, j + 1)
      v_n_S_val = fields%v_old(i, j - 1)
      u_n_E     = 0.5_dp * (fields%u_old(i + 1, j - 1) + fields%u_old(i + 1, j))
      u_n_W     = 0.5_dp * (fields%u_old(i, j - 1)     + fields%u_old(i, j))
    else
      v_n       = fields%v(i, j)
      v_n_N     = fields%v(i, j + 1)
      v_n_S_val = fields%v(i, j - 1)
      u_n_E     = 0.5_dp * (fields%u(i + 1, j - 1) + fields%u(i + 1, j))
      u_n_W     = 0.5_dp * (fields%u(i, j - 1)     + fields%u(i, j))
    end if

    if (cfg%convective_linearization == CONV_LIN_ADAMS_BASHFORTH .and. fields%has_nm1 .and. &
        allocated(fields%u_nm1) .and. allocated(fields%v_nm1)) then
      v_n       = 2.0_dp * v_n       - fields%v_nm1(i, j)
      v_n_N     = 2.0_dp * v_n_N     - fields%v_nm1(i, j + 1)
      v_n_S_val = 2.0_dp * v_n_S_val - fields%v_nm1(i, j - 1)

      u_nm1_E = 0.5_dp * (fields%u_nm1(i + 1, j - 1) + fields%u_nm1(i + 1, j))
      u_nm1_W = 0.5_dp * (fields%u_nm1(i, j - 1)     + fields%u_nm1(i, j))
      u_n_E = 2.0_dp * u_n_E - u_nm1_E
      u_n_W = 2.0_dp * u_n_W - u_nm1_W
    end if

    F_E = u_n_E * dy
    F_W = u_n_W * dy
    F_N = 0.5_dp * (v_n + v_n_N) * dx
    F_S = 0.5_dp * (v_n_S_val + v_n) * dx
  end subroutine compute_v_conv_fluxes

  pure real(dp) function cui_face(q_UU, q_U, q_D, q_DD, vel, has_UU, has_DD, use_cui) result(res)
    real(dp), intent(in) :: q_UU, q_U, q_D, q_DD, vel
    logical,  intent(in) :: has_UU, has_DD, use_cui
    real(dp) :: dq, psi, r

    if (.not. use_cui) then
       res = merge(q_U, q_D, vel >= 0.0_dp)
       return
    end if

    dq = q_D - q_U
    psi = 0.0_dp
    if (vel >= 0.0_dp) then
       if (has_UU .and. abs(dq) > 1.0e-14_dp) then
          r = (q_U - q_UU) / dq
          psi = max(0.0_dp, min(2.0_dp * r, (2.0_dp + r) / 3.0_dp, 2.0_dp))
       end if
       res = q_U + 0.5_dp * psi * dq
    else
       if (has_DD .and. abs(dq) > 1.0e-14_dp) then
          r = (q_DD - q_D) / dq
          psi = max(0.0_dp, min(2.0_dp * r, (2.0_dp + r) / 3.0_dp, 2.0_dp))
       end if
       res = q_D - 0.5_dp * psi * dq
    end if
  end function cui_face

  pure subroutine div_flux_cell_cui(mesh, phi, u_adv, v_adv, dx, dy, use_cui, div_f)
    type(mesh_2d_t), intent(in) :: mesh
    real(dp), intent(in)  :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), intent(in)  :: u_adv(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), intent(in)  :: v_adv(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), intent(in)  :: dx, dy
    logical,  intent(in)  :: use_cui
    real(dp), intent(out) :: div_f(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    integer  :: i, j, nx, ny
    logical  :: has_im2, has_ip2, has_jm2, has_jp2
    real(dp) :: u_e, u_w, v_n, v_s, p_c, p_w1, p_e1, p_s1, p_n1, p_w2, p_e2, p_s2, p_n2
    real(dp) :: phi_e, phi_w, phi_n, phi_s

    nx = mesh%nx_local
    ny = mesh%ny_local
    div_f = 0.0_dp
    do j = 1, ny
       do i = 1, nx
          u_e = u_adv(i + 1, j); u_w = u_adv(i, j)
          v_n = v_adv(i, j + 1); v_s = v_adv(i, j)
          has_im2 = (i - 2 >= 0); has_ip2 = (i + 2 <= nx + 1)
          has_jm2 = (j - 2 >= 0); has_jp2 = (j + 2 <= ny + 1)
          p_c  = phi(i, j)
          p_w1 = phi(i - 1, j); p_e1 = phi(i + 1, j)
          p_s1 = phi(i, j - 1); p_n1 = phi(i, j + 1)
          p_w2 = merge(phi(max(0, i - 2), j), p_w1, has_im2)
          p_e2 = merge(phi(min(nx + 1, i + 2), j), p_e1, has_ip2)
          p_s2 = merge(phi(i, max(0, j - 2)), p_s1, has_jm2)
          p_n2 = merge(phi(i, min(ny + 1, j + 2)), p_n1, has_jp2)
          phi_e = cui_face(p_w1, p_c, p_e1, p_e2, u_e, .true., has_ip2, use_cui)
          phi_w = cui_face(p_w2, p_w1, p_c, p_e1, u_w, has_im2, .true., use_cui)
          phi_n = cui_face(p_s1, p_c, p_n1, p_n2, v_n, .true., has_jp2, use_cui)
          phi_s = cui_face(p_s2, p_s1, p_c, p_n1, v_s, has_jm2, .true., use_cui)
          div_f(i, j) = (u_e * phi_e - u_w * phi_w) / dx + (v_n * phi_n - v_s * phi_s) / dy
       end do
    end do
  end subroutine div_flux_cell_cui

  pure subroutine div_flux_u_cui(mesh, rhou, u_adv, v_adv, dx, dy, u_nx, i_min_w, i_max_e, j_min_s, j_max_n, use_cui, div_fu)
    type(mesh_2d_t), intent(in) :: mesh
    real(dp), intent(in)  :: rhou(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), intent(in)  :: u_adv(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), intent(in)  :: v_adv(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), intent(in)  :: dx, dy
    integer,  intent(in)  :: u_nx, i_min_w, i_max_e, j_min_s, j_max_n
    logical,  intent(in)  :: use_cui
    real(dp), intent(out) :: div_fu(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    integer  :: i, j, nx, ny
    real(dp) :: u_c, u_w, v_node_n, v_node_s, val_e, val_w, val_n, val_s

    nx = mesh%nx_local; ny = mesh%ny_local
    div_fu = 0.0_dp
    do j = 1, ny
       do i = 1, u_nx
          u_c = 0.5_dp * (u_adv(i, j) + merge(u_adv(i + 1, j), u_adv(i, j), i < i_max_e))
          u_w = 0.5_dp * (u_adv(i, j) + merge(u_adv(i - 1, j), u_adv(i, j), i > i_min_w))
          v_node_n = 0.5_dp * (v_adv(min(nx, i), j + 1) + v_adv(max(0, i - 1), j + 1))
          v_node_s = 0.5_dp * (v_adv(min(nx, i), j)     + v_adv(max(0, i - 1), j))
          val_e = cui_face(rhou(max(i_min_w, i - 1), j), rhou(i, j), &
                           rhou(min(i_max_e, i + 1), j), rhou(min(i_max_e, i + 2), j), &
                           u_c, i - 1 >= i_min_w, i + 2 <= i_max_e, use_cui)
          val_w = cui_face(rhou(max(i_min_w, i - 2), j), rhou(max(i_min_w, i - 1), j), &
                           rhou(i, j), rhou(min(i_max_e, i + 1), j), u_w, i - 2 >= i_min_w, i + 1 <= i_max_e, use_cui)
          val_n = cui_face(rhou(i, max(j_min_s, j - 1)), rhou(i, j), &
                           rhou(i, min(j_max_n, j + 1)), rhou(i, min(j_max_n, j + 2)), &
                           v_node_n, j - 1 >= j_min_s, j + 2 <= j_max_n, use_cui)
          val_s = cui_face(rhou(i, max(j_min_s, j - 2)), rhou(i, max(j_min_s, j - 1)), &
                           rhou(i, j), rhou(i, min(j_max_n, j + 1)), v_node_s, j - 2 >= j_min_s, j + 1 <= j_max_n, use_cui)
          div_fu(i, j) = (u_c * val_e - u_w * val_w) / dx + (v_node_n * val_n - v_node_s * val_s) / dy
       end do
    end do
  end subroutine div_flux_u_cui

  pure subroutine div_flux_v_cui(mesh, rhov, u_adv, v_adv, dx, dy, v_ny, j_min_s, use_cui, div_fv)
    type(mesh_2d_t), intent(in) :: mesh
    real(dp), intent(in)  :: rhov(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), intent(in)  :: u_adv(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), intent(in)  :: v_adv(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), intent(in)  :: dx, dy
    integer,  intent(in)  :: v_ny, j_min_s
    logical,  intent(in)  :: use_cui
    real(dp), intent(out) :: div_fv(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    integer  :: i, j, nx, ny, i_min_w, i_max_e, j_max_n
    real(dp) :: v_c, v_s, u_node_e, u_node_w, val_e, val_w, val_n, val_s

    nx = mesh%nx_local; ny = mesh%ny_local
    i_min_w = merge(1, 0, mesh%is_boundary_left)
    i_max_e = merge(nx, nx + 1, mesh%is_boundary_right)
    j_max_n = merge(v_ny, ny + 1, mesh%is_boundary_top)
    div_fv = 0.0_dp
    do j = 1, v_ny
       do i = 1, nx
          v_c = 0.5_dp * (v_adv(i, j) + merge(v_adv(i, j + 1), v_adv(i, j), j < j_max_n))
          v_s = 0.5_dp * (v_adv(i, j) + merge(v_adv(i, j - 1), v_adv(i, j), j > j_min_s))
          u_node_e = 0.5_dp * (u_adv(i + 1, min(ny, j)) + u_adv(i + 1, max(0, j - 1)))
          u_node_w = 0.5_dp * (u_adv(i,     min(ny, j)) + u_adv(i,     max(0, j - 1)))
          val_e = cui_face(rhov(max(i_min_w, i - 1), j), rhov(i, j), &
                           rhov(min(i_max_e, i + 1), j), rhov(min(i_max_e, i + 2), j), &
                           u_node_e, i - 1 >= i_min_w, i + 2 <= i_max_e, use_cui)
          val_w = cui_face(rhov(max(i_min_w, i - 2), j), rhov(max(i_min_w, i - 1), j), &
                           rhov(i, j), rhov(min(i_max_e, i + 1), j), u_node_w, i - 2 >= i_min_w, i + 1 <= i_max_e, use_cui)
          val_n = cui_face(rhov(i, max(j_min_s, j - 1)), rhov(i, j), &
                           rhov(i, min(j_max_n, j + 1)), rhov(i, min(j_max_n, j + 2)), &
                           v_c, j - 1 >= j_min_s, j + 2 <= j_max_n, use_cui)
          val_s = cui_face(rhov(i, max(j_min_s, j - 2)), rhov(i, max(j_min_s, j - 1)), &
                           rhov(i, j), rhov(i, min(j_max_n, j + 1)), v_s, j - 2 >= j_min_s, j + 1 <= j_max_n, use_cui)
          div_fv(i, j) = (u_node_e * val_e - u_node_w * val_w) / dx + (v_c * val_n - v_s * val_s) / dy
       end do
    end do
  end subroutine div_flux_v_cui

  pure real(dp) function laminar_mu_cell(fields, i, j)
    type(flow_fields_t), intent(in) :: fields
    integer,             intent(in) :: i, j
    real(dp) :: mt
    mt = 0.0_dp
    if (allocated(fields%mu_t)) mt = fields%mu_t(i, j)
    laminar_mu_cell = max(1.0e-12_dp, fields%mu(i, j) - mt)
  end function laminar_mu_cell

  pure real(dp) function face_harmonic_k(k1, k2)
    real(dp), intent(in) :: k1, k2
    real(dp) :: den
    den = k1 + k2
    face_harmonic_k = merge(2.0_dp * k1 * k2 / den, 0.0_dp, den > 1.0e-30_dp)
  end function face_harmonic_k

  subroutine compute_5pt_ilu0_inv_1d(nx_l, ny_l, aW, aS, aN, aE, aP, ilu_inv)
    integer,  intent(in)  :: nx_l, ny_l
    real(dp), intent(in)  :: aW(:), aS(:), aN(:), aE(:), aP(:)
    real(dp), intent(out) :: ilu_inv(:)
    integer  :: i, j, dof
    real(dp) :: dtild

    do j = 1, ny_l
      do i = 1, nx_l
        dof = (j - 1) * nx_l + i
        dtild = aP(dof)
        if (j > 1) dtild = dtild - aS(dof) * ilu_inv(dof - nx_l) * aN(dof - nx_l)
        if (i > 1) dtild = dtild - aW(dof) * ilu_inv(dof - 1)    * aE(dof - 1)
        if (abs(dtild) < 1.0e-15_dp) dtild = sign(1.0e-15_dp, dtild)
        ilu_inv(dof) = 1.0_dp / dtild
      end do
    end do
  end subroutine compute_5pt_ilu0_inv_1d

  subroutine compute_5pt_ilu0_inv_2d(nx_l, ny_l, aW, aS, aN, aE, aP, ilu_inv)
    integer,  intent(in)  :: nx_l, ny_l
    real(dp), intent(in)  :: aW(:, :), aS(:, :), aN(:, :), aE(:, :), aP(:, :)
    real(dp), intent(out) :: ilu_inv(:)
    integer  :: i, j, dof
    real(dp) :: dtild

    do j = 1, ny_l
      do i = 1, nx_l
        dof = (j - 1) * nx_l + i
        dtild = aP(i, j)
        if (j > 1) dtild = dtild - aS(i, j) * ilu_inv(dof - nx_l) * aN(i, j - 1)
        if (i > 1) dtild = dtild - aW(i, j) * ilu_inv(dof - 1)    * aE(i - 1, j)
        if (abs(dtild) < 1.0e-15_dp) dtild = sign(1.0e-15_dp, dtild)
        ilu_inv(dof) = 1.0_dp / dtild
      end do
    end do
  end subroutine compute_5pt_ilu0_inv_2d

  !-----------------------------------------------------------------------------
  ! Couplage visqueux hors-diagonale F_uv 2D : rhs_u <- rhs_u - F_uv * r_v
  !-----------------------------------------------------------------------------
  subroutine apply_Fuv_2d(mesh, cfg, fields, rv, rhs_u)
    type(mesh_2d_t),     intent(in)    :: mesh
    type(config_t),      intent(in)    :: cfg
    type(flow_fields_t), intent(in)    :: fields
    real(dp),            intent(in)    :: rv(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),            intent(inout) :: rhs_u(:)

    integer  :: i, j, nx, ny, u_nx, dof
    real(dp) :: dx, dy, dv_dy_e, dv_dy_w, dv_dx_n, dv_dx_s, tn, ts, c_term
    logical  :: is_wall, use_tens, rough_bot

    nx = mesh%nx_local; ny = mesh%ny_local
    u_nx = nx; if (mesh%is_boundary_right) u_nx = u_nx + 1
    dx = mesh%dx; dy = mesh%dy
    use_tens = (cfg%viscous_model == VISCOUS_TENSORIAL) .and. allocated(fields%eta_node) .and. allocated(fields%lambda_v)

    do j = 1, ny
      rough_bot = (j == 1 .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%btype == BC_DIRICHLET .and. &
                   cfg%turbulence%enabled .and. trim(cfg%turbulence%wall_stress_model) == "LOG_LAW" .and. &
                   cfg%turbulence%roughness_ks > 0.0_dp)
      do i = 1, u_nx
        is_wall = (i == 1 .and. mesh%is_boundary_left) .or. &
                  (i == u_nx .and. mesh%is_boundary_right) .or. &
                  (is_u_face_in_obstacle(mesh, cfg, i, j) .and. get_u_obstacle_perm(mesh, cfg, i, j) <= 1.0e-12_dp)
        if (is_wall) cycle

        dof = (j - 1) * u_nx + i
        dv_dy_e = (rv(i,     j + 1) - rv(i,     j)) / dy
        dv_dy_w = (rv(i - 1, j + 1) - rv(i - 1, j)) / dy
        dv_dx_n = (rv(i,     j + 1) - rv(i - 1, j + 1)) / dx
        dv_dx_s = (rv(i,     j    ) - rv(i - 1, j    )) / dx

        if (use_tens) then
          tn = fields%eta_node(i, j + 1) * dv_dx_n
          if (rough_bot .and. .not. is_u_face_in_obstacle(mesh, cfg, i, j)) then
            ts = 0.0_dp
          else
            ts = fields%eta_node(i, j) * dv_dx_s
          end if
          c_term = -(tn - ts) * dx - dy * (fields%lambda_v(i, j) * dv_dy_e - fields%lambda_v(i - 1, j) * dv_dy_w)
        else
          tn = fields%mu_node(i, j + 1) * dv_dx_n
          if (rough_bot .and. .not. is_u_face_in_obstacle(mesh, cfg, i, j)) then
            ts = 0.0_dp
          else
            ts = fields%mu_node(i, j) * dv_dx_s
          end if
          c_term = -(tn - ts) * dx
          if (cfg%compressible) then
            c_term = c_term + (2.0_dp / 3.0_dp) * dy * (fields%mu(i, j) * dv_dy_e - fields%mu(i - 1, j) * dv_dy_w)
          end if
        end if
        rhs_u(dof) = rhs_u(dof) - c_term
      end do
    end do
  end subroutine apply_Fuv_2d

  !-----------------------------------------------------------------------------
  ! Opérateur convectif scalaire dans l'espace de pression N_p^(1) (El Ouafa C&F 2023 Éq. 21c)
  !-----------------------------------------------------------------------------
  subroutine apply_Np_2d(mesh, fields, phi, np_out)
    type(mesh_2d_t),     intent(in)  :: mesh
    type(flow_fields_t), intent(in)  :: fields
    real(dp),            intent(in)  :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),            intent(out) :: np_out(1:mesh%nx_local, 1:mesh%ny_local)

    integer  :: i, j, nx, ny
    real(dp) :: dx, dy, fe, fw, fn, fs

    nx = mesh%nx_local; ny = mesh%ny_local
    dx = mesh%dx; dy = mesh%dy
    do j = 1, ny
      do i = 1, nx
        fe = (max(fields%u(i + 1, j), 0.0_dp) * phi(i, j)     + min(fields%u(i + 1, j), 0.0_dp) * phi(i + 1, j)) * dy
        fw = (max(fields%u(i,     j), 0.0_dp) * phi(i - 1, j) + min(fields%u(i,     j), 0.0_dp) * phi(i,     j)) * dy
        fn = (max(fields%v(i, j + 1), 0.0_dp) * phi(i, j)     + min(fields%v(i, j + 1), 0.0_dp) * phi(i, j + 1)) * dx
        fs = (max(fields%v(i, j    ), 0.0_dp) * phi(i, j - 1) + min(fields%v(i, j    ), 0.0_dp) * phi(i,     j)) * dx
        np_out(i, j) = (fe - fw) + (fn - fs)
      end do
    end do
  end subroutine apply_Np_2d

end module module_navier_stokes
