! [Procédure/Module] module module_mpi_comm
module module_mpi_comm
  use module_precision, only: dp
  use module_constants
  use module_mesh, only: mesh_2d_t, x_center, y_center, x_face, y_face
  use module_fields, only: flow_fields_t
  use module_config, only: config_t
  implicit none
  private
  include 'mpif.h'

  public :: exchange_halos_scalar
  public :: exchange_halos_velocity
  public :: apply_velocity_bc
  public :: apply_thermal_bc
  public :: apply_vof_bc
  public :: global_max_val, global_min_val, global_sum_val
  public :: sync_u, sync_v, sync_cell_scalar, accumulate_cell_halo
  public :: exchange_tvd_vel_second_ring
  public :: apply_boundary_conditions, apply_thermal_boundary_conditions
  public :: global_max, global_min, global_sum, global_norm2, global_dot_product
  public :: global_all_logical

contains

  ! [Procédure/Module] subroutine exchange_halos_scalar
  subroutine exchange_halos_scalar(field, mesh)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(inout) :: field(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    ! Déclaration de variable locale / paramètre de calcul
    integer :: nx, ny, ierr
    ! Déclaration de variable locale / paramètre de calcul
    integer :: reqs(8), n_reqs
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: s_left(:), r_left(:), s_right(:), r_right(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: s_bot(:), r_bot(:), s_top(:), r_top(:)

    ! Affectation et calcul numérique
    nx = mesh%nx_local
    ! Affectation et calcul numérique
    ny = mesh%ny_local

    ! Affectation et calcul numérique
    if (mesh%size <= 1) then
       if (.not. mesh%is_boundary_left) then
          field(0, 0:ny+1)    = field(nx, 0:ny+1)
          field(nx+1, 0:ny+1) = field(1, 0:ny+1)
       end if
       if (.not. mesh%is_boundary_bottom) then
          field(0:nx+1, 0)    = field(0:nx+1, ny)
          field(0:nx+1, ny+1) = field(0:nx+1, 1)
       end if
       return
    end if

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(s_left(ny), r_left(ny), s_right(ny), r_right(ny))
    ! Allocation dynamique de tableau contigu en mémoire (incluant 0 et nx+1 pour les 4 coins diagonaux)
    allocate(s_bot(0:nx+1), r_bot(0:nx+1), s_top(0:nx+1), r_top(0:nx+1))

    ! Affectation et calcul numérique
    s_left(:)  = field(1, 1:ny)
    ! Affectation et calcul numérique
    s_right(:) = field(nx, 1:ny)

    ! Affectation et calcul numérique
    n_reqs = 0
    ! Évaluation de la condition logique
    if (mesh%neighbor_west /= MPI_PROC_NULL) then
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Irecv(r_left, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 10, mesh%comm, reqs(n_reqs+1), ierr)
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Isend(s_left, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 11, mesh%comm, reqs(n_reqs+2), ierr)
       ! Affectation et calcul numérique
       n_reqs = n_reqs + 2
    end if
    ! Évaluation de la condition logique
    if (mesh%neighbor_east /= MPI_PROC_NULL) then
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Irecv(r_right, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 11, mesh%comm, reqs(n_reqs+1), ierr)
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Isend(s_right, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 10, mesh%comm, reqs(n_reqs+2), ierr)
       ! Affectation et calcul numérique
       n_reqs = n_reqs + 2
    end if

    ! Évaluation de la condition logique
    if (n_reqs > 0) then
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE, ierr)
    end if

    ! Affectation et calcul numérique
    if (mesh%neighbor_west /= MPI_PROC_NULL) field(0, 1:ny) = r_left(:)
    ! Affectation et calcul numérique
    if (mesh%neighbor_east /= MPI_PROC_NULL) field(nx+1, 1:ny) = r_right(:)

    ! Affectation et calcul numérique (incluant i=0 et i=nx+1 pour propager les 4 coins diagonaux)
    s_bot(0:nx+1) = field(0:nx+1, 1)
    ! Actualisation de la pression statique au centre de la maille
    s_top(0:nx+1) = field(0:nx+1, ny)

    ! Affectation et calcul numérique
    n_reqs = 0
    ! Évaluation de la condition logique
    if (mesh%neighbor_south /= MPI_PROC_NULL) then
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Irecv(r_bot, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 20, mesh%comm, reqs(n_reqs+1), ierr)
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Isend(s_bot, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 21, mesh%comm, reqs(n_reqs+2), ierr)
       ! Affectation et calcul numérique
       n_reqs = n_reqs + 2
    end if
    ! Évaluation de la condition logique
    if (mesh%neighbor_north /= MPI_PROC_NULL) then
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Irecv(r_top, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 21, mesh%comm, reqs(n_reqs+1), ierr)
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Isend(s_top, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 20, mesh%comm, reqs(n_reqs+2), ierr)
       ! Affectation et calcul numérique
       n_reqs = n_reqs + 2
    end if

    ! Évaluation de la condition logique
    if (n_reqs > 0) then
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE, ierr)
    end if

    ! Affectation et calcul numérique
    if (mesh%neighbor_south /= MPI_PROC_NULL) field(0:nx+1, 0) = r_bot(0:nx+1)
    ! Affectation et calcul numérique
    if (mesh%neighbor_north /= MPI_PROC_NULL) field(0:nx+1, ny+1) = r_top(0:nx+1)
  end subroutine exchange_halos_scalar

  ! [Procédure/Module] subroutine exchange_halos_velocity
  subroutine exchange_halos_velocity(u, v, mesh)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(inout) :: u(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(inout) :: v(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    ! Déclaration de variable locale / paramètre de calcul
    integer :: nx, ny, ierr
    ! Déclaration de variable locale / paramètre de calcul
    integer :: reqs(8), n_reqs
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: su_l(:), ru_l(:), su_r(:), ru_r(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: sv_l(:), rv_l(:), sv_r(:), rv_r(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: su_b(:), ru_b(:), su_t(:), ru_t(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: sv_b(:), rv_b(:), sv_t(:), rv_t(:)

    ! Échange des halos (incluant la périodicité auto-bouclée si mesh%size == 1)
    ! Affectation et calcul numérique
    nx = mesh%nx_local
    ! Affectation et calcul numérique
    ny = mesh%ny_local

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(su_l(ny), ru_l(ny), su_r(ny), ru_r(ny))
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(sv_l(ny), rv_l(ny), sv_r(ny), rv_r(ny))

    ! Affectation et calcul numérique
    su_l(:) = u(1, 1:ny)
    ! Affectation et calcul numérique
    su_r(:) = u(nx, 1:ny)
    ! Affectation et calcul numérique
    sv_l(:) = v(1, 1:ny)
    ! Affectation et calcul numérique
    sv_r(:) = v(nx, 1:ny)

    ! Affectation et calcul numérique
    n_reqs = 0
    ! Évaluation de la condition logique
    if (mesh%neighbor_west /= MPI_PROC_NULL) then
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Irecv(ru_l, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 30, mesh%comm, reqs(n_reqs+1), ierr)
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Isend(su_l, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 31, mesh%comm, reqs(n_reqs+2), ierr)
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Irecv(rv_l, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 32, mesh%comm, reqs(n_reqs+3), ierr)
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Isend(sv_l, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 33, mesh%comm, reqs(n_reqs+4), ierr)
       ! Affectation et calcul numérique
       n_reqs = n_reqs + 4
    end if
    ! Évaluation de la condition logique
    if (mesh%neighbor_east /= MPI_PROC_NULL) then
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Irecv(ru_r, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 31, mesh%comm, reqs(n_reqs+1), ierr)
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Isend(su_r, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 30, mesh%comm, reqs(n_reqs+2), ierr)
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Irecv(rv_r, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 33, mesh%comm, reqs(n_reqs+3), ierr)
       ! Appel à la bibliothèque de communication parallèle MPI
       call MPI_Isend(sv_r, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 32, mesh%comm, reqs(n_reqs+4), ierr)
       ! Affectation et calcul numérique
       n_reqs = n_reqs + 4
    end if

    if (n_reqs > 0) call MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE, ierr)

    ! Évaluation de la condition logique
    if (mesh%neighbor_west /= MPI_PROC_NULL) then
       ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
       u(0, 1:ny) = ru_l(:)
       ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
       v(0, 1:ny) = rv_l(:)
    end if
    ! Évaluation de la condition logique
    if (mesh%neighbor_east /= MPI_PROC_NULL) then
       ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
       u(nx+1, 1:ny) = ru_r(:)
       ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
       v(nx+1, 1:ny) = rv_r(:)
    end if

    allocate(su_b(nx+2), ru_b(nx+2), su_t(nx+2), ru_t(nx+2))
    allocate(sv_b(nx+2), rv_b(nx+2), sv_t(nx+2), rv_t(nx+2))

    su_b(:) = u(0:nx+1, 1)
    su_t(:) = u(0:nx+1, ny)
    sv_b(:) = v(0:nx+1, 1)
    sv_t(:) = v(0:nx+1, ny)

    n_reqs = 0
    if (mesh%neighbor_south /= MPI_PROC_NULL) then
       call MPI_Irecv(ru_b, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 40, mesh%comm, reqs(n_reqs+1), ierr)
       call MPI_Isend(su_b, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 41, mesh%comm, reqs(n_reqs+2), ierr)
       call MPI_Irecv(rv_b, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 42, mesh%comm, reqs(n_reqs+3), ierr)
       call MPI_Isend(sv_b, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 43, mesh%comm, reqs(n_reqs+4), ierr)
       n_reqs = n_reqs + 4
    end if
    if (mesh%neighbor_north /= MPI_PROC_NULL) then
       call MPI_Irecv(ru_t, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 41, mesh%comm, reqs(n_reqs+1), ierr)
       call MPI_Isend(su_t, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 40, mesh%comm, reqs(n_reqs+2), ierr)
       call MPI_Irecv(rv_t, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 43, mesh%comm, reqs(n_reqs+3), ierr)
       call MPI_Isend(sv_t, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 42, mesh%comm, reqs(n_reqs+4), ierr)
       n_reqs = n_reqs + 4
    end if

    if (n_reqs > 0) call MPI_Waitall(n_reqs, reqs, MPI_STATUSES_IGNORE, ierr)

    if (mesh%neighbor_south /= MPI_PROC_NULL) then
       u(0:nx+1, 0) = ru_b(:)
       v(0:nx+1, 0) = rv_b(:)
    end if
    if (mesh%neighbor_north /= MPI_PROC_NULL) then
       u(0:nx+1, ny+1) = ru_t(:)
       v(0:nx+1, ny+1) = rv_t(:)
    end if
  end subroutine exchange_halos_velocity

  ! [Procédure/Module] subroutine apply_velocity_bc
  subroutine apply_velocity_bc(fields, mesh, cfg, homogeneous)
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in) :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    logical, intent(in) :: homogeneous

    ! Déclaration de variable locale / paramètre de calcul
    integer :: nx, ny, i, j
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: u_l, v_l, u_r, v_r, u_b, v_b, u_t, v_t
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: y, h, u_inlet
    ! Déclaration des variables pour injecteur supérieur (Cas 3.3 Fluids 2021) et P2
    real(dp) :: x_c, xc_top, half_w_top, v_out_top
    real(dp) :: yc_in, hw_in, xc_b, hw_b, v_bot_use

    ! Affectation et calcul numérique
    nx = mesh%nx_local
    ! Affectation et calcul numérique
    ny = mesh%ny_local

    ! Affectation et calcul numérique
    u_l = merge(0.0_dp, cfg%bc_left%u, homogeneous)
    ! Affectation et calcul numérique
    v_l = merge(0.0_dp, cfg%bc_left%v, homogeneous)
    ! Affectation et calcul numérique
    u_r = merge(0.0_dp, cfg%bc_right%u, homogeneous)
    ! Affectation et calcul numérique
    v_r = merge(0.0_dp, cfg%bc_right%v, homogeneous)
    ! Affectation et calcul numérique
    u_b = merge(0.0_dp, cfg%bc_bottom%u, homogeneous)
    ! Affectation et calcul numérique
    v_b = merge(0.0_dp, cfg%bc_bottom%v, homogeneous)
    ! Affectation et calcul numérique
    u_t = merge(0.0_dp, cfg%bc_top%u, homogeneous)
    ! Affectation et calcul numérique
    v_t = merge(0.0_dp, cfg%bc_top%v, homogeneous)

    ! Traitement périodicité si 1 seul processus
    if (cfg%bc_left%btype == BC_PERIODIC .and. mesh%px == 1) then
       ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
       fields%u(0, 1:ny)    = fields%u(nx, 1:ny)
       ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
       fields%u(nx+1, 1:ny) = fields%u(1, 1:ny)
       ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
       fields%v(0, 1:ny)    = fields%v(nx, 1:ny)
       ! Mise à jour de la composante de vitesse discrète sur face décalée MAC
       fields%v(nx+1, 1:ny) = fields%v(1, 1:ny)
    end if
    ! Évaluation de la condition logique
    if (cfg%bc_bottom%btype == BC_PERIODIC .and. mesh%py == 1) then
       fields%v(1:nx, 0)    = fields%v(1:nx, ny)
       fields%v(1:nx, ny+1) = fields%v(1:nx, 1)
       fields%u(0:nx+1, 0)    = fields%u(0:nx+1, ny)
       fields%u(0:nx+1, ny+1) = fields%u(0:nx+1, 1)
    end if

    ! Raccordement des bords physiques étendu sur les colonnes/lignes fantômes des coins MPI
    block
      integer :: i_lo, i_hi, j_lo, j_hi
      logical :: in_j, in_i
      j_lo = merge(0, 1, .not. mesh%is_boundary_bottom)
      j_hi = merge(ny + 1, ny, .not. mesh%is_boundary_top)
      i_lo = merge(0, 1, .not. mesh%is_boundary_left)
      i_hi = merge(nx + 1, nx, .not. mesh%is_boundary_right)

      ! Bord Ouest physique (x = 0)
      if (mesh%neighbor_west == MPI_PROC_NULL .and. cfg%bc_left%btype /= BC_PERIODIC) then
         do j = j_lo, j_hi
            in_j = (j >= 1 .and. j <= ny)
            if (cfg%bc_left%btype == BC_DIRICHLET) then
               u_inlet = u_l
               if (.not. homogeneous .and. in_j .and. trim(cfg%bc_left%profile) == "PARABOLIC") then
                  y = y_center(mesh, j)
                  u_inlet = 6.0_dp * cfg%bc_left%u * y * (mesh%ly - y) / (mesh%ly * mesh%ly)
               else if (.not. homogeneous .and. in_j .and. trim(cfg%bc_left%profile) == "JET_INLET") then
                  yc_in = merge(cfg%bc_left%jet_center, 0.5_dp * mesh%ly, cfg%bc_left%jet_center > 0.0_dp)
                  hw_in = merge(0.5_dp * cfg%bc_left%jet_width, 0.04_dp, cfg%bc_left%jet_width > 0.0_dp)
                  u_inlet = merge(u_l, 0.0_dp, abs(y_center(mesh, j) - yc_in) <= hw_in)
               else if (.not. homogeneous .and. in_j .and. (trim(cfg%bc_left%profile) == "POISEUILLE_STEP" .or. &
                        (cfg%obs_enabled .and. cfg%obs_type == OBS_BOX .and. cfg%obs_x0 <= 1.0e-6_dp))) then
                  y = y_center(mesh, j)
                  if (y < cfg%obs_y1) then
                     u_inlet = 0.0_dp
                  else
                     h = mesh%ly - cfg%obs_y1
                     u_inlet = 6.0_dp * cfg%bc_left%u * (y - cfg%obs_y1) * (mesh%ly - y) / (h * h)
                  end if
               else if (.not. homogeneous .and. .not. in_j) then
                  u_inlet = fields%u(1, j)
               end if
               if (.not. homogeneous .and. in_j) fields%u(1, j) = u_inlet
               fields%u(0, j) = u_inlet
               fields%v(0, j) = 2.0_dp * v_l - fields%v(1, j)
            else if (cfg%bc_left%btype == BC_FREESLIP) then
               if (.not. homogeneous .and. in_j) fields%u(1, j) = 0.0_dp
               fields%u(0, j) = 0.0_dp
               fields%v(0, j) = fields%v(1, j)
            else if (cfg%bc_left%btype == BC_NEUMANN) then
               fields%u(0, j) = fields%u(1, j)
               fields%v(0, j) = fields%v(1, j)
            end if
         end do
      end if

      ! Bord Est physique (x = Lx)
      if (mesh%neighbor_east == MPI_PROC_NULL .and. cfg%bc_right%btype /= BC_PERIODIC) then
         do j = j_lo, j_hi
            in_j = (j >= 1 .and. j <= ny)
            if (cfg%bc_right%btype == BC_DIRICHLET) then
               if (.not. homogeneous .and. in_j) fields%u(nx+1, j) = u_r
               fields%v(nx+1, j) = 2.0_dp * v_r - fields%v(nx, j)
            else if (cfg%bc_right%btype == BC_FREESLIP) then
               if (.not. homogeneous .and. in_j) fields%u(nx+1, j) = 0.0_dp
               fields%v(nx+1, j) = fields%v(nx, j)
            else if (cfg%bc_right%btype == BC_NEUMANN) then
               if (.not. homogeneous .and. in_j) fields%u(nx+1, j) = fields%u(nx, j)
               fields%v(nx+1, j) = fields%v(nx, j)
            end if
         end do
      end if

      ! Bord Sud physique (y = 0)
      if (mesh%neighbor_south == MPI_PROC_NULL .and. cfg%bc_bottom%btype /= BC_PERIODIC) then
         do i = i_lo, i_hi
            in_i = (i >= 1 .and. i <= nx)
            if (cfg%bc_bottom%btype == BC_DIRICHLET) then
               v_bot_use = v_b
               if (.not. homogeneous .and. in_i .and. trim(cfg%bc_bottom%profile) == "JET_INLET") then
                  xc_b = merge(cfg%bc_bottom%jet_center, 0.5_dp * mesh%lx, cfg%bc_bottom%jet_center > 0.0_dp)
                  hw_b = merge(0.5_dp * cfg%bc_bottom%jet_width, 0.04_dp, cfg%bc_bottom%jet_width > 0.0_dp)
                  v_bot_use = merge(v_b, 0.0_dp, abs(x_center(mesh, i) - xc_b) <= hw_b)
               end if
               if (.not. homogeneous .and. in_i) fields%v(i, 1) = v_bot_use
               fields%v(i, 0) = v_bot_use
               if (ny >= 2) then
                  fields%u(i, 0) = (8.0_dp * u_b - 6.0_dp * fields%u(i, 1) + fields%u(i, 2)) / 3.0_dp
               else
                  fields%u(i, 0) = 2.0_dp * u_b - fields%u(i, 1)
               end if
            else if (cfg%bc_bottom%btype == BC_FREESLIP) then
               if (.not. homogeneous .and. in_i) fields%v(i, 1) = 0.0_dp
               fields%v(i, 0) = 0.0_dp
               fields%u(i, 0) = fields%u(i, 1)
            else if (cfg%bc_bottom%btype == BC_NEUMANN) then
               fields%u(i, 0) = fields%u(i, 1)
               fields%v(i, 0) = fields%v(i, 1)
            end if
         end do
      end if

      ! Bord Nord physique (y = Ly)
      if (mesh%neighbor_north == MPI_PROC_NULL .and. cfg%bc_top%btype /= BC_PERIODIC) then
         if (trim(cfg%bc_top%profile) == "JET_INLET") then
            xc_top = merge(cfg%bc_top%jet_center, 0.5_dp * mesh%lx, cfg%bc_top%jet_center > 0.0_dp)
            half_w_top = merge(0.5_dp * cfg%bc_top%jet_width, 0.04_dp, cfg%bc_top%jet_width > 0.0_dp)
            y = 0.0_dp
            do i = 1, mesh%nx_global
               if (abs((real(i, dp) - 0.5_dp) * mesh%dx - xc_top) <= half_w_top) y = y + mesh%dx
            end do
            if (y < 1.0e-12_dp) y = 2.0_dp * half_w_top
            v_out_top = -v_t * (2.0_dp * half_w_top) / (mesh%lx - y)
            do i = i_lo, i_hi
               in_i = (i >= 1 .and. i <= nx)
               x_c = x_center(mesh, i)
               if (in_i) then
                  if (abs(x_c - xc_top) <= half_w_top) then
                     if (.not. homogeneous) fields%v(i, ny+1) = v_t * (2.0_dp * half_w_top) / y
                  else
                     if (.not. homogeneous) fields%v(i, ny+1) = v_out_top
                  end if
               end if
               if (abs(x_face(mesh, i) - xc_top) <= half_w_top) then
                  fields%u(i, ny+1) = 0.0_dp
               else
                  fields%u(i, ny+1) = fields%u(i, ny)
               end if
            end do
            if (mesh%is_boundary_right) fields%u(nx+1, ny+1) = fields%u(nx+1, ny)
         else
            do i = i_lo, i_hi
               in_i = (i >= 1 .and. i <= nx)
               if (cfg%bc_top%btype == BC_DIRICHLET) then
                  if (.not. homogeneous .and. in_i) fields%v(i, ny+1) = v_t
                  if (ny >= 2) then
                     fields%u(i, ny+1) = (8.0_dp * u_t - 6.0_dp * fields%u(i, ny) + fields%u(i, ny-1)) / 3.0_dp
                  else
                     fields%u(i, ny+1) = 2.0_dp * u_t - fields%u(i, ny)
                  end if
               else if (cfg%bc_top%btype == BC_FREESLIP) then
                  if (.not. homogeneous .and. in_i) fields%v(i, ny+1) = 0.0_dp
                  fields%u(i, ny+1) = fields%u(i, ny)
               else if (cfg%bc_top%btype == BC_NEUMANN) then
                  fields%u(i, ny+1) = fields%u(i, ny)
                  if (.not. homogeneous .and. in_i) fields%v(i, ny+1) = fields%v(i, ny)
               end if
            end do
         end if
      end if
    end block

    ! Raccordement des vitesses fantômes aux coins physiques pour l'interpolation CVI
    ! et extrapolation Neumann homogène de la pression aux bords physiques
    if (.not. homogeneous) then
       if (mesh%neighbor_west  == MPI_PROC_NULL .and. cfg%bc_left%btype   /= BC_PERIODIC) fields%p(0, 1:ny)    = fields%p(1, 1:ny)
       if (mesh%neighbor_east  == MPI_PROC_NULL .and. cfg%bc_right%btype  /= BC_PERIODIC) fields%p(nx+1, 1:ny) = fields%p(nx, 1:ny)
       if (mesh%neighbor_south == MPI_PROC_NULL .and. cfg%bc_bottom%btype /= BC_PERIODIC) fields%p(1:nx, 0)    = fields%p(1:nx, 1)
       if (mesh%neighbor_north == MPI_PROC_NULL .and. cfg%bc_top%btype    /= BC_PERIODIC) fields%p(1:nx, ny+1) = fields%p(1:nx, ny)
       if (mesh%neighbor_east == MPI_PROC_NULL .and. cfg%bc_right%btype /= BC_PERIODIC) then
          if (mesh%neighbor_south == MPI_PROC_NULL .and. cfg%bc_bottom%btype /= BC_PERIODIC) then
             fields%u(nx+1, 0) = fields%u(nx+1, 1)
             fields%v(nx+1, 0) = fields%v(nx, 0)
          end if
          if (mesh%neighbor_north == MPI_PROC_NULL .and. cfg%bc_top%btype /= BC_PERIODIC) then
             fields%u(nx+1, ny+1) = fields%u(nx+1, ny)
             fields%v(nx+1, ny+1) = fields%v(nx, ny+1)
          end if
       end if
       if (mesh%neighbor_west == MPI_PROC_NULL .and. cfg%bc_left%btype /= BC_PERIODIC .and. &
           mesh%neighbor_north == MPI_PROC_NULL .and. cfg%bc_top%btype /= BC_PERIODIC) then
          fields%v(0, ny+1) = fields%v(1, ny+1)
       end if
    end if
  end subroutine apply_velocity_bc

  ! [Procédure/Module] subroutine apply_thermal_bc
  subroutine apply_thermal_bc(fields, mesh, cfg)
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in) :: cfg

    ! Déclaration de variable locale / paramètre de calcul
    integer :: nx, ny, i, j
    ! Affectation et calcul numérique
    nx = mesh%nx_local
    ! Affectation et calcul numérique
    ny = mesh%ny_local

    ! Périodicité thermique
    if (cfg%bc_left%thermal_type == BC_PERIODIC .and. mesh%px == 1) then
       ! Évolution du champ scalaire de température
       fields%T(0, 1:ny)    = fields%T(nx, 1:ny)
       ! Évolution du champ scalaire de température
       fields%T(nx+1, 1:ny) = fields%T(1, 1:ny)
    end if
    ! Évaluation de la condition logique
    if (cfg%bc_bottom%thermal_type == BC_PERIODIC .and. mesh%py == 1) then
       ! Évolution du champ scalaire de température
       fields%T(1:nx, 0)    = fields%T(1:nx, ny)
       ! Évolution du champ scalaire de température
       fields%T(1:nx, ny+1) = fields%T(1:nx, 1)
    end if

    ! Bord Ouest physique (x = 0)
    if (mesh%neighbor_west == MPI_PROC_NULL) then
       ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
       do j = 1, ny
          ! Évaluation de la condition logique
          if (cfg%bc_left%thermal_type == THERMAL_DIRICHLET) then
             ! Évolution du champ scalaire de température
             fields%T(0, j) = 2.0_dp * cfg%bc_left%T - fields%T(1, j)
          ! Branche par défaut si condition non satisfaite
          else
             ! Évolution du champ scalaire de température
             fields%T(0, j) = fields%T(1, j)
          end if
       end do
    end if

    ! Bord Est physique (x = Lx)
    if (mesh%neighbor_east == MPI_PROC_NULL) then
       ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
       do j = 1, ny
          ! Évaluation de la condition logique
          if (cfg%bc_right%thermal_type == THERMAL_DIRICHLET) then
             ! Évolution du champ scalaire de température
             fields%T(nx+1, j) = 2.0_dp * cfg%bc_right%T - fields%T(nx, j)
          ! Branche par défaut si condition non satisfaite
          else
             ! Évolution du champ scalaire de température
             fields%T(nx+1, j) = fields%T(nx, j)
          end if
       end do
    end if

    ! Bord Sud physique (y = 0)
    if (mesh%neighbor_south == MPI_PROC_NULL) then
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, nx
          ! Évaluation de la condition logique
          if (cfg%bc_bottom%thermal_type == THERMAL_DIRICHLET) then
             ! Évolution du champ scalaire de température
             fields%T(i, 0) = 2.0_dp * cfg%bc_bottom%T - fields%T(i, 1)
          ! Branche par défaut si condition non satisfaite
          else
             ! Évolution du champ scalaire de température
             fields%T(i, 0) = fields%T(i, 1)
          end if
       end do
    end if

    ! Bord Nord physique (y = Ly)
    if (mesh%neighbor_north == MPI_PROC_NULL) then
       ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
       do i = 1, nx
          ! Évaluation de la condition logique
          if (cfg%bc_top%thermal_type == THERMAL_DIRICHLET) then
             ! Évolution du champ scalaire de température
             fields%T(i, ny+1) = 2.0_dp * cfg%bc_top%T - fields%T(i, ny)
          ! Branche par défaut si condition non satisfaite
          else
             ! Évolution du champ scalaire de température
             fields%T(i, ny+1) = fields%T(i, ny)
          end if
       end do
    end if
  end subroutine apply_thermal_bc

  ! [Procédure/Module] subroutine apply_vof_bc
  subroutine apply_vof_bc(fields, mesh, cfg)
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in) :: cfg

    ! Déclaration de variable locale / paramètre de calcul
    integer :: nx, ny, i, j
    real(dp) :: x_c, xc_top, half_w_top, xc_b, hw_b
    ! Affectation et calcul numérique
    nx = mesh%nx_local
    ! Affectation et calcul numérique
    ny = mesh%ny_local

    ! Affectation et calcul numérique (périodique ou Neumann / water_height P2)
    if (cfg%bc_left%btype == BC_PERIODIC .and. mesh%px == 1) then
       fields%C(0, 1:ny)    = fields%C(nx, 1:ny)
       fields%C(nx+1, 1:ny) = fields%C(1, 1:ny)
    else
       if (mesh%neighbor_west == MPI_PROC_NULL) then
          if (cfg%bc_left%water_height >= 0.0_dp) then
             do j = 1, ny
                fields%C(0, j) = max(0.0_dp, min(1.0_dp, (cfg%bc_left%water_height - y_face(mesh, j)) / mesh%dy))
             end do
          else
             fields%C(0, 1:ny) = fields%C(1, 1:ny)
          end if
       end if
       if (mesh%neighbor_east == MPI_PROC_NULL)  fields%C(nx+1, 1:ny) = fields%C(nx, 1:ny)
    end if
    if (cfg%bc_bottom%btype == BC_PERIODIC .and. mesh%py == 1) then
       fields%C(1:nx, 0)    = fields%C(1:nx, ny)
       fields%C(1:nx, ny+1) = fields%C(1:nx, 1)
    else
       if (mesh%neighbor_south == MPI_PROC_NULL) then
          if (trim(cfg%bc_bottom%profile) == "JET_INLET") then
             xc_b = merge(cfg%bc_bottom%jet_center, 0.5_dp * mesh%lx, cfg%bc_bottom%jet_center > 0.0_dp)
             hw_b = merge(0.5_dp * cfg%bc_bottom%jet_width, 0.04_dp, cfg%bc_bottom%jet_width > 0.0_dp)
             do i = 1, nx
                if (abs(x_center(mesh, i) - xc_b) <= hw_b) then
                   fields%C(i, 0) = 1.0_dp
                else
                   fields%C(i, 0) = fields%C(i, 1)
                end if
             end do
          else
             fields%C(1:nx, 0) = fields%C(1:nx, 1)
          end if
       end if
    end if
    ! Affectation et calcul numérique pour bord Nord
    if (mesh%neighbor_north == MPI_PROC_NULL) then
       if (trim(cfg%bc_top%profile) == "JET_INLET") then
          xc_top = merge(cfg%bc_top%jet_center, 0.5_dp * mesh%lx, cfg%bc_top%jet_center > 0.0_dp)
          half_w_top = merge(0.5_dp * cfg%bc_top%jet_width, 0.04_dp, cfg%bc_top%jet_width > 0.0_dp)
          do i = 1, nx
             x_c = x_center(mesh, i)
             if (abs(x_c - xc_top) <= half_w_top) then
                fields%C(i, ny+1) = 0.0_dp ! Injection continue de liquide (Fluide 2)
             else
                fields%C(i, ny+1) = 1.0_dp ! Gaz pur au bord superieur hors injecteur
             end if
          end do
       else
          fields%C(1:nx, ny+1) = fields%C(1:nx, ny)
       end if
    end if
  end subroutine apply_vof_bc

  ! Déclaration de variable locale / paramètre de calcul
  real(dp) function global_max_val(local_val, comm)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in) :: local_val
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(in) :: comm
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: res
    ! Déclaration de variable locale / paramètre de calcul
    integer :: ierr
    ! Appel à la bibliothèque de communication parallèle MPI
    call MPI_Allreduce(local_val, res, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm, ierr)
    ! Affectation et calcul numérique
    global_max_val = res
  end function global_max_val

  ! Déclaration de variable locale / paramètre de calcul
  real(dp) function global_min_val(local_val, comm)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in) :: local_val
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(in) :: comm
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: res
    ! Déclaration de variable locale / paramètre de calcul
    integer :: ierr
    ! Appel à la bibliothèque de communication parallèle MPI
    call MPI_Allreduce(local_val, res, 1, MPI_DOUBLE_PRECISION, MPI_MIN, comm, ierr)
    ! Affectation et calcul numérique
    global_min_val = res
  end function global_min_val

  ! Déclaration de variable locale / paramètre de calcul
  real(dp) function global_sum_val(local_val, comm)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in) :: local_val
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(in) :: comm
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: res
    ! Déclaration de variable locale / paramètre de calcul
    integer :: ierr
    ! Appel à la bibliothèque de communication parallèle MPI
    call MPI_Allreduce(local_val, res, 1, MPI_DOUBLE_PRECISION, MPI_SUM, comm, ierr)
    ! Affectation et calcul numérique
    global_sum_val = res
  end function global_sum_val

  ! [Procédure/Module] subroutine sync_u
  subroutine sync_u(mesh, u)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(inout) :: u(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    ! Appel de sous-programme modulaire
    call exchange_halos_scalar(u, mesh)
  end subroutine sync_u

  subroutine sync_v(mesh, v)
    type(mesh_2d_t), intent(in) :: mesh
    real(dp), intent(inout) :: v(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    call exchange_halos_scalar(v, mesh)
  end subroutine sync_v

  subroutine exchange_tvd_vel_second_ring(mesh, u, v, &
                                          u_m1_y, u_p2_y, u_m1_x, u_p2_x, &
                                          v_m1_y, v_p2_y, v_m1_x, v_p2_x, &
                                          has_l, has_r, has_b, has_t)
    type(mesh_2d_t), intent(in)  :: mesh
    real(dp),        intent(in)  :: u(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),        intent(in)  :: v(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),        intent(out) :: u_m1_y(0:mesh%ny_local+1), u_p2_y(0:mesh%ny_local+1)
    real(dp),        intent(out) :: v_m1_y(0:mesh%ny_local+1), v_p2_y(0:mesh%ny_local+1)
    real(dp),        intent(out) :: u_m1_x(0:mesh%nx_local+1), u_p2_x(0:mesh%nx_local+1)
    real(dp),        intent(out) :: v_m1_x(0:mesh%nx_local+1), v_p2_x(0:mesh%nx_local+1)
    logical,         intent(out) :: has_l, has_r, has_b, has_t

    integer :: nx, ny, i_e, i_w, j_n, j_s, ierr
    real(dp), allocatable :: su_r(:), su_l(:), sv_r(:), sv_l(:)
    real(dp), allocatable :: su_t(:), su_b(:), sv_t(:), sv_b(:)

    nx = mesh%nx_local
    ny = mesh%ny_local
    has_l = (.not. mesh%is_boundary_left)
    has_r = (.not. mesh%is_boundary_right)
    has_b = (.not. mesh%is_boundary_bottom)
    has_t = (.not. mesh%is_boundary_top)

    u_m1_y = 0.0_dp; u_p2_y = 0.0_dp; v_m1_y = 0.0_dp; v_p2_y = 0.0_dp
    u_m1_x = 0.0_dp; u_p2_x = 0.0_dp; v_m1_x = 0.0_dp; v_p2_x = 0.0_dp

    if (mesh%size == 1) then
       if (has_l .and. nx >= 2) then
          u_m1_y(:) = u(nx - 1, :)
          u_p2_y(:) = u(2, :)
          v_m1_y(:) = v(nx - 1, :)
          v_p2_y(:) = v(2, :)
       else
          has_l = .false.; has_r = .false.
       end if
       if (has_b .and. ny >= 2) then
          u_m1_x(:) = u(:, ny - 1)
          u_p2_x(:) = u(:, 2)
          v_m1_x(:) = v(:, ny - 1)
          v_p2_x(:) = v(:, 2)
       else
          has_b = .false.; has_t = .false.
       end if
       return
    end if

    i_e = min(nx, 2); i_w = max(1, nx - 1)
    allocate(su_r(0:ny+1), su_l(0:ny+1), sv_r(0:ny+1), sv_l(0:ny+1))
    su_r(:) = u(i_w, :); su_l(:) = u(i_e, :)
    sv_r(:) = v(i_w, :); sv_l(:) = v(i_e, :)
    call MPI_Sendrecv(su_r, ny+2, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 811, &
                      u_m1_y, ny+2, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 811, mesh%comm, MPI_STATUS_IGNORE, ierr)
    call MPI_Sendrecv(su_l, ny+2, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 812, &
                      u_p2_y, ny+2, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 812, mesh%comm, MPI_STATUS_IGNORE, ierr)
    call MPI_Sendrecv(sv_r, ny+2, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 813, &
                      v_m1_y, ny+2, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 813, mesh%comm, MPI_STATUS_IGNORE, ierr)
    call MPI_Sendrecv(sv_l, ny+2, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 814, &
                      v_p2_y, ny+2, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 814, mesh%comm, MPI_STATUS_IGNORE, ierr)
    deallocate(su_r, su_l, sv_r, sv_l)

    j_n = min(ny, 2); j_s = max(1, ny - 1)
    allocate(su_t(0:nx+1), su_b(0:nx+1), sv_t(0:nx+1), sv_b(0:nx+1))
    su_t(:) = u(:, j_s); su_b(:) = u(:, j_n)
    sv_t(:) = v(:, j_s); sv_b(:) = v(:, j_n)
    call MPI_Sendrecv(su_t, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 815, &
                      u_m1_x, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 815, mesh%comm, MPI_STATUS_IGNORE, ierr)
    call MPI_Sendrecv(su_b, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 816, &
                      u_p2_x, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 816, mesh%comm, MPI_STATUS_IGNORE, ierr)
    call MPI_Sendrecv(sv_t, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 817, &
                      v_m1_x, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 817, mesh%comm, MPI_STATUS_IGNORE, ierr)
    call MPI_Sendrecv(sv_b, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 818, &
                      v_p2_x, nx+2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 818, mesh%comm, MPI_STATUS_IGNORE, ierr)
    deallocate(su_t, su_b, sv_t, sv_b)
  end subroutine exchange_tvd_vel_second_ring

  ! [Procédure/Module] subroutine sync_cell_scalar
  subroutine sync_cell_scalar(mesh, s)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(inout) :: s(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    ! Appel de sous-programme modulaire
    call exchange_halos_scalar(s, mesh)
  end subroutine sync_cell_scalar

  ! [Procédure/Module] subroutine apply_boundary_conditions
  subroutine apply_boundary_conditions(mesh, cfg, fields, homogeneous)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in) :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Déclaration de variable locale / paramètre de calcul
    logical, intent(in) :: homogeneous
    ! Appel de sous-programme modulaire
    call apply_velocity_bc(fields, mesh, cfg, homogeneous)
  end subroutine apply_boundary_conditions

  ! [Procédure/Module] subroutine apply_thermal_boundary_conditions
  subroutine apply_thermal_boundary_conditions(mesh, cfg, fields)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in) :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(inout) :: fields
    ! Appel de sous-programme modulaire
    call apply_thermal_bc(fields, mesh, cfg)
  end subroutine apply_thermal_boundary_conditions

  ! Déclaration de variable locale / paramètre de calcul
  real(dp) function global_max(mesh, local_val)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in) :: local_val
    ! Affectation et calcul numérique
    global_max = global_max_val(local_val, mesh%comm)
  end function global_max

  ! Déclaration de variable locale / paramètre de calcul
  real(dp) function global_min(mesh, local_val)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in) :: local_val
    ! Affectation et calcul numérique
    global_min = global_min_val(local_val, mesh%comm)
  end function global_min

  ! Déclaration de variable locale / paramètre de calcul
  real(dp) function global_sum(mesh, local_val)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in) :: local_val
    ! Affectation et calcul numérique
    global_sum = global_sum_val(local_val, mesh%comm)
  end function global_sum

  !-----------------------------------------------------------------------------
  ! Réduction logique globale (ET sur tous les rangs MPI)
  !-----------------------------------------------------------------------------
  logical function global_all_logical(mesh, local_val)
    type(mesh_2d_t), intent(in) :: mesh
    logical,         intent(in) :: local_val
    real(dp) :: r_loc, r_glob
    integer  :: ierr
    if (mesh%size <= 1) then
      global_all_logical = local_val
      return
    end if
    r_loc = merge(1.0_dp, 0.0_dp, local_val)
    call MPI_Allreduce(r_loc, r_glob, 1, MPI_DOUBLE_PRECISION, MPI_MIN, mesh%comm, ierr)
    global_all_logical = (r_glob > 0.5_dp)
  end function global_all_logical

  ! Déclaration de variable locale / paramètre de calcul
  real(dp) function global_dot_product(mesh, x, y, n)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in) :: x(:), y(:)
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(in) :: n
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: local_dot
    ! Affectation et calcul numérique
    local_dot = dot_product(x(1:n), y(1:n))
    ! Affectation et calcul numérique
    global_dot_product = global_sum_val(local_dot, mesh%comm)
  end function global_dot_product

  ! Déclaration de variable locale / paramètre de calcul
  real(dp) function global_norm2(mesh, x, n)
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in) :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in) :: x(:)
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(in) :: n
  ! Évaluation de la norme du résidu ou de l'erreur numérique
    global_norm2 = sqrt(global_dot_product(mesh, x, x, n))
  end function global_norm2

  !=============================================================================
  ! Routine : accumulate_cell_halo
  ! Rôle    : Réduction additive halo -> intérieur (2 passes Y puis X) pour les
  !           dépôts particule-vers-grille P2G sur la couche fantôme de largeur 1.
  !=============================================================================
  subroutine accumulate_cell_halo(mesh, field)
    type(mesh_2d_t), intent(in)    :: mesh
    real(dp),        intent(inout) :: field(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer :: nx, ny, ierr, status(MPI_STATUS_SIZE)
    real(dp), allocatable :: send_b(:), send_t(:), recv_b(:), recv_t(:)
    real(dp), allocatable :: send_w(:), send_e(:), recv_w(:), recv_e(:)

    nx = mesh%nx_local
    ny = mesh%ny_local

    if (mesh%size <= 1) then
       if (.not. mesh%is_boundary_bottom) then
          field(0:nx+1, ny) = field(0:nx+1, ny) + field(0:nx+1, 0)
          field(0:nx+1, 1)  = field(0:nx+1, 1)  + field(0:nx+1, ny+1)
       end if
       if (.not. mesh%is_boundary_left) then
          field(nx, 1:ny) = field(nx, 1:ny) + field(0, 1:ny)
          field(1,  1:ny) = field(1,  1:ny) + field(nx+1, 1:ny)
       end if
       field(0, :)    = 0.0_dp
       field(nx+1, :) = 0.0_dp
       field(:, 0)    = 0.0_dp
       field(:, ny+1) = 0.0_dp
       return
    end if

    ! Passe 1 : réduction selon Y (incluant i=0 et nx+1 pour les coins diagonaux)
    allocate(send_b(0:nx+1), send_t(0:nx+1), recv_b(0:nx+1), recv_t(0:nx+1))
    send_b(0:nx+1) = field(0:nx+1, 0)
    send_t(0:nx+1) = field(0:nx+1, ny+1)
    recv_b = 0.0_dp
    recv_t = 0.0_dp

    if (mesh%neighbor_south /= MPI_PROC_NULL .or. mesh%neighbor_north /= MPI_PROC_NULL) then
       call MPI_Sendrecv(send_b, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 501, &
                         recv_t, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 501, &
                         mesh%comm, status, ierr)
       call MPI_Sendrecv(send_t, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 502, &
                         recv_b, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 502, &
                         mesh%comm, status, ierr)
    end if
    if (mesh%neighbor_north /= MPI_PROC_NULL) field(0:nx+1, ny) = field(0:nx+1, ny) + recv_t(0:nx+1)
    if (mesh%neighbor_south /= MPI_PROC_NULL) field(0:nx+1, 1)  = field(0:nx+1, 1)  + recv_b(0:nx+1)
    deallocate(send_b, send_t, recv_b, recv_t)

    ! Passe 2 : réduction selon X (cellules intérieures 1..ny)
    allocate(send_w(ny), send_e(ny), recv_w(ny), recv_e(ny))
    send_w(1:ny) = field(0, 1:ny)
    send_e(1:ny) = field(nx+1, 1:ny)
    recv_w = 0.0_dp
    recv_e = 0.0_dp

    if (mesh%neighbor_west /= MPI_PROC_NULL .or. mesh%neighbor_east /= MPI_PROC_NULL) then
       call MPI_Sendrecv(send_w, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 503, &
                         recv_e, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 503, &
                         mesh%comm, status, ierr)
       call MPI_Sendrecv(send_e, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 504, &
                         recv_w, ny, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 504, &
                         mesh%comm, status, ierr)
    end if
    if (mesh%neighbor_east /= MPI_PROC_NULL) field(nx, 1:ny) = field(nx, 1:ny) + recv_e(1:ny)
    if (mesh%neighbor_west /= MPI_PROC_NULL) field(1,  1:ny) = field(1,  1:ny) + recv_w(1:ny)
    deallocate(send_w, send_e, recv_w, recv_e)

    ! Nettoyage de la couronne fantôme
    field(0, :)    = 0.0_dp
    field(nx+1, :) = 0.0_dp
    field(:, 0)    = 0.0_dp
    field(:, ny+1) = 0.0_dp
  end subroutine accumulate_cell_halo

end module module_mpi_comm
