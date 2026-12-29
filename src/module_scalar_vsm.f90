!===============================================================================
! Module        : module_scalar_vsm
! Description   : Solveur hybride lagrangien-eulérien VSM-CVI (Volume-Source
!                 Markers + Conservative Velocity Interpolation H(div)-conforme)
!                 pour le transport de scalaires passifs à grand nombre de
!                 Péclet sur grille décalée MAC 2D, avec :
!                 - Advection particulaire RK2-Heun (CVI_RK2 ou BILINEAR_RK2)
!                 - Migration parallèle MPI en 2 passes (X puis Y)
!                 - Projection particule-vers-grille P2G avec accumulation halo
!                 - Diffusion implicite Crank-Nicolson / Euler via BiCGSTAB Jacobi
!                 - Mise à jour FLIP (delta_phi = phi^{n+1} - phi*)
!                 - Ré-ensemencement/élagage conservatif SUBQUADRANT_2X2 & CELL_R1_R2
!                 - Solveurs eulériens de comparaison (EULERIAN_UPWIND, EULERIAN_TVD)
! Auteur        : Elhadji Ibrahima Thiam
! Standard      : Fortran 2018 / MPI-3
!===============================================================================
module module_scalar_vsm
  use module_precision, only: dp
  use module_constants
  use module_mesh,      only: mesh_2d_t, x_face, y_face, x_center, y_center, nikuradse_log_coeff
  use module_config,    only: config_t, vsm_config_t, bc_t, scalar_transport_config_t, &
                              sediment_config_t, turbulence_config_t, &
                              biofilm_config_t, biofilm_diffusivity_factor, monod_consumption_coeff
  use module_fields,    only: flow_fields_t
  use module_mpi_comm,  only: exchange_halos_scalar, accumulate_cell_halo, &
                              global_max, global_sum, global_dot_product, global_norm2
  use module_markers,   only: interpolate_velocity_cvi
  implicit none
  private
  include 'mpif.h'

  public :: vsm_particle_t, scalar_vsm_solver_t, vsm_init_fn_iface, combined_p2g_diag_t
  public :: scalar_cell_bilinear
  public :: vsm_apply_scalar_bc
  public :: vsm_init_particles, vsm_init_particles_from_field, vsm_free
  public :: vsm_advect_rk2, vsm_migrate_mpi, vsm_project_to_grid
  public :: vsm_solve_diffusion, vsm_solve_eulerian_ade
  public :: vsm_update_particles_flip, vsm_prune_and_reseed
  public :: vsm_step, vsm_write_vtk
  public :: vsm_eval_boundary_scalar, vsm_eval_volumetric_sources
  public :: vsm_apply_scalar_bc_cfg, vsm_compute_active_mask
  public :: vsm_solve_diffusion_coupled, vsm_solve_eulerian_ade_coupled
  public :: vsm_init_particles_coupled
  public :: vsm_step_coupled
  public :: vsm_compute_settling_velocity, vsm_make_sediment_config_pair
  public :: vsm_init_particles_sediment, vsm_solve_vertical_settling_and_bed, vsm_step_sediment
  public :: vsm_apply_eulerian_delta_to_particles

  !-----------------------------------------------------------------------------
  ! Interface abstraite pour condition initiale analytique phi_0(x, y)
  !-----------------------------------------------------------------------------
  abstract interface
     pure function vsm_init_fn_iface(x, y) result(val)
       import :: dp
       real(dp), intent(in) :: x, y
       real(dp) :: val
     end function vsm_init_fn_iface
  end interface

  !-----------------------------------------------------------------------------
  ! Particule scalaire volumique VSM
  !-----------------------------------------------------------------------------
  type :: vsm_particle_t
     real(dp) :: x = 0.0_dp
     real(dp) :: y = 0.0_dp
     real(dp) :: phi = 0.0_dp
     real(dp) :: wx = 0.0_dp
     real(dp) :: wy = 0.0_dp
     integer  :: i_cell = 1
     integer  :: j_cell = 1
     logical  :: active = .true.
  end type vsm_particle_t

  type :: combined_p2g_diag_t
     real(dp), allocatable :: adv_out_bottom(:)
     real(dp), allocatable :: num_acc(:, :)
     real(dp), allocatable :: den_acc(:, :)
  end type combined_p2g_diag_t

  !-----------------------------------------------------------------------------
  ! Solveur hybride VSM-CVI pour un champ scalaire
  !-----------------------------------------------------------------------------
  type :: scalar_vsm_solver_t
     type(vsm_particle_t), allocatable :: particles(:)
     integer :: count = 0
     integer :: capacity = 0
     integer(8) :: last_reseeding_ops = 0
     real(dp), allocatable :: last_num_acc(:, :)
     real(dp), allocatable :: last_den_acc(:, :)
     real(dp), allocatable :: last_vol_p2g(:, :)
     integer,  allocatable :: last_active_mask(:, :)
  end type scalar_vsm_solver_t

contains

  !=============================================================================
  ! Gestion mémoire interne du nuage de particules VSM
  !=============================================================================
  subroutine ensure_vsm_capacity(solver, min_cap)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    integer,                   intent(in)    :: min_cap
    type(vsm_particle_t), allocatable :: tmp(:)
    integer :: new_cap

    if (.not. allocated(solver%particles)) then
       new_cap = max(min_cap, 1024)
       allocate(solver%particles(new_cap))
       solver%capacity = new_cap
       solver%count = 0
    else if (solver%capacity < min_cap) then
       new_cap = max(min_cap, 2 * solver%capacity)
       allocate(tmp(new_cap))
       if (solver%count > 0) then
          tmp(1:solver%count) = solver%particles(1:solver%count)
       end if
       call move_alloc(tmp, solver%particles)
       solver%capacity = new_cap
    end if
  end subroutine ensure_vsm_capacity

  subroutine vsm_free(solver)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    if (allocated(solver%particles)) deallocate(solver%particles)
    solver%count = 0
    solver%capacity = 0
    solver%last_reseeding_ops = 0
  end subroutine vsm_free

  subroutine compact_active_particles(solver)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    integer :: p, n_act

    n_act = 0
    do p = 1, solver%count
       if (solver%particles(p)%active) then
          n_act = n_act + 1
          if (n_act /= p) solver%particles(n_act) = solver%particles(p)
       end if
    end do
    solver%count = n_act
  end subroutine compact_active_particles

  pure logical function is_cell_p2g_active(mesh, active_mask, ci, cj, allow_bot_ghost)
    type(mesh_2d_t), intent(in) :: mesh
    integer,         intent(in) :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    integer,         intent(in) :: ci, cj
    logical,         intent(in) :: allow_bot_ghost
    integer :: nx, ny
    nx = mesh%nx_local
    ny = mesh%ny_local
    is_cell_p2g_active = .false.
    if (ci < 0 .or. ci > nx + 1 .or. cj < 0 .or. cj > ny + 1) return
    if (ci == 0 .and. mesh%is_boundary_left) return
    if (ci == nx + 1 .and. mesh%is_boundary_right) return
    if (cj == 0 .and. mesh%is_boundary_bottom .and. .not. allow_bot_ghost) return
    if (cj == ny + 1 .and. mesh%is_boundary_top) return
    if (active_mask(ci, cj) == 0) return
    is_cell_p2g_active = .true.
  end function is_cell_p2g_active

  subroutine accumulate_p2g_overlaps(mesh, solver, active_mask, allow_bot_ghost, renorm_to_wp, num_acc, den_acc)
    type(mesh_2d_t),           intent(in)    :: mesh
    type(scalar_vsm_solver_t), intent(in)    :: solver
    integer,                   intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    logical,                   intent(in)    :: allow_bot_ghost, renorm_to_wp
    real(dp),                  intent(inout) :: num_acc(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(inout) :: den_acc(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, p, di, dj, ci, cj, cnt, k
    integer  :: oi_arr(9), oj_arr(9)
    real(dp) :: ov_arr(9), wp, xmin_p, xmax_p, ymin_p, ymax_p, ox, oy, w, ov_sum, scale_ov

    nx = mesh%nx_local
    ny = mesh%ny_local
    num_acc = 0.0_dp
    den_acc = 0.0_dp

    do p = 1, solver%count
       if (.not. solver%particles(p)%active) cycle
       wp = solver%particles(p)%wx * solver%particles(p)%wy
       if (wp <= 1.0e-30_dp) cycle
       xmin_p = solver%particles(p)%x - 0.5_dp * solver%particles(p)%wx
       xmax_p = solver%particles(p)%x + 0.5_dp * solver%particles(p)%wx
       ymin_p = solver%particles(p)%y - 0.5_dp * solver%particles(p)%wy
       ymax_p = solver%particles(p)%y + 0.5_dp * solver%particles(p)%wy
       cnt = 0
       ov_sum = 0.0_dp
       do dj = -1, 1
          cj = solver%particles(p)%j_cell + dj
          if (cj < 0 .or. cj > ny + 1) cycle
          oy = max(0.0_dp, min(ymax_p, y_face(mesh, cj + 1)) - max(ymin_p, y_face(mesh, cj)))
          if (oy <= 0.0_dp) cycle
          do di = -1, 1
             ci = solver%particles(p)%i_cell + di
             if (ci < 0 .or. ci > nx + 1) cycle
             if (.not. is_cell_p2g_active(mesh, active_mask, ci, cj, allow_bot_ghost)) cycle
             ox = max(0.0_dp, min(xmax_p, x_face(mesh, ci + 1)) - max(xmin_p, x_face(mesh, ci)))
             if (ox <= 0.0_dp) cycle
             w = ox * oy
             cnt = cnt + 1
             oi_arr(cnt) = ci
             oj_arr(cnt) = cj
             ov_arr(cnt) = w
             ov_sum = ov_sum + w
          end do
       end do
       if (cnt > 0 .and. ov_sum > 1.0e-30_dp) then
          scale_ov = merge(wp / ov_sum, 1.0_dp, renorm_to_wp)
          do k = 1, cnt
             w = ov_arr(k) * scale_ov
             ci = oi_arr(k)
             cj = oj_arr(k)
             num_acc(ci, cj) = num_acc(ci, cj) + solver%particles(p)%phi * w
             den_acc(ci, cj) = den_acc(ci, cj) + w
          end do
       end if
    end do

    call accumulate_cell_halo(mesh, num_acc)
    call accumulate_cell_halo(mesh, den_acc)
  end subroutine accumulate_p2g_overlaps

  subroutine finalize_conservative_p2g(mesh, num_acc, den_acc, phi_fallback, active_mask, &
                                       cons_mask, vol_p2g, allow_compression, max_clip, phi_star)
    type(mesh_2d_t), intent(in)    :: mesh
    real(dp),        intent(in)    :: num_acc(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),        intent(in)    :: den_acc(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),        intent(in)    :: phi_fallback(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    integer,         intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    integer,         intent(in)    :: cons_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),        intent(in)    :: vol_p2g(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    logical,         intent(in)    :: allow_compression
    real(dp),        intent(in)    :: max_clip
    real(dp),        intent(out)   :: phi_star(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, i, j, di, dj, ni, nj, pass, max_passes, ncnt, k
    integer  :: nbi(8), nbj(8)
    real(dp) :: caps(8), v_eff, v_c, loc_min_t, glob_min_t, lo, hi, val, amt, cap_sum
    real(dp) :: cap, give_m, move_m, loc_moved, loc_rem, glob_rem, loc_cap, glob_cap, ratio
    logical  :: non_neg, over, pos
    real(dp), allocatable :: phi_tilde(:, :), lo_c(:, :), hi_c(:, :), delta_recv(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    phi_star = 0.0_dp
    allocate(phi_tilde(0:nx+1, 0:ny+1), lo_c(0:nx+1, 0:ny+1), hi_c(0:nx+1, 0:ny+1))
    allocate(delta_recv(0:nx+1, 0:ny+1))
    phi_tilde = 0.0_dp
    lo_c = 0.0_dp
    hi_c = 0.0_dp
    loc_min_t = huge(1.0_dp)

    do j = 1, ny
       do i = 1, nx
          if (active_mask(i, j) == 0) then
             phi_tilde(i, j) = 0.0_dp
             phi_star(i, j) = 0.0_dp
             cycle
          end if
          v_eff = max(1.0e-30_dp, vol_p2g(i, j))
          if (cons_mask(i, j) /= 0) then
             if (den_acc(i, j) > 1.0e-30_dp) then
                phi_tilde(i, j) = num_acc(i, j) / den_acc(i, j)
             else
                phi_tilde(i, j) = phi_fallback(i, j)
             end if
             phi_star(i, j) = num_acc(i, j) / v_eff
             loc_min_t = min(loc_min_t, phi_tilde(i, j))
          else
             if (den_acc(i, j) > 1.0e-30_dp) then
                phi_star(i, j) = num_acc(i, j) / max(v_eff, den_acc(i, j))
             else
                phi_star(i, j) = 0.0_dp
             end if
             phi_tilde(i, j) = phi_star(i, j)
          end if
       end do
    end do

    if (allow_compression) then
       if (max_clip > 0.0_dp) then
          max_passes = max(1, max(nx, ny))
          do pass = 1, max_passes
             call exchange_halos_scalar(phi_star, mesh)
             delta_recv = 0.0_dp
             loc_moved = 0.0_dp
             do j = 1, ny
                do i = 1, nx
                   if (cons_mask(i, j) == 0 .or. phi_star(i, j) <= max_clip) cycle
                   v_c = max(1.0e-30_dp, vol_p2g(i, j))
                   amt = (phi_star(i, j) - max_clip) * v_c
                   cap_sum = 0.0_dp
                   ncnt = 0
                   do dj = -1, 1
                      do di = -1, 1
                         if (di == 0 .and. dj == 0) cycle
                         ni = i + di; nj = j + dj
                         if ((ni == 0 .and. mesh%is_boundary_left) .or. &
                             (ni == nx + 1 .and. mesh%is_boundary_right) .or. &
                             (nj == 0 .and. mesh%is_boundary_bottom) .or. &
                             (nj == ny + 1 .and. mesh%is_boundary_top)) cycle
                         if (active_mask(ni, nj) == 0) cycle
                         cap = max(0.0_dp, (max_clip - phi_star(ni, nj)) * mesh%dx * mesh%dy)
                         if (cap > 0.0_dp) then
                            ncnt = ncnt + 1
                            nbi(ncnt) = ni; nbj(ncnt) = nj; caps(ncnt) = cap
                            cap_sum = cap_sum + cap
                         end if
                      end do
                   end do
                   if (cap_sum > 1.0e-30_dp) then
                      give_m = min(amt, 0.125_dp * cap_sum)
                      phi_star(i, j) = phi_star(i, j) - give_m / v_c
                      loc_moved = loc_moved + give_m
                      do k = 1, ncnt
                         delta_recv(nbi(k), nbj(k)) = delta_recv(nbi(k), nbj(k)) + (give_m / cap_sum) * caps(k)
                      end do
                   end if
                end do
             end do
             call accumulate_cell_halo(mesh, delta_recv)
             do j = 1, ny
                do i = 1, nx
                   if (cons_mask(i, j) /= 0) then
                      phi_star(i, j) = phi_star(i, j) + delta_recv(i, j) / max(1.0e-30_dp, vol_p2g(i, j))
                   end if
                end do
             end do
             if (global_max(mesh, loc_moved) <= 1.0e-30_dp) exit
          end do
       end if
       deallocate(phi_tilde, lo_c, hi_c, delta_recv)
       return
    end if

    if (loc_min_t > 1.0e200_dp) loc_min_t = 0.0_dp
    glob_min_t = -global_max(mesh, -loc_min_t)
    non_neg = (glob_min_t >= -1.0e-14_dp)
    call exchange_halos_scalar(phi_tilde, mesh)

    do j = 1, ny
       do i = 1, nx
          if (cons_mask(i, j) == 0) cycle
          lo = phi_tilde(i, j)
          hi = phi_tilde(i, j)
          do dj = -1, 1
             do di = -1, 1
                ni = i + di; nj = j + dj
                if ((ni == 0 .and. mesh%is_boundary_left) .or. &
                    (ni == nx + 1 .and. mesh%is_boundary_right) .or. &
                    (nj == 0 .and. mesh%is_boundary_bottom) .or. &
                    (nj == ny + 1 .and. mesh%is_boundary_top)) cycle
                if (active_mask(ni, nj) == 0) cycle
                lo = min(lo, phi_tilde(ni, nj))
                hi = max(hi, phi_tilde(ni, nj))
             end do
          end do
          lo_c(i, j) = merge(max(0.0_dp, lo), lo, non_neg)
          hi_c(i, j) = merge(max(0.0_dp, hi), hi, non_neg)
       end do
    end do
    call exchange_halos_scalar(lo_c, mesh)
    call exchange_halos_scalar(hi_c, mesh)

    max_passes = max(1, max(nx, ny))
    do pass = 1, max_passes
       call exchange_halos_scalar(phi_star, mesh)
       delta_recv = 0.0_dp
       loc_moved = 0.0_dp
       do j = 1, ny
          do i = 1, nx
             if (cons_mask(i, j) == 0) cycle
             v_c = max(1.0e-30_dp, vol_p2g(i, j))
             val = phi_star(i, j)
             if (val <= hi_c(i, j) .and. val >= lo_c(i, j)) cycle
             over = (val > hi_c(i, j))
             amt = merge((val - hi_c(i, j)) * v_c, (lo_c(i, j) - val) * v_c, over)
             ncnt = 0
             cap_sum = 0.0_dp
             do dj = -1, 1
                do di = -1, 1
                   if (di == 0 .and. dj == 0) cycle
                   ni = i + di; nj = j + dj
                   if ((ni == 0 .and. mesh%is_boundary_left) .or. &
                       (ni == nx + 1 .and. mesh%is_boundary_right) .or. &
                       (nj == 0 .and. mesh%is_boundary_bottom) .or. &
                       (nj == ny + 1 .and. mesh%is_boundary_top)) cycle
                   if (active_mask(ni, nj) == 0) cycle
                   if (over) then
                      cap = max(0.0_dp, (hi_c(ni, nj) - phi_star(ni, nj)) * mesh%dx * mesh%dy)
                   else
                      cap = max(0.0_dp, (phi_star(ni, nj) - lo_c(ni, nj)) * mesh%dx * mesh%dy)
                   end if
                   if (cap > 0.0_dp) then
                      ncnt = ncnt + 1
                      nbi(ncnt) = ni; nbj(ncnt) = nj; caps(ncnt) = cap
                      cap_sum = cap_sum + cap
                   end if
                end do
             end do
             if (cap_sum > 1.0e-30_dp) then
                move_m = min(amt, 0.125_dp * cap_sum)
                phi_star(i, j) = phi_star(i, j) + merge(-move_m, move_m, over) / v_c
                loc_moved = loc_moved + move_m
                do k = 1, ncnt
                   delta_recv(nbi(k), nbj(k)) = delta_recv(nbi(k), nbj(k)) + &
                        merge(1.0_dp, -1.0_dp, over) * (move_m / cap_sum) * caps(k)
                end do
             end if
          end do
       end do
       call accumulate_cell_halo(mesh, delta_recv)
       do j = 1, ny
          do i = 1, nx
             if (cons_mask(i, j) /= 0) then
                phi_star(i, j) = phi_star(i, j) + delta_recv(i, j) / max(1.0e-30_dp, vol_p2g(i, j))
             end if
          end do
       end do
       if (global_max(mesh, loc_moved) <= 1.0e-30_dp) exit
    end do
    deallocate(phi_tilde, lo_c, hi_c, delta_recv)
  end subroutine finalize_conservative_p2g

  subroutine apply_conservative_overlap_flip(mesh, solver, active_mask, allow_bot_ghost, renorm_to_wp, &
                                             non_neg, num_acc, den_acc, vol_p2g, phi_star, phi_np1)
    type(mesh_2d_t),           intent(in)    :: mesh
    type(scalar_vsm_solver_t), intent(inout) :: solver
    integer,                   intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    logical,                   intent(in)    :: allow_bot_ghost, renorm_to_wp, non_neg
    real(dp),                  intent(in)    :: num_acc(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: den_acc(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: vol_p2g(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: phi_star(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: phi_np1(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, i, j, p, di, dj, ci, cj, cnt, k
    integer  :: oi_arr(9), oj_arr(9)
    real(dp) :: ov_arr(9), v_c, dm, mt, loc_def, loc_avail, g_def, g_avail, f
    real(dp) :: wp, xmin_p, xmax_p, ymin_p, ymax_p, ox, oy, w, ov_sum, denom, acc_phi, w_frac
    real(dp), allocatable :: m_target(:, :), scale_cell(:, :), add_cell(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    allocate(m_target(0:nx+1, 0:ny+1), scale_cell(0:nx+1, 0:ny+1), add_cell(0:nx+1, 0:ny+1))
    m_target = 0.0_dp
    scale_cell = 1.0_dp
    add_cell = 0.0_dp

    loc_def = 0.0_dp
    loc_avail = 0.0_dp
    do j = 1, ny
       do i = 1, nx
          if (active_mask(i, j) == 0) cycle
          v_c = max(1.0e-30_dp, vol_p2g(i, j))
          dm = (phi_np1(i, j) - phi_star(i, j)) * v_c
          mt = num_acc(i, j) + dm
          if (non_neg .and. mt < 0.0_dp) then
             loc_def = loc_def + (-mt)
             mt = 0.0_dp
          end if
          m_target(i, j) = mt
          if (non_neg .and. mt > 0.0_dp) loc_avail = loc_avail + mt
       end do
    end do
    if (non_neg) then
       g_def = global_sum(mesh, loc_def)
       g_avail = global_sum(mesh, loc_avail)
       if (g_def > 1.0e-30_dp .and. g_avail > g_def) then
          f = 1.0_dp - g_def / g_avail
          do j = 1, ny
             do i = 1, nx
                if (m_target(i, j) > 0.0_dp) m_target(i, j) = m_target(i, j) * f
             end do
          end do
       end if
    end if

    do j = 1, ny
       do i = 1, nx
          if (active_mask(i, j) == 0) then
             scale_cell(i, j) = 1.0_dp
             add_cell(i, j) = 0.0_dp
             cycle
          end if
          if (den_acc(i, j) <= 1.0e-30_dp) then
             scale_cell(i, j) = 0.0_dp
             add_cell(i, j) = phi_np1(i, j)
          else if (m_target(i, j) >= num_acc(i, j) .or. .not. non_neg) then
             scale_cell(i, j) = 1.0_dp
             add_cell(i, j) = (m_target(i, j) - num_acc(i, j)) / den_acc(i, j)
          else if (num_acc(i, j) > 1.0e-30_dp) then
             scale_cell(i, j) = m_target(i, j) / num_acc(i, j)
             add_cell(i, j) = 0.0_dp
          else
             scale_cell(i, j) = 0.0_dp
             add_cell(i, j) = 0.0_dp
          end if
       end do
    end do

    call exchange_halos_scalar(scale_cell, mesh)
    call exchange_halos_scalar(add_cell, mesh)
    if (allow_bot_ghost .and. mesh%is_boundary_bottom) then
       scale_cell(:, 0) = 1.0_dp
       add_cell(:, 0) = 0.0_dp
    end if

    do p = 1, solver%count
       if (.not. solver%particles(p)%active) cycle
       wp = solver%particles(p)%wx * solver%particles(p)%wy
       if (wp <= 1.0e-30_dp) cycle
       xmin_p = solver%particles(p)%x - 0.5_dp * solver%particles(p)%wx
       xmax_p = solver%particles(p)%x + 0.5_dp * solver%particles(p)%wx
       ymin_p = solver%particles(p)%y - 0.5_dp * solver%particles(p)%wy
       ymax_p = solver%particles(p)%y + 0.5_dp * solver%particles(p)%wy
       cnt = 0
       ov_sum = 0.0_dp
       do dj = -1, 1
          cj = solver%particles(p)%j_cell + dj
          if (cj < 0 .or. cj > ny + 1) cycle
          oy = max(0.0_dp, min(ymax_p, y_face(mesh, cj + 1)) - max(ymin_p, y_face(mesh, cj)))
          if (oy <= 0.0_dp) cycle
          do di = -1, 1
             ci = solver%particles(p)%i_cell + di
             if (ci < 0 .or. ci > nx + 1) cycle
             if (.not. is_cell_p2g_active(mesh, active_mask, ci, cj, allow_bot_ghost)) cycle
             ox = max(0.0_dp, min(xmax_p, x_face(mesh, ci + 1)) - max(xmin_p, x_face(mesh, ci)))
             if (ox <= 0.0_dp) cycle
             w = ox * oy
             cnt = cnt + 1
             oi_arr(cnt) = ci; oj_arr(cnt) = cj; ov_arr(cnt) = w
             ov_sum = ov_sum + w
          end do
       end do
       if (cnt > 0 .and. ov_sum > 1.0e-30_dp) then
          denom = merge(ov_sum, wp, renorm_to_wp)
          if (renorm_to_wp) then
             acc_phi = 0.0_dp
          else
             acc_phi = (1.0_dp - min(1.0_dp, ov_sum / wp)) * solver%particles(p)%phi
          end if
          do k = 1, cnt
             w_frac = ov_arr(k) / denom
             ci = oi_arr(k); cj = oj_arr(k)
             acc_phi = acc_phi + w_frac * (scale_cell(ci, cj) * solver%particles(p)%phi + add_cell(ci, cj))
          end do
          solver%particles(p)%phi = merge(max(0.0_dp, acc_phi), acc_phi, non_neg)
       end if
    end do
    deallocate(m_target, scale_cell, add_cell)
  end subroutine apply_conservative_overlap_flip

  subroutine confine_air_particles_to_liquid(mesh, active_mask, fields_np1, enable_two_phase, &
                                             s_cfg, solver, moved_to_halo)
    type(mesh_2d_t),                 intent(in)    :: mesh
    integer,                         intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(flow_fields_t),             intent(in)    :: fields_np1
    logical,                         intent(in)    :: enable_two_phase
    type(scalar_transport_config_t), intent(in)    :: s_cfg
    type(scalar_vsm_solver_t),       intent(inout) :: solver
    logical,                         intent(out)   :: moved_to_halo

    integer  :: nx, ny, p, ci, cj, r, r_max_loc, i0, i1, j0, j1, ni, nj, bi, bj, di, dj
    real(dp) :: dx, dy, ddx, ddy, d2, best_d2, best_C, cv, mx, my, loc_f

    moved_to_halo = .false.
    if (.not. enable_two_phase .or. .not. s_cfg%phase_confined) return

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy

    do p = 1, solver%count
       if (.not. solver%particles(p)%active) cycle
       ci = solver%particles(p)%i_cell
       cj = solver%particles(p)%j_cell
       if (active_mask(ci, cj) /= 0) cycle
       if (s_cfg%mask_obstacles .and. allocated(fields_np1%solid_mask)) then
          if (fields_np1%solid_mask(ci, cj) /= 0) then
             solver%particles(p)%active = .false.
             cycle
          end if
       end if
       bi = -1; bj = -1
       best_d2 = huge(1.0_dp)
       best_C = -1.0_dp
       do dj = -1, 1
          do di = -1, 1
             ni = ci + di; nj = cj + dj
             if (.not. is_cell_p2g_active(mesh, active_mask, ni, nj, .false.)) cycle
             ddx = solver%particles(p)%x - x_center(mesh, ni)
             ddy = solver%particles(p)%y - y_center(mesh, nj)
             d2 = ddx * ddx + ddy * ddy
             cv = fields_np1%C(ni, nj)
             if (d2 < best_d2 - 1.0e-15_dp .or. (abs(d2 - best_d2) <= 1.0e-15_dp .and. cv > best_C)) then
                best_d2 = d2; best_C = cv; bi = ni; bj = nj
             end if
          end do
       end do
       r_max_loc = max(nx, ny)
       do r = 2, r_max_loc
          if (bi >= 0) exit
          i0 = max(1, ci - r); i1 = min(nx, ci + r)
          j0 = max(1, cj - r); j1 = min(ny, cj + r)
          do nj = j0, j1
             do ni = i0, i1
                if (active_mask(ni, nj) == 0) cycle
                ddx = solver%particles(p)%x - x_center(mesh, ni)
                ddy = solver%particles(p)%y - y_center(mesh, nj)
                d2 = ddx * ddx + ddy * ddy
                cv = fields_np1%C(ni, nj)
                if (d2 < best_d2 - 1.0e-15_dp .or. (abs(d2 - best_d2) <= 1.0e-15_dp .and. cv > best_C)) then
                   best_d2 = d2; best_C = cv; bi = ni; bj = nj
                end if
             end do
          end do
       end do
       if (bi >= 1 .and. bi <= nx .and. bj >= 1 .and. bj <= ny) then
          mx = min(0.25_dp * dx, 0.25_dp * solver%particles(p)%wx)
          my = min(0.25_dp * dy, 0.25_dp * solver%particles(p)%wy)
          solver%particles(p)%x = max(x_face(mesh, bi) + mx, min(x_face(mesh, bi+1) - mx, solver%particles(p)%x))
          solver%particles(p)%y = max(y_face(mesh, bj) + my, min(y_face(mesh, bj+1) - my, solver%particles(p)%y))
          solver%particles(p)%i_cell = bi
          solver%particles(p)%j_cell = bj
          cycle
       end if
       if (bi >= 0) then
          mx = min(0.25_dp * dx, 0.25_dp * solver%particles(p)%wx)
          my = min(0.25_dp * dy, 0.25_dp * solver%particles(p)%wy)
          solver%particles(p)%x = max(x_face(mesh, bi) + mx, min(x_face(mesh, bi+1) - mx, solver%particles(p)%x))
          solver%particles(p)%y = max(y_face(mesh, bj) + my, min(y_face(mesh, bj+1) - my, solver%particles(p)%y))
          moved_to_halo = .true.
       end if
    end do
    loc_f = merge(1.0_dp, 0.0_dp, moved_to_halo)
    moved_to_halo = (global_max(mesh, loc_f) > 0.5_dp)
  end subroutine confine_air_particles_to_liquid

  subroutine redistribute_drying_air_cells(mesh, active_mask, fields_np1, enable_two_phase, &
                                           phase_confined, mask_obstacles, S)
    type(mesh_2d_t),     intent(in)    :: mesh
    integer,             intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(flow_fields_t), intent(in)    :: fields_np1
    logical,             intent(in)    :: enable_two_phase, phase_confined, mask_obstacles
    real(dp),            intent(inout) :: S(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, i, j, di, dj, ni, nj, ncnt, k, r, r_max, best_i, best_j, best_d2, d2
    integer  :: nbi(8), nbj(8)
    real(dp) :: share, loc_orphan, g_orphan, loc_act_cnt, g_act_cnt, orphan_add
    logical  :: in_solid
    real(dp), allocatable :: dS_evac(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    if (enable_two_phase .and. phase_confined) then
       call exchange_halos_scalar(S, mesh)
       allocate(dS_evac(0:nx+1, 0:ny+1))
       dS_evac = 0.0_dp
       loc_orphan = 0.0_dp
       loc_act_cnt = 0.0_dp
       r_max = max(nx, ny)
       do j = 1, ny
          do i = 1, nx
             if (active_mask(i, j) /= 0) then
                loc_act_cnt = loc_act_cnt + 1.0_dp
                cycle
             end if
             in_solid = mask_obstacles .and. allocated(fields_np1%solid_mask)
             if (in_solid) in_solid = (fields_np1%solid_mask(i, j) /= 0)
             if (in_solid .or. S(i, j) <= 0.0_dp) cycle
             ncnt = 0
             do dj = -1, 1
                do di = -1, 1
                   if (di == 0 .and. dj == 0) cycle
                   ni = i + di; nj = j + dj
                   if ((ni == 0 .and. mesh%is_boundary_left) .or. &
                       (ni == nx + 1 .and. mesh%is_boundary_right) .or. &
                       (nj == 0 .and. mesh%is_boundary_bottom) .or. &
                       (nj == ny + 1 .and. mesh%is_boundary_top)) cycle
                   if (active_mask(ni, nj) /= 0) then
                      ncnt = ncnt + 1
                      nbi(ncnt) = ni; nbj(ncnt) = nj
                   end if
                end do
             end do
             if (ncnt > 0) then
                share = S(i, j) / real(ncnt, dp)
                do k = 1, ncnt
                   dS_evac(nbi(k), nbj(k)) = dS_evac(nbi(k), nbj(k)) + share
                end do
                S(i, j) = 0.0_dp
             else
                best_i = -1; best_j = -1; best_d2 = huge(1)
                do r = 2, r_max
                   if (best_i > 0) exit
                   do dj = -r, r
                      nj = j + dj
                      if (nj < 1 .or. nj > ny) cycle
                      do di = -r, r
                         ni = i + di
                         if (ni < 1 .or. ni > nx) cycle
                         if (active_mask(ni, nj) /= 0) then
                            d2 = di * di + dj * dj
                            if (d2 < best_d2) then
                               best_d2 = d2; best_i = ni; best_j = nj
                            end if
                         end if
                      end do
                   end do
                end do
                if (best_i > 0) then
                   dS_evac(best_i, best_j) = dS_evac(best_i, best_j) + S(i, j)
                else
                   loc_orphan = loc_orphan + S(i, j)
                end if
                S(i, j) = 0.0_dp
             end if
          end do
       end do
       call accumulate_cell_halo(mesh, dS_evac)
       g_orphan = global_sum(mesh, loc_orphan)
       g_act_cnt = global_sum(mesh, loc_act_cnt)
       orphan_add = merge(g_orphan / g_act_cnt, 0.0_dp, g_orphan > 0.0_dp .and. g_act_cnt > 0.5_dp)
       do j = 1, ny
          do i = 1, nx
             if (active_mask(i, j) /= 0) then
                S(i, j) = max(0.0_dp, S(i, j) + dS_evac(i, j) + orphan_add)
             else
                S(i, j) = 0.0_dp
             end if
          end do
       end do
       deallocate(dS_evac)
    else
       do j = 1, ny
          do i = 1, nx
             S(i, j) = merge(max(0.0_dp, S(i, j)), 0.0_dp, active_mask(i, j) /= 0)
          end do
       end do
    end if
  end subroutine redistribute_drying_air_cells

  !=============================================================================
  ! Interpolation bilinéaire scalaire aux centres de cellules (G2P)
  !=============================================================================
  pure function scalar_cell_bilinear(mesh, phi, xp, yp) result(val)
    type(mesh_2d_t), intent(in) :: mesh
    real(dp),        intent(in) :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),        intent(in) :: xp, yp
    real(dp) :: val

    integer  :: nx, ny, i0, j0
    real(dp) :: dx, dy, xi, eta, f_sw, f_se, f_nw, f_ne

    if (.not. (xp == xp .and. abs(xp) < 1.0e30_dp .and. yp == yp .and. abs(yp) < 1.0e30_dp)) then
       val = 0.0_dp
       return
    end if

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy

    i0 = floor((xp - x_center(mesh, 0)) / dx)
    j0 = floor((yp - y_center(mesh, 0)) / dy)
    i0 = max(0, min(nx, i0))
    j0 = max(0, min(ny, j0))

    xi  = max(0.0_dp, min(1.0_dp, (xp - x_center(mesh, i0)) / dx))
    eta = max(0.0_dp, min(1.0_dp, (yp - y_center(mesh, j0)) / dy))

    f_sw = phi(i0,   j0)
    f_se = phi(i0+1, j0)
    f_nw = phi(i0,   j0+1)
    f_ne = phi(i0+1, j0+1)

    val = (1.0_dp - eta) * ((1.0_dp - xi) * f_sw + xi * f_se) + &
          eta            * ((1.0_dp - xi) * f_nw + xi * f_ne)
  end function scalar_cell_bilinear

  !=============================================================================
  ! Limiteur Superbee et reconstruction TVD aux faces (identique C++)
  !=============================================================================
  pure function superbee_limiter(r) result(psi)
    real(dp), intent(in) :: r
    real(dp) :: psi
    if (.not. (r == r .and. abs(r) < 1.0e30_dp) .or. r <= 0.0_dp) then
       psi = 0.0_dp
    else
       psi = max(0.0_dp, min(2.0_dp * r, 1.0_dp), min(r, 2.0_dp))
    end if
  end function superbee_limiter

  pure function tvd_face_value(phi_uu, phi_u, phi_d, vel) result(phi_f)
    real(dp), intent(in) :: phi_uu, phi_u, phi_d, vel
    real(dp) :: phi_f, denom, r

    if (vel >= 0.0_dp) then
       denom = phi_d - phi_u
       if (abs(denom) < 1.0e-30_dp) then
          phi_f = phi_u
       else
          r = (phi_u - phi_uu) / denom
          phi_f = phi_u + 0.5_dp * superbee_limiter(r) * denom
       end if
    else
       denom = phi_u - phi_d
       if (abs(denom) < 1.0e-30_dp) then
          phi_f = phi_d
       else
          r = (phi_d - phi_uu) / denom
          phi_f = phi_d + 0.5_dp * superbee_limiter(r) * denom
       end if
    end if
  end function tvd_face_value

  subroutine exchange_tvd_mpi_face_values(mesh, state, u_fld, v_fld, &
                                          phi_L_pos, phi_L_neg, phi_R_pos, phi_R_neg, &
                                          phi_B_pos, phi_B_neg, phi_T_pos, phi_T_neg, active_mask)
    type(mesh_2d_t), intent(in)  :: mesh
    real(dp),        intent(in)  :: state(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),        intent(in)  :: u_fld(0:mesh%nx_local+2, 0:mesh%ny_local+1)
    real(dp),        intent(in)  :: v_fld(0:mesh%nx_local+1, 0:mesh%ny_local+2)
    real(dp),        intent(out) :: phi_L_pos(0:mesh%ny_local+1), phi_L_neg(0:mesh%ny_local+1)
    real(dp),        intent(out) :: phi_R_pos(0:mesh%ny_local+1), phi_R_neg(0:mesh%ny_local+1)
    real(dp),        intent(out) :: phi_B_pos(0:mesh%nx_local+1), phi_B_neg(0:mesh%nx_local+1)
    real(dp),        intent(out) :: phi_T_pos(0:mesh%nx_local+1), phi_T_neg(0:mesh%nx_local+1)
    integer, optional, intent(in) :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, i, j, i_uu, j_uu, ierr, status(MPI_STATUS_SIZE)
    real(dp) :: uf, vf
    logical  :: has_mask, act1, act2

    nx = mesh%nx_local
    ny = mesh%ny_local
    has_mask = present(active_mask)

    phi_L_pos = 0.0_dp; phi_L_neg = 0.0_dp
    phi_R_pos = 0.0_dp; phi_R_neg = 0.0_dp
    phi_B_pos = 0.0_dp; phi_B_neg = 0.0_dp
    phi_T_pos = 0.0_dp; phi_T_neg = 0.0_dp

    if (mesh%px > 1) then
       if (.not. mesh%is_boundary_right) then
          i_uu = max(0, nx - 1)
          do j = 1, ny
             act1 = (.not. has_mask) .or. (active_mask(nx, j) /= 0)
             act2 = (.not. has_mask) .or. (active_mask(nx + 1, j) /= 0)
             if (.not. (act1 .and. act2)) cycle
             uf = u_fld(nx + 1, j)
             if (uf >= 0.0_dp) phi_R_pos(j) = tvd_face_value(state(i_uu, j), state(nx, j), state(nx + 1, j), uf)
          end do
       end if
       if (.not. mesh%is_boundary_left) then
          i_uu = min(nx + 1, 2)
          do j = 1, ny
             act1 = (.not. has_mask) .or. (active_mask(0, j) /= 0)
             act2 = (.not. has_mask) .or. (active_mask(1, j) /= 0)
             if (.not. (act1 .and. act2)) cycle
             uf = u_fld(1, j)
             if (uf < 0.0_dp) phi_L_neg(j) = tvd_face_value(state(i_uu, j), state(0, j), state(1, j), uf)
          end do
       end if
       call MPI_Sendrecv(phi_R_pos, ny + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 751, &
                         phi_L_pos, ny + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 751, mesh%comm, status, ierr)
       call MPI_Sendrecv(phi_L_neg, ny + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 752, &
                         phi_R_neg, ny + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 752, mesh%comm, status, ierr)
    end if

    if (mesh%py > 1) then
       if (.not. mesh%is_boundary_top) then
          j_uu = max(0, ny - 1)
          do i = 1, nx
             act1 = (.not. has_mask) .or. (active_mask(i, ny) /= 0)
             act2 = (.not. has_mask) .or. (active_mask(i, ny + 1) /= 0)
             if (.not. (act1 .and. act2)) cycle
             vf = v_fld(i, ny + 1)
             if (vf >= 0.0_dp) phi_T_pos(i) = tvd_face_value(state(i, j_uu), state(i, ny), state(i, ny + 1), vf)
          end do
       end if
       if (.not. mesh%is_boundary_bottom) then
          j_uu = min(ny + 1, 2)
          do i = 1, nx
             act1 = (.not. has_mask) .or. (active_mask(i, 0) /= 0)
             act2 = (.not. has_mask) .or. (active_mask(i, 1) /= 0)
             if (.not. (act1 .and. act2)) cycle
             vf = v_fld(i, 1)
             if (vf < 0.0_dp) phi_B_neg(i) = tvd_face_value(state(i, j_uu), state(i, 0), state(i, 1), vf)
          end do
       end if
       call MPI_Sendrecv(phi_T_pos, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 753, &
                         phi_B_pos, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 753, mesh%comm, status, ierr)
       call MPI_Sendrecv(phi_B_neg, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 754, &
                         phi_T_neg, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 754, mesh%comm, status, ierr)
    end if
  end subroutine exchange_tvd_mpi_face_values

  !=============================================================================
  ! Conditions aux limites scalaires (Dirichlet / Neumann / Périodique + coins)
  !=============================================================================
  subroutine vsm_apply_scalar_bc(mesh, cfg, phi)
    type(mesh_2d_t), intent(in)    :: mesh
    type(config_t),  intent(in)    :: cfg
    real(dp),        intent(inout) :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer :: nx, ny, i, j

    nx = mesh%nx_local
    ny = mesh%ny_local

    if (cfg%bc_left%btype == BC_PERIODIC .and. mesh%px == 1) then
       do j = 1, ny
          phi(0, j)    = phi(nx, j)
          phi(nx+1, j) = phi(1, j)
       end do
    end if
    if (cfg%bc_bottom%btype == BC_PERIODIC .and. mesh%py == 1) then
       do i = 1, nx
          phi(i, 0)    = phi(i, ny)
          phi(i, ny+1) = phi(i, 1)
       end do
    end if

    if (mesh%is_boundary_left) then
       do j = 1, ny
          if (cfg%bc_left%thermal_type == THERMAL_DIRICHLET) then
             phi(0, j) = 2.0_dp * cfg%bc_left%T - phi(1, j)
          else
             phi(0, j) = phi(1, j)
          end if
       end do
    end if
    if (mesh%is_boundary_right) then
       do j = 1, ny
          if (cfg%bc_right%thermal_type == THERMAL_DIRICHLET) then
             phi(nx+1, j) = 2.0_dp * cfg%bc_right%T - phi(nx, j)
          else
             phi(nx+1, j) = phi(nx, j)
          end if
       end do
    end if
    if (mesh%is_boundary_bottom) then
       do i = 1, nx
          if (cfg%bc_bottom%thermal_type == THERMAL_DIRICHLET) then
             phi(i, 0) = 2.0_dp * cfg%bc_bottom%T - phi(i, 1)
          else
             phi(i, 0) = phi(i, 1)
          end if
       end do
    end if
    if (mesh%is_boundary_top) then
       do i = 1, nx
          if (cfg%bc_top%thermal_type == THERMAL_DIRICHLET) then
             phi(i, ny+1) = 2.0_dp * cfg%bc_top%T - phi(i, ny)
          else
             phi(i, ny+1) = phi(i, ny)
          end if
       end do
    end if

    if (mesh%is_boundary_left .and. mesh%is_boundary_bottom) then
       phi(0, 0) = 0.5_dp * (phi(1, 0) + phi(0, 1))
    end if
    if (mesh%is_boundary_right .and. mesh%is_boundary_bottom) then
       phi(nx+1, 0) = 0.5_dp * (phi(nx, 0) + phi(nx+1, 1))
    end if
    if (mesh%is_boundary_left .and. mesh%is_boundary_top) then
       phi(0, ny+1) = 0.5_dp * (phi(1, ny+1) + phi(0, ny))
    end if
    if (mesh%is_boundary_right .and. mesh%is_boundary_top) then
       phi(nx+1, ny+1) = 0.5_dp * (phi(nx, ny+1) + phi(nx+1, ny))
    end if
  end subroutine vsm_apply_scalar_bc

  !=============================================================================
  ! Initialisation structurée P x P particules par cellule
  !=============================================================================
  subroutine vsm_init_particles(solver, mesh, vsm_cfg, init_fn)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    type(vsm_config_t),        intent(in)    :: vsm_cfg
    procedure(vsm_init_fn_iface)             :: init_fn

    integer  :: nx, ny, P, i, j, px, py, idx
    real(dp) :: wx, wy, xmin, ymin, xp, yp

    nx = mesh%nx_local
    ny = mesh%ny_local
    P = max(1, vsm_cfg%ppdpc)
    wx = mesh%dx / real(P, dp)
    wy = mesh%dy / real(P, dp)

    call ensure_vsm_capacity(solver, nx * ny * P * P)
    solver%count = nx * ny * P * P
    solver%last_reseeding_ops = 0

    idx = 0
    do j = 1, ny
       ymin = y_face(mesh, j)
       do i = 1, nx
          xmin = x_face(mesh, i)
          do py = 0, P - 1
             yp = ymin + (real(py, dp) + 0.5_dp) * wy
             do px = 0, P - 1
                xp = xmin + (real(px, dp) + 0.5_dp) * wx
                idx = idx + 1
                solver%particles(idx)%x      = xp
                solver%particles(idx)%y      = yp
                solver%particles(idx)%phi    = init_fn(xp, yp)
                solver%particles(idx)%wx     = wx
                solver%particles(idx)%wy     = wy
                solver%particles(idx)%i_cell = i
                solver%particles(idx)%j_cell = j
                solver%particles(idx)%active = .true.
             end do
          end do
       end do
    end do
  end subroutine vsm_init_particles

  subroutine vsm_init_particles_from_field(solver, mesh, vsm_cfg, phi)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    type(vsm_config_t),        intent(in)    :: vsm_cfg
    real(dp),                  intent(in)    :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, P, i, j, px, py, idx
    real(dp) :: wx, wy, xmin, ymin, xp, yp

    nx = mesh%nx_local
    ny = mesh%ny_local
    P = max(1, vsm_cfg%ppdpc)
    wx = mesh%dx / real(P, dp)
    wy = mesh%dy / real(P, dp)

    call ensure_vsm_capacity(solver, nx * ny * P * P)
    solver%count = nx * ny * P * P
    solver%last_reseeding_ops = 0

    idx = 0
    do j = 1, ny
       ymin = y_face(mesh, j)
       do i = 1, nx
          xmin = x_face(mesh, i)
          do py = 0, P - 1
             yp = ymin + (real(py, dp) + 0.5_dp) * wy
             do px = 0, P - 1
                xp = xmin + (real(px, dp) + 0.5_dp) * wx
                idx = idx + 1
                solver%particles(idx)%x      = xp
                solver%particles(idx)%y      = yp
                solver%particles(idx)%phi    = scalar_cell_bilinear(mesh, phi, xp, yp)
                solver%particles(idx)%wx     = wx
                solver%particles(idx)%wy     = wy
                solver%particles(idx)%i_cell = i
                solver%particles(idx)%j_cell = j
                solver%particles(idx)%active = .true.
             end do
          end do
       end do
    end do
  end subroutine vsm_init_particles_from_field

  !=============================================================================
  ! Advection particulaire RK2 (Heun) par CVI H(div)-conforme ou Bilinéaire
  ! avec requêtes MPI distantes en 2 passes (X puis Y) pour le prédicteur x*
  !=============================================================================
  subroutine vsm_advect_rk2(solver, mesh, vsm_cfg, cfg, u1_f, v1_f, u2_f, v2_f, dt, keep_bottom_overlapping)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    type(vsm_config_t),        intent(in)    :: vsm_cfg
    type(config_t),            intent(in)    :: cfg
    real(dp),                  intent(in)    :: u1_f(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: v1_f(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: u2_f(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: v2_f(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: dt
    logical, optional,         intent(in)    :: keep_bottom_overlapping

    integer  :: p, k, nx, ny, ierr, status(MPI_STATUS_SIZE)
    real(dp) :: x_min_loc, x_max_loc, y_min_loc, y_max_loc
    real(dp) :: x0, y0, u1, v1, u2, v2, x_star, y_star, xs, ys
    real(dp), parameter :: eps_b = 1.0e-12_dp
    logical  :: per_x, per_y, out_x, out_y, keep_bot
    character(len=32) :: adv_sch

    integer,  allocatable :: rq_idx(:)
    real(dp), allocatable :: rq_x0(:), rq_y0(:), rq_u1(:), rq_v1(:)
    integer  :: n_rem

    integer,  allocatable :: mid_qid(:), mid_dx(:)
    real(dp), allocatable :: mid_x(:), mid_y(:)
    integer  :: n_mid

    integer,  allocatable :: eval_qid(:), eval_dx(:), eval_dy(:)
    real(dp), allocatable :: eval_x(:), eval_y(:), eval_u2(:), eval_v2(:)
    integer  :: n_eval

    integer,  allocatable :: rep_qid(:), rep_dx(:)
    real(dp), allocatable :: rep_u2(:), rep_v2(:)
    integer  :: n_rep

    integer,  allocatable :: fin_qid(:)
    real(dp), allocatable :: fin_u2(:), fin_v2(:)
    integer  :: n_fin

    real(dp), allocatable :: send_w(:), send_e(:), recv_w(:), recv_e(:)
    real(dp), allocatable :: send_s(:), send_n(:), recv_s(:), recv_n(:)
    real(dp) :: cnt_s(1), cnt_r(1)
    integer  :: n_sL, n_sR, n_rL, n_rR, n_sB, n_sT, n_rB, n_rT, est_cap

    if (solver%count <= 0) return

    adv_sch = vsm_cfg%advection_scheme
    nx = mesh%nx_local
    ny = mesh%ny_local
    x_min_loc = x_face(mesh, 1)
    x_max_loc = x_face(mesh, nx + 1)
    y_min_loc = y_face(mesh, 1)
    y_max_loc = y_face(mesh, ny + 1)

    per_x = (cfg%bc_left%btype == BC_PERIODIC .or. cfg%bc_right%btype == BC_PERIODIC)
    per_y = (cfg%bc_bottom%btype == BC_PERIODIC .or. cfg%bc_top%btype == BC_PERIODIC)
    keep_bot = .false.
    if (present(keep_bottom_overlapping)) keep_bot = keep_bottom_overlapping

    est_cap = max(16, solver%count / 10 + 16)
    allocate(rq_idx(est_cap), rq_x0(est_cap), rq_y0(est_cap), rq_u1(est_cap), rq_v1(est_cap))
    allocate(mid_qid(est_cap), mid_dx(est_cap), mid_x(est_cap), mid_y(est_cap))
    n_rem = 0
    n_mid = 0

    do p = 1, solver%count
       if (.not. solver%particles(p)%active) cycle
       x0 = solver%particles(p)%x
       y0 = solver%particles(p)%y
       call interpolate_velocity_cvi(mesh, u1_f, v1_f, x0, y0, adv_sch, u1, v1)

       x_star = x0 + dt * u1
       y_star = y0 + dt * v1

       if (per_x .and. mesh%px == 1) then
          x_star = x_star - mesh%lx * floor(x_star / mesh%lx)
          if (x_star >= mesh%lx) x_star = 0.0_dp
       else if (.not. per_x) then
          if (mesh%is_boundary_left  .and. x_star < 0.0_dp)   x_star = eps_b * mesh%dx
          if (mesh%is_boundary_right .and. x_star >= mesh%lx) x_star = mesh%lx - eps_b * mesh%dx
       end if

       if (per_y .and. mesh%py == 1) then
          y_star = y_star - mesh%ly * floor(y_star / mesh%ly)
          if (y_star >= mesh%ly) y_star = 0.0_dp
       else if (.not. per_y) then
          if (mesh%is_boundary_bottom .and. y_star < 0.0_dp)   y_star = eps_b * mesh%dy
          if (mesh%is_boundary_top    .and. y_star >= mesh%ly) y_star = mesh%ly - eps_b * mesh%dy
       end if

       out_x = (mesh%px > 1) .and. ((x_star < x_min_loc .and. mesh%neighbor_west /= MPI_PROC_NULL) .or. &
                                    (x_star >= x_max_loc .and. mesh%neighbor_east /= MPI_PROC_NULL))
       out_y = (mesh%py > 1) .and. ((y_star < y_min_loc .and. mesh%neighbor_south /= MPI_PROC_NULL) .or. &
                                    (y_star >= y_max_loc .and. mesh%neighbor_north /= MPI_PROC_NULL))

       if (mesh%size == 1 .or. (.not. out_x .and. .not. out_y)) then
          call interpolate_velocity_cvi(mesh, u2_f, v2_f, x_star, y_star, adv_sch, u2, v2)
          solver%particles(p)%x = x0 + 0.5_dp * dt * (u1 + u2)
          solver%particles(p)%y = y0 + 0.5_dp * dt * (v1 + v2)
       else
          if (n_rem >= size(rq_idx)) then
             block
               integer,  allocatable :: ti(:), tmq(:), tmd(:)
               real(dp), allocatable :: tx0(:), ty0(:), tu1(:), tv1(:), tmx(:), tmy(:)
               integer :: ncap
               ncap = 2 * size(rq_idx)
               allocate(ti(ncap), tx0(ncap), ty0(ncap), tu1(ncap), tv1(ncap))
               allocate(tmq(ncap), tmd(ncap), tmx(ncap), tmy(ncap))
               ti(1:n_rem)  = rq_idx(1:n_rem);  tx0(1:n_rem) = rq_x0(1:n_rem); ty0(1:n_rem) = rq_y0(1:n_rem)
               tu1(1:n_rem) = rq_u1(1:n_rem);   tv1(1:n_rem) = rq_v1(1:n_rem)
               tmq(1:n_mid) = mid_qid(1:n_mid); tmd(1:n_mid) = mid_dx(1:n_mid)
               tmx(1:n_mid) = mid_x(1:n_mid);   tmy(1:n_mid) = mid_y(1:n_mid)
               call move_alloc(ti, rq_idx);   call move_alloc(tx0, rq_x0); call move_alloc(ty0, rq_y0)
               call move_alloc(tu1, rq_u1);   call move_alloc(tv1, rq_v1)
               call move_alloc(tmq, mid_qid); call move_alloc(tmd, mid_dx)
               call move_alloc(tmx, mid_x);   call move_alloc(tmy, mid_y)
             end block
          end if
          n_rem = n_rem + 1
          rq_idx(n_rem) = p
          rq_x0(n_rem)  = x0
          rq_y0(n_rem)  = y0
          rq_u1(n_rem)  = u1
          rq_v1(n_rem)  = v1

          n_mid = n_mid + 1
          mid_qid(n_mid) = n_rem
          mid_dx(n_mid)  = 0
          mid_x(n_mid)   = x_star
          mid_y(n_mid)   = y_star
       end if
    end do

    if (mesh%size > 1) then
       ! --- PASSE X ALLER ---
       if (mesh%px > 1) then
          allocate(send_w(3 * max(1, n_mid)), send_e(3 * max(1, n_mid)))
          n_sL = 0; n_sR = 0
          k = n_mid
          n_mid = 0
          do p = 1, k
             if (mid_x(p) < x_min_loc .and. mesh%neighbor_west /= MPI_PROC_NULL) then
                xs = mid_x(p) + merge(mesh%lx, 0.0_dp, per_x .and. mesh%coord_x == 0)
                n_sL = n_sL + 1
                send_w(3*(n_sL-1) + 1) = real(mid_qid(p), dp)
                send_w(3*(n_sL-1) + 2) = xs
                send_w(3*(n_sL-1) + 3) = mid_y(p)
             else if (mid_x(p) >= x_max_loc .and. mesh%neighbor_east /= MPI_PROC_NULL) then
                xs = mid_x(p) - merge(mesh%lx, 0.0_dp, per_x .and. mesh%coord_x == mesh%px - 1)
                n_sR = n_sR + 1
                send_e(3*(n_sR-1) + 1) = real(mid_qid(p), dp)
                send_e(3*(n_sR-1) + 2) = xs
                send_e(3*(n_sR-1) + 3) = mid_y(p)
             else
                n_mid = n_mid + 1
                mid_qid(n_mid) = mid_qid(p)
                mid_dx(n_mid)  = mid_dx(p)
                mid_x(n_mid)   = mid_x(p)
                mid_y(n_mid)   = mid_y(p)
             end if
          end do

          cnt_s(1) = real(n_sL, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 701, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 701, mesh%comm, status, ierr)
          n_rR = nint(cnt_r(1))
          cnt_s(1) = real(n_sR, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 702, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 702, mesh%comm, status, ierr)
          n_rL = nint(cnt_r(1))

          allocate(recv_e(3 * max(1, n_rR)), recv_w(3 * max(1, n_rL)))
          call MPI_Sendrecv(send_w, 3 * n_sL, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 703, &
                            recv_e, 3 * n_rR, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 703, mesh%comm, status, ierr)
          call MPI_Sendrecv(send_e, 3 * n_sR, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 704, &
                            recv_w, 3 * n_rL, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 704, mesh%comm, status, ierr)

          if (n_mid + n_rR + n_rL > size(mid_qid)) then
             block
               integer,  allocatable :: tq(:), tdx(:)
               real(dp), allocatable :: tx(:), ty(:)
               integer :: new_sz
               new_sz = n_mid + n_rR + n_rL + 16
               allocate(tq(new_sz), tdx(new_sz), tx(new_sz), ty(new_sz))
               if (n_mid > 0) then
                  tq(1:n_mid) = mid_qid(1:n_mid); tdx(1:n_mid) = mid_dx(1:n_mid)
                  tx(1:n_mid) = mid_x(1:n_mid);   ty(1:n_mid)  = mid_y(1:n_mid)
               end if
               call move_alloc(tq, mid_qid); call move_alloc(tdx, mid_dx)
               call move_alloc(tx, mid_x);   call move_alloc(ty, mid_y)
             end block
          end if

          do p = 0, n_rR - 1
             n_mid = n_mid + 1
             mid_qid(n_mid) = nint(recv_e(3*p + 1))
             mid_dx(n_mid)  = -1
             mid_x(n_mid)   = recv_e(3*p + 2)
             mid_y(n_mid)   = recv_e(3*p + 3)
          end do
          do p = 0, n_rL - 1
             n_mid = n_mid + 1
             mid_qid(n_mid) = nint(recv_w(3*p + 1))
             mid_dx(n_mid)  = +1
             mid_x(n_mid)   = recv_w(3*p + 2)
             mid_y(n_mid)   = recv_w(3*p + 3)
          end do
          deallocate(send_w, send_e, recv_w, recv_e)
       end if

       ! --- PASSE Y ALLER ---
       allocate(eval_qid(max(1, n_mid + 16)), eval_dx(max(1, n_mid + 16)), eval_dy(max(1, n_mid + 16)))
       allocate(eval_x(max(1, n_mid + 16)), eval_y(max(1, n_mid + 16)), eval_u2(max(1, n_mid + 16)), eval_v2(max(1, n_mid + 16)))
       n_eval = 0

       if (mesh%py > 1) then
          allocate(send_s(4 * max(1, n_mid)), send_n(4 * max(1, n_mid)))
          n_sB = 0; n_sT = 0
          do p = 1, n_mid
             if (mid_y(p) < y_min_loc .and. mesh%neighbor_south /= MPI_PROC_NULL) then
                ys = mid_y(p) + merge(mesh%ly, 0.0_dp, per_y .and. mesh%coord_y == 0)
                n_sB = n_sB + 1
                send_s(4*(n_sB-1) + 1) = real(mid_qid(p), dp)
                send_s(4*(n_sB-1) + 2) = real(mid_dx(p), dp)
                send_s(4*(n_sB-1) + 3) = mid_x(p)
                send_s(4*(n_sB-1) + 4) = ys
             else if (mid_y(p) >= y_max_loc .and. mesh%neighbor_north /= MPI_PROC_NULL) then
                ys = mid_y(p) - merge(mesh%ly, 0.0_dp, per_y .and. mesh%coord_y == mesh%py - 1)
                n_sT = n_sT + 1
                send_n(4*(n_sT-1) + 1) = real(mid_qid(p), dp)
                send_n(4*(n_sT-1) + 2) = real(mid_dx(p), dp)
                send_n(4*(n_sT-1) + 3) = mid_x(p)
                send_n(4*(n_sT-1) + 4) = ys
             else
                n_eval = n_eval + 1
                eval_qid(n_eval) = mid_qid(p)
                eval_dx(n_eval)  = mid_dx(p)
                eval_dy(n_eval)  = 0
                eval_x(n_eval)   = mid_x(p)
                eval_y(n_eval)   = mid_y(p)
             end if
          end do

          cnt_s(1) = real(n_sB, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 705, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 705, mesh%comm, status, ierr)
          n_rT = nint(cnt_r(1))
          cnt_s(1) = real(n_sT, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 706, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 706, mesh%comm, status, ierr)
          n_rB = nint(cnt_r(1))

          allocate(recv_n(4 * max(1, n_rT)), recv_s(4 * max(1, n_rB)))
          call MPI_Sendrecv(send_s, 4 * n_sB, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 707, &
                            recv_n, 4 * n_rT, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 707, mesh%comm, status, ierr)
          call MPI_Sendrecv(send_n, 4 * n_sT, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 708, &
                            recv_s, 4 * n_rB, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 708, mesh%comm, status, ierr)

          if (n_eval + n_rT + n_rB > size(eval_qid)) then
             block
               integer,  allocatable :: tq(:), tdx(:), tdy(:)
               real(dp), allocatable :: tx(:), ty(:), tu(:), tv(:)
               integer :: new_sz
               new_sz = n_eval + n_rT + n_rB + 16
               allocate(tq(new_sz), tdx(new_sz), tdy(new_sz), tx(new_sz), ty(new_sz), tu(new_sz), tv(new_sz))
               if (n_eval > 0) then
                  tq(1:n_eval) = eval_qid(1:n_eval); tdx(1:n_eval) = eval_dx(1:n_eval); tdy(1:n_eval) = eval_dy(1:n_eval)
                  tx(1:n_eval) = eval_x(1:n_eval);   ty(1:n_eval)  = eval_y(1:n_eval)
               end if
               call move_alloc(tq, eval_qid); call move_alloc(tdx, eval_dx); call move_alloc(tdy, eval_dy)
               call move_alloc(tx, eval_x);   call move_alloc(ty, eval_y)
               call move_alloc(tu, eval_u2);  call move_alloc(tv, eval_v2)
             end block
          end if

          do p = 0, n_rT - 1
             n_eval = n_eval + 1
             eval_qid(n_eval) = nint(recv_n(4*p + 1))
             eval_dx(n_eval)  = nint(recv_n(4*p + 2))
             eval_dy(n_eval)  = -1
             eval_x(n_eval)   = recv_n(4*p + 3)
             eval_y(n_eval)   = recv_n(4*p + 4)
          end do
          do p = 0, n_rB - 1
             n_eval = n_eval + 1
             eval_qid(n_eval) = nint(recv_s(4*p + 1))
             eval_dx(n_eval)  = nint(recv_s(4*p + 2))
             eval_dy(n_eval)  = +1
             eval_x(n_eval)   = recv_s(4*p + 3)
             eval_y(n_eval)   = recv_s(4*p + 4)
          end do
          deallocate(send_s, send_n, recv_s, recv_n)
       else
          n_eval = n_mid
          if (n_eval > 0) then
             eval_qid(1:n_eval) = mid_qid(1:n_eval)
             eval_dx(1:n_eval)  = mid_dx(1:n_eval)
             eval_dy(1:n_eval)  = 0
             eval_x(1:n_eval)   = mid_x(1:n_eval)
             eval_y(1:n_eval)   = mid_y(1:n_eval)
          end if
       end if

       do p = 1, n_eval
          call interpolate_velocity_cvi(mesh, u2_f, v2_f, eval_x(p), eval_y(p), adv_sch, eval_u2(p), eval_v2(p))
       end do

       ! --- PASSE Y RETOUR ---
       allocate(rep_qid(max(1, n_eval + 16)), rep_dx(max(1, n_eval + 16)), rep_u2(max(1, n_eval + 16)), rep_v2(max(1, n_eval + 16)))
       n_rep = 0
       if (mesh%py > 1) then
          allocate(send_s(4 * max(1, n_eval)), send_n(4 * max(1, n_eval)))
          n_sB = 0; n_sT = 0
          do p = 1, n_eval
             if (eval_dy(p) == +1) then
                n_sB = n_sB + 1
                send_s(4*(n_sB-1) + 1) = real(eval_qid(p), dp)
                send_s(4*(n_sB-1) + 2) = real(eval_dx(p), dp)
                send_s(4*(n_sB-1) + 3) = eval_u2(p)
                send_s(4*(n_sB-1) + 4) = eval_v2(p)
             else if (eval_dy(p) == -1) then
                n_sT = n_sT + 1
                send_n(4*(n_sT-1) + 1) = real(eval_qid(p), dp)
                send_n(4*(n_sT-1) + 2) = real(eval_dx(p), dp)
                send_n(4*(n_sT-1) + 3) = eval_u2(p)
                send_n(4*(n_sT-1) + 4) = eval_v2(p)
             else
                n_rep = n_rep + 1
                rep_qid(n_rep) = eval_qid(p); rep_dx(n_rep) = eval_dx(p)
                rep_u2(n_rep)  = eval_u2(p);  rep_v2(n_rep) = eval_v2(p)
             end if
          end do
          cnt_s(1) = real(n_sB, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 715, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 715, mesh%comm, status, ierr)
          n_rT = nint(cnt_r(1))
          cnt_s(1) = real(n_sT, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 716, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 716, mesh%comm, status, ierr)
          n_rB = nint(cnt_r(1))
          allocate(recv_n(4 * max(1, n_rT)), recv_s(4 * max(1, n_rB)))
          call MPI_Sendrecv(send_s, 4 * n_sB, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 717, &
                            recv_n, 4 * n_rT, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 717, mesh%comm, status, ierr)
          call MPI_Sendrecv(send_n, 4 * n_sT, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 718, &
                            recv_s, 4 * n_rB, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 718, mesh%comm, status, ierr)
          if (n_rep + n_rT + n_rB > size(rep_qid)) then
             block
               integer,  allocatable :: tq(:), tdx(:)
               real(dp), allocatable :: tu(:), tv(:)
               integer :: new_sz
               new_sz = n_rep + n_rT + n_rB + 16
               allocate(tq(new_sz), tdx(new_sz), tu(new_sz), tv(new_sz))
               if (n_rep > 0) then
                  tq(1:n_rep) = rep_qid(1:n_rep); tdx(1:n_rep) = rep_dx(1:n_rep)
                  tu(1:n_rep) = rep_u2(1:n_rep);  tv(1:n_rep)  = rep_v2(1:n_rep)
               end if
               call move_alloc(tq, rep_qid); call move_alloc(tdx, rep_dx)
               call move_alloc(tu, rep_u2);  call move_alloc(tv, rep_v2)
             end block
          end if
          do p = 0, n_rT - 1
             n_rep = n_rep + 1
             rep_qid(n_rep) = nint(recv_n(4*p + 1)); rep_dx(n_rep) = nint(recv_n(4*p + 2))
             rep_u2(n_rep)  = recv_n(4*p + 3);        rep_v2(n_rep) = recv_n(4*p + 4)
          end do
          do p = 0, n_rB - 1
             n_rep = n_rep + 1
             rep_qid(n_rep) = nint(recv_s(4*p + 1)); rep_dx(n_rep) = nint(recv_s(4*p + 2))
             rep_u2(n_rep)  = recv_s(4*p + 3);        rep_v2(n_rep) = recv_s(4*p + 4)
          end do
          deallocate(send_s, send_n, recv_s, recv_n)
       else
          n_rep = n_eval
          if (n_rep > 0) then
             rep_qid(1:n_rep) = eval_qid(1:n_rep); rep_dx(1:n_rep) = eval_dx(1:n_rep)
             rep_u2(1:n_rep)  = eval_u2(1:n_rep);  rep_v2(1:n_rep) = eval_v2(1:n_rep)
          end if
       end if

       ! --- PASSE X RETOUR ---
       allocate(fin_qid(max(1, n_rep + 16)), fin_u2(max(1, n_rep + 16)), fin_v2(max(1, n_rep + 16)))
       n_fin = 0
       if (mesh%px > 1) then
          allocate(send_w(3 * max(1, n_rep)), send_e(3 * max(1, n_rep)))
          n_sL = 0; n_sR = 0
          do p = 1, n_rep
             if (rep_dx(p) == +1) then
                n_sL = n_sL + 1
                send_w(3*(n_sL-1) + 1) = real(rep_qid(p), dp)
                send_w(3*(n_sL-1) + 2) = rep_u2(p)
                send_w(3*(n_sL-1) + 3) = rep_v2(p)
             else if (rep_dx(p) == -1) then
                n_sR = n_sR + 1
                send_e(3*(n_sR-1) + 1) = real(rep_qid(p), dp)
                send_e(3*(n_sR-1) + 2) = rep_u2(p)
                send_e(3*(n_sR-1) + 3) = rep_v2(p)
             else
                n_fin = n_fin + 1
                fin_qid(n_fin) = rep_qid(p); fin_u2(n_fin) = rep_u2(p); fin_v2(n_fin) = rep_v2(p)
             end if
          end do
          cnt_s(1) = real(n_sL, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 711, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 711, mesh%comm, status, ierr)
          n_rR = nint(cnt_r(1))
          cnt_s(1) = real(n_sR, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 712, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 712, mesh%comm, status, ierr)
          n_rL = nint(cnt_r(1))
          allocate(recv_e(3 * max(1, n_rR)), recv_w(3 * max(1, n_rL)))
          call MPI_Sendrecv(send_w, 3 * n_sL, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 713, &
                            recv_e, 3 * n_rR, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 713, mesh%comm, status, ierr)
          call MPI_Sendrecv(send_e, 3 * n_sR, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 714, &
                            recv_w, 3 * n_rL, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 714, mesh%comm, status, ierr)
          if (n_fin + n_rR + n_rL > size(fin_qid)) then
             block
               integer,  allocatable :: tq(:)
               real(dp), allocatable :: tu(:), tv(:)
               integer :: new_sz
               new_sz = n_fin + n_rR + n_rL + 16
               allocate(tq(new_sz), tu(new_sz), tv(new_sz))
               if (n_fin > 0) then
                  tq(1:n_fin) = fin_qid(1:n_fin); tu(1:n_fin) = fin_u2(1:n_fin); tv(1:n_fin) = fin_v2(1:n_fin)
               end if
               call move_alloc(tq, fin_qid); call move_alloc(tu, fin_u2); call move_alloc(tv, fin_v2)
             end block
          end if
          do p = 0, n_rR - 1
             n_fin = n_fin + 1
             fin_qid(n_fin) = nint(recv_e(3*p + 1)); fin_u2(n_fin) = recv_e(3*p + 2); fin_v2(n_fin) = recv_e(3*p + 3)
          end do
          do p = 0, n_rL - 1
             n_fin = n_fin + 1
             fin_qid(n_fin) = nint(recv_w(3*p + 1)); fin_u2(n_fin) = recv_w(3*p + 2); fin_v2(n_fin) = recv_w(3*p + 3)
          end do
          deallocate(send_w, send_e, recv_w, recv_e)
       else
          n_fin = n_rep
          if (n_fin > 0) then
             fin_qid(1:n_fin) = rep_qid(1:n_fin); fin_u2(1:n_fin) = rep_u2(1:n_fin); fin_v2(1:n_fin) = rep_v2(1:n_fin)
          end if
       end if

       do p = 1, n_fin
          k = fin_qid(p)
          if (k >= 1 .and. k <= n_rem) then
             u2 = fin_u2(p); v2 = fin_v2(p)
             if (.not. (u2 == u2 .and. abs(u2) < 1.0e30_dp .and. v2 == v2 .and. abs(v2) < 1.0e30_dp)) then
                u2 = 0.0_dp; v2 = 0.0_dp
             end if
             solver%particles(rq_idx(k))%x = rq_x0(k) + 0.5_dp * dt * (rq_u1(k) + u2)
             solver%particles(rq_idx(k))%y = rq_y0(k) + 0.5_dp * dt * (rq_v1(k) + v2)
          end if
       end do
       deallocate(eval_qid, eval_dx, eval_dy, eval_x, eval_y, eval_u2, eval_v2)
       deallocate(rep_qid, rep_dx, rep_u2, rep_v2, fin_qid, fin_u2, fin_v2)
    end if
    deallocate(rq_idx, rq_x0, rq_y0, rq_u1, rq_v1, mid_qid, mid_dx, mid_x, mid_y)

    ! Désactivation des particules ayant franchi une paroi solide imperméable (Trouette 2020 §2.3.3)
    do p = 1, solver%count
       if (.not. solver%particles(p)%active) cycle
       x0 = solver%particles(p)%x
       y0 = solver%particles(p)%y
       if (.not. (x0 == x0 .and. abs(x0) < 1.0e30_dp .and. y0 == y0 .and. abs(y0) < 1.0e30_dp)) then
          solver%particles(p)%active = .false.
          cycle
       end if
       if ((.not. per_x) .and. (x0 < 0.0_dp .or. x0 >= mesh%lx)) then
          solver%particles(p)%active = .false.
          cycle
       end if
       if (.not. per_y) then
          keep_bot = .false.
          if (present(keep_bottom_overlapping)) keep_bot = keep_bottom_overlapping
          if (((.not. (keep_bot .and. mesh%is_boundary_bottom)) .and. y0 < 0.0_dp) .or. y0 >= mesh%ly) then
             solver%particles(p)%active = .false.
             cycle
          end if
       end if
    end do
  end subroutine vsm_advect_rk2

  !=============================================================================
  ! Migration MPI des particules VSM en 2 passes (X puis Y) + bornage aux parois
  !=============================================================================
  subroutine vsm_migrate_mpi(solver, mesh, cfg, keep_bottom_overlapping)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    type(config_t),            intent(in)    :: cfg
    logical, optional,         intent(in)    :: keep_bottom_overlapping

    integer  :: p, k, nx, ny, i_c, j_c, ierr, status(MPI_STATUS_SIZE)
    real(dp) :: x_min_loc, x_max_loc, y_min_loc, y_max_loc, xp, yp, xs, ys
    real(dp), parameter :: eps_b = 1.0e-12_dp
    logical  :: per_x, per_y, keep_bot
    integer, parameter :: N_ATTR = 5 ! (x, y, phi, wx, wy)

    real(dp), allocatable :: send_w(:), send_e(:), recv_w(:), recv_e(:)
    real(dp), allocatable :: send_s(:), send_n(:), recv_s(:), recv_n(:)
    real(dp) :: cnt_s(1), cnt_r(1)
    integer  :: nw_out, ne_out, nw_in, ne_in, ns_out, nn_out, ns_in, nn_in

    nx = mesh%nx_local
    ny = mesh%ny_local
    x_min_loc = x_face(mesh, 1)
    x_max_loc = x_face(mesh, nx + 1)
    y_min_loc = y_face(mesh, 1)
    y_max_loc = y_face(mesh, ny + 1)

    per_x = (cfg%bc_left%btype == BC_PERIODIC .or. cfg%bc_right%btype == BC_PERIODIC)
    per_y = (cfg%bc_bottom%btype == BC_PERIODIC .or. cfg%bc_top%btype == BC_PERIODIC)
    keep_bot = .false.
    if (present(keep_bottom_overlapping)) keep_bot = keep_bottom_overlapping

    do p = 1, solver%count
       if (.not. solver%particles(p)%active) cycle
       xp = solver%particles(p)%x
       yp = solver%particles(p)%y

       if (per_x) then
          if (mesh%px == 1) then
             xp = xp - mesh%lx * floor(xp / mesh%lx)
             if (xp >= mesh%lx) xp = 0.0_dp
          end if
       else
          if (mesh%is_boundary_left  .and. xp < 0.0_dp)   xp = eps_b * mesh%dx
          if (mesh%is_boundary_right .and. xp >= mesh%lx) xp = mesh%lx - eps_b * mesh%dx
       end if

       if (per_y) then
          if (mesh%py == 1) then
             yp = yp - mesh%ly * floor(yp / mesh%ly)
             if (yp >= mesh%ly) yp = 0.0_dp
          end if
       else
          if (mesh%is_boundary_bottom .and. (.not. keep_bot) .and. yp < 0.0_dp) yp = eps_b * mesh%dy
          if (mesh%is_boundary_top    .and. yp >= mesh%ly) yp = mesh%ly - eps_b * mesh%dy
       end if

       solver%particles(p)%x = xp
       solver%particles(p)%y = yp
    end do

    if (mesh%size > 1) then
       ! --- PASSE 1 : Axe X (Ouest / Est) ---
       if (mesh%px > 1) then
          allocate(send_w(N_ATTR * max(1, solver%count)), send_e(N_ATTR * max(1, solver%count)))
          nw_out = 0; ne_out = 0
          do p = 1, solver%count
             if (.not. solver%particles(p)%active) cycle
             xp = solver%particles(p)%x
             if (xp < x_min_loc .and. mesh%neighbor_west /= MPI_PROC_NULL) then
                xs = xp + merge(mesh%lx, 0.0_dp, per_x .and. mesh%coord_x == 0)
                send_w(nw_out*N_ATTR + 1) = xs
                send_w(nw_out*N_ATTR + 2) = solver%particles(p)%y
                send_w(nw_out*N_ATTR + 3) = solver%particles(p)%phi
                send_w(nw_out*N_ATTR + 4) = solver%particles(p)%wx
                send_w(nw_out*N_ATTR + 5) = solver%particles(p)%wy
                nw_out = nw_out + 1
                solver%particles(p)%active = .false.
             else if (xp >= x_max_loc .and. mesh%neighbor_east /= MPI_PROC_NULL) then
                xs = xp - merge(mesh%lx, 0.0_dp, per_x .and. mesh%coord_x == mesh%px - 1)
                send_e(ne_out*N_ATTR + 1) = xs
                send_e(ne_out*N_ATTR + 2) = solver%particles(p)%y
                send_e(ne_out*N_ATTR + 3) = solver%particles(p)%phi
                send_e(ne_out*N_ATTR + 4) = solver%particles(p)%wx
                send_e(ne_out*N_ATTR + 5) = solver%particles(p)%wy
                ne_out = ne_out + 1
                solver%particles(p)%active = .false.
             end if
          end do

          cnt_s(1) = real(nw_out, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 801, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 801, mesh%comm, status, ierr)
          ne_in = nint(cnt_r(1))
          cnt_s(1) = real(ne_out, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 802, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 802, mesh%comm, status, ierr)
          nw_in = nint(cnt_r(1))

          allocate(recv_e(N_ATTR * max(1, ne_in)), recv_w(N_ATTR * max(1, nw_in)))
          call MPI_Sendrecv(send_w, nw_out * N_ATTR, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 803, &
                            recv_e, ne_in  * N_ATTR, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 803, mesh%comm, status, ierr)
          call MPI_Sendrecv(send_e, ne_out * N_ATTR, MPI_DOUBLE_PRECISION, mesh%neighbor_east, 804, &
                            recv_w, nw_in  * N_ATTR, MPI_DOUBLE_PRECISION, mesh%neighbor_west, 804, mesh%comm, status, ierr)

          call ensure_vsm_capacity(solver, solver%count + ne_in + nw_in + 16)
          do k = 0, ne_in - 1
             solver%count = solver%count + 1
             solver%particles(solver%count)%x      = recv_e(k*N_ATTR + 1)
             solver%particles(solver%count)%y      = recv_e(k*N_ATTR + 2)
             solver%particles(solver%count)%phi    = recv_e(k*N_ATTR + 3)
             solver%particles(solver%count)%wx     = recv_e(k*N_ATTR + 4)
             solver%particles(solver%count)%wy     = recv_e(k*N_ATTR + 5)
             solver%particles(solver%count)%active = .true.
          end do
          do k = 0, nw_in - 1
             solver%count = solver%count + 1
             solver%particles(solver%count)%x      = recv_w(k*N_ATTR + 1)
             solver%particles(solver%count)%y      = recv_w(k*N_ATTR + 2)
             solver%particles(solver%count)%phi    = recv_w(k*N_ATTR + 3)
             solver%particles(solver%count)%wx     = recv_w(k*N_ATTR + 4)
             solver%particles(solver%count)%wy     = recv_w(k*N_ATTR + 5)
             solver%particles(solver%count)%active = .true.
          end do
          deallocate(send_w, send_e, recv_w, recv_e)
       end if

       ! --- PASSE 2 : Axe Y (Sud / Nord) ---
       if (mesh%py > 1) then
          allocate(send_s(N_ATTR * max(1, solver%count)), send_n(N_ATTR * max(1, solver%count)))
          ns_out = 0; nn_out = 0
          do p = 1, solver%count
             if (.not. solver%particles(p)%active) cycle
             yp = solver%particles(p)%y
             if (yp < y_min_loc .and. mesh%neighbor_south /= MPI_PROC_NULL) then
                ys = yp + merge(mesh%ly, 0.0_dp, per_y .and. mesh%coord_y == 0)
                send_s(ns_out*N_ATTR + 1) = solver%particles(p)%x
                send_s(ns_out*N_ATTR + 2) = ys
                send_s(ns_out*N_ATTR + 3) = solver%particles(p)%phi
                send_s(ns_out*N_ATTR + 4) = solver%particles(p)%wx
                send_s(ns_out*N_ATTR + 5) = solver%particles(p)%wy
                ns_out = ns_out + 1
                solver%particles(p)%active = .false.
             else if (yp >= y_max_loc .and. mesh%neighbor_north /= MPI_PROC_NULL) then
                ys = yp - merge(mesh%ly, 0.0_dp, per_y .and. mesh%coord_y == mesh%py - 1)
                send_n(nn_out*N_ATTR + 1) = solver%particles(p)%x
                send_n(nn_out*N_ATTR + 2) = ys
                send_n(nn_out*N_ATTR + 3) = solver%particles(p)%phi
                send_n(nn_out*N_ATTR + 4) = solver%particles(p)%wx
                send_n(nn_out*N_ATTR + 5) = solver%particles(p)%wy
                nn_out = nn_out + 1
                solver%particles(p)%active = .false.
             end if
          end do

          cnt_s(1) = real(ns_out, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 805, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 805, mesh%comm, status, ierr)
          nn_in = nint(cnt_r(1))
          cnt_s(1) = real(nn_out, dp); cnt_r(1) = 0.0_dp
          call MPI_Sendrecv(cnt_s, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 806, &
                            cnt_r, 1, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 806, mesh%comm, status, ierr)
          ns_in = nint(cnt_r(1))

          allocate(recv_n(N_ATTR * max(1, nn_in)), recv_s(N_ATTR * max(1, ns_in)))
          call MPI_Sendrecv(send_s, ns_out * N_ATTR, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 807, &
                            recv_n, nn_in  * N_ATTR, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 807, mesh%comm, status, ierr)
          call MPI_Sendrecv(send_n, nn_out * N_ATTR, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 808, &
                            recv_s, ns_in  * N_ATTR, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 808, mesh%comm, status, ierr)

          call ensure_vsm_capacity(solver, solver%count + nn_in + ns_in + 16)
          do k = 0, nn_in - 1
             solver%count = solver%count + 1
             solver%particles(solver%count)%x      = recv_n(k*N_ATTR + 1)
             solver%particles(solver%count)%y      = recv_n(k*N_ATTR + 2)
             solver%particles(solver%count)%phi    = recv_n(k*N_ATTR + 3)
             solver%particles(solver%count)%wx     = recv_n(k*N_ATTR + 4)
             solver%particles(solver%count)%wy     = recv_n(k*N_ATTR + 5)
             solver%particles(solver%count)%active = .true.
          end do
          do k = 0, ns_in - 1
             solver%count = solver%count + 1
             solver%particles(solver%count)%x      = recv_s(k*N_ATTR + 1)
             solver%particles(solver%count)%y      = recv_s(k*N_ATTR + 2)
             solver%particles(solver%count)%phi    = recv_s(k*N_ATTR + 3)
             solver%particles(solver%count)%wx     = recv_s(k*N_ATTR + 4)
             solver%particles(solver%count)%wy     = recv_s(k*N_ATTR + 5)
             solver%particles(solver%count)%active = .true.
          end do
          deallocate(send_s, send_n, recv_s, recv_n)
       end if
    end if

    call compact_active_particles(solver)

    do p = 1, solver%count
       i_c = floor((solver%particles(p)%x - x_min_loc) / mesh%dx) + 1
       j_c = floor((solver%particles(p)%y - y_min_loc) / mesh%dy) + 1
       solver%particles(p)%i_cell = max(1, min(nx, i_c))
       solver%particles(p)%j_cell = max(1, min(ny, j_c))
    end do
  end subroutine vsm_migrate_mpi

  !=============================================================================
  ! Projection Particule -> Grille P2G (recouvrement géométrique 2D + halo)
  !=============================================================================
  subroutine vsm_project_to_grid(solver, mesh, cfg, phi_fallback, phi_star)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    type(config_t),            intent(in)    :: cfg
    real(dp),                  intent(in)    :: phi_fallback(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(out)   :: phi_star(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny
    real(dp) :: dvol
    integer, allocatable :: cons_mask(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    dvol = mesh%dx * mesh%dy
    if (allocated(solver%last_num_acc)) deallocate(solver%last_num_acc)
    if (allocated(solver%last_den_acc)) deallocate(solver%last_den_acc)
    if (allocated(solver%last_vol_p2g)) deallocate(solver%last_vol_p2g)
    if (allocated(solver%last_active_mask)) deallocate(solver%last_active_mask)
    allocate(solver%last_num_acc(0:nx+1, 0:ny+1), solver%last_den_acc(0:nx+1, 0:ny+1))
    allocate(solver%last_vol_p2g(0:nx+1, 0:ny+1), solver%last_active_mask(0:nx+1, 0:ny+1))
    allocate(cons_mask(0:nx+1, 0:ny+1))

    solver%last_active_mask = 1
    solver%last_vol_p2g = dvol
    cons_mask = 1

    call accumulate_p2g_overlaps(mesh, solver, solver%last_active_mask, .false., .true., &
                                 solver%last_num_acc, solver%last_den_acc)
    call finalize_conservative_p2g(mesh, solver%last_num_acc, solver%last_den_acc, phi_fallback, &
                                   solver%last_active_mask, cons_mask, solver%last_vol_p2g, &
                                   .false., -1.0_dp, phi_star)

    call exchange_halos_scalar(phi_star, mesh)
    call vsm_apply_scalar_bc(mesh, cfg, phi_star)
    deallocate(cons_mask)
  end subroutine vsm_project_to_grid

  !=============================================================================
  ! Solveur BiCGSTAB Jacobi parallèle générique sur pochoir 5-points (1:nx, 1:ny)
  !=============================================================================
  subroutine solve_5pt_bicgstab(mesh, a_p, a_w, a_e, a_s, a_n, rhs, sol)
    type(mesh_2d_t), intent(in)    :: mesh
    real(dp),        intent(in)    :: a_p(mesh%nx_local, mesh%ny_local)
    real(dp),        intent(in)    :: a_w(mesh%nx_local, mesh%ny_local)
    real(dp),        intent(in)    :: a_e(mesh%nx_local, mesh%ny_local)
    real(dp),        intent(in)    :: a_s(mesh%nx_local, mesh%ny_local)
    real(dp),        intent(in)    :: a_n(mesh%nx_local, mesh%ny_local)
    real(dp),        intent(in)    :: rhs(mesh%nx_local, mesh%ny_local)
    real(dp),        intent(inout) :: sol(mesh%nx_local, mesh%ny_local)

    integer  :: nx, ny, n_cells, iter, i, j
    integer, parameter :: max_it = 500
    logical  :: need_sync
    real(dp) :: res_init, rho_old, rho_new, alpha, omega, beta_p, r0v, s_norm, tt, ts, r_norm
    real(dp), allocatable :: Ax(:), r(:), r0_hat(:), p(:), v(:), s(:), t(:), y_prec(:), z_prec(:)
    real(dp), allocatable :: a_p_flat(:), a_w_flat(:), a_e_flat(:), a_s_flat(:), a_n_flat(:)
    real(dp), allocatable :: rhs_flat(:), sol_flat(:), x_halo(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    n_cells = nx * ny

    need_sync = (mesh%size > 1) .or. &
                (.not. mesh%is_boundary_left) .or. (.not. mesh%is_boundary_right) .or. &
                (.not. mesh%is_boundary_bottom) .or. (.not. mesh%is_boundary_top)

    allocate(a_p_flat(n_cells), a_w_flat(n_cells), a_e_flat(n_cells), a_s_flat(n_cells), a_n_flat(n_cells))
    allocate(rhs_flat(n_cells), sol_flat(n_cells))
    allocate(Ax(n_cells), r(n_cells), r0_hat(n_cells), p(n_cells), v(n_cells), s(n_cells), t(n_cells))
    allocate(y_prec(n_cells), z_prec(n_cells))
    if (need_sync) allocate(x_halo(0:nx+1, 0:ny+1))

    do j = 1, ny
       do i = 1, nx
          iter = (j - 1) * nx + i
          a_p_flat(iter) = a_p(i, j)
          a_w_flat(iter) = a_w(i, j)
          a_e_flat(iter) = a_e(i, j)
          a_s_flat(iter) = a_s(i, j)
          a_n_flat(iter) = a_n(i, j)
          rhs_flat(iter) = rhs(i, j)
          sol_flat(iter) = sol(i, j)
       end do
    end do

    call apply_5pt_matvec(sol_flat, Ax)
    r = rhs_flat - Ax
    r0_hat = r
    p = r
    v = 0.0_dp
    s = 0.0_dp
    t = 0.0_dp

    rho_old = 1.0_dp
    alpha = 1.0_dp
    omega = 1.0_dp
    res_init = global_norm2(mesh, r, n_cells)

    if (res_init > 1.0e-15_dp) then
       do iter = 0, max_it - 1
          rho_new = global_dot_product(mesh, r0_hat, r, n_cells)
          if (abs(rho_new) <= 1.0e-300_dp) exit

          if (iter > 0) then
             if (abs(rho_old) <= 1.0e-300_dp .or. abs(omega) <= 1.0e-300_dp) then
                r0_hat = r
                p = r
                rho_new = global_dot_product(mesh, r0_hat, r, n_cells)
                if (abs(rho_new) <= 1.0e-300_dp) exit
             else
                beta_p = (rho_new / rho_old) * (alpha / omega)
                p = r + beta_p * (p - omega * v)
             end if
          else
             p = r
          end if

          y_prec = p / a_p_flat
          call apply_5pt_matvec(y_prec, v)

          r0v = global_dot_product(mesh, r0_hat, v, n_cells)
          if (abs(r0v) <= 1.0e-300_dp) exit
          alpha = rho_new / r0v

          s = r - alpha * v
          s_norm = global_norm2(mesh, s, n_cells)
          if (s_norm / res_init < 1.0e-13_dp) then
             sol_flat = sol_flat + alpha * y_prec
             exit
          end if

          z_prec = s / a_p_flat
          call apply_5pt_matvec(z_prec, t)

          tt = global_dot_product(mesh, t, t, n_cells)
          ts = global_dot_product(mesh, t, s, n_cells)
          if (tt > 1.0e-300_dp) then
             omega = ts / tt
          else
             omega = 0.0_dp
          end if

          sol_flat = sol_flat + alpha * y_prec + omega * z_prec
          r = s - omega * t
          rho_old = rho_new
          r_norm = global_norm2(mesh, r, n_cells)
          if (r_norm / res_init < 1.0e-13_dp) exit
       end do
    end if

    do j = 1, ny
       do i = 1, nx
          sol(i, j) = sol_flat((j - 1) * nx + i)
       end do
    end do

    deallocate(a_p_flat, a_w_flat, a_e_flat, a_s_flat, a_n_flat, rhs_flat, sol_flat)
    deallocate(Ax, r, r0_hat, p, v, s, t, y_prec, z_prec)
    if (allocated(x_halo)) deallocate(x_halo)

  contains

    subroutine apply_5pt_matvec(x_vec, y_vec)
      real(dp), intent(in)  :: x_vec(n_cells)
      real(dp), intent(out) :: y_vec(n_cells)
      integer :: ii, jj, c

      if (need_sync) then
         x_halo = 0.0_dp
         do jj = 1, ny
            x_halo(1, jj)  = x_vec((jj - 1) * nx + 1)
            x_halo(nx, jj) = x_vec((jj - 1) * nx + nx)
         end do
         do ii = 1, nx
            x_halo(ii, 1)  = x_vec(ii)
            x_halo(ii, ny) = x_vec((ny - 1) * nx + ii)
         end do
         call exchange_halos_scalar(x_halo, mesh)
      end if

      do jj = 1, ny
         do ii = 1, nx
            c = (jj - 1) * nx + ii
            y_vec(c) = a_p_flat(c) * x_vec(c)
            if (ii > 1) then
               y_vec(c) = y_vec(c) + a_w_flat(c) * x_vec(c - 1)
            else if (need_sync) then
               y_vec(c) = y_vec(c) + a_w_flat(c) * x_halo(0, jj)
            end if
            if (ii < nx) then
               y_vec(c) = y_vec(c) + a_e_flat(c) * x_vec(c + 1)
            else if (need_sync) then
               y_vec(c) = y_vec(c) + a_e_flat(c) * x_halo(nx + 1, jj)
            end if
            if (jj > 1) then
               y_vec(c) = y_vec(c) + a_s_flat(c) * x_vec(c - nx)
            else if (need_sync) then
               y_vec(c) = y_vec(c) + a_s_flat(c) * x_halo(ii, 0)
            end if
            if (jj < ny) then
               y_vec(c) = y_vec(c) + a_n_flat(c) * x_vec(c + nx)
            else if (need_sync) then
               y_vec(c) = y_vec(c) + a_n_flat(c) * x_halo(ii, ny + 1)
            end if
         end do
      end do
    end subroutine apply_5pt_matvec

  end subroutine solve_5pt_bicgstab

  !=============================================================================
  ! Étape implicite/Crank-Nicolson de diffusion pure
  !=============================================================================
  subroutine vsm_solve_diffusion(mesh, cfg, gamma, dt, theta, phi)
    type(mesh_2d_t), intent(in)    :: mesh
    type(config_t),  intent(in)    :: cfg
    real(dp),        intent(in)    :: gamma, dt, theta
    real(dp),        intent(inout) :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, i, j
    real(dp) :: dx, dy, dvol, d_x, d_y, imp, exp_w, phi_c, a_c, b_rhs
    real(dp), allocatable :: a_p(:, :), a_w(:, :), a_e(:, :), a_s(:, :), a_n(:, :), rhs(:, :), sol(:, :)

    call exchange_halos_scalar(phi, mesh)
    call vsm_apply_scalar_bc(mesh, cfg, phi)

    if (gamma <= 0.0_dp .or. dt <= 0.0_dp) return

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy
    dvol = dx * dy
    d_x = gamma * dy / dx
    d_y = gamma * dx / dy
    imp = max(0.0_dp, min(1.0_dp, theta))
    exp_w = 1.0_dp - imp

    allocate(a_p(nx, ny), a_w(nx, ny), a_e(nx, ny), a_s(nx, ny), a_n(nx, ny), rhs(nx, ny), sol(nx, ny))
    a_w = 0.0_dp; a_e = 0.0_dp; a_s = 0.0_dp; a_n = 0.0_dp

    do j = 1, ny
       do i = 1, nx
          phi_c = phi(i, j)
          sol(i, j) = phi_c
          a_c = dvol / dt
          b_rhs = (dvol / dt) * phi_c

          ! Est
          if (i < nx .or. .not. mesh%is_boundary_right) then
             a_c = a_c + imp * d_x
             a_e(i, j) = -imp * d_x
             b_rhs = b_rhs + exp_w * d_x * (phi(i+1, j) - phi_c)
          else if (cfg%bc_right%thermal_type == THERMAL_DIRICHLET) then
             a_c = a_c + imp * 2.0_dp * d_x
             b_rhs = b_rhs + 2.0_dp * d_x * cfg%bc_right%T - exp_w * 2.0_dp * d_x * phi_c
          end if

          ! Ouest
          if (i > 1 .or. .not. mesh%is_boundary_left) then
             a_c = a_c + imp * d_x
             a_w(i, j) = -imp * d_x
             b_rhs = b_rhs + exp_w * d_x * (phi(i-1, j) - phi_c)
          else if (cfg%bc_left%thermal_type == THERMAL_DIRICHLET) then
             a_c = a_c + imp * 2.0_dp * d_x
             b_rhs = b_rhs + 2.0_dp * d_x * cfg%bc_left%T - exp_w * 2.0_dp * d_x * phi_c
          end if

          ! Nord
          if (j < ny .or. .not. mesh%is_boundary_top) then
             a_c = a_c + imp * d_y
             a_n(i, j) = -imp * d_y
             b_rhs = b_rhs + exp_w * d_y * (phi(i, j+1) - phi_c)
          else if (cfg%bc_top%thermal_type == THERMAL_DIRICHLET) then
             a_c = a_c + imp * 2.0_dp * d_y
             b_rhs = b_rhs + 2.0_dp * d_y * cfg%bc_top%T - exp_w * 2.0_dp * d_y * phi_c
          end if

          ! Sud
          if (j > 1 .or. .not. mesh%is_boundary_bottom) then
             a_c = a_c + imp * d_y
             a_s(i, j) = -imp * d_y
             b_rhs = b_rhs + exp_w * d_y * (phi(i, j-1) - phi_c)
          else if (cfg%bc_bottom%thermal_type == THERMAL_DIRICHLET) then
             a_c = a_c + imp * 2.0_dp * d_y
             b_rhs = b_rhs + 2.0_dp * d_y * cfg%bc_bottom%T - exp_w * 2.0_dp * d_y * phi_c
          end if

          a_p(i, j) = a_c
          rhs(i, j) = b_rhs
       end do
    end do

    call solve_5pt_bicgstab(mesh, a_p, a_w, a_e, a_s, a_n, rhs, sol)

    phi(1:nx, 1:ny) = sol(1:nx, 1:ny)
    call exchange_halos_scalar(phi, mesh)
    call vsm_apply_scalar_bc(mesh, cfg, phi)

    deallocate(a_p, a_w, a_e, a_s, a_n, rhs, sol)
  end subroutine vsm_solve_diffusion

  !=============================================================================
  ! Solveurs eulériens de comparaison (EULERIAN_TVD & EULERIAN_UPWIND)
  !=============================================================================
  subroutine vsm_solve_eulerian_ade(mesh, cfg, fields, gamma, dt, scheme, phi)
    type(mesh_2d_t),     intent(in)    :: mesh
    type(config_t),      intent(in)    :: cfg
    type(flow_fields_t), intent(in)    :: fields
    real(dp),            intent(in)    :: gamma, dt
    character(len=*),    intent(in)    :: scheme
    real(dp),            intent(inout) :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, i, j, n_sub, sub
    real(dp) :: dx, dy, dvol, loc_cfl, glob_cfl, dt_sub
    real(dp) :: u_e, u_w, v_n, v_s, d_x, d_y, f_e, f_w, f_n, f_s, a_c
    real(dp), allocatable :: k1(:, :), k2(:, :), phi_tmp(:, :)
    real(dp), allocatable :: a_p(:, :), a_w(:, :), a_e(:, :), a_s(:, :), a_n(:, :), rhs(:, :), sol(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy

    call exchange_halos_scalar(phi, mesh)
    call vsm_apply_scalar_bc(mesh, cfg, phi)

    if (trim(scheme) == "EULERIAN_TVD") then
       loc_cfl = 0.0_dp
       do j = 1, ny
          do i = 1, nx + 1
             loc_cfl = max(loc_cfl, abs(fields%u(i, j)) * dt / dx)
          end do
       end do
       do j = 1, ny + 1
          do i = 1, nx
             loc_cfl = max(loc_cfl, abs(fields%v(i, j)) * dt / dy)
          end do
       end do
       glob_cfl = global_max(mesh, loc_cfl)
       n_sub = max(1, ceiling(glob_cfl / 0.4_dp))
       dt_sub = dt / real(n_sub, dp)

       allocate(k1(0:nx+1, 0:ny+1), k2(0:nx+1, 0:ny+1), phi_tmp(0:nx+1, 0:ny+1))
       do sub = 1, n_sub
          call compute_tvd_div_flux(phi, k1)
          phi_tmp = 0.0_dp
          phi_tmp(1:nx, 1:ny) = phi(1:nx, 1:ny) - dt_sub * k1(1:nx, 1:ny)
          call compute_tvd_div_flux(phi_tmp, k2)
          phi(1:nx, 1:ny) = phi(1:nx, 1:ny) - 0.5_dp * dt_sub * (k1(1:nx, 1:ny) + k2(1:nx, 1:ny))
       end do
       deallocate(k1, k2, phi_tmp)

       call vsm_solve_diffusion(mesh, cfg, gamma, dt, 0.5_dp, phi)
       return
    end if

    ! EULERIAN_UPWIND implicite
    dvol = dx * dy
    d_x = gamma * dy / dx
    d_y = gamma * dx / dy

    allocate(a_p(nx, ny), a_w(nx, ny), a_e(nx, ny), a_s(nx, ny), a_n(nx, ny), rhs(nx, ny), sol(nx, ny))
    a_w = 0.0_dp; a_e = 0.0_dp; a_s = 0.0_dp; a_n = 0.0_dp

    do j = 1, ny
       do i = 1, nx
          sol(i, j) = phi(i, j)
          a_c = dvol / dt
          rhs(i, j) = a_c * phi(i, j)

          u_e = fields%u(i+1, j); u_w = fields%u(i, j)
          v_n = fields%v(i, j+1); v_s = fields%v(i, j)
          f_e = u_e * dy; f_w = u_w * dy
          f_n = v_n * dx; f_s = v_s * dx

          ! Est
          if (i < nx .or. .not. mesh%is_boundary_right) then
             a_c = a_c + max(f_e, 0.0_dp) + d_x
             a_e(i, j) = min(f_e, 0.0_dp) - d_x
          else if (cfg%bc_right%thermal_type == THERMAL_DIRICHLET) then
             a_c = a_c + 2.0_dp * d_x
             rhs(i, j) = rhs(i, j) + (2.0_dp * d_x - f_e) * cfg%bc_right%T
          else
             a_c = a_c + f_e
          end if

          ! Ouest
          if (i > 1 .or. .not. mesh%is_boundary_left) then
             a_c = a_c + max(-f_w, 0.0_dp) + d_x
             a_w(i, j) = -max(f_w, 0.0_dp) - d_x
          else if (cfg%bc_left%thermal_type == THERMAL_DIRICHLET) then
             a_c = a_c + 2.0_dp * d_x
             rhs(i, j) = rhs(i, j) + (2.0_dp * d_x + f_w) * cfg%bc_left%T
          else
             a_c = a_c - f_w
          end if

          ! Nord
          if (j < ny .or. .not. mesh%is_boundary_top) then
             a_c = a_c + max(f_n, 0.0_dp) + d_y
             a_n(i, j) = min(f_n, 0.0_dp) - d_y
          else if (cfg%bc_top%thermal_type == THERMAL_DIRICHLET) then
             a_c = a_c + 2.0_dp * d_y
             rhs(i, j) = rhs(i, j) + (2.0_dp * d_y - f_n) * cfg%bc_top%T
          else
             a_c = a_c + f_n
          end if

          ! Sud
          if (j > 1 .or. .not. mesh%is_boundary_bottom) then
             a_c = a_c + max(-f_s, 0.0_dp) + d_y
             a_s(i, j) = -max(f_s, 0.0_dp) - d_y
          else if (cfg%bc_bottom%thermal_type == THERMAL_DIRICHLET) then
             a_c = a_c + 2.0_dp * d_y
             rhs(i, j) = rhs(i, j) + (2.0_dp * d_y + f_s) * cfg%bc_bottom%T
          else
             a_c = a_c - f_s
          end if

          a_p(i, j) = a_c
       end do
    end do

    call solve_5pt_bicgstab(mesh, a_p, a_w, a_e, a_s, a_n, rhs, sol)
    phi(1:nx, 1:ny) = sol(1:nx, 1:ny)
    call exchange_halos_scalar(phi, mesh)
    call vsm_apply_scalar_bc(mesh, cfg, phi)

    deallocate(a_p, a_w, a_e, a_s, a_n, rhs, sol)

  contains

    subroutine compute_tvd_div_flux(state, div_flux)
      real(dp), intent(inout) :: state(0:nx+1, 0:ny+1)
      real(dp), intent(out)   :: div_flux(0:nx+1, 0:ny+1)
      integer  :: ii, jj
      real(dp) :: u_f, v_f, phi_f, flux, p_uu, p_u, p_d
      real(dp) :: phi_L_pos(0:ny+1), phi_L_neg(0:ny+1), phi_R_pos(0:ny+1), phi_R_neg(0:ny+1)
      real(dp) :: phi_B_pos(0:nx+1), phi_B_neg(0:nx+1), phi_T_pos(0:nx+1), phi_T_neg(0:nx+1)

      call exchange_halos_scalar(state, mesh)
      call vsm_apply_scalar_bc(mesh, cfg, state)
      div_flux = 0.0_dp
      call exchange_tvd_mpi_face_values(mesh, state, fields%u, fields%v, &
                                        phi_L_pos, phi_L_neg, phi_R_pos, phi_R_neg, &
                                        phi_B_pos, phi_B_neg, phi_T_pos, phi_T_neg)

      do jj = 1, ny
         do ii = 1, nx + 1
            u_f = fields%u(ii, jj)
            if (ii == 1 .and. mesh%is_boundary_left) then
               phi_f = merge(cfg%bc_left%T, state(1, jj), cfg%bc_left%thermal_type == THERMAL_DIRICHLET)
            else if (ii == nx + 1 .and. mesh%is_boundary_right) then
               phi_f = merge(cfg%bc_right%T, state(nx, jj), cfg%bc_right%thermal_type == THERMAL_DIRICHLET)
            else if (mesh%px > 1 .and. ii == 1 .and. .not. mesh%is_boundary_left) then
               phi_f = merge(phi_L_pos(jj), phi_L_neg(jj), u_f >= 0.0_dp)
            else if (mesh%px > 1 .and. ii == nx + 1 .and. .not. mesh%is_boundary_right) then
               phi_f = merge(phi_R_pos(jj), phi_R_neg(jj), u_f >= 0.0_dp)
            else
               p_u = state(ii - 1, jj)
               p_d = state(ii, jj)
               if (u_f >= 0.0_dp) then
                  p_uu = state(max(0, ii - 2), jj)
               else
                  p_uu = state(min(nx + 1, ii + 1), jj)
               end if
               phi_f = tvd_face_value(p_uu, p_u, p_d, u_f)
            end if
            flux = u_f * phi_f / dx
            if (ii <= nx) div_flux(ii, jj)     = div_flux(ii, jj)     - flux
            if (ii >= 2)  div_flux(ii - 1, jj) = div_flux(ii - 1, jj) + flux
         end do
      end do

      do jj = 1, ny + 1
         do ii = 1, nx
            v_f = fields%v(ii, jj)
            if (jj == 1 .and. mesh%is_boundary_bottom) then
               phi_f = merge(cfg%bc_bottom%T, state(ii, 1), cfg%bc_bottom%thermal_type == THERMAL_DIRICHLET)
            else if (jj == ny + 1 .and. mesh%is_boundary_top) then
               phi_f = merge(cfg%bc_top%T, state(ii, ny), cfg%bc_top%thermal_type == THERMAL_DIRICHLET)
            else if (mesh%py > 1 .and. jj == 1 .and. .not. mesh%is_boundary_bottom) then
               phi_f = merge(phi_B_pos(ii), phi_B_neg(ii), v_f >= 0.0_dp)
            else if (mesh%py > 1 .and. jj == ny + 1 .and. .not. mesh%is_boundary_top) then
               phi_f = merge(phi_T_pos(ii), phi_T_neg(ii), v_f >= 0.0_dp)
            else
               p_u = state(ii, jj - 1)
               p_d = state(ii, jj)
               if (v_f >= 0.0_dp) then
                  p_uu = state(ii, max(0, jj - 2))
               else
                  p_uu = state(ii, min(ny + 1, jj + 1))
               end if
               phi_f = tvd_face_value(p_uu, p_u, p_d, v_f)
            end if
            flux = v_f * phi_f / dy
            if (jj <= ny) div_flux(ii, jj)     = div_flux(ii, jj)     - flux
            if (jj >= 2)  div_flux(ii, jj - 1) = div_flux(ii, jj - 1) + flux
         end do
      end do
    end subroutine compute_tvd_div_flux

  end subroutine vsm_solve_eulerian_ade

  !=============================================================================
  ! Mise à jour FLIP (incrément diffusif)
  !=============================================================================
  subroutine vsm_update_particles_flip(solver, mesh, phi_star, phi_np1)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    real(dp),                  intent(in)    :: phi_star(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: phi_np1(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer :: p, nx, ny, i, j
    real(dp) :: loc_min
    logical :: non_neg
    real(dp), allocatable :: delta_phi(:, :)

    if (allocated(solver%last_num_acc) .and. allocated(solver%last_den_acc) .and. &
        allocated(solver%last_vol_p2g) .and. allocated(solver%last_active_mask)) then
       nx = mesh%nx_local
       ny = mesh%ny_local
       loc_min = 0.0_dp
       do j = 1, ny
          do i = 1, nx
             loc_min = min(loc_min, phi_star(i, j))
          end do
       end do
       non_neg = (-global_max(mesh, -loc_min) >= -1.0e-14_dp)
       call apply_conservative_overlap_flip(mesh, solver, solver%last_active_mask, .false., .true., non_neg, &
                                            solver%last_num_acc, solver%last_den_acc, solver%last_vol_p2g, &
                                            phi_star, phi_np1)
       return
    end if

    allocate(delta_phi(0:mesh%nx_local+1, 0:mesh%ny_local+1))
    delta_phi = phi_np1 - phi_star

    do p = 1, solver%count
       if (.not. solver%particles(p)%active) cycle
       solver%particles(p)%phi = solver%particles(p)%phi + &
            scalar_cell_bilinear(mesh, delta_phi, solver%particles(p)%x, solver%particles(p)%y)
    end do
    deallocate(delta_phi)
  end subroutine vsm_update_particles_flip

  !=============================================================================
  ! Élagage & ré-ensemencement structuré par sous-quadrants 2x2 (ou CELL_R1_R2)
  !=============================================================================
  function vsm_prune_and_reseed(solver, mesh, vsm_cfg, phi_grid) result(ops)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    type(vsm_config_t),        intent(in)    :: vsm_cfg
    real(dp),                  intent(in)    :: phi_grid(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    integer(8) :: ops

    integer  :: nx, ny, ppd, i, j, ci, cj, p, q, target_c, max_q, missing, kx, ky
    integer  :: di, dj, a, b, best_pos, best_a, best_b, ql_len, pos_idx, qq, d_q, d_pos, total_c
    real(dp) :: dx, dy, xc, yc, wx, wy, wx_def, wy_def, xp, yp, ph
    real(dp) :: p_min, p_max, v_loc, dsum, best_dist, ddx, ddy, d2, best_d2
    real(dp) :: wa, wb, w_sum, side, sx, sy, x_new, y_new, max_w, wp_d, min_d2
    logical  :: computed_bounds
    integer(8) :: idx_p

    integer, allocatable :: cell_head(:, :), cell_count(:, :), next_in_cell(:)
    integer, allocatable :: list_idx(:), q_idx(:, :), q_cnt(:)

    if (trim(vsm_cfg%reseeding_mode) == "NONE" .or. trim(vsm_cfg%reseeding_mode) == "none") then
       solver%last_reseeding_ops = 0
       ops = 0
       return
    end if

    nx = mesh%nx_local
    ny = mesh%ny_local
    ppd = max(1, vsm_cfg%ppdpc)
    dx = mesh%dx
    dy = mesh%dy
    ops = 0

    allocate(cell_head(nx, ny), cell_count(nx, ny))
    allocate(next_in_cell(max(1, solver%count)))
    cell_head = 0
    cell_count = 0
    next_in_cell = 0

    do p = 1, solver%count
       if (.not. solver%particles(p)%active) cycle
       ci = max(1, min(nx, solver%particles(p)%i_cell))
       cj = max(1, min(ny, solver%particles(p)%j_cell))
       next_in_cell(p) = cell_head(ci, cj)
       cell_head(ci, cj) = p
       cell_count(ci, cj) = cell_count(ci, cj) + 1
    end do

    if (trim(vsm_cfg%reseeding_mode) == "CELL_R1_R2") then
       target_c = ppd * ppd
       wx = dx / real(ppd, dp)
       wy = dy / real(ppd, dp)
       allocate(list_idx(max(64, maxval(cell_count) + 8)))

       do j = 1, ny
          do i = 1, nx
             ql_len = 0
             p = cell_head(i, j)
             do while (p > 0)
                ql_len = ql_len + 1
                if (ql_len > size(list_idx)) then
                   block
                     integer, allocatable :: tmp(:)
                     allocate(tmp(2 * size(list_idx)))
                     tmp(1:ql_len-1) = list_idx(1:ql_len-1)
                     call move_alloc(tmp, list_idx)
                   end block
                end if
                list_idx(ql_len) = p
                p = next_in_cell(p)
             end do

             ! (R1) Suppression si Mc > P^2
             do while (ql_len > target_c)
                best_pos = 1
                best_dist = huge(1.0_dp)
                do a = 1, ql_len
                   dsum = 0.0_dp
                   do b = 1, ql_len
                      if (a == b) cycle
                      ddx = solver%particles(list_idx(a))%x - solver%particles(list_idx(b))%x
                      ddy = solver%particles(list_idx(a))%y - solver%particles(list_idx(b))%y
                      dsum = dsum + ddx * ddx + ddy * ddy
                   end do
                   if (dsum < best_dist) then
                      best_dist = dsum
                      best_pos = a
                   end if
                end do
                solver%particles(list_idx(best_pos))%active = .false.
                best_b = merge(2, 1, best_pos == 1)
                min_d2 = huge(1.0_dp)
                do b = 1, ql_len
                   if (b == best_pos) cycle
                   ddx = solver%particles(list_idx(best_pos))%x - solver%particles(list_idx(b))%x
                   ddy = solver%particles(list_idx(best_pos))%y - solver%particles(list_idx(b))%y
                   d2 = ddx * ddx + ddy * ddy
                   if (d2 < min_d2) then
                      min_d2 = d2; best_b = b
                   end if
                end do
                a = list_idx(best_pos); b = list_idx(best_b)
                wa = solver%particles(a)%wx * solver%particles(a)%wy
                wb = solver%particles(b)%wx * solver%particles(b)%wy
                w_sum = wa + wb
                if (w_sum > 1.0e-30_dp) then
                   solver%particles(a)%x = max(x_face(mesh, i), min(x_face(mesh, i+1), &
                        (wa * solver%particles(a)%x + wb * solver%particles(b)%x) / w_sum))
                   solver%particles(a)%y = max(y_face(mesh, j), min(y_face(mesh, j+1), &
                        (wa * solver%particles(a)%y + wb * solver%particles(b)%y) / w_sum))
                   solver%particles(a)%phi = (wa * solver%particles(a)%phi + wb * solver%particles(b)%phi) / w_sum
                   side = sqrt(w_sum)
                   solver%particles(a)%wx = side
                   solver%particles(a)%wy = side
                   solver%particles(a)%active = .true.
                end if
                solver%particles(b)%active = .false.
                list_idx(best_b) = list_idx(ql_len)
                ql_len = ql_len - 1
                ops = ops + 1
             end do

             ! (R2) Division conservative si Mc < P^2 et donneurs disponibles
             missing = target_c - ql_len
             if (missing > 0 .and. ql_len >= 2) then
                call ensure_vsm_capacity(solver, solver%count + missing + 16)
                do idx_p = 0, missing - 1
                   d_pos = 1; max_w = -1.0_dp
                   do a = 1, ql_len
                      wp_d = solver%particles(list_idx(a))%wx * solver%particles(list_idx(a))%wy
                      if (wp_d > max_w) then
                         max_w = wp_d; d_pos = a
                      end if
                   end do
                   if (max_w <= 1.0e-30_dp) exit
                   a = list_idx(d_pos)
                   solver%particles(a)%wx = solver%particles(a)%wx * sqrt(0.5_dp)
                   solver%particles(a)%wy = solver%particles(a)%wy * sqrt(0.5_dp)
                   kx = int(mod(idx_p, int(ppd, 8)))
                   ky = int(mod(idx_p / int(ppd, 8), int(ppd, 8)))
                   xp = x_face(mesh, i) + (real(kx, dp) + 0.5_dp) * wx
                   yp = y_face(mesh, j) + (real(ky, dp) + 0.5_dp) * wy
                   solver%count = solver%count + 1
                   solver%particles(solver%count) = vsm_particle_t( &
                        xp, yp, solver%particles(a)%phi, solver%particles(a)%wx, solver%particles(a)%wy, i, j, .true.)
                   ops = ops + 1
                end do
             end if
          end do
       end do
       deallocate(list_idx)
    else
       ! Mode SUBQUADRANT_2X2 : élagage conservatif itératif par paire la plus proche + ré-ensemencement structuré
       max_q = max(1, vsm_cfg%max_per_quadrant)
       wx_def = min(0.5_dp * dx, dx / real(ppd, dp))
       wy_def = min(0.5_dp * dy, dy / real(ppd, dp))
       allocate(q_idx(max(32, maxval(cell_count) + 8), 4), q_cnt(4))

       do j = 1, ny
          yc = y_center(mesh, j)
          do i = 1, nx
             xc = x_center(mesh, i)
             q_cnt = 0
             p = cell_head(i, j)
             do while (p > 0)
                q = 1 + merge(1, 0, solver%particles(p)%x >= xc) + merge(2, 0, solver%particles(p)%y >= yc)
                q_cnt(q) = q_cnt(q) + 1
                if (q_cnt(q) > size(q_idx, 1)) then
                   block
                     integer, allocatable :: tmp(:, :)
                     allocate(tmp(2 * size(q_idx, 1), 4))
                     tmp(1:size(q_idx, 1), :) = q_idx
                     call move_alloc(tmp, q_idx)
                   end block
                end if
                q_idx(q_cnt(q), q) = p
                p = next_in_cell(p)
             end do

             computed_bounds = .false.
             p_min = huge(1.0_dp); p_max = -huge(1.0_dp)

             do q = 1, 4
                if (q_cnt(q) > max_q) then
                   do while (q_cnt(q) > max_q .and. q_cnt(q) >= 2)
                      best_a = 1; best_b = 2
                      best_d2 = huge(1.0_dp)
                      do a = 1, q_cnt(q)
                         do b = a + 1, q_cnt(q)
                            ddx = solver%particles(q_idx(a, q))%x - solver%particles(q_idx(b, q))%x
                            ddy = solver%particles(q_idx(a, q))%y - solver%particles(q_idx(b, q))%y
                            d2 = ddx * ddx + ddy * ddy
                            if (d2 < best_d2) then
                               best_d2 = d2
                               best_a = a
                               best_b = b
                            end if
                         end do
                      end do
                      a = q_idx(best_a, q)
                      b = q_idx(best_b, q)
                      wa = solver%particles(a)%wx * solver%particles(a)%wy
                      wb = solver%particles(b)%wx * solver%particles(b)%wy
                      w_sum = wa + wb
                      if (w_sum > 1.0e-30_dp) then
                         solver%particles(a)%x = max(x_face(mesh, i), min(x_face(mesh, i+1), &
                              (wa * solver%particles(a)%x + wb * solver%particles(b)%x) / w_sum))
                         solver%particles(a)%y = max(y_face(mesh, j), min(y_face(mesh, j+1), &
                              (wa * solver%particles(a)%y + wb * solver%particles(b)%y) / w_sum))
                         solver%particles(a)%phi = (wa * solver%particles(a)%phi + wb * solver%particles(b)%phi) / w_sum
                         side = sqrt(w_sum)
                         solver%particles(a)%wx = side
                         solver%particles(a)%wy = side
                      end if
                      solver%particles(b)%active = .false.
                      q_idx(best_b, q) = q_idx(q_cnt(q), q)
                      q_cnt(q) = q_cnt(q) - 1
                      ops = ops + 1
                   end do
                else if (q_cnt(q) == 0) then
                   total_c = q_cnt(1) + q_cnt(2) + q_cnt(3) + q_cnt(4)
                   if (total_c >= 2) then
                      d_q = 1; d_pos = 1; max_w = -1.0_dp
                      do qq = 1, 4
                         if (q_cnt(qq) < 2) cycle
                         do a = 1, q_cnt(qq)
                            wp_d = solver%particles(q_idx(a, qq))%wx * solver%particles(q_idx(a, qq))%wy
                            if (wp_d > max_w) then
                               max_w = wp_d; d_q = qq; d_pos = a
                            end if
                         end do
                      end do
                      if (max_w > 1.0e-30_dp) then
                         a = q_idx(d_pos, d_q)
                         solver%particles(a)%wx = solver%particles(a)%wx * sqrt(0.5_dp)
                         solver%particles(a)%wy = solver%particles(a)%wy * sqrt(0.5_dp)
                         pos_idx = q - 1
                         sx = merge(0.25_dp, -0.25_dp, iand(pos_idx, 1) /= 0)
                         sy = merge(0.25_dp, -0.25_dp, iand(pos_idx, 2) /= 0)
                         x_new = xc + sx * dx
                         y_new = yc + sy * dy
                         call ensure_vsm_capacity(solver, solver%count + 16)
                         solver%count = solver%count + 1
                         solver%particles(solver%count) = vsm_particle_t( &
                              x_new, y_new, solver%particles(a)%phi, solver%particles(a)%wx, &
                              solver%particles(a)%wy, i, j, .true.)
                         q_cnt(q) = 1
                         if (size(q_idx, 1) >= 1) q_idx(1, q) = solver%count
                         ops = ops + 1
                      end if
                   end if
                end if
             end do
          end do
       end do
       deallocate(q_idx, q_cnt)
    end if

    call compact_active_particles(solver)
    deallocate(cell_head, cell_count, next_in_cell)
    solver%last_reseeding_ops = ops
  end function vsm_prune_and_reseed

  !=============================================================================
  ! Avancement complet d'un pas de temps VSM-CVI (SOS ou STRANG)
  !=============================================================================
  subroutine vsm_step(solver, mesh, vsm_cfg, cfg, u_n, v_n, u_np1, v_np1, gamma, dt, phi)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    type(vsm_config_t),        intent(in)    :: vsm_cfg
    type(config_t),            intent(in)    :: cfg
    real(dp),                  intent(in)    :: u_n(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: v_n(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: u_np1(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: v_np1(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: gamma, dt
    real(dp),                  intent(inout) :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    real(dp) :: theta
    integer(8) :: ops_dummy
    real(dp), allocatable :: phi_star(:, :)

    theta = merge(1.0_dp, 0.5_dp, trim(vsm_cfg%diffusion_time) == "IMPLICIT_EULER")
    allocate(phi_star(0:mesh%nx_local+1, 0:mesh%ny_local+1))

    if (trim(vsm_cfg%time_splitting) == "STRANG") then
       ops_dummy = vsm_prune_and_reseed(solver, mesh, vsm_cfg, phi)
       call vsm_advect_rk2(solver, mesh, vsm_cfg, cfg, u_n, v_n, u_np1, v_np1, 0.5_dp * dt)
       call vsm_migrate_mpi(solver, mesh, cfg)
       call vsm_project_to_grid(solver, mesh, cfg, phi, phi_star)

       phi = phi_star
       call vsm_solve_diffusion(mesh, cfg, gamma, dt, theta, phi)
       call vsm_update_particles_flip(solver, mesh, phi_star, phi)

       call vsm_advect_rk2(solver, mesh, vsm_cfg, cfg, u_n, v_n, u_np1, v_np1, 0.5_dp * dt)
       call vsm_migrate_mpi(solver, mesh, cfg)
       phi_star = phi
       call vsm_project_to_grid(solver, mesh, cfg, phi_star, phi)
    else
       ops_dummy = vsm_prune_and_reseed(solver, mesh, vsm_cfg, phi)
       call vsm_advect_rk2(solver, mesh, vsm_cfg, cfg, u_n, v_n, u_np1, v_np1, dt)
       call vsm_migrate_mpi(solver, mesh, cfg)
       call vsm_project_to_grid(solver, mesh, cfg, phi, phi_star)

       phi = phi_star
       call vsm_solve_diffusion(mesh, cfg, gamma, dt, theta, phi)
       call vsm_update_particles_flip(solver, mesh, phi_star, phi)
    end if

    deallocate(phi_star)
  end subroutine vsm_step

  !=============================================================================
  ! Export VTK PolyData (.vtk) des particules scalaires VSM actives
  !=============================================================================
  subroutine vsm_write_vtk(solver, mesh, output_dir, case_name, step)
    type(scalar_vsm_solver_t), intent(in) :: solver
    type(mesh_2d_t),           intent(in) :: mesh
    character(len=*),          intent(in) :: output_dir, case_name
    integer,                   intent(in) :: step

    character(len=512) :: fn
    character(len=16)  :: step_str
    integer :: p, n_act, u_vtk, io_stat, ierr

    if (mesh%rank == 0) then
       call execute_command_line("mkdir -p " // trim(output_dir), wait=.true.)
    end if
    call MPI_Barrier(mesh%comm, ierr)

    write(step_str, '(I6.6)') step
    write(fn, '(A,"/",A,"_vsm_p",I0,"_",A,".vtk")') trim(output_dir), trim(case_name), mesh%rank, trim(step_str)

    n_act = 0
    do p = 1, solver%count
       if (solver%particles(p)%active) n_act = n_act + 1
    end do

    open(newunit=u_vtk, file=trim(fn), status="replace", action="write", iostat=io_stat)
    if (io_stat /= 0) return

    write(u_vtk, '(A)') '# vtk DataFile Version 3.0'
    write(u_vtk, '(A)') 'COVOF2D VSM Scalar Particles'
    write(u_vtk, '(A)') 'ASCII'
    write(u_vtk, '(A)') 'DATASET POLYDATA'
    write(u_vtk, '(A,I0,A)') 'POINTS ', n_act, ' double'
    do p = 1, solver%count
       if (solver%particles(p)%active) then
          write(u_vtk, '(ES20.12," ",ES20.12," 0.0")') solver%particles(p)%x, solver%particles(p)%y
       end if
    end do
    write(u_vtk, '(A,I0)') 'POINT_DATA ', n_act
    write(u_vtk, '(A)') 'SCALARS Phi double 1'
    write(u_vtk, '(A)') 'LOOKUP_TABLE default'
    do p = 1, solver%count
       if (solver%particles(p)%active) then
          write(u_vtk, '(ES20.12)') solver%particles(p)%phi
       end if
    end do
    close(u_vtk)
  end subroutine vsm_write_vtk

  !=============================================================================
  ! Extensions Palier P2 : Couplage Navier-Stokes + VOF + Brinkman + Sources
  !=============================================================================

  pure function vsm_eval_boundary_scalar(bcs, coord) result(val)
    type(bc_t), intent(in) :: bcs
    real(dp),   intent(in) :: coord
    real(dp) :: val
    real(dp) :: hw, sig, d

    if (bcs%phi_type /= BC_DIRICHLET) then
       val = 0.0_dp
       return
    end if
    if (trim(bcs%phi_profile) == "JET_INLET") then
       hw = merge(0.5_dp * bcs%phi_width, 0.05_dp, bcs%phi_width > 0.0_dp)
       val = merge(bcs%phi_val, 0.0_dp, abs(coord - bcs%phi_center) <= hw)
    else if (trim(bcs%phi_profile) == "GAUSSIAN") then
       sig = max(1.0e-6_dp, merge(0.5_dp * bcs%phi_width, 0.05_dp, bcs%phi_width > 0.0_dp))
       d = (coord - bcs%phi_center) / sig
       val = bcs%phi_val * exp(-0.5_dp * d * d)
    else
       val = bcs%phi_val
    end if
  end function vsm_eval_boundary_scalar

  pure function vsm_eval_volumetric_sources(s_cfg, x, y, t_cur) result(total)
    type(scalar_transport_config_t), intent(in) :: s_cfg
    real(dp),                        intent(in) :: x, y, t_cur
    real(dp) :: total
    integer  :: ks
    real(dp) :: dxp, dyp, s2

    total = 0.0_dp
    if (.not. allocated(s_cfg%sources)) return
    do ks = 1, size(s_cfg%sources)
       if (t_cur < s_cfg%sources(ks)%t_start - 1.0e-12_dp .or. &
           t_cur > s_cfg%sources(ks)%t_end + 1.0e-12_dp) cycle
       if (trim(s_cfg%sources(ks)%stype) == "BOX") then
          if (x >= s_cfg%sources(ks)%x0 .and. x <= s_cfg%sources(ks)%x1 .and. &
              y >= s_cfg%sources(ks)%y0 .and. y <= s_cfg%sources(ks)%y1) then
             total = total + s_cfg%sources(ks)%rate
          end if
       else if (trim(s_cfg%sources(ks)%stype) == "DISK") then
          dxp = x - s_cfg%sources(ks)%xc
          dyp = y - s_cfg%sources(ks)%yc
          if (dxp * dxp + dyp * dyp <= s_cfg%sources(ks)%radius * s_cfg%sources(ks)%radius) then
             total = total + s_cfg%sources(ks)%rate
          end if
       else if (trim(s_cfg%sources(ks)%stype) == "GAUSSIAN") then
          dxp = x - s_cfg%sources(ks)%xc
          dyp = y - s_cfg%sources(ks)%yc
          s2 = max(1.0e-12_dp, s_cfg%sources(ks)%radius * s_cfg%sources(ks)%radius)
          total = total + s_cfg%sources(ks)%rate * exp(-0.5_dp * (dxp * dxp + dyp * dyp) / s2)
       end if
    end do
  end function vsm_eval_volumetric_sources

  subroutine vsm_apply_scalar_bc_cfg(mesh, cfg, phi)
    type(mesh_2d_t), intent(in)    :: mesh
    type(config_t),  intent(in)    :: cfg
    real(dp),        intent(inout) :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer :: nx, ny, i, j

    nx = mesh%nx_local
    ny = mesh%ny_local

    if (cfg%bc_left%phi_type == BC_PERIODIC .and. mesh%px == 1) then
       phi(0, 1:ny)    = phi(nx, 1:ny)
       phi(nx+1, 1:ny) = phi(1, 1:ny)
    end if
    if (cfg%bc_bottom%phi_type == BC_PERIODIC .and. mesh%py == 1) then
       phi(1:nx, 0)    = phi(1:nx, ny)
       phi(1:nx, ny+1) = phi(1:nx, 1)
    end if

    if (mesh%is_boundary_left) then
       do j = 1, ny
          if (cfg%bc_left%phi_type == BC_DIRICHLET) then
             phi(0, j) = 2.0_dp * vsm_eval_boundary_scalar(cfg%bc_left, y_center(mesh, j)) - phi(1, j)
          else
             phi(0, j) = phi(1, j)
          end if
       end do
    end if
    if (mesh%is_boundary_right) then
       do j = 1, ny
          if (cfg%bc_right%phi_type == BC_DIRICHLET) then
             phi(nx+1, j) = 2.0_dp * vsm_eval_boundary_scalar(cfg%bc_right, y_center(mesh, j)) - phi(nx, j)
          else
             phi(nx+1, j) = phi(nx, j)
          end if
       end do
    end if
    if (mesh%is_boundary_bottom) then
       do i = 1, nx
          if (cfg%bc_bottom%phi_type == BC_DIRICHLET) then
             phi(i, 0) = 2.0_dp * vsm_eval_boundary_scalar(cfg%bc_bottom, x_center(mesh, i)) - phi(i, 1)
          else
             phi(i, 0) = phi(i, 1)
          end if
       end do
    end if
    if (mesh%is_boundary_top) then
       do i = 1, nx
          if (cfg%bc_top%phi_type == BC_DIRICHLET) then
             phi(i, ny+1) = 2.0_dp * vsm_eval_boundary_scalar(cfg%bc_top, x_center(mesh, i)) - phi(i, ny)
          else
             phi(i, ny+1) = phi(i, ny)
          end if
       end do
    end if

    if (mesh%is_boundary_left  .and. mesh%is_boundary_bottom) phi(0, 0)       = 0.5_dp * (phi(1, 0) + phi(0, 1))
    if (mesh%is_boundary_right .and. mesh%is_boundary_bottom) phi(nx+1, 0)    = 0.5_dp * (phi(nx, 0) + phi(nx+1, 1))
    if (mesh%is_boundary_left  .and. mesh%is_boundary_top)    phi(0, ny+1)    = 0.5_dp * (phi(1, ny+1) + phi(0, ny))
    if (mesh%is_boundary_right .and. mesh%is_boundary_top)    phi(nx+1, ny+1) = 0.5_dp * (phi(nx, ny+1) + phi(nx+1, ny))
  end subroutine vsm_apply_scalar_bc_cfg

  subroutine vsm_compute_active_mask(mesh, fields, s_cfg, enable_two_phase, active_mask, bio_cfg)
    type(mesh_2d_t),                 intent(in)  :: mesh
    type(flow_fields_t),             intent(in)  :: fields
    type(scalar_transport_config_t), intent(in)  :: s_cfg
    logical,                         intent(in)  :: enable_two_phase
    integer,                         intent(out) :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(biofilm_config_t), optional, intent(in) :: bio_cfg

    integer  :: nx, ny, i, j
    logical  :: ok, exclude_biofilm
    real(dp), allocatable :: mask_d(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    allocate(mask_d(0:nx+1, 0:ny+1))
    mask_d = 1.0_dp
    exclude_biofilm = .false.
    if (present(bio_cfg)) then
       exclude_biofilm = (bio_cfg%enabled .and. (.not. bio_cfg%allow_scalar_inside) .and. allocated(fields%B))
    end if

    do j = 0, ny + 1
       do i = 0, nx + 1
          ok = .true.
          if (s_cfg%mask_obstacles .and. allocated(fields%solid_mask)) then
             if (fields%solid_mask(i, j) /= 0) ok = .false.
          end if
          if (ok .and. exclude_biofilm) then
             if (fields%B(i, j) > 1.0e-6_dp) ok = .false.
          end if
          if (ok .and. enable_two_phase .and. s_cfg%phase_confined) then
             if (fields%C(i, j) < s_cfg%water_threshold) ok = .false.
          end if
          mask_d(i, j) = merge(1.0_dp, 0.0_dp, ok)
       end do
    end do

    call exchange_halos_scalar(mask_d, mesh)
    do j = 0, ny + 1
       do i = 0, nx + 1
          active_mask(i, j) = merge(1, 0, mask_d(i, j) > 0.5_dp)
       end do
    end do
    deallocate(mask_d)
  end subroutine vsm_compute_active_mask

  subroutine vsm_build_effective_diffusivity(mesh, gamma_mol, sc_t, fields, gamma_eff, use_turb_in, bio_cfg)
    type(mesh_2d_t),                  intent(in)  :: mesh
    real(dp),                         intent(in)  :: gamma_mol, sc_t
    type(flow_fields_t),              intent(in)  :: fields
    real(dp),                         intent(out) :: gamma_eff(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    logical,                optional, intent(in)  :: use_turb_in
    type(biofilm_config_t), optional, intent(in)  :: bio_cfg

    integer  :: nx, ny, i, j
    real(dp) :: g_base, g_mol_loc, g_turb_loc, inv_sct, rho_c, mt_c
    logical  :: turb_on, bio_on

    nx = mesh%nx_local
    ny = mesh%ny_local
    g_base = max(0.0_dp, gamma_mol)
    inv_sct = 1.0_dp / max(1.0e-6_dp, sc_t)
    turb_on = allocated(fields%mu_t)
    if (present(use_turb_in)) turb_on = (use_turb_in .and. allocated(fields%mu_t))
    bio_on = .false.
    if (present(bio_cfg)) then
       bio_on = (bio_cfg%enabled .and. allocated(fields%B) .and. allocated(fields%eps_f))
    end if
    gamma_eff = g_base

    if (turb_on .or. bio_on) then
       do j = 0, ny + 1
          do i = 0, nx + 1
             g_mol_loc = g_base
             if (bio_on) then
                g_mol_loc = g_mol_loc * biofilm_diffusivity_factor(fields%B(i, j), fields%eps_f(i, j), bio_cfg)
             end if
             g_turb_loc = 0.0_dp
             if (turb_on) then
                rho_c = merge(max(1.0e-12_dp, fields%rho(i, j)), 1.0_dp, allocated(fields%rho))
                mt_c  = max(0.0_dp, fields%mu_t(i, j))
                g_turb_loc = mt_c * inv_sct / rho_c
             end if
             gamma_eff(i, j) = g_mol_loc + g_turb_loc
          end do
       end do
    end if
    call exchange_halos_scalar(gamma_eff, mesh)
    if (mesh%is_boundary_left)   gamma_eff(0, :)    = gamma_eff(1, :)
    if (mesh%is_boundary_right)  gamma_eff(nx+1, :) = gamma_eff(nx, :)
    if (mesh%is_boundary_bottom) gamma_eff(:, 0)    = gamma_eff(:, 1)
    if (mesh%is_boundary_top)    gamma_eff(:, ny+1) = gamma_eff(:, ny)
  end subroutine vsm_build_effective_diffusivity

  pure function compute_bed_shear_stress(mesh, fields, cfg_s, i, j, is_obs_top, &
                                         turb_enabled, wall_stress_model, bed_Cd, u_star, roughness_ks) result(tau_b)
    type(mesh_2d_t),     intent(in) :: mesh
    type(flow_fields_t), intent(in) :: fields
    type(config_t),      intent(in) :: cfg_s
    integer,             intent(in) :: i, j
    logical,             intent(in) :: is_obs_top, turb_enabled
    character(len=*),    intent(in) :: wall_stress_model
    real(dp),            intent(in) :: bed_Cd, u_star, roughness_ks
    real(dp) :: tau_b, dy, u_c, du, rho_c, cd_eff, mu_w

    dy = mesh%dy
    u_c = 0.5_dp * (fields%u(i, j) + fields%u(i + 1, j))
    if (is_obs_top) then
       du = abs(u_c)
    else if (cfg_s%bc_bottom%btype == BC_DIRICHLET) then
       du = abs(u_c - cfg_s%bc_bottom%u)
    else
       tau_b = 0.0_dp
       return
    end if

    if (turb_enabled) then
       rho_c = merge(max(1.0e-12_dp, fields%rho(i, j)), 1.0_dp, allocated(fields%rho))
       if (trim(wall_stress_model) == "QUADRATIC_CD") then
          tau_b = rho_c * max(0.0_dp, bed_Cd) * du * du
          return
       else if (trim(wall_stress_model) == "LOG_LAW") then
          if (roughness_ks > 0.0_dp) then
             tau_b = rho_c * nikuradse_log_coeff(dy, roughness_ks) * du * du
          else if (u_star > 0.0_dp) then
             tau_b = rho_c * u_star * u_star
          else
             cd_eff = max(1.0e-5_dp, bed_Cd)
             tau_b = rho_c * cd_eff * du * du
          end if
          return
       end if
    end if

    mu_w = max(1.0e-12_dp, fields%mu(i, j))
    tau_b = mu_w * du / (0.5_dp * dy)
  end function compute_bed_shear_stress

  pure function face_harmonic_gamma(gamma_mol, var_g, g1, g2) result(gf)
    real(dp), intent(in) :: gamma_mol, g1, g2
    logical,  intent(in) :: var_g
    real(dp) :: gf, den
    if (.not. var_g) then
       gf = gamma_mol
       return
    end if
    den = g1 + g2
    gf = merge(2.0_dp * g1 * g2 / den, 0.0_dp, den > 1.0e-30_dp)
  end function face_harmonic_gamma

  subroutine vsm_solve_diffusion_coupled(mesh, cfg, s_cfg, active_mask, t_mid, dt, theta, phi, gamma_field, bio_cfg, B_field)
    type(mesh_2d_t),                 intent(in)    :: mesh
    type(config_t),                  intent(in)    :: cfg
    type(scalar_transport_config_t), intent(in)    :: s_cfg
    integer,                         intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                        intent(in)    :: t_mid, dt, theta
    real(dp),                        intent(inout) :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), optional,              intent(in)    :: gamma_field(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(biofilm_config_t), optional,intent(in)    :: bio_cfg
    real(dp), optional,              intent(in)    :: B_field(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, i, j
    real(dp) :: dx, dy, dvol, gamma, d_x_const, d_y_const, imp, exp_w, phi_c, a_c, b_rhs, xc, yc, pb
    real(dp) :: d_x_e, d_x_w, d_y_n, d_y_s, d_xb, d_yb, g_c
    logical  :: var_g, bio_react
    real(dp), allocatable :: a_p(:, :), a_w(:, :), a_e(:, :), a_s(:, :), a_n(:, :), rhs(:, :), sol(:, :)

    call vsm_apply_scalar_bc_cfg(mesh, cfg, phi)
    call exchange_halos_scalar(phi, mesh)
    call vsm_apply_scalar_bc_cfg(mesh, cfg, phi)
    if (dt <= 0.0_dp) return

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy
    dvol = dx * dy
    gamma = max(0.0_dp, s_cfg%diffusivity)
    d_x_const = gamma * dy / dx
    d_y_const = gamma * dx / dy
    var_g = present(gamma_field)
    imp = max(0.0_dp, min(1.0_dp, theta))
    exp_w = 1.0_dp - imp
    bio_react = .false.
    if (present(bio_cfg) .and. present(B_field)) then
       bio_react = (bio_cfg%enabled .and. bio_cfg%reaction_enabled)
    end if

    allocate(a_p(nx, ny), a_w(nx, ny), a_e(nx, ny), a_s(nx, ny), a_n(nx, ny), rhs(nx, ny), sol(nx, ny))
    a_w = 0.0_dp; a_e = 0.0_dp; a_s = 0.0_dp; a_n = 0.0_dp

    do j = 1, ny
       yc = y_center(mesh, j)
       do i = 1, nx
          xc = x_center(mesh, i)
          if (active_mask(i, j) == 0) then
             a_p(i, j) = dvol / dt
             rhs(i, j) = 0.0_dp
             sol(i, j) = 0.0_dp
             cycle
          end if

          phi_c = phi(i, j)
          sol(i, j) = phi_c
          a_c = dvol / dt
          if (bio_react) then
             a_c = a_c + dvol * monod_consumption_coeff(phi_c, B_field(i, j), bio_cfg)
          end if
          b_rhs = (dvol / dt) * phi_c + dvol * vsm_eval_volumetric_sources(s_cfg, xc, yc, t_mid)
          if (var_g) then
             g_c   = gamma_field(i, j)
             d_x_e = face_harmonic_gamma(gamma, .true., g_c, gamma_field(i + 1, j)) * dy / dx
             d_x_w = face_harmonic_gamma(gamma, .true., g_c, gamma_field(i - 1, j)) * dy / dx
             d_y_n = face_harmonic_gamma(gamma, .true., g_c, gamma_field(i, j + 1)) * dx / dy
             d_y_s = face_harmonic_gamma(gamma, .true., g_c, gamma_field(i, j - 1)) * dx / dy
             d_xb  = g_c * dy / dx
             d_yb  = g_c * dx / dy
          else
             d_x_e = d_x_const; d_x_w = d_x_const
             d_y_n = d_y_const; d_y_s = d_y_const
             d_xb  = d_x_const; d_yb  = d_y_const
          end if

          ! Est
          if (i < nx .or. .not. mesh%is_boundary_right) then
             if (active_mask(i+1, j) /= 0) then
                a_c = a_c + imp * d_x_e
                a_e(i, j) = -imp * d_x_e
                b_rhs = b_rhs + exp_w * d_x_e * (phi(i+1, j) - phi_c)
             end if
          else if (cfg%bc_right%phi_type == BC_DIRICHLET) then
             pb = vsm_eval_boundary_scalar(cfg%bc_right, yc)
             a_c = a_c + imp * 2.0_dp * d_xb
             b_rhs = b_rhs + 2.0_dp * d_xb * pb - exp_w * 2.0_dp * d_xb * phi_c
          end if

          ! Ouest
          if (i > 1 .or. .not. mesh%is_boundary_left) then
             if (active_mask(i-1, j) /= 0) then
                a_c = a_c + imp * d_x_w
                a_w(i, j) = -imp * d_x_w
                b_rhs = b_rhs + exp_w * d_x_w * (phi(i-1, j) - phi_c)
             end if
          else if (cfg%bc_left%phi_type == BC_DIRICHLET) then
             pb = vsm_eval_boundary_scalar(cfg%bc_left, yc)
             a_c = a_c + imp * 2.0_dp * d_xb
             b_rhs = b_rhs + 2.0_dp * d_xb * pb - exp_w * 2.0_dp * d_xb * phi_c
          end if

          ! Nord
          if (j < ny .or. .not. mesh%is_boundary_top) then
             if (active_mask(i, j+1) /= 0) then
                a_c = a_c + imp * d_y_n
                a_n(i, j) = -imp * d_y_n
                b_rhs = b_rhs + exp_w * d_y_n * (phi(i, j+1) - phi_c)
             end if
          else if (cfg%bc_top%phi_type == BC_DIRICHLET) then
             pb = vsm_eval_boundary_scalar(cfg%bc_top, xc)
             a_c = a_c + imp * 2.0_dp * d_yb
             b_rhs = b_rhs + 2.0_dp * d_yb * pb - exp_w * 2.0_dp * d_yb * phi_c
          end if

          ! Sud
          if (j > 1 .or. .not. mesh%is_boundary_bottom) then
             if (active_mask(i, j-1) /= 0) then
                a_c = a_c + imp * d_y_s
                a_s(i, j) = -imp * d_y_s
                b_rhs = b_rhs + exp_w * d_y_s * (phi(i, j-1) - phi_c)
             end if
          else if (cfg%bc_bottom%phi_type == BC_DIRICHLET) then
             pb = vsm_eval_boundary_scalar(cfg%bc_bottom, xc)
             a_c = a_c + imp * 2.0_dp * d_yb
             b_rhs = b_rhs + 2.0_dp * d_yb * pb - exp_w * 2.0_dp * d_yb * phi_c
          end if

          a_p(i, j) = a_c
          rhs(i, j) = b_rhs
       end do
    end do

    call solve_5pt_bicgstab(mesh, a_p, a_w, a_e, a_s, a_n, rhs, sol)

    do j = 1, ny
       do i = 1, nx
          phi(i, j) = merge(sol(i, j), 0.0_dp, active_mask(i, j) /= 0)
       end do
    end do
    call exchange_halos_scalar(phi, mesh)
    call vsm_apply_scalar_bc_cfg(mesh, cfg, phi)

    deallocate(a_p, a_w, a_e, a_s, a_n, rhs, sol)
  end subroutine vsm_solve_diffusion_coupled

  subroutine vsm_solve_eulerian_ade_coupled(mesh, cfg, s_cfg, fields, active_mask, t_mid, dt, &
                                            scheme, phi, gamma_field, bio_cfg, B_field)
    type(mesh_2d_t),                 intent(in)    :: mesh
    type(config_t),                  intent(in)    :: cfg
    type(scalar_transport_config_t), intent(in)    :: s_cfg
    type(flow_fields_t),             intent(in)    :: fields
    integer,                         intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                        intent(in)    :: t_mid, dt
    character(len=*),                intent(in)    :: scheme
    real(dp),                        intent(inout) :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp), optional,              intent(in)    :: gamma_field(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(biofilm_config_t), optional,intent(in)    :: bio_cfg
    real(dp), optional,              intent(in)    :: B_field(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, i, j, n_sub, sub
    real(dp) :: dx, dy, dvol, gamma, d_x_const, d_y_const, loc_cfl, glob_cfl, dt_sub
    real(dp) :: f_e, f_w, f_n, f_s, a_c, xc, yc
    real(dp) :: d_x_e, d_x_w, d_y_n, d_y_s, d_xb, d_yb, g_c
    logical  :: var_g, bio_react
    real(dp), allocatable :: k1(:, :), k2(:, :), phi_tmp(:, :)
    real(dp), allocatable :: a_p(:, :), a_w(:, :), a_e(:, :), a_s(:, :), a_n(:, :), rhs(:, :), sol(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    dx = mesh%dx
    dy = mesh%dy

    call exchange_halos_scalar(phi, mesh)
    call vsm_apply_scalar_bc_cfg(mesh, cfg, phi)

    if (trim(scheme) == "EULERIAN_TVD") then
       loc_cfl = 0.0_dp
       do j = 1, ny
          do i = 1, nx + 1
             loc_cfl = max(loc_cfl, abs(fields%u(i, j)) * dt / dx)
          end do
       end do
       do j = 1, ny + 1
          do i = 1, nx
             loc_cfl = max(loc_cfl, abs(fields%v(i, j)) * dt / dy)
          end do
       end do
       glob_cfl = global_max(mesh, loc_cfl)
       n_sub = max(1, ceiling(glob_cfl / 0.4_dp))
       dt_sub = dt / real(n_sub, dp)

       allocate(k1(0:nx+1, 0:ny+1), k2(0:nx+1, 0:ny+1), phi_tmp(0:nx+1, 0:ny+1))
       do sub = 1, n_sub
          call compute_tvd_div_coupled(phi, k1)
          phi_tmp = 0.0_dp
          do j = 1, ny
             do i = 1, nx
                if (active_mask(i, j) /= 0) phi_tmp(i, j) = phi(i, j) - dt_sub * k1(i, j)
             end do
          end do
          call compute_tvd_div_coupled(phi_tmp, k2)
          do j = 1, ny
             do i = 1, nx
                if (active_mask(i, j) /= 0) then
                   phi(i, j) = phi(i, j) - 0.5_dp * dt_sub * (k1(i, j) + k2(i, j))
                else
                   phi(i, j) = 0.0_dp
                end if
             end do
          end do
       end do
       deallocate(k1, k2, phi_tmp)

       call vsm_solve_diffusion_coupled(mesh, cfg, s_cfg, active_mask, t_mid, dt, 0.5_dp, phi, gamma_field, bio_cfg, B_field)
       return
    end if

    ! EULERIAN_UPWIND implicite masqué + diffusion implicite + sources
    dvol = dx * dy
    gamma = max(0.0_dp, s_cfg%diffusivity)
    d_x_const = gamma * dy / dx
    d_y_const = gamma * dx / dy
    var_g = present(gamma_field)
    bio_react = .false.
    if (present(bio_cfg) .and. present(B_field)) then
       bio_react = (bio_cfg%enabled .and. bio_cfg%reaction_enabled)
    end if

    allocate(a_p(nx, ny), a_w(nx, ny), a_e(nx, ny), a_s(nx, ny), a_n(nx, ny), rhs(nx, ny), sol(nx, ny))
    a_w = 0.0_dp; a_e = 0.0_dp; a_s = 0.0_dp; a_n = 0.0_dp

    do j = 1, ny
       yc = y_center(mesh, j)
       do i = 1, nx
          xc = x_center(mesh, i)
          if (active_mask(i, j) == 0) then
             a_p(i, j) = dvol / dt
             rhs(i, j) = 0.0_dp
             sol(i, j) = 0.0_dp
             cycle
          end if
          sol(i, j) = phi(i, j)
          a_c = dvol / dt
          rhs(i, j) = a_c * phi(i, j) + dvol * vsm_eval_volumetric_sources(s_cfg, xc, yc, t_mid)
          if (bio_react) then
             a_c = a_c + dvol * monod_consumption_coeff(phi(i, j), B_field(i, j), bio_cfg)
          end if
          if (var_g) then
             g_c   = gamma_field(i, j)
             d_x_e = face_harmonic_gamma(gamma, .true., g_c, gamma_field(i + 1, j)) * dy / dx
             d_x_w = face_harmonic_gamma(gamma, .true., g_c, gamma_field(i - 1, j)) * dy / dx
             d_y_n = face_harmonic_gamma(gamma, .true., g_c, gamma_field(i, j + 1)) * dx / dy
             d_y_s = face_harmonic_gamma(gamma, .true., g_c, gamma_field(i, j - 1)) * dx / dy
             d_xb  = g_c * dy / dx
             d_yb  = g_c * dx / dy
          else
             d_x_e = d_x_const; d_x_w = d_x_const
             d_y_n = d_y_const; d_y_s = d_y_const
             d_xb  = d_x_const; d_yb  = d_y_const
          end if

          f_e = fields%u(i+1, j) * dy
          f_w = fields%u(i, j)   * dy
          f_n = fields%v(i, j+1) * dx
          f_s = fields%v(i, j)   * dx

          ! Est
          if (i < nx .or. .not. mesh%is_boundary_right) then
             if (active_mask(i+1, j) /= 0) then
                a_c = a_c + max(f_e, 0.0_dp) + d_x_e
                a_e(i, j) = min(f_e, 0.0_dp) - d_x_e
             end if
          else if (cfg%bc_right%phi_type == BC_DIRICHLET) then
             a_c = a_c + 2.0_dp * d_xb
             rhs(i, j) = rhs(i, j) + (2.0_dp * d_xb - f_e) * vsm_eval_boundary_scalar(cfg%bc_right, yc)
          else
             a_c = a_c + f_e
          end if

          ! Ouest
          if (i > 1 .or. .not. mesh%is_boundary_left) then
             if (active_mask(i-1, j) /= 0) then
                a_c = a_c + max(-f_w, 0.0_dp) + d_x_w
                a_w(i, j) = -max(f_w, 0.0_dp) - d_x_w
             end if
          else if (cfg%bc_left%phi_type == BC_DIRICHLET) then
             a_c = a_c + 2.0_dp * d_xb
             rhs(i, j) = rhs(i, j) + (2.0_dp * d_xb + f_w) * vsm_eval_boundary_scalar(cfg%bc_left, yc)
          else
             a_c = a_c - f_w
          end if

          ! Nord
          if (j < ny .or. .not. mesh%is_boundary_top) then
             if (active_mask(i, j+1) /= 0) then
                a_c = a_c + max(f_n, 0.0_dp) + d_y_n
                a_n(i, j) = min(f_n, 0.0_dp) - d_y_n
             end if
          else if (cfg%bc_top%phi_type == BC_DIRICHLET) then
             a_c = a_c + 2.0_dp * d_yb
             rhs(i, j) = rhs(i, j) + (2.0_dp * d_yb - f_n) * vsm_eval_boundary_scalar(cfg%bc_top, xc)
          else
             a_c = a_c + f_n
          end if

          ! Sud
          if (j > 1 .or. .not. mesh%is_boundary_bottom) then
             if (active_mask(i, j-1) /= 0) then
                a_c = a_c + max(-f_s, 0.0_dp) + d_y_s
                a_s(i, j) = -max(f_s, 0.0_dp) - d_y_s
             end if
          else if (cfg%bc_bottom%phi_type == BC_DIRICHLET) then
             a_c = a_c + 2.0_dp * d_yb
             rhs(i, j) = rhs(i, j) + (2.0_dp * d_yb + f_s) * vsm_eval_boundary_scalar(cfg%bc_bottom, xc)
          else
             a_c = a_c - f_s
          end if

          a_p(i, j) = a_c
       end do
    end do

    call solve_5pt_bicgstab(mesh, a_p, a_w, a_e, a_s, a_n, rhs, sol)
    do j = 1, ny
       do i = 1, nx
          phi(i, j) = merge(sol(i, j), 0.0_dp, active_mask(i, j) /= 0)
       end do
    end do
    call exchange_halos_scalar(phi, mesh)
    call vsm_apply_scalar_bc_cfg(mesh, cfg, phi)

    deallocate(a_p, a_w, a_e, a_s, a_n, rhs, sol)

  contains

    subroutine compute_tvd_div_coupled(state, div_flux)
      real(dp), intent(inout) :: state(0:nx+1, 0:ny+1)
      real(dp), intent(out)   :: div_flux(0:nx+1, 0:ny+1)
      integer  :: ii, jj
      real(dp) :: u_f, v_f, phi_f, flux, p_uu, p_u, p_d
      real(dp) :: phi_L_pos(0:ny+1), phi_L_neg(0:ny+1), phi_R_pos(0:ny+1), phi_R_neg(0:ny+1)
      real(dp) :: phi_B_pos(0:nx+1), phi_B_neg(0:nx+1), phi_T_pos(0:nx+1), phi_T_neg(0:nx+1)

      call exchange_halos_scalar(state, mesh)
      call vsm_apply_scalar_bc_cfg(mesh, cfg, state)
      div_flux = 0.0_dp
      call exchange_tvd_mpi_face_values(mesh, state, fields%u, fields%v, &
                                        phi_L_pos, phi_L_neg, phi_R_pos, phi_R_neg, &
                                        phi_B_pos, phi_B_neg, phi_T_pos, phi_T_neg, active_mask)

      do jj = 1, ny
         do ii = 1, nx + 1
            u_f = fields%u(ii, jj)
            if (ii == 1 .and. mesh%is_boundary_left) then
               if (active_mask(1, jj) == 0) cycle
               if (cfg%bc_left%phi_type == BC_DIRICHLET) then
                  phi_f = vsm_eval_boundary_scalar(cfg%bc_left, y_center(mesh, jj))
               else
                  phi_f = state(1, jj)
               end if
            else if (ii == nx + 1 .and. mesh%is_boundary_right) then
               if (active_mask(nx, jj) == 0) cycle
               if (cfg%bc_right%phi_type == BC_DIRICHLET) then
                  phi_f = vsm_eval_boundary_scalar(cfg%bc_right, y_center(mesh, jj))
               else
                  phi_f = state(nx, jj)
               end if
            else
               if (active_mask(ii - 1, jj) == 0 .or. active_mask(ii, jj) == 0) cycle
               if (mesh%px > 1 .and. ii == 1 .and. .not. mesh%is_boundary_left) then
                  phi_f = merge(phi_L_pos(jj), phi_L_neg(jj), u_f >= 0.0_dp)
               else if (mesh%px > 1 .and. ii == nx + 1 .and. .not. mesh%is_boundary_right) then
                  phi_f = merge(phi_R_pos(jj), phi_R_neg(jj), u_f >= 0.0_dp)
               else
                  p_u = state(ii - 1, jj)
                  p_d = state(ii, jj)
                  if (u_f >= 0.0_dp) then
                     p_uu = state(max(0, ii - 2), jj)
                  else
                     p_uu = state(min(nx + 1, ii + 1), jj)
                  end if
                  phi_f = tvd_face_value(p_uu, p_u, p_d, u_f)
               end if
            end if
            flux = u_f * phi_f / dx
            if (ii <= nx) div_flux(ii, jj)     = div_flux(ii, jj)     - flux
            if (ii >= 2)  div_flux(ii - 1, jj) = div_flux(ii - 1, jj) + flux
         end do
      end do

      do jj = 1, ny + 1
         do ii = 1, nx
            v_f = fields%v(ii, jj)
            if (jj == 1 .and. mesh%is_boundary_bottom) then
               if (active_mask(ii, 1) == 0) cycle
               if (cfg%bc_bottom%phi_type == BC_DIRICHLET) then
                  phi_f = vsm_eval_boundary_scalar(cfg%bc_bottom, x_center(mesh, ii))
               else
                  phi_f = state(ii, 1)
               end if
            else if (jj == ny + 1 .and. mesh%is_boundary_top) then
               if (active_mask(ii, ny) == 0) cycle
               if (cfg%bc_top%phi_type == BC_DIRICHLET) then
                  phi_f = vsm_eval_boundary_scalar(cfg%bc_top, x_center(mesh, ii))
               else
                  phi_f = state(ii, ny)
               end if
            else
               if (active_mask(ii, jj - 1) == 0 .or. active_mask(ii, jj) == 0) cycle
               if (mesh%py > 1 .and. jj == 1 .and. .not. mesh%is_boundary_bottom) then
                  phi_f = merge(phi_B_pos(ii), phi_B_neg(ii), v_f >= 0.0_dp)
               else if (mesh%py > 1 .and. jj == ny + 1 .and. .not. mesh%is_boundary_top) then
                  phi_f = merge(phi_T_pos(ii), phi_T_neg(ii), v_f >= 0.0_dp)
               else
                  p_u = state(ii, jj - 1)
                  p_d = state(ii, jj)
                  if (v_f >= 0.0_dp) then
                     p_uu = state(ii, max(0, jj - 2))
                  else
                     p_uu = state(ii, min(ny + 1, jj + 1))
                  end if
                  phi_f = tvd_face_value(p_uu, p_u, p_d, v_f)
               end if
            end if
            flux = v_f * phi_f / dy
            if (jj <= ny) div_flux(ii, jj)     = div_flux(ii, jj)     - flux
            if (jj >= 2)  div_flux(ii, jj - 1) = div_flux(ii, jj - 1) + flux
         end do
      end do
    end subroutine compute_tvd_div_coupled

  end subroutine vsm_solve_eulerian_ade_coupled

  subroutine vsm_init_particles_coupled(solver, mesh, vsm_cfg, s_cfg, active_mask)
    type(scalar_vsm_solver_t),       intent(inout) :: solver
    type(mesh_2d_t),                 intent(in)    :: mesh
    type(vsm_config_t),              intent(in)    :: vsm_cfg
    type(scalar_transport_config_t), intent(in)    :: s_cfg
    integer,                         intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, ppd, i, j, px, py, idx
    real(dp) :: wx, wy, xmin, ymin, xp, yp, dxp, dyp, ph

    nx = mesh%nx_local
    ny = mesh%ny_local
    ppd = max(1, vsm_cfg%ppdpc)
    wx = mesh%dx / real(ppd, dp)
    wy = mesh%dy / real(ppd, dp)

    call ensure_vsm_capacity(solver, nx * ny * ppd * ppd)
    solver%count = 0
    solver%last_reseeding_ops = 0

    idx = 0
    do j = 1, ny
       ymin = y_face(mesh, j)
       do i = 1, nx
          if (active_mask(i, j) == 0) cycle
          xmin = x_face(mesh, i)
          do py = 0, ppd - 1
             yp = ymin + (real(py, dp) + 0.5_dp) * wy
             do px = 0, ppd - 1
                xp = xmin + (real(px, dp) + 0.5_dp) * wx
                ph = 0.0_dp
                if (trim(s_cfg%ic_type) == "BOX") then
                   if (xp >= s_cfg%ic_x0 .and. xp <= s_cfg%ic_x1 .and. &
                       yp >= s_cfg%ic_y0 .and. yp <= s_cfg%ic_y1) ph = s_cfg%ic_value
                else if (trim(s_cfg%ic_type) == "DISK") then
                   dxp = xp - s_cfg%ic_xc
                   dyp = yp - s_cfg%ic_yc
                   if (dxp * dxp + dyp * dyp <= s_cfg%ic_radius * s_cfg%ic_radius) ph = s_cfg%ic_value
                else if (trim(s_cfg%ic_type) == "UNIFORM") then
                   ph = s_cfg%ic_value
                end if
                idx = idx + 1
                solver%particles(idx) = vsm_particle_t(xp, yp, ph, wx, wy, i, j, .true.)
             end do
          end do
       end do
    end do
    solver%count = idx
  end subroutine vsm_init_particles_coupled

  subroutine vsm_step_coupled(solver, mesh, vsm_cfg, s_cfg, cfg, fields_n_u, fields_n_v, &
                              fields_np1, t_n, dt, phi, turb_cfg, combined_diag, allow_bio_reaction)
    type(scalar_vsm_solver_t),       intent(inout) :: solver
    type(mesh_2d_t),                 intent(in)    :: mesh
    type(vsm_config_t),              intent(in)    :: vsm_cfg
    type(scalar_transport_config_t), intent(in)    :: s_cfg
    type(config_t),                  intent(in)    :: cfg
    real(dp),                        intent(in)    :: fields_n_u(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                        intent(in)    :: fields_n_v(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(flow_fields_t),             intent(in)    :: fields_np1
    real(dp),                        intent(in)    :: t_n, dt
    real(dp),                        intent(inout) :: phi(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(turbulence_config_t), optional, intent(in)    :: turb_cfg
    type(combined_p2g_diag_t), optional, intent(inout) :: combined_diag
    logical,                   optional, intent(in)    :: allow_bio_reaction

    type(vsm_config_t) :: cfg_use
    integer  :: nx, ny, ppd, max_q, i, j, ci, cj, ip, q, a, b, best_a, best_b, di, dj, s_bin, i_est, qi
    integer  :: ni, nj, best_i, best_j, local_cross, global_cross, pos_idx, ierr, qq, d_q, d_pos, total_c, n_rows, r, s
    real(dp) :: dx, dy, xc, yc, wx_def, wy_def, eps_wall, px0, px1, py1, bx0, bx1, scale_xy
    real(dp) :: p_min, p_max, v_loc, ddx, ddy, d2, best_d2, wa, wb, w_sum, side, max_w, wp_d, m_sum
    real(dp) :: sx, sy, x_new, y_new, ph_new, cx, cy, best_dist, ox, oy, ov, theta_val
    real(dp) :: xmin_p, xmax_p, ymin_p, ymax_p, cell_area, d_below, u_in, v_in, h_in, w_row, h_row, phi_b
    logical  :: computed_bounds, any_act, pure_air, in_solid, found_fluid, track_bottom_out, moved_halo
    real(dp) :: sc_t_loc
    logical  :: is_top_clear_cell, use_turb_g, use_bio_g, is_open_dir, bio_react_allow
    integer(8) :: ops

    integer,  allocatable :: active_mask(:, :), cons_mask(:, :), cell_head(:, :), next_in_cell(:), q_idx(:, :), q_cnt(:)
    real(dp), allocatable :: num_acc(:, :), den_acc(:, :), vol_p2g(:, :), phi_star(:, :), gamma_eff(:, :)
    real(dp), allocatable :: adv_row(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    allocate(active_mask(0:nx+1, 0:ny+1))
    call vsm_compute_active_mask(mesh, fields_np1, s_cfg, cfg%enable_two_phase, active_mask, cfg%biofilm)

    use_turb_g = .false.
    sc_t_loc = 0.7_dp
    if (present(turb_cfg)) then
       if (turb_cfg%enabled .and. allocated(fields_np1%mu_t)) then
          use_turb_g = .true.
          sc_t_loc = turb_cfg%Sc_t_phi
       end if
    end if
    use_bio_g = (cfg%biofilm%enabled .and. allocated(fields_np1%B) .and. allocated(fields_np1%eps_f))
    bio_react_allow = .true.
    if (present(allow_bio_reaction)) bio_react_allow = allow_bio_reaction
    if (use_turb_g .or. use_bio_g) then
       allocate(gamma_eff(0:nx+1, 0:ny+1))
       call vsm_build_effective_diffusivity(mesh, s_cfg%diffusivity, sc_t_loc, fields_np1, gamma_eff, use_turb_g, cfg%biofilm)
    end if

    if (trim(s_cfg%scheme) == "EULERIAN_TVD" .or. trim(s_cfg%scheme) == "EULERIAN_UPWIND") then
       if ((use_turb_g .or. use_bio_g) .and. bio_react_allow .and. allocated(fields_np1%B)) then
          call vsm_solve_eulerian_ade_coupled(mesh, cfg, s_cfg, fields_np1, active_mask, &
                                              t_n + 0.5_dp * dt, dt, s_cfg%scheme, phi, gamma_eff, cfg%biofilm, fields_np1%B)
          deallocate(gamma_eff)
       else if (use_turb_g .or. use_bio_g) then
          call vsm_solve_eulerian_ade_coupled(mesh, cfg, s_cfg, fields_np1, active_mask, &
                                              t_n + 0.5_dp * dt, dt, s_cfg%scheme, phi, gamma_eff)
          deallocate(gamma_eff)
       else if (bio_react_allow .and. allocated(fields_np1%B)) then
          call vsm_solve_eulerian_ade_coupled(mesh, cfg, s_cfg, fields_np1, active_mask, &
                                              t_n + 0.5_dp * dt, dt, s_cfg%scheme, phi, bio_cfg=cfg%biofilm, B_field=fields_np1%B)
       else
          call vsm_solve_eulerian_ade_coupled(mesh, cfg, s_cfg, fields_np1, active_mask, &
                                              t_n + 0.5_dp * dt, dt, s_cfg%scheme, phi)
       end if
       deallocate(active_mask)
       return
    end if

    cfg_use = vsm_cfg
    cfg_use%enabled = .true.
    if (trim(s_cfg%scheme) == "VSM_BILINEAR") then
       cfg_use%advection_scheme = "BILINEAR_RK2"
    else
       cfg_use%advection_scheme = "CVI_RK2"
    end if

    ppd = max(1, cfg_use%ppdpc)
    dx = mesh%dx
    dy = mesh%dy
    wx_def = min(0.5_dp * dx, dx / real(ppd, dp))
    wy_def = min(0.5_dp * dy, dy / real(ppd, dp))
    eps_wall = 1.0e-4_dp
    max_q = max(1, cfg_use%max_per_quadrant)

    call confine_air_particles_to_liquid(mesh, active_mask, fields_np1, cfg%enable_two_phase, s_cfg, solver, moved_halo)
    if (moved_halo) call vsm_migrate_mpi(solver, mesh, cfg)

    ! 1. Élagage / ré-ensemencement structuré sur cellules actives + injection aux entrées Dirichlet
    allocate(cell_head(nx, ny))
    allocate(next_in_cell(max(1, solver%count)))
    cell_head = 0
    next_in_cell = 0

    do ip = 1, solver%count
       if (.not. solver%particles(ip)%active) cycle
       ci = max(1, min(nx, solver%particles(ip)%i_cell))
       cj = max(1, min(ny, solver%particles(ip)%j_cell))
       next_in_cell(ip) = cell_head(ci, cj)
       cell_head(ci, cj) = ip
    end do

    allocate(q_idx(max(32, ppd * ppd * 4 + 16), 4), q_cnt(4))
    ops = 0

    do j = 1, ny
       yc = y_center(mesh, j)
       do i = 1, nx
          if (active_mask(i, j) == 0) then
             in_solid = s_cfg%mask_obstacles .and. allocated(fields_np1%solid_mask) .and. (fields_np1%solid_mask(i, j) /= 0)
             if (in_solid) then
                ip = cell_head(i, j)
                do while (ip > 0)
                   solver%particles(ip)%active = .false.
                   ip = next_in_cell(ip)
                end do
             end if
             cycle
          end if

          xc = x_center(mesh, i)
          q_cnt = 0
          ip = cell_head(i, j)
          do while (ip > 0)
             q = 1 + merge(1, 0, solver%particles(ip)%x >= xc) + merge(2, 0, solver%particles(ip)%y >= yc)
             q_cnt(q) = q_cnt(q) + 1
             if (q_cnt(q) > size(q_idx, 1)) then
                block
                  integer, allocatable :: tmp(:, :)
                  allocate(tmp(2 * size(q_idx, 1), 4))
                  tmp(1:size(q_idx, 1), :) = q_idx
                  call move_alloc(tmp, q_idx)
                end block
             end if
             q_idx(q_cnt(q), q) = ip
             ip = next_in_cell(ip)
          end do

          computed_bounds = .false.
          p_min = 0.0_dp
          p_max = 0.0_dp

          is_top_clear_cell = (s_cfg%clear_settling_top .and. j == ny .and. mesh%is_boundary_top .and. &
                               cfg%bc_top%phi_type /= BC_DIRICHLET)

          do q = 1, 4
             if (q_cnt(q) > max_q) then
                do while (q_cnt(q) > max_q .and. q_cnt(q) >= 2)
                   best_a = 1; best_b = 2
                   best_d2 = huge(1.0_dp)
                   do a = 1, q_cnt(q)
                      do b = a + 1, q_cnt(q)
                         ddx = solver%particles(q_idx(a, q))%x - solver%particles(q_idx(b, q))%x
                         ddy = solver%particles(q_idx(a, q))%y - solver%particles(q_idx(b, q))%y
                         d2 = ddx * ddx + ddy * ddy
                         if (d2 < best_d2) then
                            best_d2 = d2
                            best_a = a
                            best_b = b
                         end if
                      end do
                   end do
                   a = q_idx(best_a, q)
                   b = q_idx(best_b, q)
                   wa = solver%particles(a)%wx * solver%particles(a)%wy
                   wb = solver%particles(b)%wx * solver%particles(b)%wy
                   w_sum = wa + wb
                   if (w_sum > 1.0e-30_dp) then
                      m_sum = wa * solver%particles(a)%phi + wb * solver%particles(b)%phi
                      if (abs(solver%particles(a)%wx - solver%particles(b)%wx) <= 1.0e-12_dp * dx .and. &
                          w_sum <= solver%particles(a)%wx * dy * (1.0_dp + 1.0e-12_dp)) then
                         solver%particles(a)%wy = min(dy, w_sum / max(1.0e-30_dp, solver%particles(a)%wx))
                      else if (abs(solver%particles(a)%wy - solver%particles(b)%wy) <= 1.0e-12_dp * dy .and. &
                               w_sum <= solver%particles(a)%wy * dx * (1.0_dp + 1.0e-12_dp)) then
                         solver%particles(a)%wx = min(dx, w_sum / max(1.0e-30_dp, solver%particles(a)%wy))
                      else
                         scale_xy = sqrt(w_sum / max(1.0e-30_dp, dx * dy))
                         solver%particles(a)%wx = min(dx, dx * scale_xy)
                         solver%particles(a)%wy = min(dy, dy * scale_xy)
                         if (solver%particles(a)%wx * solver%particles(a)%wy < w_sum - 1.0e-30_dp) then
                            if (solver%particles(a)%wx >= dx * (1.0_dp - 1.0e-12_dp)) then
                               solver%particles(a)%wy = min(dy, w_sum / max(1.0e-30_dp, solver%particles(a)%wx))
                            else if (solver%particles(a)%wy >= dy * (1.0_dp - 1.0e-12_dp)) then
                               solver%particles(a)%wx = min(dx, w_sum / max(1.0e-30_dp, solver%particles(a)%wy))
                            end if
                         end if
                      end if
                      solver%particles(a)%phi = m_sum / max(1.0e-30_dp, solver%particles(a)%wx * solver%particles(a)%wy)
                      solver%particles(a)%x = max(x_face(mesh, i) + 0.5_dp * solver%particles(a)%wx, &
                                                  min(x_face(mesh, i+1) - 0.5_dp * solver%particles(a)%wx, &
                                                      (wa * solver%particles(a)%x + wb * solver%particles(b)%x) / w_sum))
                      solver%particles(a)%y = max(y_face(mesh, j) + 0.5_dp * solver%particles(a)%wy, &
                                                  min(y_face(mesh, j+1) - 0.5_dp * solver%particles(a)%wy, &
                                                      (wa * solver%particles(a)%y + wb * solver%particles(b)%y) / w_sum))
                   end if
                   solver%particles(b)%active = .false.
                   q_idx(best_b, q) = q_idx(q_cnt(q), q)
                   q_cnt(q) = q_cnt(q) - 1
                   ops = ops + 1
                end do
             else if (q_cnt(q) == 0) then
                pos_idx = q - 1
                if (s_cfg%combined_sediment_mode .and. is_top_clear_cell .and. (pos_idx == 2 .or. pos_idx == 3)) cycle
                sx = merge(0.25_dp, -0.25_dp, iand(pos_idx, 1) /= 0)
                sy = merge(0.25_dp, -0.25_dp, iand(pos_idx, 2) /= 0)
                x_new = xc + sx * dx
                y_new = yc + sy * dy

                total_c = q_cnt(1) + q_cnt(2) + q_cnt(3) + q_cnt(4)
                if (total_c >= 2) then
                   d_q = 1; d_pos = 1; max_w = -1.0_dp
                   do qq = 1, 4
                      if (s_cfg%combined_sediment_mode .and. .not. s_cfg%combined_bed_out .and. &
                          j == 1 .and. mesh%is_boundary_bottom .and. (q == 3 .or. q == 4) .and. &
                          (qq == 1 .or. qq == 2)) cycle
                      if (q_cnt(qq) < 2) cycle
                      do a = 1, q_cnt(qq)
                         wp_d = solver%particles(q_idx(a, qq))%wx * solver%particles(q_idx(a, qq))%wy
                         if (wp_d > max_w) then
                            max_w = wp_d; d_q = qq; d_pos = a
                         end if
                      end do
                   end do
                   if (max_w > 1.0e-30_dp) then
                      a = q_idx(d_pos, d_q)
                      solver%particles(a)%wx = solver%particles(a)%wx * sqrt(0.5_dp)
                      solver%particles(a)%wy = solver%particles(a)%wy * sqrt(0.5_dp)
                      call ensure_vsm_capacity(solver, solver%count + 16)
                      solver%count = solver%count + 1
                      solver%particles(solver%count) = vsm_particle_t( &
                           x_new, y_new, solver%particles(a)%phi, solver%particles(a)%wx, &
                           solver%particles(a)%wy, i, j, .true.)
                      q_cnt(q) = 1; q_idx(1, q) = solver%count
                      ops = ops + 1
                   end if
                end if
             end if
          end do
       end do
    end do

    call compact_active_particles(solver)
    deallocate(q_idx, q_cnt, cell_head, next_in_cell)
    solver%last_reseeding_ops = ops

    ! 2. Advection lagrangienne RK2 centrée (u^n -> u^{n+1})
    call vsm_advect_rk2(solver, mesh, cfg_use, cfg, fields_n_u, fields_n_v, fields_np1%u, fields_np1%v, dt, &
                        s_cfg%combined_sediment_mode .and. s_cfg%combined_bed_out)
    if (s_cfg%combined_sediment_mode .and. s_cfg%combined_bed_out) then
       track_bottom_out = mesh%is_boundary_bottom
       allocate(adv_row(0:nx+1, 0:ny+1))
       adv_row = 0.0_dp
       if (track_bottom_out) then
          do ip = 1, solver%count
             if (.not. solver%particles(ip)%active) cycle
             ymin_p = solver%particles(ip)%y - 0.5_dp * solver%particles(ip)%wy
             ymax_p = solver%particles(ip)%y + 0.5_dp * solver%particles(ip)%wy
             if (ymin_p < 0.0_dp) then
                d_below = min(solver%particles(ip)%wy, -ymin_p)
                if (d_below > 0.0_dp .and. present(combined_diag)) then
                   xmin_p = solver%particles(ip)%x - 0.5_dp * solver%particles(ip)%wx
                   xmax_p = solver%particles(ip)%x + 0.5_dp * solver%particles(ip)%wx
                   i_est = int(floor((solver%particles(ip)%x - x_face(mesh, 1)) / dx)) + 1
                   do di = -1, 1
                      ci = i_est + di
                      if (ci < 0 .or. ci > nx + 1) cycle
                      ox = max(0.0_dp, min(xmax_p, x_face(mesh, ci+1)) - max(xmin_p, x_face(mesh, ci)))
                      if (ox > 0.0_dp) then
                         adv_row(ci, 1) = adv_row(ci, 1) + solver%particles(ip)%phi * d_below * (ox / dx)
                      end if
                   end do
                end if
                if (ymax_p <= 1.0e-14_dp * dy) then
                   solver%particles(ip)%active = .false.
                else
                   solver%particles(ip)%wy = ymax_p
                   solver%particles(ip)%y  = 0.5_dp * ymax_p
                end if
             end if
          end do
       end if
       if (present(combined_diag)) then
          call accumulate_cell_halo(mesh, adv_row)
          if (track_bottom_out) then
             if (allocated(combined_diag%adv_out_bottom)) deallocate(combined_diag%adv_out_bottom)
             allocate(combined_diag%adv_out_bottom(0:nx+1))
             combined_diag%adv_out_bottom(0:nx+1) = adv_row(0:nx+1, 1)
          end if
       end if
       deallocate(adv_row)
    end if

    ! 2.5 Injection lagrangienne exacte des bandes fluides entrantes sur frontières Dirichlet + eau claire sommet COMBINED_CVI
    do j = 1, ny
       yc = y_center(mesh, j)
       do i = 1, nx
          if (active_mask(i, j) == 0) cycle
          if (i == 1 .and. mesh%is_boundary_left .and. cfg%bc_left%phi_type == BC_DIRICHLET) then
             u_in = 0.5_dp * (fields_n_u(1, j) + fields_np1%u(1, j))
             if (u_in > 1.0e-14_dp) then
                h_in = min(dx, u_in * dt)
                n_rows = max(1, int(ceiling(h_in / wx_def)))
                w_row = h_in / real(n_rows, dp)
                phi_b = vsm_eval_boundary_scalar(cfg%bc_left, yc)
                do r = 0, n_rows - 1
                   x_new = x_face(mesh, 1) + (real(r, dp) + 0.5_dp) * w_row
                   do s = 0, ppd - 1
                      y_new = y_face(mesh, j) + (real(s, dp) + 0.5_dp) * wy_def
                      call ensure_vsm_capacity(solver, solver%count + 16)
                      solver%count = solver%count + 1
                      solver%particles(solver%count) = vsm_particle_t(x_new, y_new, phi_b, w_row, wy_def, 1, j, .true.)
                   end do
                end do
             end if
          end if
          if (i == nx .and. mesh%is_boundary_right .and. cfg%bc_right%phi_type == BC_DIRICHLET) then
             u_in = -0.5_dp * (fields_n_u(nx+1, j) + fields_np1%u(nx+1, j))
             if (u_in > 1.0e-14_dp) then
                h_in = min(dx, u_in * dt)
                n_rows = max(1, int(ceiling(h_in / wx_def)))
                w_row = h_in / real(n_rows, dp)
                phi_b = vsm_eval_boundary_scalar(cfg%bc_right, yc)
                do r = 0, n_rows - 1
                   x_new = x_face(mesh, nx+1) - (real(r, dp) + 0.5_dp) * w_row
                   do s = 0, ppd - 1
                      y_new = y_face(mesh, j) + (real(s, dp) + 0.5_dp) * wy_def
                      call ensure_vsm_capacity(solver, solver%count + 16)
                      solver%count = solver%count + 1
                      solver%particles(solver%count) = vsm_particle_t(x_new, y_new, phi_b, w_row, wy_def, nx, j, .true.)
                   end do
                end do
             end if
          end if
          if (j == 1 .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%phi_type == BC_DIRICHLET) then
             v_in = 0.5_dp * (fields_n_v(i, 1) + fields_np1%v(i, 1))
             if (v_in > 1.0e-14_dp) then
                h_in = min(dy, v_in * dt)
                n_rows = max(1, int(ceiling(h_in / wy_def)))
                h_row = h_in / real(n_rows, dp)
                phi_b = vsm_eval_boundary_scalar(cfg%bc_bottom, x_center(mesh, i))
                do r = 0, n_rows - 1
                   y_new = y_face(mesh, 1) + (real(r, dp) + 0.5_dp) * h_row
                   do s = 0, ppd - 1
                      x_new = x_face(mesh, i) + (real(s, dp) + 0.5_dp) * wx_def
                      call ensure_vsm_capacity(solver, solver%count + 16)
                      solver%count = solver%count + 1
                      solver%particles(solver%count) = vsm_particle_t(x_new, y_new, phi_b, wx_def, h_row, i, 1, .true.)
                   end do
                end do
             end if
          end if
          if (j == ny .and. mesh%is_boundary_top .and. &
              (cfg%bc_top%phi_type == BC_DIRICHLET .or. (s_cfg%combined_sediment_mode .and. s_cfg%clear_settling_top))) then
             v_in = -0.5_dp * (fields_n_v(i, ny+1) + fields_np1%v(i, ny+1))
             if (v_in > 1.0e-14_dp) then
                h_in = min(dy, v_in * dt)
                n_rows = max(1, int(ceiling(h_in / wy_def)))
                h_row = h_in / real(n_rows, dp)
                phi_b = merge(vsm_eval_boundary_scalar(cfg%bc_top, x_center(mesh, i)), 0.0_dp, &
                              cfg%bc_top%phi_type == BC_DIRICHLET)
                do r = 0, n_rows - 1
                   y_new = y_face(mesh, ny+1) - (real(r, dp) + 0.5_dp) * h_row
                   do s = 0, ppd - 1
                      x_new = x_face(mesh, i) + (real(s, dp) + 0.5_dp) * wx_def
                      call ensure_vsm_capacity(solver, solver%count + 16)
                      solver%count = solver%count + 1
                      solver%particles(solver%count) = vsm_particle_t(x_new, y_new, phi_b, wx_def, h_row, i, ny, .true.)
                   end do
                end do
             end if
          end if
       end do
    end do

    ! 3. Purge éventuelle des particules sortant aux frontières ouvertes NEUMANN avant migration/clamp
    if (s_cfg%drop_outflow_particles) then
       do ip = 1, solver%count
          if (.not. solver%particles(ip)%active) cycle
          if (mesh%is_boundary_right .and. cfg%bc_right%btype == BC_NEUMANN .and. &
              cfg%bc_right%phi_type == BC_NEUMANN .and. solver%particles(ip)%x >= mesh%lx) then
             solver%particles(ip)%active = .false.
          else if (mesh%is_boundary_left .and. cfg%bc_left%btype == BC_NEUMANN .and. &
                   cfg%bc_left%phi_type == BC_NEUMANN .and. solver%particles(ip)%x <= 0.0_dp) then
             solver%particles(ip)%active = .false.
          else if (mesh%is_boundary_top .and. &
                   (cfg%bc_top%btype == BC_NEUMANN .or. cfg%bc_top%btype == BC_FREESLIP) .and. &
                   cfg%bc_top%phi_type == BC_NEUMANN .and. solver%particles(ip)%y >= mesh%ly) then
             solver%particles(ip)%active = .false.
          end if
       end do
    end if

    call vsm_migrate_mpi(solver, mesh, cfg)

    ! 4. Réflexion locale fluide-solide sur obstacles Brinkman + confinement phase eau
    local_cross = 0
    do ip = 1, solver%count
       if (.not. solver%particles(ip)%active) cycle
       ci = solver%particles(ip)%i_cell
       cj = solver%particles(ip)%j_cell
       if (s_cfg%mask_obstacles .and. allocated(fields_np1%solid_mask)) then
          if (fields_np1%solid_mask(ci, cj) /= 0) then
             best_i = ci
             best_j = cj
             best_dist = huge(1.0_dp)
             found_fluid = .false.
             do dj = -1, 1
                do di = -1, 1
                   if (di == 0 .and. dj == 0) cycle
                   ni = ci + di
                   nj = cj + dj
                   if (ni < 0 .or. ni > nx + 1 .or. nj < 0 .or. nj > ny + 1) cycle
                   if (ni == 0 .and. mesh%is_boundary_left) cycle
                   if (ni == nx + 1 .and. mesh%is_boundary_right) cycle
                   if (nj == 0 .and. mesh%is_boundary_bottom) cycle
                   if (nj == ny + 1 .and. mesh%is_boundary_top) cycle
                   if (fields_np1%solid_mask(ni, nj) == 0) then
                      cx = max(x_face(mesh, ni) + eps_wall * dx, &
                               min(x_face(mesh, ni+1) - eps_wall * dx, solver%particles(ip)%x))
                      cy = max(y_face(mesh, nj) + eps_wall * dy, &
                               min(y_face(mesh, nj+1) - eps_wall * dy, solver%particles(ip)%y))
                      d2 = (cx - solver%particles(ip)%x)**2 + (cy - solver%particles(ip)%y)**2
                      if (d2 < best_dist) then
                         best_dist = d2
                         best_i = ni
                         best_j = nj
                         found_fluid = .true.
                      end if
                   end if
                end do
             end do
             if (found_fluid) then
                solver%particles(ip)%x = max(x_face(mesh, best_i) + eps_wall * dx, &
                                             min(x_face(mesh, best_i+1) - eps_wall * dx, solver%particles(ip)%x))
                solver%particles(ip)%y = max(y_face(mesh, best_j) + eps_wall * dy, &
                                             min(y_face(mesh, best_j+1) - eps_wall * dy, solver%particles(ip)%y))
                if (best_i >= 1 .and. best_i <= nx .and. best_j >= 1 .and. best_j <= ny) then
                   solver%particles(ip)%i_cell = best_i
                   solver%particles(ip)%j_cell = best_j
                else
                   local_cross = 1
                end if
             else
                solver%particles(ip)%active = .false.
             end if
          end if
       end if
    end do

    if (mesh%size > 1) then
       global_cross = 0
       call MPI_Allreduce(local_cross, global_cross, 1, MPI_INTEGER, MPI_MAX, mesh%comm, ierr)
       if (global_cross > 0) call vsm_migrate_mpi(solver, mesh, cfg)
    end if
    call confine_air_particles_to_liquid(mesh, active_mask, fields_np1, cfg%enable_two_phase, s_cfg, solver, moved_halo)
    if (moved_halo) call vsm_migrate_mpi(solver, mesh, cfg)
    call compact_active_particles(solver)

    ! 5. P2G conservative masquée sur cellules actives
    allocate(num_acc(0:nx+1, 0:ny+1), den_acc(0:nx+1, 0:ny+1), vol_p2g(0:nx+1, 0:ny+1), phi_star(0:nx+1, 0:ny+1))
    allocate(cons_mask(0:nx+1, 0:ny+1))
    call accumulate_p2g_overlaps(mesh, solver, active_mask, .false., .true., num_acc, den_acc)

    cons_mask = 0
    vol_p2g = dx * dy
    do j = 1, ny
       do i = 1, nx
          if (active_mask(i, j) == 0) cycle
          is_top_clear_cell = (s_cfg%clear_settling_top .and. j == ny .and. mesh%is_boundary_top .and. &
                               cfg%bc_top%phi_type /= BC_DIRICHLET)
          is_open_dir = (i == 1  .and. mesh%is_boundary_left   .and. cfg%bc_left%phi_type   == BC_DIRICHLET .and. &
                         fields_np1%u(1, j) > 0.0_dp) .or. &
                        (i == nx .and. mesh%is_boundary_right  .and. cfg%bc_right%phi_type  == BC_DIRICHLET .and. &
                         fields_np1%u(nx+1, j) < 0.0_dp) .or. &
                        (j == 1  .and. mesh%is_boundary_bottom .and. cfg%bc_bottom%phi_type == BC_DIRICHLET .and. &
                         fields_np1%v(i, 1) > 0.0_dp) .or. &
                        (j == ny .and. mesh%is_boundary_top    .and. cfg%bc_top%phi_type    == BC_DIRICHLET .and. &
                         fields_np1%v(i, ny+1) < 0.0_dp)
          if (is_open_dir) then
             cons_mask(i, j) = 0
             vol_p2g(i, j) = max(dx * dy, den_acc(i, j))
          else if (is_top_clear_cell .and. (.not. s_cfg%combined_sediment_mode)) then
             cons_mask(i, j) = 0
             vol_p2g(i, j) = dx * dy
          else
             cons_mask(i, j) = 1
             vol_p2g(i, j) = dx * dy
          end if
       end do
    end do

    call finalize_conservative_p2g(mesh, num_acc, den_acc, phi, active_mask, cons_mask, vol_p2g, &
                                   s_cfg%combined_sediment_mode, -1.0_dp, phi_star)
    call vsm_apply_scalar_bc_cfg(mesh, cfg, phi_star)
    call exchange_halos_scalar(phi_star, mesh)
    call vsm_apply_scalar_bc_cfg(mesh, cfg, phi_star)

    if (allocated(solver%last_num_acc)) deallocate(solver%last_num_acc)
    if (allocated(solver%last_den_acc)) deallocate(solver%last_den_acc)
    if (allocated(solver%last_vol_p2g)) deallocate(solver%last_vol_p2g)
    if (allocated(solver%last_active_mask)) deallocate(solver%last_active_mask)
    allocate(solver%last_num_acc(0:nx+1, 0:ny+1), solver%last_den_acc(0:nx+1, 0:ny+1))
    allocate(solver%last_vol_p2g(0:nx+1, 0:ny+1), solver%last_active_mask(0:nx+1, 0:ny+1))
    solver%last_num_acc = num_acc
    solver%last_den_acc = den_acc
    solver%last_vol_p2g = vol_p2g
    solver%last_active_mask = active_mask

    ! 6. Diffusion masquée + sources volumiques Q_phi + FLIP conservatif
    phi = phi_star
    if (s_cfg%combined_sediment_mode) then
       if (present(combined_diag)) then
          if (allocated(combined_diag%num_acc)) deallocate(combined_diag%num_acc)
          if (allocated(combined_diag%den_acc)) deallocate(combined_diag%den_acc)
          allocate(combined_diag%num_acc(0:nx+1, 0:ny+1), combined_diag%den_acc(0:nx+1, 0:ny+1))
          combined_diag%num_acc = num_acc
          combined_diag%den_acc = den_acc
       end if
       if ((use_turb_g .or. use_bio_g) .and. allocated(gamma_eff)) deallocate(gamma_eff)
       deallocate(active_mask, cons_mask, num_acc, den_acc, vol_p2g, phi_star)
       return
    end if
    theta_val = merge(1.0_dp, 0.5_dp, trim(cfg_use%diffusion_time) == "IMPLICIT_EULER")
    if ((use_turb_g .or. use_bio_g) .and. bio_react_allow .and. allocated(fields_np1%B)) then
       call vsm_solve_diffusion_coupled(mesh, cfg, s_cfg, active_mask, t_n + 0.5_dp * dt, dt, theta_val, phi, &
                                        gamma_eff, cfg%biofilm, fields_np1%B)
       deallocate(gamma_eff)
    else if (use_turb_g .or. use_bio_g) then
       call vsm_solve_diffusion_coupled(mesh, cfg, s_cfg, active_mask, t_n + 0.5_dp * dt, dt, theta_val, phi, gamma_eff)
       deallocate(gamma_eff)
    else if (bio_react_allow .and. allocated(fields_np1%B)) then
       call vsm_solve_diffusion_coupled(mesh, cfg, s_cfg, active_mask, t_n + 0.5_dp * dt, dt, theta_val, phi, &
                                        bio_cfg=cfg%biofilm, B_field=fields_np1%B)
    else
       call vsm_solve_diffusion_coupled(mesh, cfg, s_cfg, active_mask, t_n + 0.5_dp * dt, dt, theta_val, phi)
    end if
    call apply_conservative_overlap_flip(mesh, solver, active_mask, .false., .true., .true., &
                                         num_acc, den_acc, vol_p2g, phi_star, phi)

    deallocate(active_mask, cons_mask, num_acc, den_acc, vol_p2g, phi_star)
  end subroutine vsm_step_coupled

  !=============================================================================
  ! Extensions Palier P3 : Vitesse de chute w_s, Flux au lit & Sédiments
  !=============================================================================

  pure function vsm_compute_settling_velocity(sed_cfg, s_val) result(ws)
    type(sediment_config_t), intent(in) :: sed_cfg
    real(dp),                intent(in) :: s_val
    real(dp) :: ws, s_scale, frac

    if (sed_cfg%w_s0 <= 0.0_dp) then
       ws = 0.0_dp
       return
    end if
    if (trim(sed_cfg%settling_model) == "RICHARDSON_ZAKI") then
       s_scale = max(1.0e-12_dp, sed_cfg%S_max)
       frac = max(0.0_dp, 1.0_dp - max(0.0_dp, s_val) / s_scale)
       ws = sed_cfg%w_s0 * (frac**sed_cfg%rz_exponent)
    else
       ws = sed_cfg%w_s0
    end if
  end function vsm_compute_settling_velocity

  subroutine vsm_make_sediment_config_pair(cfg, sed_cfg, s_view, cfg_s)
    type(config_t),                  intent(in)  :: cfg
    type(sediment_config_t),         intent(in)  :: sed_cfg
    type(scalar_transport_config_t), intent(out) :: s_view
    type(config_t),                  intent(out) :: cfg_s

    s_view%enabled                = sed_cfg%enabled
    s_view%field_name             = sed_cfg%field_name
    s_view%scheme                 = sed_cfg%scheme
    s_view%diffusivity            = sed_cfg%diffusivity
    s_view%phase_confined         = sed_cfg%phase_confined
    s_view%water_threshold        = sed_cfg%water_threshold
    s_view%mask_obstacles         = sed_cfg%mask_obstacles
    s_view%drop_outflow_particles = sed_cfg%drop_outflow_particles
    s_view%write_diagnostics      = sed_cfg%write_diagnostics
    s_view%ic_value               = sed_cfg%ic_value
    s_view%ic_type                = sed_cfg%ic_type
    s_view%ic_x0                  = sed_cfg%ic_x0
    s_view%ic_y0                  = sed_cfg%ic_y0
    s_view%ic_x1                  = sed_cfg%ic_x1
    s_view%ic_y1                  = sed_cfg%ic_y1
    s_view%ic_xc                  = sed_cfg%ic_xc
    s_view%ic_yc                  = sed_cfg%ic_yc
    s_view%ic_radius              = sed_cfg%ic_radius
    if (allocated(sed_cfg%sources)) then
       allocate(s_view%sources(size(sed_cfg%sources)))
       s_view%sources = sed_cfg%sources
    else
       allocate(s_view%sources(0))
    end if
    if (allocated(sed_cfg%station_x)) then
       allocate(s_view%station_x(size(sed_cfg%station_x)))
       s_view%station_x = sed_cfg%station_x
    else
       allocate(s_view%station_x(0))
    end if

    cfg_s = cfg
    call copy_bc_s(cfg_s%bc_left)
    call copy_bc_s(cfg_s%bc_right)
    call copy_bc_s(cfg_s%bc_bottom)
    call copy_bc_s(cfg_s%bc_top)

  contains

    subroutine copy_bc_s(b)
      type(bc_t), intent(inout) :: b
      b%phi_type    = b%S_type
      b%phi_val     = b%S_val
      b%phi_profile = b%S_profile
      b%phi_center  = b%S_center
      b%phi_width   = b%S_width
    end subroutine copy_bc_s

  end subroutine vsm_make_sediment_config_pair

  subroutine vsm_init_particles_sediment(solver, mesh, vsm_cfg, sed_cfg, active_mask)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    type(vsm_config_t),        intent(in)    :: vsm_cfg
    type(sediment_config_t),   intent(in)    :: sed_cfg
    integer,                   intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)

    integer  :: nx, ny, ppd, i, j, px, py, idx
    real(dp) :: wx, wy, xmin, ymin, xp, yp, dxp, dyp, ph, x_split, y_top, g_eff

    nx = mesh%nx_local
    ny = mesh%ny_local
    ppd = max(1, vsm_cfg%ppdpc)
    wx = mesh%dx / real(ppd, dp)
    wy = mesh%dy / real(ppd, dp)

    call ensure_vsm_capacity(solver, nx * ny * ppd * ppd)
    solver%count = 0
    solver%last_reseeding_ops = 0

    idx = 0
    do j = 1, ny
       ymin = y_face(mesh, j)
       do i = 1, nx
          if (active_mask(i, j) == 0) cycle
          xmin = x_face(mesh, i)
          do py = 0, ppd - 1
             yp = ymin + (real(py, dp) + 0.5_dp) * wy
             do px = 0, ppd - 1
                xp = xmin + (real(px, dp) + 0.5_dp) * wx
                ph = 0.0_dp
                if (trim(sed_cfg%ic_type) == "BOX") then
                   if (xp >= sed_cfg%ic_x0 .and. xp <= sed_cfg%ic_x1 .and. &
                       yp >= sed_cfg%ic_y0 .and. yp <= sed_cfg%ic_y1) ph = sed_cfg%ic_value
                else if (trim(sed_cfg%ic_type) == "DISK") then
                   dxp = xp - sed_cfg%ic_xc
                   dyp = yp - sed_cfg%ic_yc
                   if (dxp * dxp + dyp * dyp <= sed_cfg%ic_radius * sed_cfg%ic_radius) ph = sed_cfg%ic_value
                else if (trim(sed_cfg%ic_type) == "UNIFORM") then
                   ph = sed_cfg%ic_value
                else if (trim(sed_cfg%ic_type) == "LOCK_EXCHANGE_LEFT") then
                   x_split = merge(sed_cfg%ic_x1, 0.5_dp * mesh%lx, sed_cfg%ic_x1 > 0.0_dp)
                   y_top   = merge(sed_cfg%ic_y1, mesh%ly, sed_cfg%ic_y1 > 0.0_dp)
                   if (xp <= x_split .and. yp >= sed_cfg%ic_y0 .and. yp <= y_top) ph = sed_cfg%ic_value
                else if (trim(sed_cfg%ic_type) == "LOCK_EXCHANGE_RIGHT") then
                   x_split = merge(sed_cfg%ic_x0, 0.5_dp * mesh%lx, sed_cfg%ic_x0 > 0.0_dp)
                   y_top   = merge(sed_cfg%ic_y1, mesh%ly, sed_cfg%ic_y1 > 0.0_dp)
                   if (xp >= x_split .and. yp >= sed_cfg%ic_y0 .and. yp <= y_top) ph = sed_cfg%ic_value
                else if (trim(sed_cfg%ic_type) == "ROUSE_INIT") then
                   g_eff = max(1.0e-12_dp, sed_cfg%diffusivity)
                   ph = sed_cfg%ic_value * exp(-max(0.0_dp, sed_cfg%w_s0) * yp / g_eff)
                end if
                idx = idx + 1
                solver%particles(idx) = vsm_particle_t(xp, yp, ph, wx, wy, i, j, .true.)
             end do
          end do
       end do
    end do
    solver%count = idx
  end subroutine vsm_init_particles_sediment

  subroutine vsm_solve_vertical_settling_and_bed(mesh, cfg_s, sed_cfg, fields, active_mask, gy, dt, S, turb_cfg)
    type(mesh_2d_t),         intent(in)    :: mesh
    type(config_t),          intent(in)    :: cfg_s
    type(sediment_config_t), intent(in)    :: sed_cfg
    type(flow_fields_t),     intent(inout) :: fields
    integer,                 intent(in)    :: active_mask(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                intent(in)    :: gy, dt
    real(dp),                intent(inout) :: S(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(turbulence_config_t), optional, intent(in) :: turb_cfg

    integer  :: nx, ny, n_sub, sub, i, j, ierr
    real(dp) :: dy, sign_g, cfl_v, dt_sub, s_dn, s_up, s_donor, v_sed, s_uu, s_face, flux_face
    real(dp) :: s_b, tau_b, pd, ws_b, D_b, avail_s, M_cur, E_b
    real(dp) :: bed_cd_v, u_star_v, r_ks_v
    character(len=32) :: w_model_v
    logical  :: is_bottom_bed, is_obs_top, has_turb
    real(dp), allocatable :: dS_col(:), mpi_flux_bot(:), mpi_flux_top(:)

    if (dt <= 0.0_dp) return
    if (sed_cfg%w_s0 <= 0.0_dp .and. ((.not. sed_cfg%bed_flux_enabled) .or. sed_cfg%M_e <= 0.0_dp)) return

    has_turb  = .false.
    w_model_v = "VISCOUS"
    bed_cd_v  = 0.0025_dp
    u_star_v  = 0.0_dp
    r_ks_v    = 0.0_dp
    if (present(turb_cfg)) then
       if (turb_cfg%enabled) then
          has_turb  = .true.
          w_model_v = turb_cfg%wall_stress_model
          bed_cd_v  = turb_cfg%bed_Cd
          u_star_v  = turb_cfg%u_star
          r_ks_v    = turb_cfg%roughness_ks
       end if
    end if

    nx = mesh%nx_local
    ny = mesh%ny_local
    dy = mesh%dy
    sign_g = merge(-1.0_dp, 1.0_dp, gy <= 0.0_dp)

    cfl_v = (sed_cfg%w_s0 * dt) / dy
    n_sub = max(1, ceiling(cfl_v / 0.35_dp))
    dt_sub = dt / real(n_sub, dp)

    allocate(dS_col(0:ny+1), mpi_flux_bot(0:nx+1), mpi_flux_top(0:nx+1))

    do sub = 1, n_sub
       call vsm_apply_scalar_bc_cfg(mesh, cfg_s, S)
       call exchange_halos_scalar(S, mesh)
       call vsm_apply_scalar_bc_cfg(mesh, cfg_s, S)

       ! Calcul bit-identique du flux vertical aux frontières MPI Sud/Nord
       if (mesh%py > 1) then
          mpi_flux_bot = 0.0_dp
          mpi_flux_top = 0.0_dp
          if (sign_g < 0.0_dp) then
             if (.not. mesh%is_boundary_bottom) then
                do i = 1, nx
                   if (active_mask(i, 0) == 0 .or. active_mask(i, 1) == 0) cycle
                   s_dn = S(i, 0); s_up = S(i, 1)
                   v_sed = sign_g * vsm_compute_settling_velocity(sed_cfg, max(0.0_dp, s_up))
                   s_uu = merge(S(i, 2), s_up, active_mask(i, 2) /= 0)
                   s_face = max(0.0_dp, tvd_face_value(s_uu, s_dn, s_up, v_sed))
                   mpi_flux_bot(i) = v_sed * s_face
                end do
             end if
             call MPI_Sendrecv(mpi_flux_bot, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 741, &
                               mpi_flux_top, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 741, &
                               mesh%comm, MPI_STATUS_IGNORE, ierr)
          else
             if (.not. mesh%is_boundary_top) then
                do i = 1, nx
                   if (active_mask(i, ny) == 0 .or. active_mask(i, ny + 1) == 0) cycle
                   s_dn = S(i, ny); s_up = S(i, ny + 1)
                   v_sed = sign_g * vsm_compute_settling_velocity(sed_cfg, max(0.0_dp, s_dn))
                   s_uu = merge(S(i, ny - 1), s_dn, active_mask(i, ny - 1) /= 0)
                   s_face = max(0.0_dp, tvd_face_value(s_uu, s_dn, s_up, v_sed))
                   mpi_flux_top(i) = v_sed * s_face
                end do
             end if
             call MPI_Sendrecv(mpi_flux_top, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_north, 742, &
                               mpi_flux_bot, nx + 2, MPI_DOUBLE_PRECISION, mesh%neighbor_south, 742, &
                               mesh%comm, MPI_STATUS_IGNORE, ierr)
          end if
       end if

       do i = 1, nx
          dS_col = 0.0_dp

          ! 1. Flux verticaux conservatifs TVD entre cellules actives adjacentes
          do j = 2, ny
             if (active_mask(i, j - 1) == 0 .or. active_mask(i, j) == 0) cycle
             s_dn = S(i, j - 1)
             s_up = S(i, j)
             s_donor = merge(s_up, s_dn, sign_g < 0.0_dp)
             v_sed = sign_g * vsm_compute_settling_velocity(sed_cfg, max(0.0_dp, s_donor))

             if (sign_g < 0.0_dp) then
                if (j + 1 <= ny .or. .not. mesh%is_boundary_top) then
                   s_uu = S(i, j + 1)
                else
                   s_uu = s_up
                end if
                if (j + 1 <= ny .and. active_mask(i, j + 1) == 0) s_uu = s_up
             else
                if (j - 2 >= 1 .or. .not. mesh%is_boundary_bottom) then
                   s_uu = S(i, j - 2)
                else
                   s_uu = s_dn
                end if
                if (j - 2 >= 1 .and. active_mask(i, j - 2) == 0) s_uu = s_dn
             end if
             s_face = max(0.0_dp, tvd_face_value(s_uu, s_dn, s_up, v_sed))
             flux_face = v_sed * s_face
             dS_col(j - 1) = dS_col(j - 1) - (dt_sub / dy) * flux_face
             dS_col(j)     = dS_col(j)     + (dt_sub / dy) * flux_face
          end do

          ! Raccordement flux vertical aux frontières MPI Sud/Nord
          if (.not. mesh%is_boundary_bottom .and. active_mask(i, 0) /= 0 .and. active_mask(i, 1) /= 0) then
             dS_col(1) = dS_col(1) + (dt_sub / dy) * mpi_flux_bot(i)
          end if
          if (.not. mesh%is_boundary_top .and. active_mask(i, ny) /= 0 .and. active_mask(i, ny + 1) /= 0) then
             dS_col(ny) = dS_col(ny) - (dt_sub / dy) * mpi_flux_top(i)
          end if

          ! 2. Flux au lit z = 0 (Krone/Partheniades) et faces horizontales d'obstacles Brinkman
          if (sed_cfg%bed_flux_enabled) then
             do j = 1, ny
                if (active_mask(i, j) == 0) cycle
                is_bottom_bed = (j == 1 .and. mesh%is_boundary_bottom)
                is_obs_top = (sed_cfg%deposit_on_obstacles .and. (.not. is_bottom_bed) .and. &
                              allocated(fields%solid_mask) .and. fields%solid_mask(i, j - 1) /= 0)
                if ((.not. is_bottom_bed) .and. (.not. is_obs_top)) cycle

                s_b = max(0.0_dp, S(i, j))
                tau_b = compute_bed_shear_stress(mesh, fields, cfg_s, i, j, is_obs_top, &
                                                 has_turb, w_model_v, bed_cd_v, u_star_v, r_ks_v)

                if (sed_cfg%tau_cd <= 0.0_dp) then
                   pd = 1.0_dp
                else
                   pd = max(0.0_dp, 1.0_dp - tau_b / sed_cfg%tau_cd)
                end if
                ws_b = vsm_compute_settling_velocity(sed_cfg, s_b)
                D_b = ws_b * s_b * pd
                avail_s = max(0.0_dp, S(i, j) + dS_col(j))
                D_b = min(D_b, avail_s * dy / dt_sub)

                M_cur = 0.0_dp
                if (is_bottom_bed .and. allocated(fields%bed_mass)) then
                   M_cur = fields%bed_mass(i)
                else if (allocated(fields%obstacle_bed_mass)) then
                   M_cur = fields%obstacle_bed_mass(i, j)
                end if

                E_b = 0.0_dp
                if (sed_cfg%tau_ce > 0.0_dp .and. sed_cfg%M_e > 0.0_dp .and. tau_b > sed_cfg%tau_ce) then
                   E_b = sed_cfg%M_e * (tau_b / sed_cfg%tau_ce - 1.0_dp)
                   if (.not. sed_cfg%erodible_infinite_bed) then
                      E_b = min(E_b, max(0.0_dp, M_cur) / dt_sub)
                   end if
                end if

                dS_col(j) = dS_col(j) + (dt_sub / dy) * (E_b - D_b)
                if (is_bottom_bed .and. allocated(fields%bed_mass)) then
                   fields%bed_mass(i) = max(0.0_dp, fields%bed_mass(i) + dt_sub * (D_b - E_b))
                else if (allocated(fields%obstacle_bed_mass)) then
                   fields%obstacle_bed_mass(i, j) = max(0.0_dp, fields%obstacle_bed_mass(i, j) + dt_sub * (D_b - E_b))
                end if
             end do
          end if

          do j = 1, ny
             if (active_mask(i, j) /= 0) then
                S(i, j) = max(0.0_dp, S(i, j) + dS_col(j))
             else
                S(i, j) = 0.0_dp
             end if
          end do
       end do
    end do

    call vsm_apply_scalar_bc_cfg(mesh, cfg_s, S)
    call exchange_halos_scalar(S, mesh)
    call vsm_apply_scalar_bc_cfg(mesh, cfg_s, S)
    deallocate(dS_col, mpi_flux_bot, mpi_flux_top)
  end subroutine vsm_solve_vertical_settling_and_bed

  subroutine vsm_step_sediment(solver, mesh, vsm_cfg, sed_cfg, cfg, fields_n_u, fields_n_v, fields_np1, t_n, dt, S, turb_cfg)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    type(vsm_config_t),        intent(in)    :: vsm_cfg
    type(sediment_config_t),   intent(in)    :: sed_cfg
    type(config_t),            intent(in)    :: cfg
    real(dp),                  intent(in)    :: fields_n_u(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),                  intent(in)    :: fields_n_v(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(flow_fields_t),       intent(inout) :: fields_np1
    real(dp),                  intent(in)    :: t_n, dt
    real(dp),                  intent(inout) :: S(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    type(turbulence_config_t), optional, intent(in) :: turb_cfg

    type(scalar_transport_config_t) :: s_view, s_adv
    type(config_t)                  :: cfg_s
    type(combined_p2g_diag_t)       :: comb_diag
    integer  :: nx, ny, i, j, ci, cj, ip, i_min, i_max, di, dj
    real(dp) :: theta_val, dx, dy, sign_g, v_sed, s_b, tau_b, pd, d_b, M_cur, E_b
    real(dp) :: s_top, d_top, f_adv_b, dep_mass, rem_mass, h_dS, s_old, s_new, ds, bed_cd_v, u_star_v
    real(dp) :: xmin_p, xmax_p, ymin_p, ymax_p, ox, oy, ov, cell_area, v_cell, ds_t, w_in, phi_acc, r_ks_v
    real(dp) :: sc_t_s_loc
    character(len=32) :: w_model_v
    logical  :: use_combined_cvi, is_bottom_bed, is_obs_top, has_turb, use_turb_g, use_bio_g, is_top_clear_cell, is_bot_out_cell
    logical  :: dn_act, up_act, up_solid, up_air

    integer,  allocatable :: active_mask(:, :), cell_count(:, :)
    real(dp), allocatable :: S_star(:, :), cell_min_phi(:, :), gamma_eff_S(:, :)
    real(dp), allocatable :: fn_v_eff(:, :), fnp1_v_save(:, :), half_bed_after(:, :)
    real(dp), allocatable :: min_in_cell(:, :), scale_cell(:, :), add_cell(:, :)

    call vsm_make_sediment_config_pair(cfg, sed_cfg, s_view, cfg_s)
    nx = mesh%nx_local
    ny = mesh%ny_local
    allocate(active_mask(0:nx+1, 0:ny+1))
    call vsm_compute_active_mask(mesh, fields_np1, s_view, cfg%enable_two_phase, active_mask, cfg%biofilm)

    has_turb   = .false.
    use_turb_g = .false.
    sc_t_s_loc = 0.7_dp
    w_model_v  = "VISCOUS"
    bed_cd_v   = 0.0025_dp
    u_star_v   = 0.0_dp
    r_ks_v     = 0.0_dp
    if (present(turb_cfg)) then
       if (turb_cfg%enabled) then
          has_turb   = .true.
          w_model_v  = turb_cfg%wall_stress_model
          bed_cd_v   = turb_cfg%bed_Cd
          u_star_v   = turb_cfg%u_star
          r_ks_v     = turb_cfg%roughness_ks
          sc_t_s_loc = turb_cfg%Sc_t_S
          if (allocated(fields_np1%mu_t)) then
             use_turb_g = .true.
          end if
       end if
    end if
    use_bio_g = (cfg%biofilm%enabled .and. allocated(fields_np1%B) .and. allocated(fields_np1%eps_f))
    if (use_turb_g .or. use_bio_g) then
       allocate(gamma_eff_S(0:nx+1, 0:ny+1))
       call vsm_build_effective_diffusivity(mesh, s_view%diffusivity, sc_t_s_loc, fields_np1, gamma_eff_S, use_turb_g, cfg%biofilm)
    end if

    theta_val = merge(1.0_dp, 0.5_dp, trim(vsm_cfg%diffusion_time) == "IMPLICIT_EULER")

    if (trim(sed_cfg%scheme) == "EULERIAN_TVD" .or. trim(sed_cfg%scheme) == "EULERIAN_UPWIND") then
       call redistribute_drying_air_cells(mesh, active_mask, fields_np1, cfg%enable_two_phase, &
                                          sed_cfg%phase_confined, sed_cfg%mask_obstacles, S)
       s_adv = s_view
       s_adv%diffusivity = 0.0_dp
       if (allocated(s_adv%sources)) deallocate(s_adv%sources)
       allocate(s_adv%sources(0))
       call vsm_solve_eulerian_ade_coupled(mesh, cfg_s, s_adv, fields_np1, active_mask, &
                                           t_n + 0.5_dp * dt, dt, sed_cfg%scheme, S)
       call vsm_solve_vertical_settling_and_bed(mesh, cfg_s, sed_cfg, fields_np1, active_mask, cfg%gy, 0.5_dp * dt, S, turb_cfg)
       if (use_turb_g .or. use_bio_g) then
          call vsm_solve_diffusion_coupled(mesh, cfg_s, s_view, active_mask, t_n + 0.5_dp * dt, dt, theta_val, S, gamma_eff_S)
          deallocate(gamma_eff_S)
       else
          call vsm_solve_diffusion_coupled(mesh, cfg_s, s_view, active_mask, t_n + 0.5_dp * dt, dt, theta_val, S)
       end if
       call vsm_solve_vertical_settling_and_bed(mesh, cfg_s, sed_cfg, fields_np1, active_mask, cfg%gy, 0.5_dp * dt, S, turb_cfg)
       call redistribute_drying_air_cells(mesh, active_mask, fields_np1, cfg%enable_two_phase, &
                                          sed_cfg%phase_confined, sed_cfg%mask_obstacles, S)
       call vsm_apply_scalar_bc_cfg(mesh, cfg_s, S)
       call exchange_halos_scalar(S, mesh)
       call vsm_apply_scalar_bc_cfg(mesh, cfg_s, S)
       deallocate(active_mask)
       return
    end if

    use_combined_cvi = (trim(sed_cfg%settling_splitting) == "COMBINED_CVI" .and. &
                        trim(sed_cfg%settling_model) == "CONSTANT" .and. &
                        sed_cfg%w_s0 > 0.0_dp)

    s_adv = s_view
    s_adv%diffusivity = 0.0_dp
    if (allocated(s_adv%sources)) deallocate(s_adv%sources)
    allocate(s_adv%sources(0))
    s_adv%clear_settling_top = (use_combined_cvi .and. cfg%gy <= 0.0_dp)
    s_adv%combined_sediment_mode = (use_combined_cvi .and. cfg%gy <= 0.0_dp)
    s_adv%combined_bed_out = (use_combined_cvi .and. cfg%gy <= 0.0_dp)

    if (use_combined_cvi) then
       sign_g = merge(-1.0_dp, 1.0_dp, cfg%gy <= 0.0_dp)
       v_sed = sign_g * sed_cfg%w_s0
       allocate(fn_v_eff(0:nx+1, 0:ny+1), fnp1_v_save(0:nx+1, 0:ny+1))
       fn_v_eff = fields_n_v
       fnp1_v_save = fields_np1%v
       i_min = merge(0, 1, mesh%is_boundary_left)
       i_max = merge(nx + 1, nx, mesh%is_boundary_right)
       do j = 1, ny + merge(1, 0, mesh%is_boundary_top)
          do i = i_min, i_max
             dn_act = (active_mask(i, max(0, j - 1)) /= 0)
             up_act = (active_mask(i, min(ny + 1, j)) /= 0)
             up_solid = (sed_cfg%mask_obstacles .and. allocated(fields_np1%solid_mask) .and. &
                         fields_np1%solid_mask(i, min(ny + 1, j)) /= 0)
             up_air = (cfg%gy <= 0.0_dp .and. dn_act .and. (.not. up_act) .and. (.not. up_solid))
             if ((dn_act .and. up_act) .or. up_air) then
                fn_v_eff(i, j) = fn_v_eff(i, j) + v_sed
                fields_np1%v(i, j) = fields_np1%v(i, j) + v_sed
             end if
          end do
       end do
       call exchange_halos_scalar(fn_v_eff, mesh)
       call exchange_halos_scalar(fields_np1%v, mesh)
       call vsm_step_coupled(solver, mesh, vsm_cfg, s_adv, cfg_s, fields_n_u, fn_v_eff, fields_np1, t_n, dt, S, &
                             combined_diag=comb_diag, allow_bio_reaction=.false.)
       fields_np1%v = fnp1_v_save
       deallocate(fn_v_eff, fnp1_v_save)
    else
       call vsm_step_coupled(solver, mesh, vsm_cfg, s_adv, cfg_s, fields_n_u, fields_n_v, fields_np1, t_n, dt, S, &
                             allow_bio_reaction=.false.)
    end if

    allocate(S_star(0:nx+1, 0:ny+1))
    S_star = S

    if (.not. use_combined_cvi) then
       call vsm_solve_vertical_settling_and_bed(mesh, cfg_s, sed_cfg, fields_np1, active_mask, cfg%gy, 0.5_dp * dt, S, turb_cfg)
    else if (cfg%gy <= 0.0_dp .and. sed_cfg%w_s0 > 0.0_dp) then
       dy = mesh%dy
       allocate(half_bed_after(0:nx+1, 0:ny+1))
       half_bed_after = 0.0_dp
       do i = 1, nx
          do j = 1, ny
             if (active_mask(i, j) == 0) cycle
             is_bottom_bed = (j == 1 .and. mesh%is_boundary_bottom)
             is_obs_top = (sed_cfg%deposit_on_obstacles .and. (.not. is_bottom_bed) .and. &
                           allocated(fields_np1%solid_mask) .and. fields_np1%solid_mask(i, j - 1) /= 0)
             if ((.not. is_bottom_bed) .and. (.not. is_obs_top)) cycle

             if (is_bottom_bed) then
                f_adv_b = 0.0_dp
                if (allocated(comb_diag%adv_out_bottom)) f_adv_b = comb_diag%adv_out_bottom(i)
                if (.not. sed_cfg%bed_flux_enabled) then
                   h_dS = 0.5_dp * (f_adv_b / dy)
                   S(i, j) = max(0.0_dp, S(i, j) + h_dS)
                   half_bed_after(i, j) = h_dS
                   cycle
                end if
                tau_b = compute_bed_shear_stress(mesh, fields_np1, cfg_s, i, j, .false., &
                                                 has_turb, w_model_v, bed_cd_v, u_star_v, r_ks_v)
                pd = merge(1.0_dp, max(0.0_dp, 1.0_dp - tau_b / sed_cfg%tau_cd), sed_cfg%tau_cd <= 0.0_dp)
                dep_mass = merge(pd * f_adv_b, 0.0_dp, f_adv_b > 0.0_dp)
                rem_mass = f_adv_b - dep_mass
                M_cur = 0.0_dp
                if (allocated(fields_np1%bed_mass)) M_cur = fields_np1%bed_mass(i)
                E_b = 0.0_dp
                if (sed_cfg%tau_ce > 0.0_dp .and. sed_cfg%M_e > 0.0_dp .and. tau_b > sed_cfg%tau_ce) then
                   E_b = sed_cfg%M_e * (tau_b / sed_cfg%tau_ce - 1.0_dp)
                   if (.not. sed_cfg%erodible_infinite_bed) E_b = min(E_b, max(0.0_dp, M_cur) / dt)
                end if
                h_dS = 0.5_dp * ((rem_mass + dt * E_b) / dy)
                S(i, j) = max(0.0_dp, S(i, j) + h_dS)
                half_bed_after(i, j) = h_dS
                if (allocated(fields_np1%bed_mass)) then
                   fields_np1%bed_mass(i) = max(0.0_dp, fields_np1%bed_mass(i) + dep_mass - dt * E_b)
                end if
             else
                if (.not. sed_cfg%bed_flux_enabled) cycle
                s_b = max(0.0_dp, S(i, j))
                tau_b = compute_bed_shear_stress(mesh, fields_np1, cfg_s, i, j, .true., &
                                                 has_turb, w_model_v, bed_cd_v, u_star_v, r_ks_v)
                pd = merge(1.0_dp, max(0.0_dp, 1.0_dp - tau_b / sed_cfg%tau_cd), sed_cfg%tau_cd <= 0.0_dp)
                d_b = min(sed_cfg%w_s0 * s_b * pd, s_b * dy / dt)
                M_cur = 0.0_dp
                if (allocated(fields_np1%obstacle_bed_mass)) M_cur = fields_np1%obstacle_bed_mass(i, j)
                E_b = 0.0_dp
                if (sed_cfg%tau_ce > 0.0_dp .and. sed_cfg%M_e > 0.0_dp .and. tau_b > sed_cfg%tau_ce) then
                   E_b = sed_cfg%M_e * (tau_b / sed_cfg%tau_ce - 1.0_dp)
                   if (.not. sed_cfg%erodible_infinite_bed) E_b = min(E_b, max(0.0_dp, M_cur) / dt)
                end if
                h_dS = 0.5_dp * ((dt / dy) * (E_b - d_b))
                S(i, j) = max(0.0_dp, S(i, j) + h_dS)
                half_bed_after(i, j) = h_dS
                if (allocated(fields_np1%obstacle_bed_mass)) then
                   fields_np1%obstacle_bed_mass(i, j) = max(0.0_dp, fields_np1%obstacle_bed_mass(i, j) + dt * (d_b - E_b))
                end if
             end if
          end do
       end do
       call exchange_halos_scalar(S, mesh)
       call vsm_apply_scalar_bc_cfg(mesh, cfg_s, S)
    end if
    if (use_turb_g .or. use_bio_g) then
       call vsm_solve_diffusion_coupled(mesh, cfg_s, s_view, active_mask, t_n + 0.5_dp * dt, dt, theta_val, S, gamma_eff_S)
       deallocate(gamma_eff_S)
    else
       call vsm_solve_diffusion_coupled(mesh, cfg_s, s_view, active_mask, t_n + 0.5_dp * dt, dt, theta_val, S)
    end if
    if (.not. use_combined_cvi) then
       call vsm_solve_vertical_settling_and_bed(mesh, cfg_s, sed_cfg, fields_np1, active_mask, cfg%gy, 0.5_dp * dt, S, turb_cfg)
    else if (allocated(half_bed_after)) then
       do j = 1, ny
          do i = 1, nx
             if (active_mask(i, j) /= 0 .and. half_bed_after(i, j) /= 0.0_dp) then
                S(i, j) = max(0.0_dp, S(i, j) + half_bed_after(i, j))
             end if
          end do
       end do
       deallocate(half_bed_after)
    else if (cfg%gy > 0.0_dp .and. sed_cfg%w_s0 > 0.0_dp) then
       dy = mesh%dy
       do i = 1, nx
          do j = 1, ny
             if (active_mask(i, j) == 0) cycle
             is_bottom_bed = (j == 1 .and. mesh%is_boundary_bottom)
             is_obs_top = (sed_cfg%deposit_on_obstacles .and. (.not. is_bottom_bed) .and. &
                           allocated(fields_np1%solid_mask) .and. fields_np1%solid_mask(i, j - 1) /= 0)
             if ((.not. is_bottom_bed) .and. (.not. is_obs_top)) cycle
             if (.not. sed_cfg%bed_flux_enabled) cycle
             s_b = max(0.0_dp, S(i, j))
             tau_b = compute_bed_shear_stress(mesh, fields_np1, cfg_s, i, j, is_obs_top, &
                                              has_turb, w_model_v, bed_cd_v, u_star_v, r_ks_v)
             pd = merge(1.0_dp, max(0.0_dp, 1.0_dp - tau_b / sed_cfg%tau_cd), sed_cfg%tau_cd <= 0.0_dp)
             d_b = min(sed_cfg%w_s0 * s_b * pd, s_b * dy / dt)
             M_cur = 0.0_dp
             if (is_bottom_bed .and. allocated(fields_np1%bed_mass)) M_cur = fields_np1%bed_mass(i)
             if ((.not. is_bottom_bed) .and. allocated(fields_np1%obstacle_bed_mass)) M_cur = fields_np1%obstacle_bed_mass(i, j)
             E_b = 0.0_dp
             if (sed_cfg%tau_ce > 0.0_dp .and. sed_cfg%M_e > 0.0_dp .and. tau_b > sed_cfg%tau_ce) then
                E_b = sed_cfg%M_e * (tau_b / sed_cfg%tau_ce - 1.0_dp)
                if (.not. sed_cfg%erodible_infinite_bed) E_b = min(E_b, max(0.0_dp, M_cur) / dt)
             end if
             S(i, j) = max(0.0_dp, S(i, j) + (dt / dy) * (E_b - d_b))
             if (is_bottom_bed .and. allocated(fields_np1%bed_mass)) then
                fields_np1%bed_mass(i) = max(0.0_dp, fields_np1%bed_mass(i) + dt * (d_b - E_b))
             else if ((.not. is_bottom_bed) .and. allocated(fields_np1%obstacle_bed_mass)) then
                fields_np1%obstacle_bed_mass(i, j) = max(0.0_dp, fields_np1%obstacle_bed_mass(i, j) + dt * (d_b - E_b))
             end if
          end do
       end do
    end if

    call redistribute_drying_air_cells(mesh, active_mask, fields_np1, cfg%enable_two_phase, &
                                       sed_cfg%phase_confined, sed_cfg%mask_obstacles, S)
    call vsm_apply_scalar_bc_cfg(mesh, cfg_s, S)
    call exchange_halos_scalar(S, mesh)
    call vsm_apply_scalar_bc_cfg(mesh, cfg_s, S)

    ! Mise à jour FLIP conservative et positive par recouvrement exact (COMBINED_CVI et STRANG_VERTICAL)
    if (allocated(solver%last_num_acc) .and. allocated(solver%last_den_acc) .and. allocated(solver%last_vol_p2g)) then
       call apply_conservative_overlap_flip(mesh, solver, active_mask, &
                                            .false., .true., &
                                            .true., solver%last_num_acc, solver%last_den_acc, &
                                            solver%last_vol_p2g, S_star, S)
    end if
    deallocate(active_mask, S_star)
  end subroutine vsm_step_sediment

  subroutine vsm_apply_eulerian_delta_to_particles(solver, mesh, vsm_cfg, sed_cfg, cfg, fields, s_pre, s_post)
    type(scalar_vsm_solver_t), intent(inout) :: solver
    type(mesh_2d_t),           intent(in)    :: mesh
    type(vsm_config_t),        intent(in)    :: vsm_cfg
    type(sediment_config_t),   intent(in)    :: sed_cfg
    type(config_t),            intent(in)    :: cfg
    type(flow_fields_t),       intent(in)    :: fields
    real(dp),                  intent(in)    :: s_pre(0:, 0:), s_post(0:, 0:)

    integer  :: nx, ny, i, j, P, px, py
    real(dp) :: loc_diff, dvol, wx, wy, xmin, ymin, xp, yp
    type(scalar_transport_config_t) :: s_cfg
    type(config_t)                  :: cfg_s
    integer,  allocatable :: active_mask(:, :)
    real(dp), allocatable :: num_acc(:, :), den_acc(:, :), vol_p2g(:, :)

    nx = mesh%nx_local
    ny = mesh%ny_local
    loc_diff = 0.0_dp
    do j = 1, ny
       do i = 1, nx
          loc_diff = max(loc_diff, abs(s_post(i, j) - s_pre(i, j)))
       end do
    end do
    if (global_max(mesh, loc_diff) <= 1.0e-15_dp) return

    call vsm_make_sediment_config_pair(cfg, sed_cfg, s_cfg, cfg_s)
    allocate(active_mask(0:nx+1, 0:ny+1), num_acc(0:nx+1, 0:ny+1), &
             den_acc(0:nx+1, 0:ny+1), vol_p2g(0:nx+1, 0:ny+1))
    call vsm_compute_active_mask(mesh, fields, s_cfg, cfg%enable_two_phase, active_mask, cfg%biofilm)
    call accumulate_p2g_overlaps(mesh, solver, active_mask, .false., .true., num_acc, den_acc)

    dvol = mesh%dx * mesh%dy
    vol_p2g = dvol
    do j = 1, ny
       do i = 1, nx
          if (den_acc(i, j) > 1.0e-30_dp) vol_p2g(i, j) = den_acc(i, j)
       end do
    end do
    call apply_conservative_overlap_flip(mesh, solver, active_mask, .false., .true., .true., &
                                         num_acc, den_acc, vol_p2g, s_pre, s_post)

    P = max(1, vsm_cfg%ppdpc)
    wx = mesh%dx / real(P, dp)
    wy = mesh%dy / real(P, dp)
    do j = 1, ny
       ymin = y_face(mesh, j)
       do i = 1, nx
          if (active_mask(i, j) == 0) cycle
          if (den_acc(i, j) <= 1.0e-30_dp .and. s_post(i, j) > 1.0e-15_dp) then
             xmin = x_face(mesh, i)
             do py = 0, P - 1
                yp = ymin + (real(py, dp) + 0.5_dp) * wy
                do px = 0, P - 1
                   xp = xmin + (real(px, dp) + 0.5_dp) * wx
                   call ensure_vsm_capacity(solver, solver%count + 16)
                   solver%count = solver%count + 1
                   solver%particles(solver%count) = vsm_particle_t(xp, yp, s_post(i, j), wx, wy, i, j, .true.)
                end do
             end do
          end if
       end do
    end do
    deallocate(active_mask, num_acc, den_acc, vol_p2g)
  end subroutine vsm_apply_eulerian_delta_to_particles

end module module_scalar_vsm
