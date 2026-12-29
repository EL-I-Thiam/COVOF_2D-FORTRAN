!===============================================================================
! Module: module_linear_solvers
! Description: Solveurs de Krylov parallèles pour COVOF 2D en Fortran 2018 :
!              - BiCGSTAB(2) (Sleijpen & van der Vorst 1993)
!              - BiCGSTAB standard (van der Vorst 1992)
!              - Conjugate Gradient (PCG - Hestenes & Stiefel 1952)
!              - GMRES(m) redémarré (Saad & Schultz 1986)
!              - Préconditionneurs Jacobi diagonal et SSOR
!===============================================================================
module module_linear_solvers
  use module_precision, only: dp
  use module_constants
  use module_config, only: config_t
  use module_mesh, only: mesh_2d_t
  use module_fields, only: flow_fields_t
  use module_mpi_comm, only: global_dot_product, global_norm2, global_sum, sync_cell_scalar, sync_u, sync_v
  use module_navier_stokes, only: navier_stokes_t, is_u_face_in_obstacle, is_v_face_in_obstacle, &
                                  get_u_obstacle_perm, get_v_obstacle_perm, apply_Fuv_2d, apply_Np_2d
  use module_multigrid_2d, only: mg_vcycle_2d, rb_gs_5pt_2d
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
  implicit none
  private

  abstract interface
    subroutine custom_precond_proc(ns, mesh, cfg, src, dst)
      use module_precision, only: dp
      use module_mesh, only: mesh_2d_t
      use module_config, only: config_t
      import :: navier_stokes_t
      type(navier_stokes_t), intent(in) :: ns
      type(mesh_2d_t), intent(in)        :: mesh
      type(config_t), intent(in)         :: cfg
      real(dp), intent(in)               :: src(:)
      real(dp), intent(out)              :: dst(:)
    end subroutine custom_precond_proc
  end interface

  procedure(custom_precond_proc), pointer :: custom_precond_hook => null()

  public :: solve_linear_system
  public :: solve_bicgstab2, solve_bicgstab, solve_cg, solve_gmres, solve_minres, solve_direct
  public :: apply_preconditioner
  public :: custom_precond_proc, custom_precond_hook

contains

  !-----------------------------------------------------------------------------
  ! Application du préconditionneur : dst = P^{-1} src
  !-----------------------------------------------------------------------------
  subroutine apply_preconditioner(ns, mesh, cfg, src, dst, fields_opt, dt_opt)
    ! Déclaration de variable locale / paramètre de calcul
    type(navier_stokes_t), intent(inout) :: ns
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)        :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)              :: src(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(out)             :: dst(:)
    type(flow_fields_t), intent(in), optional :: fields_opt
    real(dp),            intent(in), optional :: dt_opt

    ! Déclaration de variable locale / paramètre de calcul
    integer :: i, j, dof, nu, nv, np, n, nx, ny, u_nx, v_ny, sweep
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: d, val, grad_p, mean_rp, sum_loc, w_schur, dt_safe, dvol, c_time
    ! Déclaration de variable locale / paramètre de calcul
    logical :: is_wall, need_sync, is_pcd, is_gmg, use_mg_vel
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: rp_2d(:, :), zp_2d(:, :), ru_2d(:, :), rv_2d(:, :)
    real(dp), allocatable :: rhs_u(:), rhs_v(:), pcd_tmp(:, :), pcd_rhs(:, :), rp_visc(:, :), b_mg(:, :)
    real(dp), allocatable :: s_flat(:)

    ! Affectation et calcul numérique
    n = ns%n_owned_total
    ! Affectation et calcul numérique
    nu = ns%n_owned_u
    ! Affectation et calcul numérique
    nv = ns%n_owned_v
    ! Affectation et calcul numérique
    np = ns%n_owned_p

    ! Évaluation de la condition logique
    if (.not. cfg%use_precond) then
      ! Affectation et calcul numérique
      dst(1:n) = src(1:n)
      ! Retour à la procédure appelante
      return
    end if

    select case (cfg%precond_type)
    case (PRECOND_JACOBI)
      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, nu
        ! Affectation et calcul numérique
        d = ns%diag_u(i)
        ! Évaluation de la condition logique
        if (abs(d) > 1.0e-15_dp) then
          ! Affectation et calcul numérique
          dst(i) = src(i) / d
        ! Branche par défaut si condition non satisfaite
        else
          ! Affectation et calcul numérique
          dst(i) = src(i)
        end if
      end do

      ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
      do i = 1, nv
        ! Affectation et calcul numérique
        d = ns%diag_v(i)
        ! Évaluation de la condition logique
        if (abs(d) > 1.0e-15_dp) then
          ! Affectation et calcul numérique
          dst(nu + i) = src(nu + i) / d
        ! Branche par défaut si condition non satisfaite
        else
          ! Affectation et calcul numérique
          dst(nu + i) = src(nu + i)
        end if
      end do

      ! Évaluation de la condition logique
      if (cfg%solver_type == SOLVER_MONOLITHIC) then
        ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
        do i = 1, np
          ! Affectation et calcul numérique
          d = ns%diag_p(i)
          ! Évaluation de la condition logique
          if (abs(d) > 1.0e-15_dp) then
            ! Affectation et calcul numérique
            dst(nu + nv + i) = src(nu + nv + i) / d
          ! Branche par défaut si condition non satisfaite
          else
            ! Affectation et calcul numérique
            dst(nu + nv + i) = src(nu + nv + i)
          end if
        end do
      end if

    case (PRECOND_SSOR, PRECOND_RB_SSOR, PRECOND_BLOCK_TRIANGULAR, &
          PRECOND_BT_SBP_GMG, PRECOND_BT_PCD_GMG, PRECOND_BT_PCD)
      nx = mesh%nx_local
      ny = mesh%ny_local
      u_nx = nx
      if (mesh%is_boundary_right) u_nx = u_nx + 1
      v_ny = ny
      if (mesh%is_boundary_top) v_ny = v_ny + 1
      need_sync = (mesh%size > 1) .or. (.not. mesh%is_boundary_left) .or. (.not. mesh%is_boundary_right) .or. &
                  (.not. mesh%is_boundary_bottom) .or. (.not. mesh%is_boundary_top)
      dvol = mesh%dx * mesh%dy
      dt_safe = 1.0_dp
      if (present(dt_opt)) then
        if (dt_opt > 1.0e-30_dp) dt_safe = dt_opt
      end if

      if (cfg%precond_type == PRECOND_SSOR .or. cfg%precond_type == PRECOND_RB_SSOR) then
        allocate(rhs_u(nu), rhs_v(nv), ru_2d(0:nx+1, 0:ny+1), rv_2d(0:nx+1, 0:ny+1))
        rhs_u(1:nu) = src(1:nu)
        rhs_v(1:nv) = src(nu + 1 : nu + nv)
        if (cfg%precond_type == PRECOND_RB_SSOR) then
          call rb_gs_5pt_2d(mesh, u_nx, ny, ns%u_aW, ns%u_aE, ns%u_aS, ns%u_aN, ns%u_aP, rhs_u, ru_2d, 2, 1.0_dp, need_sync)
          call rb_gs_5pt_2d(mesh, nx, v_ny, ns%v_aW, ns%v_aE, ns%v_aS, ns%v_aN, ns%v_aP, rhs_v, rv_2d, 2, 1.0_dp, need_sync)
        else
          call ssor_solve_u(ns, mesh, u_nx, ny, rhs_u, ru_2d, 2, 1.0_dp, need_sync)
          call ssor_solve_v(ns, mesh, nx, v_ny, rhs_v, rv_2d, 2, 1.0_dp, need_sync)
        end if
        do j = 1, ny
          do i = 1, u_nx
            dst((j - 1) * u_nx + i) = ru_2d(i, j)
          end do
        end do
        do j = 1, v_ny
          do i = 1, nx
            dst(nu + (j - 1) * nx + i) = rv_2d(i, j)
          end do
        end do
        if (cfg%solver_type == SOLVER_MONOLITHIC) then
          allocate(rp_2d(0:nx+1, 0:ny+1), zp_2d(nx, ny))
          do j = 1, ny
            do i = 1, nx
              zp_2d(i, j) = src(nu + nv + (j - 1) * nx + i)
            end do
          end do
          if (cfg%precond_type == PRECOND_RB_SSOR) then
            allocate(s_flat(np))
            s_flat = reshape(zp_2d, [np])
            call rb_gs_5pt_2d(mesh, nx, ny, reshape(ns%schur_aW, [np]), reshape(ns%schur_aE, [np]), &
                              reshape(ns%schur_aS, [np]), reshape(ns%schur_aN, [np]), reshape(ns%schur_aP, [np]), &
                              s_flat, rp_2d, 2, 1.0_dp, need_sync)
            deallocate(s_flat)
          else
            call ssor_solve_p(ns, mesh, nx, ny, zp_2d, rp_2d, 2, 1.0_dp, need_sync)
          end if
          do j = 1, ny
            do i = 1, nx
              dst(nu + nv + (j - 1) * nx + i) = rp_2d(i, j)
            end do
          end do
          deallocate(rp_2d, zp_2d)
        end if
        deallocate(rhs_u, rhs_v, ru_2d, rv_2d)

      else if (cfg%solver_type == SOLVER_MONOLITHIC) then
        is_pcd = (cfg%precond_type == PRECOND_BT_PCD .or. cfg%precond_type == PRECOND_BT_PCD_GMG)
        is_gmg = (cfg%precond_type == PRECOND_BT_SBP_GMG .or. cfg%precond_type == PRECOND_BT_PCD_GMG)
        use_mg_vel = is_gmg .and. ns%u_mg%is_init .and. ns%v_mg%is_init

        allocate(rp_2d(0:nx+1, 0:ny+1), zp_2d(nx, ny))
        rp_2d = 0.0_dp
        do j = 1, ny
          do i = 1, nx
            zp_2d(i, j) = src(nu + nv + (j - 1) * nx + i)
          end do
        end do

        ! 1. Inversion approchée du complément de Schur pression S_p^{-1}
        if (is_pcd .and. (.not. cfg%compressible) .and. present(fields_opt)) then
          allocate(pcd_tmp(0:nx+1, 0:ny+1), pcd_rhs(nx, ny), rp_visc(nx, ny))
          pcd_tmp = 0.0_dp
          c_time = merge(1.5_dp, 1.0_dp, cfg%time_scheme == TIME_SCHEME_GEAR .and. fields_opt%has_nm1)
          do j = 1, ny
            do i = 1, nx
              pcd_tmp(i, j) = zp_2d(i, j) / dvol
              rp_visc(i, j) = (fields_opt%mu(i, j) / dvol) * zp_2d(i, j)
            end do
          end do
          if (need_sync) call sync_cell_scalar(mesh, pcd_tmp)
          if (mesh%is_boundary_left)   pcd_tmp(0,    0:ny+1) = pcd_tmp(1,  0:ny+1)
          if (mesh%is_boundary_right)  pcd_tmp(nx+1, 0:ny+1) = pcd_tmp(nx, 0:ny+1)
          if (mesh%is_boundary_bottom) pcd_tmp(0:nx+1, 0)    = pcd_tmp(0:nx+1, 1)
          if (mesh%is_boundary_top)    pcd_tmp(0:nx+1, ny+1) = pcd_tmp(0:nx+1, ny)

          if (cfg%enable_convection) then
            call apply_Np_2d(mesh, fields_opt, pcd_tmp, pcd_rhs)
          else
            pcd_rhs = 0.0_dp
          end if
          pcd_rhs = pcd_rhs + (c_time / dt_safe) * zp_2d

          if (cfg%precond_type == PRECOND_BT_PCD_GMG .and. ns%pcd_mg%is_init) then
            call mg_vcycle_2d(ns%pcd_mg, pcd_rhs, rp_2d, n_cycles=1, zero_init=.true.)
          else
            allocate(s_flat(np))
            s_flat = reshape(pcd_rhs, [np])
            call rb_gs_5pt_2d(mesh, nx, ny, reshape(ns%pcd_aW, [np]), reshape(ns%pcd_aE, [np]), &
                              reshape(ns%pcd_aS, [np]), reshape(ns%pcd_aN, [np]), reshape(ns%pcd_aP, [np]), &
                              s_flat, rp_2d, 8, 1.15_dp, need_sync)
            deallocate(s_flat)
          end if
          rp_2d(1:nx, 1:ny) = rp_2d(1:nx, 1:ny) + rp_visc(1:nx, 1:ny)
          deallocate(pcd_tmp, pcd_rhs, rp_visc)
        else if (is_gmg .and. ns%schur_mg%is_init) then
          call mg_vcycle_2d(ns%schur_mg, zp_2d, rp_2d, n_cycles=1, zero_init=.true.)
        else
          w_schur = 1.25_dp
          call ssor_solve_p(ns, mesh, nx, ny, zp_2d, rp_2d, 12, w_schur, need_sync)
        end if

        ! Élimination GLOBALE du mode constant de pression + sync halos pour G * r_p
        if (.not. cfg%compressible) then
          sum_loc = sum(rp_2d(1:nx, 1:ny))
          mean_rp = global_sum(mesh, sum_loc) / real(mesh%nx_global * mesh%ny_global, dp)
          rp_2d(1:nx, 1:ny) = rp_2d(1:nx, 1:ny) - mean_rp
        end if
        if (need_sync) call sync_cell_scalar(mesh, rp_2d)

        ! 2. Second membres corrigés : rhs_u = zu - G_u * rp, rhs_v = zv - G_v * rp
        allocate(rhs_u(nu), rhs_v(nv), ru_2d(0:nx+1, 0:ny+1), rv_2d(0:nx+1, 0:ny+1))
        ru_2d = 0.0_dp
        rv_2d = 0.0_dp
        do j = 1, ny
          do i = 1, u_nx
            dof = (j - 1) * u_nx + i
            is_wall = (i == 1 .and. mesh%is_boundary_left) .or. &
                      (i == u_nx .and. mesh%is_boundary_right) .or. &
                      (is_u_face_in_obstacle(mesh, cfg, i, j) .and. get_u_obstacle_perm(mesh, cfg, i, j) <= 1.0e-12_dp)
            if (is_wall) then
              rhs_u(dof) = src(dof)
            else
              grad_p = (rp_2d(i, j) - rp_2d(i - 1, j)) * mesh%dy
              rhs_u(dof) = src(dof) - grad_p
            end if
          end do
        end do

        do j = 1, v_ny
          do i = 1, nx
            dof = (j - 1) * nx + i
            is_wall = (j == 1 .and. mesh%is_boundary_bottom) .or. &
                      (j == v_ny .and. mesh%is_boundary_top) .or. &
                      (is_v_face_in_obstacle(mesh, cfg, i, j) .and. get_v_obstacle_perm(mesh, cfg, i, j) <= 1.0e-12_dp)
            if (is_wall) then
              rhs_v(dof) = src(nu + dof)
            else
              grad_p = (rp_2d(i, j) - rp_2d(i, j - 1)) * mesh%dx
              rhs_v(dof) = src(nu + dof) - grad_p
            end if
          end do
        end do

        ! 3. Remontée Block Gauss-Seidel supérieure (El Ouafa C&F 2023 Alg. 2) :
        !    3a. Résolution F_vv * r_v = rhs_v
        if (use_mg_vel) then
          allocate(b_mg(nx, ny))
          b_mg = reshape(rhs_v(1 : nx * ny), [nx, ny])
          if (mesh%is_boundary_top) then
            do i = 1, nx
              dof = ny * nx + i
              val = rhs_v(dof) / max(1.0e-30_dp, ns%v_aP(dof))
              if (cfg%bc_top%btype == BC_NEUMANN) then
                b_mg(i, ny) = b_mg(i, ny) + ns%v_aN((ny - 1) * nx + i) * val
              else
                rv_2d(i, ny + 1) = val
                b_mg(i, ny) = b_mg(i, ny) + ns%v_aN((ny - 1) * nx + i) * val
              end if
            end do
          end if
          call mg_vcycle_2d(ns%v_mg, b_mg, rv_2d, n_cycles=1, zero_init=.true.)
          if (mesh%is_boundary_top .and. cfg%bc_top%btype == BC_NEUMANN) then
            do i = 1, nx
              dof = ny * nx + i
              rv_2d(i, ny + 1) = rv_2d(i, ny) + rhs_v(dof) / max(1.0e-30_dp, ns%v_aP(dof))
            end do
          end if
          deallocate(b_mg)
        else
          call ssor_solve_v(ns, mesh, nx, v_ny, rhs_v, rv_2d, 4, 1.0_dp, need_sync)
        end if

        !    3b. Couplage BGS supérieur : rhs_u -= F_uv * r_v
        if (present(fields_opt)) then
          if (need_sync) call sync_v(mesh, rv_2d)
          call apply_Fuv_2d(mesh, cfg, fields_opt, rv_2d, rhs_u)
        end if

        !    3c. Résolution F_uu * r_u = rhs_u
        if (use_mg_vel) then
          allocate(b_mg(nx, ny))
          do j = 1, ny
            do i = 1, nx
              b_mg(i, j) = rhs_u((j - 1) * u_nx + i)
            end do
          end do
          if (mesh%is_boundary_right) then
            do j = 1, ny
              dof = (j - 1) * u_nx + nx + 1
              val = rhs_u(dof) / max(1.0e-30_dp, ns%u_aP(dof))
              if (cfg%bc_right%btype == BC_NEUMANN) then
                b_mg(nx, j) = b_mg(nx, j) + ns%u_aE((j - 1) * u_nx + nx) * val
              else
                ru_2d(nx + 1, j) = val
                b_mg(nx, j) = b_mg(nx, j) + ns%u_aE((j - 1) * u_nx + nx) * val
              end if
            end do
          end if
          call mg_vcycle_2d(ns%u_mg, b_mg, ru_2d, n_cycles=1, zero_init=.true.)
          if (mesh%is_boundary_right .and. cfg%bc_right%btype == BC_NEUMANN) then
            do j = 1, ny
              dof = (j - 1) * u_nx + nx + 1
              ru_2d(nx + 1, j) = ru_2d(nx, j) + rhs_u(dof) / max(1.0e-30_dp, ns%u_aP(dof))
            end do
          end if
          deallocate(b_mg)
        else
          call ssor_solve_u(ns, mesh, u_nx, ny, rhs_u, ru_2d, 4, 1.0_dp, need_sync)
        end if

        do j = 1, ny
          do i = 1, u_nx
            dst((j - 1) * u_nx + i) = ru_2d(i, j)
          end do
        end do
        do j = 1, v_ny
          do i = 1, nx
            dst(nu + (j - 1) * nx + i) = rv_2d(i, j)
          end do
        end do
        do j = 1, ny
          do i = 1, nx
            dst(nu + nv + (j - 1) * nx + i) = rp_2d(i, j)
          end do
        end do
        deallocate(rhs_u, rhs_v, ru_2d, rv_2d, rp_2d, zp_2d)

      else
        ! Mode Lagrangien augmenté : lissage parallèle sur Fu et Fv
        allocate(rhs_u(nu), rhs_v(nv), ru_2d(0:nx+1, 0:ny+1), rv_2d(0:nx+1, 0:ny+1))
        rhs_u(1:nu) = src(1:nu)
        rhs_v(1:nv) = src(nu + 1 : nu + nv)
        call ssor_solve_u(ns, mesh, u_nx, ny, rhs_u, ru_2d, 2, 1.0_dp, need_sync)
        call ssor_solve_v(ns, mesh, nx, v_ny, rhs_v, rv_2d, 2, 1.0_dp, need_sync)
        do j = 1, ny
          do i = 1, u_nx
            dst((j - 1) * u_nx + i) = ru_2d(i, j)
          end do
        end do
        do j = 1, v_ny
          do i = 1, nx
            dst(nu + (j - 1) * nx + i) = rv_2d(i, j)
          end do
        end do
        deallocate(rhs_u, rhs_v, ru_2d, rv_2d)
      end if

    case (PRECOND_ILU0)
      ! Factorisation incomplète locale ILU(0) 5-points sans remplissage sur Fuu, Fvv, Schur
      nx = mesh%nx_local
      ny = mesh%ny_local
      u_nx = nx
      if (mesh%is_boundary_right) u_nx = u_nx + 1
      v_ny = ny
      if (mesh%is_boundary_top) v_ny = v_ny + 1
      if (allocated(ns%u_ilu_inv) .and. allocated(ns%v_ilu_inv)) then
        call solve_5pt_ilu0_1d(u_nx, ny, ns%u_aW, ns%u_aS, ns%u_aN, ns%u_aE, ns%u_ilu_inv, &
                               src(1:nu), dst(1:nu))
        call solve_5pt_ilu0_1d(nx, v_ny, ns%v_aW, ns%v_aS, ns%v_aN, ns%v_aE, ns%v_ilu_inv, &
                               src(nu + 1 : nu + nv), dst(nu + 1 : nu + nv))
        if (cfg%solver_type == SOLVER_MONOLITHIC) then
          if (allocated(ns%schur_ilu_inv) .and. allocated(ns%schur_aP)) then
            call solve_5pt_ilu0_2d(nx, ny, ns%schur_aW, ns%schur_aS, ns%schur_aN, ns%schur_aE, &
                                   ns%schur_ilu_inv, src(nu + nv + 1 : nu + nv + np), dst(nu + nv + 1 : nu + nv + np))
          else
            do i = 1, np
              if (allocated(ns%diag_p) .and. abs(ns%diag_p(i)) > 1.0e-15_dp) then
                dst(nu + nv + i) = src(nu + nv + i) / ns%diag_p(i)
              else
                dst(nu + nv + i) = src(nu + nv + i)
              end if
            end do
          end if
        end if
      else
        dst(1:n) = src(1:n)
      end if

    case (PRECOND_CUSTOM)
      ! Préconditionneur Personnalisé utilisateur via pointeur de procédure
      if (associated(custom_precond_hook)) then
        call custom_precond_hook(ns, mesh, cfg, src, dst)
      else
        dst(1:n) = src(1:n)
      end if

    case default
      ! Affectation et calcul numérique
      dst(1:n) = src(1:n)
    end select
  end subroutine apply_preconditioner

  !-----------------------------------------------------------------------------
  ! Application de l'opérateur préconditionné : dst = P^{-1} * A * src
  !-----------------------------------------------------------------------------
  subroutine apply_PA(ns, mesh, cfg, fields_old, dt, src, dst)
    ! Déclaration de variable locale / paramètre de calcul
    type(navier_stokes_t), intent(inout) :: ns
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(in)    :: fields_old
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: dt
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: src(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(out)              :: dst(:)

    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: tmp(:)
    ! Déclaration de variable locale / paramètre de calcul
    integer :: n

    ! Affectation et calcul numérique
    n = ns%n_owned_total
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(tmp(n))

    ! Appel de sous-programme modulaire
    call ns%apply_system_matrix(mesh, cfg, fields_old, dt, src, tmp)
    ! Appel de sous-programme modulaire
    call apply_preconditioner(ns, mesh, cfg, tmp, dst, fields_old, dt)

    ! Libération de la mémoire allouée
    deallocate(tmp)
  end subroutine apply_PA

  !-----------------------------------------------------------------------------
  ! 1. Solveur BiCGSTAB(2) - Sleijpen & van der Vorst (1993)
  !-----------------------------------------------------------------------------
  subroutine solve_bicgstab2(ns, mesh, cfg, fields_old, dt, b, x, iters)
    ! Déclaration de variable locale / paramètre de calcul
    type(navier_stokes_t), intent(inout) :: ns
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(in)    :: fields_old
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: dt
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: b(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(inout)            :: x(:)
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(out)               :: iters

    ! Déclaration de variable locale / paramètre de calcul
    integer :: n, max_iter, iter
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: tol, r0_norm, r_norm, rho_0, rho_1, alpha, omega, beta, gamma
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: sigma11, sigma12, sigma22, rhs1, rhs2, det, s11_s22, gamma1, gamma2
    real(dp) :: rn1, rn2, inv_rn1, inv_rn2, c12, b1_mr, b2_mr
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: b_hat(:), r_tilde(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: r0(:), r1(:), r2(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: u0(:), u1(:), u2(:)

    ! Affectation et calcul numérique
    n = ns%n_owned_total
    ! Affectation et calcul numérique
    tol = cfg%tol
    ! Affectation et calcul numérique
    max_iter = cfg%max_iter
    ! Affectation et calcul numérique
    iters = 0

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(b_hat(n), r_tilde(n))
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(r0(n), r1(n), r2(n))
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(u0(n), u1(n), u2(n))

    ! Affectation et calcul numérique
    u0 = 0.0_dp
    ! Affectation et calcul numérique
    u1 = 0.0_dp
    ! Affectation et calcul numérique
    u2 = 0.0_dp
    ! Affectation et calcul numérique
    r1 = 0.0_dp
    ! Affectation et calcul numérique
    r2 = 0.0_dp

    ! Second membre préconditionné b_hat = P^{-1} b
    call apply_preconditioner(ns, mesh, cfg, b, b_hat, fields_old, dt)

    ! Résidu initial r0 = b_hat - P^{-1} A x0
    call apply_PA(ns, mesh, cfg, fields_old, dt, x, r0)
    ! Affectation et calcul numérique
    r0(1:n) = b_hat(1:n) - r0(1:n)

    ! Évaluation de la norme du résidu ou de l'erreur numérique
    r0_norm = global_norm2(mesh, r0, n)
    ! Évaluation de la condition logique
    if (r0_norm < 1.0e-12_dp) then
      ! Libération de la mémoire allouée
      deallocate(b_hat, r_tilde, r0, r1, r2, u0, u1, u2)
      ! Retour à la procédure appelante
      return
    end if

    ! Affectation et calcul numérique
    r_tilde(1:n) = r0(1:n)
    ! Calcul de la masse volumique locale ou interpolée aux faces
    rho_0 = 1.0_dp
    ! Affectation et calcul numérique
    alpha = 0.0_dp
    ! Affectation et calcul numérique
    omega = 1.0_dp
    ! Affectation et calcul numérique
    iter = 0

    ! Boucle d'itération numérique
    do while (iter < max_iter)
      ! Affectation et calcul numérique
      iter = iter + 2
      ! Calcul de la masse volumique locale ou interpolée aux faces
      rho_0 = -omega * rho_0

      ! Demi-pas 1 (j = 0)
      rho_1 = global_dot_product(mesh, r_tilde, r0, n)
      if (abs(rho_0) < 1.0e-300_dp) exit
      ! Affectation et calcul numérique
      beta = alpha * (rho_1 / rho_0)
      ! Calcul de la masse volumique locale ou interpolée aux faces
      rho_0 = rho_1

      ! Affectation et calcul numérique
      u0(1:n) = r0(1:n) - beta * u0(1:n)
      ! Appel de sous-programme modulaire
      call apply_PA(ns, mesh, cfg, fields_old, dt, u0, u1)

      ! Affectation et calcul numérique
      gamma = global_dot_product(mesh, r_tilde, u1, n)
      if (abs(gamma) < 1.0e-300_dp) exit
      ! Affectation et calcul numérique
      alpha = rho_0 / gamma

      ! Affectation et calcul numérique
      r0(1:n) = r0(1:n) - alpha * u1(1:n)
      ! Affectation et calcul numérique
      x(1:n)  = x(1:n)  + alpha * u0(1:n)
      ! Appel de sous-programme modulaire
      call apply_PA(ns, mesh, cfg, fields_old, dt, r0, r1)

      ! Demi-pas 2 (j = 1)
      rho_1 = global_dot_product(mesh, r_tilde, r1, n)
      if (abs(rho_0) < 1.0e-300_dp) exit
      ! Affectation et calcul numérique
      beta = alpha * (rho_1 / rho_0)
      ! Calcul de la masse volumique locale ou interpolée aux faces
      rho_0 = rho_1

      ! Affectation et calcul numérique
      u0(1:n) = r0(1:n) - beta * u0(1:n)
      ! Affectation et calcul numérique
      u1(1:n) = r1(1:n) - beta * u1(1:n)
      ! Appel de sous-programme modulaire
      call apply_PA(ns, mesh, cfg, fields_old, dt, u1, u2)

      ! Affectation et calcul numérique
      gamma = global_dot_product(mesh, r_tilde, u2, n)
      if (abs(gamma) < 1.0e-300_dp) exit
      ! Affectation et calcul numérique
      alpha = rho_0 / gamma

      ! Affectation et calcul numérique
      x(1:n)  = x(1:n)  + alpha * u0(1:n)
      ! Affectation et calcul numérique
      r0(1:n) = r0(1:n) - alpha * u1(1:n)
      ! Affectation et calcul numérique
      r1(1:n) = r1(1:n) - alpha * u2(1:n)
      ! Appel de sous-programme modulaire
      call apply_PA(ns, mesh, cfg, fields_old, dt, r1, r2)

      ! Minimisation Quadratique MR-part
      sigma11 = global_dot_product(mesh, r1, r1, n)
      ! Affectation et calcul numérique
      sigma12 = global_dot_product(mesh, r2, r1, n)
      ! Affectation et calcul numérique
      sigma22 = global_dot_product(mesh, r2, r2, n)
      ! Affectation et calcul numérique
      rhs1    = global_dot_product(mesh, r0, r1, n)
      ! Affectation et calcul numérique
      rhs2    = global_dot_product(mesh, r0, r2, n)

      ! Minimisation quadratique normalisée et invariante d'échelle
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

      ! Affectation et calcul numérique
      x(1:n)  = x(1:n)  + gamma1 * r0(1:n) + gamma2 * r1(1:n)
      ! Affectation et calcul numérique
      r0(1:n) = r0(1:n) - (gamma1 * r1(1:n) + gamma2 * r2(1:n))
      ! Affectation et calcul numérique
      u0(1:n) = u0(1:n) - (gamma1 * u1(1:n) + gamma2 * u2(1:n))
      ! Affectation et calcul numérique
      if (gamma2 /= 0.0_dp) then
        omega = gamma2
      else if (abs(gamma1) > 1.0e-300_dp) then
        omega = gamma1
      else
        omega = 1.0_dp
      end if

      ! Évaluation de la norme du résidu ou de l'erreur numérique
      r_norm = global_norm2(mesh, r0, n)
      ! Protection contre NaN, Inf ou explosion numérique (Breakdown BiCGSTAB2)
      if (r_norm /= r_norm .or. r_norm > 1.0e30_dp) exit

      ! Test de convergence relative harmonisé avec le C++
      if (r_norm / r0_norm < tol .or. r_norm < 1.0e-12_dp) then
        iters = iter
        deallocate(b_hat, r_tilde, r0, r1, r2, u0, u1, u2)
        return
      end if
    end do

    ! Affectation et calcul numérique
    iters = iter
    ! Libération de la mémoire allouée
    deallocate(b_hat, r_tilde, r0, r1, r2, u0, u1, u2)
  end subroutine solve_bicgstab2

  !-----------------------------------------------------------------------------
  ! 2. Solveur BiCGSTAB standard - van der Vorst (1992)
  !-----------------------------------------------------------------------------
  subroutine solve_bicgstab(ns, mesh, cfg, fields_old, dt, b, x, iters)
    ! Déclaration de variable locale / paramètre de calcul
    type(navier_stokes_t), intent(inout) :: ns
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(in)    :: fields_old
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: dt
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: b(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(inout)            :: x(:)
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(out)               :: iters

    ! Déclaration de variable locale / paramètre de calcul
    integer :: n, max_iter, iter
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: tol, r0_norm, r_norm, rho, rho_old, alpha, omega, beta, denom, s_norm, t_dot_t
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: b_hat(:), r(:), r_tilde(:), p(:), v(:), s(:), t(:)

    ! Affectation et calcul numérique
    n = ns%n_owned_total
    ! Affectation et calcul numérique
    tol = cfg%tol
    ! Affectation et calcul numérique
    max_iter = cfg%max_iter
    ! Affectation et calcul numérique
    iters = max_iter

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(b_hat(n), r(n), r_tilde(n), p(n), v(n), s(n), t(n))

    ! Appel de sous-programme modulaire
    call apply_preconditioner(ns, mesh, cfg, b, b_hat, fields_old, dt)
    ! Appel de sous-programme modulaire
    call apply_PA(ns, mesh, cfg, fields_old, dt, x, r)
    ! Affectation et calcul numérique
    r(1:n) = b_hat(1:n) - r(1:n)

    ! Évaluation de la norme du résidu ou de l'erreur numérique
    r0_norm = global_norm2(mesh, r, n)
    ! Évaluation de la condition logique
    if (r0_norm < 1.0e-12_dp) then
      ! Affectation et calcul numérique
      iters = 0
      ! Libération de la mémoire allouée
      deallocate(b_hat, r, r_tilde, p, v, s, t)
      ! Retour à la procédure appelante
      return
    end if

    ! Affectation et calcul numérique
    r_tilde(1:n) = r(1:n)
    ! Calcul de la masse volumique locale ou interpolée aux faces
    rho_old = 1.0_dp
    ! Affectation et calcul numérique
    alpha = 1.0_dp
    ! Affectation et calcul numérique
    omega = 1.0_dp

    ! Boucle d'itération numérique
    do iter = 1, max_iter
      ! Calcul de la masse volumique locale ou interpolée aux faces
      rho = global_dot_product(mesh, r_tilde, r, n)
      if (abs(rho) < 1.0e-30_dp) exit

      ! Évaluation de la condition logique
      if (iter == 1) then
        ! Actualisation de la pression statique au centre de la maille
        p(1:n) = r(1:n)
      ! Branche par défaut si condition non satisfaite
      else
        ! Affectation et calcul numérique
        beta = (rho / rho_old) * (alpha / omega)
        ! Actualisation de la pression statique au centre de la maille
        p(1:n) = r(1:n) + beta * (p(1:n) - omega * v(1:n))
      end if

      ! Appel de sous-programme modulaire
      call apply_PA(ns, mesh, cfg, fields_old, dt, p, v)
      ! Affectation et calcul numérique
      denom = global_dot_product(mesh, r_tilde, v, n)
      if (abs(denom) < 1.0e-30_dp) exit
      ! Affectation et calcul numérique
      alpha = rho / denom

      ! Affectation et calcul numérique
      s(1:n) = r(1:n) - alpha * v(1:n)
      ! Évaluation de la norme du résidu ou de l'erreur numérique
      s_norm = global_norm2(mesh, s, n)
      if (s_norm /= s_norm .or. s_norm > 1.0e30_dp) exit
      ! Évaluation de la condition logique
      if (s_norm / r0_norm < tol .or. s_norm < 1.0e-12_dp) then
        ! Affectation et calcul numérique
        x(1:n) = x(1:n) + alpha * p(1:n)
        ! Affectation et calcul numérique
        iters = iter
        ! Libération de la mémoire allouée
        deallocate(b_hat, r, r_tilde, p, v, s, t)
        ! Retour à la procédure appelante
        return
      end if

      ! Appel de sous-programme modulaire
      call apply_PA(ns, mesh, cfg, fields_old, dt, s, t)
      ! Affectation et calcul numérique
      t_dot_t = global_dot_product(mesh, t, t, n)
      ! Évaluation de la condition logique
      if (t_dot_t > 1.0e-30_dp) then
        ! Affectation et calcul numérique
        omega = global_dot_product(mesh, t, s, n) / t_dot_t
      ! Branche par défaut si condition non satisfaite
      else
        ! Affectation et calcul numérique
        omega = 0.0_dp
      end if

      ! Affectation et calcul numérique
      x(1:n) = x(1:n) + alpha * p(1:n) + omega * s(1:n)
      ! Affectation et calcul numérique
      r(1:n) = s(1:n) - omega * t(1:n)

      ! Calcul de la masse volumique locale ou interpolée aux faces
      rho_old = rho
      ! Évaluation de la norme du résidu ou de l'erreur numérique
      r_norm = global_norm2(mesh, r, n)
      if (r_norm /= r_norm .or. r_norm > 1.0e30_dp) exit
      ! Évaluation de la condition logique
      if (r_norm / r0_norm < tol .or. r_norm < 1.0e-12_dp) then
        ! Affectation et calcul numérique
        iters = iter
        ! Libération de la mémoire allouée
        deallocate(b_hat, r, r_tilde, p, v, s, t)
        ! Retour à la procédure appelante
        return
      end if
      if (abs(omega) < 1.0e-30_dp) exit
    end do

    ! Libération de la mémoire allouée
    deallocate(b_hat, r, r_tilde, p, v, s, t)
  end subroutine solve_bicgstab

  !-----------------------------------------------------------------------------
  ! 3. Solveur Gradient Conjugué (PCG) - Hestenes & Stiefel (1952)
  !-----------------------------------------------------------------------------
  subroutine solve_cg(ns, mesh, cfg, fields_old, dt, b, x, iters)
    ! Déclaration de variable locale / paramètre de calcul
    type(navier_stokes_t), intent(inout) :: ns
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(in)    :: fields_old
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: dt
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: b(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(inout)            :: x(:)
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(out)               :: iters

    ! Déclaration de variable locale / paramètre de calcul
    integer :: n, max_iter, iter
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: tol, r0_norm, r_norm, rz_old, rz_new, pAp, alpha, beta
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: Ax(:), r(:), z(:), p(:), Ap(:)

    ! Affectation et calcul numérique
    n = ns%n_owned_total
    ! Affectation et calcul numérique
    tol = cfg%tol
    ! Affectation et calcul numérique
    max_iter = cfg%max_iter
    ! Affectation et calcul numérique
    iters = max_iter

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(Ax(n), r(n), z(n), p(n), Ap(n))

    ! Appel de sous-programme modulaire
    call ns%apply_system_matrix(mesh, cfg, fields_old, dt, x, Ax)
    ! Affectation et calcul numérique
    r(1:n) = b(1:n) - Ax(1:n)

    ! Évaluation de la norme du résidu ou de l'erreur numérique
    r0_norm = global_norm2(mesh, r, n)
    ! Évaluation de la condition logique
    if (r0_norm < 1.0e-12_dp) then
      ! Affectation et calcul numérique
      iters = 0
      ! Libération de la mémoire allouée
      deallocate(Ax, r, z, p, Ap)
      ! Retour à la procédure appelante
      return
    end if

    ! Appel de sous-programme modulaire
    call apply_preconditioner(ns, mesh, cfg, r, z, fields_old, dt)
    ! Actualisation de la pression statique au centre de la maille
    p(1:n) = z(1:n)
    ! Affectation et calcul numérique
    rz_old = global_dot_product(mesh, r, z, n)

    ! Boucle d'itération numérique
    do iter = 1, max_iter
      ! Appel de sous-programme modulaire
      call ns%apply_system_matrix(mesh, cfg, fields_old, dt, p, Ap)
      ! Affectation et calcul numérique
      pAp = global_dot_product(mesh, p, Ap, n)
      if (abs(pAp) < 1.0e-30_dp) exit

      ! Affectation et calcul numérique
      alpha = rz_old / pAp
      ! Affectation et calcul numérique
      x(1:n) = x(1:n) + alpha * p(1:n)
      ! Affectation et calcul numérique
      r(1:n) = r(1:n) - alpha * Ap(1:n)

      ! Évaluation de la norme du résidu ou de l'erreur numérique
      r_norm = global_norm2(mesh, r, n)
      ! Évaluation de la condition logique
      if (r_norm / r0_norm < tol .or. r_norm < 1.0e-13_dp) then
        ! Affectation et calcul numérique
        iters = iter
        ! Libération de la mémoire allouée
        deallocate(Ax, r, z, p, Ap)
        ! Retour à la procédure appelante
        return
      end if

      ! Appel de sous-programme modulaire
      call apply_preconditioner(ns, mesh, cfg, r, z, fields_old, dt)
      ! Affectation et calcul numérique
      rz_new = global_dot_product(mesh, r, z, n)
      ! Affectation et calcul numérique
      beta = rz_new / rz_old
      ! Affectation et calcul numérique
      rz_old = rz_new

      ! Actualisation de la pression statique au centre de la maille
      p(1:n) = z(1:n) + beta * p(1:n)
    end do

    ! Libération de la mémoire allouée
    deallocate(Ax, r, z, p, Ap)
  end subroutine solve_cg

  !-----------------------------------------------------------------------------
  ! 4. Solveur GMRES(m) redémarré - Saad & Schultz (1986)
  !-----------------------------------------------------------------------------
  subroutine solve_gmres(ns, mesh, cfg, fields_old, dt, b, x, iters)
    ! Déclaration de variable locale / paramètre de calcul
    type(navier_stokes_t), intent(inout) :: ns
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(in)    :: fields_old
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: dt
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: b(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(inout)            :: x(:)
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(out)               :: iters

    ! Déclaration de variable locale / paramètre de calcul
    integer, parameter :: m = 30
    ! Déclaration de variable locale / paramètre de calcul
    integer :: n, max_iter, total_iters, i, j, k
    ! Déclaration de variable locale / paramètre de calcul
    real(dp) :: tol, r0_norm, beta_val, r_norm, h_val, temp, cs, sn
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: b_hat(:), r(:), w(:), g(:), y(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), allocatable :: V(:, :), H(:, :), c_rot(:), s_rot(:)

    ! Affectation et calcul numérique
    n = ns%n_owned_total
    ! Affectation et calcul numérique
    tol = cfg%tol
    ! Affectation et calcul numérique
    max_iter = cfg%max_iter
    ! Affectation et calcul numérique
    iters = max_iter

    ! Allocation dynamique de tableau contigu en mémoire
    allocate(b_hat(n), r(n), w(n), g(m + 1), y(m))
    ! Allocation dynamique de tableau contigu en mémoire
    allocate(V(n, m + 1), H(m + 1, m), c_rot(m), s_rot(m))

    ! Appel de sous-programme modulaire
    call apply_preconditioner(ns, mesh, cfg, b, b_hat, fields_old, dt)

    ! Affectation et calcul numérique
    total_iters = 0
    ! Évaluation de la norme du résidu ou de l'erreur numérique
    r0_norm = 1.0_dp

    ! Boucle d'itération numérique
    do while (total_iters < max_iter)
      ! Appel de sous-programme modulaire
      call apply_PA(ns, mesh, cfg, fields_old, dt, x, r)
      ! Affectation et calcul numérique
      r(1:n) = b_hat(1:n) - r(1:n)

      ! Affectation et calcul numérique
      beta_val = global_norm2(mesh, r, n)
      ! Évaluation de la condition logique
      if (total_iters == 0) then
        ! Évaluation de la condition logique
        if (beta_val > 1.0e-14_dp) then
          ! Évaluation de la norme du résidu ou de l'erreur numérique
          r0_norm = beta_val
        ! Branche par défaut si condition non satisfaite
        else
          ! Évaluation de la norme du résidu ou de l'erreur numérique
          r0_norm = 1.0_dp
        end if
      end if

      ! Évaluation de la condition logique
      if (beta_val / r0_norm < tol .or. beta_val < 1.0e-13_dp) then
        ! Affectation et calcul numérique
        iters = total_iters
        ! Libération de la mémoire allouée
        deallocate(b_hat, r, w, g, y, V, H, c_rot, s_rot)
        ! Retour à la procédure appelante
        return
      end if

      ! Affectation et calcul numérique
      V(1:n, 1) = r(1:n) / beta_val
      ! Affectation et calcul numérique
      g = 0.0_dp
      ! Affectation et calcul numérique
      g(1) = beta_val
      ! Affectation et calcul numérique
      H = 0.0_dp

      ! Boucle spatiale sur les cellules locales selon l'axe vertical Y (ordonnées)
      do j = 1, min(m, max_iter - total_iters)
        ! Affectation et calcul numérique
        total_iters = total_iters + 1

        ! Appel de sous-programme modulaire
        call apply_PA(ns, mesh, cfg, fields_old, dt, V(1:n, j), w)

        ! Orthogonalisation Modified Gram-Schmidt
        do i = 1, j
          ! Affectation et calcul numérique
          H(i, j) = global_dot_product(mesh, w, V(1:n, i), n)
          ! Affectation et calcul numérique
          w(1:n) = w(1:n) - H(i, j) * V(1:n, i)
        end do

        ! Affectation et calcul numérique
        H(j + 1, j) = global_norm2(mesh, w, n)
        ! Évaluation de la condition logique
        if (H(j + 1, j) > 1.0e-30_dp) then
          ! Affectation et calcul numérique
          V(1:n, j + 1) = w(1:n) / H(j + 1, j)
        end if

        ! Application des rotations de Givens précédentes
        do i = 1, j - 1
          ! Affectation et calcul numérique
          temp = c_rot(i) * H(i, j) + s_rot(i) * H(i + 1, j)
          ! Affectation et calcul numérique
          H(i + 1, j) = -s_rot(i) * H(i, j) + c_rot(i) * H(i + 1, j)
          ! Affectation et calcul numérique
          H(i, j) = temp
        end do

        ! Calcul de la nouvelle rotation de Givens
        if (abs(H(j + 1, j)) < 1.0e-30_dp) then
          ! Affectation et calcul numérique
          c_rot(j) = 1.0_dp
          ! Affectation et calcul numérique
          s_rot(j) = 0.0_dp
        ! Branche conditionnelle alternative
        else if (abs(H(j, j)) > abs(H(j + 1, j))) then
          ! Affectation et calcul numérique
          temp = H(j + 1, j) / H(j, j)
          ! Affectation et calcul numérique
          c_rot(j) = 1.0_dp / sqrt(1.0_dp + temp * temp)
          ! Affectation et calcul numérique
          s_rot(j) = temp * c_rot(j)
        ! Branche par défaut si condition non satisfaite
        else
          ! Affectation et calcul numérique
          temp = H(j, j) / H(j + 1, j)
          ! Affectation et calcul numérique
          s_rot(j) = 1.0_dp / sqrt(1.0_dp + temp * temp)
          ! Affectation et calcul numérique
          c_rot(j) = temp * s_rot(j)
        end if

        ! Affectation et calcul numérique
        H(j, j) = c_rot(j) * H(j, j) + s_rot(j) * H(j + 1, j)
        ! Affectation et calcul numérique
        H(j + 1, j) = 0.0_dp

        ! Affectation et calcul numérique
        g(j + 1) = -s_rot(j) * g(j)
        ! Affectation et calcul numérique
        g(j)     =  c_rot(j) * g(j)

        ! Évaluation de la norme du résidu ou de l'erreur numérique
        r_norm = abs(g(j + 1))
        ! Évaluation de la condition logique
        if (r_norm / r0_norm < tol .or. r_norm < 1.0e-13_dp .or. j == m) then
          ! Résolution du système triangulaire supérieur H * y = g
          do k = j, 1, -1
            ! Affectation et calcul numérique
            y(k) = g(k)
            ! Boucle spatiale selon l'axe horizontal X (accès contigu colonne-major)
            do i = k + 1, j
              ! Affectation et calcul numérique
              y(k) = y(k) - H(k, i) * y(i)
            end do
            ! Affectation et calcul numérique
            if (abs(H(k, k)) > 1.0e-30_dp) y(k) = y(k) / H(k, k)
          end do

          ! Mise à jour de la solution x = x + V * y
          do i = 1, j
            ! Affectation et calcul numérique
            x(1:n) = x(1:n) + y(i) * V(1:n, i)
          end do
          exit
        end if
      end do
    end do

    ! Affectation et calcul numérique
    iters = total_iters
    ! Libération de la mémoire allouée
    deallocate(b_hat, r, w, g, y, V, H, c_rot, s_rot)
  end subroutine solve_gmres

  !-----------------------------------------------------------------------------
  ! Solveur MINRES (Paige & Saunders 1975) pour opérateurs symétriques indéfinis
  ! Repose sur la tridiagonalisation de Lanczos et les rotations de Givens
  !-----------------------------------------------------------------------------
  subroutine solve_minres(ns, mesh, cfg, fields_old, dt, b, x, iters)
    type(navier_stokes_t), intent(inout) :: ns
    type(mesh_2d_t), intent(in)        :: mesh
    type(config_t), intent(in)         :: cfg
    type(flow_fields_t), intent(in)    :: fields_old
    real(dp), intent(in)               :: dt
    real(dp), intent(in)               :: b(:)
    real(dp), intent(inout)            :: x(:)
    integer, intent(out)               :: iters

    integer :: n, i, iter
    real(dp) :: beta1, alpha, beta, beta_next, delta, gamma, c_next, s_next
    real(dp) :: c, s, c_old, s_old, phi
    real(dp), allocatable :: r(:), b_hat(:), x_best(:)
    real(dp), allocatable :: v_old(:), v(:), v_next(:)
    real(dp), allocatable :: w_oold(:), w_old(:), w(:)

    n = ns%n_owned_total
    iters = 0
    if (n <= 0) return

    allocate(r(n), b_hat(n), x_best(n))
    allocate(v_old(n), v(n), v_next(n))
    allocate(w_oold(n), w_old(n), w(n))
    x_best = x

    ! Calcul du résidu préconditionné initial : r = P^{-1} b - P^{-1} A x
    call apply_PA(ns, mesh, cfg, fields_old, dt, x, r)
    call apply_preconditioner(ns, mesh, cfg, b, b_hat, fields_old, dt)
    do i = 1, n
      r(i) = b_hat(i) - r(i)
    end do

    beta1 = global_norm2(mesh, r, n)
    if (beta1 < 1.0e-12_dp) then
      iters = 0
      deallocate(r, b_hat, x_best, v_old, v, v_next, w_oold, w_old, w)
      return
    end if

    do i = 1, n
      v(i) = r(i) / beta1
    end do
    v_old = 0.0_dp
    w_oold = 0.0_dp
    w_old = 0.0_dp
    w = 0.0_dp

    c_old = 1.0_dp
    s_old = 0.0_dp
    c = 1.0_dp
    s = 0.0_dp
    phi = beta1
    beta = 0.0_dp

    do iter = 1, cfg%max_iter
      call apply_PA(ns, mesh, cfg, fields_old, dt, v, v_next)
      alpha = global_dot_product(mesh, v, v_next, n)

      do i = 1, n
        v_next(i) = v_next(i) - (alpha * v(i) + beta * v_old(i))
      end do
      beta_next = global_norm2(mesh, v_next, n)

      delta = c * alpha - s * c_old * beta
      gamma = sqrt(delta * delta + beta_next * beta_next)
      if (ieee_is_nan(gamma) .or. .not. ieee_is_finite(gamma) .or. gamma < 1.0e-300_dp) then
        if (mesh%rank == 0) then
          write(*, '(A,I0,A)') " [ERREUR MINRES] Rupture/instabilite a l'iteration ", iter, &
                               " (operateur/preconditionneur non symetrique)."
        end if
        x = x_best
        iters = iter
        deallocate(r, b_hat, x_best, v_old, v, v_next, w_oold, w_old, w)
        return
      end if
      c_next = delta / gamma
      s_next = beta_next / gamma

      do i = 1, n
        w(i) = (v(i) - (c * s_old * beta) * w_oold(i) - (s * alpha + c * c_old * beta) * w_old(i)) / gamma
        x(i) = x(i) + (c_next * phi) * w(i)
      end do

      phi = -s_next * phi
      if (ieee_is_nan(phi) .or. .not. ieee_is_finite(phi) .or. abs(phi) > 1.0e50_dp * (beta1 + 1.0_dp)) then
        if (mesh%rank == 0) then
          write(*, '(A,I0,A)') " [ERREUR MINRES] Divergence/NaN detectee a l'iteration ", iter, &
                               " (restauration du dernier itere borne)."
        end if
        x = x_best
        iters = iter
        deallocate(r, b_hat, x_best, v_old, v, v_next, w_oold, w_old, w)
        return
      end if
      x_best = x
      if (abs(phi) / beta1 < cfg%tol .or. abs(phi) < 1.0e-13_dp) then
        iters = iter
        deallocate(r, b_hat, x_best, v_old, v, v_next, w_oold, w_old, w)
        return
      end if

      w_oold = w_old
      w_old = w
      v_old = v
      if (beta_next < 1.0e-300_dp) then
        iters = iter
        deallocate(r, b_hat, x_best, v_old, v, v_next, w_oold, w_old, w)
        return
      end if
      do i = 1, n
        v(i) = v_next(i) / beta_next
      end do
      beta = beta_next
      c_old = c
      s_old = s
      c = c_next
      s = s_next
    end do

    iters = cfg%max_iter
    deallocate(r, b_hat, x_best, v_old, v, v_next, w_oold, w_old, w)
  end subroutine solve_minres

  !-----------------------------------------------------------------------------
  ! Aiguilleur principal de solveur linéaire
  !-----------------------------------------------------------------------------
  subroutine solve_linear_system(ns, mesh, cfg, fields_old, dt, b, x, iters)
    ! Déclaration de variable locale / paramètre de calcul
    type(navier_stokes_t), intent(inout) :: ns
    ! Déclaration de variable locale / paramètre de calcul
    type(mesh_2d_t), intent(in)        :: mesh
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(in)         :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    type(flow_fields_t), intent(in)    :: fields_old
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: dt
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(in)               :: b(:)
    ! Déclaration de variable locale / paramètre de calcul
    real(dp), intent(inout)            :: x(:)
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(out)               :: iters

    select case (cfg%linear_solver)
    case (LINEAR_BICGSTAB2)
      ! Appel de sous-programme modulaire
      call solve_bicgstab2(ns, mesh, cfg, fields_old, dt, b, x, iters)
    case (LINEAR_BICGSTAB)
      ! Appel de sous-programme modulaire
      call solve_bicgstab(ns, mesh, cfg, fields_old, dt, b, x, iters)
    case (LINEAR_CG)
      ! Appel de sous-programme modulaire
      call solve_cg(ns, mesh, cfg, fields_old, dt, b, x, iters)
    case (LINEAR_GMRES)
      ! Appel de sous-programme modulaire
      call solve_gmres(ns, mesh, cfg, fields_old, dt, b, x, iters)
    case (LINEAR_MINRES)
      ! Appel de sous-programme modulaire MINRES
      call solve_minres(ns, mesh, cfg, fields_old, dt, b, x, iters)
    case (LINEAR_DIRECT)
      ! Appel du solveur direct exact par décomposition LU
      call solve_direct(ns, mesh, cfg, fields_old, dt, b, x, iters)
    case default
      ! Appel de sous-programme modulaire
      call solve_bicgstab2(ns, mesh, cfg, fields_old, dt, b, x, iters)
    end select
  end subroutine solve_linear_system

  !-----------------------------------------------------------------------------
  ! Solveur Direct Exact par Décomposition LU (Équivalent MUMPS / LAPACK DGETRF + DGETRS)
  !-----------------------------------------------------------------------------
  subroutine solve_direct(ns, mesh, cfg, fields_old, dt, b, x, iters)
    type(navier_stokes_t), intent(in) :: ns
    type(mesh_2d_t), intent(in)        :: mesh
    type(config_t), intent(in)         :: cfg
    type(flow_fields_t), intent(in)    :: fields_old
    real(dp), intent(in)               :: dt
    real(dp), intent(in)               :: b(:)
    real(dp), intent(inout)            :: x(:)
    integer, intent(out)               :: iters

    integer :: n, j, info
    real(dp), allocatable :: col(:), e(:)
    real(dp), allocatable, save :: A_cached(:,:)
    integer, allocatable, save :: ipiv_cached(:)
    integer, save :: cached_n = 0
    real(dp), save :: cached_dt = 0.0_dp
    logical, save :: is_factored = .false.
    logical :: can_use_cache

    n = ns%n_owned_total
    iters = 1
    if (n <= 0) return

    ! Le cache n'est autorisé QUE pour un système stationnaire/linéaire à matrice strictement constante
    can_use_cache = (.not. cfg%enable_two_phase) .and. (.not. cfg%enable_convection) .and. &
                    (.not. cfg%compressible) .and. (.not. cfg%enable_energy) .and. &
                    (cfg%viscosity_model == VISC_CONSTANT) .and. &
                    ((.not. cfg%biofilm%enabled) .or. (trim(cfg%biofilm%rheology_model) == "NONE"))

    if (.not. can_use_cache .or. .not. is_factored .or. cached_n /= n .or. abs(cached_dt - dt) > 1.0e-14_dp) then
       if (allocated(A_cached)) deallocate(A_cached)
       if (allocated(ipiv_cached)) deallocate(ipiv_cached)
       allocate(A_cached(n, n), ipiv_cached(n), col(n), e(n))
       e = 0.0_dp

       ! 1. Assemblage complet de la matrice du système par colonnes
       do j = 1, n
          e(j) = 1.0_dp
          call ns%apply_system_matrix(mesh, cfg, fields_old, dt, e, col)
          e(j) = 0.0_dp
          A_cached(:, j) = col(:)
       end do

       ! 2. Factorisation LU directe par LAPACK DGETRF
       call dgetrf(n, n, A_cached, n, ipiv_cached, info)
       if (info == 0) then
          cached_n = n
          cached_dt = dt
          is_factored = can_use_cache
       else
          print *, "ERREUR DGETRF: info =", info
       end if
       deallocate(col, e)
    end if

    ! 3. Résolution directe par substitution avant-arrière LAPACK DGETRS
    x = b
    call dgetrs('N', n, 1, A_cached, n, ipiv_cached, x, n, info)
    if (info /= 0) then
       print *, "ERREUR DGETRS: info =", info
    end if
  end subroutine solve_direct

  !-----------------------------------------------------------------------------
  ! Helpers privés SSOR parallèles MPI pour Schur, Fu et Fv
  !-----------------------------------------------------------------------------
  subroutine ssor_solve_p(ns, mesh, nx, ny, zp_2d, rp_2d, n_sweeps, omega, need_sync)
    type(navier_stokes_t), intent(in) :: ns
    type(mesh_2d_t), intent(in)       :: mesh
    integer, intent(in)               :: nx, ny, n_sweeps
    real(dp), intent(in)              :: zp_2d(nx, ny), omega
    real(dp), intent(out)             :: rp_2d(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    logical, intent(in)               :: need_sync
    integer  :: sweep, i, j
    real(dp) :: val, d

    rp_2d = 0.0_dp
    do sweep = 1, n_sweeps
      if (need_sync .and. sweep > 1) call sync_cell_scalar(mesh, rp_2d)
      do j = 1, ny
        do i = 1, nx
          d = ns%schur_aP(i, j)
          if (abs(d) < 1.0e-30_dp) d = 1.0_dp
          val = zp_2d(i, j)
          if (ns%schur_aW(i, j) /= 0.0_dp) val = val + ns%schur_aW(i, j) * rp_2d(i - 1, j)
          if (ns%schur_aE(i, j) /= 0.0_dp) val = val + ns%schur_aE(i, j) * rp_2d(i + 1, j)
          if (ns%schur_aS(i, j) /= 0.0_dp) val = val + ns%schur_aS(i, j) * rp_2d(i, j - 1)
          if (ns%schur_aN(i, j) /= 0.0_dp) val = val + ns%schur_aN(i, j) * rp_2d(i, j + 1)
          rp_2d(i, j) = (1.0_dp - omega) * rp_2d(i, j) + omega * (val / d)
        end do
      end do
      if (need_sync) call sync_cell_scalar(mesh, rp_2d)
      do j = ny, 1, -1
        do i = nx, 1, -1
          d = ns%schur_aP(i, j)
          if (abs(d) < 1.0e-30_dp) d = 1.0_dp
          val = zp_2d(i, j)
          if (ns%schur_aW(i, j) /= 0.0_dp) val = val + ns%schur_aW(i, j) * rp_2d(i - 1, j)
          if (ns%schur_aE(i, j) /= 0.0_dp) val = val + ns%schur_aE(i, j) * rp_2d(i + 1, j)
          if (ns%schur_aS(i, j) /= 0.0_dp) val = val + ns%schur_aS(i, j) * rp_2d(i, j - 1)
          if (ns%schur_aN(i, j) /= 0.0_dp) val = val + ns%schur_aN(i, j) * rp_2d(i, j + 1)
          rp_2d(i, j) = (1.0_dp - omega) * rp_2d(i, j) + omega * (val / d)
        end do
      end do
    end do
  end subroutine ssor_solve_p

  subroutine ssor_solve_u(ns, mesh, u_nx, ny, rhs_u, ru_2d, n_sweeps, omega, need_sync)
    type(navier_stokes_t), intent(in) :: ns
    type(mesh_2d_t), intent(in)       :: mesh
    integer, intent(in)               :: u_nx, ny, n_sweeps
    real(dp), intent(in)              :: rhs_u(:), omega
    real(dp), intent(out)             :: ru_2d(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    logical, intent(in)               :: need_sync
    integer  :: sweep, i, j, dof
    real(dp) :: val, d

    ru_2d = 0.0_dp
    do sweep = 1, n_sweeps
      if (need_sync .and. sweep > 1) call sync_u(mesh, ru_2d)
      do j = 1, ny
        do i = 1, u_nx
          dof = (j - 1) * u_nx + i
          d = ns%u_aP(dof)
          if (abs(d) < 1.0e-30_dp) d = 1.0_dp
          val = rhs_u(dof)
          if (ns%u_aW(dof) /= 0.0_dp) val = val + ns%u_aW(dof) * ru_2d(i - 1, j)
          if (ns%u_aE(dof) /= 0.0_dp) val = val + ns%u_aE(dof) * ru_2d(i + 1, j)
          if (ns%u_aS(dof) /= 0.0_dp) val = val + ns%u_aS(dof) * ru_2d(i, j - 1)
          if (ns%u_aN(dof) /= 0.0_dp) val = val + ns%u_aN(dof) * ru_2d(i, j + 1)
          ru_2d(i, j) = (1.0_dp - omega) * ru_2d(i, j) + omega * (val / d)
        end do
      end do
      if (need_sync) call sync_u(mesh, ru_2d)
      do j = ny, 1, -1
        do i = u_nx, 1, -1
          dof = (j - 1) * u_nx + i
          d = ns%u_aP(dof)
          if (abs(d) < 1.0e-30_dp) d = 1.0_dp
          val = rhs_u(dof)
          if (ns%u_aW(dof) /= 0.0_dp) val = val + ns%u_aW(dof) * ru_2d(i - 1, j)
          if (ns%u_aE(dof) /= 0.0_dp) val = val + ns%u_aE(dof) * ru_2d(i + 1, j)
          if (ns%u_aS(dof) /= 0.0_dp) val = val + ns%u_aS(dof) * ru_2d(i, j - 1)
          if (ns%u_aN(dof) /= 0.0_dp) val = val + ns%u_aN(dof) * ru_2d(i, j + 1)
          ru_2d(i, j) = (1.0_dp - omega) * ru_2d(i, j) + omega * (val / d)
        end do
      end do
    end do
  end subroutine ssor_solve_u

  subroutine ssor_solve_v(ns, mesh, nx, v_ny, rhs_v, rv_2d, n_sweeps, omega, need_sync)
    type(navier_stokes_t), intent(in) :: ns
    type(mesh_2d_t), intent(in)       :: mesh
    integer, intent(in)               :: nx, v_ny, n_sweeps
    real(dp), intent(in)              :: rhs_v(:), omega
    real(dp), intent(out)             :: rv_2d(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    logical, intent(in)               :: need_sync
    integer  :: sweep, i, j, dof
    real(dp) :: val, d

    rv_2d = 0.0_dp
    do sweep = 1, n_sweeps
      if (need_sync .and. sweep > 1) call sync_v(mesh, rv_2d)
      do j = 1, v_ny
        do i = 1, nx
          dof = (j - 1) * nx + i
          d = ns%v_aP(dof)
          if (abs(d) < 1.0e-30_dp) d = 1.0_dp
          val = rhs_v(dof)
          if (ns%v_aW(dof) /= 0.0_dp) val = val + ns%v_aW(dof) * rv_2d(i - 1, j)
          if (ns%v_aE(dof) /= 0.0_dp) val = val + ns%v_aE(dof) * rv_2d(i + 1, j)
          if (ns%v_aS(dof) /= 0.0_dp) val = val + ns%v_aS(dof) * rv_2d(i, j - 1)
          if (ns%v_aN(dof) /= 0.0_dp) val = val + ns%v_aN(dof) * rv_2d(i, j + 1)
          rv_2d(i, j) = (1.0_dp - omega) * rv_2d(i, j) + omega * (val / d)
        end do
      end do
      if (need_sync) call sync_v(mesh, rv_2d)
      do j = v_ny, 1, -1
        do i = nx, 1, -1
          dof = (j - 1) * nx + i
          d = ns%v_aP(dof)
          if (abs(d) < 1.0e-30_dp) d = 1.0_dp
          val = rhs_v(dof)
          if (ns%v_aW(dof) /= 0.0_dp) val = val + ns%v_aW(dof) * rv_2d(i - 1, j)
          if (ns%v_aE(dof) /= 0.0_dp) val = val + ns%v_aE(dof) * rv_2d(i + 1, j)
          if (ns%v_aS(dof) /= 0.0_dp) val = val + ns%v_aS(dof) * rv_2d(i, j - 1)
          if (ns%v_aN(dof) /= 0.0_dp) val = val + ns%v_aN(dof) * rv_2d(i, j + 1)
          rv_2d(i, j) = (1.0_dp - omega) * rv_2d(i, j) + omega * (val / d)
        end do
      end do
    end do
  end subroutine ssor_solve_v

  subroutine solve_5pt_ilu0_1d(nx_l, ny_l, aW, aS, aN, aE, ilu_inv, rhs, sol)
    integer,  intent(in)  :: nx_l, ny_l
    real(dp), intent(in)  :: aW(:), aS(:), aN(:), aE(:), ilu_inv(:), rhs(:)
    real(dp), intent(out) :: sol(:)
    integer  :: i, j, dof
    real(dp) :: s

    do j = 1, ny_l
      do i = 1, nx_l
        dof = (j - 1) * nx_l + i
        s = rhs(dof)
        if (j > 1) s = s + aS(dof) * ilu_inv(dof - nx_l) * sol(dof - nx_l)
        if (i > 1) s = s + aW(dof) * ilu_inv(dof - 1)    * sol(dof - 1)
        sol(dof) = s
      end do
    end do
    do j = ny_l, 1, -1
      do i = nx_l, 1, -1
        dof = (j - 1) * nx_l + i
        s = sol(dof)
        if (i < nx_l) s = s + aE(dof) * sol(dof + 1)
        if (j < ny_l) s = s + aN(dof) * sol(dof + nx_l)
        sol(dof) = s * ilu_inv(dof)
      end do
    end do
  end subroutine solve_5pt_ilu0_1d

  subroutine solve_5pt_ilu0_2d(nx_l, ny_l, aW, aS, aN, aE, ilu_inv, rhs, sol)
    integer,  intent(in)  :: nx_l, ny_l
    real(dp), intent(in)  :: aW(:, :), aS(:, :), aN(:, :), aE(:, :), ilu_inv(:), rhs(:)
    real(dp), intent(out) :: sol(:)
    integer  :: i, j, dof
    real(dp) :: s

    do j = 1, ny_l
      do i = 1, nx_l
        dof = (j - 1) * nx_l + i
        s = rhs(dof)
        if (j > 1) s = s + aS(i, j) * ilu_inv(dof - nx_l) * sol(dof - nx_l)
        if (i > 1) s = s + aW(i, j) * ilu_inv(dof - 1)    * sol(dof - 1)
        sol(dof) = s
      end do
    end do
    do j = ny_l, 1, -1
      do i = nx_l, 1, -1
        dof = (j - 1) * nx_l + i
        s = sol(dof)
        if (i < nx_l) s = s + aE(i, j) * sol(dof + 1)
        if (j < ny_l) s = s + aN(i, j) * sol(dof + nx_l)
        sol(dof) = s * ilu_inv(dof)
      end do
    end do
  end subroutine solve_5pt_ilu0_2d

end module module_linear_solvers
