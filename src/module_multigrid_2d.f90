!===============================================================================
! Module      : module_multigrid_2d
! Description : Solveur et préconditionneur Multigrille Géométrique 2D (GMG
!               V-cycle) parallèle MPI-3 pour opérateurs elliptiques 5-points
!               (complément de Schur, PCD, blocs vitesse Fu / Fv).
!               - Semi-grossissement automatique par axe pair en parallèle MPI
!               - Lissage Red-Black Gauss-Seidel (RB-GS) à parité globale
!                 (i_g + j_g) mod 2 invariante par partition MPI
!               - Restriction conservative par volumes finis & prolongation
!                 constante par blocs avec mise à l'échelle exacte 2D
!               - Zero-Allocation durant les cycles V
! Standard    : Fortran 2018 / MPI-3
!===============================================================================
module module_multigrid_2d
  use module_precision, only: dp
  use module_mesh,      only: mesh_2d_t
  use module_mpi_comm,  only: exchange_halos_scalar, global_sum, global_all_logical
  implicit none
  private

  public :: mg_level_2d_t, mg_2d_t
  public :: mg_init_2d, mg_update_operator_2d, mg_vcycle_2d, mg_destroy_2d
  public :: rb_gs_5pt_2d

  type :: mg_level_2d_t
     type(mesh_2d_t)       :: mesh
     logical               :: coarsen_x = .false.
     logical               :: coarsen_y = .false.
     real(dp), allocatable :: aW(:, :), aE(:, :)
     real(dp), allocatable :: aS(:, :), aN(:, :)
     real(dp), allocatable :: aP(:, :)
     real(dp), allocatable :: x(:, :), b(:, :), r(:, :)
  end type mg_level_2d_t

  type :: mg_2d_t
     integer :: n_levels      = 0
     integer :: nu_pre        = 2
     integer :: nu_post       = 2
     integer :: coarse_sweeps = 16
     real(dp) :: omega        = 1.0_dp
     logical :: zero_mean     = .false.
     logical :: is_init       = .false.
     type(mg_level_2d_t), allocatable :: lvl(:)
  end type mg_2d_t

contains

  subroutine alloc_level_arrays(lv)
    type(mg_level_2d_t), intent(inout) :: lv
    integer :: nx, ny

    nx = lv%mesh%nx_local
    ny = lv%mesh%ny_local

    allocate(lv%aW(nx, ny), source=0.0_dp)
    allocate(lv%aE(nx, ny), source=0.0_dp)
    allocate(lv%aS(nx, ny), source=0.0_dp)
    allocate(lv%aN(nx, ny), source=0.0_dp)
    allocate(lv%aP(nx, ny), source=1.0_dp)

    allocate(lv%x(0:nx+1, 0:ny+1), source=0.0_dp)
    allocate(lv%b(nx, ny),         source=0.0_dp)
    allocate(lv%r(nx, ny),         source=0.0_dp)
  end subroutine alloc_level_arrays

  subroutine mg_init_2d(mg, fine_mesh, max_levels, nu_pre, nu_post, coarse_sweeps, omega, zero_mean)
    type(mg_2d_t),   intent(inout) :: mg
    type(mesh_2d_t), intent(in)    :: fine_mesh
    integer,         intent(in)    :: max_levels, nu_pre, nu_post, coarse_sweeps
    real(dp),        intent(in)    :: omega
    logical,         intent(in)    :: zero_mean

    integer :: l, n_max, nx_l, ny_l, nx_g, ny_g
    logical :: cx, cy
    type(mesh_2d_t), allocatable :: meshes(:)
    logical,         allocatable :: c_flags(:, :)

    call mg_destroy_2d(mg)

    n_max = max(1, max_levels)
    allocate(meshes(n_max), c_flags(2, n_max))
    c_flags = .false.

    meshes(1) = fine_mesh
    mg%n_levels = 1

    do l = 1, n_max - 1
      nx_l = meshes(l)%nx_local
      ny_l = meshes(l)%ny_local

      cx = global_all_logical(fine_mesh, nx_l >= 2 .and. mod(nx_l, 2) == 0)
      cy = global_all_logical(fine_mesh, ny_l >= 2 .and. mod(ny_l, 2) == 0)
      if (.not. (cx .or. cy)) exit

      c_flags(1, l) = cx
      c_flags(2, l) = cy

      meshes(l + 1) = meshes(l)
      if (cx) then
        nx_g = meshes(l)%nx_global / 2
        meshes(l + 1)%nx_global      = nx_g
        meshes(l + 1)%nx_local       = nx_l / 2
        meshes(l + 1)%i_start_global = (meshes(l)%i_start_global - 1) / 2 + 1
        meshes(l + 1)%dx             = 2.0_dp * meshes(l)%dx
      end if
      if (cy) then
        ny_g = meshes(l)%ny_global / 2
        meshes(l + 1)%ny_global      = ny_g
        meshes(l + 1)%ny_local       = ny_l / 2
        meshes(l + 1)%j_start_global = (meshes(l)%j_start_global - 1) / 2 + 1
        meshes(l + 1)%dy             = 2.0_dp * meshes(l)%dy
      end if

      mg%n_levels = l + 1
      if (meshes(l + 1)%nx_global <= 2 .and. meshes(l + 1)%ny_global <= 2) exit
    end do

    allocate(mg%lvl(mg%n_levels))
    do l = 1, mg%n_levels
      mg%lvl(l)%mesh      = meshes(l)
      mg%lvl(l)%coarsen_x = c_flags(1, l)
      mg%lvl(l)%coarsen_y = c_flags(2, l)
      call alloc_level_arrays(mg%lvl(l))
    end do

    mg%nu_pre        = max(1, nu_pre)
    mg%nu_post       = max(1, nu_post)
    mg%coarse_sweeps = max(4, coarse_sweeps)
    mg%omega         = omega
    mg%zero_mean     = zero_mean
    mg%is_init       = .true.
  end subroutine mg_init_2d

  subroutine mg_update_operator_2d(mg, aW, aE, aS, aN, aP)
    type(mg_2d_t), intent(inout) :: mg
    real(dp),      intent(in)    :: aW(:, :), aE(:, :)
    real(dp),      intent(in)    :: aS(:, :), aN(:, :)
    real(dp),      intent(in)    :: aP(:, :)

    integer  :: l, ic, jc, nx_c, ny_c, i0, i1, j0, j1, i, j
    real(dp) :: sx, sy, sum_w, sum_e, sum_s, sum_n, sum_m, m_f, s_m

    if (.not. mg%is_init) return

    mg%lvl(1)%aW = aW
    mg%lvl(1)%aE = aE
    mg%lvl(1)%aS = aS
    mg%lvl(1)%aN = aN
    mg%lvl(1)%aP = aP

    do l = 1, mg%n_levels - 1
      nx_c = mg%lvl(l + 1)%mesh%nx_local
      ny_c = mg%lvl(l + 1)%mesh%ny_local

      sx = merge(0.5_dp, 1.0_dp, mg%lvl(l)%coarsen_x)
      sy = merge(0.5_dp, 1.0_dp, mg%lvl(l)%coarsen_y)
      s_m = 0.5_dp * (sx + sy)

      do jc = 1, ny_c
        j0 = merge(2 * jc - 1, jc, mg%lvl(l)%coarsen_y)
        j1 = merge(2 * jc,     jc, mg%lvl(l)%coarsen_y)
        do ic = 1, nx_c
          i0 = merge(2 * ic - 1, ic, mg%lvl(l)%coarsen_x)
          i1 = merge(2 * ic,     ic, mg%lvl(l)%coarsen_x)

          sum_w = 0.0_dp; sum_e = 0.0_dp
          do j = j0, j1
            sum_w = sum_w + mg%lvl(l)%aW(i0, j)
            sum_e = sum_e + mg%lvl(l)%aE(i1, j)
          end do

          sum_s = 0.0_dp; sum_n = 0.0_dp
          do i = i0, i1
            sum_s = sum_s + mg%lvl(l)%aS(i, j0)
            sum_n = sum_n + mg%lvl(l)%aN(i, j1)
          end do

          sum_m = 0.0_dp
          do j = j0, j1
            do i = i0, i1
              m_f = mg%lvl(l)%aP(i, j) - (mg%lvl(l)%aW(i, j) + mg%lvl(l)%aE(i, j) + &
                                          mg%lvl(l)%aS(i, j) + mg%lvl(l)%aN(i, j))
              sum_m = sum_m + max(0.0_dp, m_f)
            end do
          end do

          mg%lvl(l + 1)%aW(ic, jc) = sx * sum_w
          mg%lvl(l + 1)%aE(ic, jc) = sx * sum_e
          mg%lvl(l + 1)%aS(ic, jc) = sy * sum_s
          mg%lvl(l + 1)%aN(ic, jc) = sy * sum_n
          mg%lvl(l + 1)%aP(ic, jc) = mg%lvl(l + 1)%aW(ic, jc) + mg%lvl(l + 1)%aE(ic, jc) + &
                                     mg%lvl(l + 1)%aS(ic, jc) + mg%lvl(l + 1)%aN(ic, jc) + &
                                     s_m * sum_m
          if (mg%lvl(l + 1)%aP(ic, jc) <= 1.0e-30_dp) mg%lvl(l + 1)%aP(ic, jc) = 1.0_dp
        end do
      end do
    end do
  end subroutine mg_update_operator_2d

  subroutine rb_gs_smooth_2d(lv, n_sweeps, omega, skip_first_sync)
    type(mg_level_2d_t), intent(inout) :: lv
    integer,             intent(in)    :: n_sweeps
    real(dp),            intent(in)    :: omega
    logical,             intent(in), optional :: skip_first_sync

    integer  :: sweep, color, i, j, nx, ny, ig0, jg0, i_start
    real(dp) :: rhs_eff, x_new, om1
    logical  :: skip0

    nx  = lv%mesh%nx_local
    ny  = lv%mesh%ny_local
    ig0 = lv%mesh%i_start_global - 1
    jg0 = lv%mesh%j_start_global - 1
    om1 = 1.0_dp - omega
    skip0 = .false.
    if (present(skip_first_sync)) skip0 = skip_first_sync

    do sweep = 1, n_sweeps
      do color = 0, 1
        if (.not. (skip0 .and. sweep == 1 .and. color == 0)) then
          call exchange_halos_scalar(lv%x, lv%mesh)
        end if
        do j = 1, ny
          i_start = 1 + mod(color + ig0 + jg0 + j + 1, 2)
          do i = i_start, nx, 2
            rhs_eff = lv%b(i, j) &
                    + lv%aW(i, j) * lv%x(i - 1, j) + lv%aE(i, j) * lv%x(i + 1, j) &
                    + lv%aS(i, j) * lv%x(i, j - 1) + lv%aN(i, j) * lv%x(i, j + 1)
            x_new = rhs_eff / lv%aP(i, j)
            lv%x(i, j) = om1 * lv%x(i, j) + omega * x_new
          end do
        end do
      end do
    end do
  end subroutine rb_gs_smooth_2d

  subroutine compute_residual_and_restrict(fine, coarse)
    type(mg_level_2d_t), intent(inout) :: fine, coarse
    integer  :: i, j, nx, ny, ic, jc, nx_c, ny_c, i0, i1, j0, j1
    real(dp) :: ax, s

    nx = fine%mesh%nx_local
    ny = fine%mesh%ny_local
    call exchange_halos_scalar(fine%x, fine%mesh)

    do j = 1, ny
      do i = 1, nx
        ax = fine%aP(i, j) * fine%x(i, j) &
           - fine%aW(i, j) * fine%x(i - 1, j) - fine%aE(i, j) * fine%x(i + 1, j) &
           - fine%aS(i, j) * fine%x(i, j - 1) - fine%aN(i, j) * fine%x(i, j + 1)
        fine%r(i, j) = fine%b(i, j) - ax
      end do
    end do

    nx_c = coarse%mesh%nx_local
    ny_c = coarse%mesh%ny_local
    do jc = 1, ny_c
      j0 = merge(2 * jc - 1, jc, fine%coarsen_y)
      j1 = merge(2 * jc,     jc, fine%coarsen_y)
      do ic = 1, nx_c
        i0 = merge(2 * ic - 1, ic, fine%coarsen_x)
        i1 = merge(2 * ic,     ic, fine%coarsen_x)
        s = 0.0_dp
        do j = j0, j1
          do i = i0, i1
            s = s + fine%r(i, j)
          end do
        end do
        coarse%b(ic, jc) = s
      end do
    end do
  end subroutine compute_residual_and_restrict

  subroutine prolongate_and_add(coarse, fine)
    type(mg_level_2d_t), intent(in)    :: coarse
    type(mg_level_2d_t), intent(inout) :: fine
    integer  :: ic, jc, nx_c, ny_c, i0, i1, j0, j1, i, j
    real(dp) :: val

    nx_c = coarse%mesh%nx_local
    ny_c = coarse%mesh%ny_local
    do jc = 1, ny_c
      j0 = merge(2 * jc - 1, jc, fine%coarsen_y)
      j1 = merge(2 * jc,     jc, fine%coarsen_y)
      do ic = 1, nx_c
        i0 = merge(2 * ic - 1, ic, fine%coarsen_x)
        i1 = merge(2 * ic,     ic, fine%coarsen_x)
        val = coarse%x(ic, jc)
        do j = j0, j1
          do i = i0, i1
            fine%x(i, j) = fine%x(i, j) + val
          end do
        end do
      end do
    end do
  end subroutine prolongate_and_add

  recursive subroutine vcycle_recursive(mg, l, is_zero)
    type(mg_2d_t), intent(inout) :: mg
    integer,       intent(in)    :: l
    logical,       intent(in)    :: is_zero

    integer  :: nx, ny
    real(dp) :: s_loc, mean_x, n_glob

    if (l == mg%n_levels) then
      call rb_gs_smooth_2d(mg%lvl(l), mg%coarse_sweeps, mg%omega, skip_first_sync=is_zero)
      if (mg%zero_mean) then
        nx = mg%lvl(l)%mesh%nx_local
        ny = mg%lvl(l)%mesh%ny_local
        s_loc  = sum(mg%lvl(l)%x(1:nx, 1:ny))
        n_glob = real(mg%lvl(l)%mesh%nx_global, dp) * real(mg%lvl(l)%mesh%ny_global, dp)
        mean_x = global_sum(mg%lvl(l)%mesh, s_loc) / max(1.0_dp, n_glob)
        mg%lvl(l)%x(1:nx, 1:ny) = mg%lvl(l)%x(1:nx, 1:ny) - mean_x
      end if
      return
    end if

    call rb_gs_smooth_2d(mg%lvl(l), mg%nu_pre, mg%omega, skip_first_sync=is_zero)
    call compute_residual_and_restrict(mg%lvl(l), mg%lvl(l + 1))
    mg%lvl(l + 1)%x = 0.0_dp
    call vcycle_recursive(mg, l + 1, .true.)
    call prolongate_and_add(mg%lvl(l + 1), mg%lvl(l))
    call rb_gs_smooth_2d(mg%lvl(l), mg%nu_post, mg%omega, skip_first_sync=.false.)
  end subroutine vcycle_recursive

  subroutine mg_vcycle_2d(mg, rhs, sol_halo, n_cycles, zero_init)
    type(mg_2d_t), intent(inout) :: mg
    real(dp),      intent(in)    :: rhs(:, :)
    real(dp),      intent(inout) :: sol_halo(0:mg%lvl(1)%mesh%nx_local+1, 0:mg%lvl(1)%mesh%ny_local+1)
    integer,       intent(in), optional :: n_cycles
    logical,       intent(in), optional :: zero_init

    integer  :: nc, cyc, nx, ny
    logical  :: zinit
    real(dp) :: s_loc, mean_x, n_glob

    if (.not. mg%is_init) return
    nc = 1
    if (present(n_cycles)) nc = max(1, n_cycles)
    zinit = .true.
    if (present(zero_init)) zinit = zero_init

    nx = mg%lvl(1)%mesh%nx_local
    ny = mg%lvl(1)%mesh%ny_local
    mg%lvl(1)%b = rhs(1:nx, 1:ny)

    if (zinit) then
      mg%lvl(1)%x = 0.0_dp
    else
      mg%lvl(1)%x(1:nx, 1:ny) = sol_halo(1:nx, 1:ny)
    end if

    do cyc = 1, nc
      call vcycle_recursive(mg, 1, zinit .and. (cyc == 1))
    end do

    if (mg%zero_mean) then
      s_loc  = sum(mg%lvl(1)%x(1:nx, 1:ny))
      n_glob = real(mg%lvl(1)%mesh%nx_global, dp) * real(mg%lvl(1)%mesh%ny_global, dp)
      mean_x = global_sum(mg%lvl(1)%mesh, s_loc) / max(1.0_dp, n_glob)
      mg%lvl(1)%x(1:nx, 1:ny) = mg%lvl(1)%x(1:nx, 1:ny) - mean_x
    end if

    sol_halo(1:nx, 1:ny) = mg%lvl(1)%x(1:nx, 1:ny)
  end subroutine mg_vcycle_2d

  subroutine mg_destroy_2d(mg)
    type(mg_2d_t), intent(inout) :: mg
    integer :: l

    if (allocated(mg%lvl)) then
      do l = 1, size(mg%lvl)
        if (allocated(mg%lvl(l)%aW)) deallocate(mg%lvl(l)%aW)
        if (allocated(mg%lvl(l)%aE)) deallocate(mg%lvl(l)%aE)
        if (allocated(mg%lvl(l)%aS)) deallocate(mg%lvl(l)%aS)
        if (allocated(mg%lvl(l)%aN)) deallocate(mg%lvl(l)%aN)
        if (allocated(mg%lvl(l)%aP)) deallocate(mg%lvl(l)%aP)
        if (allocated(mg%lvl(l)%x))  deallocate(mg%lvl(l)%x)
        if (allocated(mg%lvl(l)%b))  deallocate(mg%lvl(l)%b)
        if (allocated(mg%lvl(l)%r))  deallocate(mg%lvl(l)%r)
      end do
      deallocate(mg%lvl)
    end if
    mg%n_levels = 0
    mg%is_init  = .false.
  end subroutine mg_destroy_2d

  subroutine rb_gs_5pt_2d(mesh, nx_loc, ny_loc, aW, aE, aS, aN, aP, rhs, sol_2d, n_sweeps, omega, need_sync)
    type(mesh_2d_t), intent(in)    :: mesh
    integer,         intent(in)    :: nx_loc, ny_loc, n_sweeps
    real(dp),        intent(in)    :: aW(:), aE(:), aS(:), aN(:), aP(:), rhs(:)
    real(dp),        intent(inout) :: sol_2d(0:mesh%nx_local+1, 0:mesh%ny_local+1)
    real(dp),        intent(in)    :: omega
    logical,         intent(in)    :: need_sync

    integer  :: sweep, color, i, j, dof, ig0, jg0, i_start
    real(dp) :: rhs_eff, om1, ap_val

    sol_2d = 0.0_dp
    ig0 = mesh%i_start_global - 1
    jg0 = mesh%j_start_global - 1
    om1 = 1.0_dp - omega

    do sweep = 1, n_sweeps
      do color = 0, 1
        if (need_sync .and. .not. (sweep == 1 .and. color == 0)) then
          call exchange_halos_scalar(sol_2d, mesh)
        end if
        do j = 1, ny_loc
          i_start = 1 + mod(color + ig0 + jg0 + j + 1, 2)
          do i = i_start, nx_loc, 2
            dof = (j - 1) * nx_loc + i
            rhs_eff = rhs(dof) &
                    + aW(dof) * sol_2d(i - 1, j) + aE(dof) * sol_2d(i + 1, j) &
                    + aS(dof) * sol_2d(i, j - 1) + aN(dof) * sol_2d(i, j + 1)
            ap_val = max(1.0e-30_dp, aP(dof))
            sol_2d(i, j) = om1 * sol_2d(i, j) + omega * (rhs_eff / ap_val)
          end do
        end do
      end do
    end do
  end subroutine rb_gs_5pt_2d

end module module_multigrid_2d
