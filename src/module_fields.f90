!===============================================================================
! Module        : module_fields
! Description   : Définition et gestion de la mémoire des champs hydrodynamiques,
!                 thermiques et diphasiques sur la grille décalée MAC (Harlow-Welch).
!                 Assure l'allocation contiguë avec cellules fantômes pour les
!                 échanges de halos MPI et garantit la politique Zero-Allocation
!                 au sein de la boucle en temps.
! Auteur        : Elhadji Ibrahima Thiam
! Standard      : Fortran 2018
!===============================================================================
module module_fields
  ! Importation du descripteur de double précision
  use module_precision, only: dp
  ! Importation du type dérivé de maillage pour connaître les dimensions locales
  use module_mesh, only: mesh_2d_t
  ! Typage strict
  implicit none
  ! Encapsulation privée
  private

  ! Exportation publique du type conteneur et des routines associées
  public :: flow_fields_t, allocate_fields, deallocate_fields, reset_fields, ensure_tensorial_allocated

  !-----------------------------------------------------------------------------
  ! Structure de données contenant l'ensemble des champs physiques du sous-domaine
  !-----------------------------------------------------------------------------
  type :: flow_fields_t
     ! Nombre de cellules physiques locales (hors cellules fantômes)
     integer :: nx = 0, ny = 0

     ! --- Champs Hydrodynamiques Discrétisés sur Grille Décalée (MAC) ---
     ! Indices : (0:nx+1, 0:ny+1) pour inclure 1 rangée de cellules fantômes
     real(dp), allocatable :: u(:, :)        ! Vitesse axiale aux faces verticales (i-1/2, j) [m/s]
     real(dp), allocatable :: v(:, :)        ! Vitesse transversale aux faces horizontales (i, j-1/2) [m/s]
     real(dp), allocatable :: p(:, :)        ! Pression statique scalaire au centre des mailles (i, j) [Pa]
     real(dp), allocatable :: div(:, :)      ! Divergence discrète locale de la vitesse (nabla . u) [1/s]
     real(dp), allocatable :: r_aal(:, :)    ! Paramètre de pénalité adaptatif r(t, M) [Pa.s] (Vincent et al. 2004, Éq. 14)

     ! --- Propriétés Thermodynamiques et Équation d'Énergie ---
     real(dp), allocatable :: C(:, :)        ! Fraction volumique VOF du fluide 1 (C in [0, 1])
     real(dp), allocatable :: T(:, :)        ! Température thermodynamique au centre des mailles [K]
     real(dp), allocatable :: rho(:, :)      ! Masse volumique effective au centre des cellules [kg/m^3]
     real(dp), allocatable :: rho_u(:, :)    ! Masse volumique interpolée aux faces u [kg/m^3]
     real(dp), allocatable :: rho_v(:, :)    ! Masse volumique interpolée aux faces v [kg/m^3]
     real(dp), allocatable :: mu(:, :)       ! Viscosité dynamique au centre des mailles [Pa.s]
     real(dp), allocatable :: mu_node(:, :)  ! Viscosité harmonique aux sommets/nœuds (i+1/2, j+1/2) [Pa.s]
     ! Viscosité tensorielle optionnelle en 4 composantes (Vincent JCP 2014 ; allouée si TENSORIAL)
     real(dp), allocatable :: kappa_v(:, :)
     real(dp), allocatable :: lambda_v(:, :)
     real(dp), allocatable :: zeta_node(:, :)
     real(dp), allocatable :: eta_node(:, :)

     ! --- Forces Capillaires et Tension de Surface (Modèle CSF Brackbill) ---
     real(dp), allocatable :: fx_sigma(:, :) ! Force capillaire volumique selon X aux faces u [N/m^3]
     real(dp), allocatable :: fy_sigma(:, :) ! Force capillaire volumique selon Y aux faces v [N/m^3]
     real(dp), allocatable :: curvature(:, :)! Courbure locale d'interface kappa = -nabla . n [1/m]

     ! --- Masque d'Obstacle Immergé (Pénalisation de Brinkman) ---
     integer,  allocatable :: solid_mask(:, :)! 1 si la cellule est dans le solide, 0 en fluide pur

     ! --- Formulation Compressible / All-Mach (Fluids 2024) ---
     real(dp), allocatable :: chi_T(:, :)     ! Compressibilité isotherme au centre des mailles [1/Pa]
     real(dp), allocatable :: p_old(:, :)     ! Pression au pas précédent p^n [Pa]
     real(dp), allocatable :: T_old(:, :)     ! Température au pas précédent T^n [K]
     real(dp), allocatable :: T_nm1(:, :)     ! Température au pas n-1 [K]
     real(dp), allocatable :: u_old(:, :)     ! Vitesse axiale au pas précédent
     real(dp), allocatable :: v_old(:, :)     ! Vitesse transversale au pas précédent
     real(dp), allocatable :: u_nm1(:, :)     ! Vitesse axiale au pas n-1 (Gear / AB2)
     real(dp), allocatable :: v_nm1(:, :)     ! Vitesse transversale au pas n-1
     real(dp), allocatable :: rho_old(:, :)   ! Masse volumique au pas précédent
     real(dp), allocatable :: rho_u_old(:, :) ! Masse volumique faces u au pas précédent
     real(dp), allocatable :: rho_v_old(:, :) ! Masse volumique faces v au pas précédent
     real(dp), allocatable :: rho_u_nm1(:, :) ! Masse volumique faces u au pas n-1
     real(dp), allocatable :: rho_v_nm1(:, :) ! Masse volumique faces v au pas n-1
     real(dp), allocatable :: C_s(:, :)       ! Fraction volumique lissée SVOF (Éq. 4-5 Fluids 2021)
     logical               :: has_nm1 = .false. ! Indicateur de validité de l'état n-1
     real(dp), allocatable :: energy(:, :)    ! Énergie totale massique e [J/kg]
     real(dp), allocatable :: rho_e(:, :)     ! Énergie totale volumique rho*e [J/m^3]
     real(dp), allocatable :: rhou_star(:, :) ! Quantité de mouvement intermédiaire (rho*u)* aux faces u
     real(dp), allocatable :: rhov_star(:, :) ! Quantité de mouvement intermédiaire (rho*v)* aux faces v
     real(dp), allocatable :: rhoe_star(:, :) ! Énergie totale intermédiaire (rho*e)* aux cellules
     real(dp), allocatable :: C_tilde(:, :)   ! Fraction volumique lissée par diffusion pour CSF

     ! --- Champs Géométriques Hybrides issus des Marqueurs Lagrangiens CVI ---
     real(dp), allocatable :: marker_nx(:, :)         ! Normale unitaire X issue des marqueurs (orientée vers C=1)
     real(dp), allocatable :: marker_ny(:, :)         ! Normale unitaire Y issue des marqueurs (orientée vers C=1)
     real(dp), allocatable :: marker_kappa(:, :)      ! Courbure parabolique locale issue des marqueurs [1/m]
     logical,  allocatable :: has_marker_normal(:, :) ! Vrai si normale de marqueurs valide dans la cellule
     logical,  allocatable :: has_marker_kappa(:, :)  ! Vrai si courbure de marqueurs valide dans la cellule

     ! --- Champs optionnels de référence analytique et traceur passif (Paliers P1/P2) ---
     real(dp), allocatable :: phi(:, :)
     real(dp), allocatable :: phi_exact(:, :)
     real(dp), allocatable :: phi_err(:, :)

     ! --- Champs optionnels sédiments et dépôt au lit (Palier P3) ---
     real(dp), allocatable :: S(:, :)
     real(dp), allocatable :: bed_mass(:)
     real(dp), allocatable :: obstacle_bed_mass(:, :)

     ! --- Champs optionnels de viscosité turbulente sous-maille LES (Palier P4) ---
     real(dp), allocatable :: mu_t(:, :)
     real(dp), allocatable :: mu_t_node(:, :)

     ! --- Champs optionnels biofilm poreux Darcy-Brinkman-Stokes (Palier B1/B2) ---
     real(dp), allocatable :: B(:, :)
     real(dp), allocatable :: eps_f(:, :)
     real(dp), allocatable :: inv_K(:, :)
     real(dp) :: biofilm_substrate_rate = 0.0_dp
     real(dp) :: biofilm_detached_mass  = 0.0_dp
     real(dp) :: biofilm_sloughed_mass  = 0.0_dp
     real(dp) :: biofilm_max_sigma_vm   = 0.0_dp

     ! --- Indicateurs et Diagnostics de Validation ---
     real(dp) :: mean_nusselt = 0.0_dp       ! Nombre de Nusselt moyen mesuré à la paroi chaude

  contains
     ! Méthodes liées au type dérivé pour syntaxe orientée objet
     procedure :: allocate => fields_allocate_mesh
     procedure :: free     => fields_free
  end type flow_fields_t

contains

  !=============================================================================
  ! Routine liée : fields_allocate_mesh
  ! Rôle         : Alloue les tableaux à partir d'une instance de mesh_2d_t.
  !=============================================================================
  subroutine fields_allocate_mesh(this, mesh)
    class(flow_fields_t), intent(inout) :: this
    type(mesh_2d_t), intent(in)         :: mesh
    call allocate_fields(this, mesh%nx_local, mesh%ny_local)
  end subroutine fields_allocate_mesh

  !=============================================================================
  ! Routine liée : fields_free
  ! Rôle         : Désalloue proprement l'ensemble des tableaux du conteneur.
  !=============================================================================
  subroutine fields_free(this)
    class(flow_fields_t), intent(inout) :: this
    call deallocate_fields(this)
  end subroutine fields_free

  !=============================================================================
  ! Routine : allocate_fields
  ! Rôle    : Alloue de façon contiguë en mémoire chaque champ 2D avec ses halos
  !           fantômes (indices de 0 à nx+1 et de 0 à ny+1) et initialise à zéro.
  !=============================================================================
  subroutine allocate_fields(fields, nx, ny)
    type(flow_fields_t), intent(inout) :: fields
    integer, intent(in)                :: nx, ny

    ! Enregistrement des dimensions locales
    fields%nx = nx
    fields%ny = ny

    ! Allocation dynamique unique (zéro allocation subséquente dans la boucle temporelle)
    allocate(fields%u(0:nx+1, 0:ny+1))
    allocate(fields%v(0:nx+1, 0:ny+1))
    allocate(fields%p(0:nx+1, 0:ny+1))
    allocate(fields%div(0:nx+1, 0:ny+1))
    allocate(fields%r_aal(0:nx+1, 0:ny+1))
    allocate(fields%C(0:nx+1, 0:ny+1))
    allocate(fields%T(0:nx+1, 0:ny+1))
    allocate(fields%rho(0:nx+1, 0:ny+1))
    allocate(fields%rho_u(0:nx+1, 0:ny+1))
    allocate(fields%rho_v(0:nx+1, 0:ny+1))
    allocate(fields%mu(0:nx+1, 0:ny+1))
    allocate(fields%mu_node(0:nx+1, 0:ny+1))
    allocate(fields%fx_sigma(0:nx+1, 0:ny+1))
    allocate(fields%fy_sigma(0:nx+1, 0:ny+1))
    allocate(fields%curvature(0:nx+1, 0:ny+1))
    allocate(fields%solid_mask(0:nx+1, 0:ny+1))
    allocate(fields%chi_T(0:nx+1, 0:ny+1))
    allocate(fields%p_old(0:nx+1, 0:ny+1))
    allocate(fields%T_old(0:nx+1, 0:ny+1))
    allocate(fields%T_nm1(0:nx+1, 0:ny+1))
    allocate(fields%u_old(0:nx+1, 0:ny+1))
    allocate(fields%v_old(0:nx+1, 0:ny+1))
    allocate(fields%u_nm1(0:nx+1, 0:ny+1))
    allocate(fields%v_nm1(0:nx+1, 0:ny+1))
    allocate(fields%rho_old(0:nx+1, 0:ny+1))
    allocate(fields%rho_u_old(0:nx+1, 0:ny+1))
    allocate(fields%rho_v_old(0:nx+1, 0:ny+1))
    allocate(fields%rho_u_nm1(0:nx+1, 0:ny+1))
    allocate(fields%rho_v_nm1(0:nx+1, 0:ny+1))
    allocate(fields%C_s(0:nx+1, 0:ny+1))
    fields%has_nm1 = .false.
    allocate(fields%energy(0:nx+1, 0:ny+1))
    allocate(fields%rho_e(0:nx+1, 0:ny+1))
    allocate(fields%rhou_star(0:nx+1, 0:ny+1))
    allocate(fields%rhov_star(0:nx+1, 0:ny+1))
    allocate(fields%rhoe_star(0:nx+1, 0:ny+1))
    allocate(fields%C_tilde(0:nx+1, 0:ny+1))
    allocate(fields%marker_nx(0:nx+1, 0:ny+1))
    allocate(fields%marker_ny(0:nx+1, 0:ny+1))
    allocate(fields%marker_kappa(0:nx+1, 0:ny+1))
    allocate(fields%has_marker_normal(0:nx+1, 0:ny+1))
    allocate(fields%has_marker_kappa(0:nx+1, 0:ny+1))

    ! Remise à zéro des valeurs initiales
    call reset_fields(fields)
  end subroutine allocate_fields

  !=============================================================================
  ! Routine : deallocate_fields
  ! Rôle    : Désalloue chaque tableau et remet les compteurs de dimension à zéro.
  !=============================================================================
  subroutine deallocate_fields(fields)
    type(flow_fields_t), intent(inout) :: fields

    if (allocated(fields%u))          deallocate(fields%u)
    if (allocated(fields%v))          deallocate(fields%v)
    if (allocated(fields%p))          deallocate(fields%p)
    if (allocated(fields%div))        deallocate(fields%div)
    if (allocated(fields%r_aal))      deallocate(fields%r_aal)
    if (allocated(fields%C))          deallocate(fields%C)
    if (allocated(fields%T))          deallocate(fields%T)
    if (allocated(fields%rho))        deallocate(fields%rho)
    if (allocated(fields%rho_u))      deallocate(fields%rho_u)
    if (allocated(fields%rho_v))      deallocate(fields%rho_v)
    if (allocated(fields%mu))         deallocate(fields%mu)
    if (allocated(fields%mu_node))    deallocate(fields%mu_node)
    if (allocated(fields%fx_sigma))   deallocate(fields%fx_sigma)
    if (allocated(fields%fy_sigma))   deallocate(fields%fy_sigma)
    if (allocated(fields%curvature))  deallocate(fields%curvature)
    if (allocated(fields%solid_mask)) deallocate(fields%solid_mask)
    if (allocated(fields%chi_T))      deallocate(fields%chi_T)
    if (allocated(fields%p_old))      deallocate(fields%p_old)
    if (allocated(fields%T_old))      deallocate(fields%T_old)
    if (allocated(fields%T_nm1))      deallocate(fields%T_nm1)
    if (allocated(fields%u_old))      deallocate(fields%u_old)
    if (allocated(fields%v_old))      deallocate(fields%v_old)
    if (allocated(fields%u_nm1))      deallocate(fields%u_nm1)
    if (allocated(fields%v_nm1))      deallocate(fields%v_nm1)
    if (allocated(fields%rho_old))    deallocate(fields%rho_old)
    if (allocated(fields%rho_u_old))  deallocate(fields%rho_u_old)
    if (allocated(fields%rho_v_old))  deallocate(fields%rho_v_old)
    if (allocated(fields%rho_u_nm1))  deallocate(fields%rho_u_nm1)
    if (allocated(fields%rho_v_nm1))  deallocate(fields%rho_v_nm1)
    if (allocated(fields%C_s))        deallocate(fields%C_s)
    fields%has_nm1 = .false.
    if (allocated(fields%energy))     deallocate(fields%energy)
    if (allocated(fields%rho_e))      deallocate(fields%rho_e)
    if (allocated(fields%rhou_star))  deallocate(fields%rhou_star)
    if (allocated(fields%rhov_star))  deallocate(fields%rhov_star)
    if (allocated(fields%rhoe_star))  deallocate(fields%rhoe_star)
    if (allocated(fields%C_tilde))    deallocate(fields%C_tilde)
    if (allocated(fields%marker_nx))         deallocate(fields%marker_nx)
    if (allocated(fields%marker_ny))         deallocate(fields%marker_ny)
    if (allocated(fields%marker_kappa))      deallocate(fields%marker_kappa)
    if (allocated(fields%has_marker_normal)) deallocate(fields%has_marker_normal)
    if (allocated(fields%has_marker_kappa))  deallocate(fields%has_marker_kappa)
    if (allocated(fields%phi))               deallocate(fields%phi)
    if (allocated(fields%phi_exact))         deallocate(fields%phi_exact)
    if (allocated(fields%phi_err))           deallocate(fields%phi_err)
    if (allocated(fields%S))                 deallocate(fields%S)
    if (allocated(fields%bed_mass))          deallocate(fields%bed_mass)
    if (allocated(fields%obstacle_bed_mass)) deallocate(fields%obstacle_bed_mass)
    if (allocated(fields%mu_t))              deallocate(fields%mu_t)
    if (allocated(fields%mu_t_node))         deallocate(fields%mu_t_node)
    if (allocated(fields%B))                 deallocate(fields%B)
    if (allocated(fields%eps_f))             deallocate(fields%eps_f)
    if (allocated(fields%inv_K))             deallocate(fields%inv_K)
    if (allocated(fields%kappa_v))           deallocate(fields%kappa_v)
    if (allocated(fields%lambda_v))          deallocate(fields%lambda_v)
    if (allocated(fields%zeta_node))         deallocate(fields%zeta_node)
    if (allocated(fields%eta_node))          deallocate(fields%eta_node)

    fields%nx = 0
    fields%ny = 0
  end subroutine deallocate_fields

  subroutine ensure_tensorial_allocated(fields, nx, ny)
    type(flow_fields_t), intent(inout) :: fields
    integer,             intent(in)    :: nx, ny

    if (.not. allocated(fields%kappa_v)) then
       allocate(fields%kappa_v(0:nx+1, 0:ny+1))
       fields%kappa_v = 2.0e-3_dp
    end if
    if (.not. allocated(fields%lambda_v)) then
       allocate(fields%lambda_v(0:nx+1, 0:ny+1))
       fields%lambda_v = 0.0_dp
    end if
    if (.not. allocated(fields%zeta_node)) then
       allocate(fields%zeta_node(0:nx+1, 0:ny+1))
       fields%zeta_node = 2.0e-3_dp
    end if
    if (.not. allocated(fields%eta_node)) then
       allocate(fields%eta_node(0:nx+1, 0:ny+1))
       fields%eta_node = 1.0e-3_dp
    end if
  end subroutine ensure_tensorial_allocated

  !=============================================================================
  ! Routine : reset_fields
  ! Rôle    : Initialise les champs à des valeurs physiques par défaut neutres.
  !=============================================================================
  subroutine reset_fields(fields)
    type(flow_fields_t), intent(inout) :: fields

    fields%u            = 0.0_dp     ! Vitesse axiale initiale nulle
    fields%v            = 0.0_dp     ! Vitesse transversale initiale nulle
    fields%p            = 0.0_dp     ! Pression de référence nulle
    fields%div          = 0.0_dp     ! Divergence initiale nulle
    if (allocated(fields%r_aal)) fields%r_aal = 500.0_dp
    fields%C            = 1.0_dp     ! Fluide 1 pur par défaut
    fields%T            = 300.0_dp   ! Température de référence isotherme standard (300 K)
    fields%rho          = 1.0_dp     ! Masse volumique unitaire par défaut
    fields%rho_u        = 1.0_dp
    fields%rho_v        = 1.0_dp
    fields%mu           = 1.0e-3_dp  ! Viscosité dynamique standard de l'eau (1 mPa.s)
    fields%mu_node      = 1.0e-3_dp
    fields%fx_sigma     = 0.0_dp     ! Tension superficielle nulle
    fields%fy_sigma     = 0.0_dp
    fields%curvature    = 0.0_dp
    fields%solid_mask   = 0          ! 100% domaine fluide sans obstacle
    fields%mean_nusselt = 0.0_dp
    fields%biofilm_substrate_rate = 0.0_dp
    fields%biofilm_detached_mass  = 0.0_dp
    fields%biofilm_sloughed_mass  = 0.0_dp
    fields%biofilm_max_sigma_vm   = 0.0_dp

    fields%chi_T        = 0.0_dp
    fields%p_old        = 0.0_dp
    fields%T_old        = 300.0_dp
    if (allocated(fields%T_nm1))     fields%T_nm1     = 300.0_dp
    fields%u_old        = 0.0_dp
    fields%v_old        = 0.0_dp
    if (allocated(fields%u_nm1))     fields%u_nm1     = 0.0_dp
    if (allocated(fields%v_nm1))     fields%v_nm1     = 0.0_dp
    if (allocated(fields%rho_old))   fields%rho_old   = 1.0_dp
    if (allocated(fields%rho_u_old)) fields%rho_u_old = 1.0_dp
    if (allocated(fields%rho_v_old)) fields%rho_v_old = 1.0_dp
    if (allocated(fields%rho_u_nm1)) fields%rho_u_nm1 = 1.0_dp
    if (allocated(fields%rho_v_nm1)) fields%rho_v_nm1 = 1.0_dp
    if (allocated(fields%C_s))       fields%C_s       = 1.0_dp
    fields%has_nm1      = .false.
    fields%energy       = 0.0_dp
    fields%rho_e        = 0.0_dp
    fields%rhou_star    = 0.0_dp
    fields%rhov_star    = 0.0_dp
    fields%rhoe_star    = 0.0_dp
    fields%C_tilde      = 1.0_dp
    if (allocated(fields%marker_nx))         fields%marker_nx         = 0.0_dp
    if (allocated(fields%marker_ny))         fields%marker_ny         = 0.0_dp
    if (allocated(fields%marker_kappa))      fields%marker_kappa      = 0.0_dp
    if (allocated(fields%has_marker_normal)) fields%has_marker_normal = .false.
    if (allocated(fields%has_marker_kappa))  fields%has_marker_kappa  = .false.
  end subroutine reset_fields

end module module_fields
