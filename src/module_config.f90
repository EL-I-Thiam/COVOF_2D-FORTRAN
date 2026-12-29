! [Procédure/Module] module module_config
module module_config
  use module_precision, only: dp
  use module_constants
  use module_json
  use module_eos, only: eos_parse_type
  implicit none
  private

  public :: bc_t, obstacle_t, scalar_source_t, scalar_transport_config_t, sediment_config_t, turbulence_config_t
  public :: biofilm_config_t, kozeny_carman_inv_k, biofilm_les_factor, biofilm_diffusivity_factor, &
            monod_consumption_coeff, eval_herschel_bulkley_mu, eval_carreau_yasuda_mu, eval_von_mises_stress_2d
  public :: vsm_config_t, scalar_rotation_config_t, config_t, load_config_from_json

  type :: bc_t
     ! Déclaration de variable locale / paramètre de calcul
     integer  :: btype = BC_DIRICHLET
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: u = 0.0_dp
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: v = 0.0_dp
     ! Profil spécifique pour la frontière ("UNIFORM", "PARABOLIC", "JET_INLET")
     character(len=32) :: profile = "UNIFORM"
     ! Largeur de l'injecteur pour profil JET_INLET [m] (Cas 3.3 Fluids 2021)
     real(dp) :: jet_width = 0.08_dp
     ! Position centrale de l'injecteur selon X [m]
     real(dp) :: jet_center = 0.5_dp
     ! Déclaration de variable locale / paramètre de calcul
     integer  :: thermal_type = THERMAL_NEUMANN
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: T = 0.0_dp
     ! Extensions Palier P2 : scalaire passif phi & hauteur d'eau libre à la frontière
     integer  :: phi_type = BC_NEUMANN
     real(dp) :: phi_val = 0.0_dp
     character(len=32) :: phi_profile = "UNIFORM"
     real(dp) :: phi_center = 0.5_dp
     real(dp) :: phi_width = 0.08_dp
     real(dp) :: water_height = -1.0_dp
     ! Extensions Palier P3 : concentration sédimentaire S à la frontière
     integer  :: S_type = BC_NEUMANN
     real(dp) :: S_val = 0.0_dp
     character(len=32) :: S_profile = "UNIFORM"
     real(dp) :: S_center = 0.5_dp
     real(dp) :: S_width = 0.08_dp
  end type bc_t

  type :: obstacle_t
     integer  :: obs_type = OBS_NONE
     real(dp) :: x0 = 0.0_dp, y0 = 0.0_dp, x1 = 0.0_dp, y1 = 0.0_dp
     real(dp) :: xc = 0.0_dp, yc = 0.0_dp, radius = 0.0_dp
     real(dp) :: amplitude = 0.0_dp, wavelength = 0.2_dp, phase = 0.0_dp
     real(dp) :: permeability = 1.0e-40_dp
  end type obstacle_t

  type :: scalar_source_t
     character(len=32) :: stype = "BOX"
     real(dp) :: x0 = 0.0_dp, y0 = 0.0_dp, x1 = 0.0_dp, y1 = 0.0_dp
     real(dp) :: xc = 0.0_dp, yc = 0.0_dp, radius = 0.05_dp
     real(dp) :: rate = 0.0_dp
     real(dp) :: t_start = 0.0_dp, t_end = 1.0e30_dp
  end type scalar_source_t

  type :: scalar_transport_config_t
     logical :: enabled = .false.
     character(len=32) :: field_name = "Scalar_Phi"
     character(len=32) :: scheme = "VSM_CVI"
     real(dp) :: diffusivity = 1.0e-5_dp
     logical :: phase_confined = .true.
     real(dp) :: water_threshold = 0.5_dp
     logical :: mask_obstacles = .true.
     logical :: drop_outflow_particles = .true.
     logical :: write_diagnostics = .true.
     real(dp) :: ic_value = 0.0_dp
     character(len=32) :: ic_type = "ZERO"
     real(dp) :: ic_x0 = 0.0_dp, ic_y0 = 0.0_dp, ic_x1 = 0.0_dp, ic_y1 = 0.0_dp
     real(dp) :: ic_xc = 0.0_dp, ic_yc = 0.0_dp, ic_radius = 0.1_dp
     type(scalar_source_t), allocatable :: sources(:)
     real(dp), allocatable :: station_x(:)
     logical :: clear_settling_top = .false.
     logical :: combined_sediment_mode = .false.
     logical :: combined_bed_out = .false.
  end type scalar_transport_config_t

  type :: sediment_config_t
     logical :: enabled = .false.
     character(len=32) :: field_name = "Scalar_S"
     character(len=32) :: scheme = "VSM_CVI"
     character(len=32) :: buoyancy_mode = "BOUSSINESQ"
     character(len=32) :: settling_model = "CONSTANT"
     character(len=32) :: settling_splitting = "STRANG_VERTICAL"
     character(len=32) :: viscosity_model = "CONSTANT"
     real(dp) :: rho_s = 2650.0_dp
     real(dp) :: beta_s = -1.0_dp
     real(dp) :: S_ref = 0.0_dp
     real(dp) :: S_max = 0.65_dp
     real(dp) :: rz_exponent = 4.65_dp
     real(dp) :: w_s0 = 0.0_dp
     real(dp) :: diffusivity = 1.0e-5_dp
     logical :: bed_flux_enabled = .true.
     logical :: deposit_on_obstacles = .true.
     real(dp) :: tau_cd = -1.0_dp
     real(dp) :: tau_ce = 0.2_dp
     real(dp) :: M_e = 0.0_dp
     logical :: erodible_infinite_bed = .false.
     real(dp) :: initial_bed_mass = 0.0_dp
     logical :: phase_confined = .true.
     real(dp) :: water_threshold = 0.5_dp
     logical :: mask_obstacles = .true.
     logical :: drop_outflow_particles = .true.
     logical :: write_diagnostics = .true.
     real(dp) :: ic_value = 0.0_dp
     character(len=32) :: ic_type = "ZERO"
     real(dp) :: ic_x0 = 0.0_dp, ic_y0 = 0.0_dp, ic_x1 = 0.0_dp, ic_y1 = 0.0_dp
     real(dp) :: ic_xc = 0.0_dp, ic_yc = 0.0_dp, ic_radius = 0.1_dp
     type(scalar_source_t), allocatable :: sources(:)
     real(dp), allocatable :: station_x(:)
  end type sediment_config_t

  type :: turbulence_config_t
     logical :: enabled = .false.
     character(len=32) :: model = "WALE"
     real(dp) :: C_s = 0.17_dp
     real(dp) :: C_w = 0.325_dp
     real(dp) :: C_v = 0.07_dp
     real(dp) :: Pr_t = 0.9_dp
     real(dp) :: Sc_t_phi = 0.7_dp
     real(dp) :: Sc_t_S = 0.7_dp
     character(len=32) :: wall_damping = "NONE"
     logical :: two_phase_water_only = .true.
     logical :: buoyancy_damping = .false.
     real(dp) :: u_star = 0.0_dp
     real(dp) :: channel_height = 0.0_dp
     character(len=32) :: wall_stress_model = "VISCOUS"
     real(dp) :: bed_Cd = 0.0025_dp
     real(dp) :: roughness_ks = 0.0_dp
     logical :: fix_thermal_boussinesq_sign = .false.
  end type turbulence_config_t

  type :: biofilm_config_t
     logical           :: enabled             = .false.
     character(len=32) :: perm_model          = "KOZENY_CARMAN"
     real(dp)          :: K0_bio              = 1.0e-6_dp
     real(dp)          :: rho_bio             = 1040.0_dp
     real(dp)          :: eps_min             = 0.10_dp
     character(len=32) :: les_damping_mode    = "POROSITY_POWER"
     real(dp)          :: les_damping_exp     = 2.0_dp
     real(dp)          :: eps_turb_thresh     = 0.99_dp
     character(len=32) :: diffusivity_model   = "MILLINGTON_QUIRK"
     real(dp)          :: diffusivity_ratio   = 0.25_dp
     logical           :: allow_scalar_inside = .true.
     logical           :: write_diagnostics   = .true.
     character(len=32) :: ic_type             = "ZERO"
     real(dp)          :: ic_eps0             = 0.25_dp
     real(dp)          :: ic_x0               = 0.0_dp, ic_y0 = 0.0_dp
     real(dp)          :: ic_x1               = 1.0_dp, ic_y1 = 0.2_dp
     real(dp)          :: ic_xc               = 0.5_dp, ic_yc = 0.0_dp
     real(dp)          :: ic_radius           = 0.1_dp
     real(dp)          :: ic_smooth_delta     = 0.02_dp
     real(dp)          :: ic_layer_thickness  = 0.04_dp
     ! Extensions Palier B2 : cinétique réactive de Monod, croissance biologique & FCT 1/8
     logical           :: reaction_enabled    = .false.
     logical           :: growth_enabled      = .false.
     character(len=32) :: kinetics_model      = "MONOD"
     real(dp)          :: mu_max              = 1.5e-4_dp
     real(dp)          :: yield_Y             = 0.45_dp
     real(dp)          :: Ks                  = 0.05_dp
     real(dp)          :: kd                  = 1.0e-5_dp
     real(dp)          :: tau_in              = 0.0_dp
     real(dp)          :: k_det               = 0.0_dp
     real(dp)          :: tau_ce_bio          = 0.5_dp
     real(dp)          :: k_att               = 0.0_dp
     logical           :: couple_detachment_to_sediment = .false.
     real(dp)          :: time_accel          = 1.0_dp
     integer           :: update_interval     = 1
     integer           :: fct_max_passes      = 256
     ! Extensions Palier B3 : rhéologie EPS & sloughing cohésif von Mises
     character(len=32) :: rheology_model      = "NONE"
     real(dp)          :: eps_hb_K            = 1.0_dp
     real(dp)          :: eps_hb_n            = 1.0_dp
     real(dp)          :: eps_hb_tau_y        = 0.0_dp
     real(dp)          :: eps_hb_m_reg        = 200.0_dp
     real(dp)          :: eps_hb_gamma_min    = 1.0e-6_dp
     real(dp)          :: eps_hb_mu_max       = 50.0_dp
     real(dp)          :: eps_cy_mu0          = 10.0_dp
     real(dp)          :: eps_cy_mu_inf       = 1.0e-3_dp
     real(dp)          :: eps_cy_lambda       = 1.0_dp
     real(dp)          :: eps_cy_n            = 0.5_dp
     real(dp)          :: eps_cy_a            = 2.0_dp
     real(dp)          :: sigma_vm_crit       = 0.0_dp
     real(dp)          :: k_slough            = 0.0_dp
  end type biofilm_config_t

  type :: vsm_config_t
     logical           :: enabled             = .false.
     integer           :: ppdpc               = 4
     character(len=32) :: advection_scheme    = "CVI_RK2"
     character(len=32) :: time_splitting      = "SOS"
     character(len=32) :: diffusion_time      = "CRANK_NICOLSON"
     character(len=32) :: reseeding_mode      = "SUBQUADRANT_2X2"
     integer           :: max_per_quadrant    = 8
     logical           :: write_particles_vtk = .false.
  end type vsm_config_t

  type :: scalar_rotation_config_t
     real(dp)          :: omega         = 0.5_dp * PI
     real(dp)          :: rot_center_x  = 0.5_dp
     real(dp)          :: rot_center_y  = 0.5_dp
     real(dp)          :: peak_center_x = 0.5_dp
     real(dp)          :: peak_center_y = 0.75_dp
     real(dp)          :: peak_radius   = 0.1_dp
     real(dp)          :: diffusivity   = 1.0e-6_dp
     real(dp)          :: dom_radius    = 0.5_dp
     integer           :: bessel_modes  = 200
     character(len=32) :: scheme        = "VSM_CVI"
  end type scalar_rotation_config_t

  type :: config_t
     ! Déclaration de variable locale / paramètre de calcul
     character(len=128) :: case_name = "covof2d_case"
     character(len=64) :: test_case = "CAS_3_1"
     ! Déclaration de variable locale / paramètre de calcul
     character(len=32) :: mode = "NAVIER_STOKES"

     ! Mesh parameters
     integer  :: nx = 64, ny = 64
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: lx = 1.0_dp, ly = 1.0_dp

     ! Physical models & flags
     logical  :: enable_two_phase = .false.
     ! Déclaration de variable locale / paramètre de calcul
     logical  :: enable_surface_tension = .false.
     ! Déclaration de variable locale / paramètre de calcul
     logical  :: enable_convection = .true.
     ! Déclaration de variable locale / paramètre de calcul
     integer  :: convective_scheme = CONV_UPWIND
     integer  :: convective_linearization = CONV_LIN_PICARD
     logical  :: enable_svof_smoothing = .false.
     real(dp) :: svof_filter_width = 1.0_dp
     ! Déclaration de variable locale / paramètre de calcul
     integer  :: viscosity_model = VISC_CONSTANT
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: visc_mu0 = 1.0e-3_dp, visc_a = 2.0_dp, visc_e = 0.01_dp
     real(dp) :: hb_K = 1.0e-3_dp, hb_n = 1.0_dp, hb_tau_y = 0.0_dp
     real(dp) :: hb_m_reg = 200.0_dp, hb_gamma_min = 1.0e-6_dp, hb_mu_max = 100.0_dp
     real(dp) :: cy_mu0 = 1.0_dp, cy_mu_inf = 1.0e-3_dp, cy_lambda = 1.0_dp, cy_n = 0.5_dp, cy_a = 2.0_dp
     ! Décomposition tensorielle en 4 viscosités (Vincent JCP 2014)
     integer  :: viscous_model    = VISCOUS_NEWTONIAN
     integer  :: tensorial_nvl    = NVL_HARMONIC
     real(dp) :: kappa_ratio      = 2.0_dp
     real(dp) :: zeta_ratio       = 2.0_dp
     real(dp) :: eta_ratio        = 1.0_dp
     real(dp) :: lambda_ratio     = 0.0_dp
     logical  :: has_lambda_ratio = .false.
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: sigma = 0.0_dp
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: gx = 0.0_dp, gy = 0.0_dp
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: rho1 = 1.0_dp, mu1 = 1.0e-3_dp
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: rho2 = 1.0_dp, mu2 = 1.0e-3_dp

     ! Formulation All-Mach / Compressible (Fluids 2024, El Ouafa et al.)
     logical  :: compressible = .false.
     character(len=32) :: flow_regime = "INCOMPRESSIBLE"
     logical  :: enable_ssp_rk3_momentum = .false.
     logical  :: enable_diffusion_smoothing = .false.
     integer  :: diffusion_smoothing_steps = 3

     ! Fluid 1 EOS
     integer  :: eos1_type = EOS_INCOMPRESSIBLE
     real(dp) :: chi_T1 = 0.0_dp, gamma1 = 1.4_dp, r_gas1 = 287.05_dp, cv1 = 717.5_dp
     real(dp) :: p_inf1 = 0.0_dp, b_nasg1 = 0.0_dp, q_nasg1 = 0.0_dp

     ! Fluid 2 EOS
     integer  :: eos2_type = EOS_INCOMPRESSIBLE
     real(dp) :: chi_T2 = 0.0_dp, gamma2 = 1.4_dp, r_gas2 = 287.05_dp, cv2 = 717.5_dp
     real(dp) :: p_inf2 = 0.0_dp, b_nasg2 = 0.0_dp, q_nasg2 = 0.0_dp

     ! VOF and interface tracking
     character(len=32) :: reconstruction_method = "PLIC"
     ! Déclaration de variable locale / paramètre de calcul
     character(len=32) :: advection_method = "VOF_TVD"
     ! Déclaration de variable locale / paramètre de calcul
     character(len=32) :: tvd_limiter = "SUPERBEE"
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: cfl_vof = 0.4_dp

     ! Marqueurs lagrangiens non connectés et interpolation CVI (Optionnels, désactivés par défaut)
     logical           :: use_markers             = .false.
     integer           :: markers_per_cell        = 4
     character(len=32) :: marker_advection_scheme = "CVI_RK2"
     logical           :: marker_curvature        = .false.
     logical           :: marker_normals_plic     = .false.
     integer           :: marker_max_per_cell     = 8
     logical           :: write_markers_vtk       = .false.

     ! Thermal parameters
     logical  :: enable_energy = .false.
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: Ra = 1.0e4_dp, Pr = 0.71_dp, T_ref = 0.0_dp, beta = 3.41e-3_dp
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: Cp = 1.0_dp, k_thermal = 0.014_dp

     ! Time integration
     integer  :: time_scheme = TIME_SCHEME_EULER
     real(dp) :: dt = 0.01_dp, t_final = 1.0_dp
     ! Déclaration de variable locale / paramètre de calcul
     logical  :: adaptive_dt = .false.
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: cfl_max = 0.5_dp

     ! Boundary conditions
     type(bc_t) :: bc_left, bc_right, bc_bottom, bc_top

     ! Immersed boundary obstacle (compatibilité ascendante + tableau multi-obstacles P2)
     logical  :: obs_enabled = .false.
     integer  :: obs_type = OBS_NONE
     real(dp) :: obs_x0 = 0.0_dp, obs_y0 = 0.0_dp, obs_x1 = 0.0_dp, obs_y1 = 0.0_dp
     real(dp) :: obs_xc = 0.0_dp, obs_yc = 0.0_dp, obs_radius = 0.0_dp
     real(dp) :: obs_perm = 1.0e-40_dp
     type(obstacle_t), allocatable :: obstacles(:)

     ! Initial conditions
     integer  :: ic_type = IC_UNIFORM
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: ic_u = 0.0_dp, ic_v = 0.0_dp
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: ic_center_x = 0.5_dp, ic_center_y = 0.5_dp, ic_radius = 0.25_dp
     real(dp) :: ic_axis_a = 0.0_dp, ic_axis_b = 0.0_dp
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: ic_box_x0 = 0.0_dp, ic_box_y0 = 0.0_dp, ic_box_x1 = 0.5_dp, ic_box_y1 = 0.5_dp
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: ic_pert_amp = 0.0_dp, ic_pert_k = 1.0_dp
     ! Déclaration de l'épaisseur initiale de nappe liquide (Cas 3.2 Fluids 2021)
     real(dp) :: ic_thickness = 0.0003_dp
     ! Déclaration de la largeur initiale de jet liquide (Cas 3.3 Fluids 2021)
     real(dp) :: ic_jet_width = 0.08_dp
     real(dp) :: ic_p0 = 0.0_dp
     real(dp) :: ic_p_right = 0.0_dp
     real(dp) :: ic_T_left = 0.0_dp
     real(dp) :: ic_T_right = 0.0_dp

     ! Solvers
     integer  :: solver_type = SOLVER_AUGMENTED_LAGRANGIAN
     ! Déclaration de variable locale / paramètre de calcul
     integer  :: linear_solver = LINEAR_BICGSTAB2
     ! Déclaration de variable locale / paramètre de calcul
     integer  :: precond_type = PRECOND_JACOBI
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: tol = 1.0e-5_dp
     ! Déclaration de variable locale / paramètre de calcul
     integer  :: max_iter = 300
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: r_al = 100.0_dp
     logical  :: adaptative_al = .false.     ! Activer le Lagrangien augmenté adaptatif r(t, M) (Éq. 14)
     real(dp) :: k_aal         = 100.0_dp    ! Facteur d'amplification K in [10, 1000] (Éq. 14)
     real(dp) :: uzawa_tol     = 1.0e-12_dp  ! Seuil d'arrêt d'Uzawa sur ||div(u^{*,m})||_inf (Éq. 10)
     real(dp) :: l0_ref        = 0.0_dp      ! Échelle de longueur L0 [m] (0 = auto)
     real(dp) :: t0_ref        = 0.0_dp      ! Échelle de temps t0 [s] (0 = auto = dt)
     real(dp) :: u0_ref        = 0.0_dp      ! Échelle de vitesse u0 [m/s] (0 = auto)
     real(dp) :: p0_ref        = 0.0_dp      ! Échelle de pression p0 [Pa] (0 = auto)
     integer  :: aal_mode      = AAL_PHYSICAL ! Mode AAL_PHYSICAL ou AAL_ALGEBRAIC (3AL)
     logical  :: aal_projection_corrector = .false. ! Étape 3 post-Uzawa (Vincent 2004 §2.2)
     ! Déclaration de variable locale / paramètre de calcul
     integer  :: uzawa_iter = 1
     ! Déclaration de variable locale / paramètre de calcul
     logical  :: use_precond = .true.
     ! Déclaration de variable locale / paramètre de calcul
     real(dp) :: steady_state_tol = 0.0_dp
     ! Terme source pour le mode LAPLACIAN
     real(dp) :: source_term = 1.0_dp

     ! Outputs
     character(len=512) :: output_dir = "output"
     ! Déclaration de variable locale / paramètre de calcul
     integer  :: vtk_interval = 50
     ! Déclaration de variable locale / paramètre de calcul
     integer  :: log_interval = 10
     ! Déclaration de variable locale / paramètre de calcul
     logical  :: write_csv = .true.

     ! Transport scalaire VSM-CVI et benchmark rotation solide (Paliers P1/P2/P3)
     type(vsm_config_t)             :: vsm
     type(scalar_rotation_config_t) :: scalar_rotation
     type(scalar_transport_config_t):: scalar_transport
     type(sediment_config_t)        :: sediment
     type(turbulence_config_t)      :: turbulence
     type(biofilm_config_t)         :: biofilm
     logical  :: mg_enabled       = .true.
     integer  :: mg_max_levels    = 6
     integer  :: mg_nu_pre        = 2
     integer  :: mg_nu_post       = 2
     integer  :: mg_coarse_sweeps = 16
     real(dp) :: mg_omega         = 1.0_dp
  end type config_t

contains

  ! [Procédure/Module] subroutine parse_bc
  subroutine parse_bc(buf, prefix, bc)
    ! Déclaration de variable locale / paramètre de calcul
    character(len=*), intent(in) :: buf, prefix
    ! Déclaration de variable locale / paramètre de calcul
    type(bc_t), intent(out) :: bc
    ! Déclaration de variable locale / paramètre de calcul
    character(len=32) :: btype_str, ttype_str
    real(dp) :: def_r

    ! Appel de sous-programme modulaire
    call json_get_string(buf, trim(prefix) // ".type", btype_str, "DIRICHLET")
    ! Évaluation de la condition logique
    if (trim(btype_str) == "DIRICHLET") then
       ! Affectation et calcul numérique
       bc%btype = BC_DIRICHLET
    ! Branche conditionnelle alternative
    else if (trim(btype_str) == "NEUMANN") then
       ! Affectation et calcul numérique
       bc%btype = BC_NEUMANN
    ! Branche conditionnelle alternative
    else if (trim(btype_str) == "PERIODIC") then
       ! Affectation et calcul numérique
       bc%btype = BC_PERIODIC
    ! Branche conditionnelle alternative
    else if (trim(btype_str) == "FREE_SLIP") then
       ! Affectation et calcul numérique
       bc%btype = BC_FREESLIP
    ! Branche par défaut si condition non satisfaite
    else
       ! Affectation et calcul numérique
       bc%btype = BC_DIRICHLET
    end if

    ! Appel de sous-programme modulaire
    call json_get_real(buf, trim(prefix) // ".u", bc%u, 0.0_dp)
    def_r = bc%u; call json_get_real(buf, trim(prefix) // ".u_mean", bc%u, def_r)
    def_r = bc%u; call json_get_real(buf, trim(prefix) // ".u_val", bc%u, def_r)
    call json_get_real(buf, trim(prefix) // ".v", bc%v, 0.0_dp)
    def_r = bc%v; call json_get_real(buf, trim(prefix) // ".v_val", bc%v, def_r)
    ! Lecture du profil de frontière (Cas 3.3 Fluids 2021)
    call json_get_string(buf, trim(prefix) // ".profile", bc%profile, "UNIFORM")
    ! Lecture de la largeur de l'injecteur
    call json_get_real(buf, trim(prefix) // ".jet_width", bc%jet_width, 0.08_dp)
    ! Lecture du centre de l'injecteur
    call json_get_real(buf, trim(prefix) // ".jet_center", bc%jet_center, 0.5_dp)

    ! Appel de sous-programme modulaire
    call json_get_string(buf, trim(prefix) // ".T_type", ttype_str, "NEUMANN")
    ! Évaluation de la condition logique
    if (trim(ttype_str) == "DIRICHLET") then
       ! Affectation et calcul numérique
       bc%thermal_type = THERMAL_DIRICHLET
    else if (trim(ttype_str) == "PERIODIC") then
       bc%thermal_type = BC_PERIODIC
    ! Branche par défaut si condition non satisfaite
    else
       ! Affectation et calcul numérique
       bc%thermal_type = THERMAL_NEUMANN
    end if
    ! Appel de sous-programme modulaire
    call json_get_real(buf, trim(prefix) // ".T", bc%T, 0.0_dp)
    def_r = bc%T; call json_get_real(buf, trim(prefix) // ".T_val", bc%T, def_r)

    ! Palier P2 : condition limite scalaire passif phi & hauteur d'eau libre
    call json_get_string(buf, trim(prefix) // ".phi_type", ttype_str, "NEUMANN")
    if (trim(ttype_str) == "DIRICHLET") then
       bc%phi_type = BC_DIRICHLET
    else if (trim(ttype_str) == "PERIODIC") then
       bc%phi_type = BC_PERIODIC
    else if (trim(ttype_str) == "FREE_SLIP" .or. trim(ttype_str) == "FREESLIP") then
       bc%phi_type = BC_FREESLIP
    else
       bc%phi_type = BC_NEUMANN
    end if
    call json_get_real(buf, trim(prefix) // ".phi", bc%phi_val, 0.0_dp)
    call json_get_string(buf, trim(prefix) // ".phi_profile", bc%phi_profile, "UNIFORM")
    call json_get_real(buf, trim(prefix) // ".phi_center", bc%phi_center, bc%jet_center)
    call json_get_real(buf, trim(prefix) // ".phi_width", bc%phi_width, bc%jet_width)
    call json_get_real(buf, trim(prefix) // ".water_height", bc%water_height, -1.0_dp)

    ! Palier P3 : condition limite concentration sédimentaire S
    call json_get_string(buf, trim(prefix) // ".S_type", ttype_str, "NEUMANN")
    if (trim(ttype_str) == "DIRICHLET") then
       bc%S_type = BC_DIRICHLET
    else if (trim(ttype_str) == "PERIODIC") then
       bc%S_type = BC_PERIODIC
    else if (trim(ttype_str) == "FREE_SLIP" .or. trim(ttype_str) == "FREESLIP") then
       bc%S_type = BC_FREESLIP
    else
       bc%S_type = BC_NEUMANN
    end if
    call json_get_real(buf, trim(prefix) // ".S", bc%S_val, 0.0_dp)
    def_r = bc%S_val; call json_get_real(buf, trim(prefix) // ".S_val", bc%S_val, def_r)
    call json_get_string(buf, trim(prefix) // ".S_profile", bc%S_profile, "UNIFORM")
    call json_get_real(buf, trim(prefix) // ".S_center", bc%S_center, bc%jet_center)
    call json_get_real(buf, trim(prefix) // ".S_width", bc%S_width, bc%jet_width)
  end subroutine parse_bc

  ! [Procédure/Module] subroutine load_config_from_json
  subroutine load_config_from_json(filename, cfg, ierr)
    ! Déclaration de variable locale / paramètre de calcul
    character(len=*), intent(in) :: filename
    ! Déclaration de variable locale / paramètre de calcul
    type(config_t), intent(out) :: cfg
    ! Déclaration de variable locale / paramètre de calcul
    integer, intent(out), optional :: ierr

    ! Déclaration de variable locale / paramètre de calcul
    character(len=:), allocatable :: buf
    ! Déclaration de variable locale / paramètre de calcul
    character(len=64) :: str_val
    character(len=512) :: def_s
    real(dp) :: def_r
    integer  :: def_i
    logical  :: def_b
    ! Déclaration de variable locale / paramètre de calcul
    integer :: stat

    ! Affectation et calcul numérique
    stat = 0
    ! Appel de sous-programme modulaire
    call json_read_file(filename, buf, stat)
    ! Évaluation de la norme du résidu ou de l'erreur numérique
    if (present(ierr)) ierr = stat
    ! Affectation et calcul numérique
    if (stat /= 0) return

    ! Case name & mode
    call json_get_string(buf, "case_name", cfg%case_name, "covof_case")
    def_s = cfg%case_name; call json_get_string(buf, "output.case_name", cfg%case_name, trim(def_s))
    call json_get_string(buf, "test_case", cfg%test_case, "CAS_3_1")
    call json_get_string(buf, "mode", cfg%mode, "NAVIER_STOKES")

    ! Mesh
    call json_get_int(buf, "mesh.nx", cfg%nx, 64)
    ! Appel de sous-programme modulaire
    call json_get_int(buf, "mesh.ny", cfg%ny, 64)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "mesh.lx", cfg%lx, 1.0_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "mesh.ly", cfg%ly, 1.0_dp)

    ! Physics
    call json_get_bool(buf, "physics.enable_two_phase", cfg%enable_two_phase, .false.)
    ! Appel de sous-programme modulaire
    call json_get_bool(buf, "physics.enable_surface_tension", cfg%enable_surface_tension, .false.)
    ! Appel de sous-programme modulaire
    call json_get_bool(buf, "physics.enable_convection", cfg%enable_convection, .true.)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.sigma", cfg%sigma, 0.0_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.gx", cfg%gx, 0.0_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.gy", cfg%gy, 0.0_dp)

    ! Appel de sous-programme modulaire
    call json_get_string(buf, "physics.convective_scheme", str_val, "UPWIND")
    ! Évaluation de la condition logique
    if (trim(str_val) == "CENTERED") then
       ! Affectation et calcul numérique
       cfg%convective_scheme = CONV_CENTERED
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "TVD_SUPERBEE") then
       ! Affectation et calcul numérique
       cfg%convective_scheme = CONV_TVD_SUPERBEE
    ! Branche par défaut si condition non satisfaite
    else
       ! Affectation et calcul numérique
       cfg%convective_scheme = CONV_UPWIND
    end if

    call json_get_string(buf, "physics.convective_linearization", str_val, "PICARD")
    if (trim(str_val) == "PICARD") then
       call json_get_string(buf, "convective_linearization", str_val, "PICARD")
    end if
    if (trim(str_val) == "ADAMS_BASHFORTH" .or. trim(str_val) == "AB2") then
       cfg%convective_linearization = CONV_LIN_ADAMS_BASHFORTH
    else if (trim(str_val) == "NEWTON") then
       cfg%convective_linearization = CONV_LIN_NEWTON
    else
       cfg%convective_linearization = CONV_LIN_PICARD
    end if

    call json_get_bool(buf, "physics.enable_svof_smoothing", cfg%enable_svof_smoothing, .false.)
    if (.not. cfg%enable_svof_smoothing) then
       call json_get_bool(buf, "enable_svof_smoothing", cfg%enable_svof_smoothing, .false.)
    end if
    call json_get_real(buf, "physics.svof_filter_width", cfg%svof_filter_width, 1.0_dp)
    if (cfg%svof_filter_width == 1.0_dp) then
       call json_get_real(buf, "svof_filter_width", cfg%svof_filter_width, 1.0_dp)
    end if

    ! Appel de sous-programme modulaire
    call json_get_string(buf, "physics.viscosity_model", str_val, "CONSTANT")
    ! Évaluation de la condition logique
    if (trim(str_val) == "EXPONENTIAL") then
       cfg%viscosity_model = VISC_EXPONENTIAL
       call json_get_real(buf, "physics.visc_mu0", cfg%visc_mu0, 1.0e-3_dp)
       call json_get_real(buf, "physics.visc_a", cfg%visc_a, 2.0_dp)
       call json_get_real(buf, "physics.visc_e", cfg%visc_e, 0.01_dp)
    else if (trim(str_val) == "HERSCHEL_BULKLEY") then
       cfg%viscosity_model = VISC_HERSCHEL_BULKLEY
    else if (trim(str_val) == "CARREAU_YASUDA") then
       cfg%viscosity_model = VISC_CARREAU_YASUDA
    else
       cfg%viscosity_model = VISC_CONSTANT
    end if
    call json_get_real(buf, "physics.hb_K",         cfg%hb_K,         1.0e-3_dp)
    call json_get_real(buf, "physics.hb_n",         cfg%hb_n,         1.0_dp)
    call json_get_real(buf, "physics.hb_tau_y",     cfg%hb_tau_y,     0.0_dp)
    call json_get_real(buf, "physics.hb_m_reg",     cfg%hb_m_reg,     200.0_dp)
    call json_get_real(buf, "physics.hb_gamma_min", cfg%hb_gamma_min, 1.0e-6_dp)
    call json_get_real(buf, "physics.hb_mu_max",    cfg%hb_mu_max,    100.0_dp)
    call json_get_real(buf, "physics.cy_mu0",       cfg%cy_mu0,       1.0_dp)
    call json_get_real(buf, "physics.cy_mu_inf",    cfg%cy_mu_inf,    1.0e-3_dp)
    call json_get_real(buf, "physics.cy_lambda",    cfg%cy_lambda,    1.0_dp)
    call json_get_real(buf, "physics.cy_n",         cfg%cy_n,         0.5_dp)
    call json_get_real(buf, "physics.cy_a",         cfg%cy_a,         2.0_dp)

    call json_get_string(buf, "physics.viscous_model", str_val, "NEWTONIAN")
    select case (trim(adjustl(str_val)))
    case ("TENSORIAL", "SVP", "ITPM", "SPLIT_VISCOUS", "CALTAGIRONE_VINCENT")
       cfg%viscous_model = VISCOUS_TENSORIAL
    case default
       cfg%viscous_model = VISCOUS_NEWTONIAN
    end select
    call json_get_string(buf, "physics.tensorial_nvl", str_val, "NVL3")
    select case (trim(adjustl(str_val)))
    case ("NVL1", "DISCONTINUOUS", "HEAVISIDE")
       cfg%tensorial_nvl = NVL_DISCONTINUOUS
    case ("NVL2", "ARITHMETIC")
       cfg%tensorial_nvl = NVL_ARITHMETIC
    case ("NVL4", "MIXED")
       cfg%tensorial_nvl = NVL_MIXED
    case default
       cfg%tensorial_nvl = NVL_HARMONIC
    end select
    call json_get_real(buf, "physics.kappa_ratio",  cfg%kappa_ratio,  2.0_dp)
    call json_get_real(buf, "physics.zeta_ratio",   cfg%zeta_ratio,   2.0_dp)
    call json_get_real(buf, "physics.eta_ratio",    cfg%eta_ratio,    1.0_dp)
    call json_get_real(buf, "physics.lambda_ratio", def_r,           -9999.0_dp)
    if (def_r > -9998.0_dp) then
       cfg%has_lambda_ratio = .true.
       cfg%lambda_ratio     = def_r
    else
       cfg%has_lambda_ratio = .false.
       cfg%lambda_ratio     = 0.0_dp
    end if

    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.fluid1.rho", cfg%rho1, 1.0_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.fluid1.mu", cfg%mu1, 1.0e-3_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.fluid2.rho", cfg%rho2, cfg%rho1)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.fluid2.mu", cfg%mu2, cfg%mu1)

    ! Formulation Compressible / All-Mach (Fluids 2024)
    call json_get_bool(buf, "physics.compressible", cfg%compressible, .false.)
    call json_get_string(buf, "physics.flow_regime", str_val, "INCOMPRESSIBLE")
    cfg%flow_regime = trim(str_val)
    if (trim(str_val) == "COMPRESSIBLE" .or. trim(str_val) == "ALL_MACH") then
       cfg%compressible = .true.
    end if
    call json_get_bool(buf, "physics.enable_ssp_rk3_momentum", cfg%enable_ssp_rk3_momentum, cfg%compressible)
    if (.not. cfg%has_lambda_ratio) then
       cfg%lambda_ratio = merge(-2.0_dp / 3.0_dp, 0.0_dp, cfg%compressible)
    end if
    call json_get_bool(buf, "physics.enable_diffusion_smoothing", cfg%enable_diffusion_smoothing, .false.)
    call json_get_int(buf, "physics.diffusion_smoothing_steps", cfg%diffusion_smoothing_steps, 3)

    ! EOS Fluide 1
    call json_get_string(buf, "physics.fluid1.eos", str_val, "INCOMPRESSIBLE")
    cfg%eos1_type = eos_parse_type(str_val)
    call json_get_real(buf, "physics.fluid1.chi_T", cfg%chi_T1, 0.0_dp)
    call json_get_real(buf, "physics.fluid1.gamma", cfg%gamma1, 1.4_dp)
    call json_get_real(buf, "physics.fluid1.r_gas", cfg%r_gas1, 287.05_dp)
    call json_get_real(buf, "physics.fluid1.cv", cfg%cv1, 717.5_dp)
    call json_get_real(buf, "physics.fluid1.p_inf", cfg%p_inf1, 0.0_dp)
    call json_get_real(buf, "physics.fluid1.b_nasg", cfg%b_nasg1, 0.0_dp)
    call json_get_real(buf, "physics.fluid1.q_nasg", cfg%q_nasg1, 0.0_dp)

    ! EOS Fluide 2
    call json_get_string(buf, "physics.fluid2.eos", str_val, "INCOMPRESSIBLE")
    cfg%eos2_type = eos_parse_type(str_val)
    call json_get_real(buf, "physics.fluid2.chi_T", cfg%chi_T2, 0.0_dp)
    call json_get_real(buf, "physics.fluid2.gamma", cfg%gamma2, 1.4_dp)
    call json_get_real(buf, "physics.fluid2.r_gas", cfg%r_gas2, 287.05_dp)
    call json_get_real(buf, "physics.fluid2.cv", cfg%cv2, 717.5_dp)
    call json_get_real(buf, "physics.fluid2.p_inf", cfg%p_inf2, 0.0_dp)
    call json_get_real(buf, "physics.fluid2.b_nasg", cfg%b_nasg2, 0.0_dp)
    call json_get_real(buf, "physics.fluid2.q_nasg", cfg%q_nasg2, 0.0_dp)

    ! Thermal
    call json_get_bool(buf, "physics.enable_energy", cfg%enable_energy, .false.)
    def_b = cfg%enable_energy; call json_get_bool(buf, "thermal.enable_energy", cfg%enable_energy, def_b)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.Ra", cfg%Ra, 1.0e4_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.Pr", cfg%Pr, 0.71_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.T_ref", cfg%T_ref, 0.0_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.beta", cfg%beta, 3.41e-3_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.fluid1.Cp", cfg%Cp, 1.0_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "physics.fluid1.k_thermal", cfg%k_thermal, 0.014_dp)

    ! Time
    call json_get_string(buf, "time.time_scheme", str_val, "EULER")
    if (trim(str_val) == "EULER") then
       call json_get_string(buf, "time_scheme", str_val, "EULER")
    end if
    if (trim(str_val) == "GEAR" .or. trim(str_val) == "BDF2") then
       cfg%time_scheme = TIME_SCHEME_GEAR
    else
       cfg%time_scheme = TIME_SCHEME_EULER
    end if
    call json_get_real(buf, "time.dt", cfg%dt, 0.01_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "time.t_final", cfg%t_final, 1.0_dp)
    ! Appel de sous-programme modulaire
    call json_get_bool(buf, "time.adaptive_dt", cfg%adaptive_dt, .false.)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "time.cfl_max", cfg%cfl_max, 0.5_dp)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "steady_state_tol", cfg%steady_state_tol, 0.0_dp)

    ! Terme source pour le mode LAPLACIAN
    call json_get_real(buf, "physics.source_term", cfg%source_term, 1.0_dp)
    def_r = cfg%source_term; call json_get_real(buf, "physics.f", cfg%source_term, def_r)
    def_r = cfg%source_term; call json_get_real(buf, "source_term", cfg%source_term, def_r)
    def_r = cfg%source_term; call json_get_real(buf, "f", cfg%source_term, def_r)
    def_r = cfg%source_term; call json_get_real(buf, "laplacian.source_term", cfg%source_term, def_r)
    def_r = cfg%source_term; call json_get_real(buf, "laplacian.f", cfg%source_term, def_r)

    ! Boundary conditions
    call parse_bc(buf, "boundary_conditions.left", cfg%bc_left)
    ! Appel de sous-programme modulaire
    call parse_bc(buf, "boundary_conditions.right", cfg%bc_right)
    ! Appel de sous-programme modulaire
    call parse_bc(buf, "boundary_conditions.bottom", cfg%bc_bottom)
    ! Appel de sous-programme modulaire
    call parse_bc(buf, "boundary_conditions.top", cfg%bc_top)

    ! Obstacles (multi-obstacles P2 + générateurs Palier B0 + rétrocompatibilité obs_*)
    block
      integer, parameter :: IK64 = selected_int_kind(18)
      real(dp), parameter :: TWO_PI_OBS = 6.283185307179586476925286766559_dp
      character(len=:), allocatable :: arr_str
      character(len=:), allocatable :: objs(:)
      character(len=32) :: otype_str
      logical :: arr_found
      integer :: n_obs, k_o, total_obs, idx_obs, seed_i
      integer(IK64) :: rng_s
      real(dp) :: x0_o, y0_o, x1_o, y1_o, xc_o, yc_o, rad_o, perm_o
      real(dp) :: amp_o, wavelen_o, phase_o, d50_o, sp_o, sg_o
      real(dp) :: x_p, r50_o, r_i, ln_sg, u1_p, u2_p, z_g

      call json_find_array_slice(buf, "obstacles", arr_str, arr_found)
      if (arr_found) then
         call json_extract_objects(arr_str, objs, n_obs)
         if (n_obs > 0) then
            total_obs = 0
            do k_o = 1, n_obs
               call json_get_string(objs(k_o), "type", otype_str, "")
               if (trim(otype_str) == "ROUGH_BED_PEBBLES") then
                  call json_get_real(objs(k_o), "x0",      x0_o,  0.0_dp)
                  call json_get_real(objs(k_o), "x1",      x1_o,  0.0_dp)
                  if (x1_o <= x0_o) x1_o = cfg%lx
                  call json_get_real(objs(k_o), "d50",     d50_o, 0.10_dp)
                  d50_o = max(1.0e-9_dp, d50_o)
                  call json_get_real(objs(k_o), "spacing", sp_o,  0.0_dp)
                  if (sp_o <= 0.0_dp) sp_o = 1.2_dp * d50_o
                  x_p = x0_o + 0.5_dp * sp_o
                  do while (x_p <= x1_o + 1.0e-9_dp)
                     total_obs = total_obs + 1
                     x_p = x_p + sp_o
                  end do
               else
                  total_obs = total_obs + 1
               end if
            end do

            if (total_obs > 0) then
               allocate(cfg%obstacles(total_obs))
               idx_obs = 0
               do k_o = 1, n_obs
                  call json_get_string(objs(k_o), "type",         otype_str, "")
                  call json_get_real(objs(k_o),   "x0",           x0_o,      0.0_dp)
                  call json_get_real(objs(k_o),   "y0",           y0_o,      0.0_dp)
                  call json_get_real(objs(k_o),   "x1",           x1_o,      0.0_dp)
                  call json_get_real(objs(k_o),   "y1",           y1_o,      0.0_dp)
                  call json_get_real(objs(k_o),   "xc",           xc_o,      0.0_dp)
                  call json_get_real(objs(k_o),   "yc",           yc_o,      0.0_dp)
                  call json_get_real(objs(k_o),   "radius",       rad_o,     0.0_dp)
                  call json_get_real(objs(k_o),   "permeability", perm_o,    1.0e-14_dp)

                  if (trim(otype_str) == "ROUGH_BED_PEBBLES") then
                     if (x1_o <= x0_o) x1_o = cfg%lx
                     call json_get_real(objs(k_o), "d50",     d50_o, 0.10_dp)
                     d50_o = max(1.0e-9_dp, d50_o)
                     call json_get_real(objs(k_o), "spacing", sp_o,  0.0_dp)
                     if (sp_o <= 0.0_dp) sp_o = 1.2_dp * d50_o
                     call json_get_real(objs(k_o), "sigma_g", sg_o,  1.0_dp)
                     sg_o = max(1.0_dp, sg_o)
                     call json_get_int(objs(k_o),  "seed",    seed_i, 42)
                     rng_s = int(max(1, seed_i), IK64)
                     r50_o = 0.5_dp * d50_o
                     ln_sg = log(sg_o)
                     x_p = x0_o + 0.5_dp * sp_o
                     do while (x_p <= x1_o + 1.0e-9_dp)
                        r_i = r50_o
                        if (sg_o > 1.0_dp) then
                           rng_s = mod(rng_s * 16807_IK64, 2147483647_IK64)
                           u1_p = max(1.0e-12_dp, real(rng_s, dp) / 2147483647.0_dp)
                           rng_s = mod(rng_s * 16807_IK64, 2147483647_IK64)
                           u2_p = real(rng_s, dp) / 2147483647.0_dp
                           z_g = sqrt(-2.0_dp * log(u1_p)) * cos(TWO_PI_OBS * u2_p)
                           r_i = r50_o * exp(ln_sg * z_g)
                           r_i = max(0.5_dp * r50_o, min(1.8_dp * r50_o, r_i))
                        end if
                        idx_obs = idx_obs + 1
                        cfg%obstacles(idx_obs)%obs_type     = OBS_CYLINDER
                        cfg%obstacles(idx_obs)%xc           = x_p
                        cfg%obstacles(idx_obs)%yc           = y0_o
                        cfg%obstacles(idx_obs)%radius       = r_i
                        cfg%obstacles(idx_obs)%x0           = x_p - r_i
                        cfg%obstacles(idx_obs)%x1           = x_p + r_i
                        cfg%obstacles(idx_obs)%y0           = y0_o - r_i
                        cfg%obstacles(idx_obs)%y1           = y0_o + r_i
                        cfg%obstacles(idx_obs)%permeability = perm_o
                        x_p = x_p + sp_o
                     end do
                  else
                     idx_obs = idx_obs + 1
                     if (trim(otype_str) == "BOX") then
                        cfg%obstacles(idx_obs)%obs_type = OBS_BOX
                     else if (trim(otype_str) == "CYLINDER") then
                        cfg%obstacles(idx_obs)%obs_type = OBS_CYLINDER
                     else if (trim(otype_str) == "ROUGH_BED_SINUS") then
                        cfg%obstacles(idx_obs)%obs_type = OBS_SINUS
                        if (x1_o <= x0_o) x1_o = cfg%lx
                        call json_get_real(objs(k_o), "amplitude",  amp_o,     0.05_dp)
                        call json_get_real(objs(k_o), "wavelength", wavelen_o, 0.2_dp)
                        call json_get_real(objs(k_o), "phase",      phase_o,   0.0_dp)
                        cfg%obstacles(idx_obs)%amplitude  = amp_o
                        cfg%obstacles(idx_obs)%wavelength = wavelen_o
                        cfg%obstacles(idx_obs)%phase      = phase_o
                     else
                        cfg%obstacles(idx_obs)%obs_type = OBS_NONE
                     end if
                     cfg%obstacles(idx_obs)%x0           = x0_o
                     cfg%obstacles(idx_obs)%y0           = y0_o
                     cfg%obstacles(idx_obs)%x1           = x1_o
                     cfg%obstacles(idx_obs)%y1           = y1_o
                     cfg%obstacles(idx_obs)%xc           = xc_o
                     cfg%obstacles(idx_obs)%yc           = yc_o
                     cfg%obstacles(idx_obs)%radius       = rad_o
                     cfg%obstacles(idx_obs)%permeability = perm_o
                  end if
               end do
               cfg%obs_enabled = .true.
               cfg%obs_type    = cfg%obstacles(1)%obs_type
               cfg%obs_x0      = cfg%obstacles(1)%x0
               cfg%obs_y0      = cfg%obstacles(1)%y0
               cfg%obs_x1      = cfg%obstacles(1)%x1
               cfg%obs_y1      = cfg%obstacles(1)%y1
               cfg%obs_xc      = cfg%obstacles(1)%xc
               cfg%obs_yc      = cfg%obstacles(1)%yc
               cfg%obs_radius  = cfg%obstacles(1)%radius
               cfg%obs_perm    = cfg%obstacles(1)%permeability
            end if
         end if
      end if
      if (.not. allocated(cfg%obstacles)) then
         call json_get_obstacle(buf, cfg%obs_type, cfg%obs_x0, cfg%obs_y0, cfg%obs_x1, cfg%obs_y1, &
                                cfg%obs_xc, cfg%obs_yc, cfg%obs_radius, cfg%obs_perm, cfg%obs_enabled)
         if (cfg%obs_enabled) then
            allocate(cfg%obstacles(1))
            cfg%obstacles(1)%obs_type     = cfg%obs_type
            cfg%obstacles(1)%x0           = cfg%obs_x0
            cfg%obstacles(1)%y0           = cfg%obs_y0
            cfg%obstacles(1)%x1           = cfg%obs_x1
            cfg%obstacles(1)%y1           = cfg%obs_y1
            cfg%obstacles(1)%xc           = cfg%obs_xc
            cfg%obstacles(1)%yc           = cfg%obs_yc
            cfg%obstacles(1)%radius       = cfg%obs_radius
            cfg%obstacles(1)%permeability = cfg%obs_perm
         else
            allocate(cfg%obstacles(0))
         end if
      end if
    end block

    ! Initial condition
    call json_get_string(buf, "initial_condition.type", str_val, "")
    if (len_trim(str_val) == 0) then
       call json_get_string(buf, "initial_conditions.type", str_val, "UNIFORM")
    end if
    ! Évaluation de la condition logique
    if (trim(str_val) == "UNIFORM") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_UNIFORM
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "POISEUILLE") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_POISEUILLE
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "VORTEX_SHEAR") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_VORTEX_SHEAR
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "RAYLEIGH_TAYLOR") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_RAYLEIGH_TAYLOR
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "DROPLET") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_DROPLET
    ! Branche conditionnelle alternative pour cylindre immergé (Cas 3.1 Fluids 2021)
    else if (trim(str_val) == "CYLINDER") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_CYLINDER
    ! Branche conditionnelle alternative pour bulle
    else if (trim(str_val) == "BUBBLE") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_BUBBLE
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "DAM_BREAK") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_DAM_BREAK
    ! Branche conditionnelle alternative pour nappe liquide (Cas 3.2 Fluids 2021)
    else if (trim(str_val) == "LIQUID_SHEET") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_LIQUID_SHEET
    ! Branche conditionnelle alternative pour jet liquide visqueux (Cas 3.3 Fluids 2021)
    else if (trim(str_val) == "VISCOUS_JET" .or. trim(str_val) == "JET_BUCKLING") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_VISCOUS_JET
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "LAPLACIAN_TEST") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_LAPLACIAN_TEST
    else if (trim(str_val) == "SOD_SHOCK_TUBE" .or. trim(str_val) == "SOD") then
       cfg%ic_type = IC_SOD_SHOCK_TUBE
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "SINGLE_PHASE") then
       ! Affectation et calcul numérique
       cfg%ic_type = IC_UNIFORM
    end if

    ! Appel de sous-programme modulaire
    call json_get_real(buf, "initial_condition.u", cfg%ic_u, 0.0_dp)
    def_r = cfg%ic_u; call json_get_real(buf, "initial_conditions.u", cfg%ic_u, def_r)
    call json_get_real(buf, "initial_condition.v", cfg%ic_v, 0.0_dp)
    def_r = cfg%ic_v; call json_get_real(buf, "initial_conditions.v", cfg%ic_v, def_r)
    call json_get_real(buf, "initial_condition.center_x", cfg%ic_center_x, 0.5_dp)
    def_r = cfg%ic_center_x; call json_get_real(buf, "initial_conditions.center_x", cfg%ic_center_x, def_r)
    call json_get_real(buf, "initial_condition.center_y", cfg%ic_center_y, 0.5_dp)
    def_r = cfg%ic_center_y; call json_get_real(buf, "initial_conditions.center_y", cfg%ic_center_y, def_r)
    call json_get_real(buf, "initial_condition.radius", cfg%ic_radius, 0.25_dp)
    def_r = cfg%ic_radius; call json_get_real(buf, "initial_conditions.radius", cfg%ic_radius, def_r)
    call json_get_real(buf, "initial_condition.axis_a", cfg%ic_axis_a, 0.0_dp)
    def_r = cfg%ic_axis_a; call json_get_real(buf, "initial_conditions.axis_a", cfg%ic_axis_a, def_r)
    call json_get_real(buf, "initial_condition.axis_b", cfg%ic_axis_b, 0.0_dp)
    def_r = cfg%ic_axis_b; call json_get_real(buf, "initial_conditions.axis_b", cfg%ic_axis_b, def_r)
    if (cfg%ic_type == IC_RAYLEIGH_TAYLOR) then
       call json_get_real(buf, "initial_condition.pert_amp", cfg%ic_pert_amp, 0.05_dp)
    else
       call json_get_real(buf, "initial_condition.pert_amp", cfg%ic_pert_amp, 0.0_dp)
    end if
    def_r = cfg%ic_pert_amp; call json_get_real(buf, "initial_conditions.pert_amp", cfg%ic_pert_amp, def_r)
    call json_get_real(buf, "initial_condition.pert_k", cfg%ic_pert_k, 1.0_dp)
    def_r = cfg%ic_pert_k; call json_get_real(buf, "initial_conditions.pert_k", cfg%ic_pert_k, def_r)
    if (cfg%ic_axis_a <= 0.0_dp .and. cfg%ic_pert_amp > 0.0_dp .and. cfg%ic_radius > 0.0_dp .and. &
        (cfg%ic_type == IC_BUBBLE .or. cfg%ic_type == IC_DROPLET)) then
       cfg%ic_axis_a = cfg%ic_radius * (1.0_dp + cfg%ic_pert_amp)
       cfg%ic_axis_b = cfg%ic_radius / (1.0_dp + cfg%ic_pert_amp)
    end if
    call json_get_real(buf, "initial_condition.box_x0", cfg%ic_box_x0, 0.0_dp)
    def_r = cfg%ic_box_x0; call json_get_real(buf, "initial_conditions.box_x0", cfg%ic_box_x0, def_r)
    call json_get_real(buf, "initial_condition.box_y0", cfg%ic_box_y0, 0.0_dp)
    def_r = cfg%ic_box_y0; call json_get_real(buf, "initial_conditions.box_y0", cfg%ic_box_y0, def_r)
    call json_get_real(buf, "initial_condition.box_x1", cfg%ic_box_x1, 0.5_dp)
    def_r = cfg%ic_box_x1; call json_get_real(buf, "initial_conditions.box_x1", cfg%ic_box_x1, def_r)
    call json_get_real(buf, "initial_condition.box_y1", cfg%ic_box_y1, 0.5_dp)
    def_r = cfg%ic_box_y1; call json_get_real(buf, "initial_conditions.box_y1", cfg%ic_box_y1, def_r)
    call json_get_real(buf, "initial_condition.thickness", cfg%ic_thickness, 0.0003_dp)
    def_r = cfg%ic_thickness; call json_get_real(buf, "initial_conditions.thickness", cfg%ic_thickness, def_r)
    call json_get_real(buf, "initial_condition.jet_width", cfg%ic_jet_width, 0.08_dp)
    def_r = cfg%ic_jet_width; call json_get_real(buf, "initial_conditions.jet_width", cfg%ic_jet_width, def_r)
    call json_get_real(buf, "initial_condition.p_init", cfg%ic_p0, 0.0_dp)
    def_r = cfg%ic_p0; call json_get_real(buf, "initial_condition.p0", cfg%ic_p0, def_r)
    def_r = cfg%ic_p0; call json_get_real(buf, "initial_conditions.p_init", cfg%ic_p0, def_r)
    def_r = cfg%ic_p0; call json_get_real(buf, "initial_conditions.p0", cfg%ic_p0, def_r)
    def_r = cfg%ic_p0; call json_get_real(buf, "initial_condition.p_left", cfg%ic_p0, def_r)
    def_r = cfg%ic_p0; call json_get_real(buf, "initial_conditions.p_left", cfg%ic_p0, def_r)
    call json_get_real(buf, "initial_condition.p_right", cfg%ic_p_right, 0.0_dp)
    def_r = cfg%ic_p_right; call json_get_real(buf, "initial_conditions.p_right", cfg%ic_p_right, def_r)
    call json_get_real(buf, "initial_condition.T_left", cfg%ic_T_left, 0.0_dp)
    def_r = cfg%ic_T_left; call json_get_real(buf, "initial_conditions.T_left", cfg%ic_T_left, def_r)
    call json_get_real(buf, "initial_condition.T_right", cfg%ic_T_right, 0.0_dp)
    def_r = cfg%ic_T_right; call json_get_real(buf, "initial_conditions.T_right", cfg%ic_T_right, def_r)

    ! Solver
    call json_get_string(buf, "solver.type", str_val, "AUGMENTED_LAGRANGIAN")
    ! Évaluation de la condition logique
    if (trim(str_val) == "CONJUGATE_GRADIENT") then
       ! Affectation et calcul numérique
       cfg%solver_type = SOLVER_AUGMENTED_LAGRANGIAN
       ! Affectation et calcul numérique
       cfg%linear_solver = LINEAR_CG
    else if (trim(str_val) == "MONOLITHIC" .or. trim(str_val) == "FULLY_COUPLED" .or. trim(str_val) == "FC") then
       ! Affectation et calcul numérique
       cfg%solver_type = SOLVER_MONOLITHIC
       ! Affectation et calcul numérique
       cfg%linear_solver = LINEAR_BICGSTAB2
    else if (trim(str_val) == "STANDARD_PROJECTION" .or. trim(str_val) == "PROJECTION") then
       ! Affectation et calcul numérique
       cfg%solver_type = SOLVER_STANDARD_PROJECTION
       ! Affectation et calcul numérique
       cfg%linear_solver = LINEAR_BICGSTAB2
    else if (trim(str_val) == "C-AAL" .or. trim(str_val) == "CAAL" .or. &
             trim(str_val) == "COMPRESSIBLE_AAL") then
       ! Formulation C-AAL Compressible Bas-Mach (Fluids 2024, El Ouafa et al.)
       cfg%solver_type = SOLVER_CAAL
       cfg%adaptative_al = .true.
       cfg%compressible = .true.
       call json_get_bool(buf, "physics.enable_ssp_rk3_momentum", cfg%enable_ssp_rk3_momentum, .true.)
       cfg%linear_solver = LINEAR_BICGSTAB2
    else if (trim(str_val) == "ADAPTATIVE_AUGMENTED_LAGRANGIAN" .or. &
             trim(str_val) == "ADAPTIVE_AUGMENTED_LAGRANGIAN" .or. &
             trim(str_val) == "AAL") then
       ! Formulation AAL Incompressible pure (Vincent et al. 2004)
       cfg%solver_type = SOLVER_AAL
       cfg%adaptative_al = .true.
       cfg%linear_solver = LINEAR_BICGSTAB2
    else if (trim(str_val) == "DIRECT" .or. trim(str_val) == "MUMPS") then
       cfg%solver_type = SOLVER_AUGMENTED_LAGRANGIAN
       cfg%linear_solver = LINEAR_DIRECT
    ! Branche par défaut si condition non satisfaite
    else
       ! Affectation et calcul numérique
       cfg%solver_type = SOLVER_AUGMENTED_LAGRANGIAN
       ! Affectation et calcul numérique
       cfg%linear_solver = LINEAR_BICGSTAB2
    end if

    ! Appel de sous-programme modulaire
    if (cfg%linear_solver == LINEAR_DIRECT) then
       call json_get_string(buf, "solver.linear_solver", str_val, "DIRECT")
    else
       call json_get_string(buf, "solver.linear_solver", str_val, "BICGSTAB2")
    end if
    ! Évaluation de la condition logique
    if (trim(str_val) == "BICGSTAB") then
       ! Affectation et calcul numérique
       cfg%linear_solver = LINEAR_BICGSTAB
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "CG" .or. trim(str_val) == "CONJUGATE_GRADIENT") then
       ! Affectation et calcul numérique
       cfg%linear_solver = LINEAR_CG
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "GMRES") then
       ! Affectation et calcul numérique
       cfg%linear_solver = LINEAR_GMRES
    else if (trim(str_val) == "MINRES") then
       ! Solveur MINRES (Paige & Saunders 1975)
       cfg%linear_solver = LINEAR_MINRES
    ! Branche conditionnelle alternative
    else if (trim(str_val) == "DIRECT" .or. trim(str_val) == "MUMPS") then
       ! Affectation et calcul numérique
       cfg%linear_solver = LINEAR_DIRECT
    end if

    ! Appel de sous-programme modulaire
    call json_get_real(buf, "solver.tol", cfg%tol, 1.0e-5_dp)
    ! Appel de sous-programme modulaire
    call json_get_int(buf, "solver.max_iter", cfg%max_iter, 300)
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "solver.r_al", cfg%r_al, 100.0_dp)
    def_b = cfg%adaptative_al; call json_get_bool(buf, "solver.adaptative_al", cfg%adaptative_al, def_b)
    def_b = cfg%adaptative_al; call json_get_bool(buf, "solver.adaptative_r", cfg%adaptative_al, def_b)
    def_b = cfg%adaptative_al; call json_get_bool(buf, "solver.adaptative_r_al", cfg%adaptative_al, def_b)
    def_r = cfg%k_aal; call json_get_real(buf, "solver.k_aal", cfg%k_aal, def_r)
    def_r = cfg%k_aal; call json_get_real(buf, "solver.r_factor", cfg%k_aal, def_r)
    def_r = cfg%uzawa_tol; call json_get_real(buf, "solver.uzawa_tol", cfg%uzawa_tol, def_r)
    def_r = cfg%l0_ref; call json_get_real(buf, "solver.l0_ref", cfg%l0_ref, def_r)
    def_r = cfg%t0_ref; call json_get_real(buf, "solver.t0_ref", cfg%t0_ref, def_r)
    def_r = cfg%u0_ref; call json_get_real(buf, "solver.u0_ref", cfg%u0_ref, def_r)
    def_r = cfg%p0_ref; call json_get_real(buf, "solver.p0_ref", cfg%p0_ref, def_r)
    call json_get_string(buf, "solver.aal_mode", str_val, "PHYSICAL")
    if (trim(str_val) == "ALGEBRAIC" .or. trim(str_val) == "3AL") then
       cfg%aal_mode = AAL_ALGEBRAIC
    else
       cfg%aal_mode = AAL_PHYSICAL
    end if
    call json_get_bool(buf, "solver.aal_projection_corrector", cfg%aal_projection_corrector, .false.)
    ! Appel de sous-programme modulaire
    call json_get_int(buf, "solver.uzawa_iter", cfg%uzawa_iter, 1)
    ! Appel de sous-programme modulaire
    call json_get_bool(buf, "solver.use_precond", cfg%use_precond, .true.)
    ! Appel de sous-programme modulaire
    call json_get_string(buf, "solver.precond_type", str_val, "")
    if (len_trim(str_val) == 0) then
       call json_get_string(buf, "solver.preconditioner", str_val, "JACOBI")
    end if
    if (trim(str_val) == "JACOBI" .or. trim(str_val) == "DIAGONAL") then
       cfg%precond_type = PRECOND_JACOBI
    else if (trim(str_val) == "SSOR" .or. trim(str_val) == "GAUSS_SEIDEL") then
       cfg%precond_type = PRECOND_SSOR
    else if (trim(str_val) == "ILU0" .or. trim(str_val) == "ILU") then
       cfg%precond_type = PRECOND_ILU0
    else if (trim(str_val) == "BLOCK_TRIANGULAR" .or. trim(str_val) == "SCHUR" .or. &
             trim(str_val) == "BT_SBP" .or. trim(str_val) == "BT-SBP" .or. &
             trim(str_val) == "BLOCK" .or. trim(str_val) == "BLOCK_PRECONDITIONER" .or. &
             trim(str_val) == "BLOCK_PRECOND") then
       cfg%precond_type = PRECOND_BLOCK_TRIANGULAR
    else if (trim(str_val) == "BT_SBP_GMG" .or. trim(str_val) == "BT-SBP-GMG" .or. &
             trim(str_val) == "BT_GMG" .or. trim(str_val) == "GMG") then
       cfg%precond_type = PRECOND_BT_SBP_GMG
    else if (trim(str_val) == "BT_PCD_GMG" .or. trim(str_val) == "BT-PCD-GMG" .or. &
             trim(str_val) == "PCD_GMG") then
       cfg%precond_type = PRECOND_BT_PCD_GMG
    else if (trim(str_val) == "BT_PCD" .or. trim(str_val) == "BT-PCD" .or. &
             trim(str_val) == "PCD") then
       cfg%precond_type = PRECOND_BT_PCD
    else if (trim(str_val) == "RB_SSOR" .or. trim(str_val) == "RB-SSOR" .or. &
             trim(str_val) == "RB_GS" .or. trim(str_val) == "RB-GS") then
       cfg%precond_type = PRECOND_RB_SSOR
    else if (trim(str_val) == "CUSTOM") then
       cfg%precond_type = PRECOND_CUSTOM
    else if (trim(str_val) == "NONE") then
       cfg%precond_type = PRECOND_NONE
    end if
    def_b = cfg%mg_enabled;       call json_get_bool(buf, "solver.multigrid.enabled",       cfg%mg_enabled,       def_b)
    def_b = cfg%mg_enabled;       call json_get_bool(buf, "multigrid.enabled",              cfg%mg_enabled,       def_b)
    def_i = cfg%mg_max_levels;    call json_get_int(buf,  "solver.multigrid.max_levels",    cfg%mg_max_levels,    def_i)
    def_i = cfg%mg_max_levels;    call json_get_int(buf,  "multigrid.max_levels",           cfg%mg_max_levels,    def_i)
    def_i = cfg%mg_nu_pre;        call json_get_int(buf,  "solver.multigrid.nu_pre",        cfg%mg_nu_pre,        def_i)
    def_i = cfg%mg_nu_pre;        call json_get_int(buf,  "multigrid.nu_pre",               cfg%mg_nu_pre,        def_i)
    def_i = cfg%mg_nu_post;       call json_get_int(buf,  "solver.multigrid.nu_post",       cfg%mg_nu_post,       def_i)
    def_i = cfg%mg_nu_post;       call json_get_int(buf,  "multigrid.nu_post",              cfg%mg_nu_post,       def_i)
    def_i = cfg%mg_coarse_sweeps; call json_get_int(buf,  "solver.multigrid.coarse_sweeps", cfg%mg_coarse_sweeps, def_i)
    def_i = cfg%mg_coarse_sweeps; call json_get_int(buf,  "multigrid.coarse_sweeps",        cfg%mg_coarse_sweeps, def_i)
    def_r = cfg%mg_omega;         call json_get_real(buf, "solver.multigrid.omega",         cfg%mg_omega,         def_r)
    def_r = cfg%mg_omega;         call json_get_real(buf, "multigrid.omega",                cfg%mg_omega,         def_r)
    ! Appel de sous-programme modulaire
    def_r = cfg%steady_state_tol; call json_get_real(buf, "steady_state_tol", cfg%steady_state_tol, def_r)
    ! Appel de sous-programme modulaire
    def_r = cfg%steady_state_tol; call json_get_real(buf, "solver.steady_state_tol", cfg%steady_state_tol, def_r)

    ! VOF parameters
    call json_get_string(buf, "vof.advection_method", cfg%advection_method, "WEYMOUTH_YUE")
    ! Appel de sous-programme modulaire
    call json_get_string(buf, "vof.reconstruction_method", cfg%reconstruction_method, "PLIC")
    ! Appel de sous-programme modulaire
    call json_get_string(buf, "vof.tvd_limiter", cfg%tvd_limiter, "NONE")
    ! Appel de sous-programme modulaire
    call json_get_real(buf, "vof.cfl_vof", cfg%cfl_vof, 0.5_dp)

    ! Paramètres des marqueurs lagrangiens non connectés et interpolation CVI
    def_b = cfg%use_markers; call json_get_bool(buf, "vof.use_markers", cfg%use_markers, def_b)
    def_b = cfg%use_markers; call json_get_bool(buf, "markers.enabled", cfg%use_markers, def_b)
    def_i = cfg%markers_per_cell; call json_get_int(buf, "vof.markers_per_cell", cfg%markers_per_cell, def_i)
    def_i = cfg%markers_per_cell; call json_get_int(buf, "markers.markers_per_cell", cfg%markers_per_cell, def_i)
    def_s = cfg%marker_advection_scheme
    call json_get_string(buf, "vof.marker_advection_scheme", cfg%marker_advection_scheme, trim(def_s))
    def_s = cfg%marker_advection_scheme
    call json_get_string(buf, "markers.advection_scheme", cfg%marker_advection_scheme, trim(def_s))
    def_b = cfg%marker_curvature; call json_get_bool(buf, "vof.marker_curvature", cfg%marker_curvature, def_b)
    def_b = cfg%marker_curvature; call json_get_bool(buf, "markers.use_marker_curvature", cfg%marker_curvature, def_b)
    def_b = cfg%marker_normals_plic; call json_get_bool(buf, "vof.marker_normals_plic", cfg%marker_normals_plic, def_b)
    def_b = cfg%marker_normals_plic; call json_get_bool(buf, "markers.use_marker_normals_plic", cfg%marker_normals_plic, def_b)
    def_i = cfg%marker_max_per_cell; call json_get_int(buf, "vof.marker_max_per_cell", cfg%marker_max_per_cell, def_i)
    def_i = cfg%marker_max_per_cell; call json_get_int(buf, "markers.max_per_cell", cfg%marker_max_per_cell, def_i)
    def_b = cfg%write_markers_vtk; call json_get_bool(buf, "vof.write_markers_vtk", cfg%write_markers_vtk, def_b)
    def_b = cfg%write_markers_vtk; call json_get_bool(buf, "markers.write_vtk", cfg%write_markers_vtk, def_b)

    ! Cohérence stricte : le schéma algébrique TVD ne s'accompagne d'aucune reconstruction géométrique,
    ! tandis que les schémas géométriques (WEYMOUTH_YUE, CIAM) n'utilisent pas de limiteur TVD.
    if (trim(cfg%advection_method) == "VOF_TVD" .or. trim(cfg%advection_method) == "TVD") then
       cfg%reconstruction_method = "NONE"
       if (trim(cfg%tvd_limiter) == "NONE" .or. len_trim(cfg%tvd_limiter) == 0) then
          cfg%tvd_limiter = "SUPERBEE"
       end if
    else
       if (trim(cfg%reconstruction_method) == "NONE" .or. len_trim(cfg%reconstruction_method) == 0) then
          cfg%reconstruction_method = "PLIC"
       end if
       cfg%tvd_limiter = "NONE"
    end if

    ! Output
    call json_get_string(buf, "output.output_dir", cfg%output_dir, "output")
    ! Appel de sous-programme modulaire
    def_s = cfg%output_dir; call json_get_string(buf, "output.directory", cfg%output_dir, trim(def_s))
    ! Appel de sous-programme modulaire
    call json_get_int(buf, "output.vtk_interval", cfg%vtk_interval, 50)
    ! Appel de sous-programme modulaire
    call json_get_int(buf, "output.log_interval", cfg%log_interval, 10)
    ! Appel de sous-programme modulaire
    call json_get_bool(buf, "output.write_csv_history", cfg%write_csv, .true.)

    ! Transport scalaire VSM-CVI et benchmark rotation solide (Palier P1)
    def_b = cfg%vsm%enabled; call json_get_bool(buf,   "vsm.enabled",             cfg%vsm%enabled,             def_b)
    def_i = cfg%vsm%ppdpc; call json_get_int(buf,    "vsm.ppdpc",               cfg%vsm%ppdpc,               def_i)
    def_s = cfg%vsm%advection_scheme; call json_get_string(buf, "vsm.advection_scheme",    cfg%vsm%advection_scheme,    trim(def_s))
    def_s = cfg%vsm%time_splitting; call json_get_string(buf, "vsm.time_splitting",      cfg%vsm%time_splitting,      trim(def_s))
    def_s = cfg%vsm%diffusion_time; call json_get_string(buf, "vsm.diffusion_time",      cfg%vsm%diffusion_time,      trim(def_s))
    def_s = cfg%vsm%reseeding_mode; call json_get_string(buf, "vsm.reseeding_mode",      cfg%vsm%reseeding_mode,      trim(def_s))
    def_i = cfg%vsm%max_per_quadrant; call json_get_int(buf,    "vsm.max_per_quadrant",    cfg%vsm%max_per_quadrant,    def_i)
    def_b = cfg%vsm%write_particles_vtk; call json_get_bool(buf,   "vsm.write_particles_vtk", cfg%vsm%write_particles_vtk, def_b)

    def_r = cfg%scalar_rotation%omega
    call json_get_real(buf,   "scalar_rotation.omega",         cfg%scalar_rotation%omega,         def_r)
    def_r = cfg%scalar_rotation%rot_center_x
    call json_get_real(buf,   "scalar_rotation.rot_center_x",  cfg%scalar_rotation%rot_center_x,  def_r)
    def_r = cfg%scalar_rotation%rot_center_y
    call json_get_real(buf,   "scalar_rotation.rot_center_y",  cfg%scalar_rotation%rot_center_y,  def_r)
    def_r = cfg%scalar_rotation%peak_center_x
    call json_get_real(buf,   "scalar_rotation.peak_center_x", cfg%scalar_rotation%peak_center_x, def_r)
    def_r = cfg%scalar_rotation%peak_center_y
    call json_get_real(buf,   "scalar_rotation.peak_center_y", cfg%scalar_rotation%peak_center_y, def_r)
    def_r = cfg%scalar_rotation%peak_radius
    call json_get_real(buf,   "scalar_rotation.peak_radius",   cfg%scalar_rotation%peak_radius,   def_r)
    def_r = cfg%scalar_rotation%diffusivity
    call json_get_real(buf,   "scalar_rotation.diffusivity",   cfg%scalar_rotation%diffusivity,   def_r)
    def_r = cfg%scalar_rotation%dom_radius
    call json_get_real(buf,   "scalar_rotation.dom_radius",    cfg%scalar_rotation%dom_radius,    def_r)
    def_i = cfg%scalar_rotation%bessel_modes
    call json_get_int(buf,    "scalar_rotation.bessel_modes",  cfg%scalar_rotation%bessel_modes,  def_i)
    def_s = cfg%scalar_rotation%scheme
    call json_get_string(buf, "scalar_rotation.scheme",        cfg%scalar_rotation%scheme,        trim(def_s))

    ! Transport scalaire couplé (Palier P2)
    call json_get_bool(buf,   "scalar_transport.enabled",                cfg%scalar_transport%enabled,                .false.)
    call json_get_string(buf, "scalar_transport.field_name",             cfg%scalar_transport%field_name,             "Scalar_Phi")
    call json_get_string(buf, "scalar_transport.scheme",                 cfg%scalar_transport%scheme,                 "VSM_CVI")
    call json_get_real(buf,   "scalar_transport.diffusivity",            cfg%scalar_transport%diffusivity,            1.0e-5_dp)
    call json_get_bool(buf,   "scalar_transport.phase_confined",         cfg%scalar_transport%phase_confined,         .true.)
    call json_get_real(buf,   "scalar_transport.water_threshold",        cfg%scalar_transport%water_threshold,        0.5_dp)
    call json_get_bool(buf,   "scalar_transport.mask_obstacles",         cfg%scalar_transport%mask_obstacles,         .true.)
    call json_get_bool(buf,   "scalar_transport.drop_outflow_particles", cfg%scalar_transport%drop_outflow_particles, .true.)
    call json_get_bool(buf,   "scalar_transport.write_diagnostics",      cfg%scalar_transport%write_diagnostics,      .true.)
    call json_get_real(buf,   "scalar_transport.ic_value",               cfg%scalar_transport%ic_value,               0.0_dp)
    call json_get_string(buf, "scalar_transport.ic_type",                cfg%scalar_transport%ic_type,                "ZERO")
    call json_get_real(buf,   "scalar_transport.ic_x0",                  cfg%scalar_transport%ic_x0,                  0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_y0",                  cfg%scalar_transport%ic_y0,                  0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_x1",                  cfg%scalar_transport%ic_x1,                  0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_y1",                  cfg%scalar_transport%ic_y1,                  0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_xc",                  cfg%scalar_transport%ic_xc,                  0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_yc",                  cfg%scalar_transport%ic_yc,                  0.0_dp)
    call json_get_real(buf,   "scalar_transport.ic_radius",              cfg%scalar_transport%ic_radius,              0.1_dp)
    block
      character(len=:), allocatable :: arr_str
      character(len=:), allocatable :: src_objs(:)
      logical :: arr_found
      integer :: n_src, k_s, n_stn

      call json_find_array_slice(buf, "scalar_transport.sources", arr_str, arr_found)
      if (arr_found) then
         call json_extract_objects(arr_str, src_objs, n_src)
         allocate(cfg%scalar_transport%sources(n_src))
         do k_s = 1, n_src
            call json_get_string(src_objs(k_s), "type",    cfg%scalar_transport%sources(k_s)%stype,   "BOX")
            call json_get_real(src_objs(k_s),   "x0",      cfg%scalar_transport%sources(k_s)%x0,      0.0_dp)
            call json_get_real(src_objs(k_s),   "y0",      cfg%scalar_transport%sources(k_s)%y0,      0.0_dp)
            call json_get_real(src_objs(k_s),   "x1",      cfg%scalar_transport%sources(k_s)%x1,      0.0_dp)
            call json_get_real(src_objs(k_s),   "y1",      cfg%scalar_transport%sources(k_s)%y1,      0.0_dp)
            call json_get_real(src_objs(k_s),   "xc",      cfg%scalar_transport%sources(k_s)%xc,      0.0_dp)
            call json_get_real(src_objs(k_s),   "yc",      cfg%scalar_transport%sources(k_s)%yc,      0.0_dp)
            call json_get_real(src_objs(k_s),   "radius",  cfg%scalar_transport%sources(k_s)%radius,  0.05_dp)
            call json_get_real(src_objs(k_s),   "rate",    cfg%scalar_transport%sources(k_s)%rate,    0.0_dp)
            call json_get_real(src_objs(k_s),   "t_start", cfg%scalar_transport%sources(k_s)%t_start, 0.0_dp)
            call json_get_real(src_objs(k_s),   "t_end",   cfg%scalar_transport%sources(k_s)%t_end,   1.0e30_dp)
         end do
      else
         allocate(cfg%scalar_transport%sources(0))
      end if

      call json_find_array_slice(buf, "scalar_transport.station_x", arr_str, arr_found)
      if (arr_found) then
         call json_extract_real_array(arr_str, cfg%scalar_transport%station_x, n_stn)
      else
         allocate(cfg%scalar_transport%station_x(0))
      end if
    end block

    ! Transport de sédiments & courants de turbidité (Palier P3)
    call json_get_bool(buf,   "sediment.enabled",                cfg%sediment%enabled,                .false.)
    call json_get_string(buf, "sediment.field_name",             cfg%sediment%field_name,             "Scalar_S")
    call json_get_string(buf, "sediment.scheme",                 cfg%sediment%scheme,                 "VSM_CVI")
    call json_get_string(buf, "sediment.buoyancy_mode",          cfg%sediment%buoyancy_mode,          "BOUSSINESQ")
    call json_get_string(buf, "sediment.settling_model",         cfg%sediment%settling_model,         "CONSTANT")
    call json_get_string(buf, "sediment.settling_splitting",     cfg%sediment%settling_splitting,     "STRANG_VERTICAL")
    call json_get_string(buf, "sediment.viscosity_model",        cfg%sediment%viscosity_model,        "CONSTANT")
    call json_get_real(buf,   "sediment.rho_s",                  cfg%sediment%rho_s,                  2650.0_dp)
    call json_get_real(buf,   "sediment.beta_s",                 cfg%sediment%beta_s,                 -1.0_dp)
    call json_get_real(buf,   "sediment.S_ref",                  cfg%sediment%S_ref,                  0.0_dp)
    call json_get_real(buf,   "sediment.S_max",                  cfg%sediment%S_max,                  0.65_dp)
    call json_get_real(buf,   "sediment.rz_exponent",            cfg%sediment%rz_exponent,            4.65_dp)
    call json_get_real(buf,   "sediment.w_s0",                   cfg%sediment%w_s0,                   0.0_dp)
    call json_get_real(buf,   "sediment.diffusivity",            cfg%sediment%diffusivity,            1.0e-5_dp)
    call json_get_bool(buf,   "sediment.bed_flux_enabled",       cfg%sediment%bed_flux_enabled,       .true.)
    call json_get_bool(buf,   "sediment.deposit_on_obstacles",   cfg%sediment%deposit_on_obstacles,   .true.)
    call json_get_real(buf,   "sediment.tau_cd",                 cfg%sediment%tau_cd,                 -1.0_dp)
    call json_get_real(buf,   "sediment.tau_ce",                 cfg%sediment%tau_ce,                 0.2_dp)
    call json_get_real(buf,   "sediment.M_e",                    cfg%sediment%M_e,                    0.0_dp)
    call json_get_bool(buf,   "sediment.erodible_infinite_bed",  cfg%sediment%erodible_infinite_bed,  .false.)
    call json_get_real(buf,   "sediment.initial_bed_mass",       cfg%sediment%initial_bed_mass,       0.0_dp)
    call json_get_bool(buf,   "sediment.phase_confined",         cfg%sediment%phase_confined,         .true.)
    call json_get_real(buf,   "sediment.water_threshold",        cfg%sediment%water_threshold,        0.5_dp)
    call json_get_bool(buf,   "sediment.mask_obstacles",         cfg%sediment%mask_obstacles,         .true.)
    call json_get_bool(buf,   "sediment.drop_outflow_particles", cfg%sediment%drop_outflow_particles, .true.)
    call json_get_bool(buf,   "sediment.write_diagnostics",      cfg%sediment%write_diagnostics,      .true.)
    call json_get_real(buf,   "sediment.ic_value",               cfg%sediment%ic_value,               0.0_dp)
    call json_get_string(buf, "sediment.ic_type",                cfg%sediment%ic_type,                "ZERO")
    call json_get_real(buf,   "sediment.ic_x0",                  cfg%sediment%ic_x0,                  0.0_dp)
    call json_get_real(buf,   "sediment.ic_y0",                  cfg%sediment%ic_y0,                  0.0_dp)
    call json_get_real(buf,   "sediment.ic_x1",                  cfg%sediment%ic_x1,                  0.0_dp)
    call json_get_real(buf,   "sediment.ic_y1",                  cfg%sediment%ic_y1,                  0.0_dp)
    call json_get_real(buf,   "sediment.ic_xc",                  cfg%sediment%ic_xc,                  0.0_dp)
    call json_get_real(buf,   "sediment.ic_yc",                  cfg%sediment%ic_yc,                  0.0_dp)
    call json_get_real(buf,   "sediment.ic_radius",              cfg%sediment%ic_radius,              0.1_dp)
    block
      character(len=:), allocatable :: arr_str_s
      character(len=:), allocatable :: src_objs_s(:)
      logical :: arr_found_s
      integer :: n_src_s, k_ss, n_stn_s

      call json_find_array_slice(buf, "sediment.sources", arr_str_s, arr_found_s)
      if (arr_found_s) then
         call json_extract_objects(arr_str_s, src_objs_s, n_src_s)
         allocate(cfg%sediment%sources(n_src_s))
         do k_ss = 1, n_src_s
            call json_get_string(src_objs_s(k_ss), "type",    cfg%sediment%sources(k_ss)%stype,   "BOX")
            call json_get_real(src_objs_s(k_ss),   "x0",      cfg%sediment%sources(k_ss)%x0,      0.0_dp)
            call json_get_real(src_objs_s(k_ss),   "y0",      cfg%sediment%sources(k_ss)%y0,      0.0_dp)
            call json_get_real(src_objs_s(k_ss),   "x1",      cfg%sediment%sources(k_ss)%x1,      0.0_dp)
            call json_get_real(src_objs_s(k_ss),   "y1",      cfg%sediment%sources(k_ss)%y1,      0.0_dp)
            call json_get_real(src_objs_s(k_ss),   "xc",      cfg%sediment%sources(k_ss)%xc,      0.0_dp)
            call json_get_real(src_objs_s(k_ss),   "yc",      cfg%sediment%sources(k_ss)%yc,      0.0_dp)
            call json_get_real(src_objs_s(k_ss),   "radius",  cfg%sediment%sources(k_ss)%radius,  0.05_dp)
            call json_get_real(src_objs_s(k_ss),   "rate",    cfg%sediment%sources(k_ss)%rate,    0.0_dp)
            call json_get_real(src_objs_s(k_ss),   "t_start", cfg%sediment%sources(k_ss)%t_start, 0.0_dp)
            call json_get_real(src_objs_s(k_ss),   "t_end",   cfg%sediment%sources(k_ss)%t_end,   1.0e30_dp)
         end do
      else
         allocate(cfg%sediment%sources(0))
      end if

      call json_find_array_slice(buf, "sediment.station_x", arr_str_s, arr_found_s)
      if (arr_found_s) then
         call json_extract_real_array(arr_str_s, cfg%sediment%station_x, n_stn_s)
      else
         allocate(cfg%sediment%station_x(0))
      end if
    end block

    ! Paramètres de turbulence sous-maille LES & diffusivités turbulentes (Palier P4)
    call json_get_bool(buf,   "turbulence.enabled",                     cfg%turbulence%enabled,                     .false.)
    call json_get_string(buf, "turbulence.model",                       cfg%turbulence%model,                       "WALE")
    call json_get_real(buf,   "turbulence.C_s",                         cfg%turbulence%C_s,                         0.17_dp)
    call json_get_real(buf,   "turbulence.C_w",                         cfg%turbulence%C_w,                         0.325_dp)
    call json_get_real(buf,   "turbulence.C_v",                         cfg%turbulence%C_v,                         0.07_dp)
    call json_get_real(buf,   "turbulence.Pr_t",                        cfg%turbulence%Pr_t,                        0.9_dp)
    call json_get_real(buf,   "turbulence.Sc_t_phi",                    cfg%turbulence%Sc_t_phi,                    0.7_dp)
    call json_get_real(buf,   "turbulence.Sc_t_S",                      cfg%turbulence%Sc_t_S,                      0.7_dp)
    call json_get_string(buf, "turbulence.wall_damping",                cfg%turbulence%wall_damping,                "NONE")
    call json_get_bool(buf,   "turbulence.two_phase_water_only",        cfg%turbulence%two_phase_water_only,        .true.)
    call json_get_bool(buf,   "turbulence.buoyancy_damping",            cfg%turbulence%buoyancy_damping,            .false.)
    call json_get_real(buf,   "turbulence.u_star",                      cfg%turbulence%u_star,                      0.0_dp)
    call json_get_real(buf,   "turbulence.channel_height",              cfg%turbulence%channel_height,              0.0_dp)
    call json_get_string(buf, "turbulence.wall_stress_model",           cfg%turbulence%wall_stress_model,           "VISCOUS")
    call json_get_real(buf,   "turbulence.bed_Cd",                      cfg%turbulence%bed_Cd,                      0.0025_dp)
     call json_get_real(buf,   "turbulence.roughness_ks",                cfg%turbulence%roughness_ks,                0.0_dp)
     call json_get_bool(buf,   "turbulence.fix_thermal_boussinesq_sign", cfg%turbulence%fix_thermal_boussinesq_sign, .false.)

     ! Paramètres du module biofilm poreux Darcy-Brinkman-Stokes (Palier B1)
     call json_get_bool(buf,   "biofilm.enabled",             cfg%biofilm%enabled,             .false.)
     call json_get_string(buf, "biofilm.perm_model",          cfg%biofilm%perm_model,          "KOZENY_CARMAN")
     call json_get_real(buf,   "biofilm.K0_bio",              cfg%biofilm%K0_bio,              1.0e-6_dp)
     call json_get_real(buf,   "biofilm.rho_bio",             cfg%biofilm%rho_bio,             1040.0_dp)
     call json_get_real(buf,   "biofilm.eps_min",             cfg%biofilm%eps_min,             0.10_dp)
     call json_get_string(buf, "biofilm.les_damping_mode",    cfg%biofilm%les_damping_mode,    "POROSITY_POWER")
     call json_get_real(buf,   "biofilm.les_damping_exp",     cfg%biofilm%les_damping_exp,     2.0_dp)
     call json_get_real(buf,   "biofilm.eps_turb_thresh",     cfg%biofilm%eps_turb_thresh,     0.99_dp)
     call json_get_string(buf, "biofilm.diffusivity_model",   cfg%biofilm%diffusivity_model,   "MILLINGTON_QUIRK")
     call json_get_real(buf,   "biofilm.diffusivity_ratio",   cfg%biofilm%diffusivity_ratio,   0.25_dp)
     call json_get_bool(buf,   "biofilm.allow_scalar_inside", cfg%biofilm%allow_scalar_inside, .true.)
     call json_get_bool(buf,   "biofilm.write_diagnostics",   cfg%biofilm%write_diagnostics,   .true.)
     call json_get_string(buf, "biofilm.ic_type",             cfg%biofilm%ic_type,             "ZERO")
     call json_get_real(buf,   "biofilm.ic_eps0",             cfg%biofilm%ic_eps0,             0.25_dp)
     call json_get_real(buf,   "biofilm.ic_x0",               cfg%biofilm%ic_x0,               0.0_dp)
     call json_get_real(buf,   "biofilm.ic_y0",               cfg%biofilm%ic_y0,               0.0_dp)
     call json_get_real(buf,   "biofilm.ic_x1",               cfg%biofilm%ic_x1,               1.0_dp)
     call json_get_real(buf,   "biofilm.ic_y1",               cfg%biofilm%ic_y1,               0.2_dp)
     call json_get_real(buf,   "biofilm.ic_xc",               cfg%biofilm%ic_xc,               0.5_dp)
     call json_get_real(buf,   "biofilm.ic_yc",               cfg%biofilm%ic_yc,               0.0_dp)
     call json_get_real(buf,   "biofilm.ic_radius",           cfg%biofilm%ic_radius,           0.1_dp)
     call json_get_real(buf,   "biofilm.ic_smooth_delta",     cfg%biofilm%ic_smooth_delta,     0.02_dp)
     call json_get_real(buf,   "biofilm.ic_layer_thickness",  cfg%biofilm%ic_layer_thickness,  0.04_dp)
     call json_get_bool(buf,   "biofilm.reaction_enabled",    cfg%biofilm%reaction_enabled,    .false.)
     call json_get_bool(buf,   "biofilm.growth_enabled",      cfg%biofilm%growth_enabled,      .false.)
     call json_get_string(buf, "biofilm.kinetics_model",      cfg%biofilm%kinetics_model,      "MONOD")
     call json_get_real(buf,   "biofilm.mu_max",              cfg%biofilm%mu_max,              1.5e-4_dp)
     call json_get_real(buf,   "biofilm.yield_Y",             cfg%biofilm%yield_Y,             0.45_dp)
     call json_get_real(buf,   "biofilm.Ks",                  cfg%biofilm%Ks,                  0.05_dp)
     call json_get_real(buf,   "biofilm.kd",                  cfg%biofilm%kd,                  1.0e-5_dp)
     call json_get_real(buf,   "biofilm.tau_in",              cfg%biofilm%tau_in,              0.0_dp)
     call json_get_real(buf,   "biofilm.k_det",               cfg%biofilm%k_det,               0.0_dp)
     call json_get_real(buf,   "biofilm.tau_ce_bio",          cfg%biofilm%tau_ce_bio,          0.5_dp)
     call json_get_real(buf,   "biofilm.k_att",               cfg%biofilm%k_att,               0.0_dp)
     call json_get_bool(buf,   "biofilm.couple_detachment_to_sediment", cfg%biofilm%couple_detachment_to_sediment, .false.)
     call json_get_real(buf,   "biofilm.time_accel",          cfg%biofilm%time_accel,          1.0_dp)
     call json_get_int(buf,    "biofilm.update_interval",     cfg%biofilm%update_interval,     1)
     call json_get_int(buf,    "biofilm.fct_max_passes",      cfg%biofilm%fct_max_passes,      256)
     cfg%biofilm%update_interval = max(1, cfg%biofilm%update_interval)
     cfg%biofilm%fct_max_passes  = max(1, cfg%biofilm%fct_max_passes)
     call json_get_string(buf, "biofilm.rheology_model",      cfg%biofilm%rheology_model,      "NONE")
     call json_get_real(buf,   "biofilm.eps_hb_K",            cfg%biofilm%eps_hb_K,            1.0_dp)
     call json_get_real(buf,   "biofilm.eps_hb_n",            cfg%biofilm%eps_hb_n,            1.0_dp)
     call json_get_real(buf,   "biofilm.eps_hb_tau_y",        cfg%biofilm%eps_hb_tau_y,        0.0_dp)
     call json_get_real(buf,   "biofilm.eps_hb_m_reg",        cfg%biofilm%eps_hb_m_reg,        200.0_dp)
     call json_get_real(buf,   "biofilm.eps_hb_gamma_min",    cfg%biofilm%eps_hb_gamma_min,    1.0e-6_dp)
     call json_get_real(buf,   "biofilm.eps_hb_mu_max",       cfg%biofilm%eps_hb_mu_max,       50.0_dp)
     call json_get_real(buf,   "biofilm.eps_cy_mu0",          cfg%biofilm%eps_cy_mu0,          10.0_dp)
     call json_get_real(buf,   "biofilm.eps_cy_mu_inf",       cfg%biofilm%eps_cy_mu_inf,       1.0e-3_dp)
     call json_get_real(buf,   "biofilm.eps_cy_lambda",       cfg%biofilm%eps_cy_lambda,       1.0_dp)
     call json_get_real(buf,   "biofilm.eps_cy_n",            cfg%biofilm%eps_cy_n,            0.5_dp)
     call json_get_real(buf,   "biofilm.eps_cy_a",            cfg%biofilm%eps_cy_a,            2.0_dp)
     call json_get_real(buf,   "biofilm.sigma_vm_crit",       cfg%biofilm%sigma_vm_crit,       0.0_dp)
     call json_get_real(buf,   "biofilm.k_slough",            cfg%biofilm%k_slough,            0.0_dp)
   end subroutine load_config_from_json

   pure real(dp) function kozeny_carman_inv_k(b_val, eps_f, cfg)
     real(dp),               intent(in) :: b_val, eps_f
     type(biofilm_config_t), intent(in) :: cfg
     real(dp) :: k0, e_eff, phi_b

     if ((.not. cfg%enabled) .or. b_val <= 1.0e-15_dp) then
        kozeny_carman_inv_k = 0.0_dp
        return
     end if
     k0 = max(1.0e-30_dp, cfg%K0_bio)
     if (trim(cfg%perm_model) == "CONSTANT_POROUS") then
        kozeny_carman_inv_k = 1.0_dp / k0
        return
     end if
     e_eff = max(min(max(eps_f, cfg%eps_min), 1.0_dp), max(1.0e-6_dp, cfg%eps_min))
     phi_b = max(0.0_dp, 1.0_dp - e_eff)
     kozeny_carman_inv_k = (phi_b * phi_b) / (k0 * e_eff * e_eff * e_eff)
   end function kozeny_carman_inv_k

   pure real(dp) function biofilm_les_factor(eps_f, cfg)
     real(dp),               intent(in) :: eps_f
     type(biofilm_config_t), intent(in) :: cfg
     real(dp) :: den, s

     if ((.not. cfg%enabled) .or. eps_f >= 1.0_dp - 1.0e-12_dp) then
        biofilm_les_factor = 1.0_dp
        return
     end if
     if (trim(cfg%les_damping_mode) == "NONE") then
        biofilm_les_factor = 1.0_dp
        return
     end if
     if (trim(cfg%les_damping_mode) == "HARD_THRESHOLD") then
        biofilm_les_factor = merge(0.0_dp, 1.0_dp, eps_f < cfg%eps_turb_thresh)
        return
     end if
     den = max(1.0e-12_dp, 1.0_dp - cfg%eps_min)
     s = min(1.0_dp, max(0.0_dp, (eps_f - cfg%eps_min) / den))
     biofilm_les_factor = s ** max(0.0_dp, cfg%les_damping_exp)
   end function biofilm_les_factor

   pure real(dp) function biofilm_diffusivity_factor(b_val, eps_f, cfg)
     real(dp),               intent(in) :: b_val, eps_f
     type(biofilm_config_t), intent(in) :: cfg
     real(dp) :: e_eff

     if ((.not. cfg%enabled) .or. b_val <= 1.0e-15_dp) then
        biofilm_diffusivity_factor = 1.0_dp
        return
     end if
     if (trim(cfg%diffusivity_model) == "CONSTANT_RATIO") then
        biofilm_diffusivity_factor = min(1.0_dp, max(0.0_dp, cfg%diffusivity_ratio))
        return
     end if
     e_eff = min(1.0_dp, max(cfg%eps_min, eps_f))
     biofilm_diffusivity_factor = e_eff ** (4.0_dp / 3.0_dp)
   end function biofilm_diffusivity_factor

   pure real(dp) function monod_consumption_coeff(phi_val, b_val, cfg)
     real(dp),               intent(in) :: phi_val, b_val
     type(biofilm_config_t), intent(in) :: cfg
     real(dp) :: mu_b, denom

     if ((.not. cfg%enabled) .or. (.not. cfg%reaction_enabled) .or. b_val <= 1.0e-15_dp) then
        monod_consumption_coeff = 0.0_dp
        return
     end if
     mu_b = max(0.0_dp, cfg%mu_max) * b_val / max(1.0e-12_dp, cfg%yield_Y)
     if (trim(cfg%kinetics_model) == "FIRST_ORDER") then
        monod_consumption_coeff = mu_b / max(1.0e-12_dp, cfg%Ks)
        return
     end if
     denom = cfg%Ks + max(0.0_dp, phi_val)
     monod_consumption_coeff = merge(mu_b / denom, 0.0_dp, denom > 1.0e-30_dp)
   end function monod_consumption_coeff

   pure real(dp) function eval_herschel_bulkley_mu(gamma_dot, k_cons, n_idx, tau_y, m_reg, gamma_min, mu_max)
     real(dp), intent(in) :: gamma_dot, k_cons, n_idx, tau_y, m_reg, gamma_min, mu_max
     real(dp) :: gd, gd_eff, visc_pl, visc_yield, m, mg, reg_factor, cap

     gd = max(0.0_dp, gamma_dot)
     gd_eff = max(gd, max(1.0e-12_dp, gamma_min))
     visc_pl = max(0.0_dp, k_cons) * (gd_eff ** (n_idx - 1.0_dp))
     visc_yield = 0.0_dp
     if (tau_y > 0.0_dp) then
        m = max(0.0_dp, m_reg)
        mg = m * gd
        if (mg < 1.0e-6_dp) then
           reg_factor = m * (1.0_dp - 0.5_dp * mg)
        else
           reg_factor = (1.0_dp - exp(-mg)) / gd
        end if
        visc_yield = tau_y * reg_factor
     end if
     cap = merge(mu_max, 1.0e12_dp, mu_max > 0.0_dp)
     eval_herschel_bulkley_mu = min(cap, visc_pl + visc_yield)
   end function eval_herschel_bulkley_mu

   pure real(dp) function eval_carreau_yasuda_mu(gamma_dot, mu0, mu_inf, lambda, n_idx, a_exp)
     real(dp), intent(in) :: gamma_dot, mu0, mu_inf, lambda, n_idx, a_exp
     real(dp) :: gd, a, lg, base

     gd = max(0.0_dp, gamma_dot)
     a = max(1.0e-6_dp, a_exp)
     lg = max(0.0_dp, lambda) * gd
     base = 1.0_dp + (lg ** a)
     eval_carreau_yasuda_mu = mu_inf + (mu0 - mu_inf) * (base ** ((n_idx - 1.0_dp) / a))
   end function eval_carreau_yasuda_mu

   pure real(dp) function eval_von_mises_stress_2d(mu_eff, g11, g22, g12, g21)
     real(dp), intent(in) :: mu_eff, g11, g22, g12, g21
     real(dp) :: mu, tau11, tau22, tau12, tr_third, d11, d22, d33

     mu = max(0.0_dp, mu_eff)
     tau11 = 2.0_dp * mu * g11
     tau22 = 2.0_dp * mu * g22
     tau12 = mu * (g12 + g21)
     tr_third = (tau11 + tau22) / 3.0_dp
     d11 = tau11 - tr_third
     d22 = tau22 - tr_third
     d33 = -tr_third
     eval_von_mises_stress_2d = sqrt(1.5_dp * (d11 * d11 + d22 * d22 + d33 * d33 + 2.0_dp * tau12 * tau12))
   end function eval_von_mises_stress_2d

end module module_config
