!===============================================================================
! Module : module_constants
! Description : Définition des constantes physiques fondamentales, paramètres
!               numériques seuils, énumérations de conditions aux limites, types
!               de solveurs et schémas convectifs pour le code COVOF 2D.
!===============================================================================
module module_constants
  ! Importation du paramètre de précision double standardisé
  use module_precision, only: dp
  ! Obligation stricte de typage explicite pour toutes les constantes
  implicit none
  ! Encapsulation : seules les constantes marquées 'public' sont exportées
  private

  ! --- 1. Constantes Mathématiques et Physiques Fondamentales ---
  ! Valeur exacte du nombre Pi (35 décimales significatives en précision double)
  real(dp), parameter, public :: PI = 3.141592653589793238462643383279502884197_dp
  ! Seuil numérique infinitésimal pour prévenir les divisions par zéro dans les gradients
  real(dp), parameter, public :: EPS_SMALL = 1.0e-30_dp
  ! Perméabilité de Darcy par défaut dans les obstacles solides pénalisés (loi de Brinkman)
  real(dp), parameter, public :: PERMEABILITY_SOLID_DEFAULT = 1.0e-40_dp

  ! --- 2. Conditions aux Limites Hydrodynamiques (Vitesse) ---
  ! Vitesse imposée (Adhérence u=0, paroi mobile de cavité, ou profil d'entrée de Poiseuille)
  integer, parameter, public :: BC_DIRICHLET = 1
  ! Sortie libre convective ou gradient normal nul (du/dn = 0, dv/dn = 0)
  integer, parameter, public :: BC_NEUMANN   = 2
  ! Raccordement spatial périodique (face Est reliée à la face Ouest, Nord à Sud)
  integer, parameter, public :: BC_PERIODIC  = 3
  ! Glissement parfait sans frottement tangentiel (vitesse normale nulle, cisaillement nul)
  integer, parameter, public :: BC_FREESLIP  = 4

  ! --- 3. Conditions aux Limites Thermiques (Énergie) ---
  ! Température pariétale imposée (Paroi isotherme chaude ou froide de Vahl Davis)
  integer, parameter, public :: THERMAL_DIRICHLET = 1
  ! Flux thermique imposé ou paroi adiabatique sans transfert de chaleur (dT/dn = 0)
  integer, parameter, public :: THERMAL_NEUMANN   = 2

  ! --- 4. Formulations du Couplage Vitesse-Pression Navier-Stokes ---
  ! Méthode du Lagrangien Augmenté avec pénalité de divergence et actualisation d'Uzawa
  integer, parameter, public :: SOLVER_AUGMENTED_LAGRANGIAN = 1
  ! Formulation couplée monolithique directe avec intégration du gradient de pression
  integer, parameter, public :: SOLVER_MONOLITHIC           = 2
  ! Méthode de projection standard de Chorin-Temam (fractional step)
  integer, parameter, public :: SOLVER_STANDARD_PROJECTION  = 3
  ! Lagrangien Augmenté Adaptatif Incompressible pur (Vincent et al., Comp. & Fluids 2004)
  integer, parameter, public :: SOLVER_AAL                  = 4
  ! Lagrangien Augmenté Compressible Bas-Mach (El Ouafa et al., Fluids 2024)
  integer, parameter, public :: SOLVER_CAAL                 = 5

  ! --- 5. Algorithmes de Résolution Linéaire de Krylov (Matrix-Free) ---
  ! Biconjugué Gradient Stabilisé d'ordre 2 (Sleijpen & van der Vorst) pour systèmes asymétriques
  integer, parameter, public :: LINEAR_BICGSTAB2 = 1
  ! Biconjugué Gradient Stabilisé standard (van der Vorst 1992)
  integer, parameter, public :: LINEAR_BICGSTAB  = 2
  ! Gradient Conjugué Préconditionné pour opérateurs symétriques définis positifs (Poisson)
  integer, parameter, public :: LINEAR_CG        = 3
  ! Generalized Minimal Residual (Saad & Schultz 1986) avec orthogonalisation de Krylov
  integer, parameter, public :: LINEAR_GMRES     = 4
  ! Solveur direct bande ou factorisation LU locale
  integer, parameter, public :: LINEAR_DIRECT    = 5
  ! Minimum Residual (MINRES - Paige & Saunders 1975) pour opérateurs symétriques indéfinis
  integer, parameter, public :: LINEAR_MINRES    = 6

  ! --- 6. Préconditionneurs Linéaires Parallèles ---
  ! Aucun préconditionnement (résolution brute de l'opérateur non préconditionné)
  integer, parameter, public :: PRECOND_NONE             = 0
  ! Préconditionneur diagonal par blocs de Jacobi (inversion de la diagonale locale)
  integer, parameter, public :: PRECOND_JACOBI           = 1
  ! Symmetric Successive Over-Relaxation (SSOR) pour lissage spectral rapide
  integer, parameter, public :: PRECOND_SSOR             = 2
  ! Factorisation incomplète Incomplete LU sans remplissage (ILU(0))
  integer, parameter, public :: PRECOND_ILU0             = 3
  ! Préconditionneur par blocs triangulaires avec complément de Schur (El Ouafa et al. 2023)
  integer, parameter, public :: PRECOND_BLOCK_TRIANGULAR = 4
  ! Préconditionneur personnalisé utilisateur (pointeur de procédure custom_precond_hook)
  integer, parameter, public :: PRECOND_CUSTOM           = 5
  ! Lisseur Red-Black Gauss-Seidel / SSOR à parité globale MPI
  integer, parameter, public :: PRECOND_RB_SSOR          = 6
  ! Bloc-triangulaire Schur diagonal avec Multigrille Géométrique 2D (GMG)
  integer, parameter, public :: PRECOND_BT_SBP_GMG       = 7
  ! Bloc-triangulaire PCD (El Ouafa C&F 2023 Éq. 20) avec Multigrille Géométrique 2D
  integer, parameter, public :: PRECOND_BT_PCD_GMG       = 8
  ! Bloc-triangulaire PCD (El Ouafa C&F 2023 Éq. 20) avec lissage RB-SSOR 2D
  integer, parameter, public :: PRECOND_BT_PCD           = 9

  ! --- 7. Schémas de Discrétisation Spatiale des Termes Convectifs ---
  ! Schéma décentré amont d'ordre 1 (Upwind) inconditionnellement stable mais diffusif
  integer, parameter, public :: CONV_UPWIND       = 1
  ! Schéma centré d'ordre 2 (Centered) sans dissipation artificielle
  integer, parameter, public :: CONV_CENTERED     = 2
  ! Schéma TVD Superbee à haute résolution avec limiteur de flux non linéaire (Roe 1986)
  integer, parameter, public :: CONV_TVD_SUPERBEE = 3

  ! --- 8. Modèles de Viscosité Dynamique du Fluide ---
  ! Fluide newtonien homogène à viscosité dynamique constante mu = mu0
  integer, parameter, public :: VISC_CONSTANT         = 1
  ! Fluide à viscosité variable spatiale exponentielle mu(y) = mu0 * exp(a * (y-e)^2 / e^2)
  integer, parameter, public :: VISC_EXPONENTIAL      = 2
  ! Rhéologie viscoplastique Herschel-Bulkley régularisée Papanastasiou (Palier B3)
  integer, parameter, public :: VISC_HERSCHEL_BULKLEY = 3
  ! Rhéologie Carreau-Yasuda (Palier B3)
  integer, parameter, public :: VISC_CARREAU_YASUDA   = 4

  ! --- 9. Types de Configurations Initiales et Cas de Vérification ---
  ! Écoulement monophasique uniforme avec fluide au repos (u=0, v=0, C=1)
  integer, parameter, public :: IC_UNIFORM          = 1
  ! Profil parabolique d'entrée de Poiseuille établi
  integer, parameter, public :: IC_POISEUILLE       = 2
  ! Tâche circulaire d'interface transportée dans un vortex cisaillé réversible
  integer, parameter, public :: IC_VORTEX_SHEAR     = 3
  ! Instabilité diphasique gravitationnelle de Rayleigh-Taylor avec interface perturbée
  integer, parameter, public :: IC_RAYLEIGH_TAYLOR  = 4
  ! Gouttelette liquide statique immergée pour la vérification de la loi de Laplace
  integer, parameter, public :: IC_DROPLET          = 5
  ! Bulle de gaz ascendante déformable dans un liquide visqueux (Benchmark de Hysing)
  integer, parameter, public :: IC_BUBBLE           = 6
  ! Effondrement d'une colonne d'eau sous gravité (Rupture de barrage de Martin & Moyce)
  integer, parameter, public :: IC_DAM_BREAK        = 7
  ! Test analytique d'ordre de convergence de l'opérateur Laplacien discret à 5 points
  integer, parameter, public :: IC_LAPLACIAN_TEST   = 8
  ! Nappe liquide cisaillée périodique (Cas 3.2 de l'article Fluids 2021)
  integer, parameter, public :: IC_LIQUID_SHEET     = 9
  ! Jet liquide visqueux injecté / flambement (Cas 3.3 de l'article Fluids 2021)
  integer, parameter, public :: IC_VISCOUS_JET      = 10
  ! Cylindre rigide/dense en chute libre avec intégration géométrique PLIC (Cas 3.1 Fluids 2021)
  integer, parameter, public :: IC_CYLINDER         = 11
  ! Tube de choc 1D/2D de Sod (fluide compressible All-Mach)
  integer, parameter, public :: IC_SOD_SHOCK_TUBE   = 12

  ! --- 10. Formes Géométriques d'Obstacles Immergés (Brinkman) ---
  ! Aucun obstacle immergé dans le domaine fluide
  integer, parameter, public :: OBS_NONE     = 0
  ! Obstacle rectangulaire défini par ses coordonnées minimales et maximales (x0, y0, x1, y1)
  integer, parameter, public :: OBS_BOX      = 1
  ! Obstacle circulaire cylindrique défini par son centre (xc, yc) et son rayon R
  integer, parameter, public :: OBS_CYLINDER = 2
  ! Lit ondulé sinusoïdal analytique (ROUGH_BED_SINUS)
  integer, parameter, public :: OBS_SINUS    = 3

  ! --- 11. Lois d'État Thermodynamiques (EOS - Fluids 2024) ---
  integer, parameter, public :: EOS_INCOMPRESSIBLE = 0
  integer, parameter, public :: EOS_LINEAR         = 1
  integer, parameter, public :: EOS_IDEAL_GAS      = 2
  integer, parameter, public :: EOS_NASG           = 3

  ! --- 12. Schémas d'Intégration Temporelle ---
  integer, parameter, public :: TIME_SCHEME_EULER = 1
  integer, parameter, public :: TIME_SCHEME_GEAR  = 2
  integer, parameter, public :: TIME_SCHEME_BDF2  = 2

  ! --- 13. Linéarisation Convective (Fluids 2021) ---
  integer, parameter, public :: CONV_LIN_PICARD          = 1
  integer, parameter, public :: CONV_LIN_ADAMS_BASHFORTH = 2
  integer, parameter, public :: CONV_LIN_AB2             = 2
  integer, parameter, public :: CONV_LIN_NEWTON          = 3

  ! --- 14. Biofilm Poreux Darcy-Brinkman-Stokes (Palier B1) ---
  integer, parameter, public :: BIO_PERM_KC              = 1
  integer, parameter, public :: BIO_PERM_CONST           = 2
  integer, parameter, public :: BIO_IC_ZERO              = 0
  integer, parameter, public :: BIO_IC_BOX               = 1
  integer, parameter, public :: BIO_IC_SMOOTH_BOX        = 2
  integer, parameter, public :: BIO_IC_DISK              = 3
  integer, parameter, public :: BIO_IC_CONFORMAL_BED     = 4

  ! --- 15. Mode de pénalité Lagrangien Augmenté Adaptatif (Vincent C&F 2004 / JCP 2014) ---
  integer, parameter, public :: AAL_PHYSICAL  = 1
  integer, parameter, public :: AAL_ALGEBRAIC = 2

  ! --- 16. Modèle visqueux tensoriel en 4 viscosités (Caltagirone & Vincent 2001 / JCP 2014) ---
  integer, parameter, public :: VISCOUS_NEWTONIAN = 1
  integer, parameter, public :: VISCOUS_TENSORIAL = 2
  integer, parameter, public :: NVL_DISCONTINUOUS = 1
  integer, parameter, public :: NVL_ARITHMETIC    = 2
  integer, parameter, public :: NVL_HARMONIC      = 3
  integer, parameter, public :: NVL_MIXED         = 4

end module module_constants
