# step1_confinement_v2.i: thesis case T45S05 (step1_confinement.i, byte-identical copy beside this file) with ONE
# compatibility change: minimum_projection_angle = 0.0 added to the tangential mortar
# constraints. MOOSE 2026-08 requires one value per primary-secondary pair; the
# thesis-era MOOSE did not check. Physics and all other settings unchanged.
# =============================================================================
# Step 1: Hydrostatic Confinement (HM coupled, FullySaturated Biot formulation)
# =============================================================================
# Specimen: 100x100x100 mm, 45-degree inclined interface, split mesh with CZM
# Loading: Total confining pressure ramp 0 -> 23.4 MPa (Pc from [1])
# Pore pressure: IC = 11.7 MPa (pre-saturated specimen, Pp from [1])
#   - PP is a volumetric property of the pore space (NOT a surface BC)
#   - Uses PorousFlowConstantBiotModulus (simplified Biot formulation)
#   - PP evolves naturally via Biot coupling
#   - Permeability = 1e-17 m^2 throughout (no switching between steps)
#
# Key implementation notes:
# - kernel/material_coverage_check = false (mortar blocks 10000/10001 have no PorousFlow)
# - PorousFlowDictator lists ALL coupled vars (pp + displacements) for correct Jacobian
# - StressDivergenceTensors added manually (not via Physics action) for block restriction
# - multiply_by_density = false for linearity (matches PorousFlowBasicTHM default)
#
# References:
#   [1] Dabbaghi, E., Ng, K., Kou, Z., Copeland, G., Alvarado, V. (2024).
#       Experimental investigation to understand the effect of fracturing fluid
#       on the geomechanical behavior of mowry shale. J. Petroleum Exploration
#       and Production Technology, 14, 1505-1519. (SER-B-TC1 test data)
#   [2] Verruijt, A. (2013). Theory and Problems of Poroelasticity.
#       Delft University of Technology. (Biot poroelastic theory)
#   [3] Shang, J., Hencher, S.R., West, L.J. (2016). Tensile Strength of
#       Geological Discontinuities. Rock Mech Rock Eng, 49, 4213-4225.
#       (Bedding plane strength values: Pierre Shale 0.6 MPa, incipient 0.5-1.8 MPa)
#   [4] Lisjak, A., Grasselli, G., Vietor, T. (2014). Continuum-discontinuum
#       analysis in anisotropic clay shales. IJRMMS, 65, 96-115.
#       (Opalinus Clay CZM parameters: ~0.4 MPa)
#   [5] Chandler, M.R., et al. (2016). Fracture toughness anisotropy in shale.
#       JGR Solid Earth, 121(3), 1706-1729. (Mancos Shale: 4.54 MPa)
# =============================================================================

[Problem]
  type = FEProblem
  solve = true
  kernel_coverage_check = false
  material_coverage_check = false
[]

[GlobalParams]
  displacements = 'disp_x disp_y disp_z'
  PorousFlowDictator = dictator
  biot_coefficient = 1    # alpha = 1 - K_dry/K_grain. For Mowry Shale (siliceous
                          # mudstone): K_dry ~ 5.5 GPa, K_grain ~ 37 GPa (quartz),
                          # giving alpha ~ 0.85. We use alpha=1 (upper bound) as a
                          # conservative simplification — assumes grains are
                          # incompressible relative to the rock skeleton. This
                          # maximizes the HM coupling effect. Consistent with the
                          # benchmark (28May2025) and standard poroelastic practice
                          # for preliminary studies [2].
[]

[Functions]
  [confinement_ramp]
    type = PiecewiseLinear
    x = '0 1'
    y = '0 23.4e6'
  []
[]

[Mesh]
  [lower_file]
    type = FileMeshGenerator
    file = ../../mesh/lower_block_inclined45.e
    show_info = true
  []
  [lower_id]
    type = SubdomainIDGenerator
    input = lower_file
    subdomain_id = 1
  []
  [upper_file]
    type = FileMeshGenerator
    file = ../../mesh/upper_block_inclined45.e
  []
  [upper_change_boundary_id]
    type = RenameBoundaryGenerator
    input = upper_file
    old_boundary = '1 2 3 4 5 6'
    new_boundary = '100 101 102 103 104 105'
  []
  [upper_restore_boundary_names]
    type = RenameBoundaryGenerator
    input = upper_change_boundary_id
    old_boundary = '100 101 102 103 104 105'
    new_boundary = 'upper_interface upper_top upper_xminus upper_xplus upper_yminus upper_yplus'
  []
  [upper_id]
    type = SubdomainIDGenerator
    input = upper_restore_boundary_names
    subdomain_id = 2
  []
  [combined]
    type = MeshCollectionGenerator
    inputs = 'lower_id upper_id'
  []
  [secondary]
    type = LowerDBlockFromSidesetGenerator
    input = combined
    sidesets = 'upper_interface'
    new_block_id = 10001
    new_block_name = 'secondary_lower'
  []
  [primary]
    type = LowerDBlockFromSidesetGenerator
    input = secondary
    sidesets = 'lower_interface'
    new_block_id = 10000
    new_block_name = 'primary_lower'
  []
  # --- Nodesets for rigid body constraints at corner D (+0.05, +0.05, 0) ---
  # Three 2-node pairs sharing corner D. D is implicitly fully pinned.
  #
  # Pair DB: D(0.05,0.05,0) + neighbor(0.04,0.05,0) — along x at y=+0.05, z=0
  [corner_D]
    type = ExtraNodesetGenerator
    input = primary
    coord = '0.05 0.05 0'
    use_closest_node = true
    new_boundary = corner_D
  []
  [pair_DB_node1]
    type = ExtraNodesetGenerator
    input = corner_D
    coord = '0.04 0.05 0'
    use_closest_node = true
    new_boundary = pair_DB
  []
  [pair_DB_node2]
    type = ExtraNodesetGenerator
    input = pair_DB_node1
    coord = '0.05 0.05 0'
    use_closest_node = true
    new_boundary = pair_DB
  []
  # Pair DC: D(0.05,0.05,0) + neighbor(0.05,0.04,0) — along y at x=+0.05, z=0
  [pair_DC_node1]
    type = ExtraNodesetGenerator
    input = pair_DB_node2
    coord = '0.05 0.04 0'
    use_closest_node = true
    new_boundary = pair_DC
  []
  [pair_DC_node2]
    type = ExtraNodesetGenerator
    input = pair_DC_node1
    coord = '0.05 0.05 0'
    use_closest_node = true
    new_boundary = pair_DC
  []
  # Pair DE: D(0.05,0.05,0) + E(0.05,0.05,0.0098) — vertical at corner D
  [pair_DE_node1]
    type = ExtraNodesetGenerator
    input = pair_DC_node2
    coord = '0.05 0.05 0.015625'
    use_closest_node = true
    new_boundary = pair_DE
  []
  [pair_DE_node2]
    type = ExtraNodesetGenerator
    input = pair_DE_node1
    coord = '0.05 0.05 0'
    use_closest_node = true
    new_boundary = pair_DE
  []
  allow_renumbering = false
[]

# --- Variables: all declared manually for PorousFlowDictator compatibility ---
[Variables]
  [disp_x]
    block = '1 2'
  []
  [disp_y]
    block = '1 2'
  []
  [disp_z]
    block = '1 2'
  []
  [porepressure]
    block = '1 2'
  []
[]

[ICs]
  [pp_initial]
    type = ConstantIC
    variable = porepressure
    value = 11.7e6
    block = '1 2'
  []
  # Contact seed: applies a tiny downward displacement (-0.1 micron) to the
  # upper block at t=0. On a split mesh, the two blocks start with a zero gap
  # at the interface. The mortar contact algorithm (BilinearMixedModeCZM) needs
  # an initial overlap or near-contact state to detect the contact pairs and
  # establish the mortar projection. Without this seed, the algorithm may fail
  # to detect contact at the first timestep because the gap is exactly zero
  # (floating point ambiguity). The value -1e-7 m (0.1 micron) is small enough
  # to not affect the mechanical solution but sufficient to push the upper block
  # into the detection range of the mortar contact search.
  [upper_block_contact_seed]
    type = ConstantIC
    variable = disp_z
    block = 2
    value = -1e-7
  []
[]

# --- Kernels ---
# Manually defined (not via Physics action) because PorousFlow kernels must be
# block-restricted to '1 2' (bulk blocks only). The mortar blocks (10000, 10001)
# have no volume and cannot support PorousFlow or stress divergence equations.
#
# The coupled HM system solves two PDEs simultaneously:
#   (1) Momentum balance:  div(sigma') + alpha * grad(p) = 0
#   (2) Fluid storage:     (1/M) dp/dt + alpha * d(eps_v)/dt + div(k/mu * grad(p)) = 0
#
[Kernels]
  # --- Momentum balance: div(sigma') ---
  # StressDivergenceTensors computes the weak form of the stress divergence
  # (effective stress part). One kernel per displacement component.
  # save_in stores the nodal reaction force for postprocessing.
  [grad_stress_x]
    type = StressDivergenceTensors
    variable = disp_x
    displacements = 'disp_x disp_y disp_z'
    component = 0
    save_in = rf_xx
    block = '1 2'
  []
  [grad_stress_y]
    type = StressDivergenceTensors
    variable = disp_y
    displacements = 'disp_x disp_y disp_z'
    component = 1
    save_in = rf_yy
    block = '1 2'
  []
  [grad_stress_z]
    type = StressDivergenceTensors
    variable = disp_z
    displacements = 'disp_x disp_y disp_z'
    component = 2
    save_in = rf_zz
    block = '1 2'
  []
  # --- Momentum balance: alpha * grad(p) ---
  # PorousFlowEffectiveStressCoupling adds the pore pressure gradient term
  # to the displacement equation (Terzaghi effective stress principle).
  # This is the coupling from fluid to solid: pp changes affect deformation.
  [eff_stress_x]
    type = PorousFlowEffectiveStressCoupling
    variable = disp_x
    component = 0
    block = '1 2'
  []
  [eff_stress_y]
    type = PorousFlowEffectiveStressCoupling
    variable = disp_y
    component = 1
    block = '1 2'
  []
  [eff_stress_z]
    type = PorousFlowEffectiveStressCoupling
    variable = disp_z
    component = 2
    block = '1 2'
  []
  # --- Fluid storage: (1/M) dp/dt + alpha * d(eps_v)/dt ---
  # FullySaturated formulation uses PorousFlowConstantBiotModulus (simplified Biot).
  # coupling_type = HydroMechanical activates the volumetric strain coupling term.
  # multiply_by_density = false linearizes the equation (fluid volume, not mass).
  # This is the coupling from solid to fluid: deformation changes pp.
  [mass_time_deriv]
    type = PorousFlowFullySaturatedMassTimeDerivative
    variable = porepressure
    coupling_type = HydroMechanical
    biot_coefficient = 1
    multiply_by_density = false
    block = '1 2'
  []
  # --- Darcy flux: div(k/mu * grad(p)) ---
  # Spatial diffusion of pore pressure. With k = 1e-17 m^2 (tight shale),
  # this term is negligible — the response is effectively undrained.
  # Kept for generality and numerical stability.
  [darcy_flow]
    type = PorousFlowFullySaturatedDarcyBase
    variable = porepressure
    gravity = '0 0 0'
    multiply_by_density = false
    block = '1 2'
  []
[]

# --- Pore fluid properties ---
# Represents formation brine at in-situ conditions ([1], SER-B-TC1).
# SimpleFluidProperties assumes single-phase, single-component, constant properties.
[FluidProperties]
  [the_simple_fluid]
    type = SimpleFluidProperties
    bulk_modulus = 2.3e9   # K_f: fluid compressibility. Brine at ~12 MPa, 66°C.
                           # Controls the Biot modulus M = phi/K_f + (alpha-phi)(1-alpha)/K_s
                           # and thus how much pp changes per unit volumetric strain.
    viscosity = 1.2        # mu (Pa.s): controls Darcy flow rate q = k/mu * grad(p).
                           # High viscosity reduces flow — consistent with brine.
                           # With k=1e-17 and mu=1.2, the Darcy term is negligible.
    density0 = 1100        # rho_f (kg/m^3): brine density. Used by Darcy flux
                           # when multiply_by_density=true (not used here since
                           # multiply_by_density=false). Kept for consistency.
  []
[]

[AuxVariables]
  [rf_xx]
    family = LAGRANGE
    order = FIRST
  []
  [rf_yy]
    family = LAGRANGE
    order = FIRST
  []
  [rf_zz]
    family = LAGRANGE
    order = FIRST
  []
  [SED]
    order = CONSTANT
    family = MONOMIAL
  []
  [w]
    order = CONSTANT
    family = MONOMIAL
  []
  [vonmises]
    order = CONSTANT
    family = MONOMIAL
  []
  [czm_local_normal_jump]
    family = LAGRANGE
    order = FIRST
  []
  [czm_local_tangential_jump]
    family = LAGRANGE
    order = FIRST
  []
  [czm_damage]
    family = LAGRANGE
    order = FIRST
  []
  [normal_contact_pressure]
    family = LAGRANGE
    order = FIRST
  []
  [normal_gap_mortar]
    family = LAGRANGE
    order = FIRST
  []
  [contact_active_set]
    family = LAGRANGE
    order = FIRST
  []
  [normal_lm_penalty]
    family = LAGRANGE
    order = FIRST
  []
[]

# --- Materials ---
# All block-restricted to '1 2' (bulk blocks only). Mortar blocks (10000, 10001)
# have no material definitions — they are 2D surface elements for CZM enforcement.
#
# The material chain has two parts:
#   (A) Solid mechanics: elasticity → strain → SED → CDM damage → stress
#   (B) PorousFlow: temperature → pp/saturation → fluid → effective pressure →
#                   porosity → Biot modulus → permeability → volumetric strain
#
[Materials]
  # ========== (A) Solid Mechanics ==========
  #
  # Elasticity tensor: isotropic linear elastic (Hooke's law).
  # E and nu calibrated for Mowry Shale (Ng et al. 2024, SER-B-TC1).
  [elasticity]
    type = ComputeIsotropicElasticityTensor
    youngs_modulus = 1.0e10   # E (Pa): from stress-strain slope of SER-B-TC1
    poissons_ratio = 0.24    # nu: from lateral/axial strain ratio
    block = '1 2'
  []
  # Strain: incremental small strain formulation.
  # Incremental is required by ComputeDamageStress and StrainEnergyDensity.
  [strain]
    type = ComputeIncrementalSmallStrain
    block = '1 2'
  []
  # Strain energy density (SED): W = integral(sigma : d_epsilon).
  # Used by CDM to determine when damage initiates (SED > Y_in).
  [strain_energy_density]
    type = StrainEnergyDensity
    incremental = true
    block = '1 2'
  []
  # --- CDM (Continuum Damage Mechanics) parameters ---
  # Damage law: w = 1 - exp(-((SED - Y_in)/Y_in)^P1 / (P2 * Mu * dt))
  # Y_in: damage initiation threshold (SED below which no damage occurs)
  # P1, P2: damage evolution exponents (both = 1 for linear evolution)
  # Mu: viscous regularization parameter (delays damage, mesh-dependency control)
  [Yin]
    type = GenericConstantMaterial
    prop_names = 'Yin'
    prop_values = 650000     # Y_in = 500 kJ/m^3: calibrated for Mowry Shale
    block = '1 2'
  []
  [P1]
    type = GenericConstantMaterial
    prop_names = 'P1'
    prop_values = 0.5           # Linear damage exponent
    block = '1 2'
  []
  [P2]
    type = GenericConstantMaterial
    prop_names = 'P2'
    prop_values = 1           # Linear damage exponent
    block = '1 2'
  []
  # ComputeDamageIndexx: computes the damage index w from SED and CDM parameters.
  # Custom material (first_sm_ad200 app) implementing the CDM constitutive law.
  [damage_indexx]
    type = ComputeDamageIndexx
    Yin = Yin
    P1 = P1
    P2 = P2
    Mu = 20.0                 # Viscous regularization (s^-1)
    block = '1 2'
  []
  # ScalarMaterialDamage: converts the damage index to a scalar degradation factor.
  [damage]
    type = ScalarMaterialDamage
    damage_index = damage_indexx
    block = '1 2'
  []
  # ComputeDamageStress: computes effective stress sigma' = (1-w) * C : epsilon.
  # The damaged stiffness degrades as damage w increases from 0 to 1.
  [stress]
    type = ComputeDamageStress
    damage_model = damage
    block = '1 2'
  []

  # ========== (B) PorousFlow Materials ==========
  #
  # These provide the material properties needed by the FullySaturated kernels.
  # Replaces what PorousFlowBasicTHM action creates internally, but with
  # explicit block restriction for CZM compatibility.
  #
  # Temperature: required by all PorousFlow simulations (even isothermal).
  # Defaults to 293 K. No thermal coupling in this study.
  [temperature]
    type = PorousFlowTemperature
    block = '1 2'
  []
  # Phase/saturation: maps porepressure to internal PorousFlow saturation variables.
  # FullySaturated assumes S=1 always (no capillary pressure needed).
  [ppss]
    type = PorousFlow1PhaseFullySaturated
    porepressure = porepressure
    block = '1 2'
  []
  # Mass fraction: trivial for single-component fluid (mass_frac = 1).
  # Required by PorousFlowSingleComponentFluid.
  [massfrac]
    type = PorousFlowMassFraction
    block = '1 2'
  []
  # Fluid material properties at quadrature points: density, viscosity.
  # Uses the SimpleFluidProperties defined in [FluidProperties].
  [simple_fluid]
    type = PorousFlowSingleComponentFluid
    fp = the_simple_fluid
    phase = 0
    block = '1 2'
  []
  # Effective fluid pressure: p_eff = S * p (= p for fully saturated).
  # Required by PorousFlowEffectiveStressCoupling kernel.
  [eff_fluid_pressure]
    type = PorousFlowEffectiveFluidPressure
    block = '1 2'
  []
  # Porosity: constant value. Used by PorousFlowConstantBiotModulus to
  # compute 1/M = phi/K_f + (alpha-phi)(1-alpha)/K_s.
  [porosity]
    type = PorousFlowPorosityConst
    porosity = 0.1            # 10% porosity for Mowry Shale
    block = '1 2'
  []
  # Biot modulus M: controls how much pp changes per unit volumetric strain.
  # 1/M = phi/K_f + (alpha-phi)(1-alpha)/K_s
  # With alpha=1: 1/M = phi/K_f = 0.1/2.3e9 = 4.35e-11 Pa^-1
  # (the solid compliance term vanishes when alpha=1).
  [biot_modulus]
    type = PorousFlowConstantBiotModulus
    biot_coefficient = 1
    solid_bulk_compliance = 1e-8  # 1/K_s (Pa^-1): only matters if alpha < 1
    fluid_bulk_modulus = 2.3e9    # K_f (Pa): same as in FluidProperties
    block = '1 2'
  []
  # Permeability: isotropic, constant. Controls Darcy flow rate.
  # k = 1e-17 m^2 (10 nD): tight shale, effectively undrained on test timescale.
  # Same value in both Step 1 and Step 2 (no switching).
  [permeability]
    type = PorousFlowPermeabilityConst
    permeability = '1e-17 0 0   0 1e-17 0   0 0 1e-17'
    block = '1 2'
  []
  # Volumetric strain rate: d(eps_v)/dt = d(tr(epsilon))/dt.
  # Required by PorousFlowFullySaturatedMassTimeDerivative when
  # coupling_type = HydroMechanical. This is the solid→fluid coupling term.
  [volumetric_strain]
    type = PorousFlowVolumetricStrain
    block = '1 2'
  []
[]

# --- AuxKernels ---
# Transfer material properties and CZM quantities into AuxVariables for
# visualization (Paraview) and postprocessing (CSV). These do not affect
# the solution — they are computed after each timestep for output only.
#
[AuxKernels]
  # --- Bulk field quantities (block-restricted to '1 2') ---
  #
  # Strain energy density: W = integral(sigma:d_eps). CDM activation criterion.
  [SED_aux]
    type = MaterialRealAux
    variable = SED
    property = strain_energy_density
    block = '1 2'
    execute_on = timestep_end
  []
  # CDM damage index: w in [0,1]. w=0 undamaged, w=1 fully damaged.
  [w_aux]
    type = MaterialRealAux
    variable = w
    property = damage_indexx
    block = '1 2'
    execute_on = timestep_end
  []
  # Von Mises equivalent stress: scalar measure of deviatoric stress state.
  [vonmises]
    type = RankTwoScalarAux
    rank_two_tensor = stress
    variable = vonmises
    scalar_type = VonMisesStress
    block = '1 2'
    execute_on = timestep_end
  []
  # --- CZM interface quantities (evaluated on upper_interface boundary) ---
  # These extract cohesive zone information from the mortar UserObject.
  #
  # Normal displacement jump across the interface (opening).
  [local_normal_jump_aux]
    type = CohesiveZoneMortarUserObjectAux
    variable = czm_local_normal_jump
    user_object = czm_fczm_uo
    cohesive_zone_quantity = local_normal_jump
    boundary = upper_interface
  []
  # Tangential displacement jump (sliding along the interface).
  [local_tangential_jump_aux]
    type = CohesiveZoneMortarUserObjectAux
    variable = czm_local_tangential_jump
    user_object = czm_fczm_uo
    cohesive_zone_quantity = local_tangential_jump
    boundary = upper_interface
  []
  # CZM damage: d in [0,1]. d=0 intact interface, d=1 fully separated.
  # This is the primary indicator for ARREST/CROSSING regime classification.
  [damage_aux]
    type = CohesiveZoneMortarUserObjectAux
    variable = czm_damage
    user_object = czm_fczm_uo
    cohesive_zone_quantity = cohesive_damage
    boundary = upper_interface
  []
  # --- Mortar contact quantities ---
  #
  # Normal contact pressure on the interface (compressive = positive).
  [normal_contact_pressure_aux]
    type = MortarUserObjectAux
    variable = normal_contact_pressure
    user_object = czm_fczm_uo
    contact_quantity = normal_pressure
    boundary = upper_interface
  []
  # Normal gap between blocks (negative = penetration, positive = separation).
  [normal_gap_aux]
    type = MortarUserObjectAux
    variable = normal_gap_mortar
    user_object = czm_fczm_uo
    contact_quantity = normal_gap
    boundary = upper_interface
  []
  # Contact active set: fraction of mortar integration points in contact.
  # 1.0 = fully bonded, 0.0 = fully separated.
  [active_set_aux]
    type = MortarUserObjectAux
    variable = contact_active_set
    user_object = czm_fczm_uo
    contact_quantity = active_set
    boundary = upper_interface
  []
  # Normal Lagrange multiplier (penalty): the contact enforcement force.
  [normal_lm_penalty_aux]
    type = MortarUserObjectAux
    variable = normal_lm_penalty
    user_object = czm_fczm_uo
    contact_quantity = normal_lm
    boundary = upper_interface
  []
[]

# --- UserObjects ---
# Three objects that manage the PorousFlow system and the CZM interface.
#
[UserObjects]
  # PorousFlowDictator: central registry that tells all PorousFlow kernels and
  # materials which variables are part of the coupled system. CRITICAL: all 4
  # variables (pp + 3 displacements) must be listed for correct off-diagonal
  # Jacobian entries. Without displacements listed, Newton diverges because
  # the dp/du and du/dp coupling terms are missing from the Jacobian matrix.
  [dictator]
    type = PorousFlowDictator
    porous_flow_vars = 'porepressure disp_x disp_y disp_z'
    number_fluid_phases = 1      # Single-phase (fully saturated brine)
    number_fluid_components = 1  # Single-component (no dissolved species)
  []
  # Capillary pressure: zero for fully saturated conditions (no air-water interface).
  # Required by PorousFlow1PhaseFullySaturated even though it has no effect at S=1.
  [pc]
    type = PorousFlowCapillaryPressureConst
    pc = 0
  []
  # --- CZM (Cohesive Zone Model) interface ---
  # BilinearMixedModeCohesiveZoneModel: implements the bilinear traction-separation
  # law with mixed-mode (I+II) damage criterion on the mortar interface.
  # This UserObject computes interface tractions, damage, and contact state.
  # The Constraints block (below) applies these tractions to the displacement equations.
  [czm_fczm_uo]
    type = BilinearMixedModeCohesiveZoneModel
    primary_boundary = lower_interface     # Lower block face at the inclined plane
    secondary_boundary = upper_interface   # Upper block face (matched nodes)
    primary_subdomain = primary_lower      # Mortar block 10000
    secondary_subdomain = secondary_lower  # Mortar block 10001
    disp_x = disp_x
    disp_y = disp_y
    disp_z = disp_z
    displacements = 'disp_x disp_y disp_z'
    secondary_variable = disp_z
    # --- Contact enforcement ---
    penalty = 2e12               # Contact penalty (Pa/m): prevents interpenetration.
                                 # Large value = hard contact. Acts as a spring that
                                 # resists overlap between blocks.
    adaptivity_penalty_normal = BUSSETTA  # Adaptive penalty scaling for robustness
    use_physical_gap = true
    # --- Cohesive law parameters ---
    penalty_stiffness = 1e13     # Cohesive elastic stiffness (Pa/m): slope of the
                                 # traction-separation curve before damage initiation.
                                 # Represents the bonded interface stiffness.
    normal_strength = 5.0e6      # sigma_s (Pa): interface tensile/shear strength.
                                 # Weak case — comparable to Pierre Shale (0.6 MPa),
                                 # Opalinus Clay (~0.4 MPa). See Shang et al. 2016.
    shear_strength = 5.0e6       # Equal normal and shear strength (symmetric CZM).
    GI_c = 50                   # Mode I fracture energy (J/m^2): energy to fully
                                 # separate the interface in tension.
    GII_c = 50                  # Mode II fracture energy (J/m^2): energy for shear.
    mixed_mode_criterion = POWER_LAW  # Mixed-mode damage: (GI/GIc)^n + (GII/GIIc)^n = 1
    power_law_parameter = 2.2    # Exponent n in the power law criterion.
    viscosity = 5e-2             # CZM viscous regularization (s): delays damage
                                 # evolution for numerical stability.
    # --- Post-damage behavior ---
    set_compressive_traction_to_zero = true  # No cohesive traction under compression
                                             # (contact penalty handles compression).
    penalty_friction = 1e7       # Friction penalty after interface opens (Pa/m):
                                 # resists sliding on the damaged interface.
    friction_coefficient = 0.15  # Coulomb friction mu on the opened interface.
    # --- Numerical settings ---
    use_displaced_mesh = true    # Evaluate on deformed geometry (large deformation).
    minimum_projection_angle = 0.0  # Allow all projection angles for mortar pairing.
    correct_edge_dropping = true # Handle elements at mesh edges correctly.
  []
[]

# --- Constraints ---
# These 12 mortar constraints enforce the CZM traction-separation law and
# contact conditions at the 45-degree inclined interface between the two blocks.
# They operate on the lower-dimensional mortar blocks (primary_lower = 10000,
# secondary_lower = 10001) and apply forces to the displacement variables on
# the bulk blocks (1, 2).
#
# Three types of constraints, each applied to all 3 displacement components:
#
#   (1) NormalMortarMechanicalContact (nm_x, nm_y, nm_z):
#       Enforces the normal contact condition — prevents interpenetration of
#       the two blocks. Uses the weighted gap from the CZM UserObject to
#       compute the contact force via penalty method.
#
#   (2) TangentialMortarMechanicalContact (tm_d1_x/y/z, tm_d2_x/y/z):
#       Enforces tangential (friction) contact in two orthogonal directions
#       (direction_1 and direction_2) on the interface plane. Uses Coulomb
#       friction from the CZM UserObject after the interface opens.
#       6 constraints total: 2 tangential directions × 3 displacement components.
#
#   (3) MortarGenericTraction (czm_x, czm_y, czm_z):
#       Applies the cohesive traction from the bilinear CZM law to the
#       displacement equations. This is the bonding force that holds the
#       interface together before damage initiation and degrades as CZM
#       damage progresses from 0 to 1.
#
# compute_lm_residuals = false: penalty-based (not Lagrange multiplier).
# All 12 constraints reference the same czm_fczm_uo UserObject for consistency.
#
[Constraints]
  # --- (1) Normal contact: prevents interpenetration (3 constraints) ---
  [nm_x]
    type = NormalMortarMechanicalContact
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    secondary_variable = disp_x
    component = x
    weighted_gap_uo = czm_fczm_uo
    use_displaced_mesh = true
    minimum_projection_angle = 0.0
    compute_lm_residuals = false
    correct_edge_dropping = true
  []
  [nm_y]
    type = NormalMortarMechanicalContact
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    secondary_variable = disp_y
    component = y
    weighted_gap_uo = czm_fczm_uo
    use_displaced_mesh = true
    minimum_projection_angle = 0.0
    compute_lm_residuals = false
    correct_edge_dropping = true
  []
  [nm_z]
    type = NormalMortarMechanicalContact
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    secondary_variable = disp_z
    component = z
    weighted_gap_uo = czm_fczm_uo
    use_displaced_mesh = true
    minimum_projection_angle = 0.0
    compute_lm_residuals = false
    correct_edge_dropping = true
  []
  # --- (2) Tangential friction: direction_1 (3 constraints) ---
  [tm_d1_x]
    type = TangentialMortarMechanicalContact
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    secondary_variable = disp_x
    component = x
    weighted_velocities_uo = czm_fczm_uo
    use_displaced_mesh = true
    compute_lm_residuals = false
    correct_edge_dropping = true
    minimum_projection_angle = 0.0  # ADDED for MOOSE 2026-08: one value per mortar pair (thesis sets 0.0 on all other objects)
  []
  [tm_d1_y]
    type = TangentialMortarMechanicalContact
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    secondary_variable = disp_y
    component = y
    weighted_velocities_uo = czm_fczm_uo
    use_displaced_mesh = true
    compute_lm_residuals = false
    correct_edge_dropping = true
    minimum_projection_angle = 0.0  # ADDED for MOOSE 2026-08: one value per mortar pair (thesis sets 0.0 on all other objects)
  []
  [tm_d1_z]
    type = TangentialMortarMechanicalContact
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    secondary_variable = disp_z
    component = z
    weighted_velocities_uo = czm_fczm_uo
    use_displaced_mesh = true
    compute_lm_residuals = false
    correct_edge_dropping = true
    minimum_projection_angle = 0.0  # ADDED for MOOSE 2026-08: one value per mortar pair (thesis sets 0.0 on all other objects)
  []
  # --- (2) Tangential friction: direction_2 (3 constraints) ---
  [tm_d2_x]
    type = TangentialMortarMechanicalContact
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    direction = direction_2
    secondary_variable = disp_x
    component = x
    weighted_velocities_uo = czm_fczm_uo
    use_displaced_mesh = true
    compute_lm_residuals = false
    correct_edge_dropping = true
    minimum_projection_angle = 0.0  # ADDED for MOOSE 2026-08: one value per mortar pair (thesis sets 0.0 on all other objects)
  []
  [tm_d2_y]
    type = TangentialMortarMechanicalContact
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    direction = direction_2
    secondary_variable = disp_y
    component = y
    weighted_velocities_uo = czm_fczm_uo
    use_displaced_mesh = true
    compute_lm_residuals = false
    correct_edge_dropping = true
    minimum_projection_angle = 0.0  # ADDED for MOOSE 2026-08: one value per mortar pair (thesis sets 0.0 on all other objects)
  []
  [tm_d2_z]
    type = TangentialMortarMechanicalContact
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    direction = direction_2
    secondary_variable = disp_z
    component = z
    weighted_velocities_uo = czm_fczm_uo
    use_displaced_mesh = true
    compute_lm_residuals = false
    correct_edge_dropping = true
    minimum_projection_angle = 0.0  # ADDED for MOOSE 2026-08: one value per mortar pair (thesis sets 0.0 on all other objects)
  []
  # --- (3) Cohesive traction: CZM bonding/softening force (3 constraints) ---
  [czm_x]
    type = MortarGenericTraction
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    secondary_variable = disp_x
    component = x
    cohesive_zone_uo = czm_fczm_uo
    use_displaced_mesh = true
    minimum_projection_angle = 0.0
    compute_lm_residuals = false
    correct_edge_dropping = true
  []
  [czm_y]
    type = MortarGenericTraction
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    secondary_variable = disp_y
    component = y
    cohesive_zone_uo = czm_fczm_uo
    use_displaced_mesh = true
    minimum_projection_angle = 0.0
    compute_lm_residuals = false
    correct_edge_dropping = true
  []
  [czm_z]
    type = MortarGenericTraction
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    secondary_variable = disp_z
    component = z
    cohesive_zone_uo = czm_fczm_uo
    use_displaced_mesh = true
    minimum_projection_angle = 0.0
    compute_lm_residuals = false
    correct_edge_dropping = true
  []
[]

# --- Step 1 BCs: Isotropic confinement ---
# Pressure on ALL 10 faces (hydrostatic).
#
# Rigid body control: 3 two-node pairs at corner D (+0.05, +0.05, 0).
# D is the shared node in all 3 pairs → implicitly fully pinned (x=y=z=0).
#
#   Pair DB: D(0.05,0.05,0) + (0.04,0.05,0) → disp_y=0
#     - Kills y-translation + z-rotation (2 nodes at different x, same y)
#     - On lower_yplus: P acts in y, Dirichlet in y → conflict (2 DOFs)
#
#   Pair DC: D(0.05,0.05,0) + (0.05,0.04,0) → disp_x=0
#     - Kills x-translation (2 nodes)
#     - On lower_xplus: P acts in x, Dirichlet in x → conflict (2 DOFs)
#
#   Pair DE: D(0.05,0.05,0) + E(0.05,0.05,0.0098) → disp_z=0
#     - Kills z-translation + rotation about x and y (2 nodes at different z)
#     - D on lower_bottom: P acts in z, Dirichlet in z → conflict (1 DOF)
#     - E on lower_xplus/yplus: P acts in x/y, Dirichlet in z → no conflict
#
# Total: 5 D/N conflicts at 3 nodes (D + DB neighbor + DC neighbor).
# All 6 rigid body modes formally constrained.
# No upper block constraints — CZM mortar contact connects blocks.
#
# Isotropy preservation:
#   Under hydrostatic pressure, each face contracts equally. The constraints
#   act perpendicular to the edges they lie on:
#     - Pair DB (disp_y=0): edge runs along x, so y-contraction is blocked
#       at 2 nodes. The remaining 119 bottom nodes contract freely in y.
#     - Pair DC (disp_x=0): edge runs along y, so x-contraction is blocked
#       at 2 nodes. The remaining 119 bottom nodes contract freely in x.
#     - Pair DE (disp_z=0): vertical edge, z-contraction blocked at 2 nodes.
#   The perpendicular direction allows each edge to contract along its own
#   length — preserving the isotropic deformation pattern everywhere except
#   at 3 corner nodes. Verified by Paraview: pp field is perfectly uniform
#   at end of Step 1 (std = 6.95 Pa across 1694 nodes, < 0.00003% variation).
#   The 5 D/N conflicts cause confining pressure loss at 3 nodes out of 847
#   (0.35%) — negligible effect on the hydrostatic stress state.
[BCs]
  # Pair DB: D(0.05,0.05,0) + (0.04,0.05,0) — disp_y=0
  [pair_DB_y]
    type = DirichletBC
    variable = disp_y
    boundary = pair_DB
    value = 0
  []
  # Pair DC: D(0.05,0.05,0) + (0.05,0.04,0) — disp_x=0
  [pair_DC_x]
    type = DirichletBC
    variable = disp_x
    boundary = pair_DC
    value = 0
  []
  # Pair DE: D(0.05,0.05,0) + E(0.05,0.05,0.0098) — disp_z=0
  [pair_DE_z]
    type = DirichletBC
    variable = disp_z
    boundary = pair_DE
    value = 0
  []
  # Hydrostatic confining pressure on ALL faces
  [confinement_x]
    type = Pressure
    variable = disp_x
    boundary = 'upper_top lower_bottom lower_xminus upper_xminus lower_xplus upper_xplus lower_yminus upper_yminus lower_yplus upper_yplus'
    function = confinement_ramp
  []
  [confinement_y]
    type = Pressure
    variable = disp_y
    boundary = 'upper_top lower_bottom lower_xminus upper_xminus lower_xplus upper_xplus lower_yminus upper_yminus lower_yplus upper_yplus'
    function = confinement_ramp
  []
  [confinement_z]
    type = Pressure
    variable = disp_z
    boundary = 'upper_top lower_bottom lower_xminus upper_xminus lower_xplus upper_xplus lower_yminus upper_yminus lower_yplus upper_yplus'
    function = confinement_ramp
  []
[]

# --- Postprocessors ---
# Scalar quantities written to CSV at each timestep for analysis.
# These are the primary outputs used for verification and plotting.
#
[Postprocessors]
  # Top face area (should remain ~0.01 m^2 = 100x100 mm).
  [top_area]
    type = AreaPostprocessor
    boundary = upper_top
  []
  # Axial displacement at the top center node (0,0,0.1).
  # Used to compute restart values for Step 2 and to verify confinement deformation.
  [top_center_disp_z]
    type = PointValue
    point = '0 0 0.15'
    variable = disp_z
  []
  # Sum of nodal reaction forces in z on the top face.
  # rf_zz is populated by save_in on StressDivergenceTensors (effective stress only
  # in Step 1; total stress in Step 2 when EffectiveStressCoupling also uses save_in).
  [rf_zz_top_sum]
    type = NodalSum
    variable = rf_zz
    boundary = upper_top
  []
  # Average reaction stress = sum(rf_zz) / area.
  # max(top_area, 1e-30) prevents division by zero at t=0.
  [top_reaction_stress]
    type = ParsedPostprocessor
    pp_names = 'rf_zz_top_sum top_area'
    expression = 'rf_zz_top_sum / max(top_area, 1e-30)'
  []
  # Average CDM damage across all bulk elements. Should be 0 during Step 1.
  [avg_bulk_damage]
    type = ElementAverageValue
    variable = w
  []
  # Average strain energy density. Indicates overall stress level in the specimen.
  [avg_SED]
    type = ElementAverageValue
    variable = SED
  []
  # Average CZM interface damage. Should be 0 during Step 1 (no shear loading).
  [avg_czm_damage]
    type = SideAverageValue
    boundary = upper_interface
    variable = czm_damage
  []
  # Pore pressure at specimen center (0,0,0.05) — the key HM coupling indicator.
  # Should evolve from IC=11.7 MPa to ~21.15 MPa via undrained Skempton response.
  [center_porepressure]
    type = PointValue
    point = '0 0 0.075'
    variable = porepressure
  []
  # Same in MPa for readability.
  [center_porepressure_mpa]
    type = ParsedPostprocessor
    pp_names = 'center_porepressure'
    expression = 'center_porepressure / 1e6'
  []
[]

# --- Preconditioning ---
# SMP (Single Matrix Preconditioner) with full coupling: assembles the complete
# Jacobian matrix including all off-diagonal blocks (displacement-displacement,
# displacement-pressure, pressure-displacement, pressure-pressure). Essential
# for the coupled HM system — without full coupling, Newton convergence degrades.
#
[Preconditioning]
  active = basic
  [basic]
    type = SMP
    full = true    # Full Jacobian coupling (all variable pairs)
  []
[]

# --- Executioner ---
# Transient Newton solver with MUMPS direct factorization.
# Step 1 ramps confining pressure over pseudo-time t=[0,1] in 10 equal steps.
#
[Executioner]
  type = Transient
  solve_type = NEWTON          # Full Newton with exact Jacobian
  petsc_options_iname = '-pc_type -pc_factor_mat_solver_type'
  petsc_options_value = 'lu mumps'   # Direct solver (LU via MUMPS). Robust for
                                     # coupled HM + mortar contact. More expensive
                                     # than iterative but avoids convergence issues.
  automatic_scaling = true     # Scales the Jacobian to improve conditioning.
                               # Important when pp (~1e7 Pa) and disp (~1e-5 m)
                               # have very different magnitudes.
  line_search = contact        # Contact-aware line search: allows the mortar
                               # contact active set to change during Newton steps.
  contact_line_search_allowed_lambda_cuts = 0  # No step-size cuts (trust Newton)
  contact_line_search_ltol = 0.5               # Line search tolerance
  start_time = 0
  end_time = 1                 # Pseudo-time: t=0 (unconfined) to t=1 (Pc=23.4 MPa)
  dt = 0.1                    # 10 equal timesteps. Sufficient for linear ramp.
  dtmin = 1e-4                 # Minimum timestep if cutback needed.
  timestep_tolerance = 1e-6
  nl_max_its = 100             # Max Newton iterations per timestep
  nl_rel_tol = 1e-6            # Relative convergence: |R_n|/|R_0| < 1e-6
  nl_abs_tol = 1e-6            # Absolute convergence: |R_n| < 1e-6
[]

# --- Outputs ---
# exodus: Paraview visualization (.e file with all nodal/elemental fields)
# csv: scalar postprocessor values at each timestep (for plotting)
# checkpoint: full restart data for Step 2 (saves all variables, materials, state)
#
[Outputs]
  file_base = step1_confinement
  exodus = true       # Paraview visualization
  csv = true           # Postprocessor time history
  console = true       # Print to terminal
  checkpoint = true    # Restart files for Step 2 (saves to _cp/ directory)
[]
