# step2_deviatoric_v2.i: thesis case T45S05 (step2_deviatoric.i, byte-identical copy beside this file) with ONE
# compatibility change: minimum_projection_angle = 0.0 added to the tangential mortar
# constraints. MOOSE 2026-08 requires one value per primary-secondary pair; the
# thesis-era MOOSE did not check. Physics and all other settings unchanged.
# =============================================================================
# Step 2: Deviatoric Loading — Fully Undrained (CDM + CZM activation)
# =============================================================================
# Restarts from Step 1 v8 checkpoint (undrained confinement state).
# The checkpoint carries the full mechanical state: displacements, stresses,
# CDM damage (=0), CZM contact, and pore pressure (~21.15 MPa uniform).
#
# Physics:
#   - Displacement-controlled axial compression on upper_top (top platen)
#   - Constant total confining pressure 23.4 MPa on 8 lateral faces
#   - NO pressure on top or bottom (Dirichlet displacement there)
#   - Fully undrained: NO pore pressure BCs (shale k=1e-17 m^2)
#   - PP evolves via Biot coupling: compression raises pp, CZM dilation lowers pp
#
# Interface: weak (sigma_s = 0.5 MPa) — expects ARREST regime
#
# Reaction force:
#   rf_zz captures TOTAL stress because both StressDivergenceTensors and
#   PorousFlowEffectiveStressCoupling use save_in = rf_zz. This is what
#   a load cell measures in the lab.
#   Deviatoric stress q = |sigma_total_axial| - P_c = |rf/A| - 23.4 MPa
# =============================================================================

# Restart from Step 1 checkpoint: loads the full solution state (displacements,
# stresses, pore pressure, CZM contact, damage history) at t=1.0 of Step 1.
[Problem]
  type = FEProblem
  solve = true
  restart_file_base = step1_confinement_cp/0010
  kernel_coverage_check = false   # Mortar blocks (10000,10001) have no PorousFlow
  material_coverage_check = false # Same — official MOOSE pattern for block-restricted PF
[]

[GlobalParams]
  displacements = 'disp_x disp_y disp_z'
  PorousFlowDictator = dictator
  biot_coefficient = 1    # See Step 1 for discussion on alpha range (0.85-1.0)
[]

# --- Displacement functions for Step 2 loading ---
# These ramp from the Step 1 end state to the target axial strain.
# Values extracted from Step 1 CSV: top_center_disp_z = -1.270050e-05 m
[Functions]
  # Axial displacement on upper_top: ramps from Step 1 end value to
  # Step1_end + 1.5% strain * 0.1m height = -1.27e-05 - 0.0015 m
  # theta10: Step1 top_center_disp_z = -1.270050e-05
  [axial_disp_restart]
    type = PiecewiseLinear
    x = '0 1'
    y = '-1.8403665710e-05 -2.2684036657e-03'
  []
  # Shear displacement on upper_top: accounts for the 45-degree interface.
  # shear_coeff = Step1_end_disp_z / specimen_height = -1.27e-05 / 0.15
  # The 1.5e-05 * t term adds progressive shear (smaller than 30° because tan(45°)/tan(30°) ≈ 0.31)
  [shear_disp_restart]
    type = ParsedFunction
    expression = '-1.2269110473e-04 * x + 1.5e-05 * t'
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
  # Same 3 pairs as Step 1. D is implicitly fully pinned (shared by all pairs).
  # In Step 2, the full bottom surface disp_z=0 provides additional z-constraint.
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

# --- Kernels ---
# Same coupled HM system as Step 1 (see Step 1 comments for full description):
#   (1) Momentum: div(sigma') + alpha*grad(p) = 0
#   (2) Fluid:    (1/M)*dp/dt + alpha*d(eps_v)/dt + div(k/mu*grad(p)) = 0
#
# KEY DIFFERENCE from Step 1: PorousFlowEffectiveStressCoupling also uses
# save_in = rf_xx/yy/zz. This means rf captures TOTAL stress (sigma' + alpha*p),
# not just effective stress. In Step 1, only StressDivergenceTensors saves to rf
# (effective stress only). The total stress is needed for correct deviatoric
# stress calculation: q = |sigma_total| - P_c.
#
[Kernels]
  # --- Momentum: div(sigma') --- (same as Step 1)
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
  # --- Momentum: alpha*grad(p) --- (DIFFERENT from Step 1: adds save_in for TOTAL stress)
  [eff_stress_x]
    type = PorousFlowEffectiveStressCoupling
    variable = disp_x
    component = 0
    save_in = rf_xx
    block = '1 2'
  []
  [eff_stress_y]
    type = PorousFlowEffectiveStressCoupling
    variable = disp_y
    component = 1
    save_in = rf_yy
    block = '1 2'
  []
  [eff_stress_z]
    type = PorousFlowEffectiveStressCoupling
    variable = disp_z
    component = 2
    save_in = rf_zz
    block = '1 2'
  []
  # --- Fluid storage + Darcy --- (same as Step 1, see Step 1 for details)
  [mass_time_deriv]
    type = PorousFlowFullySaturatedMassTimeDerivative
    variable = porepressure
    coupling_type = HydroMechanical
    biot_coefficient = 1
    multiply_by_density = false
    block = '1 2'
  []
  [darcy_flow]
    type = PorousFlowFullySaturatedDarcyBase
    variable = porepressure
    gravity = '0 0 0'
    multiply_by_density = false
    block = '1 2'
  []
[]

# --- FluidProperties: same as Step 1 (see Step 1 for details) ---
[FluidProperties]
  [the_simple_fluid]
    type = SimpleFluidProperties
    bulk_modulus = 2.3e9
    viscosity = 1.2
    density0 = 1100
  []
[]

# --- AuxVariables ---
# Same as Step 1, with one addition: w_lower and w_upper track CDM damage
# per block separately. This allows distinguishing damage in the lower block
# (near interface, where CDM artifact occurs) from the upper block (always zero).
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
    block = '1 2'
  []
  [w_lower]
    order = CONSTANT
    family = MONOMIAL
    block = '1'
  []
  [w_upper]
    order = CONSTANT
    family = MONOMIAL
    block = '2'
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

# --- Materials: identical to Step 1 (see Step 1 for detailed comments) ---
# Same solid mechanics chain (elasticity→strain→SED→CDM→stress) and
# same PorousFlow materials (temperature→ppss→fluid→eff_pressure→porosity→
# biot_modulus→permeability→volumetric_strain). All block-restricted to '1 2'.
[Materials]
  [elasticity]
    type = ComputeIsotropicElasticityTensor
    youngs_modulus = 1.0e10
    poissons_ratio = 0.24
    block = '1 2'
  []
  [strain]
    type = ComputeIncrementalSmallStrain
    block = '1 2'
  []
  [strain_energy_density]
    type = StrainEnergyDensity
    incremental = true
    block = '1 2'
  []
  [Yin]
    type = GenericConstantMaterial
    prop_names = 'Yin'
    prop_values = 650000
    block = '1 2'
  []
  [P1]
    type = GenericConstantMaterial
    prop_names = 'P1'
    prop_values = 0.5
    block = '1 2'
  []
  [P2]
    type = GenericConstantMaterial
    prop_names = 'P2'
    prop_values = 1
    block = '1 2'
  []
  [damage_indexx]
    type = ComputeDamageIndexx
    Yin = Yin
    P1 = P1
    P2 = P2
    Mu = 20.0
    block = '1 2'
  []
  [damage]
    type = ScalarMaterialDamage
    damage_index = damage_indexx
    block = '1 2'
  []
  [stress]
    type = ComputeDamageStress
    damage_model = damage
    block = '1 2'
  []
  [temperature]
    type = PorousFlowTemperature
    block = '1 2'
  []
  [ppss]
    type = PorousFlow1PhaseFullySaturated
    porepressure = porepressure
    block = '1 2'
  []
  [massfrac]
    type = PorousFlowMassFraction
    block = '1 2'
  []
  [simple_fluid]
    type = PorousFlowSingleComponentFluid
    fp = the_simple_fluid
    phase = 0
    block = '1 2'
  []
  [eff_fluid_pressure]
    type = PorousFlowEffectiveFluidPressure
    block = '1 2'
  []
  [porosity]
    type = PorousFlowPorosityConst
    porosity = 0.1
    block = '1 2'
  []
  [biot_modulus]
    type = PorousFlowConstantBiotModulus
    biot_coefficient = 1
    solid_bulk_compliance = 1e-8
    fluid_bulk_modulus = 2.3e9
    block = '1 2'
  []
  [permeability]
    type = PorousFlowPermeabilityConst
    permeability = '1e-17 0 0   0 1e-17 0   0 0 1e-17'
    block = '1 2'
  []
  [volumetric_strain]
    type = PorousFlowVolumetricStrain
    block = '1 2'
  []
[]

# --- AuxKernels ---
# Same as Step 1 (see Step 1 for detailed comments), with additions:
# w_lower_aux and w_upper_aux track CDM damage per block separately.
[AuxKernels]
  [SED_aux]
    type = MaterialRealAux
    variable = SED
    property = strain_energy_density
    block = '1 2'
    execute_on = timestep_end
  []
  [w_aux]
    type = MaterialRealAux
    variable = w
    property = damage_indexx
    block = '1 2'
    execute_on = timestep_end
  []
  [w_lower_aux]
    type = MaterialRealAux
    variable = w_lower
    property = damage_indexx
    block = '1'
    execute_on = timestep_end
  []
  [w_upper_aux]
    type = MaterialRealAux
    variable = w_upper
    property = damage_indexx
    block = '2'
    execute_on = timestep_end
  []
  [vonmises]
    type = RankTwoScalarAux
    rank_two_tensor = stress
    variable = vonmises
    scalar_type = VonMisesStress
    block = '1 2'
    execute_on = timestep_end
  []
  [local_normal_jump_aux]
    type = CohesiveZoneMortarUserObjectAux
    variable = czm_local_normal_jump
    user_object = czm_fczm_uo
    cohesive_zone_quantity = local_normal_jump
    boundary = upper_interface
  []
  [local_tangential_jump_aux]
    type = CohesiveZoneMortarUserObjectAux
    variable = czm_local_tangential_jump
    user_object = czm_fczm_uo
    cohesive_zone_quantity = local_tangential_jump
    boundary = upper_interface
  []
  [damage_aux]
    type = CohesiveZoneMortarUserObjectAux
    variable = czm_damage
    user_object = czm_fczm_uo
    cohesive_zone_quantity = cohesive_damage
    boundary = upper_interface
  []
  [normal_contact_pressure_aux]
    type = MortarUserObjectAux
    variable = normal_contact_pressure
    user_object = czm_fczm_uo
    contact_quantity = normal_pressure
    boundary = upper_interface
  []
  [normal_gap_aux]
    type = MortarUserObjectAux
    variable = normal_gap_mortar
    user_object = czm_fczm_uo
    contact_quantity = normal_gap
    boundary = upper_interface
  []
  [active_set_aux]
    type = MortarUserObjectAux
    variable = contact_active_set
    user_object = czm_fczm_uo
    contact_quantity = active_set
    boundary = upper_interface
  []
  [normal_lm_penalty_aux]
    type = MortarUserObjectAux
    variable = normal_lm_penalty
    user_object = czm_fczm_uo
    contact_quantity = normal_lm
    boundary = upper_interface
  []
[]

# --- UserObjects: same as Step 1 (see Step 1 for detailed comments) ---
# PorousFlowDictator (lists all 4 coupled vars for correct Jacobian),
# PorousFlowCapillaryPressureConst (pc=0, fully saturated),
# BilinearMixedModeCohesiveZoneModel (CZM interface with sigma_s=0.5 MPa).
[UserObjects]
  [dictator]
    type = PorousFlowDictator
    porous_flow_vars = 'porepressure disp_x disp_y disp_z'
    number_fluid_phases = 1
    number_fluid_components = 1
  []
  [pc]
    type = PorousFlowCapillaryPressureConst
    pc = 0
  []
  [czm_fczm_uo]
    type = BilinearMixedModeCohesiveZoneModel
    primary_boundary = lower_interface
    secondary_boundary = upper_interface
    primary_subdomain = primary_lower
    secondary_subdomain = secondary_lower
    disp_x = disp_x
    disp_y = disp_y
    disp_z = disp_z
    displacements = 'disp_x disp_y disp_z'
    secondary_variable = disp_z
    penalty = 2e12
    adaptivity_penalty_normal = BUSSETTA
    use_physical_gap = true
    penalty_stiffness = 1e13
    normal_strength = 5.0e6
    shear_strength = 5.0e6
    GI_c = 50
    GII_c = 50
    mixed_mode_criterion = POWER_LAW
    power_law_parameter = 2.2
    viscosity = 5e-2
    set_compressive_traction_to_zero = true
    penalty_friction = 1e7
    friction_coefficient = 0.15
    use_displaced_mesh = true
    minimum_projection_angle = 0.0
    correct_edge_dropping = true
  []
[]

# --- Constraints: same 12 mortar constraints as Step 1 (see Step 1 for details) ---
# (1) Normal contact: nm_x, nm_y, nm_z — prevents interpenetration
# (2) Tangential friction: tm_d1_x/y/z, tm_d2_x/y/z — Coulomb friction
# (3) Cohesive traction: czm_x, czm_y, czm_z — bilinear CZM bonding/softening
[Constraints]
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

# --- Step 2 BCs: Deviatoric loading ---
#
# Rigid body control: same 3 pairs as Step 1, plus full bottom roller.
# D is implicitly fully pinned (shared node in all 3 pairs + bottom roller).
#
#   Bottom roller (121 nodes): disp_z = 0  → z-translation, x/y rotation
#   Pair DB: disp_y = 0  → y-translation + z-rotation
#   Pair DC: disp_x = 0  → x-translation
#   Pair DE: disp_z = 0  → rotation about DB/DC (tilt prevention)
#   All 6 rigid body modes formally constrained.
#
# Conflicts: 4 DOFs at 2 nodes (DB/DC neighbors on lower_yplus/xplus).
# D has disp_z from both bottom roller and pair_DE — no conflict (same BC).
# D has disp_y from pair_DB — on lower_yplus (P in y) → conflict.
# D has disp_x from pair_DC — on lower_xplus (P in x) → conflict.
# Node E has disp_z — on lateral faces (P in x/y) → no conflict.
# Bottom surface: no Pressure on lower_bottom in Step 2 → no conflict.
#
# No pore pressure BCs (fully undrained — shale is impermeable on test timescale).
[BCs]
  # --- Bottom platen: rigid smooth platen (roller in x,y) ---
  [bottom_z]
    type = DirichletBC
    variable = disp_z
    boundary = lower_bottom
    value = 0
  []
  # --- 3 constraint pairs at corner D (same as Step 1) ---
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
  # --- Top platen: displacement-controlled loading ---
  # Axial compression ramps from Step 1 end displacement to target 1.5% strain.
  [Step2_Axial_Disp]
    type = FunctionDirichletBC
    variable = disp_z
    boundary = upper_top
    function = axial_disp_restart
  []
  # Shear displacement on top surface: essential for the 45-degree inclined interface.
  # Without this, the top platen only moves in z (pure axial), but the inclined
  # interface plane wants to slide in x under compression. If x-displacement is
  # not prescribed, the upper block is artificially locked against lateral sliding,
  # creating unrealistic normal compression on the interface instead of the correct
  # mixed-mode (normal + shear) loading. The system becomes over-constrained and
  # either diverges or produces non-physical CZM behavior.
  #
  # The function has two terms:
  #   -1.24e-04 * x : maintains the Step 1 shear deformation pattern
  #                    (coeff = Step1_end_disp_z / height = -1.24e-05 / 0.15)
  #   +5e-05 * t    : adds progressive shear as axial strain increases,
  #                    calibrated for 10 degrees (tan10/tan30 ratio).
  [Step2_Shear_Disp]
    type = FunctionDirichletBC
    variable = disp_x
    boundary = upper_top
    function = shear_disp_restart
  []
  # --- Lateral confining pressure: constant 23.4 MPa on 8 lateral faces ---
  # NOT on top (Dirichlet) or bottom (Dirichlet) — avoids D/N conflict.
  [confinement_x]
    type = Pressure
    variable = disp_x
    boundary = 'lower_xminus upper_xminus lower_xplus upper_xplus lower_yminus upper_yminus lower_yplus upper_yplus'
    factor = 23.4e6
  []
  [confinement_y]
    type = Pressure
    variable = disp_y
    boundary = 'lower_xminus upper_xminus lower_xplus upper_xplus lower_yminus upper_yminus lower_yplus upper_yplus'
    factor = 23.4e6
  []
  [confinement_z]
    type = Pressure
    variable = disp_z
    boundary = 'lower_xminus upper_xminus lower_xplus upper_xplus lower_yminus upper_yminus lower_yplus upper_yplus'
    factor = 23.4e6
  []
[]

# --- Postprocessors ---
# Includes all Step 1 postprocessors plus Step 2 additions:
#   incremental_axial_strain: strain relative to Step 1 end state
#   deviatoric_stress_mpa: q = |sigma_total| - P_c (uses TOTAL stress rf_zz)
#   avg_bulk_damage_lower/upper: per-block CDM damage tracking
#   avg_czm_local_normal/tangential_jump: interface displacement jumps
#   avg_contact_active_set: fraction of interface still bonded
#
[Postprocessors]
  [top_area]
    type = AreaPostprocessor
    boundary = upper_top
  []
  [top_center_disp_z]
    type = PointValue
    point = '0 0 0.15'
    variable = disp_z
  []
  [incremental_axial_strain]
    type = ParsedPostprocessor
    pp_names = 'top_center_disp_z'
    expression = '(top_center_disp_z - (-1.8403665710e-05)) / 0.15'
  []
  [rf_zz_top_sum]
    type = NodalSum
    variable = rf_zz
    boundary = upper_top
  []
  [top_reaction_stress]
    type = ParsedPostprocessor
    pp_names = 'rf_zz_top_sum top_area'
    expression = 'rf_zz_top_sum / max(top_area, 1e-30)'
  []
  [deviatoric_stress_mpa]
    type = ParsedPostprocessor
    pp_names = 'top_reaction_stress'
    expression = '(abs(top_reaction_stress) - 23.4e6) / 1e6'
  []
  [avg_bulk_damage_lower]
    type = ElementAverageValue
    variable = w_lower
    block = '1'
  []
  [avg_bulk_damage_upper]
    type = ElementAverageValue
    variable = w_upper
    block = '2'
  []
  [avg_SED]
    type = ElementAverageValue
    variable = SED
  []
  [avg_czm_local_normal_jump]
    type = SideAverageValue
    boundary = upper_interface
    variable = czm_local_normal_jump
  []
  [avg_czm_local_tangential_jump]
    type = SideAverageValue
    boundary = upper_interface
    variable = czm_local_tangential_jump
  []
  [avg_czm_damage]
    type = SideAverageValue
    boundary = upper_interface
    variable = czm_damage
  []
  [avg_normal_contact_pressure]
    type = SideAverageValue
    boundary = upper_interface
    variable = normal_contact_pressure
  []
  [avg_normal_gap_mortar]
    type = SideAverageValue
    boundary = upper_interface
    variable = normal_gap_mortar
  []
  [avg_contact_active_set]
    type = SideAverageValue
    boundary = upper_interface
    variable = contact_active_set
  []
  [avg_normal_lm_penalty]
    type = SideAverageValue
    boundary = upper_interface
    variable = normal_lm_penalty
  []
  [center_porepressure]
    type = PointValue
    point = '0 0 0.075'
    variable = porepressure
  []
  [center_porepressure_mpa]
    type = ParsedPostprocessor
    pp_names = 'center_porepressure'
    expression = 'center_porepressure / 1e6'
  []
[]

# --- Preconditioning: same as Step 1 (SMP full coupling for HM system) ---
[Preconditioning]
  active = basic
  [basic]
    type = SMP
    full = true
  []
[]

# --- Executioner ---
# DIFFERENCES from Step 1:
#   - line_search = none (not 'contact') — CZM opening is handled by penalty,
#     contact line search can cause unnecessary cutbacks during CZM softening.
#   - end_time = 1.0 (not 1.0) — pseudo-time 0→0.5 maps to 0→0.75% axial strain.
#   - Adaptive timestepping with IterationAdaptiveDT instead of fixed dt.
#     dt starts at 0.025, grows by 1.5x if Newton converges in <10 iterations,
#     cuts by 0.5 if slow, 0.25 on failure. This handles the nonlinear CZM
#     opening transition efficiently.
#   - Relaxed tolerances (nl_rel_tol=5e-6, nl_abs_tol=1e-6) for robustness
#     during CZM damage evolution.
#
[Executioner]
  type = Transient
  solve_type = NEWTON
  petsc_options_iname = '-pc_type -pc_factor_mat_solver_type'
  petsc_options_value = 'lu mumps'
  automatic_scaling = true
  line_search = none           # No contact line search — avoids cutbacks during CZM opening
  start_time = 0
  end_time = 1.0              # t=0.5 → 0.75% axial strain (1.5% * 0.5)
  dt = 0.01            # FIXED dt (matches cube_TC1_no_czm_manual + cylinder TC1)
  dtmin = 1e-3
  timestep_tolerance = 1e-6
  nl_max_its = 120
  nl_rel_tol = 1e-5
  nl_abs_tol = 1e-6
[]

# --- Outputs ---
# DIFFERENCES from Step 1:
#   - Separate CSV and Exodus with time_step_interval = 1 (every timestep)
#     for fine-grained onset detection and Paraview visualization.
#   - Step 1 uses single file_base; Step 2 uses named output blocks.
#
[Outputs]
  [csv_out]
    type = CSV
    file_base = step2_deviatoric
    time_step_interval = 1
    execute_on = 'initial timestep_end final'
  []
  [exo_out]
    type = Exodus
    file_base = step2_deviatoric
    time_step_interval = 1
    execute_on = 'initial timestep_end final'
  []
  console = true
  checkpoint = true
[]
