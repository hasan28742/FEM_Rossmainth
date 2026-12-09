# =============================================================================
# tbc_v4.i  (Example 3, trial 4)
# Change vs v3: GII_c input as 0.24/sqrt(2) = 0.1697 N/mm. The edge damage zone is
#   closed (normal traction < 0), where this MOOSE build (2025, before fix of
#   MOOSE issue #33901) uses delta_f = sqrt(2)*2*GII_c/S; the compensation gives
#   Camanho's delta_f = 2*GII_c/S with GII_c = 240 J/m^2. (The open branch is not
#   reached in this run.)
# Change v3 vs v2: aged interface strength N = S = 196.5 MPa (Kyaw et al. 2016,
#   delamination strength after 1050 h at 1000 C); v2 (N = 380, S = 1520 MPa)
#   never initiated (onset index 0.08). Fine mesh over the last 6 mm,
#   damage viscosity 0.1 s.
# Change v2 vs v1: temperature coupled into the mechanics Jacobian (one QuasiStatic
#   block per temperature variable), looser tolerances, faster time-step growth.
# Thermal-shock debonding of a turbine-blade thermal barrier coating.
# 2D plane-strain half section (x: 0 = symmetry, 15 mm = free edge).
# Layers: Ni superalloy 5.3 mm / NiCrAlY bond coat 0.15 mm / YSZ top coat 0.35 mm.
# Camanho bilinear mixed-mode law on the bond coat / top coat interface,
# interface heat conductance h = (1-d) h0 + d h_gap (two-way coupling).
# Stress-free state = steady dwell field (1250 C top, 800 C bottom); then both
# faces cool at 10 C/s to 25 C (Kahraman & Taymaz 2012).
# Units: mm, s, N, MPa, J, W, degC.  Thermal: k [W/(mm K)], rho [kg/mm^3],
#        c [J/(kg K)], h [W/(mm^2 K)].
# Data: ../Problem_Statement/layers_v1.csv, interface_v1.csv
# =============================================================================

[Mesh]
  [grid]
    type = CartesianMeshGenerator
    dim = 2
    # x: bulk 0-9 mm (0.5 mm), 9-14 mm (0.05 mm), 14-15 mm at the free edge (0.02 mm)
    dx = '9 5 1'
    ix = '18 100 50'
    # y: substrate 4.5 + 0.8 mm (0.5, 0.05 mm), bond coat 0.15 (0.05), top coat 0.35 (0.05)
    dy = '4.5 0.8 0.15 0.35'
    iy = '9 16 3 7'
    subdomain_id = '1 1 1
                    1 1 1
                    2 2 2
                    3 3 3'
  []
  [names]
    type = RenameBlockGenerator
    input = grid
    old_block = '1 2 3'
    new_block = 'substrate bond topcoat'
  []
  [split]
    type = BreakMeshByBlockGenerator
    input = names
    block_pairs = 'bond topcoat'
  []
  [pin]
    type = ExtraNodesetGenerator
    input = split
    coord = '0 0 0'
    new_boundary = pin
  []
[]

[GlobalParams]
  displacements = 'disp_x disp_y'
[]

[Functions]
  [T_dwell]   # steady conduction through the stack at dwell (series resistances)
    type = PiecewiseLinear
    axis = y
    x = '0     5.3     5.45    5.8'
    y = '800   997.28  1002.4  1250'
  []
  [T_top]
    type = ParsedFunction
    expression = 'max(25, 1250 - 10*t)'
  []
  [T_bot]
    type = ParsedFunction
    expression = 'max(25, 800 - 10*t)'
  []
[]

[Variables]
  [T_tc]      # top coat temperature
    block = topcoat
    [InitialCondition]
      type = FunctionIC
      function = T_dwell
    []
  []
  [T_m]       # metal (bond coat + substrate) temperature
    block = 'bond substrate'
    [InitialCondition]
      type = FunctionIC
      function = T_dwell
    []
  []
[]

[AuxVariables]
  [T_ref]     # stress-free temperature field (dwell)
    [InitialCondition]
      type = FunctionIC
      function = T_dwell
    []
  []
  [temp]      # one temperature field for plotting
  []
  [damage]
    order = CONSTANT
    family = MONOMIAL
  []
[]

[AuxKernels]
  [temp_tc]
    type = ParsedAux
    variable = temp
    block = topcoat
    coupled_variables = T_tc
    expression = 'T_tc'
  []
  [temp_m]
    type = ParsedAux
    variable = temp
    block = 'bond substrate'
    coupled_variables = T_m
    expression = 'T_m'
  []
  [damage]
    type = MaterialRealAux
    variable = damage
    property = damage
    boundary = bond_topcoat
  []
[]

[Kernels]
  [cond_tc]
    type = HeatConduction
    variable = T_tc
  []
  [dot_tc]
    type = HeatConductionTimeDerivative
    variable = T_tc
  []
  [cond_m]
    type = HeatConduction
    variable = T_m
  []
  [dot_m]
    type = HeatConductionTimeDerivative
    variable = T_m
  []
[]

[InterfaceKernels]
  [gap_heat]
    type = SideSetHeatTransferKernel
    variable = T_m
    neighbor_var = T_tc
    boundary = bond_topcoat
  []
[]

[Physics/SolidMechanics/QuasiStatic]
  strain = SMALL
  planar_formulation = PLANE_STRAIN
  add_variables = true
  eigenstrain_names = thermal_eig
  generate_output = 'stress_xx stress_yy stress_xy vonmises_stress'
  [coat]
    block = topcoat
    temperature = T_tc
  []
  [metal]
    block = 'bond substrate'
    temperature = T_m
  []
[]

[Physics/SolidMechanics/CohesiveZone]
  [czm]
    boundary = bond_topcoat
    strain = SMALL
    generate_output = 'normal_jump tangent_jump normal_traction tangent_traction'
  []
[]

[Materials]
  # ---- top coat, APS 8YSZ ----
  [C_tc]
    type = ComputeIsotropicElasticityTensor
    block = topcoat
    youngs_modulus = 80000
    poissons_ratio = 0.15
  []
  [eig_tc]
    type = ComputeThermalExpansionEigenstrain
    block = topcoat
    thermal_expansion_coeff = 10.8e-6
    temperature = T_tc
    stress_free_temperature = T_ref
    eigenstrain_name = thermal_eig
  []
  [th_tc]
    type = GenericConstantMaterial
    block = topcoat
    prop_names = 'thermal_conductivity density specific_heat'
    prop_values = '1.0e-3 5240e-9 582'
  []
  # ---- bond coat, NiCrAlY ----
  [C_bc]
    type = ComputeIsotropicElasticityTensor
    block = bond
    youngs_modulus = 130000
    poissons_ratio = 0.30
  []
  [eig_bc]
    type = ComputeThermalExpansionEigenstrain
    block = bond
    thermal_expansion_coeff = 15.4e-6
    temperature = T_m
    stress_free_temperature = T_ref
    eigenstrain_name = thermal_eig
  []
  [th_bc]
    type = GenericConstantMaterial
    block = bond
    prop_names = 'thermal_conductivity density specific_heat'
    prop_values = '20.7e-3 7710e-9 567'
  []
  # ---- substrate, Ni superalloy ----
  [C_sub]
    type = ComputeIsotropicElasticityTensor
    block = substrate
    youngs_modulus = 200000
    poissons_ratio = 0.28
  []
  [eig_sub]
    type = ComputeThermalExpansionEigenstrain
    block = substrate
    thermal_expansion_coeff = 15.0e-6
    temperature = T_m
    stress_free_temperature = T_ref
    eigenstrain_name = thermal_eig
  []
  [th_sub]
    type = GenericConstantMaterial
    block = substrate
    prop_names = 'thermal_conductivity density specific_heat'
    prop_values = '19.0e-3 8190e-9 575'
  []
  [stress]
    type = ComputeLinearElasticStress
  []
  # ---- interface: Camanho bilinear mixed-mode law ----
  [czm]
    type = BiLinearMixedModeTraction
    boundary = bond_topcoat
    penalty_stiffness = 1.2e7
    normal_strength = 196.5
    shear_strength = 196.5
    GI_c = 0.06
    GII_c = 0.1697   # = 0.24/sqrt(2), see header
    eta = 2.284
    viscosity = 0.1
  []
  # ---- interface heat: conductance drops with damage ----
  [gap_conductance]
    type = ParsedMaterial
    boundary = bond_topcoat
    property_name = gap_conductance
    material_property_names = damage
    expression = '10.0*(1 - damage) + 0.01*damage'   # h0 = 1e7, h_gap = 1e4 W/(m^2 K)
  []
  [gap_unused]
    type = GenericConstantMaterial
    boundary = bond_topcoat
    prop_names = 'gap_Tbulk gap_emissivity_eff_neighbor gap_emissivity_eff_primary gap_h_neighbor gap_h_primary'
    prop_values = '0 0 0 0 0'
  []
[]

[BCs]
  [T_top]
    type = FunctionDirichletBC
    variable = T_tc
    boundary = top
    function = T_top
  []
  [T_bot]
    type = FunctionDirichletBC
    variable = T_m
    boundary = bottom
    function = T_bot
  []
  [sym_x]
    type = DirichletBC
    variable = disp_x
    boundary = left
    value = 0
  []
  [pin_y]
    type = DirichletBC
    variable = disp_y
    boundary = pin
    value = 0
  []
[]

[Postprocessors]
  [max_damage]
    type = ElementExtremeValue
    variable = damage
    block = bond
  []
  [damaged_length_mm]   # integral of d along the interface
    type = SideIntegralVariablePostprocessor
    variable = damage
    boundary = bond_topcoat
  []
  [T_top_edge]
    type = PointValue
    variable = temp
    point = '15 5.8 0'
  []
  [T_tc_if_edge]
    type = PointValue
    variable = T_tc
    point = '14.99 5.4501 0'
  []
  [T_m_if_edge]
    type = PointValue
    variable = T_m
    point = '14.99 5.4499 0'
  []
  [sxx_tc_mid]
    type = PointValue
    variable = stress_xx
    point = '5 5.6 0'
  []
  [tN_max]
    type = ElementExtremeValue
    variable = normal_traction
    block = bond
  []
  [tT_max]
    type = ElementExtremeValue
    variable = tangent_traction
    block = bond
  []
[]

[VectorPostprocessors]
  [d_line]
    type = SideValueSampler
    variable = 'damage normal_jump tangent_jump normal_traction tangent_traction'
    boundary = bond_topcoat
    sort_by = x
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Transient
  solve_type = NEWTON
  petsc_options_iname = '-pc_type -pc_factor_mat_solver_type'
  petsc_options_value = 'lu mumps'
  automatic_scaling = true
  line_search = none
  nl_rel_tol = 1e-6
  nl_abs_tol = 1e-7
  nl_max_its = 20
  end_time = 140
  dtmin = 1e-4
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 0.5
    optimal_iterations = 6
    iteration_window = 2
    growth_factor = 1.5
    cutback_factor = 0.5
  []
  dtmax = 2
[]

[Outputs]
  [exo]
    type = Exodus
  []
  [csv]
    type = CSV
  []
[]
