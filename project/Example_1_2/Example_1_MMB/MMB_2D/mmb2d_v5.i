# mmb2d_v5.i : Example 1 trial, mixed-mode bending (MMB), 2D, Camanho bilinear mixed-mode law.
# Problem   : Paulino PPR tutorial MMB (L = 51, c = 60, B = 25.4, h = 1.56, a0 = 33.7 mm).
# Bulk      : isotropic E = 122 GPa, nu = 0.25, plane stress, run as plane strain with
#             E* = E(1+2nu)/(1+nu)^2 = 117120 MPa, nu* = nu/(1+nu) = 0.2 (exact for isotropy).
# Interface : G_Ic = G_IIc = 0.5 N/mm, N = S = 100 MPa, K = 1e6 N/mm^3 (bonded length only).
# Loading   : stiff lever bar (E = 1e8 MPa, 5 mm deep) tied to the specimen at mid span (x, y)
#             and at the upper-arm end (y); load point at x = L - c = -9 mm, displacement control.
# Outputs   : P (N, full width) vs delta (end opening at x = 102 mm).
# Mesh      : mmb2d_mesh_v1.msh (make_mmb2d_mesh_v1.py). Units: mm, N, MPa.
# Changes   : v2 combines specimen and lever before BreakMeshByBlock (v1 failed:
#             CombinerGenerator after the split loses the interface neighbors).
#             v3: each lever tie nodeset holds both nodes (specimen and lever); the
#             constraint picks the lever node as primary (v2: primary not in the set).
#             v4: lever raised to 15 mm above the specimen (as on a real MMB rig with posts) so it
#             never crosses the specimen in the video; same mechanics in small strain. Adds the
#             tie-point displacements to the CSV (to draw the posts) and N as a variable.
#             v5: time step capped at dtmax = 0.02 (load-point mm). With the uncapped adaptive step
#             (v4) the step jumped across crack initiation and the peak overshot (100 MPa: 134.6 N, and
#             142.6 N on the finer mesh); capped: 126.8 N at delta = 2.45 mm (run_mmb2d_dtcap_v1.sh).
L = 51
c = 60
h = 1.56
B = 25.4
yl = ${fparse h + 15.0}     # lever bottom (15 mm above the specimen top)
hl = 3.0                    # lever depth
N = 100                     # interface strength N = S (MPa)

[Mesh]
  [spec]
    type = FileMeshGenerator
    file = mmb2d_mesh_v1.msh
  []
  [lever0]
    type = GeneratedMeshGenerator
    dim = 2
    nx = 111
    ny = 2
    xmin = ${fparse L - c}
    xmax = ${fparse 2*L}
    ymin = ${yl}
    ymax = ${fparse yl + hl}
    subdomain_ids = 3
  []
  [lever_bnd]
    type = RenameBoundaryGenerator
    input = lever0
    old_boundary = 'bottom top left right'
    new_boundary = 'lever_bottom lever_top lever_left lever_right'
  []
  [lever]
    type = RenameBlockGenerator
    input = lever_bnd
    old_block = 3
    new_block = lever
  []
  [combine]
    type = CombinerGenerator
    inputs = 'spec lever'
  []
  [split]
    type = BreakMeshByBlockGenerator
    input = combine
    block_pairs = 'lower_arm upper_arm'
  []
  [ns_tie_mid]
    type = ExtraNodesetGenerator
    input = split
    coord = '${L} ${h} 0; ${L} ${yl} 0'
    new_boundary = tie_mid
  []
  [ns_tie_end]
    type = ExtraNodesetGenerator
    input = ns_tie_mid
    coord = '${fparse 2*L} ${h} 0; ${fparse 2*L} ${yl} 0'
    new_boundary = tie_end
  []
  [ns_load]
    type = ExtraNodesetGenerator
    input = ns_tie_end
    coord = '${fparse L - c} ${fparse yl + hl} 0'
    new_boundary = load_pt
  []
  [ns_pin]
    type = ExtraNodesetGenerator
    input = ns_load
    coord = '0 ${fparse -h} 0'
    new_boundary = pin_support
  []
  [ns_roller]
    type = ExtraNodesetGenerator
    input = ns_pin
    coord = '${fparse 2*L} ${fparse -h} 0'
    new_boundary = roller_support
  []
[]

[GlobalParams]
  displacements = 'disp_x disp_y'
[]

[AuxVariables]
  [react_x]
  []
  [react_y]
  []
  [damage]
    order = CONSTANT
    family = MONOMIAL
  []
[]

[AuxKernels]
  [damage]
    type = MaterialRealAux
    variable = damage
    property = damage
    boundary = lower_arm_upper_arm
  []
[]

[Physics/SolidMechanics/QuasiStatic]
  [all]
    strain = SMALL
    planar_formulation = PLANE_STRAIN
    add_variables = true
    save_in = 'react_x react_y'
    generate_output = 'vonmises_stress stress_xx stress_xy'
  []
[]

[Physics/SolidMechanics/CohesiveZone]
  [czm]
    boundary = lower_arm_upper_arm
    strain = SMALL
    generate_output = 'normal_jump tangent_jump normal_traction tangent_traction'
  []
[]

[Constraints]
  [mid_x]
    type = EqualValueBoundaryConstraint
    variable = disp_x
    primary_node_coord = '${L} ${yl} 0'
    secondary = tie_mid
    penalty = 1e9
  []
  [mid_y]
    type = EqualValueBoundaryConstraint
    variable = disp_y
    primary_node_coord = '${L} ${yl} 0'
    secondary = tie_mid
    penalty = 1e9
  []
  [end_y]
    type = EqualValueBoundaryConstraint
    variable = disp_y
    primary_node_coord = '${fparse 2*L} ${yl} 0'
    secondary = tie_end
    penalty = 1e9
  []
[]

[Materials]
  [C_spec]
    type = ComputeIsotropicElasticityTensor
    block = 'lower_arm upper_arm'
    youngs_modulus = 117120
    poissons_ratio = 0.2
  []
  [C_lever]
    type = ComputeIsotropicElasticityTensor
    block = lever
    youngs_modulus = 1e8
    poissons_ratio = 0.3
  []
  [stress]
    type = ComputeLinearElasticStress
  []
  [czm]
    type = BiLinearMixedModeTraction
    boundary = lower_arm_upper_arm
    penalty_stiffness = 1e6
    normal_strength = ${N}
    shear_strength = ${N}
    GI_c = 0.5
    GII_c = 0.5
    eta = 2.284
    viscosity = 1e-4
  []
[]

[Functions]
  [load_disp]   # load point moves down
    type = PiecewiseLinear
    x = '0 30'
    y = '0 -30'
  []
[]

[BCs]
  [pin_x]
    type = DirichletBC
    boundary = pin_support
    variable = disp_x
    value = 0
  []
  [pin_y]
    type = DirichletBC
    boundary = pin_support
    variable = disp_y
    value = 0
  []
  [roller_y]
    type = DirichletBC
    boundary = roller_support
    variable = disp_y
    value = 0
  []
  [load]
    type = FunctionDirichletBC
    boundary = load_pt
    variable = disp_y
    function = load_disp
    preset = true
  []
[]

[Postprocessors]
  [P_lever]          # lever load, N (per unit width x B)
    type = NodalSum
    variable = react_y
    boundary = load_pt
    execute_on = 'initial timestep_end'
  []
  [P]
    type = ScalePostprocessor
    value = P_lever
    scaling_factor = ${fparse -B}
  []
  [R_supports]       # sum of support reactions (Paulino's definition of P)
    type = NodalSum
    variable = react_y
    boundary = 'pin_support roller_support'
    execute_on = 'initial timestep_end'
  []
  [P_supports]
    type = ScalePostprocessor
    value = R_supports
    scaling_factor = ${B}
  []
  [u_up]
    type = PointValue
    variable = disp_y
    point = '${fparse 2*L} 1e-3 0'
  []
  [u_low]
    type = PointValue
    variable = disp_y
    point = '${fparse 2*L} -1e-3 0'
  []
  [delta]            # end opening at x = 102
    type = ParsedPostprocessor
    expression = 'u_up - u_low'
    pp_names = 'u_up u_low'
  []
  [load_point_disp]
    type = FunctionValuePostprocessor
    function = load_disp
    scale_factor = -1
  []
  [tie_mid_spec_x]
    type = PointValue
    variable = disp_x
    point = '${L} ${h} 0'
  []
  [tie_mid_spec_y]
    type = PointValue
    variable = disp_y
    point = '${L} ${h} 0'
  []
  [tie_end_spec_x]
    type = PointValue
    variable = disp_x
    point = '${fparse 2*L} ${h} 0'
  []
  [tie_end_spec_y]
    type = PointValue
    variable = disp_y
    point = '${fparse 2*L} ${h} 0'
  []
  [tie_mid_lever_x]
    type = PointValue
    variable = disp_x
    point = '${L} ${yl} 0'
  []
  [tie_mid_lever_y]
    type = PointValue
    variable = disp_y
    point = '${L} ${yl} 0'
  []
  [tie_end_lever_x]
    type = PointValue
    variable = disp_x
    point = '${fparse 2*L} ${yl} 0'
  []
  [tie_end_lever_y]
    type = PointValue
    variable = disp_y
    point = '${fparse 2*L} ${yl} 0'
  []
  [max_damage]
    type = ElementExtremeValue
    variable = damage
    block = lower_arm
  []
[]

[UserObjects]
  [stop]
    type = Terminator
    expression = 'delta > 7.0'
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
  line_search = none
  nl_abs_tol = 1e-8
  nl_rel_tol = 1e-8
  nl_max_its = 25
  end_time = 30
  dtmin = 1e-6
  dtmax = 0.02
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 0.01
    optimal_iterations = 6
    growth_factor = 1.5
    cutback_factor = 0.5
  []
[]

[Outputs]
  csv = true
  [exo]
    type = Exodus
    time_step_interval = 3
  []
[]
