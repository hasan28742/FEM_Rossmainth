# mmb3d_v5.i : Example 1 trial, mixed-mode bending (MMB) in 3D, Camanho bilinear mixed-mode law.
# Same problem as ../Ex1_MMB_2D/mmb2d_v4.i, modeled over half the width (z = 0 .. 12.7 mm) with a
# symmetry plane at z = 12.7 mm (mid width). Bulk: isotropic E = 122 GPa, nu = 0.25 (3D, no plane
# assumption). Interface: G_Ic = G_IIc = 0.5 N/mm, N = S (variable N, default 25 MPa), K = 1e6 N/mm^3.
# Lever: stiff block (E = 1e8 MPa) 15 mm above the specimen, tied along lines across the width
# (mid span in x and y, upper-arm end in y); lever z fixed on its faces (no twist); load line at
# x = L - c = -9 mm, displacement control. Supports: pin line at x = 0, roller line at x = 102 (bottom).
# Mesh    : ../Ex1_MMB_3D/mmb3d_mesh_v3.msh (make_mmb3d_mesh_v3.py, 29,664 HEX8). Units: mm, N, MPa.
# Changes : v5 caps the time step at dtmax = 0.04 (load-point mm); the uncapped adaptive step jumps
#           across crack initiation and overshoots the peak (see ../Ex1_MMB_2D, mmb2d_v5.i).
#           v4 keeps the conforming mesh (mmb3d_mesh_v3.msh), splits the whole arm interface, and puts
#           the cohesive law only on the bonded part (side set czm_bonded, x < 68.3 mm); the pre-crack
#           faces then separate freely. (v3: mesh v4 without point merging lost the whole interface.)
#           v2 removes the unused variable B (v1 stopped on it); P is the full-width load (2 x half).
L = 51
c = 60
h = 1.56
ZH = 12.7
yl = ${fparse h + 15.0}
hl = 3.0
N = 25
eps = 1e-3

[Mesh]
  [spec]
    type = FileMeshGenerator
    file = mmb3d_mesh_v3.msh
  []
  [lever0]
    type = GeneratedMeshGenerator
    dim = 3
    nx = 111
    ny = 1
    nz = 6
    xmin = ${fparse L - c}
    xmax = ${fparse 2*L}
    ymin = ${yl}
    ymax = ${fparse yl + hl}
    zmin = 0
    zmax = ${ZH}
    subdomain_ids = 3
  []
  [lever_bnd]
    type = RenameBoundaryGenerator
    input = lever0
    old_boundary = 'bottom top left right front back'
    new_boundary = 'lever_bottom lever_top lever_left lever_right lever_front lever_back'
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
  # tie sets: specimen line across the width plus the lever bottom line above it
  [bonded]
    type = ParsedGenerateSideset
    input = split
    included_boundaries = lower_arm_upper_arm
    combinatorial_geometry = 'x < 68.3'
    new_sideset_name = czm_bonded
  []
  [tie_mid_a]
    type = BoundingBoxNodeSetGenerator
    input = bonded
    bottom_left = '${fparse L - eps} ${fparse h - eps} ${fparse -eps}'
    top_right = '${fparse L + eps} ${fparse h + eps} ${fparse ZH + eps}'
    new_boundary = tie_mid
  []
  [tie_mid_b]
    type = BoundingBoxNodeSetGenerator
    input = tie_mid_a
    bottom_left = '${fparse L - eps} ${fparse yl - eps} ${fparse -eps}'
    top_right = '${fparse L + eps} ${fparse yl + eps} ${fparse ZH + eps}'
    new_boundary = tie_mid
  []
  [tie_end_a]
    type = BoundingBoxNodeSetGenerator
    input = tie_mid_b
    bottom_left = '${fparse 2*L - eps} ${fparse h - eps} ${fparse -eps}'
    top_right = '${fparse 2*L + eps} ${fparse h + eps} ${fparse ZH + eps}'
    new_boundary = tie_end
  []
  [tie_end_b]
    type = BoundingBoxNodeSetGenerator
    input = tie_end_a
    bottom_left = '${fparse 2*L - eps} ${fparse yl - eps} ${fparse -eps}'
    top_right = '${fparse 2*L + eps} ${fparse yl + eps} ${fparse ZH + eps}'
    new_boundary = tie_end
  []
  [load_line]
    type = BoundingBoxNodeSetGenerator
    input = tie_end_b
    bottom_left = '${fparse L - c - eps} ${fparse yl + hl - eps} ${fparse -eps}'
    top_right = '${fparse L - c + eps} ${fparse yl + hl + eps} ${fparse ZH + eps}'
    new_boundary = load_line
  []
  [pin_line]
    type = BoundingBoxNodeSetGenerator
    input = load_line
    bottom_left = '${fparse -eps} ${fparse -h - eps} ${fparse -eps}'
    top_right = '${eps} ${fparse -h + eps} ${fparse ZH + eps}'
    new_boundary = pin_line
  []
  [roller_line]
    type = BoundingBoxNodeSetGenerator
    input = pin_line
    bottom_left = '${fparse 2*L - eps} ${fparse -h - eps} ${fparse -eps}'
    top_right = '${fparse 2*L + eps} ${fparse -h + eps} ${fparse ZH + eps}'
    new_boundary = roller_line
  []
[]

[GlobalParams]
  displacements = 'disp_x disp_y disp_z'
[]

[AuxVariables]
  [react_x]
  []
  [react_y]
  []
  [react_z]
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
    boundary = czm_bonded
  []
[]

[Physics/SolidMechanics/QuasiStatic]
  [all]
    strain = SMALL
    add_variables = true
    save_in = 'react_x react_y react_z'
    generate_output = 'vonmises_stress'
  []
[]

[Physics/SolidMechanics/CohesiveZone]
  [czm]
    boundary = czm_bonded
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
    youngs_modulus = 122000
    poissons_ratio = 0.25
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
    boundary = czm_bonded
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
  [load_disp]
    type = PiecewiseLinear
    x = '0 30'
    y = '0 -30'
  []
[]

[BCs]
  [pin_x]
    type = DirichletBC
    boundary = pin_line
    variable = disp_x
    value = 0
  []
  [pin_y]
    type = DirichletBC
    boundary = pin_line
    variable = disp_y
    value = 0
  []
  [roller_y]
    type = DirichletBC
    boundary = roller_line
    variable = disp_y
    value = 0
  []
  [sym_z]
    type = DirichletBC
    boundary = sym_z
    variable = disp_z
    value = 0
  []
  [lever_z]
    type = DirichletBC
    boundary = 'lever_front lever_back'
    variable = disp_z
    value = 0
  []
  [load]
    type = FunctionDirichletBC
    boundary = load_line
    variable = disp_y
    function = load_disp
    preset = true
  []
[]

[Postprocessors]
  [P_half]
    type = NodalSum
    variable = react_y
    boundary = load_line
    execute_on = 'initial timestep_end'
  []
  [P]                      # full width = 2 x half model
    type = ScalePostprocessor
    value = P_half
    scaling_factor = -2
  []
  [u_up]
    type = PointValue
    variable = disp_y
    point = '${fparse 2*L} ${eps} ${fparse ZH/2}'
  []
  [u_low]
    type = PointValue
    variable = disp_y
    point = '${fparse 2*L} ${fparse -eps} ${fparse ZH/2}'
  []
  [delta]
    type = ParsedPostprocessor
    expression = 'u_up - u_low'
    pp_names = 'u_up u_low'
  []
  [load_point_disp]
    type = FunctionValuePostprocessor
    function = load_disp
    scale_factor = -1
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
  dtmax = 0.04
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
    time_step_interval = 2
  []
[]
