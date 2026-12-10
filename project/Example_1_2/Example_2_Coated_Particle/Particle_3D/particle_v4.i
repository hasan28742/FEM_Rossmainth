# particle_v4.i : Example 2 trial, coated particle debonding (Paulino), Camanho bilinear law.
# Octant (x, y, z >= 0): particle r <= 1.0 (E = 100 GPa), coating 1.0..1.2 (E = 200 GPa),
# matrix 1.2..1.3572 mm (E = 100 GPa), nu = 0.25. Cohesive interface: coating/matrix (r = 1.2).
# Interface: N = S = 10 MPa, G_Ic = G_IIc = 0.0005 N/mm, K = 2e7 N/mm^3 (delta_0 = 5e-7 mm).
# Loading : uniform radial displacement U(t) on the outer sphere (Paulino: 0.001 mm x load factor);
#           symmetry on x = 0, y = 0, z = 0. Small strain. Units: mm, N, MPa.
# Mesh    : particle_mesh_v1.msh (make_particle_mesh_v1.py, 16,384 HEX8).
# Changes : v2 raises the CZM viscosity from 1e-4 to 5e-3 (time units; U reaches 1e-3 mm at t = 1).
#           v1 Newton cycled between two states at damage onset: the whole interface reaches the
#           bilinear kink at once under uniform radial loading.
#           v3: viscosity 1e-4, dtmax 1e-3, end_time 0.3 (U up to 3e-4 mm). The 1D sweep
#           (sweep_1d_viscosity_v1.sh) shows: mu = 0 fails at onset; mu = 1e-4 gives peak traction
#           +5 % and energy +3 %; mu = 5e-3 (v2) overshot the strength by about 80 %.
#           v4: v3 still cycled at onset in 3D. lag_displacement_jump = true (damage from the previous
#           step's jump), viscosity 0, FunctionDT with dt = 5e-5 through the debonding window
#           (t 0.045..0.11). 3D sweep (sweep_3d_onset_v1.sh): lagged variants pass onset with no
#           cutbacks; line searches do not. 1D (sweep_1d_lag_v1.sh): dt 5e-5 gives peak traction
#           +3 % and energy +1.3 %.
Ro = 1.3572

[Mesh]
  [file]
    type = FileMeshGenerator
    file = particle_mesh_v1.msh
  []
  [split]
    type = BreakMeshByBlockGenerator
    input = file
    block_pairs = 'coating matrix'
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
  [react_r]
  []
  [damage]
    order = CONSTANT
    family = MONOMIAL
  []
[]

[AuxKernels]
  [react_r]
    type = ParsedAux
    variable = react_r
    coupled_variables = 'react_x react_y react_z'
    expression = '(react_x*x + react_y*y + react_z*z) / ${Ro}'
    use_xyzt = true
    execute_on = timestep_end
  []
  [damage]
    type = MaterialRealAux
    variable = damage
    property = damage
    boundary = coating_matrix
  []
[]

[Physics/SolidMechanics/QuasiStatic]
  [all]
    strain = SMALL
    add_variables = true
    save_in = 'react_x react_y react_z'
    generate_output = 'vonmises_stress stress_xx'
  []
[]

[Physics/SolidMechanics/CohesiveZone]
  [czm]
    boundary = coating_matrix
    strain = SMALL
    generate_output = 'normal_jump tangent_jump normal_traction tangent_traction'
  []
[]

[Materials]
  [C_particle]
    type = ComputeIsotropicElasticityTensor
    block = particle
    youngs_modulus = 100000
    poissons_ratio = 0.25
  []
  [C_coating]
    type = ComputeIsotropicElasticityTensor
    block = coating
    youngs_modulus = 200000
    poissons_ratio = 0.25
  []
  [C_matrix]
    type = ComputeIsotropicElasticityTensor
    block = matrix
    youngs_modulus = 100000
    poissons_ratio = 0.25
  []
  [stress]
    type = ComputeLinearElasticStress
  []
  [czm]
    type = BiLinearMixedModeTraction
    boundary = coating_matrix
    penalty_stiffness = 2e7
    normal_strength = 10
    shear_strength = 10
    GI_c = 0.0005
    GII_c = 0.0005
    eta = 2.284
    viscosity = 0
    lag_displacement_jump = true
  []
[]

[Functions]
  [dt_schedule]   # small steps only while the interface debonds
    type = PiecewiseLinear
    x = '0     0.044  0.045  0.11   0.112  0.3'
    y = '0.005 0.005  5e-5   5e-5   0.002  0.002'
  []
  [U]
    type = PiecewiseLinear
    x = '0 1'
    y = '0 1e-3'
  []
  [ux]
    type = ParsedFunction
    expression = 'U * x / ${Ro}'
    symbol_names = U
    symbol_values = U
  []
  [uy]
    type = ParsedFunction
    expression = 'U * y / ${Ro}'
    symbol_names = U
    symbol_values = U
  []
  [uz]
    type = ParsedFunction
    expression = 'U * z / ${Ro}'
    symbol_names = U
    symbol_values = U
  []
[]

[BCs]
  [sym_x]
    type = DirichletBC
    boundary = sym_x
    variable = disp_x
    value = 0
  []
  [sym_y]
    type = DirichletBC
    boundary = sym_y
    variable = disp_y
    value = 0
  []
  [sym_z]
    type = DirichletBC
    boundary = sym_z
    variable = disp_z
    value = 0
  []
  [outer_x]
    type = FunctionDirichletBC
    boundary = outer
    variable = disp_x
    function = ux
    preset = true
  []
  [outer_y]
    type = FunctionDirichletBC
    boundary = outer
    variable = disp_y
    function = uy
    preset = true
  []
  [outer_z]
    type = FunctionDirichletBC
    boundary = outer
    variable = disp_z
    function = uz
    preset = true
  []
[]

[Postprocessors]
  [U_outer]
    type = FunctionValuePostprocessor
    function = U
  []
  [F_radial]          # total radial reaction on the outer octant surface, N
    type = NodalSum
    variable = react_r
    boundary = outer
  []
  [opening_avg]       # mean normal opening at r = 1.2, mm
    type = SideAverageValue
    variable = normal_jump
    boundary = coating_matrix
  []
  [traction_avg]
    type = SideAverageValue
    variable = normal_traction
    boundary = coating_matrix
  []
  [damage_avg]
    type = SideAverageValue
    variable = damage
    boundary = coating_matrix
  []
  [damage_max]
    type = ElementExtremeValue
    variable = damage
    block = coating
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
  nl_abs_tol = 1e-10
  nl_rel_tol = 1e-8
  nl_max_its = 25
  end_time = 0.3
  dtmin = 1e-7
  [TimeStepper]
    type = FunctionDT
    function = dt_schedule
  []
[]

[Outputs]
  csv = true
  exodus = true
[]
