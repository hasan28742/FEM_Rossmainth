# particle_1d_v4.i : Example 2 verification, the coated particle as a 1D spherically symmetric
#                    problem (coord_type = RSPHERICAL): same materials, interface and loading as
#                    particle_v2.i, so its F-U curve must match the 3D octant (times 1/8 of 4 pi).
# Radial mesh: particle 0..1.0 (100 el), coating 1.0..1.2 (40 el), matrix 1.2..1.3572 (32 el).
# Output F_total = radial force on the full outer sphere (N); the 3D octant carries 1/8 of it.
# Changes: v2 removes the unused variable Ro (v1 stopped on it).
#          v3: viscosity 5e-3 -> 1e-3, dtmax = 1e-3, end_time 1 -> 0.3 (U up to 3e-4 mm; debonding
#          ends near 2e-4). v2 took ~4 steps through the softening and overshot the strength (18.9 MPa).
#          v4: same solver settings as particle_v4.i (lagged jump, viscosity 0, FunctionDT).

[Mesh]
  [gen]
    type = CartesianMeshGenerator
    dim = 1
    dx = '1.0 0.2 0.1572'
    ix = '100 40 32'
    subdomain_id = '1 2 3'
  []
  [names]
    type = RenameBlockGenerator
    input = gen
    old_block = '1 2 3'
    new_block = 'particle coating matrix'
  []
  [split]
    type = BreakMeshByBlockGenerator
    input = names
    block_pairs = 'coating matrix'
  []
  coord_type = RSPHERICAL
[]

[GlobalParams]
  displacements = 'disp_x'
[]

[AuxVariables]
  [react_x]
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
    boundary = coating_matrix
  []
[]

[Physics/SolidMechanics/QuasiStatic]
  [all]
    strain = SMALL
    add_variables = true
    save_in = 'react_x'
  []
[]

[Physics/SolidMechanics/CohesiveZone]
  [czm]
    boundary = coating_matrix
    strain = SMALL
    generate_output = 'normal_jump normal_traction'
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
  [dt_schedule]
    type = PiecewiseLinear
    x = '0     0.044  0.045  0.11   0.112  0.3'
    y = '0.005 0.005  5e-5   5e-5   0.002  0.002'
  []
  [U]
    type = PiecewiseLinear
    x = '0 1'
    y = '0 1e-3'
  []
[]

[BCs]
  [center]
    type = DirichletBC
    boundary = left
    variable = disp_x
    value = 0
  []
  [outer]
    type = FunctionDirichletBC
    boundary = right
    variable = disp_x
    function = U
    preset = true
  []
[]

[Postprocessors]
  [U_outer]
    type = FunctionValuePostprocessor
    function = U
  []
  [F_total]          # residual at the outer node already includes the 4 pi r^2 weight
    type = NodalSum
    variable = react_x
    boundary = right
  []
  [opening]
    type = SideAverageValue
    variable = normal_jump
    boundary = coating_matrix
  []
  [traction]
    type = SideAverageValue
    variable = normal_traction
    boundary = coating_matrix
  []
  [damage]
    type = SideAverageValue
    variable = damage
    boundary = coating_matrix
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
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  line_search = none
  nl_abs_tol = 1e-12
  nl_rel_tol = 1e-9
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
[]
