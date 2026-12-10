"""
make_particle_mesh_v1.py
Purpose : structured hex mesh (cubed-sphere layout, as in Paulino's coated-particle example) of one
          octant (x, y, z >= 0) of a particle (r <= 1.0), coating (1.0..1.2) and matrix (1.2..1.3572 mm).
Tool    : gmsh Python API, built-in geometry kernel, transfinite volumes (conda env `meshtools`).
Inputs  : none (radii from Paulino_Reference/sphere_outer_1000um_gf0_5/Sphere_Outer_1000um_Gf0_5.inp).
Outputs : particle_mesh_v1.msh (gmsh 2.2 ASCII).
          Volumes : particle, coating, matrix.
          Surfaces: sym_x, sym_y, sym_z (symmetry planes), outer (r = 1.3572).
Layout  : core cube [0, A]^3 plus three hex blocks to the particle surface; each spherical shell
          split into three quad patches meeting at the (1,1,1) direction.
Changes : first version.
"""
import math
import gmsh

R = [1.0, 1.2, 1.3572]   # particle, coating/matrix interface, outer
A = 0.45                 # core cube size
NT = 16                  # elements along each patch edge (and cube edge)
NR = [8, 4, 4]           # radial elements: core->particle, coating, matrix

s2, s3 = 1 / math.sqrt(2), 1 / math.sqrt(3)
DIRS = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1),
        "xy": (s2, s2, 0), "yz": (0, s2, s2), "xz": (s2, 0, s2), "xyz": (s3, s3, s3)}
CUBE = {"x": (A, 0, 0), "y": (0, A, 0), "z": (0, 0, A),
        "xy": (A, A, 0), "yz": (0, A, A), "xz": (A, 0, A), "xyz": (A, A, A)}
PATCHES = {"X": ["x", "xy", "xyz", "xz"], "Y": ["y", "yz", "xyz", "xy"], "Z": ["z", "xz", "xyz", "yz"]}
SYM_PLANE = {frozenset(("y", "yz")): "sym_x", frozenset(("yz", "z")): "sym_x",
             frozenset(("z", "xz")): "sym_y", frozenset(("xz", "x")): "sym_y",
             frozenset(("x", "xy")): "sym_z", frozenset(("xy", "y")): "sym_z"}

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.add("coated_particle_octant")
geo = gmsh.model.geo
O = geo.addPoint(0, 0, 0)

# points per level: level 0 = cube, levels 1..3 = spheres
pts = [{k: geo.addPoint(*v) for k, v in CUBE.items()}]
for r in R:
    pts.append({k: geo.addPoint(*(r * c for c in d)) for k, d in DIRS.items()})

edges = sorted({tuple(sorted((p[i], p[(i + 1) % 4]))) for p in PATCHES.values() for i in range(4)})
tang = {}   # (level, edge) -> curve tag, oriented from edge[0] to edge[1]
for lev in range(4):
    for e in edges:
        a, b = pts[lev][e[0]], pts[lev][e[1]]
        tang[(lev, e)] = geo.addLine(a, b) if lev == 0 else geo.addCircleArc(a, O, b)
rad = {}    # (level, key) -> line from level to level+1
for lev in range(3):
    for k in DIRS:
        rad[(lev, k)] = geo.addLine(pts[lev][k], pts[lev + 1][k])

def tcurve(lev, a, b):
    e = tuple(sorted((a, b)))
    return tang[(lev, e)] if e == (a, b) else -tang[(lev, e)]

# patch surfaces at every level (cube faces planar, sphere patches spherical)
patch_srf = {}
for lev in range(4):
    for name, c in PATCHES.items():
        loop = geo.addCurveLoop([tcurve(lev, c[i], c[(i + 1) % 4]) for i in range(4)])
        patch_srf[(lev, name)] = geo.addPlaneSurface([loop]) if lev == 0 else geo.addSurfaceFilling([loop], sphereCenterTag=O)

# radial side surfaces (all planar), shared between neighboring patches
side_srf, sym_groups = {}, {"sym_x": [], "sym_y": [], "sym_z": []}
for lev in range(3):
    for e in edges:
        a, b = e
        loop = geo.addCurveLoop([tcurve(lev, a, b), rad[(lev, b)], -tcurve(lev + 1, a, b), -rad[(lev, a)]])
        side_srf[(lev, e)] = geo.addPlaneSurface([loop])
        if frozenset(e) in SYM_PLANE:
            sym_groups[SYM_PLANE[frozenset(e)]].append(side_srf[(lev, e)])

# core cube: three symmetry faces through the origin
lo = {k: geo.addLine(O, pts[0][k]) for k in ("x", "y", "z")}
def cube_face(k1, k12, k2):   # O -> k1 -> k12 -> k2 -> O
    loop = geo.addCurveLoop([lo[k1], tcurve(0, k1, k12), tcurve(0, k12, k2), -lo[k2]])
    return geo.addPlaneSurface([loop])
cz, cx, cy = cube_face("x", "xy", "y"), cube_face("y", "yz", "z"), cube_face("z", "xz", "x")
sym_groups["sym_z"].append(cz); sym_groups["sym_x"].append(cx); sym_groups["sym_y"].append(cy)

vol = {"particle": [], "coating": [], "matrix": []}
cube = geo.addVolume([geo.addSurfaceLoop([cx, cy, cz] + [patch_srf[(0, n)] for n in PATCHES])])
vol["particle"].append(cube)
layer_name = ["particle", "coating", "matrix"]
for lev in range(3):
    for name, c in PATCHES.items():
        sides = [side_srf[(lev, tuple(sorted((c[i], c[(i + 1) % 4]))))] for i in range(4)]
        sl = geo.addSurfaceLoop([patch_srf[(lev, name)], patch_srf[(lev + 1, name)]] + sides)
        vol[layer_name[lev]].append(geo.addVolume([sl]))
geo.synchronize()

mesh = gmsh.model.mesh
for t in list(tang.values()) + list(lo.values()):
    mesh.setTransfiniteCurve(t, NT + 1)
for (lev, k), t in rad.items():
    mesh.setTransfiniteCurve(t, NR[lev] + 1)
for _, s in gmsh.model.getEntities(2):
    mesh.setTransfiniteSurface(s)
    mesh.setRecombine(2, s)
for _, v in gmsh.model.getEntities(3):
    mesh.setTransfiniteVolume(v)

for i, (name, vs) in enumerate(vol.items(), start=1):
    gmsh.model.addPhysicalGroup(3, vs, i, name=name)
for i, (name, ss) in enumerate(sym_groups.items(), start=11):
    gmsh.model.addPhysicalGroup(2, ss, i, name=name)
gmsh.model.addPhysicalGroup(2, [patch_srf[(3, n)] for n in PATCHES], 14, name="outer")

mesh.generate(3)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.option.setNumber("Mesh.SaveAll", 0)
gmsh.write("particle_mesh_v1.msh")
etypes, etags, _ = mesh.getElements(3)
print("element types", [gmsh.model.mesh.getElementProperties(t)[0] for t in etypes],
      "counts", [len(t) for t in etags], "nodes", len(mesh.getNodes()[0]))
gmsh.finalize()
