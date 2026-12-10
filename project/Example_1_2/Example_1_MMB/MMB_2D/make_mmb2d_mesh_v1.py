"""
make_mmb2d_mesh_v1.py
Purpose : 2D structured quad mesh of Paulino's MMB specimen for MOOSE (Example 1, trial).
Tool    : gmsh Python API (conda env `meshtools`).
Inputs  : none (geometry from Paulino_Reference/mmb_test_20_mmb/MMB_test_20_mmb.inp).
Outputs : mmb2d_mesh_v1.msh (gmsh 2.2 ASCII; physical surfaces lower_arm, upper_arm).
Geometry: x 0..103 mm, lower arm y -1.56..0, upper arm y 0..1.56.
          Bonded interface x 0..68.3 (shared nodes); pre-crack x 68.3..103 (separate
          curves, so the crack faces are already disconnected).
Mesh    : dx = 0.1 mm (683 + 347 elements along x, as in Paulino's input);
          12 elements per arm, graded from 0.1 mm at the interface.
Changes : first version.
"""
import gmsh

H = 1.56          # arm thickness (mm)
X_TIP = 68.3      # crack tip (bonded length)
X_END = 103.0     # specimen end
N_BOND, N_CRACK = 683, 347   # dx = 0.1 mm
NY, PROG = 12, 1.05          # elements per arm, growth away from the interface

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.add("mmb2d")
geo = gmsh.model.geo
p = lambda x, y: geo.addPoint(x, y, 0)

# points
A0, A1, A2 = p(0, -H), p(X_TIP, -H), p(X_END, -H)          # bottom
B0, B1 = p(0, 0), p(X_TIP, 0)                                # interface (shared)
B2L, B2U = p(X_END, 0), p(X_END, 0)                          # crack mouth, lower / upper
C0, C1, C2 = p(0, H), p(X_TIP, H), p(X_END, H)               # top

ln = geo.addLine
# horizontal lines
bot1, bot2 = ln(A0, A1), ln(A1, A2)
int1 = ln(B0, B1)                       # bonded interface
crL, crU = ln(B1, B2L), ln(B1, B2U)     # crack faces (separate)
top1, top2 = ln(C0, C1), ln(C1, C2)
# vertical lines
vL0, vL1, vL2 = ln(A0, B0), ln(A1, B1), ln(A2, B2L)   # lower arm
vU0, vU1, vU2 = ln(B0, C0), ln(B1, C1), ln(B2U, C2)   # upper arm

def quad(c1, c2, c3, c4):
    loop = geo.addCurveLoop([c1, c2, c3, c4])
    return geo.addPlaneSurface([loop])

sL1 = quad(bot1, vL1, -int1, -vL0)
sL2 = quad(bot2, vL2, -crL, -vL1)
sU1 = quad(int1, vU1, -top1, -vU0)
sU2 = quad(crU, vU2, -top2, -vU1)
geo.synchronize()

mesh = gmsh.model.mesh
for c in (bot1, int1, top1):
    mesh.setTransfiniteCurve(c, N_BOND + 1)
for c in (bot2, crL, crU, top2):
    mesh.setTransfiniteCurve(c, N_CRACK + 1)
# vertical: fine at the interface. Lower-arm lines run bottom -> interface,
# upper-arm lines run interface -> top, so the progressions are mirrored.
for c in (vL0, vL1, vL2):
    mesh.setTransfiniteCurve(c, NY + 1, "Progression", -PROG)
for c in (vU0, vU1, vU2):
    mesh.setTransfiniteCurve(c, NY + 1, "Progression", PROG)
for s in (sL1, sL2, sU1, sU2):
    mesh.setTransfiniteSurface(s)
    mesh.setRecombine(2, s)

gmsh.model.addPhysicalGroup(2, [sL1, sL2], 1, name="lower_arm")
gmsh.model.addPhysicalGroup(2, [sU1, sU2], 2, name="upper_arm")

mesh.generate(2)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write("mmb2d_mesh_v1.msh")

types, tags, _ = mesh.getElements(2)
n_nodes = len(mesh.getNodes()[0])
print(f"wrote mmb2d_mesh_v1.msh: {sum(len(t) for t in tags)} quads, {n_nodes} nodes")
gmsh.finalize()
