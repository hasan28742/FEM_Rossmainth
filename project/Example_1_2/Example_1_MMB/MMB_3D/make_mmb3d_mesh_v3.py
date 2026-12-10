"""
make_mmb3d_mesh_v3.py
Purpose : 3D structured hex mesh of Paulino's MMB specimen, half width (z = 0 .. 12.7 mm, symmetry
          plane at z = 12.7 mm = mid width), for MOOSE (Example 1, 3D trial).
Tool    : gmsh Python API (conda env `meshtools`), geo kernel, transfinite + extrusion.
Inputs  : none.
Outputs : mmb3d_mesh_v3.msh (gmsh 2.2; volumes lower_arm, upper_arm; surface sym_z at z = 12.7).
Mesh    : x split at 51 (mid load), 68.3 (crack tip), 102 (end load and support), element length about
          DX along x; NY elements per arm graded to the interface; NZ across the half width.
          The pre-crack faces (x > 68.3) are separate surfaces, so they are already disconnected.
Changes : v3 splits x at 51, 68.3, 102 so the lever and support points are nodes for any DX
          (v2: dx = 0.25 mm missed x = 51 and 102). v2 set constraints on the geo kernel before the
          extrusion (v1 lost them and gave prisms).
"""
import gmsh

H, ZH = 1.56, 12.7
XS = [0.0, 51.0, 68.3, 102.0, 103.0]      # x breakpoints; crack faces separate for x > X_TIP
X_TIP = 68.3
DX, NY, PROG, NZ = 0.25, 6, 1.15, 6

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.add("mmb3d")
geo = gmsh.model.geo
gm = geo.mesh

bot = [geo.addPoint(x, -H, 0) for x in XS]
top = [geo.addPoint(x, H, 0) for x in XS]
mid_lo, mid_up = [], []          # interface points seen from the lower / upper arm
for x in XS:
    a = geo.addPoint(x, 0, 0)
    mid_lo.append(a)
    mid_up.append(a if x <= X_TIP else geo.addPoint(x, 0, 0))

lower, upper = [], []
for i in range(len(XS) - 1):
    n = max(1, round((XS[i + 1] - XS[i]) / DX))
    hb = geo.addLine(bot[i], bot[i + 1])
    hl = geo.addLine(mid_lo[i], mid_lo[i + 1])
    hu = hl if XS[i + 1] <= X_TIP else geo.addLine(mid_up[i], mid_up[i + 1])
    ht = geo.addLine(top[i], top[i + 1])
    for c in {hb, hl, hu, ht}:
        gm.setTransfiniteCurve(c, n + 1)
    lower.append((i, hb, hl))
    upper.append((i, hu, ht))

vl = [geo.addLine(bot[i], mid_lo[i]) for i in range(len(XS))]
vu = [geo.addLine(mid_up[i], top[i]) for i in range(len(XS))]
for c in vl:
    gm.setTransfiniteCurve(c, NY + 1, "Progression", -PROG)
for c in vu:
    gm.setTransfiniteCurve(c, NY + 1, "Progression", PROG)

surf_lo, surf_up = [], []
for i, hb, hl in lower:
    s = geo.addPlaneSurface([geo.addCurveLoop([hb, vl[i + 1], -hl, -vl[i]])])
    surf_lo.append(s)
for i, hu, ht in upper:
    s = geo.addPlaneSurface([geo.addCurveLoop([hu, vu[i + 1], -ht, -vu[i]])])
    surf_up.append(s)
for s in surf_lo + surf_up:
    gm.setTransfiniteSurface(s)
    gm.setRecombine(2, s)

ext = geo.extrude([(2, s) for s in surf_lo + surf_up], 0, 0, ZH, numElements=[NZ], recombine=True)
geo.synchronize()
vols = [e[1] for e in ext if e[0] == 3]
tops = [ext[i - 1][1] for i, e in enumerate(ext) if e[0] == 3]
nl = len(surf_lo)
gmsh.model.addPhysicalGroup(3, vols[:nl], 1, name="lower_arm")
gmsh.model.addPhysicalGroup(3, vols[nl:], 2, name="upper_arm")
gmsh.model.addPhysicalGroup(2, tops, 11, name="sym_z")

gmsh.model.mesh.generate(3)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write("mmb3d_mesh_v3.msh")
et, tg, _ = gmsh.model.mesh.getElements(3)
print("3D elements", [gmsh.model.mesh.getElementProperties(t)[0] for t in et], [len(t) for t in tg],
      "nodes", len(gmsh.model.mesh.getNodes()[0]))
gmsh.finalize()
