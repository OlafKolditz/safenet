"""
2D plane-strain mesh of the GREAT cell sample with a static fracture, Scenario II (no sheath),
for THM3a (full fracture) and THM3b (half fracture), GREAT Cell Modelling Specification v3.

Geometry (spec v3, Table "Geometry and conventions")
  - rock disc r <= 0.1 m, MaterialIDs 0 (no sheath in Scenario II)
  - fracture zone, MaterialIDs 1: rectangle of width A_FRAC (equivalent continuum of the fracture)
      THM3a: x in (-0.094, 0.094), |y| <= A_FRAC/2      (full fracture, length 0.188 m)
      THM3b: x in (0, 0.04),       |y| <= A_FRAC/2      (half fracture, length 0.04 m)
  - probe circle r = 0.065 m, centre node (0,0) = injection point (inside the fracture zone)
  - 16 PEE arcs (18 deg) and 16 DSS arcs (4.5 deg), PEE i centred at -(i-1)*22.5 deg, PEE ia opposite
  - rigid-body points P_bottom = (0, -0.09894) (ux = uy = 0), P_left = (-0.09894, 0) (uy = 0)
  - fracture tips: points at the ends of the fracture line y = 0 (output)

Output (VTU with bulk_node_ids / bulk_element_ids): domain.vtu, PEE_1..8.vtu, DSS_1..8.vtu,
  outer_boundary.vtu, probe_circle.vtu, fracture_line.vtu (y = 0 inside the zone), center.vtu,
  fix_bottom.vtu, fix_left.vtu

Usage: python make_great_cell_mesh_frac.py --case THM3a|THM3b [--a 0.001] [--lc 0.006]
       [--lc_frac 0.001] [--lc_bnd 0.002] [--lc_center 0.0005] [--out .]
"""
import argparse
import os

import gmsh
import meshio
import numpy as np

R_OUT, R_PROBE, R_FIX, DTH = 0.100, 0.065, 0.09894, 22.5
FRAC = {"THM3a": (-0.094, 0.094), "THM3b": (0.0, 0.04)}


def segment_angles(w_pee):
    hw = 0.5 * w_pee
    arcs = []
    for k in range(16):
        i = (-k) % 16
        c = k * DTH
        arcs.append((f"PEE_{i % 8 + 1}", c - hw, c + hw))
        j = (i - 1) % 16
        arcs.append((f"DSS_{j % 8 + 1}", c + hw, c + DTH - hw))
    return arcs


def build(case, a, lc, lc_frac, lc_bnd, lc_center, w_pee, outdir):
    x0, x1 = FRAC[case]
    arcs = segment_angles(w_pee)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(f"great_cell_{case}")
    o = gmsh.model.occ
    # outer boundary built from arcs so that PEE/DSS ends are nodes
    pc = o.addPoint(0, 0, 0)
    angs = [ar[1] for ar in arcs]
    pts = [o.addPoint(R_OUT * np.cos(np.radians(t)), R_OUT * np.sin(np.radians(t)), 0) for t in angs]
    c_out = [o.addCircleArc(pts[n], pc, pts[(n + 1) % len(pts)]) for n in range(len(pts))]
    disc = o.addPlaneSurface([o.addCurveLoop(c_out)])
    rect = o.addRectangle(x0, -a / 2, 0, x1 - x0, a)
    probe = o.addCircle(0, 0, 0, R_PROBE)
    fline = o.addLine(o.addPoint(x0, 0, 0), o.addPoint(x1, 0, 0))
    p_bot = o.addPoint(0, -R_FIX, 0)
    p_left = o.addPoint(-R_FIX, 0, 0)
    p_c = o.addPoint(0, 0, 0)
    out, omap = o.fragment([(2, disc)], [(2, rect), (1, probe), (1, fline), (0, p_bot), (0, p_left), (0, p_c)])
    o.synchronize()

    # classify entities
    surf = [e[1] for e in gmsh.model.getEntities(2)]

    def com(dim, tag):
        return np.array(gmsh.model.occ.getCenterOfMass(dim, tag))

    # zone surfaces: centre of mass inside the rectangle
    zone = []
    for s in surf:
        c = com(2, s)
        bb = gmsh.model.getBoundingBox(2, s)
        if (bb[4] - bb[1]) < 1.5 * a and abs(c[1]) < a / 2 and x0 < c[0] < x1:
            zone.append(s)
    rock = [s for s in surf if s not in zone]
    curves = [e[1] for e in gmsh.model.getEntities(1)]

    def on_circle(tag, R):
        bb = gmsh.model.getBoundingBox(1, tag)
        xs = np.linspace(0, 1, 5)
        pr = gmsh.model.getParametrizationBounds(1, tag)
        uu = pr[0][0] + xs * (pr[1][0] - pr[0][0])
        p = np.array(gmsh.model.getValue(1, tag, uu)).reshape(-1, 3)
        return np.allclose(np.hypot(p[:, 0], p[:, 1]), R, atol=1e-9)

    def on_fline(tag):
        pr = gmsh.model.getParametrizationBounds(1, tag)
        uu = pr[0][0] + np.linspace(0, 1, 5) * (pr[1][0] - pr[0][0])
        p = np.array(gmsh.model.getValue(1, tag, uu)).reshape(-1, 3)
        return np.allclose(p[:, 1], 0, atol=1e-12) and p[:, 0].min() >= x0 - 1e-12 and p[:, 0].max() <= x1 + 1e-12

    c_outer = [c for c in curves if on_circle(c, R_OUT)]
    c_probe = [c for c in curves if on_circle(c, R_PROBE)]
    c_fline = [c for c in curves if on_fline(c)]

    # PEE/DSS assignment of outer curves by mid-angle
    def mid_angle(tag):
        pr = gmsh.model.getParametrizationBounds(1, tag)
        p = gmsh.model.getValue(1, tag, [0.5 * (pr[0][0] + pr[1][0])])
        return np.degrees(np.arctan2(p[1], p[0])) % 360

    groups = {}
    for c in c_outer:
        m = mid_angle(c)
        for name, s, e in arcs:
            if (m - s) % 360 < (e - s) % 360 + 1e-9:
                groups.setdefault(name, []).append(c)
                break
    assert sum(len(v) for v in groups.values()) == len(c_outer)

    def point_at(x, y):
        for d, t in gmsh.model.getEntities(0):
            p = gmsh.model.getValue(0, t, [])
            if abs(p[0] - x) < 1e-10 and abs(p[1] - y) < 1e-10:
                return t
        raise RuntimeError((x, y))

    t_c, t_b, t_l = point_at(0, 0), point_at(0, -R_FIX), point_at(-R_FIX, 0)

    f = gmsh.model.mesh.field
    fz = f.add("Box")
    f.setNumber(fz, "VIn", lc_frac); f.setNumber(fz, "VOut", lc)
    f.setNumber(fz, "XMin", x0); f.setNumber(fz, "XMax", x1)
    f.setNumber(fz, "YMin", -a / 2); f.setNumber(fz, "YMax", a / 2)
    f.setNumber(fz, "Thickness", 0.012)
    fd = f.add("Distance"); f.setNumbers(fd, "CurvesList", c_outer)
    ft = f.add("Threshold"); f.setNumber(ft, "InField", fd)
    f.setNumber(ft, "SizeMin", lc_bnd); f.setNumber(ft, "SizeMax", lc)
    f.setNumber(ft, "DistMin", 0.003); f.setNumber(ft, "DistMax", 0.01)
    fc = f.add("Distance"); f.setNumbers(fc, "PointsList", [t_c])
    ftc = f.add("Threshold"); f.setNumber(ftc, "InField", fc)
    f.setNumber(ftc, "SizeMin", lc_center); f.setNumber(ftc, "SizeMax", lc)
    f.setNumber(ftc, "DistMin", 0.002); f.setNumber(ftc, "DistMax", 0.03)
    fm = f.add("Min"); f.setNumbers(fm, "FieldsList", [fz, ft, ftc])
    f.setAsBackgroundMesh(fm)
    for opt in ("Mesh.MeshSizeExtendFromBoundary", "Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature"):
        gmsh.option.setNumber(opt, 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)

    gmsh.model.addPhysicalGroup(2, rock, 1, "rock")
    gmsh.model.addPhysicalGroup(2, zone, 2, "fracture_zone")
    names = sorted(groups)
    for n, name in enumerate(names):
        gmsh.model.addPhysicalGroup(1, groups[name], 10 + n, name)
    gmsh.model.addPhysicalGroup(1, c_probe, 3, "probe_circle")
    gmsh.model.addPhysicalGroup(1, c_fline, 8, "fracture_line")
    gmsh.model.addPhysicalGroup(0, [t_c], 4, "center")
    gmsh.model.addPhysicalGroup(0, [t_b], 5, "fix_bottom")
    gmsh.model.addPhysicalGroup(0, [t_l], 6, "fix_left")
    gmsh.model.mesh.generate(2)
    gmsh.model.mesh.optimize("Laplace2D")
    gmsh.model.mesh.setOrder(2)
    gmsh.model.mesh.removeDuplicateNodes()
    gmsh.model.mesh.renumberNodes()
    gmsh.model.mesh.renumberElements()
    gmsh.write(os.path.join(outdir, f"great_cell_{case}.msh"))

    tags, xyz, _ = gmsh.model.mesh.getNodes()
    xyz = xyz.reshape(-1, 3)
    od = np.argsort(tags); tags, xyz = tags[od], xyz[od]
    xyz[:, 2] = 0.0
    t2i = np.full(int(tags.max()) + 1, -1, dtype=np.int64)
    t2i[tags.astype(np.int64)] = np.arange(len(tags))

    def elems(dim, phys):
        conn = []
        for ent in gmsh.model.getEntitiesForPhysicalGroup(dim, phys):
            types, _, ntags = gmsh.model.mesh.getElements(dim, ent)
            for et, nt in zip(types, ntags):
                nn = gmsh.model.mesh.getElementProperties(et)[3]
                conn.append(t2i[nt.astype(np.int64)].reshape(-1, nn))
        return np.vstack(conn)

    def node(phys):
        return int(t2i[gmsh.model.mesh.getNodesForPhysicalGroup(0, phys)[0][0]])

    tri_rock, tri_zone = elems(2, 1), elems(2, 2)
    segs = {name: elems(1, 10 + n) for n, name in enumerate(names)}
    seg_probe, seg_fl = elems(1, 3), elems(1, 8)
    n_c, n_b, n_l = node(4), node(5), node(6)
    gmsh.finalize()

    tri = np.vstack([tri_rock, tri_zone])
    mat = np.r_[np.zeros(len(tri_rock)), np.ones(len(tri_zone))].astype(np.int32)
    p = xyz[tri]
    area2 = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1])
    tri[area2 < 0] = tri[area2 < 0][:, [0, 2, 1, 5, 4, 3]]
    meshio.write(os.path.join(outdir, "domain.vtu"),
                 meshio.Mesh(xyz, [("triangle6", tri)], cell_data={"MaterialIDs": [mat]}), binary=True)
    edge2tri = {}
    for e, t in enumerate(tri):
        for i0, i1 in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            edge2tri.setdefault(frozenset((i0, i1)), e)

    def write_sub(name, cells, celltype, bulk_eids=None):
        used = np.unique(cells)
        loc = {gid: i for i, gid in enumerate(used)}
        lc_ = np.vectorize(loc.get)(cells)
        cd = {} if bulk_eids is None else {"bulk_element_ids": [np.asarray(bulk_eids, np.uint64)]}
        meshio.write(os.path.join(outdir, name), meshio.Mesh(xyz[used], [(celltype, lc_)],
                     point_data={"bulk_node_ids": used.astype(np.uint64)}, cell_data=cd), binary=True)

    def seg_ids(s):
        return [edge2tri[frozenset(x[:2])] for x in s]

    for name, s in segs.items():
        write_sub(f"{name}.vtu", s, "line3", seg_ids(s))
    allseg = np.vstack(list(segs.values()))
    write_sub("outer_boundary.vtu", allseg, "line3", seg_ids(allseg))
    write_sub("probe_circle.vtu", seg_probe, "line3", seg_ids(seg_probe))
    write_sub("fracture_line.vtu", seg_fl, "line3", seg_ids(seg_fl))
    for fname, n in (("center.vtu", n_c), ("fix_bottom.vtu", n_b), ("fix_left.vtu", n_l)):
        write_sub(fname, np.array([[n]]), "vertex")
    A = 0.5 * np.abs(area2)
    print(f"{case}: nodes {len(xyz)}, triangles {len(tri)} (zone {len(tri_zone)}), area {A.sum():.6e} "
          f"(disc {np.pi * R_OUT**2:.6e}), zone area {A[mat == 1].sum():.4e} (nominal {(x1 - x0) * a:.4e}), "
          f"probe segments {len(seg_probe)}, fracture-line segments {len(seg_fl)}, centre {xyz[n_c]}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True, choices=list(FRAC))
    ap.add_argument("--a", type=float, default=0.001, help="width of the fracture zone [m]")
    ap.add_argument("--lc", type=float, default=0.006)
    ap.add_argument("--lc_frac", type=float, default=0.001)
    ap.add_argument("--lc_bnd", type=float, default=0.002)
    ap.add_argument("--lc_center", type=float, default=0.0005)
    ap.add_argument("--w_pee", type=float, default=18.0)
    ap.add_argument("--out", default=".")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    build(a.case, a.a, a.lc, a.lc_frac, a.lc_bnd, a.lc_center, a.w_pee, a.out)
