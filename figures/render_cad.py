"""Render the station from its CAD files (needs cadquery-ocp, numpy, matplotlib).

    python3 tools/model/render_cad.py /path/to/cad  src/assets/model

Writes station-cad.png: the station with its roof, with the roof see-through, and without it.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from OCP.STEPControl import STEPControl_Reader
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE
from OCP.TopoDS import TopoDS
from OCP.BRep import BRep_Tool
from OCP.TopLoc import TopLoc_Location
from OCP.BRepBndLib import BRepBndLib
from OCP.Bnd import Bnd_Box

def load(path):
    r = STEPControl_Reader(); r.ReadFile(path); r.TransferRoots(); shape = r.OneShape()
    BRepMesh_IncrementalMesh(shape, 0.3, False, 0.3, True)
    tris = []
    ex = TopExp_Explorer(shape, TopAbs_FACE)
    while ex.More():
        face = TopoDS.Face(ex.Current()); loc = TopLoc_Location()
        tri = BRep_Tool.Triangulation_s(face, loc)
        if tri is not None:
            tr = loc.Transformation()
            pts = []
            for i in range(1, tri.NbNodes() + 1):
                p = tri.Node(i).Transformed(tr); pts.append((p.X(), p.Y(), p.Z()))
            rev = face.Orientation().value == 1
            for i in range(1, tri.NbTriangles() + 1):
                a, b, c = tri.Triangle(i).Get()
                t = [pts[a - 1], pts[b - 1], pts[c - 1]]
                tris.append(t[::-1] if rev else t)
        ex.Next()
    box = Bnd_Box(); BRepBndLib.Add_s(shape, box)
    return np.array(tris)[:, :, [0, 2, 1]], (box.CornerMin().X(), box.CornerMin().Y(), box.CornerMin().Z(), box.CornerMax().X(), box.CornerMax().Y(), box.CornerMax().Z())

def draw(ax, parts, elev, azim, light=(0.4, -0.5, 0.8)):
    L = np.array(light) / np.linalg.norm(light)
    lo = np.min([p[0].reshape(-1, 3).min(0) for p in parts], 0); hi = np.max([p[0].reshape(-1, 3).max(0) for p in parts], 0)
    for tris, color, alpha in parts:
        n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]); n /= (np.linalg.norm(n, axis=1, keepdims=True) + 1e-12)
        shade = 0.45 + 0.55 * np.clip(np.abs(n @ L), 0, 1)
        base = np.array(matplotlib.colors.to_rgb(color))
        ax.add_collection3d(Poly3DCollection(tris, facecolors=[tuple(base * s) + (alpha,) for s in shade], linewidths=0))
    c = (lo + hi) / 2; r = (hi - lo).max() / 2
    ax.set_xlim(c[0] - r, c[0] + r); ax.set_ylim(c[1] - r, c[1] + r); ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_box_aspect((1, 1, 1)); ax.view_init(elev, azim); ax.set_axis_off()

cad, out = sys.argv[1], sys.argv[2]
station, sb = load(f"{cad}/iGEM_Sugar_Trap.step")
roof, rb = load(f"{cad}/iGEM_Trap_Roof.step")
print("station", station.shape, sb); print("roof", roof.shape, rb)
fig = plt.figure(figsize=(12, 4.6))
views = [("Station with its roof", [(station, "#7fae9a", 1), (roof, "#1d715f", 1)], 20, -55),
         ("Roof made see-through", [(station, "#7fae9a", 1), (roof, "#1d715f", 0.18)], 20, -55),
         ("Station without the roof", [(station, "#7fae9a", 1)], 20, -55)]
for i, (title, parts, el, az) in enumerate(views):
    ax = fig.add_subplot(1, 3, i + 1, projection="3d"); draw(ax, parts, el, az); ax.set_title(title)
fig.tight_layout(); fig.savefig(f"{out}/station-cad.png", dpi=150, bbox_inches="tight", facecolor="white")
