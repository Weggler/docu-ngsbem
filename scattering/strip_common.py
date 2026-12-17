"""Strip dipoles for the notebook strip_dipoles.ipynb: a thin PEC strip of constant width, straight or bent to a
parabola, with a voltage gap across its middle (test case from the dissertation of A. Herschlein,
https://d-nb.info/1005487006/34).

Geometry: the centre line of the strip lies in the x-y plane and is parametrised by its arc length s, 0 <= s <= total
length; the strip extends over -width/2 <= z <= width/2. The gap is the line s = total / 2.
  * Strip("planar", width, length):          centre line y = 0, -length/2 <= x <= length/2
  * Strip("parabola", width, a=a, x_max=x):  centre line y = a x^2, -x_max <= x <= x_max

Meshes are structured quadrilateral meshes with the faces "arm_left" (s < total/2) and "arm_right", the rim edges
"physical_edge" and the gap edges "gap", as antenna_common.gap_load / input_impedance expect them.
"""

import ngsolve as ngs
import numpy as np
from netgen.csg import Pnt
from netgen.meshing import Element1D, Element2D, FaceDescriptor, MeshPoint
from netgen.meshing import Mesh as NetgenMesh


class Strip:
    def __init__(self, kind, width, length=None, a=None, x_max=None):
        if kind not in ("planar", "parabola"):
            raise ValueError("kind must be 'planar' or 'parabola'")
        self.kind, self.width, self.a, self.x_max = kind, width, a, x_max
        if kind == "planar":
            self.total = float(length)
        else:
            self.total = float(2 * self._arc(x_max))
            self._x_table = np.linspace(-x_max, x_max, 20001)
            self._s_table = self._arc(self._x_table) + self.total / 2

    def _arc(self, x):
        """Signed arc length of y = a x^2 from the apex to x."""
        u = 2 * self.a * np.asarray(x, float)
        return np.sign(u) * (np.abs(u) * np.sqrt(1 + u**2) + np.arcsinh(np.abs(u))) / (4 * self.a)

    def arc_length(self, x):
        """Arc length s (from the left end) of the centre line point with abscissa x."""
        x = np.asarray(x, float)
        return x + self.total / 2 if self.kind == "planar" else self._arc(x) + self.total / 2

    def point(self, s):
        """(x, y) of the centre line at the arc length s."""
        s = np.asarray(s, float)
        if self.kind == "planar":
            return s - self.total / 2, np.zeros_like(s)
        x = np.interp(s, self._s_table, self._x_table)
        return x, self.a * x**2

    def tangent(self, x):
        """Unit tangent (N, 3) of the centre line towards increasing s at the abscissas x."""
        x = np.asarray(x, float)
        slope = np.zeros_like(x) if self.kind == "planar" else 2 * self.a * x
        norm = np.sqrt(1 + slope**2)
        return np.stack([1 / norm, slope / norm, np.zeros_like(x)], axis=1)

    def mesh(self, cells_per_arm, cells_across=1):
        """Structured mesh of 2 * cells_per_arm x cells_across quadrilaterals, uniform in the arc length; on the
        parabola the elements are curved (second order geometry)."""
        n = 2 * cells_per_arm
        ngmesh = NetgenMesh(dim=3)
        s_nodes = np.linspace(0, self.total, n + 1)
        z_nodes = np.linspace(-self.width / 2, self.width / 2, cells_across + 1)
        # built in the (s, z) plane, mapped onto the strip at the end
        pid = {(i, j): ngmesh.Add(MeshPoint(Pnt(s_nodes[i], z_nodes[j], 0)))
               for i in range(n + 1) for j in range(cells_across + 1)}
        faces = [ngmesh.Add(FaceDescriptor(surfnr=k + 1, domin=1, domout=0, bc=k + 1)) for k in range(2)]
        ngmesh.SetBCName(0, "arm_left")
        ngmesh.SetBCName(1, "arm_right")
        for i in range(n):
            face = faces[0] if i < cells_per_arm else faces[1]
            for j in range(cells_across):
                ngmesh.Add(Element2D(face, [pid[i, j], pid[i + 1, j], pid[i + 1, j + 1], pid[i, j + 1]]))
        rim, gap = 1, 2
        for i in range(n):
            ngmesh.Add(Element1D([pid[i, 0], pid[i + 1, 0]], index=rim))
            ngmesh.Add(Element1D([pid[i, cells_across], pid[i + 1, cells_across]], index=rim))
        for j in range(cells_across):
            ngmesh.Add(Element1D([pid[0, j], pid[0, j + 1]], index=rim))
            ngmesh.Add(Element1D([pid[n, j], pid[n, j + 1]], index=rim))
            ngmesh.Add(Element1D([pid[cells_per_arm, j], pid[cells_per_arm, j + 1]], index=gap))
        ngmesh.SetCD2Name(rim, "physical_edge")
        ngmesh.SetCD2Name(gap, "gap")
        if self.kind == "parabola":
            ngmesh.SecondOrder()
        for p in ngmesh.Points():
            s, z, _ = p.p
            x, y = self.point(s)
            p[0], p[1], p[2] = float(x), float(y), z
        return ngs.Mesh(ngmesh)

    def centre_current(self, current, points_per_element=5):
        """Current along the centre line z = 0 of a mesh with one element across (or an odd number): returns
        (s, J_t), the arc lengths of the sample points (points_per_element per element, sorted) and the complex
        current density J . t [A/m] there, t = unit tangent towards increasing s."""
        mesh = current.space.mesh
        xi = (np.arange(points_per_element) + 0.5) / points_per_element
        best = None
        for along_first in (True, False):           # which reference coordinate runs along the strip
            ref = [(t, 0.5) if along_first else (0.5, t) for t in xi]
            rule = ngs.IntegrationRule(ref, [1.0] * len(ref))
            mips = mesh.MapToAllElements({ngs.ET.QUAD: rule}, ngs.BND)
            xyz = np.asarray(ngs.CF((ngs.x, ngs.y, ngs.z))(mips)).reshape(-1, 3)
            on_line = np.abs(xyz[:, 2]) < 1e-9
            if best is None or on_line.sum() > best[2].sum():
                best = (mips, xyz, on_line)
        mips, xyz, on_line = best
        values = np.asarray(current(mips)).reshape(-1, 3)[on_line]
        x = xyz[on_line, 0]
        s = self.arc_length(x)
        order = np.argsort(s)
        return s[order], np.einsum("ni,ni->n", values, self.tangent(x))[order]
