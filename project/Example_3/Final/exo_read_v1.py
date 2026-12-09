"""
exo_read_v1.py
Purpose : read a MOOSE Exodus file (netCDF classic) without extra packages:
          node coordinates, element blocks, nodal and elemental variables, times.
Tool    : Python + scipy.io.netcdf_file
Inputs  : a .e file
Outputs : python objects (no files)
Change  : first version
"""
import numpy as np
from scipy.io import netcdf_file


def _names(var):
    return ["".join(c.decode() for c in row if c != b"").strip() for row in var[:]]


class Exodus:
    def __init__(self, path):
        self.f = netcdf_file(path, "r", mmap=False)
        v = self.f.variables
        self.time = np.array(v["time_whole"][:])
        self.x = np.array(v["coordx"][:])
        self.y = np.array(v["coordy"][:])
        self.block_names = _names(v["eb_names"]) if "eb_names" in v else []
        nblk = len([k for k in v if k.startswith("connect")])
        self.connect = [np.array(v[f"connect{i + 1}"][:]) - 1 for i in range(nblk)]
        self.nod_names = _names(v["name_nod_var"]) if "name_nod_var" in v else []
        self.elem_names = _names(v["name_elem_var"]) if "name_elem_var" in v else []
        self.glo_names = _names(v["name_glo_var"]) if "name_glo_var" in v else []

    def nodal(self, name, step):
        i = self.nod_names.index(name)
        return np.array(self.f.variables[f"vals_nod_var{i + 1}"][step])

    def elemental(self, name, step, block):
        """Values of an elemental variable on block index `block` (0-based)."""
        i = self.elem_names.index(name)
        key = f"vals_elem_var{i + 1}eb{block + 1}"
        if key not in self.f.variables:
            return np.full(len(self.connect[block]), np.nan)
        return np.array(self.f.variables[key][step])


if __name__ == "__main__":
    import sys
    e = Exodus(sys.argv[1])
    print("steps", len(e.time), "t_end", e.time[-1])
    print("blocks", e.block_names, [c.shape for c in e.connect])
    print("nodal", e.nod_names)
    print("elemental", e.elem_names)
