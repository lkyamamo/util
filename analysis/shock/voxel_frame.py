"""One frame's per-voxel sums and rod atoms (``voxel_sums.py``) -> its h5 of voxel properties.

Values are raw: smoothing is for visualization only (``shock_vis_pyvista.py``). The jet tip is
found by ``merge_h5.py`` from the rod's water density.
"""

import math
import os

import h5py
import numpy as np
from scipy.spatial import cKDTree

from voxel_sums import (H_TYPE, HYDRONIUM_VOXEL_X, O_TYPE, OH_CUTOFF, SI_O_CUTOFF, SI_TYPE,
                        TYPE_TO_MASS, in_rod)

# Unit conversions (LAMMPS metal units: Å, Å/ps, eV, amu)
K_B = 8.617333e-5                  # eV/K
AMU_ANGS2_PS2_TO_EV = 1.0364e-4    # amu·(Å/ps)² -> eV
EV_A3_TO_GPA = 160.2176            # eV/Å³ -> GPa
AMU_A3_TO_G_CM3 = 1.6605           # amu/Å³ -> g/cm³


def voxel_volumes(lo, hi, shape, vs):
    edges = [np.minimum(vs, (h - l) - np.arange(n) * vs) for l, h, n in zip(lo, hi, shape)]
    return (edges[0][:, None, None] * edges[1][None, :, None] * edges[2][None, None, :]).ravel()


def voxel_properties(sums, V):
    """Per-voxel values (flat arrays) from the per-voxel sums. Empty voxels are NaN."""
    n = sums["count"]
    occ = n > 0
    M = sums["mass"]
    with np.errstate(invalid="ignore", divide="ignore"):
        vcom = np.stack([sums["mvx"], sums["mvy"], sums["mvz"]], axis=1) / M[:, None]
        flow_ke = M * np.sum(vcom ** 2, axis=1)                    # M|v_COM|², amu Å²/ps²
        thermal_ke = np.maximum(sums["mv2"] - flow_ke, 0.0)        # Σm|v - v_COM|²
        out = {
            "density": M / V * AMU_A3_TO_G_CM3,
            "number_density": n / V,
            "temperature": np.where(n > 1, thermal_ke * AMU_ANGS2_PS2_TO_EV
                                    / ((3 * n - 3) * K_B), np.nan),
            "avg_speed": sums["speed"] / n,
            "avg_O_speed": np.where(sums["count_O"] > 0, sums["speed_O"] / sums["count_O"], np.nan),
            "flow_pressure": flow_ke * AMU_ANGS2_PS2_TO_EV / (3 * V) * EV_A3_TO_GPA,
            "v_COM": vcom,
        }
        if "rf" in sums:
            # sum (r - r_COM)·f over the voxel's atoms
            com_f = (sums["mrx"] * sums["fx"] + sums["mry"] * sums["fy"]
                     + sums["mrz"] * sums["fz"]) / M
            virial = (sums["rf"] - com_f) / (3 * V) * EV_A3_TO_GPA
            kinetic = thermal_ke * AMU_ANGS2_PS2_TO_EV / (3 * V) * EV_A3_TO_GPA
            out["virial_pressure"] = virial
            out["pressure"] = kinetic + virial
    for k, v in out.items():
        if v.ndim == 1:
            v[~occ] = np.nan
        else:
            v[~occ, :] = np.nan
    out["voxel_type"] = np.where(~occ, 0, np.where(sums["count_Si"] > 0, 2, 1)).astype(np.uint8)
    return out


def detect_hydronium(o_xyz, h_xyz, rod_yz, xlo, n_hx):
    """Hydronium count per x bin: rod O atoms with >= 3 H, each H given only to its nearest O."""
    counts = np.zeros(n_hx, dtype=np.int32)
    if len(o_xyz) == 0 or len(h_xyz) < 3:
        return counts
    dist, nearest = cKDTree(o_xyz).query(h_xyz, k=1, distance_upper_bound=OH_CUTOFF)
    bonded = np.isfinite(dist)
    n_h = np.bincount(nearest[bonded], minlength=len(o_xyz))
    ox = o_xyz[in_rod(o_xyz, rod_yz) & (n_h >= 3), 0]
    bins = np.clip(np.floor((ox - xlo) / HYDRONIUM_VOXEL_X).astype(np.int64), 0, n_hx - 1)
    np.add.at(counts, bins, 1)
    return counts


def rod_water_density(o_xyz, h_xyz, si_xyz, rod_yz, lo, hi, n_hx):
    """Mass density (g/cm³) of the rod's water atoms per x bin, and the rod's highest Si x (NaN
    without Si). Water atoms: H, and O with no Si within SI_O_CUTOFF."""
    if len(o_xyz) and len(si_xyz):
        d, _ = cKDTree(si_xyz).query(o_xyz, k=1, distance_upper_bound=SI_O_CUTOFF)
        o_xyz = o_xyz[~np.isfinite(d)]
    mass = np.zeros(n_hx)
    for xyz, m in ((o_xyz, TYPE_TO_MASS[O_TYPE]), (h_xyz, TYPE_TO_MASS[H_TYPE])):
        x = xyz[in_rod(xyz, rod_yz), 0]
        bins = np.clip(np.floor((x - lo[0]) / HYDRONIUM_VOXEL_X).astype(np.int64), 0, n_hx - 1)
        mass += np.bincount(bins, minlength=n_hx) * m
    width = np.minimum(HYDRONIUM_VOXEL_X, (hi[0] - lo[0]) - np.arange(n_hx) * HYDRONIUM_VOXEL_X)
    # the part of the rod's cross-section inside the box
    area = math.prod(min(b, hi[d]) - max(a, lo[d]) for d, (a, b) in zip((1, 2), rod_yz))
    rod_si = si_xyz[in_rod(si_xyz, rod_yz), 0]
    return (mass / (width * area) * AMU_A3_TO_G_CM3,
            float(rod_si.max()) if rod_si.size else np.nan)


def write_frame_h5(out, timestep, n_atoms, spec, sums, si_top, keep):
    """One frame's per-voxel sums and rod atoms -> its h5, written under a temporary name first."""
    lo, hi, shape, vs = spec["lo"], spec["hi"], spec["shape"], spec["voxel_size"]
    out = str(out)
    nx, ny, nz = shape
    V = voxel_volumes(lo, hi, shape, vs)
    props = voxel_properties(sums, V)
    si_surface = np.where(np.isfinite(si_top), si_top, np.nan).reshape(ny, nz)
    si_mask = np.zeros(shape, dtype=np.uint8)
    yz = np.argwhere(np.isfinite(si_surface))
    if len(yz):
        six = np.clip(np.floor((si_surface[yz[:, 0], yz[:, 1]] - lo[0]) / vs).astype(int), 0, nx - 1)
        si_mask[six, yz[:, 0], yz[:, 1]] = 1
    si_max_x = float(np.nanmax(si_surface)) if len(yz) else np.nan
    n_hx = math.ceil((hi[0] - lo[0]) / HYDRONIUM_VOXEL_X)
    rod_yz = spec["rod_yz"]
    hydronium = detect_hydronium(keep["O"], keep["H"], rod_yz, lo[0], n_hx)
    rod_rho, rod_si_max_x = rod_water_density(keep["O"], keep["H"], keep["Si"], rod_yz, lo, hi, n_hx)

    tmp = out + ".tmp"
    with h5py.File(tmp, "w") as h5:
        for name, val in props.items():
            if name == "voxel_type":
                h5.create_dataset(name, data=val.reshape(shape))
            elif name == "v_COM":
                h5.create_dataset(name, data=val.reshape(shape + (3,)).astype(np.float32))
            else:
                h5.create_dataset(name, data=val.reshape(shape).astype(np.float32))
        h5.create_dataset("si_surface", data=si_surface.astype(np.float32))
        h5.create_dataset("si_surface_mask", data=si_mask)
        h5.create_dataset("si_max_x", data=si_max_x)
        h5.create_dataset("hydronium_count", data=hydronium)
        h5.create_dataset("rod_water_density", data=rod_rho)
        h5.create_dataset("rod_si_max_x", data=rod_si_max_x)
        attrs = dict(
            timestep=timestep, N=n_atoms,
            xlo=lo[0], xhi=hi[0], ylo=lo[1], yhi=hi[1], zlo=lo[2], zhi=hi[2],
            voxel_size=vs, nx=nx, ny=ny, nz=nz,
            si_type=SI_TYPE, o_type=O_TYPE, h_type=H_TYPE,
            n_hydronium_x=n_hx, hydronium_voxel_x=HYDRONIUM_VOXEL_X,
            hydronium_y_center=sum(rod_yz[0]) / 2, hydronium_z_center=sum(rod_yz[1]) / 2,
            has_pressure="virial_pressure" in props,
        )
        for k, v in attrs.items():
            h5.attrs[k] = v
    os.replace(tmp, out)
