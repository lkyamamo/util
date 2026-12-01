import argparse
import glob
import re
import sys

import numpy as np
import h5py


def fit_sphere_constrained(points, cy, cz):
    """Least-squares sphere fit with fixed y/z center. Returns (cx, R).

    For each point (xi, yi, zi):
        (xi - cx)^2 + di^2 = R^2   where di^2 = (yi-cy)^2 + (zi-cz)^2
    Rearranging:  -2*cx*xi + (cx^2 - R^2) = -(xi^2 + di^2)
    Linear system: A @ [cx, cx^2-R^2]^T = rhs, solved via lstsq.
    """
    x = points[:, 0]
    di2 = (points[:, 1] - cy) ** 2 + (points[:, 2] - cz) ** 2
    A = np.column_stack([-2.0 * x, np.ones(len(x))])
    rhs = -(x ** 2 + di2)
    result, _, _, _ = np.linalg.lstsq(A, rhs, rcond=None)
    cx = result[0]
    R = float(np.sqrt(max(cx ** 2 - result[1], 0.0)))
    return cx, R


def crater_analysis(out, initial_cutoff, secondary_cutoff, sphere_cy, sphere_cz):
    si_surface    = out['si_surface']       # (T, ny, nz)
    si_surf_mask  = out['si_surface_mask']  # (T, nx, ny, nz)
    T, ny, nz     = si_surface.shape
    nx            = si_surf_mask.shape[1]
    voxel_size    = float(out.attrs['voxel_size'])
    ylo           = float(out.attrs['ylo'])
    zlo           = float(out.attrs['zlo'])

    grp = out.require_group('crater')
    # written frame by frame: (T, nx, ny, nz) is too large to hold for big grids
    crater_mask_ds = grp.create_dataset('si_crater_mask', shape=(T, nx, ny, nz), dtype=np.uint8,
                                        chunks=(1, nx, ny, nz), fillvalue=0)

    ref_x_arr       = np.full(T,          np.nan, dtype=np.float32)
    depth_map_arr   = np.full((T, ny, nz), np.nan, dtype=np.float32)
    sc_arr          = np.full((T, 3),     np.nan, dtype=np.float32)
    sr_arr          = np.full(T,          np.nan, dtype=np.float32)
    depth_arr       = np.full(T,          np.nan, dtype=np.float32)
    cr_arr          = np.full(T,          np.nan, dtype=np.float32)

    for t in range(T):
        ss = si_surface[t][:]   # (ny, nz)
        valid = ~np.isnan(ss)
        if not valid.any():
            continue

        x_vals   = ss[valid]
        x_median = float(np.median(x_vals))
        undist   = valid & (ss > x_median - initial_cutoff)
        if not undist.any():
            continue
        x_ref = float(ss[undist].mean())
        ref_x_arr[t] = x_ref

        depth_map_arr[t] = np.where(valid, x_ref - ss, np.nan).astype(np.float32)

        crater_bins = valid & (ss < x_ref - initial_cutoff)
        if not crater_bins.any():
            continue

        # mark surface Si voxels that fall in crater bins
        sm = si_surf_mask[t][:]  # (nx, ny, nz)
        cm = np.zeros((nx, ny, nz), dtype=np.uint8)
        iy_idx, iz_idx = np.where(crater_bins)
        for iy, iz in zip(iy_idx, iz_idx):
            col = sm[:, iy, iz]
            hits = np.where(col == 1)[0]
            if hits.size:
                cm[hits[0], iy, iz] = 1
        crater_mask_ds[t] = cm

        # constrained sphere fit (fixed cy=sphere_cy, cz=sphere_cz)
        y_coords = (iy_idx + 0.5) * voxel_size + ylo
        z_coords = (iz_idx + 0.5) * voxel_size + zlo
        x_coords = ss[crater_bins]
        points   = np.column_stack([x_coords, y_coords, z_coords])

        if len(points) < 2:
            print(f"  t={t}: fewer than 2 crater points — skipping sphere fit", file=sys.stderr)
            continue

        cx, R = fit_sphere_constrained(points, sphere_cy, sphere_cz)

        dist = np.abs(np.sqrt((points[:, 0] - cx) ** 2
                              + (points[:, 1] - sphere_cy) ** 2
                              + (points[:, 2] - sphere_cz) ** 2) - R)
        refined = dist < secondary_cutoff
        if refined.sum() >= 2:
            cx, R = fit_sphere_constrained(points[refined], sphere_cy, sphere_cz)
        else:
            print(f"  t={t}: fewer than 2 points after secondary_cutoff — using initial fit",
                  file=sys.stderr)

        depth         = float(x_ref - (cx - R))
        d_ctr         = x_ref - cx
        crater_radius = float(np.sqrt(max(R ** 2 - d_ctr ** 2, 0.0))) if abs(d_ctr) < R else 0.0

        sc_arr[t]    = [cx, sphere_cy, sphere_cz]
        sr_arr[t]    = R
        depth_arr[t] = depth
        cr_arr[t]    = crater_radius

        print(f"  t={t}: depth={depth:.2f} Å  R={R:.2f} Å  crater_r={crater_radius:.2f} Å  cx={cx:.1f}")

    grp.create_dataset('reference_x',    data=ref_x_arr)
    grp.create_dataset('depth_map',      data=depth_map_arr)
    grp.create_dataset('sphere_center',  data=sc_arr)
    grp.create_dataset('sphere_radius',  data=sr_arr)
    grp.create_dataset('depth',          data=depth_arr)
    grp.create_dataset('crater_radius',  data=cr_arr)
    grp.attrs['initial_cutoff']   = initial_cutoff
    grp.attrs['secondary_cutoff'] = secondary_cutoff
    grp.attrs['sphere_cy']        = sphere_cy
    grp.attrs['sphere_cz']        = sphere_cz

    print(f"Crater analysis complete for {T} frames.")


def finalize_jet_tip(stack_tip, stack_mode, si_max_x, voxel_size):
    """The jet tip per frame from every rod stack's per-frame tip and mode.

    stack_tip, stack_mode: (T, S) from voxel_analysis.stack_tips (mode 0 none, 1 bubble wall,
    2 compressed water). si_max_x: (T,). Returns (tip (T,), mode (T,), collided (T,),
    bubble_stacks (S,)).

    - Only stacks with a gap (mode 1) in the first frame are used (bubble stacks).
    - Freeze: the frame where a stack first goes from mode 1 to mode 2 reports that stack's
      previous tip, mode 3 (the water may not look compressed yet at the moment of collapse).
    - The frame tip is the smallest bubble-stack tip, with that stack's mode.
    - Stop: once the tip's voxel holds or touches the highest Si (tip <= si_max_x + 1.5
      voxels), the tip is NaN and collided is set for that frame and every later one.
    """
    tips = np.array(stack_tip, dtype=np.float64)
    modes = np.array(stack_mode, dtype=np.int8)
    T, S = tips.shape
    bubble = modes[0] == 1 if T else np.zeros(S, dtype=bool)
    if T and not bubble.any():
        print("WARNING: no rod stack shows the bubble (a gap) in the first frame; "
              "jet tip is NaN throughout", file=sys.stderr)
    frozen = np.zeros(S, dtype=bool)
    for t in range(1, T):
        switch = bubble & ~frozen & (modes[t - 1] == 1) & (modes[t] == 2)
        tips[t, switch] = tips[t - 1, switch]
        modes[t, switch] = 3
        frozen |= switch

    tip = np.full(T, np.nan)
    mode = np.zeros(T, dtype=np.int8)
    for t in range(T):
        cand = np.where(bubble & np.isfinite(tips[t]), tips[t], np.inf)
        if np.isfinite(cand).any():
            k = int(np.argmin(cand))
            tip[t], mode[t] = tips[t, k], modes[t, k]
        elif (bubble & (modes[t] == 2)).any() and frozen.any():
            print(f"WARNING: frame {t}: bubble collapsed but no water above the compressed "
                  "threshold; jet tip is NaN", file=sys.stderr)

    collided = np.zeros(T, dtype=np.uint8)
    hit = np.nonzero(np.isfinite(tip) & (tip <= np.asarray(si_max_x) + 1.5 * voxel_size))[0]
    if hit.size:
        t0 = int(hit[0])
        collided[t0:] = 1
        tip[t0:] = np.nan
        mode[t0:] = 0
    return tip, mode, collided, bubble


# attributes that must agree between frames for the merge to make sense
GRID_ATTRS = ('nx', 'ny', 'nz', 'xlo', 'xhi', 'ylo', 'yhi', 'zlo', 'zhi', 'voxel_size')


def merge(output_dir, final_h5, initial_cutoff, secondary_cutoff, sphere_cy, sphere_cz):
    files = sorted(glob.glob(f"{output_dir}/output_*.h5"),
                   key=lambda f: int(re.search(r'output_(\d+)\.h5$', f).group(1)))
    if not files:
        raise FileNotFoundError(f"No output_*.h5 files found in {output_dir}")

    T = len(files)
    print(f"Merging {T} files -> {final_h5}")

    with h5py.File(final_h5, 'w') as out:
        out.create_dataset('timestep', shape=(T,), dtype=np.int64)

        for i, path in enumerate(files):
            with h5py.File(path, 'r') as src:
                if i == 0:
                    first = {k: src.attrs[k] for k in GRID_ATTRS}
                    names = sorted(src)
                    for key, val in src.attrs.items():
                        out.attrs[key] = val
                    for name in names:
                        ds = src[name]
                        chunks = (1,) + ds.shape if ds.shape else None
                        out.create_dataset(name, shape=(T,) + ds.shape, dtype=ds.dtype, chunks=chunks)
                else:
                    differ = [k for k in GRID_ATTRS if not np.isclose(src.attrs[k], first[k])]
                    if differ or sorted(src) != names:
                        raise SystemExit(f"{path} does not match the first frame's grid or "
                                         f"datasets (differs in {differ or 'datasets'})")
                for name in names:
                    out[name][i] = src[name][()]
                out['timestep'][i] = src.attrs['timestep']
            if (i + 1) % 50 == 0 or (i + 1) == T:
                print(f"  {i + 1}/{T}")

        tip, mode, collided, bubble = finalize_jet_tip(
            out['jet_stack_tip_x'][()], out['jet_stack_mode'][()], out['si_max_x'][()],
            float(out.attrs['voxel_size']))
        out.create_dataset('jet_tip_x', data=tip)
        out.create_dataset('jet_tip_mode', data=mode)
        out.create_dataset('jet_collided', data=collided)
        out.create_dataset('jet_bubble_stacks', data=bubble)

        crater_analysis(out, initial_cutoff, secondary_cutoff, sphere_cy, sphere_cz)

    print("Done.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("output_dir")
    p.add_argument("final_h5")
    p.add_argument("--initial-cutoff",   type=float, required=True,
                   help="Å below reference plane to classify a bin as crater (first pass)")
    p.add_argument("--secondary-cutoff", type=float, required=True,
                   help="Å from fitted sphere surface to keep a point (second pass)")
    p.add_argument("--sphere-y-center",  type=float, required=True,
                   help="Fixed y-center for constrained sphere fit (Å)")
    p.add_argument("--sphere-z-center",  type=float, required=True,
                   help="Fixed z-center for constrained sphere fit (Å)")
    args = p.parse_args()

    merge(args.output_dir, args.final_h5,
          args.initial_cutoff, args.secondary_cutoff,
          args.sphere_y_center, args.sphere_z_center)
