# visualization: OVITO renders and trajectory subsets

Figures and animations of structures and trajectories. A uv project (`pyproject.toml`); the OVITO scripts need the
`ovito` Python module.

| File | What it does |
|---|---|
| `ovito_visual_pipeline.py` | Builds an OVITO pipeline with a sphere radius per particle type and a bond cutoff per type pair. |
| `ovito_rotation_config.py` | The settings `ovito_render_rotation.py` reads: input path, camera, GIF output, radii and bond cutoffs. Edit it before rendering. |
| `ovito_render_rotation.py` | Orbits the camera around a structure and writes the frames as a GIF. |
| `reaction_path_gifs.py` | `reaction_path_gifs.py <root>`: finds every directory of numerically named LAMMPS data frames under a run tree (for example `0264/setup/atom1/frames/{1..7}.data`) and renders each set to one animated GIF (OVITO + Tachyon), highlighting the atoms that move. `--help` lists the camera, timing and style flags. |
| `lammps_bbox_subset/lammps_bbox_subset.py` | Cuts a large trajectory down to the atoms inside a Cartesian box. Subcommands: `subset` (one process, or a parallel worker writing one file per frame), `count-frames`, `build-index` (byte offsets of each frame, for O(1) seeking), `merge` (validates and concatenates the per-frame files). Assumes a constant atom count. |
| `lammps_bbox_subset/formats/` | The trajectory formats it reads: `lammps_custom.py` (LAMMPS custom dumps) and `lammps_xyz.py` (the dielectric runs' concatenated XYZ), behind the adapter protocol in `base.py`; `__init__.py` auto-detects the format. |
| `lammps_bbox_subset/frame_filter.py` | The bounding box shared by every format. |
| `lammps_bbox_subset/bbox_subset.slurm` | Runs the subset in parallel on the cluster: build the index, fan out the workers, merge. |
| `gui_vis.slurm` | Starts a ParaView server (`pvserver`, port 11111) on a compute node and prints the SSH tunnel command to connect a local ParaView GUI. |
| `movie_render.slurm` | Renders a movie with `pvpython render_movie.py`; `render_movie.py` is not in this repository. |

## Verification

No tests yet. Untested: `ovito_visual_pipeline.py`, `ovito_rotation_config.py`, `ovito_render_rotation.py`,
`reaction_path_gifs.py`, `lammps_bbox_subset.py`, `frame_filter.py`, and in `formats/`: `__init__.py`, `base.py`,
`lammps_custom.py`, `lammps_xyz.py`. The subsetter would be the first to test: a dump with atoms at known positions,
subset through every path (single process, workers + merge) and compared with the atoms known to lie inside the box.

### Last verified

- none: no test covers this folder yet
