import matplotlib
matplotlib.use('Agg')  # disables GUI
import MDAnalysis as mda
import matplotlib.pyplot as plt
from MDAnalysis.analysis import rms

import numpy as np

# --- Remove equilibration (IMPORTANT) ---
# Example: ignore first 10 ns
apo = mda.Universe(
    "data/apo/apo.pdb",
 "data/apo/traj_apo.dcd"
)

# ========== LOAD HOLO ==========
holo = mda.Universe(
    "data/holo/holo.pdb",
    "data/holo/traj_holo.dcd"
)

apo_bb = apo.select_atoms("protein and backbone")
holo_bb = holo.select_atoms("protein and backbone")

apo_rmsd = rms.RMSD(
    apo_bb,
    apo_bb,
    ref_frame=0
).run(start=0, stop=9999)
holo_rmsd = rms.RMSD(
    holo_bb,
    holo_bb,
    ref_frame=0
).run(start=0, stop=9999)


cutoff_ns = 10
apo_vals = apo_rmsd.rmsd[:, 2]

holo_vals = holo_rmsd.rmsd[:, 2]
frames = apo_rmsd.rmsd[:, 0]

dt = 10  # ps (based on your simulation)

time_ns = (frames * dt) / 1000
apo_prod = apo_vals[time_ns > cutoff_ns]
holo_prod = holo_vals[time_ns > cutoff_ns]

# --- Compute stats ---
apo_mean = np.mean(apo_prod)
apo_std = np.std(apo_prod)

holo_mean = np.mean(holo_prod)
holo_std = np.std(holo_prod)

print(f"Apo RMSD: {apo_mean:.3f} ± {apo_std:.3f} Å")
print(f"Holo RMSD: {holo_mean:.3f} ± {holo_std:.3f} Å")