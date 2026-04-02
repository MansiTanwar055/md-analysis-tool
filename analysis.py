import matplotlib
matplotlib.use('Agg')  # disables GUI
import MDAnalysis as mda
import matplotlib.pyplot as plt
from MDAnalysis.analysis import rms

# ========== LOAD APO ==========
apo = mda.Universe(
    "data/apo/apo.pdb",
 "data/apo/traj_apo.dcd"
)

# ========== LOAD HOLO ==========
holo = mda.Universe(
    "data/holo/holo.pdb",
    "data/holo/traj_holo.dcd"
)

# Select backbone atoms
apo_bb = apo.select_atoms("protein and backbone")
holo_bb = holo.select_atoms("protein and backbone")

# Compute RMSD (reference = first frame)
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

# Extract time (ps) and RMSD (Å)
frames = apo_rmsd.rmsd[:, 0]

dt = 10  # ps (based on your simulation)

time_ns = (frames * dt) / 1000

apo_vals = apo_rmsd.rmsd[:, 2]

holo_vals = holo_rmsd.rmsd[:, 2]

# Plot
plt.plot(time_ns, apo_vals, label="Apo")
plt.plot(time_ns, holo_vals, label="Holo")

plt.xlabel("Time (ns)")
plt.ylabel("Backbone RMSD (Å)")


plt.title("Apo vs Holo Backbone RMSD")
plt.legend()
plt.tight_layout()


plt.savefig("rmsd_plot_comparison.png")  # save instead of show
print("Total frames (apo):", len(apo.trajectory))
print("Total frames (holo):", len(holo.trajectory))
