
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


# RMSF calculation
apo_rmsf = rms.RMSF(apo_bb).run()
holo_rmsf = rms.RMSF(holo_bb).run()

apo_flex = apo_rmsf.results.rmsf
holo_flex = holo_rmsf.results.rmsf

residues = apo_bb.resids

plt.figure()

plt.plot(residues, apo_flex, label="Apo")
plt.plot(residues, holo_flex, label="Holo")

plt.xlabel("Residue Number")
plt.ylabel("RMSF (Å)")
plt.title("Residue Flexibility (RMSF)")
plt.legend()

plt.savefig("rmsf_plot.png")

