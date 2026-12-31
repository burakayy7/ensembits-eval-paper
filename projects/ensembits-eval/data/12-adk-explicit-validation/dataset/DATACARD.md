# AdK in explicit solvent: 4AKE and 1AKE, three replicas of 70 ns each

Adenylate kinase (*E. coli*, chain A, 214 residues). **4AKE** is the open crystal state, **1AKE** the closed one (its inhibitor Ap5A removed, so this is the *apo* closed
state). Each state was simulated three times, 70 ns per replica, 420 ns in all, in explicit TIP3P water.

## What is saved

| per replica (`4AKE_r1` ... `1AKE_r3`) | |
|---|---|
| `<name>.pdb` | the protein at the end of the 160 ps equilibration (production t = 0), 3,341 atoms with hydrogens, box in `CRYST1`. **Use it as the topology for the XTC.** |
| `<name>.xtc` | **7,000 conformations**, one every **10 ps**, from t = 10 ps to t = 70,000 ps. Protein only. The periodic box of every frame is stored. |
| `<name>_frames.tsv` | one row per XTC frame: Calpha RMSD to the 4AKE and the 1AKE crystals (A, superposed on all 214 Calpha), Calpha radius of gyration (A), temperature (K), potential energy (kJ/mol), box volume (nm^3) |
| `<name>_equilibration.tsv` | the equilibration, one row per ps, with the restraint constant that was applied |
| `restart/<name>_final.chk` | OpenMM checkpoint of the whole solvated system at 70 ns, with velocities; loads only in OpenMM 8.6.x with the matching system |

Shared: `systems/` (the solvated start of each state, its box vectors and `systems.json` with their hashes), `bench.json` (the speed and 4 fs stability gate, measured on the GPU),
`run_summary.json`, `run_explicit.py` (the exact runner), `manifest.json` (SHA-256 of every file).

## What is NOT saved

* **Water and ions.** Only the protein was written during the run. The solvated start and the final checkpoint are the only places the solvent is.
* **Velocities and forces** along the trajectory (only in the final checkpoint). **Frames closer than 10 ps** apart. **Anything before t = 10 ps** except the start structure and the equilibration table.
* **A ligand.** There is none in either state.

## How it was made

OpenMM 8.6.1, CUDA mixed precision. amber14 ff14SB protein with TIP3P (`amber14/protein.ff14SB.xml`, `amber14/tip3p.xml`), rhombic-dodecahedron box with 1.0 nm padding, 150 mM NaCl plus
neutralising ions, 310 K (LangevinMiddle, 1/ps), 1 bar (Monte Carlo barostat, every 25 steps), PME, bonds to hydrogen constrained, hydrogen mass repartitioned to 4 amu, **4 fs** step.
Equilibration 160 ps with a heavy-atom restraint stepped down and then released. Seeds 1201-1203 (4AKE) and 1301-1303 (1AKE). One solvated start per state, so replicas differ in velocities
and thermostat noise, not in start. 4AKE: 37,202 atoms in the box; 1AKE: 19,959. Pre-registered in `README.md` of the experiment (hash in `manifest.json`).

## Read this before using the frames

* **The first ~0.2 ns of each replica is still relaxing after the restraint was released.** It is kept; drop it if you want an equilibrated ensemble.
* **The closed state is the apo state.** In the 1AKE crystal the closed form is held by Ap5A, which is not here. A closed-state replica that opens is physics of this model, not an error in the file.
* **Frames are not centred or aligned**; the protein can sit anywhere in its box and is whole (not wrapped). Align before comparing coordinates.
* The XTC rounds coordinates to 0.001 nm (checked against the lossless DCD frame by frame, `manifest.json`). 70 ns of three replicas samples neither the full open-closed transition nor a
  converged equilibrium; read the time series, not only the average.
