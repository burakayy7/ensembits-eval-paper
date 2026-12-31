# Step-by-Step Guide: Testing ENSEMBITS on a Protein Hinge

This guide outlines how to verify whether ENSEMBITS accurately captures the mechanical motion of a conformational hinge (e.g., an open/closed domain transition or an ion-dependent conformational switch) in its discrete tokens and continuous embeddings.

---

## Prerequisites & Data Preparation

1. **Prepare your conformations:**
   * Collect your open state, closed state, and any intermediate conformations (from X-ray/cryo-EM structures, MD trajectories, or generative samplers like BioEmu/AFsample2).
   * Ensure all conformations have the **exact same residue count and ordering** and include full backbone atoms (`N`, `CA`, `C`).
2. **Build a multi-model PDB ensemble:**
   * Combine the conformations into a single `.pdb` file where each conformation is wrapped in `MODEL 1 ... ENDMDL`, `MODEL 2 ... ENDMDL`, etc.
   * If you have a long trajectory (e.g., 100+ frames), subsample down to **$P = 8\text{–}10$ frames** using Farthest-Point Sampling (FPS) on $C\alpha$ RMSD so the ensemble matches the model's training distribution.
3. **Run ENSEMBITS inference:**
   Run the model in three modes using the shipped checkpoint (`ckpt/bioemu_cath_misato_lam10`):
   * **Full ensemble ($P = \text{full}$):** Tokenize the multi-model PDB.
   * **Open state only ($P = 1$):** Tokenize only the open-state PDB.
   * **Closed state only ($P = 1$):** Tokenize only the closed-state PDB.

   *(Make sure to extract and save the **primary $L_1$ token IDs**, the **pre-quantization continuous latents $z \in \mathbb{R}^{128}$**, and the **quantized embeddings $q$**.)*

---

## The 4 Validation Tests

### Test 1: Spatial Localization (State A vs. State B)
**Goal:** Verify that the encoder's representation changes *specifically* at the hinge and contact-switching interfaces, while ignoring rigid-body domain movement.

* **How to run it:**
  For every residue $r \in \{1, \dots, L\}$, compute the Euclidean distance between its open-state and closed-state continuous latents:
  $$\Delta z_r = \| z_r^{\text{open}} - z_r^{\text{closed}} \|_2$$
  Also record a binary mask of whether the discrete $L_1$ token ID changed ($c_{1,r}^{\text{open}} \neq c_{1,r}^{\text{closed}}$).
* **What success looks like:**
  Plot $\Delta z_r$ along the sequence (or map it onto the 3D structure as B-factors in PyMOL/ChimeraX). You should see:
  * **Sharp spikes** at the **hinge residues** (where backbone dihedrals twist) and at **interface residues** that form or break contacts when the hinge closes.
  * **Near-zero values** inside the rigid domain cores (because those residues move together with their 16 nearest neighbors).

---

### Test 2: Flexibility Stratification ($P = \text{full}$ vs. $P = 1$)
**Goal:** Verify that feeding the full hinge ensemble maps the hinge region to genuinely "flexible" tokens in the codebook.

* **How to run it:**
  1. Look up the empirical motion amplitude ($\langle s_1 \rangle$) associated with each $L_1$ token assigned to your protein under $P = \text{full}$.
  2. Compare the $P = \text{full}$ token assignments against the $P = 1$ (static) token assignments.
* **What success looks like:**
  * Hinge and flexible-loop residues should be assigned to **high-$\langle s_1 \rangle$ tokens** (analogous to Token 1063 in the paper, $\langle s_1 \rangle \approx 8.9$).
  * Rigid domain-core residues should be assigned to **low-$\langle s_1 \rangle$ tokens** (analogous to Token 1699, $\langle s_1 \rangle \approx 2.2$).
  * Comparing $P = \text{full}$ to $P = 1$ shows how much of the hinge flexibility was predictable from a single static snapshot versus requiring the full ensemble.

---

### Test 3: Decoder Reconstruction Check (The Strongest Proof)
**Goal:** Confirm that the quantized embedding actually retains *both* the open and closed geometries rather than blurring them into an average.

* **How to run it:**
  1. Take the quantized embedding $q_r$ for a hinge residue (from the $P = \text{full}$ run) and pass it through the RVQ-VAE **decoder**.
  2. The decoder outputs a bag of $P$ reconstructed frame descriptors $\{\hat{f}_r^1, \dots, \hat{f}_r^P\}$.
  3. Inspect the reconstructed neighbor distances / relative frames across the $P$ decoded outputs.
* **What success looks like:**
  * The decoded descriptor set should be **bimodal**—some reconstructed frames should match the open-state local geometry and others should match the closed-state geometry.
  * If all $P$ decoded frames look identical (an average of open and closed), the tokenizer failed to encode the two-state transition.

---

### Test 4: Out-of-Distribution (OOD) & Quantization Error Audit
**Goal:** Check whether your hinge (especially if it is a *de novo* protein or multi-chain complex) is well-covered by the natural-protein codebook.

* **How to run it:**
  1. Compute the **Hungarian-matched reconstruction MSE** per residue (using `downstream/analyses/recon_by_p.py` as a reference).
  2. Compute the **centroid distance $d_z$**—the Euclidean distance between each residue's continuous latent $z_r$ and its assigned $L_1$ codebook centroid $C_{c_1}^1$.
* **What success looks like:**
  * Reconstruction MSE and $d_z$ at the hinge should be comparable to the rest of the protein and to natural MD baselines.
  * If $d_z$ or reconstruction MSE spikes dramatically at the hinge, that specific mechanical motif is out-of-distribution for the discrete $L_1$ codebook—in that case, prefer using the **continuous latent $z$** (or full $L_1+L_2+L_3$ embedding $q$) over $L_1$ alone, or consider fine-tuning the tokenizer.