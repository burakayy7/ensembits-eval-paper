"""Front matter: Table 1 (what was fixed) and the generated sentence that gives the manifest's composition.

Every cell and every count is read from a stored file; nothing is typed in here.

  tables/setup_fixed.tex  <- results/06-paper-closure/checkpoints.json (tokenizer, checkpoint, architecture, archive),
                             experiments/05-multiframe-hinge-benchmark/README.md (the implicit-solvent protocol, frozen text),
                             plans/adk.toml (length, stride, replicas),
                             results/13-adk-1ake-largebox/physical.result.json (the explicit-solvent protocol, boxes, mean T),
                             results/12-adk-explicit-validation/bench.json (the GPU the explicit runs used)
  tables/pairs_sentence.tex <- results/04-single-chain-hinge-benchmark/pairs_manifest.csv (the frozen manifest)
"""
from __future__ import annotations

import collections
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
PROJECT, RESULTS, TABLES, esc, read_csv, read_json, write_table = _common.PROJECT, _common.RESULTS, _common.TABLES, _common.esc, _common.read_csv, _common.read_json, _common.write_table

EXPERIMENTS = PROJECT / "experiments"
PLANS = PROJECT / "plans"


def _grab(text: str, pattern: str, where: str) -> str:
    """One capture group out of a stored file, or a loud failure."""
    m = re.search(pattern, text, re.S)
    if not m:
        raise SystemExit(f"gen_front: {where} no longer contains {pattern!r}")
    return m.group(1)


def table_setup_fixed() -> None:
    ck = read_json(RESULTS / "06-paper-closure" / "checkpoints.json")
    gate, source = ck["_gate_1"], ck["_source"]
    arch = ck["lam10"]["architecture"]
    swept = [k for k in ck if not k.startswith("_")]

    # the implicit-solvent protocol, from experiment 05's frozen README
    readme5 = (EXPERIMENTS / "05-multiframe-hinge-benchmark" / "README.md").read_text()
    imp = _grab(readme5,
                r"(three replicas of 0\.2 ns per state.*?a frame every 2 ps \(100\s*per replica\), waters and ligands dropped)",
                "experiment 05's README")
    imp = " ".join(imp.split())
    solvent = _grab(imp, r"implicit solvent \((GBn2), [\d.]+ M salt\)", "experiment 05's README")
    imp_salt = _grab(imp, r"implicit solvent \(GBn2, ([\d.]+ M) salt\)", "experiment 05's README")
    field = _grab(imp, r"salt\), (amber14)", "experiment 05's README")
    kelvin = _grab(imp, r"amber14, (310 K)", "experiment 05's README")
    stride_imp = _grab(imp, r"a frame every (2 ps)", "experiment 05's README")

    # length, stride and replica count as the plan asked for them
    plan = (PLANS / "adk.toml").read_text()
    ns_imp = _grab(plan, r"nanoseconds = ([\d.]+)", "plans/adk.toml")
    reps = _grab(plan, r"replicas = (\d+)", "plans/adk.toml")

    # the frames handed to the tokenizer, from the same frozen README
    p1 = _grab(readme5, r"\| `P=1` \| the middle one, index (\d+)", "experiment 05's README")
    p5 = _grab(readme5, r"\| `P=5` \| ([^|]*?) \(evenly spaced\)", "experiment 05's README")
    p10 = _grab(readme5, r"\| `P=10` \| ([^|]*?) \(evenly spaced\)", "experiment 05's README")
    p10 = p10.replace("\u2026", "...")

    # the explicit-solvent AdK protocol: experiment 12's 4AKE and experiment 12b's 1AKE
    phys12b = read_json(RESULTS / "13-adk-1ake-largebox" / "physical.result.json")
    prov = phys12b["provenance"]
    merged = " ".join(prov["merged"].split())
    ff = _grab(merged, r"identical settings: (amber14 ff14SB \+ TIP3P)", "experiment 12b's provenance")
    salt = _grab(merged, r"TIP3P, ([\d]+ mM NaCl)", "experiment 12b's provenance")
    thermo = _grab(merged, r"NaCl, (310 K LangevinMiddle 1/ps)", "experiment 12b's provenance")
    constraints = _grab(merged, r"PME, (HBonds),", "experiment 12b's provenance")
    step = _grab(merged, r"HBonds, (4 fs with hydrogen mass repartitioning)", "experiment 12b's provenance")
    equil = _grab(merged, r", (160 ps restrained equilibration)", "experiment 12b's provenance")
    stride_exp = _grab(merged, r", (10 ps stride)", "experiment 12b's provenance")
    length = _grab(merged, r", (3 x 70 ns)", "experiment 12b's provenance").replace("x", r"$\times$")
    engine = _grab(merged, r", (OpenMM 8\.6\.1 CUDA mixed) on one", "experiment 12b's provenance")
    instance = _grab(merged, r"mixed on one (g6\.xlarge)", "experiment 12b's provenance")
    box_open = prov["4AKE_box_edge_nm"]["built"]
    box_closed = prov["1AKE_box_edge_nm"]["built"]
    temps = [v["mean_T_K"] for v in phys12b["layer_a"]["r3"].values()]
    bench = read_json(RESULTS / "12-adk-explicit-validation" / "bench.json")
    gpu = bench["states"]["1AKE"]["platform"]["DeviceName"]

    rows = [
        ["tokenizer",
         "Ensembits~\\citep{shi2026ensembits}, the authors' code pinned at commit "
         f"\\texttt{{{esc(source['vendor_commit'][:7])}}}, used unchanged"],
        ["checkpoint",
         f"\\texttt{{{esc('bioemu_cath_misato_lam10')}}} ($\\lambda = 10$), "
         f"{arch['input_dim']}-D descriptor, \\texttt{{best.pt}} SHA-256 beginning "
         f"\\texttt{{{esc(gate['pinned_best_pt_sha256'][:16])}}}, "
         f"{'byte-identical to' if gate['archive_lam10_best_pt_equals_pinned'] else 'NOT equal to'} the archive copy; "
         f"{arch['latent_dim']}-D latent, residual quantizer with {arch['levels']} codebooks of "
         + ", ".join(str(c) for c in arch["codebooks"][:-1]) + f" and {arch['codebooks'][-1]} vectors"],
        ["other checkpoints",
         f"{len([k for k in swept if k != 'lam10'])} from the authors' archive~\\citep{{shi2026ensembitsdata}}, read member by member over HTTP "
         "range requests; the archive was not downloaded whole and its own hash not verified here"],
        ["implicit-solvent MD (five proteins)",
         f"OpenMM~\\citep{{eastman2024openmm8}}, {esc(solvent)} implicit solvent~\\citep{{nguyen2013gbneck2}}, "
         f"{esc(imp_salt)} salt, {esc(field)} (ff14SB~\\citep{{maier2015ff14sb}}), {esc(kelvin)}; "
         f"{reps} replicas of {ns_imp}~ns per state, a frame every {esc(stride_imp)}; waters and ligands dropped. "
         "On one MacBook Air (M4) GPU, OpenCL single precision"],
        ["explicit-solvent MD run here (AdK only)",
         f"{esc(ff)}~\\citep{{maier2015ff14sb,jorgensen1983tip3p}}, {esc(salt)}, {esc(thermo)}"
         "~\\citep{zhang2019thermostat}, PME~\\citep{essmann1995pme}, "
         f"{esc(constraints)} constrained, {esc(step)}~\\citep{{hopkins2015hmr}}, {esc(equil)}, {length} per "
         f"state, {esc(stride_exp)}; "
         f"rhombic dodecahedra of built edge {box_open:.3f}~nm (4AKE) and {box_closed:.2f}~nm (1AKE); "
         f"{esc(engine)} on one AWS EC2 {esc(instance)} ({esc(gpu)}). Mean kinetic temperature "
         f"{min(temps):.2f}--{max(temps):.2f}~K against the {esc(kelvin)} target over the six replicas; cause "
         f"not isolated (\\cref{{sec:explicit}})"],
        ["frames given to the tokenizer",
         f"$P = 1$: frame {p1}; $P = 5$: frames {esc(p5)}; $P = 10$: frames {esc(p10)}; also farthest-point "
         "sampling, ten single-frame draws and five random sets at each $P$. Tokenizer on the CPU"],
    ]
    write_table(
        "setup_fixed",
        "What was fixed, read from the stored checkpoint record, the frozen experiment READMEs and the stored run "
        "provenance.",
        "setup-fixed",
        ["what", "how it was fixed"],
        rows,
        colspec="@{}p{0.155\\textwidth} p{0.80\\textwidth}@{}",
        size="scriptsize", placement="!htbp",
    )


def pairs_sentence() -> None:
    """The composition of the frozen manifest, as one sentence of generated prose (it replaced a three-row table)."""
    manifest = read_csv(RESULTS / "04-single-chain-hinge-benchmark" / "pairs_manifest.csv")
    kept = [r for r in manifest if r["included"].strip().lower() in ("true", "yes", "1")]
    counts = collections.Counter((r["method_a"], r["role"]) for r in kept)
    xm, xc = counts[("X-RAY DIFFRACTION", "mover")], counts[("X-RAY DIFFRACTION", "control")]
    em, ec = counts[("ELECTRON MICROSCOPY", "mover")], counts[("ELECTRON MICROSCOPY", "control")]
    (TABLES / "pairs_sentence.tex").write_text(
        f"The frozen manifest holds {xm + xc + em + ec} pairs: {xm} hinge pairs and {xc} same-state controls from X-ray "
        f"entries, {em} and {ec} from cryo-EM, which are kept as separate groups throughout because they differ in "
        "resolution, in size and in membrane against soluble protein.\n")


def main() -> None:
    table_setup_fixed()
    pairs_sentence()


if __name__ == "__main__":
    main()
