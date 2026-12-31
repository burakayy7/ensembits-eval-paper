"""What experiment 14 added: Ensembits' representations of single structures, the benchmark's alignment score and Spearman, and the
analysis rules (Holm, the paired bootstrap's p-value), each held against an answer that does not come from the code under test.

Exit 0 pass, 1 fail, 77 skip (no environment or no clone).

Two parts, because two interpreters are needed. Run in `.venvs/ensembits-eval` it checks the Ensembits side against the model's own
`Encoded.q` and the codebook, and then runs itself again in `.venvs/ensembits-eval-aminoaseed` with `--metric` for the part that needs
biotite and torchmetrics: `score.py` against biotite's own alignment on random matrices, a hand-worked alignment, the truncation biotite
applies to a float matrix, the Spearman against `torchmetrics`, `analyse.py`'s Holm step against a worked example.
"""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT.parents[1]
EXPERIMENT = PROJECT / "experiments" / "14-structtokenbench-sensitivity"
BENCHMARK_PYTHON = ROOT / ".venvs" / "ensembits-eval-aminoaseed" / "bin" / "python"
failures: list = []


def check(name, condition, detail=""):
    if not condition:
        failures.append(f"{name} {detail}".strip())
        print(f"FAIL {name} {detail}")


def load(name: str, directory: Path = EXPERIMENT):
    spec = importlib.util.spec_from_file_location(name, directory / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def metric_part() -> int:
    """Needs numpy, torch, scipy, biotite, torchmetrics: run in the benchmark's interpreter."""
    import numpy as np
    import torch
    from biotite.sequence import Alphabet, GeneralSequence
    from biotite.sequence.align import SubstitutionMatrix, align_optimal
    from torchmetrics.regression import SpearmanCorrCoef

    S = load("score")
    A = load("analyse")
    rng = np.random.default_rng(14)

    def biotite_score(matrix):
        l1, l2 = matrix.shape
        full = np.zeros((l1 + l2, l1 + l2), dtype=np.int32)
        full[:l1, l1:] = matrix
        a = Alphabet(list(range(l1 + l2)))
        return int(align_optimal(GeneralSequence(a, np.arange(l1)), GeneralSequence(a, np.arange(l2) + l1),
                                 SubstitutionMatrix(a, a, full), gap_penalty=-10, terminal_penalty=True, local=False)[0].score)

    # -- a hand-worked alignment: nothing from either implementation ---------------------------------
    check("one pair of residues aligns for its own score", S.nw_score(np.array([[10]])) == 10)
    check("a diagonal of 100s over a 3 x 3 is 300", S.nw_score(np.eye(3, dtype=int) * 100) == 300)
    check("two against one: align the better and pay one gap (7 - 10)", S.nw_score(np.array([[5], [7]])) == -3,
          f"got {S.nw_score(np.array([[5], [7]]))}")
    check("nothing worth aligning: all -50 on 2 x 2 is two gaps each way (-40) not the diagonal (-100)",
          S.nw_score(np.full((2, 2), -50)) == -40, f"got {S.nw_score(np.full((2, 2), -50))}")

    # -- against biotite, on random matrices of every shape ----------------------------------------
    worst = 0
    for _ in range(150):
        m = rng.integers(-60, 100, (int(rng.integers(1, 45)), int(rng.integers(1, 45)))).astype(np.int32)
        worst += S.nw_score(m) != biotite_score(m)
    check("the numpy alignment equals biotite's on 150 random matrices", worst == 0, f"{worst} differ")

    # -- the truncation biotite applies, toward zero ---------------------------------------------
    book = rng.normal(size=(40, 12)).astype(np.float32)
    matrix = S.codebook_matrix(book)
    alphabet = Alphabet(list(range(40)))
    embed = torch.nn.functional.normalize(torch.as_tensor(book), p=2, dim=-1).to(torch.float16)
    floats = torch.matmul(embed, embed.T).numpy() * 100
    check("the explicit truncation equals what SubstitutionMatrix does to the float16 matrix",
          np.array_equal(matrix, SubstitutionMatrix(alphabet, alphabet, floats).score_matrix()))
    check("truncation is toward zero: -33.9 -> -33 and 33.9 -> 33", S.to_int(np.array([-33.9, 33.9])).tolist() == [-33, 33])
    # float16 rounding puts a code's cosine with itself at 0.9995 or so, which truncation turns into 99: the published metric does this too
    check("the diagonal of a float16-normalised codebook is 99 or 100, never above 100 and never below 99",
          bool(((np.diag(matrix) >= 99) & (np.diag(matrix) <= 100)).all()), f"{np.diag(matrix)[:8]}")

    # -- the discrete aligner, and the vector aligner against the discrete one on codewords ---------
    aligner = S.Aligner(book)
    a, b = rng.integers(0, 40, 30), rng.integers(0, 40, 36)
    check("the discrete score equals the numpy alignment of the same substitution scores",
          aligner.tokens(a, b) == S.nw_score(matrix[np.ix_(a, b)]))
    check("tokens outside the codebook are removed, as the authors' filter does",
          aligner.tokens(np.append(a, 99), b) == aligner.tokens(a, b))
    check("the vector protocol equals the numpy alignment of its own cosine matrix",
          S.Aligner().vectors(book[a], book[b]) == S.nw_score(S.vector_matrix(book[a], book[b])))
    check("identical chains score at least the sum of their diagonal (the alignment can only do as well or better)",
          S.Aligner().vectors(book[a], book[a]) >= 100 * len(a) - 1 * len(a),
          f"{S.Aligner().vectors(book[a], book[a])} vs {100 * len(a)}")
    check("a chain against itself scores more than against another chain",
          S.Aligner().vectors(book[a], book[a]) > S.Aligner().vectors(book[a], book[b]))

    # -- centring --------------------------------------------------------------------------------
    chains = {"a": rng.normal(2.0, 1.0, (20, 8)).astype(np.float32), "b": rng.normal(2.0, 1.0, (30, 8)).astype(np.float32)}
    centred, mean = S.centre(chains)
    check("after centring the mean over every residue of every chain is zero",
          np.abs(np.concatenate(list(centred.values())).mean(axis=0)).max() < 1e-5)
    check("the mean is the mean over all residues together, not the mean of chain means",
          np.allclose(mean, np.concatenate(list(chains.values())).mean(axis=0)))

    # -- the Spearman, against torchmetrics, with ties -----------------------------------------------
    x = rng.integers(0, 15, 90).astype(float)
    y = 0.4 * x + rng.normal(size=90)
    reference = SpearmanCorrCoef()(torch.tensor(x, dtype=torch.float32), torch.tensor(y, dtype=torch.float32)).item()
    check("the Spearman equals torchmetrics' to 1e-6 with ties", abs(S.spearman(x, y) - reference) < 1e-6,
          f"{S.spearman(x, y)} vs {reference}")
    check("a perfectly monotone pair is 1 and its reverse is -1", S.spearman([1, 2, 3, 9], [5, 6, 7, 70]) == 1.0
          and S.spearman([1, 2, 3, 9], [70, 7, 6, 5]) == -1.0)
    check("a constant side has no correlation (nan, never 0)", np.isnan(S.spearman([1, 1, 1], [1, 2, 3])))
    check("the resampled Spearman on the identity draw equals the plain one",
          abs(S.spearman_resampled(x, y, np.arange(90)[None])[0] - S.spearman(x, y)) < 1e-12)
    draw = rng.integers(0, 90, (5, 90))
    check("each resampled Spearman equals the Spearman of that resample",
          all(abs(S.spearman_resampled(x, y, draw)[i] - S.spearman(x[draw[i]], y[draw[i]])) < 1e-12 for i in range(5)))

    # -- the analysis rules -------------------------------------------------------------------------
    check("Holm on a worked example: p = .01, .04, .03, .005 at .05 rejects exactly the .005 and the .01",
          A.holm([0.01, 0.04, 0.03, 0.005]) == [True, False, False, True], f"{A.holm([0.01, 0.04, 0.03, 0.005])}")
    check("Holm stops at the first failure: .03 then .001 does not rescue the .03", A.holm([0.03, 0.001, 0.04]) == [False, True, False])
    spread = np.array([0.1, 0.2, 0.3, -0.1])
    check("the bootstrap p is twice the smaller tail share", abs(A.bootstrap_p(spread, 100) - 2 * 0.25) < 1e-12,
          f"{A.bootstrap_p(spread, 100)}")
    check("the bootstrap p never falls below one over the number of resamples", A.bootstrap_p(np.ones(50), 10_000) == 1e-4)
    check("the headline set has the sixteen protocol-matched contrasts per both splits (eight per split)", len(A.HEADLINE) == 8
          and all(A.protocol(a) == A.protocol(b) for a, b in A.HEADLINE))
    return 0 if not failures else 1


def ensembits_part() -> int:
    try:
        import numpy as np
        import torch                                     # noqa: F401
        import scipy                                     # noqa: F401
    except ImportError as error:
        print(f"skip: {error}. Build .venvs/ensembits-eval")
        return 77
    sys.path.insert(0, str(PROJECT))
    from ensembits_eval import backbone, model, vendor

    if not vendor.DIRECTORY.is_dir():
        print("skip: vendor/Ensembits is not cloned. python -c 'from ensembits_eval import vendor; vendor.ensure()'")
        return 77
    sys.path.insert(0, str(EXPERIMENT))
    represent = load("represent_ensembits")
    common = load("common")

    crambin = backbone.read_pdb(ROOT / "data" / "samples" / "1crn.pdb").coords.astype(np.float32)[0]
    tokenizer = model.Tokenizer()
    made = represent.represent(tokenizer, crambin)
    encoded = tokenizer.encode(crambin[None])
    books = tokenizer.codebooks
    check("c012 is what the model calls q, the vectors the decoder reads", np.allclose(made["c012"], encoded.q, atol=1e-5))
    check("c0 is the level-0 codebook vector of the level-0 token", np.allclose(made["c0"], books[0][made["tokens"][:, 0]]))
    check("c01 is c0 plus the level-1 codebook vector",
          np.allclose(made["c01"], books[0][made["tokens"][:, 0]] + books[1][made["tokens"][:, 1]], atol=1e-5))
    check("z is the encoder's latent, 128 numbers per residue", made["z"].shape == (46, 128) and np.allclose(made["z"], encoded.z))
    check("one frame is one frame: the representation does not change when the same frame is given twice",
          np.allclose(tokenizer.encode(np.stack([crambin, crambin])).z, encoded.z, atol=1e-4))
    check("a rigid motion changes nothing (the descriptor is invariant, so the benchmark's alignment is too)",
          np.allclose(tokenizer.encode(((crambin @ np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], dtype=np.float32)) + 7.0)[None]).z,
                      encoded.z, atol=1e-3))
    try:
        represent.represent(tokenizer, crambin[:10])
        check("fewer than sixteen residues are refused, in a sentence", False, "no error raised")
    except model.ModelError as error:
        check("fewer than sixteen residues are refused, in a sentence", "16" in str(error), str(error))

    # the frozen README, if it has been frozen: the check that a scoring stage makes
    if common.FROZEN.exists():
        try:
            common.check_frozen()
        except SystemExit as error:
            check("the frozen part of the README is unchanged", False, str(error))
    # the data stage, if it has run: the targets agree with the authors' released ones (README G3)
    if common.TARGETS.exists():
        for split, entry in common.read(common.TARGETS)["splits"].items():
            check(f"G3: {split} targets equal the authors' released ones", entry["max_abs_difference"] <= common.G3_TOLERANCE,
                  f"{entry['max_abs_difference']}")
            check(f"{split} has the pairs the benchmark's own filters keep", entry["n"] == {"fold_switching": 74, "apo_holo": 90}[split],
                  f"{entry['n']}")

    if not BENCHMARK_PYTHON.exists():
        print("skip: .venvs/ensembits-eval-aminoaseed is not built; the metric part did not run")
        return 1 if failures else 77
    done = subprocess.run([str(BENCHMARK_PYTHON), "-I", str(Path(__file__).resolve()), "--metric"], capture_output=True, text=True)
    sys.stdout.write(done.stdout)
    if done.returncode:
        failures.append(f"the metric part failed:\n{done.stderr[-800:]}")
        print(f"FAIL the metric part (return code {done.returncode})\n{done.stderr[-800:]}")
    return 1 if failures else 0


if __name__ == "__main__":
    if sys.argv[1:] == ["--metric"]:
        status = metric_part()
        if status == 0:
            print("ok: the alignment, the Spearman and the analysis rules")
        sys.exit(status)
    status = ensembits_part()
    if status == 0:
        print("ok: experiment 14's checks")
    sys.exit(status)
