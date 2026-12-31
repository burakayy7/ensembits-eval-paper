"""The domain-fit: a stand-in for DynDom, held against structures made to be answered.

Exit 0 pass, 1 fail, 77 skip.

The answers here are made, not remembered: a chain whose second half is turned
by a known angle about a known axis, the same chain turned about the line
joining its halves (a twist), a chain against itself, and a chain moved as one
body. The two real pairs at the end carry only sanity bounds that were written
from memory of the DynDom database and are not references.
"""

from __future__ import annotations

import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT.parents[1]
sys.path.insert(0, str(PROJECT))

try:
    import numpy as np
    from scipy.spatial.transform import Rotation
except ImportError as error:
    print(f"skip: {error}. Build .venvs/ensembits-eval")
    sys.exit(77)

from ensembits_eval import backbone, domains   # noqa: E402

failures = []


def check(name, condition, detail=""):
    if not condition:
        failures.append(f"{name} {detail}".strip())
        print(f"FAIL {name} {detail}")


# -- the Kabsch fit and the rotation vector -----------------------------------
rng = np.random.default_rng(1)
points = rng.normal(size=(30, 3)) * 10
turn = Rotation.from_rotvec(np.radians([20.0, -35.0, 50.0]))
moved = turn.apply(points) + np.array([3.0, -2.0, 7.0])
r, t = domains.kabsch(points, moved)
check("kabsch recovers a rotation and a translation",
      np.allclose(r, turn.as_matrix(), atol=1e-9) and np.allclose(t, [3.0, -2.0, 7.0], atol=1e-9))
mirror = points * np.array([1.0, 1.0, -1.0])
r_m, _ = domains.kabsch(mirror, points)
check("kabsch never returns a reflection", np.isclose(np.linalg.det(r_m), 1.0))
check("a rotation vector is axis times angle in degrees",
      np.allclose(domains.rotation_vectors(turn.as_matrix()), np.degrees(turn.as_rotvec()), atol=1e-9))
batch, _ = domains.kabsch(np.stack([points, points]), np.stack([moved, points]))
check("kabsch is batched", np.allclose(batch[0], turn.as_matrix()) and np.allclose(batch[1], np.eye(3)))


# -- a chain of two helices ----------------------------------------------------
def helix(n, start=0):
    i = np.arange(start, start + n)
    angle = np.radians(100.0) * i
    ca = np.stack([2.3 * np.cos(angle), 2.3 * np.sin(angle), 1.5 * i], 1)
    n_atom = np.stack([1.9 * np.cos(angle - 0.5), 1.9 * np.sin(angle - 0.5), 1.5 * i - 0.6], 1)
    c_atom = np.stack([1.9 * np.cos(angle + 0.5), 1.9 * np.sin(angle + 0.5), 1.5 * i + 0.6], 1)
    return np.stack([n_atom, ca, c_atom], 1)                      # (n, 3, 3)


def two_domains(angle_deg, axis, noise=0.05, n=80):
    """State A: two helices end to end. State B: the second turned by `angle_deg`
    about `axis` through the last CA of the first."""
    a = helix(2 * n)
    hinge = a[n - 1, 1]
    turn = Rotation.from_rotvec(np.radians(angle_deg) * np.asarray(axis, float) / np.linalg.norm(axis))
    b = a.copy()
    b[n:] = turn.apply((a[n:] - hinge).reshape(-1, 3)).reshape(-1, 3, 3) + hinge
    local = np.random.default_rng(2)
    return a + local.normal(scale=noise, size=a.shape), b + local.normal(scale=noise, size=b.shape)


a, b = two_domains(40.0, [1.0, 0.0, 0.0])
fit = domains.fit(a, b)
check("a hinge of 40 degrees is found", fit.found and fit.k == 2, str(fit.note))
if fit.found:
    m = fit.headline
    check("its angle is recovered to 3 degrees", abs(m.angle - 40.0) < 3.0, f"got {m.angle:.1f}")
    check("an axis across the chain is a closure", m.closure_share > 90.0, f"share {m.closure_share:.0f}")
    check("the two domains hold about half the residues each",
          abs(fit.fixed_residues - 80) < 12 and abs(m.residues - 80) < 12,
          f"fixed {fit.fixed_residues}, moving {m.residues}")
    check("the bending residues sit at the junction",
          fit.bending[78:82].all() and not fit.bending[:70].any() and not fit.bending[90:].any(),
          f"bending at {np.flatnonzero(fit.bending).tolist()}")
    check("the ratio of a hinge is well above one", m.ratio > 2.0, f"ratio {m.ratio:.1f}")

a, b = two_domains(30.0, [0.0, 0.0, 1.0])
fit = domains.fit(a, b)
check("a twist of 30 degrees about the chain is found", fit.found)
if fit.found:
    check("its angle is recovered", abs(fit.headline.angle - 30.0) < 3.0, f"got {fit.headline.angle:.1f}")
    check("an axis along the chain is a twist", fit.headline.closure_share < 10.0,
          f"share {fit.headline.closure_share:.0f}")

a, _ = two_domains(0.0, [1.0, 0.0, 0.0])
check("a structure against itself has no dynamic domain", not domains.fit(a, a).found)
body = Rotation.from_rotvec(np.radians([10.0, 25.0, -40.0])).apply(a.reshape(-1, 3)).reshape(a.shape) + 5.0
check("the same chain moved as one body has none", not domains.fit(a, body).found)
a, b = two_domains(0.0, [1.0, 0.0, 0.0], noise=0.3)
check("two noisy copies (0.3 A) of one structure have no dynamic domain", not domains.fit(a, b).found)
a, b = two_domains(3.0, [1.0, 0.0, 0.0], noise=0.05)
check("a 3-degree turn of 80 residues is a dynamic domain (its tip moves 3 A), found at about 3 degrees",
      domains.fit(a, b).found and abs(domains.fit(a, b).headline.angle - 3.0) < 1.5)

a, b = two_domains(40.0, [1.0, 0.0, 0.0])
join = np.ones(len(a) - 1, bool)
join[100] = False
fit = domains.fit(a, b, join)
check("a break in the chain is accepted and no window crosses it",
      fit.windows == len(a) - 4 - 4, f"windows {fit.windows}")
try:
    domains.fit(a, b[:-1])
except domains.DomainError:
    pass
else:
    check("two backbones of different lengths are refused", False)

# -- two real pairs, sanity bounds only ----------------------------------------
PAIRS = [("MBP 1OMP/1ANF", PROJECT / "data/03-hinge-panel/pdb/1OMP.pdb", "A",
          PROJECT / "data/03-hinge-panel/pdb/1ANF.pdb", "A", (20.0, 50.0)),
         ("AdK 4AKE/1AKE", ROOT / "data/inputs/4ake.pdb", "A", ROOT / "data/inputs/1ake.pdb", "A",
          (20.0, 90.0))]
for label, p1, c1, p2, c2, (low, high) in PAIRS:
    if not (p1.is_file() and p2.is_file()):
        print(f"note: {label} not on disk, skipped")
        continue
    s1, s2 = backbone.read_pdb(p1, c1), backbone.read_pdb(p2, c2)
    mapping = backbone.map_residues(s1, s2)
    join = np.diff(mapping.numbers) == 1
    fit = domains.fit(s1.coords[0][mapping.first], s2.coords[0][mapping.second], join)
    check(f"{label}: a dynamic domain is found", fit.found, fit.note)
    if fit.found:
        print(f"  {label}: {fit.k} domains, fixed {fit.fixed_residues} residues; " + "; ".join(
            f"{m.residues} residues turn {m.angle:.1f} deg, ratio {m.ratio:.1f}, closure {m.closure_share:.0f}%"
            for m in fit.motions))
        check(f"{label}: the largest rotation is within the bound written from memory "
              f"({low:.0f} to {high:.0f} degrees)", low <= fit.headline.angle <= high,
              f"got {fit.headline.angle:.1f}")

if failures:
    print(f"\n{len(failures)} failed")
    sys.exit(1)
print("check_domains: passed")
