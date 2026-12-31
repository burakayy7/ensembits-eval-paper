"""Domain motion between two conformations of one chain: a documented stand-in for DynDom.

DynDom (Hayward and Berendsen, Proteins 1998) is not installable here (see the
README of experiment 04), so this is the same idea written down in full and kept
small. Nothing here uses the tokenizer, so what it finds about a pair of
structures is a fair thing to ask the tokenizer about.

1. For every window of `WINDOW` consecutive residues the best superposition of
   its N, CA, C atoms from state A onto state B gives a rotation vector (axis
   times angle). It belongs to the window's central residue.
2. k-means over those vectors (k = 2 to `K_MAX`, `RESTARTS` restarts, k-means++,
   seed `SEED`) groups residues that turn alike. A run of fewer than
   `MIN_SEGMENT` residues is set aside, as is a group of fewer than
   `MIN_DOMAIN` residues.
3. The largest group is the *fixed* domain. For every other domain the screw
   motion relative to it (after the fixed domains are superposed) is the angle,
   the translation along the axis, and the axis.
4. A pair of domains is *dynamic* if the displacement of the smaller one's CA atoms
   from the rotation about the screw axis alone (**external**) is at least its own
   deviation after its own best fit (**internal**): ratio >= `RATIO_MIN`. Every pair
   of kept domains has to satisfy this, otherwise a rigid domain split in two
   would pass at any k. k is the largest value in 2 to `K_MAX` where it holds
   for all of them.
5. **Closure share** is 100 sin^2(phi), phi the angle between the screw axis and
   the line joining the two domains' centres of mass in state A: 100 for an axis
   perpendicular to that line (a hinge closing), 0 for one along it (a twist).
   This project's own definition, not DynDom's percentage.
6. **Bending residues** are those within two positions of a junction between two
   different domains' segments, and the residues between them.

"None found" is a result: a pair of structures with no dynamic domain. Every
number is in degrees and angstroms.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

WINDOW = 5
MIN_SEGMENT = 5
MIN_DOMAIN = 20
RATIO_MIN = 1.0
K_MAX = 5
RESTARTS = 20
SEED = 0
BEND_REACH = 2


class DomainError(Exception):
    """The domain motion cannot be worked out as asked, and why."""


def kabsch(p: np.ndarray, q: np.ndarray):
    """Rotation R and translation t with q ~ p @ R.T + t, least squares over the
    points on the second-to-last axis. Batched: (..., n, 3) in, (..., 3, 3) and
    (..., 3) out."""
    p, q = np.asarray(p, float), np.asarray(q, float)
    pc, qc = p.mean(-2, keepdims=True), q.mean(-2, keepdims=True)
    h = np.einsum("...ni,...nj->...ij", p - pc, q - qc)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.swapaxes(-1, -2) @ u.swapaxes(-1, -2)))
    d = np.where(d == 0, 1.0, d)
    fix = np.ones(h.shape[:-2] + (3,))
    fix[..., 2] = d
    r = np.einsum("...ji,...j,...kj->...ik", vt, fix, u)     # V diag(1,1,d) U^T
    t = qc[..., 0, :] - np.einsum("...ij,...j->...i", r, pc[..., 0, :])
    return r, t


def rotation_vectors(r: np.ndarray) -> np.ndarray:
    """(..., 3) axis times angle in degrees, angle 0..180, from (..., 3, 3)."""
    from scipy.spatial.transform import Rotation
    flat = np.asarray(r, float).reshape(-1, 3, 3)
    return np.degrees(Rotation.from_matrix(flat).as_rotvec()).reshape(np.shape(r)[:-2] + (3,))


def _kmeans(x: np.ndarray, k: int, rng) -> np.ndarray:
    """Labels of k-means with k-means++ starts and `RESTARTS` restarts: the one
    with the least within-cluster sum of squares, empty clusters refilled."""
    best, best_cost = None, np.inf
    for _ in range(RESTARTS):
        centres = [x[rng.integers(len(x))]]
        for _ in range(1, k):
            d2 = np.min([((x - c) ** 2).sum(1) for c in centres], axis=0)
            total = d2.sum()
            centres.append(x[rng.choice(len(x), p=d2 / total)] if total > 0
                           else x[rng.integers(len(x))])
        centres = np.array(centres)
        labels = np.zeros(len(x), int)
        for _ in range(100):
            labels = np.argmin(((x[:, None, :] - centres[None]) ** 2).sum(-1), axis=1)
            new = np.array([x[labels == j].mean(0) if (labels == j).any() else centres[j]
                            for j in range(k)])
            if np.allclose(new, centres, atol=1e-9):
                break
            centres = new
        cost = ((x - centres[labels]) ** 2).sum()
        if cost < best_cost - 1e-12:
            best, best_cost = labels.copy(), cost
    return best


def _segments(labels: np.ndarray):
    """(start, stop, label) of runs of equal label, in sequence order."""
    out, start = [], 0
    for i in range(1, len(labels) + 1):
        if i == len(labels) or labels[i] != labels[start]:
            out.append((start, i, int(labels[start])))
            start = i
    return out


@dataclass(frozen=True)
class Motion:
    """One domain's motion relative to the fixed one."""
    residues: int
    ranges: tuple               # ((first index, last index), ...) into the compared residues
    angle: float                # degrees
    translation: float          # angstrom along the screw axis
    ratio: float                # external / internal displacement, against the fixed domain
    closure_share: float        # 0..100, see the module's docstring
    axis: tuple


@dataclass(frozen=True)
class DomainFit:
    found: bool
    k: int                      # domains kept; 0 when none found
    fixed_residues: int
    motions: tuple              # of `Motion`, largest angle first
    labels: np.ndarray          # (L,) domain per residue, -1 unassigned; 0 is the fixed domain
    bending: np.ndarray         # (L,) bool
    note: str = ""
    windows: int = 0

    @property
    def headline(self):
        return self.motions[0] if self.motions else None


def _pair_motion(x_a, x_b, fixed, moving):
    """The screw motion of `moving` relative to `fixed` (index arrays into the
    CA coordinates of states A and B), and the ratio of external to internal
    displacement of the moving one."""
    r_f, t_f = kabsch(x_b[fixed], x_a[fixed])                 # B onto A over the fixed domain
    b_in_a = x_b @ r_f.T + t_f
    r, t = kabsch(x_a[moving], b_in_a[moving])                # the moving domain, A onto B
    rotvec = rotation_vectors(r)
    angle = float(np.linalg.norm(rotvec))
    axis = rotvec / angle if angle > 1e-9 else np.array([0.0, 0.0, 1.0])
    along = float(axis @ t)
    moved = x_a[moving] @ r.T + t
    external = np.sqrt(((moved - along * axis - x_a[moving]) ** 2).sum(1).mean())
    internal = np.sqrt(((moved - b_in_a[moving]) ** 2).sum(1).mean())
    ratio = float(external / internal) if internal > 1e-9 else float("inf")
    joining = x_a[moving].mean(0) - x_a[fixed].mean(0)
    joining = joining / np.linalg.norm(joining)
    closure = 100.0 * (1.0 - float(axis @ joining) ** 2)
    return angle, along, ratio, closure, tuple(float(v) for v in axis)


def _ranges(indices: np.ndarray):
    out, start, prev = [], None, None
    for i in indices.tolist():
        if start is None:
            start = prev = i
        elif i == prev + 1:
            prev = i
        else:
            out.append((start, prev))
            start = prev = i
    if start is not None:
        out.append((start, prev))
    return tuple(out)


def fit(a: np.ndarray, b: np.ndarray, join: np.ndarray | None = None) -> DomainFit:
    """Domain motion from state A to state B. `a`, `b`: (L, 3, 3) N/CA/C of the
    same L residues. `join`: (L-1,) bool, True where residue i and i+1 are
    bonded neighbours in both structures (a window may not cross a False)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape or a.ndim != 3 or a.shape[1:] != (3, 3):
        raise DomainError(f"expected two (L, 3, 3) backbones of one shape, got {a.shape} and {b.shape}")
    length = len(a)
    join = np.ones(length - 1, bool) if join is None else np.asarray(join, bool)
    if join.shape != (length - 1,):
        raise DomainError(f"join has shape {join.shape}, expected {(length - 1,)}")
    half = WINDOW // 2
    centres = np.array([i for i in range(half, length - half)
                        if join[i - half:i + half].all()], int)
    empty = DomainFit(False, 0, 0, (), np.full(length, -1), np.zeros(length, bool),
                      "too few residues in windows", len(centres))
    if len(centres) < 2 * MIN_DOMAIN:
        return empty
    idx = centres[:, None] + np.arange(-half, half + 1)[None]
    pa = a[idx].reshape(len(centres), -1, 3)
    pb = b[idx].reshape(len(centres), -1, 3)
    r, _ = kabsch(pa, pb)
    vectors = rotation_vectors(r)
    ca_a, ca_b = a[:, 1], b[:, 1]

    rng = np.random.default_rng(SEED)
    chosen = None
    for k in range(2, K_MAX + 1):
        if len(np.unique(vectors.round(6), axis=0)) < k:
            break
        window_labels = _kmeans(vectors, k, rng)
        labels = np.full(length, -1)
        labels[centres] = window_labels
        # residues outside any window (ends, next to a gap) take the nearest window's label
        # within `half` positions, along the chain and not across a break
        for i in np.flatnonzero(labels < 0):
            for step in range(1, half + 1):
                for j in (i - step, i + step):
                    if 0 <= j < length and labels[j] >= 0 and join[min(i, j):max(i, j)].all():
                        labels[i] = labels[j]
                        break
                if labels[i] >= 0:
                    break
        for start, stop, label in _segments(labels):
            if label >= 0 and stop - start < MIN_SEGMENT:
                labels[start:stop] = -1
        sizes = {int(j): int((labels == j).sum()) for j in range(k)}
        kept = [j for j, n in sorted(sizes.items(), key=lambda kv: -kv[1]) if n >= MIN_DOMAIN]
        if len(kept) < 2:
            continue
        ok = True
        for ia in range(len(kept)):
            for ib in range(ia + 1, len(kept)):
                big = np.flatnonzero(labels == kept[ia])
                small = np.flatnonzero(labels == kept[ib])
                if _pair_motion(ca_a, ca_b, big, small)[2] < RATIO_MIN:
                    ok = False
        if ok:
            chosen = (k, labels, kept)
    if chosen is None:
        return DomainFit(False, 0, 0, (), np.full(length, -1), np.zeros(length, bool),
                         "no k in 2.. with every pair of domains dynamic", len(centres))
    k, labels, kept = chosen
    renamed = np.full(length, -1)
    for new, old in enumerate(kept):
        renamed[labels == old] = new
    fixed = np.flatnonzero(renamed == 0)
    motions = []
    for new in range(1, len(kept)):
        members = np.flatnonzero(renamed == new)
        angle, along, ratio, closure, axis = _pair_motion(ca_a, ca_b, fixed, members)
        motions.append(Motion(int(len(members)), _ranges(members), angle, along, ratio, closure, axis))
    motions.sort(key=lambda m: -m.angle)
    # bending residues: around a change from one kept domain to another along the chain
    bending = np.zeros(length, bool)
    assigned = np.flatnonzero(renamed >= 0)
    for before, after in zip(assigned[:-1], assigned[1:]):
        if renamed[before] != renamed[after]:
            bending[max(before - BEND_REACH, 0):min(after + BEND_REACH, length - 1) + 1] = True
    return DomainFit(True, len(kept), int(len(fixed)), tuple(motions), renamed, bending, "",
                     len(centres))
