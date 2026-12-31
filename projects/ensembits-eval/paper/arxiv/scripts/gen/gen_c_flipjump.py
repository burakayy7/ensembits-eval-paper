"""Tables of section 4.5 (what a level-0 flip jumps across).

Stored sources, both under results/09-arxiv-closure/:
  rvq04_analysis_all.result.json  the 92 single-frame pairs: flip rate, flip distance, rank among the old code's neighbours, codebook scales
  rvq_md_scores.result.json       the five MD proteins: the same quantities for same-state, between-state, hinge and unchanged residues
"""
from __future__ import annotations
import sys
from pathlib import Path

A = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(A))
import importlib.util as _ilu  # the paper's helper module is loaded by path (as experiments/09 does), not as an installed package
_spec = _ilu.spec_from_file_location("common", Path(__file__).resolve().parents[1] / "common.py")
_common = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_common)
RESULTS, T, f, write_table, read_json = _common.RESULTS, _common.T, _common.f, _common.write_table, _common.read_json

R9 = RESULTS / "09-arxiv-closure"
PROTEINS = [("adk", "AdK"), ("arf6", "ARF6"), ("livbp", "LIVBP"), ("eftu", "EF-Tu"), ("pgk", "PGK")]
KINDS = [("same_state", "replicas of one state"), ("between_state", "between states, all residues"),
         ("between_state_hinge", "between states, hinge residues"),
         ("between_state_unchanged", "between states, unchanged residues")]


def exp04(x):
    rows = []
    for group in ("X-ray", "cryo-EM"):
        fd = x["groups"][group]["flip_distance"]
        for kind, name in (("control", "controls"), ("mover", "movers")):
            d = fd[kind]
            rows.append([f"{group}, {name}", f"{d['flips']:,}", f(d["flip_rate"], 3),
                         f"{f(d['distance_median'], 2)} [{f(d['distance_q1'], 2)}, {f(d['distance_q3'], 2)}]",
                         f(d["per_pair_median_distance"]["median"], 2),
                         f(d["share_rank_le_1"], 3), f(d["share_rank_le_3"], 3), f(d["share_rank_le_10"], 3)])
    sc = x["codebook_scales"]
    one = x["groups"]["X-ray"]["flip_distance"]["control"]
    write_table(
        "c_flipjump_exp04",
        "How far a level-0 flip goes in experiment 04, over the flipped residues only. Distances are in the units of the codebook "
        "vectors, whose own scales, computed from the level-0 codebook alone and not from any flip, are: median distance from a code to "
        f"its nearest other code {f(sc['nearest'], 2)}, median distance between two codes {f(sc['pair'], 2)}, and the geometric mean of "
        f"those two, {f(sc['midpoint'], 2)}, which is the pre-registered cut between a small and a large flip. The rank is the position of "
        "the new code among the old code's 2{,}047 neighbours; the chance of landing in the 1, 3 and 10 nearest is "
        f"{f(one['chance_rank_le_1'], 4)}, {f(one['chance_rank_le_3'], 4)} and {f(one['chance_rank_le_10'], 4)}. Every group here is, by "
        "the pre-registered convention, a group of neighbour-code flips.",
        "flipjump-exp04",
        ["data", "flips", "flip rate", "median [q1, q3]", "median of pair medians",
         "rank $\\le 1$", "rank $\\le 3$", "rank $\\le 10$"],
        rows, colspec="lrrlrrrr", size="scriptsize", long=True,
        note="Source: \\code{rvq04_analysis_all.result.json}.")


def md(scores):
    rows = []
    for key, name in PROTEINS:
        fd = scores["proteins"][key]["flip_distance"]["P10"]
        for kind, label in KINDS:
            d = fd[kind]
            rows.append([name, label, f"{d['flips']:,}", f(d["flip_rate"], 2), f(d["distance_median"], 2),
                         f(d["share_rank_le_3"], 2), f(d["share_rank_le_10"], 2)])
    write_table(
        "c_flipjump_md",
        "Level-0 flip distances in the five MD proteins at $P=10$, even frames, pooled over the pairs of ensembles: between replicas of "
        "one state, between the two states over all residues, and between the two states at hinge and at backbone-unchanged residues. "
        "Distances are in codebook units (nearest-code 3.58, cut 7.31, median pair 14.95); the chance of landing in the 3 and 10 nearest "
        "codes is 0.0015 and 0.0049. The same quantities at $P=1$ and $P=5$ are in the stored report.",
        "flipjump-md",
        ["protein", "pairs of ensembles", "flips", "flip rate", "median distance", "rank $\\le 3$", "rank $\\le 10$"],
        rows, colspec="llrrrrr", size="scriptsize",
        note="Source: \\code{rvq_md_scores.result.json}.")


def main():
    x = read_json(R9 / "rvq04_analysis_all.result.json")
    scores = read_json(R9 / "rvq_md_scores.result.json")
    exp04(x)
    md(scores)
    # prose numbers, printed so that they can be read off the stored files rather than retyped from the post
    for group in ("X-ray", "cryo-EM"):
        e = x["groups"][group]["flip_distance"]["mover_median_exceeds_control"]
        print(f"  {group}: mover median exceeds control AUC {e['auc']:.3f} [{e['interval'][0]:.3f}, {e['interval'][1]:.3f}]")
    for key, name in PROTEINS:
        fd = scores["proteins"][key]["flip_distance"]["P10"]
        print(f"  {name}: same {fd['same_state']['distance_median']:.2f}, hinge {fd['between_state_hinge']['distance_median']:.2f} "
              f"(n {fd['between_state_hinge']['flips']}, rank<=10 {fd['between_state_hinge']['share_rank_le_10']:.2f}), "
              f"unchanged {fd['between_state_unchanged']['distance_median']:.2f}, "
              f"same-state rank<=10 {fd['same_state']['share_rank_le_10']:.2f}")


if __name__ == "__main__":
    main()
