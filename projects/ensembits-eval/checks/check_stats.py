"""Holm-Bonferroni, the exact sign-flip test, Fisher's method and the bootstrap p (experiment 09).

Exit 0 pass, 1 fail, 77 skip. Each against an answer worked by hand or an independent formula.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))

try:
    import numpy as np
    import scipy                                         # noqa: F401
    import torch                                         # noqa: F401
except ImportError as error:
    print(f"skip: {error}. Build .venvs/ensembits-eval")
    sys.exit(77)

from ensembits_eval import stats                         # noqa: E402

failures = []


def check(name, condition, detail=""):
    if not condition:
        failures.append(f"{name} {detail}".strip())
        print(f"FAIL {name} {detail}")


# Holm on the textbook example: p = 0.01, 0.04, 0.03, 0.005 (m = 4)
# sorted 0.005, 0.01, 0.03, 0.04 -> x4 = 0.02, x3 = 0.03, x2 = 0.06, x1 = 0.04 -> running max 0.02, 0.03, 0.06, 0.06
got = stats.holm([0.01, 0.04, 0.03, 0.005])
check("Holm adjusted p, by hand", [round(g["adjusted"], 10) for g in got] == [0.03, 0.06, 0.06, 0.02], [g["adjusted"] for g in got])
check("Holm rejects at 0.05 exactly the two smallest", [g["reject"] for g in got] == [True, False, False, True])
check("Holm ranks", [g["rank"] for g in got] == [2, 4, 3, 1])
check("Holm never exceeds 1", all(g["adjusted"] <= 1 for g in stats.holm([0.6, 0.7, 0.9])))
check("Holm of one p is itself", stats.holm([0.03])[0]["adjusted"] == 0.03)
check("Holm is never below the raw p", all(g["adjusted"] >= g["p"] for g in stats.holm([0.001, 0.2, 0.04, 0.5])))
try:
    stats.holm([0.2, 1.4])
except ValueError:
    pass
else:
    check("a p above 1 is refused", False)

# sign-flip, exact: values (1, 1, 1, 1): means over 16 patterns; only all-plus and all-minus reach |mean| = 1 -> p = 2/16
got = stats.sign_flip_p([1, 1, 1, 1])
check("four equal values: two-sided p is 2/16", abs(got["p"] - 0.125) < 1e-12 and got["exact"], got)
check("the smallest possible two-sided p over four values is 2/16", abs(got["smallest_possible"] - 0.125) < 1e-12)
check("one-sided p of four equal values is 1/16", abs(stats.sign_flip_p([1, 1, 1, 1], two_sided=False)["p"] - 0.0625) < 1e-12)
got = stats.sign_flip_p([3, -1, 2])          # means over 8 patterns: 4/3, 2/3(3-1... computed below
signs = [(a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
means = [abs(a * 3 + b * -1 + c * 2) / 3 for a, b, c in signs]
check("three values, by enumeration", abs(got["p"] - sum(m >= abs(4 / 3) - 1e-12 for m in means) / 8) < 1e-12, got)
check("a zero-mean set has p 1", stats.sign_flip_p([1, -1])["p"] == 1.0)
big = stats.sign_flip_p(np.full(24, 0.5), seed=1)
check("above the exact limit it is Monte Carlo and still tiny for a unanimous set", not big["exact"] and big["p"] < 1e-4, big)
check("Monte Carlo is seeded", stats.sign_flip_p(np.linspace(-1, 2, 24), seed=5)["p"] == stats.sign_flip_p(np.linspace(-1, 2, 24), seed=5)["p"])

# Fisher: two p of 0.05 -> -2 (2 ln 0.05) = 11.98, chi-squared 4 dof survival = (1 + x/2) exp(-x/2)
x = -4 * math.log(0.05)
check("Fisher against the closed form for 2 degrees of freedom each", abs(stats.fisher([0.05, 0.05])["p"] - (1 + x / 2) * math.exp(-x / 2)) < 1e-12)
check("Fisher of one p is itself", abs(stats.fisher([0.2])["p"] - 0.2) < 1e-12)
try:
    stats.fisher([0.0, 0.5])
except ValueError:
    pass
else:
    check("Fisher refuses a p of 0", False)

# bootstrap p: two clearly different measures give a small p, two identical ones give p near 1
rng = np.random.default_rng(0)
m1, c1 = rng.normal(2, 1, 30), rng.normal(0, 1, 30)
got = stats.bootstrap_auc_difference_p(m1, c1, rng.normal(0, 1, 30), rng.normal(0, 1, 30), draws=1000)
check("a measure that separates against one that does not: small p", got["p"] < 0.01 and got["difference"] > 0.2, got)
got = stats.bootstrap_auc_difference_p(m1, c1, m1, c1, draws=500)
check("the same measure against itself: difference 0, p 1", got["difference"] == 0 and got["p"] == 1.0, got)

if failures:
    print(f"{len(failures)} failed")
    sys.exit(1)
print("check_stats: passed")
