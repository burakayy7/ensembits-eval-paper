# Third-party code and weights

None of this is copied into the repository. Each piece is fetched by the project's own code at the commit named here, or by
hand from the source recorded in the experiment notes, and the code refuses a different version.

| piece | upstream | pinned at | where the pin lives |
|---|---|---|---|
| Ensembits (the tokenizer under evaluation) | `github.com/OliverLaboratory/Ensembits` | commit `99ce2047dbee8f752b50439a29ea6095c93be320`; checkpoint `bioemu_cath_misato_lam10`, `best.pt` SHA-256 `f2023eb670c8d230350a1365aeec62d4d712dce91338442399087178a61d39b4` | `projects/ensembits-eval/ensembits_eval/vendor.py` (fetches the commit into `vendor/Ensembits` on first use, and stops if the commit or the checkpoint hash differs) |
| ESM3 structure encoder | `github.com/evolutionaryscale/esm` | commit `1b3e08025b8fcae39e9c9fe70e1dcde97707ffcd` | `projects/ensembits-eval/experiments/09-arxiv-closure/tokenizers/adapter_esm3.py` |
| AminoAseed (StructTokenBench) | `github.com/KatarinaYuan/StructTokenBench` | commit `2681b240f6a1060291be654c743649d8bfa3985e` | `.../tokenizers/adapter_aminoaseed.py` |
| DPLM-2 | `github.com/bytedance/dplm` | commit `8a2e15e53416b4536f03f79ad1f6f6a9cbd5e19d` | `.../tokenizers/adapter_dplm2.py` |

Licences. Each upstream repository's own licence file is the authority and none is summarised here. As found in the pinned
clones: Ensembits has an MIT `LICENSE` (copyright Carlos Oliver Laboratory); StructTokenBench has an MIT `LICENSE`; DPLM-2 has
an Apache-2.0 `LICENSE`; ESM3's `LICENSE.md` is a table that assigns different agreements to the code on GitHub and to the
model weights. The ESM3 wording, and the way it differs between the pinned commit and the upstream default branch, is recorded
as found in `projects/ensembits-eval/experiments/09-arxiv-closure/tokenizers/esm3.md`; please read it there and at the source
rather than here.

The one file of the author's separate simulation platform that this project's code imports is `assay/ensembles.py` (with its
package `__init__.py`), at the repository root. It is standard-library Python, about 580 lines, copied unchanged. The platform
that produced the implicit-solvent frames is not part of this repository.
