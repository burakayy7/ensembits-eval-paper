"""Does the Ensembits tokenizer say something true about multi-conformation ensembles?

Frames come from the platform (`frames.py`), become backbone arrays
(`backbone.py`), go through the published tokenizer and the tokens are compared
(`compare.py`). The tokenizer is the authors' code, pinned by commit and by
checkpoint hash in `vendor.py`: `tokenizer.py` runs their inference script for
the tokens, and `model.py` opens the same model up (encoder, the three
codebooks, decoder).
"""
