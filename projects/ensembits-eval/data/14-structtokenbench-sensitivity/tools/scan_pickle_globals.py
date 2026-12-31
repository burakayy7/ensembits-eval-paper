"""List every class a torch.save() archive's pickle would import, WITHOUT
executing it. Used to decide whether the authors' released
`processed_structured_*` files can be loaded with a restricted unpickler.

Usage: python -I scan_pickle_globals.py <file> [...]
"""

import collections
import pickletools
import sys
import zipfile


def scan(path):
    print("=" * 70)
    print(path)
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        print(f"  archive members: {len(names)}")
        print(f"  sample members : {names[:3]} ... {names[-2:]}")
        pkls = [n for n in names if n.endswith(".pkl")]
        print(f"  pickle members : {pkls}")
        for n in pkls:
            data = z.read(n)
            globals_seen = collections.Counter()
            last_strings = []
            for op, arg, pos in pickletools.genops(data):
                if op.name in ("GLOBAL", "STACK_GLOBAL"):
                    if op.name == "GLOBAL":
                        globals_seen[arg] += 1
                    else:
                        # module/name were the two preceding string pushes
                        globals_seen[" ".join(last_strings[-2:])] += 1
                if op.name in ("SHORT_BINUNICODE", "BINUNICODE", "UNICODE",
                               "SHORT_BINSTRING", "BINSTRING"):
                    last_strings.append(str(arg))
                    if len(last_strings) > 4:
                        last_strings.pop(0)
            print(f"  -- {n}: {len(globals_seen)} distinct globals")
            for g, c in globals_seen.most_common():
                print(f"       {c:6d}  {g}")


if __name__ == "__main__":
    for p in sys.argv[1:]:
        scan(p)
