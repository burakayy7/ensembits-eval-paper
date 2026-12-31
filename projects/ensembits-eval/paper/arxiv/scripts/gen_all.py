"""Run every table/figure generator under gen/ (each exposes main()). Interpreter: .venvs/ensembits-eval/bin/python -I (from the repository root)."""
import importlib.util, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
failed = []
for p in sorted((HERE / "gen").glob("gen_*.py")):
    spec = importlib.util.spec_from_file_location(p.stem, p)
    mod = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
        mod.main()
        print("ok  ", p.name)
    except Exception as e:                       # report and go on: one broken generator must not hide the others
        failed.append(p.name); print("FAIL", p.name, type(e).__name__, e)
sys.exit(1 if failed else 0)
