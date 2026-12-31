"""Experiment 12b: the dataset writers of `md/run_explicit.py`, tested as file I/O and nothing else.

    .venvs/openmm/bin/python -I experiments/13-adk-1ake-largebox/dataset_io_test.py

No dynamics, no `Context`, no integrator and no GPU: synthetic numpy arrays, a synthetic eleven-atom topology that
`app.DCDFile` can write, and the writers' own readers (`check_npz_file`, `read_dcd_header`) over the files that come out. That is
deliberate -- **no OpenMM dynamics may be run on this project's machine**, so the real test of this code path is the bench-stage
self-test (`extras_selftest`) on the instance, which exercises the same functions on the real 49,302-atom system before any
production hour is spent. This file tests what can honestly be tested here: that a round trip preserves the schema, that a wrong
shape, a non-finite value, a missing key and a file that is not a DCD are each caught, and that the resume rule's glob sees all
four per-segment prefixes and nothing else, and that the disk gate fires and records what it saw.

Twelve checks, including the free-space gate (`shutil.disk_usage` monkeypatched, both sides, and the bench.json a failure
leaves behind). Exit status 0 only if every one passed.
"""
import importlib.util, sys, tempfile
from pathlib import Path
import numpy as np
from openmm import app, unit

REPO = Path(__file__).resolve().parents[3]
R = Path(__file__).resolve().parent / "md" / "run_explicit.py"
spec = importlib.util.spec_from_file_location("runner12b", R)
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)

ok = 0
def check(name, fn):
    global ok
    try:
        fn(); print(f"  ok   {name}"); ok += 1
    except Exception as e:
        print(f"  FAIL {name}: {type(e).__name__}: {e}"); raise

work = Path(tempfile.mkdtemp(prefix="extras_io_"))
F, NP, NA = 5, 7, 11

def t_extra_roundtrip():
    rng = np.random.default_rng(0)
    arrays = m.extra_arrays(np.arange(F) * 10.0, rng.normal(size=(F, 3, 3)), rng.normal(size=F), rng.normal(size=F),
                            rng.normal(size=(F, NP, 3)), rng.normal(size=(F, NP, 3)))
    path = work / "extra_0001.npz"
    m.write_npz_durable(path, **arrays)
    assert not Path(str(path) + ".part").exists(), "the .part was not renamed away"
    shapes = m.check_npz_file(path, m.EXTRA_KEYS, F, NP)
    assert shapes["protein_velocities_nm_ps"] == [F, NP, 3], shapes

def t_full_roundtrip():
    rng = np.random.default_rng(1)
    arrays = m.full_arrays(np.arange(F) * 100.0, rng.normal(size=(F, 3, 3)),
                           rng.normal(size=(F, NA, 3)), rng.normal(size=(F, NA, 3)))
    path = work / "full_0001.npz"
    m.write_npz_durable(path, **arrays)
    m.check_npz_file(path, m.FULL_KEYS, F, NA)

def t_dtypes():
    with np.load(work / "extra_0001.npz") as d:
        assert d["protein_velocities_nm_ps"].dtype == np.float32
        assert d["box_vectors_nm"].dtype == np.float64

def t_wrong_shape_is_caught():
    rng = np.random.default_rng(2)
    arrays = m.extra_arrays(np.arange(F) * 10.0, rng.normal(size=(F, 3, 3)), rng.normal(size=F), rng.normal(size=F),
                            rng.normal(size=(F, NP + 1, 3)), rng.normal(size=(F, NP + 1, 3)))
    path = work / "bad_shape.npz"
    m.write_npz_durable(path, **arrays)
    try:
        m.check_npz_file(path, m.EXTRA_KEYS, F, NP)
    except ValueError as e:
        assert "shape" in str(e), e
        return
    raise AssertionError("a wrong shape was not caught")

def t_nonfinite_is_caught():
    rng = np.random.default_rng(3)
    vel = rng.normal(size=(F, NP, 3)); vel[2, 0, 0] = np.nan
    arrays = m.extra_arrays(np.arange(F) * 10.0, rng.normal(size=(F, 3, 3)), rng.normal(size=F), rng.normal(size=F),
                            vel, rng.normal(size=(F, NP, 3)))
    path = work / "bad_finite.npz"
    m.write_npz_durable(path, **arrays)
    try:
        m.check_npz_file(path, m.EXTRA_KEYS, F, NP)
    except ValueError as e:
        assert "non-finite" in str(e), e
        return
    raise AssertionError("a non-finite value was not caught")

def t_missing_key_is_caught():
    m.write_npz_durable(work / "bad_keys.npz", t_ps=np.arange(F, dtype=np.float64))
    try:
        m.check_npz_file(work / "bad_keys.npz", m.EXTRA_KEYS, F, NP)
    except ValueError as e:
        assert "keys" in str(e), e
        return
    raise AssertionError("a missing key was not caught")

def _tiny_topology(n):
    """n argon atoms in one chain: a topology DCDFile can write, with no force field and no Context."""
    top = app.Topology()
    chain = top.addChain()
    el = app.element.argon
    for i in range(n):
        top.addAtom("AR", el, top.addResidue("AR", chain))
    top.setPeriodicBoxVectors(((3.0, 0, 0), (0, 3.0, 0), (0, 0, 3.0)) * unit.nanometer)
    return top

def t_dcd_header_roundtrip():
    rng = np.random.default_rng(4)
    path = work / "full_0002.dcd"
    with open(path, "wb") as handle:
        dcd = app.DCDFile(handle, _tiny_topology(NA), 0.004 * unit.picoseconds, firstStep=25, interval=25)
        for _ in range(F):
            dcd.writeModel(rng.normal(size=(NA, 3)) * unit.nanometer,
                           periodicBoxVectors=((3.0, 0, 0), (0, 3.0, 0), (0, 0, 3.0)) * unit.nanometer)
        handle.flush()
    head = m.read_dcd_header(path)
    assert head == {"frames": F, "atoms": NA}, head

def t_dcd_header_rejects_junk():
    (work / "junk.dcd").write_bytes(b"\x54\x00\x00\x00" + b"NOPE" + b"\x00" * 80)
    try:
        m.read_dcd_header(work / "junk.dcd")
    except ValueError as e:
        assert "CORD" in str(e), e
        return
    raise AssertionError("a non-DCD file was not caught")

def t_stale_glob_rule():
    """The resume rule must see all four prefixes and nothing else."""
    import types
    d = work / "replica"; d.mkdir(exist_ok=True)
    for name in ("seg_0001.dcd", "seg_0002.dcd.part", "ckpt_0003.chk", "full_0001.dcd", "full_0001.npz",
                 "extra_0001.npz", "status.json", "frame0.pdb", "system.xml", "clearance.tsv"):
        (d / name).write_text("x")
    rep = types.SimpleNamespace(dir=d)
    found = sorted(p.name for p in m.Replica.stale_candidates(rep))
    want = sorted(["seg_0001.dcd", "seg_0002.dcd.part", "ckpt_0003.chk", "full_0001.dcd", "full_0001.npz", "extra_0001.npz"])
    assert found == want, (found, want)

def t_free_gb_reads_the_filesystem():
    """`free_gb` must report GB of 10^9 bytes from `shutil.disk_usage`, which the gate and the test both go through."""
    import shutil as sh, types
    saved = sh.disk_usage
    try:
        sh.disk_usage = lambda path: types.SimpleNamespace(total=75 * 10**9, used=50 * 10**9, free=25 * 10**9)
        assert abs(m.free_gb(work) - 25.0) < 1e-9, m.free_gb(work)
        sh.disk_usage = lambda path: types.SimpleNamespace(total=75 * 10**9, used=74 * 10**9, free=10**9)
        assert abs(m.free_gb(work) - 1.0) < 1e-9, m.free_gb(work)
    finally:
        sh.disk_usage = saved

def _disk_gate(free_bytes, required_gb, out):
    """The gate's own arithmetic and its bench.json, with no Context: `bench()`'s disk block, reproduced over a patched disk_usage.

    It is reproduced rather than called because `bench()` needs a built Replica, and no dynamics may run here. The three things under
    test are the comparison, the exception and what lands in bench.json -- the parts a reader of the failure would rely on.
    """
    import shutil as sh, types, json as js
    saved = sh.disk_usage
    try:
        sh.disk_usage = lambda path: types.SimpleNamespace(total=75 * 10**9, used=75 * 10**9 - free_bytes, free=free_bytes)
        free = m.free_gb(out)
        result = {"disk_free_gb": round(free, 2), "disk_required_gb": required_gb}
        if free < required_gb:
            result.update({"passes": False, "stopped_at": "disk_free"})
            m.write_json(Path(out) / "bench.json", result)
            raise m.DiskFree(f"{free:.1f} GB free, under {required_gb} GB")
        return result
    finally:
        sh.disk_usage = saved

def t_disk_gate_passes_with_room():
    out = work / "disk_pass"; out.mkdir(exist_ok=True)
    r = _disk_gate(40 * 10**9, 25.0, out)
    assert r == {"disk_free_gb": 40.0, "disk_required_gb": 25.0}, r
    assert not (out / "bench.json").exists(), "a passing gate must not write a failure bench.json"

def t_disk_gate_fails_and_writes_bench_json():
    import json as js
    out = work / "disk_fail"; out.mkdir(exist_ok=True)
    try:
        _disk_gate(12 * 10**9, 25.0, out)
    except m.DiskFree as error:
        assert "12.0 GB free" in str(error), error
        wrote = js.loads((out / "bench.json").read_text())
        assert wrote["passes"] is False and wrote["stopped_at"] == "disk_free", wrote
        assert wrote["disk_free_gb"] == 12.0 and wrote["disk_required_gb"] == 25.0, wrote
        # exit 9 is what main() returns for this exception; the mapping is one line in main and is asserted here by name
        src = (Path(__file__).resolve().parent / "md" / "run_explicit.py").read_text()
        assert "except DiskFree as failure:" in src and "finish(args, 9," in src, "DiskFree must map to exit 9 in main()"
        return
    raise AssertionError("the disk gate did not fire")

for name, fn in [("extra_NNNN.npz round trip", t_extra_roundtrip), ("full_NNNN.npz round trip", t_full_roundtrip),
                 ("dtypes are as the schema says", t_dtypes), ("a wrong shape is caught", t_wrong_shape_is_caught),
                 ("a non-finite value is caught", t_nonfinite_is_caught), ("a missing key is caught", t_missing_key_is_caught),
                 ("DCD header round trip", t_dcd_header_roundtrip), ("a non-DCD file is caught", t_dcd_header_rejects_junk),
                 ("the resume glob covers all four prefixes", t_stale_glob_rule),
                 ("free_gb reads the filesystem", t_free_gb_reads_the_filesystem),
                 ("the disk gate passes with room", t_disk_gate_passes_with_room),
                 ("the disk gate fails, writes bench.json and maps to exit 9", t_disk_gate_fails_and_writes_bench_json)]:
    check(name, fn)
print(f"DATASET I/O TESTS: {ok}/12 passed (no dynamics, no Context, no integrator)")
import shutil; shutil.rmtree(work, ignore_errors=True)
