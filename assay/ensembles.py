"""The frames a run kept, written down so that something else can use them.

This is **the one module a project may import.** A project that turns frames
into something -- a tokenizer's input, a clustering, a figure -- needs to know
which files hold the frames, which atoms they hold, how far apart in time they
are, and exactly which run made them. This module is that, with nothing else
in it, and it imports nothing outside the standard library, so the project's
own environment (which has torch, or mdtraj, or whatever the project needs)
can import it without installing anything here.

    from assay import ensembles

    found = ensembles.find(label="1crn")          # newest first, sealed only
    ensemble = ensembles.load("run_0022_1crn_sample")
    ensemble.topology                             # a Path: protein atoms, in order
    for member in ensemble.members:               # one per replica
        member.path, member.frames, member.spacing_ps
    ensemble.spec_hash, ensemble.code_rev         # write these in your results

What is in a manifest, and who writes which part
------------------------------------------------

`out/ensemble.json` is written twice. The adapter (`openmm.sample`) writes what
only it knows: which file holds which replica, how many frames, how far apart,
which atoms. The orchestrator then **seals** it, which adds what only it knows
-- the run id, the spec hash, the code revision, the settings -- and the size
and SHA-256 of every file, after checking that the files are really there and
that each trajectory's own header agrees with the manifest about how many
frames and atoms it holds. A manifest that is not sealed is not listed and not
loaded: a trajectory left on a GPU box, or cut short by a full disk, is a
sentence at the keyboard rather than a wrong number three steps downstream.

The format is versioned (`FORMAT`). A change that would break a reader raises
the number, and `tools/check_core.py` pins the shape, so the change cannot be
made by accident.

What a manifest does not say
----------------------------

It does not carry the verdict, because a verdict can be re-formed against new
limits and a manifest is never rewritten for that. `Ensemble.verdict` reads
the run's record when asked. It does not promise the frames are re-imaged:
`imaging` says what was done to the coordinates, and for a complex in explicit
solvent the answer is nothing.
"""

from __future__ import annotations

import hashlib
import json
import os
import struct
import time
from dataclasses import dataclass, field
from pathlib import Path

FORMAT = 1
MANIFEST = "ensemble.json"
OUT = "out"

# Written in the manifest and checked on reading, so a file from some later
# version of this format is refused by name instead of half-understood.
KINDS = ("md",)


class EnsembleError(Exception):
    """Something about a manifest or its files that a person can act on."""


@dataclass
class Member:
    """One trajectory: one replica of one run."""
    name: str
    replica: int
    seed: object
    path: Path
    frames: int
    spacing_ps: float
    first_ps: float
    periodic_box: bool = False
    bytes: int = 0
    sha256: str = ""

    def to_dict(self) -> dict:
        out = dict(self.__dict__)
        out["path"] = str(self.path)
        return out


@dataclass
class Ensemble:
    manifest: Path
    run: Path
    format: int
    kind: str
    label: str
    topology: Path
    atoms: int
    residues: int
    chains: list
    members: list
    imaging: str
    units: dict
    time_zero: str = ""
    notes: list = field(default_factory=list)
    provenance: dict = field(default_factory=dict)
    sealed: bool = False
    topology_sha256: str = ""

    @property
    def run_id(self) -> str:
        return str(self.provenance.get("run") or self.run.name)

    @property
    def spec_hash(self) -> str:
        return str(self.provenance.get("spec_hash") or "")

    @property
    def code_rev(self) -> str:
        return str(self.provenance.get("code_rev") or "")

    @property
    def frames(self) -> int:
        return sum(member.frames for member in self.members)

    @property
    def verdict(self) -> str:
        """The run's verdict *now*: pass, fail, incomplete, or unknown.

        Read from the record on every call and never stored in the manifest,
        because `assay report --re-judge` can change it and the frames do not
        change with it. A project that only wants frames from a simulation
        that stayed folded asks for this; one studying unfolding does not.
        """
        try:
            record = json.loads((self.run / "record.json").read_text())
        except (OSError, ValueError):
            return "unknown"
        return str((record.get("verdict") or {}).get("state")
                   or record.get("status") or "unknown")

    def cite(self) -> dict:
        """What a result has to say about the frames it was computed from.

        Put this, as it is, under an `ensembles` list in every result a
        project writes. It is what makes two results comparable -- or
        findably not: the same `spec_hash` asked the same question, and a
        different one did not, whatever the files were called. `files` is a
        digest over every sealed file's hash, the topology's included, so
        frames or atoms that were replaced under the same run id still read
        as different.
        """
        sealed = hashlib.sha256()
        sealed.update(self.topology_sha256.encode())
        for member in self.members:
            sealed.update(member.sha256.encode())
        return {
            "run": self.run_id, "label": self.label,
            "spec_hash": self.spec_hash, "code_rev": self.code_rev,
            "engine_version": str(self.provenance.get("engine_version") or ""),
            "frames": self.frames, "members": len(self.members),
            "spacing_ps": sorted({m.spacing_ps for m in self.members}),
            "files": sealed.hexdigest()[:16],
        }

    def to_dict(self) -> dict:
        return {
            "format": self.format, "kind": self.kind, "label": self.label,
            "run": str(self.run), "run_id": self.run_id,
            "manifest": str(self.manifest), "sealed": self.sealed,
            "verdict": self.verdict, "topology": str(self.topology),
            "atoms": self.atoms, "residues": self.residues,
            "chains": list(self.chains), "imaging": self.imaging,
            "units": dict(self.units), "time_zero": self.time_zero,
            "notes": list(self.notes),
            "provenance": dict(self.provenance),
            "members": [member.to_dict() for member in self.members],
        }


# ------------------------------------------------------------------- reading


def read(manifest) -> Ensemble:
    """Parse a manifest file, sealed or not, and say what is wrong with it."""
    manifest = Path(manifest)
    try:
        raw = json.loads(manifest.read_text())
    except OSError as error:
        raise EnsembleError(f"cannot read {manifest}: {error}") from None
    except ValueError as error:
        raise EnsembleError(f"{manifest} is not valid JSON: {error}") from None
    return _parse(raw, manifest)


def _parse(raw, manifest: Path) -> Ensemble:
    """The manifest as an Ensemble, or an EnsembleError and nothing else.

    A manifest is a file somebody else's code wrote, possibly on another
    machine, so a field of the wrong type is a sentence about that file and not
    a TypeError that takes `find` down with it.
    """
    try:
        return _parse_fields(raw, manifest)
    except EnsembleError:
        raise
    except (TypeError, ValueError, AttributeError, KeyError,
            OverflowError) as error:
        raise EnsembleError(f"{manifest} has a field of the wrong type or "
                            f"shape ({type(error).__name__}: {error})") \
            from None


def _parse_fields(raw, manifest: Path) -> Ensemble:
    where = str(manifest)
    if not isinstance(raw, dict):
        raise EnsembleError(f"{where} is not a JSON object")
    version = raw.get("format")
    if version != FORMAT:
        raise EnsembleError(
            f"{where} is ensemble format {version!r}; this code reads format "
            f"{FORMAT}. Use the revision of the repository that wrote it "
            f"(`code_rev` on its record), or re-run it.")
    kind = raw.get("kind")
    if kind not in KINDS:
        raise EnsembleError(f"{where}: kind {kind!r} is not one of "
                            f"{', '.join(KINDS)}")

    run = manifest.parent.parent if manifest.parent.name == OUT \
        else manifest.parent
    topology = raw.get("topology")
    if not isinstance(topology, dict) or not topology.get("file"):
        raise EnsembleError(f"{where} has no topology file")
    members = raw.get("members")
    if not isinstance(members, list) or not members:
        raise EnsembleError(f"{where} lists no trajectories")

    files = raw.get("files") if isinstance(raw.get("files"), dict) else {}
    parsed = []
    for index, item in enumerate(members, start=1):
        if not isinstance(item, dict):
            raise EnsembleError(f"{where}: member {index} is not an object")
        for key in ("name", "file", "frames", "spacing_ps"):
            if item.get(key) in (None, ""):
                raise EnsembleError(f"{where}: member {index} has no `{key}`")
        try:
            frames = int(item["frames"])
            spacing = float(item["spacing_ps"])
        except (TypeError, ValueError):
            raise EnsembleError(f"{where}: member {item['name']} has a "
                                f"frame count or spacing that is not a "
                                f"number") from None
        if frames < 1 or spacing <= 0:
            raise EnsembleError(f"{where}: member {item['name']} claims "
                                f"{frames} frames at {spacing} ps")
        record = files.get(str(item["file"])) or {}
        parsed.append(Member(
            name=str(item["name"]), replica=int(item.get("replica") or index),
            seed=item.get("seed"), path=_inside(run, item["file"], where),
            frames=frames, spacing_ps=spacing,
            first_ps=float(item.get("first_ps", spacing)),
            periodic_box=bool(item.get("periodic_box", False)),
            bytes=int(record.get("bytes") or 0),
            sha256=str(record.get("sha256") or "")))

    names = [member.name for member in parsed]
    if len(set(names)) != len(names):
        raise EnsembleError(f"{where}: two trajectories share a name")

    return Ensemble(
        manifest=manifest, run=run, format=FORMAT, kind=kind,
        label=str(raw.get("label") or run.name),
        topology=_inside(run, topology["file"], where),
        atoms=int(topology.get("atoms") or 0),
        residues=int(topology.get("residues") or 0),
        chains=list(topology.get("chains") or []),
        members=parsed, imaging=str(raw.get("imaging") or ""),
        units=dict(raw.get("units") or {}),
        time_zero=str(raw.get("time_zero") or ""),
        notes=[str(note) for note in raw.get("notes") or []],
        provenance=dict(raw.get("provenance") or {}),
        sealed=bool(raw.get("sealed")),
        topology_sha256=str((files.get(str(topology["file"])) or {})
                            .get("sha256") or ""))


def _inside(run: Path, name, where: str) -> Path:
    """A path from a manifest, kept inside the run directory.

    Manifests are read from directories that may have come from somebody
    else, and a path with `..` in it is how a reader ends up opening a file
    the manifest had no business naming.
    """
    relative = Path(str(name))
    if relative.is_absolute() or ".." in relative.parts:
        raise EnsembleError(f"{where} names {name!r}, which is outside its "
                            f"run directory")
    return run / relative


def runs_directory(data=None) -> Path:
    """Where finished runs live: `ASSAY_DATA`, or `data/` in this repository."""
    from .config import from_env
    return from_env({"data": str(data) if data else ""}).runs


def load(ref, data=None, verify: bool = False) -> Ensemble:
    """One sealed ensemble, by run id, run directory or manifest path.

    `verify` also re-reads every file and checks its size and hash against
    what was sealed -- worth doing once after copying a run somewhere, not on
    every load.
    """
    manifest = locate(ref, data)
    ensemble = read(manifest)
    if not ensemble.sealed:
        raise EnsembleError(
            f"{manifest} is not sealed, so nothing has checked that its files "
            f"are all there. The run that wrote it did not finish, or was "
            f"copied without the orchestrator having seen it.")
    if verify:
        problems = check(ensemble)
        if problems:
            raise EnsembleError("; ".join(problems))
    return ensemble


def locate(ref, data=None) -> Path:
    """The manifest file for a run id, a run directory or a manifest path."""
    path = Path(str(ref))
    if path.is_file():
        return path
    if path.is_dir():
        for candidate in (path / OUT / MANIFEST, path / MANIFEST):
            if candidate.is_file():
                return candidate
        raise EnsembleError(f"{path} has no {OUT}/{MANIFEST}: that run did not "
                            f"keep frames. Only `openmm.sample` does.")
    root = runs_directory(data)
    direct = root / str(ref) / OUT / MANIFEST
    if direct.is_file():
        return direct
    matches = sorted(item for item in root.glob(f"*{ref}*/{OUT}/{MANIFEST}"))
    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        names = ", ".join(item.parent.parent.name for item in matches)
        raise EnsembleError(f"{ref!r} matches {len(matches)} runs that kept "
                            f"frames: {names}")
    raise EnsembleError(f"no run matching {ref!r} in {root} kept frames")


def find(data=None, label: str = "", spec_hash: str = "", state: str = "",
         sealed_only: bool = True) -> list:
    """Every ensemble in the run store, newest first.

    Unreadable manifests are skipped rather than raised: this is a listing,
    and one bad directory should not hide the rest. `load` is the call that
    says what is wrong with a particular one.
    """
    root = runs_directory(data)
    found = []
    if not root.is_dir():
        return found
    for manifest in sorted(root.glob(f"*/{OUT}/{MANIFEST}"), reverse=True):
        try:
            ensemble = read(manifest)
        except EnsembleError:
            continue
        if sealed_only and not ensemble.sealed:
            continue
        if label and ensemble.label != label:
            continue
        if spec_hash and not ensemble.spec_hash.startswith(spec_hash):
            continue
        if state and ensemble.verdict != state:
            continue
        found.append(ensemble)
    return found


# ------------------------------------------------------------------- sealing


def made_one(directory) -> bool:
    """Did this run write a manifest at all?"""
    return (Path(directory) / OUT / MANIFEST).is_file()


def seal(record) -> Ensemble:
    """Finish the manifest the adapter wrote, or say why it cannot be finished.

    Called by the orchestrator once a run's files are on this machine -- after
    the download, for a run that went to a GPU box. `record` is anything with
    the attributes below, so this module does not import the run store.

    Refuses, with a sentence, when a file the manifest names is missing, when
    a trajectory's header disagrees about how many frames or atoms it holds,
    or when the trajectory and the topology disagree about the atoms. Each of
    those is a failure that would otherwise surface as a shape error in
    somebody else's code.
    """
    directory = Path(record.directory)
    manifest = directory / OUT / MANIFEST
    ensemble = read(manifest)

    needed = [ensemble.topology] + [member.path for member in ensemble.members]
    missing = [str(path.relative_to(directory)) for path in needed
               if not path.is_file()]
    if missing:
        raise EnsembleError(
            f"the run kept frames but these files are not here: "
            f"{', '.join(missing)}. A run that went to a worker leaves a file "
            f"behind when it is over ASSAY_MAX_DOWNLOAD_MB; raise that and run "
            f"again, or fetch it from the worker's run directory.")

    problems = _header_problems(ensemble)
    if problems:
        raise EnsembleError("; ".join(problems))

    try:
        raw = json.loads(manifest.read_text())
        files = {}
        for path in needed:
            name = str(path.relative_to(directory))
            files[name] = {"bytes": path.stat().st_size,
                           "sha256": _digest(path)}
    except (OSError, ValueError) as error:
        raise EnsembleError(f"could not read the files to seal them: "
                            f"{error}") from None
    raw["files"] = files
    raw["provenance"] = {
        "run": str(getattr(record, "id", "") or directory.name),
        "label": str(getattr(record, "label", "") or ensemble.label),
        "protocol": str(getattr(record, "protocol", "")),
        "engine": str(getattr(record, "engine", "")),
        "where": str(getattr(record, "where", "")),
        "spec_hash": str(getattr(record, "spec_hash", "")),
        "code_rev": str(getattr(record, "code_rev", "")),
        "engine_version": str(getattr(record, "engine_version", "")),
        "worker": str(getattr(record, "worker", "")),
        "structure_digest": str(getattr(record, "structure_digest", "")),
        "settings": dict(getattr(record, "settings", {}) or {}),
        "sealed_at": round(time.time(), 1),
    }
    raw["sealed"] = True
    try:
        _write(manifest, raw)
    except OSError as error:
        raise EnsembleError(f"could not write the sealed manifest "
                            f"{manifest}: {error}") from None
    return read(manifest)


def check(ensemble: Ensemble, hashes: bool = True) -> list:
    """Problems with a sealed ensemble's files, as sentences. Empty is good."""
    problems = []
    for path in [ensemble.topology] + [member.path for member in ensemble.members]:
        relative = str(path.relative_to(ensemble.run))
        if not path.is_file():
            problems.append(f"{relative} is missing")
            continue
        sealed = _sealed_file(ensemble, relative)
        if sealed is None:
            problems.append(f"{relative} was not sealed")
            continue
        if path.stat().st_size != sealed.get("bytes"):
            problems.append(f"{relative} is {path.stat().st_size} bytes, "
                            f"sealed as {sealed.get('bytes')}")
        elif hashes and _digest(path) != sealed.get("sha256"):
            problems.append(f"{relative} has changed since it was sealed "
                            f"(hash differs)")
    problems.extend(_header_problems(ensemble))
    return problems


def _sealed_file(ensemble: Ensemble, relative: str):
    try:
        raw = json.loads(ensemble.manifest.read_text())
    except (OSError, ValueError):
        return None
    files = raw.get("files") if isinstance(raw, dict) else None
    sealed = files.get(relative) if isinstance(files, dict) else None
    return sealed if isinstance(sealed, dict) else None


def _header_problems(ensemble: Ensemble) -> list:
    problems = []
    for member in ensemble.members:
        if not member.path.is_file() or member.path.suffix.lower() != ".dcd":
            continue
        try:
            frames, atoms, expected = dcd_layout(member.path)
        except EnsembleError as error:
            problems.append(str(error))
            continue
        size = member.path.stat().st_size
        if expected is not None and size != expected:
            problems.append(
                f"{member.path.name} is {size} bytes and a DCD file of "
                f"{frames} frames of {atoms} atoms is {expected}: it was "
                f"cut short (a download that closed early, or a run that was "
                f"killed mid-frame) or something was appended to it")
        if frames != member.frames:
            problems.append(f"{member.path.name} holds {frames} frames and the "
                            f"manifest says {member.frames}")
        if ensemble.atoms and atoms != ensemble.atoms:
            problems.append(f"{member.path.name} has {atoms} atoms per frame "
                            f"and the topology has {ensemble.atoms}: they are "
                            f"not from the same system")
    return problems


def dcd_header(path) -> tuple:
    """`(frames, atoms)` from a CHARMM-style DCD, without reading the frames.

    The frame count is the one OpenMM keeps current as it writes, so a
    trajectory from a run that was killed halfway says how far it got.
    """
    frames, atoms, _ = dcd_layout(path)
    return frames, atoms


def dcd_layout(path) -> tuple:
    """`(frames, atoms, expected_bytes)` from the header of a CHARMM-style DCD.

    `expected_bytes` is what a file with that header holds: the header, then
    per frame an optional 48-byte unit cell and three coordinate blocks. A file
    whose size is anything else was cut short or added to, which the frame
    count in the header cannot say, because it is written first. `None` when
    the file has fixed atoms, whose frames are not all the same length.
    """
    try:
        with Path(path).open("rb") as handle:
            head = handle.read(92)
            if len(head) < 92:
                raise EnsembleError(f"{path} is too short to be a DCD file")
            for order in ("<", ">"):
                if struct.unpack(order + "i", head[:4])[0] == 84 \
                        and head[4:8] == b"CORD":
                    break
            else:
                raise EnsembleError(f"{path} does not start like a DCD file")
            frames = struct.unpack(order + "i", head[8:12])[0]
            fixed = struct.unpack(order + "i", head[40:44])[0]
            cell = struct.unpack(order + "i", head[48:52])[0]
            size = struct.unpack(order + "i", handle.read(4))[0]
            handle.seek(size + 4, 1)
            marker = struct.unpack(order + "i", handle.read(4))[0]
            if marker != 4:
                raise EnsembleError(f"{path}: the atom-count record is "
                                    f"malformed")
            atoms = struct.unpack(order + "i", handle.read(4))[0]
    except OSError as error:
        raise EnsembleError(f"cannot read {path}: {error}") from None
    except struct.error:
        raise EnsembleError(f"{path} is truncated in its header") from None
    if fixed:
        return frames, atoms, None
    header = 92 + 4 + size + 4 + 12
    frame = (56 if cell else 0) + 3 * (8 + 4 * atoms)
    return frames, atoms, header + frames * frame


def _digest(path: Path) -> str:
    sha = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(1 << 20)
            if not chunk:
                break
            sha.update(chunk)
    return sha.hexdigest()


def _write(path: Path, payload: dict) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, default=str))
    os.replace(temporary, path)
