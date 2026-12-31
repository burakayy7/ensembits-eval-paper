"""Post-hoc look at the authors' public Zenodo archive (stdlib only; read-only).

Lists every member name of ensembits_cr_zenodo.zip from its central directory
(HTTP range requests; the 25 GB file is not downloaded) and reads the few small
config.json members under output/ that describe a trained checkpoint (13 of them).  It reads
text from the network and parses JSON only; it never loads a checkpoint.

    python3 -I archive_members.py <out.json>
"""
import json
import struct
import sys
import urllib.request
import zlib

DOI = "10.5281/zenodo.23936269"
URL = "https://zenodo.org/records/23936269/files/ensembits_cr_zenodo.zip?download=1"


def get(first=None, last=None, suffix=None):
    header = {"Range": f"bytes=-{suffix}" if suffix else f"bytes={first}-{last}"}
    reply = urllib.request.urlopen(urllib.request.Request(URL, headers=header), timeout=180)
    return reply.read(), reply.headers.get("Content-Range")


def directory():
    tail, content_range = get(suffix=200000)
    total = int(content_range.split("/")[1])
    end = tail.rfind(b"PK\x05\x06")
    count, size, offset = struct.unpack("<HII", tail[end + 10:end + 20])
    if offset == 0xFFFFFFFF or count == 0xFFFF:
        z = tail.rfind(b"PK\x06\x06")
        count, size, offset = struct.unpack("<QQQ", tail[z + 32:z + 56])
    blob, _ = get(offset, offset + size - 1)
    entries, at = {}, 0
    while at < len(blob) and blob[at:at + 4] == b"PK\x01\x02":
        method = struct.unpack("<H", blob[at + 10:at + 12])[0]
        csize, usize = struct.unpack("<II", blob[at + 20:at + 28])
        nlen, elen, clen = struct.unpack("<HHH", blob[at + 28:at + 34])
        local = struct.unpack("<I", blob[at + 42:at + 46])[0]
        name = blob[at + 46:at + 46 + nlen].decode("utf8", "replace")
        extra = blob[at + 46 + nlen:at + 46 + nlen + elen]
        i = 0
        while i + 4 <= len(extra):
            tag, length = struct.unpack("<HH", extra[i:i + 4])
            if tag == 1:
                body, j = extra[i + 4:i + 4 + length], 0
                if usize == 0xFFFFFFFF:
                    usize = struct.unpack("<Q", body[j:j + 8])[0]; j += 8
                if csize == 0xFFFFFFFF:
                    csize = struct.unpack("<Q", body[j:j + 8])[0]; j += 8
                if local == 0xFFFFFFFF:
                    local = struct.unpack("<Q", body[j:j + 8])[0]
            i += 4 + length
        entries[name] = (method, csize, usize, local)
        at += 46 + nlen + elen + clen
    return total, count, entries


def read_small(entry, limit=1 << 20):
    method, csize, usize, local = entry
    if usize > limit:
        raise ValueError("member too large to read as a config")
    head, _ = get(local, local + 29)
    nlen, elen = struct.unpack("<HH", head[26:30])
    data, _ = get(local + 30 + nlen + elen, local + 30 + nlen + elen + csize - 1)
    return data if method == 0 else zlib.decompress(data, -15)


KEEP = ("codebook_sizes", "consistency_mse_weight", "consistency_distill_fixed_max", "hidden_dim", "latent_dim",
        "input_dim", "num_prototypes", "desc_dtype", "encoder_type", "seed")


def main(out):
    total, declared, entries = directory()
    outputs = sorted({"/".join(n.split("/")[:2]) for n in entries if n.startswith("output/") and n.count("/") >= 2})
    result = {
        "doi": DOI,
        "what": "member names and small config.json files of the authors' public archive, read over HTTP range requests; "
                "no checkpoint was loaded and the archive was not downloaded",
        "archive_bytes": total,
        "entries_declared": declared,
        "entries_parsed": len(entries),
        "output_folders": outputs,
        "members_with_combined_in_the_name": sorted(n for n in entries if "combined" in n.lower()),
        "checkpoint_files": sorted(n for n in entries if n.endswith(("best.pt", ".ckpt")) and n.startswith("output/")),
        "configs": {},
        "ensembles": [],
        "no_frames_because": "this reads the file list and configs of a published archive; it scores no frames",
    }
    for name in sorted(n for n in entries if n.startswith("output/") and n.endswith("/config.json")):
        config = json.loads(read_small(entries[name]).decode("utf8"))
        args = config.get("args", config)
        row = {k: config.get(k, args.get(k)) for k in KEEP if config.get(k, args.get(k)) is not None}
        desc = args.get("desc")
        if desc:
            row["desc_file"] = str(desc).rsplit("/", 1)[-1]
        result["configs"][name.split("/")[1]] = row
    json.dump(result, open(out, "w"), indent=1, sort_keys=True)
    print(total, declared, len(entries), len(result["configs"]), len(result["members_with_combined_in_the_name"]))


if __name__ == "__main__":
    main(sys.argv[1])
