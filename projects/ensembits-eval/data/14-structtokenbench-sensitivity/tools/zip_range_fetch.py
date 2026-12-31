"""Fetch selected members of a remote ZIP over HTTP Range requests.

The StructTokenBench downstream-data archive on Google Drive is 4.37 GiB
(struct_token_bench_release_data_download.zip, file id 1wJ4dSNdMyuF0985ET4UuwViHgV-clF4K).
We only need data/sensitivity/conformational/*.csv, so instead of pulling the
whole archive we read the ZIP central directory from the tail of the file and
then range-fetch only the members we want.

Usage:
    python -I zip_range_fetch.py index   <out_dir>          # dump central directory listing
    python -I zip_range_fetch.py extract <out_dir> <substr> # extract members whose name contains substr
"""

import json
import os
import struct
import sys
import urllib.request
import zlib

URL = ("https://drive.usercontent.google.com/download"
       "?id=1wJ4dSNdMyuF0985ET4UuwViHgV-clF4K&export=download&confirm=t")

EOCD_SIG = b"PK\x05\x06"
EOCD64_LOC_SIG = b"PK\x06\x07"
EOCD64_SIG = b"PK\x06\x06"
CEN_SIG = b"PK\x01\x02"
LOC_SIG = b"PK\x03\x04"


def fetch(start, end):
    """Inclusive byte range."""
    req = urllib.request.Request(URL, headers={"Range": f"bytes={start}-{end}"})
    with urllib.request.urlopen(req, timeout=180) as r:
        if r.status != 206:
            raise RuntimeError(f"expected 206, got {r.status}")
        return r.read()


def total_size():
    req = urllib.request.Request(URL, headers={"Range": "bytes=0-0"})
    with urllib.request.urlopen(req, timeout=180) as r:
        cr = r.headers["Content-Range"]
    return int(cr.split("/")[1])


def find_central_directory():
    size = total_size()
    tail_len = min(1 << 16, size)
    tail = fetch(size - tail_len, size - 1)
    i = tail.rfind(EOCD_SIG)
    if i < 0:
        raise RuntimeError("no EOCD found in last 64 KiB")
    (_, _, _, _, cd_entries, cd_size, cd_off, _) = struct.unpack(
        "<IHHHHIIH", tail[i:i + 22])
    # ZIP64?
    j = tail.rfind(EOCD64_LOC_SIG, 0, i)
    if j >= 0:
        (_, _, eocd64_off, _) = struct.unpack("<IIQI", tail[j:j + 20])
        blk = fetch(eocd64_off, eocd64_off + 55)
        if blk[:4] != EOCD64_SIG:
            raise RuntimeError("ZIP64 EOCD signature mismatch")
        (_, _, _, _, _, _, _, cd_entries, cd_size, cd_off) = struct.unpack(
            "<IQHHIIQQQQ", blk[:56])
    return size, cd_entries, cd_size, cd_off


def parse_central_directory(cd):
    out, p = [], 0
    while p + 4 <= len(cd) and cd[p:p + 4] == CEN_SIG:
        (_, _, _, flags, method, mtime, mdate, crc, csize, usize,
         n_len, e_len, c_len, _disk, _ia, _ea, lho) = struct.unpack(
            "<IHHHHHHIIIHHHHHII", cd[p:p + 46])
        name = cd[p + 46:p + 46 + n_len]
        extra = cd[p + 46 + n_len:p + 46 + n_len + e_len]
        # ZIP64 extra field fixups
        if 0xFFFFFFFF in (csize, usize, lho):
            q = 0
            while q + 4 <= len(extra):
                hid, hsz = struct.unpack("<HH", extra[q:q + 4])
                if hid == 0x0001:
                    body, r = extra[q + 4:q + 4 + hsz], 0
                    if usize == 0xFFFFFFFF:
                        usize = struct.unpack("<Q", body[r:r + 8])[0]
                        r += 8
                    if csize == 0xFFFFFFFF:
                        csize = struct.unpack("<Q", body[r:r + 8])[0]
                        r += 8
                    if lho == 0xFFFFFFFF:
                        lho = struct.unpack("<Q", body[r:r + 8])[0]
                        r += 8
                    break
                q += 4 + hsz
        out.append({
            "name": name.decode("utf-8", "replace"),
            "method": method, "crc": crc, "csize": csize, "usize": usize,
            "local_header_offset": lho, "flags": flags,
            "dos_date": mdate, "dos_time": mtime,
        })
        p += 46 + n_len + e_len + c_len
    return out


def extract(entry, out_dir):
    lho = entry["local_header_offset"]
    head = fetch(lho, lho + 29)
    if head[:4] != LOC_SIG:
        raise RuntimeError(f"bad local header for {entry['name']}")
    n_len, e_len = struct.unpack("<HH", head[26:30])
    data_off = lho + 30 + n_len + e_len
    raw = fetch(data_off, data_off + entry["csize"] - 1)
    if entry["method"] == 0:
        blob = raw
    elif entry["method"] == 8:
        blob = zlib.decompress(raw, -15)
    else:
        raise RuntimeError(f"unsupported compression method {entry['method']}")
    if len(blob) != entry["usize"]:
        raise RuntimeError(f"size mismatch for {entry['name']}")
    if zlib.crc32(blob) & 0xFFFFFFFF != entry["crc"]:
        raise RuntimeError(f"CRC mismatch for {entry['name']}")
    dest = os.path.join(out_dir, os.path.basename(entry["name"]))
    with open(dest, "wb") as f:
        f.write(blob)
    return dest


def main():
    mode, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    idx_path = os.path.join(out_dir, "central_directory.json")
    if mode == "index":
        size, n, cd_size, cd_off = find_central_directory()
        print(f"archive bytes: {size}  entries: {n}  "
              f"central directory: {cd_size} bytes at {cd_off}", flush=True)
        cd = fetch(cd_off, cd_off + cd_size - 1)
        entries = parse_central_directory(cd)
        print(f"parsed {len(entries)} entries", flush=True)
        with open(idx_path, "w") as f:
            json.dump({"archive_bytes": size, "cd_entries": n,
                       "cd_offset": cd_off, "cd_size": cd_size,
                       "entries": entries}, f, indent=1)
        print(f"wrote {idx_path}")
    elif mode == "extract":
        substr = sys.argv[3]
        with open(idx_path) as f:
            entries = json.load(f)["entries"]
        hits = [e for e in entries
                if substr in e["name"] and not e["name"].endswith("/")]
        if not hits:
            raise SystemExit(f"no member matching {substr!r}")
        for e in hits:
            print(f"{e['name']}  usize={e['usize']} csize={e['csize']}", flush=True)
            print("  ->", extract(e, sys.argv[4] if len(sys.argv) > 4 else out_dir))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
