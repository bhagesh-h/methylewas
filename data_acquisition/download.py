#!/usr/bin/env python3
"""Download downloads.tsv with aria2 and write one MANIFEST.tsv per root.

Usage: download.py downloads.tsv DATA_ROOT [path prefix ...]
Files that are complete are kept. Partial files are resumed. A wrong MD5 is reported as FAIL.
"""
import csv
import datetime as dt
import hashlib
import subprocess
import sys
from pathlib import Path

table, data = sys.argv[1], Path(sys.argv[2])
want = tuple(sys.argv[3:])
rows = [r for r in csv.DictReader(open(table), delimiter="\t") if not want or f"{r['root']}/{r['path']}".startswith(want)]


def digest(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        while chunk := fh.read(1 << 22):
            h.update(chunk)
    return h.hexdigest()


todo = []
for r in rows:
    p = data / r["root"] / r["path"]
    if p.exists() and not Path(str(p) + ".aria2").exists() and (not r["md5"] or digest(p) == r["md5"]):
        continue
    todo.append(r)
print(f"{len(rows)} files, {len(todo)} to download", flush=True)
if todo:
    lines = []
    for r in todo:
        p = data / r["root"] / r["path"]
        p.parent.mkdir(parents=True, exist_ok=True)
        lines += [r["url"], f"  dir={p.parent}", f"  out={p.name}"]
        if r["md5"]:
            lines.append(f"  checksum=md5={r['md5']}")
    subprocess.run(["aria2c", "--input-file=-", "--continue=true", "--max-concurrent-downloads=6",
                    "--max-connection-per-server=4", "--split=4", "--max-tries=8", "--retry-wait=15",
                    "--auto-file-renaming=false", "--allow-overwrite=true", "--console-log-level=warn",
                    "--summary-interval=60", "--user-agent=methylewas-download/0.1"],
                   input="\n".join(lines) + "\n", text=True)

today = dt.date.today().isoformat()
bad = 0
by_root = {}
for r in rows:
    p = data / r["root"] / r["path"]
    if not p.exists() or Path(str(p) + ".aria2").exists():
        status, size, md5 = "MISSING", "", ""
    else:
        size, md5 = p.stat().st_size, digest(p)
        status = "ok" if not r["md5"] or md5 == r["md5"] else "FAIL"
    if status != "ok":
        bad += 1
        print(status, r["root"], r["path"], flush=True)
    by_root.setdefault(r["root"], {})[r["path"]] = (r["path"], size, md5, "yes" if r["md5"] else "no", status, today, r["url"], r["note"])
for root, new in by_root.items():
    out = data / root / "MANIFEST.tsv"
    head = ["path", "size", "md5", "md5_checked_against_source", "status", "checked", "url", "note"]
    old = {}
    if out.exists():
        old = {x["path"]: tuple(x[h] for h in head) for x in csv.DictReader(open(out), delimiter="\t")}
    old.update(new)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(old[k] for k in sorted(old))
print("problems:", bad, flush=True)
