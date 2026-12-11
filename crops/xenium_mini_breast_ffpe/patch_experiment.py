#!/usr/bin/env python3
# Applies {"set": {...}, "delete": [...]} to a vendor experiment.xenium; "set"
# only changes keys the file has. Python, as jsonlite would re-round its floats.
#
#   python3 patch_experiment.py --src <in> --out <out> --patch <patch.json>
import argparse, json, sys

ap = argparse.ArgumentParser()
ap.add_argument("--src", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--patch", required=True)
a = ap.parse_args()

with open(a.src) as fh:
    xe = json.load(fh)
with open(a.patch) as fh:
    patch = json.load(fh)

dele = patch.get("delete", [])
if not isinstance(dele, list):
    # a bare string would be iterated character by character, deleting nothing
    sys.exit("[patch_experiment] patch 'delete' must be a list, got %s" % type(dele).__name__)

unknown = [k for k in patch.get("set", {}) if k not in xe]
if unknown:
    sys.exit("[patch_experiment] refusing to add non-vendor keys to experiment.xenium: %s"
             % ", ".join(sorted(unknown)))

for k, v in patch.get("set", {}).items():
    xe[k] = v
for k in dele:
    xe.pop(k, None)

with open(a.out, "w") as fh:
    json.dump(xe, fh, indent=2)
    fh.write("\n")

print("[xenium] patched %d field(s), dropped %d"
      % (len(patch.get("set", {})), len(dele)), flush=True)
