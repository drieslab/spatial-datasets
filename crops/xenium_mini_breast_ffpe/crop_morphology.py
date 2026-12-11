#!/usr/bin/env python3
# Crops one morphology_focus channel to the mini window as deflate, which GDAL
# reads; the source is JPEG-2000 in BigTIFF, which it cannot.
#
#   python3 crop_morphology.py --src <ome.tif> --out <ome.tif> \
#       --xmin <um> --xmax <um> --ymin <um> --ymax <um> --pixel-size <um/px>
import argparse, json, os, sys, uuid
import numpy as np
import tifffile

ap = argparse.ArgumentParser()
ap.add_argument("--src", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--xmin", type=float, required=True)
ap.add_argument("--xmax", type=float, required=True)
ap.add_argument("--ymin", type=float, required=True)
ap.add_argument("--ymax", type=float, required=True)
ap.add_argument("--pixel-size", type=float, required=True)
ap.add_argument("--geom-out", help="write the crop geometry as json here")
a = ap.parse_args()

px = a.pixel_size
x0, x1 = int(a.xmin / px), int(a.xmax / px)
y0, y1 = int(a.ymin / px), int(a.ymax / px)

with tifffile.TiffFile(a.src) as tf:
    page = tf.pages[0]
    print("[img] source %d x %d %s, compression %s"
          % (page.shape[1], page.shape[0], page.dtype, page.compression),
          flush=True)
    if y1 > page.shape[0] or x1 > page.shape[1]:
        sys.exit("[crop_morphology] window falls outside the image: need %d x %d, have %d x %d"
                 % (x1, y1, page.shape[1], page.shape[0]))
    sub = page.asarray()[y0:y1, x0:x1].copy()

print("[img] crop %d x %d %s, px [%d:%d, %d:%d]"
      % (sub.shape[1], sub.shape[0], sub.dtype, x0, x1, y0, y1), flush=True)

# uuid from the name: tifffile's fresh uuid1 would change the sha256 every build
ome_uuid = "urn:uuid:" + str(
    uuid.uuid5(uuid.NAMESPACE_URL, "xenium_mini/" + os.path.basename(a.out))
)

os.makedirs(os.path.dirname(a.out), exist_ok=True)
tifffile.imwrite(
    a.out, sub,
    photometric="minisblack",
    tile=(256, 256),
    compression="deflate",
    compressionargs={"level": 9},
    predictor=True,  # lossless, and smaller for this image
    metadata={"axes": "YX", "UUID": ome_uuid,
              "PhysicalSizeX": px, "PhysicalSizeXUnit": "um",
              "PhysicalSizeY": px, "PhysicalSizeYUnit": "um"},
)
if a.geom_out:
    # the window as cut; recomputing it from um rounds to a different pixel
    with open(a.geom_out, "w") as fh:
        json.dump({"x_min": x0, "x_max": x1, "y_min": y0, "y_max": y1,
                   "width": int(sub.shape[1]), "height": int(sub.shape[0])}, fh)

print("[img] wrote %s  %s bytes" % (a.out, format(os.path.getsize(a.out), ",")),
      flush=True)
