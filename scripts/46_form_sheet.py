"""Step 46, look at it: what the nuclear-form measures see, on resegmented units.

Rows of 40 um DNA windows (reader's IB1 range 940-7776, 2x), centred on the unit's MAIN nucleus:
    magenta  the unit outline (rule B members; a control's own polygon)
    cyan     every Cellpose nucleus outline      red  the main nucleus (the one measured)
Rows (adequate IB1 candidates unless named): >= 2 lobes (all); >= 2 indentations; 1 indentation;
smooth (1 lobe, 0 indentations); units owning >= 2 nuclei; then >= 50 sources and dim controls with
>= 2 lobes or >= 2 indentations (what the measure catches outside the reviewed set). Up to 9 per row,
random where there are more. Label: lobes / indents / owned nuclei, score (candidates), depth0,
main-nucleus area.
INTERNAL ONLY -- never to the reviewer.   python scripts/46_form_sheet.py      (Cellpose env)
"""
import csv
import gzip
import os
import random
from collections import defaultdict

import numpy as np
import tifffile
import zarr
from PIL import Image, ImageDraw
from scipy import ndimage

OUT = "output/46_nuclear_form"
RUNS = {"b50": "output/45_hrs_units", "b20": "output/45_hrs_units_dim"}
FOV_PX, UM, DNA, LO, HI, SC, PER_ROW, HEAD = 4256, 0.120280945, 4, 940.0, 7776.0, 2, 9, 30
R = int(round(20 / UM))
POLY = "output/35_giant_cells/polygons"


def rd(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt", newline="") as fh:
        return list(csv.DictReader(fh))


def boundary(m):
    p = np.pad(m, 1)
    return m & ~(p[1:-1, 1:-1] & p[:-2, 1:-1] & p[2:, 1:-1] & p[1:-1, :-2] & p[1:-1, 2:])


def rasterise(shape, px, py):
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    inside = np.zeros(shape, bool); n = len(px)
    for i in range(n):
        xa, ya, xb, yb = px[i], py[i], px[(i + 1) % n], py[(i + 1) % n]
        if ya == yb:
            continue
        inside ^= ((yy >= min(ya, yb)) & (yy < max(ya, yb))) & (xx < xa + (yy - ya) * (xb - xa) / (yb - ya))
    return inside


def num(r, k):
    try:
        return float(r[k])
    except (KeyError, ValueError):
        return float("nan")


def main():
    rnd = random.Random(46)
    A = [r for r in rd(os.path.join(OUT, "A_candidates.csv")) if r["nuc"] not in ("", "NA")]
    UF = [r for r in rd(os.path.join(OUT, "unit_form.csv.gz")) if r["run"] == "b50" and r["nuc"] not in ("", "NA")]
    irr = lambda r: num(r, "n_lobes") >= 2 or num(r, "n_indent") >= 2
    rows = [(">= 2 lobes", [r for r in A if num(r, "n_lobes") >= 2]),
            (">= 2 indentations", [r for r in A if num(r, "n_indent") >= 2]),
            ("1 indentation", [r for r in A if num(r, "n_indent") == 1]),
            ("smooth (1 lobe, 0 indentations)", [r for r in A if num(r, "n_lobes") == 1 and num(r, "n_indent") == 0]),
            ("unit owns >= 2 nuclei", [r for r in A if num(r, "n_owned") >= 2]),
            (">= 50 sources (B unit), >= 2 lobes or indentations", [r for r in UF if r["rule"] == "B" and r["reviewed"] != "TRUE" and irr(r)]),
            ("dim controls, >= 2 lobes or indentations", [r for r in UF if r["rule"] == "control" and irr(r)])]
    want = defaultdict(set)
    picks = []
    for title, grp in rows:
        if not grp:
            print("row '%s' is empty -- left out" % title); continue
        p = rnd.sample(grp, min(PER_ROW, len(grp)))
        p.sort(key=lambda r: -num(r, "score") if "score" in r else -num(r, "depth0"))
        picks.append(("%s (%d of %d)" % (title, len(p), len(grp)), p))
        for r in p:
            want[r["unit"]]
    mem = defaultdict(list)
    for r in rd(os.path.join(RUNS["b50"], "unit_members.csv.gz")):
        if r["unit"] in want:
            mem[r["unit"]].append(int(r["cell_ID"]))
    fl = {int(r["fov"]): r for r in rd(os.path.join(RUNS["b50"], "fov_list.csv"))}
    out, cache, index = [], {}, []
    with tifffile.TiffFile("/gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/IB1.ome.tiff") as tf:
        z0 = zarr.open(tf.series[0].aszarr(), mode="r")["0"]
        for title, p in picks:
            tiles = []
            for r in p:
                fov, nuc = int(r["fov"]), int(float(r["nuc"]))
                f = fl[fov]; X0, Y0 = int(float(f["x0"])), int(float(f["y0"]))
                if fov not in cache:
                    poly = defaultdict(list)
                    with open(os.path.join(POLY, "IB1_%d.csv" % fov), newline="") as fh:
                        for q in csv.reader(fh):
                            poly[int(q[1])].append((FOV_PX - 1 - float(q[2]), float(q[3])))
                    cache = {fov: (poly, np.load(os.path.join(RUNS["b50"], "masks", "IB1_%d.npz" % fov))["labels"])}
                poly, L = cache[fov]
                yy, xx = np.nonzero(L == nuc)
                cx, cy = int(xx.mean()), int(yy.mean())
                x0, y0 = max(cx - R, 0), max(cy - R, 0); x1, y1 = min(cx + R, FOV_PX), min(cy + R, FOV_PX)
                a = np.asarray(z0[DNA, Y0 + y0:Y0 + y1, X0 + x0:X0 + x1]).astype(np.float32)
                rgb = np.repeat((np.clip((a - LO) / (HI - LO), 0, 1) * 255).astype(np.uint8)[:, :, None], 3, 2)
                Lw = L[y0:y1, x0:x1]
                nb = np.zeros_like(Lw, bool)
                nb[:, 1:] |= Lw[:, 1:] != Lw[:, :-1]; nb[1:, :] |= Lw[1:, :] != Lw[:-1, :]
                rgb[nb & (Lw > 0)] = (0, 220, 255)
                un = np.zeros(Lw.shape, bool)
                for m in mem[r["unit"]]:
                    Q = np.array(poly[m]); un |= rasterise(Lw.shape, Q[:, 0] - x0, Q[:, 1] - y0)
                rgb[boundary(un)] = (255, 0, 220)
                mm = Lw == nuc
                rgb[boundary(mm) | (ndimage.binary_dilation(mm) & ~mm)] = (255, 40, 40)
                im = Image.fromarray(rgb).resize((rgb.shape[1] * SC, rgb.shape[0] * SC), Image.NEAREST)
                lab = "lobes %s  indents %s  owned %s\n%sdepth %s  nuc %.0f um2" % (
                    r["n_lobes"], r["n_indent"], r["n_owned"], ("score %s  " % r["score"]) if "score" in r else "",
                    r.get("depth0_rv", r["depth0"]), num(r, "area_um2"))
                canvas = Image.new("RGB", (2 * R * SC, 2 * R * SC + HEAD), "white")
                canvas.paste(im, (0, HEAD)); ImageDraw.Draw(canvas).multiline_text((4, 2), lab, fill="black")
                tiles.append(canvas)
                index.append({"row": title, "unit": r["unit"], "fov": fov, "nuc": nuc, "n_lobes": r["n_lobes"],
                              "n_indent": r["n_indent"], "n_owned": r["n_owned"], "score": r.get("score", "")})
            w, h = 2 * R * SC, 2 * R * SC + HEAD
            line = Image.new("RGB", (PER_ROW * (w + 8), h + 26), "white")
            ImageDraw.Draw(line).text((4, 4), title, fill="black")
            for i, t in enumerate(tiles):
                line.paste(t, (i * (w + 8), 26))
            out.append(line)
    sheet = Image.new("RGB", (out[0].width, sum(o.height + 10 for o in out)), "white")
    y = 0
    for o in out:
        sheet.paste(o, (0, y)); y += o.height + 10
    path = os.path.join(OUT, "form_sheet.png"); sheet.save(path)
    with open(os.path.join(OUT, "form_sheet_index.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, list(index[0])); wr.writeheader(); wr.writerows(index)
    print("wrote %s (%d panels)" % (path, len(index)))


if __name__ == "__main__":
    main()
