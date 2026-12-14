"""Step 53b: one self-contained HTML page to inspect the step-53 registrations of the IB1 slides onto CosMx.

Per slide x CosMx piece, three panels side by side on the CosMx canvas grid (level 5, 3.85 um/px), each with a
2 mm inset at the centre of the piece:
  1. CosMx DNA (log, grey), the imaged pixels of the piece
  2. the slide in its own colours, warped onto CosMx by the transform the counts used (piece affine C, then the
     displacement field where the register stage kept one)
  3. overlay: magenta = CosMx DNA over the piece's imaged pixels, green = the slide's hematoxylin over the slide's
     tissue (not trimmed to CosMx, so overhangs show green); aligned structure comes out white/grey
plus the calibration (nucleus density vs CosMx DNA nuclei, Spearman, shift-null p) from output/53_ihc_pilot/cor.csv.

PHI: tissue pyramid pages only (step 53's loader); slides named by alias / block / stain.

    cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
    sbatch --mem=16G --time=1:00:00 --output=logs/53b_%j.out --error=logs/53b_%j.err \
      --wrap="/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python -I \
              ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/53b_registration_page.py"
"""
import base64
import csv
import html
import importlib.util
import io
import os
import sys

import cv2
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = "/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2/output/53_ihc_pilot"
sys.argv = [sys.argv[0], OUT, "page"]                       # step 53 reads OUT / STAGE from argv at import
spec = importlib.util.spec_from_file_location("s53", os.path.join(HERE, "53_ihc_pilot.py"))
s53 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s53)
s52 = s53.s52

L = 5
PANEL_PX = 760
INSET_UM = 2000
PAD_UM = 1500                   # crop = CosMx piece bounding box + this, so slide overhangs stay in frame
LABEL = {"cosmx_HE_IB1": "CosMx-section H&E (serial section; the positive control)",
         "A1_HE_L21": "2024 block A1, H&E level 21",
         "A1_HE_L1": "2024 block A1, H&E level 1",
         "A1_CD3": "2024 block A1, CD3 IHC",
         "A1_CD30": "2024 block A1, CD30 IHC"}


def uri(a, q=85):
    b = io.BytesIO()
    Image.fromarray(a).save(b, "JPEG", quality=q)
    return "data:image/jpeg;base64," + base64.b64encode(b.getvalue()).decode()


def stretch(x, m, lo=1, hi=99.5):
    v = x[m]
    a, b = (np.percentile(v, lo), np.percentile(v, hi)) if v.size else (0, 1)
    return (np.clip((x - a) / (b - a + 1e-6), 0, 1) * 255).astype(np.uint8)


def shrink(a, px=PANEL_PX):
    im = Image.fromarray(a)
    im.thumbnail((px, px), Image.LANCZOS)
    return np.array(im)


def panels(sid, k, C, field, lab_c, zc):
    tf, zh, um0h = s53.open_scan(sid)
    P = s52.piece_images(zc, zh, um0h, C, lab_c, k, L, PAD_UM)
    tf.close()
    rgb, dna = P["hem_raw"], P["dna"]
    valid = rgb.sum(2) > 0
    if field is not None:
        rgb = s52.warp_by_field(rgb, P, field)
        valid = s52.warp_by_field(valid.astype(np.uint8), P, field) > 0
    m = P["tmask"]
    g = np.log1p(dna.astype(np.float32))
    dna8 = stretch(g, m); dna8[~(dna > 0)] = 0
    hem = s52.hematoxylin(rgb, valid)
    # each channel over its own footprint, so mismatched outlines show: magenta only = CosMx imaged, no slide
    # tissue; green only = slide tissue CosMx did not image (overhang, or the slide's other piece)
    grey_s = cv2.GaussianBlur(rgb.mean(2).astype(np.float32), (0, 0), 3)
    tissue = valid & (grey_s < 215)
    a, b = stretch(g, m), stretch(hem, tissue)
    a[~m] = 0; b[~tissue] = 0
    over = np.dstack([a, b, a])
    slide = rgb.copy(); slide[~valid] = 255
    grey = np.dstack([dna8] * 3)
    # inset: 2 mm square at the centroid of the piece
    ys, xs = np.nonzero(m)
    cy, cx = int(np.median(ys)), int(np.median(xs))
    h = int(INSET_UM / P["um"] / 2)
    sl = (slice(max(cy - h, 0), cy + h), slice(max(cx - h, 0), cx + h))
    full = [shrink(x) for x in (grey, slide, over)]
    ins = [shrink(x[sl], 520) for x in (grey, slide, over)]
    # box on the full panels where the inset is
    f = full[0].shape[0] / grey.shape[0]
    for im in full:
        y0, y1, x0, x1 = [int(v * f) for v in (sl[0].start, sl[0].stop, sl[1].start, sl[1].stop)]
        for ry, rx in ((slice(y0, y0 + 2), slice(x0, x1)), (slice(y1 - 2, y1), slice(x0, x1)),
                       (slice(y0, y1), slice(x0, x0 + 2)), (slice(y0, y1), slice(x1 - 2, x1))):
            im[ry, rx] = (255, 200, 0)
    return full, ins


def main():
    cor = list(csv.DictReader(open(os.path.join(OUT, "cor.csv"))))
    def calib(sid, x_suffix, y):
        out = {}
        for r in cor:
            if r["x"] == sid + x_suffix and r["y"] == y:
                out[int(r["bin_um"])] = (r["rho"], r["p_shift"])
        return out
    tfc, zc = s52.open_cosmx(s53.SAMP)
    sections = []
    for sid, *_ in s53.SLIDES:
        reg = s53.load_reg(sid)
        lab_c = np.load(os.path.join(s53.REG, sid + "_lab_c.npy"))
        pr = {int(r["piece"]): r for r in csv.DictReader(open(os.path.join(s53.REG, sid + "_pieces.csv")))}
        ff = {int(r["piece"]): r for r in csv.DictReader(open(os.path.join(s53.REG, sid + "_field_fit.csv")))}
        cf = calib(sid, "_nuclei", "cosmx_nuclei")
        ca = calib(sid, "_nuclei_affine", "cosmx_nuclei")
        cr = calib(sid, "_nuclei", s53.CHAIN_REF + "_nuclei")
        rows = "".join("<tr><td>%d um</td><td>%s</td><td>%s</td><td>%s</td></tr>" % (
            b, "rho %s (p %s)" % cf[b] if b in cf else "", "rho %s (p %s)" % ca[b] if b in ca else "",
            "rho %s (p %s)" % cr[b] if b in cr else "&ndash;") for b in sorted(cf))
        body = ["<h2>%s</h2>" % html.escape(LABEL[sid]),
                "<table class=cal><tr><th>bin</th><th>nuclei vs CosMx, as counted</th><th>vs CosMx, piece affine only</th>"
                "<th>vs level 21 (2024 sister)</th></tr>%s</table>" % rows]
        for k, (C, field) in sorted(reg.items()):
            print(sid, k, flush=True)
            full, ins = panels(sid, k, C, field, lab_c, zc)
            p, f = pr.get(k, {}), ff.get(k, {})
            meta = "piece %d &middot; scale %s &middot; band-passed correlation, piece fit %s &rarr; final %s &middot; field %s" % (
                k, p.get("scale", ""), f.get("rho_bp_L4_piece_fit", ""), f.get("rho_bp_L4_final", ""),
                "used (%s, median %s um)" % (f.get("final_pass", ""), f.get("median_disp_um_" + f.get("final_pass", ""), ""))
                if field is not None else "not used")
            fig = "".join("<figure><img src='%s'><figcaption>%s</figcaption></figure>" % (uri(a), c)
                          for a, c in zip(full, ("CosMx DNA", "slide, warped onto CosMx", "overlay (magenta CosMx, green slide)")))
            fig2 = "".join("<figure><img src='%s'><figcaption>%s, 2 mm inset</figcaption></figure>" % (uri(a), c)
                           for a, c in zip(ins, ("CosMx DNA", "slide", "overlay")))
            body.append("<div class=meta>%s</div><div class=row>%s</div><div class=row>%s</div>" % (meta, fig, fig2))
        sections.append("<section>%s</section>" % "".join(body))
    tfc.close()
    page = """<!DOCTYPE html><html><head><meta charset=utf-8><title>Step 53: IB1 slide registrations onto CosMx</title>
<style>body{font-family:system-ui,sans-serif;margin:20px;color:#222;max-width:2400px}
h1{font-size:22px}h2{font-size:18px;margin-top:36px;border-top:2px solid #0b3d7a;padding-top:10px}
.row{display:flex;gap:10px;flex-wrap:wrap;margin:6px 0}figure{margin:0}figure img{display:block;max-width:100%%;
border:1px solid #ccc;background:#000}figcaption{font-size:12px;color:#555}.meta{font-size:13px;margin-top:14px}
table.cal{border-collapse:collapse;font-size:13px}table.cal td,table.cal th{border:1px solid #ccc;padding:3px 8px}
.note{background:#f4f6fa;border-left:4px solid #0b3d7a;padding:8px 12px;font-size:14px;max-width:1100px}</style></head><body>
<h1>Step 53: registrations of the IB1 slides onto the CosMx section</h1>
<div class=note>Each slide is shown on the CosMx canvas grid (level 5, 3.85 um/px) by the transform its counts used.
Left: CosMx DNA. Middle: the slide in its own colours. Right: overlay, magenta = CosMx DNA, green = the slide's
hematoxylin, each drawn over its own footprint (CosMx: the imaged pixels of this piece; slide: wherever it has
tissue), so outline mismatch is visible: pure magenta = CosMx imaged but no slide tissue there, pure green = slide
tissue outside the CosMx piece (overhang, or the slide's other piece within the 1.5 mm margin). Where structure
lines up it turns white/grey. At full-panel size a pixel is ~13 um, so only follicle-scale texture is visible:
judge alignment on the insets. The yellow box marks the 2 mm inset below each row.
The calibration table is the test: nucleus density per bin on the slide against CosMx DNA nuclei (Spearman rho,
p from a 1.5-4 mm shift null). Every glass slide is its own section: the CosMx-section H&E is a serial section, the
2024 slides are other levels of the block. Only the CosMx-section H&E and level 21 calibrate (level 21 at ~800 um);
level 1, CD3 and CD30 are placed by tissue outline only, which on these nearly round pieces leaves rotation loose.</div>
%s</body></html>""" % "".join(sections)
    path = os.path.join(OUT, "registration_viewer.html")
    open(path, "w").write(page)
    print("wrote", path, "%.1f MB" % (len(page) / 1e6))


if __name__ == "__main__":
    main()
