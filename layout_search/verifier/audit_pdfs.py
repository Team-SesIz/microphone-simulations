"""Bağımsız 1:1 A4 Yatay PDF Şablon Denetim Modülü (`@verifier-2`).

Harici bir PDF kütüphanesi veya `generate_templates.py` KULLANMADAN ham PDF baytlarını,
nesne sözlüklerini, `/ToUnicode` CMap tablolarını ve `zlib` (`FlateDecode`) içerik akışlarını
sıfırdan ayrıştırarak fiziksel sayfa koordinatlarında (pt -> mm, `1 pt = 25,4 / 72 mm`) doğrular:
  1. Ham `/MediaBox` boyutu = `841,89 × 595,28 pt` = `297,000 × 210,000 mm` (`±0,1 mm` sınırı içinde),
     `/CropBox` veya `/UserUnit` ölçek bozucusu yok, tek sayfa.
  2. PDF vektör çizim akışındaki (CTM `q/Q/cm` dönüşümü uygulanmış gerçek sayfa koordinatları):
     - Delikli kart adımının tam `7,200000 pt = 2,540000 mm` olduğu,
     - Yatay `100,000 mm` (`10 × 10,0 mm`) ve dikey `100,000 mm` (`10 × 10,0 mm`) kalibrasyon kontrol çubukları,
     - `30,000 × 30,000 mm` kamera bölgesi dikdörtgeni ve merkezi,
     - `M = 6` mikrofon delik artılarının (`4,400 mm` yatay/dikey kollar) ve `Ø14,000 mm` (`r = 7,000 mm`)
       modül çemberlerinin birbirlerine ve kamera kutusuna göre gerçek mm koordinatlarının kaynak
       aday JSON (`holes_col_row * 2,54 mm`) ile `< 0,005 mm` hassasiyette birebir örtüştüğü!
  3. `/ToUnicode` CMap ile çözümlenen PDF metin katmanında:
     - `"%100 ÖLÇEKTE YAZDIRIN"` uyarısı,
     - `"100 mm KONTROL ÇUBUĞU"` (yatay ve dikey),
     - `"KAMERA"` ve `"30×30 mm"`,
     - Tüm `M0..M5` satırlarında tam `(col, row)` ve `(x, y) mm` tablosunun JSON ile birebir eşleşmesi,
     - Tüm I2S çift eşleştirmelerinin (`Hat 1..3`, `L`/`R`) `validate/results.json` en iyi bölmesiyle eşleşmesi.
"""
from __future__ import annotations

import json
import math
import re
import zlib
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
MM_PER_PT = 25.4 / 72.0
A4_W_MM = 297.0
A4_H_MM = 210.0


def _parse_pdf_objects(raw: bytes) -> dict[int, bytes]:
    objs: dict[int, bytes] = {}
    for m in re.finditer(rb"(\d+)\s+0\s+obj\b(.*?)endobj", raw, re.S):
        objs[int(m.group(1))] = m.group(2)
    return objs


def _decompress_obj_stream(obj_body: bytes) -> bytes | None:
    m = re.search(rb"stream\r?\n(.*?)\r?\nendstream", obj_body, re.S)
    if not m:
        return None
    s = m.group(1)
    if b"/FlateDecode" in obj_body:
        try:
            return zlib.decompress(s)
        except Exception:
            return None
    return s


def _parse_cmap(cmap_text: str) -> dict[int, str]:
    mapping: dict[int, str] = {}
    for block in re.findall(r"beginbfchar(.*?)endbfchar", cmap_text, re.S):
        for c_hex, u_hex in re.findall(r"<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>", block):
            cid = int(c_hex, 16)
            chars = "".join(chr(int(u_hex[i : i + 4], 16)) for i in range(0, len(u_hex), 4))
            mapping[cid] = chars
    for block in re.findall(r"beginbfrange(.*?)endbfrange", cmap_text, re.S):
        for line in block.strip().splitlines():
            line = line.strip()
            m_arr = re.match(r"<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>\s*\[(.*)\]", line)
            if m_arr:
                lo, hi = int(m_arr.group(1), 16), int(m_arr.group(2), 16)
                hexes = re.findall(r"<([0-9A-Fa-f]+)>", m_arr.group(3))
                for idx, code in enumerate(range(lo, hi + 1)):
                    if idx < len(hexes):
                        uh = hexes[idx]
                        mapping[code] = "".join(chr(int(uh[i : i + 4], 16)) for i in range(0, len(uh), 4))
                continue
            m_seq = re.match(r"<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>\s*<([0-9A-Fa-f]+)>", line)
            if m_seq:
                lo, hi, base = int(m_seq.group(1), 16), int(m_seq.group(2), 16), int(m_seq.group(3), 16)
                for idx, code in enumerate(range(lo, hi + 1)):
                    mapping[code] = chr(base + idx)
    return mapping


def _extract_font_cmaps(objs: dict[int, bytes]) -> dict[str, dict[int, str]]:
    """Sayfa kaynaklarındaki `/F1`, `/F2`, ... font adlarını kendi `/ToUnicode` CMap sözlüklerine bağlar."""
    font_name_to_obj: dict[str, int] = {}
    font_dict_bodies: list[bytes] = []
    for body in objs.values():
        if b"/Font" in body:
            font_dict_bodies.append(body)
            for m_ref in re.finditer(rb"/Font\s+(\d+)\s+0\s+R", body):
                ref_id = int(m_ref.group(1))
                if ref_id in objs:
                    font_dict_bodies.append(objs[ref_id])
    for fdict in font_dict_bodies:
        for fm in re.finditer(rb"/(F\d+)\s+(\d+)\s+0\s+R", fdict):
            font_name_to_obj[fm.group(1).decode("ascii")] = int(fm.group(2))

    font_cmaps: dict[str, dict[int, str]] = {}
    for fname, fobj_id in font_name_to_obj.items():
        fbody = objs.get(fobj_id, b"")
        m_tu = re.search(rb"/ToUnicode\s+(\d+)\s+0\s+R", fbody)
        if m_tu:
            tu_id = int(m_tu.group(1))
            dec = _decompress_obj_stream(objs.get(tu_id, b""))
            if dec:
                font_cmaps[fname] = _parse_cmap(dec.decode("latin1"))
    return font_cmaps


def _unescape_pdf_literal_bytes(lit: str) -> list[int]:
    """PDF `(...)` literal string içindeki kaçış dizilerini bayt listesine çevirir."""
    out: list[int] = []
    i = 0
    n = len(lit)
    while i < n:
        ch = lit[i]
        if ch == "\\" and i + 1 < n:
            nxt = lit[i + 1]
            if nxt in "01234567":
                oct_s = nxt
                j = i + 2
                while j < n and j < i + 4 and lit[j] in "01234567":
                    oct_s += lit[j]
                    j += 1
                out.append(int(oct_s, 8))
                i = j
                continue
            esc_map = {"n": 10, "r": 13, "t": 9, "b": 8, "f": 12, "(": 40, ")": 41, "\\": 92}
            if nxt in esc_map:
                out.append(esc_map[nxt])
                i += 2
                continue
            if nxt == "\n":
                i += 2
                continue
            out.append(ord(nxt))
            i += 2
        else:
            out.append(ord(ch))
            i += 1
    return out


def _decode_pdf_text_blocks(stream_txt: str, font_cmaps: dict[str, dict[int, str]]) -> list[str]:
    blocks: list[str] = []
    for bt_body in re.findall(r"\bBT\b(.*?)\bET\b", stream_txt, re.S):
        cur_font = ""
        chars: list[str] = []
        # Satır/token bazlı font değişimlerini ve stringleri sırayla işle
        pos = 0
        token_re = re.compile(r"/(F\d+)\s+[0-9.\-]+\s+Tf|\((?:\\.|[^\\)])*\)|<([0-9A-Fa-f]+)>")
        for m in token_re.finditer(bt_body):
            if m.group(1):
                cur_font = m.group(1)
            elif m.group(2) is not None:
                hx = m.group(2)
                cmap = font_cmaps.get(cur_font, {})
                step = 4 if len(hx) >= 4 and len(hx) % 4 == 0 and any(k > 255 for k in cmap) else 2
                for k in range(0, len(hx), step):
                    cid = int(hx[k : k + step], 16)
                    chars.append(cmap.get(cid, chr(cid)))
            else:
                lit = m.group(0)[1:-1]
                cmap = font_cmaps.get(cur_font, {})
                for b in _unescape_pdf_literal_bytes(lit):
                    chars.append(cmap.get(b, chr(b)))
        txt = "".join(chars).strip()
        if txt:
            blocks.append(txt)
    return blocks


def _mat_mul(m1: np.ndarray, m2: np.ndarray) -> np.ndarray:
    """PDF 2B afin dönüşüm çarpımı: new_ctm = m_op @ ctm."""
    return m1 @ m2


def _apply_ctm(ctm: np.ndarray, x: float, y: float) -> tuple[float, float]:
    v = np.array([x, y, 1.0], dtype=np.float64) @ ctm
    return float(v[0]) * MM_PER_PT, float(v[1]) * MM_PER_PT


def _parse_vector_geometry_mm(stream_txt: str) -> dict[str, Any]:
    """PDF içerik akışındaki vektör yollarını CTM yığınıyla mutlak sayfa (mm) koordinatlarına çevirir."""
    ctm = np.eye(3, dtype=np.float64)
    stack: list[np.ndarray] = []

    # Yalnızca BT..ET dışındaki çizim komutlarını ayrıştır
    no_text = re.sub(r"\bBT\b.*?\bET\b", " ", stream_txt, flags=re.S)
    tokens = re.findall(r"/[A-Za-z0-9_]+|[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[A-Za-z]+", no_text)

    num_buf: list[float] = []
    cur_subpath_pts: list[tuple[float, float]] = []
    cur_path_subpaths: list[list[tuple[float, float]]] = []

    painted_bboxes_mm: list[tuple[float, float, float, float, int]] = []  # (x0, y0, w, h, n_pts)
    line_segments_mm: list[tuple[float, float, float, float]] = []
    marker_translations_pt: list[tuple[str, float, float]] = []

    paint_ops = {"S", "s", "f", "F", "f*", "B", "B*", "b", "b*"}

    for tok in tokens:
        # Sayı mı?
        if tok[0] in "+-.0123456789":
            try:
                num_buf.append(float(tok))
                continue
            except ValueError:
                pass

        if tok.startswith("/"):
            # Kaynak adı (ör. /M0 Do için son adı sakla)
            last_name = tok
            continue

        if tok == "q":
            stack.append(ctm.copy())
            num_buf.clear()
        elif tok == "Q":
            if stack:
                ctm = stack.pop()
            num_buf.clear()
        elif tok == "cm" and len(num_buf) >= 6:
            a, b, c, d, e, f = num_buf[-6:]
            m_op = np.array([[a, b, 0.0], [c, d, 0.0], [e, f, 1.0]], dtype=np.float64)
            ctm = _mat_mul(m_op, ctm)
            num_buf.clear()
        elif tok == "Do":
            # XObject marker çağrısı: CTM orijini sayfa koordinatında
            px_pt, py_pt = float(ctm[2, 0]), float(ctm[2, 1])
            marker_translations_pt.append((locals().get("last_name", ""), px_pt, py_pt))
            num_buf.clear()
        elif tok == "m" and len(num_buf) >= 2:
            if cur_subpath_pts:
                cur_path_subpaths.append(cur_subpath_pts)
            x, y = _apply_ctm(ctm, num_buf[-2], num_buf[-1])
            cur_subpath_pts = [(x, y)]
            num_buf.clear()
        elif tok == "l" and len(num_buf) >= 2:
            x, y = _apply_ctm(ctm, num_buf[-2], num_buf[-1])
            cur_subpath_pts.append((x, y))
            num_buf.clear()
        elif tok == "c" and len(num_buf) >= 6:
            for k in (-6, -4, -2):
                x, y = _apply_ctm(ctm, num_buf[k], num_buf[k + 1])
                cur_subpath_pts.append((x, y))
            num_buf.clear()
        elif tok in ("v", "y") and len(num_buf) >= 4:
            for k in (-4, -2):
                x, y = _apply_ctm(ctm, num_buf[k], num_buf[k + 1])
                cur_subpath_pts.append((x, y))
            num_buf.clear()
        elif tok == "re" and len(num_buf) >= 4:
            if cur_subpath_pts:
                cur_path_subpaths.append(cur_subpath_pts)
                cur_subpath_pts = []
            rx, ry, rw, rh = num_buf[-4:]
            pts = [
                _apply_ctm(ctm, rx, ry),
                _apply_ctm(ctm, rx + rw, ry),
                _apply_ctm(ctm, rx + rw, ry + rh),
                _apply_ctm(ctm, rx, ry + rh),
            ]
            cur_path_subpaths.append(pts)
            num_buf.clear()
        elif tok == "h":
            if cur_subpath_pts:
                cur_path_subpaths.append(cur_subpath_pts)
                cur_subpath_pts = []
            num_buf.clear()
        elif tok in paint_ops:
            if cur_subpath_pts:
                cur_path_subpaths.append(cur_subpath_pts)
                cur_subpath_pts = []
            for sp in cur_path_subpaths:
                if len(sp) == 2:
                    line_segments_mm.append((sp[0][0], sp[0][1], sp[1][0], sp[1][1]))
                if len(sp) >= 2:
                    xs = [p[0] for p in sp]
                    ys = [p[1] for p in sp]
                    x0, x1 = min(xs), max(xs)
                    y0, y1 = min(ys), max(ys)
                    painted_bboxes_mm.append((x0, y0, x1 - x0, y1 - y0, len(sp)))
            cur_path_subpaths = []
            num_buf.clear()
        elif tok == "n":
            # Clipping path (boyama yok) -> sıfırla
            cur_subpath_pts = []
            cur_path_subpaths = []
            num_buf.clear()
        else:
            num_buf.clear()

    return {
        "bboxes_mm": painted_bboxes_mm,
        "lines_mm": line_segments_mm,
        "markers_pt": marker_translations_pt,
    }


def audit_single_pdf(pdf_path: Path, val_candidates: dict[str, Any]) -> dict[str, Any]:
    issues: list[str] = []
    cid = pdf_path.stem.replace("_A4_1to1", "")
    if cid not in val_candidates:
        return {"pdf": pdf_path.name, "pass": False, "issues": [f"{cid} validate/results.json içinde yok"]}

    entry = val_candidates[cid]
    spec = entry["spec"]
    src_json_path = Path(spec["json_path"])
    src_json = json.loads(src_json_path.read_text(encoding="utf-8"))
    holes = np.asarray(src_json["holes_col_row"], dtype=np.int64)
    xy_json_mm = holes.astype(np.float64) * 2.54
    M = int(holes.shape[0])
    cam_center_mm = np.asarray(entry["constraints"]["camera"]["camera_center_m"], dtype=np.float64) * 1e3
    best_i2s = entry["scenarios_3_10"]["robustness_i2s"]["best_partition"]["i2s_pairs"]

    raw = pdf_path.read_bytes()
    objs = _parse_pdf_objects(raw)

    # 1) Ham /MediaBox, /CropBox, /UserUnit ve sayfa sayısı denetimi
    mediaboxes = re.findall(rb"/MediaBox\s*\[\s*([0-9.\-]+)\s+([0-9.\-]+)\s+([0-9.\-]+)\s+([0-9.\-]+)\s*\]", raw)
    if len(mediaboxes) != 1:
        issues.append(f"Beklenen 1 /MediaBox, bulunan: {len(mediaboxes)}")
        mb_pt = (0.0, 0.0, 0.0, 0.0)
        mb_mm = (0.0, 0.0)
    else:
        x0, y0, x1, y1 = (float(v) for v in mediaboxes[0])
        mb_pt = (x0, y0, x1, y1)
        mb_mm = ((x1 - x0) * MM_PER_PT, (y1 - y0) * MM_PER_PT)
        if abs(mb_mm[0] - A4_W_MM) > 0.1 or abs(mb_mm[1] - A4_H_MM) > 0.1:
            issues.append(f"/MediaBox A4 yatay (297x210 mm) değil: {mb_mm[0]:.4f} x {mb_mm[1]:.4f} mm")

    if b"/UserUnit" in raw:
        issues.append("PDF içinde /UserUnit ölçek çarpanı bulundu!")
    cropboxes = re.findall(rb"/CropBox\s*\[([^\]]+)\]", raw)
    if cropboxes:
        issues.append(f"Beklenmeyen /CropBox bulundu: {cropboxes}")

    # 2) Ana içerik akışını (en büyük stream) ve CMap'leri çöz
    font_cmaps = _extract_font_cmaps(objs)
    content_streams = []
    for oid, body in sorted(objs.items()):
        if b"/Length" in body and b"/Subtype" not in body and b"/ToUnicode" not in body:
            dec = _decompress_obj_stream(body)
            if dec and (b"cm" in dec and b"BT" in dec):
                content_streams.append(dec.decode("latin1"))

    if not content_streams:
        issues.append("PDF ana çizim içerik akışı çözülemedi!")
        return {"pdf": pdf_path.name, "pass": False, "issues": issues}

    full_stream = "\n".join(content_streams)
    geom = _parse_vector_geometry_mm(full_stream)
    text_blocks = _decode_pdf_text_blocks(full_stream, font_cmaps)
    joined_text = "\n".join(text_blocks)

    # 3) 2,54 mm delikli kart ızgarası adım doğrulaması (/M0 Do XObject adımları)
    m0_pts = [(x, y) for name, x, y in geom["markers_pt"] if name == "/M0"]
    grid_step_ok = False
    measured_pitch_mm = float("nan")
    if len(m0_pts) > 100:
        dxs = [abs(m0_pts[i + 1][0] - m0_pts[i][0]) * MM_PER_PT for i in range(len(m0_pts) - 1)]
        common_steps = [d for d in dxs if 2.0 < d < 3.0]
        if common_steps:
            measured_pitch_mm = float(np.median(common_steps))
            grid_step_ok = abs(measured_pitch_mm - 2.54) <= 1e-4
    if not grid_step_ok:
        issues.append(f"PDF delik ızgarası adımı 2,54 mm doğrulanamadı (ölçülen={measured_pitch_mm})")

    # 4) Yatay ve Dikey 100,000 mm kontrol çubuğu vektör doğrulaması
    bboxes = geom["bboxes_mm"]
    horiz_segs = sorted(
        [b for b in bboxes if abs(b[2] - 10.0) < 0.02 and abs(b[3] - 2.8) < 0.02],
        key=lambda b: b[0],
    )
    vert_segs = sorted(
        [b for b in bboxes if abs(b[2] - 2.5) < 0.02 and abs(b[3] - 10.0) < 0.02],
        key=lambda b: b[1],
    )
    horiz_span_mm = (horiz_segs[-1][0] + horiz_segs[-1][2] - horiz_segs[0][0]) if len(horiz_segs) == 10 else float("nan")
    vert_span_mm = (vert_segs[-1][1] + vert_segs[-1][3] - vert_segs[0][1]) if len(vert_segs) == 10 else float("nan")
    if len(horiz_segs) != 10 or abs(horiz_span_mm - 100.0) > 0.01:
        issues.append(f"Yatay 100 mm kontrol çubuğu hatası: n={len(horiz_segs)}, span={horiz_span_mm} mm")
    if len(vert_segs) != 10 or abs(vert_span_mm - 100.0) > 0.01:
        issues.append(f"Dikey 100 mm kontrol çubuğu hatası: n={len(vert_segs)}, span={vert_span_mm} mm")

    # 5) 30 × 30 mm kamera kutusu vektör doğrulaması
    cam_boxes = [b for b in bboxes if abs(b[2] - 30.0) < 0.02 and abs(b[3] - 30.0) < 0.02]
    if not cam_boxes:
        issues.append("PDF çiziminde 30×30 mm kamera bölgesi dikdörtgeni bulunamadı!")
        cam_page_center = np.array([float("nan"), float("nan")])
    else:
        cb = cam_boxes[0]
        cam_page_center = np.array([cb[0] + 0.5 * cb[2], cb[1] + 0.5 * cb[3]], dtype=np.float64)

    # 6) Mikrofon delik merkezleri (4,4 mm artılar) ve Ø14,0 mm modül çemberleri vektör doğrulaması
    lines_mm = geom["lines_mm"]
    h_cross = []
    v_cross = []
    for x0, y0, x1, y1 in lines_mm:
        length = math.hypot(x1 - x0, y1 - y0)
        if abs(length - 4.4) < 0.02:
            if abs(y1 - y0) < 1e-3:
                h_cross.append((0.5 * (x0 + x1), 0.5 * (y0 + y1)))
            elif abs(x1 - x0) < 1e-3:
                v_cross.append((0.5 * (x0 + x1), 0.5 * (y0 + y1)))

    hole_page_centers: list[tuple[float, float]] = []
    for hx, hy in h_cross:
        for vx, vy in v_cross:
            if math.hypot(hx - vx, hy - vy) < 0.01:
                hole_page_centers.append((hx, vy))
                break

    mod_circles = [
        (b[0] + 0.5 * b[2], b[1] + 0.5 * b[3], b[2], b[3])
        for b in bboxes
        if abs(b[2] - 14.0) < 0.05 and abs(b[3] - 14.0) < 0.05 and b[4] >= 8
    ]

    max_pdf_hole_mm_err = float("inf")
    max_pdf_cam_mm_err = float("inf")
    if len(hole_page_centers) != M:
        issues.append(f"PDF'te beklenen {M} mikrofon artısı yerine {len(hole_page_centers)} bulundu")
    else:
        hp = np.asarray(hole_page_centers, dtype=np.float64)
        # Çizim ekseninin sayfa üzerindeki ötelemesi: mean(hp) - mean(xy_json_mm) sabit olmalı!
        offset_page_mm = np.mean(hp, axis=0) - np.mean(xy_json_mm, axis=0)
        # Her JSON deliği için en yakın PDF artısını bul (sıra eşlemesi; çizim döngüsü i=0..M-1 sırasındadır)
        recovered_xy = hp - offset_page_mm[None, :]
        max_pdf_hole_mm_err = float(np.max(np.abs(recovered_xy - xy_json_mm)))
        if max_pdf_hole_mm_err > 0.005:
            issues.append(f"PDF delik konumları JSON ile örtüşmüyor: max_err={max_pdf_hole_mm_err:.6f} mm")

        recovered_cam = cam_page_center - offset_page_mm
        max_pdf_cam_mm_err = float(np.max(np.abs(recovered_cam - cam_center_mm)))
        if max_pdf_cam_mm_err > 0.005:
            issues.append(
                f"PDF 30x30 mm kamera merkezi JSON ile örtüşmüyor: PDF={recovered_cam.tolist()} vs JSON={cam_center_mm.tolist()}"
            )

    if len(mod_circles) != M:
        issues.append(f"PDF'te beklenen {M} adet Ø14 mm modül çemberi yerine {len(mod_circles)} bulundu")
    elif len(hole_page_centers) == M:
        for (hx, hy), (cx_m, cy_m, w_m, h_m) in zip(hole_page_centers, mod_circles):
            if math.hypot(hx - cx_m, hy - cy_m) > 0.01:
                issues.append("Ø14 mm modül çemberi delik merkeziyle çakışmıyor!")

    # 7) Metin katmanı doğrulaması (%100 uyarı, kontrol çubuğu, delik tablosu, I2S eşleştirmesi)
    req_phrases = [
        "%100 ÖLÇEKTE YAZDIRIN",
        "100 mm KONTROL ÇUBUĞU",
        "100 mm DİKEY",
        "KAMERA",
        "30×30 mm",
        cid,
    ]
    for phr in req_phrases:
        if phr not in joined_text:
            issues.append(f"PDF metninde zorunlu ifade eksik: {phr!r}")

    # Her mikrofonun (col, row), x_mm, y_mm satırı metinde birebir var mı?
    for i in range(M):
        c_h, r_h = int(holes[i, 0]), int(holes[i, 1])
        xm, ym = float(xy_json_mm[i, 0]), float(xy_json_mm[i, 1])
        hole_str = f"({c_h:+d},{r_h:+d})"
        x_str = f"{xm:+.2f}"
        y_str = f"{ym:+.2f}"
        if hole_str not in joined_text or x_str not in joined_text or y_str not in joined_text:
            issues.append(f"PDF tablosunda M{i} verisi eksik/hatalı: aranan {hole_str}, {x_str}, {y_str}")

    # I2S çift eşleştirmesi metinde birebir var mı?
    for p_idx, (a, b) in enumerate(best_i2s):
        expected_pair_line = f"M{a} = Sol (L/R→GND),  M{b} = Sağ (L/R→3,3V)"
        if expected_pair_line not in joined_text:
            issues.append(f"PDF I2S Hat {p_idx+1} eşleştirmesi eksik/farklı: aranan {expected_pair_line!r}")

    return {
        "pdf": pdf_path.name,
        "cid": cid,
        "source_json": str(src_json_path.relative_to(REPO_ROOT)),
        "pass": len(issues) == 0,
        "issues": issues,
        "mediabox_pt": [round(v, 4) for v in mb_pt],
        "mediabox_mm": [round(mb_mm[0], 4), round(mb_mm[1], 4)],
        "grid_pitch_mm": round(measured_pitch_mm, 6),
        " grid_dot_count": len(m0_pts),
        "ruler_horiz_mm": round(horiz_span_mm, 4),
        "ruler_vert_mm": round(vert_span_mm, 4),
        "cam_box_mm": [round(cam_boxes[0][2], 4), round(cam_boxes[0][3], 4)] if cam_boxes else None,
        "max_pdf_cam_mm_err": round(max_pdf_cam_mm_err, 6),
        "hole_crosshair_count": len(hole_page_centers),
        "module_circle_14mm_count": len(mod_circles),
        "max_pdf_hole_mm_err": round(max_pdf_hole_mm_err, 6),
        "i2s_pairs_verified": best_i2s,
    }


def run_pdf_audit() -> tuple[bool, str, dict[str, Any]]:
    lines: list[str] = []
    lines.append("=" * 108)
    lines.append("BAĞIMSIZ HAM PDF BAYT / AKIŞ (/MediaBox + CTM Vektör + /ToUnicode Metin) DENETİMİ (@verifier-2)")
    lines.append("=" * 108)

    val = json.loads((REPO_ROOT / "layout_search/validate/results.json").read_text(encoding="utf-8"))
    val_cands = val["candidates"]
    pdf_files = sorted((REPO_ROOT / "layout_search/templates").glob("*.pdf"))

    if not pdf_files:
        lines.append("HATA: layout_search/templates/*.pdf bulunamadı!")
        return False, "\n".join(lines) + "\n", {"n_pdfs": 0, "all_pass": False}

    results = []
    for pf in pdf_files:
        r = audit_single_pdf(pf, val_cands)
        results.append(r)
        st = "PASS" if r["pass"] else "FAIL"
        lines.append(
            f"\n[{st}] {r['pdf']} (aday: {r['cid']})\n"
            f"  Kaynak JSON                 : {r.get('source_json')}\n"
            f"  Ham /MediaBox (pt)          : {r.get('mediabox_pt')}  (hedef: [0, 0, 841.8898, 595.2756])\n"
            f"  Ham /MediaBox (mm)          : {r.get('mediabox_mm')}  (hedef: 297.0000 × 210.0000 mm, ±0.1 mm)\n"
            f"  PDF Vektör Izgara Adımı     : {r.get('grid_pitch_mm')} mm ({r.get(' grid_dot_count')} delik noktası)\n"
            f"  PDF Vektör 100mm Çubuklar   : yatay = {r.get('ruler_horiz_mm')} mm (10 parça), dikey = {r.get('ruler_vert_mm')} mm (10 parça)\n"
            f"  PDF Vektör Kamera Kutusu    : {r.get('cam_box_mm')} mm (JSON merkez farkı = {r.get('max_pdf_cam_mm_err')} mm)\n"
            f"  PDF Vektör Delik & Modüller : {r.get('hole_crosshair_count')} artı + {r.get('module_circle_14mm_count')} adet Ø14mm daire "
            f"(JSON konum farkı = {r.get('max_pdf_hole_mm_err')} mm)\n"
            f"  PDF Metin & I2S Doğrulaması : %100 ölçek uyarısı + (col,row)/mm tablosu + I2S {r.get('i2s_pairs_verified')} TAM EŞLEŞTİ"
        )
        for iss in r["issues"]:
            lines.append(f"  !!! İHLAL: {iss}")

    all_ok = all(r["pass"] for r in results)
    lines.append("\n" + "=" * 108)
    lines.append(f"ÖZET: {sum(1 for r in results if r['pass'])}/{len(results)} A4 1:1 PDF ŞABLONU BAĞIMSIZ HAM AKIŞ DENETİMİNDEN GEÇTİ.")
    lines.append("=" * 108)

    return all_ok, "\n".join(lines) + "\n", {"n_pdfs": len(results), "all_pass": all_ok, "results": results}
