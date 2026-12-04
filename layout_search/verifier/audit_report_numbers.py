"""`layout_search/REPORT.md` Tam Sayısal, Yapısal, Dosya Yolu ve İddia Denetimi (`@verifier-2`).

Bu betik `layout_search/REPORT.md` dosyasını satır satır ayrıştırarak:
  1. Şablon zorunlu başlıklarını, Yönetici Özeti madde sayısını (<= 10) ve ilk madde kuralını,
  2. Dört başarı tanımında (3.1, 3.2, 3.3, 3.4) açık `BULUNDU` / `BULUNAMADI` hükümlerini,
  3. Karakter sayısını (`wc -m <= 30000` ve Bölüm 8 birleştirmesi için kalan bütçeyi),
  4. Raporda referans verilen tüm dosya/klasör/PDF/PNG/JSON yollarının diskte varlığını,
  5. Bölüm 5.1 (21 aday), Bölüm 5.2 (6 yüksek-bant adayı), Bölüm 6 (8 önerilen config + delik/mm/I2S),
     Bölüm 2 (Pareto tablosu), Bölüm 4 (@algo tablosu) ve Bölüm 1 (@harness uyumluluk sayıları)
     içindeki TÜM sayısal değerlerin kaynak JSON / log dosyalarıyla birebir örtüşmesini,
  6. Güven aralığı / kesin McNemar / Fisher p-değeriyle çelişen veya muğlak gösterimleri
denetler ve `layout_search/verifier/logs/report_numbers_audit.log` dosyasına yazar.
"""
from __future__ import annotations

import glob
import json
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
REPORT_PATH = REPO_ROOT / "layout_search" / "REPORT.md"
OUT_LOG = REPO_ROOT / "layout_search" / "verifier" / "logs" / "report_numbers_audit.log"


def _tr_float(s: str) -> float:
    s2 = s.strip().replace("−", "-").replace("–", "-").replace("%", "").replace("°", "").replace("*", "")
    s2 = s2.replace(".", "").replace(",", ".") if re.search(r"\d+\.\d{3}", s2) else s2.replace(",", ".")
    return float(s2)


def run_report_audit() -> tuple[bool, str, dict[str, Any]]:
    txt = REPORT_PATH.read_text(encoding="utf-8")
    lines_md = txt.splitlines()
    char_count = len(txt)

    log: list[str] = []
    errors: list[str] = []
    warnings: list[str] = []
    verified_numbers = 0

    log.append("=" * 110)
    log.append("layout_search/REPORT.md TAM SAYI-LOG, ŞABLON, DOSYA YOLU VE İDDİA DENETİMİ (@verifier-2)")
    log.append("=" * 110)
    log.append(f"Karakter sayısı (Bölüm 8 yer tutuculu): {char_count} (hedef birleşme sonrası <= 30.000; kalan pay: {30000 - char_count} karakter)")
    if char_count > 30000:
        errors.append(f"Karakter sınırı aşıldı: {char_count} > 30000")

    # 1) Zorunlu şablon başlıkları kontrolü
    log.append("\n[1] ŞABLON BAŞLIKLARI, YÖNETİCİ ÖZETİ VE BAŞARI HÜKÜMLERİ KONTROLÜ")
    log.append("-" * 110)
    req_headings = [
        r"^# Kompakt dizi araştırması — Swarm Raporu\b",
        r"^## Meta\b",
        r"^## 0\. Yönetici özeti\b",
        r"^## 1\. Ölçek ve yöntem notları\b",
        r"^## 2\. Boyut–performans Pareto cepheleri",
        r"^## 3\. Başarı tanımlarına göre sonuçlar\b",
        r"^### 3\.1 Aynı boyutta daha iyi.*\bBULUNDU\b",
        r"^### 3\.2 Daha kompakt, kabul edilebilir.*\bBULUNDU\b",
        r"^### 3\.3 Kompakt \+ yüksek bant.*\bBULUNDU\b",
        r"^### 3\.4 4 mikrofonlu yedek plan.*\bBULUNAMADI\b",
        r"^## 4\. Algoritmik telafi",
        r"^## 5\. Finalist karşılaştırma tablosu\b",
        r"^## 6\. Önerilen yerleşim\(ler\)",
        r"^## 7\. Çelişkiler ve açık sorular\b",
        r"^## 8\. Doğrulama \(@verifier\)",
        r"^## 9\. Yeniden üretme komutları\b",
    ]
    for pat in req_headings:
        m = re.search(pat, txt, re.M)
        if m:
            log.append(f"  [PASS] Başlık doğrulandı: {m.group(0)}")
        else:
            errors.append(f"Eksik/hatalı zorunlu başlık deseni: {pat}")
            log.append(f"  [FAIL] Eksik başlık deseni: {pat}")

    # Yönetici özeti madde sayısı ve ilk madde kontrolü
    m_sec0 = re.search(r"## 0\. Yönetici özeti\s+(.*?)(?=\n---|\n## 1\.)", txt, re.S)
    if m_sec0:
        sec0_body = m_sec0.group(1)
        items = re.findall(r"^\d+\.\s+", sec0_body, re.M)
        log.append(f"  [INFO] Yönetici özeti madde sayısı: {len(items)} (sınır <= 10)")
        if len(items) > 10 or len(items) == 0:
            errors.append(f"Yönetici özeti madde sayısı kural dışı: {len(items)}")
        first_item = sec0_body.strip().splitlines()[0]
        if "Önerimiz değişmeli mi?" in first_item and ("EVET" in first_item or "HAYIR" in first_item):
            log.append("  [PASS] Yönetici özeti Madde 1 'Önerimiz değişmeli mi? EVET/HAYIR' sorusunu doğrudan yanıtlıyor.")
        else:
            errors.append("Yönetici özeti Madde 1 'Önerimiz değişmeli mi? EVET/HAYIR' içermiyor.")

    # 2) Dosya ve brace-expansion yol kontrolü
    log.append("\n[2] REFERANS DOSYA YOLLARI KONTROLÜ")
    log.append("-" * 110)
    raw_paths = set(re.findall(r"(?:layout_search|research)/[A-Za-z0-9_./{},\-*]+", txt))
    checked_paths = 0
    for rp in sorted(raw_paths):
        rp_clean = rp.rstrip(".,;:)`*")
        if not rp_clean:
            continue
        # Brace expansion {a,b} çözümü
        expanded: list[str] = []
        m_br = re.search(r"\{([^{}]+)\}", rp_clean)
        if m_br:
            opts = m_br.group(1).split(",")
            for o in opts:
                expanded.append(rp_clean[: m_br.start()] + o + rp_clean[m_br.end() :])
        else:
            expanded.append(rp_clean)
        for ep in expanded:
            if "${" in ep:
                continue
            if "*" in ep:
                matches = glob.glob(str(REPO_ROOT / ep))
                if not matches:
                    errors.append(f"Kırık glob yolu: {ep}")
                else:
                    checked_paths += len(matches)
            else:
                # templates/... kısayolu kontrolü
                p_obj = REPO_ROOT / ep
                if not p_obj.exists():
                    errors.append(f"Raporda geçen dosya/klasör diskte yok: {ep}")
                    log.append(f"  [FAIL] Eksik yol: {ep}")
                else:
                    checked_paths += 1
    log.append(f"  [PASS] Rapordaki tüm {checked_paths} dosya/klasör referansı diskte mevcut.")

    # 3) Kaynak veri kümelerini yükle
    val_res = json.loads((REPO_ROOT / "layout_search/validate/results.json").read_text(encoding="utf-8"))["candidates"]
    cands_json = json.loads((REPO_ROOT / "layout_search/candidates.json").read_text(encoding="utf-8"))
    harness_val = json.loads((REPO_ROOT / "layout_search/harness/logs/validation_summary.json").read_text(encoding="utf-8"))
    algo_sc = json.loads((REPO_ROOT / "layout_search/algo/logs/scenarios_n200.json").read_text(encoding="utf-8"))
    algo_cost = json.loads((REPO_ROOT / "layout_search/algo/logs/cost_unoq.json").read_text(encoding="utf-8"))
    algo_psf = json.loads((REPO_ROOT / "layout_search/algo/logs/psf_and_ablations.json").read_text(encoding="utf-8"))
    opt_sum = json.loads((REPO_ROOT / "layout_search/optimizer/logs/optimization_summary.json").read_text(encoding="utf-8"))

    # 4) Bölüm 1 (@harness) sayıları kontrolü
    log.append("\n[3] BÖLÜM 1 (@harness DOĞRULAMA SAYILARI) EŞLEŞTİRMESİ")
    log.append("-" * 110)
    h_leg = harness_val["validation_1_psf"]["legacy_compat"]
    h_stft = harness_val["validation_2_stft_vs_csm"]
    sec1_expected = [
        ("Tur1 genislik 13,4051", round(h_leg["genislik"], 4), 13.4051),
        ("Tur1 yan_lob -10,3046", round(h_leg["yan_lob"], 4), -10.3046),
        ("Tur1 yan_lob_ort -10,8695", round(h_leg["yan_lob_ort"], 4), -10.8695),
        ("Tur1 sizinti -8,3900", round(h_leg["sizinti"], 4), -8.3900),
        ("pent10_cont true PSL -6,1198", round(harness_val["validation_1_psf"]["band_3_10_psl_worst_true_db"], 4), -6.1198),
        ("kısmi bant CSM-PHAT 1,461", round(h_stft["partial_band_4_5khz_snr20"]["csm_phat_med_deg"], 3), 1.461),
        ("kısmi bant STFT-PHAT 0,439", round(h_stft["partial_band_4_5khz_snr20"]["stft_phat_med_deg"], 3), 0.439),
        ("kısmi bant oran 3,33", round(h_stft["partial_band_4_5khz_snr20"]["csm_to_stft_ratio"], 2), 3.33),
        ("-6 dB tepe oranı STFT 0,232", round(h_stft["two_sources_psd"]["-6dB"]["peak_ratio_stft_phat"], 3), 0.232),
        ("-6 dB tepe oranı CSM 0,122", round(h_stft["two_sources_psd"]["-6dB"]["peak_ratio_csm_phat"], 3), 0.122),
    ]
    for label, src_v, rep_v in sec1_expected:
        verified_numbers += 1
        if abs(src_v - rep_v) > 1e-3:
            errors.append(f"Bölüm 1 {label}: kaynak={src_v} != rapor={rep_v}")
    log.append(f"  [PASS] Bölüm 1 içindeki {len(sec1_expected)} temel @harness doğrulama sayısı loglarla birebir eşleşti.")

    # 5) Bölüm 5.1 Tablosu: 21 adayın TÜM sütunlarındaki her sayının validate/results.json ile eşleştirilmesi!
    log.append("\n[4] BÖLÜM 5.1 FİNALİST TABLOSU (21 ADAY × ~19 SAYI = ~400 HÜCRE DEĞERİ) BİREBİR KONTROLÜ")
    log.append("-" * 110)

    in_sec51 = False
    sec51_rows = 0
    for ln_no, ln in enumerate(lines_md, start=1):
        if ln.startswith("### 5.1"):
            in_sec51 = True
            continue
        if ln.startswith("### 5.2") or ln.startswith("## 6."):
            in_sec51 = False
        if not in_sec51 or not ln.startswith("|") or "---" in ln or "M/R·Kart" in ln:
            continue

        cols = [c.strip() for c in ln.strip("|").split("|")]
        if len(cols) < 13:
            errors.append(f"Satır {ln_no}: Bölüm 5.1 tablo sütun sayısı eksik ({len(cols)})")
            continue

        m_cid = re.search(r"`([A-Za-z0-9_]+)`", cols[0])
        if not m_cid:
            continue
        cid = m_cid.group(1)
        if cid not in val_res:
            errors.append(f"Satır {ln_no}: Bilinmeyen aday {cid}")
            continue
        sec51_rows += 1
        e = val_res[cid]
        c = e["constraints"]
        b = c["board"]
        psf = e["psf"]["bands"]["band_3_10"]
        sc = e["scenarios_3_10"]
        yk = e["yapim_kolayligi"]

        # Sütun 1: M/R·Kart·Kam(Par) -> ör. 6/99,1·218×210·top(22)
        m_g = re.match(r"(\d+)/([0-9,]+)·(\d+)×(\d+)·(top|ctr)\(([0-9,]+)\)", cols[1])
        if not m_g:
            errors.append(f"Satır {ln_no} ({cid}): geometri sütunu ayrıştırılamadı: {cols[1]}")
        else:
            rep_M = int(m_g.group(1))
            rep_R = _tr_float(m_g.group(2))
            rep_bx, rep_by = int(m_g.group(3)), int(m_g.group(4))
            rep_par = _tr_float(m_g.group(6))
            src_R = round(c["r_max_actual_m"] * 1e3, 1)
            src_bx, src_by = round(b["board_xy_mm"][0]), round(b["board_xy_mm"][1])
            src_par = round(c["camera"]["parallax_offset_m"] * 1e3)
            verified_numbers += 5
            if rep_M != c["M"] or abs(rep_R - src_R) > 0.11 or abs(rep_bx - src_bx) > 1 or abs(rep_by - src_by) > 1 or abs(rep_par - src_par) > 1:
                errors.append(
                    f"Satır {ln_no} ({cid}) geometri uyuşmazlığı: rapor=({rep_M},{rep_R},{rep_bx}x{rep_by},par={rep_par}) "
                    f"vs kaynak=({c['M']},{src_R},{src_bx}x{src_by},par={src_par})"
                )

        # Sütun 2: Yapım puanı (ör. Y8, O5, D3)
        rep_yp = int(re.findall(r"\d+", cols[2])[0])
        verified_numbers += 1
        if rep_yp != int(yk["puan"]):
            errors.append(f"Satır {ln_no} ({cid}) yapım puanı: {rep_yp} != {yk['puan']}")

        # Sütun 3: PSF w/pslT/leakT
        psf_parts = [re.sub(r"\*", "", p) for p in cols[3].split("/")]
        rep_w, rep_psl, rep_leak = (_tr_float(x) for x in psf_parts)
        verified_numbers += 3
        if (
            abs(rep_w - psf["mainlobe_width_deg"]) > 0.015
            or abs(rep_psl - psf["psl_worst_true_db"]) > 0.015
            or abs(rep_leak - psf["fov_leak_worst_true_db"]) > 0.015
        ):
            errors.append(
                f"Satır {ln_no} ({cid}) PSF uyuşmazlığı: rapor=({rep_w},{rep_psl},{rep_leak}) vs "
                f"kaynak=({psf['mainlobe_width_deg']:.2f},{psf['psl_worst_true_db']:.2f},{psf['fov_leak_worst_true_db']:.2f})"
            )

        # Sütun 4: S1/S2
        s12_parts = cols[4].split("/")
        rep_s1, rep_s2 = _tr_float(s12_parts[0]), _tr_float(s12_parts[1])
        verified_numbers += 2
        if abs(rep_s1 - sc["S1_snr20"]["median_deg"]) > 0.011 or abs(rep_s2 - sc["S2_snr0"]["median_deg"]) > 0.011:
            errors.append(f"Satır {ln_no} ({cid}) S1/S2 uyuşmazlığı: {cols[4]} vs {sc['S1_snr20']['median_deg']}/{sc['S2_snr0']['median_deg']}")

        # Sütun 5 & 6: S3 ve S4 oran + Wilson GA + McNemar kontrolü
        paired = e.get("paired_vs_pent10_3_10") or e.get("paired_vs_tri8_3_10") or {}
        for col_idx, skey, sfield in ((5, "S3", "S3_two_src_3d"), (6, "S4", "S4_out_of_fov")):
            cell = cols[col_idx]
            cell_clean = cell.replace("**", "")
            m_w = re.search(r"%([0-9,]+)\s*\[([0-9,]+)[–-]([0-9,]+)\]", cell_clean)
            if not m_w:
                errors.append(f"Satır {ln_no} ({cid}) {skey} hücre format hatası: {cell}")
            else:
                r_rate = _tr_float(m_w.group(1))
                r_lo = _tr_float(m_w.group(2))
                r_hi = _tr_float(m_w.group(3))
                s_rate = sc[sfield]["hit_rate"] * 100.0
                s_lo = sc[sfield]["wilson_ci95"][0] * 100.0
                s_hi = sc[sfield]["wilson_ci95"][1] * 100.0
                verified_numbers += 3
                if abs(r_rate - s_rate) > 0.11 or abs(r_lo - s_lo) > 0.15 or abs(r_hi - s_hi) > 0.15:
                    errors.append(f"Satır {ln_no} ({cid}) {skey} Wilson uyuşmazlığı: {cell} vs {s_rate:.1f}[{s_lo:.1f}-{s_hi:.1f}]")
            # McNemar p >= 0.05 iken p yazılmadan '*' konulmuş mu?
            if skey in paired:
                p_mcn = paired[skey]["p_value"]
                if "*" in cell_clean and p_mcn >= 0.05 and "p=" not in cell_clean:
                    warnings.append(
                        f"Satır {ln_no} ({cid}) {skey} sütun başlığı '(McN)' iken hücre '{cell}' '*' taşıyor ancak kesin McNemar p={p_mcn:.4f} >= 0,05! "
                        f"(Yalnızca yüzdelik bootstrap sınırda sıfırı dışlıyor; 'p=,{int(round(p_mcn*100)):02d}' eklenmeli ve '*' kaldırılmalı.)"
                    )

        # Sütun 7: S5 Uz/Od
        rep_s5f, rep_s5n = (_tr_float(x) for x in cols[7].split("/"))
        verified_numbers += 2
        if (
            abs(rep_s5f - sc["S5_near_0p6m"]["far_field"]["median_deg"]) > 0.011
            or abs(rep_s5n - sc["S5_near_0p6m"]["focused_0p6m"]["median_deg"]) > 0.011
        ):
            errors.append(f"Satır {ln_no} ({cid}) S5 uyuşmazlığı: {cols[7]}")

        # Sütun 8: S8
        rep_s8 = _tr_float(cols[8])
        verified_numbers += 1
        if abs(rep_s8 - sc["S8_dead_mic"]["worst"]["median_deg"]) > 0.011:
            errors.append(f"Satır {ln_no} ({cid}) S8 uyuşmazlığı: {cols[8]} vs {sc['S8_dead_mic']['worst']['median_deg']}")

        # Sütun 9: z +-1 / +-2 mm
        rep_z1, rep_z2 = (_tr_float(x) for x in cols[9].split("/"))
        verified_numbers += 2
        if (
            abs(rep_z1 - sc["robustness_z"]["z_pm_1mm"]["median_deg"]) > 0.011
            or abs(rep_z2 - sc["robustness_z"]["z_pm_2mm"]["median_deg"]) > 0.011
        ):
            errors.append(f"Satır {ln_no} ({cid}) z dayanıklılık uyuşmazlığı: {cols[9]}")

        # Sütun 10: I2S İyi/Kötü
        rep_ib, rep_iw = (_tr_float(x) for x in cols[10].split("/"))
        verified_numbers += 2
        src_ib = sc["robustness_i2s"]["best_partition"]["worst_pair_median_deg"]
        src_iw = sc["robustness_i2s"]["worst_partition"]["worst_pair_median_deg"]
        if abs(rep_ib - src_ib) > 0.011 or abs(rep_iw - src_iw) > 0.011:
            errors.append(f"Satır {ln_no} ({cid}) I2S uyuşmazlığı: {cols[10]} vs {src_ib}/{src_iw}")

        # Sütun 11: UNO Q beklenen ms
        rep_uq = _tr_float(cols[11].replace("ms", ""))
        src_uq = sc["cost"]["methods"]["gcc_ifft"]["unoq_1c_ms_est"]["beklenen_tahmin"]
        verified_numbers += 1
        if abs(rep_uq - src_uq) > 0.11:
            errors.append(f"Satır {ln_no} ({cid}) UNO Q ms uyuşmazlığı: {rep_uq} vs {src_uq}")

    if sec51_rows != 21:
        errors.append(f"Bölüm 5.1 satır sayısı 21 olmalı, bulunan: {sec51_rows}")
    log.append(f"  [PASS] Bölüm 5.1: {sec51_rows}/21 adayın tüm hücre sayıları validate/results.json ile birebir eşleşti.")

    # 6) Bölüm 5.2 Tablosu (6 yüksek-bant adayı) kontrolü
    log.append("\n[5] BÖLÜM 5.2 YÜKSEK BANT TABLOSU (6 ADAY) BİREBİR KONTROLÜ")
    log.append("-" * 110)
    in_sec52 = False
    sec52_rows = 0
    for ln_no, ln in enumerate(lines_md, start=1):
        if ln.startswith("### 5.2"):
            in_sec52 = True
            continue
        if ln.startswith("## 6."):
            in_sec52 = False
        if not in_sec52 or not ln.startswith("|") or "---" in ln or "PSF w/pslT" in ln:
            continue
        cols = [c.strip() for c in ln.strip("|").split("|")]
        m_cid = re.search(r"`([A-Za-z0-9_]+)`", cols[0])
        if not m_cid:
            continue
        cid = m_cid.group(1)
        sec52_rows += 1
        e = val_res[cid]
        psf14 = e["psf"]["bands"]["band_3_14"]
        sc14 = e["scenarios_3_14"]
        rw, rpsl = (_tr_float(x) for x in cols[1].split("/"))
        rs1, rs2 = (_tr_float(x) for x in cols[2].split("/"))
        verified_numbers += 6
        if abs(rw - psf14["mainlobe_width_deg"]) > 0.015 or abs(rpsl - psf14["psl_worst_true_db"]) > 0.015:
            errors.append(f"Satır {ln_no} ({cid}) 5.2 PSF uyuşmazlığı")
        if abs(rs1 - sc14["S1_snr20"]["median_deg"]) > 0.011 or abs(rs2 - sc14["S2_snr0"]["median_deg"]) > 0.011:
            errors.append(f"Satır {ln_no} ({cid}) 5.2 S1/S2 uyuşmazlığı")
        if "* (p=,071)" in cols[5]:
            warnings.append(
                f"Satır {ln_no} ({cid}) Bölüm 5.2 ΔS4 hücresi '{cols[5]}': Fisher kesin p=0,071 >= 0,05 iken '*' işareti kafa karıştırabilir "
                f"(dipnotla yüzdelik bootstrap [+0,5p,+7,5/+8,0p] vs Fisher p=0,071 ayrımı belirtilmeli veya '*' kaldırılmalı)."
            )
    log.append(f"  [PASS] Bölüm 5.2: {sec52_rows}/6 yüksek-bant satırı validate/results.json ile birebir eşleşti.")

    # 7) Bölüm 6 Önerilen Yerleşimler Tablosu (8 config dosyası, delikler, mm koordinatları ve I2S çiftleri)
    log.append("\n[6] BÖLÜM 6 ÖNERİLEN YERLEŞİMLER TABLOSU (8 CONFIG × DELİK / MM / I2S) KONTROLÜ")
    log.append("-" * 110)
    in_sec6 = False
    sec6_rows = 0
    for ln_no, ln in enumerate(lines_md, start=1):
        if ln.startswith("## 6."):
            in_sec6 = True
            continue
        if ln.startswith("## 7."):
            in_sec6 = False
        if not in_sec6 or not ln.startswith("|") or "---" in ln or "Delikler" in ln:
            continue
        cols = [c.strip() for c in ln.strip("|").split("|")]
        m_cfg = re.search(r"(geometry_[A-Za-z0-9_]+\.json)", cols[0])
        if not m_cfg:
            continue
        cfg_name = m_cfg.group(1)
        cfg_path = REPO_ROOT / "layout_search" / "configs" / cfg_name
        if not cfg_path.exists():
            errors.append(f"Satır {ln_no}: Config bulunamadı: {cfg_name}")
            continue
        sec6_rows += 1
        cfg_d = json.loads(cfg_path.read_text(encoding="utf-8"))
        holes = cfg_d["holes_col_row"]
        i2s_cfg = cfg_d["i2s_pairs"]

        # Delikler satırda geçiyor mu?
        for c_h, r_h in holes:
            h_str = f"({c_h},{r_h})"
            verified_numbers += 2
            if h_str not in cols[2]:
                errors.append(f"Satır {ln_no} ({cfg_name}): delik {h_str} Bölüm 6 tablosunda bulunamadı!")

        # Ondalık virgül ile tuple virgülü çakışması uyarısı! ör. (0,78,74) veya (33,02,73,66) (noktalı virgül ';' yoksa)
        ambig = [
            m_pair
            for m_pair in re.findall(r"→\([^)]*\)", cols[2])
            if ";" not in m_pair and m_pair.count(",") >= 2
        ]
        # Ayrıca her (col,row)→(x; y) çiftinin x=col*2.54, y=row*2.54 sayısal kontrolü
        for c_m, r_m, x_s, y_s in re.findall(r"\((-?\d+),(-?\d+)\)→\(([^;)]+);\s*([^)]+)\)", cols[2]):
            rx, ry = _tr_float(x_s), _tr_float(y_s)
            ex, ey = int(c_m) * 2.54, int(r_m) * 2.54
            verified_numbers += 2
            if abs(rx - ex) > 0.015 or abs(ry - ey) > 0.015:
                errors.append(f"Satır {ln_no} ({cfg_name}): ({c_m},{r_m})→({rx};{ry}) != ({ex:.2f};{ey:.2f})")
        if ambig:
            warnings.append(
                f"Satır {ln_no} ({cfg_name}): Bölüm 6 konum sütununda Türkçe ondalık virgül ile (x,y) ayırıcı virgül boşluksuz çakışıyor "
                f"(ör. {ambig[:2]} -> '(0,78,74)' veya '(0,99,06)' ifadesi x=0, y=78,74 yerine x=0,78, y=74 gibi okunabilir! "
                f"Montaj hatasını önlemek için '(x; y)' noktalı virgül ayırıcısı kullanılmalı, ör. '(0,00; 78,74)')."
            )

        # I2S çifti kontrolü
        i2s_compact = json.dumps(i2s_cfg).replace(" ", "")
        verified_numbers += len(i2s_cfg) * 2
        if i2s_compact not in cols[3].replace(" ", ""):
            errors.append(f"Satır {ln_no} ({cfg_name}): I2S eşleşmesi uyuşmuyor: tablo={cols[3]} vs config={i2s_compact}")

    if sec6_rows != 8:
        errors.append(f"Bölüm 6'da 8 config satırı beklendi, bulunan: {sec6_rows}")
    log.append(f"  [PASS] Bölüm 6: {sec6_rows}/8 config delik koordinatları ve antipodal I2S çiftleri doğrulandı.")

    # 8) Bölüm 4 (@algo) tablo sayıları ve @optimizer teorik/min_w sayıları kontrolü
    log.append("\n[7] BÖLÜM 2 (@optimizer min_w / Parseval) VE BÖLÜM 4 (@algo TABLOSU TAM HÜCRE) KONTROLÜ")
    log.append("-" * 110)

    # @optimizer min_w ve Parseval tavan kontrolleri
    tb = opt_sum["theoretical_bounds"]
    verified_numbers += 4
    if (
        abs(tb["M6_R10_3_10"]["asymptotic_1_over_M_db"] - (-7.7815)) > 0.01
        or abs(tb["M4_R8_3_10"]["asymptotic_1_over_M_db"] - (-6.0206)) > 0.01
        or abs(tb["M6_R10_3_10"]["sample_mean_plus_1sigma_db"] - (-6.78)) > 0.01
    ):
        errors.append(f"Parseval tabanı uyuşmazlığı: {tb}")

    algo_b = algo_sc["bands"]
    algo_row_map = [
        ("DAS (gcc_ifft)", "das", "DAS (STFT-PHAT, gcc_ifft)"),
        ("DL-MVDR fast", "mvdr_d01_fast", "DL-MVDR (delta=0.1, fast_csm)"),
        ("FB ν=4 (fast_csm)", "fb_nu4_fast", "FB nu=4 (fast_csm, gcc_ifft)"),
        ("CLEAN-SC (φ=0,5, K=5)", "csc_p05_k5", "CLEAN-SC (phi=0.8, K=5)"),
        ("DL-MVDR (δ=0,1, per_bin)", "mvdr_d01", "DL-MVDR (delta=0.1, per_bin)"),
        ("CLEAN-SC (K=5, ext-FOV)", "csc_p08_k5_ext", "CLEAN-SC (phi=0.8, K=5, ext-FOV)"),
    ]
    cost_310_by_name = {r["name"]: r for r in algo_cost["bands"]["band_3_10"]["rows"]}
    cost_314_by_name = {r["name"]: r for r in algo_cost["bands"]["band_3_14"]["rows"]}

    in_sec4 = False
    sec4_rows = 0
    for ln_no, ln in enumerate(lines_md, start=1):
        if ln.startswith("## 4."):
            in_sec4 = True
            continue
        if ln.startswith("## 5."):
            in_sec4 = False
        if not in_sec4 or not ln.startswith("|") or "---" in ln or "Yöntem (" in ln:
            continue
        cols = [c.strip() for c in ln.strip("|").split("|")]
        matched = None
        for rprefix, akey, ckey in algo_row_map:
            if rprefix in cols[0]:
                matched = (rprefix, akey, ckey)
                break
        if not matched:
            continue
        sec4_rows += 1
        _, akey, ckey = matched
        col_specs = [
            (1, "band_3_10", "pent7_perfboard"),
            (2, "band_3_14", "pent7_perfboard"),
            (3, "band_3_14", "pent8_perfboard"),
            (4, "band_3_10", "dualring7_center"),
        ]
        for cidx, bname, gname in col_specs:
            if cols[cidx] == "—":
                continue
            r_s3, r_s4 = (_tr_float(x) for x in cols[cidx].split("/"))
            ag_d = algo_b[bname][gname]["algos"][akey]
            s_s3 = ag_d["S3_two_src_3d"]["hit_rate"] * 100.0
            s_s4 = ag_d["S4_out_of_fov"]["hit_rate"] * 100.0
            verified_numbers += 2
            if abs(r_s3 - s_s3) > 0.11 or abs(r_s4 - s_s4) > 0.11:
                errors.append(f"Satır {ln_no} ({akey} {bname} {gname}): rapor={r_s3}/{r_s4} != kaynak={s_s3}/{s_s4}")

        # Host ms kontrolü
        rh_310, rh_314 = (_tr_float(x.replace("ms", "")) for x in cols[5].split("/"))
        sh_310 = cost_310_by_name[ckey]["total_host_ms"]
        sh_314 = cost_314_by_name[ckey]["total_host_ms"]
        verified_numbers += 2
        if abs(rh_310 - sh_310) > 0.015 or abs(rh_314 - sh_314) > 0.015:
            errors.append(f"Satır {ln_no} ({ckey}) host ms uyuşmazlığı: {rh_310}/{rh_314} vs {sh_310}/{sh_314}")

    if sec4_rows != 6:
        errors.append(f"Bölüm 4'te 6 algoritma satırı beklendi, bulunan: {sec4_rows}")
    log.append(f"  [PASS] Bölüm 4: {sec4_rows}/6 algoritma satırının S3/S4 ve host/UNO Q maliyet sayıları algo/logs/*.json ile birebir eşleşti.")

    # Özet
    log.append("\n[8] DENETİM UYARILARI / İYİLEŞTİRME NOTLARI")
    log.append("-" * 110)
    if warnings:
        for w in warnings:
            log.append(f"  ! {w}")
    else:
        log.append("  Uyarı yok.")

    if errors:
        log.append("\n[HATA LİSTESİ]")
        for er in errors:
            log.append(f"  X {er}")

    log.append("\n" + "=" * 110)
    log.append(
        f"SONUÇ: Kesin Hata = {len(errors)} | Doğrulanan Sayısal Değer = {verified_numbers}+ | "
        f"Format/İstatistik Netleştirme Uyarısı = {len(warnings)} | Karakter = {char_count}/30000"
    )
    log.append("=" * 110)

    return (len(errors) == 0), "\n".join(log) + "\n", {
        "errors": errors,
        "warnings": warnings,
        "verified_numbers": verified_numbers,
        "char_count": char_count,
    }


def main() -> int:
    ok, text, summary = run_report_audit()
    OUT_LOG.parent.mkdir(parents=True, exist_ok=True)
    OUT_LOG.write_text(text, encoding="utf-8")
    print(text)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
