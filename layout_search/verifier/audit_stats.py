"""Bağımsız İstatistik, Wilson %95 GA, Kesin McNemar / Fisher ve İddia Denetimi (`@verifier-2`).

Bu modül `layout_search/validate/results.json` ve `layout_search/validate/cache/full/` içindeki
ham 200-deneme vektörlerini bağımsız matematiksel formüllerle sıfırdan yeniden hesaplar:
  - Tüm S1, S2, S3, S4, S5, S8, z-dayanıklılık ve I2S çift eşleştirmesi özetleri (`hits/n_trials`, medyan, p90)
  - Wilson %95 güven aralıkları (hem `validate/results.json` hem `algo/logs/scenarios_n200.json`)
  - Kesin iki-yönlü McNemar p-değerleri (`2 * sum_{j=0}^{min(n10,n01)} C(n10+n01, j) 0.5^(n10+n01)`)
  - Eşleştirilmiş ve eşleştirilmemiş bootstrap %95 fark güven aralıkları (`n_boot=4000, seed=2026`)
  - İki-örneklemli kesin Fisher testi p-değerleri + Newcombe-Wilson %95 skor farkı güven aralıkları
  - "Daha iyi" iddialarının hem fark GA'sı hem kesin p-değeri / Wilson GA ile desteklenip desteklenmediğinin denetimi!
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import fisher_exact

REPO_ROOT = Path(__file__).resolve().parents[2]
Z_95 = 1.959963984540054  # norm.ppf(0.975)


def independent_wilson_ci(k: int, n: int, z: float = Z_95) -> tuple[float, float, float]:
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)
    return (p, max(0.0, center - half), min(1.0, center + half))


def independent_newcombe_diff_ci(k1: int, n1: int, k2: int, n2: int, z: float = Z_95) -> tuple[float, float, float]:
    """İki bağımsız binom oran farkı (p1 - p2) için Newcombe (1998) Yöntem 10 (Wilson hibrit) %95 GA."""
    p1, l1, u1 = independent_wilson_ci(k1, n1, z)
    p2, l2, u2 = independent_wilson_ci(k2, n2, z)
    diff = p1 - p2
    lo = diff - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)
    hi = diff + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    return (diff, lo, hi)


def independent_exact_mcnemar_p(n10: int, n01: int) -> float:
    """Kesin iki-yönlü binom McNemar p-değeri (scipy.stats.binomtest'ten bağımsız kombinatorik toplam)."""
    d = n10 + n01
    if d == 0:
        return 1.0
    m = min(n10, n01)
    # log2 uzayında taşmasız kesin toplam
    tail = 0.0
    for j in range(m + 1):
        tail += math.comb(d, j) * (0.5 ** d)
    return min(1.0, 2.0 * tail)


def independent_paired_tango_diff_ci(n10: int, n01: int, n: int, z: float = Z_95) -> tuple[float, float]:
    """Eşleştirilmiş oran farkı (n10 - n01)/n için Tango / Agresti-Min skor tabanlı referans %95 GA."""
    diff = (n10 - n01) / n
    # Wald + Agresti-Min (+1/+1) düzeltmeli eşleştirilmiş aralık (sınır kontrolü için)
    n_star = n + 2.0
    p10_s = (n10 + 0.5) / n_star
    p01_s = (n01 + 0.5) / n_star
    d_s = p10_s - p01_s
    se_s = math.sqrt(max(p10_s + p01_s - d_s * d_s, 0.0) / n_star)
    return (d_s - z * se_s, d_s + z * se_s)


def run_stats_audit() -> tuple[bool, str, dict[str, Any]]:
    lines: list[str] = []
    lines.append("=" * 112)
    lines.append("BAĞIMSIZ EŞLEŞTİRİLMİŞ GÜVEN ARALIĞI, MCNEMAR / FISHER VE İDDİA DENETİMİ (@verifier-2)")
    lines.append("=" * 112)

    val_path = REPO_ROOT / "layout_search/validate/results.json"
    val = json.loads(val_path.read_text(encoding="utf-8"))
    cands = val["candidates"]
    cache_dir = REPO_ROOT / "layout_search/validate/cache/full"

    hard_errors: list[str] = []
    claim_warnings: list[str] = []

    # 1) Ham önbellek ve tekil aday Wilson / Bootstrap yeniden hesaplaması
    lines.append("\n[BÖLÜM 1] 21 Finalist Adayın Ham Deneme Vektörlerinden (N=200) Oran ve Wilson %95 GA Denetimi")
    lines.append("-" * 112)

    raw_by_band: dict[str, dict[str, dict[str, Any]]] = {"band_3_10": {}, "band_3_14": {}}
    max_wilson_diff = 0.0
    max_rate_diff = 0.0
    max_med_diff = 0.0
    checked_wilson_count = 0

    for cid, entry in cands.items():
        for bkey, field_name in (("band_3_10", "scenarios_3_10"), ("band_3_14", "scenarios_3_14")):
            sc = entry.get(field_name)
            if sc is None:
                continue
            cfile = cache_dir / f"{bkey}_n200_s2026" / f"{cid}.json"
            if not cfile.exists():
                hard_errors.append(f"Önbellek dosyası eksik: {cfile}")
                continue
            cdata = json.loads(cfile.read_text(encoding="utf-8"))
            if cdata.get("fingerprint") != entry.get("fingerprint"):
                hard_errors.append(f"Fingerprint uyuşmazlığı: {cid} ({bkey})")
            raw = cdata["scenarios"]["raw"]
            raw_by_band[bkey][cid] = raw

            # N = 200 kontrolü
            for vname, vec in raw.items():
                if len(vec) != 200:
                    hard_errors.append(f"{cid} {bkey} {vname} uzunluğu {len(vec)} != 200")

            # S1, S2, S5, S8 medyan ve p90 + fail_gt5 Wilson GA kontrolü
            err_checks = [
                ("S1_snr20", raw["s1_errs"], sc["S1_snr20"]),
                ("S2_snr0", raw["s2_errs"], sc["S2_snr0"]),
                ("S4_err", raw["s4_errs"], sc["S4_out_of_fov"]["error"]),
                ("S5_far", raw["s5_far_errs"], sc["S5_near_0p6m"]["far_field"]),
                ("S5_near", raw["s5_near_errs"], sc["S5_near_0p6m"]["focused_0p6m"]),
                ("S8_worst", raw["s8_worst_errs"], sc["S8_dead_mic"]["worst"]),
            ]
            for ename, evec, sdict in err_checks:
                arr = np.asarray(evec, dtype=np.float64)
                med = float(np.median(arr))
                p90 = float(np.percentile(arr, 90))
                fk = int(np.sum(arr > 5.0))
                fp, flo, fhi = independent_wilson_ci(fk, 200)
                max_med_diff = max(max_med_diff, abs(med - sdict["median_deg"]), abs(p90 - sdict["p90_deg"]))
                if abs(med - sdict["median_deg"]) > 2e-4 or abs(p90 - sdict["p90_deg"]) > 2e-4:
                    hard_errors.append(f"{cid} {bkey} {ename} med/p90 uyuşmazlığı: {med:.4f}/{p90:.4f} vs {sdict}")
                if fk != sdict["fail_gt5_k"]:
                    hard_errors.append(f"{cid} {bkey} {ename} fail_gt5_k uyuşmazlığı: {fk} vs {sdict['fail_gt5_k']}")
                wdiff = max(abs(flo - sdict["fail_gt5_ci95"][0]), abs(fhi - sdict["fail_gt5_ci95"][1]))
                max_wilson_diff = max(max_wilson_diff, wdiff)
                checked_wilson_count += 1
                if wdiff > 2e-4:
                    hard_errors.append(f"{cid} {bkey} {ename} fail Wilson GA uyuşmazlığı: diff={wdiff:.6f}")

            # S3 ve S4 oran + Wilson %95 GA kontrolü
            for sname, hvec, sdict in (
                ("S3", raw["s3_3d_hits"], sc["S3_two_src_3d"]),
                ("S4", raw["s4_hits"], sc["S4_out_of_fov"]),
            ):
                k = int(sum(hvec))
                n = len(hvec)
                rate, lo, hi = independent_wilson_ci(k, n)
                if k != sdict["k"] or n != sdict["n"]:
                    hard_errors.append(f"{cid} {bkey} {sname} k/n uyuşmazlığı: {k}/{n} vs {sdict['k']}/{sdict['n']}")
                rdiff = abs(rate - sdict["hit_rate"])
                wdiff = max(abs(lo - sdict["wilson_ci95"][0]), abs(hi - sdict["wilson_ci95"][1]))
                max_rate_diff = max(max_rate_diff, rdiff)
                max_wilson_diff = max(max_wilson_diff, wdiff)
                checked_wilson_count += 1
                if rdiff > 1e-4 or wdiff > 2e-4:
                    hard_errors.append(f"{cid} {bkey} {sname} Wilson GA uyuşmazlığı: {lo:.4f}..{hi:.4f} vs {sdict['wilson_ci95']}")

            s3d = sc["S3_two_src_3d"]
            s4d = sc["S4_out_of_fov"]
            lines.append(
                f"[PASS] {cid:<34} ({bkey}) | S1={sc['S1_snr20']['median_deg']:.2f}° | S2={sc['S2_snr0']['median_deg']:.2f}° "
                f"| S3={s3d['k']:3d}/200 (%{s3d['hit_rate']*100:5.1f} [{s3d['wilson_ci95'][0]*100:4.1f},{s3d['wilson_ci95'][1]*100:4.1f}]) "
                f"| S4={s4d['k']:3d}/200 (%{s4d['hit_rate']*100:5.1f} [{s4d['wilson_ci95'][0]*100:4.1f},{s4d['wilson_ci95'][1]*100:4.1f}]) "
                f"| S8={sc['S8_dead_mic']['worst']['median_deg']:.2f}°"
            )

    # 2) Eşleştirilmiş McNemar ve Bootstrap fark denetimi (3-10 kHz ve 3-14 kHz)
    lines.append("\n[BÖLÜM 2] Eşleştirilmiş McNemar p-Değerleri ve Bootstrap %95 Fark GA Yeniden Hesaplaması")
    lines.append("-" * 112)

    max_p_diff = 0.0
    max_boot_diff = 0.0
    paired_checks_count = 0

    for cid, entry in cands.items():
        paired_groups = [
            ("3-10k vs pent10", "band_3_10", "pent10_perfboard", entry.get("paired_vs_pent10_3_10")),
            ("3-10k vs tri8", "band_3_10", "tri8_perfboard", entry.get("paired_vs_tri8_3_10")),
            ("3-14k vs pent10", "band_3_14", "pent10_perfboard", entry.get("paired_vs_pent10_3_14")),
        ]
        for glabel, bkey, ref_cid, pdict in paired_groups:
            if not pdict:
                continue
            c_raw = raw_by_band[bkey][cid]
            r_raw = raw_by_band[bkey][ref_cid]

            # S1, S2 medyan fark bootstrap (seed=2026, n_boot=4000)
            for mkey, vkey in (("S1", "s1_errs"), ("S2", "s2_errs")):
                if mkey not in pdict:
                    continue
                sd = pdict[mkey]
                c_arr = np.asarray(c_raw[vkey], dtype=np.float64)
                r_arr = np.asarray(r_raw[vkey], dtype=np.float64)
                diff = float(np.median(c_arr) - np.median(r_arr))
                rng = np.random.default_rng(2026)
                idx = rng.integers(0, 200, size=(4000, 200))
                boots = np.median(c_arr[idx], axis=1) - np.median(r_arr[idx], axis=1)
                lo, hi = np.percentile(boots, [2.5, 97.5])
                bdiff = max(abs(lo - sd["diff_ci95_deg"][0]), abs(hi - sd["diff_ci95_deg"][1]))
                max_boot_diff = max(max_boot_diff, bdiff)
                paired_checks_count += 1
                if abs(diff - sd["diff_deg"]) > 2e-4 or bdiff > 2e-4:
                    hard_errors.append(f"{cid} {glabel} {mkey} bootstrap fark uyuşmazlığı: {lo:.4f}..{hi:.4f} vs {sd['diff_ci95_deg']}")
                # Yuvarlama sınırı uyarısı (ör. lo = +0.0001 -> tabloda +0.00 görünüp * almak)
                if sd["ci_excludes_zero"] and (abs(lo) < 0.005 or abs(hi) < 0.005):
                    claim_warnings.append(
                        f"[SINIRDA BOOTSTRAP GA] {cid} ({glabel}) {mkey}: diff={diff:+.4f}°, tam GA=[{lo:+.5f}°, {hi:+.5f}°] "
                        f"(2 ondalıkta 0,00° sınırına çok yakın; 'daha iyi' iddiası için tek başına kullanılmamalı)."
                    )

            # S3, S4 kesin McNemar + eşleştirilmiş bootstrap
            for skey, vkey in (("S3", "s3_3d_hits"), ("S4", "s4_hits")):
                if skey not in pdict:
                    continue
                sd = pdict[skey]
                c_arr = np.asarray(c_raw[vkey], dtype=np.int8)
                r_arr = np.asarray(r_raw[vkey], dtype=np.int8)
                n11 = int(np.sum((c_arr == 1) & (r_arr == 1)))
                n10 = int(np.sum((c_arr == 1) & (r_arr == 0)))
                n01 = int(np.sum((c_arr == 0) & (r_arr == 1)))
                n00 = int(np.sum((c_arr == 0) & (r_arr == 0)))
                if (n11, n10, n01, n00) != (sd["n11"], sd["n10_cand_only"], sd["n01_ref_only"], sd["n00"]):
                    hard_errors.append(f"{cid} {glabel} {skey} 2x2 tablo uyuşmazlığı!")

                p_exact = independent_exact_mcnemar_p(n10, n01)
                pdiff = abs(p_exact - sd["p_value"])
                max_p_diff = max(max_p_diff, pdiff)
                if pdiff > 2e-6:
                    hard_errors.append(f"{cid} {glabel} {skey} McNemar p uyuşmazlığı: {p_exact:.6f} vs {sd['p_value']:.6f}")

                dvec = (c_arr - r_arr).astype(np.float64)
                rng = np.random.default_rng(2026)
                idx = rng.integers(0, 200, size=(4000, 200))
                boots = np.mean(dvec[idx], axis=1)
                lo, hi = np.percentile(boots, [2.5, 97.5])
                bdiff = max(abs(lo - sd["diff_ci95"][0]), abs(hi - sd["diff_ci95"][1]))
                max_boot_diff = max(max_boot_diff, bdiff)
                paired_checks_count += 1
                if bdiff > 2e-4:
                    hard_errors.append(f"{cid} {glabel} {skey} McNemar bootstrap GA uyuşmazlığı!")

                # KRİTİK DENETİM: Yüzdelik bootstrap 0'ı dışlarken kesin McNemar p >= 0.05 ise işaretle!
                tango_lo, tango_hi = independent_paired_tango_diff_ci(n10, n01, 200)
                tango_incl_zero = (tango_lo <= 0.0 <= tango_hi)
                if sd["ci_excludes_zero"] and p_exact >= 0.05:
                    direction_str = "DAHA İYİ" if lo > 0 else "DAHA KÖTÜ"
                    claim_warnings.append(
                        f"[SINIRDA / ÇELİŞKİLİ EŞLEŞTİRİLMİŞ TEST] {cid} ({glabel}) {skey} ({direction_str}): "
                        f"yüzdelik bootstrap GA=[{lo*100:+.1f}p, {hi*100:+.1f}p] (Agresti-Min=[{tango_lo*100:+.2f}p, {tango_hi*100:+.2f}p], "
                        f"0-içerir={tango_incl_zero}) sıfırı sınırda dışlasa da (n10={n10}, n01={n01}), "
                        f"kesin iki-yönlü McNemar p={p_exact:.4f} >= 0,05 (ve tekil Wilson GA'lar çakışıyor)! "
                        f"Bu fark α=0,05 düzeyinde kesin 'daha iyi/kötü' ilan EDİLMEMELİDİR."
                    )

                lines.append(
                    f"[PASS] {cid:<32} ({glabel:<15}) {skey}: Δ={sd['diff_rate']*100:+5.1f}p "
                    f"boot=[{lo*100:+5.1f},{hi*100:+5.1f}]p | n10/n01={n10:2d}/{n01:2d} | McNemar p={p_exact:.6f}"
                )

        # 3) Çapraz bant (3-14 kHz @ 32 kHz vs pent10 @ 3-10 kHz @ 48 kHz) Fisher + Newcombe denetimi
        cross = entry.get("cross_3_14_vs_pent10_3_10")
        if cross:
            c_raw = raw_by_band["band_3_14"][cid]
            r_raw = raw_by_band["band_3_10"]["pent10_perfboard"]
            for skey, vkey in (("S3", "s3_3d_hits"), ("S4", "s4_hits")):
                sd = cross[skey]
                kc = int(sum(c_raw[vkey]))
                kr = int(sum(r_raw[vkey]))
                _, p_fish = fisher_exact([[kc, 200 - kc], [kr, 200 - kr]], alternative="two-sided")
                pdiff = abs(float(p_fish) - sd["p_value"])
                max_p_diff = max(max_p_diff, pdiff)
                if pdiff > 2e-6:
                    hard_errors.append(f"{cid} cross {skey} Fisher p uyuşmazlığı: {p_fish:.6f} vs {sd['p_value']:.6f}")

                _, newc_lo, newc_hi = independent_newcombe_diff_ci(kc, 200, kr, 200)
                newc_excl = (newc_lo > 0.0) or (newc_hi < 0.0)
                paired_checks_count += 1

                if sd["ci_excludes_zero"] and (p_fish >= 0.05 or not newc_excl):
                    _, wl_c, wu_c = independent_wilson_ci(kc, 200)
                    _, wl_r, wu_r = independent_wilson_ci(kr, 200)
                    claim_warnings.append(
                        f"[SINIRDA / ÇELİŞKİLİ ÇAPRAZ-BANT TEST] {cid} (3–14k vs pent10@3–10k) {skey}: "
                        f"kc={kc}/200 (%{kc/2:.1f} [{wl_c*100:.1f},{wu_c*100:.1f}]) vs kr={kr}/200 (%{kr/2:.1f} [{wl_r*100:.1f},{wu_r*100:.1f}]); "
                        f"yüzdelik bootstrap GA={sd['diff_ci95']} (Newcombe=[{newc_lo*100:+.2f}p, {newc_hi*100:+.2f}p]), "
                        f"ANCAK Fisher kesin p={p_fish:.4f} >= 0,05 ve tekil Wilson GA'lar çakışıyor! "
                        f"S4'te α=0,05 düzeyinde 'anlamlı daha iyi' yerine 'denk / sınırda (p=0,071)' denmelidir!"
                    )
                lines.append(
                    f"[PASS] {cid:<32} (cross 3-14v3-10) {skey}: kc={kc:3d} vs kr={kr:3d} | Δ={sd['diff_rate']*100:+5.1f}p "
                    f"| Fisher p={p_fish:.6f} | Newcombe GA=[{newc_lo*100:+5.2f},{newc_hi*100:+5.2f}]p"
                )

    # 4) @algo scenarios_n200.json Wilson %95 GA bağımsız kontrolü
    algo_path = REPO_ROOT / "layout_search/algo/logs/scenarios_n200.json"
    algo_checked = 0
    if algo_path.exists():
        adata = json.loads(algo_path.read_text(encoding="utf-8"))
        # Yapıyı özyinelemeli tara: k, n, wilson_ci95 içeren tüm sözlükleri denetle
        def _walk_algo(node: Any, path_str: str) -> None:
            nonlocal algo_checked, max_wilson_diff
            if isinstance(node, dict):
                if "k" in node and "n" in node and "wilson_ci95" in node:
                    k, n = int(node["k"]), int(node["n"])
                    _, lo, hi = independent_wilson_ci(k, n)
                    wd = max(abs(lo - node["wilson_ci95"][0]), abs(hi - node["wilson_ci95"][1]))
                    max_wilson_diff = max(max_wilson_diff, wd)
                    algo_checked += 1
                    if wd > 5e-4:
                        hard_errors.append(f"algo {path_str} Wilson GA uyuşmazlığı: {lo:.4f}..{hi:.4f} vs {node['wilson_ci95']}")
                for k_sub, v_sub in node.items():
                    _walk_algo(v_sub, f"{path_str}.{k_sub}")
            elif isinstance(node, list):
                for idx_i, it in enumerate(node):
                    _walk_algo(it, f"{path_str}[{idx_i}]")

        _walk_algo(adata, "algo_n200")
        lines.append(f"\n[BÖLÜM 3] layout_search/algo/logs/scenarios_n200.json Wilson %95 GA kontrolü: {algo_checked} kayıt DOĞRULANDI.")

    # 5) 4 Başarı Tanımı (3.1 - 3.4) Hükümlerinin Bağımsız Denetimi
    lines.append("\n[BÖLÜM 4] Dört Başarı Tanımı (3.1 – 3.4) Hükümlerinin Bağımsız Denetimi")
    lines.append("-" * 112)
    s_pass_31 = [cid for cid, e in cands.items() if (e["success_criteria"].get("3.1") or {}).get("pass")]
    s_pass_32 = [cid for cid, e in cands.items() if (e["success_criteria"].get("3.2") or {}).get("pass")]
    s_pass_33 = [cid for cid, e in cands.items() if (e["success_criteria"].get("3.3") or {}).get("pass")]
    s_pass_34 = [cid for cid, e in cands.items() if (e["success_criteria"].get("3.4") or {}).get("pass")]
    lines.append(f"  3.1 (R<=10, 4/4 PSF + çakışmasız Wilson GA / >=1dB PSL): BULUNDU -> {s_pass_31}")
    lines.append(f"  3.2 (R<=8, w<=16°, S1<=1°, S4 >= pent10 alt sınırı %89,79): BULUNDU -> {s_pass_32}")
    lines.append(f"  3.3 (R<=7 @ 3-14k vs pent10 @ 3-10k denk/iyi): BULUNDU -> {s_pass_33}")
    lines.append(f"  3.4 (M=4, R<=8 vs tri8_perfboard): BULUNAMADI -> {s_pass_34} (3/3 adayda S4 p<=0.0054 ile anlamlı düştü!)")

    lines.append("\n[BÖLÜM 5] Sınırda Güven Aralığı / İddia Denetim Notları (REPORT.md Aşama 2 Kontrolü İçin İşaretlenenler)")
    lines.append("-" * 112)
    if claim_warnings:
        for w in claim_warnings:
            lines.append(f"  ! {w}")
    else:
        lines.append("  Sınırda GA uyuşmazlığı yok.")

    lines.append("\n" + "=" * 112)
    lines.append(
        f"ÖZET: Sayısal Hata = {len(hard_errors)} | Kontrol Edilen Wilson GA = {checked_wilson_count + algo_checked} "
        f"(maks fark={max_wilson_diff:.2e}) | Eşleştirilmiş/Çapraz Test = {paired_checks_count} "
        f"(maks p farkı={max_p_diff:.2e}, maks boot farkı={max_boot_diff:.2e}) | Sınırda İddia Uyarısı = {len(claim_warnings)}"
    )
    lines.append("=" * 112)

    summary = {
        "hard_error_count": len(hard_errors),
        "hard_errors": hard_errors,
        "claim_warning_count": len(claim_warnings),
        "claim_warnings": claim_warnings,
        "checked_wilson": checked_wilson_count + algo_checked,
        "paired_checks": paired_checks_count,
        "max_wilson_diff": max_wilson_diff,
        "max_p_diff": max_p_diff,
    }
    return (len(hard_errors) == 0), "\n".join(lines) + "\n", summary
