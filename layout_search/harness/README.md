# `layout_search.harness` — Tur 2 Ortak Değerlendirme Modülü

Bu paket, Tur 2 kompakt ve iyileştirilmiş 6-mikrofonlu dizi araştırmasında tüm worker'ların (`@families`, `@optimizer`, `@algo`, `@validate`) **aynı fiziksel kısıtlar, aynı 2,54 mm delikli kart oturtması, aynı PSF ölçekleri, aynı STFT-PHAT hızlı beamformer ve aynı eşleştirilmiş oda sahneleri** üzerinde çalışması için hazırlanmıştır.

> **Salt-okunur kuralı:** `acam/`, `experiments/`, `configs/`, `tests/`, `research/` ve `README.md` dosyalarına dokunulmaz. `dsp-audit-fixes.diff` yamalı `peak()` düzeltmesi ve `FastBeamformer` (`gcc_ifft` L=8) motoru doğrudan bu paketin içinde izole olarak uygulanmıştır.

---

## Modüller

| Modül | Görevi |
|---|---|
| `constraints.py` | `PITCH_M = 0.00254` delikli kart oturtma (`snap_to_grid`, `snap_to_grid_within_radius`, `holes_to_pos`), kart boyutu, `M=6/4/7` kanal & düzlemsellik, `min_spacing_m` (varsayılan `18 mm`), `R_max` (`60–100 mm`) ve fiziksel `30×30 mm + 7 mm` kamera bölgesi (`camera_mode="top"` / `"center"`). |
| `references.py` | Standart referans yerleşimler: `pent10_continuous`, `pent10_perfboard` (`187,96×180,34 mm`, `r_max=99,06 mm <= 100 mm`), `pent10_perfboard_naive_round` (tanı: `100,097 mm > 100 mm`), `tur1_pareto_continuous`, `tur1_pareto_perfboard`, `tri8_continuous`, `tri8_perfboard`, `pent6_perfboard`. |
| `psf.py` | Kapalı form Dirichlet çekirdekli vektörize/toplu PSF değerlendiricisi (`evaluate_psf`, `evaluate_psf_batch`). Hem **gerçek ölçek (`true_db`, karar ölçütü, diyagonal atılmaz)** hem **eski ölçek (`legacy_db`)** + gerçek pinhole katı-açı pikselleri (`48×36`, `band_3_10` ve `band_3_14`) ve Tur 1 birebir uyumluluk (`evaluate_psf_legacy_compat`). |
| `beamforming.py` | `HarnessBeamformer`: **STFT-PHAT** (blok başına birim faz, garantili Hermitian PSD `min_eig >= 0`), CSM-PHAT, DAS (`none`), `gcc_ifft` (`L=8`), `hermitian_gemv`, yamalı `peak()`, `top_peaks()` ve `@algo` için özel CSM kancası `process_from_csm(R_f)`. |
| `scenarios.py` | Eşleştirilmiş oda sahne kümesi (`SceneSuite`, `6×5×3 m`, `RT60 = 0,4 s`, merkez `(3,0, 1,5, 1,5)`, varsayılan `n_trials = 200`), S1/S2/S3/S4/S5/S8, `z`-ekseni `±1/±2 mm` dayanıklılık, tüm I2S çiftleri/bölmeleri (`evaluate_i2s_pairings`), Wilson %95 GA (`wilson_ci`), bootstrap %95 GA (`bootstrap_median_ci`) ve maliyet + UNO Q `(tahmin)` (`benchmark_cost`). |
| `io.py` | Standart JSON şeması (`save_candidate_json`, `load_candidate_json`) ve diskteki JSON'u deliklerden yeniden kurup metrikleri doğrulayan `evaluate_json` / `verify_candidate_json`. |

---

## Hızlı Kullanım Örnekleri

### 1. `@families` ve `@optimizer` — Izgaraya Oturtma, Kısıt ve Toplu PSF

```python
import numpy as np
from layout_search.harness import (
    snap_to_grid_within_radius,
    check_constraints,
    evaluate_psf,
    evaluate_psf_batch,
    get_reference,
    save_candidate_json,
    verify_candidate_json,
)

# Sürekli adayı R <= 80 mm içinde 2,54 mm delikli karta oturt
pos_snapped, holes = snap_to_grid_within_radius(cand_pos_m, r_max_m=0.08)

# Kısıt denetimi (varsayılan min_spacing_m=0.018, 30x30 mm kamera + 7 mm modül payı)
c = check_constraints(pos_snapped, r_max_m=0.08, camera_mode="top", require_grid=True)
if c["valid"]:
    # ALTIN KURAL: Metrikleri her zaman oturtulmuş son konumlardan (holes -> mics_m) hesapla!
    psf = evaluate_psf(pos_snapped)
    print("3–10 kHz true PSL:", psf["bands"]["band_3_10"]["psl_worst_true_db"])
    print("3–14 kHz true PSL:", psf["bands"]["band_3_14"]["psl_worst_true_db"])
    print("Kamera merkezi (m):", c["camera"]["camera_center_m"])

    save_candidate_json(
        "layout_search/candidates/ornek.json",
        name="ornek_r80_top",
        holes_col_row=holes,
        camera_mode="top",
        camera_center_m=c["camera"]["camera_center_m"],
        metrics={"psf": psf},
    )
    assert verify_candidate_json("layout_search/candidates/ornek.json", r_max_m=0.08)["valid"]

# Toplu hızlı tarama (yüzlerce aday/saniye)
psf_list = evaluate_psf_batch([pos1, pos2, pos3])
```

### 2. `@algo` — STFT-PHAT ve Özel CSM Kancası (`process_from_csm`)

```python
from layout_search.harness import HarnessBeamformer, HarnessBeamformerConfig, get_reference

pos = get_reference("pent10_perfboard").mics_m
bf = HarnessBeamformer(
    HarnessBeamformerConfig(
        mic_pos=pos, fs=48000, nfft=512, f_lo=3000, f_hi=10000,
        weighting="stft_phat", remove_diag=False,
    ),
    method="gcc_ifft",
    ifft_oversample=8,
)

# Doğrudan STFT-PHAT ısı haritası (~0,35 ms)
heatmap = bf.process(frame_6x4800)
pk = bf.peak(heatmap)

# Özel algoritma kancası: STFT-PHAT CSM'yi alıp (ör. eigen/temizleme/ağırlıklandırma) hızlıca haritaya çevir
R_stft = bf.stft_phat_csm(frame_6x4800)  # [F, M, M], garantili Hermitian PSD
R_custom = my_csm_processor(R_stft)
heatmap_custom = bf.process_from_csm(R_custom, apply_weighting=False)
```

### 3. `@validate` — Eşleştirilmiş 200-Denemelik Tam Senaryo Karşılaştırması

```python
from layout_search.harness import SceneSuite, evaluate_scenarios, evaluate_json, get_reference

# Tüm adaylar için TEK BİR ortak sahne kümesi üret (birebir eşleştirilmiş kıyas!)
suite = SceneSuite(n_trials=200, seed=2026)  # hızlı test için n_trials=24

res_ref = evaluate_scenarios(get_reference("pent10_perfboard").mics_m, suite=suite)
res_cand = evaluate_scenarios(cand_pos_m, suite=suite)

print("S3 (3B 12–20°):", res_cand["S3_two_src_3d"]["hit_rate"], res_cand["S3_two_src_3d"]["wilson_ci95"])
print("S4 (FOV dışı):", res_cand["S4_out_of_fov"]["hit_rate"], res_cand["S4_out_of_fov"]["wilson_ci95"])
print("En iyi I2S kablolama:", res_cand["robustness_i2s"]["best_partition"])
print("UNO Q tahmini (ms):", res_cand["cost"]["methods"]["gcc_ifft"]["unoq_1c_ms_est"])
```

---

## Test ve Doğrulama Komutları

```bash
.venv/bin/python -m pytest layout_search/harness -q
.venv/bin/python layout_search/harness/validate_harness.py
```

Doğrulama logları `layout_search/harness/logs/` altındadır.
