# Tur 2 Bağımsız Doğrulama Raporu — Aşama 1 & Aşama 2 Ön Denetimi (`@verifier-2`)

- **Model:** `Gemini 4 Carbon (High)` (araştırma/geliştirme worker'larından bağımsız üst model)
- **Kapsam:** Depo bütünlüğü, tüm birim testleri (`61 passed`), `84` aday/config kaydının sıfırdan kompleks-128 PSF ve fiziksel kısıt yeniden hesaplaması, `N = 200` eşleştirilmiş istatistik/GA/McNemar/Fisher denetimi ve 2 adet 1:1 A4 yatay PDF şablonunun ham bayt/vektör/CMap ayrıştırması.

---

## 1. Depo Bütünlüğü ve Birim Testleri (`PASS`)

- **Salt-okunur koruma ([repo_integrity.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/verifier/logs/repo_integrity.log)):**
  - `git diff --stat` ve `git diff HEAD --stat` tamamen **boş** (`0` değişen izlenen dosya).
  - `git status --short` yalnızca `?? layout_search/`, `?? research/` ve `?? research_bundle.zip` göstermektedir (`acam/`, `experiments/`, `configs/`, `tests/`, `research/`, `README.md` dokunulmamış).
- **Tüm test paketleri ([pytest_all.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/verifier/logs/pytest_all.log)):**
  - `.venv/bin/python -m pytest tests layout_search/harness layout_search/algo layout_search/optimizer layout_search/validate -q` → **`61 passed in 28.18s`** (`0` hata, `0` atlama).

---

## 2. Finalist JSON, `configs/` ve `candidates.json` Bağımsız Yeniden Hesaplama (`84/84 PASS`)

`layout_search.harness` modülünü çağırmadan, doğrudan tam sayı delik ızgarası (`PITCH_M = 0,00254 m`), nokta-kare işaretli Öklid uzaklığı (`30×30 mm` kamera + `7 mm` INMP441 yarıçapı) ve tüm FFT binlerinde (`75` bin `3–10 kHz @ 48 kHz`, `177` bin `3–14 kHz @ 32 kHz`) `complex128` yönlendirme vektörü toplamıyla sıfırdan yazılan [recompute_geom_psf.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/verifier/recompute_geom_psf.py) ile denetlenen kayıtlar ([independent_recompute.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/verifier/logs/independent_recompute.log)):

| Veri Kümesi | Kayıt Sayısı | `acam.geometry.from_json()` | Maks. 2,54 mm Izgara Farkı (`≤ 1e-9 m`) | Maks. Sıfırdan PSF Farkı (`≤ 1e-3`) | Fiziksel Kısıtlar (`d_min≥18 mm`, `r≤R_max`, `z=0`, Kamera) | Sonuç |
|---|---:|---|---:|---:|---|---|
| `layout_search/families/candidates/*.json` | 12 | `12/12 OK` | `1,39 × 10⁻¹⁷ m` | `2,09 × 10⁻⁵` | `12/12 GEÇTİ` (`d_min = 43,11..98,64 mm`) | **PASS** |
| `layout_search/optimizer/candidates/*.json` | 22 | `22/22 OK` | `1,39 × 10⁻¹⁷ m` | `2,74 × 10⁻⁵` | `22/22 GEÇTİ` (`d_min = 33,89..73,83 mm`) | **PASS** |
| `layout_search/validate/results.json` | 21 | Kaynak JSON eşleşti | `1,39 × 10⁻¹⁷ m` | `2,03 × 10⁻⁵` | `21/21 GEÇTİ` | **PASS** |
| `layout_search/configs/*.json` | 8 | `8/8 OK` | `1,39 × 10⁻¹⁷ m` | `1,98 × 10⁻⁵` | `8/8 GEÇTİ` | **PASS** |
| `layout_search/candidates.json` | 21 | — | `1,39 × 10⁻¹⁷ m` | `2,03 × 10⁻⁵` | `21/21 GEÇTİ` | **PASS** |

- **Not:** `harness/psf.py` içindeki 32768-noktalı `float32` Dirichlet LUT hızlandırmasının tam `complex128` doğrudan FFT toplamına göre en büyük sapması tüm 84 kayıtta yalnızca **`2,74 × 10⁻⁵` dB/derece** düzeyindedir (`10⁻³` eşiğinin 36× altında).

---

## 3. Eşleştirilmiş Güven Aralığı ve İstatistik Denetimi (`0 Sayısal Hata`, `6 Sınırda Gösterim Notu`)

[audit_stats.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/verifier/audit_stats.py) ile `layout_search/validate/cache/full/` altındaki 27 ham 200-deneme vektöründen ve `layout_search/algo/logs/scenarios_n200.json` dosyasından tüm oranlar, medyan/p90 değerleri, Wilson %95 güven aralıkları, kesin iki-yönlü McNemar binom kuyruk olasılıkları ve Fisher kesin test p-değerleri sıfırdan hesaplanmıştır ([stats_audit.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/verifier/logs/stats_audit.log)):

- **636 adet Wilson %95 güven aralığı:** Maksimum yuvarlama farkı **`4,96 × 10⁻⁵`** (`0` hata).
- **108 adet eşleştirilmiş McNemar / çapraz-bant Fisher & bootstrap fark testi (`n_boot = 4000, seed = 2026`):** Maksimum `p`-değeri farkı **`4,94 × 10⁻⁷`**, maksimum bootstrap sınır farkı **`4,96 × 10⁻⁵`** (`0` hata).
- **Dört başarı tanımı hükümleri doğrulandı:**
  - `3.1`: **`BULUNDU`** (`opt_3_1_r10_top_strict_pareto` S3 `%51,5 [%44,6–%58,3]`, McNemar `p = 4,1×10⁻¹⁸`; `opt_3_1_r10_center_strict_pareto` S3 `%42,5 [%35,9–%49,4]`, `p = 2,0×10⁻¹⁵`; `pent10` S3 `%9,0 [%5,8–%13,8]` ile Wilson GA çakışmasız).
  - `3.2`: **`BULUNDU`** (`pent8_perfboard` S4 `%98,5 ≥ %89,79`, `opt_3_2_r8_top_w16` S4 `%91,0 ≥ %89,79`; `R = 7,0/7,5 cm` S4 `%82,5/%88,5 < %89,79` ile elendi).
  - `3.3`: **`BULUNDU`** (4/4 `R ≤ 7 cm` adayı `3–14 kHz @ 32 kHz`'de `pent10 @ 3–10 kHz`'yi `S3`'te `+18,0..+37,5p`, `p < 10⁻⁵` farkla geçti).
  - `3.4`: **`BULUNAMADI`** (3/3 `M = 4` adayı `S4`'te `tri8_perfboard` `%64,5` karşısında `%27,0–%53,5`, McNemar `p ≤ 0,0054` ile anlamlı geriledi).
- **`REPORT.md` için işaretlenen sınırda `*` gösterimi:** Yüzdelik bootstrap fark GA'sının `[+0,5p, ...]` veya `[..., −0,5p]` ile sıfırı sınırda dışladığı fakat **kesin iki-yönlü McNemar veya Fisher `p ≥ 0,05`** çıktığı 6 tablo hücresinde (`tur1_pareto_perfboard` S4 `p=0,0574`, `fam_32_r8_center_kompakt` S4 `p=0,0614`, `opt_3_2_r7p5_center_w16` S4 `p=0,0522`, `opt_3_4_m4_r8_center` S3 `p=0,0614` ve Bölüm 5.2 çapraz-bant S4 `fam_31_r10_center_yuksek_yapim` / `opt_3_3_r7_top_3_14_sharp` Fisher `p=0,0710`) `*` kaldırılıp kesin `p`-değerlerinin yazılması `@report-2`'den istenmiştir.

---

## 4. 1:1 A4 Yatay PDF Şablon Denetimi (`2/2 PASS`)

[audit_pdfs.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/verifier/audit_pdfs.py) ile `layout_search/templates/*.pdf` dosyalarının ham PDF baytları, `zlib` (`FlateDecode`) vektör çizim akışları (CTM `q/Q/cm` matris yığınıyla mutlak `pt → mm` dönüşümü) ve `/ToUnicode` CMap metin katmanları harici kütüphane kullanılmadan ayrıştırılmıştır ([pdf_audit.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/verifier/logs/pdf_audit.log)):

| PDF Dosyası | Ham `/MediaBox` (pt → mm) | Vektör Izgara Adımı | Vektör 100 mm Çubuklar (Yatay / Dikey) | Vektör Kamera Kutusu & Merkez Hatası | Vektör Delik Artıları & Ø14 mm Modüller | Metin Tablosu & I2S Çiftleri | Sonuç |
|---|---|---|---|---|---|---|---|
| [opt_3_1_r10_center_strict_pareto_A4_1to1.pdf](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/templates/opt_3_1_r10_center_strict_pareto_A4_1to1.pdf) | `841,8898 × 595,2756 pt` → **`297,0000 × 210,0000 mm`** | `2,540000 mm` (`5.852` delik) | `100,0000 mm` (`10×10`) / `100,0000 mm` (`10×10`) | `30,0 × 30,0 mm` (`0,000000 mm` fark) | `6` artı + `6` daire (`0,000000 mm` JSON farkı) | `%100 ÖLÇEKTE YAZDIRIN` + 6 delik + `[[0,2],[1,4],[3,5]]` | **PASS** |
| [opt_3_3_r7_top_3_14_sharp_A4_1to1.pdf](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/templates/opt_3_3_r7_top_3_14_sharp_A4_1to1.pdf) | `841,8898 × 595,2756 pt` → **`297,0000 × 210,0000 mm`** | `2,540000 mm` (`3.968` delik) | `100,0000 mm` (`10×10`) / `100,0000 mm` (`10×10`) | `30,0 × 30,0 mm` (`0,000000 mm` fark) | `6` artı + `6` daire (`0,000000 mm` JSON farkı) | `%100 ÖLÇEKTE YAZDIRIN` + 6 delik + `[[0,2],[1,4],[3,5]]` | **PASS** |
