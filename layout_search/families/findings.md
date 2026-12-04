# Parametrik Geometri Aileleri Taraması ve Pareto Analizi (`@families`)

## 0. Yönetici Özeti

Bu çalışmada `layout_search.harness` ortak değerlendirme çatısı üzerinde **7 parametrik geometri ailesi** (`M = 6` ana dizi için `R ∈ {6, 7, 8, 9, 10} cm`; `M = 4` yedek planı için `R ∈ {6, 7, 8} cm`), iki kamera yerleşimi (`camera_mode="top"` ve `camera_mode="center"`), iki frekans bandı (`band_3_10`: 3–10 kHz @ 48 kHz; `band_3_14`: 3–14 kHz @ 32 kHz) ve `min_spacing ∈ {15, 16, 18, 20, 22} mm` duyarlılık aralığı sistematik olarak taranmıştır.

- **Tarama Ölçeği:** **28.716** benzersiz 2,54 mm delikli karta oturtulmuş parametrik yerleşim üretilmiş, **28.672**'si en az bir kamera modunda (`d_min ≥ 15 mm`), **27.904**'ü standart `d_min ≥ 18 mm` kısıtında geçerli bulunmuş ve **27.989** benzersiz öteleme-değişmez geometri üzerinde `48×36` gerçek katı-açı PSF değerlendirilmiştir (`570,34 s`, `58,5 yerleşim/s`; `logs/sweep_report.log`).
- **Temel Sonuçlar (4 Başarı Tanımı):**
  1. **`3.1` (`R ≤ 10 cm`, `pent10_perfboard`'dan daha iyi):** `3–10 kHz` bandında `pent10_perfboard` (`w = 12,71°`, gerçek `PSL = −6,04 dB`, eski `−10,07 dB`, sızıntı `−5,43 dB`, Yapım: **Yüksek 8/10**) parametrik ailelerin `w ≈ 12,7°` dizinde zaten keskin bir Pareto noktasındadır. Parametrik aileler içinde:
     - **Sıfır paralaks (`camera_mode="center"`) + daha dar hüzme:** `2b_golomb_halka` (`31_r10_center_en_iyi`) **`w = 12,00°`** (`−0,71°` daha keskin) ve `PSL = −5,83 dB` (`eski −9,44 dB`) verir.
     - **Sıfır paralaks + Yüksek yapım kolaylığı + 3–14 kHz üstünlüğü:** `5c_yildiz_6` (`31_r10_center_yuksek_yapim`, **Yüksek 7/10**, `0 mm` paralaks) `3–10 kHz`'de `12,64° / −5,70 dB / sızıntı −5,69 dB` (sızıntıda `pent10`'dan `0,26 dB` temiz), **`3–14 kHz`'de ise `9,61° / −6,09 dB / sızıntı −6,08 dB`** ile hem `pent10_perfboard` (`9,68° / −5,63 dB`) hem `tur1_pareto_perfboard` (`9,59° / −5,69 dB`) referanslarını **`+0,40..+0,46 dB`** farkla geçer!
     - **3–10 kHz'de `−6,04 dB` sınırını parametrik aşmak:** Yalnızca genişlikten küçük ödünle mümkündür (`5b_yildiz_1_5`: `13,41° / −6,16 dB`; `3a_cift_3_3`: `16,02° / −6,66 dB`, **Yüksek 8/10**). `w ≤ 12,7°` ve `PSL < −6,15 dB`'yi aynı anda yakalamak (`tur1_pareto_perfboard`: `12,70° / −6,17 dB`) parametrik simetriyi kıran serbest optimizasyon (`@optimizer`) gerektirir.
  2. **`3.2` (`R ≤ 8 cm` kompakt, `3–10 kHz`):** Kart alanı `%36` küçülürken (`~167–182 mm` vs `~218 mm`) `5b_yildiz_1_5` (`32_r8_top_kompakt`, **Orta 4/10**) **`PSL = −6,14 dB`** (`eski −10,35 dB`) ve **`sızıntı = −6,11 dB`** ile `pent10_perfboard`'dan bile daha temiz yan lob/sızıntı üretir (`w = 16,19°`, `3–14 kHz`'de `12,82° / −6,34 dB`). Sıfır paralaks isteyen tasarımda `2b_golomb_halka` (`32_r8_center_kompakt`) **`w = 14,86° / PSL = −5,81 dB / sızıntı = −5,68 dB`**; en kolay el yapımı seçenekte `1a_duzenli_besgen` (`32_r8_top_yuksek_yapim` = `pent8_perfboard`, **Yüksek 8/10**) `15,50° / −6,05 dB` verir.
  3. **`3.3` (`R ≤ 7 cm` yüksek bant `3–14 kHz @ 32 kHz`):** Kart boyutu `~150×152 mm`'ye (~%50 alan tasarrufu) inmesine karşın `3–14 kHz` bandında **`pent10_perfboard` @ `3–10 kHz` (`12,71° / −6,04 dB`) performansına ulaşılır**: `2b_golomb_halka` (`33_r7_center_3_14khz`, `0 mm` paralaks) **`w = 13,18° / PSL = −6,15 dB`** (`2c_eliptik_mod_halka` Yüksek 7/10 ile `w = 12,61° / −5,76 dB`), `5c_yildiz_6` (`33_r7_top_3_14khz`, **Orta 6/10**) **`w = 13,66° / PSL = −6,15 dB / sızıntı = −6,14 dB`**, ultra-kompakt `R ≤ 6 cm` sınıfında ise `pent6_perfboard` (`33_r6_top_3_14khz`, **Yüksek 8/10**) **`w = 15,78° / PSL = −6,48 dB`** (`142×137 mm` kart) elde eder.
  4. **`3.4` (`M = 4, R ≤ 8 cm` yedek plan):** Düzensiz 4'lü Golomb halkası (`7e_duzensiz_halka_4`) `tri8_perfboard` (`16,35° / −3,86 dB / sızıntı −3,34 dB`) karşısında iki net kazanç sağlar: `R ≤ 8 cm`'de **`1,5°` daha keskin hüzme ve `0,35 dB` daha temiz sızıntı** (`34_m4_r8_center_yedek`, `0 mm` paralaks, **Orta 4/10**: `14,84° / −3,75 dB / −3,69 dB`), `R ≤ 7 cm`'de ise (`34_m4_r7_center_yedek`, `0 mm` paralaks) **`tri8_perfboard`'u daha küçük kartta hem PSL (`−3,91` vs `−3,86 dB`) hem sızıntıda (`−3,68` vs `−3,34 dB`) geçer** (`w = 16,50°`).
- **Doğrulama:** Kaydedilen **12/12** aday JSON dosyası `verify_candidate_json` ile deliklerden yeniden kurularak doğrulandı (`max_pos_diff <= 1,39×10⁻¹⁷ m`, `max_metric_diff = 0,00`; `logs/candidates_verification.log`).

---

## 1. Yöntem, Fiziksel Kısıtlar ve Altın Kural

Tüm değerlendirmeler salt-okunur `layout_search.harness` (`#31`) üzerinden yürütülmüştür:
- **2,54 mm Delikli Kart (Altın Kural):** Her parametrik yerleşim önce `snap_to_grid_within_radius(..., pitch_m=0.00254)` ile `hypot(x, y) ≤ R_max` içinde en yakın tam sayı `(col, row)` deliklerine oturtulur; tüm kısıtlar `check_constraints(..., require_grid=True)` ile denetlenir ve PSF metrikleri yalnızca `holes_to_pos(holes_col_row)` konumlarından hesaplanır.
- **Fiziksel Kamera ve Modül Payları:** INMP441 yarıçapı `7 mm` (`14 mm` çap), kamera modülü `30 × 30 mm` (`half_box = 15 mm`).
  - `camera_mode="top"`: Üst yarıda (`cy ≥ 15 mm`, `hypot(cx, cy) ≤ 40 mm`) merkeze en yakın çakışmasız konum aranır (tipik paralaks `15–22 mm`).
  - `camera_mode="center"`: Kamera `(0, 0)` merkezdedir (`0 mm` paralaks); her mikrofon deliği `30×30 mm` kutunun kenarından en az `7 mm` uzakta olmalıdır (eksenlerde `≥ 22 mm`, köşelerde `r ≥ 28,2 mm`).
- **PSF Ölçeği ve Bantlar:** `48×36` pinhole ızgara (`60°×45°`), gerçek piksel katı-açı alanı, 9 FOV-içi + 12 simetrik FOV-dışı yön:
  - **`true_db` (karar ölçütü):** Diyagonal atılmadan (`P_true ∈ [0, 1]`), gerçek fiziksel dinamik aralık.
  - **`legacy_db` (karşılaştırma ölçütü):** Diyagonal atılmış Tur 1 ölçeği (`optimize_layout.py` uyumlu).
  - **Bantlar:** `band_3_10` (`3–10 kHz @ 48 kHz, nfft=512`) ve `band_3_14` (`3–14 kHz @ 32 kHz, nfft=512`).
- **Aday Sıralama Güvencesi:** Çok kompakt/geniş hüzmeli bazı yerleşimlerde 9 iç yönden birinde yerel maksimum bulunmadığında `psf.py` `−60 dB` bekçi değeri döndürür; `composite_rank_score` içinde `psl_mean_true_db` değeri `max(psl_mean, psl_worst − 1,5 dB)` ile sınırlanarak yapay ortalama kayması engellenmiştir.

---

## 2. Nesnel Yapım Kolaylığı Ölçütü (`yapim_kolayligi`)

Delikli kartta el ile lehimleme, delik sayma hatası ve I2S kablolama kolaylığını nesnel kıyaslamak için yalnızca tam sayı `(col, row)` delik koordinatlarından deterministik olarak hesaplanan **0–10 puanlık** ölçüt tanımlanmıştır (`generators.py:compute_buildability`):

| Alt Ölçüt | Maks. Puan | Hesaplama Kuralı |
|---|---:|---|
| **1. Ayna / Dönme Simetrisi** | 3 | 1-delik toleransla `XY` çift ayna: `3`; tek eksen ayna (`X`/`Y`) veya `C3..C6` dönme simetrisi: `2`; `C2` (180°) merkez simetrisi: `1`; asimetrik: `0`. |
| **2. Ortak Satır/Sütun Hizalaması** | 3 | Paylaşılan satır/sütun oranı `≥ %45` veya `≤3` benzersiz sütun & satır: `3`; `≥ %25` veya `≥2` eksen üstü delik (`col=0`/`row=0`): `2`; `≥ %10` veya `≥1` eksen deliği: `1`; aksi: `0`. |
| **3. Yarıçap / Halka Düzeni** | 2 | `1,5` delik toleransla gruplanan benzersiz yarıçap katmanı `≤ 2`: `2`; `3`: `1`; `≥ 4`: `0`. |
| **4. I2S Çiftleme / Kablolama** | 2 | En kısa toplam uzunluklu `M/2` eşlemesinde yarıçapa göre normalize ortalama çift mesafesi `≤ 1,15` ve çift uzunluk oranı `≤ 1,35`: `2`; `≤ 1,45` & `≤ 1,80`: `1`; aksi: `0`. |

**Sınıf Eşikleri:** `7–10` → **`Yüksek`**, `4–6` → **`Orta`**, `0–3` → **`Düşük`**.

Standart referansların puanları: `pent10_perfboard` **Yüksek (8/10)** (`X-ayna`), `pent8_perfboard` **Yüksek (8/10)**, `pent6_perfboard` **Yüksek (8/10)**, `tri8_perfboard` **Yüksek (8/10)**, `tur1_pareto_perfboard` **Orta (5/10)** (asimetrik ama 2 halka + dengeli I2S çiftleme).

---

## 3. Standart Referanslar (2,54 mm Delikli Kart Taban Çizgileri)

Tüm adaylar aşağıdaki delikli kart taban çizgileriyle kıyaslanmıştır (`logs/sweep_report.log`):

| Referans | M | R Sınıfı | `r_max` / `d_min` (mm) | Yapım | 3–10 kHz `w` (°) | 3–10 kHz `PSL` (gerçek / eski dB) | 3–10 kHz Sızıntı (gerçek dB) | 3–14 kHz `w` (°) | 3–14 kHz `PSL` (gerçek dB) |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `pent10_perfboard` | 6 | ≤10 cm | 99,06 / 98,64 | Yüksek (8) | 12,71 | −6,04 / −10,07 | −5,43 | 9,68 | −5,63 |
| `tur1_pareto_perfboard` | 6 | ≤10 cm | 99,35 / 86,81 | Orta (5) | 12,70 | −6,17 / −10,47 | −5,45 | 9,59 | −5,69 |
| `pent9_perfboard` | 6 | ≤9 cm | 88,90 / 88,35 | Yüksek (8) | 13,96 | −6,02 / −10,00 | −5,47 | 10,95 | −5,68 |
| `pent8_perfboard` | 6 | ≤8 cm | 79,76 / 78,74 | Yüksek (8) | 15,50 | −6,05 / −10,10 | −5,50 | 12,03 | −5,69 |
| `pent7_perfboard` | 6 | ≤7 cm | 69,88 / 68,58 | Yüksek (8) | 17,18 | −6,06 / −10,11 | −5,36 | 13,65 | −6,44 |
| `pent6_perfboard` | 6 | ≤6 cm | 59,95 / 58,42 | Yüksek (8) | 19,42 | −6,33 / −10,99 | −4,23 | 15,78 | −6,48 |
| `tri8_perfboard` | 4 | ≤8 cm | 79,72 / 78,74 | Yüksek (8) | 16,35 | −3,86 / −6,68 | −3,34 | 12,95 | −3,82 |

---

## 4. Parametrik Geometri Ailelerinin Karşılaştırması (`d_min ≥ 18 mm`)

Aşağıdaki tablolarda her aile için o `(R, kamera)` sınıfındaki en iyi **dengeli** aday (`logs/family_comparison.csv`) özetlenmektedir. (Tam tablo 200+ satır olarak `logs/family_comparison.csv` içindedir.)

### 4.1 `M = 6, R ≤ 10 cm` — Aile Karşılaştırması

| Kamera | Aile | Geçerli (`n`) | Öne Çıkan Alt Aile | Yapım | 3–10 kHz `w` (°) | 3–10 kHz `PSL` (gerçek / eski dB) | 3–10 kHz Sızıntı (gerçek dB) | 3–14 kHz `w` (°) | 3–14 kHz `PSL` (gerçek dB) |
|---|---|---:|---|---|---:|---:|---:|---:|---:|
| `top` | 1. Halka+Merkez (1+5) | 414 | `1a_duzenli_besgen` | Yüksek (7) | 12,67 | −6,03 / −10,03 | −5,39 | 9,65 | −5,88 |
| `top` | 2. Merkezsiz Halka (0+6) | 862 | `2b_golomb_halka` | Düşük (3) | **12,00** | −5,83 / −9,44 | −5,37 | **9,46** | −5,96 |
| `top` | 3. Çift Halka (3+3/2+4/1+5) | 1.446 | `3a_cift_3_3` | **Yüksek (8)** | 16,02 | **−6,66 / −12,29** | −5,25 | 11,53 | **−6,22** |
| `top` | 4. Spiraller (Log/Fermat) | 1.056 | `4a_log_spiral` | Düşük (2) | 19,82 | −5,36 / −8,26 | −3,51 | 13,30 | −5,98 |
| `top` | 5. Y ve Yıldız/T/Haç | 711 | `5b_yildiz_1_5` | Düşük (3) | 13,43 | −6,15 / −10,41 | **−5,59** | 9,57 | −6,12 |
| `top` | 6. Izgara/Costas/Golomb | 1.212 | `6a_dikdortgen_x2` | **Yüksek (8)** | 18,06 | −6,41 / −6,58 | −1,62 | 13,21 | −5,91 |
| `center` | 2. Merkezsiz Halka (0+6) | 862 | `2b_golomb_halka` | Düşük (3) | **12,00** | −5,83 / −9,44 | −5,37 | **9,46** | −5,96 |
| `center` | 3. Çift Halka (3+3/2+4/1+5) | 1.256 | `3a_cift_3_3` | **Yüksek (8)** | 16,02 | **−6,66 / −12,29** | −5,25 | 11,53 | **−6,22** |
| `center` | 4. Spiraller (Log/Fermat) | 744 | `4a_log_spiral` | Düşük (3) | 15,91 | −5,66 / −9,00 | −5,37 | 13,30 | −5,98 |
| `center` | 5. Y ve Yıldız/T/Haç | 465 | `5a_uc_kollu_Y` / `5c_yildiz_6` | **Yüksek (8)** | 15,83 | −6,33 / −11,02 | **−5,82** | 9,57 | −6,12 |
| `center` | 6. Izgara/Costas/Golomb | 992 | `6a_dikdortgen_x2` | **Yüksek (8)** | 18,06 | −6,41 / −6,58 | −1,62 | 11,41 | −5,53 |

### 4.2 `M = 6, R ≤ 8 cm` (Kompakt) ve `R ≤ 7 cm` (3–14 kHz) — Öne Çıkan Aileler

| Boyut / Kamera | Aile | Geçerli (`n`) | Alt Aile | Yapım | 3–10 kHz `w` (°) | 3–10 kHz `PSL` (gerçek / eski dB) | 3–10 kHz Sızıntı (gerçek dB) | 3–14 kHz `w` (°) | 3–14 kHz `PSL` (gerçek dB) |
|---|---|---:|---|---|---:|---:|---:|---:|---:|
| `R≤8, top` | 1. Halka+Merkez | 414 | `1a_duzenli_besgen` | Yüksek (8) | 15,50 | −6,05 / −10,10 | −5,50 | 13,15 | **−6,44** |
| `R≤8, top` | 5. Y/Yıldız | 687 | `5a_uc_kollu_Y` / `5b_yildiz_1_5` | Yüksek (8) | 18,61 | **−6,81 / −13,01** | −4,79 | 14,25 | −6,24 |
| `R≤8, center` | 2. Merkezsiz Halka | 744 | `2b_golomb_halka` | Düşük (3) | **14,86** | −5,80 / −9,38 | **−5,68** | **11,56** | −5,83 |
| `R≤8, center` | 3. Çift Halka | 1.192 | `3a_cift_3_3` | Orta (6) | 17,82 | −5,23 / −7,97 | −4,74 | 14,36 | −6,33 |
| `R≤8, center` | 5. Y/Yıldız | 351 | `5a_uc_kollu_Y` | Yüksek (8) | 18,61 | **−6,81 / −13,01** | −4,79 | 14,25 | −6,24 |
| `R≤7, top` | 1. Halka+Merkez | 414 | `1b_eliptik_besgen` / `pent7` | Yüksek (8) | 17,58 | −6,20 / −10,55 | −5,41 | 13,65 | **−6,44** |
| `R≤7, top` | 2. Merkezsiz Halka | 734 | `2b_golomb_halka` | Orta (4) | **16,54** | −6,13 / −10,33 | **−5,50** | **13,18** | −6,15 |
| `R≤7, center` | 2. Merkezsiz Halka | 734 | `2b_golomb_halka` | Orta (4) | **16,54** | −6,13 / −10,33 | **−5,50** | **13,18** | −6,15 |
| `R≤7, center` | 3. Çift Halka | 1.076 | `3a_cift_3_3` | Yüksek (8) | 19,75 | −5,18 / −7,85 | −3,99 | 16,66 | **−6,68** |
| `R≤7, center` | 5. Y/Yıldız | 308 | `5a_uc_kollu_Y` / `5c_yildiz_6` | Yüksek (8) | 20,86 | **−7,48 / −18,47** | −3,48 | 16,44 | −6,54 |

### 4.3 Aile Bazlı Fiziksel Değerlendirme

1. **Aile 1 — Halka + Merkez (`1+5`):** `camera_mode="top"` için en dengeli ve yapımı en kolay (`Yüksek 8/10`) ailedir. Tek merkez mikrofon 5 dış mikrofonla orta ölçekli taban çizgileri oluşturarak halkanın hayalet loblarını kırar. `R = 6..10 cm` boyunca `PSL ≈ −6,04..−6,33 dB` çizgisini korur. Dezavantajı `(0, 0)` dolu olduğu için `camera_mode="center"` desteklememesi (`22 mm` kamera ofseti) ve yalnızca `1a–1d` parametrik değişiklikleriyle `pent10_perfboard`'u (`−6,04 dB`) `w ≤ 12,7°` bölgesinde anlamlı geçememesidir.
2. **Aile 2 — Merkezsiz Tek Halka (`0+6`):**
   - **Düzenli altıgen (`2a`)** tüm `R` sınıflarında en dar hüzmeyi (`11,37° @ R=10`) verir ama yüksek taban çizgisi tekrarlılığı (15 çiftin yalnızca 3 farklı uzunlukta toplanması) nedeniyle **en kötü yan lobları (`−3,92 dB`)** üretir — pratikte kullanılmamalıdır.
   - **Golomb-benzeri eşitsiz açılı halka (`2b`)** bu çöküşü dramatik biçimde onarır: tüm mikrofonlar dış çemberde kaldığından en dar hüzmeyi (`12,00° @ R=10`, `14,86° @ R=8`, `13,18° @ R=7 3–14 kHz`) ve **sıfır paralaks (`camera_mode="center"`)** avantajını korurken yan lobu **`−3,92 dB → −5,83..−6,15 dB`** (`~2 dB` gerçek kazanç!) aşağı çeker. **Harmonik/eliptik modüle halka (`2c`)** ise `X-ayna` simetrisini koruyarak **Yüksek (7/10)** yapım kolaylığıyla `R≤7 cm, 3–14 kHz, center`'da `12,61° / −5,76 dB` sunar.
3. **Aile 3 — Çift Halka (`3+3`, `2+4`, `1+5`):** Özellikle **`3+3` burkulmuş çift halka (`3a_cift_3_3`)**, hem `top` hem `center` modunda **Yüksek (8/10)** yapım kolaylığıyla en düşük gerçek yan loba ulaşır (`−6,66 dB @ R=10`, `−6,68 dB @ R=7 3–14 kHz`). Ancak 3 mikrofonun iç halkada (`r_1 ≈ 0,34–0,50 R`) toplanması etkin açıklığı daraltarak ana lobu `~2–3°` genişletir.
4. **Aile 4 — Spiraller (`Log` ve `Fermat / 137,508°`):** `M = 6` gibi çok seyrek eleman sayısında sürekli spiral (Underbrink/Sorama tarzı 30–64 mikrofonlu dizilerin aksine) 6 noktanın yarıçapa yayılması yüzünden etkin açıklığı ciddi küçültür. `R=6–7 cm`'de `−9..−10,6 dB` gibi çok düşük yan lob görünse de ana lob `25–30°`'ye şişer ve FOV dışı sızıntı `−1,7..−3,5 dB`'ye bozulur. Yapım kolaylığı da **Düşük (0–3/10)** kalır.
5. **Aile 5 — "Y" ve Yıldız / T / Haç:** İki alt aile parlamıştır:
   - **`5c_yildiz_6` (6 kollu almaşık yıldız, merkezsiz):** `3+3` çift halka ile `0+6` halka arasında mükemmel bir ara rejimdir (`r_b ≈ 0,68–0,80 R`); **sıfır paralaks** verir, **Orta–Yüksek (6–7/10)** yapım kolaylığı sunar ve `3–14 kHz`'de `R=10 cm`'de `9,61° / −6,09 dB / sızıntı −6,08 dB` ile tüm `R=10` referanslarını geçer!
   - **`5b_yildiz_1_5` (merkez + 5 kollu almaşık yıldız):** `R=8 cm` kompakt sınıfta `16,19° / PSL −6,14 dB / sızıntı −6,11 dB` ile `pent10`'dan daha temiz yan lob ve sızıntı sağlar.
   - **`T` ve Haç (`5d`)** doğrusal kol tekrarlılıkları nedeniyle yüksek yan lob ve FOV sızıntısı (`−1,6..−3,5 dB`) üretir.
6. **Aile 6 — Izgara Tabanlı Düzenler (`Dikdörtgen+2`, `L`, `6×6 Costas`, `2B Golomb`):** En yüksek yapım kolaylığı (`Yüksek 8–9/10`, eksene tam hizalı) bu ailededir; ancak `6a_dikdortgen` eksenel periyodikliği nedeniyle FOV dışı sızıntısı zayıftır (`−1,6 dB @ 3–10 kHz`, `−5,2..−5,5 dB @ 3–14 kHz`). `6c_costas_6x6` sıfır vektör tekrarlı olsa da kare `6×6` kutusu çember içine sığarken köşe açıklığını `%30` kaybeder (`1/√2` faktörü), bu yüzden dairesel `2b_golomb_halka` ve `5c_yildiz_6` tarafından Pareto baskılanır.
7. **Aile 7 — 4 Mikrofonlu Yedek Plan (`M = 4, R = 6..8 cm`):** Yalnızca 6 mikrofon çifti olduğundan gerçek ölçekte yan lob tabanı fiziksel olarak `~−3,7..−4,1 dB` (`eski −6,4..−7,2 dB`) bandında kilitlenir (`1/M = 0,25` diyagonal tabanı!). Buna rağmen `7e_duzensiz_halka_4` (Golomb açılı 4'lü halka) ve `7a_ucgen_kayik`, `tri8_perfboard`'u (`16,35° / −3,86 dB / sızıntı −3,34 dB`) hem genişlikte (`14,84°`), hem FOV sızıntısında (`−3,69 dB`), hem `camera_mode="center"` (`0 mm` paralaks) desteğinde geride bırakır.

---

## 5. Pareto Cepheleri (`R = 6..10 cm`)

Aşağıdaki grafikler `d_min ≥ 18 mm` altındaki tüm geçerli `M = 6` parametrik yerleşimlerin `2B Pareto` cephelerini (`mainlobe_width_true_deg` vs `psl_worst_true_db`) göstermektedir; siyah yıldız `pent10_perfboard`, pembe baklava `tur1_pareto_perfboard` referanslarını işaretler:

- **`3–10 kHz @ 48 kHz` Pareto Cephesi:** [pareto_r6_r10_3_10.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/pareto_r6_r10_3_10.png)
- **`3–14 kHz @ 32 kHz` Pareto Cephesi:** [pareto_r6_r10_3_14.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/pareto_r6_r10_3_14.png)
- **Seçilen En İyi 12 Parametrik Delikli Kart Yerleşimi:** [family_top_layouts.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/family_top_layouts.png)

**Pareto Eğrilerinden Çıkan 3 Kritik Mühendislik Yasası:**
1. **Keskin "L-Dizi" Etkisi:** Her `R` sınıfında en sol dikey duvar (`2a_duzenli_altigen` → `2c_eliptik_mod` → `2b_golomb_halka`) hüzme genişliğini yalnızca `~0,6°` artırarak yan lobu `−3,9 dB`'den `−5,8..−6,1 dB`'ye (`~2 dB` gerçek kazanç!) düşürür. Bu dizin sağında (daha da düşük PSL için) genişlik hızla `+3..+5°` artar (`3a_cift_3_3`, `4_spiral`).
2. **Kompakt Boyut + 3–14 kHz Eşdeğerliği:** `pareto_r6_r10_3_14.png` grafiğindeki kahverengi kesikli çizgi (`pent10 @ 3–10 kHz = 12,71°`) doğrudan `R ≤ 7 cm` (turuncu) Pareto dizinden geçer! Yani bant `3–14 kHz @ 32 kHz`'e çıkarıldığında `R = 7 cm` (`~150×152 mm` kart, **%50 daha küçük alan**) `R = 10 cm @ 3–10 kHz` ile aynı hüzme keskinliğini ve daha temiz yan lobu (`−6,15 dB`) sağlar.
3. **Kamera Merkezde (`0 mm` Paralaks) Maliyeti:** `camera_mode="center"` kısıtı `1+5` merkez mikrofonlu dizileri eler; ancak `2b_golomb_halka` ve `5c_yildiz_6` sayesinde `top` vs `center` Pareto cepheleri arasındaki fark `3–10 kHz`'de yalnızca `~0,2 dB` PSL (`w` aynıyken) veya `−0,7°` daha dar hüzmedir; **`3–14 kHz`'de ise `center` adayları `top` referanslarını bile geçmektedir!**

---

## 6. Dört Başarı Tanımı İçin Seçilen En İyi 12 Parametrik Aday (`candidates/*.json`)

Aşağıdaki 12 adayın tamamı `layout_search/families/candidates/` altına kaydedilmiş ve `verify_candidate_json` ile **`12/12 PASS`** (`max_pos_diff ≤ 1,39×10⁻¹⁷ m`, `max_metric_diff = 0,00`) olarak doğrulanmıştır (`logs/candidates_verification.log`):

| Başarı Tanımı | Dosya / Aday Adı | Alt Aile | M / R | Kamera (Paralaks) | Kart (mm) / `d_min` | Yapım | 3–10 kHz `w` / `PSL_T` (`PSL_L`) / `Leak_T` | 3–14 kHz `w` / `PSL_T` (`PSL_L`) / `Leak_T` |
|---|---|---|---:|---|---|---|---:|---:|
| **3.1** (`R≤10`) | [`31_r10_top_en_iyi.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/31_r10_top_en_iyi.json) | `1a_duzenli_besgen` | 6 / ≤10 | `top` (22,0 mm) | 218×210 / 98,6 | **Yüksek (8)** | 12,71° / −6,04 (−10,07) / −5,43 | 9,68° / −5,63 (−8,91) / −5,29 |
| **3.1** (`R≤10`) | [`31_r10_center_en_iyi.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/31_r10_center_en_iyi.json) | `2b_golomb_halka` | 6 / ≤10 | `center` (**0 mm**) | 215×221 / 59,1 | Düşük (3) | **12,00°** / −5,83 (−9,44) / −5,37 | **9,16°** / −5,63 (−8,92) / −5,37 |
| **3.1** (`R≤10`) | [`31_r10_center_yuksek_yapim.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/31_r10_center_yuksek_yapim.json) | `5c_yildiz_6` | 6 / ≤10 | `center` (**0 mm**) | 208×203 / 79,8 | **Yüksek (7)** | 12,64° / −5,70 (−9,09) / **−5,69** | 9,61° / **−6,09 (−10,22)** / **−6,08** |
| **3.2** (`R≤8`) | [`32_r8_top_kompakt.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/32_r8_top_kompakt.json) | `5b_yildiz_1_5` | 6 / ≤8 | `top` (22,0 mm) | **167×167** / 69,0 | Orta (4) | 16,19° / **−6,14 (−10,35)** / **−6,11** | 12,82° / **−6,34 (−11,05)** / −5,59 |
| **3.2** (`R≤8`) | [`32_r8_center_kompakt.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/32_r8_center_kompakt.json) | `2b_golomb_halka` | 6 / ≤8 | `center` (**0 mm**) | 177×180 / 47,7 | Düşük (3) | **14,86°** / −5,81 (−9,38) / −5,68 | **11,63°** / −5,84 (−9,49) / −5,63 |
| **3.2** (`R≤8`) | [`32_r8_top_yuksek_yapim.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/32_r8_top_yuksek_yapim.json) | `1a_duzenli_besgen` | 6 / ≤8 | `top` (22,0 mm) | 182×172 / 78,7 | **Yüksek (8)** | 15,50° / −6,05 (−10,10) / −5,50 | 12,03° / −5,69 (−9,08) / −5,28 |
| **3.3** (`R≤7, 3-14k`) | [`33_r7_top_3_14khz.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/33_r7_top_3_14khz.json) | `5c_yildiz_6` | 6 / ≤7 | `top` (15,0 mm) | **149×152** / 55,9 | Orta (6) | 17,15° / −5,71 (−9,14) / −5,59 | 13,66° / **−6,15 (−10,41)** / **−6,14** |
| **3.3** (`R≤7, 3-14k`) | [`33_r7_center_3_14khz.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/33_r7_center_3_14khz.json) | `2b_golomb_halka` | 6 / ≤7 | `center` (**0 mm**) | 157×152 / 43,1 | Düşük (2) | **16,50°** / −5,90 (−9,66) / −5,51 | **13,18°** / **−6,15 (−10,39)** / −5,47 |
| **3.3** (`R≤6, 3-14k`) | [`33_r6_top_3_14khz.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/33_r6_top_3_14khz.json) | `1a_duzenli_besgen` | 6 / ≤6 | `top` (22,0 mm) | **142×137** / 58,4 | **Yüksek (8)** | 19,42° / −6,33 (−10,99) / −4,23 | 15,78° / **−6,48 (−11,54)** / −5,44 |
| **3.4** (`M=4, R≤8`) | [`34_m4_r8_top_yedek.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/34_m4_r8_top_yedek.json) | `7e_duzensiz_halka_4` | 4 / ≤8 | `top` (15,0 mm) | 170×182 / 68,6 | Düşük (2) | 14,86° / −3,79 (−6,49) / **−3,70** | 11,71° / −3,86 (−6,67) / −3,76 |
| **3.4** (`M=4, R≤8`) | [`34_m4_r8_center_yedek.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/34_m4_r8_center_yedek.json) | `7e_duzensiz_halka_4` | 4 / ≤8 | `center` (**0 mm**) | 170×187 / 70,4 | Orta (4) | **14,84°** / −3,75 (−6,40) / −3,69 | **11,60°** / −3,87 (−6,70) / **−3,82** |
| **3.4** (`M=4, R≤7`) | [`34_m4_r7_center_yedek.json`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/families/candidates/34_m4_r7_center_yedek.json) | `7e_duzensiz_halka_4` | 4 / ≤7 | `center` (**0 mm**) | **154×162** / 59,5 | Düşük (2) | 16,50° / **−3,91 (−6,81)** / −3,68 | 13,11° / **−3,90 (−6,79)** / −3,75 |

**Delik Koordinatları (`holes_col_row`) ve Önerilen Geometrik I2S Çiftleri:**
- `31_r10_top_en_iyi`: `[(-37,12), (-22,-32), (0,0), (0,39), (22,-32), (37,12)]` — I2S: `[[0,1],[2,3],[4,5]]` (`pent10_perfboard` ile birebir özdeş).
- `31_r10_center_en_iyi`: `[(-34,-19), (-29,21), (2,39), (7,-36), (29,21), (39,0)]` — I2S: `[[0,3],[1,2],[4,5]]`.
- `31_r10_center_yuksek_yapim`: `[(-31,-4), (-19,-34), (-19,34), (12,29), (19,-25), (39,0)]` — I2S: `[[0,1],[2,3],[4,5]]`.
- `32_r8_top_kompakt`: `[(-28,-6), (-16,27), (-3,-27), (0,0), (21,23), (26,-12)]` — I2S: `[[0,1],[2,3],[4,5]]`.
- `32_r8_center_kompakt`: `[(-27,-15), (-23,17), (2,31), (5,-28), (23,17), (31,0)]` — I2S: `[[0,3],[1,2],[4,5]]`.
- `32_r8_top_yuksek_yapim`: `[(-30,9), (-19,-25), (0,0), (0,31), (19,-25), (30,9)]` — I2S: `[[0,1],[2,3],[4,5]]`.
- `33_r7_top_3_14khz`: `[(-25,11), (-16,-15), (-5,21), (3,-27), (21,-6), (22,16)]` — I2S: `[[0,2],[1,3],[4,5]]`.
- `33_r7_center_3_14khz`: `[(-24,7), (-18,-20), (-8,26), (13,-22), (14,21), (26,9)]` — I2S: `[[0,2],[1,3],[4,5]]`.
- `33_r6_top_3_14khz`: `[(-22,7), (-14,-19), (0,0), (0,23), (14,-19), (22,7)]` — I2S: `[[0,1],[2,3],[4,5]]`.
- `34_m4_r8_top_yedek`: `[(-27,16), (-7,-30), (7,30), (28,13)]` — I2S: `[[0,1],[2,3]]`.
- `34_m4_r8_center_yedek`: `[(-25,-19), (0,-31), (0,31), (30,-9)]` — I2S: `[[0,1],[2,3]]`.
- `34_m4_r7_center_yedek`: `[(-24,13), (-7,-26), (7,26), (25,11)]` — I2S: `[[0,1],[2,3]]`.

---

## 7. `min_spacing` Duyarlılık Analizi (`15–22 mm`)

Merkezler arası minimum mesafe kısıtının (`d_min`) `15, 16, 18, 20, 22 mm` değerleri için kompakt (`R = 6, 7, 8 cm`) ve tam (`R = 9, 10 cm`) sınıflardaki etkisi aşağıda özetlenmiştir (`logs/min_spacing_sensitivity.csv`):

| R Sınıfı | Kamera | `d_min` (mm) | Geçerli Aday (`n`) | 15 mm'ye Göre Kayıp | 3–10 kHz En İyi `PSL_T` (`w`, Aile) | 3–14 kHz En İyi `PSL_T` (`w`, Aile) |
|---|---|---:|---:|---:|---|---|
| **R ≤ 6 cm** | `top` | 15 / 16 | 4.816 / 4.798 | %0,0 / %0,4 | −10,01 dB (30,2°, `4_spiral`) | −7,80 dB (23,4°, `4_spiral`) |
| **R ≤ 6 cm** | `top` | **18** | **4.600** | **%4,5** | −9,42 dB (30,4°, `4_spiral`) | −7,62 dB (24,6°, `4_spiral`) |
| **R ≤ 6 cm** | `top` | 20 / 22 | 4.438 / 4.035 | %7,8 / %16,2 | −9,07 dB (25,9°, `4_spiral`) | −7,04 dB (19,8°, `5_y_yildiz`) |
| **R ≤ 6 cm** | `center` | 15 / 18 / 22 | 2.801 / **2.685** / 2.352 | %0 / **%4,1** / %16,0 | **−7,85 dB** (22,5°, `6_izgara`) — *sabit!* | **−6,52 dB** (18,4°, `3_cift_halka`) — *sabit!* |
| **R ≤ 7 cm** | `top` | 15 / 18 / 20 / 22 | 4.932 / **4.812** / 4.727 / 4.469 | %0 / **%2,4** / %4,2 / %9,4 | −10,66 dB (`≤20 mm`) → −7,66 dB (`22 mm`) | **−6,68 dB** (16,7°, `3_cift_halka`) — *sabit!* |
| **R ≤ 7 cm** | `center` | 15 / 18 / 22 | 3.218 / **3.138** / 2.935 | %0 / **%2,5** / %8,8 | **−7,48 dB** (20,9°, `5_y_yildiz`) — *sabit!* | **−6,68 dB** (16,7°, `3_cift_halka`) — *sabit!* |
| **R ≤ 8 cm** | `top` | 15 / 18 / 22 | 5.397 / **5.265** / 5.135 | %0 / **%2,4** / %4,9 | **−7,15 dB** (19,8°, `5_y_yildiz`) — *sabit!* | **−6,76 dB** (14,6°, `3_cift_halka`) — *sabit!* |
| **R ≤ 8 cm** | `center` | 15 / 18 / 22 | 3.772 / **3.648** / 3.582 | %0 / **%3,3** / %5,0 | **−6,81 dB** (18,6°, `5_y_yildiz`) — *sabit!* | **−6,76 dB** (14,6°, `3_cift_halka`) — *sabit!* |
| **R ≤ 9 cm** | `top` / `center` | 15 → 18 → 22 | 5.327→**5.151**→5.030 / 3.941→**3.789**→3.700 | **%3,3 / %3,9** (`18 mm`) | **−6,80 dB** (17,3°, `3_cift_halka`) — *sabit!* | **−6,57 dB** (13,9°, `5_y_yildiz`) — *sabit!* |
| **R ≤ 10 cm** | `top` / `center` | 15 → 18 → 22 | 5.825→**5.701**→5.560 / 4.411→**4.319**→4.194 | **%2,1 / %2,1** (`18 mm`) | **−6,66 dB** (16,0°, `3_cift_halka`) — *sabit!* | **−6,27 dB** (11,5°, `5_y_yildiz`) — *sabit!* |

**Temel Bulgu:**
- `d_min` kısıtını `15 mm`'den standart **`18 mm`**'ye çıkarmak, en sıkışık `R = 6 cm` sınıfında bile aday havuzunun yalnızca **`%4,1–4,5`**'ini eler (`R = 8 cm`'de `%2,4–3,3`).
- `R = 6–7 cm, top` modunda `15–20 mm` arasında görülen `−9..−10,6 dB` uç PSL değerleri aşırı sıkışık (`w = 25–30°`) dejenere spirallerden gelir ve `FOV` sızıntıları zayıftır (`−1,8 dB`). Pratik Pareto dizindeki tüm en iyi 12 adayın minimum mikrofon aralığı zaten **`43,1–98,6 mm`** (`>> 22 mm`) olduğundan, fiziksel montaj toleransı için **`d_min = 18 mm` (hatta `20–22 mm`) seçmek akustik performanstan HİÇBİR kayıp vermez!**

---

## 8. İsteğe Bağlı Ek Kontrol: 7. Arka Mikrofon (`z = −30 mm`)

Seçilen 3 temsilci 6-mikrofonlu yerleşimin arkasına `z = −30 mm` düzleminde 7. mikrofon eklenerek (`top` adaylarında `(0, 0, −30 mm)`, `center` adayında kamera kutusu dışında `(0, −22,86, −30 mm)` delik `[0, -9]`) `check_constraints(..., expected_m=7, allow_nonplanar=True)` ve tam kapalı-form `PSFEvaluator(use_lut=False)` ile ön/arka bastırma (FBR) ölçüldü (`logs/sweep_report.log`):

| Temel 6-Mik Aday | Kamera / 7. Delik | Geçerli | 3–10 kHz FBR (gerçek / eski dB) | 3–10 kHz Ön `PSL_T` (6→7 mik) | 3–14 kHz FBR (gerçek dB) | 3–14 kHz Ön `PSL_T` (6→7 mik) |
|---|---|---|---:|---:|---:|---:|
| `31_r10_top_en_iyi` | `top` / `[0, 0]` | EVET | **+1,40 dB** (min +1,36) / +1,69 dB | −6,04 → −5,44 dB (+0,60 kötü) | **+1,20 dB** | −5,63 → −5,36 dB |
| `32_r8_top_kompakt` | `top` / `[0, 0]` | EVET | **+1,39 dB** (min +1,35) / +1,67 dB | −6,13 → −5,60 dB (+0,53 kötü) | **+1,17 dB** | −6,34 → −5,82 dB |
| `32_r8_center_kompakt` | `center` / `[0, -9]` | EVET | **+1,39 dB** (min +1,35) / +1,67 dB | −5,80 → −5,76 dB (+0,04) | **+1,17 dB** | −5,84 → −5,81 dB |

**Yorum:** 7. arka mikrofon düzlemsel dizinin `0,00 dB` ön/arka belirsizliğini teorik beklentiyle uyumlu biçimde **`+1,39..+1,40 dB` gerçek ölçekte** (`+1,67..+1,69 dB` eski ölçekte) kırar; ancak 6 düzlemsel mikrofonun merkezine fazladan odaklanarak `top` dizilerinde ön yan lobu `~0,5–0,6 dB` yükseltir (`center` dizisinde etki ihmal edilebilir `0,04 dB`). Tur 1 donanım bulgusu (UNO Q'da 4. I2S `SD` hattı doğrulanamadı) ile birleşince, **kapalı gövde + 25–30 mm akustik sünger** ek kanalsız çok daha temiz bir ön/arka çözümü olmayı sürdürür.

---

## 9. Sınırlar, Devir Notları ve Yeniden Üretme

- **Sınırlar:** Bu faz kapalı-form serbest alan PSF + fiziksel kart kısıtlarını tarar; yankılı oda (`RT60 = 0,4 s`), S1–S8 çoklu kaynak / FOV dışı bozucu başarı oranları (`N = 200`, Wilson %95 GA) ve `z`-ekseni / I2S kanal kayması dayanıklılığı `@validate` fazında ölçülecektir.
- **`@optimizer` ve `@validate` İçin Öne Çıkan Adaylar:**
  - `R ≤ 10 cm` sıfır paralaks & Yüksek yapım: `31_r10_center_yuksek_yapim.json` (`5c_yildiz_6`, `3–14 kHz`'de `pent10` ve `tur1_pareto` üstü!) ve `31_r10_center_en_iyi.json` (`2b_golomb_halka`, `w = 12,00°`).
  - `R ≤ 8 cm` kompakt: `32_r8_top_kompakt.json` (`5b_yildiz_1_5`, `PSL −6,14 dB / leak −6,11 dB`), `32_r8_center_kompakt.json` (`2b_golomb_halka`, `0 mm` paralaks, `w = 14,86°`) ve `32_r8_top_yuksek_yapim.json` (`pent8_perfboard`, Yüksek 8/10).
  - `R ≤ 7 cm, 3–14 kHz`: `33_r7_center_3_14khz.json` (`2b_golomb_halka`, `0 mm` paralaks, `13,18° / −6,15 dB`) ve `33_r7_top_3_14khz.json` (`5c_yildiz_6`, `13,66° / −6,15 dB / leak −6,14 dB`).
  - `M = 4, R ≤ 8 cm` yedek: `34_m4_r8_center_yedek.json` (`14,84°`, `0 mm` paralaks) ve `34_m4_r7_center_yedek.json` (`R ≤ 7 cm`, `−3,91 dB` ile `tri8_perfboard`'dan temiz).

### Yeniden Üretme Komutları

```bash
# Hızlı doğrulama (tam çıktıları ezmez, logs/quick_check/ altına yazar; ~10–15 sn)
.venv/bin/python layout_search/families/run_family_sweep.py --quick
.venv/bin/python layout_search/families/make_plots.py --quick

# Tam tarama (28.716 aday, tüm logs/, candidates/*.json ve PNG'ler)
.venv/bin/python layout_search/families/run_family_sweep.py --workers 10
.venv/bin/python layout_search/families/make_plots.py
```
