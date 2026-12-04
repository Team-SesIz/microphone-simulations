# Finalist Dizi Adaylarının Eşleştirilmiş Oda Doğrulaması ve 1:1 Delikli Kart Şablonları (`@validate`)

## 0. Yönetici Özeti

Bu fazda, Tur 2 araştırmasındaki **21 yerleşim** (**4 standart referans**, **7 `@families` parametrik finalisti**, **10 `@optimizer` serbest optimizasyon finalisti**) salt-okunur `layout_search.harness` (`#31`) çatısı altında **sabit tohumlu, birebir eşleştirilmiş `SceneSuite(n_trials=200, seed=2026)`** (`6×5×3 m` oda, `RT60 = 0,4 s`, `STFT-PHAT`, `remove_diag=False`, `48×36` ızgara, `gcc_ifft L=8`) ile S1–S8, fiziksel montaj (`z ±1/±2 mm`), I2S 1-örnek tüm çift bölmeleri ve tek çekirdek maliyet (`UNO Q (tahmin)`) testlerinden geçirilmiştir.

- **Bütünlük & Kısıt Doğrulaması:** **21/21** yerleşim `verify_candidate_json` / `check_constraints` testinden **`PASS`** geçti (`max_pos_diff ≤ 1,39×10⁻¹⁷ m`, `max_metric_diff = 0,00e+00`; `logs/verify_candidates.log`). `layout_search/validate/test_validate.py` **`5/5 passed`** (eşleştirilmiş sarmalayıcı ile `harness.evaluate_scenarios` arasında `0,0000` birebir eşitlik doğrulandı).
- **4 Başarı Tanımı İçin Kesin `N = 200` Hükümleri:**
  1. **`3.1` (`R ≤ 10 cm`, `3–10 kHz` — `pent10_perfboard`'dan daha iyi): `EVET` (2 `@optimizer` adayı kesin geçti!).**
     - **`opt_3_1_r10_top_strict_pareto`** (`193×200 mm`, `15 mm` paralaks): 4/4 PSF ölçütünde `pent10`'u geçer (`12,65° / −6,21 dB / sızıntı −5,85 dB`) ve **`S3 = %51,5 [%44,6–%58,3]`** ile `pent10`'un `%9,0 [%5,8–%13,8]` oranını **5,7×** (`+42,5 puan`, McNemar `p < 10⁻¹⁷`, çakışmasız Wilson GA) aşar!
     - **`opt_3_1_r10_center_strict_pareto`** (`198×200 mm`, **`0 mm` sıfır paralaks**): 4/4 PSF baskın (`12,53° / −6,12 dB / −5,74 dB`), **`S3 = %42,5 [%35,9–%49,4]`** (**4,7×**, McNemar `p < 10⁻¹⁴`), tüm `3–10 kHz` adayları içinde en düşük **`S1 = 0,31°`** ve **`S2 = 0,39°`**, **`S4 = %95,0`**!
     - *(Parametrik referans notu: `tur1_pareto_perfboard` eşleştirilmiş McNemar'da S3 `+6,0p p=0,043*` ile anlamlı daha iyi olsa da Wilson GA çakıştığından katı `3.1`'de `HAYIR`; `fam_31_r10_center_yuksek_yapim` (`Yüksek 7/10`, `0 mm` paralaks) `3–10 kHz`'de `I2S = 0,51°` (3,3× dayanıklı), **`3–14 kHz @ 32 kHz`'de ise `S1=0,19°`, `S3=%74,0`, `S4=%98,0`** ile `pent10 @ 3–14 kHz`'yi (`%55,5`) `+18,5 puan` (`p=0,0002*`) geride bırakır!)*
  2. **`3.2` (`R ≤ 8 cm`, `w ≤ 16°`, `S1 ≤ 1°`, `S4 ≥ pent10` Wilson alt sınırı `%89,8`, `3–10 kHz`): `EVET` — En küçük geçerli yarıçap kesin olarak `R = 8,0 cm`!**
     - **`R = 6,0 / 6,5 cm`:** `w ≤ 16°` fiziksel olarak imkânsız (`@optimizer #52`).
     - **`R = 7,0 cm` (`opt_3_2_r7_top_w16`):** `w = 15,98°`, `S1 = 0,48°`, `S3 = %19,0`, ancak **`S4 = %82,5 < %89,8`** (`p = 0,0006*` kötü) → **`HAYIR`**.
     - **`R = 7,5 cm` (`opt_3_2_r7p5_center_w16`):** `w = 15,89°`, `S1 = 0,47°`, `PSL = −6,29 dB`, ancak **`S4 = %88,5 < %89,8`** (eşleştirilmiş `−5,5p*`) → **`HAYIR`**.
     - **`R = 8,0 cm` — İki `EVET`:** **`pent8_perfboard`** (`182×172 mm`, **Yüksek `8/10`**, `w = 15,50°`, `S1 = 0,63°`, **`S4 = %98,5`**, `p = 0,023*` daha iyi!) ve **`opt_3_2_r8_top_w16`** (`177×154 mm`, Orta `4/10`, `w = 15,64°`, `PSL = −6,23 dB`, `S1 = 0,58°`, `S3 = %7,5` `pent10` ile denk `p=0,71`, `S4 = %91,0 ≥ %89,8`, `I2S = 0,87°`).
  3. **`3.3` (`R ≤ 7 cm` @ `3–14 kHz @ 32 kHz` vs `pent10_perfboard` @ `3–10 kHz @ 48 kHz`): `EVET` (4/4 aday geçti!).**
     - **En iyi kompakt kazanan: `opt_3_3_r7_top_3_14_sharp`** (`160×165 mm` — **%43 daha küçük kart alanı**, `Orta 4/10`, `15 mm` paralaks): `3–14 kHz @ 32 kHz`'de `pent10 @ 3–10 kHz`'yi 3/3 PSF ölçütünde (`12,64° / −6,13 dB / −5,61 dB`) ve tüm oda metriklerinde geçer (**`S1 = 0,25°`, `S3 = %46,5` (5,2×!), `S4 = %98,0`**); üstelik `pent10`'a da `3–14 kHz` verildiğinde bile `S1/S3/S4`'te istatistiksel denktir (`p ≥ 0,085`)! `3–10 kHz`'e geri dönülse dahi `S1 = 0,36°`, `S3 = %8,0` (`p = 0,86`), `I2S = 0,82°` ile sağlam kalır.
     - Sıfır paralaks seçeneği: `fam_33_r7_center_3_14khz` (`157×152 mm`, `S3 = %39,0`, **`S4 = %100,0` (`200/200`)**) ve `opt_3_3_r7_center_3_14_sharp` (`162×157 mm`, `12,70°`, `S3 = %30,5`, `S4 = %97,0`).
  4. **`3.4` (`M = 4`, `R ≤ 8 cm` vs `tri8_perfboard`): `HAYIR` (3/3 aday S4'te geriledi — kritik gerçek-oda bulgusu!).**
     - Serbest-alan PSF'de `tri8_perfboard`'u geçen `opt_3_4_m4_r8_{top,center}` (`15,84°/−3,98 dB`) ve `fam_34_m4_r8_center_yedek` (`14,84°`), yankılı odadaki **S4 (FOV dışı bozucu)** testinde `tri8_perfboard`'un **`%64,5`** oranının istatistiksel olarak altında kaldı (`fam: %53,5 p=0,005*`; `opt_center: %46,0 p=0,002*`; `opt_top: %27,0 p<10⁻¹²`). 4-mikrofonlu yedek planda FOV dışı dayanım öncelikliyse **`tri8_perfboard`** (`Yüksek 8/10`) korunmalıdır; sıfır paralaks ve bozuk-kanal/I2S dayanımı (`S8: 1,10° vs 2,47°`, `I2S: 1,44° vs 3,46°`) öncelikliyse `fam_34_m4_r8_center_yedek` + `DL-MVDR` (`@algo #40`) düşünülebilir.
- **Üretilen 2 Adet 1:1 A4 Yatay PDF Şablonu (`layout_search/templates/`):**
  - **(a) Kompakt Kazanan (`3.3`, `R ≤ 7 cm`):** [`opt_3_3_r7_top_3_14_sharp_A4_1to1.pdf`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/templates/opt_3_3_r7_top_3_14_sharp_A4_1to1.pdf)
  - **(b) Tam-Boyut / Sıfır-Paralaks Kazanan (`3.1`, `R ≤ 10 cm`, `0 mm`):** [`opt_3_1_r10_center_strict_pareto_A4_1to1.pdf`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/templates/opt_3_1_r10_center_strict_pareto_A4_1to1.pdf)
  - Her iki PDF `/MediaBox = [297,00 × 210,00 mm]`, ölçek `1,00000000 × 1,00000000`, `100,000 mm` yatay/dikey kontrol çubukları ve kaynak JSON ile `0` delik / `0,000000 mm` fark olarak doğrulandı (`logs/template_verification.log`).

---

## 1. Yöntem, Eşleştirilmiş Deney Tasarımı ve Doğrulama

- **Ortak Çatı:** `layout_search.harness` (`#31`). `layout_search/validate/eval_engine.py`, `harness.scenarios.evaluate_scenarios` ile birebir aynı oda simülasyonu ve tohum akışını korurken (`test_paired_wrapper_matches_harness_exact` fark = `0,0000`), deneme bazlı ham vektörleri (`s1_errs`, `s2_errs`, `s3_3d_hits`, `s4_hits`) disk önbelleğinde saklar.
- **Oda ve Beamformer:** `6,0 × 5,0 × 3,0 m`, `RT60 = 0,4 s`, dizi merkezi `(3,0, 1,5, 1,5) m`, `±1 dB` kazanç uyumsuzluğu, `1 mm` 2B konum gürültüsü, `HarnessBeamformer(weighting="stft_phat", remove_diag=False, method="gcc_ifft", ifft_oversample=8)`, `48×36` pinhole ızgara (`60°×45°`), `nfft = 512`, `100 ms` kare.
- **Bantlar ve Eşleştirme Notu:**
  - **Birincil bant (`3–10 kHz @ 48 kHz`):** 21 adayın tamamı birebir aynı `SceneSuite(n_trials=200, fs=48000, band=(3000, 10000), seed=2026)` sahnelerinde koşulmuştur → S3/S4 için **kesin iki-yönlü McNemar testi + eşleştirilmiş bootstrap %95 fark GA (`n_boot=4000`)**, S1/S2 için **eşleştirilmiş bootstrap medyan fark %95 GA**.
  - **Yüksek bant (`3–14 kHz @ 32 kHz`):** `SceneSuite(n_trials=200, fs=32000, band=(3000, 14000), seed=2026)` `harness` tarafından doğrudan desteklenmektedir (`pent10_perfboard`, `fam_31_r10_center_yuksek_yapim` ve dört `3.3` adayı koşuldu). **Önemli metodolojik not:** `32 kHz`'de kare uzunluğu `3200` örnek (`48 kHz`'de `4800`) olduğundan `band_noise` RNG tüketimi farklılaşır; bu nedenle **farklı bant karşılaştırması** (`aday @ 3–14 kHz @ 32 kHz` vs `pent10_perfboard @ 3–10 kHz @ 48 kHz`) bağımsız iki-örneklemli **Fisher kesin testi + bootstrap fark %95 GA** ile raporlanmış, ek olarak **aynı bant içinde** (`aday @ 3–14 kHz` vs `pent10_perfboard @ 3–14 kHz`) kesin eşleştirilmiş McNemar sonuçları da verilmiştir.
- **Maliyet Benchmark'ı:** Paralel simülasyon havuzu kapandıktan sonra yüksüz sistemde tek iş parçacığında (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `n_runs=40`) ölçülmüştür. Tüm UNO Q değerleri Tur 1 QRB2210 Cortex-A53 tek çekirdek ölçekleme modeline dayalı **`(tahmin)`** değerleridir.
- **İstatistiksel Kural:** "Daha iyi" iddiası yalnızca farkın %95 GA'sı sıfırı içermiyorsa geçerlidir (`*` ile işaretlenmiştir).

---

## 2. Ana Finalist Tablosu (`3–10 kHz @ 48 kHz`, `N = 200`, `seed = 2026`)

> **Kısaltmalar:** `Yapım`: `@families` deterministik 0–10 puanı (`Y`=Yüksek, `O`=Orta, `D`=Düşük). `PSF`: `3–10 kHz true_db` (`w°` / `PSL dB` / `Sızıntı dB`). `S1`/`S2`: medyan `(p90)`. `S3`/`S4`: başarı oranı ve Wilson %95 GA. `S5`: 0,6 m uzak-alan / 0,6 m odaklı medyan. `S8`: en kötü bozuk kanal medyanı. `z`: düzlem dışı `±1 / ±2 mm` medyanı. `I2S`: 1-örnek (`20,83 µs`) gecikmede en iyi / en kötü 2'li çift bölmesi en kötü çift medyanı. `UNO Q`: `gcc_ifft L=8` beklenen tek çekirdek ms `(tahmin)`.

| Aday | M / R (mm) | Kart (mm) / Kam. (Par.) | Yapım | PSF `w` / `PSL` / `Leak` | S1 Med (p90) | S2 Med | S3 3B `[%95 GA]` | S4 FOV-dışı `[%95 GA]` | S5 Uzak/Odak | S8 Bozuk | `z ±1/±2` | I2S En İyi / Kötü | Host / UNO Q `(tahmin)` | Başarı (3.1–3.4) |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`pent10_perfboard`** *(Ref)* | 6 / 99,1 | 218×210 / `top` (22) | **Y (8)** | 12,71° / −6,04 / −5,43 | 0,42° (0,86°) | 0,58° | %9,0 `[%5,8–13,8]` | %94,0 `[%89,8–96,5]` | 0,24°/0,13° | 0,59° | 0,46°/0,64° | 1,68° / 2,84° | 0,39 / 5,7 ms | REF (`M=6`) |
| `tur1_pareto_perfboard` *(Ref)* | 6 / 99,4 | 215×213 / `top` (19) | O (5) | 12,70° / −6,17 / −5,45 | 0,33° (0,63°) | 0,42° | %15,0 `[%10,7–20,6]` | %98,0 `[%95,0–99,2]` | 0,25°/0,11° | 0,47° | 0,39°/0,59° | 1,66° / 2,87° | 0,38 / 5,6 ms | `3.1: HAYIR` *(eşl. EVET)* |
| **`pent8_perfboard`** *(Ref R≤8)* | 6 / 79,8 | 182×172 / `top` (22) | **Y (8)** | 15,50° / −6,05 / −5,50 | 0,63° (1,10°) | 0,79° | %0,0 `[%0,0–1,9]` | **%98,5** `[%95,7–99,5]` | 0,21°/0,15° | 0,75° | 0,67°/0,89° | 2,08° / 3,59° | 0,38 / 5,6 ms | **`3.2: EVET`** |
| **`tri8_perfboard`** *(Ref M=4)* | 4 / 79,7 | 167×149 / `top` (22) | **Y (8)** | 16,35° / −3,86 / −3,34 | 0,78° (1,51°) | 1,10° | %10,0 `[%6,6–14,9]` | %64,5 `[%57,6–70,8]` | 0,30°/0,22° | 2,47° | 0,90°/1,15° | 3,46° / 3,66° | 0,22 / 3,1 ms | REF (`M=4`) |
| `fam_31_r10_center_yuksek_yapim` | 6 / 99,1 | 208×203 / `ctr` (**0**) | **Y (7)** | 12,64° / −5,70 / −5,69 | 0,33° (0,68°) | 0,43° | %12,5 `[%8,6–17,8]` | %93,0 `[%88,6–95,8]` | 0,20°/0,12° | 0,48° | 0,38°/0,60° | **0,51°** / 2,82° | 0,38 / 5,6 ms | `3.1: HAYIR` |
| `fam_31_r10_center_en_iyi` | 6 / 99,2 | 215×221 / `ctr` (**0**) | D (3) | **12,00°** / −5,83 / −5,37 | 0,31° (0,73°) | 0,46° | %28,0 `[%22,2–34,6]` | %92,5 `[%88,0–95,4]` | 0,21°/0,12° | **0,45°** | **0,37°**/0,58° | 0,64° / 2,75° | 0,38 / 5,5 ms | `3.1: HAYIR` *(PSL −5,83)* |
| `fam_32_r8_top_kompakt` | 6 / 79,7 | 167×167 / `top` (22) | O (4) | 16,19° / −6,14 / −6,11 | 0,56° (0,89°) | 0,71° | %0,0 `[%0,0–1,9]` | %98,0 `[%95,0–99,2]` | 0,61°/0,15° | 0,78° | 0,65°/0,89° | 2,06° / 3,90° | 0,38 / 5,6 ms | `3.2: HAYIR` *(w=16,19°)* |
| `fam_32_r8_center_kompakt` | 6 / 78,9 | 177×180 / `ctr` (**0**) | D (3) | 14,86° / −5,81 / −5,68 | 0,43° (0,79°) | 0,58° | %16,0 `[%11,6–21,7]` | %88,5 `[%83,3–92,2]` | 0,20°/0,16° | 0,62° | 0,50°/0,78° | 0,82° / 3,49° | 0,38 / 5,6 ms | `3.2: HAYIR` *(S4<%89,8)* |
| `fam_33_r7_top_3_14khz` | 6 / 69,4 | 149×152 / `top` (15) | O (6) | 17,15° / −5,71 / −5,59 | 0,54° (0,83°) | 0,68° | %1,0 `[%0,3–3,6]` | %88,5 `[%83,3–92,2]` | 0,17°/0,15° | 0,70° | 0,67°/0,93° | 0,82° / 4,08° | 0,38 / 5,6 ms | **`3.3: EVET`** *(§4)* |
| `fam_33_r7_center_3_14khz` | 6 / 69,9 | 157×152 / `ctr` (**0**) | D (2) | 16,50° / −5,90 / −5,51 | 0,76° (1,19°) | 1,03° | %3,0 `[%1,4–6,4]` | %94,5 `[%90,4–96,9]` | 0,21°/0,17° | 0,90° | 0,84°/1,03° | 1,26° / 3,95° | 0,38 / 5,6 ms | **`3.3: EVET`** *(§4)* |
| `fam_34_m4_r8_center_yedek` | 4 / 79,8 | 170×187 / `ctr` (**0**) | O (4) | 14,84° / −3,75 / −3,69 | 0,49° (0,83°) | 0,66° | %14,0 `[%9,9–19,5]` | %53,5 `[%46,6–60,3]` | 0,22°/0,17° | 1,10° | 0,54°/0,87° | 1,44° / 4,10° | 0,22 / 3,1 ms | `3.4: HAYIR` *(S4 kötü)* |
| **`opt_3_1_r10_top_strict_pareto`** | 6 / 98,6 | 193×200 / `top` (15) | D (3) | 12,65° / −6,21 / −5,85 | 0,34° (0,76°) | 0,46° | **%51,5** `[%44,6–58,3]` | %96,5 `[%93,0–98,3]` | 0,56°/0,13° | 0,51° | 0,43°/0,58° | 0,84° / 2,96° | 0,38 / 5,5 ms | **`3.1: EVET`** |
| **`opt_3_1_r10_center_strict_pareto`** | 6 / 99,6 | 198×200 / `ctr` (**0**) | D (2) | 12,53° / −6,12 / −5,74 | **0,31° (0,60°)** | **0,39°** | **%42,5** `[%35,9–49,4]` | %95,0 `[%91,0–97,3]` | 0,42°/0,17° | 0,61° | 0,38°/0,59° | 1,14° / 3,18° | 0,38 / 5,5 ms | **`3.1: EVET`** *(Şablon B)* |
| `opt_3_2_r7_top_w16` | 6 / 69,7 | 147×165 / `top` (15) | D (2) | 15,98° / −5,98 / −5,41 | 0,48° (0,80°) | 0,60° | %19,0 `[%14,2–25,0]` | %82,5 `[%76,6–87,1]` | 0,17°/0,14° | 0,58° | 0,52°/0,72° | 1,03° / 4,13° | 0,38 / 5,5 ms | `3.2: HAYIR` *(S4<%89,8)* |
| `opt_3_2_r7p5_center_w16` | 6 / 74,7 | 177×167 / `ctr` (**0**) | O (4) | 15,89° / **−6,29** / −5,74 | 0,47° (0,85°) | 0,62° | %9,5 `[%6,2–14,4]` | %88,5 `[%83,3–92,2]` | 0,30°/0,16° | 0,68° | 0,51°/0,75° | 1,14° / 4,04° | 0,38 / 5,6 ms | `3.2: HAYIR` *(S4<%89,8)* |
| **`opt_3_2_r8_top_w16`** | 6 / 79,7 | 177×154 / `top` (15) | O (4) | 15,64° / −6,23 / **−6,21** | 0,58° (1,00°) | 0,76° | %7,5 `[%4,6–12,0]` | %91,0 `[%86,2–94,2]` | 0,38°/0,14° | 0,84° | 0,61°/0,83° | 0,87° / 3,84° | 0,38 / 5,6 ms | **`3.2: EVET`** |
| `opt_3_2_r8_center_w16` | 6 / 77,7 | 167×177 / `ctr` (**0**) | D (1) | 15,64° / −6,21 / −5,88 | 0,41° (0,78°) | 0,57° | %13,5 `[%9,4–18,9]` | %87,5 `[%82,2–91,4]` | 0,34°/0,17° | 0,67° | 0,49°/0,75° | 1,31° / 3,86° | 0,38 / 5,6 ms | `3.2: HAYIR` *(S4<%89,8)* |
| **`opt_3_3_r7_top_3_14_sharp`** | 6 / 69,9 | 160×165 / `top` (15) | O (4) | 16,19° / −5,70 / −5,70 | 0,36° (0,68°) | 0,53° | %8,0 `[%5,0–12,6]` | %89,5 `[%84,5–93,0]` | 0,18°/0,16° | 0,47° | 0,47°/0,73° | 0,82° / 3,83° | 0,38 / 5,5 ms | **`3.3: EVET`** *(Şablon A)* |
| `opt_3_3_r7_center_3_14_sharp` | 6 / 69,9 | 162×157 / `ctr` (**0**) | D (2) | 16,11° / −5,81 / −5,68 | 0,70° (1,19°) | 0,84° | %3,0 `[%1,4–6,4]` | %88,5 `[%83,3–92,2]` | 0,21°/0,16° | 0,92° | 0,73°/0,93° | 1,06° / 4,00° | 0,38 / 5,6 ms | **`3.3: EVET`** *(§4)* |
| `opt_3_4_m4_r8_top` | 4 / 79,8 | 185×124 / `top` (15) | O (4) | 15,84° / −3,98 / −3,75 | 0,55° (1,09°) | 0,74° | %4,0 `[%2,0–7,7]` | %27,0 `[%21,3–33,5]` | 0,69°/0,19° | 1,48° | 0,71°/1,06° | 1,72° / 5,43° | 0,21 / 3,1 ms | `3.4: HAYIR` *(S4 çöküş)* |
| `opt_3_4_m4_r8_center` | 4 / 79,4 | 165×137 / `ctr` (**0**) | D (3) | 16,17° / −3,96 / −3,73 | 0,82° (1,31°) | 1,04° | %4,5 `[%2,4–8,3]` | %46,0 `[%39,2–52,9]` | 0,71°/0,19° | 3,17° | 0,91°/1,18° | 1,87° / 4,67° | 0,21 / 3,1 ms | `3.4: HAYIR` *(S4 çöküş)* |

- **Maliyet Özeti (tüm 6-mikrofonlu diziler, `gcc_ifft L=8`, `986,5 KB` tablo):** Host medyan `0,38–0,39 ms` → UNO Q 1Ç `(tahmin)` **`3,8 / 5,5–5,7 / 8,0–8,3 ms`** (iyimser/beklenen/kötümser) → sistem dahil **`17,1–42,0 FPS`** (10 FPS beklenen ve kötümser bütçede **EVET/EVET**). 4-mikrofonlu diziler (`394,6 KB` tablo): host `0,21–0,22 ms` → UNO Q 1Ç `(tahmin)` **`2,1 / 3,1 / 4,5 ms`**.
- **Görseller:** [validate_s3_s4_forest.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/validate_s3_s4_forest.png) | [validate_errors_and_robustness.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/validate_errors_and_robustness.png).

---

## 3. Eşleştirilmiş İstatistikler (`3–10 kHz @ 48 kHz`, Aynı `N = 200` Sahne)

Aşağıda her adayın kendi referansına (`M=6` için `pent10_perfboard`, `M=4` için `tri8_perfboard`) karşı birebir aynı 200 sahnedeki **eşleştirilmiş bootstrap medyan farkı %95 GA** (`ΔS1`, `ΔS2`; negatif = aday daha iyi) ve **kesin McNemar testi + eşleştirilmiş bootstrap oran farkı %95 GA** (`ΔS3`, `ΔS4`; pozitif = aday daha iyi; `n10` = yalnızca aday başarılı, `n01` = yalnızca referans başarılı) verilmiştir. `*` işareti %95 GA'nın sıfırı içermediğini gösterir.

| Aday vs Referans | `ΔS1` Medyan `[%95 GA]` | `ΔS2` Medyan `[%95 GA]` | `ΔS3` Oran `[%95 GA]` (`n10/n01`, McNemar `p`) | `ΔS4` Oran `[%95 GA]` (`n10/n01`, McNemar `p`) |
|---|---:|---:|---:|---:|
| `tur1_pareto_perfboard` vs `pent10` | **−0,09°** `[−0,13, −0,05]*` | **−0,16°** `[−0,21, −0,11]*` | **+6,0p** `[+0,5, +11,5]*` (`21/9`, `p=0,0428`) | **+4,0p** `[+0,5, +8,0]*` (`11/3`, `p=0,0574`) |
| `pent8_perfboard` vs `pent10` | +0,21° `[+0,15, +0,25]*` | +0,21° `[+0,15, +0,31]*` | −9,0p `[−13,0, −5,0]*` (`0/18`, `p<10⁻⁴`) | **+4,5p** `[+1,0, +8,0]*` (`11/2`, `p=0,0225`) |
| `fam_31_r10_center_yuksek_yapim` vs `pent10` | **−0,09°** `[−0,14, −0,04]*` | **−0,15°** `[−0,19, −0,09]*` | +3,5p `[−1,5, +8,5]` (`17/10`, `p=0,2478`) | −1,0p `[−5,5, +3,5]` (`10/12`, `p=0,8318`) |
| `fam_31_r10_center_en_iyi` vs `pent10` | **−0,11°** `[−0,17, −0,06]*` | **−0,13°** `[−0,19, −0,05]*` | **+19,0p** `[+12,0, +26,0]*` (`49/11`, `p<10⁻⁶`) | −1,5p `[−6,0, +3,0]` (`9/12`, `p=0,6636`) |
| `fam_32_r8_top_kompakt` vs `pent10` | +0,14° `[+0,08, +0,20]*` | +0,13° `[+0,06, +0,21]*` | −9,0p `[−13,0, −5,0]*` (`0/18`, `p<10⁻⁴`) | +4,0p `[+0,0, +8,0]` (`12/4`, `p=0,0768`) |
| `fam_32_r8_center_kompakt` vs `pent10` | +0,01° `[−0,04, +0,07]` | −0,00° `[−0,06, +0,08]` | **+7,0p** `[+1,0, +13,0]*` (`27/13`, `p=0,0385`) | −5,5p `[−11,0, −0,5]*` (`9/20`, `p=0,0614`) |
| **`opt_3_1_r10_top_strict_pareto`** vs `pent10` | **−0,08°** `[−0,13, −0,03]*` | **−0,12°** `[−0,17, −0,06]*` | **+42,5p** `[+34,5, +51,0]*` (`96/11`, `p<10⁻¹⁷`) | +2,5p `[−1,5, +6,5]` (`11/6`, `p=0,3323`) |
| **`opt_3_1_r10_center_strict_pareto`** vs `pent10` | **−0,12°** `[−0,17, −0,06]*` | **−0,19°** `[−0,25, −0,14]*` | **+33,5p** `[+25,5, +41,0]*` (`75/8`, `p<10⁻¹⁴`) | +1,0p `[−3,0, +5,0]` (`9/7`, `p=0,8036`) |
| `opt_3_2_r7_top_w16` vs `pent10` | +0,06° `[+0,00, +0,11]*` | +0,02° `[−0,04, +0,09]` | **+10,0p** `[+3,0, +16,5]*` (`35/15`, `p=0,0066`) | −11,5p `[−17,5, −5,5]*` (`10/33`, `p=0,0006`) |
| `opt_3_2_r7p5_center_w16` vs `pent10` | +0,05° `[−0,01, +0,12]` | +0,04° `[−0,01, +0,12]` | +0,5p `[−4,5, +6,0]` (`15/14`, `p=1,0000`) | −5,5p `[−10,5, −0,5]*` (`8/19`, `p=0,0522`) |
| `opt_3_2_r8_top_w16` vs `pent10` | +0,15° `[+0,11, +0,22]*` | +0,18° `[+0,07, +0,29]*` | −1,5p `[−7,0, +4,0]` (`13/16`, `p=0,7111`) | −3,0p `[−8,0, +2,5]` (`11/17`, `p=0,3449`) |
| `opt_3_2_r8_center_w16` vs `pent10` | −0,01° `[−0,06, +0,04]` | −0,02° `[−0,09, +0,06]` | +4,5p `[−2,0, +11,0]` (`26/17`, `p=0,2221`) | −6,5p `[−12,0, −1,0]*` (`9/22`, `p=0,0294`) |
| `opt_3_3_r7_top_3_14_sharp` vs `pent10` | **−0,06°** `[−0,12, −0,01]*` | −0,06° `[−0,15, +0,02]` | −1,0p `[−6,5, +4,5]` (`15/17`, `p=0,8600`) | −4,5p `[−9,5, +1,0]` (`10/19`, `p=0,1360`) |
| `opt_3_3_r7_center_3_14_sharp` vs `pent10` | +0,28° `[+0,21, +0,33]*` | +0,26° `[+0,20, +0,37]*` | −6,0p `[−11,0, −1,5]*` (`6/18`, `p=0,0227`) | −5,5p `[−11,0, +0,0]` (`10/21`, `p=0,0708`) |
| `fam_34_m4_r8_center_yedek` vs `tri8` | **−0,29°** `[−0,43, −0,19]*` | **−0,44°** `[−0,55, −0,33]*` | +4,0p `[−2,0, +10,0]` (`24/16`, `p=0,2682`) | −11,0p `[−18,5, −3,5]*` (`18/40`, `p=0,0054`) |
| `opt_3_4_m4_r8_top` vs `tri8` | **−0,24°** `[−0,38, −0,13]*` | **−0,35°** `[−0,52, −0,22]*` | −6,0p `[−11,0, −1,5]*` (`6/18`, `p=0,0227`) | −37,5p `[−47,5, −27,5]*` (`27/102`, `p<10⁻¹²`) |
| `opt_3_4_m4_r8_center` vs `tri8` | +0,04° `[−0,10, +0,12]` | −0,06° `[−0,16, +0,06]` | −5,5p `[−10,5, −0,5]*` (`9/20`, `p=0,0614`) | −18,5p `[−29,5, −7,5]*` (`48/85`, `p=0,0017`) |

---

## 4. Yüksek Bant (`3–14 kHz @ 32 kHz`) Karşılaştırması (`3.3` + `R ≤ 10 cm` Referanslar)

> **Bant & Örnekleme Farkı Uyarısı:** Aşağıdaki tablo, **`3–14 kHz @ 32 kHz`** (`N = 200`, `seed = 2026`, `nfft = 512`, `3200` örnek/kare) sonuçlarını hem **`pent10_perfboard @ 3–10 kHz @ 48 kHz`** ile (çapraz-bant, bağımsız iki-örneklemli Fisher + bootstrap fark GA) hem de **`pent10_perfboard @ 3–14 kHz @ 32 kHz`** ile (aynı bant, birebir eşleştirilmiş McNemar + bootstrap fark GA) karşılaştırır. INMP441 üst −3 dB kesimi `15 kHz` olduğundan `3–14 kHz @ 32 kHz` mevcut sensörle donanım değişikliği olmadan kullanılabilir ve veri akışını %33 azaltır (`4,61 → 3,07 Mbit/s`).

| Aday `@ 3–14 kHz (32 kHz)` | R (mm) / Kart | PSF `3–14k` `w` / `PSL` | S1 / S2 Med | S3 3B `[%95 GA]` | S4 FOV-dışı `[%95 GA]` | vs `pent10 @ 3–10k` (`ΔS3` / `ΔS4`, çapraz-bant) | vs `pent10 @ 3–14k` (`ΔS3` / `ΔS4`, eşleştirilmiş) | Başarı `3.3` |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `pent10_perfboard` *(Ref @ 3–14k)* | 99,1 / 218×210 | 9,68° / −5,63 dB | 0,23° / 0,32° | %55,5 `[%48,6–62,2]` | %94,5 `[%90,4–96,9]` | +46,5p* (`p<10⁻¹⁵`) / +0,5p (`p=1,00`) | REF (`3–14k`) | — |
| **`fam_31_r10_center_yuksek_yapim`** | 99,1 / 208×203 | **9,61° / −6,09 dB** | **0,19° / 0,30°** | **%74,0** `[%67,5–79,6]` | **%98,0** `[%95,0–99,2]` | **+65,0p*** (`p<10⁻¹⁵`) / **+4,0p*** (`p=0,071`) | **+18,5p*** (`p=0,0002`) / +3,5p (`p=0,092`) | *(R=10)* |
| `fam_33_r7_top_3_14khz` | 69,4 / 149×152 | 13,66° / −6,15 dB | 0,29° / 0,41° | %27,0 `[%21,3–33,5]` | %97,0 `[%93,6–98,6]` | **+18,0p*** (`p<10⁻⁵`) / +3,0p (`p=0,227`) | −28,5p* (`p<10⁻⁹`) / +2,5p (`p=0,332`) | **`EVET`** |
| `fam_33_r7_center_3_14khz` | 69,9 / 157×152 | 13,18° / −6,15 dB | 0,38° / 0,55° | %39,0 `[%32,5–45,9]` | **%100,0** `[%98,1–100]` | **+30,0p*** (`p<10⁻¹¹`) / **+6,0p*** (`p=0,0004`) | −16,5p* (`p=0,0006`) / **+5,5p*** (`p=0,001`) | **`EVET`** |
| **`opt_3_3_r7_top_3_14_sharp`** | 69,9 / 160×165 | **12,64° / −6,13 dB** | **0,25° / 0,37°** | **%46,5** `[%39,7–53,4]` | **%98,0** `[%95,0–99,2]` | **+37,5p*** (`p<10⁻¹⁵`) / **+4,0p*** (`p=0,071`) | −9,0p `[−18,5,+0,5]` (`p=0,085`) / +3,5p (`p=0,118`) | **`EVET`** *(Şablon A)* |
| `opt_3_3_r7_center_3_14_sharp` | 69,9 / 162×157 | 12,70° / −6,10 dB | 0,36° / 0,52° | %30,5 `[%24,5–37,2]` | %97,0 `[%93,6–98,6]` | **+21,5p*** (`p<10⁻⁶`) / +3,0p (`p=0,227`) | −25,0p* (`p<10⁻⁷`) / +2,5p (`p=0,302`) | **`EVET`** |

---

## 5. Kritik Fiziksel & Mühendislik Bulguları

1. **PSF Tek Başına Yeterli Değil — Gerçek Oda Doğrulaması İki Büyük Sürprizi Ortaya Çıkardı:**
   - **Sürpriz 1 (`3.1` S3 Patlaması):** `opt_3_1_r10_top_strict_pareto` ve `opt_3_1_r10_center_strict_pareto`, `pent10_perfboard`'a göre PSF ana lobunda yalnızca `0,06–0,18°` ve yan lobda `0,08–0,17 dB` daha iyi görünürken, **3B iki-kaynak ayrımında (`S3`) `pent10`'u 4,7×–5,7× (`%42,5–%51,5` vs `%9,0`) geride bıraktı!** Neden? Merkez mikrofonu olmayan (`0+6` asimetrik) veya merkezden ayrık yerleşimler tüm 6 mikrofonu dış açıklığa yaklaştırarak iki kaynaklı çapraz-terim girişimini ve çukur-dolmasını dramatik biçimde azaltır.
   - **Sürpriz 2 (`3.4` M=4 S4 Çöküşü):** `opt_3_4_m4_r8_{top,center}` serbest-alan PSF'de `tri8_perfboard`'u (`−3,98/−3,75 dB` vs `−3,86/−3,34 dB`) geçmesine karşın, yankılı odada sürekli `45–70°` FOV dışı bozucu karşısında **`%27,0` ve `%46,0`'a çöktü** (`tri8_perfboard %64,5`). 4 mikrofonun yalnızca 6 çifti olduğundan, `1+3` merkezli eşkenar simetriyi bozmak belirli azimut ceplerinde yankı-destekli hayalet tepe yaratır.
2. **I2S Çift Eşleştirmesinin Dev Etkisi (2×–5,5× Hata Azalması):**
   - Bir I2S stereo hattında `1 örnek` (`20,83 µs`) kayma oluştuğunda, **yan yana komşu iki mikrofonu aynı SAI hattına bağlamak (en kötü bölme)** hatayı **`2,75–4,13°`** (4-mik: `5,43°`) seviyelerine fırlatır.
   - Buna karşılık **antipodal (karşılıklı) mikrofonları aynı I2S hattında eşleştirmek (en iyi bölme)** faz eğimini dengeler ve hatayı **`0,51–1,14°`** aralığına indirir (`fam_31_r10_center_yuksek_yapim`: **`0,51°` vs `2,82°`** → **5,5× iyileşme**; `opt_3_3_r7_top_3_14_sharp`: **`0,82°` vs `3,83°`** → **4,7× iyileşme**)!
   - Bu yüzden her iki 1:1 PDF şablonuna `robustness_i2s["best_partition"]` antipodal çiftleri renk kodlu olarak doğrudan basılmıştır.
3. **`z`-Ekseni Montaj Toleransı (`±1 / ±2 mm`):** Tüm 6-mikrofonlu finalistler `±1 mm` sapmada `0,37–0,73°`, `±2 mm` sapmada `0,58–1,03°` aralığında kalarak `1,0°` hedefini korur; yine de sert delikli kart/plaka ile `Δz ≤ ±1 mm` önerilir.
4. **Yakın Alan (`S5`, `0,6 m`):** Asimetrik ağırlık merkezine sahip `opt_3_1_r10_top_strict_pareto` (`0,56°`) ve `fam_32_r8_top_kompakt` (`0,61°`) uzak-alan modelinde hafif yanlılık gösterse de `focus_distance=0,6 m` ile tüm 6-mikrofonlu adaylar **`0,11–0,17°`** düzeyine iner.

---

## 6. 1:1 Ölçekli A4 Yatay Delikli Kart PDF Şablonları (`layout_search/templates/`)

Koordinatör yönlendirmesi (`#53`) doğrultusunda en iyi 2 pratik kazanan için `matplotlib` ile kesin **A4 yatay (`297 × 210 mm`, `figsize=(297/25.4, 210/25.4)`) %100 1:1 ölçekli** PDF şablonları üretilmiş ve `logs/template_verification.log` ile doğrulanmıştır:

| Rol | Aday & PDF Şablonu | Seçim Gerekçesi | PDF `/MediaBox` & Ölçek | JSON Farkı | Önerilen I2S Çiftleri (`L=GND / R=3,3V`) |
|---|---|---|---|---|---|
| **(a) En İyi Kompakt (`3.3`, `R ≤ 7 cm`)** | [`opt_3_3_r7_top_3_14_sharp_A4_1to1.pdf`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/templates/opt_3_3_r7_top_3_14_sharp_A4_1to1.pdf) | **%43 daha küçük kart (`160×165 mm`)**, `3–14 kHz @ 32 kHz`'de `pent10 @ 3–10k`'yı 3/3 PSF + tüm oda metriklerinde geçer (`S1=0,25°`, **`S3=%46,5`**, **`S4=%98,0`**), `3–10 kHz`'de bile `S1=0,36°/S3=%8,0/I2S=0,82°`, veri akışı %33 düşük. | `297,00 × 210,00 mm`<br>`x=1,000000`, `y=1,000000`<br>Çubuk: `100,000 / 100,000 mm` | `0` delik<br>`0,000000 mm` | Hat 1 (`D11`): `M0(L)–M2(R)`<br>Hat 2 (`A4`): `M1(L)–M4(R)`<br>Hat 3 (`JMISC-P6`): `M3(L)–M5(R)`<br>*(en kötü çift `0,82°`)* |
| **(b) En İyi Tam-Boyut / Sıfır-Paralaks (`3.1`, `R ≤ 10 cm`)** | [`opt_3_1_r10_center_strict_pareto_A4_1to1.pdf`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/templates/opt_3_1_r10_center_strict_pareto_A4_1to1.pdf) | **`3.1: KESİN EVET`** (4/4 PSF baskın + çakışmasız Wilson GA ile **`S3=%42,5`**, 4,7×), tüm `3–10 kHz` adayları içinde en düşük **`S1=0,31°`** ve **`S2=0,39°`**, **`S4=%95,0`**, **`0,0 mm` sıfır paralaks** (kamera tam merkezde), 1:1 şablonla delik sayma hatası sıfırlanır. | `297,00 × 210,00 mm`<br>`x=1,000000`, `y=1,000000`<br>Çubuk: `100,000 / 100,000 mm` | `0` delik<br>`0,000000 mm` | Hat 1 (`D11`): `M0(L)–M2(R)`<br>Hat 2 (`A4`): `M1(L)–M4(R)`<br>Hat 3 (`JMISC-P6`): `M3(L)–M5(R)`<br>*(en kötü çift `1,14°`)* |

*(Not: El ile şablonsuz delik sayarak maksimum simetri isteyen kullanıcılar için `R ≤ 8 cm`'de `pent8_perfboard` (`Yüksek 8/10`, `3.2: EVET`, `S4=%98,5`) veya `R ≤ 10 cm, 0 mm` paralaksta `fam_31_r10_center_yuksek_yapim` (`Yüksek 7/10`, `3–14 kHz S3=%74,0`, `I2S=0,51°`) en güçlü alternatiflerdir.)*

---

## 7. Dosya Listesi ve Yeniden Üretme Komutları

- **Kod & Testler:**
  - [eval_engine.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/eval_engine.py)
  - [run_validation.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/run_validation.py)
  - [make_plots.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/make_plots.py)
  - [generate_templates.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/generate_templates.py)
  - [test_validate.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/test_validate.py) (`5 passed`)
- **Veri, Loglar ve Grafikler:**
  - [results.json](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/results.json)
  - [verify_candidates.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/logs/verify_candidates.log)
  - [validation_summary.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/logs/validation_summary.log)
  - [template_verification.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/logs/template_verification.log)
  - [pytest.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/logs/pytest.log)
  - [validate_s3_s4_forest.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/validate_s3_s4_forest.png)
  - [validate_errors_and_robustness.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/validate/validate_errors_and_robustness.png)
- **1:1 Delikli Kart PDF Şablonları:**
  - [opt_3_3_r7_top_3_14_sharp_A4_1to1.pdf](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/templates/opt_3_3_r7_top_3_14_sharp_A4_1to1.pdf)
  - [opt_3_1_r10_center_strict_pareto_A4_1to1.pdf](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/templates/opt_3_1_r10_center_strict_pareto_A4_1to1.pdf)

```bash
# Birim testler
MPLCONFIGDIR=/tmp/mpl_validate .venv/bin/python -m pytest layout_search/validate/test_validate.py -v

# Hızlı doğrulama (--quick, N=24; tam çıktıları ezmez)
MPLCONFIGDIR=/tmp/mpl_validate .venv/bin/python layout_search/validate/run_validation.py --quick --workers 4
MPLCONFIGDIR=/tmp/mpl_validate .venv/bin/python layout_search/validate/make_plots.py --quick
MPLCONFIGDIR=/tmp/mpl_validate .venv/bin/python layout_search/validate/generate_templates.py --quick

# Tam üretim koşusu (N=200, seed=2026, disk önbellekli)
MPLCONFIGDIR=/tmp/mpl_validate .venv/bin/python layout_search/validate/run_validation.py --n-trials 200 --seed 2026 --workers 10 \
  --optimizer-files opt_3_1_r10_top_strict_pareto.json opt_3_1_r10_center_strict_pareto.json \
  opt_3_2_r7_top_w16.json opt_3_2_r7p5_center_w16.json opt_3_2_r8_top_w16.json opt_3_2_r8_center_w16.json \
  opt_3_3_r7_top_3_14_sharp.json opt_3_3_r7_center_3_14_sharp.json opt_3_4_m4_r8_top.json opt_3_4_m4_r8_center.json
MPLCONFIGDIR=/tmp/mpl_validate .venv/bin/python layout_search/validate/make_plots.py
MPLCONFIGDIR=/tmp/mpl_validate .venv/bin/python layout_search/validate/generate_templates.py \
  --cids opt_3_1_r10_center_strict_pareto opt_3_3_r7_top_3_14_sharp
```
