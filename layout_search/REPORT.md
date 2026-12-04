# Kompakt dizi araştırması — Swarm Raporu

## Meta

- **Tarih / Süre:** 2026-11-24 – 2026-11-25 — Oturum 1 `18:47–19:47 +03:00` (~60 dk); 429 sonrası Oturum 2 `00:00–01:48` + son tur `20:55–21:02 +03:00`
- **Kök / Ortam:** `/home/sierra/Desktop/Codes/Robotistan/dsp` (repo salt-okunur); `Antigravity Swarm (sürüm ortamda doğrulanamadı)`; Python `3.14.10`, NumPy `2.5.5`, SciPy `1.18.1`, pyroomacoustics `0.10.1`, pytest `9.2.0`
- **Modeller:** `coordinator`: `Gemini 4 Carbon (High)` → `Claude Opus 5.5 (High)` → `Gemini 4 Neon (XHigh)`; `harness, families, optimizer, algo, validate, monitor`: `Gemini 4 Neon (High)` *(429 düşüşleri dahil)*; `report-2`: `Gemini 4 Neon (High)` → geçici `Claude Sonnet 5.5 (High)` → `Gemini 4 Neon (High)`; `verifier-2`: **`Gemini 4 Carbon (High)` → geçici `Claude Opus 5.5 (High)` → `Gemini 4 Carbon (High)`** *(farklı üst model)*

---

## 0. Yönetici özeti

1. **Önerimiz değişmeli mi? EVET (6-mik'te amaca göre; 4-mik yedekte HAYIR):** `pent10_perfboard` (`188×180 mm` açıklık / `218×210 mm` kart, `3–10 kHz`: `S1=0,42°`, `S3=%9,0`, `S4=%94,0`) yerine: (i) 20 cm'de 1:1 şablonla **`opt_3_1_r10_center_strict_pareto`** (`0 mm` paralaks, 4/4 PSF, **`S3=%42,5` [4,7×]**, `S1=0,31°`) veya maks. ayrım için **`opt_3_1_r10_top_strict_pareto`** (**`S3=%51,5` [5,7×]**); (ii) **%43 küçük kartta (`160×165 mm`)** `3–14 kHz @ 32 kHz` ile **`opt_3_3_r7_top_3_14_sharp`** (**`S3=%46,5` [5,2×]**, `S4=%98,0`, `S1=0,25°`) veya `0 mm` paralaks için `fam_33_r7_center_3_14khz` (`S4=%100`); (iii) aynı `3–10 kHz`'de kolay/kompakt `R≤8 cm` için **`pent8_perfboard`** (Y8, `S4=%98,5`); (iv) canlı yazılımda **`DL-MVDR fast (δ=0,1)`** + çoklu kaynakta **`CLEAN-SC (φ=0,5, K=5)`** seçilmelidir. **4-mik yedekte `tri8_perfboard` korunmalıdır.**
2. **Parseval tavanı (`3.1: BULUNDU`):** Gerçek ölçekte ($1/M = 1/6 = -7{,}78\text{ dB}$; `pent10` `−6,04 dB`, yarıküre `ort+1σ = −6,78 dB`) `w≤16°` altında **`≥1,0 dB` PSL kazancı fiziksel olarak imkânsızdır** (tavan `−6,79 dB`); ancak 2 `@optimizer` adayı 4/4 PSF + çakışmasız `S3` GA ile geçti.
3. **En küçük `3–10 kHz` yarıçap `R=8,0 cm` (`3.2: BULUNDU`):** `R=6,0/6,5 cm` `w≤16°` imkânsız (`17,77°/16,69°`); `R=7,0/7,5 cm` `S4<%89,8` elendi (`%82,5/%88,5`). `pent8_perfboard` (`%98,5`) ve `opt_3_2_r8_top_w16` (`%91,0`) geçti.
4. **Kompakt + yüksek bant (`3.3: BULUNDU`):** INMP441 `−3 dB` üst kesimi `15 kHz` → `3–14 kHz @ 32 kHz` ek donanımsız çalışır, veriyi **`%33` azaltır** (`4,608→3,072 Mbit/s`); 4/4 `R≤7 cm` adayı `pent10 @ 3–10k`'yı geçti, `opt_3_3_r7_top_3_14_sharp` aynı `3–14k`'da da denktir (`p≥0,085`).
5. **4-mik yedek (`3.4: BULUNAMADI`):** PSF'de `tri8_perfboard`'u geçen 3 aday yankılı `S4`'te geriledi (`%27,0–%53,5` vs `%64,5`, `p≤0,0054`) → `tri8_perfboard` korunmalı.
6. **Canlı yazılım (`@algo`):** `STFT-PHAT` üstünde `DL-MVDR fast (δ=0,1)` (`6,2–7,4 ms` UNO Q `(tahmin)`, `986,5 KB`) `S4=%95,5–%100` ve en iyi `S1/S2/S5` verir; `CLEAN-SC (φ=0,5, K=5)` (`27,4–29,6 ms` `(tahmin)`) `S3`'ü `%75,0–%96,5` ayırır. `FB` `S3`'ü çözemez (`%0–%1,5`); `DL-DAS` etkisiz (`%0`).
7. **Antipodal I2S kablolama hatayı 2×–5,5× düşürür:** 1-örnek (`20,83 µs`) gecikmede komşu `2,75–4,13°`, karşılıklı `0,51–1,14°` verir (`fam_31_r10_center_yuksek_yapim`: `0,51°` vs `2,82°`).
8. **`min_spacing` (`15–22 mm`) optimumda inaktif:** 22 optimal adayda `d_min=33,9–73,8 mm`; `18–22 mm` sıfır kayıp verir. Delik yerel araması (`{-2..+2}²`) ortalama `+0,16..+0,89 dB` kazanır.
9. **Teslimatlar:** 2× 1:1 A4 PDF (`layout_search/templates/`), 8× `acam` JSON (`layout_search/configs/`) ve 21 adaylı `layout_search/candidates.json` doğrulandı.

---

## 1. Ölçek ve yöntem notları

Tüm fazlar ortak `layout_search/harness/` çatısında koşuldu (`pytest` **`19 passed in 4.95s`**, `harness/logs/pytest.log`):
- **Gerçek (`true_db`) vs Eski (`legacy_db`):** `remove_diag=True` $1/M$ tabanını çıkarıp hücrelerin `%71,5`'ini sıfırlar (`pent10_continuous`: `−6,12 → −10,30 dB`). Karar ölçütü **`true_db` (`remove_diag=False`)**'dir. Tur 1 `32×24` uyumu (`validation_psf_pent10.log`): `genislik=13,4051°` (`+0,0001°`), `yan_lob=−10,3046 dB` (`+0,0004`), `yan_lob_ort=−10,8695 dB` (`−0,0005`), `sizinti=−8,3900 dB` (`−0,00003`) — tümü `±0,0005`; `3–10k` gerçek `psl_worst_true_db = −6,1198 dB`.
- **STFT-PHAT vs CSM-PHAT (`validation_stft_vs_csm_phat.log`):** `STFT-PHAT` garantili PSD verir (`0/−6 dB`: `min_eig=+2,39e-4 / +2,24e-4` vs `CSM-PHAT −1,998 / −1,746`), `−6 dB` tepe oranını `0,122→0,232` iyileştirir ve `4–5 kHz` kısmi bantta (`n=60`, SNR 20 dB) hatayı **3,33×** (`1,461°→0,439°`) azaltır.
- **2,54 mm Altın Kural & Referans:** Her aday `PITCH_M=0,00254 m` deliklerine (`snap_to_grid_within_radius`) oturtulur ve metrikler `holes_to_pos(holes_col_row)` üzerinden yeniden hesaplanır (`verify_candidate_json`). Diskte `geometry_pent10_perfboard.json` olmadığından `pent10_perfboard` (`[(0,0),(0,39),(-37,12),(-22,-32),(22,-32),(37,12)]`, `187,96×180,34 mm`, kart `218×210 mm`, `r_max=99,06 mm`) standart referans tanımlandı (saf `round` `(±23,-32)` `100,097 mm` ihlal eder).
- **Kısıtlar, Simetri & `min_spacing`:** Kamera `30×30 mm`, INMP441 yarıçapı `7 mm` (`top`: `cy≥15, r≤40 mm`; `center`: `(0,0)` `0 mm`). `60°×45°` FOV'da `90°` döndürme eşdeğer değildir (`opt_3_1_r10_center_strict_pareto`: `−6,122` vs `−5,830 dB`, `+0,292 dB`). `15→18 mm` geçişi `@families`'de `%2,1–%4,5` aday eler; `@optimizer` 22 optimal adayda `d_min=33,9–73,8 mm` (`@families` 12'de `43,1–98,6 mm`) olduğundan `d_min=18–22 mm` optimumda **inaktiftir**.
- **Fizik & İstatistik:** $\theta \propto \lambda/D$, Parseval tabanı $1/M$ ($M=6: -7{,}78\text{ dB}$, $M=4: -6{,}02\text{ dB}$). Aynı-bant (`N=200, seed=2026, 6×5×3 m, RT60=0,4 s`) kıyaslarında eşleştirilmiş McNemar + bootstrap %95 GA; çapraz-bantta (`3200` vs `4800` RNG) bağımsız Fisher + bootstrap %95 GA kullanıldı. `yapim_kolayligi` (`0–10`: simetri 3 + hizalama 3 + halka 2 + I2S 2) deterministiktir. 7. arka mik (`z=−30 mm`) `+1,39..+1,40 dB` FBR verse de `top` ön PSL'yi `0,5–0,6 dB` bozar (`sweep_report.log`) → sünger üstün.

---

## 2. Boyut–performans Pareto cepheleri (R = 6–10 cm, iki bant)

`@families` (**28.716** aday, **27.989** benzersiz `48×36` PSF, 7 aile, `570,3 s`) ve `@optimizer` (CMA-ES + DE + SA, algoritma başı 16 rastgele + 6 referans tohum, `{-2..+2}²` tam sayı delik yerel araması) iki banttaki Pareto sınırlarını çıkardı. CMA-ES en tutarlı medyana, DE/SA uç noktalara ulaştı; `{-2..+2}²` yerel arama oturtma kaybını (`+0,01..+0,14 dB`) aşarak ortalama **`+0,16..+0,89 dB`** ek yan-lob kazancı sağladı.

| `R` | Mod | `@families` 3–10k (`w`/`pslT`(`pslL`)/`leakT`) | `@optimizer` 3–10k `min_w` · `w≤16°` (`w`/`pslT`(`pslL`)/`leakT`) | `@families` 3–14k | `@optimizer` 3–14k (`w`/`pslT`(`pslL`)/`leakT`) |
|---:|---|---|---|---|---|
| **10** | `top` | `pent10`: 12,71°/−6,04(−10,07)/−5,43 | 11,84° · **12,65°/−6,21(−10,61)/−5,85** *(tav −6,77)* | 9,68°/−5,63 | 9,67°/−5,82/−5,41 *(3.1 strict)* |
| **10** | `ctr` | `2b`: 12,00°/−5,83(−9,44)/−5,37; `5c` Y7: 12,64°/−5,70 | 11,94° · **12,53°/−6,12(−10,31)/−5,74** *(tav −6,79)* | `5c`: **9,61°/−6,09** | 9,77°/−5,90/−5,76 *(3.1 strict)* |
| **9** | `top/ctr` | `pent9`: 13,96°/−6,02(−10,00)/−5,47 | 13,18°/13,08° · 14,91°/−6,24 · 14,46°/−6,33 | 10,95°/−5,68 | — |
| **8** | `top` | `pent8` Y8: 15,50°/−6,05(−10,10)/−5,50; `5b`: 16,19°/−6,14 | 14,21° · **15,64°/−6,23(−10,65)/−6,21** | `5b`: 12,82°/−6,34 | 12,27°/−6,29/−6,29 |
| **8** | `ctr` | `2b`: 14,86°/−5,81(−9,38)/−5,68 | 14,18° · 15,64°/−6,21(−10,61)/−5,88 | `2b`: 11,63°/−5,84 | 12,31°/−5,84/−5,64 |
| **7,5** | `top/ctr` | — *(ara yarıçap @optimizer)* | 15,05°/14,94° · 15,79°/−6,07 · **15,89°/−6,29(−10,87)** | — | 12,42°/−5,96 · 12,41°/−6,07 |
| **7** | `top` | `5c` O6: 17,15°/−5,71(−9,14)/−5,59 | **15,80°** · 15,98°/−5,98(−9,88)/−5,41 | `5c`: 13,66°/−6,15 | **12,64°/−6,13(−10,32)/−5,61**; *PSL* 14,00°/−6,51 |
| **7** | `ctr` | `2b`: 16,50°/−5,90(−9,66)/−5,51 | **15,81°** · 15,95°/−5,93(−9,73)/−5,33 | `2b`: **13,18°/−6,15** | **12,70°/−6,10(−10,24)/−5,68**; *PSL* 14,31°/−6,63 |
| **6,5** | `top/ctr` | — | **16,69°/16,73°** (`w≤16°` **YOK**; serb −7,50/−7,54) | — | — |
| **6** | `top/ctr` | `pent6` Y8: 19,42°/−6,33(−10,99)/−4,23 | **17,77°/17,82°** (`w≤16°` **YOK**; serb −7,65/−7,15) | 15,78°/−6,48 | `top`: 16,20°/−6,74(−12,68); `ctr`: 15,01°/−6,66 |

Düzenli altıgen (`2a`) en dar hüzmeyi (`11,37°`) ama en kötü PSL'yi (`−3,92 dB`) verir; Golomb halkası (`2b`) `~0,6°` ödünle `~2 dB` kurtarır. Spiraller (`4`) ve `T`/Haç (`5d`) sızıntıyı bozar (`−1,6..−3,5 dB`). `center` (`0 mm` paralaks) `3–10 kHz`'de yalnızca `~0,1–0,2 dB` fark yaratır, `3–14 kHz`'de `top` referanslarını geçer. **Grafikler:** `layout_search/families/pareto_r6_r10_{3_10,3_14}.png`, `layout_search/optimizer/pareto_band_{3_10,3_14}.png`, `layout_search/optimizer/convergence_algorithms.png`.

---

## 3. Başarı tanımlarına göre sonuçlar

### 3.1 Aynı boyutta daha iyi (`R ≤ 10 cm`, `3–10 kHz`) — **`BULUNDU`**

İki `@optimizer` adayı `pent10_perfboard`'u (`12,71°/−6,04/−5,43 dB`, `S1=0,42°`, `S3=%9,0 [%5,8–%13,8]`, `S4=%94,0`) 4/4 PSF + çakışmasız Wilson %95 GA + McNemar ile geçti:
- **`opt_3_1_r10_top_strict_pareto`** (`193×200 mm`, `top 15 mm`): `12,65°/−6,21 (−10,61)/−5,85 dB`, `S1=0,34° (−0,08°*)`, `S2=0,46° (−0,12°*)`, **`S3=%51,5 [%44,6–%58,3]`** (`+42,5p*, p<10⁻¹⁷`, **5,7×**), `S4=%96,5` (denk, `p=0,332`). `tur1_pareto_perfboard`'u da aşar.
- **`opt_3_1_r10_center_strict_pareto`** (`198×200 mm`, **`0 mm` paralaks**): `12,53°/−6,12 (−10,31)/−5,74 dB`, en düşük **`S1=0,31°`** (`−0,12°*`) ve **`S2=0,39°`** (`−0,19°*`), **`S3=%42,5 [%35,9–%49,4]`** (`+33,5p*, p<10⁻¹⁴`, **4,7×**), `S4=%95,0` (`p=0,804`).
- **Tavan şerhi:** Parseval tabanı `1/6 = −7,78 dB` (`pent10` yarıküre `ort+1σ = −6,78 dB`) nedeniyle kamera kısıtsız (`none`) sondaj dahil `w≤12,7°` tavanı `−6,21..−6,23 dB`, `w≤16°` tavanı `−6,79 dB` → **`≥1,0 dB` gerçek PSL kazancı (`≤−7,04 dB`) fiziksel olarak imkânsızdır**. `tur1_pareto_perfboard` eşleştirilmiş `S3` `+6,0p*` (`p=0,0428`) olsa da Wilson GA çakıştı; `fam_31_r10_center_yuksek_yapim` (Y7, `0 mm`) `3–10k`'da elense de `I2S=0,51°` ve `3–14k`'da `S1=0,19°`, `S3=%74,0` (`+18,5p*` vs `pent10@3–14k`, `p=0,0002`), `S4=%98,0` verir.

### 3.2 Daha kompakt, kabul edilebilir (`R ≤ 8 cm`, `3–10 kHz`) — **`BULUNDU`**

Kriterler: `w≤16,0°`, `S1≤1,0°`, `S4≥%89,8` (`pent10` Wilson alt sınırı). **En küçük geçerli yarıçap `R=8,0 cm`:** `R=6,0/6,5 cm` `w≤16°` imkânsız (`17,77°/16,69°`); `R=7,0 cm` (`opt_3_2_r7_top_w16`: `S4=%82,5`, `−11,5p* p=0,0006`) ve `R=7,5 cm` (`opt_3_2_r7p5_center_w16`: `S4=%88,5 < %89,8`, McN `p=0,052`) elendi. **`R=8,0 cm` kazananları:** **`pent8_perfboard`** (`182×172 mm`, Y8, `w=15,50°`, `S1=0,63°`, **`S4=%98,5`** [`+4,5p* p=0,0225`], `S3=%0,0`) ve **`opt_3_2_r8_top_w16`** (`177×154 mm`, O4, `15,64°/−6,23/−6,21 dB`, `S1=0,58°`, `S3=%7,5` [`p=0,711`], `S4=%91,0` [`p=0,345`], `I2S=0,87°`).

### 3.3 Kompakt + yüksek bant (`R ≤ 7 cm`, `3–14 kHz @ 32 kHz`) — **`BULUNDU`**

`research/hw-uno-q/findings.md` (`DS-INMP441`): INMP441 `−3 dB` üst kesimi **`15 kHz`**, `f_s=7,8125–50 kHz` (`32 kHz`'de `f_SCK=2,048 MHz`) → ek donanımsız çalışır, ham veriyi **`%33` düşürür** (`4,608→3,072 Mbit/s` @ 16-bit). **Bant şerhi:** `3.3` onayı çapraz-bant içindir; aynı `3–14 kHz` bandında `pent10` de `S3=%55,5/S4=%94,5`'e yükselir. **4/4 aday geçti:**
- **`opt_3_3_r7_top_3_14_sharp`** (`160×165 mm`, **%43 küçük alan**, O4, `15 mm`): `12,64°/−6,13(−10,32)/−5,61 dB`, `S1=0,25°`, **`S3=%46,5 [%39,7–%53,4]`** (`+37,5p*, p<10⁻¹⁵`, **5,2×**), `S4=%98,0` (bootstrap `+4,0p [+0,5,+8,0]`, Fisher `p=0,071`). **Aynı `3–14 kHz` bandında bile `pent10`'a denktir** (`ΔS3=−9,0p p=0,085`, `ΔS4=+3,5p p=0,118`); `3–10 kHz`'de dahi `S1=0,36° (−0,06°*)`, `S3=%8,0`, `I2S=0,82°`.
- **`fam_33_r7_center_3_14khz`** (`157×152 mm`, `0 mm`): `13,18°/−6,15 dB`, `S3=%39,0` (`+30,0p*`), **`S4=%100,0 [200/200]`** (`+6,0p* p=0,0004`; aynı bantta da `pent10`'dan `+5,5p* p=0,001` daha iyi).
- **`opt_3_3_r7_center_3_14_sharp`** (`162×157 mm`, `0 mm`): `12,70°/−6,10 dB`, `S3=%30,5*`, `S4=%97,0`; **`fam_33_r7_top_3_14khz`** (`149×152 mm`, O6): `13,66°/−6,15 dB`, `S3=%27,0*`, `S4=%97,0`.

### 3.4 4 mikrofonlu yedek plan (`M = 4`, `R ≤ 8 cm`) — **`BULUNAMADI`**

PSF'de `tri8_perfboard`'u (`16,35°/−3,86/−3,34 dB`, `S4=%64,5 [%57,6–%70,8]`) geçen 3 aday da yankılı `S4`'te geriledi: `fam_34_m4_r8_center_yedek` (`%53,5`, `−11,0p* p=0,0054`), `opt_3_4_m4_r8_center` (`%46,0`, `−18,5p* p=0,0017`), `opt_3_4_m4_r8_top` (`%27,0`, `−37,5p* p<10⁻¹²`). `M=4` Parseval tabanı (`−6,02 dB`) altında **`tri8_perfboard` (Y8) korunmalıdır** (`0 mm` + `S8/I2S` önceliğinde `fam_34` ancak `DL-MVDR fast` ile düşünülebilir).

---

## 4. Algoritmik telafi (`@algo`)

`6×6` PSD-korunmuş `STFT-PHAT` CSM (`remove_diag=False`) üzerinde FB (`ν=2..8`), CLEAN-SC (`φ=0,5/0,8, K=5/10`) ve DL (`δ=0,01..1,0`) `N=200` odada sınandı (`test_algo.py`: `8 passed`, `layout_search/algo/logs/`):
- **PSD şartı:** `CSM-PHAT` `%100` PSD ihlali (`min_eig=−2,69`) ile `DL-MVDR`'yi çökertir (`S1=17,29°`, `S4=%10,0`); `STFT-PHAT` (`min_eig=+0,0122`) ham CSM'den de üstün (`S4 %86,5 vs %75,5`).
- **FB (`ν=2..8`):** `pent7` PSF'yi `17,21°/−6,05→6,67°/−25,62 dB` daraltsa da bu çoğunlukla `ν×` gerilmedir (`DAS^4` `−24,19 dB`, tepe sabit); **`S3`'ü çözemez** (`pent7 %0,0`, `pent8 %1,5`), yalnızca `S4`'ü `%86,5→%97,5–%99,0` artırır.
- **CLEAN-SC (`φ=0,5, K=5`):** `S3`'ü çözer (`3–10k`: `pent7 %77,0`, `pent8 %75,0`, `pent6 %57,5`, `dualring7 %74,0` vs `pent10 DAS %9,0`; `3–14k`: `pent7 %88,0`, `dualring7 %96,5` vs `%55,5`). `φ=0,5, K=5`, `φ=0,8`/`K=10`'dan daha doğru (SNR `0 dB` S3: `%56,0 vs %49,0`) ve `1,8×` hızlı. Ödün: `S5` `0,18°→0,44°` artar, standart sürüm `S4` yan lobunu temizler (`dualring7 %47,0`; `ext-FOV` `%93–%97,5` ama `121–257 ms` `(tahmin)`).
- **DL & `DL-MVDR fast (δ=0,1)`:** Doğrusal `DL-DAS` etkisiz (`%0`). Harmonik **`DL-MVDR fast`** (`gcc_ifft`) tüm kompakt dizilerde **`S4=%95,5–%100`** (`dualring7 %47,5→%95,5`), en iyi `S1/S2/S5` (`pent7 S1: 0,79°→0,58°`, az/el bias `<0,06°`, radyal `−0,69°→−0,52°`, `S2 0 dB %0 >5°`) ve `3–14k`'da `pent8 S3=%68,0` (`pent10 DAS %55,5` üstü) verir. **`−12 dB` sınırı:** `pent7 3–10k` `DAS %14,5`, `DL-MVDR %28,5–%31,5` (`Top-2 %40,0`) — 2× kazanç ama `+12 dB` maskeleme 6 mik ile yenilmez.

| Yöntem (`48×36, nfft=512, 100 ms`) | `pent7` 3–10k | `pent7` 3–14k | `pent8` 3–14k | `dual7` 3–10k | Host 3–10/3–14 | UNO Q 1Ç `(tah)` Bek(Köt) | 10 FPS | RAM (KB) |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| `DAS (gcc_ifft)` | %0,0/%86,5 | %14,5/%96,5 | %36,5/%93,5 | %0,0/%47,5 | 0,38/0,39 ms | 5,5(8,0) / 5,8(8,4) ms | E/E | 986,5 |
| **`DL-MVDR fast (δ=0,1)`** | %3,5/**%99,5** | %50,5/**%100** | **%68,0/%100** | %0,0/**%95,5** | **0,42/0,50 ms** | **6,2(9,1) / 7,4(10,8) ms** | **E/E** | **986,5** |
| `FB ν=4 (fast_csm)` | %0,5/%99,0 | %25,5/%100 | %53,0/%100 | %0,0/%75,0 | 0,62/0,96 ms | 9,2(13,4) / 14,4(21,0) ms | E/E | 986,5 |
| **`CLEAN-SC (φ=0,5, K=5)`** | **%77,0**/%89,0 | **%88,0**/%96,5 | **%87,0**/%93,5 | **%74,0**/%47,0 | **1,83/1,98 ms** | **27,4(40,1) / 29,6(43,4) ms** | **E/E** | 7.062/15.324 |
| `DL-MVDR (δ=0,1, per_bin)` | %3,0/%99,0 | — | — | — | 2,10/5,68 ms | 37,4(58) / 101,8(158) ms | E/H·H | 12.150/28.674 |
| `CLEAN-SC (K=5, ext-FOV)` | %61,0/%91,0 | %89,0/%99,0 | %87,0/%99,0 | %43,5/%93,0 | 6,75/14,27 ms | 121(188) / 257(399) ms | H/H | 13.137/29.661 |

*(Grafikler: `layout_search/algo/algo_{psf_vs_real,s3_s4_compact,single_source_and_stress,heatmaps_s3_s4,cost_unoq}.png`.)*

---

## 5. Finalist karşılaştırma tablosu

21 yerleşim eşleştirilmiş `SceneSuite(n_trials=200, seed=2026)` üzerinde ölçüldü (`STFT-PHAT`, `gcc_ifft L=8`, `48×36`; S1/S2'de `*` = eşleştirilmiş medyan fark GA sıfır dışı; S3/S4'te `*` = hem bootstrap %95 fark GA sıfır dışı hem kesin McNemar/Fisher `p<0,05`; `layout_search/validate/logs/validation_summary.log`, `layout_search/candidates.json`):

### 5.1 Birincil Bant (`3–10 kHz @ 48 kHz`, `N = 200`, `M=6` vs `pent10`, `M=4` vs `tri8`)

| Aday | M/R·Kart·Kam(Par) | Yp | PSF w/pslT/leakT | S1/S2 (°) | S3 `[%95 GA]` (McN) | S4 `[%95 GA]` (McN) | S5 Uz/Od | S8 | z±1/±2 | I2S İyi/Kt | UQ `(tah)` | Hüküm |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`pent10_perfboard`** *(Ref)* | 6/99,1·218×210·top(22) | Y8 | 12,71/−6,04/−5,43 | 0,42/0,58 | %9,0 [5,8–13,8] | %94,0 [89,8–96,5] | 0,24/0,13 | 0,59 | 0,46/0,64 | 1,68/2,84 | 5,7 ms | REF(M6) |
| `tur1_pareto_perfboard` | 6/99,4·215×213·top(19) | O5 | 12,70/−6,17/−5,45 | 0,33*/0,42* | %15,0 [10,7–20,6] (+6p*) | %98,0 [95,0–99,2] (+4p, p=,057) | 0,25/0,11 | 0,47 | 0,39/0,59 | 1,66/2,87 | 5,6 ms | 3.1:H |
| **`pent8_perfboard`** | 6/79,8·182×172·top(22) | Y8 | 15,50/−6,05/−5,50 | 0,63/0,79 | %0,0 [0,0–1,9] (−9p*) | **%98,5** [95,7–99,5] (+4,5p*) | 0,21/0,15 | 0,75 | 0,67/0,89 | 2,08/3,59 | 5,6 ms | **3.2:E** |
| **`tri8_perfboard`** *(Ref M4)* | 4/79,7·167×149·top(22) | Y8 | 16,35/−3,86/−3,34 | 0,78/1,10 | %10,0 [6,6–14,9] | %64,5 [57,6–70,8] | 0,30/0,22 | 2,47 | 0,90/1,15 | 3,46/3,66 | 3,1 ms | REF(M4) |
| `fam_31_r10_center_yuksek_yapim` | 6/99,1·208×203·ctr(0) | Y7 | 12,64/−5,70/−5,69 | 0,33*/0,43* | %12,5 [8,6–17,8] (p=,25) | %93,0 [88,6–95,8] (p=,83) | 0,20/0,12 | 0,48 | 0,38/0,60 | **0,51**/2,82 | 5,6 ms | 3.1:H |
| `fam_31_r10_center_en_iyi` | 6/99,2·215×221·ctr(0) | D3 | **12,00**/−5,83/−5,37 | 0,31*/0,46* | %28,0 [22,2–34,6] (+19p*) | %92,5 [88,0–95,4] (p=,66) | 0,21/0,12 | **0,45** | 0,37/0,58 | 0,64/2,75 | 5,5 ms | 3.1:H |
| `fam_32_r8_top_kompakt` | 6/79,7·167×167·top(22) | O4 | 16,19/−6,14/−6,11 | 0,56/0,71 | %0,0 [0,0–1,9] (−9p*) | %98,0 [95,0–99,2] (p=,08) | 0,61/0,15 | 0,78 | 0,65/0,89 | 2,06/3,90 | 5,6 ms | 3.2:H |
| `fam_32_r8_center_kompakt` | 6/78,9·177×180·ctr(0) | D3 | 14,86/−5,81/−5,68 | 0,43/0,58 | %16,0 [11,6–21,7] (+7p*) | %88,5 [83,3–92,2] (−5,5p, p=,061) | 0,20/0,16 | 0,62 | 0,50/0,78 | 0,82/3,49 | 5,6 ms | 3.2:H |
| `fam_33_r7_top_3_14khz` | 6/69,4·149×152·top(15) | O6 | 17,15/−5,71/−5,59 | 0,54/0,68 | %1,0 [0,3–3,6] (−8p*) | %88,5 [83,3–92,2] (p=,07) | 0,17/0,15 | 0,70 | 0,67/0,93 | 0,82/4,08 | 5,6 ms | **3.3:E** |
| `fam_33_r7_center_3_14khz` | 6/69,9·157×152·ctr(0) | D2 | 16,50/−5,90/−5,51 | 0,76/1,03 | %3,0 [1,4–6,4] (−6p*) | %94,5 [90,4–96,9] (p=1,0) | 0,21/0,17 | 0,90 | 0,84/1,03 | 1,26/3,95 | 5,6 ms | **3.3:E** |
| `fam_34_m4_r8_center_yedek` | 4/79,8·170×187·ctr(0) | O4 | 14,84/−3,75/−3,69 | 0,49*/0,66* | %14,0 [9,9–19,5] (p=,27) | %53,5 [46,6–60,3] (−11p*) | 0,22/0,17 | 1,10 | 0,54/0,87 | 1,44/4,10 | 3,1 ms | 3.4:H |
| **`opt_3_1_r10_top_strict_pareto`** | 6/98,6·193×200·top(15) | D3 | 12,65/−6,21/−5,85 | 0,34*/0,46* | **%51,5** [44,6–58,3] (+42,5p*) | %96,5 [93,0–98,3] (p=,33) | 0,56/0,13 | 0,51 | 0,43/0,58 | 0,84/2,96 | 5,5 ms | **3.1:E** |
| **`opt_3_1_r10_center_strict_pareto`** | 6/99,6·198×200·ctr(0) | D2 | 12,53/−6,12/−5,74 | **0,31*/0,39*** | **%42,5** [35,9–49,4] (+33,5p*) | %95,0 [91,0–97,3] (p=,80) | 0,42/0,17 | 0,61 | 0,38/0,59 | 1,14/3,18 | 5,5 ms | **3.1:E** |
| `opt_3_2_r7_top_w16` | 6/69,7·147×165·top(15) | D2 | 15,98/−5,98/−5,41 | 0,48/0,60 | %19,0 [14,2–25,0] (+10p*) | %82,5 [76,6–87,1] (−11,5p*) | 0,17/0,14 | 0,58 | 0,52/0,72 | 1,03/4,13 | 5,5 ms | 3.2:H |
| `opt_3_2_r7p5_center_w16` | 6/74,7·177×167·ctr(0) | O4 | 15,89/**−6,29**/−5,74 | 0,47/0,62 | %9,5 [6,2–14,4] (p=1,0) | %88,5 [83,3–92,2] (−5,5p, p=,052) | 0,30/0,16 | 0,68 | 0,51/0,75 | 1,14/4,04 | 5,6 ms | 3.2:H |
| **`opt_3_2_r8_top_w16`** | 6/79,7·177×154·top(15) | O4 | 15,64/−6,23/**−6,21** | 0,58/0,76 | %7,5 [4,6–12,0] (p=,71) | %91,0 [86,2–94,2] (p=,34) | 0,38/0,14 | 0,84 | 0,61/0,83 | 0,87/3,84 | 5,6 ms | **3.2:E** |
| `opt_3_2_r8_center_w16` | 6/77,7·167×177·ctr(0) | D1 | 15,64/−6,21/−5,88 | 0,41/0,57 | %13,5 [9,4–18,9] (p=,22) | %87,5 [82,2–91,4] (−6,5p*) | 0,34/0,17 | 0,67 | 0,49/0,75 | 1,31/3,86 | 5,6 ms | 3.2:H |
| **`opt_3_3_r7_top_3_14_sharp`** | 6/69,9·160×165·top(15) | O4 | 16,19/−5,70/−5,70 | 0,36*/0,53 | %8,0 [5,0–12,6] (p=,86) | %89,5 [84,5–93,0] (p=,14) | 0,18/0,16 | 0,47 | 0,47/0,73 | 0,82/3,83 | 5,5 ms | **3.3:E** |
| `opt_3_3_r7_center_3_14_sharp` | 6/69,9·162×157·ctr(0) | D2 | 16,11/−5,81/−5,68 | 0,70/0,84 | %3,0 [1,4–6,4] (−6p*) | %88,5 [83,3–92,2] (p=,07) | 0,21/0,16 | 0,92 | 0,73/0,93 | 1,06/4,00 | 5,6 ms | **3.3:E** |
| `opt_3_4_m4_r8_top` | 4/79,8·185×124·top(15) | O4 | 15,84/−3,98/−3,75 | 0,55*/0,74* | %4,0 [2,0–7,7] (−6p*) | %27,0 [21,3–33,5] (−37,5p*) | 0,69/0,19 | 1,48 | 0,71/1,06 | 1,72/5,43 | 3,1 ms | 3.4:H |
| `opt_3_4_m4_r8_center` | 4/79,4·165×137·ctr(0) | D3 | 16,17/−3,96/−3,73 | 0,82/1,04 | %4,5 [2,4–8,3] (−5,5p, p=,061) | %46,0 [39,2–52,9] (−18,5p*) | 0,71/0,19 | 3,17 | 0,91/1,18 | 1,87/4,67 | 3,1 ms | 3.4:H |

*Maliyet (`gcc_ifft L=8`, `1T`):* 6-mik host `0,38–0,39 ms` (`986,5 KB`), UNO Q 1Ç `(tahmin)` `3,8 / 5,5–5,7 / 8,0–8,3 ms` (`17,1–42,0 FPS`); 4-mik host `0,21–0,22 ms` (`394,6 KB`), UNO Q `2,1 / 3,1 / 4,5 ms`.

### 5.2 Yüksek Bant (`3–14 kHz @ 32 kHz`, `N = 200`)

| Aday `@ 3–14 kHz (32 kHz)` | PSF w/pslT | S1/S2 (°) | S3 `[%95 GA]` | S4 `[%95 GA]` | vs `pent10@3–10k` (ΔS3 / ΔS4) | vs `pent10@3–14k` (ΔS3 / ΔS4) | `3.3` |
|---|---:|---:|---:|---:|---:|---:|---|
| `pent10_perfboard` *(Ref)* | 9,68/−5,63 | 0,23/0,32 | %55,5 [48,6–62,2] | %94,5 [90,4–96,9] | +46,5p* / +0,5p | REF (`3–14k`) | — |
| **`fam_31_r10_center_yuksek_yapim`** | **9,61/−6,09** | **0,19/0,30** | **%74,0** [67,5–79,6] | **%98,0** [95,0–99,2] | **+65,0p*** / +4,0p (p=,071) | **+18,5p* (p=,0002)** / +3,5p | *(R10)* |
| `fam_33_r7_top_3_14khz` | 13,66/−6,15 | 0,29/0,41 | %27,0 [21,3–33,5] | %97,0 [93,6–98,6] | +18,0p* / +3,0p | −28,5p* / +2,5p | **EVET** |
| **`fam_33_r7_center_3_14khz`** | 13,18/−6,15 | 0,38/0,55 | %39,0 [32,5–45,9] | **%100,0** [98,1–100] | **+30,0p*** / **+6,0p* (p=,0004)** | −16,5p* / **+5,5p* (p=,001)** | **EVET** |
| **`opt_3_3_r7_top_3_14_sharp`** | **12,64/−6,13** | **0,25/0,37** | **%46,5** [39,7–53,4] | **%98,0** [95,0–99,2] | **+37,5p*** / +4,0p (p=,071) | −9,0p (p=,085) / +3,5p (p=,118) | **EVET** |
| `opt_3_3_r7_center_3_14_sharp` | 12,70/−6,10 | 0,36/0,52 | %30,5 [24,5–37,2] | %97,0 [93,6–98,6] | +21,5p* / +3,0p | −25,0p* / +2,5p | **EVET** |

*(Grafikler: `layout_search/validate/validate_{s3_s4_forest,errors_and_robustness}.png`.)*

---

## 6. Önerilen yerleşim(ler)

8 config (`layout_search/configs/*.json`) `acam.geometry.from_json()` + `verify_candidate_json` ile `≤1,39×10⁻¹⁷ m` ve `0,00` metrik farkıyla doğrulandı (`layout_search/report/logs/build_check.log`). I2S çiftleri antipodal en iyi bölmelerdir (UNO Q: Hat 1 `D11/SAI2_SD_A`, Hat 2 `A4/SAI1_SD_A`, Hat 3 `JMISC-P6/PE3=SAI1_SD_B`; çiftte ilk mik `L=GND`, ikinci `R=3,3V`).

| Rol & Config (`layout_search/configs/`) | Kart / Cam (mm) | Delikler `(col,row)` → Konumlar `(x; y) mm` | Antipodal I2S (1-örn.) |
|---|---|---|---|
| **Birincil `3.1` (0 mm):** `opt_3_1_r10_center_strict_pareto`<br>`geometry_opt_r10_center_pareto.json` · PDF: `templates/opt_3_1_r10_center_strict_pareto_A4_1to1.pdf` | `198×200`<br>`(0, 0)` | `(13,29)→(33,02; 73,66)`, `(-10,36)→(-25,40; 91,44)`, `(-29,-22)→(-73,66; -55,88)`, `(-29,25)→(-73,66; 63,50)`, `(24,-31)→(60,96; -78,74)`, `(37,-4)→(93,98; -10,16)` | `[[0,2],[1,4],[3,5]]`<br>(`1,14°`) |
| **Maks. S3 `3.1`:** `opt_3_1_r10_top_strict_pareto`<br>`geometry_opt_r10_top_pareto.json` | `193×200`<br>`(0, 15)` | `(31,-22)→(78,74; -55,88)`, `(-16,34)→(-40,64; 86,36)`, `(-12,-33)→(-30,48; -83,82)`, `(17,28)→(43,18; 71,12)`, `(32,3)→(81,28; 7,62)`, `(-32,-22)→(-81,28; -55,88)` | `[[0,1],[2,3],[4,5]]`<br>(`0,84°`) |
| **Birincil Kompakt `3.3` (%43 küçük):** `opt_3_3_r7_top_3_14_sharp`<br>`geometry_opt_r7_top_3_14.json` · PDF: `templates/opt_3_3_r7_top_3_14_sharp_A4_1to1.pdf` | `160×165`<br>`(0, 15)` | `(-9,-26)→(-22,86; -66,04)`, `(-24,-12)→(-60,96; -30,48)`, `(3,27)→(7,62; 68,58)`, `(-24,12)→(-60,96; 30,48)`, `(27,-2)→(68,58; -5,08)`, `(18,-20)→(45,72; -50,80)` | `[[0,2],[1,4],[3,5]]`<br>(`0,82°`) |
| **0 mm Kompakt `3.3` (`S4=%100`):** `fam_33_r7_center_3_14khz`<br>`geometry_fam_r7_center_3_14.json` | `157×152`<br>`(0, 0)` | `(-24,7)→(-60,96; 17,78)`, `(-18,-20)→(-45,72; -50,80)`, `(-8,26)→(-20,32; 66,04)`, `(13,-22)→(33,02; -55,88)`, `(14,21)→(35,56; 53,34)`, `(26,9)→(66,04; 22,86)` | `[[0,5],[1,4],[2,3]]`<br>(`1,26°`) |
| **Kolay Kompakt `3.2` (Y8):** `pent8_perfboard`<br>`geometry_pent8_perfboard.json` | `182×172`<br>`(0, 22)` | `(-30,9)→(-76,20; 22,86)`, `(-19,-25)→(-48,26; -63,50)`, `(0,0)→(0; 0)`, `(0,31)→(0; 78,74)`, `(19,-25)→(48,26; -63,50)`, `(30,9)→(76,20; 22,86)` | `[[0,4],[1,3],[2,5]]`<br>(`2,08°`) |
| **Kolay 0 mm (Y7, 3–14k S3 %74):** `fam_31_r10_center_yuksek_yapim`<br>`geometry_fam_r10_center_yuksek_yapim.json` | `208×203`<br>`(0, 0)` | `(-31,-4)→(-78,74; -10,16)`, `(-19,-34)→(-48,26; -86,36)`, `(-19,34)→(-48,26; 86,36)`, `(12,29)→(30,48; 73,66)`, `(19,-25)→(48,26; -63,50)`, `(39,0)→(99,06; 0)` | `[[0,5],[1,3],[2,4]]`<br>(**`0,51°`**) |
| **Ref 6-mik (`188×180` açıklık):** `pent10_perfboard`<br>`geometry_pent10_perfboard.json` | `218×210`<br>`(0, 22)` | `(0,0)→(0; 0)`, `(0,39)→(0; 99,06)`, `(-37,12)→(-93,98; 30,48)`, `(-22,-32)→(-55,88; -81,28)`, `(22,-32)→(55,88; -81,28)`, `(37,12)→(93,98; 30,48)` | `[[0,4],[1,3],[2,5]]`<br>(`1,68°`) |
| **4-Mik Yedek (Y8):** `tri8_perfboard`<br>`geometry_tri8_perfboard.json` | `167×149`<br>`(0, 22)` | `(0,0)→(0; 0)`, `(0,31)→(0; 78,74)`, `(-27,-16)→(-68,58; -40,64)`, `(27,-16)→(68,58; -40,64)` | `[[0,1],[2,3]]`<br>(`3,46°`) |

---

## 7. Çelişkiler ve açık sorular

1. **`pent10` S3 `%9,0` vs Tur 1 `%26,0/%11,5`:** Tur 1 `%26,0` yatay azimut + `CSM-PHAT` + `remove_diag=True`, `%11,5` 3B `12–20°` + `CSM-PHAT` idi. Tur 2'de `STFT-PHAT + remove_diag=False`, delikli kart, `±1 dB`/`1 mm` gürültü ve 2 yerel tepe (`≤5°`) ile `%9,0 [%5,8–%13,8]` (Tur 1 `%11,5` ile GA içi uyumlu) çıktı.
2. **`psf.py` `lmt.any()==False → -60 dB`:** `harness/psf.py:303–306`'da çökmüş (`w>22°`) dizilerde yapay `−60 dB` döner; `@families`/`@optimizer` `0` dejenere garantiledi, gelecek sürümde `0,0 dB` ceza dönmelidir.
3. **PSF vs Oda:** `M=4`'te PSF kazananları `S4`'te `tri8_perfboard`'un (`%64,5`) gerisine düştü (`%27,0–%53,5`); `M=6`'da `0,08–0,17 dB` PSF farkı veren merkezsiz `3.1` adayları `S3`'ü `4,7×–5,7×` artırdı — karar tek başına PSF ile verilemez.
4. **INMP441 `10–15 kHz` (donanım ölçümü şart):** `DS-INMP441` `−3 dB` `15 kHz`'i doğrulasa da faz uyumu `doğrulanamadı` ve çip EOL'dir; `3–14 kHz @ 32 kHz` öncesi 8 modülün `10–14 kHz` kazanç/fazı ölçülüp en uyumlu 6'lı seçilmelidir.
5. **Fabrika `+12 dB` & UNO Q:** `−12 dB` bozucuda `DL-MVDR` `pent7`'de `%28,5–%31,5` verir; küçük kaçaklar için v2 ultrasonik PDM (`SPH0641LU4H-1` + `MDF1`) gereksinimi sürer. UNO Q süreleri (`±%40–55`) `(tahmin)`'dir; `JMISC Pin 6 (PE3)` şeması ve kart benchmark'ı sahada doğrulanmalıdır.

---

## 8. Doğrulama (@verifier)

Bağımsız doğrulama farklı üst model (`Gemini 4 Carbon (High)`) üzerinde (`layout_search/verifier/{phase1.md,logs/*}`), mevcut repo/worker dosyalarına dokunulmadan tamamlandı.

**Onaylanan kontroller (GEÇTİ):**
- **Depo & testler:** `git diff --stat` boş (`repo_integrity.log`); `pytest` → **`61 passed in 28.18s`** (`pytest_all.log`).
- **Kısıt & sıfırdan PSF (`verify_all.py`, `independent_recompute.log`):** `12` `@families` + `22` `@optimizer` + `21` `@validate` + `8` `configs/*.json` (`acam.geometry.from_json()` OK) + `21` `candidates.json` = **`84/84 PASS`** (`2,54 mm` farkı `≤1,39×10⁻¹⁷ m`, `d_min≥18 mm`, `r≤R_max`, `z=0`, `30×30+7 mm` kamera; `complex128` PSF farkı `≤2,74×10⁻⁵`).
- **İstatistik & sayı-log (`stats_audit.log`, `report_numbers_audit.log`):** Ham `N=200` verisinden `636` Wilson GA (`≤4,96×10⁻⁵`), `108` McNemar/Fisher/bootstrap testi (`≤4,94×10⁻⁷`), 4 hüküm (`3.1/3.2/3.3: BULUNDU`, `3.4: BULUNAMADI`) ve `#58` sonrası `REPORT.md` (`859+` sayı, `43` yol) **`0 hata, 0 uyarı`** ile doğrulandı.
- **1:1 A4 PDF (`pdf_audit.log`):** 2 PDF'te ham `/MediaBox = 297,00×210,00 mm`, `2,54 mm` adım, `100 mm` çubuklar, `30×30 mm` kamera, `6` delik + `Ø14 mm` daire (`0,00 mm` fark) ve I2S metni tamdır.

**Şerh:** UNO Q ms/FPS (`±%40–55` `(tahmin)`), `JMISC-P6 (PE3)`, 8× EOL INMP441 `10–14 kHz` faz/kazanç uyumu ve `+12 dB` fabrika / ultrasonik sınır sahada ölçülmelidir.

Mevcut depo durumu (`git status --short`):
```text
?? layout_search/
?? research/
?? research_bundle.zip
```

---

## 9. Yeniden üretme komutları

```bash
# 1. Testler ve harness
.venv/bin/python -m pytest tests layout_search/harness layout_search/algo layout_search/optimizer layout_search/validate -q
.venv/bin/python layout_search/harness/validate_harness.py

# 2. Aile taraması ve serbest optimizasyon
.venv/bin/python layout_search/families/run_family_sweep.py --workers 10 && .venv/bin/python layout_search/families/make_plots.py
.venv/bin/python layout_search/optimizer/run_optimization.py --workers 6 && .venv/bin/python layout_search/optimizer/make_plots.py

# 3. Algoritmalar (N=200 + UNO Q)
for s in bench_cost_unoq exp_psf_and_ablations exp_scenarios_n200; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python "layout_search/algo/${s}.py"
done
.venv/bin/python layout_search/algo/make_plots.py

# 4. N=200 doğrulama, 1:1 PDF şablonları, config'ler ve candidates.json
MPLCONFIGDIR=/tmp/mpl_validate .venv/bin/python layout_search/validate/run_validation.py --n-trials 200 --seed 2026 --workers 10 \
  --optimizer-files opt_3_1_r10_top_strict_pareto.json opt_3_1_r10_center_strict_pareto.json \
  opt_3_2_r7_top_w16.json opt_3_2_r7p5_center_w16.json opt_3_2_r8_top_w16.json opt_3_2_r8_center_w16.json \
  opt_3_3_r7_top_3_14_sharp.json opt_3_3_r7_center_3_14_sharp.json opt_3_4_m4_r8_top.json opt_3_4_m4_r8_center.json
MPLCONFIGDIR=/tmp/mpl_validate .venv/bin/python layout_search/validate/make_plots.py
MPLCONFIGDIR=/tmp/mpl_validate .venv/bin/python layout_search/validate/generate_templates.py --cids opt_3_1_r10_center_strict_pareto opt_3_3_r7_top_3_14_sharp
.venv/bin/python layout_search/report/build_report_assets.py
```
