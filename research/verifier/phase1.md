# Bağımsız Doğrulama Raporu — Aşama 1 (`verifier`)

**Doğrulama tarihi:** `2026-11-22`  
**Kapsam:** `lit-review` (#8), `hw-uno-q` (#9), `perf` (#10), `dsp-audit` (#16) çıktıları, depo bütünlüğü, birim testleri, `--quick` betik tekrarları, yama (`research/patches/`) doğrulaması, rastgele web kaynağı örneklemesi ve sayı-log çapraz kontrolü.  
**Python ortamı:** `.venv/bin/python` (Python 3.14.10, NumPy 2.5.5, SciPy 1.18.1, pytest 9.2.0).

---

## Özet Hüküm

| Kontrol Alanı | Durum | Özet |
|---|---|---|
| 1. Depo bütünlüğü & `pytest` | **GEÇTİ** | Mevcut depo dosyalarına dokunulmamış (`git status --short` yalnızca `?? research/`, `git diff --stat` boş). `tests` + `research/dsp-audit` + `research/perf`: **`129 passed in 10.99s`**. |
| 2. Betiklerin `--quick` ile yeniden çalıştırılması | **GEÇTİ** | 7 betiğin tamamı hatasız çalıştı (`bandwidth_calc.py` ve `unoq_projection_and_plots.py` mevcut loglarla **0 bayt fark**; diğerleri deterministik kısımlarda birebir, stokastik/zamanlama kısımlarında tamamen tutarlı). Mevcut depo ve diğer worker dosyaları değiştirilmedi. |
| 3. Yama doğrulaması (`research/patches/`) | **GEÇTİ** | `dsp-audit-fixes.diff` temiz `git archive HEAD` kopyasına temizce uygulandı (`git apply --check` / `git apply` OK), `pytest tests -q` (`19 passed`) ve 4 hedefli sınır-durum testi geçti. |
| 4. Rastgele web kaynağı örneklemesi (11 kaynak) | **GEÇTİ (çelişki giderildi)** | Örneklenen `hw-uno-q` (4+1), `lit-review` (5) ve `perf` (1) kaynaklarının temel teknik iddiaları doğrulandı. `lit-review/findings.md:124`'teki `IM73A135` çelişkisi ve `/product/uno-q` URL'leri `#18` bildirimi sonrası `#20`'de düzeltilip doğrulandı. |
| 5. Sayı-log çapraz kontrolü | **GEÇTİ (3 küçük not)** | 26 bağımsız aritmetik kontrol ve tablo-log eşleştirmesi örtüştü. 3 küçük ifade/URL netliği notu kaydedildi (bkz. Bölüm 5). |

---

## 1. Depo Bütünlüğü ve Birim Test Doğrulaması

- **Depo bütünlüğü:** `git status --short` yalnızca takip edilmeyen `?? research/` klasörünü göstermektedir; `git diff --stat` tamamen boştur. `acam/`, `experiments/`, `tests/`, `configs/`, `results/`, `README.md` ve `requirements.txt` dosyalarının hiçbirine dokunulmamıştır.
  - Kanıt logu: [repo_integrity.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/repo_integrity.log)
- **Birleşik test koşusu:** `.venv/bin/python -m pytest tests research/dsp-audit research/perf -q`
  - Sonuç: **`129 passed in 10.99s`** (`tests/`: 19, `research/dsp-audit/`: 22, `research/perf/`: 88).
  - Kanıt logu: [pytest_all.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/pytest_all.log)

---

## 2. Worker Betiklerinin `--quick` İle Yeniden Çalıştırılması

Diğer worker dosyalarının üzerine yazılmaması için `research/perf/` betikleri izole `/tmp/verifier-perf-run` kopyasında çalıştırılıp tüm çıktılar `research/verifier/logs/` altına alındı; çalışma sonrasında `git status --short` ile mevcut repo dosyalarının değişmediği tekrar teyit edildi.

| Betik | Çalıştırma Modu | Doğrulama Logu | Mevcut Logla Tutarlılık |
|---|---|---|---|
| [bandwidth_calc.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/hw-uno-q/logs/bandwidth_calc.py) | Tam | [bandwidth_calc_rerun.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/bandwidth_calc_rerun.log), [bandwidth_calc.diff](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/bandwidth_calc.diff) | **Birebir özdeş (`diff rc=0`, 0 bayt fark)** |
| [audit_math_and_sim.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/audit_math_and_sim.py) | `--quick` | [audit_math_and_sim_quick.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/audit_math_and_sim_quick.log) | **Tutarlı** — Bölüm 1 (PSF `≤1,39e-7`), Bölüm 2 (kesirli gecikme), Bölüm 4 (diyagonal atma & pinhole) ve Bölüm 5 (donanım tuzakları) mevcut logla birebir; Bölüm 3 (`4–5 kHz` kısmi bantta CSM-PHAT `1,40–2,25°` vs STFT-PHAT `0,25–0,49°`, yankıda `0,61°` vs `0,43°`) tüm niteliksel/niceliksel sonuçları doğruladı. |
| [verify_c2_layout.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/verify_c2_layout.py) | `--quick` | [verify_c2_layout_quick.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/verify_c2_layout_quick.log) | **Tutarlı** — Bölüm 1 (`pent10`, `opt_r12_w110`, `opt_r12_w120` bozulma bulgusu), Bölüm 2 (PSF duyarlılığı) ve Bölüm 3d (yarıçap taraması) birebir; hızlı pertürbasyon SA'da bile `pent10` geçildi (`w=13,398°, yl=-10,377 dB, J=-10,377 < -10,304`). |
| [verify_c7_front_back.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/verify_c7_front_back.py) | `--quick` | [verify_c7_front_back_quick.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/verify_c7_front_back_quick.log) | **Tutarlı** — Bölüm 1 (`y=5m` duvarına `min=0,37 cm`, `az=0,el=0` `ValueError`) ve Bölüm 2 (teorik kapalı form `1,45 / 1,67 / 1,43 dB`) birebir; 17 stres koşulunun tamamında (`n=24`/koşul) `24/24 (%100)`, medyan marjlar `+1,38..+1,66 dB` (`-1` örnek kaymada `+0,68 dB`, 12-çift `+15,0..+50,9 dB`). |
| [bench_baseline.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/perf/bench_baseline.py) | `--quick` (`/tmp`) | [perf_baseline_quick_summary.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/perf_baseline_quick_summary.md) | **Tutarlı** — Eşzamanlı yüksek makine yükü (`loadavg=16,67`) nedeniyle mutlak ms değerleri yükselmekle birlikte darboğaz payı (`BF %96,4–99,6`) ve `default_mt` faydasızlığı aynen doğrulandı. |
| [bench_compare.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/perf/bench_compare.py) | `--quick` (`/tmp`) | [perf_compare_quick_summary.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/perf_compare_quick_summary.md) | **Tutarlı** — Tüm bağıl hatalar (`2,98e-06`, `2,49e-07`, `8,29e-08`, `5,28e-05`) ve tablo boyutları (`986,5 KB`, `15.187,5 KB`, `6.075,0 KB`) mevcut logla **birebir özdeş**. Yüksek CPU yükünde (`loadavg=16,67`) `gcc_ifft_L8` (`0,877 ms`) `orig`'e (`48,23 ms`) karşı **55×** hızlandı ve `default_mt`'de OpenBLAS çekişmesi (`hermitian_gemv 40,5 ms` vs `gcc_ifft_L8 0,66 ms`) çarpıcı biçimde tekrar gözlemlendi. |
| [unoq_projection_and_plots.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/perf/unoq_projection_and_plots.py) | `--quick` (`/tmp`) | [perf_unoq_projection_rerun.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/perf_unoq_projection_rerun.md), [perf_unoq_projection.diff](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/perf_unoq_projection.diff) | **Birebir özdeş (`diff rc=0`, 0 bayt fark)** |

---

## 3. Yama Doğrulaması (`research/patches/`)

`research/patches/` altında tek yama dosyası bulundu: [dsp-audit-fixes.diff](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/patches/dsp-audit-fixes.diff) (`acam/beamformer.py`, `experiments/optimize_layout.py`, `experiments/front_back.py`).

Temiz `git archive HEAD` kopyasında (`/tmp/verifier-patch-test`) doğrulama sonuçları ([patch_verify.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/patch_verify.log)):
- `git apply --check`: **`CHECK_OK`**
- `git apply`: **`APPLY_OK`**
- `pytest tests -q`: **`19 passed in 6.18s`**
- Hedefli yama kontrolleri (`ALL_PATCH_CHECKS_PASSED`):
  1. `Beamformer.peak()` `1×1` ızgara (`W=1, H=1`): `NaN` üretmiyor (`az=0.0, el=0.0`, sonlu).
  2. `Beamformer.peak()` tümü sıfır harita: sonlu (`row=0.0, col=0.0`).
  3. `experiments.optimize_layout.optimize()`: döndürülen konum `feasible(pos, 0.10) == True` ve döndürülen metrik `evaluate(pos)` ile `<1e-6` farkla birebir örtüşüyor.
  4. `experiments.front_back` (`room_dim=(6.0, 6.0, 3.0)`, `array_center=(3.0, 3.0, 1.2)`): `az=0°, el=0°` yönünde `ValueError` fırlatmıyor (`shape=(6, 4800)`).

---

## 4. Web Kaynağı Rastgele Örnekleme (11 Bağımsız Kaynak Kontrolü)

Sandbox ortamında doğrudan ağ erişimi olmadığından `search_web` aracı ile `hw-uno-q`, `lit-review` ve `perf` raporlarından seçilen **11 farklı kaynak/teknik iddia** bağımsız olarak doğrulandı:

| # | Rapor | Kaynak / URL | Denetlenen Spesifik İddia | Sonuç | Not |
|---|---|---|---|---|---|
| 1 | `hw-uno-q` | STMicroelectronics STM32U585 (`stm32u585xx.pdf`) | Cortex-M33 @ 160 MHz, 2 MB Flash, 786 KB SRAM, 2×SAI (`SAI1`, `SAI2`), `MDF1` (6 dijital filtre), `ADF1`, `PB15=SAI2_SD_A`, `PC1=SAI1_SD_A` | **DOĞRULANDI** | Tüm sayısal ve çevre birimi özellikleri ST dokümanlarıyla birebir doğrulandı. |
| 2 | `hw-uno-q` | Arduino UNO Q (`docs.arduino.cc/hardware/uno-q/`, `ABX00162-full-pinout.pdf`, `ABX00162-schematics.pdf`) | `ABX00162` (2/16 GB) & `ABX00173` (4/32 GB), QRB2210 (4× Cortex-A53 @ 2,0 GHz) + STM32U585, `D11=PB15`, `A4=PC1`, `JMISC` 60-pin alt konnektörde `PE3` (`MCU_TRACE_D0`, 3,3 V) | **DOĞRULANDI** *(küçük URL notu)* | Mimari ve pin eşlemeleri doğrulandı. Resmi datasheet PDF adı dizinlerde `ABX00162-datasheet.pdf` olarak geçiyor (`hw-uno-q` satır 249 `ABX00162-ABX00173-datasheet.pdf` yazmış). |
| 3 | `hw-uno-q` | TDK InvenSense `INMP441` (`invensense.tdk.com/.../INMP441.pdf`) | `-26 dBFS`, `60 Hz – 15 kHz`, grup gecikmesi `17,2/f_s` (`~358–359 µs @ 48 kHz`, `~1075–1078 µs @ 16 kHz`), `f_SCK` `0,5 – 3,2 MHz` | **DOĞRULANDI** | Tüm datasheet parametreleri birebir uyuşuyor. |
| 4 | `hw-uno-q` | TDK InvenSense `ICS-52000` (`DS-000121-ICS-52000-v1.3.pdf`) | 24-bit TDM, tek hatta 16 mikrofona kadar, `65 dBA SNR`, `±1 dB` hassasiyet toleransı, `50 Hz – 20 kHz`, `4×3×1 mm` LGA | **DOĞRULANDI** | Tüm datasheet parametreleri birebir uyuşuyor. |
| 5 | `hw-uno-q` / `lit-review` | Knowles `SPH0641LU4H-1` & Infineon `IM70A135UT` / `IM73A135` | `SPH0641LU4H-1`: PDM `100 Hz – 80 kHz` (ultrasonik mod); `IM70A135UT`: `20–100 kHz` ultrasonik; `IM73A135`: yalnızca `20 Hz – 20 kHz` ses bandı | **`hw-uno-q`: DOĞRULANDI** / **`lit-review`: UYUŞMUYOR** | `lit-review/findings.md:124` `IM73A135`'i ultrasonik (`≥40–65 kHz`) örneği olarak vermiş; resmi datasheet'te `20 Hz–20 kHz` ses bandı mikrofonudur (`IM70A135UT` ultrasoniktir). `@lit-review`'a bildirildi. |
| 6 | `lit-review` | Fluke `ii900` (`fluke.com/en-us/product/industrial-imaging/ii900`) | 64 dijital MEMS, `2 kHz – 52 kHz`, `0,005 CFM @ 100 PSI` (`2,5 cm³/s @ 7 bar`, 10 m'den) | **DOĞRULANDI** | 64 MEMS ve tüm sayısal değerler doğrulandı. |
| 7 | `lit-review` | Teledyne FLIR `Si2-LD` (`flir.com/products/si2-ld/`) | 124 düşük gürültülü MEMS, `2 kHz – 130 kHz`, `0,3 m – 200 m`, `0,0032 l/dk @ 2,5 m`, `0,0044 l/dk @ 6 m` | **DOĞRULANDI** | Tüm sayısal değerler üretici verileriyle birebir uyuşuyor. |
| 8 | `lit-review` | Eret & Meskell (2012, `doi:10.1155/2012/689379`) | *Advances in Acoustics and Vibration* 2012, ID 689379; duyulabilir / `15,5 kHz`–`20 kHz` aralığında mikrofon dizisiyle basınçlı hava kaçağı tespiti | **DOĞRULANDI** | DOI, yazarlar, başlık, `15,5 kHz`–`20 kHz` bulgusu doğrulandı. |
| 9 | `lit-review` | Sijtsma et al. (2017, `doi:10.1177/1475472X17713034`) | *High-resolution CLEAN-SC: Theory and experimental validation*, *Int. J. Aeroacoustics* 16(4–5), 274–298; standart CLEAN-SC Rayleigh sınırıyla kısıtlı | **DOĞRULANDI** | DOI, künye ve Rayleigh sınırı bulgusu birebir doğrulandı. |
| 10 | `lit-review` | Acoular (`10.1016/j.apacoust.2016.09.015`), ODAS (`10.1016/j.robot.2019.01.002`), Dudić et al. (`10.1016/j.measurement.2012.04.019`) | Makale künyeleri, ODAS'ın RPi 3 (Cortex-A53) üzerinde hafif gerçek zamanlı çalışması, Dudić et al. ultrason + kızılötesi kaçak ölçümü | **DOĞRULANDI** | Üç DOI, yazar listesi, dergi/sayfa ve içerik özeti doğrulandı. |
| 11 | `perf` | EEMBC CoreMark (`eembc.org/coremark/scores.php`) | Arduino UNO Q / Qualcomm Dragonwing QRB2210, 4× Cortex-A53 @ 2,0 GHz, **`25.550` CoreMark** (`~12,78 CoreMark/MHz`) | **DOĞRULANDI** | Resmi EEMBC kaydı birebir doğrulandı. |

---

## 5. Kısmi Sayı-Log Çapraz Kontrolü ve Tespit Edilen Sorunlar

26 bağımsız aritmetik doğrulama ([crosscheck_numbers.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/verifier/logs/crosscheck_numbers.log)) ve tablo-log karşılaştırmaları tamamlandı:
- **`hw-uno-q/findings.md` ↔ `bandwidth_calc.txt`:** Tablo 4 (ham ses veri hızları), Tablo 5 (MCU-CSM bant genişlikleri ve sıkıştırma oranları), STM32U585 CPU (`%12,0`) / DMA SRAM (`225,0 KB / %28,6`) ve INMP441 saat/grup gecikmesi (`3,072 MHz`, `358,33 µs`, `1075 µs`) sayılarının tamamı logla birebir örtüşmektedir.
- **`dsp-audit/findings.md` ↔ `dsp-audit/logs/*`:** Kapalı form PSF (`≤1,39e-7`), kesirli gecikme, `pent10` / `opt_r12_w110` / `opt_r12_w120` bozulma sayıları, SA/DE/Strict-Pareto koordinatları ve metrikleri, C7 teorik (`1,46 dB`) ve 17 stres koşulu sayıları ile donanım tuzakları (`coh`, `ac1`, `%28,2` sıçrama, DC ofset) loglarla örtüşmektedir.
- **`perf/findings.md` ↔ `perf/logs/*`:** 18 konfigürasyonlu `baseline_summary.md`, ablasyon + tüm ızgara `compare_summary.md` (hem temiz-baz hem aynı-koşu hızlanma oranları dahil) ve `unoq_projection.md` sayılarının tamamı loglarla örtüşmektedir.

### Tespit Edilen Sorunlar ve İyileştirme Notları

1. **[GİDERİLDİ (#20) — Çapraz-Worker Çelişkisi (`lit-review`)]:**
   - `#18` bildirimi üzerine `@lit-review` `#20`'de [research/lit-review/findings.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/lit-review/findings.md#L124) satır 124'ü `Knowles SPH0641LU4H-1 / Infineon IM70A135UT` olarak ve satır 79, 143, 251'deki UNO Q bağlantılarını `https://docs.arduino.cc/hardware/uno-q/` olarak güncelledi; `grep` ile doğrulandı.
2. **[Küçük — URL Notu (`hw-uno-q`)]:**
   - [research/hw-uno-q/findings.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/hw-uno-q/findings.md#L249) satır 249'da datasheet PDF bağlantısı `ABX00162-ABX00173-datasheet.pdf` olarak verilmiş; resmi Arduino dokümantasyon/distribütör bağlantısı `https://docs.arduino.cc/resources/datasheets/ABX00162-datasheet.pdf` olarak geçmektedir.
3. **[Küçük — Tablo Netliği Notları (`dsp-audit`, `perf`)]:**
   - [research/dsp-audit/findings.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/findings.md#L60) satır 60'ta (`İki kaynak CSM en küçük özdeğer`) CSM-PHAT için `-1,998` (`0 dB` satırının min'i) ve STFT-PHAT için `+2,25e-4` (`-6 dB` satırının min'i) yan yana verilmiş; her iki senaryonun en küçük değeri olduğu için teknik olarak doğru olsa da bir üst satır `-6 dB` olduğundan (`-6 dB`'de CSM-PHAT `-1,746`) küçük bir açıklama eklenmesi rapor aşamasında yararlı olur.
   - [research/perf/findings.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/perf/findings.md#L116) satır 116'da `fft_csm_only` satırının *"Hızlanma (1T, temiz `2,665 ms`'e göre)"* sütununda `~1,1×` tahmini verilmiş, ancak aynı satırdaki ölçülmüş `1T Medyan` gürültülü koşuda `4,928 ms`'dir (`2,665 / 4,928 = 0,54×`, aynı koşu `4,985 / 4,928 = 1,01×`); bu hücreye `(tahmin)` ibaresi düşülmesi tablo tutarlılığını artırır.
