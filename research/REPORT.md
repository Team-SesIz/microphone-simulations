# Akustik Kamera — Swarm Araştırma Raporu

## Meta

- **Tarih / Süre:** 2026-11-22, 02:27 +03:00 – 03:32 +03:00 (toplam ~65 dk)
- **Kök / Ortam:** `/home/sierra/Desktop/Codes/Robotistan/dsp` (repo salt-okunur); Antigravity Swarm (sürüm ortamda doğrulanamadı); Python `3.14.10`, NumPy `2.5.5`, SciPy `1.18.1`, pyroomacoustics `0.10.1`, pytest `9.2.0`
- **Model & Kadro:** `Gemini 4 Neon (High)` (`gemini-4-neon-high`); `coordinator, hw-uno-q, lit-review, dsp-audit, sim-gaps, perf, report, verifier, monitor`

---

## 0. Yönetici özeti

1. **[KRİTİK — Donanım/C9] UNO Q üst header'da 2 SAI hattı var ve Bridge sesi taşıyamıyor:** STM32U585'te 2×SAI (4 `SD`) ve 6-kanal `MDF1` (PDM) bulunur; fakat üst header'da yalnızca **2 SAI `SD`** (`D11/PB15`, `A4/PC1`) vardır. 3. hat (`PE3=SAI1_SD_B`) yalnızca `JMISC`'tedir (`ASX00085` ~9,90 €). Varsayılan `Arduino_RouterBridge` (`115200 baud`, `0,092 Mbit/s` tavan, `6–12 ms` RTT) 6×48 kHz ham sesi (`9,216`/`4,608 Mbit/s`) taşıyamaz. **Çözüm:** STM32'de RFFT+CSM → **`9 KB/kare` (`720 kbit/s` @ 10 FPS; ~%12 CPU `(tahmin)`, `225 KB` SRAM)** veya `spidev0.0` (≥10 MHz) / USB UAC2 köprüsü.
2. **[KRİTİK — Uygulama/C11] Küçük fabrika hava kaçakları ultrasoniktir:** 3–10 kHz leke üstünlüğü doğrulandı (`tri8` `−4 dB` alan `%49,0→%6,0`, `pent10` `%33,9→%4,4`). Ancak Strouhal ($f_p=St\cdot U/d$) gereği `0,5–1 mm` kaçaklar **15–60+ kHz** ultrasoniktir ve `<10–15 kHz` fabrika gürültüsü (~85 dBA) 3–10 kHz'i maskeler. INMP441 üst kesimi `15 kHz`'dir; proje *"3–10 kHz duyulabilir prototip"* konumuna alınıp ultrasonik PDM (`SPH0641LU4H-1`) v2'ye konmalıdır.
3. **[KRİTİK — Algoritma/C2,C3,C8] `optimize_layout.py` bug'ı ve istatistiksel revizyon:** `optimize_layout.py:123–125` projeksiyon sonrası `evaluate()` çağırmadığı için `geometry_opt_r12_w110/w120.json` bozuktur (`w120` `−10,1` yerine **`−8,09 dB`**). `pent10` 20 cm'de yerel optimum değildir (SA `−11,646 dB`, kesin Pareto 4 ölçütte baskın). `N=200` (5 tohum) tekrarda **C3** `%87 vs %70` anlamsız **`%78,0 vs %74,5`**'e, **C8** `%58` **`%44,0`**'a (`pent10` `%26,0`, 3B 12–20° `%11,5`) inmiştir.
4. **[KRİTİK — Fizik & DSP/C1,C5] $z$-ekseni montajı, paralaks ve CSM-PHAT/WAV tuzakları:** 2B 5 mm `0,30°` iken **3B $z$ 5 mm** sapma hatayı **4×** (`pent10` `1,21°`/p90 `2,12°`; `tri8` `1,89°`/p90 `3,69°`) büyütür (sert plaka `Δz≤1–2 mm` şart). `5 cm` kamera ofseti `0,5 m`'de **`5,71°` (~60 px)** paralaks verir (mesafe kaydırıcısı sıfırlar). **CSM-PHAT** `4–5 kHz` kısmi bantta STFT-PHAT'a göre **3,7×** (`1,78°` vs `0,48°`) hata üretir ve iki kaynakta PSD'yi bozar (`min_eig=−1,998`). `24-in-32` unsigned bug'ı `0,08°` ile gizlenir (`%28,2` sıçramayla yakalanır).
5. **[KRİTİK — Performans/C10] `FastBeamformer` 8–65× hızlanarak UNO Q 10 FPS'yi sağlar:** Ryzen 5 7500F'te `orig` (`48×36, nfft=512, 100 ms, 1T`) `2,665 ms` (%84,9 `einsum`). UNO Q'da `orig` `48,0 ms` (`32–75 ms` `(tahmin)`, kötümser `8,0 FPS` — kırılgan; `64×48`/`nfft=1024` `126–507 ms`). **`FastBeamformer` (`gcc_ifft_L8`)** `≤3,5e-6` hatayla `88/88` testi geçer, **`986,5 KB`** tablo kullanır ve UNO Q'da **`5,1 ms` (`3,5–7,4 ms` `(tahmin)`)** ile 10 FPS'yi sağlar.
6. **16-bit, 32 kHz & 50 ms:** INMP441 tabanı (`−87 dBFS`) 16-bit LSB (`−90,3 dBFS`) üstünde dither sağlar (`<0,03°`); `32 kHz` veriyi %33 azaltır (`4,61→3,07 Mbit/s`); `50 ms` kare `60 °/s` gecikmesini `3,12°→1,56°` yarılar.
7. **Yayılı gürültü & RT60:** `−10 dB` bant içi SNR'da `>5°` hata beyazda `%26,2`, **yayılı beyazda `%57,5`**; eşik **`inband SNR ≥ −5 dB`**. `RT60 ≤ 1,0 s`'de `%0` başarısızlık (`pent10` oda `0,83°`, hol `0,24°`; PSL `−6,6 dB`).
8. **C7, C6, C4 & INMP441 EOL:** 4. I2S hattı olmadığından kapalı gövde + 25–30 mm sünger (`α≈0,70–0,95`); tonal kaynaklar (`f_alias=1,715 kHz`) için SFM uyarısı (`<0,05 ms`); C4 (`1,61°/2,69°/3,45°`) doğrulandı; 8 EOL INMP441'in kazanç/faz uyumu ölçülmeli.

### Karar vermemiz gereken konular
1. **Ses mimarisi (30 Aralık 2026):** (A) 6×INMP441 + `ASX00085` + STM32 MCU-CSM (`720 kbit/s`), (B) üst header 4×INMP441 (`tri8`), (C) harici STM32/RP2040 USB UAC2 köprüsü?
2. **Konumlandırma:** *"3–10 kHz erişilebilir akustik kamera prototipi + v2 ultrasonik yol haritası"*.
3. **Kod:** `dsp-audit-fixes.diff` + `FastBeamformer`, STFT-PHAT, SFM ve paralaks kaydırıcısı entegrasyonu.
4. **Geometri:** Simetri için `pent10` korunması (C2/C3/C8 revizyonuyla) vs. `opt_r12_*.json` yeniden üretimi.

---

## 1. İddia kontrolü (C1–C11)

| ID | Durum | Kanıt (dosya/log/URL) | Not |
|---|---|---|---|
| **C1** | `KISMEN` | `research/dsp-audit/logs/{audit_math_and_sim,pytest_dsp_audit,patch_test}.log` | İşaret/PSF (`≤1,39e-7`), pinhole, 3–10 kHz gecikme doğru; ancak CSM-PHAT `4–5 kHz`'de 3,7× hata (`1,78°` vs `0,48°`) & PSD kaybı (`min_eig=-1,998 @ 0 dB`, `-1,746 @ -6 dB`), `peak()` `1×1` NaN/sıfır `(0,0)`, son 192 örnek kaybı, 2 deney bug'ı. |
| **C2** | `KISMEN` | `research/dsp-audit/logs/verify_c2_{layout,strict_pareto}.log` | `pent10` (`13,405°/-10,305 dB/-8,390 dB`) doğrulandı; 20 cm yerel optimum yanlışlandı (SA `-11,646 dB`, kesin Pareto 4 ölçütte baskın). `optimize_layout.py:123–125` `opt_r12_*.json`'ı bozmuş. |
| **C3** | `KISMEN` | `research/sim-gaps/logs/verify_claims.txt` (s.3–9, `N=200`) | `pent10` `%78,0 [%71,8–%83,2]` vs `opt_r12_w110` `%74,5 [%68,0–%80,0]`; README `%87` GA dışı, fark +17→+3,5 puan (anlamsız). |
| **C4** | `DOGRULANDI` | `research/sim-gaps/logs/verify_claims.txt` (s.11–53, `N=200`) | 1 örnek: `pent10 ch1=1,61°`, `tri8=3,45°`, `pair_1_2=2,69°`, `k=2=5,41°` (`ch0=0,02°`, `opt_r12 k=2=12,48°`). |
| **C5** | `KISMEN` | `research/sim-gaps/logs/verify_claims.txt` (s.55–91, `N=200`) | 2B 5 mm (`0,30°`/`0,48°`) & `±3 dB` (`0,01–0,05°`) doğru; **3B $z$ 5 mm** hatayı 4× artırır (`pent10` `1,21°`/p90 `2,12°`, `tri8` `1,89°`/p90 `3,69°`). |
| **C6** | `DOGRULANDI` | `research/sim-gaps/logs/verify_claims.txt` (s.93–117); `https://doi.org/10.1109/49.608` | $f_{\text{alias}}=1{,}715\text{ kHz}$; 4/7 kHz `pent10` dar `6,23°/24,35°`, sürekli PHAT `13,29°/25,85°` (`PSL -1,16/-0,58 dB`). SFM onaylı. |
| **C7** | `DOGRULANDI` | `research/dsp-audit/logs/verify_c7_front_back.log` (1020); `https://doi.org/10.21595/jve.2016.17195` | Düzlemsel kesin `0,00 dB`; 7. mik teorik `1,46 dB`, 17 koşul `1020/1020` (16 koşul `+1,38..+1,66 dB`; `−1` örnek kaymada `+0,70 dB`; 12-çift `+14,6..+50,9 dB`). `front_back.py:49` bug'ı; sahada sünger üstün. |
| **C8** | `KISMEN` | `research/sim-gaps/logs/verify_claims.txt` (s.119–129); `https://doi.org/10.1177/1475472X17713034` | Rayleigh (12–40°) doğru; `opt_r12` `%44,0 [%37,3–%50,9]` (`%58` GA dışı; `pent10` `%26,0`, 3B `%11,5`), büyük açıklık (`pent20` `%31,5`) geri teper, CLEAN-SC Rayleigh kısıtlı. |
| **C9** | `KISMEN` | `research/hw-uno-q/logs/bandwidth_calc.txt`; `https://docs.arduino.cc/hardware/uno-q/`; `DS13086`/`RM0456` | `9,216/4,608 Mbit/s` doğru; fakat Bridge (`115200 baud`, `0,092 Mbit/s`) taşıyamaz ve üst header'da 2 SAI `SD` var (`PE3` JMISC'te). |
| **C10** | `KISMEN` | `research/perf/logs/{baseline,compare}_summary.md`, `unoq_projection.md`, `pytest.log` (88) | Ryzen `orig` 1T `2,665 ms` → laptop ~5–7 ms doğru. UNO Q `orig` `48,0 ms` (`32–75 ms` `(tahmin)`) kırılgan (`8,0 FPS` kötü); `gcc_ifft_L8` `5,1 ms` (`3,5–7,4 ms` `(tahmin)`) ile 10 FPS fizibil. |
| **C11** | `KISMEN` | `research/sim-gaps/logs/verify_claims.txt` (s.131–155); `https://doi.org/10.1155/2012/689379`; `https://doi.org/10.1016/j.measurement.2012.04.019` | Leke boyutu doğru (`tri8` `−4 dB` alan `%49,0→%6,0`, `pent10` `%33,9→%4,4`); ancak küçük fabrika kaçakları ultrasonik (`15–60+ kHz`) ve fabrika gürültüsü (~85 dBA) 3–10 kHz'i maskeler. |

---

## 2. Donanım fizibilitesi (@hw-uno-q)

### Soru
UNO Q (STM32U585+QRB2210) üzerinde 6/7× INMP441 senkron bağlantısı, TDM/PDM alternatifleri ve TR tedariki, MCU–Linux köprüsü (**C9**), INMP441/ultrasonik MEMS ve Linux MPU (**C10**).

### Yöntem
Resmi UNO Q (`ABX00162-datasheet.pdf`, pinout, şematik), ST `DS13086`/`RM0456`, TDK `INMP441`/`ICS-52000` ve Qualcomm `QRB2210` belgeleri incelendi; TR distribütör/forum verileri çaprazlandı; hesaplar `research/hw-uno-q/logs/bandwidth_calc.txt` ile loglandı.

### Bulgular
- **MCU (`STM32U585AII6`, Cortex-M33 @ 160 MHz, 2 MB Flash, 786 KB SRAM, Zephyr):** **2×SAI** (4 `SD`), **1×MDF1** (6 çift-kenar PDM), **1×ADF1** (1 PDM); `SPI1/2/3`'te I2S **yok**. `SAI1↔SAI2` (`SYNCOUT/SYNCIN`, `SYNCEN=0b10`) 0-örnek senkronlanır.
- **Header Kısıtı:** Klasik üst header'da (3,3 V) yalnızca **2 SAI `SD`** var: `D11(PB15)=SAI2_SD_A`, `A4(PC1)=SAI1_SD_A` (`D13/PB13=SCK`, `A5/PC0=FS`). 3. hat (`PE3=SAI1_SD_B`) yalnızca 60-pin 1,27 mm **`JMISC` Pin 6 (3,3 V)**'da (`ASX00085` ~9,90 € gerekir). 4. hat (`SAI2_SD_B`: `PC12`/`PG5`) üst header'da yok, `JMISC`'te `doğrulanamadı`. Üst header doğrudan **6×PDM (`MDF1`)** (`D9=CCK0`, `D6/D12/A5=SDI0/2/4`) ve tek hat **TDM (`ICS-52000`, ≤16 mik)** (`D13/A5/D11`) destekler.
- **MCU–Linux & C9 (`bandwidth_calc.txt`):** `Arduino_RouterBridge` (`115200 baud`, `/dev/ttyHS1↔LPUART1`): `0,092 Mbit/s` teorik (`~0,046` `(tahmin)`, `6–12 ms` RTT); ham UART `921600` (`0,737`) / `4 Mbaud` (`3,200`) yetersiz. Dahili **`/dev/spidev0.0 ↔ SPI3`** ~10 MHz (`~7,5 Mbit/s` %75 verim `(tahmin)`, özel Zephyr DMA slave + Linux C gerekir). USB-C UAC2: `192 Mbit/s`.

| Akış (`bandwidth_calc.txt`) | Mbit/s (KB/s) | Bridge/UART | 10 MHz SPI `(tahmin)` | Not |
|---|---:|---|---|---|
| 6 mik 48 kHz 32b / 24b / 16b | **9,216** / 6,912 / **4,608** | HAYIR | HAYIR / SINIRDA / EVET | 7 mik 32b: `10,752`; 6 mik 32 kHz 16b: `3,072` |
| **MCU-CSM** (`nfft=512`, `c64`, 10 FPS) | **0,720** (9 KB/kare) | 2 Mbaud OK | **EVET** | 12,8× sıkıştırma; `nfft=256`/`int16-IQ`: `360–365 kbit/s` |

  **STM32U585 MCU-CSM `(tahmin)`:** 102×512-pt RFFT+CSM = `1,91M/16M` çevrim (**%12,0 CPU `(tahmin)`**), DMA `225,0 KB / 786 KB SRAM (%28,6)`.
- **INMP441 & Alternatifler:** INMP441 (**EOL**): 24b I2S (32b yuva), `−26 dBFS ±3 dB`, `61 dBA SNR`, `120 dB SPL`, **`60 Hz–15 kHz`** (−3 dB), `f_SCK=64·f_s` (`0,5–3,2 MHz` → `7,8125–50 kHz`, 48 kHz `3,072 MHz`), grup gecikmesi `17,2/f_s` (**358,33 µs** @ 48 kHz), faz toleransı `doğrulanamadı`. TR: Direnc.net ~145–151 TL / Özdisan ~2,86–2,98 USD+KDV; `ICS-52000` (`65 dBA`, `±1 dB`, ~4,3–4,5 USD) & PDM TR perakendede yok. Ultrasonik v2: **Knowles `SPH0641LU4H-1`** (PDM `100 Hz–80 kHz`, ~2–4 USD, `MDF1`), **Infineon `IM70A135UT`** (`20–100 kHz`); `IM73A135` yalnızca `20 Hz–20 kHz`.
- **Linux MPU:** **Qualcomm QRB2210** — 4× Cortex-A53 @ 2,0 GHz (NEON+VFPv4), **512 KB L2**, 2/4 GB LPDDR4X (`1804 MHz`), 16/32 GB eMMC, Adreno 702, USB-C 3.1, Debian.

### Kaynaklar
Erişim `2026-11-22`: `https://docs.arduino.cc/hardware/uno-q/`, `https://docs.arduino.cc/resources/datasheets/ABX00162-datasheet.pdf`, `https://docs.arduino.cc/resources/pinouts/ABX00162-full-pinout.pdf`, `https://docs.arduino.cc/resources/schematics/ABX00162-schematics.pdf`, `https://www.st.com/resource/en/datasheet/stm32u585xx.pdf`, `https://www.st.com/resource/en/reference_manual/rm0456-stm32u5-series-armbased-32bit-mcus-stmicroelectronics.pdf`, `https://invensense.tdk.com/wp-content/uploads/2015/02/INMP441.pdf`, `https://invensense.tdk.com/wp-content/uploads/2016/05/DS-000121-ICS-52000-v1.3.pdf`, `https://www.alldatasheet.com/datasheet-pdf/pdf/791052/KNOWLES/SPH0641LU4H-1.html`, `https://www.qualcomm.com`, `https://store.arduino.cc`, `bandwidth_calc.txt`.

### Güven
**Yüksek:** MCU/MPU, üst header 2 SAI `SD`, `SAI1↔SAI2`, `MDF1`, INMP441, Bridge yetersizliği. **Orta:** `JMISC PE3` PDF görsel teyidi, `spidev0.0` ~10 MHz akış, MCU-CSM `%12 CPU` `(tahmin)`. **Düşük/`doğrulanamadı`:** `SAI2_SD_B` JMISC, INMP441 fazı, QRB2210 termal kısma.

### Öneri
- **Bağlantı şeması (6×INMP441 + `ASX00085` + MCU-CSM):** Master Saat (`SAI2_A`, 48 kHz, `3,072 MHz`): `D13(PB13)=SCK` → 6× `SCK` (yıldız+33 Ω), `A5(PC0)=FS` → 6× `WS`. Hat 1 (Mik 0 Sol `GND`, 1 Sağ `3,3V`): `D11(PB15)=SAI2_SD_A`. Hat 2 (2–3): `A4(PC1)=SAI1_SD_A` (`SYNCIN=SAI2`, `SYNCEN=0b10`). Hat 3 (4–5): `JMISC Pin 6 (PE3)=SAI1_SD_B` (`SYNCEN=0b01/0b10`; **1,8 V pinlere 3,3 V vermeyin!**). Aktarım: STM32 RFFT+CSM → `9 KB/kare` (`720 kbit/s`) `spidev0.0` (2–4 MHz) veya 2 Mbaud UART. *(Üst-header alternatifleri: 6×PDM `MDF1` `D9/D6/D12/A5` veya TDM `ICS-52000` `D13/A5/D11`.)*
- **Yedek planlar:** (B) Üst header **4×INMP441 (`tri8`)** (`3,072 Mbit/s`); (C) harici **STM32/RP2040 PIO USB UAC2 köprüsü** → UNO Q USB-C (ALSA); (D) **miniDSP UMA-8 v2** (~100–125 USD).

---

## 3. Literatür (@lit-review)

### Soru
Açık kaynak akustik kamera projeleri, DAS sonrası algoritmaların 6 mik/20 cm (**C8**) ve UNO Q (~10 FPS) sınırları, hava kaçağı spektrumu (**C11**), ticari konumlandırma ve **C6/C7** çözümleri.

### Yöntem
IEEE/Elsevier/Springer/JASA/MDPI/BeBeC yayınları, NIOSH/OSHA gürültü sınırları ve üretici datasheet'leri (Fluke, FLIR, Sorama, Crysound) taranıp `README.md`/`acam/beamformer.py` ile kıyaslandı.

### Bulgular
- **Açık kaynak:** **Acoular** (Python; DAMAS/CLEAN-SC gömülüde ağır), **ODAS** (C; SRP-PHAT-HSDA, RPi 3'te 16 mik gerçek zamanlı ama ısı haritası değil yön takibi), **pyroomacoustics** (simülasyon), **M3-AC** (12 PDM+FPGA), **UMA-16** (XMOS USB), **ReSpeaker 6-Mic** (TDM). Ortak darboğaz: çoklu I2S/PDM senkronu.
- **DAS sonrası & C8:** $D=20\text{ cm}$ Rayleigh $\theta_R\approx 1{,}22\lambda/D$: `3 kHz→40,0°`, `6,5 kHz→18,5°`, `10 kHz→12,0°`. **Standart CLEAN-SC** Rayleigh kısıtlıdır (Sijtsma et al., 2017) ve $M=6$ yankıda güvenilir değildir (`~5–10 FPS` `(tahmin)`). **DAMAS** 15 çiftle eksik-belirlenmiş (`<0,5 FPS` `(tahmin)`). **MUSIC/Functional BF** PSD CSM ister (`remove_diag=True` uyumsuz; MUSIC yankıda çöker; Functional BF kırpmalı `~10 FPS` `(tahmin)`). **SRP-PHAT** en gürbüz çekirdektir.
- **Hava kaçağı & C11:** Boğulmuş jet ($U\approx 343\text{ m/s}$, $St\approx 0{,}20\text{--}0{,}50$) $f_p=St\cdot U/d$: `0,5 mm→~137 kHz`, `1 mm→~68,6 kHz` (deneysel **15–40+ kHz**), `3–5 mm` nozül `~14–23 kHz` (kuyruğu 3–10 kHz'e taşar). Fabrika gürültüsü `<10–15 kHz` (NIOSH/OSHA 85–90 dBA). Eret & Meskell `15,5–20 kHz` lab, IDMT yakın-mik CNN kullanmıştır → 3–10 kHz sadece demo/büyük nozül içindir.
- **Ticari kıyas:** Fluke **ii900/ii910** (64 MEMS, `2–52`/`2–100 kHz`, `$15–18k`/`$22–25k+` `(tahmin)`), FLIR **Si124/Si2-LD** (124 MEMS, `2–65`/`2–130 kHz`, `$12–20k`/`$15–24k+` `(tahmin)`), Sorama **CAM64/iV64s** (64 MEMS, `1,2–15`/`0,01–120 kHz`, `$10–18k`/`$4–5,6k` `(tahmin)`), Crysound **CRY2623** (128 MEMS, `2–48 kHz`, `$7–12k` `(tahmin)`) vs **UNO Q prototip** (6 INMP441, `3–10 kHz`, `~0,5–5 m`, `<$100–$150` `(tahmin)`).
- **C6 & C7:** $f_{\text{alias}}=1{,}715\text{ kHz}$; **SFM** (`<0,15–0,25`, `<0,05 ms`) standart tonalite uyarısı; kapalı gövde + 25–50 mm sünger (`α≈0,70–0,95`; Shen et al., 2016) ek kanalsız ön/arka çözümüdür.

### Kaynaklar
Erişim `2026-11-22`: Acoular `https://doi.org/10.1016/j.apacoust.2016.09.015`; ODAS `https://doi.org/10.1016/j.robot.2019.01.002`; M3-AC `https://doi.org/10.3390/electronics10030317`; HR-CLEAN-SC `https://doi.org/10.1177/1475472X17713034`; DAMAS `https://doi.org/10.1016/j.jsv.2005.12.046`; Eret & Meskell `https://doi.org/10.1155/2012/689379`; Dudić `https://doi.org/10.1016/j.measurement.2012.04.019`; SFM `https://doi.org/10.1109/49.608`; Baffle `https://doi.org/10.21595/jve.2016.17195`; `https://www.fluke.com/en-us/product/industrial-imaging/ii900`; `https://www.flir.com/products/si2-ld/`; `https://sorama.eu/products/sorama-cam-iv64`; `https://www.crysound.com/product/cry2623-industrial-acoustic-imaging-camera/`; `https://www.cdc.gov/niosh/noise/`.

### Güven
**Yüksek:** Algoritmik sınırlar, ultrasonik kaçak fiziği, ticari veriler (Fluke 64 MEMS), C6/C7. **Orta:** UNO Q CLEAN-SC/Functional BF FPS ve fiyatlar `(tahmin)`.

### Öneri
Projeyi *"3–10 kHz düşük maliyetli akustik kamera kanıt-konsepti"* konumuna alıp ultrasonik MEMS'i (`SPH0641LU4H-1`/`IM70A135UT`) v2'ye koyun; SRP-PHAT + SFM + arka baffle/sünger uygulayın.

---

## 4. Kod denetimi (@dsp-audit)

### Soru
`acam/`/`experiments/` matematik/kod doğruluğu (**C1**), 20 cm `pent10` optimalligi (**C2**), 7. arka mik (**C7**) ve gerçek 6-kanallı WAV donanım tuzaklarının teşhisi.

### Yöntem
Statik denetim + kapalı form türetme + 3 betik (`audit_math_and_sim.py`, `verify_c2_layout.py`, `verify_c7_front_back.py`) + `test_dsp_audit.py` (`22 passed in 2.61s`) + temiz kopyada `dsp-audit-fixes.diff` (`19 passed`).

### Bulgular
- **İşaret, PSF & kesirli gecikme (C1):** Uzak/yakın faz tutarlı; kapalı form PSF bağıl farkı `≤1,39e-7` (`r=0,999996`). `sim.py` `3–10 kHz` iç faz `<0,0001°`, RMSE `≤1,78e-4` (Nyquist `24 kHz` `0,396`, uçlarda `0,439` Gibbs). `csm()` son 192 örneği (`%4`) atar, DC çıkarmaz; `snr_db=0` bant içi `+5,35 dB`'dir.
- **CSM-PHAT vs STFT-PHAT & diyagonal atma (`audit_math_and_sim.log`, `pent10`, 3–10 kHz):**

| Senaryo | CSM-PHAT | STFT-PHAT | DAS (`none`) |
|---|---:|---:|---:|
| Geniş bant `0 dB` / Yankı `RT60=0,4 s` (med) | `0,05°` / `0,77°` | `0,07°` / **`0,63°`** | `0,05°` / `0,90°` |
| **Kısmi bant `4–5 kHz`, SNR `20 dB`** (med/p90) | **`1,78° / 2,77°`** | **`0,48° / 0,69°`** | `0,02° / 0,04°` |
| İki kaynak (`-18°/+18°`, `-6 dB`) tepe oranı | `0,122` | **`0,232`** | `0,187` |
| İki kaynak `min_eig` (`0 dB` / `-6 dB`) | **`-1,998` / `-1,746`** | `+2,39e-4` / `+2,25e-4` | `≥ 0` |

  Diyagonal atma kesin sabit $C_0=\frac{1}{M}\sum_f\operatorname{tr}(\mathbf{R}_f)=75$ çıkarır (`std=6,33e-6`); hücrelerin `%71,5`'i negatif çıkıp sıfırlanır ve `pent10` yan lobu `−6,12 dB`'den yapay `−10,30 dB`'ye iner.
- **Bug'lar:** (1) `peak()` `W=1`/`H=1`'de `NaN`, sıfır haritada `(0,0)`. (2) **`optimize_layout.py:123–125`** projeksiyon sonrası `evaluate()` yapmaz: `opt_r12_w110.json` gerçekte `11,498°/-8,867 dB`, `w120.json` **`12,344°/-8,087 dB`** (rapor `-10,1 dB`, +2,0 dB kötü!); `_cell_deg2=3,7868` merkezde `+%16,2`, köşede `−%34,3` hatalı. (3) **`front_back.py:49`** `room_dim=(6,5,3)` ön kaynakları duvara `0,37 cm` koyar, `(0°,0°)` `ValueError` atar.
- **C2 (`verify_c2_{layout,strict_pareto}.log`):** 32-başlangıç SA 4 kez `pent10`'u (`J=-10,304`) geçti; en iyisi (`d_min=8,37 cm`) `OL` (`-11,646 dB`) & `HR` (`-11,270 dB`) yan lobunda `+1,24–1,34 dB` kazandı (`w` HR `12,87°` vs `12,79°`). Kesin Pareto 4 `OL` ölçütünde baskın (`13,388°/-10,873 dB/-8,527 dB`).
- **C7 (`verify_c7_front_back.log`):** 30 düzlemsel + 12 $z$-çift → teorik $10\log_{10}(42/30)=\mathbf{1{,}46\text{ dB}}$. 17 koşulda **`1020/1020`** (`+1,38..+1,66 dB`); `−1` örnek kayma `+0,70 dB`; 12 çapraz çiftle **`+14,6..+50,9 dB`**.
- **WAV tuzakları (`audit_math_and_sim.log`, `hw_traps_extra.log`):** L/R takası `34,9°` (`PMR 17,3→7,5`); `x`-aynası kusursuz `PMR=17,3` ama ters azimut (`35,4°`); byteswap `ac1:+0,633→−0,006`, `coh:0,998→0,22`; **24b unsigned** `0,08°` ile gizlenir ama `%28,2` sıfır-geçiş sıçraması & `min≥0` ile yakalanır; ters polarite `4,4°` + negatif GCC-PHAT; aşırı DC (`10⁶`) `(0°,0°)` sahte tepe (`20,6°`).

### Kaynaklar
`acam/*.py`, `experiments/{optimize_layout,front_back}.py`, `research/dsp-audit/logs/*.log`, `research/patches/dsp-audit-fixes.diff`.

### Güven
**Yüksek** — kapalı form türetme, `22` birim testi, `1020` oda simülasyonu, izole yama (`19 passed`).

### Öneri
`dsp-audit-fixes.diff`'i uygulayın; `csm()` DC çıkarma + sıfır eşiği + STFT-PHAT ekleyin; ilk WAV'da parmak tıklatma + `ac1`/sıçrama/DC + polarite + 4-çeyrek ayna testi koşun.

---

## 5. Modellenmemiş etkiler (@sim-gaps)

### Soru
7 gerçek dünya etkisinin (INMP441 faz/yanıt, 16b/DC/HPF, $f_s$/kare, hareket, RT60, paralaks, yayılı/renkli gürültü) `pent10`/`opt_r12_w110` etkisi ve **C3, C4, C5, C6, C8, C11**'in çoklu tohumlu (`N=100–200`, %95 GA) ölçümü.

### Yöntem
5 tohum, 4000× bootstrap/Wilson %95 GA, 64 dalgalı Fibonacci yayılı gürültü ve 8× aşırı örneklemeli hareket simülatörü (`research/sim-gaps/exp_*.py`, `make_plots.py` → 7 PNG). Not: `opt_r12_w110` merkezi `(+0,31,−0,34) cm` → 2 m'de `~0,47°` taban yanlılığı.

### Bulgular
- **INMP441 (`unmodeled_a_b_c.txt`):** PHAT `±6 dB` kazanç/eğimi yutar (`0,02–0,03°`); birleşik profil (`±3 dB`, `60±%25 Hz`, `15±%15 kHz`, `±5 µs`) `0,49°` (`pent10`) / `0,60°` (`opt_r12`). Faz farkı `≥±20 µs` olunca oda hatası patlar: `±5→0,70°`, `±20→1,78°`, `±40→4,25°`, `±80→11,62°`.
- **16b, DC, $f_s$, kare, hareket (`unmodeled_{a_b_c,d_e_f_g}.txt`):** `−12..-95 dBFS` 16b vs 24b `<0,03°`; `±%25` DC & `+50 dB` (50–300 Hz) uğultu etkisiz (`0,65°`). **`32 kHz`** `48 kHz` ile aynı doğruluk (`0,60°` vs `0,68°`) ve lekeyi (`11,2°` vs `11,0°`) koruyup veriyi %33 azaltır; `16 kHz` lekeyi `15°` yapar. `50 ms` kare `60 °/s` takip gecikmesini `3,12°→1,56°` yarılar; `200 ms` `120 °/s`'de hüzmeyi `10,2°→17,9°` bulanıklaştırır.
- **RT60 & Paralaks:** `6×5×3 m` `0,2→1,0 s` `%0` başarısızlık (`pent10` `0,35°→0,83°`, PSL `−8,8→−6,6 dB`); `12×10×5 m` hol (`1,0 s`) `0,24°`. Paralaks $\Delta\theta=\arctan(h/d)$ simülasyonla `≤0,06°` örtüşür: `5 cm` yukarı `0,5 m`'de **`5,71°` (~60 px)**, `2 m`'de `1,43°` (`3 cm` `0,5 m`'de `3,43°`); `opt_r12` yatay 5 cm `7,25°`. Mesafe kaydırıcısı `u_cam=normalize(d·u_bf-o)` sıfırlar.
- **Yayılı/renkli gürültü (`inband SNR=-10 dB`, `RT60=0,4 s`):** `pent10` `>5°` hata: beyaz `%26,2` (`2,84°`), **yayılı beyaz `%57,5` (`10,19°`)**, **yayılı pembe `%52,5` (`6,25°`)**; yayılı fan PHAT `%11,2` vs `none` `%28,7`. Eşik **`inband SNR ≥ −5 dB`** (`≤%1,2`).
- **İddia ölçümleri (`verify_claims.txt`, `N=100–200`):** **C3** `pent10` `%78,0 [%71,8–%83,2]` vs `opt_r12` `%74,5 [%68,0–%80,0]` (`circle10` `%38,5`). **C4** `pent10` `ch1=1,61°`, `ch0=0,02°`, `pair=2,69°`, `k=2=5,41°`; `tri8` `3,45°`; `opt_r12 k=2=12,48°`. **C5** 5 mm 2B `0,30°`/`0,48°` vs **3B ($z$)** `pent10` **`1,21°`/p90 `2,12°`**, `tri8` **`1,89°`/p90 `3,69°`**; `±3 dB` `0,01–0,05°`. **C6** `pent10` 4/7 kHz dar `6,23°/24,35°`, sürekli PHAT **`13,29°/25,85°`** (`PSL -1,16/-0,58 dB`; `t=0` basamak artefaktı `1,0–1,8°`). **C8** `opt_r12` **`%44,0 [%37,3–%50,9]`**, `pent12` `%42,0`, `pent10` `%26,0` (3B 12–20° **`%11,5`** vs `%43,5`); `pent15` `%41,5`, `pent20` **`%31,5`**. **C11** `−4 dB` alan: `tri8` `%49,0→%6,0`, `pent10` `%33,9→%4,4`.

### Kaynaklar
`research/sim-gaps/logs/{unmodeled_a_b_c,unmodeled_d_e_f_g,verify_claims}.{txt,json}`, `research/sim-gaps/*.png` (7 grafik), `@hw-uno-q` DS-INMP441.

### Güven
**Yüksek** (`N=80–200`, 5 tohum, %95 GA). **Orta:** ISM makine kırınımı içermez; INMP441 fazı donanımda ölçülmeli.

### Öneri
`16-bit + 32 kHz + 50 ms`; **$z$ `≤1–2 mm`**; kamera `h≤3 cm` + mesafe kaydırıcısı; README C3/C5/C8 revizyonu.

---

## 6. Performans (@perf)

### Soru
`acam.Beamformer.process` darboğazı, sayısal denk (`≤10⁻⁴`) `FastBeamformer` hızlanması ve UNO Q (QRB2210) 10 FPS fizibilitesi (**C10**).

### Yöntem
Ryzen 5 7500F (AVX-512, OpenBLAS 0.3.34) 18 konfigürasyon (25–30 tekrar) ve 4 varyantta `88` `pytest` senaryosu ölçüldü. UNO Q tahminleri EEMBC CoreMark (`25.550`), PassMark QCM2290, RPi 3 Cortex-A53 vekilleri ve 512 KB L2 / LPDDR4X (`2,8–7,0 GB/s`) roofline modeliyle `(tahmin)` edildi (sistem yükü: `20/35/50 ms`).

### Bulgular
- **Darboğaz (`baseline_summary.md`):** `48×36, nfft=512, 100 ms, 1T` = **`2,665 ms`** (`p95=3,284`, `default_mt=2,691 ms`); **`2,230 ms` (%84,9)** tek `np.einsum` (`STFT 0,243`, `CSM 0,140`, `PHAT 0,015 ms`). `64×48, 1024`'te `einsum` %98,3 (`28,190 ms`).
- **Ablasyon (`48×36, nfft=512, 100 ms`, `compare_summary.md`, `88 passed in 3.75s`):**

| Varyant | 1T Med (ms) | 4T Med (ms) | Hızlanma (temiz `2,665` / koşu) | Maks. Hata | Tablo |
|---|---:|---:|---|---:|---:|
| `orig` | 4,985 *(2,665 temiz)* | 3,171 | `1,00×` / `1,00×` | `0,00e+00` | 6.075 KB |
| `fft_csm_only` | 4,928 | 5,035 | `~1,1× (tahmin)` / `1,01×` | `8,29e-08` | 6.075 KB |
| `blas_complex` | 2,496 | 2,280 | `1,07×` / `2,00×` | `1,66e-07` | 12.150 KB |
| **`hermitian_gemv`** | **0,321** | **0,175** | **`8,30×`** (`4T:15,2×`) / **`15,54×`** | `2,49e-07` | 15.188 KB |
| **`gcc_ifft_L8`** | **0,346** | **0,350** | **`7,70×`** / **`14,40×`** | `2,98e-06` | **986,5 KB** |

  Tüm ızgaralar (`100 ms, 1T`): `64×48, 512`: `24,2×/31,6×` (`0,451 ms`); **`64×48, 1024`**: **`52,3×/65,5×`** (`0,539 ms`, `1,86 MB` vs `54,0 MB`). `default_mt` yükünde OpenBLAS çekişmesi `hermitian_gemv` p95'ini `0,43→32,55 ms` sıçratırken `gcc_ifft_L8` deterministik (`0,354 ms`) kalır.
- **UNO Q (`1T`, `100 ms`) Tahmini `(tahmin)` (`unoq_projection.md`):**

| Izgara, `nfft` | Yöntem | UNO Q 1Ç `(tahmin)` (İyi/**Bek**/Kötü ms) | Sistem FPS `(tahmin)` | 10 FPS (Bek/Kötü) |
|---|---|---:|---:|---|
| `48×36, 512` | `orig` | `32,0 / 48,0 / 74,6` | `19,2 / 12,1 / 8,0` | Sınırda / **HAYIR** |
| **`48×36, 512`** | **`gcc_ifft_L8`** | **`3,5 / 5,1 / 7,4`** | **`42,6 / 25,0 / 17,4`** | **EVET / EVET** |
| `48×36, 512` | `hermitian_gemv` | `4,6 / 6,8 / 10,9` | `40,6 / 23,9 / 16,4` | **EVET / EVET** |
| `64×48, 512/1024` | `orig` vs `gcc_ifft_L8` | `196,5 / 507,4` vs **`6,6 / 7,9`** | `4,3 / 1,8` vs **`24,0 / 23,3`** | HAYIR / **EVET** |

### Kaynaklar
`research/perf/*.py`, `research/perf/logs/{baseline_summary,compare_summary,unoq_projection}.md`, `pytest.log`; web (`2026-11-22`): `https://docs.arduino.cc/hardware/uno-q/`, `https://www.eembc.org/coremark/scores.php`, `https://www.cpubenchmark.net/`, `https://www.roylongbottom.org.uk/Raspberry%20Pi%20MP%20Benchmarks.htm`, `https://docs.scipy.org/doc/scipy/reference/fft.html`.

### Güven
**Yüksek** (x86_64 & `88/88` denklik). **Orta** (UNO Q tahmini `±%40–55`).

### Öneri
UNO Q'da `FastBeamformer(cfg, method="gcc_ifft", ifft_oversample=8)` + `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`; MCU-CSM ile Linux `from_csm` `~2–4 ms` `(tahmin)`. Kartta `bench_compare.py --quick` koşun.

---

## 7. Önerilen kod değişiklikleri

| Patch | Ne değiştiriyor | Neden | Test sonucu |
|---|---|---|---|
| `dsp-audit-fixes.diff` (`acam/beamformer.py:121–133`) | `peak()` `den=(a-b)+(cc-b)`, `den>=0`, `[-0.5,0.5]`, `W>1`/`H>1` | `1×1`/1B `0/0→NaN` ve `float32` plato taşmasını önler | Temiz kopya `git apply` OK; `19 passed`; `1×1` & sıfır `PASS` (`patch_verify.log`) |
| `dsp-audit-fixes.diff` (`experiments/optimize_layout.py:119–128`) | Merkezleme yalnızca `feasible` ise; `best_m=evaluate(best_pos)` | `opt_r12_*.json` kısıt ihlali ve `+2,0 dB` sahte yan lobu düzeltir | `feasible==True`, metrik farkı `<1e-6` (`patch_verify.log`) |
| `dsp-audit-fixes.diff` (`experiments/front_back.py:46–51`) | `room_dim=(6.0, 6.0, 3.0)` ekler | Ön kaynakların duvara `0,37 cm` yapışması & `(0°,0°)` `ValueError` | `(0°,0°)` hatasız `(6,4800)` (`patch_verify.log`) |

**İsteğe bağlı PR:** `research/perf/fast_beamformer.py` (`8–65×` hızlanma, `88/88` test, `≤3,5e-6` fark) + `csm()` DC çıkarma / STFT-PHAT / SFM bayrağı / paralaks kaydırıcısı.

---

## 8. Çelişkiler ve açık sorular

- **C2 (`pent10` & bozuk JSON):** `pent10` 20 cm'de yerel optimum değil (SA `−11,646 dB`, Pareto baskın); `optimize_layout.py:123–125` `opt_r12_*.json`'ı bozmuş.
- **C3 & C8 (`n=24` vs `N=200`):** S4 `%87 vs %70` → `%78,0 vs %74,5`; S3 `%58` → `%44,0` (`pent10` 3B `%11,5`); CLEAN-SC Rayleigh kısıtlı.
- **C5, C9, C10, C11:** 5 mm $z$ hatayı 4× artırır (`1,21°`/`1,89°`); UNO Q üst header 2 SAI `SD` (`PE3` JMISC) & Bridge `115200` yetersiz; `orig` UNO Q'da kırılgan (`48–75 ms` `(tahmin)`), `FastBeamformer` şart; küçük kaçaklar ultrasonik (`15–60+ kHz`).
- **DSP:** CSM-PHAT kısmi bantta 3,7× hata & PSD kaybı (`min_eig=-1,998 @ 0 dB`, `-1,746 @ -6 dB`); `remove_diag=True` yan lobu ~4,2 dB aşağı (`−6,12→−10,30 dB`) gösterir; `front_back.py:49` duvar bug'ı.
- **Açık saha soruları:** `ABX00162-schematics.pdf` görsel `PE3/PC12/PG5` teyidi; `spidev0.0` 10–16 MHz DMA kaybı; 8× INMP441 gerçek faz/kazanç; QRB2210 gerçek ms & termal kısma; gerçek nozül 3–10 kHz SNR & arka sünger bastırması.

---

## 9. Doğrulama (@verifier)

Bağımsız doğrulama iki aşamada (`research/verifier/phase1.md`, `research/verifier/logs/*`) mevcut repo ve worker dosyaları değiştirilmeden tamamlandı.

**Onaylanan kontroller (GEÇTİ):**
- **Depo & testler:** `git status --short` yalnızca `?? research/`, `git diff --stat` boş (`repo_integrity.log`). `pytest tests research/dsp-audit research/perf -q` → **`129 passed in 10.99s`** (`pytest_all.log`).
- **Betikler (11 adet):** `bandwidth_calc.py` ve `unoq_projection_and_plots.py --quick` mevcut loglarla **0 bayt fark**; `dsp-audit` (3), `perf` (3, `/tmp`) ve `sim-gaps` (4, `/tmp`, 7 PNG) `--quick` koşuları hatasız ve mevcut loglarla tutarlı.
- **Yama:** `research/patches/dsp-audit-fixes.diff` temiz `git archive HEAD` kopyasında `git apply` OK; `pytest tests -q` (`19 passed`) + 4 hedefli sınır testi `PASS` (`patch_verify.log`).
- **Web (11 kaynak) & sayı-log eşleştirmesi:** STM32U585, UNO Q, INMP441, ICS-52000, SPH0641LU4H-1/IM70A135UT, Fluke ii900, FLIR Si2-LD, Eret & Meskell (2012), Sijtsma et al. (2017), Acoular/ODAS/Dudić, EEMBC CoreMark (`25.550`) doğrulandı (`#20` düzeltmesi dahil). `REPORT.md` & `claims_check.csv` (`C1–C11`, RFC 4180) sayı/durum eşleşmesi tam (`audit_report_phase2b.log`).

**Şerh (donanımda ölçüm şart):** UNO Q `FastBeamformer` ms/FPS (`±%40–55`), STM32 MCU-CSM `%12 CPU`, `spidev0.0` ~10 MHz DMA, `ABX00162-schematics.pdf` görsel `PE3/PC12/PG5` teyidi ve 8× INMP441 gerçek faz/kazanç farkı **`(tahmin)` / saha testi gereken** şerhiyle onaylandı.

---

## 10. Yeniden üretme

```bash
python -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt
.venv/bin/python -m pytest tests research/dsp-audit research/perf -q
.venv/bin/python research/hw-uno-q/logs/bandwidth_calc.py
for s in research/dsp-audit/{audit_math_and_sim,verify_c2_layout,verify_c7_front_back}.py \
         research/sim-gaps/exp_{unmodeled_a_b_c,unmodeled_d_e_f_g,verify_claims}.py \
         research/perf/{bench_baseline,bench_compare,unoq_projection_and_plots}.py; do
  .venv/bin/python "$s" --quick
done
.venv/bin/python research/sim-gaps/make_plots.py
REPO=$PWD; rm -rf /tmp/dsp-patch && mkdir -p /tmp/dsp-patch && git archive HEAD | tar -x -C /tmp/dsp-patch
git -C /tmp/dsp-patch apply research/patches/dsp-audit-fixes.diff
(cd /tmp/dsp-patch && "$REPO/.venv/bin/python" -m pytest tests -q)
```
