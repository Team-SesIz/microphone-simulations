# Simülasyon Boşlukları ve İddia Doğrulama Raporu (`sim-gaps`)

## 1. Soru

Mevcut `acam` simülasyonları (yankısız serbest alan ve `RT60 = 0,4 s` dikdörtgen oda, beyaz bağımsız sensör gürültüsü, düzlem içi 2B konum hatası, tek tohumlu küçük örneklem `n = 20–24`) gerçek donanım ve fabrika ortamındaki pek çok etkiyi modellememektedir. Bu çalışmada iki temel soru yanıtlanmaktadır:

1. **Modellenmemiş gerçek dünya etkileri** (`configs/geometry_pent10.json` ve `configs/geometry_opt_r12_w110.json` karşılaştırmalı):
   - (a) Mikrofonlar arası faz/grup gecikmesi, alçak kesim (HPF) ve yüksek frekans yanıt/hassasiyet farkları (TDK InvenSense DS-INMP441 datasheet değerleriyle),
   - (b) 24-bit ve 16-bit nicemleme (C9 veri hattı paketlemesiyle bağlantılı), DC ofset ve alçak frekans uğultusu altında HPF etkisi,
   - (c) Örnekleme hızı (16 / 32 / 48 kHz) ve kare uzunluğu (50 / 100 / 200 ms) arasındaki doğruluk–leke genişliği–yenileme hızı dengesi,
   - (d) Hareket eden kaynaklarda (0–180 °/s) takip hatası ve bulanıklaşma,
   - (e) Yankı süresi RT60 taraması (0,2–1,0 s; standart oda ve büyük fabrika holü),
   - (f) Kamera–mikrofon dizisi paralaksı (3 cm ve 5 cm ofset, 0,5–5 m mesafe; analitik formül, simülasyon doğrulaması ve kalibrasyon gereksinimi),
   - (g) Beyaz sensör gürültüsü yerine yayılı (diffuse, izotropik) ve renkli (pembe $1/f$, fabrika fan/havalandırma) arka plan gürültüsü.
2. **Mevcut README iddialarının (`C3, C4, C5, C6, C8, C11`) bağımsız, çoklu tohumlu ve %95 güven aralıklı yeniden ölçümü.**

---

## 2. Yöntem

- **Kod tabanı bütünlüğü:** `acam/`, `experiments/`, `configs/`, `results/`, `tests/` dizinlerine dokunulmamış; `acam` paketi `sys.path` üzerinden salt-okunur içe aktarılmıştır. Ek bağımlılık gerekmemiştir (`requirements.txt` içindeki `numpy 2.5.5`, `scipy 1.18.1`, `matplotlib 3.11.2`, `pyroomacoustics 0.10.1`).
- **Deney betikleri (tamamı `--quick` destekli):**
  - `research/sim-gaps/common.py`: bootstrap/Wilson %95 güven aralığı (GA), leke/PSL metrikleri, kesirli gecikme, per-mic IIR HPF/LPF, PCM nicemleme, 64 düzlem dalgalı küresel izotropik yayılı gürültü üreticisi (Fibonacci küresi), 8× aşırı örneklemeli zamanla değişen gecikmeli hareketli kaynak simülatörü.
  - `research/sim-gaps/exp_unmodeled_a_b_c.py` → `research/sim-gaps/logs/unmodeled_a_b_c.{json,txt}` (5 tohum `[11, 22, 33, 44, 55]`, serbest alan `N = 125`, yankılı oda `N = 80`).
  - `research/sim-gaps/exp_unmodeled_d_e_f_g.py` → `research/sim-gaps/logs/unmodeled_d_e_f_g.{json,txt}` (5 tohum `[11, 22, 33, 44, 55]`, hareketli `N = 100`, RT60 ve gürültü `N = 80`, paralaks FOV `N = 40`).
  - `research/sim-gaps/exp_verify_claims.py` → `research/sim-gaps/logs/verify_claims.{json,txt}` (5 tohum `[101, 202, 303, 404, 505]`; **C3, C4, C5, C8: `N = 200`**, **C6: `N = 150`**, **C11: `N = 100`**).
  - `research/sim-gaps/make_plots.py` → `research/sim-gaps/*.png` (7 adet Türkçe grafik, her biri < 200 KB).
- **İstatistik:** Sürekli açı hataları (medyan, p90, PSL) için 4000 tekrarlı yüzdelik bootstrap %95 GA; tespit/başarısızlık oranları için %95 Wilson skor GA hesaplanmıştır.
- **Not (asimetrik ağırlık merkezi yanlılığı):** `configs/geometry_pent10.json` ağırlık merkezi `(0,00, 0,00) cm` iken, `configs/geometry_opt_r12_w110.json` ağırlık merkezi `(+0,31, −0,34) cm`'dir (uzaklık `0,46 cm`). Uzak alan varsayımı (`focus_distance=None`) ile 2,0 m mesafede `opt_r12_w110` bu asimetri nedeniyle serbest alanda ~`0,47–0,48°` taban paralaks yanlılığı gösterir; tablolardaki tüm serbest alan karşılaştırmaları bu fiziksel taban göz önüne alınarak yorumlanmıştır.

---

## 3. Bulgular — Bölüm 1: Modellenmemiş Gerçek Dünya Etkileri

### 3.1 (a) Mikrofonlar Arası Faz, Grup Gecikmesi ve Frekans Yanıtı Farkı

**INMP441 datasheet parametreleri (`@hw-uno-q` #7, TDK InvenSense DS-INMP441, erişim: 2026-11-22):**
- Hassasiyet toleransı: `-26 dBFS ±3 dB` (@ 1 kHz, 94 dB SPL); öz gürültü tabanı: `61 dBA SNR` → yaklaşık `-87 dBFS`; AOP: `120 dB SPL`.
- Frekans yanıtı: `60 Hz – 15 kHz` düz (`-3 dB` alt kesim `60 Hz`, üst kesim `15 kHz`; dahili dijital HPF `3,7 Hz @ 48 kHz`).
- Grup gecikmesi: `17,2 / f_s` (`48 kHz`'de `358,3 µs`). Datasheet'te mikrofonlar arası mutlak faz toleransı tablosu verilmemiştir (`doğrulanamadı`); aynı WS ile çoklu kurulum çıkış senkronu `≤ 0,35 ms` olarak belirtilmiştir.

#### Tablo 1a-1: Mikrofonlar arası rastgele grup gecikmesi farkı ($\Delta\tau_m \sim \mathcal{U}[-\Delta, +\Delta]$, 3–10 kHz PHAT, 48 kHz)
*Log: `research/sim-gaps/logs/unmodeled_a_b_c.txt` satır 3–31 (`N = 125` serbest alan, `N = 80` yankılı oda `RT60 = 0,4 s`).*

| Grup gecikmesi yayılımı ($\pm\Delta$) | `pent10` serbest med [GA] / p90 (°) | `pent10` oda med [GA] / p90 (°) | `opt_r12_w110` serbest med [GA] / p90 (°) | `opt_r12_w110` oda med [GA] / p90 (°) |
|---|---|---|---|---|
| ±0 µs (ideal) | 0,02 [0,02–0,03] / 0,07 | 0,56 [0,50–0,67] / 1,17 | 0,47 [0,45–0,50] / 0,63 | 0,58 [0,55–0,66] / 0,88 |
| ±2 µs | 0,18 [0,16–0,21] / 0,31 | 0,63 [0,53–0,73] / 1,17 | 0,49 [0,45–0,53] / 0,71 | 0,55 [0,49–0,64] / 0,88 |
| ±5 µs (tipik MEMS) | 0,45 [0,39–0,52] / 0,79 | 0,70 [0,60–0,84] / 1,35 | 0,55 [0,51–0,63] / 0,99 | 0,63 [0,48–0,75] / 1,05 |
| ±10 µs | 0,90 [0,78–1,05] / 1,58 | 0,99 [0,85–1,26] / 1,85 | 0,86 [0,74–0,97] / 1,43 | 0,84 [0,76–1,02] / 1,52 |
| ±20 µs (~1 örnek @ 48 kHz) | 1,83 [1,58–2,10] / 3,15 | 1,78 [1,44–2,21] / 3,25 | 1,61 [1,35–1,77] / 2,58 | 1,54 [1,34–1,81] / 2,64 |
| ±40 µs (~2 örnek) | 4,70 [3,99–5,07] / 10,92 | 4,25 [3,48–4,74] / 8,25 | 3,62 [3,30–4,44] / 14,75 | 4,03 [3,29–4,58] / 14,87 |
| ±80 µs (~4 örnek) | 12,50 [10,59–15,27] / 25,23 | 11,62 [9,43–13,43] / 26,18 | 12,02 [10,55–14,42] / 26,47 | 9,73 [8,45–11,76] / 24,62 |

#### Tablo 1a-2: Mikrofonlar arası HPF kesim, yüksek frekans eğim/LPF, hassasiyet farkı ve birleşik INMP441 profili (serbest alan, `N = 125`)
*Log: `research/sim-gaps/logs/unmodeled_a_b_c.txt` satır 33–97.*

| Etki / Senaryo | Bant & Ağırlık | `pent10` med / p90 (°) | `opt_r12_w110` med / p90 (°) |
|---|---|---|---|
| HPF kesim farkı: `60 Hz ±%50` (INMP441 alt kesim) | 3–10 kHz, PHAT | **0,03 / 0,08** | 0,49 / 0,63 |
| HPF kesim farkı: `500 Hz ±%30` | 3–10 kHz, PHAT | 0,06 / 0,10 | 0,48 / 0,66 |
| HPF kesim farkı: `2000 Hz ±%30` | 3–10 kHz, PHAT | 0,16 / 0,26 | 0,51 / 0,70 |
| HPF kesim farkı: `60 Hz ±%50` | 500–4000 Hz, PHAT | 0,08 / 0,13 | 0,47 / 0,66 |
| HPF kesim farkı: `500 Hz ±%30` | 500–4000 Hz, PHAT | 0,34 / 0,59 | 0,52 / 0,90 |
| HPF kesim farkı: `1000 Hz ±%30` | 500–4000 Hz, PHAT | 0,56 / 0,94 | 0,66 / 1,13 |
| Saf genlik eğimi: `±6 dB/okt` (sıfır faz) | 3–10 kHz, PHAT / yok | **0,02 / 0,07** vs 0,25 / 0,60 | 0,48 / 0,65 vs 0,47 / 0,79 |
| Minimum-faz 1. der. LPF: `12–18 kHz` (INMP441 ~15 kHz) | 3–10 kHz, PHAT / yok | **0,26 / 0,44** vs 0,27 / 0,46 | 0,50 / 0,82 vs 0,49 / 0,81 |
| Minimum-faz 1. der. LPF: `8–16 kHz` (şiddetli fark) | 3–10 kHz, PHAT / yok | 0,41 / 0,72 vs 0,41 / 0,77 | 0,58 / 1,04 vs 0,59 / 0,97 |
| Hassasiyet toleransı: `±3 dB` / `±6 dB` | 3–10 kHz, PHAT | **0,03 / 0,07** / 0,03 / 0,08 | 0,47 / 0,63 / 0,49 / 0,66 |
| Hassasiyet toleransı: `±3 dB` / `±6 dB` | 3–10 kHz, ağırlıksız | 0,06 / 0,11 / 0,10 / 0,18 | 0,48 / 0,65 / 0,47 / 0,69 |
| **INMP441 birleşik profil** (`±3 dB`, `60±%25 Hz`, `15±%15 kHz`, `±5 µs`) | 3–10 kHz, PHAT / yok | **0,49 / 0,80** vs 0,57 / 0,88 | **0,60 / 1,14** vs 0,64 / 1,13 |

**Yorum:**
- PHAT ağırlıklandırması saf genlik farklarını (`±6 dB` kazanç, `±6 dB/okt` eğim) tamamen yutar (`0,02–0,03°`). Asıl belirleyici **faz / grup gecikmesi farkıdır**.
- INMP441'in gerçekçi alt kesim (`60 Hz ±%50`) ve üst kesim (`12–18 kHz`) saçılımı 3–10 kHz bandında yalnızca `0,03–0,26°` hata üretir; tüm datasheet kusurları ve `±5 µs` faz sapması birleştiğinde bile medyan hata `0,49°` (`pent10`) / `0,60°` (`opt_r12_w110`) ile yankı tabanının altındadır. Buna karşın grup gecikmesi farkı `≥ 20 µs` (1 örnek) düzeyine çıkarsa hata hızla `1,8° → 4,3° → 11,6°` olarak patlar.

---

### 3.2 (b) 24-bit vs 16-bit Nicemleme (C9 Bağlantısı), DC Ofset ve HPF

#### Tablo 1b-1: 24-bit ve 16-bit PCM nicemleme karşılaştırması (3–10 kHz PHAT, 48 kHz, yankılı oda `N = 80`)
*Log: `research/sim-gaps/logs/unmodeled_a_b_c.txt` satır 99–171.*

| Sinyal RMS (dBFS) | INMP441 eşdeğer SPL* | `pent10` 24-bit med / p90 (°) | `pent10` 16-bit med / p90 (°) | `opt_r12_w110` 24-bit med / p90 (°) | `opt_r12_w110` 16-bit med / p90 (°) |
|---|---|---|---|---|---|
| −12 dBFS | 108 dB SPL | 0,63 / 1,20 | 0,63 / 1,20 | 0,65 / 0,95 | 0,65 / 0,95 |
| −40 dBFS | 80 dB SPL | 0,63 / 1,20 | 0,63 / 1,20 | 0,64 / 0,95 | 0,64 / 0,95 |
| −70 dBFS | 50 dB SPL | 0,63 / 1,20 | 0,63 / 1,20 | 0,64 / 0,95 | 0,64 / 0,95 |
| −85 dBFS | 35 dB SPL (öz gürültü sınırı) | 0,63 / 1,20 | 0,62 / 1,17 | 0,64 / 0,95 | 0,64 / 0,95 |
| −90 dBFS | 30 dB SPL (16-bit LSB = −90,3 dBFS) | 0,63 / 1,20 | 0,64 / 1,21 | 0,64 / 0,95 | 0,63 / 0,99 |
| −95 dBFS | 25 dB SPL (1-bit rejimi) | 0,63 / 1,20 | 0,66 / 1,27 | 0,64 / 0,95 | 0,63 / 0,98 |

*\*INMP441 `-26 dBFS @ 94 dB SPL` hassasiyetine göre (`SPL = 120 + dBFS`).*

#### Tablo 1b-2: DC Ofset (`±%1–%25` tam ölçek) ve güçlü alçak frekans uğultusu (+20..+50 dB @ 50–300 Hz) + HPF
*Log: `research/sim-gaps/logs/unmodeled_a_b_c.txt` satır 173–279.*

| Koşul | `pent10` med / p90 (°) | `opt_r12_w110` med / p90 (°) |
|---|---|---|
| DC ofset `±%0` → `±%25` tam ölçek, `rms = −40 dBFS`, `3–10 kHz` (ortalama çıkarılmadan) | **0,02 / 0,07** (değişim yok) | **0,47 / 0,63** (değişim yok) |
| DC ofset `±%0` → `±%25` tam ölçek, `rms = −40 dBFS`, `500–4000 Hz` (ortalama çıkarılmadan) | **0,03 / 0,07** (değişim yok) | **0,50 / 0,64** (değişim yok) |
| Uğultu yok / `+50 dB` (50–300 Hz) + `16-bit @ −12 dBFS`, HPF = `0 / 100 / 500 Hz` | **0,65 / 1,12–1,13** (`>5°`: %0) | **0,55 / 0,91** (`>5°`: %0) |
| Uğultu yok / `+50 dB` (50–300 Hz) + `24-bit @ −12 dBFS`, HPF = `0 / 100 / 500 Hz` | **0,65 / 1,12–1,13** (`>5°`: %0) | **0,55 / 0,91** (`>5°`: %0) |

**Önemli fiziksel sonuçlar (C9 ile doğrudan bağlantılı):**
1. **16-bit paketleme doğruluk kaybı yaratmıyor:** 16-bit adım boyutu `2⁻¹⁵ ≈ −90,3 dBFS` olup INMP441'in kendi akustik gürültü tabanı (`61 dBA SNR → −87 dBFS`) bunun ~3 dB üzerindedir ve doğal titreşim (dither) görevi görür. Dahası Van Vleck ark-sinüs yasası gereği geniş bant gürültüde 1-bit işaret nicemlemesi dahi sıfır geçiş fazını koruduğundan `−95 dBFS`'e kadar `16-bit` ile `24-bit` arasındaki medyan fark `< 0,03°`'dir (`unmodeled_quant_moving_fs.png` sol panel). Dolayısıyla **C9'daki 16-bit paketleme (`9,2 → 4,6 Mbit/s`) sinyal işleme doğruluğu açısından tamamen güvenlidir**; yalnızca tam ölçeğe yakın (`> −6 dBFS`) doyma/kırpma (clipping) önlenmeli ve çok sessiz gelecek nesil sensörlerde (`> 70 dBA SNR`) sabit dijital bit-kaydırma (ör. `<< 4` veya 24-bit) düşünülmelidir.
2. **DC ofset ve alçak frekans uğultusu:** Hann penceresinin DC yan lobları 500 Hz (bin 5+) üzerinde `-60 dB`'den fazla bastırıldığından kırpma oluşmadıkça `±%25` DC ofset ve `+50 dB` (50–300 Hz) uğultu 3–10 kHz beamforming'i bozmamaktadır. Yine de MCU tarafında basit bir 1. derece DC giderici / `100 Hz` HPF eklemek kırpma (clipping) payını korumak ve `csm()` içindeki DC birikimini önlemek için iyi uygulamadır (bkz. `@dsp-audit` #16).

---

### 3.3 (c) Örnekleme Hızı (16 / 32 / 48 kHz) ve Kare Uzunluğu (50 / 100 / 200 ms)

#### Tablo 1c: Örnekleme hızı ve kare uzunluğu karşılaştırması (yankılı oda `RT60 = 0,4 s`, PHAT, `N = 80`)
*Log: `research/sim-gaps/logs/unmodeled_a_b_c.txt` satır 281–329.*

| Konfigürasyon (`fs`, bant, `nfft`) | Kare (ms) / Hız (Hz) | STFT blok | `pent10` SNR 20 dB med/p90 (°) | `pent10` SNR 0 dB med/p90 (°) | `pent10` leke / PSL | `opt_r12` SNR 0 dB med/p90 (°) | `opt_r12` leke / PSL |
|---|---|---|---|---|---|---|---|
| 16 kHz, 2–7,5 kHz, 512 | 50 / 20 Hz | 2 | 0,62 / 1,04 | 0,89 / 1,74 | 15,0° / −8,7 dB | 0,84 / 1,62 | 12,8° / −7,8 dB |
| 16 kHz, 2–7,5 kHz, 512 | 100 / 10 Hz | 5 | 0,95 / 1,62 | 1,16 / 1,83 | 14,9° / −8,8 dB | 0,71 / 1,65 | 13,0° / −8,6 dB |
| 16 kHz, 2–7,5 kHz, 512 | 200 / 5 Hz | 11 | 1,00 / 1,73 | 1,10 / 1,77 | 14,8° / −9,2 dB | 0,86 / 1,66 | 13,0° / −8,6 dB |
| 16 kHz, 3–7,5 kHz, 256 | 100 / 10 Hz | 11 | 1,09 / 1,77 | 1,22 / 2,06 | 13,7° / −6,4 dB | 0,66 / 1,51 | 11,7° / −7,4 dB |
| **32 kHz, 3–10 kHz, 512** | **50 / 20 Hz** | 5 | **0,58 / 0,93** | **0,67 / 1,11** | **10,9° / −7,5 dB** | **0,59 / 1,01** | **9,3° / −7,4 dB** |
| **32 kHz, 3–10 kHz, 512** | **100 / 10 Hz** | 11 | **0,54 / 1,10** | **0,60 / 1,14** | **11,2° / −7,5 dB** | **0,59 / 0,95** | **9,4° / −7,1 dB** |
| 32 kHz, 3–10 kHz, 512 | 200 / 5 Hz | 24 | 0,71 / 1,08 | 0,74 / 1,25 | 11,2° / −7,7 dB | 0,66 / 1,06 | 9,2° / −7,3 dB |
| **48 kHz, 3–10 kHz, 512** | **50 / 20 Hz** | 8 | **0,61 / 1,10** | **0,66 / 1,13** | **10,9° / −7,7 dB** | **0,63 / 0,99** | **9,1° / −7,8 dB** |
| **48 kHz, 3–10 kHz, 512** | **100 / 10 Hz** | 17 | **0,65 / 1,22** | **0,68 / 1,18** | **11,0° / −7,6 dB** | **0,58 / 0,88** | **9,3° / −7,7 dB** |
| 48 kHz, 3–10 kHz, 512 | 200 / 5 Hz | 36 | 0,64 / 1,14 | 0,71 / 1,13 | 11,2° / −7,5 dB | 0,55 / 1,08 | 9,4° / −7,5 dB |

**Yorum:**
- **32 kHz altın orta noktadır!** 48 kHz'den **32 kHz**'e inildiğinde `3–10 kHz` bandı tamamen korunur (Nyquist `16 kHz`), konum doğruluğu (`0,54–0,60°` vs `0,65–0,68°`) ve leke çapı (`11,2°` vs `11,0°`) **hiç kaybolmadan** ham veri bant genişliği **%33 azalır** (16-bit 6 kanalda `4,61 → 3,07 Mbit/s`).
- **16 kHz**'e inildiğinde üst bant `7,5 kHz`'e daraldığı için leke çapı `11° → 15°` (+%35) büyür ve hata `0,68° → 1,16°` çıkar — yalnızca ciddi veri hattı daralmasında yedek seçenek olarak uygundur.
- **50 ms (20 Hz) vs 100 ms (10 Hz) vs 200 ms (5 Hz):** 50 ms karede doğruluk `48 kHz`'de (`8` STFT bloğu) ve `32 kHz`'de (`5` blok) 100 ms ile neredeyse aynıdır (`0,66°` vs `0,68°`), buna karşılık yenileme hızı 2× artar ve hareketli kaynak gecikmesi yarıya iner (bkz. Bölüm 3.4). 200 ms kare statik doğrulukta belirgin kazanım getirmezken hareket bulanıklığını şiddetle artırır.

---

### 3.4 (d) Hareket Eden Kaynak (Bulanıklaşma ve Takip Hatası)

#### Tablo 1d: Açısal hız taraması (2,0 m mesafe, 3–10 kHz PHAT, 48 kHz, `N = 100`)
*Log: `research/sim-gaps/logs/unmodeled_d_e_f_g.txt` satır 3–39. `orta_hata`: kare orta anındaki gerçek konuma göre sapma; `son_hata`: kare sonundaki (ekrana yansıtma anındaki) gerçek konuma göre gecikmeli takip hatası; `hW`: yatay −3 dB leke genişliği.*

| Açısal hız (°/s) | Doğrusal hız @ 2 m | Kare (ms) | Kare içi tarama (°) | `pent10` orta med/p90 (°) | `pent10` son med (°) | `pent10` `hW` (°) | `opt_r12` orta med/p90 (°) | `opt_r12` son med (°) | `opt_r12` `hW` (°) |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0,00 m/s | 50 / 100 / 200 | 0,0 | 0,01 / 0,02 | 0,01 | 10,2 | 0,47 / 0,65 | 0,47 | 8,9 |
| 30 (yavaş el taraması) | 1,05 m/s | 50 | 1,5 | 0,03 / 0,06 | **0,78** | 10,2 | 0,51 / 0,66 | 1,01 | 8,9 |
| 30 | 1,05 m/s | 100 | 3,0 | 0,06 / 0,10 | **1,55** | 10,2 | 0,48 / 0,65 | 1,55 | 8,9 |
| 60 (normal pan/yürüyüş) | 2,09 m/s | 50 | 3,0 | 0,06 / 0,12 | **1,56** | 10,2 | 0,49 / 0,66 | 1,82 | 8,9 |
| 60 | 2,09 m/s | 100 | 6,0 | 0,12 / 0,21 | **3,12** | 10,2 | 0,49 / 0,75 | 3,08 | 8,9 |
| 60 | 2,09 m/s | 200 | 12,0 | 0,16 / 0,33 | 6,08 | 10,2 | 0,53 / 0,78 | 6,02 | 8,9 |
| 120 (hızlı pan) | 4,19 m/s | 50 | 6,0 | 0,11 / 0,25 | **3,10** | 10,2 | 0,52 / 0,74 | 3,31 | 8,9 |
| 120 | 4,19 m/s | 100 | 12,0 | 0,25 / 0,50 | **6,22** | 10,2 | 0,44 / 0,91 | 6,18 | 8,9 |
| 120 | 4,19 m/s | 200 | 24,0 | **2,72 / 3,79** | 12,63 | **17,9** | **5,60 / 6,41** | 16,53 | **19,1** |
| 180 (çok hızlı) | 6,28 m/s | 50 | 9,0 | 0,20 / 0,38 | **4,68** | 10,2 | 0,44 / 0,78 | 4,60 | 8,9 |
| 180 | 6,28 m/s | 100 | 18,0 | 0,58 / 1,13 | **9,51** | **12,8** | 1,05 / 1,98 | 9,62 | **12,8** |
| 180 | 6,28 m/s | 200 | 36,0 | **8,99 / 10,28** | 20,20 | **28,1** | **10,76 / 11,98** | 28,00 | **29,4** |

**Yorum:**
- Kare içi tarama açısı ($\omega T$) hüzme genişliğinden (`~10°`) küçük kaldığı sürece beamformer kare orta noktasını `< 0,5°` doğrulukla bulur; ancak gerçek zamanlı video bindirmesinde **yarım kare gecikmesi ($\Delta\theta_{\text{gecikme}} \approx \omega T / 2$)** baskındır!
- Normal elde kamera taramasında (`60 °/s`), `100 ms` kare `3,1°` geriden takip ederken `50 ms` kare bunu **`1,56°`**'ye düşürür. `200 ms` karede `120 °/s`'de hüzme `10,2° → 17,9°` (+%75) bulanıklaşır ve orta hata `2,7–5,6°`'ye fırlar. Elde taşınan prototip için **50–100 ms kare (mümkünse %50 örtüşmeli 50 ms güncelleme)** önerilir.

---

### 3.5 (e) Yankı Süresi (RT60) Taraması: 0,2 s – 1,0 s

#### Tablo 1e: RT60 taraması (3–10 kHz, 2 m, SNR 20 dB, 48 kHz; `std_6x5x3`: `N = 80`, `hall_12x10x5`: `N = 40`)
*Log: `research/sim-gaps/logs/unmodeled_d_e_f_g.txt` satır 41–73; grafik: `research/sim-gaps/rt60_sensitivity.png`.*

| Oda & RT60 | `pent10` PHAT med [GA] / p90 (°) | `pent10` ağırlıksız med / p90 (°) | `pent10` PHAT PSL (dB) | `opt_r12` PHAT med [GA] / p90 (°) | `opt_r12` ağırlıksız med / p90 (°) | `opt_r12` PHAT PSL (dB) | `>5°` hata |
|---|---|---|---|---|---|---|---|
| 6×5×3 m, `0,2 s` | 0,35 [0,29–0,40] / 0,65 | 0,41 / 0,71 | −8,8 | 0,50 [0,45–0,55] / 0,74 | 0,50 / 0,75 | −9,0 | %0,0 |
| 6×5×3 m, `0,4 s` | 0,62 [0,56–0,72] / 1,15 | 0,69 / 1,35 | −7,9 | 0,49 [0,40–0,60] / 1,02 | 0,51 / 1,05 | −7,9 | %0,0 |
| 6×5×3 m, `0,6 s` | 0,77 [0,62–0,97] / 1,45 | 0,86 / 1,66 | −7,2 | 0,60 [0,47–0,68] / 1,03 | 0,66 / 1,08 | −7,0 | %0,0 |
| 6×5×3 m, `0,8 s` | 0,73 [0,63–0,89] / 1,42 | 0,79 / 1,70 | −6,8 | 0,65 [0,50–0,78] / 1,23 | 0,69 / 1,30 | −6,7 | %0,0 |
| 6×5×3 m, `1,0 s` | **0,83 [0,60–1,00] / 1,56** | 0,93 / 1,80 | **−6,6** | **0,61 [0,52–0,75] / 1,05** | 0,65 / 1,25 | **−6,6** | **%0,0** |
| 12×10×5 m hol, `0,4 s` | 0,17 [0,13–0,19] / 0,27 | 0,17 / 0,29 | −8,8 | 0,49 [0,40–0,55] / 0,65 | 0,49 / 0,66 | −8,9 | %0,0 |
| 12×10×5 m hol, `0,8 s` | 0,19 [0,15–0,29] / 0,39 | 0,23 / 0,42 | −8,6 | 0,49 [0,43–0,56] / 0,67 | 0,49 / 0,70 | −8,7 | %0,0 |
| 12×10×5 m hol, `1,0 s` | **0,24 [0,20–0,28] / 0,42** | 0,27 / 0,48 | **−8,6** | **0,43 [0,33–0,49] / 0,63** | 0,43 / 0,65 | **−8,9** | **%0,0** |

**Yorum:**
- Tek geniş bantlı (3–10 kHz) kaynak 2 m mesafede `RT60 = 1,0 s`'ye kadar **her iki geometride de %0 başarısızlık (`> 5°`)** ile bulunur; medyan hata `0,35° → 0,83°` (`pent10`) ve `0,50° → 0,61°` (`opt_r12_w110`) bandında kalır.
- **Asıl bozulma harita kontrastındadır (PSL):** Küçük odada (`6×5×3 m`) RT60 `0,2 → 1,0 s` artınca en yüksek yan lob `-8,8 → -6,6 dB` (`+2,2 dB` kötüleşme) yükselir; yani `to_display(..., 6 dB)` aralığında yansıma hayaletleri görünmeye başlar (`4 dB` varsayılan aralık güvenlidir).
- **Büyük fabrika holü (`12×10×5 m`):** Aynı `RT60 = 1,0 s`'de oda hacmi `6,7×` büyüdüğü için kritik mesafe $d_c \propto \sqrt{V/\text{RT60}}$ `2,6×` artar; 2 m'deki doğrudan/yankı oranı yükselir ve `pent10` hatası `0,83° → 0,24°` düşer! (Not: `opt_r12_w110` hol içinde asimetrik ağırlık merkezi nedeniyle `~0,43–0,49°` tabanına takılır.)
- PHAT ağırlıklandırması tüm RT60 değerlerinde ağırlıksız (`none`) yönteme göre medyan hatayı %10–15 azaltır ve PSL'yi `0,2–0,4 dB` iyileştirir.

---

### 3.6 (f) Kamera–Dizi Paralaksı (Analitik + Simülasyon Doğrulaması)

**Analitik formül:** Mikrofon dizisinin merkezi orijinde $(0,0,0)$, kamera optik merkezi $\mathbf{o} = (o_x, o_y, 0)$ (ofset $h = \|\mathbf{o}\|$) konumunda ve kaynak $\mathbf{p} = d\,\mathbf{u}$ mesafesinde iken, dizi kaynağı $\mathbf{u} = \mathbf{p}/\|\mathbf{p}\|$ yönünde, kamera ise $\mathbf{u}_{\text{cam}} = (\mathbf{p}-\mathbf{o})/\|\mathbf{p}-\mathbf{o}\|$ yönünde görür. Eksen üstü kaynak ($\mathbf{p}=(0,0,d)$) için bindirme açı hatası ve pinhole görüntü kayması:

$$\Delta\theta(h, d) = \arctan\!\left(\frac{h}{d}\right), \qquad \frac{\Delta\text{px}}{N_{\text{px}}} = \frac{h/d}{2\tan(\text{FOV}/2)}$$

#### Tablo 1f: Kamera–dizi paralaksı — analitik vs `pent10` ve `opt_r12_w110` simülasyonu (`640×480`, HFOV=60°, VFOV=45°)
*Log: `research/sim-gaps/logs/unmodeled_d_e_f_g.txt` satır 75–127; grafik: `research/sim-gaps/camera_parallax.png`.*

| Ofset | Mesafe $d$ (m) | Analitik $\Delta\theta$ (°) | Analitik % FOV / piksel | `pent10` sim. FOV med (°) / px | `pent10` 2 m kalib. sonrası (°) | `opt_r12` sim. FOV med (°) | `opt_r12` 2 m kalib. sonrası (°) |
|---|---|---|---|---|---|---|---|
| **3 cm yukarı** | 0,5 | 3,43° | %7,2 VFOV / 34,8 px | 3,45° / 36,0 px | 2,59° | 2,82° | 2,12° |
| 3 cm yukarı | 1,0 | 1,72° | %3,6 VFOV / 17,4 px | 1,71° / 18,1 px | 0,86° | 1,41° | 0,83° |
| 3 cm yukarı | 2,0 | 0,86° | %1,8 VFOV / 8,7 px | 0,85° / 9,0 px | **0,02°** | 0,69° | 0,50° |
| 3 cm yukarı | 3,0 | 0,57° | %1,2 VFOV / 5,8 px | 0,57° / 5,9 px | 0,28° | 0,49° | 0,53° |
| 3 cm yukarı | 5,0 | 0,34° | %0,7 VFOV / 3,5 px | 0,34° / 3,6 px | 0,51° | 0,27° | 0,68° |
| **5 cm yukarı** | 0,5 | **5,71°** | **%12,1 VFOV / 57,9 px** | **5,71° / 60,0 px** | 4,29° | 4,84° | 3,54° |
| 5 cm yukarı | 1,0 | **2,86°** | **%6,0 VFOV / 29,0 px** | **2,86° / 29,7 px** | 1,43° | 2,37° | 1,17° |
| 5 cm yukarı | 2,0 | 1,43° | %3,0 VFOV / 14,5 px | 1,43° / 14,9 px | **0,02°** | 1,19° | 0,46° |
| 5 cm yukarı | 3,0 | 0,95° | %2,0 VFOV / 9,7 px | 0,95° / 10,0 px | 0,47° | 0,77° | 0,74° |
| 5 cm yukarı | 5,0 | 0,57° | %1,2 VFOV / 5,8 px | 0,57° / 6,0 px | 0,85° | 0,49° | 0,99° |
| **5 cm yana** | 0,5 | 5,71° | %8,7 HFOV / 55,4 px | 5,65° / 56,5 px | 4,24° | **7,25°**\* | 5,86° |
| 5 cm yana | 2,0 | 1,43° | %2,2 HFOV / 13,9 px | 1,40° / 14,3 px | 0,03° | **1,84°**\* | 0,51° |

*\*`opt_r12_w110` için `side_5cm`'de `7,25°` (`on_axis_ff = 7,15°`, `on_axis_foc = 5,52°`) çıkmasının nedeni dizinin ağırlık merkezinin `(+0,31, −0,34) cm` kayık olmasıdır; bu kayma dikey ofsetle kısmen sönümlenirken (`4,84°`) yatay ofsetle toplanarak yakın mesafe hatasını artırır.*

**Kalibrasyon gerekli mi? — Net yanıt:**
- Simülasyon `pent10`'da analitik formülle `≤ 0,06°` hassasiyetle örtüşür (`0,5 m`'de `5,71°` vs `5,71°`).
- **2–5 m mesafede (fabrika koridoru taraması):** 3 cm ofsette `0,34–0,86°` (`%0,7–1,8 VFOV`), 5 cm ofsette `0,57–1,43°` (`%1,2–3,0 VFOV`). Bu sapma `~11°` leke çapının (`~5,5°` yarıçap) çok altındadır; **karmaşık stereo/derinlik kalibrasyonu gerekmez**, yalnızca sabit `d = 2 m` kaydırmasıyla 1–5 m aralığında hata `≤ 0,86°` (`3 cm`) / `≤ 1,43°` (`5 cm`) tutulur.
- **0,5–1,0 m yakın incelemede (vana/bağlantı parçası yakından arama):** 5 cm ofsette hata **`5,71°` (`%12,1 VFOV`, `~60 px`)** ile tam yarım hüzme genişliğine ulaşır ve leke vananın dışına kayar! Çözüm çok basittir: (1) USB kamerayı mümkünse merkez mikrofonun arkasına/hemen yanına (`h ≤ 2–3 cm`) monte etmek, (2) web paneline tek bir **mesafe kaydırıcısı (`0,5 / 1 / 2 / 5 m`)** koyup `u_cam = normalize(d * u_bf - o)` (veya `focus_distance = d`) dönüşümünü uygulamak — bu 3 satırlık analitik düzeltme paralaksı sıfırlar.

---

### 3.7 (g) Yayılı (Diffuse) ve Renkli Arka Plan Gürültüsü

#### Tablo 1g-1: Bant içi (3–10 kHz) SNR'a göre gürültü türü karşılaştırması (yankılı oda `RT60 = 0,4 s`, `N = 80`)
*Log: `research/sim-gaps/logs/unmodeled_d_e_f_g.txt` satır 129–273; grafik: `research/sim-gaps/diffuse_colored_noise.png`.*

| Gürültü türü | Bant içi SNR (dB) | Geniş bant SNR (dB) | `pent10` PHAT med / p90 (°) | `pent10` PHAT `>5°` (%) | `pent10` yok med / `>5°` (%) | `opt_r12` PHAT med / `>5°` (%) | `opt_r12` yok med / `>5°` (%) |
|---|---|---|---|---|---|---|---|
| Beyaz sensör (bağımsız) | +20 | +14,7 | 0,72 / 1,16 | %0,0 | 0,78 / %0,0 | 0,65 / %0,0 | 0,66 / %0,0 |
| Beyaz sensör (bağımsız) | 0 | −5,3 | 0,80 / 1,52 | %0,0 | 0,85 / %0,0 | 0,68 / %0,0 | 0,68 / %0,0 |
| Beyaz sensör (bağımsız) | −5 | −10,3 | 1,04 / 2,07 | %0,0 | 0,96 / %0,0 | 0,87 / %0,0 | 0,89 / %0,0 |
| **Beyaz sensör (bağımsız)** | **−10** | −15,3 | **2,84** / 23,87 | **%26,2** | 2,24 / %15,0 | 1,95 / %20,0 | 1,79 / %15,0 |
| **Yayılı beyaz (izotropik)** | 0 | −5,3 | 0,73 / 1,41 | %0,0 | 0,73 / %0,0 | 0,60 / %0,0 | 0,57 / %0,0 |
| Yayılı beyaz (izotropik) | −5 | −10,3 | 1,08 / 2,24 | %1,2 | 1,13 / %1,2 | 0,90 / %0,0 | 0,87 / %0,0 |
| **Yayılı beyaz (izotropik)** | **−10** | −15,3 | **10,19** / 34,34 | **%57,5** | 11,32 / %56,2 | **7,67 / %55,0** | 5,41 / %50,0 |
| Pembe $1/f$ (bağımsız) | −10 | −18,1 | 1,77 / 26,88 | %18,8 | 1,82 / %20,0 | 1,45 / %20,0 | 1,53 / %26,2 |
| **Yayılı pembe ($1/f$)** | **−10** | −18,0 | **6,25** / 36,76 | **%52,5** | 4,22 / %47,5 | **9,77 / %56,2** | 11,98 / %61,3 |
| **Yayılı fan/fabrika** | 0 | −31,8 | 0,71 / 1,26 | %0,0 | 0,82 / %0,0 | 0,57 / %0,0 | 0,61 / %0,0 |
| **Yayılı fan/fabrika** | **−10** | −41,8 | **1,45** / 20,87 | **%11,2** | **2,33 / %28,7** | **0,95 / %11,2** | **2,20 / %42,5** |

#### Tablo 1g-2: Geniş bant SNR referansı (pembe ve fan gürültüsünde 3–10 kHz bant geçişinin koruyuculuğu)
*Log: `research/sim-gaps/logs/unmodeled_d_e_f_g.txt` satır 190–201 ve 262–273.*

| Gürültü türü | Geniş bant SNR | Oluşan 3–10 kHz SNR | `pent10` PHAT med (°) / `>5°` | `opt_r12` PHAT med (°) / `>5°` |
|---|---|---|---|---|
| Yayılı pembe ($1/f$) | 0 dB | +8,1 dB | 0,76° / %0,0 | 0,57° / %0,0 |
| Yayılı pembe ($1/f$) | −10 dB | −1,9 dB | 0,86° / %0,0 | 0,59° / %0,0 |
| Yayılı pembe ($1/f$) | −20 dB | −11,9 dB | **23,67° / %81,2** | **23,61° / %76,2** |
| Yayılı fan/fabrika | −20 dB | **+11,5–12,1 dB** | **0,58° / %0,0** | **0,58° / %0,0** |

**Kritik bulgular:**
1. **Yayılı gürültü, beyaz sensör gürültüsünden çok daha yıkıcıdır:** Eşit bant içi SNR (`−10 dB`) düzeyinde `pent10`'da başarısızlık (`> 5°`) bağımsız beyaz gürültüde `%26,2` (`med 2,84°`) iken, küresel yayılı beyaz gürültüde **`%57,5` (`med 10,19°`)** ve yayılı pembe gürültüde **`%52,5` (`med 6,25°`)** seviyesine fırlar! Nedeni: `remove_diag = True` yalnızca kanallar arası ilintisiz sensör gürültüsünü temizler; yayılı akustik alanın kanallar arası $\text{sinc}(2\pi f d_{ij}/c)$ uzamsal koheransı köşegen dışındaki elemanlarda kalır.
2. **PHAT, renkli fan gürültüsünde ağırlıksız yöntemi açıkça yener:** Yayılı fan gürültüsünün 3–10 kHz içindeki dik azalan eğiminde (3 kHz'de yüksek, 10 kHz'de zayıf gürültü), `inband SNR = −10 dB`'de PHAT tüm frekans binlerini eşitleyip daha temiz olan üst binlerden (6–10 kHz) yararlanır (`%11,2` hata oranı); ağırlıksız `none` ise gürültülü 3–4 kHz binlerine takılır (`pent10`: `%28,7`, `opt_r12`: `%42,5`).
3. **Bant içi SNR eşiği:** Gerçek yayılı arka plan gürültüsünde güvenilir çalışma eşiği **`inband (3–10 kHz) SNR ≥ −5 dB`**'dir (`−5 dB`'de hata oranı `≤ %1,2`). Fabrika fanı/motoru gibi alçak frekans ağırlıklı kaynaklar toplamda kaçağı `20 dB` bastırsa bile (`broadband SNR = −20 dB`) 3–10 kHz bandında `+12 dB` SNR kaldığından harita temiz çıkar (`0,58°`).

---

## 4. Bulgular — Bölüm 2: Mevcut İddiaların Bağımsız Yeniden Ölçümü (`C3, C4, C5, C6, C8, C11`)

### Özet Hüküm Tablosu

| İddia | README İddiası | Bağımsız Yeniden Ölçüm (`N = 100–200`, 5 tohum, %95 GA) | Hüküm |
|---|---|---|---|
| **C3** | FOV dışında güçlü kaynak varken içerideki −6 dB kaynak: `pent10` **%87** vs `opt R≤12` **%70** | `pent10`: **%78,0** [%71,8–%83,2]; `opt_r12_w110`: **%74,5** [%68,0–%80,0] (`N = 200`). Sıralama doğru ama %87 GA dışında ve +17 puanlık fark istatistiksel olarak anlamlı olmayan **+3,5 puana** düştü! | **`KISMEN`** |
| **C4** | 1 kanal 1 örnek kayık: 6 mik `~1,6°`, 4 mik `~3,4°`; 1 I2S stereo çifti 1 örnek geç: `~2,7°` | `pent10` `ch1`: **1,61°** [1,61–1,62°], `tri8`: **3,45°** [3,44–3,45°], `pent10` `pair_1_2`: **2,69°** [2,68–2,69°] (`N = 200`). (Ek bulgu: merkez `ch0` kayması `0,02°`, `opt_r12` 2 örnek çifti `12,48°`.) | **`DOGRULANDI`** |
| **C5** | 5 mm montaj hatası `~0,3°`; ±3 dB kazanç farkı önemsiz | 2B düzlem içi 5 mm: `pent10` **0,30°** [0,28–0,33°], `tri8` **0,48°** [0,43–0,55°]; ±3 dB kazanç: **0,01°** (PHAT) / **0,05°** (yok). **Ancak** düzlem dışı ($z$) dahil **3B 5 mm** sapmada hata 4× artar: `pent10` **1,21°** (p90 **2,12°**), `tri8` **1,89°** (p90 **3,69°**). | **`KISMEN`** |
| **C6** | Tek frekanslı tonlar (4 ve 7 kHz): hata **5–27°**, yan lob **~0 dB** | Dar/ağırlıksız (S7): `pent10` 4 kHz **6,23°** (`−3,39 dB`), 7 kHz **24,35°** (`−0,81 dB`). Sürekli durum operasyonel `3–10 kHz PHAT`: `pent10` **13,29°** (`−1,16 dB`) / **25,85°** (`−0,58 dB`), `opt_r12` **23,77°** / **20,39°** (`N = 150`). | **`DOGRULANDI`** |
| **C8** | 12–20° arayla, biri −6 dB iki kaynak güvenilir ayrılmıyor; en iyi **%58** (`opt R≤12`) | Orijinal azimut örneklemesi (`N = 200`): `opt_r12_w110` **%44,0** [%37,3–%50,9] (%58 GA dışında!), `pent12` **%42,0** [%35,4–%48,9], `pent10` **%26,0** [%20,4–%32,5]. Gerçek 3B 12–20° ayrımda `pent10` **%11,5**'e düşerken `opt_r12` **%43,5**'te kalır. | **`KISMEN`** |
| **C11** | 500–4000 Hz'de leke görüntünün yarısını kaplıyor; 3–10 kHz çok daha dar | Oda PHAT (`N = 100`): `tri8` (4m) 500–4000 Hz yatay **%59,6 HFOV**, 2B görünür `−4 dB` alan **%49,0 FOV** (`none`: %53,1) vs 3–10 kHz **%6,0 FOV**! `pent10` 500–4000 Hz yatay **%51,1 HFOV**, dikey **%65,7 VFOV**, `−4 dB` alan **%33,9 FOV** vs 3–10 kHz **%4,4 FOV**. *(Gerçek fabrika ultrasonik sınırı için `@lit-review` #8 notu aşağıda.)* | **`DOGRULANDI`** |

---

### 4.1 C3 — FOV Dışı Güçlü Kaynak Varken İçerideki −6 dB Kaynak (`KISMEN`)
*Log: `research/sim-gaps/logs/verify_claims.txt` satır 3–9 (`N = 200`, 5 tohum × 40); grafik: `claims_c3_c6_c8_summary.png` sol.*

| Geometri | 20 dB sensör gürültüsü | Doğru tespit (`k / N`) | Oran (%) | %95 Wilson GA | Tohum bazlı oranlar (5 × 40) | README iddiası |
|---|---|---|---|---|---|---|
| `pent10` | Hayır (S4 orijinal) | **156 / 200** | **%78,0** | **[%71,8, %83,2]** | %77,5, %77,5, %72,5, %82,5, %80,0 | %87 *(GA dışı!)* |
| `opt_r12_w110` | Hayır (S4 orijinal) | **149 / 200** | **%74,5** | **[%68,0, %80,0]** | %70,0, %65,0, %75,0, %80,0, %82,5 | %70 *(GA içi)* |
| `pent12` | Hayır (S4 orijinal) | 139 / 200 | %69,5 | [%62,8, %75,5] | %72,5, %75,0, %57,5, %67,5, %75,0 | %66 |
| `circle10` | Hayır (S4 orijinal) | 77 / 200 | %38,5 | [%32,0, %45,4] | %37,5, %45,0, %37,5, %30,0, %42,5 | %45 |
| `pent10` | Evet (20 dB) | 165 / 200 | %82,5 | [%76,6, %87,1] | %72,5, %75,0, %90,0, %85,0, %90,0 | — |
| `opt_r12_w110` | Evet (20 dB) | 153 / 200 | %76,5 | [%70,2, %81,8] | %85,0, %77,5, %77,5, %77,5, %65,0 | — |

**Değerlendirme:** README'deki `%87 vs %70` (+17 puan) farkı `n = 24` tek tohum (`21/24 = %87,5`) küçük örneklem dalgalanmasından kaynaklanmaktadır. `N = 200`'de `pent10` (`%78,0`) hâlâ birincidir ve merkezsiz `circle10`'u (`%38,5`) ikiye katlar; ancak `opt_r12_w110` (`%74,5`) ile farkı yalnızca **+3,5 puan** olup %95 GA'lar geniş ölçüde örtüşmektedir. `pent10` seçimi hâlâ simetri, 20 cm çerçeve ve yakın mesafe yanlılıksızlığı nedeniyle mantıklıdır, fakat "S4'te açık ara üstün (+17 puan)" gerekçesi istatistiksel olarak zayıflamıştır.

---

### 4.2 C4 — Senkron Kayması Duyarlılığı (`DOGRULANDI`)
*Log: `research/sim-gaps/logs/verify_claims.txt` satır 11–53 (`N = 200` serbest alan, `N = 100` yankılı oda); grafik: `c4_c5_distributions.png` sol.*

| Geometri | Ortam | Kayma modu (`k` örnek @ 48 kHz) | Medyan [95% GA] (°) | p90 [95% GA] (°) | README iddiası |
|---|---|---|---|---|---|
| `pent10` (6m) | Serbest | `ch1` (dış mik), `k = 1` (20,8 µs) | **1,61** [1,61–1,62] | 1,64 [1,64–1,65] | ~1,6° |
| `pent10` (6m) | Oda | `ch1`, `k = 1` | 1,75 [1,67–1,85] | 2,31 [2,18–2,58] | — |
| `pent10` (6m) | Serbest | `ch0_center` (merkez mik), `k = 1` | **0,02** [0,01–0,02] | 0,05 [0,04–0,05] | *(yeni bulgu)* |
| `pent10` (6m) | Serbest | `pair_1_2` (I2S stereo çift), `k = 1` | **2,69** [2,68–2,69] | 2,77 [2,75–2,80] | ~2,7° |
| `pent10` (6m) | Oda | `pair_1_2`, `k = 1` | 2,68 [2,64–2,81] | 3,38 [3,26–3,49] | — |
| `pent10` (6m) | Serbest | `pair_1_2`, `k = 2` (41,7 µs) | **5,41** [5,40–5,42] | 5,52 [5,50–5,56] | 5,4° |
| `pent10` (6m) | Serbest | `random_pair`, `k = 1` | 1,66 [1,65–1,68] | 2,70 [2,68–2,73] | — |
| `opt_r12` (6m) | Serbest | `ch1`, `k = 1` / `pair_1_2`, `k = 1` | 1,11 / 1,34 | 1,22 / 1,51 | — |
| `opt_r12` (6m) | Serbest | `pair_1_2`, `k = 2` | **12,48** [12,39–12,56] | 12,97 [12,88–13,12] | *(yeni bulgu)* |
| `tri8` (4m) | Serbest | `ch1`, `k = 1` / `pair_1_2`, `k = 1` | **3,45** [3,44–3,45] / 3,47 | 3,51 / 3,60 | ~3,4° |
| `tri8` (4m) | Oda | `ch1`, `k = 1` / `pair_1_2`, `k = 1` | 3,79 [3,58–3,98] / 3,50 | 4,72 / 4,98 | — |

**Değerlendirme:** Tüm C4 sayıları `0,01–0,05°` hassasiyetle **doğrulandı**. Ek olarak iki önemli donanım ayrıntısı ortaya çıktı: (1) Merkez mikrofonun (`ch0`) kayması dairesel simetri nedeniyle yön sapması üretmiyor (`0,02°`), ancak dış mikrofonların kayması doğrudan dalga cephesini eğiyor; (2) `opt_r12_w110` 2 örnek I2S hattı kaymasında (`pair_1_2`, `k = 2`) `pent10`'dan iki kat daha sert bozuluyor (`12,48°` vs `5,41°`).

---

### 4.3 C5 — Montaj (5 mm) ve Kazanç (±3 dB) Duyarlılığı (`KISMEN`)
*Log: `research/sim-gaps/logs/verify_claims.txt` satır 55–91 (`N = 200` serbest, `N = 100` oda); grafik: `c4_c5_distributions.png` sağ.*

| Geometri | Ortam | Kusur & Ağırlık | Medyan [95% GA] (°) | p90 [95% GA] (°) | README iddiası |
|---|---|---|---|---|---|
| `pent10` | Serbest | 5 mm **2B** (düzlem içi `dz = 0`), PHAT | **0,30** [0,28–0,33] | 0,64 [0,57–0,68] | ~0,3° |
| `pent10` | Serbest | 5 mm **3B** (`dz` dahil!), PHAT | **1,21** [1,10–1,33] | **2,12** [1,94–2,45] | *(modellenmemiş!)* |
| `pent10` | Oda | 0 mm / 5 mm 2B / 5 mm **3B**, PHAT | 0,69 / 0,73 / **1,47** | 1,19 / 1,21 / **2,41** | — |
| `opt_r12` | Serbest | 5 mm 2B / 5 mm **3B**, PHAT | 0,54 / **1,00** | 0,94 / **2,16** | — |
| `tri8` (4m) | Serbest | 5 mm 2B / 5 mm **3B**, PHAT | **0,48** [0,43–0,55] / **1,89** | 0,99 / **3,69** | 0,4° (2B) |
| `pent10` | Serbest | `±3 dB` kazanç, PHAT / ağırlıksız | **0,01** [0,01–0,02] / **0,05** [0,05–0,06] | 0,04 / 0,10 | önemsiz (~0°) |
| `tri8` (4m) | Serbest | `±3 dB` kazanç, PHAT / ağırlıksız | **0,03** / **0,07** | 0,07 / 0,15 | önemsiz (~0°) |

**Değerlendirme:** Mevcut simülatörün (`acam/sim.py:74`) `d[:, 2] = 0` varsayımı altında 2B 5 mm montaj (`0,30°`) ve `±3 dB` kazanç (`0,01–0,05°`) iddiaları birebir doğrudur. **Ancak gerçek bir karton veya esnek 3D baskı çerçevede mikrofonların ön-arka ($z$) ekseninde 5 mm eğilmesi**, cepheden gelen dalgada doğrudan $\Delta z \cos\theta \approx \Delta z$ yol farkı (5 mm $\approx 0,7$ örnek!) oluşturduğu için hatayı **4× artırır** (`pent10`: `1,21°`, p90 `2,12°`; `tri8`: `1,89°`, p90 `3,69°`). Çerçeve xy ekseninde gevşek olabilir, fakat **düzlemsellik ($z$ rijitliği ≤ 1–2 mm) kesinlikle korunmalıdır** — bu nedenle hüküm **`KISMEN`**'dir.

---

### 4.4 C6 — Tek Frekanslı Tonlar: 4 kHz ve 7 kHz (`DOGRULANDI`)
*Log: `research/sim-gaps/logs/verify_claims.txt` satır 93–117 (`N = 150`, yankılı oda `RT60 = 0,4 s`); grafik: `claims_c3_c6_c8_summary.png` sağ.*

| Geometri | Ton | Mod | Medyan hata [95% GA] (°) | p90 (°) | Medyan PSL [95% GA] (dB) |
|---|---|---|---|---|---|
| `pent10` | 4 kHz | `narrow_none` (orijinal S7) | **6,23** [5,13–7,33] | 29,76 | −3,39 [−3,88, −2,74] |
| `pent10` | 4 kHz | `wide_phat_ss` (gerçek sürekli ton, 3–10 kHz PHAT) | **13,29** [11,39–17,59] | 35,98 | **−1,16** [−1,40, −0,79] |
| `pent10` | 4 kHz | `wide_phat` *(t=0 basamak artefaktı!)* | *1,83* [1,51–2,12] | *4,75* | *−5,62* |
| `pent10` | 7 kHz | `narrow_none` (orijinal S7) | **24,35** [18,26–26,96] | 34,33 | **−0,81** [−0,95, −0,66] |
| `pent10` | 7 kHz | `wide_phat_ss` (gerçek sürekli ton, 3–10 kHz PHAT) | **25,85** [21,44–28,01] | 37,13 | **−0,58** [−0,78, −0,48] |
| `pent10` | 7 kHz | `wide_phat` *(t=0 basamak artefaktı!)* | *1,00* [0,86–1,08] | *1,97* | *−3,79* |
| `opt_r12` | 4 kHz | `narrow_none` / `wide_phat_ss` | **12,77** / **23,77** | 37,79 / 39,93 | −1,34 / **−0,93** |
| `opt_r12` | 7 kHz | `narrow_none` / `wide_phat_ss` | **17,15** / **20,39** | 38,88 / 36,32 | −0,67 / **−0,71** |
| `tri8` (4m) | 7 kHz | `narrow_none` / `wide_phat_ss` | **19,31** / **22,51** | 39,80 / 41,96 | **−0,01** / −0,87 |

**Değerlendirme ve metodolojik keşif:** C6 (`5–27°` hata ve `~0 dB` hayalet yan loblar) hem orijinal dar bant kurulumda hem de gerçek sürekli durum (steady-state) operasyonel `3–10 kHz PHAT` modunda tamamen **doğrulandı** (`pent10`: `6,2–25,9°`, PSL `-0,58 dB`!). Ayrıca önemli bir **simülasyon artefaktı** yakalandı: `simulate_room` içine doğrudan `t = 0`'da başlayan kısa bir sinüs (`wide_phat`) verildiğinde, başlangıç basamağının geniş bant geçici rejimi PHAT tarafından tüm 75 bine yükseltilerek yapay `1,0–1,8°` doğruluk üretiyor; sürekli fabrika uğultusunda (`wide_phat_ss`) bu geçici rejim olmadığı için sistem gerçekten çökmektedir (`13,3–25,9°`).

---

### 4.5 C8 — Yakın İki Kaynak (12–20°, Biri −6 dB) ve Açıklık Sınırı (`KISMEN`)
*Log: `research/sim-gaps/logs/verify_claims.txt` satır 119–129 ve `verify_claims.json` (`N = 200`); grafik: `claims_c3_c6_c8_summary.png` orta.*

| Geometri | Açıklık $D$ (cm) | Örnekleme & Ağırlık | Doğru ayrım (`k / N`) | Oran (%) | %95 Wilson GA | 12–14° / 14–16° / 16–18° / 18–20° / >20° oranları |
|---|---|---|---|---|---|---|
| `pent10` | 19,0 | Orijinal azimut (`mean3D=18,3°`), PHAT | 52 / 200 | **%26,0** | **[%20,4, %32,5]** | %0 / %2,5 / %18,8 / %26,8 / %55,4 |
| `pent10` | 19,0 | **Gerçek 3B 12–20°** (`mean3D=16,1°`), PHAT | 23 / 200 | **%11,5** | **[%7,8, %16,7]** | %0 / %3,9 / %10,9 / %31,2 / — |
| `pent10` | 19,0 | Orijinal azimut, ağırlıksız | 44 / 200 | %22,0 | [%16,8, %28,2] | %6,7 / %0 / %2,9 / %18,6 / %49,3 |
| `opt_r12_w110` | 23,1 | Orijinal azimut (`mean3D=18,2°`), PHAT | **88 / 200** | **%44,0** | **[%37,3, %50,9]** | %50,0 / %48,4 / %46,9 / %50,0 / %31,5 |
| `opt_r12_w110` | 23,1 | **Gerçek 3B 12–20°** (`mean3D=15,9°`), PHAT | **87 / 200** | **%43,5** | **[%36,8, %50,4]** | %35,3 / %44,6 / %53,3 / %41,7 / — |
| `opt_r12_w110` | 23,1 | Orijinal azimut, ağırlıksız | 97 / 200 | %48,5 | [%41,7, %55,4] | %52,0 / %56,2 / %46,2 / %43,6 / %47,7 |
| `pent12` | 22,8 | Orijinal azimut, PHAT | 84 / 200 | **%42,0** | **[%35,4, %48,9]** | %30,0 / %19,0 / %42,5 / %60,4 / %52,5 |
| `circle10` | 20,0 | Orijinal azimut, PHAT | 18 / 200 | %9,0 | [%5,8, %13,8] | — |
| `pent15_ap28` | 28,5 | Orijinal azimut, PHAT | 83 / 200 | **%41,5** | [%34,9, %48,4] | %47,1 / %41,7 / %48,8 / %42,2 / %33,9 |
| `pent20_ap38` | 38,0 | Orijinal azimut, PHAT | 63 / 200 | **%31,5** | [%25,5, %38,2] | %42,9 / %34,3 / %22,2 / %44,2 / %21,1 |

**Kritik bulgular (README ile çelişki ve açıklık sınırı):**
1. **%58 iddiası küçük örneklem şişirmesidir:** `opt_r12_w110`'un gerçek oranı `N = 200`'de **`%44,0` [%37,3–%50,9]** olup README'nin **`%58`** (`14/24`) sayısı %95 Wilson GA'nın **tamamen dışındadır**. Üstelik orijinal örneklemede `opt_r12_w110` (`%44,0`) ile düz `pent12` (`%42,0`) istatistiksel olarak eşittir (`@dsp-audit` #16'nın yakaladığı projeksiyon bug'ıyla tutarlı).
2. **Örnekleme kusuru:** `scenarios_6mic.py` yalnızca azimut farkını `12–20°` kısıtlayıp yükseliş açılarını bağımsız çektiği için ortalama 3B ayrım `18,3°`'ye (ve `31°`'ye kadar!) çıkmaktadır. Gerçek 3B ayrım `12–20°` uygulandığında `pent10` **`%11,5`**'e çöker (`12–16°`'de neredeyse `%0–4`, Rayleigh sınırı $1,22\lambda/D \approx 12,8°$ @ 6,5 kHz), oysa `opt_r12_w110` **`%43,5`**'te kalır.
3. **Açıklığı tek başına büyütmek 6 mikrofonda geri teper:** $D = 19,0 \to 23,1\text{ cm}$ geçişinde oran `%26 → %44` yükselir, ancak 6 mikrofonla `pent15` (`28,5 cm`: `%41,5`) ve `pent20` (`38,0 cm`: **`%31,5`**) açıklıklarında mikrofon aralıkları seyrelip yan loblar büyüdüğü için güçlü kaynağın yan lobu −6 dB zayıf kaynağı boğar. 12–20° iki kaynak ayrımı için hem daha büyük açıklık hem daha fazla mikrofon (ör. 16–32+) gerekir (`@lit-review` #8 ile tam uyumlu).

---

### 4.6 C11 — 500–4000 Hz vs 3–10 kHz Leke Boyutu ve FOV Oranı (`DOGRULANDI`)
*Log: `research/sim-gaps/logs/verify_claims.txt` satır 131–155 ve `verify_claims.json` (`N = 100`, yankılı oda `RT60 = 0,4 s`, PHAT); grafik: `c11_band_spot_comparison.png`.*

| Geometri | Bant | Yatay −3 dB genişlik (% HFOV) | Dikey −3 dB genişlik (% VFOV) | 2B −3 dB alanı (% FOV) [GA] | Ekranda görünen `−4 dB` alanı (% FOV) [GA] | Oda medyan hata (°) |
|---|---|---|---|---|---|---|
| `tri8` (4m, 13,9 cm) | **500–4000 Hz** | 35,7° (**%59,6** [59,6–61,7]) | 36,0° (**%80,0** [77,1–82,9]) | %38,7 [38,0–39,4] | **%49,0** [46,9–50,9] *(yok: %53,1)* | 2,04° |
| `tri8` (4m, 13,9 cm) | **3–10 kHz** | 12,8° (**%21,3**) | 12,9° (**%28,6**) | %4,7 [4,4–4,9] | **%6,0** [5,8–6,3] | 1,28° |
| `pent10` (6m, 19,0 cm) | **500–4000 Hz** | 30,6° (**%51,1** [48,9–51,1]) | 29,6° (**%65,7** [65,7–68,6]) | %25,7 [25,2–26,5] | **%33,9** [33,1–34,6] *(yok: %39,2)* | 1,61° |
| `pent10` (6m, 19,0 cm) | **3–10 kHz** | 10,2° (**%17,0**) | 10,3° (**%22,9**) | %3,4 [3,2–3,4] | **%4,4** [4,1–4,5] | 0,72° |
| `opt_r12` (6m, 23,1 cm) | **500–4000 Hz** | 25,5° (**%42,5** [42,5–44,7]) | 24,4° (**%54,3**) | %19,0 [18,7–19,5] | **%25,6** [24,7–26,2] | 1,40° |
| `opt_r12` (6m, 23,1 cm) | **3–10 kHz** | 8,9° (**%14,9**) | 9,0° (**%20,0**) | %2,3 [2,3–2,3] | **%3,1** [3,0–3,1] | 0,61° |

**Değerlendirme:** README'nin H2 (4 mikrofon `tri8`) bağlamındaki "500–4000 Hz'de leke görüntünün yarısını kaplıyor" ifadesi kelimesi kelimesine **doğrulandı**: `to_display(..., 4 dB)` ekran alanı **`%49,0`** (ağırlıksız `%53,1`), yatay genişlik `%59,6 HFOV`, dikey genişlik `%80,0 VFOV`! 6 mikrofonlu `pent10`'da dahi 500–4000 Hz lekesi yatayda FOV'un **%51,1**'ini, dikeyde **%65,7**'sini ve 2B görünür ekranın **%33,9**'unu kaplarken, 3–10 kHz'e geçildiğinde 2B leke alanı **7,7–8,3× küçülerek %3,1–4,4 FOV** seviyesine iner ve oda hatası yarıya düşer (`1,61° → 0,72°`).
*(Çapraz bağlam notu: `@lit-review` #8'in gösterdiği üzere bu doğrulama duyulabilir bant içi leke boyutu ve kontrollü hava nozülü/tıslama demosu içindir; gürültülü fabrikadaki küçük `0,5–1 mm` basınçlı hava kaçaklarının baskın enerjisi 15–60+ kHz ultrasonik bölgededir ve INMP441'in 15 kHz üst kesimi buraya ulaşamaz.)*

---

## 5. Üretilen Grafikler

Tüm grafikler `research/sim-gaps/` altında ve her biri `< 200 KB` boyutundadır:
- [rt60_sensitivity.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/rt60_sensitivity.png) — RT60 (0,2–1,0 s) konum hatası (%95 GA) ve PSL kontrastı (6×5×3 m oda ve 12×10×5 m hol).
- [camera_parallax.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/camera_parallax.png) — Kamera–dizi paralaksı analitik vs simülasyon (3 cm / 5 cm ofset, 0,5–5 m, sabit 2 m kalibrasyon etkisi).
- [diffuse_colored_noise.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/diffuse_colored_noise.png) — Beyaz sensör, yayılı beyaz, pembe ($1/f$) ve yayılı fan gürültüsünde bant içi SNR taraması.
- [c4_c5_distributions.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/c4_c5_distributions.png) — C4 (1 örnek senkron) ve C5 (2B vs 3B 5 mm montaj, ±3 dB kazanç) hata dağılımları.
- [c11_band_spot_comparison.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/c11_band_spot_comparison.png) — 500–4000 Hz vs 3–10 kHz örnek ısı haritaları (`-3 dB` konturlu) ve FOV oranları.
- [unmodeled_quant_moving_fs.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/unmodeled_quant_moving_fs.png) — 1(b) 24-bit vs 16-bit paketleme, 1(d) hareketli kaynak takip hatası, 1(c) örnekleme hızı/kare dengesi.
- [claims_c3_c6_c8_summary.png](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/claims_c3_c6_c8_summary.png) — C3, C8 (açıklık ölçeklemesi dahil) ve C6 (dar/yok vs sürekli durum PHAT) %95 GA özetleri.

---

## 6. Kaynaklar

1. Deney logları (tüm sayısal verilerin kaynağı):
   - [unmodeled_a_b_c.json](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/logs/unmodeled_a_b_c.json) / [unmodeled_a_b_c.txt](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/logs/unmodeled_a_b_c.txt)
   - [unmodeled_d_e_f_g.json](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/logs/unmodeled_d_e_f_g.json) / [unmodeled_d_e_f_g.txt](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/logs/unmodeled_d_e_f_g.txt)
   - [verify_claims.json](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/logs/verify_claims.json) / [verify_claims.txt](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/sim-gaps/logs/verify_claims.txt)
2. İncelenen salt-okunur proje dosyaları: [beamformer.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/acam/beamformer.py), [sim.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/acam/sim.py), [geometry_pent10.json](file:///home/sierra/Desktop/Codes/Robotistan/dsp/configs/geometry_pent10.json), [geometry_opt_r12_w110.json](file:///home/sierra/Desktop/Codes/Robotistan/dsp/configs/geometry_opt_r12_w110.json), [geometry_tri8.json](file:///home/sierra/Desktop/Codes/Robotistan/dsp/configs/geometry_tri8.json), [scenarios_6mic.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/experiments/scenarios_6mic.py), [sync_sensitivity.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/experiments/sync_sensitivity.py), [README.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/README.md).
3. Ekip içi doğrulanmış teknik referanslar (erişim: `2026-11-22`):
   - `@hw-uno-q` #7 & [research/hw-uno-q/findings.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/hw-uno-q/findings.md): TDK InvenSense DS-INMP441 datasheet (`-26 dBFS ±3 dB`, `61 dBA SNR`, `60 Hz–15 kHz`, `17,2/fs` grup gecikmesi) ve C9 bant genişliği bulguları.
   - `@lit-review` #8 & [research/lit-review/findings.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/lit-review/findings.md): Endüstriyel kaçak ultrasonik spektrumu ve Rayleigh/CLEAN-SC sınırları.
   - `@dsp-audit` #16 & [research/dsp-audit/findings.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/findings.md): `optimize_layout.py` projeksiyon hatası ve CSM-PHAT analizi.

---

## 7. Güven Değerlendirmesi

- **Genel Güven: YÜKSEK** — Tüm deneyler 5 bağımsız rastgele tohum, geniş örneklem (`N = 80–200`), %95 Wilson/bootstrap güven aralıkları ve analitik çapraz doğrulamalarla (`arctan(h/d)` paralaks, Van Vleck nicemleme, Rayleigh ayrım sınırı, sürekli-durum ton) üretilmiştir.
- **Sınırlar (Orta güven notu):** (1) `pyroomacoustics` dikdörtgen görüntü-kaynak modeli (ISM) karmaşık endüstriyel makine kırınım/gölgeleme etkilerini içermez; (2) DS-INMP441 datasheet'inde mikrofonlar arası mutlak faz toleransı açıkça belirtilmediğinden (`doğrulanamadı`) `±2–80 µs` arası tam duyarlılık taraması yapılmıştır; gerçek donanımda aynı BCLK/WS altında faz farkı 2 mikrofonla osiloskop/çapraz-spektrum ölçümüyle sahada doğrulanmalıdır.

---

## 8. Öneriler

1. **Veri hattı ve örnekleme (`C9` ile uyum):** `16-bit` paketleme ve `32 kHz` örnekleme (`3–10 kHz` bandını koruyarak `9,2 → 3,07 Mbit/s`, 3× tasarruf!) doğruluk veya leke genişliği kaybı olmadan doğrudan kullanılabilir. Yine de kırpmayı önlemek için MCU'da basit DC giderici (`100 Hz` 1. der. HPF) uygulanmalıdır.
2. **Kare uzunluğu ve hareket:** Elde taşınan kamerada gerçek zamanlı takip gecikmesini (`60 °/s`'de `3,1° → 1,6°`) yarılamak için **50 ms kare (20 Hz)** veya 100 ms karede **50 ms kaydırmalı pencere** tercih edilmelidir; 200 ms kareden kaçınılmalıdır.
3. **Mekanik çerçeve (`C5` 3B bulgusu):** Çerçeve düzlem içinde (`x, y`) ±5 mm toleransa dayanıklıdır ancak **düzlem dışı ($z$ ekseni) bükülme ≤ 1–2 mm** tutulmalıdır; esnek karton yerine sert 3D baskı/pleksi/alüminyum arka plaka kullanılmalıdır.
4. **Kamera montajı ve paralaks (`1f`):** USB kamera merkeze mümkün olduğunca yakın (`h ≤ 3 cm`) konumlandırılmalı ve web arayüzüne tek bir **mesafe kaydırıcısı (`0,5 / 1 / 2 / 5 m`)** ile `u_cam = normalize(d * u_bf - o)` analitik düzeltmesi eklenmelidir (özellikle `0,5–1,0 m` yakın vana incelemesinde `5,7° / 60 px` hatayı sıfırlar).
5. **README iddialarının güncellenmesi:**
   - **C3:** `%87 vs %70` yerine `%78,0 [%71,8–%83,2]` vs `%74,5 [%68,0–%80,0]` (`N = 200`) yazılmalı; `pent10` önerisi "simetri + yakın mesafe yanlılıksızlığı + kompakt 20 cm çerçeve" eksenine oturtulmalıdır.
   - **C8:** `%58` yerine `%44,0 [%37,3–%50,9]` (`pent10`: `%26,0`, gerçek 3B 12–20° ayrımda `%11,5`) yazılmalı ve 6 mikrofonda açıklığı `28 cm` üstüne çıkarmanın yan loblar yüzünden geri teptiği not düşülmelidir.
   - **C6:** Gerçek zamanlı panelde spektral düzlük (SFM) tabanlı "tonal kaynak — konum güvenilmez" uyarısı şarttır (bkz. `@lit-review` #8).
6. **Gürültülü fabrika sınırı (`1g`):** Yayılı arka plan gürültüsünde güvenilir çalışma eşiği **`3–10 kHz bant içi SNR ≥ −5 dB`**'dir; `PHAT` ağırlıklandırması hem yankıda (`RT60 ≤ 1,0 s`) hem de renkli fan gürültüsünde ağırlıksız yönteme göre üstün olduğundan varsayılan kalmalıdır.
