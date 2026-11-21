# dsp/ — Akustik kamera sinyal işleme

Beamforming modülü, simülatör ve deneyler. Aynı `acam` paketi notebook'larda, kayıtlarla ve UNO Q üzerinde
hiç değiştirilmeden kullanılır. Çalışma anında sadece `numpy` gerekir; simülasyon ve grafikler için diğerleri.

```
acam/
  beamformer.py   Beamformer: ses karesi [M, N] -> ısı haritası [H, W]
  sim.py          Simülatör: yankısız ortam ve yankılı oda (pyroomacoustics), kusur ayarları
  geometry.py     Dizi geometrileri, JSON okuma/yazma, örtüşme frekansı
configs/
  geometry_pent10.json Önerilen 6 mikrofonlu dizi (beşgen + merkez, r = 10 cm)
  geometry_opt_r12_*.json  Optimize edilmiş 6'lı diziler (24 cm çerçeve)
  geometry_tri8.json   4 mikrofonlu dizi (üçgen + merkez, r = 8 cm)
experiments/
  compare_6mic.py         6 mikrofon geometri karşılaştırması -> results/6mic_*
  optimize_layout.py      6 mikrofon yerleşim optimizasyonu -> results/opt_layouts.*, configs/geometry_opt_*
  scenarios_6mic.py       Aday yerleşimlerin geniş senaryo testi -> results/scenarios_6mic.md
  front_back.py           Ön/arka belirsizliği ve arkaya yedek mikrofon çözümü
  compare_geometries.py   4 mikrofon geometri karşılaştırması -> results/geometry_*
  sync_sensitivity.py     Senkron ve montaj hatası duyarlılığı
tests/                    python -m pytest tests -q
```

## Kurulum

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python -m pytest tests -q
python experiments/compare_geometries.py --quick
```

## Kullanım

```python
from acam import Beamformer, BeamformerConfig, GridConfig, geometry, to_display
from acam.sim import band_noise, simulate_room
from acam import direction

pos = geometry.from_json("configs/geometry_pent10.json")
bf = Beamformer(BeamformerConfig(mic_pos=pos, fs=48000, f_lo=3000, f_hi=10000))

x = simulate_room(band_noise(4800, 48000, 3000, 10000), 2 * direction(15, 5), pos, 48000)  # [6, 4800]
heat = bf.process(x)          # [36, 48], satır 0 = görüntünün üstü
print(bf.peak(heat))          # {'az_deg': ..., 'el_deg': ..., ...}
img = to_display(heat)        # 0..1, panelde renk haritasına verilir
```

Gerçek kayıtla da aynı: 6 kanallı WAV'ı `[M, N]` float diziye çevirip `bf.process` çağırın.

## Kurallar

- **Koordinatlar:** x sağ, y yukarı, z kameranın baktığı yön. Dizi z = 0 düzleminde, merkez orijinde, metre.
- **Kanal sırası** `configs/*.json` içindeki `mics_m` sırasıyla aynı olmalı. Firmware'deki kanal sırası buna uymalı;
  sıra yanlışsa harita ayna gibi ters ya da dağınık çıkar (gerçek kayıtta ilk kontrol edilecek şey).
- **Izgara görüntü düzlemindedir** (pinhole): harita kamera görüntüsüne sadece yeniden boyutlandırılarak bindirilir.
  `GridConfig.hfov_deg / vfov_deg` kullanılan USB kameranın görüş açısıyla aynı yapılmalı.
- **Algoritma:** frekans uzayında delay-and-sum, çapraz spektral matris (CSM) üzerinden, otospektrumlar atılmış.
  `weighting="phat"` ile SRP-PHAT olur.

## En iyi yerleşim bu mu? Optimizasyon ve geniş senaryo testi

### 1. Optimizasyon (`experiments/optimize_layout.py`)
6 mikrofonun konumları bilgisayarla arandı: mikrofonlar R yarıçaplı daire içinde, aralarında en az 2 cm (kart boyutu).
Amaç: leke genişliği bir sınırı aşmadan, görüş alanındaki 9 yönde ve iki bantta (3–10 kHz, 2–7,5 kHz) en kötü yan lobu ve
görüş alanı dışından gelen sızıntıyı en aza indirmek. Hızlı olması için simülasyon yerine dizinin analitik yanıtı (PSF)
kullanıldı. Tablo: `results/opt_layouts.md`, yerleşimler: `results/opt_layouts.png`.

| Yerleşim | Çerçeve | Leke | En kötü yan lob | FOV dışı sızıntı |
|---|---|---|---|---|
| **beşgen+merkez r=10** | 20 cm | 13,4° | **−10,3 dB** | −8,4 dB |
| optimize R≤10 (en iyi bulunan) | 20 cm | 13,1° | −9,8 dB | −8,0 dB |
| beşgen+merkez r=12 | 24 cm | 11,4° | −8,4 dB | −8,0 dB |
| optimize R≤12, leke ≤11° | 24 cm | **10,9°** | −9,5 dB | −8,7 dB |

- **20 cm çerçevede beşgen + merkez r=10'u geçen yerleşim bulunamadı.** 16 rastgele başlangıçlı arama onu geçemedi; ondan
  başlatılan yerel arama da onu değiştirmedi (yerel optimum). Bu bir ispat değil ama güçlü bir işaret.
- 24 cm çerçeve kabul edilirse optimize edilmiş düzensiz yerleşim (`configs/geometry_opt_r12_w110.json`) beşgen r=12'yi
  iki ölçütte birden geçiyor.
- Yarıçap büyüdükçe leke daralıyor ama yan lob kötüleşiyor: beşgende r = 8, 9, 10 cm'de −10,3 dB, 11–12 cm'de −8,4 dB.

### 2. Senaryo testi (`experiments/scenarios_6mic.py`, yankılı oda, 24 deneme/senaryo)
Tam tablo: `results/scenarios_6mic.md`.

| Senaryo | beşgen r=10 | opt R≤12 w≤11 | beşgen r=12 | daire r=10 |
|---|---|---|---|---|
| S1 tek kaynak, hata medyan / p90 | 0,7° / 1,1° | 0,5° / 0,8° | 0,5° / 0,9° | 0,8° / 1,2° |
| S2 SNR 0 dB, hata | 0,7° | 0,5° | 0,6° | 0,9° |
| S3 yakın iki kaynak (12–20°, biri −6 dB) bulunma | 29% | **58%** | 45% | 12% |
| S4 görüş alanı dışında güçlü kaynak varken içerideki zayıf kaynak | **87%** | 70% | 66% | 45% |
| S5 0,6 m'deki kaynak (uzak alan / 1 m odaklı) | **0,3° / 0,2°** | 1,5° / 0,7° | 0,3° / 0,2° | 0,3° / 0,2° |
| S6 16 kHz örnekleme, hata / leke | 0,9° / 15° | 0,9° / 13° | 0,9° / 13° | 0,9° / 13° |
| S7 tek frekanslı ton 4 kHz / 7 kHz, hata | 5,4° / 27° | 20° / 19° | 4,4° / 25° | 7,6° / 22° |
| S8 bir mikrofon bozuk (en kötü kanal) | 1,0° | 0,7° | 0,8° | 1,1° |
| S9 kameranın arkasındaki kaynak öne ayna olarak çıkar mı | evet | evet | evet | evet |

**Sonuç: tek bir "en iyi" yok, önceliğe bağlı.**
- **Beşgen + merkez r=10 hâlâ öneri.** Fabrika senaryosunda en gerçekçi durum, kameranın görmediği gürültülü bir makinenin
  yanında küçük bir kaçak (S4); orada en iyisi. Yakın mesafede yanlılık yok (simetrik), çerçevesi daha küçük ve yapması kolay.
- **Yakın kaynakları ayırmak öncelikse** optimize R≤12 (24 cm çerçeve) iki kat daha iyi (S3), ama S4'te ve yakın mesafede
  geride. Düzensiz olduğu için yakın mesafede `focus_distance` kullanılmalı.
- Düz daire (merkezsiz) her senaryoda en kötü ya da kötüler arasında.

**Yerleşimden bağımsız sınırlar (hiçbir 6'lı düzlemsel dizi çözmüyor):**
- **Tek frekanslı sesler (S7):** Uğultu, ıslık ya da trafo vınlaması gibi tek frekanslı seslerde harita hayalet tepeler
  gösteriyor (yan lob ~0 dB, hata 5–27°). Mikrofon aralıkları dalga boyundan çok büyük; geniş bantta bu hayaletler
  birbirini götürüyor, tek frekansta götürmüyor. Kaçak tıslaması geniş bantlı olduğu için ana senaryoyu etkilemez.
  Önlem: spektrum tek bir tepeden oluşuyorsa panelde "tonal kaynak, konum güvenilmez" uyarısı.
- **Ön/arka (S9):** Düzlemsel dizi, arkadaki kaynağı öne aynası olarak çizer. `experiments/front_back.py`:
  yedek mikrofonlardan biri merkezin 2–5 cm arkasına konunca ön/arka 24/24 doğru ayrıldı (düzlemsel dizide 12/24, yazı-tura).
  Doğru tarafın üstünlüğü sadece ~1,5 dB, gerçek mikrofonlarla doğrulanmalı. Bu 7. kanal demek (4. I2S hattı).
  Daha basit alternatif: dizinin arkasına ses yutucu sünger.

## 6 (+2 yedek) mikrofon: ilk karşılaştırma

`python experiments/compare_6mic.py` (3–10 kHz, PHAT, yankılı oda RT60 = 0,4 s, 30 rastgele yön).
Tam tablo: `results/6mic_table.md`, yerleşimler: `results/6mic_layouts.png`.

| Geometri | Mik | Açıklık | Hüzme | Yan lob (ort.) | Oda hatası med / p90 | SNR 0 dB hata med | ms/kare* |
|---|---|---|---|---|---|---|---|
| üçgen+merkez r=8 (4 mik referans) | 4 | 13,9 cm | 13,3° | −6,8 dB | 1,0° / 1,9° | 1,1° | 3,4 |
| daire r=8 | 6 | 16,0 cm | 12,0° | −5,9 dB | 1,0° / 1,5° | 0,8° | 5,1 |
| beşgen+merkez r=8 | 6 | 15,2 cm | 13,7° | −9,6 dB | 0,7° / 1,5° | 0,8° | 7,1 |
| **beşgen+merkez r=10** | 6 | 19,0 cm | **10,9°** | −8,9 dB | **0,5° / 1,0°** | **0,6°** | 5,2 |
| spiral 3–12 cm | 6 | 17,2 cm | 13,1° | −8,2 dB | 1,1° / 1,8° | 1,2° | 8,1 |
| yedigen+merkez r=10 (yedekler de dizide) | 8 | 19,5 cm | 10,4° | −9,8 dB | 0,5° / 1,2° | 0,5° | 9,4 |

\* Bu makinede, 100 ms kare ve 48×36 ızgara için; ölçümler arasında ±%30 oynuyor.

**Öneri: beşgen + merkez, r = 10 cm** (`configs/geometry_pent10.json`). En dar hüzme, en düşük hata ve hayalet yok.
Mikrofon konumları (cm, önden): merkez (0, 0); üst (0, 10); sonra saat yönünün tersine (−9,5, 3,1), (−5,9, −8,1),
(5,9, −8,1), (9,5, 3,1).

- 4'ten 6'ya geçmenin kazancı tek kaynakta küçük (yaklaşık 2 dB daha temiz harita, hata 1,0° → 0,5°). Asıl kazanç
  **dayanıklılık:** 6 mikrofonda bir mikrofon bozulursa hata 0,4°'de kalıyor, 4 mikrofonda 3,7°'ye çıkıyor.
- 8 mikrofonun hepsini kullanmak 6'ya göre belirgin bir şey kazandırmıyor; 2'si yedek kalsın.
- Düz daire (merkezsiz) en kötü 6'lı: aralıklar eşit olduğu için hayalet loblar çıkıyor.
- **Yakın iki kaynak:** 12–20° arayla, biri 6 dB zayıf iki kaynakta zayıf olan hiçbir geometride güvenilir ayrılmıyor
  (en iyi %26, beşgen r=10 ve spiral). Bu, ~20 cm açıklığın sınırı; mikrofon sayısıyla değil açıklıkla ya da
  CLEAN-SC gibi ters evrişim algoritmalarıyla düzelir (ekstra). Demoda tek kaçak gösterin.

Senkron duyarlılığı, 6 mikrofon (`results/sync_sensitivity_6mic.txt`; 4 mikrofon: `..._4mic.txt`):

| Hata | 6 mik | 4 mik |
|---|---|---|
| 1 kanal 1 örnek kayık | 1,6° | 3,4° |
| 1 I2S hattı (stereo çift) 1 örnek geç | 2,7° | 3,4° |
| 1 I2S hattı 2 örnek geç | 5,4° | 6,9° |
| 1 mikrofon bozuk (config'ten çıkarılınca) | 0,2° | 2,2° |
| 5 mm montaj hatası | 0,3° | 0,4° |

**Veri hattı için (Sedo/Nisa):** 6 kanal × 48 kHz × 32 bit yuva = ~9,2 Mbit/s ham veri; 16 bit'e paketlenirse
~4,6 Mbit/s. INMP441 stereo çift olarak bağlandığında 6 mikrofon için 3 veri hattı gerekir; hatların hepsi aynı
saat (BCLK/WS) ile örneklenmeli. Hatlardan biri bir örnek bile geç kalırsa yukarıdaki hatalar çıkar.

## H2 ilk sonuçları, 4 mikrofon (simülasyon, 2 m, SNR 20 dB, ±1 dB kazanç farkı, 1 mm montaj hatası)

Tam tablo: `results/geometry_table.md`. Öne çıkanlar (PHAT, yankılı oda RT60 = 0,4 s):

| Geometri | Açıklık | Hüzme 0,5–4 kHz | Hüzme 3–10 kHz | Yan lob 3–10 kHz | Oda hatası medyan (3–10 kHz) |
|---|---|---|---|---|---|
| kare 6 cm | 8,5 cm | görüntüden geniş | 20° | −14 dB | 2,9° |
| kare 10 cm | 14,1 cm | 33° | 11° | **−4 dB** (hayalet) | 2,3° |
| üçgen+merkez r=8 cm | 13,9 cm | 36° | 13° | −8,5 dB | 1,0° |
| üçgen+merkez r=10 cm | 17,3 cm | 28° | 10° | −6,8 dB | 0,9° |

- Tepe noktası her geometride doğru bulunuyor (yankısız < 0,5°, odada 1–5°). Asıl fark **lekenin boyutu** ve **hayalet tepeler**.
- Kare dizi düzenli aralık yüzünden yüksek frekansta yatay/dikey eksenlerde hayalet üretiyor. Üçgen + merkez daha temiz.
- 500–4000 Hz'de leke görüntünün yarısını kaplıyor. **Demo kaynağı yüksek frekanslı olmalı** (telefondan 3–10 kHz gürültü,
  tıslama, anahtar şıngırtısı); konuşma iyi görünmez.
- 4 mikrofonda yan loblar tepeden ~6–8 dB aşağıda; bu yüzden `to_display` varsayılan aralığı 4 dB.

Senkron duyarlılığı (`results/sync_sensitivity_4mic.txt`, üçgen r=8 cm, 3–10 kHz):

| Hata | Açı hatası (medyan) |
|---|---|
| 1 kanal 1 örnek kayık (20,8 µs) | 3,4° |
| 1 kanal 4 örnek kayık | 13,8° |
| 5 mm montaj hatası | 0,4° |
| ±3 dB kazanç farkı | ~0° |

**Sonuç:** Kanallar örnek düzeyinde tam senkron olmalı (aynı SAI saati, kanal kayması yok). Çerçeve toleransı ve
mikrofon kazanç farkı önemsiz; ilk çerçeve karton olabilir.

## Bilinen sınırlar

- Simülasyon tek kaynak, nokta kaynak ve dikdörtgen oda varsayıyor; gerçek mikrofonun frekans yanıtı, faz farkları ve
  INMP441'in 24 bit verisi modellenmedi.
- Hüzme genişliği ve yan lob ölçümü merkezdeki tek kaynaktan; kaba bir karşılaştırma için yeterli, kesin değer değil.
- UNO Q üzerinde hız henüz ölçülmedi. Laptopta bir kare (100 ms ses, 48×36 ızgara) 4 mikrofonla ~3 ms, 6 mikrofonla ~5–7 ms.
