# Arduino UNO Q Tabanlı Akustik Kamera — Donanım Fizibilite Araştırması

## Soru

Arduino UNO Q tabanlı düşük maliyetli akustik kamera projesi (6 adet INMP441 I2S MEMS mikrofon + 2 yedek, USB kamera, fabrika basınçlı hava kaçağı tespiti, hedef bitiş 30 Aralık 2026) için donanım fizibilitesini aşağıdaki beş eksende resmi datasheet, şematik, pinout ve teknik belgelerle doğrulamak:

1. **MCU ve Ses Arayüzleri (SAI/I2S):** Arduino UNO Q'nun tam MCU modeli, SAI/I2S birimleri ve **fiziksel header/pinlere çıkarılmış** veri/saat hatları; 6 mikrofon (3 stereo I2S hattı) ve 7 mikrofon (4 hat) için ortak saatle (BCLK/WS) donanımsal senkron örnekleme fizibilitesi.
2. **Mikrofon Alternatifleri ve Tedarik:** TDM çıkışlı MEMS mikrofonlar (ör. ICS-52000), PDM mikrofonlar + MCU dijital filtre çevre birimleri (STM32U5 MDF1/ADF1) ve bunların maliyet ile Türkiye bulunabilirliği.
3. **MCU–Linux Veri Yolu ve C9 Doğrulaması:** Arduino Bridge/RPC, ham UART, ham SPI ve USB seçeneklerinin belgelenmiş/ölçülmüş hızları; C9 iddiasının (`6 kanal × 48 kHz × 32 bit ≈ 9,2 Mbit/s`, `16 bit ≈ 4,6 Mbit/s`) 24-bit ve 7/8-mikrofon/TDM genişletmeleriyle sayısal doğrulaması ve köprüden geçememesi halinde yedek mimariler.
4. **INMP441 ve Ultrasonik MEMS Özellikleri:** INMP441 datasheet değerleri (hassasiyet toleransı, faz/grup gecikmesi, frekans yanıtı, desteklenen örnekleme hızları, en yüksek kullanılabilir frekans) ve gelecek çalışma olarak ultrasonik (40–80 kHz) kaçak tespiti için uygun MEMS mikrofonlar.
5. **UNO Q Linux İşlemcisi (C10 Girdisi):** Linux tarafındaki SoC, çekirdek mimarisi, çekirdek sayısı, saat hızı, RAM, önbellek ve NEON/FPU yetenekleri.

---

## Yöntem

- **Birincil kaynak önceliği:** Arduino UNO Q resmi dokümanları (`ABX00162-ABX00173-datasheet.pdf`, `ABX00162-full-pinout.pdf`, `ABX00162-schematics.pdf`), STMicroelectronics STM32U585 resmi veri sayfası (`DS13086`) ve referans kılavuzu (`RM0456`), TDK InvenSense `INMP441` (`DS-INMP441`) ve `ICS-52000` (`DS-000121`) datasheet'leri, Qualcomm `QRB2210` teknik belgeleri incelendi.
- **İkincil doğrulama:** Resmi dokümanlarda yer almayan ölçülmüş köprü hızları, Zephyr/pinctrl kısıtları ve Türkiye stok/fiyat bilgileri için Arduino Forum, teknik pinout analizleri ve distribütör katalogları (Direnc.net, Özdisan, Robotistan, Mouser, DigiKey) tarandı.
- **Sayısal doğrulama:** Tüm bant genişliği, saat frekansı, MCU-tarafı CSM sıkıştırma oranı ve STM32U585 CPU/SRAM yükü hesapları Python betiğiyle üretildi ve loglandı:
  - Hesaplama betiği: [bandwidth_calc.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/hw-uno-q/logs/bandwidth_calc.py)
  - Çıktı logu: [bandwidth_calc.txt](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/hw-uno-q/logs/bandwidth_calc.txt)
- Tüm web kaynakları `2026-11-22` erişim tarihiyle belgelenmiştir. Doğrulanamayan veriler açıkça `doğrulanamadı`, mühendislik tahminleri `tahmin` olarak işaretlenmiştir.

---

## Bulgular

### 1. Arduino UNO Q MCU'su, SAI/I2S Birimleri ve Fiziksel Pin Eşlemesi

#### 1.1. MCU Donanım Özeti
Arduino UNO Q (SKU: `ABX00162` 2 GB/16 GB ve `ABX00173` 4 GB/32 GB), Linux çalıştıran Qualcomm MPU'nun yanında gerçek zamanlı yardımcı işlemci olarak **STMicroelectronics STM32U585AII6** (UFBGA169 paket, 32-bit Arm Cortex-M33 @ maks. 160 MHz, 2 MB Flash, 786 KB SRAM, FPU + DSP eklentili, Zephyr OS üzerinde Arduino Core) kullanır [K1, K2, K3, K4].

STM32U585 çipinin ses çevre birimleri [K4, K5]:
- **2 adet bağımsız SAI birimi (`SAI1`, `SAI2`):** Her birinde iki bağımsız alt-blok (`Block A` ve `Block B`) → çip genelinde toplam **4 adet seri ses veri hattı** (`SAI1_SD_A`, `SAI1_SD_B`, `SAI2_SD_A`, `SAI2_SD_B`). Desteklenen protokoller: I2S, LSB/MSB-justified, PCM/DSP, **TDM**, AC'97.
- **SPI birimlerinde I2S desteği YOKTUR:** STM32F4/F7/H7 ailelerinden farklı olarak STM32U585'in `SPI1/SPI2/SPI3` birimleri yalnızca standart SPI'dır; donanımsal I2S modu (`I2SCFGR`) bulunmaz [K5]. I2S yalnızca `SAI1` ve `SAI2` üzerinden yapılabilir.
- **1 adet MDF1 (Multi-Function Digital Filter):** 6 bağımsız dijital filtre (`DFLT0..5`) ve 6 seri veri girişi (`SDI0..5`) + 2 ortak saat (`CCK0`, `CCK1`). Her `SDI` hattı yükselen ve düşen saat kenarından 2 PDM mikrofon okuyabilir → toplam **6 eşzamanlı PDM kanal** [K4, K5].
- **1 adet ADF1 (Audio Digital Filter):** 1 filtre (`SDI0`, `CCK0/CCK1`), düşük güçlü PDM mikrofon girişi [K4, K5].

#### 1.2. SAI1 ↔ SAI2 Donanımsal Senkronizasyonu
STM32U585 Referans Kılavuzu (`RM0456`) uyarınca **SAI1 ve SAI2 donanımsal olarak tek saat (BCLK/WS) kaynağına kilitlenebilir** [K5]:
- **Aynı SAI içinde (ör. `SAI1_A ↔ SAI1_B`):** Slave alt-bloğun `SAI_xCR1.SYNCEN = 0b01` (dahili senkronizasyon) yapılması yeterlidir; slave alt-blok kendi `SCK` ve `FS` pinlerine ihtiyaç duymaz, yalnızca `SD` pini gerekir.
- **Farklı SAI'ler arasında (`SAI1 ↔ SAI2`):** Master SAI'nin global kontrol yazmacında `SAI_GCR.SYNCOUT` etkinleştirilir, slave SAI'nin `SAI_GCR.SYNCIN` alanı master'ı gösterecek şekilde ayarlanır ve slave alt-bloklarda `SAI_xCR1.SYNCEN = 0b10` (harici/çapraz SAI senkronizasyonu) seçilir. Bu modda tüm alt-bloklar tek bir master bloğun ürettiği BCLK/WS ile **örnek kayması olmadan (0-sample skew)** senkron çalışır. (Not: `SYNCIN`/`SYNCOUT` yalnızca `SAIEN = 0` iken yazılabilir; DMA istekleri slave bloklarda master'dan önce başlatılmalıdır [K5].)

#### 1.3. Kritik Bulgu: UNO Q Fiziksel Header'larında Hangi SAI / MDF / ADF Pinleri Var?

Resmi UNO Q pinout ve şematikleri (`ABX00162`) ile STM32U585 `DS13086` alternatif fonksiyon tabloları (SAI için `AF13`, MDF1/ADF1 için `AF3`) çapraz eşleştirildiğinde **kritik bir donanım kısıtı** ortaya çıkmaktadır [K1, K2, K3, K4, K6]:

**Tablo 1: Arduino UNO Q Klasik Üst Header (`JDIGITAL` + `JANALOG` + `JSPI`, 3,3 V mantık) Ses Çevre Birimi Eşlemesi**

| UNO Q Pini | STM32U585 Pini | SAI1 / SAI2 (`AF13`) | MDF1 / ADF1 (`AF3`) | Birincil / Çakışan İşlev ve Uyarılar |
|---|---|---|---|---|
| **D0** | `PB7` | — | — | USART RX |
| **D1** | `PB6` | `SAI1_FS_B` | `MDF1_SDI5` | USART TX |
| **D2** | `PB3` | `SAI1_SCK_B` | `ADF1_CCK0` | TIM2_CH2 / SWO |
| **D3** | `PB0` | — | — | **5V tolerant DEĞİL (maks. 3,6V)** |
| **D4 / D5** | `PA12 / PA11` | — | — | FDCAN1 TX/RX |
| **D6** | `PB1` | — | **`MDF1_SDI0`** | PWM (2 PDM mik: yükselen+düşen kenar) |
| **D7** | `PB2` | — | — | GPIO |
| **D8** | `PB4` | — | `ADF1_SDI0` | TIM3_CH1 / NJTRST |
| **D9** | `PB8` | — | **`MDF1_CCK0`** | PWM (tüm PDM miklere ortak saat) |
| **D10** | `PB9` | — | — | SPI2_NSS |
| **D11** | `PB15` | **`SAI2_SD_A`** | — | SPI2_MOSI (`JSPI` ile ortak) |
| **D12** | `PB14` | — | **`MDF1_SDI2`** | SPI2_MISO (`JSPI` ile ortak; 2 PDM mik) |
| **D13** | `PB13` | **`SAI2_SCK_A`** | — | SPI2_SCK (`JSPI` ile ortak) |
| **D20 / D21** | `PB11 / PB10` | — | — | I2C2 SDA/SCL (AREF yanı ikiz pinler) |
| **A0 / A1** | `PA4 / PA5` | `PA4: SAI1_FS_B` | — | DAC0/1 (**5V tolerant DEĞİL, maks. 3,6V**) |
| **A2 / A3** | `PA6 / PA7` | — | — | OPAMP IN+/IN- |
| **A4** | `PC1` | **`SAI1_SD_A`** | — | I2C3 SDA |
| **A5** | `PC0` | **`SAI2_FS_A`** | **`MDF1_SDI4`** | I2C3 SCL (2 PDM mik veya `SAI2_FS_A`) |

**Tablo 2: Arduino UNO Q Alt Yüksek Hızlı Konnektör (`JMISC` — 60-pin, 1,27 mm ince aralıklı, karma 1,8 V MPU / 3,3 V MCU) STM32 Ses Pinleri**

| JMISC Pini | STM32U585 Pini | Mantık Seviyesi | SAI1 / SAI2 (`AF13`) | MDF1 (`AF3`) | Şematik Etiketi / Not |
|---|---|---|---|---|---|
| Pin 3 | `PC7` | 3,3 V MCU | — | `MDF1_SDI3` | `MCU_PSSI_D1` |
| Pin 4 | `PE2` | 3,3 V MCU | `SAI1_MCLK_A` | — | `MCU_TRACE_CLK` |
| **Pin 6** | **`PE3`** | **3,3 V MCU** | **`SAI1_SD_B`** | — | `MCU_TRACE_D0` (**3. I2S hattı burada!**) |
| Pin 8 | `PE5` | 3,3 V MCU | `SAI1_SCK_A` | — | `MCU_TRACE_D2` |
| Pin 9 | `PE4` | 3,3 V MCU | `SAI1_FS_A` | `MDF1_SDI3` | `MCU_PSSI_D4` |
| **Pin 10** | **`PE6`** | **3,3 V MCU** | **`SAI1_SD_A`** | — | `MCU_TRACE_D3` |
| **Pin 12** | **`PE7`** | **3,3 V MCU** | **`SAI1_SD_B`** | `MDF1_SDI2` | `MCU_PE7` (`CAM0_EN` ile paylaşımlı) |
| Pin 14 | `PE8` | 3,3 V MCU | `SAI1_SCK_B` | — | `MCU_PE8` |

> **Önemli Not (`SAI2_SD_B` — 4. I2S veri hattı):** STM32U585'te `SAI2_SD_B` yalnızca `PC12` ve `PG5` pinlerindedir [K4]. Bu iki pinin UNO Q'nun klasik üst header'larında bulunmadığı kesindir; `JMISC` üzerinde dışarı çıkarılıp çıkarılmadığı kamuya açık metin özetlerinden kesin olarak **doğrulanamadı** (`ABX00162-schematics.pdf` doğrudan görsel şema kontrolü gerektirir). Ayrıca `SAI1_SD_B`'nin diğer adayları olan `PB5` dahili MPU-MCU `SPI3_MOSI` hattında, `PA13` SWDIO hata ayıklama hattında, `PF6` ise yerleşik 8×13 LED matrisinde kullanılmaktadır [K2, K6].

#### 1.4. 6 Mikrofon (3 Hat) ve 7 Mikrofon (4 Hat) Fizibilite Özeti (INMP441 I2S)

| Hedef Kurulum | Gerekli SAI Veri Hattı | Klasik Üst Header ile Mümkün mü? | Klasik Header + JMISC (Breakout Carrier) ile Mümkün mü? |
|---|---|---|---|
| **4 INMP441** (2 stereo I2S hattı) | 2 (`SAI2_SD_A`, `SAI1_SD_A`) | **EVET** (`D13=SCK`, `A5=FS`, `D11=SD1`, `A4=SD2`) | **EVET** |
| **6 INMP441** (3 stereo I2S hattı) | 3 (`SAI2_SD_A`, `SAI1_SD_A`, `SAI1_SD_B`) | **HAYIR** (yalnızca 2 `SD` pini var!) | **EVET** (`JMISC Pin 6 / PE3 = SAI1_SD_B` eklenerek; `ASX00085` Breakout Carrier ~9,90 € gerekir [K15]) |
| **7–8 INMP441** (4 stereo I2S hattı) | 4 (+ `SAI2_SD_B`) | **HAYIR** | **DOĞRULANAMADI / YÜKSEK RİSK** (`PC12`/`PG5` JMISC'te doğrulanamadı) |

**Yazılım/Çekirdek Kısıtı:** Standart Arduino IDE / App Lab kütüphanelerinde UNO Q STM32U585 için çok kanallı senkron SAI/I2S sürücüsü hazır gelmemektedir; Zephyr RTOS `devicetree`/`pinctrl` overlay'i veya doğrudan STM32 HAL/LL yazmaç programlaması gerekir [K7, K8].

---

### 2. Alternatif Mikrofon Mimarileri, Maliyet ve Türkiye Bulunabilirliği

#### 2.1. TDM Çıkışlı MEMS Mikrofonlar (Tek Veri Hattında 6–16 Kanal)
- **Örnek parça:** **TDK InvenSense ICS-52000** (`DS-000121`) [K9].
- **Neden çok güçlü bir alternatif?**
  - **Tek bir SAI bloğu** (`SAI2_A`: `D13/PB13` SCK, `A5/PC0` FS, `D11/PB15` SD) ile **klasik üst header'lardan JMISC'e dokunmadan** 6, 7, 8 ve hatta **16 mikrofona kadar** tam donanım-senkron örnekleme sağlar [K9].
  - Performansı INMP441'den üstündür: **65 dBA SNR** (INMP441: 61 dBA), **±1 dB hassasiyet toleransı** (INMP441: ±3 dB), **50 Hz – 20 kHz** düz yanıt (INMP441: 60 Hz – 15 kHz), 24-bit veri, 1,0 mA akım [K9].
  - 8 kanal × 32 bit × 48 kHz TDM-8 saat hızı `12,288 MHz`'dir; STM32U585 SAI bloğu TDM modunu ve 16 yuvaya kadar çerçevelemeyi donanımsal olarak destekler [K5].
- **Dezavantaj:** Çıplak SMD paket (`4×3×1 mm`) olarak satılır; Türkiye perakende sitelerinde (Robotistan, Direnc.net) hazır breakout modülü **yoktur**, Mouser/DigiKey'den ithalat (~4,30–4,50 USD/adet) + küçük özel breakout PCB ve reflow lehimleme gerektirir (30 Aralık 2026 takvimi için kargo/gümrük + PCB süresi riski).

#### 2.2. PDM MEMS Mikrofonlar + STM32U585 `MDF1` (+ `ADF1`)
- **Klasik üst header'larda DOĞRUDAN 6 SENKRON KANAL (JMISC gerekmez!):**
  - `D9 (PB8)` = `MDF1_CCK0` (ortak PDM saati, 48 kHz @ OSR=64 için `3,072 MHz`)
  - `D6 (PB1)` = `MDF1_SDI0` → Mikrofon 1 (yükselen kenar) + Mikrofon 2 (düşen kenar)
  - `D12 (PB14)` = `MDF1_SDI2` → Mikrofon 3 (yükselen) + Mikrofon 4 (düşen)
  - `A5 (PC0)` = `MDF1_SDI4` → Mikrofon 5 (yükselen) + Mikrofon 6 (düşen)
  - STM32U585 `MDF1` içindeki **6 dijital filtre (`DFLT0..5`)** donanımsal olarak aynı `CCK0` saatinden beslenir ve DMA interleaved modda 0-örnek kaymayla 6 PCM kanalı üretir [K4, K5].
  - İstenirse 7. kanal için `D2 (PB3) = ADF1_CCK0` ve `D8 (PB4) = ADF1_SDI0` klasik üst header'da mevcuttur (ancak `MDF1` ile `ADF1` iki ayrı çevre birimi olduğundan başlangıç fazı senkronizasyonu yazılımda dikkatle doğrulanmalıdır).
- **Dezavantaj:** Türkiye perakende pazarında (Robotistan, Direnc.net) hazır PDM MEMS breakout modülü (`MP34DT01`, `IM69D130`, `SPH0641`) **stokta bulunmamaktadır**; Mouser/DigiKey veya değerlendirme kartı (`Infineon S2GOMEMSMICIM69DTOBO1` / `EVAL_IM69D130V01_FLEX`) üzerinden temin gerekir [K12, K13].

#### 2.3. Maliyet ve Türkiye Bulunabilirlik Karşılaştırması

**Tablo 3: Mikrofon ve Alternatif Donanım Seçenekleri — Maliyet ve Tedarik (`2026-11-22`)**

| Seçenek / Model | Arayüz | UNO Q Klasik Header Kapasitesi | Birim Fiyat (Tahmini/Liste) | 6–8 Adet Maliyet | Türkiye Bulunabilirliği |
|---|---|---|---|---|---|
| **INMP441 Modül** (TDK InvenSense, çip EOL [K10]) | I2S (24-bit) | Maks. **4 mik** (6 mik için `JMISC` + `ASX00085` ~9,90 € gerekir) | Direnc.net: ~145–151 TL; Özdisan: ~2,86–2,98 USD+KDV [K11] | ~900–1.200 TL (8 adet modül) | **Yüksek** (Direnc.net, Özdisan, yerel pazaryerleri; Robotistan'da doğrudan listeleme yok) |
| **ICS-52000** (TDK InvenSense, SMD çip) | TDM (24-bit) | **16 mik'e kadar** (tek SAI hattı) | Mouser/DigiKey: ~4,30–4,50 USD [K9] | ~35 USD + özel PCB + kargo/gümrük | **Düşük** (yalnızca Mouser/DigiKey, TR'de hazır modül yok) |
| **MP34DT01 / IM69D130 / SPH0641LU4H-1** | PDM (1-bit) | **6 mik** (`MDF1`, 3 veri + 1 saat) + 1 (`ADF1`) | SMD çip ~2,00–4,00 USD (Mouser/DigiKey) [K12, K13] | ~16–32 USD + PCB/Shield2Go + kargo | **Düşük** (TR perakendede hazır breakout yok; Mouser TR / Özdisan B2B) |
| **Arduino UNO Breakout Carrier (`ASX00085`)** | JMISC/JMEDIA → 2,54 mm | 3. SAI hattını (`PE3`) erişilebilir kılar | ~9,90 € / ~9,50 USD [K15] | ~10 € + kargo | **Orta** (Arduino Store, Mouser, DigiKey, Botland) |
| **miniDSP UMA-8 v2** (7 MEMS, XMOS USB) | USB UAC 2.0 (8 kanal ham) | UNO Q **USB-C Hub**'a tak-çalıştır (Linux ALSA) | ~95–125 USD (stok değişken) [K14] | ~100–125 USD (komple dizi) | **Düşük** (yurt dışı sipariş; ayrıca sabit küçük dairesel açıklık — 20 cm beşgen değil!) |
| **Seeed ReSpeaker USB Mic Array v2.0** (4 mik) | USB UAC 1.0 | UNO Q **USB-C Hub**'a tak-çalıştır (Linux ALSA) | ~70–90 USD / Robotistan ~6.000–7.000 TL [K14] | ~6.000–7.000 TL | **Orta-Yüksek** (Robotistan'da listelenir; ancak yalnızca 4 mik ve sabit küçük çap) |

---

### 3. MCU–Linux Bağlantısı ve C9 İddiasının Doğrulanması

#### 3.1. UNO Q İç Bağlantı Mimarisi ve Hızlar
Arduino UNO Q'da Qualcomm QRB2210 (Linux MPU) ile STM32U585 (Zephyr MCU) arasında iki fiziksel yol belgelenmiştir [K1, K7, K8]:
1. **Varsayılan Yol — `Arduino_RouterBridge` (`arduino-router`, UART):**
   - Fiziksel hat: Linux `/dev/ttyHS1` ↔ STM32 `LPUART1` (`Serial1`).
   - Varsayılan hız: **115200 baud** (~92 kbit/s teorik 8N1 ham veri; MsgPack/RPC serileştirme ve `arduino-router` yönlendirme ek yüküyle pratik verim ~46 kbit/s `tahmin`).
   - Ölçülen gecikme: Küçük paketlerde `Bridge.call` gidiş-dönüş (RTT) **6–12 ms** (ortalama ~7,5–8,2 ms) [K8].
   - `arduino-router` durdurulup ham UART kullanılsa bile, pratik kararlı baud hızları `460800`–`921600` bps (~0,37–0,74 Mbit/s), ekstrem 4 Mbaud durumunda dahi teorik tavan **3,20 Mbit/s**'tir [K8].
2. **Alternatif Yol — Ham SPI Veriyolu (`/dev/spidev0.0` ↔ STM32 `SPI3`):**
   - Şematikte MPU ile MCU arasında dahili yüksek hızlı SPI bağlantısı mevcuttur; Linux tarafında `/dev/spidev0.0` üzerinden erişilir [K7, K8].
   - Topluluk/forum uygulamalarında pratik çalışma hızı **~10 MHz** dolayındadır [K7, K8] (%75 çerçeve/ioctl verimliliği `tahmin` ile **~7,5 Mbit/s** etkin akış; 16 MHz'e çıkılabilirse ~12 Mbit/s `tahmin`).
   - **Kritik Risk:** Varsayılan Arduino Core / App Lab yığını bu SPI köprüsünü ham DMA ses akışı için sunmaz; Zephyr tarafında özel DMA SPI slave sürücüsü, Linux tarafında C/ioctl `spidev` alıcısı ve paket çerçeveleme/senkronizasyon geliştirilmesi gerekir [K7, K8].
3. **Harici Yüksek Hızlı Yol — Linux USB-C (USB 3.1 + Hub):**
   - UNO Q'nun USB-C portu USB 3.1 (ve DisplayPort Alt-Mode) destekler; çok portlu bir USB-C hub üzerinden hem UVC USB kamera hem de UAC 2.0 çok kanallı USB ses cihazı aynı anda Debian Linux ALSA'ya bağlanabilir [K1, K8]. USB 2.0 High-Speed (480 Mbit/s) izokron ses aktarımı 9,2 Mbit/s'yi çok rahat taşır.

#### 3.2. Sayısal Bant Genişliği Doğrulaması ([bandwidth_calc.txt](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/hw-uno-q/logs/bandwidth_calc.txt))

**Tablo 4: Ham Ses Veri Hızı Hesapları (C9 ve Genişletilmiş Senaryolar)**

| Senaryo | Kanal | $f_s$ (kHz) | Bit/Örnek | Bant Genişliği (Mbit/s) | Veri Hızı (KB/s) | Bridge/UART'tan Geçer mi? | 10 MHz Raw SPI'dan Geçer mi? (`tahmin`) |
|---|---|---|---|---|---|---|---|
| **6 mik I2S (32-bit yuva, C9)** | 6 | 48,0 | 32 | **9,216** | 1125,0 | **HAYIR** | HAYIR (~7,5 Mbit/s < 9,216) |
| **6 mik I2S (24-bit paketli)** | 6 | 48,0 | 24 | **6,912** | 843,8 | **HAYIR** | SINIRDA (~7,5 Mbit/s) |
| **6 mik I2S (16-bit paketli, C9)** | 6 | 48,0 | 16 | **4,608** | 562,5 | **HAYIR** | **EVET** (~7,5 Mbit/s) |
| 7 mik I2S/TDM (32-bit yuva) | 7 | 48,0 | 32 | **10,752** | 1312,5 | **HAYIR** | HAYIR |
| 7 mik I2S/TDM (24-bit paketli) | 7 | 48,0 | 24 | **8,064** | 984,4 | **HAYIR** | HAYIR |
| 7 mik I2S/TDM (16-bit paketli) | 7 | 48,0 | 16 | **5,376** | 656,2 | **HAYIR** | **EVET** |
| 8 mik TDM-8 (32-bit yuva) | 8 | 48,0 | 32 | **12,288** | 1500,0 | **HAYIR** | HAYIR |
| 8 mik TDM-8 (16-bit paketli) | 8 | 48,0 | 16 | **6,144** | 750,0 | **HAYIR** | **EVET** |
| 6 mik @ 32 kHz (16-bit) | 6 | 32,0 | 16 | **3,072** | 375,0 | **HAYIR** (≤921k) | **EVET** |
| 6 mik @ 24 kHz (16-bit, Nyq 12 kHz) | 6 | 24,0 | 16 | **2,304** | 281,2 | **HAYIR** (≤921k) | **EVET** |
| 6 mik @ 16 kHz (16-bit, Nyq 8 kHz) | 6 | 16,0 | 16 | **1,536** | 187,5 | **HAYIR** (≤921k) | **EVET** |

#### 3.3. En Etkili Bant Genişliği Azaltma: MCU'da CSM Hesaplayıp Yalnızca Üst Üçgeni Göndermek
`acam/beamformer.py` frekans uzayında 3–10 kHz bandı için yalnızca çapraz spektral matrisin (CSM) köşegen dışı üst üçgen elemanlarını kullanır. **Tablo 5**, FFT + CSM biriktirmesinin STM32U585 MCU üzerinde yapılıp Linux'a saniyede 10 kare (10 FPS, 100 ms pencere) gönderilmesi halindeki bant genişliğini göstermektedir ([bandwidth_calc.txt](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/hw-uno-q/logs/bandwidth_calc.txt)):

**Tablo 5: MCU-Tarafı CSM Aktarımı Bant Genişliği (3–10 kHz, 48 kHz, 10 FPS)**

| CSM Paketleme Senaryosu | Frekans Bini | Matris Elemanı | Bayt / Kare | Bant Genişliği (kbit/s) | Sıkıştırma (vs 9,216 Mbit/s) |
|---|---|---|---|---|---|
| 6 mik, `nfft=512`, `complex64`, köşegen hariç | 75 | 15 | 9.000 B | **720,0 kbit/s** | **12,8×** |
| 6 mik, `nfft=512`, `complex64`, köşegen dahil | 75 | 21 | 12.600 B | **1008,0 kbit/s** | **9,1×** |
| 6 mik, `nfft=256`, `complex64`, köşegen hariç | 38 | 15 | 4.560 B | **364,8 kbit/s** | **25,3×** |
| 6 mik, `nfft=512`, `int16-IQ`, köşegen hariç | 75 | 15 | 4.500 B | **360,0 kbit/s** | **25,6×** |
| 7 mik, `nfft=512`, `complex64`, köşegen hariç | 75 | 21 | 12.600 B | **1008,0 kbit/s** | **9,1×** |

**STM32U585 (160 MHz Cortex-M33, FPU, 786 KB SRAM) Hesap Yükü (`tahmin`):**
- 100 ms kare (4800 örnek/kanal, `nfft=512`, %50 örtüşme → 17 STFT penceresi × 6 kanal = **102 adet 512-noktalı gerçek FFT / 100 ms**).
- CMSIS-DSP `arm_rfft_fast_f32(512)` (~15.000 çevrim/FFT `tahmin`) + 75 bin × 15 çift × 17 pencere CSM biriktirme (~20 çevrim/çarp-topla `tahmin`) ≈ **1,91 milyon çevrim / 100 ms**, yani 160 MHz saat bütçesinin yalnızca **~%12 CPU** kullanımı (`tahmin`)!
- DMA çift tampon (ping-pong) SRAM ihtiyacı: `6 × 4800 × 4 B × 2 = 225 KB` (786 KB SRAM'in **%28,6**'sı).
- **Sonuç:** MCU-CSM yaklaşımı veriyi 13×–25× küçültür (`360–720 kbit/s`); bu hız hem düşük saatli SPI'dan çok rahat hem de 921.600 baud (nfft=256 / int16-IQ) veya 2 Mbaud ham UART'tan dahi akabilir!

---

### 4. INMP441 Datasheet Değerleri ve Ultrasonik MEMS Seçenekleri

#### 4.1. TDK InvenSense INMP441 Resmi Datasheet Özeti (`DS-INMP441`) [K10]

| Parametre | Değer | Koşul / Not |
|---|---|---|
| **Arayüz** | 24-bit I2S (32-bit yuva, ikiye tümleyen MSB-ilk) | `L/R` pini ile tek `SD` hattında 2 mik (stereo) |
| **Hassasiyet ve Tolerans** | **−26 dBFS ±3 dB** | 1 kHz, 94 dB SPL (1 Pa); **kazanç kalibrasyonu veya PHAT ağırlıklandırma önerilir** |
| **SNR** | **61 dBA** | 20 Hz – 20 kHz A-ağırlıklı |
| **Akustik Aşırı Yük (AOP)** | **120 dB SPL** | %10 THD |
| **PSR (Güç Kaynağı Reddi)** | **−75 dBFS** | 217 Hz kare dalga |
| **Frekans Yanıtı (−3 dB)** | **60 Hz – 15 kHz** | Alt kesim 60 Hz, üst kesim 15 kHz; dahili dijital HPF −3 dB @ 3,7 Hz (`f_s = 48 kHz`) |
| **Dijital Filtre Özellikleri** | Geçiş bandı dalgalanması **±0,04 dB**; durdurma bandı zayıflatması **60 dB** | Dahili Σ-Δ ADC + desimasyon/anti-aliasing filtresi |
| **Saat Frekansı ($f_{SCK}$)** | **0,5 MHz – 3,2 MHz** (tipik 2,4 MHz) | **Sabit oran: $f_{SCK} = 64 \times f_{WS}$** |
| **Desteklenen Örnekleme ($f_s$)** | **7,8125 kHz – 50,0 kHz** | 48 kHz'de $f_{SCK} = 3,072$ MHz (3,2 MHz tavanının içinde) |
| **En Yüksek Kullanılabilir Frekans** | **~15 kHz** (−3 dB sınırı) | 3–10 kHz hedef bandı tamamen düz geçiş bandındadır; 15 kHz üstünde dik zayıflama → **ultrasonik (>20 kHz) için kullanılamaz** |
| **Grup Gecikmesi** | **$17,2 / f_s$** | 48 kHz'de **358,3 µs** (~17,2 örnek); 16 kHz'de **1075 µs** |
| **Mikrofonlar Arası Faz Uyumu** | **`doğrulanamadı`** | Datasheet'te mikrofonlar arası mutlak faz sapması/tolerans tablosu verilmemiştir; aynı `WS` ile etkinleştirme sonrası senkronizasyon **≤0,35 ms** |
| **Besleme ve Akım** | 1,8 V – 3,3 V, tipik **1,4 mA** | UNO Q'nun 3,3 V hattıyla doğrudan uyumlu |
| **Ürün Yaşam Döngüsü** | **Obsolete / EOL** (üretici parça bazında) [K10] | Çin kaynaklı hazır breakout modülleri piyasada bolca bulunmakla birlikte klon/parti farkı riski taşır |

#### 4.2. Gelecek Çalışma: Ultrasonik Basınçlı Hava Kaçağı (40–80 kHz) İçin MEMS Mikrofonlar
Fabrika ortamında basınçlı hava kaçakları 20 kHz üstünde (özellikle **35–80 kHz**) yoğun türbülans enerjisi üretir ve işitilebilir makine gürültüsünden çok daha temiz ayrışır [K13]. Ancak bunun için:
1. $f_s \ge 160\text{–}192\text{ kHz}$ örnekleme gerekir (INMP441'in 50 kHz ve 15 kHz sınırının çok ötesinde).
2. Mekanik muhafazada ses portu ön hacmi en aza indirilmelidir; aksi halde **Helmholtz rezonatörü** 40–80 kHz bandını zayıflatır [K13].

**Tablo 6: Ultrasonik Kaçak Tespiti İçin Uygun MEMS Mikrofon Adayları (`2026-11-22`)**

| Model | Üretici | Arayüz | Frekans Aralığı | Durum / Fiyat (Mouser/DigiKey) | UNO Q / MCU Uyumu |
|---|---|---|---|---|---|
| **SPH0641LU4H-1** | Knowles / Syntiant | Dijital **PDM** | **100 Hz – 80 kHz** (özel ultrasonik mod) | **Aktif / Stokta**, ~2,00–4,00 USD [K13] | STM32U585 `MDF1` yüksek PDM saatiyle (`4,8 MHz` vb.) **doğrudan uyumlu** |
| **IM70A135UT** | Infineon (XENSIV) | Analog (ultrasonik alıcı/verici) | **20 kHz – 100 kHz** | Aktif / endüstriyel [K13] | Harici çok kanallı eşzamanlı ADC (≥200 kSPS) gerekir |
| **SPU0410LR5H-QB** | Knowles | Analog | **100 Hz – 80 kHz** | EOL/NRND (kalan stok ~1–2,5 USD) [K13] | Harici eşzamanlı ADC gerekir |
| *(Not: IM73A135 / ICS-40730)* | Infineon / TDK | Analog | Yalnızca **20 Hz – 20 kHz** | Aktif (~2,5–2,9 USD) / NRND [K13] | **Ultrasonik değildir**, yalnızca yüksek SNR ses bandı içindir |

---

### 5. Arduino UNO Q Linux İşlemcisi (C10 Değerlendirmesi İçin)

**Tablo 7: Arduino UNO Q Linux Tarafı (MPU) Donanım Özellikleri** [K1, K2, K16]

| Bileşen | Özellik | Notlar (C10 / NumPy Beamforming Etkisi) |
|---|---|---|
| **SoC** | **Qualcomm Dragonwing QRB2210** | Robotics RB1 platformu tabanlı 11 nm sınıfı SoC |
| **CPU Çekirdekleri** | **4 × Arm Cortex-A53** (64-bit, ARMv8-A, in-order) | Raspberry Pi 3B+ / Zero 2 W ile aynı çekirdek mimarisi, ancak daha yüksek saat hızı |
| **Maks. Saat Hızı** | **2,0 GHz** | Sürekli yükte termal kısıtlama (throttling) profili `doğrulanamadı` |
| **SIMD / FPU** | **Arm NEON Advanced SIMD + VFPv4 FPU** (tek/çift duyarlık) | `float32`/`complex64` OpenBLAS/NEON vektörleştirmede `float64`'e göre belirgin avantaj sağlar |
| **Önbellek** | Çekirdek başı standart L1 + **512 KB paylaşımlı L2** | Küçük L2 önbelleği nedeniyle büyük matrislerde (`64×48` ızgara, `complex128`) bellek bant genişliği belirleyici olur |
| **RAM** | **2 GB** (`ABX00162`) veya **4 GB** (`ABX00173`) **LPDDR4X** | Çift kanal 2×16-bit @ **1804 MHz** (Pi 3'ün LPDDR2'sinden çok daha hızlı) |
| **Depolama** | 16 GB (`ABX00162`) veya 32 GB (`ABX00173`) **eMMC** | Debian Linux işletim sistemi |
| **GPU / DSP** | **Adreno 702 GPU** @ 845 MHz (OpenCL 2.0 / Vulkan 1.1) + **Hexagon QDSP6 v66** | İleri optimizasyon gerekirse GPU/OpenCL mümkün, ancak standart `numpy` CPU'da çalışır |
| **Bağlantı** | USB-C (USB 3.1 + DP Alt-Mode), Wi-Fi 5, BT 5.1 | USB kamera + isteğe bağlı USB ses arayüzü + web arayüzü |

---

## Kaynaklar

Tüm kaynaklara erişim tarihi: **`2026-11-22`**.

- **[K1]** Arduino Resmi UNO Q Dokümantasyonu ve Kullanıcı Kılavuzu: `https://docs.arduino.cc/hardware/uno-q/` ve `https://docs.arduino.cc/tutorials/uno-q/user-manual/`
- **[K2]** Arduino UNO Q Resmi Datasheet, Tam Pinout ve Şematik PDF Bağlantıları:
  - Datasheet: `https://docs.arduino.cc/resources/datasheets/ABX00162-ABX00173-datasheet.pdf`
  - Tam Pinout: `https://docs.arduino.cc/resources/pinouts/ABX00162-full-pinout.pdf`
  - Şematik: `https://docs.arduino.cc/resources/schematics/ABX00162-schematics.pdf`
- **[K3]** Arduino UNO Q Pinout ve Donanım İncelemeleri (JDIGITAL, JANALOG, JSPI, JMISC eşlemeleri): `https://deepbluembedded.com` (arama dizinli UNO Q pinout makalesi) ve `https://www.studiopieters.nl` (UNO Q pinout rehberi) — resmi `ABX00162` dokümanlarıyla çapraz doğrulandı.
- **[K4]** STMicroelectronics STM32U585xx Resmi Datasheet (`DS13086`, SAI1/SAI2/MDF1/ADF1 pin ve alternatif fonksiyon tabloları): `https://www.st.com/resource/en/datasheet/stm32u585xx.pdf`
- **[K5]** STMicroelectronics STM32U5 Serisi Resmi Referans Kılavuzu (`RM0456`, SAI senkronizasyonu `GCR.SYNCOUT/SYNCIN`, `xCR1.SYNCEN`, MDF1 6 filtre/çift kenar, SPI'da I2S olmaması): `https://www.st.com/resource/en/reference_manual/rm0456-stm32u5-series-armbased-32bit-mcus-stmicroelectronics.pdf`
- **[K6]** Arduino UNO Q Teknik Analiz ve Port Eşlemeleri: Electronics-Lab (`https://www.electronics-lab.com`) ve TinyGo / Arduino Forum `ABX00162` pinout notları (`https://forum.arduino.cc`).
- **[K7]** Arduino UNO Q `spidev` (`/dev/spidev0.0`), Zephyr devicetree/pinctrl ve SAI/I2S topluluk bulguları: `https://forum.arduino.cc` ve Hackster.io (`https://www.hackster.io`).
- **[K8]** Arduino UNO Q `arduino-router` / `Bridge` RPC (`/dev/ttyHS1` ↔ `LPUART1`, 115200 baud, 6–12 ms RTT) ve USB-C Hub teknik notları: `https://docs.arduino.cc/hardware/uno-q/`, `https://forum.arduino.cc`, `https://myembeddedstuff.com`.
- **[K9]** TDK InvenSense ICS-52000 TDM MEMS Mikrofon Resmi Datasheet (`DS-000121`): `https://invensense.tdk.com/wp-content/uploads/2016/05/DS-000121-ICS-52000-v1.3.pdf` ve DigiKey/Mouser fiyat listeleri (`https://www.digikey.com`, `https://www.mouser.com.tr`).
- **[K10]** TDK InvenSense INMP441 I2S MEMS Mikrofon Resmi Datasheet (`DS-INMP441`): `https://invensense.tdk.com/wp-content/uploads/2015/02/INMP441.pdf` ve Mouser ürün/yaşam döngüsü sayfası (`https://www.mouser.com`).
- **[K11]** Türkiye Bileşen Fiyat ve Stok Taraması (INMP441): Direnc.net (`https://www.direnc.net`), Özdisan (`https://www.ozdisan.com`), Robotistan (`https://www.robotistan.com`).
- **[K12]** PDM Mikrofon Modülleri ve Türkiye / Mouser Bulunabilirliği (`MP34DT01`, `IM69D130`, `SPH0641`): `https://www.mouser.com.tr`, `https://www.robotistan.com`, `https://www.direnc.net`, `https://www.ozdisan.com`.
- **[K13]** Ultrasonik MEMS Mikrofon Teknik Verileri ve Fiyatları: Knowles `SPH0641LU4H-1` (`https://www.alldatasheet.com/datasheet-pdf/pdf/791052/KNOWLES/SPH0641LU4H-1.html`), Infineon `IM70A135UT` / `IM73A135` (`https://www.infineon.com`), Knowles `SPU0410LR5H-QB` (`https://www.mouser.com`), Helmholtz rezonatör uygulama notu (`https://www.infineon.com`).
- **[K14]** USB Çok Kanallı Mikrofon Dizileri: Seeed Studio ReSpeaker (`https://www.seeedstudio.com`, `https://www.robotistan.com`), miniDSP UMA-8 v2 (`https://www.minidsp.com`).
- **[K15]** Arduino UNO Breakout Carrier (`ASX00085`) ve Media Carrier (`ASX00083`) Fiyat/Erişilebilirlik: `https://store.arduino.cc`, `https://www.digikey.com`, `https://www.mouser.co.uk`.
- **[K16]** Qualcomm Dragonwing QRB2210 Resmi İşlemci Özellikleri (Cortex-A53 @ 2,0 GHz, 512 KB L2, LPDDR4X 1804 MHz): `https://www.qualcomm.com`.
- **[K17]** Yerel Sayısal Doğrulama Logları: [bandwidth_calc.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/hw-uno-q/logs/bandwidth_calc.py) ve [bandwidth_calc.txt](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/hw-uno-q/logs/bandwidth_calc.txt).

---

## Güven

- **Yüksek güven:** UNO Q MCU/MPU temel mimarisi (`STM32U585AII6` + `QRB2210`), STM32U585'te 2×SAI (4 alt-blok) bulunması, SPI'da I2S olmaması, `SAI1 ↔ SAI2` donanımsal senkronizasyonu (`RM0456`), `MDF1` 6-kanal çift-kenarlı PDM desteği, klasik üst header'da yalnızca 2 SAI `SD` hattı (`A4/PC1`, `D11/PB15`) bulunması, INMP441 temel datasheet değerleri (`DS-INMP441`), C9 bant genişliği aritmetiği ve varsayılan 115200 baud Bridge/UART'ın ham 6-kanal sesi taşıyamayacağı bulgusu.
- **Orta güven:** `JMISC` alt konnektöründeki `PE3/PE6/PE7` pin eşlemeleri (birden çok bağımsız kaynakta tutarlı, ancak `ABX00162-schematics.pdf` doğrudan görsel olarak açılmadan %100 kesinleştirilemez), `/dev/spidev0.0 ↔ SPI3` pratik azami verim (~10 MHz civarı topluluk raporlarına dayalı), STM32U585 MCU-CSM CPU/SRAM yükü (`tahmin`) ve Türkiye anlık stok/fiyatları.
- **Düşük güven / `doğrulanamadı`:** `SAI2_SD_B` (`PC12`/`PG5`) pinlerinin `JMISC`'te bulunup bulunmadığı, INMP441'in mikrofonlar arası faz sapması toleransı (datasheet'te yok), QRB2210'un uzun süreli yükte termal saat düşümü (throttling) ve UNO Q'da `spidev0.0`'ın kesintisiz DMA ses akışında düşen paket (underrun) oranı.

---

## Öneri

30 Aralık 2026 teslim tarihi ve elde mevcut/kolay temin edilebilir **6 adet INMP441** varsayımı göz önüne alındığında, projedeki **en büyük iki risk** (1) klasik üst header'da 3. I2S veri hattının olmaması ve (2) varsayılan Bridge/UART'ın 4,6–9,2 Mbit/s ham sesi taşıyamamasıdır. Aşağıda önerilen bağlantı şeması ve kademeli yedek plan verilmektedir.

### Önerilen Mikrofon Bağlantı Şeması

#### Birincil Yol (Mevcut 6× INMP441 Korunacaksa — Breakout Carrier + MCU-CSM veya Raw SPI)
1. **Donanım eki:** 1 adet **Arduino UNO Breakout Carrier (`ASX00085`, ~10 €)** alınarak `JMISC` alt konnektöründeki 3,3 V MCU pinleri güvenli biçimde 2,54 mm header'a çıkarılır (**UYARI:** JMISC üzerindeki 1,8 V Qualcomm MPU pinlerine kesinlikle 3,3 V uygulanmamalıdır).
2. **Ortak saat ve 3 senkron stereo I2S veri hattı (toplam 6 INMP441, tümü 3,3 V besleme):**
   - **Master saat üreteci (`SAI2_Block_A`, Master RX, 48 kHz, 64×Fs = 3,072 MHz):**
     - `D13 (PB13)` = `SAI2_SCK_A` → **Tüm 6 INMP441'in `SCK` pinlerine paralel** (kısa/yıldız topoloji veya küçük 33 Ω seri sönümleme dirençli)
     - `A5 (PC0)` = `SAI2_FS_A` → **Tüm 6 INMP441'in `WS` pinlerine paralel**
   - **Veri Hattı 1 (Mik 0 = Sol `L/R=GND`, Mik 1 = Sağ `L/R=3,3V`):**
     - `D11 (PB15)` = `SAI2_SD_A` (`AF13`)
   - **Veri Hattı 2 (Mik 2 = Sol `L/R=GND`, Mik 3 = Sağ `L/R=3,3V`):**
     - `A4 (PC1)` (veya `JMISC Pin 10 / PE6`) = `SAI1_SD_A` (`AF13`, `SAI1_GCR.SYNCIN = SAI2`, `SYNCEN = 0b10`)
   - **Veri Hattı 3 (Mik 4 = Sol `L/R=GND`, Mik 5 = Sağ `L/R=3,3V`):**
     - `JMISC Pin 6 (PE3)` = `SAI1_SD_B` (`AF13`, `SAI1_B` dahili senkron `SYNCEN = 0b01` ile `SAI1_A`'ya veya `SYNCEN = 0b10` ile `SAI2`'ye kilitli)
   - *Ön/arka belirsizliği (S9):* 4. I2S hattı (`SAI2_SD_B`) header'da doğrulanamadığı için 7. mikrofon eklemek yerine **dizi arkasına ses yutucu sünger** konulması donanım riskini sıfırlar.
3. **MCU → Linux Veri Aktarımı (Önerilen: MCU'da CSM Hesabı + SPI veya Yüksek Hızlı UART):**
   - STM32U585'te CMSIS-DSP ile 100 ms karede 6 kanal × 512-pt RFFT + 3–10 kHz üst-üçgen CSM hesaplanır (~%12 CPU `tahmin`, ~225 KB DMA SRAM).
   - Linux'a yalnızca **9 KB/kare (~720 kbit/s @ 10 FPS)** gönderilir; bu sayede `spidev0.0` (2–4 MHz bile fazlasıyla yeter) veya `arduino-router` bypass edilmiş 2 Mbaud ham UART üzerinden kayıpsız aktarım sağlanır ve Linux CPU yükü de azalır.
   - *(Eğer ham ses WAV kaydı gerekiyorsa: 16-bit paketli `4,608 Mbit/s` akış için `spidev0.0` ≥10 MHz + DMA çift tamponlu Zephyr SPI slave gereklidir; ilk haftada mutlaka gerçek kartta stres testi yapılmalıdır.)*

#### Alternatif Temiz Yol (Breakout Carrier Yoksa ve Yeni Mikrofon Alınabiliyorsa — Yalnızca Klasik Üst Header)
- **Seçenek A (PDM / `MDF1`, 6 mikrofon, JMISC gerekmez):** `D9 (PB8) = MDF1_CCK0` ortak saat; `D6 (PB1) = MDF1_SDI0` (Mik 0–1), `D12 (PB14) = MDF1_SDI2` (Mik 2–3), `A5 (PC0) = MDF1_SDI4` (Mik 4–5). İleride `SPH0641LU4H-1` PDM mikrofonlarla aynı topoloji doğrudan **ultrasonik (80 kHz)** yükseltmesine de açık kalır.
- **Seçenek B (TDM / `ICS-52000`, 6–16 mikrofon, tek veri hattı):** `D13 (PB13) = SAI2_SCK_A`, `A5 (PC0) = SAI2_FS_A`, `D11 (PB15) = SAI2_SD_A`.

### Yedek Plan (30 Aralık 2026 Takvim Riskine Karşı Kademeli B/C/D Planları)

1. **Yedek Plan B — Klasik Üst Header'da 4 INMP441 (2 I2S Hattı, Sıfır Ek Donanım):**
   - `ASX00085` Breakout Carrier yetişmezse veya JMISC bağlantısı sorun çıkarırsa, klasik üst header'daki `SAI2_SD_A (D11)` + `SAI1_SD_A (A4)` ile **4 adet INMP441** (üçgen + merkez r=8 cm, `configs/geometry_tri8.json`) takılır. `README.md` simülasyonlarına göre tek kaynakta oda hatası hâlâ ~1,0° medyan düzeyindedir; 6→4 geçişi yalnızca tek-mikrofon arıza dayanıklılığını düşürür. Ham veri de `4×48k×16 = 3,072 Mbit/s`'ye iner.
2. **Yedek Plan C — Harici MCU USB UAC2 Ses Köprüsü (STM32/RP2040/ESP32-S3 → UNO Q USB-C Hub):**
   - UNO Q üzerinde Zephyr `SAI` + `SPI3` özel firmware geliştirme beklenenden uzun sürerse, 6× INMP441 ucuz bir harici geliştirme kartına (ör. 3 I2S/SAI pini açık bir STM32 Nucleo/BlackPill veya RP2040 PIO — PIO ile tek saatte 3–4 senkron I2S hattı kolayca yazılabilir) bağlanıp USB-C hub üzerinden UNO Q Linux'a standart **6 kanallı USB UAC2 ses kartı** (ALSA) olarak sunulur. Böylece UNO Q'nun MCU tarafındaki tüm Zephyr/Bridge karmaşıklığı tamamen ortadan kalkar!
3. **Yedek Plan D — Hazır Çok Kanallı USB Mikrofon Dizisi (`miniDSP UMA-8 v2`):**
   - Bütçe (~100–125 USD) ve tedarik izin verirse, Linux ALSA'da sürücüsüz 8-kanal ham ses veren `UMA-8 v2` doğrudan USB-C hub'a bağlanır (kısıt: sabit küçük dairesel açıklık nedeniyle 3–10 kHz'de hüzme genişliği 20 cm beşgene göre daha geniş olur).
4. **Örnekleme Hızını Düşürme Notu:** `f_s = 24 kHz` (Nyquist 12 kHz, 3–10 kHz bandını korur, 6×24k×16 = `2,304 Mbit/s`) ham SPI yükünü yarıya indirir ancak 921.600 baud UART için hâlâ fazladır; `f_s = 16 kHz` (`1,536 Mbit/s`) ise üst kesimi ~7,5 kHz'ye düşürerek hüzmeyi belirgin biçimde genişletir (`README.md` S6: 13–15°). Bu nedenle `f_s` düşürmek yerine **MCU-CSM** veya **USB UAC2 köprüsü** tercih edilmelidir.

---

## C9 Değerlendirmesi

**Hüküm: `KISMEN`**

- **Doğrulanan kısım:** `README.md`'deki veri hızı aritmetiği ve saat senkronizasyonu ilkesi doğrudur: `6 kanal × 48 kHz × 32 bit yuva = 9,216 Mbit/s (~9,2 Mbit/s)` ve `16 bit paketli = 4,608 Mbit/s (~4,6 Mbit/s)` ([bandwidth_calc.txt](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/hw-uno-q/logs/bandwidth_calc.txt)).
- **Çelişen / eksik kısım (proje için kritik):**
  1. Arduino UNO Q'nun **varsayılan MCU–Linux köprüsü** (`Arduino_RouterBridge` / `arduino-router`, `/dev/ttyHS1 ↔ LPUART1`, 115200 baud, ~0,09 Mbit/s teorik tavan, 6–12 ms RTT) ne 9,2 Mbit/s ne de 4,6 Mbit/s ham sesi **taşıyabilir**. Ham sesin taşınması için `arduino-router` bypass edilip dahili **SPI (`spidev0.0 ↔ SPI3`)** üzerinde özel Zephyr DMA slave + Linux C sürücüsü yazılması (16-bit paketli 4,6 Mbit/s için ≥10 MHz SPI) veya **MCU'da CSM hesaplayıp ~720 kbit/s gönderilmesi** zorunludur.
  2. Klasik UNO üst header'larında 6 INMP441 için gereken **3 stereo I2S veri hattı mevcut değildir** (yalnızca 2 `SAI_SD` hattı vardır: `A4/PC1` ve `D11/PB15`); 3. hat (`PE3 = SAI1_SD_B`) yalnızca 60-pin 1,27 mm `JMISC` alt konnektöründedir ve **Breakout Carrier (`ASX00085`)** gerektirir.

---

## Sonraki Adımlar

1. **Doğrudan PDF/Şema Kontrolü:** `ABX00162-schematics.pdf` ve `ABX00162-full-pinout.pdf` yerel olarak indirilip `PE3` (`JMISC Pin 6`), `PE6` (`JMISC Pin 10`), `PE7` (`JMISC Pin 12`) ve `PC12`/`PG5` (`SAI2_SD_B`) bağlantıları ile `SPI3` dahili MPU-MCU pinleri kesin olarak doğrulanmalıdır.
2. **Hafta 1 Donanım Risk Azaltma Deneyi (UNO Q elinize geçer geçmez):**
   - Önce klasik header'daki `D13/A5/D11/A4` üzerinde 2 stereo hat (4× INMP441) ile Zephyr `SAI2_A` (master) + `SAI1_A` (`SYNCEN=0b10` slave) donanım senkronizasyonunu osiloskop/lojik analizör veya ortak alkış kaydıyla (0-örnek kayma) doğrulayın.
   - Eşzamanlı olarak `/dev/spidev0.0 ↔ STM32 SPI3` üzerinde 10–16 MHz sürekli DMA aktarım hızını ve paket kaybı oranını 60 saniyelik testle ölçün.
3. **INMP441 Gerçek Parti Karakterizasyonu:** Piyasadaki INMP441 breakout modülleri EOL/üçüncü parti üretim olduğundan, satın alınan 8 modülün aynı akustik kaynak karşısında göreli kazanç (±3 dB) ve göreli faz sapması ölçülüp en uyumlu 6'lı seçilmelidir.
