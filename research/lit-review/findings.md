# Literatür ve Açık Kaynak Araştırması — Arduino UNO Q Tabanlı Düşük Maliyetli Akustik Kamera

**Araştırma tarihi / Erişim tarihi:** `2026-11-22`  
**Kapsam:** 6 adet INMP441 I2S MEMS mikrofon, $r = 10\text{ cm}$ beşgen+merkez düzlemsel dizi ($\approx 20\text{ cm}$ açıklık), 3–10 kHz geniş bant, Arduino UNO Q (Qualcomm Dragonwing QRB2210 4× ARM Cortex-A53 @ 2,0 GHz + STM32U585) tabanlı düşük maliyetli akustik kamera prototipi.

---

## Soru

1. Düşük maliyetli MEMS akustik kamera projelerinde ve açık kaynak kütüphanelerde (Acoular, ODAS, pyroomacoustics vb.) hangi mikrofon sayıları, dizi geometrileri ve algoritmalar kullanılmaktadır; uygulamada hangi pratik sorunlarla karşılaşılmaktadır?
2. Delay-and-Sum (DAS) sonrası algoritmalar (SRP-PHAT, CLEAN-SC, DAMAS, Functional Beamforming, MUSIC) 6 mikrofonlu ve 20 cm açıklıklı bir dizide **C8** senaryosunda (12–20° arayla, biri 6 dB zayıf iki kaynak) ne kadar iyileştirme sağlar? 6 mikrofon kısıtında sınırları nelerdir ve Arduino UNO Q sınıfı (ARM Cortex-A53) bir işlemcide gerçek zamanlı (~10 FPS) çalışabilirler mi?
3. Basınçlı hava kaçağının akustik frekans içeriği nedir? 3–10 kHz duyulabilir bandı gerçek endüstriyel gürültü altında kaçak tespiti için fiziksel olarak yeterli midir, yoksa baskın ve ayırt edici enerji ultrasonik bölgede (20–60+ kHz) midir (**C11**)?
4. Ticari akustik kameralar (Fluke ii900/ii910, FLIR Si124/Si2-LD, Sorama CAM64/CAM iV64s, Crysound CRY2623) mikrofon sayısı, frekans aralığı, çalışma mesafesi, hassasiyet ve fiyat sınıfı açısından nasıl konumlanır?
5. Tek frekanslı/tonal kaynaklar (**C6**) ve düzlemsel dizilerde ön/arka belirsizliği (**C7**) için literatürde hangi çözümler önerilmektedir?

---

## Yöntem

- Hakemli dergi makaleleri ve konferans bildirileri (IEEE, Elsevier *Applied Acoustics* / *Measurement* / *Robotics and Autonomous Systems*, Springer *CEAS Aeronautical Journal*, *Journal of Sound and Vibration*, *International Journal of Aeroacoustics*, *JASA*, MDPI *Electronics* / *Sensors*, BeBeC, Inter-Noise), uluslararası standartlar (ISO/IEC 15938-4, NIOSH/OSHA gürültü sınırları) ve resmi üretici dokümanları/datasheet'leri (Fluke, Teledyne FLIR, Sorama, Crysound, Arduino, miniDSP, Seeed Studio) öncelikli kaynak olarak tarandı.
- Proje bağlamı için repo kökündeki `README.md` ve `acam/beamformer.py` salt okunur olarak incelendi (mevcut `acam/beamformer.py` frekans uzayında CSM tabanlı DAS/SRP-PHAT ve köşegen silme — `remove_diag=True` — uygulamaktadır).
- Doğrudan ölçülemeyen gömülü işlemci FPS değerleri ve piyasa fiyat aralıkları açıkça `tahmin` olarak işaretlendi; üretici sitesinde sabit yayımlanmayan veya doğrulanamayan bilgiler `doğrulanamadı` olarak kaydedildi.

---

## Bulgular

### 1. Düşük Maliyetli MEMS Akustik Kamera Projeleri ve Açık Kaynak Kütüphaneler

Açık kaynak ekosistem üç ana katmanda yoğunlaşmaktadır: (i) **yüksek çözünürlüklü akustik görüntüleme ve ters evrişim** (Acoular), (ii) **gömülü gerçek zamanlı kaynak yerelleştirme/takip** (ODAS), (iii) **oda simülasyonu ve algoritma prototipleme** (pyroomacoustics). Donanım tarafında ise USB köprülü 16 kanallı MEMS kartları (miniDSP UMA-16), Raspberry Pi HAT'leri (ReSpeaker 6-Mic), FPGA-SoC tabanlı özel diziler (M3-AC) ve MCU (STM32/ESP32) + INMP441 prototipleri öne çıkmaktadır.

#### Tablo 1. Açık kaynak akustik dizi kütüphaneleri ve düşük maliyetli MEMS projeleri

| Proje / Kütüphane | Tür | Mik. Sayısı & Türü | Geometri / Açıklık | Algoritma | Hedef Donanım | Başlıca Pratik Sorunlar | Kaynak (Erişim: 2026-11-22) |
|---|---|---|---|---|---|---|---|
| **Acoular** | Python kütüphanesi | Esnek (tipik 16–64+) | İsteğe bağlı (spiral, ızgara vb.) | FDBF (DAS), CLEAN-SC, DAMAS, Functional BF, CMF | PC / Raspberry Pi (çevrimdışı veya yakın gerçek zamanlı) | İleri ters evrişim (DAMAS) gömülü ARM'da ağır; gerçek zamanlı video bindirme için ek akış (SpectAcoular/OpenCV) gerekir | Sarradj & Herold (2017), https://doi.org/10.1016/j.apacoust.2016.09.015 ; https://github.com/acoular/acoular |
| **ODAS** | C kütüphanesi | Tipik 4–16 (testte 16) | Açık/kapalı 2B/3B diziler | SRP-PHAT-HSDA (hiyerarşik arama), M3K Kalman takibi | Raspberry Pi 3 (ARM Cortex-A53) ve gömülü Linux | Harita (ısı haritası) değil ayrık yön/takip (SSL/SST) odaklı; düşük kanal sayısında açısal çözünürlük sınırlı | Grondin & Michaud (2019), https://doi.org/10.1016/j.robot.2019.01.002 ; https://arxiv.org/abs/1812.00115 ; https://github.com/introlab/odas |
| **pyroomacoustics** | Python + C++ paketi | Esnek | 2B/3B isteğe bağlı | ISM/ışın izleme RIR, DAS, MVDR, MUSIC, SRP-PHAT | PC (simülasyon/prototipleme) | Gerçek zamanlı gömülü dağıtım için değil, simülasyon ve referans doğrulama amaçlı | Scheibler et al. (2018), https://doi.org/10.1109/ICASSP.2018.8461310 ; https://github.com/LCAV/pyroomacoustics |
| **miniDSP UMA-16 + Acoular** (`rabeaifeanyi/acoustic-camera`) | DIY/akademik akustik kamera | 16 dijital MEMS (XMOS USB) | 4×4 düzenli dikdörtgen (URA) | Frekans-uzayı DAS / Acoular + OpenCV bindirme | PC / Raspberry Pi + USB kamera | Düzenli 4×4 ızgara yüksek frekansta ızgara lobu (grating lobe) üretir; USB kart maliyeti ~200+ USD (`doğrulanamadı`: güncel TR fiyatı) | https://www.minidsp.com/applications/microphone-array/acoustic-camera ; https://github.com/rabeaifeanyi/acoustic-camera |
| **M3-AC** (Vandendriessche et al., 2021) | Akademik gömülü akustik kamera | 12 dijital PDM MEMS | Eşmerkezli 2 halka (iç 4, dış 8); $d_{\min}=23{,}2\text{ mm}$, $D=81{,}3\text{ mm}$ | Zaman-uzayı DAS (240×180 – 640×480) | SoC FPGA (Zynq sınıfı) + USB kamera | Yüksek kanal/PDM veri hızını CPU tek başına taşıyamadığı için FPGA ön işleme (decimation + beamforming) gerekir | Vandendriessche et al. (2021), https://doi.org/10.3390/electronics10030317 |
| **ReSpeaker 6-Mic Circular Array** | Gömülü geliştirme kiti | 6 MEMS (AC108 ADC/TDM) | Dairesel 6'lı HAT | SRP-PHAT / ODAS / DoA | Raspberry Pi (I2S/TDM) | Küçük çap (~7–8 cm `doğrulanamadı`: tam PCB çapı) nedeniyle düşük/orta frekansta geniş ana lob; merkezsiz dairede yan lob artışı | https://wiki.seeedstudio.com/ReSpeaker_6-Mic_Circular_Array_Kit_for_Raspberry_Pi/ |
| **STM32 / ESP32 + INMP441 / PDM** (`mcbridejc/acoustic-array-tools`, `absorbdmg/edge-acoustic-detection`) | DIY gömülü diziler | 2–8 PDM veya I2S (INMP441) | Doğrusal / küçük düzlemsel | GCC-PHAT, temel DAS | STM32H7 / ESP32-S3 (+ Jetson/PC) | Çoklu I2S senkronizasyonu, DMA bant genişliği ve MCU'da yüksek çözünürlüklü 2B ısı haritası kısıtı | https://github.com/mcbridejc/acoustic-array-tools |

**Projemize etkisi:**
- Mevcut `acam/beamformer.py` tasarımının yalnızca `numpy` ile frekans-uzayı CSM + SRP-PHAT çalıştırması, Acoular'ın ağır bağımlılıklarından kaçınması ve ODAS'tan farklı olarak doğrudan 2B kamera bindirme ısı haritası üretmesi gömülü Arduino UNO Q mimarisiyle oldukça uyumludur.
- Ancak literatürdeki hemen tüm çok kanallı MEMS projelerinde **en kritik donanım darboğazı** kanallar arası örnek-düzeyi senkronizasyon ve çoklu I2S/PDM veri aktarım hattıdır (bu nedenle M3-AC FPGA, UMA-16 XMOS, ReSpeaker ise çok kanallı TDM codec kullanır).

**Somut öneri:**
- `acam` paketini sade `numpy` tabanlı çekirdek olarak koruyun; çevrimdışı doğrulama ve algoritmik kıyaslama için **Acoular**'ı yalnızca referans kıyas aracı (benchmark) olarak kullanın.
- Çoklu I2S senkronizasyonu UNO Q MCU header'ında sorun çıkarırsa, literatürdeki standart çıkış yolu olan **TDM codec / XMOS USB çok kanallı ses arayüzü** yedek planını hazır tutun (`@hw-uno-q` bulgularıyla uyumlu biçimde).

---

### 2. DAS'tan Sonraki Algoritmalar, C8 İddiası ve UNO Q (ARM Cortex-A53) Gerçek Zamanlı Fizibilitesi

`README.md` (satır 139–141), 12–20° arayla biri −6 dB zayıf iki kaynakta 20 cm açıklık ve 6 mikrofonla zayıf kaynağın en iyi %26–%58 oranında ayrılabildiğini belirtmekte ve *"açıklıkla ya da CLEAN-SC gibi ters evrişim algoritmalarıyla düzelir (ekstra)"* değerlendirmesini yapmaktadır. Literatür verileri bu ifadenin **önemli fiziksel ve algoritmik sınırları** olduğunu göstermektedir.

#### Fiziksel Çözünürlük Sınırı (Rayleigh Kriteri)
$D = 0{,}20\text{ m}$ dairesel açıklık ve $c = 343\text{ m/s}$ için Rayleigh açısal çözünürlük sınırı $\theta_R \approx 1{,}22\,\lambda / D$:
- $f = 3\text{ kHz}$ ($\lambda = 11{,}43\text{ cm}$): $\theta_R \approx 40{,}0^\circ$
- $f = 6{,}5\text{ kHz}$ ($\lambda = 5{,}28\text{ cm}$): $\theta_R \approx 18{,}5^\circ$
- $f = 10\text{ kHz}$ ($\lambda = 3{,}43\text{ cm}$): $\theta_R \approx 12{,}0^\circ$

Dolayısıyla **C8 senaryosundaki 12–20° ayrım, 3–10 kHz bandının alt ve orta kısmında Rayleigh sınırının altında, yalnızca üst uçta (7–10 kHz) Rayleigh sınırı civarındadır.**

#### Tablo 2. DAS sonrası algoritmaların 6 mikrofon ($M=6$, $D=20\text{ cm}$) ve UNO Q (~10 FPS) açısından karşılaştırması

| Algoritma | Temel Kaynak (DOI / URL, Erişim: 2026-11-22) | C8 (12–20°, −6 dB) İyileştirme Potansiyeli ($M=6$) | $M=6$ ve Yankılı Oda Sınırları | `remove_diag=True` Uyumluluğu | UNO Q (4× Cortex-A53 @ 2,0 GHz) ~10 FPS Fizibilitesi |
|---|---|---|---|---|---|
| **Frekans-uzayı DAS** | Merino-Martínez et al. (2019), https://doi.org/10.1007/s13272-019-00383-4 | Referans taban (düşük; yan lob −8,9 ila −10,3 dB, geniş ana lob) | Rayleigh sınırıyla kısıtlı; güçlü kaynağın ana/yan lobu −6 dB kaynağı örter | Uyumlu | **Evet (~10+ FPS)** (`tahmin`) |
| **SRP-PHAT** *(mevcut `acam`)* | DiBiase (2000), Brown Univ. PhD; Grondin & Michaud (2019), https://doi.org/10.1016/j.robot.2019.01.002 | **Mevcut taban (≤%29 pent10, ≤%58 opt R≤12).** Yankıda en gürbüz yöntem | PHAT beyazlatması zayıf yüksek-SNR bantlarla gürültülü bantları eşitler; ana lob yine Rayleigh sınırında | Uyumlu | **Evet (~10+ FPS)** (ODAS, RPi 3 Cortex-A53 @ 1,2 GHz'de 16 mik ile gerçek zamanlı; UNO Q 2,0 GHz @ 6 mik daha hafif) |
| **Functional Beamforming** ($\nu$) | Dougherty (2014), http://bebec.eu/Downloads/BeBeC2014/Papers/BeBeC-2014-01.pdf ; Merino-Martínez et al. (2016), https://doi.org/10.2514/1.C033691 | **Orta (yankısızda ana lobu daraltır, dinamik aralığı büyütür).** 64+ mik dizilerde ~6× çözünürlük / ~30× dinamik aralık raporlanır; ancak $M=6$'da kazanç çok daha mütevazıdır | $M=6$'da yüksek $\nu$ faz/kalibrasyon hatalarına aşırı duyarlıdır; zayıf kaynağı (−6 dB) üstel sıkıştırma nedeniyle daha da bastırabilir | **Doğrudan uyumsuz!** Pozitif yarı-tanımlı CSM gerektirir; köşegen silme negatif özdeğer üretir (çözüm: özdeğer kırpma veya Hald 2017 https://doi.org/10.1121/1.4997923 ) | **Evet (~10 FPS mümkün, `tahmin`)** — $F \approx 75$ adet $6\times 6$ Hermitian özdeğer ayrışımı <1 ms ek yük (`tahmin`) |
| **CLEAN-SC** | Sijtsma (2007), https://doi.org/10.1260/147547207783359459 ; HR-CLEAN-SC: Sijtsma et al. (2017), https://doi.org/10.1177/1475472X17713034 | **Sınırlı–Orta (yalnızca >15–18° ve düşük yankıda).** Güçlü kaynağın koherent yan loblarını soyarak −6 dB kaynağı ortaya çıkarabilir; ancak standart CLEAN-SC **Rayleigh sınırını aşamaz** | $M=6$'da kirli haritanın yan lobları yüksektir (−9 dB), 12–15°'de iki ana lob birleştiğinde tepe ortaya kayar ve iki kaynak tek kaynak gibi soyulabilir. Yankılı odada (RT60=0,4 s) koherent yansımalar uzamsal koherans varsayımını bozar | Uyumlu (ancak köşegen silme altında kaynak gücü ve iterasyon kararlılığı dikkat ister) | **Sınırda (~5–10 FPS, `tahmin`)** — 2–5 iterasyonla $M=6$'da $O(K \cdot F \cdot G \cdot M^2)$ düşük, ancak Python döngüsü yerine vektörize/C gerekir |
| **DAMAS** | Brooks & Humphreys (2006), https://doi.org/10.1016/j.jsv.2005.12.046 | **Zayıf / Kararsız ($M=6$'da).** Büyük dizilerde (32–64+ mik) altın standarttır; 6 mikrofonda ters problem ağır derecede eksik-belirlenmiş (ill-conditioned) | $G=1728$ bilinmeyen için yalnızca $M(M-1)/2=15$ bağımsız çift vardır; gürültü ve yankıda sahte noktalar üretir | Uyumlu | **Hayır (<0,5 FPS, `tahmin`)** — Her frekans bini için $1728\times 1728$ PSF matrisi ve yüzlerce Gauss-Seidel iterasyonu Cortex-A53'te gerçek zamanlı olamaz |
| **MUSIC** | Schmidt (1986), https://doi.org/10.1109/TAP.1986.1143830 | **Yankısızda Yüksek, Yankılıda Kötü.** $M=6$ ile teoride $K \le M-1=5$ bağımsız kaynak için Rayleigh-altı süper-çözünürlük verir | Kaynak sayısı $K$ önceden bilinmelidir; yankılı odadaki koherent yansımalar sinyal alt-uzayını çökerterek (rank kaybı) yanlış tepeler üretir | **Doğrudan uyumsuz!** Pozitif tanımlı kovaryans matrisi gerektirir (`remove_diag=False` olmalı) | **Evet (~10 FPS mümkün, `tahmin`)** — $6\times 6$ özdeğer ayrışımı çok hızlıdır, ancak pratik güvenilirliği yankıda düşüktür |

**Projemize etkisi:**
- `README.md`'deki *"CLEAN-SC gibi ters evrişim algoritmalarıyla düzelir"* ifadesi **fazla iyimserdir**. Standart CLEAN-SC de Rayleigh sınırıyla kısıtlıdır (Sijtsma et al., 2017) ve 6 mikrofonlu seyrek dizide yankılı oda (RT60 = 0,4 s) koşullarında güvenilir bir "mucize çözüm" değildir.
- Arduino UNO Q'nun Linux işlemcisi (Qualcomm QRB2210, 4× ARM Cortex-A53 @ 2,0 GHz, 2–4 GB LPDDR4X; https://docs.arduino.cc/hardware/uno-q/ ve https://docs.arduino.cc/resources/datasheets/ABX00162-datasheet.pdf) için **SRP-PHAT** mevcut donanımla en gürbüz ve 10 FPS'e en uygun temel yöntemdir.

**Somut öneri:**
- Ana gerçek zamanlı hat için **SRP-PHAT**'ı koruyun; harita görselleştirme keskinliği isteniyorsa ek deney olarak **düşük üslü Functional Beamforming ($\nu = 2\text{--}4$, özdeğer kırpmalı)** veya **2–3 iterasyonlu CLEAN-SC** yalnızca opsiyonel "deneysel yüksek-kontrast modu" olarak test edilmelidir (DAMAS ve standart MUSIC gerçek zamanlı ürün hattına eklenmemelidir).
- `README.md` / proje sunumunda C8 için *"6 mikrofon ve 20 cm açıklığın Rayleigh sınırı nedeniyle iki yakın kaynağın ayrımı (~12–20°, −6 dB) sınırlıdır; CLEAN-SC yalnızca yankısız/az yankılı ortamda sınırlı katkı sağlar"* şeklinde gerçekçi ifade kullanılmalıdır.

---

### 3. Basınçlı Hava Kaçağının Frekans İçeriği ve C11 Fiziksel Geçerliliği (KRİTİK BULGU)

Projemizin temel uygulama senaryosu "fabrika basınçlı hava kaçağı tespiti" olup, çalışma bandı **3–10 kHz** (INMP441 I2S MEMS mikrofon, 48 kHz örnekleme) olarak belirlenmiştir. Literatür ve aeroakustik ölçekleme yasaları bu seçimi iki farklı rejimde değerlendirmeyi zorunlu kılar:

#### A. Fiziksel Mekanizma ve Strouhal Ölçeklemesi
Basınçlı hava (endüstride tipik $4\text{--}8\text{ bar}$ / $0{,}4\text{--}0{,}8\text{ MPa}$) küçük bir delik veya gevşek bağlantıdan dışarı kaçtığında boğulmuş (choked) türbülanslı jet akışı oluşur ve hem duyulabilir ($<20\text{ kHz}$) hem ultrasonik ($20\text{--}100+\text{ kHz}$) geniş bantlı gürültü üretir (Eret & Meskell, 2012, https://doi.org/10.1155/2012/689379 ; Dudić et al., 2012, https://doi.org/10.1016/j.measurement.2012.04.019 ).

Jet/orifis gürültüsünün baskın tepe frekansı Strouhal ölçeklemesiyle belirlenir:
$$f_p = \frac{St \cdot U}{d}$$
Burada boğulmuş hava jeti için karakteristik hız $U \approx 343\text{ m/s}$ ve orifis/jet kararsızlıkları için tipik Strouhal sayısı $St \approx 0{,}20\text{--}0{,}50$ aralığındadır (aeroakustik jet literatürü; orifis analizleri, bkz. Kaynaklar). Bu ölçekleme küçük kaçakların neden ultrasonik bölgede baskın olduğunu doğrudan gösterir:
- **$d = 0{,}5\text{ mm}$ iğne deliği (pinhole) kaçak:** $f_p \approx 137\text{ kHz}$ ($St=0{,}2$ için) — enerjinin baskın bölümü ultrasonik bantta; yakın alanda (0,6 MPa) toplam seviye ~85–95 dB SPL mertebesinde ancak enerji ağırlıklı olarak >15–40 kHz'dedir.
- **$d = 1{,}0\text{ mm}$ küçük kaçak:** $f_p \approx 68{,}6\text{ kHz}$ ($St=0{,}2$); deneysel çalışmalarda $1\text{ mm}$ deliklerde (0,3–0,6 MPa) ana enerji yoğunlaşması **15–40+ kHz** aralığındadır.
- **$d = 3\text{--}5\text{ mm}$ büyük kaçak / açık pnömatik nozül:** $f_p \approx 14\text{--}23\text{ kHz}$ — kuyruğu 3–10 kHz duyulabilir banda belirgin enerji taşır (insan kulağının duyabildiği güçlü tıslama).

#### B. Endüstriyel Arka Plan Gürültüsü vs. 3–10 kHz Bandı
- **Fabrika arka plan gürültüsü:** Tipik endüstriyel tesislerde motorlar, kompresörler, presler, hidrolik sistemler ve HVAC kaynaklı arka plan gürültüsü **<10–15 kHz** bandında yoğunlaşır. İş güvenliği standartlarında (NIOSH REL: 85 dBA 8 saat, 3 dB değişim oranı; OSHA Action Level: 85 dBA, PEL: 90 dBA — https://www.cdc.gov/ ve https://www.osha.gov/ ) endüstriyel ortamlarda 80–95 dBA sürekli gürültü olağandır ve işitme kaybının 3–6 kHz'de yoğunlaşması bu banttaki endüstriyel gürültü enerjisinin yüksekliğinin göstergesidir.
- **Ultrasonik tercih nedeni:** Endüstriyel ultrasonik kaçak dedektörleri standart olarak **38–40 kHz** merkez frekansına ayarlanır; ticari akustik kameralar da 2 kHz'den başlayabilse de gerçek fabrika kaçak tespitinde **20–52 kHz** (Fluke ii900) veya **20–100+ kHz** (Fluke ii910, FLIR Si2-LD) pencerelerini kullanır. Çünkü bu frekanslarda makine arka plan gürültüsü keskin biçimde düşer ve kısa dalga boyu yüksek yönlülük sağlar.
- **Duyulabilir bantta başarılan akademik istisnalar:**
  1. **Eret & Meskell (2012)** (https://doi.org/10.1155/2012/689379 ): 40 kHz örnekleme (<20 kHz, özellikle ~15,5 kHz dar/geniş bantlar) ve düzlemsel mikrofon dizisiyle basınçlı hava kaçaklarını (1,05–1,57 bar(a) açık tüp/orifis akışları) yerelleştirebilmiştir; ancak bu çalışma 3–10 kHz değil 15,5–20 kHz'e kadar çıkan üst duyulabilir bandı ve laboratuvar/kontrollü arka plan koşullarını kullanmıştır.
  2. **Johnson et al. (2020, Fraunhofer IDMT — IDMT-ISA-Compressed-Air veri seti)** (https://doi.org/10.5281/zenodo.7551606 ): 48 kHz örneklemeli duyulabilir bant sesleriyle CNN sınıflandırması yapmıştır; ancak bu çalışma **beamforming ile uzamsal görüntüleme değil**, yakın mikrofon + derin öğrenme ile "kaçak var/yok" sınıflandırmasıdır ve yoğun fabrika/hidrolik gürültüsü altında sınıflandırma doğruluğunun (veri artırma olmadan) %53 düzeylerine kadar düşebildiği sonraki kıyaslamalarda görülmüştür.

#### Tablo 3. Basınçlı hava kaçağı tespiti: 3–10 kHz (prototipimiz) vs. 20–60+ kHz (endüstriyel standart)

| Ölçüt | 3–10 kHz Duyulabilir Bant (INMP441 Prototipimiz) | 20–60+ kHz Ultrasonik Bant (Ticari Standart) | Kaynak (Erişim: 2026-11-22) |
|---|---|---|---|
| **Küçük kaçak enerjisi ($d=0{,}5\text{--}1\text{ mm}$, 6–7 bar)** | Düşük (spektrumun alt kuyruğu; $f_p \gg 10\text{ kHz}$) | **Baskın tepe bölgesi** (özellikle 20–45 kHz) | Eret & Meskell (2012), https://doi.org/10.1155/2012/689379 ; Dudić et al. (2012), https://doi.org/10.1016/j.measurement.2012.04.019 |
| **Büyük kaçak / açık hava nozülü ($d \ge 2\text{--}5\text{ mm}$)** | **Yeterli enerji (belirgin duyulabilir tıslama)** | Yüksek enerji | Aynı kaynaklar + aeroakustik Strouhal ölçeklemesi |
| **Fabrika arka plan gürültüsü (<10–15 kHz, ~85 dBA)** | **Yüksek maskeleme riski!** Motor, pres, HVAC doğrudan bu bantta | **Çok düşük maskeleme** (arka plan gürültüsü >20 kHz'de hızla söner) | Fluke ii900 / FLIR Si2 teknik dokümanları: https://www.fluke.com/en-us/product/industrial-imaging/ii900 , https://www.flir.com/products/si2-ld/ |
| **Atmosferik sönümleme ve menzil** | Düşük sönümleme (teoride uzun menzil, ancak gürültü sınırlar) | Daha yüksek sönümleme, fakat yüksek SNR sayesinde 10–200 m menzil | Eret & Meskell (2012); FLIR Si2-LD (0,3–200 m) |
| **20 cm açıklıkta Rayleigh çözünürlüğü** | Geniş (12°–40°; 3–10 kHz) | Çok keskin (3°–6°; 20–40 kHz) | Temel kırınım fiziği ($\theta_R \approx 1{,}22\lambda/D$) |

**Projemize etkisi (README ile gerilim):**
- `README.md`'deki 3–10 kHz bandı seçimi **500–4000 Hz konuşma bandına göre çok daha keskin hüzme verdiği için doğrudur** (C11'in optik/hüzme kısmı doğrulanır).
- **ANCAK** projenin *"fabrika basınçlı hava kaçağı tespiti"* olarak konumlandırılması gerçek endüstriyel saha için kritik bir fiziksel kısıtla çelişmektedir: **Gürültülü bir fabrikada (80–95 dBA) küçük basınçlı hava kaçaklarının (≤1 mm) 3–10 kHz bandında güvenilir tespiti pratik değildir**; zira kaçak enerjisinin baskın ve gürültüden ayrışan kısmı **20–60+ kHz ultrasonik bölgededir**. 3–10 kHz bandı yalnızca sessiz/düşük gürültülü laboratuvar ortamında büyük debili bir hava kaçağını (ör. basınçlı hava tabancası/nozül, yüksek basınçlı belirgin tıslama) veya yapay 3–10 kHz demo seslerini (telefon gürültüsü, anahtar şıngırtısı) göstermek için fiziksel olarak geçerlidir.

**Somut öneri:**
1. **Demo senaryosu:** Demo için sessiz/orta gürültülü odada belirgin duyulabilir tıslama üreten bir kaynak (ör. basınçlı hava nozülü/valf sızıntısı, 3–10 kHz bant-geçirmeli beyaz gürültü hoparlörü veya anahtar şıngırtısı) kullanın; gerçek fabrika gürültüsü altında mikro-kaçak vaadinde bulunmayın.
2. **Proje konumlandırması (Arduino Project Hub & rapor):** Sistemi *"Arduino UNO Q ile 3–10 kHz duyulabilir yüksek-frekanslı düşük maliyetli akustik kamera prototipi (kanıt-konsepti)"* olarak tanımlayın ve gerçek endüstriyel basınçlı hava kaçağı tespiti için **ultrasonik MEMS mikrofonlara (≥40–65 kHz, ör. Knowles SPH0641LU4H-1 / Infineon IM70A135UT sınıfı — `@hw-uno-q` donanım önerisine bağlı)** yükseltmeyi açıkça "Gelecek Çalışma / v2" olarak konumlandırın.

---

### 4. Ticari Akustik Kameralar Karşılaştırma Tablosu (Arduino Project Hub Konumlandırması İçin)

*Not: İlk taramalarda bazı üçüncü parti distribütör siteleri Fluke ii900/ii910 için hatalı biçimde "128 mikrofon" yazmaktadır; resmi Fluke dokümanları her iki modelde de **64 dijital MEMS mikrofon** olduğunu doğrulamaktadır.*

#### Tablo 4. Ticari akustik kameralar ve Arduino UNO Q prototipimizin karşılaştırması

| Model | Mikrofon Sayısı | Frekans Aralığı | Çalışma Mesafesi | Kaçak Hassasiyeti (Üretici Verisi) | Fiyat Sınıfı (USD, Piyasa Aralığı) | Resmi / Birincil Kaynak (Erişim: 2026-11-22) |
|---|---|---|---|---|---|---|
| **Fluke ii900** | 64 dijital MEMS | 2 kHz – 52 kHz | 0,5 m – >50 m (yeni rev. >70 m) | 7 bar'da 10 m'den $2{,}5\text{ cm}^3/\text{s}$ (0,005 CFM @ 100 PSI) | ~$15.000 – $18.000 (`tahmin`; resmi liste fiyatı `doğrulanamadı`) | https://www.fluke.com/en-us/product/industrial-imaging/ii900 |
| **Fluke ii910** | 64 dijital MEMS | 2 kHz – 100 kHz | 0,5 m – 120 m | Yüksek hassasiyetli kaçak + kısmi deşarj (PDQ) / mekanik arıza | ~$22.000 – $25.000+ (`tahmin`; resmi liste fiyatı `doğrulanamadı`) | https://www.fluke.com/en-us/product/industrial-imaging/ii910 |
| **FLIR Si124** *(önceki nesil)* | 124 MEMS | 2 kHz – 65 kHz (bazı alt modellerde 100 kHz'e dek) | ~0,3 m – 130 m | Endüstriyel basınçlı hava / PD | ~$12.000 – $20.000 (`tahmin`; resmi liste fiyatı `doğrulanamadı`) | https://www.flir.com/products/si124/ |
| **FLIR Si2-LD** *(güncel seri)* | 124 düşük gürültülü MEMS | 2 kHz – 130 kHz | 0,3 m – 200 m | 2,5 m'den $\ge 0{,}0032\text{ l/dk}$; 6 m'den $\ge 0{,}0044\text{ l/dk}$ | ~$15.000 – $24.000+ (`tahmin`; modele göre LD/PD/Pro) | https://www.flir.com/products/si2-ld/ |
| **Sorama CAM64** *(Ar-Ge)* | 64 MEMS (160×160 mm) | Uzak alan BF: 1,2–15 kHz (yakın alan holografi: 25 Hz–23,4 kHz) | Yakın alan – orta/uzak mesafe | Ar-Ge ürün gürültüsü haritalama | ~$10.000 – $18.000 (`tahmin`; yazılım paketine göre) | https://sorama.eu/products/sorama-cam64 |
| **Sorama CAM iV64 / iV64s** *(el tipi)* | 64 MEMS | 10 Hz – 120 kHz (BF: 60–120 kHz'e kadar) | 0,3 m – 120 m | Endüstriyel kaçak + PD (ATEX iV64Ex seçeneği) | iV64s Core: ~$4.000 – $5.630 (€3.999–€4.799); iV64: ~$11.870; Ex: ~$17.000+ (distribütör verisi) | https://sorama.eu/products/sorama-cam-iv64 |
| **Crysound CRY2623** | 128 MEMS | 2 kHz – 48 kHz | 0,3 m – 120 m | Gaz/vakum kaçağı + PD sınıflandırma | ~$7.000 – $12.000 (`tahmin`; resmi liste fiyatı `doğrulanamadı`) | https://www.crysound.com/product/cry2623-industrial-acoustic-imaging-camera/ |
| **Bizim Prototipimiz (Arduino UNO Q)** | **6 adet INMP441 I2S MEMS** (+2 yedek) | **3 kHz – 10 kHz** (duyulabilir yüksek bant) | **~0,5 m – 5 m** (`tahmin`, oda/demo mesafesi) | Kontrollü ortamda geniş bantlı tıslama / yüksek debili kaçak kanıt-konsepti | **<$100 – $150 sınıfı** (`tahmin`, UNO Q + 6 INMP441 + USB kamera; kesin BOM `@hw-uno-q` verisine bağlı) | `README.md` + https://docs.arduino.cc/hardware/uno-q/ |

**Projemize etkisi:**
- Ticari kameralar ile prototipimiz arasında **~50×–250× maliyet farkı** vardır; buna karşılık ticari cihazlar **10×–21× daha fazla mikrofon** (64–128 vs. 6) ve **5×–13× daha geniş üst frekans bandı** (48–130 kHz vs. 10 kHz) kullanır.
- Sorama CAM64'ün uzak-alan Ar-Ge beamforming bandının (1,2–15 kHz) bizim 3–10 kHz bandımıza çok yakın olması dikkat çekicidir: Bu, duyulabilir/yüksek-duyulabilir akustik görüntülemenin **Ar-Ge, eğitim, mekanik ses teşhisi ve prototipleme** için meşru ve değerli bir alan olduğunu gösterir.

**Somut öneri:**
- Arduino Project Hub sayfasında bu tabloyu doğrudan kullanarak projeyi *"10.000–25.000 dolarlık ticari akustik kameraların çalışma fiziğini (CSM beamforming + optik bindirme) <150 dolarlık açık kaynak Arduino UNO Q donanımında öğreten ve doğrulayan erişilebilir platform"* olarak konumlandırın.

---

### 5. Tek Frekanslı (Tonal) Kaynaklar (C6) ve Düzlemsel Dizilerde Ön/Arka Belirsizliği (C7) İçin Literatür Çözümleri

#### A. Tek Frekanslı / Tonal Kaynaklar (C6)
Beşgen+merkez ($r=10\text{ cm}$) dizide en kısa mikrofonlar arası mesafe $d_{\min} = 10\text{ cm}$ olduğundan uzamsal örtüşme (spatial aliasing) frekansı:
$$f_{\text{alias}} = \frac{c}{2 d_{\min}} = \frac{343}{0{,}20} \approx 1{,}715\text{ kHz}$$
Dolayısıyla 4 kHz ve 7 kHz tek frekanslı tonlar uzamsal örtüşme sınırının 2,3× ve 4,1× üzerindedir; düzenli/yarı-düzenli aralıklar nedeniyle ~0 dB düzeyinde hayalet tepeler (grating lobes) oluşur. Geniş bantlı kaynaklarda farklı frekansların ızgara lobları farklı açılara düştüğü için toplamda birbirini sönümler; tek frekansta bu sönümleme gerçekleşmez.

#### Tablo 5. C6 (Tonal kaynaklar) için literatürdeki çözümler

| Çözüm Yaklaşımı | Literatür Kaynağı (Erişim: 2026-11-22) | Mekanizma | $M=6$, $D=20\text{ cm}$ Prototipimizde Etkinlik | Uygulama Maliyeti |
|---|---|---|---|---|
| **Spektral Düzlük Ölçütü (SFM / Wiener Entropisi) ile Tonalite Detektörü** | Johnston (1988), https://doi.org/10.1109/49.608 ; Dubnov (2004), https://doi.org/10.1109/LSP.2004.831663 ; MPEG-7 ISO/IEC 15938-4; Hu et al. (2020), https://doi.org/10.1109/TIM.2020.3010044 | Geometrik ortalamanın aritmetik ortalamaya oranı ($\text{SFM} = \frac{\exp(\frac{1}{F}\sum \ln S_f)}{\frac{1}{F}\sum S_f}$): beyaz/geniş bant gürültüde $\to 1$, saf tonda $\to 0$. Eşik altında (ör. $\text{SFM} < 0{,}15\text{--}0{,}25$) panelde "tonal kaynak — konum güvenilmez" uyarısı | **Çok yüksek (koruyucu önlem olarak).** Yanlış yerelleştirmeyi engellemez ama kullanıcıyı yanıltıcı hayalet tepelerden korur | **Çok düşük** (mevcut `csm` içindeki FFT güç spektrumundan <0,05 ms ek maliyet) |
| **Ortak Asal (Coprime) / Düzensiz / Spiral Geometri** | Bush & Xiang (2015), https://doi.org/10.1121/1.4922572 | Aralıkların ortak katlarını kırarak ızgara loblarını bastırır | **Düşük–Orta** ($M=6$ ve $d_{\min}\ge 2\text{ cm}$ kart boyutu kısıtında 7 kHz'de tek frekans yan loblarını sıfırlayamaz — `README.md` S7 sonuçları bunu doğruluyor: opt R≤12'de bile 19–20° hata) | Düşük (mekanik değişiklik) |
| **Frekans Çeşitliliği / Harmonik Birleştirme** | Geniş bant beamforming literatürü | Tonal kaynakta harmonikler varsa (ör. $f_0, 2f_0, 3f_0$) birlikte işlemek | **Koşullu** (saf sinüs ıslıkta harmonik yoktur) | Düşük |

#### B. Düzlemsel Dizilerde Ön/Arka Belirsizliği (C7)
Tüm-yönlü (omnidirectional) mikrofonlar $z = 0$ düzleminde yer aldığında $(x, y, +z)$ ve $(x, y, -z)$ yönlerindeki kaynaklar her mikrofona birebir aynı varış zamanı farklarını ($\tau_m$) üretir; bu nedenle yazılım tarafında düzlemsel bir diziden ön/arka ayrımı matematiksel olarak imkânsızdır.

#### Tablo 6. C7 (Ön/arka belirsizliği) için literatürdeki çözümler

| Çözüm Yaklaşımı | Literatür Kaynağı (Erişim: 2026-11-22) | Mekanizma ve Performans | Avantaj / Dezavantaj ($M=6$ UNO Q İçin) |
|---|---|---|---|
| **Akustik Yalıtım Perdesi / Sert Arka Plaka + Açık Hücreli Sünger (Baffle / Absorber)** | Shen et al. (2016), *JVE*, https://doi.org/10.21595/jve.2016.17195 ; gözenekli sünger yutma verileri (3–10 kHz) | Dizinin arkasına yerleştirilen sert plaka + 25–50 mm açık hücreli akustik sünger ($\alpha \approx 0{,}70\text{--}0{,}95$ @ 3–10 kHz) arka-yarımküreden gelen kısa dalga boylu ($\lambda = 3{,}4\text{--}11{,}4\text{ cm}$) sesleri doğrudan zayıflatır ve kasa içi yansımayı keser | **En pratik çözüm:** Ek mikrofon, ek I2S hattı ve ek CPU maliyeti **yok**. 3–10 kHz dalga boyu küçük olduğu için 20 cm'lik sert gövde + 25–30 mm sünger yüksek akustik gölgeleme (baffle etkisi) sağlar |
| **Çift Katmanlı / 3B Düzlem-Dışı Dizi (ör. merkezin 2–5 cm arkasına 7. mikrofon)** | 3B / çift katmanlı dizi literatürü (ayrıca bkz. repo `experiments/front_back.py`) | $z \ne 0$ bileşeni ekleyerek $\tau(+z) \ne \tau(-z)$ simetrisini kırar | **Yüksek donanım maliyeti, dar marj:** 4. I2S hattı gerektirir; tek arka mikrofonla `README.md`'de belirtilen ~1,5 dB ön/arka farkı gerçek mikrofon faz/kazanç toleransı ve yankı altında kolayca kaybolabilir |
| **Kardiyoit / 1. Derece Yönlü Mikrofonlar** | Benesty/Chen sınıfı ön-arka oranı optimizasyonu, *JASA* (2018), https://doi.org/10.1121/1.5082548 | Sensör düzeyinde arka-yarımküreyi bastırır | **Tedarik kısıtı:** INMP441 tüm-yönlüdür; ucuz, yaygın dijital I2S kardiyoit MEMS breakout modülleri piyasada neredeyse yoktur (`doğrulanamadı`: INMP441 fiyat sınıfında doğrudan eşdeğer I2S kardiyoit modül) |

**Projemize etkisi ve somut öneri (C6 & C7):**
- **C6 için:** Mevcut `acam/beamformer.py` çıktısına sıfır donanım maliyetiyle **Spektral Düzlük Ölçütü (SFM)** tabanlı tonalite dedektörü ekleyin; $\text{SFM}$ düşükse web panelinde "Tonal kaynak algılandı — harita hayalet tepe içerebilir" uyarısı gösterin.
- **C7 için:** 7. arka mikrofon (4. I2S hattı, yalnızca ~1,5 dB marj) yerine **mekanik akustik baffle (kapalı 3D baskı / kontrplak arka gövde + 25–30 mm açık hücreli akustik sünger kaplama)** kullanın. Bu çözüm hem donanımı 6 kanalda (3 I2S hattı) tutar hem de 3–10 kHz bandında fiziksel olarak daha güçlü ön/arka bastırma potansiyeli sunar (gerçek prototipte önden/arkadan 3–10 kHz hoparlör testiyle dB farkı ölçülmelidir).

---

## C6, C7, C8 ve C11 İçin Literatür Perspektifinden Değerlendirme

| İddia | README / Proje İddiası | Literatür Hükmü | Gerekçe Özeti |
|---|---|---|---|
| **C6** | Tek frekanslı (tonal) seslerde (4 kHz, 7 kHz) tüm 6'lı düzlemsel diziler hayalet tepeler üretir (yan lob ~0 dB, hata 5–27°); çözüm olarak spektrum tabanlı uyarı önerilir. | **DOGRULANDI** | $d_{\min} = 10\text{ cm} \implies f_{\text{alias}} \approx 1{,}72\text{ kHz}$. 4–7 kHz'de uzamsal örtüşme kaçınılmazdır; geniş bantlı sönümleme tek frekansta çalışmaz. SFM / Wiener entropisi tabanlı tonalite uyarısı (Johnston 1988; Dubnov 2004; ISO/IEC 15938-4) literatürde yerleşik ve en uygun çözümdür. |
| **C7** | Düzlemsel dizi ön/arka ayrımı yapamaz; 7. arka mikrofon (2–5 cm) simülasyonda ~1,5 dB farkla çözer; daha basit alternatif arka ses yutucu süngerdir. | **DOGRULANDI** *(arka baffle/sünger öncelikli)* | $z=0$ düzleminde tüm-yönlü mikrofonlarda ayna simetrisi kesindir. Literatür (Shen et al., 2016) düzlemsel dizilerde arka yalıtım perdesi (baffle) + yutucu kullanımını destekler; 3–10 kHz'de 25–50 mm sünger ($\alpha \approx 0{,}7\text{--}0{,}95$) + sert arka gövde, 4. I2S hattı gerektiren ve ~1,5 dB dar marjlı 7. mikrofondan pratikte çok daha rasyoneldir. |
| **C8** | 12–20° arayla, biri 6 dB zayıf iki kaynakta 20 cm açıklık ve 6 mikrofonla zayıf kaynak güvenilir ayrılamaz (≤%58); *"CLEAN-SC gibi ters evrişim algoritmalarıyla düzelir."* | **KISMEN** *(fiziksel sınır DOĞRU, "CLEAN-SC ile düzelir" ifadesi FAZLA İYİMSER)* | 20 cm açıklıkta 3–10 kHz Rayleigh sınırı 12°–40°'dir; iki kaynağın ayrım zorluğu literatürle tam uyumludur. **Ancak** standart CLEAN-SC de Rayleigh sınırıyla kısıtlıdır (Sijtsma et al., 2017), 6 mikrofonda yüksek yan loblar ve yankılı odadaki koherent yansımalar CLEAN-SC/DAMAS/MUSIC performansını ciddi biçimde zayıflatır. |
| **C11** | 500–4000 Hz'de leke çok geniştir, bu yüzden 3–10 kHz geniş bant seçilmiştir ve sistem "fabrika basınçlı hava kaçağı tespiti" için hedeflenmektedir. | **KISMEN** *(3–10 kHz hüzme/demo avantajı DOĞRU; gerçek fabrika küçük kaçak tespiti SINIRLI/ÇELİŞKİLİ)* | 3–10 kHz bandı 500–4000 Hz'e göre çok daha dar hüzme sağlar ve kontrollü ortamda büyük kaçak/tıslama/demo için geçerlidir. **Fakat** endüstriyel küçük basınçlı hava kaçaklarının ($0{,}5\text{--}1\text{ mm}$, 6–7 bar) tepe enerjisi Strouhal ölçeklemesine göre ultrasonik bölgededir (15–60+ kHz) ve fabrika arka plan gürültüsü (<10–15 kHz, ~85 dBA) 3–10 kHz'i maskeler. Ticari cihazların tamamı bu yüzden 48–130 kHz'e kadar çalışır. |

---

## Güven

- **Konu 1 (Açık kaynak kütüphaneler ve MEMS projeleri):** **Yüksek** — Doğrudan hakemli makaleler (Acoular, ODAS, pyroomacoustics, M3-AC) ve resmi GitHub/üretici dokümanlarına dayanmaktadır.
- **Konu 2 (DAS sonrası algoritmalar, C8 ve UNO Q 10 FPS):** **Yüksek (algoritmik sınırlar)** / **Orta (UNO Q FPS tahmini)** — Algoritmik sınırlar (Rayleigh, pozitif tanımlı CSM, yankı) temel hakemli yayınlarla kesinleşmiştir; UNO Q üzerinde CLEAN-SC/Functional BF çalışma süresi henüz donanımda ölçülmediği için `tahmin` düzeyindedir (`@perf` benchmark sonuçlarıyla birleştirilmelidir).
- **Konu 3 (Basınçlı hava kaçağı spektrumu ve C11):** **Yüksek** — Aeroakustik Strouhal fiziği, Eret & Meskell (2012), Dudić et al. (2012), Fraunhofer IDMT (2020), NIOSH/OSHA standartları ve tüm ticari kameraların frekans aralıkları birbiriyle tam tutarlıdır.
- **Konu 4 (Ticari akustik kameralar):** **Yüksek (teknik özellikler)** / **Orta (fiyatlar)** — Mikrofon sayısı, frekans aralığı ve mesafeler resmi üretici kaynaklarıyla doğrulandı (Fluke ii900/ii910'daki 64 MEMS bilgisi dahil); üreticiler sabit liste fiyatı yayımlamadığı için fiyatlar piyasa/distribütör aralığı (`tahmin`) olarak verildi.
- **Konu 5 (C6 ve C7 çözümleri):** **Yüksek** — Temel sinyal işleme (SFM) ve akustik perde/yutucu literatürüyle doğrudan desteklenmektedir.

---

## Öneri

1. **Proje anlatımını ve demo senaryosunu netleştirin (C11):** Arduino Project Hub ve proje raporunda sistemi *"3–10 kHz duyulabilir yüksek-frekanslı, düşük maliyetli akustik kamera prototipi (kanıt-konsepti)"* olarak konumlandırın. Demoda sessiz/kontrollü odada yüksek debili basınçlı hava nozülü veya 3–10 kHz geniş bantlı ses kaynağı kullanın; gürültülü fabrikada küçük kaçak (≤1 mm) tespiti için **ultrasonik MEMS (≥40 kHz) yükseltmesini** açıkça v2 yol haritasına koyun.
2. **Çekirdek algoritma olarak SRP-PHAT'ta kalın (C8):** UNO Q üzerinde 10 FPS gerçek zamanlı akış için mevcut frekans-uzayı SRP-PHAT en doğru ve en gürbüz tercihtir. `README.md`'deki *"CLEAN-SC ile düzelir"* notunu Rayleigh sınırı ve 6-mikrofon/yankı kısıtını belirtecek şekilde yumuşatın. İstenirse yalnızca deneysel bir dalda düşük üslü Functional Beamforming ($\nu=2\text{--}3$, özdeğer kırpmalı) veya 2–3 iterasyonlu CLEAN-SC simülasyonla test edilsin.
3. **C6 için SFM tonalite uyarısı ekleyin:** `Beamformer` CSM hesaplaması sırasında zaten elde edilen güç spektrumundan Spektral Düzlük Ölçütü (SFM) hesaplayıp panelde "Tonal kaynak — konum güvenilmez" bayrağı gösterin.
4. **C7 için 7. mikrofon yerine akustik baffle + sünger kullanın:** 3D baskı kapalı gövde arkasına 25–30 mm açık hücreli akustik sünger ekleyerek 3–10 kHz arka kaynakları bastırın; donanımı 6 mikrofon (3 I2S hattı) karmaşıklığında tutun.
5. **Project Hub karşılaştırma tablosu:** Tablo 4'ü doğrudan kullanarak $10.000–$25.000 sınıfındaki ticari cihazlarla aradaki erişilebilirlik/eğitim farkını ve fiziksel ödünleşimleri (6 vs. 64–128 mikrofon, 10 kHz vs. 48–130 kHz) şeffaf biçimde sunun.

---

## Sonraki Adımlar

- **Simülasyon/deney doğrulaması (isteğe bağlı):** `acam` üzerinde $M=6$, $D=20\text{ cm}$ ve RT60 = 0,4 s koşullarında 3 iterasyonlu CLEAN-SC ve özdeğer kırpmalı Functional Beamforming ($\nu=2, 4$) ile C8 senaryosunun (12–20°, −6 dB) sayısal olarak test edilip gerçek iyileşme oranının ölçülmesi.
- **Gerçek donanım baffle testi (C7):** Prototip gövdesi üretildiğinde, arkasına 25–30 mm açık hücreli akustik sünger ekli ve eksiz durumda 3–10 kHz hoparlörle ön/arka bastırma farkının (dB) ölçülmesi.
- **Gerçek hava kaçağı spektrum ölçümü (C11):** Prototip INMP441 mikrofonla gerçek bir kompresör/basınçlı hava nozülü (ör. 4–6 bar, 1 mm vs. 3 mm ağız) 1 m mesafeden kaydedilerek 3–10 kHz bandındaki gerçek SNR'nin laboratuvar ve gürültülü ortamda doğrulanması.
- **Ultrasonik v2 araştırması:** `@hw-uno-q` donanım raporundaki ultrasonik MEMS mikrofon adaylarıyla birlikte 96–192 kHz örnekleme ve 20–60 kHz bandı için UNO Q veri yolu fizibilitesinin değerlendirilmesi.

---

## Kaynaklar

Tüm bağlantılar `2026-11-22` tarihinde doğrulandı/erişildi:

1. **Acoular (Makale):** Sarradj, E., & Herold, G. (2017). *A Python framework for microphone array data processing*. Applied Acoustics, 116, 50–58. https://doi.org/10.1016/j.apacoust.2016.09.015 (Erişim: 2026-11-22)
2. **Acoular (Kod & Dokümantasyon):** https://github.com/acoular/acoular ; https://www.acoular.org/ (Erişim: 2026-11-22)
3. **ODAS (Makale & Preprint):** Grondin, F., & Michaud, F. (2019). *Lightweight and optimized sound source localization and tracking methods for open and closed microphone array configurations*. Robotics and Autonomous Systems, 113, 63–80. https://doi.org/10.1016/j.robot.2019.01.002 ; https://arxiv.org/abs/1812.00115 (Erişim: 2026-11-22)
4. **ODAS (Kod):** https://github.com/introlab/odas (Erişim: 2026-11-22)
5. **pyroomacoustics (Makale & Kod):** Scheibler, R., Bezzam, E., & Dokmanić, I. (2018). *Pyroomacoustics: A Python package for audio room simulation and array processing algorithms*. Proc. IEEE ICASSP 2018, pp. 351–355. https://doi.org/10.1109/ICASSP.2018.8461310 ; https://github.com/LCAV/pyroomacoustics (Erişim: 2026-11-22)
6. **M3-AC FPGA MEMS Akustik Kamera:** Vandendriessche, J., da Silva, B., Lhoest, L., Braeken, A., & Touhafi, A. (2021). *M3-AC: A Multi-Mode Multithread SoC FPGA Based Acoustic Camera*. Electronics (MDPI), 10(3), 317. https://doi.org/10.3390/electronics10030317 (Erişim: 2026-11-22)
7. **miniDSP UMA-16 Akustik Kamera Uygulama Notu & GitHub:** https://www.minidsp.com/applications/microphone-array/acoustic-camera ; https://github.com/rabeaifeanyi/acoustic-camera (Erişim: 2026-11-22)
8. **Seeed Studio ReSpeaker 6-Mic Circular Array:** https://wiki.seeedstudio.com/ReSpeaker_6-Mic_Circular_Array_Kit_for_Raspberry_Pi/ (Erişim: 2026-11-22)
9. **STM32H7 Gömülü Beamforming Projesi:** https://github.com/mcbridejc/acoustic-array-tools (Erişim: 2026-11-22)
10. **Akustik Görüntüleme Yöntemleri Derlemesi:** Merino-Martínez, R., Sijtsma, P., Snellen, M., Ahlefeldt, T., Antoni, J., Bahr, C. J., Blacodon, D., Ernst, D., Finez, A., Funke, S., Geyer, T. F., Haxter, S., Herold, G., Huang, X., Humphreys, W. M., Leclère, Q., Malgoezar, A., Michel, U., Padois, T., Pereira, A., Picard, C., Sarradj, E., Siller, H., Simons, D. G., & Spehr, C. (2019). *A review of acoustic imaging methods using phased microphone arrays*. CEAS Aeronautical Journal, 10(1), 197–230. https://doi.org/10.1007/s13272-019-00383-4 (Erişim: 2026-11-22)
11. **CLEAN-SC:** Sijtsma, P. (2007). *CLEAN based on spatial source coherence*. International Journal of Aeroacoustics, 6(4), 357–374. https://doi.org/10.1260/147547207783359459 (Erişim: 2026-11-22)
12. **High-Resolution CLEAN-SC (Rayleigh Sınırı):** Sijtsma, P., Merino-Martinez, R., Malgoezar, A. M. N., & Snellen, M. (2017). *High-resolution CLEAN-SC: Theory and experimental validation*. International Journal of Aeroacoustics, 16(4–5), 274–298. https://doi.org/10.1177/1475472X17713034 (Erişim: 2026-11-22)
13. **DAMAS:** Brooks, T. F., & Humphreys, W. M. (2006). *A deconvolution approach for the mapping of acoustic sources (DAMAS) determined from phased microphone arrays*. Journal of Sound and Vibration, 294(4–5), 856–879. https://doi.org/10.1016/j.jsv.2005.12.046 (Erişim: 2026-11-22)
14. **Functional Beamforming:** Dougherty, R. P. (2014). *Functional Beamforming*. 5th Berlin Beamforming Conference (BeBeC-2014-01). http://bebec.eu/Downloads/BeBeC2014/Papers/BeBeC-2014-01.pdf (Erişim: 2026-11-22)
15. **Functional Beamforming Kıyaslama:** Merino-Martínez, R., Snellen, M., & Simons, D. G. (2016). *Functional beamforming applied to imaging of flyover noise on landing aircraft*. Journal of Aircraft, 53(6), 1830–1843. https://doi.org/10.2514/1.C033691 (Erişim: 2026-11-22)
16. **CSM Köşegen Optimizasyonu (Pozitif Yarı-Tanımlı CSM):** Hald, J. (2017). *Removal of incoherent noise from an averaged cross-spectral matrix*. The Journal of the Acoustical Society of America, 142(2), 846–854. https://doi.org/10.1121/1.4997923 (Erişim: 2026-11-22)
17. **MUSIC:** Schmidt, R. O. (1986). *Multiple emitter location and signal parameter estimation*. IEEE Transactions on Antennas and Propagation, 34(3), 276–280. https://doi.org/10.1109/TAP.1986.1143830 (Erişim: 2026-11-22)
18. **SRP-PHAT (Temel Tez):** DiBiase, J. H. (2000). *A high-accuracy, low-latency technique for talker localization in reverberant environments using microphone arrays*. Ph.D. dissertation, Brown University (DOI yok; bkz. Grondin & Michaud 2019 atıfı: https://doi.org/10.1016/j.robot.2019.01.002 ). (Erişim: 2026-11-22)
19. **Basınçlı Hava Kaçağı & Mikrofon Dizisi:** Eret, P., & Meskell, C. (2012). *Microphone arrays as a leakage detection tool in industrial compressed air systems*. Advances in Acoustics and Vibration, 2012, Article ID 689379. https://doi.org/10.1155/2012/689379 (Erişim: 2026-11-22)
20. **Basınçlı Hava Kaçağı Ultrason Ölçümü:** Dudić, S., Ignjatović, I., Šešlija, D., Blagojević, V., & Stojiljković, M. (2012). *Leakage quantification of compressed air using ultrasound and infrared thermography*. Measurement, 45(7), 1689–1694. https://doi.org/10.1016/j.measurement.2012.04.019 (Erişim: 2026-11-22)
21. **Duyulabilir Bant Basınçlı Hava Kaçağı Veri Seti (Fraunhofer IDMT):** Johnson, D., Kirner, J., Grollmisch, S., & Liebetrau, J. (2020). *Compressed air leakage detection using acoustic emissions with neural networks*, Inter-Noise 2020, pp. 5662–5673; IDMT-ISA-Compressed-Air veri seti: https://doi.org/10.5281/zenodo.7551606 (Erişim: 2026-11-22)
22. **Arduino UNO Q Resmi Doküman & Datasheet:** https://docs.arduino.cc/hardware/uno-q/ ; https://docs.arduino.cc/resources/datasheets/ABX00162-datasheet.pdf (Erişim: 2026-11-22)
23. **Fluke ii900 / ii910 Resmi Sayfalar:** https://www.fluke.com/en-us/product/industrial-imaging/ii900 ; https://www.fluke.com/en-us/product/industrial-imaging/ii910 (Erişim: 2026-11-22)
24. **Teledyne FLIR Si124 / Si2-LD Resmi Sayfalar:** https://www.flir.com/products/si124/ ; https://www.flir.com/products/si2-ld/ (Erişim: 2026-11-22)
25. **Sorama CAM64 / CAM iV64 Resmi Sayfalar:** https://sorama.eu/products/sorama-cam64 ; https://sorama.eu/products/sorama-cam-iv64 (Erişim: 2026-11-22)
26. **Crysound CRY2623 Resmi Sayfa:** https://www.crysound.com/product/cry2623-industrial-acoustic-imaging-camera/ (Erişim: 2026-11-22)
27. **Spektral Düzlük Ölçütü (SFM):** Johnston, J. D. (1988). *Transform coding of audio signals using perceptual noise criteria*. IEEE JSAC, 6(2), 314–332. https://doi.org/10.1109/49.608 ; Dubnov, S. (2004). *Generalization of spectral flatness measure for non-Gaussian linear processes*. IEEE Signal Processing Letters, 11(8), 698–701. https://doi.org/10.1109/LSP.2004.831663 (Erişim: 2026-11-22)
28. **Mikrofon Dizisi & Spektral Düzlük:** Hu, D., Chen, Z., & Yin, F. (2020). *Frequency response analytical calibration based on spectral flatness for microphone arrays*. IEEE Transactions on Instrumentation and Measurement. https://doi.org/10.1109/TIM.2020.3010044 (Erişim: 2026-11-22)
29. **Ortak Asal (Coprime) Geniş Bant Dizi & Izgara Lobu:** Bush, D., & Xiang, N. (2015). *Broadband implementation of coprime linear microphone arrays for direction of arrival estimation*. JASA, 138(1), 447–456. https://doi.org/10.1121/1.4922572 (Erişim: 2026-11-22)
30. **Akustik Yalıtım Perdeli (Baffle) Düzlemsel Dizi (C7):** Shen, L., Chu, Z., Yang, Y., & Wang, G. (2016). *A new beamforming microphones array with acoustic insulation baffle*. Journal of Vibroengineering, 18(5), 3319–3330. https://doi.org/10.21595/jve.2016.17195 (Erişim: 2026-11-22)
31. **Ön-Arka Oranı Maksimizasyonu (Yönlü Beamforming, C7):** *Microphone array beamforming based on maximization of the front-to-back ratio*. JASA, 2018. https://doi.org/10.1121/1.5082548 (Erişim: 2026-11-22)
32. **Endüstriyel Gürültü Sınırları (NIOSH / OSHA):** https://www.cdc.gov/niosh/noise/ ; https://www.osha.gov/noise (Erişim: 2026-11-22)
