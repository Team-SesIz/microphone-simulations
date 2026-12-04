# Kompakt 6-Mikrofonlu Dizilerde İleri Beamforming Algoritmaları — Araştırma Raporu (`@algo`)

## 0. Yönetici Özeti

Bu çalışma, kompakt 6-mikrofonlu delikli kart dizilerinde (`R = 6, 7, 8 cm`, 2,54 mm ızgara; üst ve merkez kameralı) açıklık küçülmesinin yarattığı ana lob genişlemesini ve iki-kaynak ayrım kaybını **`6×6` PSD korunmuş CSM (`remove_diag=False`)** üzerinde çalışan ileri beamforming algoritmalarıyla (**Functional Beamforming, CLEAN-SC, Diagonal Loading & DL-MVDR/Capon**) ne ölçüde telafi edebileceğimizi `layout_search.harness` ve eşleştirilmiş **`N = 200`** oda simülasyonlarıyla (`6×5×3 m`, `RT60 = 0,4 s`, Wilson %95 GA) sınar.

### Temel Bulgular (Algoritma Neyi Çözer, Neyi Çözemez?)

1. **PSD Korunumu Şarttır (`STFT-PHAT` vs `Ham CSM` vs `CSM-PHAT`):**
   - `STFT-PHAT` (`min_eig = +0,0122`, `%0` PSD ihlali) ve `Ham CSM` (`min_eig = +3,37`, `%0` ihlal) üzerinde tüm algoritmalar kararlı çalışır; `STFT-PHAT`, ham CSM'ye göre hem S1/S2 hatasını (`0,79°` vs `1,19°`), hem `CLEAN-SC` S3 başarısını (`%75,5` vs `%58,0`), hem de `S4` dayanıklılığını (`%86,5` vs `%75,5`) belirgin biçimde iyileştirir.
   - Eski `CSM-PHAT` iki kaynakta **`%100` PSD ihlali** (`min_eig = -2,69`, medyan `-2,18`) üretir ve `DL-MVDR`'yi tamamen çökertir (`S1: 17,29°`, `S4: %10,0`).
2. **Functional Beamforming (`ν = 2..8`) Görünür PSF'yi Daraltır Ama Birleşmiş İki Kaynağı (S3) Ayıramaz:**
   - `pent7` (`3–10 kHz`) üzerinde `FB ν=8`, görünür `−3 dB` genişliğini `17,21° → 6,67°`'ye ve görünür yan lobu `−6,05 → −25,62 dB`'ye çeker. Ancak bu daralmanın büyük kısmı **`ν×` dinamik aralık gerilmesidir** (`PSL/ν = −3,20 dB`; harita sonrası `DAS^4` keskinleştirmesi de `−24,19 dB` gösterir ama tepe yerlerini tek bir denemede bile değiştirmez!).
   - Gerçek yankılı odada `S3` (`12–20°`, `−6 dB`, `3–10 kHz`): `pent7 + FB ν=2..8` **`%0,0 [%0,0–%1,9]`** (DAS ile aynı!). `pent8`'de yalnızca `%1,5`. Buna karşılık `FB`, özdeğer oranını $\lambda^{1/\nu}$ ile dengelediği için **`S4` (FOV dışı bozucu) başarısını belirgin artırır** (`pent7`: `%86,5 → %97,5–%98,0`; `pent6`: `%76,0 → %92,0–%94,0`; `fast_csm` varyantı `9,2 ms` UNO Q ile `%99,0`).
3. **CLEAN-SC (`φ = 0,5–0,8`, `K = 5`) İki Yakın Kaynak (`S3`) Sorununu Dramatik Biçimde Çözer — Ancak İki Kritik Ödünü Vardır:**
   - **Çözdüğü:** `3–10 kHz`'de referans `pent10_perfboard + STFT-PHAT DAS` yalnızca **`%9,0 [%5,8–%13,8]`** iken, **`pent7 + CLEAN-SC (φ=0,5, K=5)` `%77,0 [%70,7–%82,3]`**, `pent8` **`%75,0–%77,5`**, `pent6` **`%57,5`**, `dualring7_center` **`%74,0`** elde eder (`3–14 kHz`'de `pent7` **`%88,5`**, `dualring7_center` **`%96,5`** vs `pent10 DAS` `%55,5`!). Eşit güçlü (`0 dB`) iki kaynakta dahi `pent7` `%92,5`, `SNR = 0 dB`'de `%56,0` korur. Güçlü kaynağı tutarlı çıkarırken zayıf `−6 dB` kaynağı silmez; aksine onun üstünü örten ana lob omzunu temizleyerek ortaya çıkarır.
   - **Çözemediği / Ödünleri:** (i) Temiz hüzme ayrık ızgara hücresine (`~1,28°`) yerleştiği için tek kaynak `S1/S5` medyan hatası DAS'a göre `+0,10..+0,30°` artar (`pent7 S5 odaklı: 0,18° → 0,44°`). (ii) **FOV-içi CLEAN-SC, S4'te hayalet lobu yakalar:** FOV dışındaki güçlü bozucunun yan lobu içerideki zayıf kaynağı geçtiğinde (`dualring7_center`), CLEAN-SC o yan loba temiz hüzme koyar (`S4 = %47,0–%52,0`, DAS ile aynı!). Genişletilmiş `±80°` taramalı `CLEAN-SC ext-FOV` bu sorunu **`%93,0–%97,5`** ile çözer ancak UNO Q'da `121–257 ms` `(tahmin)` ile 10 FPS'yi aşar.
4. **Diagonal Loading: Doğrusal DAS'ta Etkisiz Sabit Taban, DL-MVDR/Capon'da (Özellikle Harmonik `fast_csm`) Fabrika Bozucu (`S4`) Şampiyonu:**
   - Doğrusal DAS'a $\delta \frac{\operatorname{tr}(\mathbf{R}_f)}{M}\mathbf{I}$ eklemek haritaya yalnızca sabit taban ekler (`S1–S5` **%0 değişim**, görünür PSF bozulur).
   - **Harmonik-Ortalama `DL-MVDR (δ=0,1, fast_csm)`** ($\left[\frac{1}{F}\sum_f \mathbf{w}_g^H \mathbf{R}_{\text{reg},f}^{-1}\mathbf{w}_g\right]^{-1}$, `gcc_ifft` ile):
     - **S4 (`−6 dB`):** Tüm kompakt dizilerde **`%95,5–%100,0`**! En zorlu `dualring7_center`'da DAS `%47,5` (3–10k) / `%52,5` (3–14k) iken **`%95,5` / `%98,0`**'e çıkar!
     - **S1 & S2:** Tüm dizilerde DAS'tan **daha düşük hata ve daha düşük radyal yanlılık** (`pent7 S1: 0,79° → 0,58°`, `S2: 0,97° → 0,85°`, `0 dB`'de `%0` çökme!).
     - **S3 (`3–14 kHz`):** `pent8` **`%68,0`**, `pent7` **`%50,5`** (referans `pent10 DAS %55,5`'e çok yakın; `pent10 + mvdr_fast` **`%85,5`**!).
     - **Maliyet:** Host **`0,42–0,50 ms`**, UNO Q 1Ç **`6,2–7,4 ms` `(tahmin)`** (`16,5–24,3 FPS` sistem dahil, `986,5 KB` bellek) — tam `per_bin` DL-MVDR'den (`37,4–101,8 ms`) **6–14× hızlı** ve S3/S4'te daha yüksek doğruluklu!
5. **Baskın Fabrika Bozucu Sınırı (`S4 −12 dB`, `16×` Güç Farkı):**
   - Bozucu `+12 dB` güçlendiğinde (`pent7, 3–10 kHz`), `DAS %14,5`, `CLEAN-SC %14,5`, `FB %17,5–%19,5`, en iyi `DL-MVDR` **`%28,5–%31,5`** (`Top-2 %40,0`) elde eder. Yani algoritma bozucu bastırmayı **2× artırır**, ancak 6 mikrofonla `15+ dB` fabrika maskelemesini tek başına yenemez (fiziksel açıklık ve/veya v2 ultrasonik bant gerekir).
6. **UNO Q 10 FPS Önerisi (Çift-Mod Mimarisi):**
   - **Varsayılan canlı izleme (10+ FPS kesin):** `STFT-PHAT + DL-MVDR (δ=0,1, fast_csm)` → UNO Q **`6,2 ms` (3–10k) / `7,4 ms` (3–14k) `(tahmin)`**, `< 1 MB` RAM, S1/S2/S4'te her dizide en iyi.
   - **İsteğe bağlı çoklu-kaynak ayrım modu (10 FPS uygun):** `STFT-PHAT + CLEAN-SC (φ=0,5, K=5)` → UNO Q **`27,4 ms` (3–10k) / `29,6 ms` (3–14k) `(tahmin)`**, `10,7–16,0 FPS` sistem dahil, iki yakın kaçağı (`S3`) `R=7–8 cm` dizide dahi `%75–%96` ayırır.

---

## 1. Yöntemler, Matematiksel Temel ve Test Geometrileri

### 1.1. Matematiksel Formülasyon (`layout_search/algo/algorithms.py`)

Tüm yöntemler `HarnessBeamformer.stft_phat_csm(frame)` (garantili Hermitian PSD, `remove_diag=False`) ve karşılaştırma için ham `csm(frame)` (`weighting="none"`) `[F, M, M]` matrisleri üzerinde birim yönlendirme vektörü $\mathbf{w}_g(f) = \frac{1}{\sqrt{M}} e^{-j 2\pi f \boldsymbol{\tau}_g}$ ($\|\mathbf{w}_g\|_2 = 1$) ile çalışır:

- **Functional Beamforming (Dougherty 2014):** Her frekans bininde $\mathbf{R}_f = \mathbf{U}_f \boldsymbol{\Lambda}_f \mathbf{U}_f^H$ ayrıştırmasıyla $\mathbf{R}_f^{1/\nu} = \mathbf{U}_f \max(\boldsymbol{\Lambda}_f, 0)^{1/\nu} \mathbf{U}_f^H$ ve $b_f(g) = \mathbf{w}_g^H \mathbf{R}_f^{1/\nu} \mathbf{w}_g = \sum_k \max(\lambda_{f,k}, 0)^{1/\nu} |\mathbf{w}_g^H \mathbf{u}_{f,k}|^2 \ge 0$:
  - **Tam bin-bazlı (`per_bin`):** $P_{\text{FB}}(g) = \frac{1}{F} \sum_{f=1}^F b_f(g)^\nu$.
  - **Hızlı CSM (`fast_csm`):** $\mathbf{R}_f^{1/\nu}$ matrisini `gcc_ifft` üzerinden toplayıp üs alma: $\left(\frac{1}{F}\sum_f b_f(g)\right)^\nu$.
  - **Harita sonrası keskinleştirme (`post_map`, kontrol):** $P_{\text{post}}(g) = \left(P_{\text{DAS}}(g)\right)^\nu$ — tamamen monoton dönüşüm, tepe konumlarını ve yerel maksimum sayısını değiştirmez.
- **CLEAN-SC (Sijtsma 2007, PSD-korunmuş uyarlama):** Her iterasyonda kirli haritanın tepe yönü $g^*$ bulunur ve her frekans bininde tutarlı rank-1 bileşen çıkarılır:
  $$\mathbf{D}_f^{(k+1)} = \mathbf{D}_f^{(k)} - \varphi \frac{(\mathbf{D}_f^{(k)} \mathbf{w}_{g^*})(\mathbf{D}_f^{(k)} \mathbf{w}_{g^*})^H}{\mathbf{w}_{g^*}^H \mathbf{D}_f^{(k)} \mathbf{w}_{g^*}}$$
  Cauchy–Schwarz eşitsizliği gereği $\varphi \in (0, 1]$ için $\mathbf{D}_f^{(k+1)} \succeq (1-\varphi)\mathbf{D}_f^{(k)} \succeq 0$ olduğundan her adımda PSD korunur (diyagonal atılan CLEAN-SC'deki iç sabit-nokta iterasyonuna gerek kalmaz). Her adımda $Q(g) \mathrel{+}= \varphi P_{\max} \exp(-\theta^2 / 2\sigma^2)$ ($\text{FWHM} = 5{,}0^\circ$) temiz hüzmesi eklenir; final harita $Q(g) + \max(P^{(K)}(g), 0)$ şeklindedir. `extended_fov=True` tanı modunda tarama `±80°×±45°` dış halkasına genişletilip FOV dışı bozucular haritaya temiz hüzme eklenmeden çıkarılır.
- **Diagonal Loading — Doğrusal DAS vs MVDR/Capon:**
  $$\mathbf{R}_{\text{reg},f} = \mathbf{R}_f + \delta \frac{\operatorname{tr}(\mathbf{R}_f)}{M} \mathbf{I}, \qquad \delta \in \{0{,}01,\; 0{,}1,\; 0{,}5,\; 1{,}0\}$$
  - **Doğrusal DAS'ta neden etkisizdir?** $\|\mathbf{w}_g\|_2^2 = 1$ olduğundan $\mathbf{w}_g^H \mathbf{R}_{\text{reg},f} \mathbf{w}_g = \mathbf{w}_g^H \mathbf{R}_f \mathbf{w}_g + \delta \frac{\operatorname{tr}(\mathbf{R}_f)}{M}$ olur; yani tüm ızgaraya yön bağımsız sabit $C(\delta)$ eklenir. Argmaks ve parabolik tepe iyileştirmesi (`(a+C)-(b+C)=a-b`) değişmez, yalnızca görünür taban yükselip `−3 dB` genişliği ve PSL kötüleşir.
  - **DL-MVDR/Capon'da neden gerçek etki yaratır?** Matris tersi özdeğerleri $\frac{1}{\lambda_{f,k} + \sigma_f}$ olarak ağırlıklandırır; küçük gürültü özdeğerlerinin patlamasını sınırlarken sinyal-dışı yönlere uyarlanabilir sıfırlar (null) yerleştirir:
    - **Tam bin-bazlı (`per_bin`):** $P_{\text{MVDR}}(g) = \frac{1}{F} \sum_f (\mathbf{w}_g^H \mathbf{R}_{\text{reg},f}^{-1} \mathbf{w}_g)^{-1}$.
    - **Harmonik-ortalama (`fast_csm`, `gcc_ifft`):** $P_{\text{MVDR-fast}}(g) = \left(\frac{1}{F} \sum_f \mathbf{w}_g^H \mathbf{R}_{\text{reg},f}^{-1} \mathbf{w}_g\right)^{-1}$. Örtüşme loblarında $q_f(g)$ yalnızca birkaç binde küçülüp diğer binlerde büyük kaldığından harmonik ortalama hayalet lobları aritmetik ortalamadan daha sert bastırır ve `gcc_ifft` ile `~0,4–0,5 ms`'de çalışır.

### 1.2. Test Edilen 2,54 mm Delikli Kart Geometrileri

Tüm 5 geometri `check_constraints(..., require_grid=True)` testinden hatasız (`valid=True`, `z=0`, `d_min >= 18 mm`, `30×30 mm + 7 mm` kamera bölgesi) geçer:

| Geometri | Sınıf / Kamera | Gerçek $R_{\max}$ (mm) | $d_{\min}$ (mm) | 3–10 kHz DAS $w$ / PSL / Sızıntı | 3–14 kHz DAS $w$ / PSL |
|---|---|---:|---:|---:|---:|
| **`pent10_perfboard`** *(ref)* | $R \le 10$ cm, `top` | 99,06 | 98,64 | `12,71°` / `−6,04 dB` / `−5,43 dB` | `9,68°` / `−5,63 dB` |
| **`pent8_perfboard`** | $R \le 8$ cm, `top` | 79,80 | 78,74 | `15,50°` / `−6,05 dB` / `−5,50 dB` | `12,03°` / `−5,69 dB` |
| **`pent7_perfboard`** | $R \le 7$ cm, `top` | 69,90 | 68,58 | `17,18°` / `−6,06 dB` / `−5,36 dB` | `13,65°` / `−6,44 dB` |
| **`pent6_perfboard`** | $R \le 6$ cm, `top` | 59,90 | 58,42 | `19,42°` / `−6,33 dB` / `−4,23 dB` | `15,78°` / `−6,48 dB` |
| **`dualring7_center`** *(3+3)* | $R \le 7$ cm, `center` (0 mm) | 68,40 | 39,40 | `19,19°` / `−6,65 dB` / `−4,19 dB` | `15,67°` / `−4,60 dB` |

*(Not: `dualring7_center` delikleri: `[(14,4), (-11,11), (-4,-14), (19,19), (-26,7), (7,-26)]`; merkez `30×30 mm + 7 mm` kamera kutusunu tam temizler ve 0 mm paralaks sağlar. Tablodaki referans değerler `harness.evaluate_psf` çıktılarıdır; aşağıda algoritma PSF tablosu tek düzlem dalga CSM ile `evaluate_algorithm_psf` üzerinden üretilmiştir.)*

---

## 2. Gürültüsüz PSF ve Dinamik Aralık Gerilmesi Analizi

Kaynak log: [`logs/psf_and_ablations.txt`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/logs/psf_and_ablations.txt), grafik: [`algo_psf_vs_real.png`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/algo_psf_vs_real.png).

| Algoritma (`pent7_perfboard`, `3–10 kHz`) | Etkin `−3 dB` $w$ (°) | Görünür PSL (dB) | Ölçekten Arındırılmış `PSL/ν` (dB) | FOV Sızıntı (dB) | Gerçek S3 (`N=200`) | Gerçek S4 (`N=200`) |
|---|---:|---:|---:|---:|---:|---:|
| `das` *(gerçek ölçek)* | 17,21 | −6,05 | — | −5,32 | `%0,0` | `%86,5` |
| `fb_nu2` (`per_bin`) | 13,09 | −10,30 | −5,15 | −8,51 | `%0,0` | `%97,0` |
| `fb_nu4` (`per_bin`) | 9,43 | −16,75 | −4,19 | −12,94 | `%0,0` | `%97,5` |
| `fb_nu8` (`per_bin`) | 6,67 | −25,62 | −3,20 | −19,00 | `%0,0` | `%98,0` |
| `fb_nu4_fast` (`fast_csm`) | 8,98 | −24,19 | −6,05 | −21,28 | `%0,5` | `%99,0` |
| **`fb_nu4_post` (`DAS^4`, kontrol)** | **8,98** | **−24,19** | **−6,05** | **−21,28** | **`%0,0`** | **`%86,5`** |
| **`fb_nu8_post` (`DAS^8`, kontrol)** | **6,31** | **−48,38** | **−6,05** | **−42,56** | *(DAS ile özdeş)* | *(DAS ile özdeş)* |
| `fb_nu4_dl01` (`per_bin`, `δ=0,1`) | 12,15 | −10,29 | −2,57 | −8,68 | `%0,0` | `%97,0` |
| `csc_p05_k5` (`φ=0,5, K=5`) | 5,10 | −21,10 | — | **−5,32** | **`%77,0`** | `%89,0` |
| `csc_p08_k5` (`φ=0,8, K=5`) | 4,86 | −40,89 | — | **−5,29** | **`%75,5`** | `%89,5` |
| `csc_p08_k5_ext` (`±80°` dış tarama) | 4,86 | −40,89 | — | **−40,23** | `%61,0` | `%91,0` |
| `dl_das_05` (`δ=0,5`, kontrol) | **18,10** | **−5,14** | — | **−4,58** | `%0,0` | `%86,5` |
| `dl_das_10` (`δ=1,0`, kontrol) | **18,94** | **−4,49** | — | **−4,03** | *(DAS ile özdeş)* | *(DAS ile özdeş)* |
| `mvdr_d001` (`δ=0,01, per_bin`) | 2,26 | −19,85 | — | −18,71 | `%4,0` | `%99,0` |
| `mvdr_d01` (`δ=0,1, per_bin`) | 3,44 | −15,11 | — | −14,01 | `%3,0` | `%99,0` |
| `mvdr_d05` (`δ=0,5, per_bin`) | 7,49 | −9,51 | — | −8,82 | `%1,0` | `%98,5` |
| `mvdr_d01_fast` (`δ=0,1, fast_csm`) | 3,33 | −15,17 | — | −14,52 | `%3,5` | **`%99,5`** |

**Kritik Yorum:**
- Tek bir gürültüsüz kaynakta rank-1 CSM için `fb_nu4_fast` ile `fb_nu4_post` (`DAS^4`) matematiksel olarak özdeştir (`8,98° / −24,19 dB`). Ancak iki kaynaklı `S4` senaryosunda `fb_nu4_post` DAS ile aynı (`%86,5`) kalırken gerçek `FB` (`fb_nu4` `%97,5`, `fb_nu4_fast` `%99,0`) ikinci özdeğeri yükselterek gerçek bir kazanım sağlar!
- `CLEAN-SC`'nin `3–10 kHz` FOV dışı sızıntısının `−5,29 dB` (DAS ile neredeyse aynı) çıkması çok öğreticidir: FOV dışındaki bir kaynağın FOV içindeki en yüksek yan lobu, standart CLEAN-SC tarafından gerçek kaynak sanılıp temiz hüzmeye dönüştürülür. `extended_fov=True` eklendiğinde sızıntı `−40,23 dB`'ye iner.
- `3–14 kHz` bandında (`pent7`): `das` `13,71° / −6,37 dB`, `fb_nu4` `7,60° / −16,79 dB`, `csc_p08_k5` `4,83° / −41,19 dB`, `mvdr_d01_fast` `2,92° / −13,83 dB` (referans `pent10 DAS`: `9,87° / −5,54 dB`).

![PSF daralması vs gerçek N=200 ayrım gücü](algo_psf_vs_real.png)

---

## 3. Eşleştirilmiş `N = 200` Oda Deneyleri (`RT60 = 0,4 s`)

Kaynak log: [`logs/scenarios_n200.txt`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/logs/scenarios_n200.txt), grafikler: [`algo_s3_s4_compact.png`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/algo_s3_s4_compact.png), [`algo_heatmaps_s3_s4.png`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/algo_heatmaps_s3_s4.png).

### 3.1. İki Yakın Kaynak (`S3`, 3B `12–20°`, `−6 dB`) ve FOV Dışı Güçlü Bozucu (`S4`, `−6 dB`) — `3–10 kHz` (`48 kHz`)

| Geometri | Algoritma | S3 Başarı [Wilson %95 GA] | S3 Hayalet Lob | S4 Başarı [Wilson %95 GA] | S4 Top-2 |
|---|---|---:|---:|---:|---:|
| **`pent10` *(ref)*** | **`STFT-PHAT DAS`** | **`%9,0 [%5,8–%13,8]`** | `%91,0` | **`%94,0 [%89,8–%96,5]`** | `%97,5` |
| `pent10` | `FB ν=4` / `FB fast` | `%13,5` / `%20,5` | `%86,5` / `%79,5` | `%97,5` / `%98,5` | `%99,5` |
| `pent10` | `CLEAN-SC (φ=0,5, K=5)` | **`%81,5 [%75,5–%86,3]`** | `%18,5` | `%94,0 [%89,8–%96,5]` | `%95,0` |
| `pent10` | `DL-MVDR fast (δ=0,1)` | `%51,0 [%44,1–%57,8]` | `%49,0` | **`%100,0 [%98,1–%100,0]`** | `%100,0` |
| **`pent8` (`R=8 cm`)** | `DAS` | `%0,0 [%0,0–%1,9]` | `%100,0` | `%96,5 [%93,0–%98,3]` | `%97,5` |
| `pent8` | `FB ν=4` / `ν=8` | `%1,0` / `%1,5` | `%99,0` | `%99,0 [%96,4–%99,7]` | `%99,0` |
| `pent8` | `CLEAN-SC (φ=0,5/0,8, K=5)` | **`%75,0` / `%77,0 [%70,7–%82,3]`** | `%23,0` | `%97,0 [%93,6–%98,6]` | `%97,5` |
| `pent8` | `DL-MVDR (δ=0,1)` / `fast` | `%5,0` / `%12,0 [%8,2–%17,2]` | `%88,0` | **`%99,5 [%97,2–%99,9]`** | `%100,0` |
| **`pent7` (`R=7 cm`)** | `DAS` | `%0,0 [%0,0–%1,9]` | `%100,0` | `%86,5 [%81,1–%90,5]` | `%87,5` |
| `pent7` | `FB ν=4` / `FB fast` | `%0,0` / `%0,5` | `%99,5` | `%97,5` / `%99,0 [%96,4–%99,7]` | `%99,0` |
| `pent7` | `CLEAN-SC (φ=0,5, K=5)` | **`%77,0 [%70,7–%82,3]`** | `%23,0` | `%89,0 [%83,9–%92,6]` | `%89,5` |
| `pent7` | `CLEAN-SC (φ=0,8, K=5)` | **`%75,5 [%69,1–%80,9]`** | `%24,5` | `%89,5 [%84,5–%93,0]` | `%90,0` |
| `pent7` | `DL-MVDR (δ=0,1)` / `fast` | `%3,0` / `%3,5 [%1,7–%7,0]` | `%96,5` | **`%99,0` / `%99,5 [%97,2–%99,9]`** | `%99,5` |
| **`pent6` (`R=6 cm`)** | `DAS` | `%0,0 [%0,0–%1,9]` | `%100,0` | `%76,0 [%69,6–%81,4]` | `%81,5` |
| `pent6` | `FB ν=4` / `FB fast` | `%0,0` / `%0,0` | `%100,0` | `%92,0` / `%96,0 [%92,3–%98,0]` | `%97,0` |
| `pent6` | `CLEAN-SC (φ=0,5, K=5)` | **`%57,5 [%50,6–%64,1]`** | `%42,5` | `%77,5 [%71,2–%82,7]` | `%80,5` |
| `pent6` | `CLEAN-SC ext-FOV` | `%40,0 [%33,5–%46,9]` | `%60,0` | `%88,0 [%82,8–%91,8]` | `%89,5` |
| `pent6` | `DL-MVDR fast (δ=0,1)` | `%0,0 [%0,0–%1,9]` | `%100,0` | **`%100,0 [%98,1–%100,0]`** | `%100,0` |
| **`dualring7` (`center`)** | `DAS` | `%0,0 [%0,0–%1,9]` | `%100,0` | `%47,5 [%40,7–%54,4]` | `%65,5` |
| `dualring7` | `FB ν=4` / `FB fast` | `%0,0` / `%0,0` | `%100,0` | `%66,0` / `%75,0 [%68,6–%80,5]` | `%84,0` |
| `dualring7` | `CLEAN-SC (φ=0,5, K=5)` | **`%74,0 [%67,5–%79,6]`** | `%26,0` | `%47,0 [%40,2–%53,9]` | `%72,0` |
| `dualring7` | `CLEAN-SC ext-FOV` | `%43,5 [%36,8–%50,4]` | `%56,5` | **`%93,0 [%88,6–%95,8]`** | `%93,5` |
| `dualring7` | `DL-MVDR fast (δ=0,1)` | `%0,0 [%0,0–%1,9]` | `%100,0` | **`%95,5 [%91,7–%97,6]`** | `%96,5` |

### 3.2. Yüksek Bant (`3–14 kHz @ 32 kHz`) — `S3` ve `S4` (`N = 200`)

| Geometri | `DAS` (S3 / S4) | `FB ν=4 fast` (S3 / S4) | `CLEAN-SC φ=0,5 K=5` (S3 / S4) | `CLEAN-SC ext` (S3 / S4) | `DL-MVDR fast δ=0,1` (S3 / S4) |
|---|---|---|---|---|---|
| **`pent10` *(ref)*** | **`%55,5` / `%94,5`** | `%70,0` / `%99,5` | `%73,0` / `%95,0` | `%73,5` / `%100,0` | **`%85,5` / `%100,0`** |
| **`pent8` (`R=8 cm`)** | `%36,5` / `%93,5` | `%53,0` / `%100,0` | **`%87,0`** / `%93,5` | **`%87,0`** / `%99,0` | **`%68,0` / `%100,0`** |
| **`pent7` (`R=7 cm`)** | `%14,5` / `%96,5` | `%25,5` / `%100,0` | **`%88,0`** / `%96,5` | **`%89,0`** / `%99,0` | **`%50,5` / `%100,0`** |
| **`pent6` (`R=6 cm`)** | `%0,5` / `%98,0` | `%2,5` / `%100,0` | **`%89,5`** / `%97,0` | `%88,5` / `%100,0` | `%19,5` / `%100,0` |
| **`dualring7` (`center`)** | `%14,0` / `%52,5` | `%21,5` / `%75,5` | **`%96,5`** / `%52,0` | `%85,5` / **`%97,5`** | `%36,0` / **`%98,0`** |

**Öne Çıkan Çıkarım:** `3–14 kHz` bandı + **`DL-MVDR fast (δ=0,1)`**, kompakt `pent8`'de (`%68,0 / %100,0`) `pent10 + DAS` referansını (`%55,5 / %94,5`) **her iki senaryoda da geçer**; `pent7`'de (`%50,5 / %100,0`) ise `pent10 + DAS`'ı yakalar (Wilson GA'ları örtüşür: `[%43,6–%57,4]` vs `[%48,6–%62,2]`). `CLEAN-SC (φ=0,5, K=5)` eklendiğinde `R = 6–8 cm`'in tamamı `S3`'te **`%87–%96,5`**'e ulaşır.

![Kompakt dizilerde S3 ve S4 başarısı](algo_s3_s4_compact.png)
![Örnek oda karesi 2B ısı haritaları](algo_heatmaps_s3_s4.png)

---

## 4. Tek Kaynak Yanlılığı (`S1`), Düşük SNR (`S2`), Yakın Alan (`S5`) ve Stres Testleri

Kaynak loglar: [`logs/scenarios_n200.txt`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/logs/scenarios_n200.txt), [`logs/psf_and_ablations.txt`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/logs/psf_and_ablations.txt), grafik: [`algo_single_source_and_stress.png`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/algo_single_source_and_stress.png).

### 4.1. Tek Kaynak Doğruluğu, Yön Yanlılığı (Bias) ve `0 dB` SNR Kontrolü (`pent7`, `3–10 kHz`, `N = 200`)

| Algoritma | S1 Med (p90) | İşaretli Az / El Bias | Radyal Bias | S2 `0 dB` Med (`>5°`) | S5 `0,6 m` Uzak / Odaklı |
|---|---:|---:|---:|---:|---:|
| `das` | `0,79° (1,26°)` | `+0,043° / +0,001°` | `−0,694°` | `0,97° (%0,0)` | `0,23° / 0,18°` |
| `fb_nu4` | `0,75° (1,18°)` | `+0,040° / −0,006°` | `−0,653°` | `0,96° (%0,0)` | `0,22° / 0,17°` |
| `fb_nu4_fast` | `0,72° (1,15°)` | — | `−0,630°` | `0,93° (%0,0)` | `0,21° / 0,17°` |
| `csc_p05_k5` | `0,81° (1,41°)` | `+0,051° / −0,003°` | `−0,707°` | `1,01° (%0,0)` | `0,42° / 0,44°` |
| `csc_p08_k5` | `0,89° (1,62°)` | `+0,039° / −0,007°` | `−0,707°` | `1,06° (%0,0)` | `0,45° / 0,45°` |
| `mvdr_d01` | `0,65° (1,07°)` | `+0,033° / −0,038°` | `−0,575°` | `0,97° (%0,0)` | `0,26° / 0,17°` |
| **`mvdr_d01_fast`** | **`0,58° (0,99°)`** | **`+0,032° / −0,020°`** | **`−0,515°`** | **`0,85° (%0,0)`** | **`0,24° / 0,17°`** |

- **Yanlılık yokluğu:** Ortalama işaretli azimut/yükseklik yanlılığı tüm algoritmalarda `< 0,06°`'dir. Yankılı odada kenardan merkeze doğru görülen küçük negatif radyal kayma (`−0,69°`, yaygın yankı çekmesi), `DL-MVDR` ile **azaltılır** (`−0,52°`).
- **Düşük SNR (`0 dB`) çökmesi yok:** PSD korunmuş `STFT-PHAT` üzerinde hiçbir algoritma `S2`'de `> 5°` hata üretmemiştir (`%0,0` başarısızlık; tüm 5 geometride ve 2 bantta!).
- **Yakın alan (`S5`, `0,6 m`):** `0,6 m` odaklama ile `DAS`, `FB` ve `DL-MVDR` `0,17–0,18°` medyan hataya iner; yalnızca `CLEAN-SC` ayrık ızgara hücresine (`1,28°`) kilitlenen temiz hüzme nedeniyle `0,44°` tabanında kalır.

### 4.2. CSM Ağırlıklandırma (`STFT-PHAT` vs `Ham CSM` vs `CSM-PHAT`) ve Zorlu Stres Testleri (`pent7`, `3–10 kHz`, `N = 200`)

| Test / Koşul | `das` | `fb_nu4` | `csc_p05_k5` | `csc_p08_k5` | `csc_ext` | `mvdr_d01` | `mvdr_d01_fast` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Ağırlıklandırma S4 (`STFT-PHAT`, PSD ✓)** | `%86,5` | `%97,5` | `%89,0` | `%89,5` | `%91,0` | `%99,0` | **`%99,5`** |
| **Ağırlıklandırma S4 (`Ham CSM none`, PSD ✓)** | `%75,5` | `%90,0` | — | `%74,0` | — | **`%95,5`** | — |
| **Ağırlıklandırma S4 (`CSM-PHAT`, PSD ✗)** | `%73,0` | `%83,5` | — | `%73,0` | — | **`%10,0` (ÇÖKTÜ)** | — |
| **Stres 1: S3 Eşit Güç (`0 dB`, `12–20°`)** | `%17,5` | `%18,5` | **`%92,5`** | `%90,0` | `%84,5` | `%23,5` | `%39,0` |
| **Stres 2: S3 Düşük SNR (`0 dB`, `−6 dB`)** | `%0,0` | `%0,0` | **`%56,0`** | `%49,0` | `%21,0` | `%2,0` | `%1,5` |
| **Stres 3: S4 Çok Güçlü Bozucu (`−12 dB`)** | `%14,5` | `%17,5` | `%14,5` | `%14,5` | `%8,0` | `%28,0` (`d=0,01: %31,5`) | **`%28,5` (`Top2 %40,0`)** |

**Önemli Stres Bulgusu (`φ=0,5` vs `φ=0,8` ve `K=5` vs `K=10`):**
- `CLEAN-SC`'de **`φ = 0,5, K = 5`**, `φ = 0,8`'e göre hem `S1` doğruluğunda (`0,81°` vs `0,89°`), hem `S3` (`%77,0` vs `%75,5`; `pent6` `%57,5` vs `%51,5`; `dualring7` `%74,0` vs `%62,0`), hem de `S3 SNR=0 dB`'de (`%56,0` vs `%49,0`) **tutarlı biçimde daha iyidir**! `K = 10` eklemek `K = 5`'e göre S3/S4'te anlamlı kazanç getirmezken maliyeti `1,8×` artırır.

![Tek kaynak dayanıklılığı, ağırlıklandırma ve stres testleri](algo_single_source_and_stress.png)

---

## 5. Kare Başına Maliyet ve UNO Q (QRB2210 Cortex-A53, 1 Çekirdek) Tahmini

Tek iş parçacığı (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`) Ryzen 5 7500F host ölçümü ve Tur 1 (`unoq_projection_and_plots.py`) ölçekleme modeliyle (`stft_csm: 10/14/20×`, `gcc_eval: 10/15/22×`, yoğun `[F,G,6]` matmul+eigh: `12/18/28×`; sistem yükü kamera+web+ses `20/35/50 ms`). Kaynak log: [`logs/cost_unoq.txt`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/logs/cost_unoq.txt), grafik: [`algo_cost_unoq.png`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/algo_cost_unoq.png).

| Yöntem (`48×36`, `nfft=512`, `100 ms`) | 3–10 kHz Host (ms) | 3–10 kHz UNO Q 1Ç `(tahmin)` (İyi/**Bek**/Köt ms) | 3–10k 10 FPS (Bek/Köt) | 3–14 kHz Host (ms) | 3–14 kHz UNO Q 1Ç `(tahmin)` (İyi/**Bek**/Köt ms) | 3–14k 10 FPS (Bek/Köt) | Bellek (KB) |
|---|---:|---:|---|---:|---:|---|---:|
| `DAS (gcc_ifft)` | 0,379 | `3,8 /` **5,5** `/ 8,0` | **EVET / EVET** | 0,394 | `3,9 /` **5,8** `/ 8,4` | **EVET / EVET** | 986,5 |
| **`DL-MVDR (δ=0,1, fast_csm)`** | **0,421** | **`4,2 /` 6,2 `/ 9,1`** | **EVET / EVET** | **0,499** | **`5,0 /` 7,4 `/ 10,8`** | **EVET / EVET** | **986,5** |
| **`FB ν=4 (fast_csm)`** | **0,619** | **`6,2 /` 9,2 `/ 13,4`** | **EVET / EVET** | **0,964** | **`9,6 /` 14,4 `/ 21,0`** | **EVET / EVET** | **986,5** |
| **`CLEAN-SC (K=5)`** | **1,832** | **`18,3 /` 27,4 `/ 40,1`** | **EVET / EVET** | **1,982** | **`19,8 /` 29,6 `/ 43,4`** | **EVET / EVET** | 7.062 / 15.324 |
| `CLEAN-SC (K=10)` | 3,296 | `33,0 /` 49,3 `/ 72,3` | EVET / HAYIR | 3,596 | `36,0 /` 53,8 `/ 78,9` | EVET / HAYIR | 7.062 / 15.324 |
| `DL-MVDR (δ=0,1, per_bin)` | 2,100 | `25,0 /` 37,4 `/ 58,0` | EVET / HAYIR | 5,681 | `68,0 /` 101,8 `/ 158,2` | HAYIR / HAYIR | 12.150 / 28.674 |
| `FB ν=4 (per_bin, tam)` | 2,323 | `27,7 /` 41,4 `/ 64,2` | EVET / HAYIR | 6,131 | `73,4 /` 109,9 `/ 170,8` | HAYIR / HAYIR | 12.150 / 28.674 |
| `CLEAN-SC (K=5, ext-FOV)` | 6,754 | `80,8 /` 121,2 `/ 188,3` | HAYIR / HAYIR | 14,271 | `171,0 /` 256,5 `/ 398,7` | HAYIR / HAYIR | 13.137 / 29.661 |

*(Not: Tüm UNO Q süreleri Tur 1 roofline/vekil ölçeklemesine dayalı `(tahmin)` değerleridir ve `±%40–55` belirsizlik taşır; donanım üstünde `bench_cost_unoq.py --quick` ile teyit edilmelidir. `50 ms` kare uzunluğunda STFT ön-uç yükü yarılanacağından süreler ~`0,5–1 ms` daha düşer.)*

![UNO Q maliyet tahmini ve 10 FPS DSP bütçesi](algo_cost_unoq.png)

---

## 6. Mimari Öneri ve Yeniden Üretme

### Önerilen Üretim Yazılım Hattı (Kompakt `R = 7–8 cm` Diziler İçin)
1. **Zorunlu Temel:** `STFT-PHAT` + `remove_diag=False` (garantili PSD CSM).
2. **Varsayılan Canlı Mod (10+ FPS kesin, `~6–7 ms` UNO Q `(tahmin)`):** **`DL-MVDR (δ=0,1, fast_csm)`** — `S4` bozucu reddi `%95,5–%100`, en keskin tek kaynak (`S1/S2/S5`), `< 1 MB` RAM, `3–14 kHz`'de `pent8`'i (`%68`) `pent10 DAS`'ın (`%55,5`) üstüne taşır.
3. **İsteğe Bağlı "Çoklu-Kaynak Ayrım" Modu (10 FPS uygun, `~27–30 ms` UNO Q `(tahmin)`):** **`CLEAN-SC (φ=0,5, K=5)`** — Yakın iki kaçağı (`S3`) `R = 7–8 cm` dizide bile `%75–%96` ayırır; ancak FOV dışı güçlü bozucu şüphesinde kullanıcı/UI varsayılan `DL-MVDR fast` ile çapraz kontrol yapmalıdır.

### Doğrulama ve Yeniden Üretme Komutları

- **Birim testleri:** `.venv/bin/python -m pytest layout_search/algo/test_algo.py -v` → **`8 passed in 0.83s`** ([`logs/pytest.log`](file:///home/sierra/Desktop/Codes/Robotistan/dsp/layout_search/algo/logs/pytest.log)).
- **Hızlı doğrulama (`--quick`):**
  ```bash
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python layout_search/algo/bench_cost_unoq.py --quick
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python layout_search/algo/exp_psf_and_ablations.py --quick
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python layout_search/algo/exp_scenarios_n200.py --quick
  .venv/bin/python layout_search/algo/make_plots.py --quick
  ```
- **Tam `N = 200` tekrar:** `--quick` bayraklarını kaldırarak çalıştırın (`scenarios_n200.json`, `psf_and_ablations.json`, `cost_unoq.json` ve 5 PNG grafik yeniden üretilir).
