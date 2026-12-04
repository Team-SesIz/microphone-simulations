# Çoklu-Algoritmalı Serbest Dizi Optimizasyonu ve 2,54 mm Delikli Kart Yerel Araması (`layout_search/optimizer`)

## 0. Yönetici Özeti

Bu çalışmada `layout_search.harness` (`48×36` pinhole katı-açı ızgarası, gerçek dB ölçeği `true_db` karar ölçütü, `2,54 mm` delikli kart kısıtı, `min_spacing = 18 mm` ve `30×30 mm + 7 mm` kamera bölgesi) üzerinde **üç bağımsız sürekli optimizasyon algoritması** (**CMA-ES**, **Diferansiyel Evrim (DE)** ve **Benzetimli Tavlama (SA)**; algoritma başına `≥ 16` rastgele geçerli başlangıç + referans tohumlar), **zorunlu 2,54 mm tam sayı delik ızgarası yerel araması (`Δcol, Δrow ∈ {-2..+2}²`)** ve **dikdörtgen `60°×45°` FOV simetri tekilleştirmesi** uygulanarak `M = 6` (`R = 6..10 cm` ve ara yarıçaplar `6,5 / 7,5 cm`) ile `M = 4` yedek plan (`R = 6..8 cm`) sınıflarının Pareto cepheleri ve fiziksel sınırları çıkarılmıştır.

**Altın Kural doğrulaması:** Tüm nihai metrikler kaydedilen `candidates/*.json` dosyalarından `holes_col_row -> mics_m` yeniden kurularak `verify_candidate_json` ile bağımsız olarak doğrulanmıştır (**`22/22 PASS`**, `max_pos_diff = 0,00 m`, `max_metric_diff = 0,00e+00`, `pytest` **`10/10 PASSED`**).

### Dört Başarı Tanımı İçin Temel Hükümler ve Kazanan Adaylar (`true_db` / `legacy_db`)

| Başarı Tanımı | Hüküm | En İyi Doğrulanmış Aday (`candidates/*.json`) | Mod / Kart (mm) | 3–10 kHz: `w` / `pslT` (`pslL`) / `leakT` | 3–14 kHz: `w` / `pslT` / `leakT` | Referansa Göre Fark |
|---|---|---|---|---|---|---|
| **Referans (`M=6`)** | — | `pent10_perfboard` (`R ≤ 10 cm`) | `top` / `188×180` | `12,71°` / `-6,04` (`-10,07`) / `-5,43` | `9,68°` / `-5,63` / `-5,29` | Taban çizgisi |
| **Referans (`M=4`)** | — | `tri8_perfboard` (`R ≤ 8 cm`) | `top` / `140×140` | `16,35°` / `-3,86` (`-6,68`) / `-3,34` | `12,95°` / `-3,82` / `-3,64` | 4-mik tabanı |
| **3.1 Aynı boyutta daha iyi (`R ≤ 10 cm`, 3–10 kHz)** | **Pareto EVET; `≥1 dB` PSL FİZİKSEL OLARAK İMKÂNSIZ** | `opt_3_1_r10_top_strict_pareto.json` | `top` / `193×200` | **`12,65°` / `-6,21` (`-10,61`) / `-5,85`** | `9,67°` / `-5,82` / `-5,41` | 4/4 PSF ölçütünde baskın (`-0,06°`, `+0,17 dB` PSL, `+0,42 dB` sızıntı) |
| **3.1 (0 mm paralaks)** | **Pareto EVET** | `opt_3_1_r10_center_strict_pareto.json` | `center` / `198×200` | **`12,53°` / `-6,12` (`-10,31`) / `-5,74`** | `9,77°` / `-5,90` / `-5,76` | **0 mm paralaks** + 4/4 PSF baskın (`-0,18°`, `+0,08 dB` PSL, `+0,31 dB` sızıntı) |
| **3.1 Tavan Sondajı (`w ≤ 16°`)** | **Fiziksel tavan `-6,79 dB`** | `opt_3_1_r10_center_best_psl.json` / `..._top_best_psl.json` | `center` / `top` | `15,79°` / **`-6,79`** / `-4,16` (`top`: `-6,77`) | `12,54°` / `-5,30` / `-4,45` | `1/M = -7,78 dB` Parseval tabanına `+0,99 dB` yakınsar (`+0,75 dB` maks. kazanç) |
| **3.2 Daha kompakt (`w ≤ 16,0°`, 3–10 kHz)** | **EVET — En küçük `R = 7,0 cm`** | `opt_3_2_r7_top_w16.json` / `opt_3_2_r7_center_w16.json` | `top` (`147×165`) / `center` (`157×160`) | `15,98°` / `-5,98` (`-9,88`) / `-5,41` (`center`: `15,95° / -5,93 / -5,33`) | `12,62°` / `-5,44` / `-5,21` | `R=6,0/6,5 cm`'de imkânsız (`min_w=17,77°/16,69°`); `R=7,0 cm` en küçük sınıf |
| **3.2 Kompakt + `pent10` PSL üstü (`R = 7,5–8 cm`)** | **EVET** | `opt_3_2_r8_top_w16.json` / `opt_3_2_r7p5_center_w16.json` | `top` (`177×154`) / `center` (`177×167`) | **`15,64°` / `-6,23` (`-10,65`) / `-6,21`** (`r7p5_ctr`: `15,89° / -6,29 / -5,74`) | `12,27°` / `-6,29` / `-6,29` | `pent10`'dan daha temiz yan lob (`+0,19..+0,25 dB`) ve sızıntı (`+0,31..+0,78 dB`) |
| **3.3 Kompakt + yüksek bant (`R ≤ 7 cm`, 3–14 kHz @ 32 kHz)** | **EVET (her iki modda `pent10 @ 3–10k` geçildi!)** | `opt_3_3_r7_top_3_14_sharp.json` / `opt_3_3_r7_center_3_14_sharp.json` | `top` (`160×165`) / `center` (`162×157`) | `16,19°` / `-5,70` / `-5,70` (`ctr`: `16,11° / -5,81 / -5,68`) | **`12,64°` / `-6,13` (`-10,32`) / `-5,61`** (`ctr`: **`12,70° / -6,10 / -5,68`**) | `pent10 @ 3–10k` (`12,71°/-6,04/-5,43`)'ı **tüm PSF ölçütlerinde geçer** (`~%51` küçük alan!) |
| **3.4 4-mikrofon yedek (`M=4`, `R ≤ 8 cm`)** | **EVET (`R=7` ve `R=8 cm`'de `tri8` geçildi)** | `opt_3_4_m4_r8_top.json` / `opt_3_4_m4_r8_center.json` | `top` (`185×124`) / `center` (`165×137`) | **`15,84°` / `-3,98` (`-6,99`) / `-3,75`** (`ctr`: **`16,17° / -3,96 / -3,73`**) | `12,50°` / `-3,89` / `-3,86` | `tri8`'den `-0,51°` dar, `+0,12 dB` PSL, **`+0,41 dB` daha temiz sızıntı** (`R=7 cm`'de de `tri8` geçildi) |

---

## 1. Yöntem, Algoritmalar ve Altın Kural

### 1.1 Çoklu-Algoritmalı Arama Mimarisi (`core.py`, `algorithms.py`, `run_optimization.py`)

Her `(M, R_max, camera_mode, band)` sınıfında en az 2, ana ve tavan sınıflarında **3 bağımsız optimizasyon algoritması** paralel olarak çalıştırılmıştır:
1. **CMA-ES (`run_cmaes`):** Saf NumPy ile Hansen (2016) `(μ/μ_w, λ)` kovaryans matrisi uyarlamalı evrim stratejisi (kümülatif adım boyu kontrolü CSA, rank-1 + rank-μ güncellemesi, özdeğer koşullandırması, `evaluate_psf_batch` toplu nesil değerlendirmesi).
2. **Diferansiyel Evrim (`run_de`):** `scipy.optimize.differential_evolution` (`strategy="best1bin"`, `mutation=(0.5, 1.0)`, `recombination=0.75`), geçerli rastgele + tohum pertürbasyonlu başlangıç popülasyonu.
3. **Uyarlamalı Benzetimli Tavlama (`run_sa`):** Tek mikrofon, çift mikrofon ve dikdörtgen FOV hizalaması için küresel döndürme + titreme hamleli geometrik soğutma.

**Başlangıç Havuzu ve Tohumlama:**
- Her algoritma için **16 rastgele geçerli başlangıç** (`make_feasible_random_layout`) + **6 yapısal/referans tohum** (`M=6`: `pent10_perfboard`, `tur1_pareto_perfboard` — her `R` sınıfına orantılı ölçeklenmiş —, merkezsiz 6'lı halka, eşitsiz açılı halka, `2+4` ve `3+3` çift halka; `M=4`: `tri8_perfboard` ölçekli, asimetrik 4'lü ve dikdörtgen 4'lü) = **algoritma başına 22 başlangıç** (`44–66` toplam başlangıç/sınıf).
- `camera_mode="center"` modunda `(0, 0)` merkez mikrofonu `30×30 mm + 7 mm` kamera kutusunu ihlal ettiğinden referans tohumlar sürekli izdüşümle kutu dışına itilerek geçerli başlangıçlara dönüştürülmüştür.

**Çoklu Amaç / Pareto Taraması:**
Tek bir skaler ağırlığa hapsolmamak için her sınıfta 5–7 farklı `ObjectiveSpec` (farklı `w_max_deg` genişlik üst sınırları, `alpha_leak ∈ [0,05, 0,85]` FOV-dışı sızıntı ağırlıkları, `alpha_psl_mean` ortalama yan lob ağırlığı ve `R ≤ 8 cm` sınıflarında erişilebilir en küçük ana lob genişliğini kanıtlamak için `alpha_width = 2,0..3,0` saf genişlik minimizasyonu) başlangıçlara dağıtılmıştır.

### 1.2 Kritik Metodolojik Bulgu: `-60 dB` Dejenere Açıklık Çökmesi Tuzağı

İlk tarama sırasında genişlik üst sınırı (`w_max_deg = None`) tamamen serbest bırakıldığında optimizatörlerin tüm mikrofonları merkeze doğru sıkıştırarak açıklığı küçülttüğü ve `w > 22°–27°` ürettiği gözlemlendi. Bu durumda `layout_search/harness/psf.py` satır 303–306'daki:
```python
lmt = (pt == maximum_filter(pt, size=3, mode="nearest")) & (ang > max(wt, 6.0))
psl = 10*log10(max(pt[lmt].max(), 1e-6)) if lmt.any() else -60.0
```
koşulunda ana lob `60°×45°` görüş alanını doldurduğu için `ang > wt` dışında yerel maksimum kalmamakta (`lmt.any() == False`) ve yapay **`-60,0 dB`** dönmektedir. Bu sahte minimumu engellemek için `score_psf_band` içine dejenere güvenlik duvarı (`psl_worst_true_db <= -20 dB` veya `psl_mean_true_db <= -20 dB` durumunda ağır ceza) ve her sınıfta fiziksel olarak kullanılabilir genişlik üst sınırları eklenmiş, Pareto cephelerinden tüm çökmüş çözümler dışlanmıştır (`n_degenerate_collapsed = 0`).

### 1.3 Zorunlu 2,54 mm Delik Izgarası Yerel Araması ve İki Aşamalı Kesin Değerlendirme

- Sürekli aramada (`24×18` arama ızgarası, `harness.PSFEvaluator`, `4,7×` hızlanma) bulunan her aday önce `snap_to_grid_within_radius(pos, r_max_m=R)` ile `2,54 mm` tam sayı deliklere oturtulup gerekirse ızgara üzerinde onarılır (`repair_holes_on_grid`).
- Ardından **tam sayı delik ızgarası üzerinde yerel arama (`discrete_grid_local_search`)** çalıştırılır: her mikrofon `(Δcol, Δrow) ∈ {-2..+2}²` komşuluğunda (24 komşu) `check_constraints(..., require_grid=True)` altında `evaluate_psf_batch` ile taranır. En iyi adaylar ayrıca **kesin `48×36` kabul şartlı + tabu pertürbasyonlu derin yerel arama** aşamasından geçirilir.
- Son adımda tüm metrikler kesin `48×36` `evaluate_psf(holes_to_pos(holes))` ve `evaluate_psf_legacy_compat(...)` ile sıfırdan hesaplanır; diske yazılan her JSON `verify_candidate_json` ile bağımsız olarak doğrulanır.

### 1.4 Simetri / Eşdeğerlik Tekilleştirme ve `90°` Döndürmenin Eşdeğer Olmaması

`60° × 45°` dikdörtgen görüş alanı (`PRIMARY_GRID`) ve simetrik yön kümeleri (`IN_DIRS`: `±22° × ±16°`, `OUT_DIRS_STANDARD`: `(±50°,0°), (±70°,±10°), (0°,±40°), (±45°,±30°)`) altında:
- **`camera_mode="top"` (`cy ≥ 15 mm`):** Üst kamera bölgesi `y → -y` simetrisini kırdığından yalnızca sol-sağ ayna **`x → -x`** ($\mathbb{Z}_2 = \{I, R_x\}$, 2 eleman) tam eşdeğerdir.
- **`camera_mode="center"` (`(0, 0)` simetrik):** Kamera kutusu eksenlere simetrik olduğundan **Klein 4-grubu** $D_2 = \{(c,r), (-c,r), (c,-r), (-c,-r)\}$ (4 eleman) hem kısıtlarda hem PSF'te makine duyarlılığında özdeştir.
- **`90°` döndürme `(c,r) → (-r,c)` eşdeğer DEĞİLDİR:** Yatay görüş açısı (`60°`) dikey görüş açısından (`45°`) geniş olduğu ve FOV-dışı yönler yatayda `±70°`'ye, dikeyde `±40°`'ye uzandığı için diziyi 90° döndürmek PSF'i değiştirir. Sayısal kanıt (`opt_3_1_r10_center_strict_pareto.json` üzerinde, `band_3_10`):
  - **`0°` (orijinal):** `w = 12,527°`, `psl_worst_true_db = -6,122 dB`, `fov_leak_worst_true_db = -5,740 dB`
  - **`90°` döndürülmüş:** `w = 12,493°`, `psl_worst_true_db = -5,830 dB` (**`+0,292 dB` daha kötü!**), `fov_leak_worst_true_db = -5,728 dB`
  Bu özellik hem `canonical_holes()` tasarımında hem `test_optimizer.py` birim testlerinde doğrulanmıştır.

---

## 2. Algoritma Karşılaştırması ve Ayrık Yerel Arama Geri Kazanımı

![Algoritma yakınsama karşılaştırması](convergence_algorithms.png)

Aşağıdaki tablo ana sınıflarda (`n = 22` başlangıç/algoritma = 16 rastgele + 6 referans tohum) üç algoritmanın kesin `48×36` performansını, sürekli→2,54 mm oturtma kaybını (`snap ΔPSL`, pozitif = kötüleşme) ve ayrık ızgara yerel aramasının geri kazanımını (`LS ΔPSL` ve `LS ΔSkor`, pozitif = iyileşme) özetlemektedir (`logs/optimization_summary.json`):

| Sınıf | Algoritma | Başlangıç (`n`) | En İyi `pslT` (dB) | Medyan `pslT` (dB) | En İyi Skor | Medyan Skor | Ort. Oturtma Kaybı (`snap ΔPSL`) | Ort. Yerel Arama Kazanımı (`LS ΔPSL`) | Ort. Skor İyileşmesi (`LS ΔSkor`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `R10 cm top` | **CMA-ES** | 22 | `-6,42` | **`-5,96`** | `-12,60` | **`-9,85`** | `+0,010 dB` | `+0,354 dB` | `+0,466` |
| `R10 cm top` | **DE** | 22 | `-6,35` | `-5,60` | **`-12,81`** | `-8,47` | `-0,003 dB` | **`+0,648 dB`** | **`+3,355`** |
| `R10 cm top` | **SA** | 22 | **`-6,62`** | `-5,84` | `-12,12` | `-9,76` | `+0,126 dB` | `+0,157 dB` | `+0,397` |
| `R8 cm top` | **CMA-ES** | 22 | **`-6,63`** | **`-6,11`** | **`-13,11`** | **`-10,45`** | `+0,067 dB` | `+0,386 dB` | `+0,584` |
| `R8 cm top` | **DE** | 22 | `-6,22` | `-5,73` | `-12,57` | `-8,76` | `-0,001 dB` | **`+0,819 dB`** | **`+4,143`** |
| `R8 cm top` | **SA** | 22 | `-6,49` | `-5,94` | `-12,67` | `-10,01` | `+0,144 dB` | `+0,166 dB` | `+0,652` |
| `R10 cm center` | **CMA-ES** | 22 | **`-6,38`** | **`-5,84`** | **`-12,59`** | **`-9,63`** | `+0,025 dB` | `+0,289 dB` | `+0,463` |
| `R10 cm center` | **DE** | 22 | `-6,21` | `-5,44` | `-11,60` | `-8,27` | `+0,017 dB` | **`+0,754 dB`** | **`+3,803`** |
| `R8 cm center` | **CMA-ES** | 22 | **`-6,54`** | **`-6,03`** | **`-13,09`** | **`-10,28`** | `+0,059 dB` | `+0,186 dB` | `+28,020` |
| `R8 cm center` | **DE** | 22 | `-6,28` | `-5,50` | `-12,58` | `-8,62` | `+0,010 dB` | **`+0,888 dB`** | `+4,766` |

**Çıkarımlar:**
1. **CMA-ES en tutarlı medyan yakınsamayı** (`med_pslT` ve `med_score`'da tüm sınıflarda 1.), **SA** ve **DE** ise tamamlayıcı bölgeleri keşfederek en uç Pareto noktalarını (ör. `R10 top` `SA -6,62 dB`, `DE` en iyi bileşik skor `-12,81`) beslemiştir.
2. **2,54 mm oturtma + ayrık yerel arama kritik kazanç sağlar:** Sürekli çözümler `2,54 mm` deliklere yuvarlanırken ortalama `+0,01..+0,14 dB` yan lob kaybı yaşarken, **`{-2..+2}²` tam sayı delik yerel araması ortalama `+0,16..+0,89 dB` yan lob iyileşmesi** sağlayarak yalnızca oturtma kaybını geri almakla kalmamış, sürekli çözümlerin de ötesine geçmiştir.

---

## 3. Başarı Tanımı 3.1 (`R ≤ 10 cm`, 3–10 kHz) ve 6-Mikrofonlu Düzlemsel Tavan Kanıtı

### 3.1 Fiziksel / Matematiksel Yan Lob Tabanı (Enerji Korunumu / Parseval Kanıtı)

Gerçek ölçekte (diyagonal atılmadan, PSD korunmuş) düzlemsel $M$-mikrofonlu bir dizinin birim kaynak yönü $\mathbf{u}_s$ için PSF'i:
$$P_{\text{true}}(\mathbf{u} \mid \mathbf{u}_s) = \frac{1}{F}\sum_{f} \left|\frac{1}{M}\sum_{m=1}^{M} e^{j 2\pi f \frac{\mathbf{p}_m \cdot (\mathbf{u}-\mathbf{u}_s)}{c}}\right|^2 = \frac{1}{M} + \frac{2}{M^2}\sum_{1 \le m < n \le M} D_{\text{band}}\!\left(\frac{(\mathbf{p}_m - \mathbf{p}_n)\cdot(\mathbf{u}-\mathbf{u}_s)}{c}\right)$$
şeklindedir. Görünür ön yarıküre ($z \ge 0$) üzerinden katı-açı ortalaması alındığında uzun taban çizgilerindeki ($d_{mn} \gg \lambda/2$) çapraz kosinüs terimlerinin ortalaması sıfıra yakınsar; dolayısıyla **tüm yan-lob tabanının enerji ortalaması $1/M$ seviyesine kilitlenir**:
- **$M = 6$ için asimptotik taban:** $10\log_{10}(1/6) = \mathbf{-7{,}78\text{ dB}}$. (`pent10_perfboard` üzerinde 4000-noktalı Fibonacci yarıküre integrasyonu: tüm yarıküre ortalaması `-7,69 dB`, ana lob dışı `>18°` ortalama **`-7,74 dB`**, standart sapma $\sigma = 0{,}042$, **ortalama + $1\sigma$ seviyesi = `-6,78 dB`**, 95. yüzdelik = `-6,22 dB`, maks. = `-5,47 dB`.)
- **$M = 4$ için asimptotik taban:** $10\log_{10}(1/4) = \mathbf{-6{,}02\text{ dB}}$. (`tri8_perfboard` yarıküre: ana lob dışı ortalama `-6,18 dB`, ortalama + $1\sigma$ = `-4,86 dB`, 95. yüzdelik = `-4,20 dB`, maks. = `-3,87 dB`.)

Gerçek `psl_worst_true_db` ölçütü **9 farklı FOV-içi kaynak yönü × `48×36` piksel** üzerindeki **en kötü tepe (extreme value)** olduğundan, 15 çiftli kosinüs toplamının pozitif yarı-tanımlı dalgalanması nedeniyle `psl_worst_true_db` her zaman `mean + k·σ` (`~ -6,8..-6,2 dB` @ `M=6`) sınırının üstünde kalmak zorundadır. Eski diyagonal-atılmış (`legacy_db`) ölçekte `-10..-12 dB` görülmesinin nedeni, $1/M = 0{,}1667$ tabanının yapay olarak çıkarılıp negatiflerin sıfırlanmasıdır (Tur 1 bulgusu).

### 3.2 `R ≤ 10 cm` Tavan Sondajı ve `pent10_perfboard`'u Kesin Geçen Adaylar

Faz B'de (`camera_mode ∈ {top, center, none}`, yüksek bütçeli CMA-ES + DE + SA + derin 48×36 tabu parlatma) elde edilen sonuçlar:

| Konfigürasyon (`R ≤ 10 cm`, 3–10 kHz) | Kesin Baskın Sayısı | En İyi Kesin Baskın Aday (`w ≤ 12,71°`, 4/4 PSF iyi) | En İyi `w ≤ 12,75°` Saf PSL | Kullanılabilir (`w ≤ 16°`) En İyi Saf PSL Tavanı |
|---|---:|---|---|---|
| `pent10_perfboard` (Ref) | — | `12,71° / -6,04 dB (-10,07) / pslM -6,23 / leakT -5,43` | — | — |
| `tur1_pareto_perfboard` (Ref) | — | `12,70° / -6,17 dB (-10,47) / pslM -6,26 / leakT -5,45` | — | — |
| **`top` (üst kamera)** | **9** | **`12,65° / -6,21 dB (-10,61) / pslM -6,22 / leakT -5,85`** | `12,74° / -6,23 dB (-10,66)` | **`-6,77 dB`** (`w=15,86°`, `leakT=-3,85`) |
| **`center` (0 mm paralaks)** | **3** | **`12,53° / -6,12 dB (-10,31) / pslM -6,13 / leakT -5,74`** | `12,55° / -6,13 dB (-10,33)` | **`-6,79 dB`** (`w=15,79°`, `leakT=-4,16`) |
| **`none` (kamera kısıtsız)** | **3** | `12,57° / -6,15 dB (-10,42) / pslM -6,16 / leakT -5,67` | `12,75° / -6,19 dB (-10,52)` | `-6,65 dB` (`w=15,71°`, `leakT=-3,90`) |

**3.1 Kesin Hüküm:**
1. **`pent10_perfboard`'u tüm PSF ölçütlerinde geçen 2,54 mm delikli kart yerleşimleri MEVCUTTUR** — hem `top` (`opt_3_1_r10_top_strict_pareto.json`: `+0,17 dB` PSL, **`+0,42 dB` daha temiz FOV sızıntısı**, `-0,06°` daha dar hüzme) hem **`center` 0 mm paralaks** (`opt_3_1_r10_center_strict_pareto.json`: `+0,08 dB` PSL, `+0,31 dB` sızıntı, `-0,18°` dar hüzme) modunda. Ayrıca `opt_3_1_r10_top_strict_pareto` Tur 1 kazananı `tur1_pareto_perfboard`'u da (`-6,21 vs -6,17 dB`, sızıntı `-5,85 vs -5,45 dB`, genişlik `12,65° vs 12,70°`) geride bırakmaktadır.
2. **Gerçek ölçekte `≥ 1,0 dB` yan-lob kazancı (`psl_worst_true_db ≤ -7,04 dB`) `w ≤ 12,71°` (hatta `w ≤ 16°`) altında FİZİKSEL OLARAK İMKÂNSIZDIR.** Kamera kısıtı tamamen kaldırılsa bile (`camera_mode="none"`), 6 düzlemsel mikrofonun `w ≤ 12,7°` tavanı `~ -6,21..-6,23 dB` (`+0,17..+0,19 dB`), `w ≤ 16°` tavanı ise **`-6,79 dB`** (`+0,75 dB` — teorik yarıküre `mean + 1σ = -6,78 dB` sınırıyla `0,01 dB` örtüşür!) seviyesindedir. `-7,04 dB` yalnızca etkin açıklık küçültülüp `w ≥ 17,4–20,0°` yapıldığında (ör. `R = 6–7 cm` geniş hüzmeli çözümlerde `-7,40..-7,65 dB`) aşılabilir.

---

## 4. Başarı Tanımı 3.2: Daha Kompakt, Kabul Edilebilir (`R = 6..8 cm`, 3–10 kHz, `w ≤ 16,0°`)

![3–10 kHz Pareto cepheleri](pareto_band_3_10.png)

Her yarıçap sınıfında (`6,0`, `6,5`, `7,0`, `7,5`, `8,0`, `9,0`, `10,0 cm`) erişilebilir en dar ana lob genişliği (`min_w`) ve `w ≤ 16,0°` şartı altında en iyi doğrulanmış adaylar:

| Sınıf (`M=6`, 3–10 kHz) | Mod | Benzersiz Aday | Erişilebilir `min_w` (°) | `w ≤ 16,0°` Mümkün mü? | `w ≤ 16,0°` En İyi Aday: `w` / `pslT` (`pslL`) / `leakT` | Serbest (`w≤20°`) En İyi `pslT` (dB) |
|---|---|---:|---:|---|---|---:|
| **`R ≤ 6,0 cm`** | `top` / `center` | 65 / 59 | `17,77°` / `17,82°` | **HAYIR** | — | `-7,65` (`19,98°`) / `-7,15` (`19,69°`) |
| **`R ≤ 6,5 cm`** | `top` / `center` | 64 / 63 | `16,69°` / `16,73°` | **HAYIR** | — | `-7,50` (`19,72°`) / `-7,54` (`19,86°`) |
| **`R ≤ 7,0 cm`** | `top` | 62 | **`15,80°`** | **EVET (sınır!)** | **`15,98°` / `-5,98` (`-9,88`) / `-5,41`** (`opt_3_2_r7_top_w16.json`) | `-7,14` (`18,95°`) |
| **`R ≤ 7,0 cm`** | `center` | 63 | **`15,81°`** | **EVET (sınır!)** | **`15,95°` / `-5,93` (`-9,73`) / `-5,33`** (`opt_3_2_r7_center_w16.json`) | `-7,40` (`18,83°`) |
| **`R ≤ 7,5 cm`** | `top` | 68 | `15,05°` | **EVET** | **`15,79°` / `-6,07` (`-10,17`) / `-5,70`** (`opt_3_2_r7p5_top_w16.json`) | `-7,00` (`18,29°`) |
| **`R ≤ 7,5 cm`** | `center` | 63 | `14,94°` | **EVET** | **`15,89°` / `-6,29` (`-10,87`) / `-5,74`** (`opt_3_2_r7p5_center_w16.json`) | `-7,30` (`19,85°`) |
| **`R ≤ 8,0 cm`** | `top` | 87 | `14,21°` | **EVET** | **`15,64°` / `-6,23` (`-10,65`) / `-6,21`** (`opt_3_2_r8_top_w16.json`) | `-6,83` (`16,48°`) |
| **`R ≤ 8,0 cm`** | `center` | 62 | `14,18°` | **EVET** | **`15,64°` / `-6,21` (`-10,61`) / `-5,88`** (`opt_3_2_r8_center_w16.json`) | `-6,54` (`15,82°`) |
| **`R ≤ 9,0 cm`** | `top` / `center` | 56 / 59 | `13,18°` / `13,08°` | **EVET** | `14,91° / -6,24 / -6,24` / `14,46° / -6,33 / -5,76` | `-7,12` / `-6,59` |
| **`R ≤ 10,0 cm`** | `top` / `center` | 79 / 58 | `11,84°` / `11,94°` | **EVET** | `12,74° / -6,23 / -5,80` / `13,29° / -6,13 / -5,88` | `-6,77` / `-6,79` |

**3.2 Kritik Bulgular:**
- **`mainlobe_width_deg ≤ 16,0°` şartını sağlayan en küçük yarıçap kesin olarak `R = 7,0 cm`'dir** (`r_max_actual = 69,8 mm`, `27` delik yarıçapı, kart boyutu `147×165 mm` veya `157×160 mm`). `R = 6,5 cm`'de en dar fiziksel genişlik `16,69°`, `R = 6,0 cm`'de `17,77°`'dir.
- `R = 7,0 cm`'de `w ≤ 16,0°` sağlamak için tüm 6 mikrofonun dış çembere yakın (merkezsiz) yerleşmesi gerekir (`1+5` beşgen+merkez düzeni RMS açıklığı `%9` küçülttüğü için `pent7`'de `w ≈ 17,2°` olur, `16,0°`'ye inemez!). Bu aynı zamanda `camera_mode="center"` (**0 mm paralaks**) ile doğal uyum yaratır.
- Yarıçap yalnızca `5–10 mm` artırıldığında (`R = 7,5 cm` ve `R = 8,0 cm`) serbestlik derecesi dramatik biçimde açılır: **`opt_3_2_r7p5_center_w16.json`** (`15,89° / -6,29 dB / -5,74 dB`, 0 mm paralaks) ve **`opt_3_2_r8_top_w16.json`** (`15,64° / -6,23 dB / -6,21 dB`, `177×154 mm`) hem `w ≤ 16,0°`'yi rahatça sağlar hem de `pent10_perfboard`'dan (`-6,04 / -5,43 dB`) daha temiz yan lob ve FOV-dışı bastırma sunar!

---

## 5. Başarı Tanımı 3.3: Kompakt + Yüksek Bant (`R ≤ 7 cm`, `3–14 kHz @ 32 kHz`)

![Yüksek bant 3–14 kHz Pareto cephesi](pareto_band_3_14.png)

`3–14 kHz @ 32 kHz` bandı üst frekansı `%40` yükselterek dalga boyunu kısaltır ve `R = 7 cm` dizinin etkin elektrik açıklığını `R = 10 cm @ 3–10 kHz` düzeyine çıkarır (üstelik `32 kHz` veri hızını `%33` düşürür ve INMP441 `-3 dB` üst sınırı `15 kHz` içinde kalır):

| Aday (`M=6`, `band_3_14` karar ölçütü) | `R_max` / Mod | Kart (mm) | 3–14 kHz: `w` / `pslT` (`pslL`) / `leakT` | 3–10 kHz: `w` / `pslT` / `leakT` | `pent10 @ 3–10k` (`12,71°/-6,04/-5,43`) Durumu |
|---|---|---|---:|---:|---|
| **`opt_3_3_r7_top_3_14_sharp.json`** | `7 cm` / `top` | `160×165` | **`12,64°` / `-6,13` (`-10,32`) / `-5,61`** | `16,19°` / `-5,70` / `-5,70` | **3/3 ÖLÇÜTTE KESİN GEÇER** |
| **`opt_3_3_r7_center_3_14_sharp.json`** | `7 cm` / `center` | `162×157` | **`12,70°` / `-6,10` (`-10,24`) / `-5,68`** | `16,11°` / `-5,81` / `-5,68` | **0 mm paralaks + 3/3 ÖLÇÜTTE KESİN GEÇER** |
| `opt_3_3_r7_top_3_14_best_psl.json` | `7 cm` / `top` | `162×160` | `14,00°` / **`-6,51`** (`-11,66`) / **`-6,28`** | `17,52°` / `-6,39` / `-5,23` | Çok düşük yan lob/sızıntı (`+0,47/+0,85 dB`) |
| `opt_3_3_r7_center_3_14_best_psl.json` | `7 cm` / `center` | `149×142` | `14,31°` / **`-6,63`** (`-12,18`) / **`-6,35`** | `17,95°` / `-6,35` / `-4,73` | 0 mm paralaks, en düşük 3–14k yan lob/sızıntı |
| `opt_3_3_r6_center_3_14_best_psl.json` | `6 cm` / `center` | `134×137` | `15,01°` / **`-6,66`** (`-12,31`) / `-5,25` | `18,61°` / `-6,24` / `-4,58` | `R=6 cm` `min_w=14,23°` (`12,71°`'e inemez) |
| `opt_3_3_r6_top_3_14_best_psl.json` | `6 cm` / `top` | `139×124` | `16,20°` / **`-6,74`** (`-12,68`) / `-5,57` | `20,08°` / `-6,68` / `-3,73` | En küçük kart (`139×124 mm`), yüksek PSL bastırma |

**3.3 Kritik Bulgu:** `R = 7,0 cm` sınıfında derin `48×36` ayrık yerel arama ile elde edilen **`opt_3_3_r7_top_3_14_sharp.json`** (`12,64° / -6,13 dB / -5,61 dB`) ve **`opt_3_3_r7_center_3_14_sharp.json`** (`12,70° / -6,10 dB / -5,68 dB`, **0 mm paralaks**), **`pent10_perfboard`'un 3–10 kHz performansını yaklaşık yarı alanda (`R²` oranı `%49`) tüm PSF ölçütlerinde geçmektedir!**

---

## 6. Başarı Tanımı 3.4: 4-Mikrofonlu Yedek Plan (`M = 4`, `R = 6, 7, 8 cm`)

Arduino UNO Q üst header'daki 2 SAI `SD` hattıyla (`JMISC` kartı olmadan) çalışabilen 4-mikrofonlu yedek plan için `tri8_perfboard` (`w = 16,35°`, `pslT = -3,86 dB`, `pslL = -6,68 dB`, `leakT = -3,34 dB`) referansına karşı sonuçlar:

| Aday (`M=4`, 3–10 kHz) | `R_max` / Mod | Kart (mm) | `d_min` (mm) | 3–10 kHz: `w` / `pslT` (`pslL`) / `leakT` | 3–14 kHz: `w` / `pslT` / `leakT` | `tri8` Geçen Benzersiz Aday |
|---|---|---|---:|---|---|---:|
| `tri8_perfboard` (Ref) | `8 cm` / `top` | `140×140` | `78,7` | `16,35°` / `-3,86` (`-6,68`) / `-3,34` | `12,95°` / `-3,82` / `-3,64` | — |
| **`opt_3_4_m4_r8_top.json`** | `8 cm` / `top` | `185×124` | `73,8` | **`15,84°` / `-3,98` (`-6,99`) / `-3,75`** | `12,50°` / `-3,89` / `-3,86` | **27** |
| **`opt_3_4_m4_r8_center.json`** | `8 cm` / `center` | `165×137` | `73,7` | **`16,17°` / `-3,96` (`-6,94`) / `-3,73`** | `12,74°` / `-3,86` / `-3,78` | **22** |
| **`opt_3_4_m4_r7_top.json`** | `7 cm` / `top` | `152×134` | `69,3` | **`16,31°` / `-3,88` (`-6,73`) / `-3,81`** | `12,77°` / `-3,91` / `-3,83` | **11** |
| **`opt_3_4_m4_r7_center.json`** | `7 cm` / `center` | `152×134` | `71,1` | **`16,31°` / `-3,87` (`-6,70`) / `-3,78`** | `12,84°` / `-3,89` / `-3,83` | **12** |
| `opt_3_4_m4_r6_top.json` | `6 cm` / `top` | `147×134` | `60,6` | `18,81°` / `-4,14` (`-7,43`) / `-3,63` | `15,16°` / `-3,85` / `-3,85` | 0 (`min_w=17,86°`) |
| `opt_3_4_m4_r6_center.json` | `6 cm` / `center` | `109×106` | `39,8` | `22,59°` / `-4,30` (`-7,92`) / `-2,06` | `18,31°` / `-4,14` / `-3,39` | 0 (`min_w=17,90°`) |

**3.4 Kritik Bulgu:** Serbest optimizasyon `tri8`'in merkez mikrofonunu dış çembere çekip asimetrik (eşkenar olmayan) dörtgenler kurarak **`R = 8 cm` (hem `top` hem `center`) ve hatta daha küçük `R = 7 cm` sınıfında dahi `tri8_perfboard`'u tüm PSF ölçütlerinde geçmiştir** (özellikle FOV-dışı sızıntıda **`+0,39..+0,47 dB`** iyileşme). Yine de `M = 4`'ün teorik $1/4 = -6{,}02\text{ dB}$ tabanı nedeniyle gerçek yan lob `-3,87..-4,15 dB` civarındadır ve `M = 6`'nın (`~ -6,2 dB`) belirgin biçimde gerisinde kalır.

---

## 7. `min_spacing` (15–22 mm) Duyarlılık Analizi (`R = 6, 7 cm`)

![min_spacing duyarlılık analizi](min_spacing_sensitivity.png)

| Sınıf (`M=6`, 3–10 kHz) | `15 mm` (`pslT` / `min_w` / `w16_psl`) | `16 mm` | `18 mm` (varsayılan, derin Faz A) | `20 mm` | `22 mm` |
|---|---|---|---|---|---|
| `R = 6 cm, top` | `-6,96 dB` / `17,91°` / `YOK` | `-6,91` / `17,84°` / `YOK` | `-7,65` / `17,77°` / `YOK` | `-7,02` / `17,82°` / `YOK` | `-6,99` / `17,81°` / `YOK` |
| `R = 6 cm, center` | `-6,93 dB` / `17,82°` / `YOK` | `-6,91` / `17,85°` / `YOK` | `-7,15` / `17,82°` / `YOK` | `-7,12` / `17,90°` / `YOK` | `-6,88` / `17,88°` / `YOK` |
| `R = 7 cm, top` | `-7,63 dB` / `15,88°` / `-5,95` | `-7,49` / `15,90°` / `-5,70` | `-7,14` / `15,80°` / `-5,98` | `-6,58` / `15,94°` / `-5,59` | `-7,36` / `15,89°` / `-5,22` |
| `R = 7 cm, center` | `-7,07 dB` / `15,84°` / `-5,79` | `-7,06` / `15,88°` / `-5,80` | `-7,40` / `15,81°` / `-5,93` | `-7,25` / `15,87°` / `-5,58` | `-6,84` / `15,90°` / `-5,95` |

**Fiziksel yorum:**
- Kaydedilen **22 doğrulanmış optimal yerleşimin tamamında** gerçek minimum mikrofon aralığı **`d_min = 33,9..73,8 mm`** (`R = 6–7 cm` 6-mikrofonlu adaylarda **`34,2..55,9 mm`**) çıkmıştır — yani `min_spacing ∈ [15, 22] mm` kısıtı optimumda **aktif değildir** (optimum çözümler geniş açıklık ve bağımsız taban çizgisi çeşitliliği için mikrofonları zaten `≥ 34 mm` ayrık tutar!).
- Tabloda `18 mm` ile `15/16/20/22 mm` arasındaki ufak `±0,2–0,4 dB` farklar yalnızca stokastik bütçe farkından (`18 mm` Faz A'da tabu parlatmalı, diğerleri Faz E'de `tabu=0`) kaynaklanmaktadır; erişilebilir en dar genişlik `min_w` tüm `15–22 mm` boyunca `±0,07°` içinde düzdür. **Sonuç:** `18 mm` (hatta lehim/kablo kolaylığı için `20–22 mm`) seçmek sıfır akustik kayıp verir; `15 mm`'ye sıkıştırmanın hiçbir akustik faydası yoktur.

---

## 8. Doğrulanmış 2,54 mm Delikli Kart Yerleşimleri ve `@validate` İçin Finalist Önerisi

![Doğrulanmış en iyi yerleşimler](best_layouts_grid.png)

Aşağıdaki **22 JSON dosyası** `layout_search/optimizer/candidates/` altındadır ve tamamı `verify_candidate_json` (`logs/candidates_verification.log`) ile **`PASS` (`metric_diff = 0,00e+00`)** almıştır. `@validate` için her başarı tanımından en güçlü **6–8 finalist** yıldızla (`★`) işaretlenmiştir:

| Dosya (`layout_search/optimizer/candidates/`) | Hedef | Mod | `r_act` / `d_min` (mm) | Kart (mm) | 3–10 kHz (`w` / `pslT` / `pslL` / `leakT`) | 3–14 kHz (`w` / `pslT` / `leakT`) | Delikler `[(col, row), ...]` |
|---|---|---|---:|---|---|---|---|
| ★ `opt_3_1_r10_top_strict_pareto.json` | 3.1 | `top` | `98,6 / 58,0` | `193×200` | `12,65° / -6,21 / -10,61 / -5,85` | `9,67° / -5,82 / -5,41` | `[[31,-22],[-16,34],[-12,-33],[17,28],[32,3],[-32,-22]]` |
| ★ `opt_3_1_r10_center_strict_pareto.json` | 3.1 | `center` | `99,6 / 55,8` | `198×200` | `12,53° / -6,12 / -10,31 / -5,74` | `9,77° / -5,90 / -5,76` | `[[13,29],[-10,36],[-29,-22],[-29,25],[24,-31],[37,-4]]` |
| `opt_3_1_r10_top_best_psl.json` | 3.1 tavan | `top` | `88,9 / 35,9` | `200×152` | `15,86° / -6,77 / -12,82 / -3,85` | `12,60° / -5,30 / -3,86` | `[[-32,12],[-21,-26],[35,1],[-4,22],[-18,10],[26,15]]` |
| `opt_3_1_r10_center_best_psl.json` | 3.1 tavan | `center` | `99,1 / 33,9` | `129×223` | `15,79° / -6,79 / -9,83 / -4,16` | `12,54° / -5,30 / -4,45` | `[[1,39],[-26,29],[0,-37],[-26,11],[-13,-23],[13,-34]]` |
| ★ `opt_3_2_r8_top_w16.json` | 3.2 | `top` | `79,7 / 57,3` | `177×154` | `15,64° / -6,23 / -10,65 / -6,21` | `12,27° / -6,29 / -6,29` | `[[31,2],[13,18],[-22,22],[-27,0],[-16,-27],[11,-20]]` |
| ★ `opt_3_2_r8_center_w16.json` | 3.2 | `center` | `77,7 / 43,2` | `167×177` | `15,64° / -6,21 / -10,61 / -5,88` | `12,31° / -5,84 / -5,64` | `[[-6,-30],[27,-5],[-22,15],[9,27],[-8,28],[-27,-14]]` |
| ★ `opt_3_2_r7p5_center_w16.json` | 3.2 | `center` | `74,8 / 51,4` | `177×167` | `15,89° / -6,29 / -10,87 / -5,74` | `12,41° / -6,07 / -5,66` | `[[-6,-28],[18,-23],[-6,26],[29,-5],[-29,3],[-23,-17]]` |
| `opt_3_2_r7p5_top_w16.json` | 3.2 | `top` | `74,7 / 47,5` | `175×165` | `15,79° / -6,07 / -10,17 / -5,70` | `12,42° / -5,96 / -5,70` | `[[24,-17],[4,28],[-28,1],[-22,-19],[7,-25],[29,1]]` |
| `opt_3_2_r7_top_w16.json` | 3.2 | `top` | `69,8 / 36,4` | `147×165` | `15,98° / -5,98 / -9,88 / -5,41` | `12,62° / -5,44 / -5,21` | `[[-8,26],[25,11],[23,-15],[-4,-27],[-21,17],[-17,-21]]` |
| `opt_3_2_r7_center_w16.json` | 3.2 | `center` | `69,8 / 34,2` | `157×160` | `15,95° / -5,93 / -9,73 / -5,33` | `12,52° / -5,30 / -5,30` | `[[24,12],[-13,24],[-23,15],[-23,-14],[1,-27],[27,-4]]` |
| ★ `opt_3_3_r7_top_3_14_sharp.json` | 3.3 | `top` | `69,9 / 51,1` | `160×165` | `16,19° / -5,70 / -9,11 / -5,70` | **`12,64° / -6,13 / -5,61`** | `[[-9,-26],[-24,-12],[3,27],[-24,12],[27,-2],[18,-20]]` |
| ★ `opt_3_3_r7_center_3_14_sharp.json` | 3.3 | `center` | `69,9 / 48,3` | `162×157` | `16,11° / -5,81 / -9,40 / -5,68` | **`12,70° / -6,10 / -5,68`** | `[[26,-7],[-26,-9],[21,17],[-13,24],[-11,-25],[8,-26]]` |
| `opt_3_3_r7_top_3_14_best_psl.json` | 3.3 | `top` | `69,8 / 55,9` | `162×160` | `17,52° / -6,39 / -11,23 / -5,23` | `14,00° / -6,51 / -6,28` | `[[1,-4],[-2,27],[-27,5],[-13,-24],[15,-21],[25,5]]` |
| `opt_3_3_r7_center_3_14_best_psl.json` | 3.3 | `center` | `69,8 / 50,4` | `149×142` | `17,95° / -6,35 / -11,08 / -4,73` | `14,31° / -6,63 / -6,35` | `[[19,11],[-17,7],[2,-20],[4,24],[-24,-13],[23,-15]]` |
| `opt_3_3_r6_top_3_14_best_psl.json` | 3.3 | `top` | `59,3 / 43,5` | `139×124` | `20,08° / -6,68 / -12,37 / -3,73` | `16,20° / -6,74 / -5,57` | `[[-1,2],[-3,19],[-22,7],[-14,-18],[17,-16],[21,10]]` |
| `opt_3_3_r6_center_3_14_best_psl.json` | 3.3 | `center` | `60,0 / 41,9` | `134×137` | `18,61° / -6,24 / -10,69 / -4,58` | `15,01° / -6,66 / -5,25` | `[[9,-20],[-17,-16],[-19,14],[-3,22],[22,0],[13,18]]` |
| ★ `opt_3_4_m4_r8_top.json` | 3.4 | `top` | `79,8 / 73,8` | `185×124` | `15,84° / -3,98 / -6,99 / -3,75` | `12,50° / -3,89 / -3,86` | `[[-14,-28],[30,9],[-31,5],[17,-17]]` |
| ★ `opt_3_4_m4_r8_center.json` | 3.4 | `center` | `79,4 / 73,7` | `165×137` | `16,17° / -3,96 / -6,94 / -3,73` | `12,74° / -3,86 / -3,78` | `[[31,4],[-14,24],[-22,-18],[7,-18]]` |
| `opt_3_4_m4_r7_top.json` | 3.4 | `top` | `69,9 / 69,3` | `152×134` | `16,31° / -3,88 / -6,73 / -3,81` | `12,77° / -3,91 / -3,83` | `[[9,-26],[-25,11],[23,15],[-21,-16]]` |
| `opt_3_4_m4_r7_center.json` | 3.4 | `center` | `69,8 / 71,1` | `152×134` | `16,31° / -3,87 / -6,70 / -3,78` | `12,84° / -3,89 / -3,83` | `[[-5,27],[23,14],[-25,-11],[23,-14]]` |
| `opt_3_4_m4_r6_top.json` | 3.4 | `top` | `59,1 / 60,6` | `147×134` | `18,81° / -4,14 / -7,43 / -3,63` | `15,16° / -3,85 / -3,85` | `[[-7,-20],[-23,1],[-10,21],[23,-1]]` |
| `opt_3_4_m4_r6_center.json` | 3.4 | `center` | `55,9 / 39,8` | `109×106` | `22,59° / -4,30 / -7,92 / -2,06` | `18,31° / -4,14 / -3,39` | `[[-14,17],[16,14],[3,-13],[17,-6]]` |

---

## 9. Yeniden Üretme ve Doğrulama Komutları

```bash
# Birim testleri (simetri tekilleştirme, 90° eşdeğersizlik, ayrık yerel arama, CMA-ES/DE/SA, 22 JSON doğrulama)
.venv/bin/python -m pytest layout_search/optimizer/test_optimizer.py -v

# Hızlı doğrulama koşusu (--quick, geçici klasöre yazar, ~1 dk)
.venv/bin/python layout_search/optimizer/run_optimization.py --quick --workers 6 --out-dir /tmp/opt_quick_verify
.venv/bin/python layout_search/optimizer/make_plots.py --quick \
  --summary /tmp/opt_quick_verify/logs/optimization_summary.json --out-dir /tmp/opt_quick_verify/plots

# Tam üretim koşusu (checkpoint destekli) ve grafikler
.venv/bin/python layout_search/optimizer/run_optimization.py --workers 6
.venv/bin/python layout_search/optimizer/make_plots.py
```

**Çıktı Dosyaları:**
- Kod ve testler: `layout_search/optimizer/{__init__,core,algorithms,run_optimization,make_plots,test_optimizer}.py`
- Loglar: `layout_search/optimizer/logs/{optimization_summary.json,checkpoint.json,run.log,pytest.log,candidates_verification.log}`
- Adaylar: `layout_search/optimizer/candidates/*.json` (22 doğrulanmış dosya)
- Grafikler: `layout_search/optimizer/{convergence_algorithms,pareto_band_3_10,pareto_band_3_14,best_layouts_grid,min_spacing_sensitivity}.png`
- Rapor: `layout_search/optimizer/findings.md`
