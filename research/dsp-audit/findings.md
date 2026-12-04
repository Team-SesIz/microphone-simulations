# DSP Kod Tabanı Matematiksel/Yazılımsal Denetimi ve C1, C2, C7 Bağımsız Doğrulaması

## Soru

1. **C1 (Matematiksel ve yazılımsal doğruluk):** `acam/beamformer.py`, `acam/sim.py`, `acam/geometry.py` ve `experiments/front_back.py` dosyalarındaki işaret kuralları, CSM tahmini, CSM üzerinde PHAT ağırlıklandırması, otospektrum (diyagonal) atma, `peak()` alt-hücre tepe iyileştirmesi, pinhole kamera ızgara eşlemesi ve FFT kesirli gecikme simülasyonu matematiksel olarak doğru ve sınır durumlarında güvenli midir?
2. **C2 (20 cm çerçevede yerleşim optimalligi):** `R ≤ 10 cm`, mikrofon aralığı `≥ 2 cm` kısıtlarında `beşgen+merkez r=10` yerleşiminin raporlanan değerleri (`−10,3 dB` en kötü yan lob, `13,4°` leke, `−8,4 dB` FOV dışı sızıntı) tekrarlanabiliyor mu? `experiments/optimize_layout.py` yöntemi güvenilir mi ve bağımsız bir global arama bu kısıtlarda `pent10`'u geçen 6'lı yerleşim bulabiliyor mu?
3. **C7 (Ön/arka belirsizliği ve 7. arka mikrofon):** Düzlemsel 6'lı dizinin ayna belirsizliği ve merkezin `2–5 cm` arkasına konan 7. mikrofonun `24/24` ayrım ve `~1,5 dB` üstünlük iddiası farklı tohumlar, açılar, mesafeler, yankı/gürültü ve donanım kusurları altında doğrulanıyor mu?
4. **Gerçek donanım tuzakları:** Kanal sırası hatası, I2S bit hizalaması / MSB–LSB / 24-in-32 işaret genişletme, DC ofset ve x/y ayna görüntüsü gerçek bir 6-kanallı WAV kaydında hangi somut sinyal işleme testleriyle teşhis edilir?

---

## Yöntem

- **Statik kod ve türetme denetimi:** `acam/beamformer.py`, `acam/sim.py`, `acam/geometry.py`, `experiments/front_back.py` ve `experiments/optimize_layout.py` satır satır incelendi; tüm faz/gecikme işaretleri, CSM/PHAT/diyagonal atma denklemleri ve pinhole projeksiyon dönüşümleri kapalı formda türetildi.
- **Analitik ve sayısal doğrulama betikleri (tümü `--quick` destekli):**
  - [audit_math_and_sim.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/audit_math_and_sim.py) → [audit_math_and_sim.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/audit_math_and_sim.log), [hw_traps_extra.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/hw_traps_extra.log): ULA-6 ve `pent10` için kapalı form PSF karşılaştırması, kesirli gecikme hata taraması (500 Hz–24 kHz), CSM-PHAT vs STFT-PHAT vs DAS karşılaştırması, diyagonal atma / pinhole katı-açı analizi ve donanım tuzakları simülasyonu.
  - [verify_c2_layout.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/verify_c2_layout.py) → [verify_c2_layout.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/verify_c2_layout.log): Kayıtlı JSON'ların yeniden değerlendirilmesi, PSF ayrıklaştırma duyarlılığı (`32×24 / 24 frekans` vs `64×48 / gerçek 75 ve 59 FFT bini / gerçek küresel katı-açı`), bağımsız 32 başlangıçlı Simulated Annealing, polar Differential Evolution (`nfev=10692`) ve `pent10` pertürbasyon araması.
  - [verify_c7_front_back.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/verify_c7_front_back.py) → [verify_c7_front_back.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/verify_c7_front_back.log), [repro_front_back.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/repro_front_back.log): Orijinal `front_back.py` tekrarı, oda duvarı yakınlık/çökme kontrolü, kapalı form üstünlük türetmesi ve 17 stres koşulunda (`n=60` deneme/koşul, 1020 oda simülasyonu) çoklu tohum/mesafe/açı/RT60/SNR/donanım hatası doğrulaması.
- **Birim testleri ve yama doğrulaması:**
  - [test_dsp_audit.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/test_dsp_audit.py) → [pytest_dsp_audit.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/pytest_dsp_audit.log) (`22 passed in 2.61s`).
  - Önerilen hata düzeltmeleri [dsp-audit-fixes.diff](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/patches/dsp-audit-fixes.diff) olarak hazırlandı ve geçici kopyada (`/tmp/dsp-audit-patch-test`) uygulanarak `tests/` (`19 passed`) + yeni sınır-durum doğrulamalarıyla test edildi ([patch_test.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/patch_test.log)).
- **Ortam:** Python 3.14.10, `numpy 2.5.5`, `scipy 1.18.1`, `pyroomacoustics 0.10.1` (`c = 343.0 m/s`); ek paket gerekmedi.

---

## Bulgular

### 1. Matematik ve Kod Denetimi (C1)

#### 1.1 İşaret Kuralları ve Kapalı Form PSF Eşleşmesi (`acam/beamformer.py`, `acam/sim.py`)
- **Uzak alan ve yakın alan işaret tutarlılığı:** $\mathbf{p}_s = r \mathbf{u}$ konumundaki kaynaktan $\mathbf{p}_m$ mikrofonuna göreli gecikme $\tau_m = (\|\mathbf{p}_s - \mathbf{p}_m\| - r)/c \approx -(\mathbf{u}\cdot\mathbf{p}_m)/c$. `acam/sim.py:104–106` sinyali $X_m(f) = S(f) e^{-j 2\pi f \tau_m}$ ile üretir. `acam/beamformer.py:77–83` yönlendirme vektörünü $a_{g,f,m} = M^{-1/2} e^{-j 2\pi f \tau_m(g)}$ olarak kurar; CSM $R_{mn} = \frac{1}{B}\sum_b X_m X_n^*$ ve yönlendirilmiş güç $P(g) = \sum_f \mathbf{a}_g^H \mathbf{R}_f \mathbf{a}_g$ açıldığında $g=s$ için tüm fazlar tam sıfırlanır. Hem uzak alan (`focus_distance=None`) hem küresel yakın alan (`focus_distance=d`) işaret kuralları **tamamen tutarlıdır**.
- **Kapalı form PSF doğrulaması ([audit_math_and_sim.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/audit_math_and_sim.log)):**

| Geometri | `focus_distance` | `remove_diag` | Tepe $P_{\max}$ | Maks. Mutlak Fark | Maks. Bağıl Fark |
|---|---:|---:|---:|---:|---:|
| ULA-6 ($d=4$ cm) | `None` | `True` | 374,88 | $5{,}20\times 10^{-5}$ | $1{,}39\times 10^{-7}$ |
| ULA-6 ($d=4$ cm) | `None` | `False` | 449,88 | $5{,}36\times 10^{-5}$ | $1{,}19\times 10^{-7}$ |
| ULA-6 ($d=4$ cm) | `1,0 m` | `True` | 374,88 | $4{,}31\times 10^{-5}$ | $1{,}15\times 10^{-7}$ |
| Beşgen+merkez r=10 | `None` | `True` | 374,03 | $4{,}07\times 10^{-5}$ | $1{,}09\times 10^{-7}$ |
| Beşgen+merkez r=10 | `1,0 m` | `False` | 449,04 | $5{,}61\times 10^{-5}$ | $1{,}25\times 10^{-7}$ |

Tüm kombinasyonlarda bağıl fark `float32/complex64` makine duyarlılığı düzeyindedir ($\le 1{,}39\times 10^{-7}$). `simulate_free_field` ile üretilen 1 saniyelik geniş bant sinyalin normalize haritası da kapalı form PSF ile $r = 0{,}999996$ korelasyon ve $\text{RMSE} = 0{,}00038$ vermektedir.

#### 1.2 CSM Tahmini (`acam/beamformer.py:87–100`)
- **Hermitian simetri ve PSD:** `R = np.einsum("mbf,nbf->fmn", X, X.conj()) / n_blocks` matematiksel olarak Hermitian ve pozitif yarı-tanımlıdır (test: `test_csm_is_hermitian_and_psd_and_truncates_tail`).
- **Kuyruk örneklerinin sessizce atılması:** `n_blocks = 1 + (N - nfft) // hop` nedeniyle `N=4800, nfft=512, hop=256` için `17` blok yalnızca `0..4607` örneklerini kapsar; son **192 örnek (%4,0 / 4 ms)** sessizce işlenmez (`x[:, 4608:]` değiştirilse bile `R` bit-bazında aynı kalır).
- **Pencere ve ölçekleme:** `np.hanning(nfft)` simetrik Hann penceresidir (periyodik COLA Hann değil; `nfft=512` için fark ihmal edilebilir). `R` yalnızca `n_blocks` ile bölünür; pencere enerjisi $\sum w^2$ ve bin sayısı $F$ ile normalize edilmediğinden `from_csm` çıktısı mutlak fiziksel güç ($\text{Pa}^2/\text{Hz}$) değil, orantılı doğrusal skordur.
- **Simülatörde bant-içi SNR ayrımı (`acam/sim.py:64–66`):** `_apply_impairments` beyaz gürültüyü tüm Nyquist bandına (`0–24 kHz`) yayarken `band_noise` sinyal enerjisini yalnızca `3–10 kHz` içine koyar. Bu nedenle `snr_db = 0 dB` ayarı, beamformer'ın gördüğü `3–10 kHz` bandı içinde gerçekte **$+10\log_{10}(24/7) = +5{,}35\text{ dB}$ bant-içi SNR** oluşturur.

#### 1.3 CSM-PHAT vs STFT-PHAT Farkı (`acam/beamformer.py:105–106`)
Kod PHAT ağırlıklandırmasını blok ortalamasından **sonra** CSM elemanları üzerinde uygular: $\tilde{R}_{mn}(f) = \hat{R}_{mn}(f)/(|\hat{R}_{mn}(f)|+10^{-12})$ (**CSM-PHAT**; Knapp–Carter GCC-PHAT'ın çok-kanallı genellemesi). Buna karşılık blok bazlı anlık **STFT-PHAT** $\frac{1}{B}\sum_b \frac{X_m}{|X_m|}\frac{X_n^*}{|X_n|}$ şeklindedir. İki yöntemin davranış farkı ölçülmüştür ([audit_math_and_sim.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/audit_math_and_sim.log)):

| Senaryo ($N=30$ deneme, `pent10`, `3–10 kHz`) | CSM-PHAT (mevcut) | STFT-PHAT (blok-bazlı) | DAS (`weighting="none"`) |
|---|---:|---:|---:|
| Geniş bant (`3–10 kHz`), SNR `-10 dB` (med / p90) | `0,21° / 0,37°` | `0,25° / 0,42°` | `0,19° / 0,38°` |
| Geniş bant (`3–10 kHz`), SNR `0 dB` (med / p90) | `0,05° / 0,11°` | `0,07° / 0,13°` | `0,05° / 0,10°` |
| **Kısmi bant (`4–5 kHz` kaynak, binlerin %86'sı saf gürültü), SNR `0 dB`** | **`1,77° / 3,31°`** | **`0,47° / 1,07°`** | `0,09° / 0,16°` |
| **Kısmi bant (`4–5 kHz` kaynak), SNR `20 dB`** | **`1,78° / 2,77°`** | **`0,48° / 0,69°`** | `0,02° / 0,04°` |
| İki kaynak (`-18°/+18°`, 2. kaynak `-6 dB`) zayıf/güçlü tepe oranı | `0,122` | **`0,232`** | `0,187` |
| İki kaynak CSM en küçük özdeğer (`min_eig`, diyagonal öncesi; `0 dB` / `-6 dB`) | **`-1,998` / `-1,746` (PSD değil!)** | `+2,39e-4` / `+2,25e-4` (PSD) | $\ge 0$ (PSD) |
| Yankılı oda (`RT60=0,4 s`, SNR `20 dB`, med / p90) | `0,77° / 1,16°` | **`0,63° / 0,93°`** | `0,90° / 1,37°` |

**Kritik bulgu:** Tam bantlı beyaz kaynakta CSM-PHAT blok ortalaması sayesinde STFT-PHAT'la denk (düşük SNR'da çok hafif daha iyi) çalışır; ancak **kaynak spektrumu beamformer bandının yalnızca bir kısmını dolduruyorsa** (ör. 4–5 kHz'de yoğunlaşan bir tıslama), CSM-PHAT boş binlerdeki küçük rastgele gürültü çapraz-spektrumunu $|\hat{R}_{mn}|$'e bölerek **1,0 genliğine şişirir** ve `20 dB` SNR'da bile hatayı `0,48°`'den `1,78°`'ye (3,7×) çıkarır. Ayrıca eleman-bazlı normalizasyon çoklu kaynakta matrisin pozitif yarı-tanımlılığını bozar (`min_eig = -1,998`) ve zayıf ikinci kaynağın göreceli tepesini STFT-PHAT'a kıyasla yarıya indirir (`0,122` vs `0,232`).

#### 1.4 Otospektrum (Diyagonal) Atmanın Etkisi (`acam/beamformer.py:107–112`)
- Yönlendirme vektörünün her bileşeni sabit genlikli ($|a_{gm}|^2 = 1/M$) olduğundan, diyagonal atma haritanın tamamından **yönden bağımsız kesin bir sabit** çıkarır:
  $$P_{\text{nodiag}}(g) = P_{\text{full}}(g) - C_0, \qquad C_0 = \frac{1}{M}\sum_{f=1}^{F}\operatorname{tr}(\mathbf{R}_f)$$
  PHAT ile köşegenler $\approx 1$ olduğundan $C_0 = F = 75$ olur (`audit_math_and_sim.log`: `min=74,99991`, `max=75,00005`, `std=6,33e-6`).
- **Negatif güç ve kırpma:** Tek kaynakta (`SNR=20 dB`) harita hücrelerinin **%71,5'i** (`min = -60,64`), saf beyaz gürültüde **%51,8'i** (`min = -24,47`) negatif çıkar ve `np.maximum(P, 0)` ile sıfıra kırpılır. Tepe noktasının yeri (`argmax`) sabit kaydırma altında değişmez; ancak tüm hücrelerin $\le 0$ olduğu uç durumda harita tamamen sıfır olur.
- **Yan lob dB ölçeğine etkisi:** Tam beamformer'da bağıl yan lob $\alpha = P_{\text{full}}(g_{\text{sl}})/P_{\text{full}}(s)$ ise, diyagonal atma sonrası bağıl yan lob $\frac{\alpha M - 1}{M - 1}$ değerine düşer. `pent10` ($M=6$) için `−10,30 dB` (doğrusal `0,0932`) raporlanan yan lob, diyagonal atılmadan **`−6,12 dB`** (doğrusal `0,2444`) düzeyindedir. Yani diyagonal atma mikrofon öz-gürültüsü tabanını gerçekten kaldırırken, gürültüsüz PSF'te yan lob dB'lerini yapay olarak ~4,2 dB aşağı ve `−3 dB` hüzme genişliğini dar gösterir (bu durum Acoular/Sijtsma literatüründe iyi bilinen bir özelliktir ve açıkça belirtilmelidir).

#### 1.5 `peak()` Parabolik İyileştirme ve Sınır Durumları (`acam/beamformer.py:118–137`)
- **Formül doğruluğu:** $x^* = 0{,}5\,(a - c)/(a - 2b + c)$ ikinci derece tepe için tamdır (`test_peak_parabolic_recovers_exact_quadratic_vertex`: hata $<10^{-6}$).
- **Tespit edilen sınır-durum sorunları:**
  1. **1×1 veya 1B ızgara (`W=1` veya `H=1`):** `2*(c+dc)/(W-1)` ifadesi `0.0/0` bölmesiyle `RuntimeWarning` eşliğinde sessizce **`NaN`** (`az_deg=nan`, `el_deg=nan`, `dir=[nan,nan,nan]`) üretir (`test_peak_1x1_grid_produces_nan`).
  2. **Sayısal iptal riski:** `a - 2*b + cc` yerine `(a - b) + (cc - b)` yazmak ve sonucu `[-0,5, 0,5]` aralığına kırpmak `float32` platolarda taşmayı önler.
  3. **Tamamen sıfır harita (sessiz kare / tümü kırpılmış negatif güç):** `np.argmax` `(0, 0)` döndürür; `peak()` geçersizlik bayrağı olmadan sol-üst köşeyi (`az=-30,0°`, `el=+19,73°`) gerçek kaynak gibi raporlar.
  4. **Kenar kilitlenmesi:** `r ∈ {0, H-1}` veya `c ∈ {0, W-1}` iken `dr=0` / `dc=0` sabitlenir; FOV sınırındaki kaynaklarda yarım hücreye kadar (~0,6°) yanlılık oluşur.

#### 1.6 Pinhole Kamera Eşlemesi (`GridConfig`, `acam/beamformer.py:28–40`)
- `GridConfig.directions()` ile `peak()` ve `direction(az, el)` arasındaki dönüşüm **birebir tutarlıdır** (`test_pinhole_direction_and_peak_roundtrip`, hata $<10^{-12}$). Satır 0 üst (`+y`), sütun 0 sol (`-x`), `z` ileri.
- **Köşe elevasyonu:** Pinhole düzleminde sağ-üst köşe `(r=0, c=W-1)` için `az = +30,00°` korunurken elevasyon `el = 19,73°`'dir (`22,5°` değil; düzlemsel projeksiyon için fiziksel olarak doğrudur).
- **Piksel-kenar vs piksel-merkez kayması:** `np.linspace(-1, 1, W)` ilk ve son hücre merkezlerini tam görüntü kenarına koyar; standart `resize` bindirmesinde kenarlarda yarım hücrelik (`~0,625°` @ `W=48`) küçük ölçek kayması oluşur.
- **`optimize_layout.py` katı-açı hatası (line 42):** `_cell_deg2 = (60/31)*(45/23) = 3,7868 deg²` sabit alınmıştır; oysa gerçek pinhole hücre katı açısı merkezde **`4,4019 deg²` (+%16,2 büyük)**, köşede **`2,4893 deg²` (−%34,3 küçük)** değerindedir.

#### 1.7 `acam/sim.py` Kesirli Gecikme Doğruluğu ([audit_math_and_sim.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/audit_math_and_sim.log))
`simulate_free_field`, `pad = next_pow2(2*n)` (`n=4800` için `16384`) sıfır dolgulu `rfft/irfft` faz kaydırması kullanır:

| Frekans (Hz) | Gecikme (örnek) | İç Genlik Hatası (%) | İç Faz Hatası (°) | İç RMSE `[256:-256]` | Tam Kare RMSE |
|---:|---:|---:|---:|---:|---:|
| 3.000 | +0,50 | −0,0000 | −0,0000 | `4,61e-5` | `2,43e-3` |
| 5.000 | +0,50 | −0,0000 | −0,0000 | `7,86e-5` | `3,99e-3` |
| 10.000 | +0,50 | +0,0000 | −0,0000 | `1,78e-4` | `7,52e-3` |
| 20.000 | +0,50 | +0,0003 | −0,0001 | `8,65e-4` | `1,33e-2` |
| 23.500 | +0,50 | −0,0233 | +0,0009 | `7,06e-3` | `3,23e-2` |
| **23.900** | **+0,50** | −0,0030 | +0,0010 | **`3,40e-2`** | **`7,32e-2`** |
| **24.000 (Nyquist)** | **+0,50** | `nan` (gerçek=0) | `nan` | **`3,96e-1`** | **`5,52e-1`** |

- **3–10 kHz çalışma bandı:** İç bölgede faz hatası $<0{,}0001°$, genlik hatası $<0{,}0001\%$, RMSE $\le 1{,}78\times 10^{-4}$ ile **çok yüksektir**.
- **Sınır (Gibbs) ve Nyquist bozulması:** Uçları sıfır olmayan bir sinyalde (`cos(2π·5000·t)`, +0,5 örnek) ilk 16 örnekte `0,4394`, son 16 örnekte `0,1391` kenar Gibbs halkalanması oluşur (`Beamformer.csm` Hann penceresi ve son 192 örneği atması sayesinde bunu büyük ölçüde bastırır). Nyquist'e yaklaştıkça (`23,9 kHz`) iç RMSE `0,034`'e, tam Nyquist'te (`24 kHz`) `irfft`'nin Nyquist bininin sanal kısmını atması ve keskin kesim yüzünden `0,396` RMS kalıntıya fırlar (gerçek değer `0`).

---

### 2. C2 Bağımsız Doğrulaması (`experiments/optimize_layout.py`)

#### 2.1 `pent10` Yeniden Hesabı ve `optimize_layout.py` Kritik Yazılım Hatası ([verify_c2_layout.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/verify_c2_layout.log))
- **`beşgen+merkez r=10` tam doğrulandı:** `OL (32×24, 24f)` → `genislik = 13,405°`, `yan_lob = -10,305 dB`, `yan_lob_ort = -10,869 dB`, `sizinti = -8,390 dB` (`README.md` ve `results/opt_layouts.md` ile birebir uyumlu).
- **PSF ayrıklaştırma duyarlılığı (`pent10`):** Gerçek küresel katı-açı kullanıldığında `genislik` `13,405° → 12,757°` (`-0,65°`) değişir; gerçek 512-nokta FFT binleri (`75` ve `59` bin) ve `64×48` ızgara ile `w = 12,792°`, `yan_lob = -10,033 dB` (`+0,27 dB` daha kötü), `sizinti = -8,365 dB` olur.
- **KRİTİK BUG (`experiments/optimize_layout.py:123–125`):** Optimizasyon bittikten sonra `best_pos` ağırlık merkezine kaydırılıyor (`best_pos - mean`), bu kaydırma bazı mikrofonları `r_max` dışına taşırdığında `project(best_pos, r_max)` ile radyal olarak içeri bastırılıyor; **ancak ne `MIN_SPACING` kontrol ediliyor ne de `best_m` yeniden hesaplanıyor!** Sonuç olarak diske kaydedilen `configs/geometry_opt_r12_*.json` dosyaları bozulmuş ve `results/opt_layouts.md` / `README.md`'deki tablo değerleriyle çelişmektedir:

| Dosya | Raporlanan (`opt_layouts.md`) | Gerçek `evaluate()` (OL) | Gerçek `HR (64×48, FFT)` | Sapma |
|---|---|---|---|---|
| `geometry_pent10.json` | `13,4° / -10,3 dB / -8,4 dB` | `13,405° / -10,305 dB / -8,390 dB` | `12,792° / -10,033 dB / -8,365 dB` | Yok |
| **`geometry_opt_r12_w110.json`** | `10,9° / -9,5 dB / -8,7 dB` | **`11,498° / -8,867 dB / -8,261 dB`** | `10,941° / -8,647 dB / -8,058 dB` | `w≤11°` ihlali (+0,6°), yan lob **+0,6 dB kötü** |
| **`geometry_opt_r12_w120.json`** | `11,9° / -10,1 dB / -8,1 dB` | **`12,344° / -8,087 dB / -7,867 dB`** | `11,919° / -7,910 dB / -7,690 dB` | `w≤12°` ihlali (+0,4°), yan lob **+2,0 dB kötü!** |

#### 2.2 Bağımsız Global Arama: 20 cm Çerçevede (`R ≤ 10 cm, d ≥ 2 cm`) `pent10` Geçilebiliyor mu?
`experiments/optimize_layout.py`'nin kendi amaç fonksiyonu $J = \text{yan\_lob} + 0{,}5\max(0, \text{sızıntı}+8) + 3\max(0, w - 13{,}405)$ ile bağımsız global arama çalıştırıldı ([verify_c2_layout.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/verify_c2_layout.log)):

| Yöntem (`R ≤ 10 cm, d ≥ 2 cm`) | OL `w` (°) | OL `yan_lob` (dB) | OL `sızıntı` (dB) | OL $J$ | HR `w` (°) | HR `yan_lob` (dB) | HR `sızıntı` (dB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Referans `pent10`** | `13,405` | `-10,305` | `-8,390` | `-10,304` | `12,792` | `-10,033` | `-8,365` |
| **Bağımsız SA (32 başlangıç × 350)** | `13,671` | **`-11,646`** | **`-8,781`** | **`-10,847`** | `12,871` | **`-11,270`** | **`-8,919`** |
| **Kesin Pareto yerel arama (`w≤13,405`)** | **`13,388`** | **`-10,873`** | **`-8,527`** | **`-10,873`** | `12,860` | **`-10,377`** | **`-8,542`** |
| Polar DE (`maxiter=80`, `nfev=10692`) | `13,472` | `-10,369` | `-8,072` | `-10,168` | `12,861` | `-10,136` | `-7,955` |
| `pent10` pertürbasyon SA (19 başlangıç) | **`13,317`** | **`-10,477`** | `-8,008` | **`-10,477`** | **`12,743`** | `-10,015` | `-7,824` |

**Çarpıcı sonuç:** `README.md`'deki *"20 cm çerçevede beşgen + merkez r=10'u geçen yerleşim bulunamadı; yerel optimum"* iddiası **yanlışlandı / aşıldı**:
1. 32 başlangıçlı Simulated Annealing'de **4 ayrı başlangıç** `pent10`'un $J=-10{,}304$ skorunu geçti (`-10,847`, `-10,733`, `-10,374`, `-10,353`).
2. En iyi SA yerleşimi (`r_max = 10,00 cm`, `d_min = 8,37 cm`, koordinatlar cm: `[[9.90, -1.17], [1.86, 9.83], [1.14, -9.94], [-9.12, -4.11], [-1.75, 0.44], [-7.97, 6.03]]` — hafif asimetrik, merkezi `~1,8 cm` kayık bir beşgen+merkez), **hem orijinal `OL` hem yüksek çözünürlüklü `HR (64×48, gerçek FFT binleri)` ölçütünde** `pent10`'u en kötü yan lobda **1,24–1,34 dB**, ortalama yan lobda **1,02–1,07 dB** ve FOV dışı sızıntıda **0,39–0,55 dB** geçerken, hüzme genişliği `HR`'de yalnızca `+0,08°` (`12,87°` vs `12,79°`) fark etmektedir!
3. Dahası, kesin genişlik kısıtlı yerel aramada ([verify_c2_strict_pareto.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/verify_c2_strict_pareto.log)) `pent10`'u **OL'deki dört ölçütün tamamında birden kesin Pareto-baskın** biçimde geçen geçerli bir yerleşim bulundu (`r_max = 10,00 cm`, `d_min = 8,75 cm`, koordinatlar cm: `[[1.032, 0.773], [-0.020, 10.000], [-9.500, 3.122], [-5.209, -8.536], [7.543, -6.566], [9.160, 4.011]]`): `w = 13,388°` (`< 13,405°`), `yan_lob = -10,873 dB` (`+0,57 dB` iyi), `yan_lob_ort = -11,320 dB` (`+0,45 dB` iyi), `sızıntı = -8,527 dB` (`+0,14 dB` iyi); `HR`'de de yan lob/sızıntıda üstünlüğünü koruyor (`-10,377 dB` vs `-10,033 dB`).
4. **Pratik not:** `pent10` simetrik olduğu için yakın mesafede (`0,6 m`) paralaks yanlılığı üretmez ve mekanik üretimi çok kolaydır; pratik öneri olarak hâlâ makuldür ancak "20 cm'de geçilemediği / yerel optimum olduğu" iddiası doğru değildir.

---

### 3. C7 Bağımsız Doğrulaması (`experiments/front_back.py`)

#### 3.1 `front_back.py` Kod Denetimi ve Duvar Hatası ([repro_front_back.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/repro_front_back.log), [verify_c7_front_back.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/verify_c7_front_back.log))
- Orijinal `experiments/front_back.py` birebir tekrarlandı: `6 mik düzlemsel: 12/24 (0,0 dB)`, `6+1 (2/3/5 cm): 24/24 (1,5 / 1,7 / 1,3 dB)`.
- **Düzlemsel dizi "yazı-tura" değil tam eşitliktir:** $z_m=0$ iken `bf.A == bfb.A` bit-bazında özdeştir (`pf == pb`, marj kesin `0,00 dB`). `pb > pf` koşulu daima `False` döndüğü için düzlemsel dizi her kaynağı "önde" sınıflandırarak %50 (`12/24`) alır.
- **BUG (`experiments/front_back.py:49`):** `array_center=(3.0, 3.0, 1.2)` verilmiş ancak `room_dim` varsayılan `(6.0, 5.0, 3.0)` bırakılmıştır! Bu nedenle `2 m` mesafedeki ön kaynaklar `y = 5,0 m` duvarına **minimum `0,37 cm`, medyan `5,48 cm`** mesafede konumlanmış (arka kaynaklar `y=0` duvarına `~104 cm` uzaklıkta), ve tam eksen üstü `(az=0°, el=0°)` yönü **`ValueError: Kaynak oda dışında: [3. 5. 1.2]`** hatasıyla çökmektedir.

#### 3.2 Kapalı Form Teorik Üstünlük Türetmesi
$M=7$ mikrofonda (6 düzlemsel + 1 arka `(0, 0, -dz)`) diyagonal atıldığında toplam $7 \times 6 = 42$ çift vardır:
- **30 düzlemsel çift** ön ($\mathbf{u}$) ve ayna arka ($\mathbf{u}'$) yönlerinde özdeş faza sahiptir (ikisine de $+30$ katkı).
- **12 $z$-duyarlı çift** (7. mikrofon ile diğer 6'sı) doğru tarafta $+12$, yanlış tarafta $12\cdot \frac{1}{F}\sum_f \cos(4\pi f u_z d_z / c)$ katkı verir. Geniş bantta kosinüs ortalaması sıfıra yakınsadığında teorik asimptotik marj:
  $$\Delta_{\text{teorik}} = 10\log_{10}\!\left(\frac{30 + 12}{30}\right) = 10\log_{10}(1{,}4) = \mathbf{1{,}46\text{ dB}}$$
Tam frekans ortalamalı teorik tahminler (eksen üstü): `dz=2 cm → 1,45 dB`, `dz=3 cm → 1,67 dB`, `dz=5 cm → 1,43 dB`.

#### 3.3 Bağımsız Stres Testi (`8×8×3,5 m` oda, 60 deneme/koşul, [verify_c7_front_back.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/verify_c7_front_back.log))

| Koşul ($n=60$, 30 ön + 30 arka) | Tam 7-mik Doğruluk | Tam Marj med / p10 / min (dB) | Sadece 12 Çift Doğruluk | 12-Çift Marj med (dB) |
|---|---:|---:|---:|---:|
| 6 mik düzlemsel (`RT60=0,4 s`) | `30/60 (50,0%)` | `0,00 / 0,00 / 0,00` | — | — |
| 6+1 (`dz=2 cm`, temel) | **`60/60 (100%)`** | `+1,49 / +1,36 / +1,25` | `60/60 (100%)` | `+50,5` |
| 6+1 (`dz=3 cm`, temel) | **`60/60 (100%)`** | `+1,65 / +1,58 / +1,54` | `60/60 (100%)` | `+50,5` |
| 6+1 (`dz=5 cm`, temel) | **`60/60 (100%)`** | `+1,40 / +1,28 / +1,22` | `60/60 (100%)` | `+17,5` |
| Yankısız (`2 m, dz=3`) | `60/60 (100%)` | `+1,65 / +1,61 / +1,59` | `60/60 (100%)` | `+50,9` |
| Yakın `1,0 m` / Uzak `3,0 m` (`dz=3`) | `60/60` / `60/60` | `+1,51` / `+1,63` | `60/60` / `60/60` | `+50,3` / `+49,6` |
| Geniş açı (`az≤28°, el≤20°`, `dz=3`) | `60/60 (100%)` | `+1,62 / +1,48 / +1,39` | `60/60 (100%)` | `+50,4` |
| Yüksek yankı `RT60=0,8 s` / `1,0 s` (`dz=3`) | `60/60` / `60/60` | `+1,62` / `+1,62` | `60/60` / `60/60` | `+49,8` / `+49,6` |
| Düşük SNR `5 dB` / `0 dB` (`dz=3`) | `60/60` / `60/60` | `+1,65` / `+1,66` | `60/60` / `60/60` | `+50,4` / `+50,3` |
| Asimetrik oda (`6×5×3`, ctr `3, 2.5, 1.2`) | `60/60 (100%)` | `+1,58 / +1,33 / +1,23` | `60/60 (100%)` | `+48,9` |
| 7. mik $z$-montaj hatası `±2 mm` (`dz=3`) | `60/60 (100%)` | `+1,63 / +1,43 / +1,15` | `60/60 (100%)` | `+50,5` |
| **4. I2S hattı `+1` / `−1` örnek kayık (`dz=3`)** | `60/60` / `60/60` | `+1,38` / **`+0,70 (min +0,43)`** | `60/60` / `60/60` | `+49,7` / `+45,8` |
| `RT60=0,8 s + SNR=5 dB` (`dz=2` / `5 cm`) | `60/60` / `60/60` | `+1,58` / `+1,38` | `60/60` / `60/60` | `+49,7` / `+14,6` |

- **Önemli algoritmik iyileştirme:** Tam 7-mik haritasında marjın `~1,5 dB` ile dar kalmasının nedeni 30 düzlemsel çiftin sinyali seyreltmesidir. Yalnızca 7. mikrofonu içeren **12 çapraz çiftle** yapılan ön/arka kararında yanlış yarıküre gücü sıfırın altına düştüğünden kontrast `+14,6` ile `+50,9 dB` aralığına fırlar!
- **Donanım kısıtı:** `@hw-uno-q` (#9) bulgularına göre UNO Q'da 4. I2S hattı (`SAI2_SD_B`) header'larda doğrulanmamıştır ve `−1` örnek senkron hatası bile tam-harita marjını yarıya (`+0,70 dB`) indirir. Bu nedenle fiziksel tasarımda arka akustik yutucu/baffle (veya 6 mikrofonun 3'ünü fiziksel olarak öne/arkaya kademelendirmek — 7. kanal gerekmeden!) çok daha pratiktir.

---

### 4. Gerçek Donanım Tuzakları ve 6-Kanallı WAV Teşhis Kılavuzu

Ölçülen etkiler ([audit_math_and_sim.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/audit_math_and_sim.log), [hw_traps_extra.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/hw_traps_extra.log), referans kaynak `az=+18°, el=+10°`, `max=366,9`, `PMR=17,3`, `coh=0,998`, `ac1=+0,633`):

| Donanım Tuzağı | Harita / Konum Etkisi | 6-Kanallı WAV Üzerinde Somut Sinyal İşleme Teşhis Testi |
|---|---|---|
| **1. Kanal sırası hatası** (ör. I2S L/R takası `[1,0,3,2,5,4]` veya `+72°` kayma) | L/R takasında hata `34,9°`, `max` `366,9→133,5` ve `PMR` `17,3→7,5` çöker; `+72°` rotasyonda harita keskin kalır (`PMR=17,8`) ama yön `23,8°` kayar. | **Parmak tıklatma + GCC-PHAT TDOA matrisi testi:** (a) Her mikrofonun 1 cm önünde sırayla parmak tıklatıp hangi kanalın RMS tepe yaptığı `configs/geometry_pent10.json` indeksiyle (0=merkez, 1=üst, 2..5 saat yönü tersi) doğrulanır. (b) Bilinen `(0°, 0°)` ve `(+20°, 0°)` kaynaklarında 15 çiftin GCC-PHAT gecikmesi $\hat{\tau}_{mn}$ teorik $-(\mathbf{u}\cdot(\mathbf{p}_m-\mathbf{p}_n))/c$ ile karşılaştırılır; permütasyon uyuşmazlığı anında yakalanır. |
| **2. I2S bit hizalaması / MSB–LSB (endianness) tersliği** | 32-bit `byteswap` ve 24-bit 3-byte terslenmede harita tamamen dağılır (`max=28,5–42,6`, hata `14–37°`); kanal-arası koherans `0,998→0,22` ve gecikme-1 otokorelasyon `ac1=+0,633→-0,006` (beyaz gürültü gibi!) düşer. | **Zaman-uzayı otokorelasyon & spektral düzlük testi:** Normal ses/tıslamada `ac1 = corr(x[t], x[t+1]) > 0,3` ve kanallar arası ortalama koherans `coh > 0,6`'dır; endian/byte-swap hatasında `|ac1| < 0,05`, `coh < 0,3`, spektrum tüm 0–24 kHz'de düz beyaz gürültü görünür. Ayrıca 1 kHz temiz ton kaydında FFT'de saf tek tepe yerine tüm bant gürültü çıkar. |
| **3. 24-in-32 işaret genişletme hatası (unsigned okuma) ve 1-bit kayma** | **Tehlikeli tuzak!** Unsigned 24-bit hatasında (`q24 & 0xFFFFFF`) sıfır geçiş sıçramaları aynı gecikmelerle taşındığı için tek-kaynak PHAT açısı hâlâ `0,08°` doğru çıkabilir! 1-bit sola kaymada yüksek seste MSB sarmalanması (wrap-around) oluşur. | **Sıfır-geçiş sıçrama ve polarite testi:** WAV örneklerinde (a) `min >= 0` ve ortalama `~0,5` tam ölçekse kesin unsigned hatasıdır; (b) `mean(|diff(x)| > 0,5 * FS) > %1` ise işaret-genişletme veya MSB sarmalanması vardır (bizim simülasyonda **`%28,2`** sıçrama!). (c) 1-bit hizalama için 32-bit ham veride bit `[7:0]`'ın sıfır, bit `[31:8]`'in işaretli 24-bit olduğu (`(raw >> 8)` aritmetik kaydırma) ve 1 kHz sinüste THD < %1 olduğu doğrulanır. |
| **4. Tek kanal ters polarite (`-1×`)** | Hata `4,4°`, tepe `366,9→143,0` düşer (`coh=0,998` kalır!). | **GCC-PHAT tepe işareti testi:** Eksen üstü `(0°, 0°)` kaynakta tüm çiftlerin sıfır-gecikmeli çapraz korelasyon tepe değeri pozitif olmalıdır; negatif tepe veren kanal ters polaritelidir. |
| **5. DC ofset** (INMP441 dahili HPF kapalı / bias) | `DC/AC ≤ 100` iken `3–10 kHz` etkilenmez (`0,07°`), ancak `0,5–4 kHz`'de `DC/AC = 10⁴` hatayı `0,06°→0,77°` artırır; çok büyük DC'de (`10⁶`, `float32`) Hann yan lob sızıntısı `(0°, 0°)`'da sahte kaynak (`PMR=23,6`, hata `20,6°`) oluşturur! | **Kanal ortalaması ve yüksek-geçiren ön-filtre testi:** Her karede `|mean(x_m)| / std(x_m) > 1,0` ise alarm verilmeli; `csm()` öncesinde `frame = frame - frame.mean(axis=1, keepdims=True)` (veya 100 Hz 1. derece IIR HPF) uygulanmalıdır. |
| **6. Ayna görüntüsü ($x$ veya $y$ ekseni tersliği)** | `x` aynasında (arkadan bakarak saat yönü kablolama `[0,1,5,4,3,2]`) harita kusursuz görünür (`max=366,9`, `PMR=17,3`), elevasyon doğru (`+10,03°`) ama azimut **tam ters işaretli** (`-17,94°`, hata `35,4°`) çıkar! | **4-çeyrek el/hoparlör kalibrasyon testi:** Kameraya bakarken sağ-üst (`+az, +el`) ve sol-alt (`-az, -el`) konumlarında ses çıkarılır; leke sağ-üst yerine sol-üstte çıkıyorsa $x$ (kablolama sırası), sağ-altta çıkıyorsa $y$ (kamera/dizi dikey yönü) terstir. |

---

## Kaynaklar

- **İncelenen depo dosyaları (salt okunur):**
  - [acam/beamformer.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/acam/beamformer.py), [acam/sim.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/acam/sim.py), [acam/geometry.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/acam/geometry.py)
  - [experiments/optimize_layout.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/experiments/optimize_layout.py), [experiments/front_back.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/experiments/front_back.py)
  - [configs/geometry_pent10.json](file:///home/sierra/Desktop/Codes/Robotistan/dsp/configs/geometry_pent10.json), [configs/geometry_opt_r12_w110.json](file:///home/sierra/Desktop/Codes/Robotistan/dsp/configs/geometry_opt_r12_w110.json), [configs/geometry_opt_r12_w120.json](file:///home/sierra/Desktop/Codes/Robotistan/dsp/configs/geometry_opt_r12_w120.json)
  - [results/opt_layouts.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/results/opt_layouts.md), [results/front_back.txt](file:///home/sierra/Desktop/Codes/Robotistan/dsp/results/front_back.txt), [README.md](file:///home/sierra/Desktop/Codes/Robotistan/dsp/README.md)
- **Üretilen deney betikleri, testler, yamalar ve loglar:**
  - [audit_math_and_sim.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/audit_math_and_sim.py) → [audit_math_and_sim.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/audit_math_and_sim.log), [hw_traps_extra.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/hw_traps_extra.log)
  - [verify_c2_layout.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/verify_c2_layout.py) → [verify_c2_layout.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/verify_c2_layout.log)
  - [verify_c7_front_back.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/verify_c7_front_back.py) → [verify_c7_front_back.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/verify_c7_front_back.log), [repro_front_back.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/repro_front_back.log)
  - [test_dsp_audit.py](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/test_dsp_audit.py) → [pytest_dsp_audit.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/pytest_dsp_audit.log)
  - [dsp-audit-fixes.diff](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/patches/dsp-audit-fixes.diff) → [patch_test.log](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/dsp-audit/logs/patch_test.log)
- **Sürü çapraz referansları:** `@hw-uno-q` pano #7 ve #9 (INMP441 24-in-32 I2S, 4. SAI hattı eksikliği).

---

## İddia Hükümleri ve Güven

| İddia | Hüküm | Güven | Gerekçe Özeti |
|---|---|---|---|
| **C1** (`acam/` matematik & kod doğruluğu) | **`KISMEN`** | **Yüksek** | Çekirdek işaret kuralları, yakın/uzak alan steering, kapalı form PSF ($\le 1{,}4\times 10^{-7}$ bağıl hata), pinhole yön eşlemesi ve 3–10 kHz kesirli gecikme doğru. Ancak: (a) CSM-PHAT kısmi bantlı kaynaklarda boş binleri şişirip hatayı 3,7× büyütüyor ve iki kaynakta PSD özelliğini bozuyor, (b) `peak()` `W=1`/`H=1`'de `NaN` ve sıfır haritada sessiz `(0,0)` üretiyor, (c) `csm()` DC çıkarmıyor ve son 192 örneği atıyor, (d) `optimize_layout.py` ve `front_back.py`'de somut bug'lar var. |
| **C2** (20 cm çerçevede `pent10` geçilemedi, `−10,3 dB / 13,4°`) | **`KISMEN`** | **Yüksek** | `pent10`'un `13,405° / -10,305 dB / -8,390 dB` değerleri tam doğrulandı. Ancak *"20 cm'de onu geçen 6'lı yerleşim bulunamadı / yerel optimum"* iddiası **yanlışlandı**: bağımsız SA 4 başlangıçta `pent10`'u geçti ve en iyi yerleşim (merkezi ~1,8 cm kayık hafif asimetrik beşgen) hem `OL` hem `HR (64×48, FFT)` ölçütünde **+1,24–1,34 dB daha iyi yan lob** ve **+0,39–0,55 dB daha iyi sızıntı** verdi. Ayrıca `optimize_layout.py:123–124` bug'ı yüzünden `geometry_opt_r12_*.json` dosyaları bozuk. |
| **C7** (Düzlemsel ayna + 7. arka mik `24/24`, `~1,5 dB`) | **`DOGRULANDI`** | **Yüksek** | Kapalı form analiz ($10\log_{10}(42/30)=1{,}46\text{ dB}$) ve 17 stres koşulunda 1020 bağımsız oda simülasyonu (`RT60=1,0 s`, `SNR=0 dB`, `1–3 m`, `±28°/±20°`, `±2 mm` z-hatası dahil tümünde **60/60 = %100**, medyan `+1,38..+1,66 dB`) iddiayı doğruladı. Not: `front_back.py:49`'daki oda duvarı bug'ı düzeltilmeli; donanım kısıtı (#9) nedeniyle sahada arka sünger/baffle veya 3D kademeli 6-mikrofon daha pratiktir. |

---

## Öneri

1. **Hemen uygulanması önerilen yama ([dsp-audit-fixes.diff](file:///home/sierra/Desktop/Codes/Robotistan/dsp/research/patches/dsp-audit-fixes.diff)):**
   - `experiments/optimize_layout.py:123–125`: Merkezleme yalnızca kısıtları koruyorsa yapılmalı ve `best_m = evaluate(best_pos)` daima yeniden hesaplanmalıdır; ardından `configs/geometry_opt_r12_*.json` yeniden üretilmelidir.
   - `experiments/front_back.py:49`: `room_dim=(6.0, 6.0, 3.0)` eklenerek ön kaynakların duvara yapışma / `ValueError` hatası giderilmelidir.
   - `acam/beamformer.py:124–131`: `peak()` içinde `den = (a-b)+(cc-b)`, `[-0.5, 0.5]` kırpma ve `W>1`/`H>1` koruması eklenmelidir.
2. **Sinyal işleme iyileştirmeleri:**
   - Gerçek donanım kaydına geçerken `csm()` başına kanal-bazlı ortalama çıkarma (`frame -= frame.mean(axis=1, keepdims=True)`) ve tamamen sessiz/düşük enerjili kareler için tepe güven/geçerlilik eşiği (`heatmap.max() > thr`) ekleyin.
   - Kısmi bantlı/dar-bantlı kaçak veya çoklu kaynak senaryolarında CSM-PHAT yerine **STFT-PHAT** (veya SNR-ağırlıklı / eşikli PHAT) seçeneği eklenmesi ciddi doğruluk artışı sağlar (`1,78° → 0,48°` @ 4–5 kHz kaynak; yankılı odada `0,77° → 0,63°`).
   - 7. arka mikrofon kullanılacaksa (ör. TDM/PDM ile), ön/arka kararını 30 düzlemsel çiftle seyreltmek yerine yalnızca 7. mikrofonu içeren **12 çapraz çiftle** vermek kontrastı `~1,5 dB`'den `>14 dB`'ye çıkarır.
3. **İlk gerçek 6-kanallı WAV kaydında zorunlu kabul testi:** Yukarıdaki Bölüm 4 tablosundaki (i) tek-mikrofon parmak tıklatma kanal sırası testi, (ii) `ac1 > 0,3` & `mean(|diff(x)| > 0,5) < %1` & `|mean|/std < 1` format/işaret/DC testi, (iii) eksen üstü GCC-PHAT polarite testi ve (iv) sağ-üst / sol-alt 4-çeyrek ayna testi otomatik bir doğrulama betiği olarak çalıştırılmalıdır.
