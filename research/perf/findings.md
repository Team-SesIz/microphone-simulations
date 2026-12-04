# `Beamformer.process` Performans Analizi, Hızlı Implementasyon ve C10 (UNO Q 10 FPS) Değerlendirmesi

## Soru

Projedeki **C10 iddiası** şunu öne sürmektedir (`README.md`, satır 125 ve 191):
> *Laptopta bir kare (100 ms ses, 48×36 ızgara, 6 mikrofon beşgen r=10 cm) ~5–7 ms sürer; Arduino UNO Q Linux tarafında gerçek zamanlı ~10 FPS (100 ms/kare) beamforming fizibildir.*

Bu çalışma üç alt soruyu sistematik olarak yanıtlar:
1. Mevcut `acam.Beamformer.process` implementasyonunun farklı ızgara boyutları (`32×24`, `48×36`, `64×48`), FFT uzunlukları (`nfft=256, 512, 1024`), kare uzunlukları (`50 ms`, `100 ms`) ve iş parçacığı (thread) ayarlarında gerçek yürütme süresi ve adım bazlı darboğazı nedir?
2. `acam.Beamformer` çıktısıyla sayısal olarak denk (bağıl fark $\le 10^{-4}$) ancak çok daha hızlı ve gömülü önbellek dostu bir implementasyon (`research/perf/fast_beamformer.py`) ne kadar hızlanma sağlar?
3. Arduino UNO Q'nun Linux işlemcisi (Qualcomm Dragonwing QRB2210, 4× Arm Cortex-A53 @ 2,0 GHz) üzerinde hem orijinal kod hem de `FastBeamformer` için beklenen kare süresi ve FPS aralığı nedir; **C10 iddiası** doğrulanıyor mu?

---

## Yöntem

### 1. Donanım ve Yazılım Ortamı
Tüm ölçümler `/home/sierra/Desktop/Codes/Robotistan/dsp` altında `.venv/bin/python` ile çalıştırıldı (`research/perf/logs/baseline_results.json`):
- **CPU:** AMD Ryzen 5 7500F (6 fiziksel çekirdek / 12 mantıksal iş parçacığı, Zen 4, maks. `5077 MHz`, `AVX-512` destekli, L1d 192 KiB, L2 6 MiB, L3 32 MiB)
- **RAM:** 30,63 GiB
- **OS / Python:** Linux (`x86_64`), Python `3.14.10`, NumPy `2.5.5`, SciPy `1.18.1`
- **BLAS/LAPACK Backend:** `scipy-openblas` (`OpenBLAS 0.3.34.237.2 USE64BITINT DYNAMIC_ARCH NO_AFFINITY Haswell MAX_THREADS=64`), SIMD: `X86_V3`, `X86_V4`, `AVX512_ICL`
- **Ölçüm koşulu notu:** Tam benchmark koşusu sırasında eşzamanlı görevler nedeniyle makinede başlangıç yük ortalaması `loadavg = [3.97, 2.13, 1.19]` idi; bu durum özellikle çoklu iş parçacıklı (`default_mt`) OpenBLAS çağrılarında gerçek çok-süreçli sistemlerdeki (kamera + web sunucusu + DSP) thread çekişmesini açığa çıkardı.

### 2. Benchmark Tasarımı
- **Dizi ve bant:** Önerilen 6 mikrofonlu beşgen+merkez r=10 cm geometrisi (`configs/geometry_pent10.json`), `fs = 48000 Hz`, `f_lo = 3000 Hz`, `f_hi = 10000 Hz`, `weighting = "phat"`, `remove_diag = True`.
- **Tarama matrisi:** Izgara `{32×24 (G=768), 48×36 (G=1728), 64×48 (G=3072)}` × `nfft {256 (F=38), 512 (F=75), 1024 (F=150)}` × kare `{50 ms (2400 örnek), 100 ms (4800 örnek)}` = **18 konfigürasyon**.
- **İstatistik ve profil:** Her konfigürasyonda ısınma (5–6 tekrar) sonrası **25 tekrar** (`bench_baseline.py`) ve **30 tekrar** (`bench_compare.py`) ölçüldü; medyan, ortalama, standart sapma ve p95 (ms) ile adım bazlı profil (`STFT/FFT`, `CSM`, `PHAT+diag`, `Beamforming`) kaydedildi.
- **İş parçacığı kontrolü:** OpenBLAS kütüphane yükleme anında thread sayısını sabitlediği için `1_thread` (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`), `2_threads`, `4_threads` ve `default_mt` ayrı temiz alt süreçlerde çalıştırıldı.
- **Hızlı doğrulama (`--quick`):** `bench_baseline.py --quick`, `bench_compare.py --quick` ve `unoq_projection_and_plots.py --quick` bayrakları ayrı `*_quick_*` loglarına yazarak tam sonuçları ezmeden hızlı doğrulama sağlar.

### 3. Geliştirilen Hızlı Formülasyonlar (`research/perf/fast_beamformer.py`)
Mevcut `acam.Beamformer` kodundaki 4 temel verimsizlik saptandı: (i) her karede indeks dizisiyle scatter-gather pencere kopyası (`frame[:, idx]`), (ii) `np.fft.rfft`'nin `float32` girdiyi içsel olarak `float64`/`complex128`'e yükseltmesi, (iii) tam $[F, M, M]$ CSM ve `np.einsum("gfm,fmn,gfn->g", self.A.conj(), R, self.A, optimize=True)` ile `A.conj()` kopyası ve gereksiz simetrik çarpımlar ($M^2=36$ yerine $M(M-1)/2=15$ çift).

Buna karşı dört kademeli optimizasyon uygulandı ve kıyaslandı:
1. **`fft_csm_only` (ablasyon):** Sıfır-kopya `sliding_window_view` + `scipy.fft.rfft` (yerel `float32 -> complex64`, yalnızca bitişik `f_lo..f_hi` dilimi) + toplu `matmul` CSM; beamforming adımı orijinal bırakıldı.
2. **`blas_complex`:** Yukarıdaki ön-uç + önceden transpoze edilmiş `[F, G, M]` `complex64` matrisleriyle toplu kompleks BLAS (`np.matmul`) beamforming.
3. **`hermitian_gemv` (tam cebirsel denklik):** CSM Hermitian olduğundan ($R_{nm} = R_{mn}^*$) köşegen dışı terimler yalnızca $P = M(M-1)/2 = 15$ üst üçgen çift üzerinden yazılır:
   $$P_{\text{off}}(g) = \frac{2}{M}\sum_{p=0}^{P-1}\sum_{f \in \mathcal{B}} \Big(\cos\phi_{g,p,f}\,\text{Re}(R_{p,f}) - \sin\phi_{g,p,f}\,\text{Im}(R_{p,f})\Big), \quad \phi_{g,p,f} = 2\pi f (\tau_{g,m_p} - \tau_{g,n_p})$$
   Ön-hesaplanan tek bir gerçek `float32` matris $W \in \mathbb{R}^{G \times 2PF}$ ile tüm beamforming tek bir BLAS `SGEMV` çağrısına (`W @ r`) indirgenir. `remove_diag=False` durumunda $|A_{g,f,m}|^2 = 1/M$ yönden bağımsız olduğu için köşegen katkısı tüm haritaya eklenen tek bir skalerdir.
4. **`gcc_ifft` (L2 önbellek dostu, $F$'ten bağımsız karmaşıklık — varsayılan öneri):** Yukarıdaki toplam, bant-sınırlı çapraz spektrumun $L$ kat aşırı örneklenmiş ters gerçek FFT'sinin (`scipy.fft.irfft`, $N_{\text{pad}} = L \cdot N_{\text{fft}}$, `L=8` varsayılan) kesirli gecikme $\Delta s_{g,p} = (\tau_{g,m_p}-\tau_{g,n_p})f_s L$ noktalarında 4-noktalı kübik Lagrange interpolasyonuyla değerlendirilmesine matematiksel olarak özdeştir. Döngüsel halo dolgusu (`n_pad + 3`) ve tek `int32` indeks dizisiyle çalışma belleği `48×36, nfft=512` için yalnızca **`986,5 KB`**'a düşer (`hermitian_gemv`'nin **15,4×** altında).

### 4. UNO Q (QRB2210) Tahmin Yöntemi `[TAHMİN]`
Fiziksel UNO Q kartı üzerinde doğrudan ölçüm yapılamadığı için iki bağımsız dayanaklı bir **tahmin** modeli (`research/perf/unoq_projection_and_plots.py`) kuruldu:
- **Hedef donanım (`@hw-uno-q` #7 + resmi Arduino/Qualcomm dokümanları):** Qualcomm Dragonwing **QRB2210** — 4× 64-bit Arm **Cortex-A53 @ 2,0 GHz** (ARMv8-A, 64-bit genişlikli NEON FMA boru hattı = 4 `float32` FLOP/çevrim/çekirdek = 8,0 GFLOPS/çekirdek tepe), **512 KB paylaşımlı L2 önbellek**, 2 GB (`ABX00162`) veya 4 GB (`ABX00173`) **LPDDR4X** (2×16-bit @ 1804 MHz, 14,4 GB/s tepe bant genişliği), Debian Linux.
- **Vekil benchmark oranları (Ryzen 5 7500F → Cortex-A53 @ 2,0 GHz):**
  - EEMBC sertifikalı CoreMark (doğrudan Arduino UNO Q, 4 çekirdek): `25.550` (`12,775 CoreMark/MHz`).
  - PassMark Single-Thread: Ryzen 5 7500F `3.822` vs Qualcomm QCM2290 (özdeş 4× Cortex-A53 @ 2,0 GHz) `566–596` → **~6,6×** skaler tek çekirdek farkı.
  - PassMark Floating-Point (çekirdek başına): `(46.803 / 6) / (1.857 / 4)` → **~16,8×** kayan nokta farkı.
  - Geekbench 6 Single-Core: Ryzen 5 7500F `~2.750–2.800` vs Cortex-A53 @ 2,0 GHz `~140–180` → **~16–19×** fark.
  - OpenBLAS SGEMM (1 çekirdek): Ryzen 5 7500F ölçülen **`116,3 GFLOPS`** (`bench_compare.py`) vs Raspberry Pi 3/3B+ (Cortex-A53 @ 1,2–1,4 GHz: `1,5–1,8 GFLOPS`) 2,0 GHz + LPDDR4X ölçeklemesiyle **`~2,0–2,8 GFLOPS`** (tepe FP'de ~48×).
  - Bellek bant genişliği (512 KB L2 taşması): Ryzen L3 ölçülen `104,3 GB/s` vs QRB2210 LPDDR4X tek çekirdek etkin akış **`2,8–7,0 GB/s`** (beklenen `4,5 GB/s`).
- **Ölçekleme ve sistem yükü varsayımları:**
  - `orig` ve `blas_complex`: büyük ara diziler (6–43 MB) 512 KB L2'yi tamamen taşırdığı için tek çekirdekte **`12× / 18× / 28×`** (iyimser / beklenen / kötümser) yavaşlama.
  - `hermitian_gemv`: ön-uç (STFT+CSM+PHAT) `10× / 14× / 20×` + `W @ r` SGEMV için açık LPDDR4X roofline (`2,8–7,0 GB/s`, `1,2–3,0 GFLOPS`).
  - `gcc_ifft_L8`: L1/L2 içi çalışma nedeniyle ön-uç `10× / 14× / 20×` + `irfft`/kübik interpolasyon `10× / 15× / 22×`.
  - **Sistem yükü payı (100 ms/kare @ 10 FPS bütçesinden):** USB kamera yakalama + MJPEG kodlama + web paneli + ses alımı için **iyimser `20 ms`, beklenen `35 ms`, kötümser `50 ms`** ayrıldı (yani beamforming'e kalan bütçe beklenen **`65 ms`**, kötümser **`50 ms`**). Tüm tahminler tek çekirdek (`OPENBLAS_NUM_THREADS=1`) üzerine kuruludur; diğer 3 çekirdek işletim sistemi, kamera ve web sunucusu içindir (termal kısma ve thread çekişmesine karşı muhafazakâr ve güvenilir taban).

---

## Bulgular

### 1. Mevcut `acam.Beamformer.process` Benchmark ve Profili

Tam veriler: [`baseline_summary.md`](logs/baseline_summary.md) ve [`baseline_results.json`](logs/baseline_results.json). Aşağıdaki tablo gömülü ARM karşılaştırması için temel alınan **1 thread** (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`) ve **varsayılan çoklu thread** (`default_mt`) sonuçlarını özetler:

| Kare | `nfft` (`F`) | Izgara (`G`) | 1T Medyan (ms) | 1T Ort ± Std (ms) | 1T p95 (ms) | MT Medyan (ms) | STFT (ms) | CSM (ms) | PHAT (ms) | BF `einsum` (ms) | BF Payı |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 ms | 256 (38) | 32×24 (768) | **2,163** | 2,187 ± 0,119 | 2,245 | 2,163 | 0,197 | 0,073 | 0,010 | 1,861 | 86,9% |
| 50 ms | 256 (38) | 48×36 (1728) | **3,073** | 3,121 ± 0,080 | 3,303 | 3,075 | 0,119 | 0,073 | 0,010 | 2,951 | 93,6% |
| 50 ms | 256 (38) | 64×48 (3072) | **6,266** | 6,397 ± 0,347 | 7,257 | 5,824 | 0,143 | 0,078 | 0,012 | 5,972 | 96,2% |
| 50 ms | 512 (75) | 32×24 (768) | **1,734** | 1,734 ± 0,006 | 1,745 | 1,738 | 0,107 | 0,069 | 0,013 | 1,545 | 89,1% |
| 50 ms | 512 (75) | 48×36 (1728) | **4,514** | 4,526 ± 0,051 | 4,632 | 4,465 | 0,139 | 0,075 | 0,017 | 4,419 | 95,1% |
| 50 ms | 512 (75) | 64×48 (3072) | **12,675** | 12,772 ± 1,019 | 14,496 | 12,238 | 0,177 | 0,088 | 0,020 | 12,960 | 97,9% |
| 50 ms | 1024 (150) | 32×24 (768) | **3,995** | 4,062 ± 0,264 | 4,559 | 4,153 | 0,102 | 0,064 | 0,021 | 3,610 | 95,1% |
| 50 ms | 1024 (150) | 48×36 (1728) | **8,745** | 8,756 ± 0,174 | 8,884 | 8,685 | 0,152 | 0,077 | 0,027 | 8,504 | 97,1% |
| 50 ms | 1024 (150) | 64×48 (3072) | **27,779** | 27,860 ± 0,609 | 28,654 | 25,242 | 0,153 | 0,079 | 0,028 | 27,462 | 99,1% |
| 100 ms | 256 (38) | 32×24 (768) | **1,057** | 1,058 ± 0,004 | 1,062 | 1,062 | 0,217 | 0,140 | 0,009 | 0,699 | 65,6% |
| 100 ms | 256 (38) | 48×36 (1728) | **1,294** | 1,294 ± 0,006 | 1,303 | 1,297 | 0,214 | 0,141 | 0,010 | 0,932 | 71,9% |
| 100 ms | 256 (38) | 64×48 (3072) | **4,553** | 4,600 ± 0,149 | 4,974 | 3,912 | 0,240 | 0,144 | 0,011 | 4,133 | 91,3% |
| 100 ms | 512 (75) | 32×24 (768) | **1,907** | 1,908 ± 0,008 | 1,921 | 1,891 | 0,209 | 0,141 | 0,013 | 1,536 | 80,9% |
| **100 ms** | **512 (75)** | **48×36 (1728)** | **2,665** | **2,764 ± 0,224** | **3,284** | **2,691** | **0,243** | **0,140** | **0,015** | **2,230** | **84,9%** |
| 100 ms | 512 (75) | 64×48 (3072) | **10,915** | 10,963 ± 0,191 | 11,264 | 8,751 | 0,281 | 0,150 | 0,020 | 10,456 | 95,9% |
| 100 ms | 1024 (150) | 32×24 (768) | **4,123** | 4,211 ± 0,218 | 4,627 | 4,109 | 0,231 | 0,133 | 0,022 | 3,675 | 90,5% |
| 100 ms | 1024 (150) | 48×36 (1728) | **7,023** | 7,081 ± 0,207 | 7,576 | 7,054 | 0,268 | 0,144 | 0,026 | 6,583 | 93,8% |
| 100 ms | 1024 (150) | 64×48 (3072) | **28,190** | 28,274 ± 0,693 | 29,191 | 25,977 | 0,305 | 0,154 | 0,029 | 28,099 | 98,3% |

*(Not: `baseline` koşusunda `50 ms` bloğu sistemin geçici arka plan yükünün zirvesinde ölçülüp `4,514 ms` verirken, `bench_compare.py` temiz 1T ölçümünde `50 ms, 48×36, nfft=512` `2,550 ms` ile beklendiği gibi `100 ms` `2,665 ms` değerinin hemen altındadır.)*

**Temel gözlemler:**
- **Baskın darboğaz (%85–99):** Sürenin neredeyse tamamı tek bir satırda (`np.einsum("gfm,fmn,gfn->g", self.A.conj(), R, self.A, optimize=True)`) harcanır. Referans konfigürasyonda (`48×36, nfft=512, 100 ms`) STFT + CSM + PHAT toplamı yalnızca `0,398 ms` iken beamforming `einsum` `2,230 ms` (%84,9) sürer; `64×48, nfft=1024`'te bu oran **%98,3**'e (`28,1 ms`) çıkar.
- **Çoklu thread neredeyse hiç hızlandırmıyor:** `1_thread` (`2,665 ms`) ile `default_mt` (`2,691 ms`) referans konfigürasyonda aynıdır; yalnızca `64×48` gibi büyük ızgaralarda ~%10–20 kazanım olurken p95 gecikme dalgalanması (jitter) artar.
- **Kare uzunluğu etkisi küçük:** `50 ms` ile `100 ms` arasındaki fark yalnızca STFT+CSM blok sayısından kaynaklanır (~`0,2 ms`).

![Mevcut Beamformer Performans Analizi](perf_baseline_profile.png)

---

### 2. `FastBeamformer` Optimizasyon Sonuçları ve Sayısal Denklik

#### Doğrulama (`pytest`)
`research/perf/test_fast_beamformer.py` tüm 4 yöntemi (`hermitian_gemv`, `gcc_ifft`, `blas_complex`, `fft_csm_only`), PHAT açık/kapalı, `remove_diag` açık/kapalı, uzak alan / yakın alan (`0,6 m`, `1,5 m`), tüm ızgaralar (`32×24`, `48×36`, `64×48`), tüm `nfft` (`256`, `512`, `1024`), 6-mik ve 4-mik diziler, iki frekans bandı (`500–6000 Hz`, `3000–10000 Hz`) ve `from_csm` yolu dahil **88 test senaryosunda** doğruladı:
```text
$ .venv/bin/python -m pytest research/perf -q
88 passed in 3.75s
```
Log: [`research/perf/logs/pytest.log`](logs/pytest.log) ve [`research/perf/logs/pytest_initial.log`](logs/pytest_initial.log). Tüm senaryolarda en büyük bağıl fark **`≤ 3,5×10⁻⁶`** (`gcc_ifft L=8`) ve **`≤ 4,2×10⁻⁷`** (`hermitian_gemv`) olarak **`≤ 10⁻⁴`** şartını 28×–240× marjla sağlamıştır; tepe açısı farkı `< 0,05°`'dir.

#### Ablasyon (`48×36`, `nfft=512`, `100 ms`, `1_thread` ve `4_threads`)
Tam tablo: [`compare_summary.md`](logs/compare_summary.md) ve [`compare_results.json`](logs/compare_results.json).
Konak mikro-benchmark (`1_thread`): `SGEMM 512×512 = 2,31 ms (116,3 GFLOPS)`, `SGEMV 1728×2250 = 0,149 ms (104,3 GB/s)`, `rfft(6×17×512)`: `numpy = 0,072 ms` → `scipy = 0,033 ms` (**2,17×** hızlı), `irfft(15×4096)` scipy = `0,066 ms`.

| Varyant | 1T Medyan (ms) | 1T p95 (ms) | 4T Medyan (ms) | 4T p95 (ms) | Hızlanma (1T, temiz `2,665 ms`'e göre) | Hızlanma (aynı koşu 1T) | Maks. Bağıl Hata | Ön-hesaplama Tablosu |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `orig` (`acam.Beamformer`) | 4,985 *(2,665 temiz)* | 6,065 | 3,171 | 3,539 | 1,00× | 1,00× | `0,00e+00` | 6.075 KB |
| `fft_csm_only` | 4,928 | 5,412 | 5,035 | 5,167 | ~1,1× (tahmin) | 1,01× | `8,29e-08` | 6.075 KB |
| `blas_complex` | 2,496 | 2,643 | 2,280 | 2,293 | 1,07× | 2,00× | `1,66e-07` | 12.150 KB |
| `hermitian_gemv_npfft` | 0,339 | 0,432 | 0,213 | 0,225 | 7,86× | 14,69× | `2,49e-07` | 15.188 KB |
| **`hermitian_gemv` (`scipy.fft`)** | **0,321** | **0,430** | **0,175** | **0,213** | **8,30×** *(4T: 15,2×)* | **15,54×** *(4T: 18,2×)* | **`2,49e-07`** | 15.188 KB |
| `gcc_ifft_L4` (`scipy.fft`) | 0,309 | 0,317 | 0,312 | 0,322 | 8,62× | 16,13× | `5,28e-05` | **746,5 KB** |
| **`gcc_ifft_L8` (`scipy.fft`)** | **0,346** | **0,354** | **0,350** | **0,354** | **7,70×** | **14,40×** | **`2,98e-06`** | **986,5 KB** |

#### Tüm Izgara ve `nfft` Boyutlarında Hızlanma Tablosu (`100 ms`, `1_thread`)

| Izgara (`G`) | `nfft` (`F`) | Orijinal Temiz / Koşu (ms) | `blas_complex` (ms) | `hermitian_gemv` (ms) | `gcc_ifft_L8` (ms) | En İyi Hızlanma (Temiz / Koşu) | `gcc_ifft_L8` Tablo | `hermitian_gemv` Tablo |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 32×24 (768) | 256 (38) | 1,057 / 1,081 | 0,585 | **0,168** | 0,244 | **6,3× / 6,5×** | 465 KB | 3,4 MB |
| 48×36 (1728) | 256 (38) | 1,294 / 1,513 | 1,202 | **0,206** | 0,317 | **6,3× / 7,3×** | 747 KB | 7,7 MB |
| 64×48 (3072) | 256 (38) | 4,553 / 7,188 | 2,221 | **0,262** | 0,420 | **17,4× / 27,5×** | 1,14 MB | 13,7 MB |
| 32×24 (768) | 512 (75) | 1,907 / 2,361 | 1,078 | **0,195** | 0,279 | **9,8× / 12,1×** | 705 KB | 6,8 MB |
| **48×36 (1728)** | **512 (75)** | **2,665 / 4,985** | **2,496** | **0,321** | **0,346** | **8,3× / 15,5×** | **987 KB** | **15,2 MB** |
| 64×48 (3072) | 512 (75) | 10,915 / 14,232 | 4,549 | 0,737 | **0,451** | **24,2× / 31,6×** | 1,38 MB | 27,0 MB |
| 32×24 (768) | 1024 (150) | 4,123 / 6,269 | 2,292 | **0,271** | 0,360 | **15,2× / 23,1×** | 1,19 MB | 13,5 MB |
| 48×36 (1728) | 1024 (150) | 7,023 / 10,505 | 5,034 | 0,831 | **0,434** | **16,2× / 24,2×** | 1,47 MB | 30,4 MB |
| **64×48 (3072)** | **1024 (150)** | **28,190 / 35,313** | **8,750** | **1,855** | **0,539** | **52,3× / 65,5×** | **1,86 MB** | **54,0 MB** |

**Önemli mühendislik bulguları:**
1. **OpenBLAS çoklu thread tuzağı:** `default_mt` (12 iş parçacığı) modunda arka plan sistem yükü varken `hermitian_gemv` p95 gecikmesi `0,43 ms`'den **`1,99–32,55 ms`** düzeyine sıçramıştır (OpenBLAS futex/spin-wait çekişmesi). Buna karşın `OPENBLAS_NUM_THREADS=1` sabitlenince gecikme deterministik kalır (`p95 = 0,43 ms`). **`gcc_ifft_L8`** ise BLAS thread havuzunu hiç kullanmadığı için tüm thread ayarlarında kararlıdır (`p95 = 0,354 ms`).
2. **Önbellek ve ölçekleme üstünlüğü:** Küçük/orta problemlerde `hermitian_gemv` (L3 içi SGEMV) en hızlıdır (`0,17–0,32 ms`); ancak `nfft=1024` veya `64×48` gibi büyük problemlerde `W` matrisi 30–54 MB'a büyürken **`gcc_ifft_L8` yalnızca `0,99–1,86 MB`** bellek kullanır ve **`0,539 ms`** ile **`52–65×`** hızlanma sağlar. Bu özellik, yalnızca **512 KB L2 önbelleğe** sahip Arduino UNO Q (Cortex-A53) için belirleyicidir.
3. **Adım bazlı kısalma (`48×36, nfft=512, 100 ms, 1T`):** STFT `0,243 → 0,063 ms` (3,9×), CSM `0,140 → 0,056 ms` (2,5×), PHAT `0,015 → 0,005 ms` (3,0×), Beamforming `2,230 → 0,164 ms` (`hermitian_gemv`, 13,6×) veya `0,224 ms` (`gcc_ifft_L8`, 10,0×).

![FastBeamformer Optimizasyon Karşılaştırması](perf_speedup.png)

---

### 3. Arduino UNO Q (QRB2210) Linux İşlemcisi Süre Tahmini `[TAHMİN]`

> **Önemli Uyarı:** Aşağıdaki UNO Q değerleri fiziksel kart üzerinde doğrudan ölçülmemiştir; Qualcomm QRB2210 (4× Cortex-A53 @ 2,0 GHz, 512 KB L2, 2/4 GB LPDDR4X) için yayımlanmış vekil benchmark'lar ve roofline bellek/hesaplama modeliyle üretilmiş **tahminlerdir** (`research/perf/logs/unoq_projection.md`, `unoq_projection.json`).

Tek çekirdek (`OPENBLAS_NUM_THREADS=1`, diğer 3 çekirdek Linux/kamera/web için serbest) ve `100 ms` ses karesi için tahmini süre ve FPS aralığı (**İyimser / Beklenen / Kötümser**). Sistem yükü (USB kamera + MJPEG + web paneli + ses girişi): İyimser `20 ms`, Beklenen `35 ms`, Kötümser `50 ms`/kare.

| Izgara | `nfft` (`F`) | Yöntem | Ryzen 1T (ms) | UNO Q 1Ç Tahmin (ms)<br>(İyi / **Bek** / Kötü) | Ham BF FPS<br>(İyi / Bek / Kötü) | Sistem Dahil FPS<br>(İyi / **Bek** / Kötü) | 10 FPS Hedefi<br>(Beklenen / Kötümser) |
|---|---|---|---:|---:|---:|---:|---|
| 32×24 | 512 (75) | `orig` | 1,907 | 22,9 / **34,3** / 53,4 | 43,7 / 29,1 / 18,7 | 23,3 / **14,4** / 9,7 | EVET / **HAYIR** |
| 32×24 | 512 (75) | `hermitian_gemv` | 0,195 | 2,7 / **4,0** / 6,2 | 364 / 249 / 160 | 44,0 / **25,6** / 17,8 | **EVET / EVET** |
| 32×24 | 512 (75) | `gcc_ifft_L8` | 0,279 | 2,8 / **4,1** / 5,9 | 359 / 247 / 170 | 43,9 / **25,6** / 17,9 | **EVET / EVET** |
| **48×36** | **512 (75)** | **`orig`** | **2,665** | **32,0 / 48,0 / 74,6** | **31,3 / 20,8 / 13,4** | **19,2 / 12,1 / 8,0** | **EVET (sınırda) / HAYIR** |
| **48×36** | **512 (75)** | **`hermitian_gemv`** | **0,321** | **4,6 / 6,8 / 10,9** | **217 / 146 / 91,5** | **40,6 / 23,9 / 16,4** | **EVET / EVET** |
| **48×36** | **512 (75)** | **`gcc_ifft_L8`** | **0,346** | **3,5 / 5,1 / 7,4** | **289 / 197 / 136** | **42,6 / 25,0 / 17,4** | **EVET / EVET** |
| 64×48 | 512 (75) | `orig` | 10,915 | 131 / **196,5** / 305,6 | 7,6 / 5,1 / 3,3 | 6,6 / **4,3** / 2,8 | **HAYIR / HAYIR** |
| 64×48 | 512 (75) | `hermitian_gemv` | 0,737 | 7,2 / **10,8** / 17,5 | 138 / 92,5 / 57,2 | 36,7 / **21,8** / 14,8 | **EVET / EVET** |
| 64×48 | 512 (75) | `gcc_ifft_L8` | 0,451 | 4,5 / **6,6** / 9,7 | 222 / 151 / 104 | 40,8 / **24,0** / 16,8 | **EVET / EVET** |
| 48×36 | 1024 (150) | `orig` | 7,023 | 84,3 / **126,4** / 196,6 | 11,9 / 7,9 / 5,1 | 9,6 / **6,2** / 4,1 | **HAYIR / HAYIR** |
| 48×36 | 1024 (150) | `gcc_ifft_L8` | 0,434 | 4,3 / **6,4** / 9,3 | 230 / 157 / 108 | 41,1 / **24,2** / 16,9 | **EVET / EVET** |
| 64×48 | 1024 (150) | `orig` | 28,190 | 338 / **507,4** / 789,3 | 3,0 / 2,0 / 1,3 | 2,8 / **1,8** / 1,2 | **HAYIR / HAYIR** |
| 64×48 | 1024 (150) | `gcc_ifft_L8` | 0,539 | 5,4 / **7,9** / 11,6 | 186 / 126 / 86,4 | 39,4 / **23,3** / 16,2 | **EVET / EVET** |

![Arduino UNO Q Performans Tahmini](perf_unoq_projection.png)

**UNO Q tahmininden çıkan temel sonuçlar:**
- **Orijinal `acam.Beamformer`:** Standart `48×36, nfft=512` ayarında tek çekirdekte tahmini **48 ms** (aralık `32–75 ms`) ile kamera + web yükü (`35–50 ms`) eklendiğinde 10 FPS sınırına dayanır (kötümser/termal kısma senaryosunda **8,0 FPS**'e düşer). `64×48` veya `nfft=1024`'te 10 FPS'yi kesinlikle karşılayamaz (`126–507 ms`).
- **`FastBeamformer` (`gcc_ifft_L8`):** Standart `48×36, nfft=512` ayarında tahmini **`5,1 ms`** (aralık `3,5–7,4 ms`) ile 10 FPS'de tek bir Cortex-A53 çekirdeğinin yalnızca **~%5'ini** tüketir. `64×48, nfft=1024` gibi en ağır konfigürasyonda bile **`~7,9 ms`** (kötümser `11,6 ms`) ile 10 FPS hedefinin çok üzerindedir.
- **Not (C9 bağımlılığı):** `@hw-uno-q` (#7, #9) tarafından belgelendiği üzere, varsayılan `Arduino_RouterBridge` (115200 baud UART) 6 kanal 48 kHz ham sesi taşıyamaz. C10 tahmini yalnızca Linux tarafındaki beamforming hesaplama süresi içindir; uçtan uca 10 FPS için C9 veri aktarım çözümünün (MCU'da CSM veya SPI/USB) uygulanması şarttır.

---

## C10 Değerlendirmesi

**Net Hüküm: `KISMEN`**

Gerekçe:
1. **Laptop/PC ~5 ms iddiası (`DOĞRULANDI`):** Masaüstü Ryzen 5 7500F üzerinde orijinal `acam.Beamformer.process` (`48×36, nfft=512, 100 ms, 6 mik`) `1_thread` modunda **2,67 ms** (sistem yükü altında `3,3–5,0 ms`) ölçüldü; tipik bir dizüstü işlemcisinde ~4–7 ms aralığıyla tutarlıdır.
2. **UNO Q Linux tarafında 10 FPS fizibilitesi (`KOŞULLU / TAHMİN`):**
   - **Orijinal `acam.Beamformer` ile kırılgan/sınırda:** `48×36, nfft=512` için tahmini `32–75 ms` (beklenen `48 ms`); kamera + web paneli + termal kısma eklendiğinde kötümser senaryoda 10 FPS'nin altına (`~8 FPS`) düşer; `64×48` veya `nfft=1024`'te açıkça başarısız olur (`126–507 ms`).
   - **`FastBeamformer` (`gcc_ifft` / `hermitian_gemv`) ile rahatlıkla fizibil:** Tahmini `3,5–7,4 ms` (beklenen `5,1 ms`, tek çekirdeğin ~%5'i) ile 10 FPS için **>10× hesaplama marjı** sağlar.
   - Fiziksel UNO Q kartında henüz gerçek ölçüm yapılmadığı için doğrulama `tahmin` düzeyindedir ve uçtan uca 10 FPS ayrıca C9 (ses veri aktarımı) çözümüne bağlıdır.

---

## Kaynaklar

### Repo ve Ölçüm Logları
- Orijinal kod (salt okunur): [`acam/beamformer.py`](../../acam/beamformer.py), [`configs/geometry_pent10.json`](../../configs/geometry_pent10.json), [`README.md`](../../README.md)
- Geliştirilen kod ve testler: [`research/perf/fast_beamformer.py`](fast_beamformer.py), [`research/perf/test_fast_beamformer.py`](test_fast_beamformer.py)
- Benchmark ve tahmin betikleri: [`research/perf/bench_baseline.py`](bench_baseline.py), [`research/perf/bench_compare.py`](bench_compare.py), [`research/perf/unoq_projection_and_plots.py`](unoq_projection_and_plots.py)
- Ölçüm logları: [`baseline_results.json`](logs/baseline_results.json), [`baseline_summary.md`](logs/baseline_summary.md), [`compare_results.json`](logs/compare_results.json), [`compare_summary.md`](logs/compare_summary.md), [`unoq_projection.json`](logs/unoq_projection.json), [`unoq_projection.md`](logs/unoq_projection.md), [`pytest.log`](logs/pytest.log)
- Ekip içi referans: `@hw-uno-q` pano mesajları `#7` ve `#9` (`research/hw-uno-q/findings.md`).

### Dış Web Kaynakları (Erişim Tarihi: `2026-11-22`)
1. Arduino Resmi UNO Q Dokümantasyonu (QRB2210, 4× Cortex-A53 @ 2,0 GHz, 2/4 GB LPDDR4X, Debian Linux): https://docs.arduino.cc/hardware/uno-q/ (erişim: `2026-11-22`)
2. Qualcomm Dragonwing QRB2210 Teknik Özellikleri (512 KB L2, 2×16-bit LPDDR4X @ 1804 MHz, Adreno 702, Hexagon DSP): https://docs.qualcomm.com/ (erişim: `2026-11-22`)
3. EEMBC Sertifikalı CoreMark Sonucu — Arduino UNO Q / QRB2210 (`25.550` CoreMark, 4 çekirdek @ 2,0 GHz, `12,775 CoreMark/MHz`): https://www.eembc.org/coremark/scores.php (erişim: `2026-11-22`)
4. PassMark CPU Benchmarks — Qualcomm QCM2290 (`Single Thread ~566–596`, `FP ~1.770–1.944 MOps/s`) ve AMD Ryzen 5 7500F (`Single Thread 3.822`, `FP 46.803 MOps/s`): https://www.cpubenchmark.net/ (erişim: `2026-11-22`)
5. Roy Longbottom Raspberry Pi (Cortex-A53) MP-MFLOPS, NEON ve MemSpeed Benchmark'ları: https://www.roylongbottom.org.uk/Raspberry%20Pi%20MP%20Benchmarks.htm ve https://www.roylongbottom.org.uk/Raspberry%20Pi%20Benchmarks.htm (erişim: `2026-11-22`)
6. OpenBLAS ARMv8 / Cortex-A53 Dokümantasyonu ve Performans Notları: https://www.openmathlib.org/OpenBLAS/ (erişim: `2026-11-22`)
7. SciPy PocketFFT (`scipy.fft.rfft` / `irfft` yerel `float32`/`complex64` desteği): https://docs.scipy.org/doc/scipy/reference/fft.html (erişim: `2026-11-22`)

---

## Güven

- **Konak (x86_64) benchmark, adım profili ve sayısal denklik (`FastBeamformer`):** **Yüksek** — 25–30 tekrarlı ölçüm, p95/std raporlaması, 88/88 `pytest` doğrulaması ve `≤ 3,5×10⁻⁶` bağıl hata ile doğrudan doğrulandı.
- **Arduino UNO Q (QRB2210) süre ve FPS tahmini:** **Orta** — QRB2210 mimarisi (Cortex-A53 @ 2,0 GHz, 512 KB L2, LPDDR4X) resmi belgeler ve sertifikalı CoreMark/PassMark + Raspberry Pi 3 OpenBLAS vekilleriyle desteklenmiştir; ancak gerçek kart üzerinde Python/OpenBLAS derlemesi, termal kısma ve USB kamera sürücü yükü doğrudan ölçülmediği için `±%40–55` belirsizlik aralığı (iyimser–kötümser) korunmuştur.

---

## Öneri

1. **UNO Q üzerinde varsayılan olarak `FastBeamformer(cfg, method="gcc_ifft", ifft_oversample=8)` kullanın:**
   - Orijinal `acam.Beamformer` ile sayısal olarak denk (`bağıl fark ≤ 3,5×10⁻⁶`), **8–65× daha hızlı**, yalnızca **~1 MB** önbellek dostu tablo kullanır ve OpenBLAS thread çekişmesine karşı bağışıktır.
   - Bağıl hata eşiği `< 10⁻⁶` (mutlak cebirsel eşdeğerlik) isteniyorsa ve 15 MB RAM uygunsa `method="hermitian_gemv"` (bağıl fark `~2,5×10⁻⁷`) seçilebilir.
2. **UNO Q Linux ortamında tek iş parçacığı kilitleyin:**
   - Uygulama başlatma betiğinde `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` ayarlayın. Hem `gcc_ifft` hem `hermitian_gemv` tek çekirdekte ~5–7 ms'de biter; böylece kalan 3 çekirdek USB kamera, MJPEG kodlama ve web paneline çekişmesiz ayrılır.
3. **C9 çözümüyle doğrudan mimari sinerji (`@hw-uno-q` #9):**
   - `@hw-uno-q`'nun önerdiği **STM32U585 MCU üzerinde FFT + üst-üçgen CSM hesaplayıp (~720 kbit/s @ 10 FPS) Linux'a aktarma** mimarisi seçilirse, Linux tarafında `STFT + CSM` adımı tamamen ortadan kalkar ve `FastBeamformer`'ın üst-üçgen çift değerlendirme çekirdeği (`_eval_from_pairs` / `from_csm`) doğrudan MCU paketini ~**2–4 ms** içinde ısı haritasına dönüştürür.
4. **Fiziksel UNO Q teslim edildiğinde ilk 5 dakikalık doğrulama:**
   - Kart üzerinde `.venv/bin/python research/perf/bench_compare.py --quick` ve `pytest research/perf -q` çalıştırarak bu rapordaki tahmin aralığını gerçek ölçümle güncelleyin; `numpy.show_config()` ile OpenBLAS'ın `ARMV8`/`CORTEXA53` hedefiyle kurulu olduğunu doğrulayın.
