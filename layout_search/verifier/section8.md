Bağımsız doğrulama farklı üst model (`Gemini 4 Carbon (High)`) üzerinde (`layout_search/verifier/{phase1.md,logs/*}`), mevcut repo/worker dosyalarına dokunulmadan tamamlandı.

**Onaylanan kontroller (GEÇTİ):**
- **Depo & testler:** `git diff --stat` boş (`repo_integrity.log`); `pytest` → **`61 passed in 28.18s`** (`pytest_all.log`).
- **Kısıt & sıfırdan PSF (`verify_all.py`, `independent_recompute.log`):** `12` `@families` + `22` `@optimizer` + `21` `@validate` + `8` `configs/*.json` (`acam.geometry.from_json()` OK) + `21` `candidates.json` = **`84/84 PASS`** (`2,54 mm` farkı `≤1,39×10⁻¹⁷ m`, `d_min≥18 mm`, `r≤R_max`, `z=0`, `30×30+7 mm` kamera; `complex128` PSF farkı `≤2,74×10⁻⁵`).
- **İstatistik & sayı-log (`stats_audit.log`, `report_numbers_audit.log`):** Ham `N=200` verisinden `636` Wilson GA (`≤4,96×10⁻⁵`), `108` McNemar/Fisher/bootstrap testi (`≤4,94×10⁻⁷`), 4 hüküm (`3.1/3.2/3.3: BULUNDU`, `3.4: BULUNAMADI`) ve `#58` sonrası `REPORT.md` (`859+` sayı, `43` yol) **`0 hata, 0 uyarı`** ile doğrulandı.
- **1:1 A4 PDF (`pdf_audit.log`):** 2 PDF'te ham `/MediaBox = 297,00×210,00 mm`, `2,54 mm` adım, `100 mm` çubuklar, `30×30 mm` kamera, `6` delik + `Ø14 mm` daire (`0,00 mm` fark) ve I2S metni tamdır.

**Şerh:** UNO Q ms/FPS (`±%40–55` `(tahmin)`), `JMISC-P6 (PE3)`, 8× EOL INMP441 `10–14 kHz` faz/kazanç uyumu ve `+12 dB` fabrika / ultrasonik sınır sahada ölçülmelidir.

Mevcut depo durumu (`git status --short`):
```text
?? layout_search/
?? research/
?? research_bundle.zip
```
