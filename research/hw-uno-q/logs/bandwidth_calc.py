#!/usr/bin/env python3
"""Arduino UNO Q akustik kamera veri hızı, CSM bant genişliği ve STM32U585 yük hesabı.

C9 iddiasını sayısal olarak doğrular ve 6/7/8 kanal, 16/24/32 bit, 48/32/16 kHz,
TDM ve MCU-tarafı CSM aktarımı senaryolarını karşılaştırır.
"""

from __future__ import annotations

import math


def raw_audio_bps(channels: int, fs_hz: int, bits_per_sample: int) -> float:
    return float(channels * fs_hz * bits_per_sample)


def uart_effective_payload_bps(baud: int, data_bits: int = 8, total_bits_per_byte: int = 10) -> float:
    """8N1 UART için ham bayt başı veri verimi (çerçeveleme/protokol ek yükü hariç)."""
    return baud * (data_bits / total_bits_per_byte)


def csm_bandwidth_bps(
    channels: int,
    fs_hz: int,
    nfft: int,
    f_lo: float,
    f_hi: float,
    fps: float,
    bytes_per_complex: int = 8,
    include_diag: bool = False,
) -> dict[str, float]:
    df = fs_hz / nfft
    k_lo = math.ceil(f_lo / df)
    k_hi = math.floor(f_hi / df)
    n_bins = max(0, k_hi - k_lo + 1)
    n_entries = (channels * (channels + 1) // 2) if include_diag else (channels * (channels - 1) // 2)
    bytes_per_frame = n_bins * n_entries * bytes_per_complex
    bps = bytes_per_frame * 8 * fps
    return {
        "df_hz": df,
        "n_bins": float(n_bins),
        "n_entries": float(n_entries),
        "bytes_per_frame": float(bytes_per_frame),
        "kbps": bps / 1e3,
        "mbps": bps / 1e6,
    }


def main() -> None:
    print("=== 1. HAM SES VERİ HIZI (C9 DOĞRULAMA VE GENİŞLETME) ===")
    print(f"{'Senaryo':<42} | {'Kanal':>5} | {'Fs (kHz)':>8} | {'Bit':>4} | {'Mbit/s':>8} | {'KB/s':>8}")
    print("-" * 92)
    scenarios = [
        ("6 mik I2S (32-bit yuva, C9)", 6, 48000, 32),
        ("6 mik I2S (24-bit paketli)", 6, 48000, 24),
        ("6 mik I2S (16-bit paketli, C9)", 6, 48000, 16),
        ("7 mik I2S/TDM (32-bit yuva)", 7, 48000, 32),
        ("7 mik I2S/TDM (24-bit paketli)", 7, 48000, 24),
        ("7 mik I2S/TDM (16-bit paketli)", 7, 48000, 16),
        ("8 mik TDM-8 (32-bit yuva, BCLK=12.288M)", 8, 48000, 32),
        ("8 mik TDM-8 (16-bit paketli)", 8, 48000, 16),
        ("6 mik @ 32 kHz (24-bit paketli)", 6, 32000, 24),
        ("6 mik @ 32 kHz (16-bit paketli)", 6, 32000, 16),
        ("6 mik @ 24 kHz (16-bit paketli, Nyquist 12k)", 6, 24000, 16),
        ("6 mik @ 16 kHz (16-bit paketli, Nyquist 8k)", 6, 16000, 16),
    ]
    for name, ch, fs, bits in scenarios:
        bps = raw_audio_bps(ch, fs, bits)
        print(f"{name:<42} | {ch:>5} | {fs/1000:>8.1f} | {bits:>4} | {bps/1e6:>8.3f} | {bps/8/1024:>8.1f}")

    print("\n=== 2. I2S / TDM / PDM SAAT FREKANSLARI ===")
    print(f"INMP441 I2S stereo (64×Fs @ 48 kHz):      BCLK = {64*48000/1e6:.3f} MHz (datasheet maks: 3.200 MHz)")
    print(f"INMP441 I2S stereo (maks fSCK=3.2 MHz):   Fs_max = {3.2e6/64/1e3:.3f} kHz")
    print(f"INMP441 I2S stereo (min  fSCK=0.5 MHz):   Fs_min = {0.5e6/64/1e3:.4f} kHz")
    print(f"INMP441 grup gecikmesi (17.2/Fs @ 48k):   {17.2/48000*1e6:.2f} us (17.2 örnek)")
    print(f"INMP441 grup gecikmesi (17.2/Fs @ 16k):   {17.2/16000*1e6:.2f} us")
    print(f"ICS-52000 TDM-8 (8×32×48 kHz):            SCK  = {8*32*48000/1e6:.3f} MHz")
    print(f"ICS-52000 TDM-6 (6×32×48 kHz):            SCK  = {6*32*48000/1e6:.3f} MHz")
    print(f"PDM (OSR=64 @ 48 kHz):                    CCK  = {64*48000/1e6:.3f} MHz")

    print("\n=== 3. MCU-LINUX BAĞLANTI BANT GENİŞLİĞİ KIYASLAMASI ===")
    links = [
        ("Arduino Bridge RPC (varsayılan 115200 baud, %50 ek yük tahmini)", 115200 * 0.8 * 0.5),
        ("Raw UART 8N1 @ 115200 baud (teorik maks)", uart_effective_payload_bps(115200)),
        ("Raw UART 8N1 @ 460800 baud (teorik maks)", uart_effective_payload_bps(460800)),
        ("Raw UART 8N1 @ 921600 baud (teorik maks)", uart_effective_payload_bps(921600)),
        ("Raw UART 8N1 @ 4 Mbaud (teorik maks)", uart_effective_payload_bps(4_000_000)),
        ("Raw SPI (/dev/spidev0.0) @ 10 MHz (%75 verim tahmini)", 10e6 * 0.75),
        ("Raw SPI (/dev/spidev0.0) @ 16 MHz (%75 verim tahmini)", 16e6 * 0.75),
        ("USB 2.0 High-Speed (480 Mbit/s, UAC2 izokron pratik)", 192e6),
    ]
    req_32 = raw_audio_bps(6, 48000, 32)
    req_16 = raw_audio_bps(6, 48000, 16)
    print(f"{'Bağlantı':<64} | {'Mbit/s':>7} | {'6×48k×32?':>9} | {'6×48k×16?':>9}")
    print("-" * 98)
    for name, bps in links:
        ok32 = "EVET" if bps >= req_32 else "HAYIR"
        ok16 = "EVET" if bps >= req_16 else "HAYIR"
        print(f"{name:<64} | {bps/1e6:>7.3f} | {ok32:>9} | {ok16:>9}")

    print("\n=== 4. MCU'DA CSM HESAPLAYIP GÖNDERME BANT GENİŞLİĞİ (3–10 kHz, 10 FPS) ===")
    csm_cases = [
        ("6 mik, nfft=512, 3–10 kHz, complex64, köşegen hariç", 6, 48000, 512, 3000, 10000, 10, 8, False),
        ("6 mik, nfft=512, 3–10 kHz, complex64, köşegen dahil", 6, 48000, 512, 3000, 10000, 10, 8, True),
        ("6 mik, nfft=256, 3–10 kHz, complex64, köşegen hariç", 6, 48000, 256, 3000, 10000, 10, 8, False),
        ("6 mik, nfft=512, 3–10 kHz, int16-IQ (4 B), köşegen hariç", 6, 48000, 512, 3000, 10000, 10, 4, False),
        ("7 mik, nfft=512, 3–10 kHz, complex64, köşegen hariç", 7, 48000, 512, 3000, 10000, 10, 8, False),
    ]
    print(f"{'CSM Senaryosu':<58} | {'Bin':>4} | {'Eleman':>6} | {'B/kare':>7} | {'kbit/s':>8} | {'Sıkıştırma (vs 9.2M)':>20}")
    print("-" * 116)
    for name, ch, fs, nfft, flo, fhi, fps, bpc, diag in csm_cases:
        r = csm_bandwidth_bps(ch, fs, nfft, flo, fhi, fps, bpc, diag)
        ratio = req_32 / (r["kbps"] * 1e3)
        print(
            f"{name:<58} | {int(r['n_bins']):>4} | {int(r['n_entries']):>6} | "
            f"{int(r['bytes_per_frame']):>7} | {r['kbps']:>8.1f} | {ratio:>19.1f}x"
        )

    print("\n=== 5. STM32U585 (160 MHz Cortex-M33) CSM HESAP YÜKÜ TAHMİNİ ===")
    # 100 ms kare @ 48 kHz = 4800 örnek/kanal; %50 örtüşmeli nfft=512 -> 18 STFT penceresi/kare
    n_frames_stft = (4800 - 512) // 256 + 1
    n_ffts_per_100ms = 6 * n_frames_stft
    # CMSIS-DSP arm_rfft_fast_f32(512) Cortex-M4/M33 FPU'da ~10.000-15.000 çevrim (tahmin)
    cycles_fft = n_ffts_per_100ms * 15_000
    # 75 bin × 15 çift × 18 pencere × ~20 çevrim (karmaşık çarp-topla)
    cycles_csm = 75 * 15 * n_frames_stft * 20
    total_cycles = cycles_fft + cycles_csm
    cpu_budget_100ms = 160_000_000 * 0.10
    print(f"STFT pencere/kare (100 ms, nfft=512, hop=256): {n_frames_stft}")
    print(f"Toplam 512-pt RFFT / 100 ms (6 kanal):         {n_ffts_per_100ms}")
    print(f"Tahmini FFT çevrimi (@15k çevrim/FFT):         {cycles_fft:,}")
    print(f"Tahmini CSM biriktirme çevrimi:                {cycles_csm:,}")
    print(f"Toplam tahmini çevrim / 100 ms:                {total_cycles:,} / {int(cpu_budget_100ms):,} (%{100*total_cycles/cpu_budget_100ms:.1f} CPU)")
    # SRAM kullanımı: 6 kanal × 4800 örnek × 4 bayt × 2 (ping-pong DMA)
    dma_sram_kb = 6 * 4800 * 4 * 2 / 1024
    print(f"DMA ping-pong tampon SRAM (6×4800×int32×2):    {dma_sram_kb:.1f} KB / 786 KB SRAM (%{100*dma_sram_kb/786:.1f})")


if __name__ == "__main__":
    main()
