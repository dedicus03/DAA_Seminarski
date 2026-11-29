# Image Compression Using FFT & Run-Length Encoding

A C++17 lossy image compression tool that compresses RGB images using a **2D Fast Fourier Transform (FFT)** and **Run-Length Encoding (RLE)** into a compact binary `.rle` format, and reconstructs them quickly on demand via inverse 2D FFT.

---

## Quick Start & Usage

### Build

Requires `g++` (C++17) and `make` on Linux:

```bash
make
```

This builds the `./fft_compression` executable.

### Commands

Supported input formats: **PNG, JPG/JPEG, BMP, TGA, GIF, binary PPM/PGM** (`stb_image`).
Supported output formats for `decompress`: **PNG, JPG/JPEG, BMP, TGA, PPM** (detected automatically from the file extension).

- **Compress an image to `.rle`** (`keepRatio` in `(0, 1]`, default `0.1`; lower = smaller file, higher = better quality):
  ```bash
  ./fft_compression compress input.png compressed.rle 0.05
  ./fft_compression compress photo.jpg photo.rle 0.05
  ```

- **View a compressed `.rle` image directly** (decodes in memory via 2D IFFT and opens in the image viewer without saving a PNG/JPG):
  ```bash
  ./fft_compression view compressed.rle
  ```

- **Decompress `.rle` back to PNG, JPG/JPEG, BMP, TGA, or PPM** (optional `jpegQuality` in `1–100`, default `90`, applies when writing `.jpg`/`.jpeg`):
  ```bash
  ./fft_compression decompress compressed.rle restored.png
  ./fft_compression decompress compressed.rle restored.jpg 90
  ```

- **Run a round-trip benchmark on `input.png`** (compresses to `compressed.rle`, decompresses to `compressed.png`, and prints size ratios, timings, MSE, and PSNR):
  ```bash
  ./fft_compression        # default keepRatio = 0.1
  ./fft_compression 0.05   # custom keepRatio
  ```

### Optional: Linux Click-to-Open Desktop Integration

Register `.rle` (`RLEF`) files with your Linux file manager so double-clicking any compressed `.rle` image automatically decodes and displays it:

```bash
make install-desktop
```

To remove the file association later:

```bash
make uninstall-desktop
```

### Cleanup

```bash
make clean
```

---

## Example Results

Measured on `input.png` (`1774 × 887`, `2.38 MiB` PNG / `4.50 MiB` raw RGB / `96.00 MiB` full 2D FFT spectrum):

| `keepRatio` | `.rle` File Size | vs. `input.png` (`2.38 MiB`) | vs. Raw RGB (`4.50 MiB`) | vs. Full FFT (`96 MiB`) | Compress | Decode (IFFT) | Quality (PSNR / MSE) |
|---:|---:|---:|---:|---:|---:|---:|---|
| `0.10` (10%) | `1.48 MiB` (`1,552,946 B`) | **1.61×** (`-37.81%`) | **3.04×** | **64.82×** | ~`0.45 s` | ~`0.40 s` | `31.24 dB` (`MSE 48.82`) |
| `0.05` (5%) | `0.74 MiB` (`780,366 B`) | **3.20×** (`-68.75%`) | **6.05×** | **128.99×** | ~`0.45 s` | ~`0.40 s` | `28.93 dB` (`MSE 83.20`) |
| `0.02` (2%) | `0.30 MiB` (`310,970 B`) | **8.03×** (`-87.55%`) | **15.18×** | **323.71×** | ~`0.42 s` | ~`0.40 s` | `26.83 dB` (`MSE 134.90`) |

---

## How It Works

The main idea is to transform each color channel from the spatial domain (pixels) into the frequency domain (Fourier coefficients). Most visual energy in natural images is concentrated in a small subset of large low-frequency coefficients, so discarding small coefficients leaves a sparse spectrum that compresses heavily with Run-Length Encoding.

### Compression Pipeline (`compress`)

The three RGB channels are processed in parallel using `std::async`:

1. **Load & Split RGB**: Read the image with `stb_image`, separate into `R`, `G`, and `B` channels, and zero-pad each channel to the next powers of two (`paddedWidth × paddedHeight`).
2. **2D FFT**: Apply an iterative in-place Cooley–Tukey radix-2 FFT to all rows, perform a cache-blocked 32×32 matrix transpose, apply 1D FFT to all columns, and transpose back using precomputed twiddle factors.
3. **Hermitian Half-Spectrum Extraction**: Because the input pixels are real-valued, the 2D spectrum is conjugate-symmetric ($F(u, v) = \overline{F((-u) \bmod H,\, (-v) \bmod W)}$). Only `paddedWidth / 2 + 1` columns (~50%) are kept — a ~2× lossless reduction.
4. **Magnitude Thresholding**: Select the top `keepRatio` coefficients by squared magnitude in $O(N)$ time using `std::nth_element` and set the remaining coefficients to `0 + 0i`.
5. **Frequency-Ordered Zigzag Scan**: Reorder rows by increasing vertical frequency ($0, +1, -1, +2, -2, \dots$) and traverse diagonally from DC outward so kept low-frequency coefficients cluster at the start and high-frequency zeros collapse into long runs.
6. **3-Mode Run-Length Encoding & Binary Serialization (`RLEF` v2)**:
   - `ZeroRun`: stores only the run length (0 value bytes).
   - `RepeatRun`: stores a count and 1 coefficient for consecutive identical non-zero values.
   - `LiteralRun`: groups consecutive distinct non-zero coefficients under a single header.
   - Run lengths use compact variable-length headers (1 byte for runs up to 32, 2 bytes up to 4096).
   - Non-zero complex values are normalized per channel and stored as IEEE 754 `float16` pairs (4 bytes per complex coefficient instead of 16 bytes for `double`).

### Decompression & Fast Viewing (`decompress` / `view`)

1. Read the `RLEF` binary file and RLE-decode each channel in parallel.
2. Invert the frequency zigzag scan and reconstruct the full 2D spectrum using Hermitian complex conjugation.
3. Run the iterative 2D inverse FFT, crop back to `width × height`, and clamp/round to 8-bit RGB `[0, 255]`.
4. For `decompress`, write the reconstructed image in the requested format (`.png`, `.jpg`/`.jpeg`, `.bmp`, `.tga`, or `.ppm`) via `stb_image_write` / binary PPM. For `view`, write an uncompressed binary PPM (`P6`) to `/tmp` (~1–2 ms, skipping PNG/JPEG encoding), open it in Eye of GNOME (`eog`, with `xdg-open` fallback), and remove the temporary file on close.

This compression is **lossy**: smaller `keepRatio` values achieve higher compression ratios at the cost of lower PSNR and softer high-frequency detail, while larger values preserve sharper detail in larger files.

---

## Project Structure

```text
.
├── makefile                      # Build, clean, and Linux desktop install/uninstall targets
├── src/
│   ├── main.cpp                  # CLI (compress, decompress, view, benchmark), multithreading, PSNR
│   ├── complex.hpp / complex.cpp # Custom Complex number class (inlined hot arithmetic)
│   ├── fft.hpp / fft.cpp         # Iterative 1D/2D FFT & IFFT, Hermitian symmetry, zigzag scan
│   ├── rle.hpp / rle.cpp         # 3-mode RLE, varint headers, scaled float16 binary file I/O
│   ├── stb_image.h               # Single-header image loader
│   └── stb_image_write.h         # Single-header PNG writer
├── desktop/
│   ├── rle-fourier.xml           # FreeDesktop MIME type definition for .rle (RLEF magic header)
│   └── rle-viewer.desktop.in     # Desktop launcher template for double-clicking .rle files
├── input.png                     # Sample input image
└── DAA_seminarski.pdf            # Seminar paper documentation
```

## Technologies Used

- **C++17 & Standard Library**: `std::vector`, `std::nth_element`, `std::async` (`-pthread`), `<chrono>`, `<cmath>`, `<fstream>`.
- **Custom `Complex`, `FFT`, and `RLE` implementations**: Written from scratch for complex arithmetic, iterative 1D/2D FFT & IFFT, Hermitian half-spectrum handling, frequency zigzag scanning, IEEE 754 `float16` conversion, and Run-Length Encoding.
- **stb_image.h / stb_image_write.h**: Multi-format image loading (PNG, JPG/JPEG, BMP, TGA, GIF, PPM) and export (PNG, JPG/JPEG, BMP, TGA).
- **FreeDesktop MIME & `.desktop` integration**: Optional click-to-open `.rle` viewing on Linux (`update-mime-database`, `xdg-mime`, `eog` / `xdg-open`).
