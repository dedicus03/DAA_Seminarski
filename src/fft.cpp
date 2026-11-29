#include "fft.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
    struct FFTPlan {
        int size = 0;
        std::vector<int> bitRev;
        // Stage-contiguous twiddle table: for stage halfLen (1, 2, 4, ..., size/2),
        // twiddles are stored at stageTwiddles[halfLen + k] for k in [0, halfLen).
        std::vector<Complex> stageTwiddles;
    };

    FFTPlan buildPlan(int n, bool inverse) {
        if (!FFT::isPowerOfTwo(n)) {
            throw std::runtime_error("FFT size must be a power of two.");
        }

        FFTPlan plan;
        plan.size = n;
        plan.bitRev.resize(n);

        int bits = 0;
        while ((1 << bits) < n) {
            bits++;
        }

        plan.bitRev[0] = 0;
        for (int i = 1; i < n; i++) {
            plan.bitRev[i] = (plan.bitRev[i >> 1] >> 1) | ((i & 1) << (bits - 1));
        }

        plan.stageTwiddles.resize(n);
        const double sign = inverse ? -1.0 : 1.0;

        for (int halfLen = 1; halfLen < n; halfLen <<= 1) {
            const double angleStep = sign * M_PI / static_cast<double>(halfLen);
            for (int k = 0; k < halfLen; k++) {
                double angle = angleStep * static_cast<double>(k);
                plan.stageTwiddles[halfLen + k] = Complex(std::cos(angle), std::sin(angle));
            }
        }

        return plan;
    }

    // Iterative in-place Cooley-Tukey radix-2 FFT using a precomputed plan.
    void fftInPlace(Complex* data, const FFTPlan& plan) {
        const int n = plan.size;
        const int* bitRev = plan.bitRev.data();

        for (int i = 0; i < n; i++) {
            int j = bitRev[i];
            if (i < j) {
                std::swap(data[i], data[j]);
            }
        }

        for (int halfLen = 1; halfLen < n; halfLen <<= 1) {
            const int len = halfLen << 1;
            const Complex* w = &plan.stageTwiddles[halfLen];

            for (int i = 0; i < n; i += len) {
                Complex* left = data + i;
                Complex* right = left + halfLen;

                for (int j = 0; j < halfLen; j++) {
                    Complex u = left[j];
                    Complex v = right[j] * w[j];
                    left[j] = u + v;
                    right[j] = u - v;
                }
            }
        }
    }

    // Cache-blocked transpose from (rows x cols) to (cols x rows), with optional scaling.
    void transpose(
        const std::vector<Complex>& src,
        std::vector<Complex>& dst,
        int rows,
        int cols,
        double scale = 1.0
    ) {
        constexpr int BLOCK = 32;
        const bool applyScale = (scale != 1.0);

        for (int y0 = 0; y0 < rows; y0 += BLOCK) {
            int yEnd = std::min(y0 + BLOCK, rows);
            for (int x0 = 0; x0 < cols; x0 += BLOCK) {
                int xEnd = std::min(x0 + BLOCK, cols);
                for (int y = y0; y < yEnd; y++) {
                    const Complex* srcRow = &src[static_cast<size_t>(y) * cols];
                    if (applyScale) {
                        for (int x = x0; x < xEnd; x++) {
                            const Complex& z = srcRow[x];
                            dst[static_cast<size_t>(x) * rows + y] =
                                Complex(z.real_part() * scale, z.imaginary_part() * scale);
                        }
                    } else {
                        for (int x = x0; x < xEnd; x++) {
                            dst[static_cast<size_t>(x) * rows + y] = srcRow[x];
                        }
                    }
                }
            }
        }
    }

    // Maps frequency-ordered row index r in [0, height - 1] to raw FFT row index:
    // 0, 1, H-1, 2, H-2, ..., H/2 (monotonically increasing |f_y|).
    int freqRowToRawRow(int r, int height) {
        if (r == 0) {
            return 0;
        }
        if (r % 2 == 1) {
            return (r + 1) / 2;
        }
        return height - (r / 2);
    }
}

bool FFT::isPowerOfTwo(int n) {
    return n > 0 && (n & (n - 1)) == 0;
}

int FFT::nextPowerOfTwo(int n) {
    int power = 1;
    while (n > power) {
        power *= 2;
    }
    return power;
}

std::vector<Complex> FFT::fft(const std::vector<Complex>& a) {
    if (a.empty()) {
        throw std::runtime_error("FFT cannot be performed on an empty array.");
    }

    const int n = static_cast<int>(a.size());
    FFTPlan plan = buildPlan(n, false);
    std::vector<Complex> result = a;
    fftInPlace(result.data(), plan);
    return result;
}

std::vector<Complex> FFT::ifft(const std::vector<Complex>& a) {
    if (a.empty()) {
        throw std::runtime_error("IFFT cannot be performed on an empty array.");
    }

    const int n = static_cast<int>(a.size());
    FFTPlan plan = buildPlan(n, true);
    std::vector<Complex> result = a;
    fftInPlace(result.data(), plan);

    const double invN = 1.0 / static_cast<double>(n);
    for (int i = 0; i < n; i++) {
        result[i] = Complex(result[i].real_part() * invN, result[i].imaginary_part() * invN);
    }
    return result;
}

std::vector<Complex> FFT::fftPadded(const std::vector<Complex>& a) {
    if (a.empty()) {
        throw std::runtime_error("FFT cannot be performed on an empty array.");
    }

    int n = static_cast<int>(a.size());
    if (isPowerOfTwo(n)) {
        return fft(a);
    }

    int paddedSize = nextPowerOfTwo(n);
    std::vector<Complex> b(paddedSize);
    for (int j = 0; j < n; j++) {
        b[j] = a[j];
    }

    return fft(b);
}

std::vector<Complex> FFT::ifftPadded(const std::vector<Complex>& a, int originalSize) {
    if (a.empty()) {
        throw std::runtime_error("IFFT cannot be performed on an empty array.");
    }

    if (originalSize <= 0 || originalSize > static_cast<int>(a.size())) {
        throw std::runtime_error("Invalid original length.");
    }

    std::vector<Complex> reconstructed = FFT::ifft(a);
    reconstructed.resize(originalSize);
    return reconstructed;
}

std::vector<Complex> FFT::fft2D(const std::vector<Complex>& data, int width, int height) {
    if (width <= 0 || height <= 0 || static_cast<int>(data.size()) != width * height) {
        throw std::runtime_error("Invalid data size for 2D FFT.");
    }

    FFTPlan rowPlan = buildPlan(width, false);
    FFTPlan colPlan = buildPlan(height, false);

    std::vector<Complex> result = data;
    for (int y = 0; y < height; y++) {
        fftInPlace(&result[static_cast<size_t>(y) * width], rowPlan);
    }

    std::vector<Complex> transposed(static_cast<size_t>(width) * height);
    transpose(result, transposed, height, width);

    for (int x = 0; x < width; x++) {
        fftInPlace(&transposed[static_cast<size_t>(x) * height], colPlan);
    }

    transpose(transposed, result, width, height);
    return result;
}

std::vector<Complex> FFT::ifft2D(const std::vector<Complex>& data, int width, int height) {
    if (width <= 0 || height <= 0 || static_cast<int>(data.size()) != width * height) {
        throw std::runtime_error("Invalid data size for 2D IFFT.");
    }

    FFTPlan rowPlan = buildPlan(width, true);
    FFTPlan colPlan = buildPlan(height, true);

    std::vector<Complex> result = data;
    for (int y = 0; y < height; y++) {
        fftInPlace(&result[static_cast<size_t>(y) * width], rowPlan);
    }

    std::vector<Complex> transposed(static_cast<size_t>(width) * height);
    transpose(result, transposed, height, width);

    for (int x = 0; x < width; x++) {
        fftInPlace(&transposed[static_cast<size_t>(x) * height], colPlan);
    }

    const double invSize = 1.0 / (static_cast<double>(width) * static_cast<double>(height));
    transpose(transposed, result, width, height, invSize);
    return result;
}

std::vector<Complex> FFT::fft2DPadded(
    const std::vector<Complex>& data,
    int width,
    int height,
    int paddedWidth,
    int paddedHeight
) {
    if (static_cast<int>(data.size()) != width * height) {
        throw std::runtime_error("Invalid data size for 2D FFT.");
    }

    std::vector<Complex> padded(
        static_cast<size_t>(paddedWidth) * paddedHeight,
        Complex(0.0, 0.0)
    );

    for (int y = 0; y < height; y++) {
        for (int x = 0; x < width; x++) {
            padded[static_cast<size_t>(y) * paddedWidth + x] =
                data[static_cast<size_t>(y) * width + x];
        }
    }

    return FFT::fft2D(padded, paddedWidth, paddedHeight);
}

std::vector<Complex> FFT::ifft2DPadded(
    const std::vector<Complex>& data,
    int originalWidth,
    int originalHeight,
    int paddedWidth,
    int paddedHeight
) {
    if (static_cast<int>(data.size()) != paddedWidth * paddedHeight) {
        throw std::runtime_error("Invalid data size for 2D IFFT.");
    }

    std::vector<Complex> reconstructed = FFT::ifft2D(data, paddedWidth, paddedHeight);

    std::vector<Complex> cropped(static_cast<size_t>(originalWidth) * originalHeight);
    for (int y = 0; y < originalHeight; y++) {
        for (int x = 0; x < originalWidth; x++) {
            cropped[static_cast<size_t>(y) * originalWidth + x] =
                reconstructed[static_cast<size_t>(y) * paddedWidth + x];
        }
    }

    return cropped;
}

int FFT::halfSpectrumWidth(int width) {
    return width / 2 + 1;
}

std::vector<Complex> FFT::extractHalfSpectrum(
    const std::vector<Complex>& fullSpectrum,
    int width,
    int height
) {
    if (width <= 0 || height <= 0 || static_cast<int>(fullSpectrum.size()) != width * height) {
        throw std::runtime_error("Invalid data size for half-spectrum extraction.");
    }

    int halfWidth = halfSpectrumWidth(width);
    std::vector<Complex> half(static_cast<size_t>(halfWidth) * height, Complex(0.0, 0.0));

    for (int y = 0; y < height; y++) {
        for (int x = 0; x < halfWidth; x++) {
            bool isSymmetricCol = (x == 0) || (width % 2 == 0 && x == width / 2);
            if (isSymmetricCol && y > height / 2) {
                continue;
            }

            Complex value = fullSpectrum[static_cast<size_t>(y) * width + x];
            bool isSelfConjugate = isSymmetricCol && (y == 0 || (height % 2 == 0 && y == height / 2));
            if (isSelfConjugate) {
                value.set_imaginary_part(0.0);
            }
            half[static_cast<size_t>(y) * halfWidth + x] = value;
        }
    }

    return half;
}

std::vector<Complex> FFT::reconstructFullSpectrum(
    const std::vector<Complex>& halfSpectrum,
    int width,
    int height
) {
    int halfWidth = halfSpectrumWidth(width);
    if (width <= 0 || height <= 0 || static_cast<int>(halfSpectrum.size()) != halfWidth * height) {
        throw std::runtime_error("Invalid data size for full-spectrum reconstruction.");
    }

    std::vector<Complex> full(static_cast<size_t>(width) * height, Complex(0.0, 0.0));

    for (int y = 0; y < height; y++) {
        for (int x = 0; x < halfWidth; x++) {
            full[static_cast<size_t>(y) * width + x] =
                halfSpectrum[static_cast<size_t>(y) * halfWidth + x];
        }
    }

    // Reconstruct conjugate-symmetric lower half of columns x = 0 and x = width / 2
    int maxSymY = (height - 1) / 2;
    for (int y = 1; y <= maxSymY; y++) {
        full[static_cast<size_t>(height - y) * width + 0] =
            full[static_cast<size_t>(y) * width + 0].conjugate();
        if (width % 2 == 0) {
            full[static_cast<size_t>(height - y) * width + (width / 2)] =
                full[static_cast<size_t>(y) * width + (width / 2)].conjugate();
        }
    }

    // Reconstruct right half of spectrum from interior columns via Hermitian symmetry
    int maxInteriorX = (width - 1) / 2;
    for (int x = 1; x <= maxInteriorX; x++) {
        int mirrorX = width - x;
        for (int y = 0; y < height; y++) {
            int mirrorY = (height - y) % height;
            full[static_cast<size_t>(mirrorY) * width + mirrorX] =
                full[static_cast<size_t>(y) * width + x].conjugate();
        }
    }

    return full;
}

std::vector<Complex> FFT::frequencyZigzagScan(
    const std::vector<Complex>& halfSpectrum,
    int halfWidth,
    int height
) {
    if (halfWidth <= 0 || height <= 0 || static_cast<int>(halfSpectrum.size()) != halfWidth * height) {
        throw std::runtime_error("Invalid data size for zigzag scan.");
    }

    std::vector<Complex> scanned;
    scanned.reserve(halfSpectrum.size());

    for (int d = 0; d < height + halfWidth - 1; d++) {
        if (d % 2 == 0) {
            int r = std::min(d, height - 1);
            int c = d - r;
            while (r >= 0 && c < halfWidth) {
                int rawY = freqRowToRawRow(r, height);
                scanned.push_back(halfSpectrum[static_cast<size_t>(rawY) * halfWidth + c]);
                r--;
                c++;
            }
        } else {
            int c = std::min(d, halfWidth - 1);
            int r = d - c;
            while (c >= 0 && r < height) {
                int rawY = freqRowToRawRow(r, height);
                scanned.push_back(halfSpectrum[static_cast<size_t>(rawY) * halfWidth + c]);
                r++;
                c--;
            }
        }
    }

    return scanned;
}

std::vector<Complex> FFT::inverseFrequencyZigzagScan(
    const std::vector<Complex>& scanned,
    int halfWidth,
    int height
) {
    if (halfWidth <= 0 || height <= 0 || static_cast<int>(scanned.size()) != halfWidth * height) {
        throw std::runtime_error("Invalid data size for inverse zigzag scan.");
    }

    std::vector<Complex> halfSpectrum(static_cast<size_t>(halfWidth) * height, Complex(0.0, 0.0));
    size_t idx = 0;

    for (int d = 0; d < height + halfWidth - 1; d++) {
        if (d % 2 == 0) {
            int r = std::min(d, height - 1);
            int c = d - r;
            while (r >= 0 && c < halfWidth) {
                int rawY = freqRowToRawRow(r, height);
                halfSpectrum[static_cast<size_t>(rawY) * halfWidth + c] = scanned[idx++];
                r--;
                c++;
            }
        } else {
            int c = std::min(d, halfWidth - 1);
            int r = d - c;
            while (c >= 0 && r < height) {
                int rawY = freqRowToRawRow(r, height);
                halfSpectrum[static_cast<size_t>(rawY) * halfWidth + c] = scanned[idx++];
                r++;
                c--;
            }
        }
    }

    return halfSpectrum;
}
