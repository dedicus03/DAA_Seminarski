#ifndef FFT_HPP
#define FFT_HPP

#include <vector>
#include "complex.hpp"

namespace FFT {
    bool isPowerOfTwo(int n);
    int nextPowerOfTwo(int n);

    std::vector<Complex> fft(const std::vector<Complex>& a);
    std::vector<Complex> ifft(const std::vector<Complex>& a);
    std::vector<Complex> fftPadded(const std::vector<Complex>& a);
    std::vector<Complex> ifftPadded(const std::vector<Complex>& a, int originalSize);

    std::vector<Complex> fft2D(const std::vector<Complex>& data, int width, int height);
    std::vector<Complex> ifft2D(const std::vector<Complex>& data, int width, int height);
    std::vector<Complex> fft2DPadded(const std::vector<Complex>& data, int width, int height, int paddedWidth, int paddedHeight);
    std::vector<Complex> ifft2DPadded(const std::vector<Complex>& data, int originalWidth, int originalHeight, int paddedWidth, int paddedHeight);

    int halfSpectrumWidth(int width);
    std::vector<Complex> extractHalfSpectrum(const std::vector<Complex>& fullSpectrum, int width, int height);
    std::vector<Complex> reconstructFullSpectrum(const std::vector<Complex>& halfSpectrum, int width, int height);

    std::vector<Complex> frequencyZigzagScan(const std::vector<Complex>& halfSpectrum, int halfWidth, int height);
    std::vector<Complex> inverseFrequencyZigzagScan(const std::vector<Complex>& scanned, int halfWidth, int height);
}

#endif
