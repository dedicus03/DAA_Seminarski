#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <sys/wait.h>
#include <unistd.h>

#define STB_IMAGE_IMPLEMENTATION
#include "stb_image.h"
#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "stb_image_write.h"

#include "complex.hpp"
#include "fft.hpp"
#include "rle.hpp"

void keepLargestCoefficients(std::vector<Complex>& F, double keepRatio) {
    if (F.empty() || keepRatio >= 1.0) {
        return;
    }

    if (keepRatio <= 0.0) {
        std::fill(F.begin(), F.end(), Complex(0.0, 0.0));
        return;
    }

    size_t keepCount = static_cast<size_t>(keepRatio * F.size());
    if (keepCount == 0) {
        std::fill(F.begin(), F.end(), Complex(0.0, 0.0));
        return;
    }
    if (keepCount >= F.size()) {
        return;
    }

    std::vector<double> magSq;
    magSq.reserve(F.size());
    for (const auto& z : F) {
        magSq.push_back(z.magnitude_squared());
    }

    size_t thresholdIndex = F.size() - keepCount;
    std::nth_element(magSq.begin(), magSq.begin() + static_cast<std::ptrdiff_t>(thresholdIndex), magSq.end());
    double thresholdSq = magSq[thresholdIndex];

    for (auto& z : F) {
        if (z.magnitude_squared() < thresholdSq) {
            z = Complex(0.0, 0.0);
        }
    }
}

size_t getFileSize(const std::string& path) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in.is_open()) {
        return 0;
    }
    std::streampos pos = in.tellg();
    return (pos > 0) ? static_cast<size_t>(pos) : 0;
}

RLE::EncodedChannel compressChannel(
    const std::vector<Complex>& channel,
    int width,
    int height,
    int paddedWidth,
    int paddedHeight,
    double keepRatio
) {
    std::vector<Complex> spectrum = FFT::fft2DPadded(channel, width, height, paddedWidth, paddedHeight);
    std::vector<Complex> half = FFT::extractHalfSpectrum(spectrum, paddedWidth, paddedHeight);
    keepLargestCoefficients(half, keepRatio);

    int halfWidth = FFT::halfSpectrumWidth(paddedWidth);
    std::vector<Complex> scanned = FFT::frequencyZigzagScan(half, halfWidth, paddedHeight);
    return RLE::encode(scanned);
}

std::vector<Complex> decompressChannel(
    const RLE::EncodedChannel& encoded,
    int width,
    int height,
    int paddedWidth,
    int paddedHeight
) {
    int halfWidth = FFT::halfSpectrumWidth(paddedWidth);
    std::vector<Complex> scanned = RLE::decode(encoded);
    std::vector<Complex> half = FFT::inverseFrequencyZigzagScan(scanned, halfWidth, paddedHeight);
    std::vector<Complex> full = FFT::reconstructFullSpectrum(half, paddedWidth, paddedHeight);
    return FFT::ifft2DPadded(full, width, height, paddedWidth, paddedHeight);
}

void printChannelStats(const char* name, const RLE::EncodedChannel& encoded, size_t fullSpectrumCount) {
    size_t fullRawBytes = RLE::rawByteSize(fullSpectrumCount);
    size_t rleBytes = RLE::serializedByteSize(encoded);
    double ratio = (rleBytes > 0) ? static_cast<double>(fullRawBytes) / rleBytes : 0.0;

    std::cout << "  Channel " << name << ": "
              << encoded.originalSize << " half-spectrum coeffs -> "
              << encoded.runs.size() << " runs (" << encoded.values.size() << " non-zero) | "
              << std::fixed << std::setprecision(2)
              << (rleBytes / (1024.0 * 1024.0)) << " MB ("
              << ratio << "x vs full FFT)\n";
}

void compressImage(
    const std::string& inputPath,
    const std::string& outputRle,
    double keepRatio,
    std::vector<unsigned char>* outOriginalPixels = nullptr
) {
    auto tStart = std::chrono::steady_clock::now();

    int width = 0, height = 0, channels = 0;

    // stbi_load decodes PNG, JPG/JPEG, BMP, TGA, GIF, PPM/PGM, etc. into interleaved R, G, B bytes
    unsigned char* image = stbi_load(inputPath.c_str(), &width, &height, &channels, 3);
    if (!image) {
        const char* reason = stbi_failure_reason();
        std::string msg = "Failed to load image: " + inputPath;
        if (reason) {
            msg += " (" + std::string(reason) + ")";
        }
        throw std::runtime_error(msg);
    }

    size_t pixelCount = static_cast<size_t>(width) * static_cast<size_t>(height);
    if (outOriginalPixels) {
        outOriginalPixels->assign(image, image + pixelCount * 3);
    }

    std::vector<Complex> R(pixelCount);
    std::vector<Complex> G(pixelCount);
    std::vector<Complex> B(pixelCount);

    for (size_t i = 0; i < pixelCount; i++) {
        R[i] = Complex(image[i * 3], 0.0);
        G[i] = Complex(image[i * 3 + 1], 0.0);
        B[i] = Complex(image[i * 3 + 2], 0.0);
    }

    stbi_image_free(image);

    int paddedWidth = FFT::nextPowerOfTwo(width);
    int paddedHeight = FFT::nextPowerOfTwo(height);

    // Process R, G, B channels in parallel
    auto futR = std::async(std::launch::async, compressChannel, std::cref(R), width, height, paddedWidth, paddedHeight, keepRatio);
    auto futG = std::async(std::launch::async, compressChannel, std::cref(G), width, height, paddedWidth, paddedHeight, keepRatio);
    auto futB = std::async(std::launch::async, compressChannel, std::cref(B), width, height, paddedWidth, paddedHeight, keepRatio);

    RLE::CompressedImage compressed;
    compressed.width = width;
    compressed.height = height;
    compressed.paddedWidth = paddedWidth;
    compressed.paddedHeight = paddedHeight;
    compressed.R = futR.get();
    compressed.G = futG.get();
    compressed.B = futB.get();

    RLE::saveToFile(outputRle, compressed);

    auto tEnd = std::chrono::steady_clock::now();
    double elapsedMs = std::chrono::duration<double, std::milli>(tEnd - tStart).count();

    size_t fullSpectrumCount = static_cast<size_t>(paddedWidth) * static_cast<size_t>(paddedHeight);
    size_t inputFileBytes = getFileSize(inputPath);
    size_t rleFileBytes = getFileSize(outputRle);
    size_t rawRgbBytes = pixelCount * 3;
    size_t fullFftBytes = 3 * RLE::rawByteSize(fullSpectrumCount);

    std::cout << "Compressed " << inputPath << " (" << width << "x" << height
              << ", keepRatio=" << keepRatio << ") -> " << outputRle
              << " in " << std::fixed << std::setprecision(1) << elapsedMs << " ms\n";
    printChannelStats("R", compressed.R, fullSpectrumCount);
    printChannelStats("G", compressed.G, fullSpectrumCount);
    printChannelStats("B", compressed.B, fullSpectrumCount);

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "  Output size: " << (rleFileBytes / (1024.0 * 1024.0))
              << " MB (" << rleFileBytes << " bytes)\n";
    if (inputFileBytes > 0) {
        double vsInputRatio = static_cast<double>(inputFileBytes) / rleFileBytes;
        double vsInputSavings = (1.0 - static_cast<double>(rleFileBytes) / inputFileBytes) * 100.0;
        std::cout << "  vs " << inputPath << " (" << (inputFileBytes / (1024.0 * 1024.0)) << " MB): "
                  << vsInputRatio << "x (" << (vsInputSavings >= 0 ? "-" : "+")
                  << std::fabs(vsInputSavings) << "%)\n";
    }
    std::cout << "  vs raw RGB (" << (rawRgbBytes / (1024.0 * 1024.0)) << " MB): "
              << (static_cast<double>(rawRgbBytes) / rleFileBytes) << "x\n";
    std::cout << "  vs full FFT (" << (fullFftBytes / (1024.0 * 1024.0)) << " MB): "
              << (static_cast<double>(fullFftBytes) / rleFileBytes) << "x\n";
}

std::vector<unsigned char> decodeToRgbBuffer(
    const std::string& inputRle,
    int& outWidth,
    int& outHeight,
    double* outDecodeMs = nullptr
) {
    auto tStart = std::chrono::steady_clock::now();

    RLE::CompressedImage loaded = RLE::loadFromFile(inputRle);
    outWidth = loaded.width;
    outHeight = loaded.height;

    // Decode and run 2D IFFT for R, G, B channels in parallel
    auto futR = std::async(std::launch::async, decompressChannel, std::cref(loaded.R), loaded.width, loaded.height, loaded.paddedWidth, loaded.paddedHeight);
    auto futG = std::async(std::launch::async, decompressChannel, std::cref(loaded.G), loaded.width, loaded.height, loaded.paddedWidth, loaded.paddedHeight);
    auto futB = std::async(std::launch::async, decompressChannel, std::cref(loaded.B), loaded.width, loaded.height, loaded.paddedWidth, loaded.paddedHeight);

    std::vector<Complex> Rrec = futR.get();
    std::vector<Complex> Grec = futG.get();
    std::vector<Complex> Brec = futB.get();

    size_t pixelCount = static_cast<size_t>(loaded.width) * static_cast<size_t>(loaded.height);
    std::vector<unsigned char> output(pixelCount * 3);

    for (size_t i = 0; i < pixelCount; i++) {
        double r = std::round(std::min(255.0, std::max(0.0, Rrec[i].real_part())));
        double g = std::round(std::min(255.0, std::max(0.0, Grec[i].real_part())));
        double b = std::round(std::min(255.0, std::max(0.0, Brec[i].real_part())));

        output[i * 3] = static_cast<unsigned char>(r);
        output[i * 3 + 1] = static_cast<unsigned char>(g);
        output[i * 3 + 2] = static_cast<unsigned char>(b);
    }

    auto tEnd = std::chrono::steady_clock::now();
    if (outDecodeMs) {
        *outDecodeMs = std::chrono::duration<double, std::milli>(tEnd - tStart).count();
    }

    return output;
}

void writeBinaryPpm(
    const std::string& path,
    int width,
    int height,
    const std::vector<unsigned char>& rgb
) {
    std::ofstream out(path, std::ios::binary);
    if (!out.is_open()) {
        throw std::runtime_error("Failed to open temporary preview file: " + path);
    }

    std::string header = "P6\n" + std::to_string(width) + " " + std::to_string(height) + "\n255\n";
    out.write(header.data(), static_cast<std::streamsize>(header.size()));
    out.write(reinterpret_cast<const char*>(rgb.data()), static_cast<std::streamsize>(rgb.size()));
    if (!out) {
        throw std::runtime_error("Failed to write temporary preview file: " + path);
    }
}

std::string getLowerExtension(const std::string& path) {
    size_t slashPos = path.find_last_of("/\\");
    size_t dotPos = path.find_last_of('.');
    if (dotPos == std::string::npos || (slashPos != std::string::npos && dotPos < slashPos)) {
        return "";
    }

    std::string ext = path.substr(dotPos);
    for (char& c : ext) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return ext;
}

std::string writeOutputImage(
    const std::string& outputPath,
    int width,
    int height,
    const std::vector<unsigned char>& rgb,
    int jpegQuality
) {
    std::string ext = getLowerExtension(outputPath);
    if (ext == ".png") {
        if (!stbi_write_png(outputPath.c_str(), width, height, 3, rgb.data(), width * 3)) {
            throw std::runtime_error("Failed to write PNG image: " + outputPath);
        }
        return "PNG";
    }
    if (ext == ".jpg" || ext == ".jpeg") {
        if (!stbi_write_jpg(outputPath.c_str(), width, height, 3, rgb.data(), jpegQuality)) {
            throw std::runtime_error("Failed to write JPEG image: " + outputPath);
        }
        return "JPEG";
    }
    if (ext == ".bmp") {
        if (!stbi_write_bmp(outputPath.c_str(), width, height, 3, rgb.data())) {
            throw std::runtime_error("Failed to write BMP image: " + outputPath);
        }
        return "BMP";
    }
    if (ext == ".tga") {
        if (!stbi_write_tga(outputPath.c_str(), width, height, 3, rgb.data())) {
            throw std::runtime_error("Failed to write TGA image: " + outputPath);
        }
        return "TGA";
    }
    if (ext == ".ppm") {
        writeBinaryPpm(outputPath, width, height, rgb);
        return "PPM";
    }

    throw std::runtime_error(
        "Unsupported output image format '" + ext +
        "' (supported: .png, .jpg, .jpeg, .bmp, .tga, .ppm)"
    );
}

void decompressImage(
    const std::string& inputRle,
    const std::string& outputPath,
    std::vector<unsigned char>* outReconstructedPixels = nullptr,
    int jpegQuality = 90
) {
    int width = 0, height = 0;
    double decodeMs = 0.0;
    std::vector<unsigned char> output = decodeToRgbBuffer(inputRle, width, height, &decodeMs);

    auto tWriteStart = std::chrono::steady_clock::now();
    std::string format = writeOutputImage(outputPath, width, height, output, jpegQuality);
    auto tWriteEnd = std::chrono::steady_clock::now();
    double writeMs = std::chrono::duration<double, std::milli>(tWriteEnd - tWriteStart).count();

    if (outReconstructedPixels) {
        *outReconstructedPixels = std::move(output);
    }

    std::cout << "Decompressed " << inputRle << " -> " << outputPath
              << " (" << width << "x" << height << ") | decode: "
              << std::fixed << std::setprecision(1) << decodeMs
              << " ms, " << format << " write: " << writeMs << " ms\n";
}

void viewImage(const std::string& inputRle) {
    int width = 0, height = 0;
    double decodeMs = 0.0;
    std::vector<unsigned char> rgb = decodeToRgbBuffer(inputRle, width, height, &decodeMs);

    auto tPpmStart = std::chrono::steady_clock::now();
    std::string tempPath = "/tmp/fft_rle_view_" + std::to_string(getpid()) + ".ppm";
    writeBinaryPpm(tempPath, width, height, rgb);
    auto tPpmEnd = std::chrono::steady_clock::now();
    double ppmMs = std::chrono::duration<double, std::milli>(tPpmEnd - tPpmStart).count();

    std::cout << "Decoded " << inputRle << " (" << width << "x" << height << ") in "
              << std::fixed << std::setprecision(1) << decodeMs
              << " ms (PPM write: " << ppmMs << " ms)\n";

    bool hasEog = (access("/usr/bin/eog", X_OK) == 0);

    pid_t pid = fork();
    if (pid < 0) {
        std::remove(tempPath.c_str());
        throw std::runtime_error("Failed to fork image viewer process.");
    }

    if (pid == 0) {
        if (hasEog) {
            char arg0[] = "eog";
            char arg1[] = "--new-instance";
            char* argv[] = {arg0, arg1, const_cast<char*>(tempPath.c_str()), nullptr};
            execvp("eog", argv);
        } else {
            char arg0[] = "xdg-open";
            char* argv[] = {arg0, const_cast<char*>(tempPath.c_str()), nullptr};
            execvp("xdg-open", argv);
        }
        _exit(127);
    }

    int status = 0;
    waitpid(pid, &status, 0);

    if (hasEog) {
        std::remove(tempPath.c_str());
    }

    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        std::remove(tempPath.c_str());
        throw std::runtime_error("Failed to launch image viewer for " + inputRle);
    }
}

void printQualityMetrics(
    const std::vector<unsigned char>& original,
    const std::vector<unsigned char>& reconstructed
) {
    if (original.size() != reconstructed.size() || original.empty()) {
        return;
    }

    double sumSqError = 0.0;
    for (size_t i = 0; i < original.size(); i++) {
        double diff = static_cast<double>(original[i]) - static_cast<double>(reconstructed[i]);
        sumSqError += diff * diff;
    }

    double mse = sumSqError / static_cast<double>(original.size());
    std::cout << std::fixed << std::setprecision(2);
    if (mse == 0.0) {
        std::cout << "  Quality: MSE = 0.00, PSNR = inf dB (lossless)\n";
    } else {
        double psnr = 10.0 * std::log10((255.0 * 255.0) / mse);
        std::cout << "  Quality: MSE = " << mse << ", PSNR = " << psnr << " dB\n";
    }
}

double parseKeepRatio(const char* arg) {
    char* end = nullptr;
    double value = std::strtod(arg, &end);
    if (!end || *end != '\0' || value <= 0.0 || value > 1.0) {
        throw std::runtime_error("Invalid keepRatio (expected a number in (0, 1]): " + std::string(arg));
    }
    return value;
}

int parseJpegQuality(const char* arg) {
    char* end = nullptr;
    long value = std::strtol(arg, &end, 10);
    if (!end || *end != '\0' || value < 1 || value > 100) {
        throw std::runtime_error("Invalid jpegQuality (expected an integer in [1, 100]): " + std::string(arg));
    }
    return static_cast<int>(value);
}

void printUsage(const char* prog) {
    std::cout << "Usage:\n"
              << "  " << prog << " [keepRatio]                                             "
              << "Round-trip input.png -> compressed.rle -> compressed.png (default keepRatio=0.1)\n"
              << "  " << prog << " compress <input-image> <output.rle> [keepRatio]         "
              << "Compress image (PNG/JPG/JPEG/BMP/TGA/GIF/PPM) to RLE Fourier format\n"
              << "  " << prog << " decompress <input.rle> <output-image> [jpegQuality]     "
              << "Decompress .rle to PNG/JPG/JPEG/BMP/TGA/PPM (default jpegQuality=90)\n"
              << "  " << prog << " view <input.rle>                                        "
              << "Decode in memory and open immediately in image viewer\n";
}

int main(int argc, char* argv[]) {
    try {
        if (argc == 1) {
            std::vector<unsigned char> original, reconstructed;
            compressImage("input.png", "compressed.rle", 0.1, &original);
            decompressImage("compressed.rle", "compressed.png", &reconstructed);
            printQualityMetrics(original, reconstructed);
            return 0;
        }

        std::string cmd = argv[1];
        if (cmd == "-h" || cmd == "--help") {
            printUsage(argv[0]);
            return 0;
        }

        if (cmd == "compress") {
            if (argc < 4 || argc > 5) {
                printUsage(argv[0]);
                return 1;
            }
            double keepRatio = (argc == 5) ? parseKeepRatio(argv[4]) : 0.1;
            compressImage(argv[2], argv[3], keepRatio);
            return 0;
        }

        if (cmd == "decompress") {
            if (argc < 4 || argc > 5) {
                printUsage(argv[0]);
                return 1;
            }
            int jpegQuality = (argc == 5) ? parseJpegQuality(argv[4]) : 90;
            decompressImage(argv[2], argv[3], nullptr, jpegQuality);
            return 0;
        }

        if (cmd == "view") {
            if (argc != 3) {
                printUsage(argv[0]);
                return 1;
            }
            viewImage(argv[2]);
            return 0;
        }

        if (argc == 2) {
            double keepRatio = parseKeepRatio(argv[1]);
            std::vector<unsigned char> original, reconstructed;
            compressImage("input.png", "compressed.rle", keepRatio, &original);
            decompressImage("compressed.rle", "compressed.png", &reconstructed);
            printQualityMetrics(original, reconstructed);
            return 0;
        }

        printUsage(argv[0]);
        return 1;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}
