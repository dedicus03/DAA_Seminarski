#include "rle.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>

namespace {
    constexpr char MAGIC[4] = {'R', 'L', 'E', 'F'};
    constexpr uint32_t FORMAT_VERSION = 2;
    constexpr size_t FILE_HEADER_BYTES = sizeof(MAGIC) + sizeof(uint32_t) + 4 * sizeof(int32_t);
    constexpr size_t CHANNEL_META_BYTES = 3 * sizeof(uint64_t) + sizeof(double);
    constexpr size_t RAW_COMPLEX_BYTES = 2 * sizeof(double);
    constexpr size_t HALF_COMPLEX_BYTES = 2 * sizeof(uint16_t);
    constexpr double HALF_TARGET_MAX = 32768.0;

    template <typename T>
    void writePOD(std::ofstream& out, const T& value) {
        out.write(reinterpret_cast<const char*>(&value), sizeof(T));
        if (!out) {
            throw std::runtime_error("Failed to write compressed RLE data.");
        }
    }

    template <typename T>
    void readPOD(std::ifstream& in, T& value) {
        in.read(reinterpret_cast<char*>(&value), sizeof(T));
        if (!in) {
            throw std::runtime_error("Failed to read compressed RLE data (unexpected EOF or I/O error).");
        }
    }

    size_t runHeaderByteSize(uint32_t count) {
        uint32_t v = (count > 0) ? (count - 1) : 0;
        size_t bytes = 1;
        v >>= 5;
        while (v != 0) {
            bytes++;
            v >>= 7;
        }
        return bytes;
    }

    // Packs 2-bit RunType + 1-bit continuation + 5-bit count-1 in byte 0,
    // followed by standard 7-bit varint continuation bytes if count > 32.
    void writeRunHeader(std::ofstream& out, const RLE::RunHeader& run) {
        if (run.count == 0) {
            throw std::runtime_error("Cannot serialize zero-length RLE run.");
        }

        uint32_t v = run.count - 1;
        uint8_t first = static_cast<uint8_t>(
            (static_cast<uint8_t>(run.type) << 6) | (v & 0x1Fu)
        );
        v >>= 5;
        if (v != 0) {
            first |= 0x20u;
        }
        writePOD(out, first);

        while (v != 0) {
            uint8_t byte = static_cast<uint8_t>(v & 0x7Fu);
            v >>= 7;
            if (v != 0) {
                byte |= 0x80u;
            }
            writePOD(out, byte);
        }
    }

    RLE::RunHeader readRunHeader(std::ifstream& in) {
        uint8_t first = 0;
        readPOD(in, first);

        uint8_t rawType = static_cast<uint8_t>((first >> 6) & 0x03u);
        if (rawType > static_cast<uint8_t>(RLE::RunType::LiteralRun)) {
            throw std::runtime_error("Invalid RLE run type in compressed file.");
        }

        uint64_t v = static_cast<uint64_t>(first & 0x1Fu);
        if ((first & 0x20u) != 0) {
            unsigned int shift = 5;
            while (true) {
                if (shift > 33) {
                    throw std::runtime_error("Corrupted varint run length in compressed file.");
                }
                uint8_t byte = 0;
                readPOD(in, byte);
                v |= static_cast<uint64_t>(byte & 0x7Fu) << shift;
                if (v > static_cast<uint64_t>(std::numeric_limits<uint32_t>::max()) - 1) {
                    throw std::runtime_error("Run length overflow in compressed file.");
                }
                shift += 7;
                if ((byte & 0x80u) == 0) {
                    break;
                }
            }
        }

        return {static_cast<RLE::RunType>(rawType), static_cast<uint32_t>(v + 1)};
    }

    void appendRun(
        RLE::EncodedChannel& encoded,
        RLE::RunType type,
        size_t count,
        const Complex* dataPtr
    ) {
        const size_t maxChunk = std::numeric_limits<uint32_t>::max();
        size_t offset = 0;

        while (count > 0) {
            uint32_t chunk = static_cast<uint32_t>(std::min(count, maxChunk));
            encoded.runs.push_back({type, chunk});

            if (type == RLE::RunType::RepeatRun) {
                encoded.values.push_back(*dataPtr);
            } else if (type == RLE::RunType::LiteralRun) {
                encoded.values.insert(
                    encoded.values.end(),
                    dataPtr + offset,
                    dataPtr + offset + chunk
                );
            }

            offset += chunk;
            count -= chunk;
        }
    }

    void writeChannel(std::ofstream& out, const RLE::EncodedChannel& channel) {
        uint64_t originalSize = static_cast<uint64_t>(channel.originalSize);
        uint64_t runCount = static_cast<uint64_t>(channel.runs.size());
        uint64_t valueCount = static_cast<uint64_t>(channel.values.size());

        double maxAbs = 0.0;
        for (const auto& z : channel.values) {
            maxAbs = std::max(maxAbs, std::fabs(z.real_part()));
            maxAbs = std::max(maxAbs, std::fabs(z.imaginary_part()));
        }
        double scale = (maxAbs > 0.0) ? (maxAbs / HALF_TARGET_MAX) : 1.0;

        writePOD(out, originalSize);
        writePOD(out, runCount);
        writePOD(out, valueCount);
        writePOD(out, scale);

        for (const auto& run : channel.runs) {
            writeRunHeader(out, run);
        }

        for (const auto& z : channel.values) {
            uint16_t hReal = RLE::floatToHalf(static_cast<float>(z.real_part() / scale));
            uint16_t hImag = RLE::floatToHalf(static_cast<float>(z.imaginary_part() / scale));
            writePOD(out, hReal);
            writePOD(out, hImag);
        }
    }

    RLE::EncodedChannel readChannel(std::ifstream& in) {
        uint64_t originalSize = 0;
        uint64_t runCount = 0;
        uint64_t valueCount = 0;
        double scale = 0.0;

        readPOD(in, originalSize);
        readPOD(in, runCount);
        readPOD(in, valueCount);
        readPOD(in, scale);

        if (!(scale > 0.0) || !std::isfinite(scale)) {
            throw std::runtime_error("Invalid channel scale factor in compressed file.");
        }

        RLE::EncodedChannel channel;
        channel.originalSize = static_cast<size_t>(originalSize);
        channel.runs.resize(static_cast<size_t>(runCount));
        channel.values.resize(static_cast<size_t>(valueCount));

        for (size_t i = 0; i < channel.runs.size(); i++) {
            channel.runs[i] = readRunHeader(in);
        }

        for (size_t i = 0; i < channel.values.size(); i++) {
            uint16_t hReal = 0;
            uint16_t hImag = 0;
            readPOD(in, hReal);
            readPOD(in, hImag);

            double real = static_cast<double>(RLE::halfToFloat(hReal)) * scale;
            double imag = static_cast<double>(RLE::halfToFloat(hImag)) * scale;
            channel.values[i] = Complex(real, imag);
        }

        return channel;
    }
}

namespace RLE {
    uint16_t floatToHalf(float value) {
        uint32_t bits = 0;
        std::memcpy(&bits, &value, sizeof(bits));

        uint16_t sign = static_cast<uint16_t>((bits >> 16) & 0x8000u);
        int32_t exp = static_cast<int32_t>((bits >> 23) & 0xFFu) - 127 + 15;
        uint32_t mant = bits & 0x007FFFFFu;

        if (exp >= 31) {
            return static_cast<uint16_t>(sign | 0x7BFFu);
        }

        if (exp <= 0) {
            if (exp < -10) {
                return 0;
            }
            mant |= 0x00800000u;
            uint32_t shift = static_cast<uint32_t>(14 - exp);
            uint32_t halfMant = mant >> shift;
            uint32_t remMask = (1u << shift) - 1u;
            uint32_t roundBit = 1u << (shift - 1u);
            uint32_t rem = mant & remMask;

            if (rem > roundBit || (rem == roundBit && (halfMant & 1u))) {
                halfMant++;
            }
            if (halfMant == 0) {
                return 0;
            }
            return static_cast<uint16_t>(sign | halfMant);
        }

        uint32_t halfMant = mant >> 13;
        uint32_t rem = mant & 0x1FFFu;
        if (rem > 0x1000u || (rem == 0x1000u && (halfMant & 1u))) {
            halfMant++;
            if (halfMant == 0x0400u) {
                halfMant = 0;
                exp++;
                if (exp >= 31) {
                    return static_cast<uint16_t>(sign | 0x7BFFu);
                }
            }
        }

        return static_cast<uint16_t>(sign | (static_cast<uint32_t>(exp) << 10) | halfMant);
    }

    float halfToFloat(uint16_t half) {
        uint32_t sign = static_cast<uint32_t>(half & 0x8000u) << 16;
        uint32_t exp = (half >> 10) & 0x1Fu;
        uint32_t mant = half & 0x03FFu;
        uint32_t bits = 0;

        if (exp == 0) {
            if (mant == 0) {
                bits = sign;
            } else {
                uint32_t floatExp = 127 - 14;
                while ((mant & 0x0400u) == 0) {
                    mant <<= 1;
                    floatExp--;
                }
                mant &= 0x03FFu;
                bits = sign | (floatExp << 23) | (mant << 13);
            }
        } else if (exp == 31) {
            bits = sign | 0x7F800000u | (mant << 13);
        } else {
            uint32_t floatExp = exp - 15 + 127;
            bits = sign | (floatExp << 23) | (mant << 13);
        }

        float result = 0.0f;
        std::memcpy(&result, &bits, sizeof(result));
        return result;
    }

    EncodedChannel encode(const std::vector<Complex>& coefficients) {
        EncodedChannel encoded;
        encoded.originalSize = coefficients.size();

        const Complex zero(0.0, 0.0);
        const size_t n = coefficients.size();
        size_t i = 0;

        while (i < n) {
            if (coefficients[i] == zero) {
                size_t start = i;
                while (i < n && coefficients[i] == zero) {
                    i++;
                }
                appendRun(encoded, RunType::ZeroRun, i - start, nullptr);
            } else if (i + 1 < n && coefficients[i + 1] == coefficients[i]) {
                const Complex& value = coefficients[i];
                size_t start = i;
                while (i < n && coefficients[i] == value) {
                    i++;
                }
                appendRun(encoded, RunType::RepeatRun, i - start, &value);
            } else {
                size_t start = i;
                while (i < n && !(coefficients[i] == zero)) {
                    if (i + 1 < n && coefficients[i + 1] == coefficients[i]) {
                        break;
                    }
                    i++;
                }
                appendRun(encoded, RunType::LiteralRun, i - start, &coefficients[start]);
            }
        }

        return encoded;
    }

    std::vector<Complex> decode(const EncodedChannel& encoded) {
        std::vector<Complex> coefficients;
        coefficients.reserve(encoded.originalSize);

        const Complex zero(0.0, 0.0);
        size_t valueIndex = 0;

        for (const auto& run : encoded.runs) {
            if (run.count == 0) {
                throw std::runtime_error("Corrupted RLE stream: zero-length run.");
            }

            switch (run.type) {
                case RunType::ZeroRun:
                    coefficients.insert(coefficients.end(), run.count, zero);
                    break;

                case RunType::RepeatRun:
                    if (valueIndex >= encoded.values.size()) {
                        throw std::runtime_error("Corrupted RLE stream: missing value for RepeatRun.");
                    }
                    coefficients.insert(coefficients.end(), run.count, encoded.values[valueIndex]);
                    valueIndex++;
                    break;

                case RunType::LiteralRun:
                    if (run.count > encoded.values.size() - valueIndex) {
                        throw std::runtime_error("Corrupted RLE stream: missing values for LiteralRun.");
                    }
                    coefficients.insert(
                        coefficients.end(),
                        encoded.values.begin() + static_cast<std::ptrdiff_t>(valueIndex),
                        encoded.values.begin() + static_cast<std::ptrdiff_t>(valueIndex + run.count)
                    );
                    valueIndex += run.count;
                    break;

                default:
                    throw std::runtime_error("Corrupted RLE stream: unknown RunType.");
            }
        }

        if (valueIndex != encoded.values.size()) {
            throw std::runtime_error("Corrupted RLE stream: unconsumed values remain.");
        }

        if (coefficients.size() != encoded.originalSize) {
            throw std::runtime_error("Corrupted RLE stream: decoded size does not match originalSize.");
        }

        return coefficients;
    }

    size_t rawByteSize(size_t coefficientCount) {
        return coefficientCount * RAW_COMPLEX_BYTES;
    }

    size_t serializedByteSize(const EncodedChannel& encoded) {
        size_t headerBytes = 0;
        for (const auto& run : encoded.runs) {
            headerBytes += runHeaderByteSize(run.count);
        }
        return CHANNEL_META_BYTES
             + headerBytes
             + encoded.values.size() * HALF_COMPLEX_BYTES;
    }

    size_t serializedFileByteSize(const CompressedImage& image) {
        return FILE_HEADER_BYTES
             + serializedByteSize(image.R)
             + serializedByteSize(image.G)
             + serializedByteSize(image.B);
    }

    void saveToFile(const std::string& filename, const CompressedImage& image) {
        std::ofstream out(filename, std::ios::binary);
        if (!out.is_open()) {
            throw std::runtime_error("Cannot open output file for writing: " + filename);
        }

        out.write(MAGIC, sizeof(MAGIC));
        if (!out) {
            throw std::runtime_error("Failed to write file header.");
        }

        writePOD(out, FORMAT_VERSION);
        writePOD(out, static_cast<int32_t>(image.width));
        writePOD(out, static_cast<int32_t>(image.height));
        writePOD(out, static_cast<int32_t>(image.paddedWidth));
        writePOD(out, static_cast<int32_t>(image.paddedHeight));

        writeChannel(out, image.R);
        writeChannel(out, image.G);
        writeChannel(out, image.B);
    }

    CompressedImage loadFromFile(const std::string& filename) {
        std::ifstream in(filename, std::ios::binary);
        if (!in.is_open()) {
            throw std::runtime_error("Cannot open compressed file for reading: " + filename);
        }

        char magic[4] = {};
        in.read(magic, sizeof(magic));
        if (!in || std::memcmp(magic, MAGIC, sizeof(MAGIC)) != 0) {
            throw std::runtime_error("Invalid compressed file format (bad magic header).");
        }

        uint32_t version = 0;
        readPOD(in, version);
        if (version != FORMAT_VERSION) {
            throw std::runtime_error("Unsupported compressed file format version.");
        }

        int32_t width = 0;
        int32_t height = 0;
        int32_t paddedWidth = 0;
        int32_t paddedHeight = 0;

        readPOD(in, width);
        readPOD(in, height);
        readPOD(in, paddedWidth);
        readPOD(in, paddedHeight);

        if (width <= 0 || height <= 0 || paddedWidth < width || paddedHeight < height) {
            throw std::runtime_error("Invalid image dimensions in compressed file.");
        }

        CompressedImage image;
        image.width = width;
        image.height = height;
        image.paddedWidth = paddedWidth;
        image.paddedHeight = paddedHeight;
        image.R = readChannel(in);
        image.G = readChannel(in);
        image.B = readChannel(in);

        const size_t halfWidth = static_cast<size_t>(paddedWidth / 2 + 1);
        const size_t expectedSize = halfWidth * static_cast<size_t>(paddedHeight);
        if (image.R.originalSize != expectedSize ||
            image.G.originalSize != expectedSize ||
            image.B.originalSize != expectedSize) {
            throw std::runtime_error("Channel size mismatch in compressed file.");
        }

        return image;
    }
}
