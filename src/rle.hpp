#ifndef RLE_HPP
#define RLE_HPP

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>
#include "complex.hpp"

namespace RLE {
    enum class RunType : uint8_t {
        ZeroRun = 0,    // `count` consecutive zero coefficients (no values stored)
        RepeatRun = 1,  // `count` consecutive identical non-zero coefficients (1 value stored)
        LiteralRun = 2  // `count` consecutive non-zero coefficients (`count` values stored)
    };

    struct RunHeader {
        RunType type;
        uint32_t count;
    };

    struct EncodedChannel {
        std::vector<RunHeader> runs;
        std::vector<Complex> values;
        size_t originalSize = 0;
    };

    struct CompressedImage {
        int width = 0;
        int height = 0;
        int paddedWidth = 0;
        int paddedHeight = 0;
        EncodedChannel R;
        EncodedChannel G;
        EncodedChannel B;
    };

    uint16_t floatToHalf(float value);
    float halfToFloat(uint16_t half);

    EncodedChannel encode(const std::vector<Complex>& coefficients);
    std::vector<Complex> decode(const EncodedChannel& encoded);

    size_t rawByteSize(size_t coefficientCount);
    size_t serializedByteSize(const EncodedChannel& encoded);
    size_t serializedFileByteSize(const CompressedImage& image);

    void saveToFile(const std::string& filename, const CompressedImage& image);
    CompressedImage loadFromFile(const std::string& filename);
}

#endif
