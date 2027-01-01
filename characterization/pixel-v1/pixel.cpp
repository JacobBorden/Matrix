#include "bitmap.hpp"
#include "bitmap/bitmap.h"
#include "safe_math.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
using Image = Matrix::Matrix<Pixel>;

static_assert(std::is_same_v<decltype(std::declval<Image&>().at(0, 0)), Pixel&>);
static_assert(std::is_same_v<decltype(std::declval<const Image&>().at(0, 0)), Pixel>);

constexpr Pixel clear{};
constexpr Pixel a{1, 23, 45, 67};
constexpr Pixel b{89, 101, 123, 145};
constexpr Pixel c{167, 189, 201, 223};
constexpr Pixel d{245, 254, 0, 255};
constexpr Pixel fill{31, 62, 93, 124};
constexpr Pixel changed{17, 34, 51, 68};

int passed = 0;
int failed = 0;

void check(bool condition, std::string_view label)
{
    if (condition) {
        ++passed;
    } else {
        ++failed;
        std::cerr << "FAIL " << label << '\n';
    }
}

bool equal(Pixel lhs, Pixel rhs)
{
    return lhs.blue == rhs.blue && lhs.green == rhs.green
        && lhs.red == rhs.red && lhs.alpha == rhs.alpha;
}

template <std::size_t Rows, std::size_t Cols>
bool matches(const Image& image, const Pixel (&expected)[Rows][Cols])
{
    if (image.rows() != Rows || image.cols() != Cols
        || image.size() != Rows * Cols || image.capacity() != Rows || image.empty()) {
        return false;
    }
    for (std::size_t row = 0; row < Rows; ++row) {
        for (std::size_t col = 0; col < Cols; ++col) {
            if (!equal(image.at(row, col), expected[row][col])) {
                return false;
            }
        }
    }
    return true;
}

bool is_empty(const Image& image)
{
    return image.empty() && image.rows() == 0 && image.cols() == 0
        && image.size() == 0 && image.capacity() == 0;
}

enum class Rows24 { packed, bmp_padded };

// The caller selects the row layout at the handoff. File::Open strips disk
// padding, while the legacy in-memory converter expects BMP-aligned rows.
Image decode_24bit(const Bitmap::File& file, Rows24 layout)
{
    const auto& info = file.bitmapInfoHeader;
    std::uint32_t rows = 0;
    std::uint32_t disk_size = 0;
    if (info.biWidth <= 0 || info.biBitCount != 24 || info.biCompression != 0
        || !BmpTool::SafeMath::getSafeAbsoluteHeight(info.biHeight, rows)
        || !BmpTool::SafeMath::computePixelDataSize(
            static_cast<std::uint32_t>(info.biWidth), rows, 24, disk_size)) {
        return {};
    }

    // The checked disk size bounds the packed size as well.
    const auto cols = static_cast<std::size_t>(info.biWidth);
    constexpr std::size_t bytes_per_pixel = 3;
    const auto stride = layout == Rows24::packed ? cols * bytes_per_pixel : disk_size / rows;
    if (file.bitmapData.size() != rows * stride) {
        return {};
    }

    Image image(rows, cols);
    for (std::size_t row = 0; row < rows; ++row) {
        auto offset = row * stride;
        for (std::size_t col = 0; col < cols; ++col) {
            image.at(row, col) = Pixel{file.bitmapData[offset], file.bitmapData[offset + 1],
                                       file.bitmapData[offset + 2], 255};
            offset += bytes_per_pixel;
        }
    }
    return image;
}

enum class Orientation { top_down, bottom_up };

// Only the logical input adapter changes row order. Bitmap keeps physical rows.
Image logical_24bit(const Bitmap::File& file, std::size_t stride, Orientation orientation)
{
    const auto& info = file.bitmapInfoHeader;
    std::uint32_t padded_stride = 0;
    if (info.biWidth <= 0 || (info.biHeight < 0) != (orientation == Orientation::top_down)
        || !BmpTool::SafeMath::computeRowStride(info.biWidth, 24, padded_stride)) {
        return {};
    }
    const auto packed_stride = static_cast<std::size_t>(info.biWidth) * 3;
    if (stride != packed_stride && stride != padded_stride) {
        return {};
    }

    const auto layout = stride == packed_stride ? Rows24::packed : Rows24::bmp_padded;
    Image image = decode_24bit(file, layout);
    if (orientation == Orientation::bottom_up) {
        for (std::size_t row = 0; row < image.rows() / 2; ++row) {
            for (std::size_t col = 0; col < image.cols(); ++col) {
                std::swap(image.at(row, col), image.at(image.rows() - 1 - row, col));
            }
        }
    }
    return image;
}

// Pixel stores BGRA. The public tensor exporters consume packed RGB(A) in
// the supplied row order, so pass the logical rows without a second flip.
BmpTool::Bitmap tensor_input(const Image& image)
{
    BmpTool::Bitmap input{static_cast<std::uint32_t>(image.cols()),
                          static_cast<std::uint32_t>(image.rows()), 32, {}};
    input.data.reserve(4 * image.size());
    for (std::size_t row = 0; row < image.rows(); ++row) {
        for (std::size_t col = 0; col < image.cols(); ++col) {
            const auto pixel = image.at(row, col);
            input.data.insert(input.data.end(), {pixel.red, pixel.green, pixel.blue, pixel.alpha});
        }
    }
    return input;
}

template <std::size_t Rows, std::size_t Cols>
void check_tensor_exports(const Image& image, const Pixel (&expected)[Rows][Cols],
                          const Image* flipped = nullptr)
{
    constexpr auto pixels = Rows * Cols;
    using Tensor = std::array<float, 3 * pixels>;
    Tensor chw{}, hwc{};
    // Match the pin's float reciprocal multiplication, including its rounding.
    constexpr float scale = 1.0f / 255.0f;
    for (std::size_t row = 0; row < Rows; ++row) {
        for (std::size_t col = 0; col < Cols; ++col) {
            const auto pixel = expected[row][col];
            const auto i = row * Cols + col;
            chw[i] = hwc[3 * i] = pixel.red * scale;
            chw[pixels + i] = hwc[3 * i + 1] = pixel.green * scale;
            chw[2 * pixels + i] = hwc[3 * i + 2] = pixel.blue * scale;
        }
    }

    const auto input = tensor_input(image);
    const bool shape = input.w == Cols && input.h == Rows;
    Tensor planar{}, interleaved{};
    planar.fill(-1.0f);
    interleaved.fill(-1.0f);
    check(shape && BmpTool::exportPlanarFloat(input, planar) && planar == chw,
          "planar RGB tensor matches the top-down CHW golden");
    check(shape && BmpTool::exportInterleavedFloat(input, interleaved) && interleaved == hwc,
          "interleaved RGB tensor matches the top-down HWC golden");

    if (flipped) {
        const auto reversed = tensor_input(*flipped);
        const bool same_shape = reversed.w == Cols && reversed.h == Rows;
        auto reversed_chw = chw;
        auto reversed_hwc = hwc;
        for (std::size_t row = 0; row < Rows / 2; ++row) {
            const auto top = row * Cols;
            const auto bottom = (Rows - 1 - row) * Cols;
            std::swap_ranges(reversed_hwc.begin() + 3 * top, reversed_hwc.begin() + 3 * (top + Cols),
                             reversed_hwc.begin() + 3 * bottom);
            for (std::size_t channel = 0; channel < 3; ++channel) {
                const auto plane = reversed_chw.begin() + channel * pixels;
                std::swap_ranges(plane + top, plane + top + Cols, plane + bottom);
            }
        }
        planar.fill(-1.0f);
        interleaved.fill(-1.0f);
        check(same_shape && BmpTool::exportPlanarFloat(reversed, planar)
                  && planar != chw && planar == reversed_chw,
              "valid reversed rows flip each RGB plane and fail the CHW golden");
        check(same_shape && BmpTool::exportInterleavedFloat(reversed, interleaved)
                  && interleaved != hwc && interleaved == reversed_hwc,
              "valid reversed rows flip whole RGB rows and fail the HWC golden");
    }
}

void check_logical_24bit(const Bitmap::File& file, std::size_t stride, Orientation orientation)
{
    constexpr Pixel expected[][3]{
        {{1, 23, 45, 255}, {89, 101, 123, 255}, {13, 29, 53, 255}},
        {{167, 189, 201, 255}, {245, 254, 0, 255}, {71, 97, 113, 255}},
    };
    const auto original = file.bitmapData;
    const auto logical = logical_24bit(file, stride, orientation);
    check(matches(logical, expected) && file.bitmapData == original,
          "logical input starts at the top left and preserves the physical bytes");

    const auto opposite = orientation == Orientation::top_down
        ? Orientation::bottom_up : Orientation::top_down;
    check(is_empty(logical_24bit(file, stride, opposite)),
          "logical input rejects orientation inconsistent with signed height");
    check(is_empty(logical_24bit(file, stride + 1, orientation)),
          "logical input rejects an unsupported byte stride");
    check(is_empty(logical_24bit(file, stride == 9 ? 12 : 9, orientation)),
          "logical input rejects a valid stride for the wrong payload");

    // Swap the two physical rows without changing the header. A decoder that
    // rejects this valid shape must not pass the reversal control either.
    auto reversed = file;
    auto& bytes = reversed.bitmapData;
    std::rotate(bytes.begin(), bytes.begin() + bytes.size() / 2, bytes.end());
    const auto flipped = logical_24bit(reversed, stride, orientation);
    check(flipped.rows() == 2 && flipped.cols() == 3 && !matches(flipped, expected)
              && equal(flipped.at(0, 0), expected[1][0]) && equal(flipped.at(1, 0), expected[0][0]),
          "deliberate row reversal fails the logical pixel golden");

    check_tensor_exports(logical, expected, &flipped);

    // The pinned 32-bit in-memory path preserves matrix row order. Normalize
    // once before the crop, without reinterpreting intermediate BMP heights.
    auto crop = CropImage(CreateBitmapFromMatrix(logical), 1, 0, 2, 2);
    constexpr Pixel cropped[][2]{{expected[0][1], expected[0][2]},
                                 {expected[1][1], expected[1][2]}};
    check(crop.IsValid() && matches(CreateMatrixFromBitmap(crop), cropped),
          "logical crop keeps the right two columns in top-down order");

    auto resize = ResizeBilinearImage(crop, 3, 3);
    constexpr Pixel resized[][3]{
        {cropped[0][0], {51, 65, 88, 255}, cropped[0][1]},
        {{167, 178, 62, 255}, {105, 120, 72, 255}, {42, 63, 83, 255}},
        {cropped[1][0], {158, 176, 57, 255}, cropped[1][1]},
    };
    const auto result = resize.IsValid() ? CreateMatrixFromBitmap(resize) : Image{};
    check(resize.IsValid() && matches(result, resized),
          "bilinear resize preserves corners and rounds every interpolated channel");
    check_tensor_exports(result, resized);
}

template <std::size_t Cols>
void check_narrow_24bit_layout(const Pixel (&expected)[2][Cols],
                               const std::vector<std::uint8_t>& packed,
                               const std::vector<std::uint8_t>& padded)
{
    Bitmap::File input;
    input.bitmapInfoHeader.biWidth = Cols;
    input.bitmapInfoHeader.biHeight = -2;
    input.bitmapInfoHeader.biBitCount = 24;

    input.bitmapData = packed;
    check(matches(decode_24bit(input, Rows24::packed), expected) && input.bitmapData == packed,
          "narrow packed rows preserve pixels and input bytes");
    check(is_empty(decode_24bit(input, Rows24::bmp_padded)),
          "narrow packed rows are rejected as padded");

    input.bitmapData = padded;
    check(matches(decode_24bit(input, Rows24::bmp_padded), expected) && input.bitmapData == padded,
          "narrow padded rows skip every sentinel and preserve input bytes");
    check(is_empty(decode_24bit(input, Rows24::packed)),
          "narrow padded rows are rejected as packed");
}

void check_narrow_24bit_layouts()
{
    const Pixel one_col[][1]{{{1, 23, 45, 255}}, {{167, 189, 201, 255}}};
    check_narrow_24bit_layout(one_col,
        {1, 23, 45, 167, 189, 201},
        {1, 23, 45, 240, 167, 189, 201, 241});

    const Pixel two_cols[][2]{{{1, 23, 45, 255}, {89, 101, 123, 255}},
                             {{167, 189, 201, 255}, {245, 254, 0, 255}}};
    check_narrow_24bit_layout(two_cols,
        {1, 23, 45, 89, 101, 123, 167, 189, 201, 245, 254, 0},
        {1, 23, 45, 89, 101, 123, 240, 241, 167, 189, 201, 245, 254, 0, 242, 243});
}

void check_24bit_metadata()
{
    const Pixel expected[][3]{{{1, 23, 45, 255}, {89, 101, 123, 255}, {13, 29, 53, 255}}};
    for (const auto layout : {Rows24::packed, Rows24::bmp_padded}) {
        Bitmap::File input;
        auto& info = input.bitmapInfoHeader;
        info.biWidth = 3;
        info.biHeight = -1;
        info.biBitCount = 24;
        input.bitmapData = {1, 23, 45, 89, 101, 123, 13, 29, 53};
        if (layout == Rows24::bmp_padded) {
            input.bitmapData.insert(input.bitmapData.end(), {240, 241, 242});
        }

        info.biSizeImage = 1;
        check(matches(decode_24bit(input, layout), expected),
              "24-bit import accepts an exact payload despite a stale declared disk size");

        const auto rejects_metadata = [&](auto field, auto value, std::string_view label) {
            auto malformed = input;
            malformed.bitmapInfoHeader.*field = value;
            check(is_empty(decode_24bit(malformed, layout)), label);
        };
        using Info = std::remove_reference_t<decltype(info)>;
        rejects_metadata(&Info::biWidth, 0, "24-bit import rejects zero width");
        rejects_metadata(&Info::biWidth, -3, "24-bit import rejects negative width");
        rejects_metadata(&Info::biWidth, 65537, "24-bit import rejects width beyond the pinned limit");
        rejects_metadata(&Info::biHeight, 0, "24-bit import rejects zero height");
        rejects_metadata(&Info::biHeight, std::numeric_limits<std::int32_t>::min(),
                         "24-bit import rejects the unrepresentable absolute height");
        rejects_metadata(&Info::biHeight, -65537, "24-bit import rejects height beyond the pinned limit");
        rejects_metadata(&Info::biBitCount, 32, "24-bit import rejects 32-bit metadata");
        rejects_metadata(&Info::biCompression, 1, "24-bit import rejects compressed metadata");

        input.bitmapData.pop_back();
        info.biSizeImage = static_cast<std::uint32_t>(input.bitmapData.size());
        check(is_empty(decode_24bit(input, layout)),
              "24-bit import rejects a short payload even when the declared size matches it");
    }
}

auto row_storage(Image& image)
{
    return std::array{&image.at(0, 0), &image.at(1, 0)};
}

void check_bitmap_conversion()
{
    constexpr Pixel e{13, 29, 53, 255};
    constexpr Pixel f{71, 97, 113, 255};
    const Pixel first_row[][3]{{{1, 23, 45, 255}, {89, 101, 123, 255}, e},
                               {{167, 189, 201, 255}, {245, 254, 0, 255}, f}};
    const Pixel last_row[][3]{{{167, 189, 201, 255}, {245, 254, 0, 255}, f},
                              {{1, 23, 45, 255}, {89, 101, 123, 255}, e}};

    Bitmap::File input;
    input.bitmapInfoHeader.biWidth = 3;
    input.bitmapInfoHeader.biHeight = -2;
    input.bitmapInfoHeader.biBitCount = 24;
    input.bitmapData = {1, 23, 45, 89, 101, 123, 13, 29, 53, 240, 241, 242,
                        167, 189, 201, 245, 254, 0, 71, 97, 113, 243, 244, 245};
    check(matches(CreateMatrixFromBitmap(input), first_row),
          "24-bit top-down input retains stored rows and skips padding");
    const auto padded = input.bitmapData;
    check(matches(decode_24bit(input, Rows24::bmp_padded), first_row)
              && input.bitmapData == padded,
          "bounded padded import skips sentinel bytes and preserves top-down row order");
    check_logical_24bit(input, 12, Orientation::top_down);
    check(is_empty(decode_24bit(input, Rows24::packed)),
          "packed import rejects a padded payload when row strides differ");

    input.bitmapInfoHeader.biHeight = 2;
    input.bitmapData = {167, 189, 201, 245, 254, 0, 71, 97, 113, 243, 244, 245,
                        1, 23, 45, 89, 101, 123, 13, 29, 53, 240, 241, 242};
    check(matches(CreateMatrixFromBitmap(input), last_row),
          "24-bit bottom-up input retains stored rows and skips padding");
    check(matches(decode_24bit(input, Rows24::bmp_padded), last_row),
          "bounded padded import preserves bottom-up physical row order");
    check_logical_24bit(input, 12, Orientation::bottom_up);
    input.bitmapData.pop_back();
    check(is_empty(CreateMatrixFromBitmap(input)),
          "24-bit input missing a byte of final row padding yields an empty matrix");
    check(is_empty(decode_24bit(input, Rows24::bmp_padded)),
          "bounded padded import rejects an incomplete final row");

    Image image(2, 3);
    const Pixel expected[][3]{{a, b, e}, {c, d, f}};
    for (std::size_t row = 0; row < 2; ++row) {
        for (std::size_t col = 0; col < 3; ++col) {
            image.at(row, col) = expected[row][col];
        }
    }
    Bitmap::File output = CreateBitmapFromMatrix(image);
    const auto& info = output.bitmapInfoHeader;
    check(output.IsValid() && info.biSize == 40 && info.biWidth == 3 && info.biHeight == 2
              && info.biPlanes == 1 && info.biBitCount == 32 && info.biCompression == 0
              && info.biSizeImage == 24,
          "output has a positive-height uncompressed 32-bit info header");
    const auto& file = output.bitmapFileHeader;
    check(file.bfType == 0x4D42 && file.bfOffBits == 54 && file.bfSize == 78
              && file.bfReserved1 == 0 && file.bfReserved2 == 0,
          "output file header has the expected signature, size and pixel offset");
    const std::vector<std::uint8_t> bytes{1, 23, 45, 67, 89, 101, 123, 145, 13, 29, 53, 255,
                                          167, 189, 201, 223, 245, 254, 0, 255, 71, 97, 113, 255};
    check(output.bitmapData == bytes, "output stores exact BGRA bytes in matrix row order");
    check(matches(CreateMatrixFromBitmap(output), expected) && matches(image, expected),
          "32-bit round trip preserves every channel and leaves source pixels intact");
}

// Only synthetic grayscale is projected to one plane. No RGB-to-gray policy
// is implied. The discarded left column makes an incorrect crop observable.
bool export_gray_fixture(const std::string& path, Orientation orientation, bool reverse)
{
    constexpr std::array<std::uint8_t, 9> top{251, 251, 251, 0, 0, 0, 56, 56, 56};
    constexpr std::array<std::uint8_t, 9> bottom{3, 3, 3, 168, 168, 168, 224, 224, 224};
    const bool top_down = orientation == Orientation::top_down;
    const auto rows = top_down != reverse ? std::array{top, bottom} : std::array{bottom, top};
    Bitmap::File source;
    source.bitmapInfoHeader.biSize = 40;
    source.bitmapInfoHeader.biWidth = 3;
    source.bitmapInfoHeader.biHeight = top_down ? -2 : 2;
    source.bitmapInfoHeader.biPlanes = 1;
    source.bitmapInfoHeader.biBitCount = 24;
    for (const auto& row : rows) {
        source.bitmapData.insert(source.bitmapData.end(), row.begin(), row.end());
    }
    source.SetValid();

    Bitmap::File reopened;
    const auto physical = source.bitmapData;
    if (!source.SaveAs(path) || !reopened.Open(path) || !reopened.IsValid()
        || reopened.bitmapData != physical) {
        return false;
    }
    const auto logical = logical_24bit(reopened, 9, orientation);
    if (logical.rows() != 2 || logical.cols() != 3 || reopened.bitmapData != physical) {
        return false;
    }
    auto crop = CropImage(CreateBitmapFromMatrix(logical), 1, 0, 2, 2);
    if (!crop.IsValid()) {
        return false;
    }
    auto resized = ResizeBilinearImage(crop, 28, 28);
    if (!resized.IsValid()) {
        return false;
    }
    const auto input = tensor_input(CreateMatrixFromBitmap(resized));
    constexpr std::size_t pixels = 28 * 28;
    std::array<float, 3 * pixels> planar{}, interleaved{};
    planar.fill(-1.0f);
    interleaved.fill(-2.0f);
    if (input.w != 28 || input.h != 28 || !BmpTool::exportPlanarFloat(input, planar)
        || !BmpTool::exportInterleavedFloat(input, interleaved)) {
        return false;
    }
    for (std::size_t i = 0; i < pixels; ++i) {
        for (std::size_t channel = 0; channel < 3; ++channel) {
            if (planar[channel * pixels + i] != planar[i]
                || interleaved[3 * i + channel] != planar[i]) {
                return false;
            }
        }
    }

    // Native floats only cross between two executables on the same host.
    std::ofstream output(path + ".f32", std::ios::binary);
    output.write(reinterpret_cast<const char*>(planar.data()), pixels * sizeof(float));
    output.close();
    return output.good();
}

void check_bitmap_24bit_file(const char* path, bool top_down)
{
    // SaveAs takes tightly packed pixels in physical row order.
    constexpr std::array<std::uint8_t, 9> top{1, 23, 45, 89, 101, 123, 13, 29, 53};
    constexpr std::array<std::uint8_t, 9> bottom{167, 189, 201, 245, 254, 0, 71, 97, 113};
    const std::array rows = top_down ? std::array{top, bottom} : std::array{bottom, top};
    std::vector<std::uint8_t> packed;
    for (const auto& row : rows) {
        packed.insert(packed.end(), row.begin(), row.end());
    }

    const int height = top_down ? -2 : 2;
    Bitmap::File source;
    source.bitmapInfoHeader.biSize = 40;
    source.bitmapInfoHeader.biWidth = 3;
    source.bitmapInfoHeader.biHeight = height;
    source.bitmapInfoHeader.biPlanes = 1;
    source.bitmapInfoHeader.biBitCount = 24;
    source.bitmapData = packed;
    source.SetValid();
    check(source.SaveAs(path), top_down ? "save top-down 24-bit file from packed rows"
                                        : "save bottom-up 24-bit file from packed rows");

    constexpr std::array<std::uint8_t, 4> negative_height{254, 255, 255, 255};
    constexpr std::array<std::uint8_t, 4> positive_height{2, 0, 0, 0};
    const auto& height_bytes = top_down ? negative_height : positive_height;
    std::vector<std::uint8_t> expected{
        // File header: 78 bytes in total, pixel data at offset 54.
        0x42, 0x4D, 78, 0, 0, 0, 0, 0, 0, 0, 54, 0, 0, 0,
        // Info header: width 3, signed height, 24 bpp, 24 stored image bytes.
        40, 0, 0, 0, 3, 0, 0, 0,
        height_bytes[0], height_bytes[1], height_bytes[2], height_bytes[3],
        1, 0, 24, 0,
        0, 0, 0, 0, 24, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0,
    };
    for (const auto& row : rows) {
        expected.insert(expected.end(), row.begin(), row.end());
        expected.insert(expected.end(), 3, 0);
    }
    std::ifstream file(path, std::ios::binary);
    const std::vector<std::uint8_t> actual(std::istreambuf_iterator<char>{file},
                                           std::istreambuf_iterator<char>{});
    check(file.is_open() && actual == expected, "disk header and padded payload match golden bytes");
    file.close();

    Bitmap::File reopened;
    const bool opened = reopened.Open(path);
    check(opened && reopened.IsValid() && reopened.bitmapInfoHeader.biWidth == 3
              && reopened.bitmapInfoHeader.biHeight == height
              && reopened.bitmapInfoHeader.biBitCount == 24
              && reopened.bitmapInfoHeader.biSizeImage == 24,
          "open retains signed height, depth and padded header size");
    check(opened && reopened.bitmapData == packed,
          "open removes row padding and retains the physical pixel order");
    check(opened && reopened.bitmapData == packed && is_empty(CreateMatrixFromBitmap(reopened)),
          "matrix conversion rejects the packed 24-bit buffer returned by open");

    constexpr Pixel top_down_pixels[][3]{
        {{1, 23, 45, 255}, {89, 101, 123, 255}, {13, 29, 53, 255}},
        {{167, 189, 201, 255}, {245, 254, 0, 255}, {71, 97, 113, 255}},
    };
    constexpr Pixel bottom_up_pixels[][3]{
        {{167, 189, 201, 255}, {245, 254, 0, 255}, {71, 97, 113, 255}},
        {{1, 23, 45, 255}, {89, 101, 123, 255}, {13, 29, 53, 255}},
    };
    const auto& expected_pixels = top_down ? top_down_pixels : bottom_up_pixels;
    check(opened && matches(decode_24bit(reopened, Rows24::packed), expected_pixels)
              && reopened.bitmapData == packed,
          "bounded packed import preserves all six pixels and leaves the reopened bytes intact");
    check(opened && is_empty(decode_24bit(reopened, Rows24::bmp_padded)),
          "padded import rejects a reopened packed payload when row strides differ");
    if (opened && reopened.bitmapData == packed) {
        check_logical_24bit(reopened, 9, top_down ? Orientation::top_down : Orientation::bottom_up);
    }

    if (!top_down) {
        return;
    }

    Bitmap::File malformed = reopened;
    malformed.bitmapData.resize(packed.size() - 1);
    check(is_empty(decode_24bit(malformed, Rows24::packed)),
          "bounded packed import rejects a missing final channel");
    malformed.bitmapData = packed;
    malformed.bitmapData.push_back(0);
    check(is_empty(decode_24bit(malformed, Rows24::packed)),
          "bounded packed import rejects excess bytes");
    malformed.bitmapData = packed;
    malformed.bitmapInfoHeader.biCompression = 1;
    check(is_empty(decode_24bit(malformed, Rows24::packed)),
          "bounded packed import rejects compressed input");
}

void check_bitmap_aligned_24bit_file(const char* path)
{
    const std::vector<std::uint8_t> packed{
        1, 23, 45, 89, 101, 123, 13, 29, 53, 7, 19, 37,
        167, 189, 201, 245, 254, 0, 71, 97, 113, 47, 61, 79,
    };
    Bitmap::File source;
    source.bitmapInfoHeader.biSize = 40;
    source.bitmapInfoHeader.biWidth = 4;
    source.bitmapInfoHeader.biHeight = -2;
    source.bitmapInfoHeader.biPlanes = 1;
    source.bitmapInfoHeader.biBitCount = 24;
    source.bitmapData = packed;
    source.SetValid();
    check(source.SaveAs(path), "save aligned top-down 24-bit file from packed rows");

    std::vector<std::uint8_t> golden{
        // File header: 78 bytes in total, pixel data at offset 54.
        0x42, 0x4D, 78, 0, 0, 0, 0, 0, 0, 0, 54, 0, 0, 0,
        // Info header: width 4, height -2, 24 bpp, 24 stored image bytes.
        40, 0, 0, 0, 4, 0, 0, 0, 254, 255, 255, 255, 1, 0, 24, 0,
        0, 0, 0, 0, 24, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0,
    };
    golden.insert(golden.end(), packed.begin(), packed.end());
    {
        std::ifstream file(path, std::ios::binary);
        const std::vector<std::uint8_t> actual(std::istreambuf_iterator<char>{file},
                                               std::istreambuf_iterator<char>{});
        check(file.is_open() && actual == golden,
              "aligned 24-bit header and unpadded payload match golden bytes");
    }

    Bitmap::File reopened;
    const bool opened = reopened.Open(path);
    const auto& info = reopened.bitmapInfoHeader;
    const bool expected_header = opened && reopened.IsValid() && info.biWidth == 4
        && info.biHeight == -2 && info.biBitCount == 24 && info.biCompression == 0
        && info.biSizeImage == 24;
    const bool expected_payload = opened && reopened.bitmapData == packed;
    check(expected_header, "open retains the aligned 24-bit shape, signed height and image size");
    check(expected_payload, "open preserves exact aligned 24-bit BGR payload");

    const Pixel expected[][4]{
        {{1, 23, 45, 255}, {89, 101, 123, 255}, {13, 29, 53, 255}, {7, 19, 37, 255}},
        {{167, 189, 201, 255}, {245, 254, 0, 255}, {71, 97, 113, 255}, {47, 61, 79, 255}},
    };
    bool imported = false;
    if (expected_header && expected_payload) {
        // The pinned SSSE3 loop reads 16 bytes for each 12-byte pixel group.
        // Give the final load initialized storage beyond the reopened payload.
        Bitmap::File staged = reopened;
        constexpr std::size_t load_tail_bytes = 16 - 4 * 3;
        staged.bitmapData.resize(staged.bitmapData.size() + load_tail_bytes, 0xA5);
        imported = matches(CreateMatrixFromBitmap(std::move(staged)), expected);
    }
    check(imported, "aligned 24-bit import with a staged SIMD tail preserves pixels and alpha");
    check(expected_header && expected_payload && matches(decode_24bit(reopened, Rows24::packed), expected)
              && reopened.bitmapData == packed,
          "bounded packed import preserves all eight aligned pixels without a staged tail");
}

void check_bitmap_32bit_file(const char* path)
{
    constexpr Pixel e{13, 29, 53, 0};
    constexpr Pixel f{71, 97, 113, 192};
    const Pixel expected[][3]{{a, b, e}, {c, d, f}};
    Image source(2, 3);
    for (std::size_t row = 0; row < 2; ++row) {
        for (std::size_t col = 0; col < 3; ++col) {
            source.at(row, col) = expected[row][col];
        }
    }

    Bitmap::File output = CreateBitmapFromMatrix(source);
    check(output.IsValid() && output.SaveAs(path), "save 32-bit file from a Pixel matrix");

    const std::vector<std::uint8_t> payload{
        1, 23, 45, 67, 89, 101, 123, 145, 13, 29, 53, 0,
        167, 189, 201, 223, 245, 254, 0, 255, 71, 97, 113, 192,
    };
    std::vector<std::uint8_t> golden{
        // File header: 78 bytes in total, pixel data at offset 54.
        0x42, 0x4D, 78, 0, 0, 0, 0, 0, 0, 0, 54, 0, 0, 0,
        // Info header: width 3, height 2, 32 bpp, 24 stored image bytes.
        40, 0, 0, 0, 3, 0, 0, 0, 2, 0, 0, 0, 1, 0, 32, 0,
        0, 0, 0, 0, 24, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0,
    };
    golden.insert(golden.end(), payload.begin(), payload.end());
    {
        std::ifstream file(path, std::ios::binary);
        const std::vector<std::uint8_t> actual(std::istreambuf_iterator<char>{file},
                                               std::istreambuf_iterator<char>{});
        check(file.is_open() && actual == golden,
              "32-bit disk header and unpadded BGRA payload match golden bytes");
    }

    Bitmap::File reopened;
    const bool opened = reopened.Open(path);
    const auto& info = reopened.bitmapInfoHeader;
    check(opened && reopened.IsValid() && info.biWidth == 3 && info.biHeight == 2
              && info.biBitCount == 32 && info.biCompression == 0 && info.biSizeImage == 24,
          "open retains the 32-bit file's shape, positive height and image size");
    check(opened && reopened.bitmapData == payload, "open preserves exact 32-bit BGRA payload");
    check(opened && matches(CreateMatrixFromBitmap(reopened), expected),
          "32-bit disk round trip preserves matrix row order and every BGRA channel");
}

void check_copy(Image& copy, Image& source)
{
    const Pixel original[][2]{{a, b}, {c, d}};
    check(matches(copy, original), "copy retains shape and channels");
    const auto copy_rows = row_storage(copy);
    const auto source_rows = row_storage(source);
    check(copy_rows[0] != source_rows[0] && copy_rows[1] != source_rows[1],
          "copy owns both rows independently");
    copy.at(0, 1) = changed;
    const Pixel updated[][2]{{a, changed}, {c, d}};
    check(matches(copy, updated) && matches(source, original), "copy mutation stays local");
}
}

int main(int argc, char* argv[])
{
    if (argc != 8) {
        std::cerr << "Expected four color and three grayscale BMP paths\n";
        return 2;
    }

    Image source(2, 2);
    const Pixel blank[][2]{{clear, clear}, {clear, clear}};
    check(matches(source, blank), "default pixels have zeroed BGRA channels");

    source.at(0, 0) = a;
    source[0][1] = b;
    source.at(1, 0) = c;
    source[1][1] = d;
    const Pixel original[][2]{{a, b}, {c, d}};
    check(matches(source, original), "mutable indexing and const reads retain all channels");
    check(&source.at(1, 1) == &source[1][1], "checked and unchecked access alias");

    const Image& const_source = source;
    Pixel value = const_source.at(0, 0);
    value.alpha = changed.alpha;
    check(value.alpha != source.at(0, 0).alpha && matches(source, original),
          "const access returns an independent value");

    bool rejected = false;
    try {
        (void)source.at(0, 2);
    } catch (const std::out_of_range&) {
        rejected = true;
    }
    check(rejected && matches(source, original), "checked access rejects a column past the end");

    Image copied(source);
    check_copy(copied, source);
    Image assigned(1, 3, fill);
    check(&(assigned = source) == &assigned, "copy assignment returns the destination");
    check_copy(assigned, source);

    const auto storage = row_storage(source);
    Image moved(std::move(source));
    check(is_empty(source), "move construction empties the source");
    check(matches(moved, original) && row_storage(moved) == storage,
          "move construction transfers both rows");

    Image destination(1, 1, fill);
    check(&(destination = std::move(moved)) == &destination,
          "move assignment returns the destination");
    check(is_empty(moved), "move assignment empties the source");
    check(matches(destination, original) && row_storage(destination) == storage,
          "move assignment transfers both rows");
    source.resize(1, 1, fill);
    const Pixel reused[][1]{{fill}};
    check(matches(source, reused) && matches(destination, original),
          "moved-from matrix can be reused independently");

    destination.resize(3, 3);
    const Pixel grown[][3]{{a, b, clear}, {c, d, clear}, {clear, clear, clear}};
    check(matches(destination, grown), "growth retains overlap and zeroes new pixels");
    destination.resize(2, 1);
    const Pixel shrunk[][1]{{a}, {c}};
    check(matches(destination, shrunk), "shrink retains the exact upper-left region");
    destination.resize(3, 2, fill);
    const Pixel regrown[][2]{{a, fill}, {c, fill}, {fill, fill}};
    check(matches(destination, regrown), "fill resize initializes only newly exposed pixels");

    check_narrow_24bit_layouts();
    check_24bit_metadata();
    check_bitmap_conversion();
    check_bitmap_24bit_file(argv[1], true);
    check_bitmap_24bit_file(argv[2], false);
    check_bitmap_32bit_file(argv[3]);
    check_bitmap_aligned_24bit_file(argv[4]);

    check(export_gray_fixture(argv[5], Orientation::top_down, false),
          "top-down grayscale BMP exports one common RGB plane");
    check(export_gray_fixture(argv[6], Orientation::bottom_up, false),
          "bottom-up grayscale BMP exports one common RGB plane");
    check(export_gray_fixture(argv[7], Orientation::top_down, true),
          "reversed grayscale BMP still exports one common RGB plane");

    std::cout << "RESULT passed=" << passed << " failed=" << failed << '\n';
    return failed != 0;
}
