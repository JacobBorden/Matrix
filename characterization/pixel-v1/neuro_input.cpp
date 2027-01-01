// This executable includes only the pinned Neuro definition of Matrix.
#include "math/matrix.h"

#include <algorithm>
#include <fstream>
#include <iostream>

namespace {
constexpr int side = 28;
constexpr int pixels = side * side;

// The cropped corners are 0, 56, 168 and 224. At output pixel centers,
// the clamped source coordinate is clamp(2*i - 13, 0, 28) / 28.
// This affine ramp gives integral bytes without repeating Bitmap's float math.
int ramp(int i)
{
    return std::clamp(2 * i - 13, 0, 28);
}

bool matches(const Matrix::Matrix<float>& input, bool flipped)
{
    if (input.rows() != 1 || input.cols() != pixels || input.size() != pixels) {
        return false;
    }
    constexpr float scale = 1.0f / 255.0f;
    for (int y = 0; y < side; ++y) {
        for (int x = 0; x < side; ++x) {
            const int gray = 2 * ramp(x) + 6 * ramp(flipped ? side - 1 - y : y);
            if (input[0][y * side + x] != gray * scale) {
                return false;
            }
        }
    }
    return true;
}

bool check_input(const char* path, bool flipped)
{
    Matrix::Matrix<float> input(1, pixels);
    std::ifstream file(path, std::ios::binary);
    for (int i = 0; i < pixels; ++i) {
        float value;
        if (!file.read(reinterpret_cast<char*>(&value), sizeof(value))
            || !(value >= 0.0f && value <= 1.0f)) {
            return false;
        }
        input[0][i] = value;
    }
    return file.peek() == std::ifstream::traits_type::eof() && !file.bad()
        && matches(input, flipped) && !matches(input, !flipped);
}
} // namespace

int main(int argc, char* argv[])
{
    if (argc != 4) {
        std::cerr << "Expected top-down, bottom-up and reversed float planes\n";
        return 2;
    }
    int failed = 0;
    for (int i = 1; i <= 3; ++i) {
        if (!check_input(argv[i], i == 3)) {
            std::cerr << "FAIL Neuro 1x784 input " << argv[i] << '\n';
            ++failed;
        }
    }
    std::cout << "RESULT passed=" << 3 - failed << " failed=" << failed << '\n';
    return failed != 0;
}
