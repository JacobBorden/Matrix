# Bitmap Pixel storage characterization

This fixture includes Bitmap's public header from revision
`4df8a9cecdce77c9e0eb98b0b0897a0c473c0710` and instantiates its
`Matrix::Matrix<Pixel>` in a Bitmap-only executable. The runner verifies the ten pinned
source inputs byte for byte against [sources.json](sources.json). It links the
original bitmap, bitmap-file and format translation units alongside the fixture.

The fixture checks all four BGRA channels, including zero and 255. It verifies
zero initialization, mutable aliases, independent const reads, checked bounds,
independent row storage on copy, and row storage transfer on move. It also
checks that a moved-from matrix can be reused, that growing or shrinking
preserves the overlapping pixels, and that the fill overload initializes newly
exposed pixels. The storage checks account for 21 of the 143 Bitmap checks in each
build, including in Release with NDEBUG.

The conversion fixture uses asymmetric 2×3 images and three sentinel padding
bytes per 24-bit row. Positive and negative heights both produce matrix rows in
physical buffer order. This means two input buffers for the same logical image
yield opposite matrix row orders. The conversion skips padding, sets alpha to
255 for 24-bit input, and yields an empty matrix when even the last padding byte
is missing. Export writes a positive-height, uncompressed 32-bit header and
exact row-ordered BGRA bytes. Reading those bytes back preserves all four
channels, including non-opaque alpha values.

The disk fixture saves both top-down and bottom-up 2×3, 24-bit BMPs for the
same logical image. It checks the complete little-endian files against golden
bytes, including each signed height and three zero padding bytes per row.
Reopening retains the signed height and padded image size in the header while
stripping row padding and preserving physical row order. The bounded packed
import preserves that order and yields opposite matrix row orders for the two
files. Both the pinned converter and the bounded padded import reject the
reopened buffers because they require the padded stride.

A second disk fixture exports an asymmetric 2-by-3 Pixel matrix to a 32-bit
BMP. It checks all 78 on-disk bytes, including positive height and the exact
BGRA payload. Opening that file returns the same payload, and matrix conversion
recovers all six pixels in their original matrix rows, including zero,
intermediate and full alpha. The packed and padded row strides coincide at
32 bits per pixel, so this successful handoff provides a control for the
24-bit result.

An aligned 24-bit control keeps the top-down orientation but uses four pixels
per row. The packed and padded strides are both 12 bytes. The fixture verifies
the full BMP and the exact reopened 24-byte BGR payload. A separate copy
with four initialized tail bytes is used to verify all eight imported pixels
in physical row order with alpha 255. The tail leaves the file layout and
metadata intact and backs the pinned SSSE3 converter's final 16-byte load
for a 12-byte pixel group. The three-pixel fixture still verifies that the
converter rejects the packed payload when the disk stride includes padding.

The raw aligned handoff failed under AddressSanitizer on the November 29
push and PR workflows at `f5891e6` ([PR run](https://github.com/JacobBorden/Matrix/actions/runs/46323557703)).
The fixture also tests a bounded decoder for the packed representation
returned by `Bitmap::File::Open`. It reads exactly three bytes per pixel,
preserves physical row order, and sets alpha to 255. Both reopened 24-bit
orientations and the aligned control match every golden pixel without modifying
the input or staging a SIMD tail. Controls reject short, oversized and compressed input. The
caller selects either packed rows or BMP-aligned rows explicitly. The padded
mode checks exact payload length, skips sentinel padding in both physical row
orders and rejects missing final padding. The three-pixel cases verify that
each mode rejects the other layout when the strides differ. Two-row fixtures
at widths one and two add the remaining one- and two-byte padding cases. Each
checks exact pixels, alpha, physical row order and input preservation in both
layouts, and rejects each payload under the opposite layout. Together the
fixtures cover all four possible padding lengths. The legacy
in-memory converter remains a comparison for the padded path.
Both layouts reject zero or negative widths, zero and minimum signed heights,
dimensions beyond Bitmap's pinned 65,536-pixel per-axis limit, non-24-bit
depth and compression by returning an empty matrix. The decoder validates the
actual buffer length against the selected stride and absolute height.
`biSizeImage` may describe the disk layout or contain a stale value. It cannot
make a short buffer valid, and a stale value does not reject an exact buffer.

### Logical pixels before tensor conversion

The fixture-only `logical_24bit` adapter takes the actual byte stride and
physical orientation. It accepts packed or BMP-aligned stride, checks the
exact byte count, and requires top-down for negative height or bottom-up for
positive height. Inconsistent inputs return an empty matrix. It reverses
bottom-up rows in the decoded copy, leaving Bitmap's physical bytes intact.
The logical result starts at the top left, with columns increasing to the
right and rows increasing downwards. Each pixel retains byte-valued BGRA
channels with opaque alpha.

Both reopened files (9 bytes per row) and both sentinel-padded buffers (12
bytes per row) must match one six-pixel golden. Swapping rows under an
unchanged header must yield a valid image that fails that golden. Each case
then passes through Bitmap's pinned in-memory 32-bit conversion, `CropImage`
and `ResizeBilinearImage`. The crop at (1, 0) keeps the right two columns.
The 3×3 resize checks every channel, including the four-pixel center average
rounded to BGRA (105, 120, 72, 255). Intermediate 32-bit conversions keep
matrix row order, so the fixture applies orientation only at input.

### Top-down RGB tensor export

The fixture converts each logical Pixel row to packed RGBA for the pinned
`BmpTool::Bitmap` API. Passing BGRA storage directly would swap red and blue.
The exporters consume the supplied rows in order. They omit alpha and apply
the default normalization in float as `byte * (1.0f / 255.0f)` in [0, 1].
For width W and height H, let i = row × W + column, starting at the top left.
Channel c is 0 for red, 1 for green and 2 for blue.

| Export | Shape | Flat index |
| --- | --- | --- |
| `exportPlanarFloat` | 3 × H × W | c × H × W + i |
| `exportInterleavedFloat` | H × W × 3 | 3 × i + c |

The four stride and orientation combinations share the same golden pixels.
Each must produce all 18 floats for the 3-wide, 2-high input and all 27
floats after the crop and bilinear resize in both layouts. Reversing the
input rows must still export successfully, match the exact vertical flip
in each layout and differ from the original. These 24 checks run in every
build. The additional immutable inputs are `include/bitmap.hpp`,
`src/format/bitmap.cpp` and `src/format/format_internal_helpers.hpp` from
the same Bitmap revision. They keep the runner offline.

### Grayscale input to the pinned Neuro matrix

A synthetic 3×2 grayscale BMP has logical rows (251, 0, 56) and (3, 168, 224).
The Bitmap executable saves and reopens top-down and bottom-up versions,
checks packed physical bytes, then normalizes orientation once. A third file
has reversed rows with a top-down header. The crop at (1, 0) removes the
first column and bilinear resize produces 28×28 pixels. Both exporters must
agree across all three identical channels before the fixture writes one plane
of 784 native floats. This same-host test format makes no choice about how
to convert color images to grayscale.

A separate C++17 executable uses only Neuro's Matrix and utility headers
from `87ee5b2e65fe0a7bb4d1cab1de8feda64b07832c`, verified against the
[multiplication manifest](../multiplication-v1/sources.json). It requires
exactly 784 values in [0, 1] and fills a 1×784 float matrix in row-major
order. For a zero-based coordinate i, define r(i) = clamp(2i − 13, 0, 28).
The half-pixel sampling position for a 2-to-28 resize is r(i)/28 after
clamping. The cropped corners form a plane, so the expected byte at (x, y)
is exactly 2r(x) + 6r(y). Each matrix entry at column 28y + x must equal
that integer times the float reciprocal of 255. The reversal control must
match the result for 27 − y and fail the ordinary golden.

Each mode runs 143 Bitmap checks and three Neuro checks in separate processes.
This tests the legacy matrix input only. Model inference, Windows/MSVC and
the extracted package still require separate validation.

```sh
python3 characterization/pixel-v1/run.py --output /tmp/matrix-pixel
```

The runner saves the exact commands, toolchain and platform details, exit codes,
test counts, and diagnostics in the output directory. The November 24, 2026
local run used GCC 15.2.1 (SUSE build 20251006), Linux x86-64 and libstdc++ in
C++20 mode. Debug, Release and ASan+UBSan each passed 21 checks with zero
failures or runtime diagnostics. Matrix base was
`1500576c382036085bcd5b267c815e9b9117d1ba`.

The November 25, 2026 run used the same Matrix base and toolchain. Debug,
Release and ASan+UBSan each passed 28 checks, including seven conversion checks,
with zero failures or runtime diagnostics. The runner's local results.json
has SHA-256 `9f5f3bd5b652ee27eeca3c1bfbbb08d565c0a3c71c9c0498e855fd7fb44e2917`.
