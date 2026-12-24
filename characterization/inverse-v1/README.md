# Legacy inverse characterization v1

Run `python3 characterization/inverse-v1/run.py --output /absolute/evidence/path` from the canonical Matrix checkout. The runner verifies the seven source hashes in multiplication-v1/sources.json, compiles each legacy definition separately (Neuro C++17, Bitmap C++20), and runs Debug, Release with NDEBUG, and ASan+UBSan. No legacy or consumer source changes are required.

Each Neuro execution runs 221 checks and each Bitmap execution runs 143. The original 49 cover float/double/int empty and scalar inverses, analytic 2x2 and unimodular 3x3 references, const-input preservation, independent result storage, negative determinant, nonsquare rejection and preservation; float/double singular rejection and preservation, small nonzero determinant rejection, and nextafter/exact/negative threshold boundaries; five negative/positive controls for the finite comparison helper. Fixtures use bounded integer arithmetic and analytic expected entries, without using matrix multiplication or determinant to compute the expected inverse.

The ordinary Neuro suite never calls the raw inverse on singular integers. Two separate nonrecovering UBSan probes characterize that path: Neuro is expected to fail with division-by-zero diagnostics; Bitmap must throw runtime_error with clean stderr. A diagnostic failure documents a legacy defect, not an acceptable future error contract. The integer reciprocal is computed before multiplying cofactors, so non-unit integer determinants yield zero entries, rather than a rational inverse. Unimodular integer matrices remain meaningful.

Neuro compares against T(1e-9); Bitmap compares against double 1e-9. On the qualified Linux platform the exact float representation is below the double threshold: Neuro accepts it and Bitmap rejects it. Both reject small nonzero determinants. The proposal below preserves that difference for finite determinants.

## Proposed integer singularity contract

For bounded int inputs, reject a zero determinant with std::runtime_error
before computing the reciprocal. Neuro converts its epsilon to int zero,
so its strict comparison misses singular matrices. The test-only wrapper
checks the determinant on nonempty square Neuro inputs. Bitmap runs its
native inverse as the reference. Both keep the original empty result,
nonsquare std::invalid_argument and integer reciprocal truncation.

The 16 new checks cover a zero scalar, proportional 2x2 rows and a 3x3
matrix whose last row is the sum of the first two. Rejection must leave
dimensions, values and row addresses intact. Changing only the bottom-right
entry gives determinant +1, -1 and +1 respectively. Each retry must match
a hard-coded inverse and leave the input independent of result edits.
The remaining controls cover empty, wide, tall and determinant-two inputs.
The runner requires clean stderr for all six ordinary executions.

The wrapper computes the Neuro determinant twice on successful nonempty
square inputs to avoid editing the pin. An extracted implementation should
check the already computed determinant once. This policy needs independent
review and assumes representable intermediate arithmetic.

## Proposed floating inverse contract

Keep Neuro's strict comparison against `T(1e-9)`. For Bitmap callers,
compare the magnitude of the computed determinant with the double literal
`1e-9` before taking the reciprocal. The fixture applies that guard to
Neuro and runs the same Bitmap expectations against the native Bitmap
inverse in a separate executable. Empty and nonsquare inputs still use
the underlying shape rules.

| Magnitude of determinant | Neuro float | Bitmap float | Both double |
| --- | --- | --- | --- |
| Previous representable value below `T(1e-9)` | Reject | Reject | Reject |
| `T(1e-9)` | Accept | Reject | Accept |
| Next representable value above `T(1e-9)` | Accept | Accept | Accept |

Each policy adds 78 checks across float and double. Both signs use the
same table. The 1x1, 2x2 and 3x3 examples have known determinant `d`.
The larger examples use a factor of two and an entry of `-d/2` so the
cutoff applies to the determinant even when no entry equals it. Rejection
must throw `std::runtime_error`. Accepted results must match the analytic
adjugate multiplied by the rounded reciprocal, entry for entry. Exact
input checks cover dimensions, row addresses and values after rejection
or an edit to the returned inverse.

The test wrapper recomputes the determinant on success. An extracted core
should apply the selected comparison to its existing determinant once.
Independent review is pending. The table does not establish agreement
for larger matrices, where Bitmap switches to pivoted elimination and
Neuro continues cofactor expansion.

This bounded harness does not qualify nonfinite inputs, INT_MIN/overflow, large-dimensional inverse limits, ill-conditioned error bounds, nondefault empty shapes, actual Pixel, allocation failures, saved-model serialization, Windows/MSVC, full CI, package extraction/version acceptance or downstream migration. Strict Neuro C++20 remains independently open. Existing Neuro and Bitmap owners retain migrations. Scoped branch publication and a draft PR were authorized on November 1, 2026; independent technical review and package/consumer acceptance remain open.
