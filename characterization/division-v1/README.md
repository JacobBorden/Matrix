# Legacy scalar division characterization v1

Run from the canonical Matrix checkout:

```sh
python3 characterization/division-v1/run.py --output /absolute/Matrix/work/RUN/validation
```

The runner verifies every immutable multiplication-v1 source hash. Separate executables include Neuro master 87ee5b2e65fe0a7bb4d1cab1de8feda64b07832c (C++17) or Bitmap development 4df8a9cecdce77c9e0eb98b0b0897a0c473c0710 (C++20). GCC Debug, Release with NDEBUG, and ASan+UBSan execute 487 checks per Neuro binary and 295 per Bitmap binary, 2,346 total. Each ordinary execution must have empty stderr. Checks remain active in Release.

A signed asymmetric 2x3 fixture covers float/double/int copy shape/values, const input preservation, copy independence, assignment return alias and values, negative divisors, and default-empty behavior. Integer quotient expectations follow truncation toward zero. Floating checks cover signed zero and signed 1e-12 rejection, preservation after errors, and nextafter values below/at/above T(1e-9) for both operators. Neuro compares against T(1e-9); Bitmap promotes to double 1e-9. On this GCC platform float(1e-9) is rounded below the double threshold: Neuro accepts it, Bitmap rejects it. Boundary observations require a reviewed adapter decision.

Both implementations reject floating near-zero divisors before checking emptiness. Bitmap rejects integer zero, including empty matrices. Neuro's T(1e-9) becomes integer zero, so its `<` check misses zero: empty operations silently succeed, while nonempty integer `/` and `/=` reach undefined division. Four separate O0 UBSan-only diagnostic child processes examine nonempty integer zero. Neuro must exit nonzero with `runtime error: division by zero`; Bitmap must throw runtime_error, exit zero and emit INTEGER_ZERO_REJECTED without stderr. The runner counts these as qualified observations, not successful arithmetic or a required compatibility contract. Only the isolated UBSan children call unguarded legacy integer division by zero on populated matrices. The runtime divisor is read from volatile storage into a normal int to support Bitmap's const-reference API.

The initial harness failed Bitmap compilation because it passed a volatile int to const int&; failed logs and first results remain in the run's validation directory. The corrected source is validated separately in validation-final. Legacy sources were never patched.

## Proposed integer zero contract

For both scalar operators on `Matrix<int>`, reject a zero divisor with `std::runtime_error` before checking for an empty shape or touching any elements. This preserves Bitmap's exception category and deliberately changes Neuro's empty success and populated undefined behavior. Exception wording remains open. The fixture implements this rule in two test-only functions that delegate nonzero division to the pinned operators. The raw probes above still call those operators directly.

Eight checks each cover a signed 2×3 input and the empty shapes 0×0, 0×3 and 2×0. After rejection the matrix keeps its dimensions, row sizes, values and, for the populated input, both row buffer addresses. Retrying with −2 checks truncation toward zero, copy independence and the assignment return reference. Empty cases never index an element.

Independent review is still needed before extraction. This proposal covers external `int` divisors in the tested range. Aliased divisors, `abs(INT_MIN)`, `INT_MIN / -1`, NaN/infinity, inverse, Windows/MSVC and package or consumer qualification remain open.

## Proposed floating division thresholds

Keep Neuro's native comparison in the element type. For Bitmap callers, compare the absolute divisor against the double literal `1e-9` before delegating to Neuro. This test-only adapter adds one scalar check before either operator, including for empty matrices. It preserves Bitmap's `std::runtime_error` category. Arithmetic still uses the original element type and divisor.

The table gives the expected result for both signs at a magnitude of `T(1e-9)`. The nearest representable magnitude below must throw and the nearest above must succeed in every column.

| Type | Native Neuro | Native Bitmap | Bitmap adapter over Neuro |
| --- | --- | --- | --- |
| float | Divide | Throw | Throw |
| double | Divide | Divide | Divide |

The fixture requires that converting the rounded float limit to double gives a value below `1e-9`. It tests the native implementations in separate binaries. Only the Neuro binary applies the proposed adapter, so the Bitmap comparison remains an independent reference.

Each column adds 192 checks per build across both precisions, both signs, three magnitudes and four shapes (2×3, 0×0, 0×3 and 2×0). For each case the fixture checks the copy outcome, original state, assignment outcome and final state. Successful division checks exact quotients including the sign of zero, copy independence and assignment reference identity. Rejection must preserve dimensions, row sizes, values and the populated row addresses.

This proposal needs independent review before extraction. It covers finite external divisors at these boundaries only. It makes no decision about inverse thresholds, nonfinite inputs or a public adapter API.
