# Legacy matrix-wide resize exceptions

Separate executables characterize the unchanged, hash-verified Neuro master
`87ee5b2e65fe0a7bb4d1cab1de8feda64b07832c` and Bitmap development
`4df8a9cecdce77c9e0eb98b0b0897a0c473c0710` inputs recorded in
`../multiplication-v1/sources.json`. Each binary includes one legacy definition.

Run from the Matrix checkout:

```sh
python3 characterization/matrix-resize-failure-v1/run.py --output /absolute/evidence/directory
```

The runner verifies all pinned input hashes, then builds separate Neuro C++17
and Bitmap C++20 executables in GCC Debug, Release with NDEBUG, and ASan+UBSan.
Checks remain active in Release. Sanitizer findings stop the affected run.
Each Neuro execution requires 1844 checks and each Bitmap execution requires
2716, for 13680 checks across six executions.
Exact commands, compiler/platform, exit codes and complete logs are saved.

## Direct legacy growth

Each direct growth row or element failure case checks 19 predicates. Each executable
also checks that no elements remain live at the end.
A nonnumeric throwing Value starts in an asymmetric 2x3 matrix and attempts
resize(3,5). A literal independent operation schedule identifies every selected
row buffer allocation, default construction and copy assignment. Each case injects
one fault and checks the exception and both element operation counts.

* Neuro processes rows in order, moving each original row before resizing it.
  Failures in row 0 destroy that row but preserve row 1, including its address
  and all three sentinel values. Later failures destroy both original rows.
  The 24 cases cover three allocations, 15 default constructions and six
  assignments.
* Bitmap moves both original rows before constructing the new third row or
  resizing any row. Row and element failures leave both originals moved out.
  Its new-row initialization constructs five elements plus a temporary Value,
  then assigns that default value to five elements. It subsequently reallocates
  all three rows, including the already matching third row. The 41 cases cover
  four allocations, 21 default constructions and 16 assignments.

Both retain original matrix rows/cols/size/capacity metadata after these failures,
but individual rows can be empty. The harness reads row metadata and only accesses
storage belonging to a surviving nonempty row; it never indexes a moved-out row
using the stale matrix column count. Live counts require all temporary and moved
storage to be destroyed. With faults disabled, resize succeeds again, restores a
consistent 3x5 matrix, and preserves only surviving original values. Destroying
all matrices returns the live count to zero. This diagnoses data loss and stale
shape relationships; neither is a required shared-package compatibility behavior.

## Proposed failure guarantee for growth

The fixture's `staged_resize` copies the original, resizes the copy with the
pinned implementation, then commits by move assignment. Both pins must support
nonthrowing move assignment. The extra full copy costs time and storage and
introduces fourteen additional row buffer and element failure sites, plus
one outer table allocation. Each original row requires one
buffer allocation, three default constructions and three assignments. This fixture
lets reviewers evaluate the guarantee before choosing a production algorithm.
The public API is unchanged.

The staged cases cover these fourteen sites and the original row and element
faults (38 Neuro cases and 55 Bitmap cases). Each case checks 15 predicates.
The exact exception must propagate at the expected operation counts. The caller
must retain the original matrix and row dimensions, capacities, row array,
both element buffers and all six values. Only the original six elements may
remain live. A fault-free retry must produce 3x5 with the original 2x3 prefix,
nine default values and fifteen live elements. Scope exit must destroy all of
them. Neuro reports capacity in bytes. Bitmap reports row count for the matrix
and element count for each row. Successful growth may invalidate references.

## Row buffer allocation failures during growth

The fixture's `Value::operator new[]` injects `std::bad_alloc` for element
buffers. Each case checks the failed attempt number and the constructor
and assignment counts reached before the throw. The two staged copy buffers
precede the same growth sequence as direct resize.

| Pin | Direct buffer order (zero-based rows) | Direct failure leaves | Staged failure leaves |
| --- | --- | --- | --- |
| Neuro | 0, 1, 2 | Row 1 only on the first failure, otherwise neither row | Both original rows at all five sites |
| Bitmap | 2, 0, 1, 2 | Neither original row at any site | Both original rows at all six sites |

Every case, including element faults, counts outstanding buffers after
unwinding, after retry and after destruction. A successful retry must make
exactly the scheduled number of allocations and keep three buffers. This
also detects an allocation added after the last scheduled failure. No
buffers may remain after destruction.

## Outer row table allocation failures during growth

Both pins allocate the new row table before moving any rows. Direct growth
therefore preserves both original rows if this allocation fails. The data
loss described above starts later, during row or element operations.

Each pin runs three additional cases with 18 checks each.

| Failed table | Prior element buffers allocated during the operation | Prior default constructions | Prior assignments |
| --- | ---: | ---: | ---: |
| Direct growth | 0 | 0 | 0 |
| Staging copy | 0 | 0 | 0 |
| Growth of the completed copy | 2 | 6 | 6 |

Each case requires `std::bad_alloc` at the specified attempt, no net gain or
loss of tables, and the same storage, value, lifetime and retry checks as
staged row failures. Retry must allocate one table for direct growth or two
for staging, ending with one replacement table.

The test executable replaces global array allocation and both sized and
unsized array deletion. A scoped probe counts only during the operation on
the current thread. The separate `Value[]` allocation pair calls scalar
allocation and deallocation directly, so element buffers bypass the probe.
Only the row tables use global array allocation in these pinned operations.
Recheck that assumption if the implementations or toolchain change.

## Shrink from 2x3 to 1x2

Shrinking can still allocate and throw. Both pins move row 0 into a new
table, allocate a two-element buffer, default-construct both elements and
copy the first two values. Row 1 stays in the old table until commit.

* A direct table allocation failure leaves the entire matrix intact.
  Retrying must yield the original prefix (17, 24).
* At any of the five later faults (one buffer, two constructions, two
  assignments), direct resize still reports 2x3 but row 0 is empty.
  Row 1 retains its address, capacity and all three values. Retrying
  discards that row and yields (0, 0). This data loss is a legacy
  observation. The shared implementation should preserve both rows on failure.
* Staging adds the same fourteen copy sites and second table as for growth.
  At all 21 staged faults the caller must retain both original buffers,
  values, capacities and table. Retrying must leave only (17, 24) in one
  buffer, with two live elements. Scope exit must release both elements
  and the buffer.

Each pin adds 434 checks per build. Five direct row faults run 19 checks
each, 19 staged row faults run 15 each and three table faults run 18 each.

## Resize from 2x3 to 2x3

A request for the current dimensions can throw. Both pins allocate a new row
table. Failure at that allocation leaves the original table, buffers and values
intact. On retry, Neuro transfers the existing buffers without allocating any
element storage. Bitmap allocates two new buffers and copies all six values.

Bitmap moves both rows before rebuilding either one. At each of the two
buffer allocations, six default constructions and six assignments, a fault
leaves both original rows empty even though the matrix still reports 2x3.
A direct retry restores the dimensions with six zeros. This data loss is a
legacy observation and should not become part of the shared contract.

The fixture proposes an allocation-free no-op for a nonempty matrix that
already has the requested dimensions and matching row widths. Checking the
widths takes one pass over the rows. With the first table allocation, buffer
allocation, default construction and assignment all armed to throw, the call
must succeed without reaching any of them. It must preserve the table,
both buffers, capacities and six sentinel values. A control shortens only
the last row to two elements, leaving the outer dimensions unchanged. The
staged path must then restore that row, retaining the five remaining values
and defaulting only the missing element.

Each pin adds 18 direct table checks and 11 adapter checks per build.
Bitmap adds another 14 direct faults with 19 checks each.

## Empty targets from a populated 2x3 matrix

The proposed adapter delegates empty requests directly to each pin. Staging
a full copy would add failure sites just to discard every element. The two
legacy resize contracts differ even though both end with zero elements.

| Requested shape | Neuro result | Bitmap result | Bitmap table allocations |
| --- | --- | --- | ---: |
| 0x0 | 0x0 | 0x0 | 0 |
| 0x3 | 0x0 | 0x3 | 0 |
| 2x0 | 0x0 | 2x0 | 1 |
| 3x0 | 0x0 | 3x0 | 1 |

Neuro releases the original table without allocating. Bitmap retains the
requested row count as capacity. With positive rows, it allocates the
replacement table before moving either row, even when adding an empty third
row. Injecting `std::bad_alloc` there must preserve the table, both buffers,
all capacities and six values. The next attempt must succeed.

Direct and adapted calls keep the first buffer allocation, default
construction and assignment armed to throw. None may run. Successful clears
must destroy every original element and buffer, leaving only the required
row metadata. Regrowing with the native resize must produce six default
values. The fixture never indexes an empty row. Each build adds nine checks
per shape and path, plus seven per Bitmap table fault, for 72 additional
Neuro checks and 100 additional Bitmap checks.

## Growing from two zero-width rows

A 2x0 matrix receives two explicitly constructed `MatrixRow<Value>(0)`
rows before growing to 2x3. This distinction matters for Neuro. The matrix
constructor alone leaves both rows default constructed, but the explicit row
constructor allocates a zero-length array. Bitmap keeps null storage in both
cases. The fixture reads the pointers returned by the row iterators without
dereferencing them. Neither source has live elements.

Both paths keep the original row table, dimensions and capacities after
every fault. In direct Neuro growth, an allocation or constructor failure
in the first row releases its empty buffer. Failure in the second row releases
both. A table allocation failure precedes either move and retains both buffers.
The staged path preserves both original addresses throughout failure, at the
cost of a second table allocation. Bitmap has no empty buffers to lose.
A zero element count alone cannot establish storage preservation.

Each path tests two row allocations and six default constructions. Direct
growth also tests one table allocation and staging tests two. All 19 cases
require an exact exception, operation counts, cleanup and a successful retry
with two buffers, six default values and no assignments. Each case adds
12 checks per pin and build. Whether empty buffer identity must survive
failure in a shared API still needs independent review.

## Limits

Scope covers these targets and a throw-before-mutation Value, with no OpenMP
execution. It does not qualify actual Pixel, general memory exhaustion,
other empty starting shapes under fault injection, arbitrary element side effects,
throwing destructors, Windows/MSVC,
strict Neuro C++20, full characterization, extraction, a package version or
consumer migration. Existing normal-storage and row-resize evidence retains its
own scope. Independent fixture and exception-contract review remains required.
Rollback removes only this three-file local slice after preserving run evidence;
legacy inputs, consumer owners and prior characterization remain unchanged.
