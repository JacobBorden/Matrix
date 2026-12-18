# Legacy matrix copy assignment exceptions

This isolated characterization uses the unchanged, hash-verified Neuro master
`87ee5b2e65fe0a7bb4d1cab1de8feda64b07832c` and Bitmap development
`4df8a9cecdce77c9e0eb98b0b0897a0c473c0710` inputs in
`../multiplication-v1/sources.json`. Each executable includes one legacy definition.
No consumer or legacy implementation is modified.

Run from the Matrix checkout:

```sh
python3 characterization/copy-assignment-failure-v1/run.py --output /absolute/evidence/directory
```

The runner checks every pinned input hash, then builds Neuro C++17 and Bitmap
C++20 separately in GCC Debug, Release with NDEBUG, and ASan+UBSan modes.
Each of six executions must pass 382 active checks (2292 total). Sanitizer
findings stop the affected execution.
Commands, compiler/platform identity, exit codes and full output are saved.

## Direct legacy assignment (197 checks)

A nonnumeric throwing Value copies a 2x3 source into a distinct 3x2 destination.
Six default-construction sites and six copy-assignment sites are injected one at
a time; each case requires the exact exception marker and both operation counts.
The source retains shape, all asymmetric sentinels, capacity and storage identity.

* Neuro preserves the original destination shape, values, capacity and address;
  all temporary elements are destroyed. Its matrix copy-and-swap and row
  temporary-storage assignment supply the observed strong guarantee.
* Bitmap changes matrix metadata to the source shape, destroys old destination
  storage and commits rows incrementally. Completed rows contain source values;
  on copy-assignment failure the current allocated row contains the copied prefix
  and default suffix. On default-construction failure its current row reports
  size 3 while its storage allocation never committed. The harness reads only
  that row's metadata and **never indexes its missing storage**. Later rows
  remain empty. Live counts distinguish partial rows from cleaned temporaries.

Both implementations successfully retry with faults disabled, returning the
destination reference and an independent full copy. Scope destruction restores
zero live elements. Armed self-assignment performs zero element operations,
returns the same matrix and preserves its state. These are snapshot observations;
Bitmap's partial/inconsistent post-failure state needs an explicit error/lifetime
contract or repaired adapter before a shared implementation is accepted.

## Proposed strong guarantee (137 additional checks)

The fixture's staged_copy first checks for self-assignment. For distinct
matrices it copy-constructs a temporary from the source and commits by
nonthrowing move assignment, enforced at compile time. The old destination
and the entire new copy can coexist until commit. Neuro already stages its
copy internally. For Bitmap this changes what callers observe after failure.
The direct Bitmap results above remain diagnostic controls.

The same twelve throw sites each have eleven checks. The exception and
operation counts must match the selected site. Both matrices must keep
their shape, values, matrix and row capacities, row array and every element
buffer. Neuro counts bytes, whereas Bitmap counts rows and elements. Only
the original twelve elements may remain live. A fault-free retry must return
the destination, reproduce the source shape, capacities and values, and
allow every copied element to be overwritten without changing the source.
Live counts must return to twelve after retry and zero on scope exit.
Five more checks cover armed self-assignment, including zero element work.
Successful assignment to a distinct matrix may invalidate destination
references.

## Row buffer allocation failures (48 additional checks)

The fixture overrides array allocation and deallocation only for Value.
It throws std::bad_alloc before allocating the first or second destination
element buffer. The second failure comes after three elements have been
constructed and copied. Each site runs through direct and staged assignment.
All four cases require propagation, the exact allocation and element operation
counts, an intact source and the expected destination state. Buffer counts
track storage separately from live elements, including through unwinding.

Direct Neuro assignment and both staged copies retain all five original
buffers and twelve live elements. Direct Bitmap assignment loses the three
old destination buffers. Only completed rows own elements, although the
failed row reports size and capacity three. The test inspects only metadata
for that row. Each retry must return the destination, copy independently
and leave four buffers with twelve elements. Destruction must release all
buffers and elements.

## Limits

This reference only exercises the proposed contract in separate legacy
executables. It adds no production adapter or API. Coverage is limited
to the selected row buffer failures and throw-before-mutation element faults.
It does not qualify allocation of the outer row table, system-wide memory
exhaustion, actual Pixel,
throwing destructors, arbitrary element side effects, matrix resize, other shapes,
Windows/MSVC, strict Neuro C++20, a versioned shared package or downstream use.
No undefined invalid-row access is used as a compatibility requirement. A future
repair must be checked against these diagnostic observations and a reviewed safe
contract. Independent fixture/guarantee review remains required.

Reverting the staged experiment retains the direct legacy controls and all
pinned source inputs.
