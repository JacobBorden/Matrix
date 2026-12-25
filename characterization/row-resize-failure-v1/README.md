# Legacy row resize under element and allocation failures

Run from the canonical Matrix workspace:

```sh
python3 characterization/row-resize-failure-v1/run.py --output /absolute/evidence/directory
```

The runner verifies every immutable input in `../multiplication-v1/sources.json`.
Neuro master `87ee5b2e65fe0a7bb4d1cab1de8feda64b07832c` is compiled as C++17;
Bitmap development `4df8a9cecdce77c9e0eb98b0b0897a0c473c0710` as C++20.
Each header runs in a separate executable. Neuro's strict C++20 constructor-syntax
limitation remains open. No legacy or consumer source is changed.

## Element exceptions

A nonnumeric Value throws a distinct marker before incrementing its live count
at a selected default-construction site or before copying at a selected assignment
site. A three-element row contains asymmetric 17, -31, 59 sentinels. Grow to five
injects at all five new-element constructors and all three retained-element copy
assignments; shrink to two injects at both constructors and both assignments.
Twelve fault cases each check nine predicates: exact propagated marker, selected
site reached, unchanged original shape/values, capacity, storage identity,
cleanup of temporary elements, successful retry with prefix/default values,
retry live count and destruction balance.

## Row buffer allocation

The fixture intercepts only Value array allocations. It arms the allocator
after creating the original row and throws std::bad_alloc before reserving a
new buffer. Both pins must propagate the exception on growth to five and
shrinkage to two. Neither may construct or assign elements, release the old
buffer or change its address, capacity, size or values.

Resizing to three distinguishes the implementations. Neuro returns without
allocating, so the armed call succeeds. Bitmap tries to replace the buffer
even at the same size, so the armed call throws. Preserve the original row on
failure in either case. Whether an equal-size call may invalidate references
on success needs an explicit adapter decision.

With faults disabled, each retry checks allocation and release counts,
the retained prefix, zero-filled growth, and capacity in Neuro bytes or
Bitmap elements. One buffer must remain until scope exit, when all buffers
and elements must be gone.

## Acceptance and limits

The twelve element cases (108 checks), three allocation cases (36 checks)
and final balance check give 145 active checks per execution, including
Release with NDEBUG. Six executions must pass 870 checks in total. A nonzero
build or test, missing execution or incorrect count fails the runner.
Sanitizer errors stop the affected execution. Logs and exact commands are
retained.

Both pinned implementations prepare temporary storage before committing a
size change. These row fixtures do not qualify matrix-wide resize, copy
assignment, system-wide memory exhaustion, throwing destructors, actual
Bitmap Pixel, arbitrary element side effects or supported-platform behavior.
They do not promise reference validity after successful resize. Original storage
identity is checked after the armed call, before retry. No arithmetic API is
instantiated for Value. Unified error/lifetime contracts still require independent
review, followed by full characterization and package qualification. Linux GCC
results do not establish Windows/MSVC or exact-candidate CI acceptance. No shared
package version or downstream migration is accepted by this slice.
