# Design principles for high-performance numerical kernels

**Every frequently executed numerical kernel should compile to machine code as efficient as a hand-written loop over raw pointers.** Use containers to own storage and views to pass contiguous ranges. Establish sizes, layout and aliasing guarantees at the call boundary so the kernel can focus on arithmetic. Verify numerical results, inspect the generated instructions and measure execution time.

## Validate inputs before computation

Check each condition once and reuse the result for as long as the condition holds. Keep required entry checks active in release builds.

| Stage | Responsibility |
| --- | --- |
| Construction and binding | Establish model capabilities, dimensions, units, layout, strides and optional outputs. Check for overflow when multiplying dimensions. Allocate reusable workspaces. |
| Before each request | Check the lengths, storage and read and write ranges of caller-supplied arrays. Verify that inputs are finite. Check configuration-dependent geometry before using each configuration. |
| Inside the kernel | Use the validated lengths, contiguous ranges and selected algorithm. Keep repeated checks, allocations, per-element algorithm selection and exception handling out of the loop. |
| Once results are available | Check conditions that depend on the new results. Follow the [scientific failure rules](design-principles.md#scientific-failures) to prevent invalid results from being published, gathered or committed. |

Suppose the caller has verified that a contiguous array contains exactly `B * D` elements and that the product fits in `std::size_t`. For every index `0 <= i < B`, the range `subspan(i * D, D)` lies within the array. The loop can take each slice directly. After reallocating, swapping or restoring storage, reacquire the views and recheck any assumptions the operation may have invalidated.

## Make aliasing guarantees explicit

The storage owner must keep the data alive for the duration of every borrow. When separate allocations guarantee disjoint ranges, rely on that guarantee. For externally supplied views, check the actual ranges before calling the kernel. Comparing starting addresses alone misses partial overlap. A `const` view can still refer to storage that another argument writes.

**Use `__restrict__` on kernel pointer parameters when the caller guarantees that the arrays do not overlap.** In the example below, each array contains at least `n` elements and the input and output ranges are disjoint. The public interface can accept spans and pass their `.data()` pointers and the validated length to the kernel.

```cpp
inline void subtract_scaled(std::size_t n, Real scale, const Real* __restrict__ input,
                            Real* __restrict__ output) noexcept {
    for (std::size_t i = 0; i < n; ++i) {
        output[i] -= scale * input[i];
    }
}
```

Violating a `__restrict__` guarantee can produce incorrect results. For an in-place update, use one writable pointer to read and modify the same array. If an algorithm permits overlapping ranges, use a loop that handles the overlap or a separate workspace. Never pass overlapping input and output ranges as independent restricted pointers.

## Account for memory traffic

Make the index that varies fastest in the main loop contiguous in memory. Arrange the loop order so adjacent iterations access adjacent elements. For each update, count the bytes read, written, zeroed or copied, including traffic through temporary arrays. Skip zeroing outputs that the kernel overwrites in full.

Before fusing loops, check data dependencies, floating-point operation order and the last use of each intermediate value. Move execution mode selection and dynamic dispatch outside the inner loop.

### Optimizations to evaluate for PIMD

The current [array and evaluation contracts](../modules/pimd/doc_design/contracts-zh.md) define data layout and physical meaning. The following comparisons are planned for the physical kernels. Full-trajectory performance has yet to be measured.

- **Bead evaluation and propagation.** For coordinates of shape `[B,D]`, store the `D` degrees of freedom of each of the `B` beads contiguously. Pass one slice per bead to the model. When a propagation step applies the same update to every element, traverse the flat array directly. Allocate gradients, Hessians and virials only on request. Avoid redundant copies and zeroing. Preserve raw gradients until all estimators that need them have run.
- **Normal-mode transforms.** At a fixed degree of freedom, consecutive beads are `D` elements apart. For representative bead counts and system sizes, compare strided batches, blocking, contiguous transforms after transposition and suitable BLAS or FFT implementations. Include both transposes, workspace costs and communication in the cost per step. Verify the transform convention and normalization.
- **Cache and SIMD.** Measure working sets that fit in cache and those that exceed it. Inspect automatic vectorization before evaluating 64-byte alignment or specialized instructions. A bead slice retains the base address alignment only if its byte offset is a multiple of that alignment.

## Compare against a raw-pointer loop

Follow the [performance comparison procedure](scientific-computing.md#performance-comparisons). Verify numerical equivalence first. Compare the kernel and the hand-written loop with the same compiler, flags, data layout, aliasing guarantees and inputs. Cover empty ranges, short arrays, lengths that are not multiples of the SIMD width and representative production sizes.

Inspect vectorization reports and optimized assembly. Compare vector widths, loads and stores, branches inside the loop, function calls and runtime alias checks. Register allocation and instruction scheduling can differ while producing equally efficient code. Investigate extra scalar loops, redundant loads and repeated checks.

Measure time per element and time per complete step over repeated runs. Report the spread and separate computation, data movement, communication and I/O costs. Limit conclusions from a microbenchmark to the kernel it measures.
