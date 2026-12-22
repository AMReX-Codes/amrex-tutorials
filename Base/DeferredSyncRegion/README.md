# DeferredSyncRegion ★★

Make the CPU wait less often for the GPU. By default, the host waits for
the GPU at the end of every `MFIter` loop. Most of the time it does not need
to, because the next thing it does is launch more kernels. A
`Gpu::DeferredSyncRegion` removes these waits: in its scope, the GPU still
runs the loops in program order, and the host waits once, at the end of the
scope. The program solves the heat equation with a region in the function
that advances one step and another around the time loop, and compares the
result to the exact solution of the scheme.

**Key APIs:** `Gpu::DeferredSyncRegion`, `MFIter`, `FillBoundary`,
`MultiFab::max`, `BL_PROFILE`

## How to use it

Declare the region at the top of a function, or around any block of code:

```cpp
void advance (amrex::MultiFab& phi_new, amrex::MultiFab& phi_old, ...)
{
    [[maybe_unused]] amrex::Gpu::DeferredSyncRegion region{};
    // FillBoundary, MFIter loops, ... are written as usual
} // the host waits here
```

Give the object a name. Without one, it is destroyed on the same line and
has no effect. `[[maybe_unused]]` avoids a compiler warning in CPU builds,
where the region does nothing.

Regions nest. A region inside another does not wait at its end; only the
outermost one does. So `advance` returns with its GPU work done when it is
called on its own, and does not wait when the caller, here the time loop,
has a region too.

## What is safe in a region

- **`MFIter` loops and `MultiFab` functions** such as `FillBoundary`,
  `ParallelCopy`, `setVal` and `MultiFab::Copy`. Each one sees the results
  of the GPU work before it.
- **Reductions** such as `MultiFab::sum`, `max` and `norm0`. They return a
  value to the host, so they wait for the GPU by themselves.
- **Temporary `MultiFab`s and `FArrayBox`es.** Their memory is kept until
  the kernels using it are done.

## What needs care

- **Reading GPU results on the host**, for example after `Gpu::copyAsync` to
  host memory. Call `Gpu::streamSynchronize()` first.
- **Other temporaries, such as `Gpu::DeviceVector`.** Their memory is freed
  at once, while kernels may still be using it. Code that relied on the wait
  at the end of a loop breaks when a region is added. Use `Gpu::AsyncVector`,
  or allocate from `The_Async_Arena()`.
- **Libraries that use their own GPU stream.** Call
  `Gpu::streamSynchronize()` before passing them data.

After adding a region, run once on a GPU with `amrex.arena_nan_on_free=1` to
find temporaries that are freed too early; see
[ArenaNanOnFree](../ArenaNanOnFree).

## Is it faster?

It depends on the application, so measure it. The waits cost the most when
the kernels are short; with long kernels or a few large boxes there is
little to gain. `FillBoundary` still waits when it exchanges data with other
MPI ranks.

To measure this program, build for GPU with TinyProfiler on
(`-DAMReX_TINY_PROFILE=ON` or `make TINY_PROFILE=TRUE`), compare the
inclusive time of `time_loop` with and without the two `region` lines, and
use a larger problem, e.g.
`n_cell=128 max_grid_size=32 nsteps=500 print_int=0`. Compare the time of
the whole loop, not of the parts inside it: when the host does not wait, a
timer can stop before the kernels launched in it are done.

On CPU, the region has no effect.

## Build and run

CMake, from the repository root (this example is most useful in a GPU build,
e.g. with `-DAMReX_GPU_BACKEND=CUDA`):

```
cmake -S . -B build -DAMReXTutorials_TOPICS=Base
cmake --build build --target Base_DeferredSyncRegion -j 8
cd build/Base/DeferredSyncRegion && mpiexec -n 2 ./DeferredSyncRegion inputs
```

GNU Make, with AMReX cloned next to this repository (add `USE_CUDA=TRUE`
for a CUDA build, which makes `main3d.gnu.MPI.CUDA.ex`):

```
make -j8
mpiexec -n 2 ./main3d.gnu.MPI.ex inputs
```

## Expected output

```
Step 20: max = 0.9703312236
Step 40: max = 0.9426781807
Step 60: max = 0.9158132097
Step 80: max = 0.8897138517
Step 100: max = 0.8643582878
Max error: 3.158835928e-15
PASSED
```

The error is roundoff and varies between machines.
