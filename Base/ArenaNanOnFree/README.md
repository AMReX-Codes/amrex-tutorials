# ArenaNanOnFree ★★

Find GPU kernels that use memory after it has been freed. Kernels are
asynchronous on GPU: a temporary can go out of scope while kernels that use
it are still running. The results are then wrong in a way that changes from
run to run, or they are right by luck, because the freed memory still holds
the old values. With the runtime parameter `amrex.arena_nan_on_free=1`,
AMReX overwrites memory when it is freed. Floating-point numbers in it read
as NaN, so the bug shows up as NaNs in the results.

The program solves the heat equation with the fluxes of each box in
temporary `FArrayBox`es. It is correct by default, and
`use_async_arena=0` introduces the bug for you to find.

**Key APIs:** `amrex.arena_nan_on_free`, `The_Async_Arena`, `The_Arena`,
`FArrayBox`, `MultiFab::contains_nan`

## Finding the bug

This needs a GPU build. On CPU the kernels are done before the temporaries
are destroyed, so there is no bug.

1. Run with the bug and without the debugging option. The error is large
   and different in every run:

   ```
   $ ./ArenaNanOnFree inputs use_async_arena=0 amrex.arena_nan_on_free=0
   Max error: 0.06777079043
   FAILED
   ```

   With a single box (add `max_grid_size=128` and use one MPI rank), the
   same code usually passes, and the bug goes unnoticed.

2. Turn on the option. The bug now shows in the first step, with a single
   box too:

   ```
   $ ./ArenaNanOnFree inputs use_async_arena=0 amrex.arena_nan_on_free=1
   Step 1: phi contains NaN
   FAILED
   ```

3. Find the function that makes the first NaN by checking its output with
   `mf.contains_nan(0, mf.nComp())`, as the program does after `advance`.
   Then look for temporaries in that function that are destroyed while
   kernels may still be using them.

   This form of `contains_nan` checks the valid cells only. Without
   arguments it checks the ghost cells too, and with the option on, ghost
   cells that have not been filled yet can hold NaN in correct code.

4. Fix the temporary, and run with the option again.

## Fixing it

Allocate the temporary from `The_Async_Arena()`. Memory freed there is kept
until the kernels already launched are done:

```cpp
amrex::FArrayBox fx_fab(amrex::surroundingNodes(bx,0), 1, amrex::The_Async_Arena());
```

For a vector, use `Gpu::AsyncVector` in place of `Gpu::DeviceVector`.
Calling `Gpu::streamSynchronize()` before the temporary is destroyed is also
correct, but it makes the host wait.

## Using it in your own code

- No change to the code is needed. Add `amrex.arena_nan_on_free=1` to the
  inputs file or the command line, or set the environment variable
  `AMREX_ARENA_NAN_ON_FREE=1`, which is convenient for a whole test suite.
- Try it when results on GPU change from run to run or differ from those on
  CPU, and after adding a `Gpu::DeferredSyncRegion` or a
  `Gpu::NoSyncRegion`, since a temporary may have relied on the waits they
  remove (see [DeferredSyncRegion](../DeferredSyncRegion)).
- Integers in freed memory read as -1, so a freed index array can cause a
  crash instead of NaNs.
- The bug depends on timing, so a run without NaNs does not prove that the
  code is correct.
- It makes runs slower. Use it for debugging only.

## Build and run

CMake, from the repository root, for a CUDA GPU:

```
cmake -S . -B build -DAMReXTutorials_TOPICS=Base -DAMReX_GPU_BACKEND=CUDA
cmake --build build --target Base_ArenaNanOnFree -j 8
cd build/Base/ArenaNanOnFree && ./ArenaNanOnFree inputs
```

GNU Make, with AMReX cloned next to this repository:

```
make -j8 USE_CUDA=TRUE
./main3d.gnu.MPI.CUDA.ex inputs
```

## Expected output

With the default inputs, i.e. without the bug and with the option on:

```
Max error: 4.582959972e-16
PASSED
```

The error is roundoff and varies between machines.
