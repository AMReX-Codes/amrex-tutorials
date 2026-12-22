#include <AMReX.H>
#include <AMReX_Gpu.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <cmath>
#include <type_traits>
#include <utility>

using amrex::Real;
using namespace amrex::literals;

// One explicit step of the heat equation, new = old + c * Laplacian(old),
// where c = dt/dx^2. In the region, the host does not wait for the GPU after
// each MFIter loop, and the GPU still runs the loops in program order. The
// host waits once, at the end of the function, or not at all if the caller
// has a region of its own.
void advance (amrex::MultiFab& phi_new, amrex::MultiFab& phi_old,
              amrex::Geometry const& geom, Real c)
{
    [[maybe_unused]] amrex::Gpu::DeferredSyncRegion region{};

    phi_old.FillBoundary(geom.periodicity());

    // A temporary MultiFab can be destroyed in the region: its memory is
    // kept until the kernels using it are done.
    amrex::MultiFab lap(phi_old.boxArray(), phi_old.DistributionMap(), 1, 0);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (amrex::MFIter mfi(lap, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const& phi = phi_old.const_array(mfi);
        auto const& l = lap.array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            l(i,j,k) = AMREX_D_TERM(  (phi(i-1,j,k) - 2.0_rt*phi(i,j,k) + phi(i+1,j,k)),
                                    + (phi(i,j-1,k) - 2.0_rt*phi(i,j,k) + phi(i,j+1,k)),
                                    + (phi(i,j,k-1) - 2.0_rt*phi(i,j,k) + phi(i,j,k+1)));
        });
    }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (amrex::MFIter mfi(phi_new, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const& phi = phi_old.const_array(mfi);
        auto const& l = lap.const_array(mfi);
        auto const& pnew = phi_new.array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            pnew(i,j,k) = phi(i,j,k) + c * l(i,j,k);
        });
    }
}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    int status = 0;
    {
        int n_cell = 64;
        int max_grid_size = 16;
        int nsteps = 100;
        int print_int = 20;
        {
            amrex::ParmParse pp;
            pp.query("n_cell", n_cell);
            pp.query("max_grid_size", max_grid_size);
            pp.query("nsteps", nsteps);
            pp.query("print_int", print_int);
        }

        amrex::Box const domain(amrex::IntVect(0), amrex::IntVect(n_cell-1));
        amrex::Geometry const geom(domain,
                                   amrex::RealBox({AMREX_D_DECL(0._rt,0._rt,0._rt)},
                                                  {AMREX_D_DECL(1._rt,1._rt,1._rt)}),
                                   amrex::CoordSys::cartesian,
                                   {AMREX_D_DECL(1,1,1)});
        amrex::BoxArray ba(domain);
        ba.maxSize(max_grid_size);
        amrex::DistributionMapping dm(ba);

        // phi = sin(2 pi x): every step multiplies it by the same factor.
        amrex::MultiFab phi_old(ba, dm, 1, 1);
        amrex::MultiFab phi_new(ba, dm, 1, 1);
        Real const kdx = 2.0_rt * amrex::Math::pi<Real>() / Real(n_cell);
        auto const& phi = phi_old.arrays();
        amrex::ParallelFor(phi_old, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
        {
            phi[b](i,j,k) = std::sin(kdx * (Real(i)+0.5_rt));
        });
        Real const c = 0.9_rt / Real(2*AMREX_SPACEDIM);
        Real const decay = 1.0_rt - 2.0_rt*c*(1.0_rt - std::cos(kdx));

        {
            BL_PROFILE("time_loop");

            // The region in advance is nested in this one, so the host does
            // not wait at the end of each step either.
            [[maybe_unused]] amrex::Gpu::DeferredSyncRegion region{};

            for (int n = 1; n <= nsteps; ++n) {
                advance(phi_new, phi_old, geom, c);
                std::swap(phi_new, phi_old);

                // Reductions return a value to the host, so they wait for
                // the GPU by themselves. They are safe in a region.
                if (print_int > 0 && n % print_int == 0) {
                    amrex::Print() << "Step " << n << ": max = " << phi_old.max(0) << "\n";
                }
            }
        } // The host waits here for all the remaining GPU work.

        Real const factor = std::pow(decay, Real(nsteps));
        auto const& result = phi_old.arrays();
        amrex::ParallelFor(phi_old, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
        {
            result[b](i,j,k) -= factor * std::sin(kdx * (Real(i)+0.5_rt));
        });
        Real const error = phi_old.norminf();
        amrex::Print() << "Max error: " << error << "\n";
        Real const tol = std::is_same_v<Real,double> ? 1.e-12_rt : 1.e-4_rt;
        if (error < tol) {
            amrex::Print() << "PASSED\n";
        } else {
            amrex::Print() << "FAILED\n";
            status = 1;
        }
    }
    amrex::Finalize();
    return status;
}
