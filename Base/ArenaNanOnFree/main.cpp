#include <AMReX.H>
#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <cmath>
#include <type_traits>

using amrex::Real;
using namespace amrex::literals;

// One explicit step of the heat equation, phi += c * Laplacian(phi), where
// c = dt/dx^2. The fluxes of each box are stored in temporary FArrayBoxes
// allocated from the given arena.
//
// The kernels are asynchronous on GPU: they may still be running when the
// temporaries are destroyed at the end of the iteration. With
// The_Async_Arena(), the memory is kept until these kernels are done. With
// The_Arena(), it is freed at once, which is a bug.
void advance (amrex::MultiFab& phi_mf, amrex::Geometry const& geom, Real c,
              amrex::Arena* arena)
{
    phi_mf.FillBoundary(geom.periodicity());

#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (amrex::MFIter mfi(phi_mf); mfi.isValid(); ++mfi) {
        amrex::Box const& bx = mfi.validbox();
        auto const& phi = phi_mf.array(mfi);

        AMREX_D_TERM(amrex::FArrayBox fx_fab(amrex::surroundingNodes(bx,0), 1, arena);,
                     amrex::FArrayBox fy_fab(amrex::surroundingNodes(bx,1), 1, arena);,
                     amrex::FArrayBox fz_fab(amrex::surroundingNodes(bx,2), 1, arena);)
        AMREX_D_TERM(auto const& fx = fx_fab.array();,
                     auto const& fy = fy_fab.array();,
                     auto const& fz = fz_fab.array();)

        amrex::ParallelFor(AMREX_D_DECL(fx_fab.box(), fy_fab.box(), fz_fab.box()),
            AMREX_D_DECL(
            [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                fx(i,j,k) = phi(i-1,j,k) - phi(i,j,k);
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                fy(i,j,k) = phi(i,j-1,k) - phi(i,j,k);
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                fz(i,j,k) = phi(i,j,k-1) - phi(i,j,k);
            }));

        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            phi(i,j,k) -= c * (AMREX_D_TERM(  (fx(i+1,j,k) - fx(i,j,k)),
                                            + (fy(i,j+1,k) - fy(i,j,k)),
                                            + (fz(i,j,k+1) - fz(i,j,k))));
        });
    }
}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    int status = 0;
    {
        int n_cell = 128;
        int max_grid_size = 64;
        int nsteps = 10;
        bool use_async_arena = true;
        {
            amrex::ParmParse pp;
            pp.query("n_cell", n_cell);
            pp.query("max_grid_size", max_grid_size);
            pp.query("nsteps", nsteps);
            pp.query("use_async_arena", use_async_arena);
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
        amrex::MultiFab phi_mf(ba, dm, 1, 1);
        Real const kdx = 2.0_rt * amrex::Math::pi<Real>() / Real(n_cell);
        auto const& phi = phi_mf.arrays();
        amrex::ParallelFor(phi_mf, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
        {
            phi[b](i,j,k) = std::sin(kdx * (Real(i)+0.5_rt));
        });
        Real const c = 0.9_rt / Real(2*AMREX_SPACEDIM);
        Real const decay = 1.0_rt - 2.0_rt*c*(1.0_rt - std::cos(kdx));

        // use_async_arena = 0 introduces the bug to be found.
        amrex::Arena* arena = use_async_arena ? amrex::The_Async_Arena()
                                              : amrex::The_Arena();
        for (int n = 1; n <= nsteps; ++n) {
            advance(phi_mf, geom, c, arena);

            // Checking the valid cells after each step shows where the first
            // NaN appears.
            if (phi_mf.contains_nan(0, 1)) {
                amrex::Print() << "Step " << n << ": phi contains NaN\n";
                status = 1;
                break;
            }
        }

        if (status == 0) {
            Real const factor = std::pow(decay, Real(nsteps));
            amrex::ParallelFor(phi_mf, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
            {
                phi[b](i,j,k) -= factor * std::sin(kdx * (Real(i)+0.5_rt));
            });
            Real const error = phi_mf.norminf();
            amrex::Print() << "Max error: " << error << "\n";
            Real const tol = std::is_same_v<Real,double> ? 1.e-12_rt : 1.e-4_rt;
            if (!(error < tol)) { status = 1; }
        }
        amrex::Print() << (status == 0 ? "PASSED\n" : "FAILED\n");
    }
    amrex::Finalize();
    return status;
}
