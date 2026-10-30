// Shared measurement for the three auxiliary-multigrid drivers: Lanczos
// extremes of B L in the L inner product (copied from hx_paper's Lanczos, with
// a masked start vector), and PCG iterations for a masked random load.
#ifndef AUX_MG_CONDITION_MG_LANCZOS_HPP
#define AUX_MG_CONDITION_MG_LANCZOS_HPP

#include "mfem.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace mgcond
{
using namespace mfem;

/// Standard-normal vector, zero where mask is zero (gauge or clamped DOFs).
inline Vector MaskedRandom(const Vector &mask, int seed)
{
   std::mt19937 gen(seed);
   std::normal_distribution<double> normal;
   Vector v(mask.Size());
   for (int i = 0; i < v.Size(); i++) { v(i) = mask(i)*normal(gen); }
   return v;
}

inline int CountBelow(const std::vector<double> &a, const std::vector<double> &b,
                      double x)
{
   int count = 0;
   double d = 1.0;
   for (size_t i = 0; i < a.size(); i++)
   {
      d = a[i] - x - (i ? b[i-1]*b[i-1]/d : 0.0);
      if (d == 0.0) { d = -1e-300; }
      if (d < 0.0) { count++; }
   }
   return count;
}

inline double TridiagonalEigenvalue(const std::vector<double> &a,
                                    const std::vector<double> &b, int k)
{
   double lo = a[0], hi = a[0];
   for (size_t i = 0; i < a.size(); i++)
   {
      const double r = (i ? std::abs(b[i-1]) : 0.0) +
                       (i+1 < a.size() ? std::abs(b[i]) : 0.0);
      lo = std::min(lo, a[i] - r); hi = std::max(hi, a[i] + r);
   }
   for (int it = 0; it < 200 && hi - lo > 1e-15*std::max(std::abs(lo), std::abs(hi)); it++)
   {
      const double mid = 0.5*(lo + hi);
      if (CountBelow(a, b, mid) >= k) { hi = mid; } else { lo = mid; }
   }
   return 0.5*(lo + hi);
}

struct Spectrum { double lo = 0, hi = 0; int steps = 0; };

/// hx_paper's Lanczos, started in the complement of the constrained DOFs. Both
/// operators keep that complement invariant, so the Ritz values are those of
/// B L restricted to it.
/// An optional @a canonical map replaces a vector by an equivalent one modulo
/// the kernel of a singular A, to keep kernel components from growing.
inline Spectrum Lanczos(const Operator &A, const Solver &B, const Vector &mask,
                        int max_steps, double tol, int window, int seed,
                        const std::function<void(Vector &)> &canonical = nullptr)
{
   const int n = A.Height();
   max_steps = std::min(n, max_steps);
   std::vector<Vector> Q;
   std::vector<double> alpha, beta, kappa;
   Vector q = MaskedRandom(mask, seed), aq(n), w(n), aw(n);
   if (canonical) { canonical(q); }
   A.Mult(q, aq);
   const double norm = std::sqrt(q*aq);
   q /= norm; aq /= norm;
   Spectrum s;
   for (int k = 0; k < max_steps; k++)
   {
      Q.push_back(q);
      B.Mult(aq, w);
      if (canonical) { canonical(w); }
      alpha.push_back(aq*w);
      for (int pass = 0; pass < 2; pass++)
      {
         A.Mult(w, aw);
         for (const Vector &qj : Q) { w.Add(-(qj*aw), qj); }
      }
      A.Mult(w, aw);
      const double b = std::sqrt(std::max(0.0, double(w*aw)));
      const int m = k + 1;
      s.lo = TridiagonalEigenvalue(alpha, beta, 1);
      s.hi = TridiagonalEigenvalue(alpha, beta, m);
      s.steps = m;
      kappa.push_back(s.hi/s.lo);
      if (b <= 1e-12*s.hi) { break; }
      if (tol > 0 && m > window &&
          std::abs(kappa[m-1] - kappa[m-1-window]) <= tol*kappa[m-1]) { break; }
      beta.push_back(b);
      q = w; q /= b;
      aq = aw; aq /= b;
   }
   return s;
}

/// Measure and print one CSV row; the header is printed when requested.
inline void Report(const std::string &config, const std::string &element,
                   const std::string &mesh, int refinements, int sweeps,
                   const std::string &cycle, const Operator &A, Solver &B,
                   const Vector &mask, bool header,
                   bool range_rhs = false,
                   const std::function<void(Vector &)> &canonical = nullptr)
{
   const Spectrum s = Lanczos(A, B, mask, 300, 1e-6, 5, 1, canonical);
   // A singular L (kernel kept) needs a load in its range.
   Vector b = MaskedRandom(mask, 2);
   if (range_rhs) { const Vector z(b); A.Mult(z, b); }
   Vector x(b.Size());
   x = 0.0;
   CGSolver cg;
   cg.SetOperator(A); cg.SetPreconditioner(B);
   cg.SetRelTol(1e-8); cg.SetAbsTol(0.0);
   cg.SetMaxIter(2000); cg.SetPrintLevel(-1);
   cg.Mult(b, x);
   if (header)
   {
      std::cout << "config,element,mesh,refinements,gs_sweeps,cycle,n,"
                "lambda_min,lambda_max,kappa,lanczos_steps,pcg_its,pcg_converged\n";
   }
   std::cout.precision(8);
   std::cout << config << ',' << element << ',' << mesh << ',' << refinements << ','
             << sweeps << ',' << cycle << ',' << A.Height() << ',' << s.lo << ','
             << s.hi << ',' << s.hi/s.lo << ',' << s.steps << ','
             << cg.GetNumIterations() << ',' << cg.GetConverged() << std::endl;
}

} // namespace mgcond

#endif
