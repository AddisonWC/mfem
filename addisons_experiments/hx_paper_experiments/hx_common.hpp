// Assembly and additive HX components shared by the stress and elasticity drivers.
#ifndef HX_PAPER_COMMON_HPP
#define HX_PAPER_COMMON_HPP

#include "mfem.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#ifndef MFEM_USE_SUITESPARSE
#error "hx_paper requires MFEM built with SuiteSparse (UMFPACK)"
#endif

namespace hx
{
using namespace mfem;
using namespace std;
using MatrixPtr = unique_ptr<SparseMatrix>;
using Hierarchy = vector<unique_ptr<Mesh>>;

inline Hierarchy Refine(const string &path, int levels)
{
   MFEM_VERIFY(levels >= 0, "Negative number of refinements");
   Hierarchy meshes;
   meshes.emplace_back(new Mesh(path.c_str(), 1, 1));
   Mesh &mesh = *meshes.front();
   MFEM_VERIFY(mesh.Dimension() == 2 && mesh.SpaceDimension() == 2 &&
               !mesh.Nonconforming() && !mesh.GetNodes() &&
               mesh.GetNumGeometries(2) == 1 &&
               mesh.GetElementBaseGeometry(0) == Geometry::TRIANGLE,
               "Expected a straight-sided conforming triangle mesh");
   for (int l = 0; l < levels; l++)
   {
      meshes.emplace_back(new Mesh(*meshes.back()));
      meshes.back()->UniformRefinement();
   }
   return meshes;
}

// The continuous tensor space is P1 for all three stress elements.
struct Spaces
{
   unique_ptr<FiniteElementCollection> stress, potential;
   H1_FECollection h1{1, 2};

   explicit Spaces(const string &element)
   {
      MFEM_VERIFY(element == "jm" || element == "aw" || element == "hz",
                  "Unknown element " << element);
      const bool jm = element == "jm";
      stress.reset(FiniteElementCollection::New(jm ? "JM_2D_P1_SplitVertex" :
                   (element == "aw" ? "AW_2D_P3" : "HZ_2D_P3")));
      potential.reset(FiniteElementCollection::New(jm ? "HCT_2D_P3" : "Argyris_2D_P5"));
   }
};

// ComputeElementMatrix (used for the Gaussian load) does not apply domain
// markers. Select the material inside the integrator for both assembly paths.
template <typename LocalIntegrator>
class MaterialIntegrator : public BilinearFormIntegrator
{
   LocalIntegrator structure, inclusions;
public:
   MaterialIntegrator(const DenseMatrix &A, const DenseMatrix &Ai)
      : structure(A), inclusions(Ai) { }
   void AssembleElementMatrix(const FiniteElement &el, ElementTransformation &T,
                              DenseMatrix &matrix) override
   {
      auto &integrator = T.Attribute == 2 ? inclusions : structure;
      integrator.AssembleElementMatrix(el, T, matrix);
   }
};


// Symmetric tensors in Mandel coordinates (xx, yy, sqrt(2) xy), in which the
// Frobenius product is the Euclidean one.
inline void Mandel(const DenseTensor &shape, int i, real_t v[3])
{
   v[0] = shape(0,0,i); v[1] = shape(1,1,i); v[2] = M_SQRT2*shape(0,1,i);
}

/// A rule of the given order, applied to each Alfeld subtriangle for macro
/// elements. @a split owns the split rule when one is made.
inline const IntegrationRule *ElementRule(const FiniteElement &el, int order,
                                          unique_ptr<IntegrationRule> &split)
{
   const IntegrationRule &base = IntRules.Get(el.GetGeomType(), order);
   if (el.GetIntegrationPartition() != FiniteElement::IntegrationPartition::ALFELD)
   {
      return &base;
   }
   split.reset(base.ApplyToTriangleAlfeldSplit());
   return split.get();
}

/// (A sigma, tau) for a constant compliance matrix A in Mandel coordinates.
class ComplianceMassIntegrator : public BilinearFormIntegrator
{
   const DenseMatrix &A;
public:
   explicit ComplianceMassIntegrator(const DenseMatrix &a) : A(a) { }
   void AssembleElementMatrix(const FiniteElement &el, ElementTransformation &T,
                              DenseMatrix &elmat) override
   {
      const int dof = el.GetDof();
      DenseTensor shape(2, 2, dof);
      DenseMatrix V(3, dof), AV(3, dof);
      elmat.SetSize(dof);
      elmat = 0.0;
      unique_ptr<IntegrationRule> split;
      const IntegrationRule *ir = ElementRule(el, T.OrderW() + 2*el.GetOrder(),
                                              split);
      for (int q = 0; q < ir->GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir->IntPoint(q);
         T.SetIntPoint(&ip);
         el.CalcMShape(T, shape);
         for (int i = 0; i < dof; i++) { Mandel(shape, i, V.GetColumn(i)); }
         Mult(A, V, AV);
         AddMult_a_AtB(ip.weight*T.Weight(), V, AV, elmat);
      }
   }
};

/** (A airy phi, airy psi) with airy(phi) = [phi_yy, -phi_xy; -phi_xy, phi_xx].
    This is the H^2 seminorm part of the potential operator. */
class ComplianceAiryIntegrator : public BilinearFormIntegrator
{
   const DenseMatrix &A;
public:
   explicit ComplianceAiryIntegrator(const DenseMatrix &a) : A(a) { }
   void AssembleElementMatrix(const FiniteElement &el, ElementTransformation &T,
                              DenseMatrix &elmat) override
   {
      const int dof = el.GetDof();
      DenseMatrix hessian(dof, 3), V(3, dof), AV(3, dof);
      elmat.SetSize(dof);
      elmat = 0.0;
      unique_ptr<IntegrationRule> split;
      const IntegrationRule *ir = ElementRule(el, 2*el.GetOrder() - 4 + T.OrderW(),
                                              split);
      for (int q = 0; q < ir->GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir->IntPoint(q);
         T.SetIntPoint(&ip);
         el.CalcPhysHessian(T, hessian); // columns (xx, xy, yy)
         for (int i = 0; i < dof; i++)
         {
            V(0,i) = hessian(i,2); V(1,i) = hessian(i,0);
            V(2,i) = -M_SQRT2*hessian(i,1);
         }
         Mult(A, V, AV);
         AddMult_a_AtB(ip.weight*T.Weight(), V, AV, elmat);
      }
   }
};

/** The full H^2 norm on the potential space,
    (A airy phi, airy psi) + c [(phi, psi) + (grad phi, grad psi)],
    with c = tr(A)/3, so that it is beta ||.||_{H^2}^2 for A = beta I. Each term
    uses the lowest quadrature order that is exact on affine meshes. */
class ComplianceH2Integrator : public BilinearFormIntegrator
{
   ComplianceAiryIntegrator airy;
   const real_t c;
public:
   explicit ComplianceH2Integrator(const DenseMatrix &a)
      : airy(a), c(a.Trace()/3) { }
   void AssembleElementMatrix(const FiniteElement &el, ElementTransformation &T,
                              DenseMatrix &elmat) override
   {
      airy.AssembleElementMatrix(el, T, elmat);
      const int dof = el.GetDof();
      Vector shape(dof);
      DenseMatrix dshape(dof, 2);
      unique_ptr<IntegrationRule> split;
      const IntegrationRule *ir = ElementRule(el, 2*el.GetOrder() + T.OrderW(),
                                              split);
      for (int q = 0; q < ir->GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir->IntPoint(q);
         T.SetIntPoint(&ip);
         el.CalcPhysShape(T, shape);
         AddMult_a_VVt(c*ip.weight*T.Weight(), shape, elmat);
      }
      ir = ElementRule(el, 2*el.GetOrder() - 2 + T.OrderW(), split);
      for (int q = 0; q < ir->GetNPoints(); q++)
      {
         const IntegrationPoint &ip = ir->IntPoint(q);
         T.SetIntPoint(&ip);
         el.CalcPhysDShape(T, dshape);
         AddMult_a_AAt(c*ip.weight*T.Weight(), dshape, elmat);
      }
   }
};

inline MatrixPtr Assemble(BilinearForm &form)
{
   form.Assemble();
   form.Finalize();
   return MatrixPtr(form.LoseMat());
}

inline MatrixPtr Interpolation(FiniteElementSpace &domain,
                                              FiniteElementSpace &range,
                                              DiscreteInterpolator *interpolator)
{
   DiscreteLinearOperator op(&domain, &range);
   op.AddDomainInterpolator(interpolator);
   op.Assemble();
   op.Finalize();
   return MatrixPtr(op.LoseMat());
}

inline MatrixPtr AssembleH1(FiniteElementSpace &fes,
                                           Coefficient &c)
{
   // Use Frobenius products for (xx, xy, yy) and scale only the H1 mass.
   DenseMatrix frobenius(3);
   frobenius = 0.0;
   frobenius(0,0) = frobenius(2,2) = 1.0; frobenius(1,1) = 2.0;
   MatrixConstantCoefficient h1_diffusion(frobenius);
   ScalarMatrixProductCoefficient h1_mass(c,h1_diffusion);
   BilinearForm form(&fes);
   form.AddDomainIntegrator(new VectorMassIntegrator(h1_mass));
   form.AddDomainIntegrator(new VectorDiffusionIntegrator(h1_diffusion));
   return Assemble(form);
}

inline MatrixPtr AssembleH2(FiniteElementSpace &fes, const DenseMatrix &A,
                            const DenseMatrix &Ai)
{
   BilinearForm form(&fes);
   form.AddDomainIntegrator(new MaterialIntegrator<ComplianceH2Integrator>(A, Ai));
   return Assemble(form);
}

// Argyris requires a single Hessian at each new interface vertex. The two
// parent traces can differ. Weight their contributions by beta so a coarse
// correction in the low-beta material cannot induce large energy across the edge.
inline void WeightInterfaceHessians(FiniteElementSpace &fine,
                                    FiniteElementSpace &coarse,
                                    SparseMatrix &P, PWConstCoefficient &beta)
{
   Mesh &mesh = *fine.GetMesh();
   const int first = coarse.GetMesh()->GetNV();
   vector<int> material(mesh.GetNV());
   vector<real_t> total(mesh.GetNV());
   Array<int> vertices, dofs;
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      mesh.GetElementVertices(e, vertices);
      const int attr = mesh.GetAttribute(e);
      for (int v : vertices)
      {
         if (v < first) { continue; }
         if (material[v] == 0) { material[v] = attr; }
         if (material[v] != attr) { material[v] = -1; }
         total[v] += beta(attr);
      }
   }

   // Keep MFEM's interpolation rows except for the three second derivatives.
   vector<real_t> denominator(P.Height());
   for (int v = first; v < mesh.GetNV(); v++)
   {
      if (material[v] != -1) { continue; }
      fine.GetVertexDofs(v, dofs);
      for (int i = 3; i < dofs.Size(); i++) { denominator[dofs[i]] = total[v]; }
   }
   SparseMatrix weighted(P.Height(), P.Width());
   Array<int> cols;
   Vector row;
   for (int r = 0; r < P.Height(); r++)
   {
      if (denominator[r] != 0) { continue; }
      P.GetRow(r, cols, row);
      weighted.AddRow(r, cols, row);
   }

   const auto &ref = mesh.GetRefinementTransforms();
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      fine.GetElementDofs(e, dofs);
      DenseMatrix local;
      for (int i = 0; i < dofs.Size(); i++)
      {
         const int r = dofs[i];
         if (r < 0 || denominator[r] == 0) { continue; }
         if (!local.Height())
         {
            // Argyris evaluates the physical coarse jets directly.
            const auto &emb = ref.embeddings[e];
            IsoparametricTransformation child;
            child.SetIdentityTransformation(Geometry::TRIANGLE);
            child.SetPointMat(ref.point_matrices[Geometry::TRIANGLE](emb.matrix));
            coarse.GetElementDofs(emb.parent, cols);
            fine.GetFE(e)->GetPhysicalTransferMatrix(
               DenseMatrix(), child, *fine.GetElementTransformation(e), local);
         }
         Vector values;
         local.GetRow(i, values);
         values *= beta(mesh.GetAttribute(e))/denominator[r];
         weighted.AddRow(r, cols, values);
      }
   }
   weighted.Finalize();
   P.Swap(weighted);
}

/** One auxiliary space on every mesh level. The space on level l is built
    from a FiniteElementCollection on meshes[l]; operators are rediscretized
    and must be nonsingular. */
class AuxiliaryInverse
{
   vector<unique_ptr<FiniteElementSpace>> spaces;
   vector<MatrixPtr> operators, prolongations;
   vector<unique_ptr<Solver>> smoothers;
   unique_ptr<Solver> inverse;
   MatrixPtr basis;
public:
   using FormBuilder = function<MatrixPtr(FiniteElementSpace &)>;

   // The optional basis maps independent coefficients to the full space.
   // Its dual transpose recovers independent coefficients after refinement.
   // For orthonormal columns the basis itself is the dual.
   using BasisBuilder = function<MatrixPtr(
      FiniteElementSpace &, MatrixPtr &)>;

   AuxiliaryInverse(const Hierarchy &meshes,
                    const FiniteElementCollection &fec, int vdim, bool multigrid,
                    int sweeps, const FormBuilder &build,
                    const BasisBuilder &constrain = {}, bool check = false,
                    PWConstCoefficient *transfer_weights = nullptr)
   {
      const int first = multigrid ? 0 : int(meshes.size()) - 1;
      for (size_t l = first; l < meshes.size(); l++)
      {
         spaces.emplace_back(new FiniteElementSpace(meshes[l].get(), &fec, vdim,
                                                    Ordering::byVDIM));
         FiniteElementSpace &fes = *spaces.back();
         auto op = build(fes);
         auto coarse_basis = std::move(basis);
         MatrixPtr dual;
         if (constrain)
         {
            basis = constrain(fes,dual);
            op.reset(RAP(*basis,*op,*basis));
         }
         operators.push_back(std::move(op));
         if (spaces.size() > 1)
         {
            OperatorHandle T(Operator::MFEM_SPARSEMAT);
            fes.GetTransferOperator(*spaces[spaces.size()-2], T);
            auto &full = *T.As<SparseMatrix>();
            if (transfer_weights)
            {
               WeightInterfaceHessians(fes, *spaces[spaces.size()-2], full,
                                       *transfer_weights);
            }
            if (constrain)
            {
               prolongations.emplace_back(RAP(dual ? *dual : *basis,full,*coarse_basis));
               if (check)
               {
                  MatrixPtr a(Mult(full,*coarse_basis));
                  MatrixPtr b(Mult(*basis,*prolongations.back()));
                  MatrixPtr diff(Add(1.0,*a,-1.0,*b));
                  MFEM_VERIFY(diff->MaxNorm() < 1e-8*a->MaxNorm(),
                              "Prolongation violates the auxiliary constraints");
               }
            }
            else
            {
               T.SetOperatorOwner(false);
               prolongations.emplace_back(&full);
            }
            smoothers.emplace_back(new GSSmoother(*operators.back(), 1, sweeps));
         }
         else
         {
            smoothers.emplace_back(new UMFPackSolver(*operators.back()));
         }
      }
      if (!multigrid) { inverse.reset(smoothers.back().release()); return; }
      Array<Operator *> ops;
      Array<Solver *> levels;
      Array<Operator *> P;
      Array<bool> owned_ops, owned_smoothers, owned_P;
      for (size_t l = 0; l < operators.size(); l++)
      {
         ops.Append(operators[l].get()); levels.Append(smoothers[l].get());
         owned_ops.Append(false); owned_smoothers.Append(false);
      }
      for (auto &p : prolongations) { P.Append(p.get()); owned_P.Append(false); }
      inverse.reset(new Multigrid(ops, levels, P, owned_ops, owned_smoothers,
                                  owned_P));
   }

   FiniteElementSpace &Finest() { return *spaces.back(); }
   const SparseMatrix &Basis() const { return *basis; }
   const Solver &Inverse() const { return *inverse; }
};

/// Exact inverses of the system matrix restricted to each vertex star.
class StarSmoother : public Solver
{
   vector<Array<int>> stars;
   vector<DenseMatrix> inverses;
   mutable Vector rhs, sol;
public:
   StarSmoother(const SparseMatrix &A, FiniteElementSpace &fes,
                const SparseMatrix *restriction = nullptr)
      : Solver(A.Height())
   {
      Mesh &mesh = *fes.GetMesh();
      unique_ptr<Table> v2e(mesh.GetVertexToElementTable());
      vector<int> marker(A.Height(), -1);
      Array<int> dofs, edges, orient, ev;
      for (int v = 0; v < mesh.GetNV(); v++)
      {
         Array<int> star;
         auto include_dof = [&](int i)
         {
            if (marker[i] != v) { marker[i] = v; star.Append(i); }
         };
         auto add = [&](const Array<int> &list)
         {
            for (int d : list)
            {
               const int u = UnsignIndex(d);
               if (!restriction) { include_dof(u); continue; }
               // A constrained vertex can contribute a linear combination
               // of tensor components to one free stress unknown.
               for (int k = restriction->GetI()[u]; k < restriction->GetI()[u+1]; k++)
               {
                  include_dof(restriction->GetJ()[k]);
               }
            }
         };
         fes.GetVertexDofs(v, dofs); add(dofs);
         for (int k = 0; k < v2e->RowSize(v); k++)
         {
            const int e = v2e->GetRow(v)[k];
            fes.GetElementInteriorDofs(e, dofs); add(dofs);
            mesh.GetElementEdges(e, edges, orient);
            for (int edge : edges)
            {
               mesh.GetEdgeVertices(edge, ev);
               if (ev.Find(v) < 0) { continue; }
               fes.GetEdgeInteriorDofs(edge, dofs); add(dofs);
            }
         }
         if (!star.Size()) { continue; }
         DenseMatrix local(star.Size());
         A.GetSubMatrix(star, star, local);
         inverses.emplace_back();
         DenseMatrixInverse(local, true).GetInverseMatrix(inverses.back());
         stars.push_back(star);
      }
   }
   void Mult(const Vector &x, Vector &y) const override
   {
      y = 0.0;
      for (size_t p = 0; p < stars.size(); p++)
      {
         x.GetSubVector(stars[p], rhs);
         sol.SetSize(rhs.Size());
         inverses[p].Mult(rhs, sol);
         y.AddElementVector(stars[p], sol);
      }
   }
   void SetOperator(const Operator &) override { MFEM_ABORT("fixed smoother"); }
};

class AdditiveHX : public Solver
{
   const Solver &R;
   const SparseMatrix &Pi, &J;
   const Solver &LS, &LQ;
   mutable Vector rs, zs, rq, zq;
public:
   AdditiveHX(const Solver &smoother, const SparseMatrix &pi,
              const Solver &ls, const SparseMatrix &airy, const Solver &lq)
      : Solver(smoother.Height()), R(smoother), Pi(pi), J(airy),
        LS(ls), LQ(lq), rs(pi.Width()), zs(pi.Width()),
        rq(airy.Width()), zq(airy.Width()) { }
   void Mult(const Vector &x, Vector &y) const override
   {
      y.SetSize(height);
      R.Mult(x, y);
      y *= 1.0/3;
      Pi.MultTranspose(x, rs);
      LS.Mult(rs, zs);
      Pi.AddMult(zs, y);
      J.MultTranspose(x, rq);
      LQ.Mult(rq, zq);
      J.AddMult(zq, y);
   }
   void SetOperator(const Operator &) override { MFEM_ABORT("fixed HX"); }
};

} // namespace hx
#endif
