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
    Since div airy = 0, this is the system form on Airy stresses: the H^2
    seminorm part of L_Q, and J^T M_A J (checked by -check). */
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
    with c = tr(A)/3, so that it is tau ||.||_{H^2}^2 for A = tau I. Each term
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

/// Straight, conforming, connected triangle meshes only. Returns the number of
/// holes, 1 - (V - E + F).
inline int CheckMesh(Mesh &mesh)
{
   MFEM_VERIFY(mesh.Dimension() == 2 && mesh.SpaceDimension() == 2,
               "the mesh must be planar and two-dimensional");
   MFEM_VERIFY(!mesh.Nonconforming() && !mesh.NURBSext,
               "the mesh must be conforming and not NURBS");
   MFEM_VERIFY(!mesh.GetNodes() ||
               mesh.GetNodes()->FESpace()->GetMaxElementOrder() == 1,
               "the mesh must have straight (affine) elements");
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      MFEM_VERIFY(mesh.GetElementBaseGeometry(e) == Geometry::TRIANGLE,
                  "the mesh must contain only triangles");
   }
   const Table &neighbors = mesh.ElementToElementTable();
   vector<char> seen(mesh.GetNE(), 0);
   vector<int> pending(1, 0);
   seen[0] = 1;
   for (size_t k = 0; k < pending.size(); k++)
   {
      for (int j = 0; j < neighbors.RowSize(pending[k]); j++)
      {
         const int other = neighbors.GetRow(pending[k])[j];
         if (!seen[other]) { seen[other] = 1; pending.push_back(other); }
      }
   }
   MFEM_VERIFY(pending.size() == size_t(mesh.GetNE()),
               "the mesh must be connected (the hole count assumes one component)");
   return 1 - (mesh.GetNV() - mesh.GetNEdges() + mesh.GetNE());
}

inline unique_ptr<SparseMatrix> Assemble(BilinearForm &form)
{
   form.Assemble();
   form.Finalize();
   return unique_ptr<SparseMatrix>(form.LoseMat());
}

inline unique_ptr<SparseMatrix> Interpolation(FiniteElementSpace &domain,
                                              FiniteElementSpace &range,
                                              DiscreteInterpolator *interpolator)
{
   DiscreteLinearOperator op(&domain, &range);
   op.AddDomainInterpolator(interpolator);
   op.Assemble();
   op.Finalize();
   return unique_ptr<SparseMatrix>(op.LoseMat());
}

inline unique_ptr<SparseMatrix> AssembleH1(FiniteElementSpace &fes,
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

inline unique_ptr<SparseMatrix> AssembleH1(FiniteElementSpace &fes, real_t c)
{
   ConstantCoefficient weight(c);
   return AssembleH1(fes,weight);
}

// At new interface vertices the coarse Argyris Hessian has two traces.
// Average these rows with the material weights to avoid transferring
// curvature from the low-weight side to the high-weight side.
inline void WeightInterfaceHessians(FiniteElementSpace &fes, FiniteElementSpace &cf,
                                    SparseMatrix &full, PWConstCoefficient &weightByMaterial)
{
   auto &fm=*fes.GetMesh();


   auto mark=[](FiniteElementSpace &f) {
      vector<int> m(f.GetNDofs());
      Array<int> a;
      for(int k=0;k<f.GetNE();k++){
         f.GetElementDofs(k,a);
         for(int j:a) m[j<0?-1-j:j]|=f.GetMesh()->GetAttribute(k);
      }
      return m;
   };
   auto mf=mark(fes);
   vector<int> hess(fes.GetNDofs());
   Array<int> v;
   for(int j=cf.GetMesh()->GetNV();j<fm.GetNV();j++){
      fes.GetVertexDofs(j,v);
      for(int i=3;i<v.Size();i++) if(mf[v[i]]==3)hess[v[i]]=1;
   }
   if(std::count(hess.begin(),hess.end(),1)){
      SparseMatrix fixed(full.Height(),full.Width());
      Array<int> col,fd,cd;
      Vector row;
      vector<double> wt(full.Height());
      for(int i=0;i<full.Height();i++) if(!hess[i]){
         full.GetRow(i,col,row);fixed.AddRow(i,col,row);
      }
      auto weight=[&](int k){return weightByMaterial(fm.GetAttribute(k));};
      for(int k=0;k<fm.GetNE();k++){
         fes.GetElementDofs(k,fd);
         for(int r:fd) if(r>=0 && hess[r])wt[r]+=weight(k);
      }
      const auto &ref=fm.GetRefinementTransforms();
      for(int k=0;k<fm.GetNE();k++){
         fes.GetElementDofs(k,fd);
         DenseMatrix phys,refmat;
         for(int i=0;i<fd.Size();i++){
            int r=fd[i];
            if(r<0||!hess[r])continue;
            if(!phys.Height()){
               const auto &emb=ref.embeddings[k];
               IsoparametricTransformation child;
               child.SetIdentityTransformation(Geometry::TRIANGLE);
               child.SetPointMat(ref.point_matrices[Geometry::TRIANGLE](emb.matrix));
               cf.GetElementDofs(emb.parent,cd);
               fes.GetFE(k)->GetPhysicalTransferMatrix(refmat,child,*fes.GetElementTransformation(k),phys);
            }
            Vector u;
            phys.GetRow(i,u);u*=weight(k)/wt[r];
            fixed.AddRow(r,cd,u);
         }
      }
      fixed.Finalize();full.Swap(fixed);
   }
}

/** One auxiliary space on every mesh level. The space on level l is built
    from a FiniteElementCollection on meshes[l]; operators are rediscretized
    and must be nonsingular. */
class AuxiliaryInverse
{
   vector<unique_ptr<FiniteElementSpace>> spaces;
   vector<unique_ptr<SparseMatrix>> operators, prolongations;
   vector<unique_ptr<Solver>> smoothers;
   unique_ptr<Solver> inverse;
   unique_ptr<SparseMatrix> basis;
public:
   using FormBuilder = function<unique_ptr<SparseMatrix>(FiniteElementSpace &)>;

   // The optional basis maps independent coefficients to the full space.
   // Its dual transpose recovers independent coefficients after refinement.
   // For orthonormal columns the basis itself is the dual.
   using BasisBuilder = function<unique_ptr<SparseMatrix>(
      FiniteElementSpace &, unique_ptr<SparseMatrix> &)>;

   AuxiliaryInverse(const vector<unique_ptr<Mesh>> &meshes,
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
         unique_ptr<SparseMatrix> dual;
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
                  unique_ptr<SparseMatrix> a(Mult(full,*coarse_basis));
                  unique_ptr<SparseMatrix> b(Mult(*basis,*prolongations.back()));
                  unique_ptr<SparseMatrix> diff(Add(1.0,*a,-1.0,*b));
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
   const SparseMatrix &FinestOperator() const { return *operators.back(); }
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
      Table *v2e = mesh.GetVertexToElementTable();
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
      delete v2e;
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
   const real_t damping;
   const SparseMatrix &Pi, &J;
   const Solver &LS, &LQ;
   mutable Vector rs, zs, rq, zq, correction;
public:
   AdditiveHX(const Solver &smoother, real_t w, const SparseMatrix &pi,
              const Solver &ls, const SparseMatrix &airy, const Solver &lq)
      : Solver(smoother.Height()), R(smoother), damping(w), Pi(pi), J(airy),
        LS(ls), LQ(lq), rs(pi.Width()), zs(pi.Width()),
        rq(airy.Width()), zq(airy.Width()), correction(height) { }
   void Mult(const Vector &x, Vector &y) const override
   {
      y.SetSize(height);
      R.Mult(x, y);
      y *= damping;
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
