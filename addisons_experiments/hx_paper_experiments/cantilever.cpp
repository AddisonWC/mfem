// Hellinger-Reissner plane strain on the cantilever.
// The trial stress is lift + P*s, with homogeneous normal trace for P*s.
// The clamped boundary contributes zero to the first equation.
#include "hx_common.hpp"
#include <iomanip>
#include <limits>

using namespace mfem;
using namespace std;
using namespace hx;

namespace
{
DenseMatrix Compliance(real_t lambda, real_t mu)
{
   // Mandel coordinates (xx, yy, sqrt(2) xy). Split into mean and deviator.
   const real_t dev = 0.5/mu, vol = 0.5/(lambda+mu);
   DenseMatrix C(3);
   C = 0.0;
   C(0,0) = C(1,1) = (vol+dev)/2;
   C(0,1) = C(1,0) = (vol-dev)/2;
   C(2,2) = dev;
   return C;
}

struct Edge
{
   int index, a, b;
   real_t dx, dy, length;
   bool loaded;
};

struct Boundary
{
   vector<Edge> edges;
   vector<int> component, incident;
   vector<bool> corner;
   int components = 0;
   real_t left, right, length = 0;

   explicit Boundary(Mesh &mesh)
      : component(mesh.GetNV(), -1), incident(mesh.GetNV(), -1),
        corner(mesh.GetNV(), false)
   {
      left = right = mesh.GetVertex(0)[0];
      for (int i = 1; i < mesh.GetNV(); i++)
      {
         left = min(left, mesh.GetVertex(i)[0]);
         right = max(right, mesh.GetVertex(i)[0]);
      }
      // Identify the support and load from the two vertical sides.
      vector<vector<int>> adj(mesh.GetNV());
      Array<int> v;
      int supports = 0;
      for (int i = 0; i < mesh.GetNBE(); i++)
      {
         const int e = mesh.GetBdrElementFaceIndex(i);
         mesh.GetEdgeVertices(e, v);
         const real_t *p = mesh.GetVertex(v[0]), *q = mesh.GetVertex(v[1]);
         if (p[0] == left && q[0] == left) { supports++; continue; }
         const real_t dx = q[0]-p[0], dy = q[1]-p[1], l = hypot(dx,dy);
         const bool load = p[0] == right && q[0] == right;
         if (load) { length += l; }
         for (int u : v)
         {
            if (incident[u] >= 0)
            {
               const Edge &f = edges[incident[u]];
               // Allow for rounding of coordinates along straight segments.
               corner[u] = abs(dx*f.dy-dy*f.dx) > 1e-7*l*f.length;
            }
            incident[u] = edges.size();
         }
         edges.push_back({e,v[0],v[1],dx,dy,l,load});
         adj[v[0]].push_back(v[1]);
         adj[v[1]].push_back(v[0]);
      }
      MFEM_VERIFY(length > 0 && supports, "Need vertical left and right sides");
      for (int i = 0; i < mesh.GetNV(); i++)
      {
         if (adj[i].empty() || component[i] >= 0) { continue; }
         vector<int> todo(1,i);
         component[i] = components;
         for (size_t j = 0; j < todo.size(); j++)
         {
            for (int vtx : adj[todo[j]])
            {
               if (component[vtx] >= 0) { continue; }
               component[vtx] = components;
               todo.push_back(vtx);
            }
         }
         components++;
      }
   }

   Vector Lift(FiniteElementSpace &stress, bool jm) const
   {
      Vector lift(stress.GetVSize());
      lift = 0.0;
      Array<int> d;
      for (const Edge &e : edges)
      {
         if (!e.loaded) { continue; }
         stress.GetEdgeInteriorDofs(e.index,d);
         if (jm)
         {
            // Endpoint nt values, invariant under reversal of both n and t.
            lift(d[1]) = lift(d[3]) = -1/length;
         }
         else
         {
            // AW/HZ share vertex tensors. Keep zero stress at the junctions
            // with free edges and prescribe both moments of uniform traction.
            lift(d[1]) = -e.length/length;
            for (int v : {e.a,e.b})
            {
               if (corner[v]) { continue; }
               stress.GetVertexDofs(v,d);
               lift(d[1]) = -1/length;
            }
         }
      }
      return lift;
   }

   // Columns span homogeneous corrections. On each traction component
   // an Airy potential has an independent affine trace and constant gradient.
   // The full H2 form controls all affine functions, so no gauge is needed.
   MatrixPtr Restriction(FiniteElementSpace &fes, bool airy = false,
                         MatrixPtr *dual = nullptr) const
   {
      const int n = fes.GetVSize();
      vector<char> fixed(n,0);
      vector<vector<pair<int,real_t>>> cols(airy ? 3*components : 0);
      Array<int> d;
      for (int v = 0; v < fes.GetMesh()->GetNV(); v++)
      {
         if (component[v] < 0) { continue; }
         fes.GetVertexVDofs(v,d);
         for (int i : d) { fixed[i] = 1; }
         if (airy)
         {
            const int j = 3*component[v];
            const real_t *x = fes.GetMesh()->GetVertex(v);
            cols[j].emplace_back(d[0],1);
            for (int k = 0; k < 2; k++)
            {
               cols[j+1+k].emplace_back(d[0],x[k]);
               cols[j+1+k].emplace_back(d[1+k],1);
            }
         }
         if (corner[v] || d.Size() == (airy ? 3 : 0)) { continue; }
         // Free stress is t tensor t. Free Argyris Hessian is n tensor n.
         const Edge &e = edges[incident[v]];
         const real_t a = (airy ? e.dy : e.dx)/e.length;
         const real_t b = (airy ? -e.dx : e.dy)/e.length;
         const real_t norm = sqrt(1-a*a*b*b);
         const int k = airy ? 3 : 0;
         cols.push_back({{d[k],a*a/norm},{d[k+1],a*b/norm},{d[k+2],b*b/norm}});
      }
      for (const Edge &e : edges)
      {
         fes.GetEdgeInteriorVDofs(e.index,d);
         for (int i : d) { fixed[UnsignIndex(i)] = 1; }
         if (airy)
         {
            // Oriented, unnormalized normal derivative at the midpoint.
            const int j = 3*component[e.a];
            cols[j+1].emplace_back(d[0],e.dy);
            cols[j+2].emplace_back(d[0],-e.dx);
         }
      }
      for (int i = 0; i < n; i++)
      {
         if (!fixed[i]) { cols.push_back({{i,1}}); }
      }
      MatrixPtr P(new SparseMatrix(n,cols.size()));
      for (int j = 0; j < P->Width(); j++)
      {
         for (auto &entry : cols[j])
         {
            if (entry.second != 0) { P->Set(entry.first,j,entry.second); }
         }
      }
      P->Finalize();
      if (airy && dual)
      {
         // For an affine trace a + bx + cy, recover a,b,c from the value
         // and gradient at one vertex of the component. Unlike the other
         // columns, these three columns in P are not orthonormal.
         dual->reset(new SparseMatrix(n,cols.size()));
         vector<bool> seen(components,false);
         for (int v = 0; v < fes.GetMesh()->GetNV(); v++)
         {
            const int c = component[v];
            if (c < 0 || seen[c]) { continue; }
            seen[c] = true;
            fes.GetVertexVDofs(v,d);
            const real_t *x = fes.GetMesh()->GetVertex(v);
            (*dual)->Set(d[0],3*c,1);
            for (int k = 0; k < 2; k++)
            {
               (*dual)->Set(d[k+1],3*c,-x[k]);
               (*dual)->Set(d[k+1],3*c+k+1,1);
            }
         }
         for (int j = 3*components; j < P->Width(); j++)
         {
            for (const auto &entry : cols[j])
            {
               if (entry.second != 0) { (*dual)->Set(entry.first,j,entry.second); }
            }
         }
         (*dual)->Finalize();
      }
      return P;
   }
};

// Discontinuous vector displacement in the exact divergence space.
// JM uses one constant per Alfeld child. AW and HZ use P1 and P2.
struct Displacement
{
   bool split;
   L2_FECollection fec;
   const FiniteElement &fe;
   int n;
   SparseMatrix D, inverse;

   void Shape(const IntegrationPoint &ip, Vector &v) const
   {
      if (!split) { fe.CalcShape(ip,v); return; }
      const real_t l[] = {1-ip.x-ip.y,ip.x,ip.y};
      v = 0.0;
      v(min_element(l,l+3)-l) = 1;
   }

   Displacement(FiniteElementSpace &stress, const string &element)
      : split(element=="jm"), fec(element=="hz" ? 2 : 1,2),
        fe(*fec.FiniteElementForGeometry(Geometry::TRIANGLE)),
        n(split ? 3 : fe.GetDof()), D(2*n*stress.GetNE(),stress.GetVSize()),
        inverse(D.Height())
   {
      Array<int> rows(2*n), cols;
      const int m = stress.GetFE(0)->GetDof();
      DenseMatrix div(m,2), local(2*n,m), mass(n), inv(n);
      Vector shape(n);
      unique_ptr<IntegrationRule> pieces;
      const auto &rule = *ElementRule(*stress.GetFE(0),split ? 1 : 2*fe.GetOrder(),
                                      pieces);
      for (int e = 0; e < stress.GetNE(); e++)
      {
         const FiniteElement &s = *stress.GetFE(e);
         ElementTransformation &T = *stress.GetElementTransformation(e);
         local = 0.0;
         mass = 0.0;
         for (int q = 0; q < rule.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = rule.IntPoint(q);
            T.SetIntPoint(&ip);
            const real_t w = ip.weight*T.Weight();
            s.CalcPhysDivShape(T,div);
            Shape(ip,shape);
            for (int i = 0; i < n; i++)
            {
               for (int j = 0; j < n; j++) { mass(i,j) += w*shape(i)*shape(j); }
               for (int j = 0; j < m; j++)
               {
                  local(i,j) += w*shape(i)*div(j,0);
                  local(i+n,j) += w*shape(i)*div(j,1);
               }
            }
         }
         // The three stress families encode edge orientation by signed DOFs.
         stress.GetElementDofs(e,cols);
         for (int j = 0; j < 2*n; j++) { rows[j] = 2*n*e+j; }
         D.AddSubMatrix(rows,cols,local);
         DenseMatrixInverse(mass,true).GetInverseMatrix(inv);
         for (int k = 0; k < 2; k++)
         {
            Array<int> block(rows.GetData()+k*n,n);
            inverse.AddSubMatrix(block,block,inv);
         }
      }
      D.Finalize();
      inverse.Finalize();
   }
};

MatrixPtr Transfer(FiniteElementSpace &src, FiniteElementSpace &stress,
                   DiscreteInterpolator *interp, const SparseMatrix &P,
                   const SparseMatrix &Ps)
{
   auto map = Interpolation(src,stress,interp);
   return MatrixPtr(RAP(Ps,*map,P));
}

real_t Norm(const Vector &v, const Operator &B)
{
   Vector z(v.Size());
   B.Mult(v,z);
   return sqrt(v*z);
}

} // namespace

int main(int argc, char *argv[])
{
   string file = CANTILEVER_MESH, element = "jm";
   int ref = 2, maxit = 5000;
   real_t lambda = 1, mu = 1, tol = 1e-8;
   real_t lambda_inclusions = numeric_limits<real_t>::quiet_NaN();
   string aux = "gmg";
   int sweeps = 3;
   bool check = false;
   OptionsParser args(argc,argv);
   args.AddOption(&file,"-m","--mesh","Cantilever mesh.");
   args.AddOption(&element,"-e","--element","Stress element: jm, aw or hz.");
   args.AddOption(&ref,"-r","--refinements","Uniform mesh refinements.");
   args.AddOption(&aux,"-aux","--auxiliary","Auxiliary solver: exact or gmg.");
   args.AddOption(&sweeps,"-gs","--gs-sweeps","Gauss-Seidel sweeps per direction.");
   args.AddOption(&lambda,"-lambda","--lambda","First Lame parameter.");
   args.AddOption(&lambda_inclusions,"-li","--lambda-inclusions",
                  "Override lambda on element attribute 2 (filled holes).");
   args.AddOption(&mu,"-mu","--mu","Shear modulus.");
   args.AddOption(&tol,"-tol","--tolerance","Relative MINRES tolerance.");
   args.AddOption(&maxit,"-maxit","--max-iterations","MINRES iteration limit.");
   args.AddOption(&check,"-check","--check","-no-check","--no-check",
                  "Compare with a direct solve on a small mesh.");
   args.ParseCheck(cerr);
   const bool jm = element == "jm";
   MFEM_VERIFY(jm || element=="aw" || element=="hz","Invalid stress element");
   MFEM_VERIFY(isfinite(mu) && isfinite(lambda) && mu>0 && lambda+mu>0,
               "Plane strain requires mu > 0 and lambda + mu > 0");
   MFEM_VERIFY(ref>=0 && maxit>0 && tol>0 && tol<1,"Invalid solver options");

   const bool gmg = aux == "gmg";
   MFEM_VERIFY((gmg || aux == "exact") && sweeps > 0,"Invalid auxiliary options");
   auto meshes = Refine(file, ref);
   Mesh &mesh = *meshes.back();
   Boundary bc(mesh);
   const bool separate = !isnan(lambda_inclusions);
   if (!separate) { lambda_inclusions = lambda; }
   MFEM_VERIFY(isfinite(lambda_inclusions) && lambda_inclusions+mu>0,
               "Inclusions require lambda + mu > 0");
   MFEM_VERIFY(!separate || mesh.attributes.Find(2)>=0,
               "Inclusion override requires element attribute 2");
   const DenseMatrix C = Compliance(lambda,mu);
   const DenseMatrix Ci = Compliance(lambda_inclusions,mu);
   PWConstCoefficient h1_weight(mesh.attributes.Max());
   h1_weight = C.Trace()/3;
   if (separate) { h1_weight(2) = Ci.Trace()/3; }

   Spaces spaces(element);
   FiniteElementSpace stress(&mesh,spaces.stress.get());
   auto P = bc.Restriction(stress);
   const Vector lift = bc.Lift(stress,jm);
   Displacement u(stress,element);
   BilinearForm mass(&stress);
   mass.AddDomainIntegrator(new MaterialIntegrator<ComplianceMassIntegrator>(C,Ci));
   auto M = Assemble(mass);
   MatrixPtr Mr(RAP(*P,*M,*P)), D(Mult(u.D,*P));
   TransposeOperator Dt(*D);
   Array<int> offsets({0,P->Width(),P->Width()+D->Height()});
   BlockOperator K(offsets);
   K.SetBlock(0,0,Mr.get());
   K.SetBlock(1,0,D.get());
   K.SetBlock(0,1,&Dt);
   BlockVector rhs(offsets), sol(offsets);
   Vector tmp(stress.GetVSize());
   M->Mult(lift,tmp);
   P->MultTranspose(tmp,rhs.GetBlock(0));
   u.D.Mult(lift,rhs.GetBlock(1));
   rhs *= -1.0;
   sol = 0.0;

   // The displacement space contains div Sigma, so D^T M_u^{-1} D
   // is exactly the div-div term. Only the preconditioner uses it.
   cerr << "Assembling constrained HX" << endl;
   MatrixPtr divdiv(RAP(*D,u.inverse,*D));
   if (check)
   {
      // Check the chosen divergence space and its mass inverse independently.
      BilinearForm form(&stress);
      form.AddDomainIntegrator(new MatrixDivDivIntegrator);
      MatrixPtr expected(RAP(*P,*Assemble(form),*P));
      MatrixPtr delta(Add(1.0,*expected,-1.0,*divdiv));
      MFEM_VERIFY(delta->MaxNorm() < 1e-10*expected->MaxNorm(),
                  "Discrete divergence does not reproduce the div-div form");
   }
   MatrixPtr A(Add(*Mr,*divdiv));
   divdiv.reset();
   StarSmoother smoother(*A,stress,P.get());
   A.reset();
   AuxiliaryInverse h1(meshes,spaces.h1,3,gmg,sweeps,
   [&](FiniteElementSpace &fes) { return AssembleH1(fes,h1_weight); },
   [](FiniteElementSpace &fes, MatrixPtr &)
   {
      return Boundary(*fes.GetMesh()).Restriction(fes);
   },check);
   AuxiliaryInverse potential(meshes,*spaces.potential,1,gmg,sweeps,
   [&](FiniteElementSpace &fes) { return AssembleH2(fes,C,Ci); },
   [&](FiniteElementSpace &fes, MatrixPtr &dual)
   {
      return Boundary(*fes.GetMesh()).Restriction(fes,true,gmg ? &dual : nullptr);
   },check);
   auto Pi = Transfer(h1.Finest(),stress,new IdentityInterpolator,h1.Basis(),*P);
   auto J = Transfer(potential.Finest(),stress,new AiryInterpolator,potential.Basis(),*P);
   if (check)
   {
      MatrixPtr DJ(Mult(*D,*J));
      const real_t defect = DJ->MaxNorm()/(D->MaxNorm()*J->MaxNorm());
      MFEM_VERIFY(defect < 1e-9,
                  "Constrained Airy map has nonzero divergence: " << defect);
   }
   AdditiveHX hx_prec(smoother,*Pi,h1.Inverse(),*J,potential.Inverse());
   BlockDiagonalPreconditioner B(offsets);
   B.SetDiagonalBlock(0,&hx_prec);
   B.SetDiagonalBlock(1,&u.inverse);
   MINRESSolver solver;
   solver.SetOperator(K);
   solver.SetPreconditioner(B);
   solver.SetRelTol(tol);
   solver.SetAbsTol(0);
   solver.SetMaxIter(maxit);
   solver.SetPrintLevel(-1);
   cerr << "MINRES with " << P->Width() << " stress and " << D->Height()
        << " displacement unknowns" << endl;
   solver.Mult(rhs,sol);

   Vector residual(rhs.Size());
   K.Mult(sol,residual);
   residual -= rhs;
   const real_t rel = Norm(residual,B)/Norm(rhs,B);
   if (!solver.GetConverged() || !isfinite(rel) || rel > 10*tol)
   {
      cerr << "MINRES failed, recomputed relative residual " << rel << endl;
      return 2;
   }
   if (check)
   {
      // Compare MINRES with a small-mesh monolithic reference.
      MatrixPtr Dtmat(Transpose(*D));
      BlockMatrix blocks(offsets);
      blocks.SetBlock(0,0,Mr.get());
      blocks.SetBlock(0,1,Dtmat.get());
      blocks.SetBlock(1,0,D.get());
      MatrixPtr mono(blocks.CreateMonolithic());
      UMFPackSolver direct(*mono);
      Vector reference(rhs.Size());
      direct.Mult(rhs,reference);
      const real_t size = reference.Norml2();
      reference -= sol;
      const real_t difference = reference.Norml2()/size;
      cerr << "Relative difference from direct solve " << difference << endl;
      if (!(difference < 1e-5))
      {
         cerr << "Direct comparison failed\n";
         return 3;
      }
   }
   cout << "element,lambda,lambda_inclusions,mu,aux,refinements,elements,"
           "iterations,true_relres\n"
        << setprecision(12) << element << ',' << lambda << ',' << lambda_inclusions
        << ',' << mu << ',' << aux << ',' << ref << ',' << mesh.GetNE() << ','
        << solver.GetNumIterations() << ',' << rel << '\n';
   return 0;
}
