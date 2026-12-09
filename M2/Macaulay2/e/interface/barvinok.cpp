// See BUILD/build/BarvinokFeature.md for the design of this interface.

#include "interface/barvinok.h"

#include <M2/config.h>

#if HAVE_BARVINOK

#  include <M2/math-include.h>

#  include "debug.hpp"
#  include "interrupted.hpp"
#  include "newdelete.hpp"
#  include "interface/matrix.h"
#  include "matrices/matrix-con.hpp"
#  include "matrices/matrix.hpp"
#  include "rings/ringelem.hpp"

#  include <memory>
#  include <fstream>
#  include <thread>
#  include <chrono>
#  include <cstring>
#  include <climits>
#  include <cerrno>
#  include <cstdlib>
#  include <fcntl.h>
#  include <spawn.h>
#  include <signal.h>
#  include <sys/wait.h>
#  include <unistd.h>
#  if defined(__APPLE__)
#    include <mach-o/dyld.h>
#  endif
extern char **environ;
#  include <gmpxx.h>
#  include <vector>

// PolyLib's Matrix (a plain typedef, not namespaced) would otherwise clash
// with M2's own engine::Matrix; rename just that one token while pulling in
// barvinok/isl/PolyLib. (Wrapping the includes in a C++ namespace instead
// doesn't work here: barvinok.h's C++-only tail pulls in NTL's QQ, colliding
// with the nested std::less lookup as well as M2's own `using QQ =
// mpq_srcptr` in ringelem.hpp. We only need barvinok_enumerate_with_options,
// declared in that same extern "C" block, so declare it by hand below
// instead of including barvinok/barvinok.h and its C++-only gen_fun tail.)
#  define Matrix BarvinokMatrix
#  include <barvinok/evalue.h>
#  include <barvinok/options.h>
#  include <barvinok/util.h>
#  include <isl/aff.h>
#  include <isl/ctx.h>
#  include <isl/polynomial.h>
#  include <isl/space.h>
#  include <isl/val.h>
#  include <isl/val_gmp.h>
#  undef Matrix

extern "C" {
evalue *barvinok_enumerate_with_options(Polyhedron *P, Polyhedron *C,
                                         struct barvinok_options *options);
}

namespace {

// Barvinok does not poll M2's interrupt flag throughout its computation.
// Execute it in a fresh process: unlike longjmp or thread cancellation, killing
// this worker cannot leave the interpreter's allocator or library locks damaged.
struct TemporaryFile
{
  std::string path;
  int fd;
  TemporaryFile()
  {
    char name[] = "/tmp/M2-barvinok-XXXXXX";
    fd = mkstemp(name);
    if (fd < 0) throw exc::engine_error("barvinok: cannot create worker file");
    path = name;
    fcntl(fd, F_SETFD, FD_CLOEXEC);
  }
  ~TemporaryFile() { close(fd); unlink(path.c_str()); }
};

struct WorkerProcess
{
  pid_t pid = -1;
  ~WorkerProcess()
  {
    if (pid <= 0) return;
    kill(-pid, SIGKILL);
    while (waitpid(pid, nullptr, 0) < 0 && errno == EINTR) {}
  }
};

void checkBarvinokInterrupt()
{
  if (system_interrupted()) throw exc::engine_error("barvinok interrupted");
}

void writeWorkerMatrix(std::ostream &out, const Matrix *M)
{
  if (M->n_rows() == 0 || M->n_cols() == 0)
    {
      out << "map(ZZ^" << M->n_rows() << ",ZZ^" << M->n_cols() << ",0)";
      return;
    }
  out << "matrix(ZZ,{";
  for (size_t i = 0; i < M->n_rows(); ++i)
    {
      checkBarvinokInterrupt();
      if (i) out << ',';
      out << '{';
      for (size_t j = 0; j < M->n_cols(); ++j)
        {
          if (j) out << ',';
          out << mpz_class(M->elem(i, j).get_mpz()).get_str();
        }
      out << '}';
    }
  out << "})";
}

const Matrix *enumerateInWorker(const Matrix *M, const Matrix *C)
{
  checkBarvinokInterrupt();
  TemporaryFile script, result;
  {
    std::ofstream out(script.path);
    out << "debug Core\nm = ";
    writeWorkerMatrix(out, M);
    out << ";\nc = ";
    writeWorkerMatrix(out, C);
    out << ";\na = map(ZZ,rawBarvinokEnumerate(raw m,raw c));\n"
           "stdio << \"M2_BARVINOK_RESULT\\n\" << numrows a << \" \" << numcols a << endl;\n"
           "scan(entries a, row -> (scan(row, x -> stdio << x << \" \" ); stdio << endl));\n"
           "exit 0\n";
    out.close();
    if (!out) throw exc::engine_error("barvinok: cannot write worker input");
  }

  char executable[4096];
#if defined(__APPLE__)
  uint32_t size = sizeof(executable);
  if (_NSGetExecutablePath(executable, &size) != 0)
    throw exc::engine_error("barvinok: cannot locate M2 executable");
#else
  ssize_t size = readlink("/proc/self/exe", executable, sizeof(executable) - 1);
  if (size < 0 || size == sizeof(executable) - 1)
    throw exc::engine_error("barvinok: cannot locate M2 executable");
  executable[size] = '\0';
#endif
  // Do not change the parent's environment (other M2 tasks may be running).
  std::vector<std::string> environment;
  for (char **p = environ; *p; ++p)
    if (strncmp(*p, "M2_BARVINOK_WORKER=", 19) != 0)
      environment.emplace_back(*p);
  environment.emplace_back("M2_BARVINOK_WORKER=1");
  std::vector<char *> env;
  for (auto &value : environment) env.push_back(&value[0]);
  env.push_back(nullptr);
  char *args[] = {executable, const_cast<char *>("--script"), &script.path[0],
                  const_cast<char *>("--no-preload"), const_cast<char *>("--no-readline"), nullptr};

  posix_spawn_file_actions_t actions;
  posix_spawnattr_t attributes;
  if (posix_spawn_file_actions_init(&actions) != 0)
    throw exc::engine_error("barvinok: cannot initialize worker actions");
  if (posix_spawnattr_init(&attributes) != 0)
    {
      posix_spawn_file_actions_destroy(&actions);
      throw exc::engine_error("barvinok: cannot initialize worker attributes");
    }
  int error = posix_spawn_file_actions_adddup2(&actions, result.fd, STDOUT_FILENO);
  if (!error) error = posix_spawn_file_actions_addopen(&actions, STDIN_FILENO, "/dev/null", O_RDONLY, 0);
  // The worker has its own process group. Only the parent handles terminal
  // Ctrl-C, and its normal interrupt flag drives termination below.
  if (!error) error = posix_spawnattr_setflags(&attributes, POSIX_SPAWN_SETPGROUP);
  if (!error) error = posix_spawnattr_setpgroup(&attributes, 0);
  WorkerProcess worker;
  if (!error) error = posix_spawn(&worker.pid, executable, &actions, &attributes, args, env.data());
  posix_spawn_file_actions_destroy(&actions);
  posix_spawnattr_destroy(&attributes);
  if (error)
    {
      worker.pid = -1;  // posix_spawn does not promise a pid on failure.
      throw exc::engine_error("barvinok: cannot start worker");
    }

  int status;
  while (true)
    {
      checkBarvinokInterrupt();
      pid_t waited = waitpid(worker.pid, &status, WNOHANG);
      if (waited == worker.pid) { worker.pid = -1; break; }
      if (waited < 0 && errno != EINTR)
        {
          if (errno == ECHILD) worker.pid = -1;
          throw exc::engine_error("barvinok: cannot wait for worker");
        }
      std::this_thread::sleep_for(std::chrono::milliseconds(25));
    }
  checkBarvinokInterrupt();
  if (!WIFEXITED(status) || WEXITSTATUS(status) != 0)
    throw exc::engine_error("barvinok: worker failed (see diagnostic above)");

  std::ifstream input(result.path);
  std::string marker;
  if (!(input >> marker) || marker != "M2_BARVINOK_RESULT")
    throw exc::engine_error("barvinok: invalid worker output");
  size_t rows, cols;
  if (!(input >> rows >> cols) || cols < 5 || rows > INT_MAX || cols > INT_MAX)
    throw exc::engine_error("barvinok: invalid worker dimensions");
  const Ring *R = M->get_ring();
  MatrixConstructor matrix(R->make_FreeModule(rows), cols);
  mpz_class value;
  for (size_t i = 0; i < rows; ++i)
    {
      checkBarvinokInterrupt();
      for (size_t j = 0; j < cols; ++j)
        {
          if (!(input >> value)) throw exc::engine_error("barvinok: incomplete worker output");
          if (value != 0) matrix.set_entry(i, j, R->from_int(value.get_mpz_t()));
        }
    }
  checkBarvinokInterrupt();
  return matrix.to_matrix();
}

// Build a PolyLib constraint Matrix directly from an M2 Matrix's integer
// entries, in the "combined constraint" layout: column 0 is the equality(0)
// or inequality(1) flag, followed by coefficients, followed by the constant.
// The public entry point validates that both input matrices are over ZZ.
BarvinokMatrix *toPolyLibMatrix(const Matrix *M)
{
  const size_t r = M->n_rows();
  const size_t c = M->n_cols();
  BarvinokMatrix *mat = Matrix_Alloc(r, c);
  for (size_t i = 0; i < r; i++)
    for (size_t j = 0; j < c; j++)
      mpz_set(mat->p[i][j], M->elem(i, j).get_mpz());
  return mat;
}

// One floor()/div term's affine argument: coeff_0..coeff_{nparam-1}, const,
// all over the single shared integer denom, i.e. floor((coeff.t + const)/denom).
struct DivDef
{
  std::vector<mpz_class> coeff;
  mpz_class cst;
  mpz_class denom;
};

// One monomial of a chamber's quasipolynomial: (coeffNum/coeffDen) * prod_i
// t_i^exp[i] * prod_j floor(divdefs[j])^divExp[j] (divExp[j] == 0 means the
// j-th div is unused in this term).
struct Term
{
  mpz_class coeffNum, coeffDen;
  std::vector<long> exp;
  std::vector<long> divExp;
};

struct ChamberData
{
  const Matrix *facets;
  std::vector<DivDef> divdefs;
  std::vector<Term> terms;
};

// isl_val -> mpz_class, asserting it is an integer (caller already arranged
// this, e.g. by multiplying a rational coefficient by its shared denominator).
mpz_class valToInt(isl_val *v)
{
  mpz_class z;
  isl_val_get_num_gmp(v, z.get_mpz_t());
  isl_val_free(v);
  return z;
}

struct TermCollectorData
{
  unsigned nparam;
  isl_size ndivs;
  ChamberData *chamber;
  bool haveDivDefs;
};

isl_stat collectTerm(__isl_take isl_term *term, void *user)
{
  auto *ud = static_cast<TermCollectorData *>(user);
  Term t;
  t.coeffNum = 0;
  t.coeffDen = 1;
  {
    isl_val *c = isl_term_get_coefficient_val(term);
    isl_val_get_num_gmp(c, t.coeffNum.get_mpz_t());
    isl_val_get_den_gmp(c, t.coeffDen.get_mpz_t());
    isl_val_free(c);
  }
  for (unsigned i = 0; i < ud->nparam; i++)
    t.exp.push_back(isl_term_get_exp(term, isl_dim_param, i));
  for (isl_size j = 0; j < ud->ndivs; j++)
    t.divExp.push_back(isl_term_get_exp(term, isl_dim_div, j));

  // div definitions are shared by every term of the same qpolynomial, so
  // only need to be extracted once (from whichever term arrives first).
  if (!ud->haveDivDefs)
    {
      for (isl_size j = 0; j < ud->ndivs; j++)
        {
          isl_aff *aff = isl_term_get_div(term, j);
          isl_val *denom = isl_aff_get_denominator_val(aff);
          DivDef d;
          d.denom = valToInt(isl_val_copy(denom));
          for (unsigned i = 0; i < ud->nparam; i++)
            {
              isl_val *c = isl_aff_get_coefficient_val(aff, isl_dim_param, i);
              d.coeff.push_back(valToInt(isl_val_mul(c, isl_val_copy(denom))));
            }
          {
            isl_val *cst = isl_aff_get_constant_val(aff);
            d.cst = valToInt(isl_val_mul(cst, isl_val_copy(denom)));
          }
          isl_val_free(denom);
          isl_aff_free(aff);
          ud->chamber->divdefs.push_back(std::move(d));
        }
      ud->haveDivDefs = true;
    }

  ud->chamber->terms.push_back(std::move(t));
  isl_term_free(term);
  return isl_stat_ok;
}

void validateExpression(const evalue *e)
{
  if (EVALUE_IS_NAN(*e))
    throw exc::engine_error("barvinok: infinite vector partition count");
  if (mpz_sgn(e->d) > 0) return;
  if (mpz_sgn(e->d) < 0 || !e->x.p)
    throw exc::engine_error("barvinok: invalid expression");
  const enode *p = e->x.p;
  if (p->type != polynomial && p->type != flooring &&
      p->type != fractional && p->type != relation)
    throw exc::engine_error("barvinok: unsupported expression node");
  if (p->size < (p->type == polynomial ? 1 : 2))
    throw exc::engine_error("barvinok: malformed expression");
  if (p->type == relation && (p->size > 3 || mpz_sgn(p->arr[0].d) != 0 ||
                              p->arr[0].x.p->type != fractional))
    throw exc::engine_error("barvinok: unsupported relation expression");
  for (int i = 0; i < p->size; ++i) validateExpression(&p->arr[i]);
}

// Convert relation nodes as well as polynomial/floor/fractional nodes.
// For integral L and positive d, floor(L/d)-floor((L-1)/d) is the
// indicator of L == 0 mod d. This retains congruences without splitting
// a geometric chamber into residue-class domains.
isl_qpolynomial *convertExpression(isl_space *space, const evalue *e)
{
  if (EVALUE_IS_NAN(*e))
    throw exc::engine_error("barvinok: infinite vector partition count");
  if (mpz_sgn(e->d) > 0)
    return isl_qpolynomial_from_evalue(space, e);
  const enode *p = e->x.p;
  if (p->type == relation)
    {
      if (p->size < 2 || p->size > 3 || mpz_sgn(p->arr[0].d) != 0 ||
          p->arr[0].x.p->type != fractional)
        throw exc::engine_error("barvinok: unsupported relation expression");
      const unsigned n = isl_space_dim(space, isl_dim_param);
      Vector *v = Vector_Alloc(n + 2);
      evalue_extract_affine(&p->arr[0].x.p->arr[0], v->p + 2,
                           &v->p[1], &v->p[0]);
      isl_aff *aff = isl_aff_zero_on_domain(
          isl_local_space_from_space(isl_space_copy(space)));
      isl_ctx *ctx = isl_space_get_ctx(space);
      aff = isl_aff_set_constant_val(aff, isl_val_int_from_gmp(ctx, v->p[1]));
      for (unsigned i = 0; i < n; ++i)
        aff = isl_aff_set_coefficient_val(aff, isl_dim_param, i,
                                          isl_val_int_from_gmp(ctx, v->p[i + 2]));
      isl_aff *previous = isl_aff_add_constant_si(isl_aff_copy(aff), -1);
      aff = isl_aff_scale_down_val(aff, isl_val_int_from_gmp(ctx, v->p[0]));
      previous = isl_aff_scale_down_val(previous, isl_val_int_from_gmp(ctx, v->p[0]));
      Vector_Free(v);
      isl_qpolynomial *indicator = isl_qpolynomial_sub(
          isl_qpolynomial_from_aff(isl_aff_floor(aff)),
          isl_qpolynomial_from_aff(isl_aff_floor(previous)));
      isl_qpolynomial *yes = convertExpression(isl_space_copy(space), &p->arr[1]);
      isl_qpolynomial *no = p->size == 3
          ? convertExpression(isl_space_copy(space), &p->arr[2])
          : isl_qpolynomial_zero_on_domain(isl_space_copy(space));
      isl_space_free(space);
      isl_qpolynomial *difference = isl_qpolynomial_sub(yes, isl_qpolynomial_copy(no));
      return isl_qpolynomial_add(no, isl_qpolynomial_mul(indicator, difference));
    }
  if (p->type != polynomial && p->type != flooring && p->type != fractional)
    throw exc::engine_error("barvinok: unsupported expression node");
  const int offset = p->type == polynomial ? 0 : 1;
  if (p->size < offset + 1)
    throw exc::engine_error("barvinok: malformed expression");
  // Ask the library to convert just the base, then use Horner evaluation
  // ourselves so relation nodes nested in coefficients are also supported.
  evalue *baseValue = evalue_zero();
  free_evalue_refs(baseValue);
  mpz_init_set_ui(baseValue->d, 0);
  baseValue->x.p = new_enode(p->type, offset + 2, p->pos);
  if (offset) evalue_copy(&baseValue->x.p->arr[0], &p->arr[0]);
  evalue_set_si(&baseValue->x.p->arr[offset], 0, 1);
  evalue_set_si(&baseValue->x.p->arr[offset + 1], 1, 1);
  isl_qpolynomial *base = isl_qpolynomial_from_evalue(isl_space_copy(space), baseValue);
  evalue_free(baseValue);
  isl_qpolynomial *result = convertExpression(isl_space_copy(space), &p->arr[p->size - 1]);
  for (int i = p->size - 2; i >= offset; --i)
    result = isl_qpolynomial_add(
        isl_qpolynomial_mul(result, isl_qpolynomial_copy(base)),
        convertExpression(isl_space_copy(space), &p->arr[i]));
  isl_qpolynomial_free(base);
  isl_space_free(space);
  return result;
}

// Preserve the complete constraint row: flag, coefficients, constant.
const Matrix *chamberFacets(const Ring *R, const Polyhedron *D)
{
  MatrixConstructor mat(R->make_FreeModule(D->NbConstraints), D->Dimension + 2);
  for (unsigned i = 0; i < D->NbConstraints; ++i)
    for (unsigned j = 0; j < D->Dimension + 2; ++j)
      mat.set_entry(i, j, R->from_int(D->Constraint[i][j]));
  return mat.to_matrix();
}

}  // namespace

const Matrix /* or null */ *rawBarvinokEnumerate(const Matrix *M, const Matrix *C)
{
  try
    {
      if (!M->get_ring()->is_ZZ() || !C->get_ring()->is_ZZ())
        throw exc::engine_error("barvinok: expected matrices over ZZ");
      if (C->n_cols() < 2 || M->n_cols() < C->n_cols())
        throw exc::engine_error("barvinok: invalid constraint dimensions");
      const char *worker = std::getenv("M2_BARVINOK_WORKER");
      if (!worker || std::strcmp(worker, "1") != 0)
        return enumerateInWorker(M, C);
      const Ring *R = M->get_ring();

      struct barvinok_options *options = barvinok_options_new_with_defaults();
      std::unique_ptr<isl_ctx, decltype(&isl_ctx_free)> context(
          isl_ctx_alloc_with_options(&barvinok_options_args, options), isl_ctx_free);
      isl_ctx *ctx = context.get();
      options->chambers = BV_CHAMBERS_ISL;

      BarvinokMatrix *Pm = toPolyLibMatrix(M);
      Polyhedron *P = Constraints2Polyhedron(Pm, options->MaxRays);
      Matrix_Free(Pm);
      std::unique_ptr<Polyhedron, decltype(&Domain_Free)> polyhedron(P, Domain_Free);

      BarvinokMatrix *Cm = toPolyLibMatrix(C);
      Polyhedron *Ctx = Constraints2Polyhedron(Cm, options->MaxRays);
      Matrix_Free(Cm);
      std::unique_ptr<Polyhedron, decltype(&Domain_Free)> parameterDomain(Ctx, Domain_Free);

      evalue *EP = barvinok_enumerate_with_options(P, Ctx, options);
      if (!EP) throw exc::engine_error("barvinok: enumeration failed");
      if (!EVALUE_IS_ZERO(*EP) &&
          (mpz_sgn(EP->d) != 0 || !EP->x.p || EP->x.p->type != partition))
        {
          evalue_free(EP);
          throw exc::engine_error("barvinok: expected a finite piecewise enumeration");
        }
      Enumeration *en = partition2enumeration(EP);
      std::unique_ptr<Enumeration, decltype(&Enumeration_Free)> enumeration(en, Enumeration_Free);

      // ChamberData holds GC-managed Matrix pointers; the collector must
      // scan the backing storage while later chambers are being built.
      gc_vector<ChamberData> chambers;
      unsigned nparam = C->n_cols() - 2;
      isl_size maxDivs = 0;
      for (Enumeration *node = en; node != nullptr; node = node->next)
        {
          nparam = node->ValidityDomain->Dimension;
          ChamberData cd;

          validateExpression(&node->EP);
          isl_space *space = isl_space_params_alloc(ctx, nparam);
          isl_qpolynomial *qp = convertExpression(space, &node->EP);
          if (!qp) throw exc::engine_error("barvinok: quasipolynomial conversion failed");
          std::unique_ptr<isl_qpolynomial, decltype(&isl_qpolynomial_free)> polynomial(qp, isl_qpolynomial_free);
          isl_size ndivs = isl_qpolynomial_dim(qp, isl_dim_div);
          if (ndivs < 0) throw exc::engine_error("barvinok: invalid floor dimensions");
          if (ndivs > maxDivs) maxDivs = ndivs;

          TermCollectorData ud{nparam, ndivs, &cd, false};
          if (isl_qpolynomial_foreach_term(qp, collectTerm, &ud) < 0)
            throw exc::engine_error("barvinok: term extraction failed");

          // A PolyLib domain may be a union, linked through next.
          for (const Polyhedron *domain = node->ValidityDomain; domain; domain = domain->next)
            {
              cd.facets = chamberFacets(R, domain);
              chambers.push_back(cd);
            }
        }

      // The owners above release enumeration, domains and context on errors too.
      // partition2enumeration already freed EP itself.

      // row = [tag, chamberIndex, index, data...]; data is zero-padded on
      // the right to a common width, wide enough for the widest row kind
      // (a term row, 2 + nparam + maxDivs entries -- see barvinok.h).
      const size_t dataWidth = 2 + nparam + maxDivs;
      const size_t totalCols = 3 + dataWidth;

      size_t totalRows = 0;
      for (const auto &cd : chambers)
        totalRows += cd.facets->n_rows() + cd.divdefs.size() + cd.terms.size();

      MatrixConstructor mat(R->make_FreeModule(totalRows), totalCols);
      size_t row = 0;
      for (size_t ci = 0; ci < chambers.size(); ci++)
        {
          const ChamberData &cd = chambers[ci];
          for (size_t i = 0; i < cd.facets->n_rows(); i++)
            {
              mat.set_entry(row, 0, R->from_long(
                  mpz_sgn(cd.facets->elem(i, 0).get_mpz()) ? 0 : 3));
              mat.set_entry(row, 1, R->from_long(ci));
              mat.set_entry(row, 2, R->from_long(i));
              for (size_t j = 0; j <= nparam; j++)
                mat.set_entry(row, 3 + j, cd.facets->elem(i, j + 1));
              row++;
            }
          for (size_t i = 0; i < cd.divdefs.size(); i++)
            {
              const DivDef &d = cd.divdefs[i];
              mat.set_entry(row, 0, R->from_long(1));  // tag: divdef
              mat.set_entry(row, 1, R->from_long(ci));
              mat.set_entry(row, 2, R->from_long(i));
              for (size_t j = 0; j < nparam; j++)
                mat.set_entry(row, 3 + j, R->from_int(d.coeff[j].get_mpz_t()));
              mat.set_entry(row, 3 + nparam, R->from_int(d.cst.get_mpz_t()));
              mat.set_entry(row, 3 + nparam + 1, R->from_int(d.denom.get_mpz_t()));
              row++;
            }
          for (size_t i = 0; i < cd.terms.size(); i++)
            {
              const Term &t = cd.terms[i];
              mat.set_entry(row, 0, R->from_long(2));  // tag: term
              mat.set_entry(row, 1, R->from_long(ci));
              mat.set_entry(row, 2, R->from_long(i));
              mat.set_entry(row, 3, R->from_int(t.coeffNum.get_mpz_t()));
              mat.set_entry(row, 4, R->from_int(t.coeffDen.get_mpz_t()));
              for (size_t j = 0; j < nparam; j++)
                mat.set_entry(row, 5 + j, R->from_long(t.exp[j]));
              for (size_t j = 0; j < t.divExp.size(); j++)
                mat.set_entry(row, 5 + nparam + j, R->from_long(t.divExp[j]));
              row++;
            }
        }
      return mat.to_matrix();
  } catch (const exc::engine_error &e)
    {
      ERROR(e.what());
      return nullptr;
  }
}

#else  // !HAVE_BARVINOK

const Matrix /* or null */ *rawBarvinokEnumerate(const Matrix *M, const Matrix *C)
{
  ERROR("barvinok library not found; reconfigure cmake with barvinok "
        "(and isl, polylib) discoverable via pkg-config to use this function");
  return nullptr;
}

#endif
