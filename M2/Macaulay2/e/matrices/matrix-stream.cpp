#include "matrices/matrix-stream.hpp"
#include <algorithm>

MatrixStream::MatrixStream(const FreeModule* F, const FreeModule* source)
    : mFreeModule(F),
      mMatrixConstructor(source ? MatrixConstructor(F, source)
                                : MatrixConstructor(F, 0)),
      mValue(nullptr),
      mCurrentComponent(0),
      mColumnIndex(source ? 0 : -1)
{
  mPolyRing = F->get_ring()->cast_to_PolyRing();
  assert(mPolyRing != 0);
  mCurrentExponents = newarray_clear(Exponent, mPolyRing->n_vars());
  mCurrentColumn = newarray_clear(Nterm*, F->rank());
  mLastTerms = newarray_clear(Nterm*, F->rank());
}

MatrixStream::~MatrixStream()
{
  freemem(mCurrentExponents);
  freemem(mCurrentColumn);
  freemem(mLastTerms);
}

void MatrixStream::idealBegin(size_t polyCount)
{
  (void) polyCount;
}
void MatrixStream::appendPolynomialBegin(size_t termCount)
{
  // In a large differential most columns touch very few rows.
  mSparse = termCount < static_cast<size_t>(mFreeModule->rank()) / 4;
}
void MatrixStream::appendTermBegin(Component com)
{
  mCurrentComponent = com;
  // Nothing else to do
}

void MatrixStream::appendExponent(VarIndex index, Exponent exponent)
{
  assert(index < mPolyRing->n_vars());
  mCurrentExponents[index] = exponent;
}
void MatrixStream::appendTermDone(Coefficient coefficient)
{
  appendTerm(mCurrentComponent, mCurrentExponents,
             ring().getCoefficients()->from_int(coefficient.get_mpz_t()));
  for (size_t i = 0; i < ring().n_vars(); i++) mCurrentExponents[i] = 0;
}

void MatrixStream::appendTerm(Component com,
                              const_exponents exps,
                              ring_elem coefficient)
{
  Nterm* t = ring().new_term();
  ring().getMonoid()->from_expvector(exps, t->monom);
  t->coeff = coefficient;
  t->next = nullptr;
  if (mLastTerms[com] == nullptr)
    {
      mCurrentColumn[com] = t;
      if (mSparse) mComponents.push_back(com);
    }
  else
    mLastTerms[com]->next = t;
  mLastTerms[com] = t;
}

void MatrixStream::appendPolynomialDone()
{
  vec v = nullptr;
  if (mSparse)
    {
      // Prepend in increasing order, as in Ring::make_vec_from_array.
      std::sort(mComponents.begin(), mComponents.end());
      for (int i : mComponents)
        {
          vec entry = ring().make_vec(i, mCurrentColumn[i]);
          entry->next = v;
          v = entry;
          mCurrentColumn[i] = mLastTerms[i] = nullptr;
        }
      mComponents.clear();
    }
  else
    {
      v = ring().make_vec_from_array(mFreeModule->rank(), mCurrentColumn);
      for (int i = 0; i < mFreeModule->rank(); i++)
        mCurrentColumn[i] = mLastTerms[i] = nullptr;
    }
  if (mColumnIndex < 0)
    mMatrixConstructor.append(v);
  else
    mMatrixConstructor.set_column(mColumnIndex++, v);
}

void MatrixStream::idealDone()
{
  mValue = mMatrixConstructor.to_matrix();
  mMatrixConstructor = MatrixConstructor();
}

// Local Variables:
// compile-command: "make -C $M2BUILDDIR/Macaulay2/e "
// indent-tabs-mode: nil
// End:
