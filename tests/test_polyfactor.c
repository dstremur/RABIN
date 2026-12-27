/*
 * test_polyfactor.c
 *
 * Correctness tests for polynomial factorization over prime fields
 * (rzfield.h):
 *   - rpol_squarefree() (Handbook of Applied Cryptography,
 *                        Algorithm 3.110)
 *   - rpol_berlekamp()  (Algorithm 3.111)
 *
 * Verification strategy (independent of the library's factorizers):
 *   1. Product reconstruction: the output components (raised to their
 *      multiplicities for the square-free factorization) are multiplied
 *      exactly over Z with GMP and compared coefficient-wise with f
 *      modulo q.
 *   2. Irreducibility certificates: every output factor is checked with
 *      Rabin's criterion (x^{q^d} == x mod p and gcd(p, x^{q^{d/l}}-x) ==
 *      1 for every prime l | d), implemented here with only the ring
 *      primitives (poly_ring_pow, poly_ring_sub, rpol_xgcd).
 *   3. Structural properties for rpol_squarefree(): components monic,
 *      non-constant, square-free, pairwise coprime, multiplicities >= 1,
 *      and sum m_i * deg(c_i) == deg f (Definition 3.109).
 *   4. Exhaustive small-field sweeps: every monic polynomial of degree
 *      <= 6 over F_2 (square-free factorization) and every monic
 *      square-free polynomial of degree <= 5 over F_2 / <= 4 over F_3
 *      (Berlekamp).
 *   5. Constructed instances over larger primes (q = 1009), including
 *      the squarefree -> berlekamp chain on polynomials with repeated
 *      factors.
 *
 * Note on representations: library inputs may carry plain integer
 * coefficients (reduced mod q on entry); the test-side checkers
 * (poly_deriv_test, ref_irreducible, rpol_xgcd directly) require the
 * internal field representation and therefore use rpol_set_internal()
 * or row_to_rpol() (which applies field_in()).
 */

#include <gmp.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

#include "../include/rabin.h"
#include "../include/rzfield.h"
#include "test_util.h"

// ---- GMP bridges ----------------------------------------------------------

static void bn_from_mpz(rz_t* out, const mpz_t m)
{
  char* s = mpz_get_str(NULL, 10, m);
  rz_init(out);
  rz_init_val(out, s);
  free(s);
}

static void mpz_from_bn(mpz_t out, const rz_t* bn)
{
  char* s = rz_to_string(bn);
  mpz_set_str(out, s, 10);
  free(s);
}

// Exact integer polynomial (dense mpz coefficients), used for the
// independent product reconstruction.
typedef struct {
  mpz_t* c;  // deg + 1 coefficients
  u64 deg;
} zpoly_t;

static void zpoly_init(zpoly_t* p, u64 deg)
{
  p->c = calloc(deg + 1, sizeof(mpz_t));
  for (u64 i = 0; i <= deg; i++) {
    mpz_init(p->c[i]);
  }
  p->deg = deg;
}

static void zpoly_clear(zpoly_t* p)
{
  for (u64 i = 0; i <= p->deg; i++) {
    mpz_clear(p->c[i]);
  }
  free(p->c);
  p->c = NULL;
  p->deg = 0;
}

static zpoly_t zpoly_one(void)
{
  zpoly_t p;
  zpoly_init(&p, 0);
  mpz_set_ui(p.c[0], 1);
  return p;
}

static zpoly_t zpoly_mul(const zpoly_t* a, const zpoly_t* b)
{
  zpoly_t r;
  zpoly_init(&r, a->deg + b->deg);
  mpz_t t;
  mpz_init(t);
  for (u64 i = 0; i <= a->deg; i++) {
    for (u64 j = 0; j <= b->deg; j++) {
      mpz_mul(t, a->c[i], b->c[j]);
      mpz_add(r.c[i + j], r.c[i + j], t);
    }
  }
  mpz_clear(t);
  return r;
}

// zpoly from plain (non-negative) integer coefficients.
static zpoly_t zpoly_from_coeffs(const u64* coeffs, u64 deg)
{
  zpoly_t p;
  zpoly_init(&p, deg);
  for (u64 j = 0; j <= deg; j++) {
    mpz_set_ui(p.c[j], coeffs[j]);
  }
  return p;
}

// zpoly from one zero-padded output row of an rmat_t.
static zpoly_t zpoly_from_row(const rmat_t* M, u64 row)
{
  zpoly_t p;
  zpoly_init(&p, M->cols > 0 ? M->cols - 1 : 0);
  for (u64 j = 0; j < M->cols; j++) {
    mpz_from_bn(p.c[j], RMAT_GET(M, row, j));
  }
  return p;
}

// Coefficient-wise equality modulo q (both sides reduced).
static bool zpoly_eq_modq(const zpoly_t* a, const zpoly_t* b, u64 q)
{
  mpz_t qm;
  mpz_init(qm);
  mpz_set_ui(qm, q);
  u64 d = a->deg > b->deg ? a->deg : b->deg;
  bool ok = true;
  for (u64 j = 0; j <= d && ok; j++) {
    mpz_t ma, mb;
    mpz_init(ma);
    mpz_init(mb);
    if (j > a->deg) {
      mpz_set_ui(ma, 0);
    } else {
      mpz_tdiv_r(ma, a->c[j], qm);
    }
    if (j > b->deg) {
      mpz_set_ui(mb, 0);
    } else {
      mpz_tdiv_r(mb, b->c[j], qm);
    }
    ok = mpz_cmp(ma, mb) == 0;
    mpz_clear(ma);
    mpz_clear(mb);
  }
  mpz_clear(qm);
  return ok;
}

// ---- row / polynomial helpers ---------------------------------------------

// True degree of a zero-padded output row (highest nonzero index).
static u64 row_deg(const rmat_t* M, u64 row)
{
  for (i64 j = (i64)M->cols - 1; j >= 0; j--) {
    if (!rz_is_zero(RMAT_GET(M, row, (u64)j))) return (u64)j;
  }
  return 0;
}

// Multiplicity stored in an rvec element (must fit u64).
static bool rvec_u64(const rvec_t* E, u64 i, u64* out)
{
  const rz_t* e = &E->data[i];
  if (e->is_neg || e->size > 1) return false;
  *out = (e->size == 0) ? 0 : e->limbs[0];
  return true;
}

// Load a plain output row into an rpol_t over fc (coefficients reduced
// mod q via field_in).
static void row_to_rpol(rpol_t* p, const rmat_t* M, u64 row, field_ctx_t* fc)
{
  rpol_init(p);
  rpol_alloc(p, M->cols - 1);
  for (u64 j = 0; j < M->cols; j++) {
    field_in(&p->coeff[j], RMAT_GET(M, row, j), fc);
  }
  p->deg = M->cols - 1;
  rpol_trim(p);
}

// Load a plain output row as-is: rows carry plain canonical coefficients
// in [0, q), which is what the library functions expect on entry (they
// reduce mod q themselves via field_in).
static void row_to_rpol_plain(rpol_t* p, const rmat_t* M, u64 row)
{
  rpol_init(p);
  rpol_alloc(p, M->cols - 1);
  for (u64 j = 0; j < M->cols; j++) {
    rz_copy(&p->coeff[j], RMAT_GET(M, row, j));
  }
  p->deg = M->cols - 1;
  rpol_trim(p);
}

// rpol_t from plain u64 coefficients (library reduces mod q on entry).
static void rpol_set_plain(rpol_t* p, const u64* coeffs, u64 deg)
{
  rpol_init(p);
  rpol_alloc(p, deg);
  for (u64 j = 0; j <= deg; j++) {
    rz_set_u64(&p->coeff[j], coeffs[j]);
  }
  p->deg = deg;
}

// rpol_t from plain u64 coefficients, converted to the internal field
// representation (for the test-side checkers).
static void rpol_set_internal(rpol_t* p, const u64* coeffs, u64 deg,
                              field_ctx_t* fc)
{
  rpol_init(p);
  rpol_alloc(p, deg);
  rz_t plain = {0};
  rz_init(&plain);
  for (u64 j = 0; j <= deg; j++) {
    rz_set_u64(&plain, coeffs[j]);
    field_in(&p->coeff[j], &plain, fc);
  }
  p->deg = deg;
  rz_clear(&plain);
}

// ---- independent F_q checks -----------------------------------------------

// Derivative over F_q of a polynomial with internal coefficients.
static void poly_deriv_test(rpol_t* r, const rpol_t* p, u64 q, field_ctx_t* fc)
{
  rpol_init(r);
  if (p->deg == 0) {
    rpol_alloc(r, 0);
    rz_set_u64(&r->coeff[0], 0);
    r->deg = 0;
    return;
  }
  rpol_alloc(r, p->deg - 1);
  rz_t jp, ji, t;
  rz_init(&jp);
  rz_init(&ji);
  rz_init(&t);
  for (u64 j = 1; j <= p->deg; j++) {
    u64 jm = j % q;
    if (jm == 0) {
      rz_set_u64(&r->coeff[j - 1], 0);
    } else {
      rz_set_u64(&jp, jm);
      field_in(&ji, &jp, fc);
      field_mul(&t, &ji, &p->coeff[j], fc);
      rz_copy(&r->coeff[j - 1], &t);
    }
  }
  r->deg = p->deg - 1;
  rpol_trim(r);
  rz_clear(&jp);
  rz_clear(&ji);
  rz_clear(&t);
}

// True when p (internal coefficients) is square-free: gcd(p, p') == 1.
static bool poly_is_squarefree_test(const rpol_t* p, u64 q, field_ctx_t* fc)
{
  rpol_t df = {0}, g = {0};
  poly_deriv_test(&df, p, q, fc);
  rpol_xgcd(&g, NULL, NULL, p, &df, fc);
  bool ok = (g.deg == 0);
  rpol_clear(&g);
  rpol_clear(&df);
  return ok;
}

// Rabin's irreducibility certificate for a monic p over F_q:
// p is irreducible iff x^{q^d} == x (mod p) and
// gcd(p, x^{q^{d/l}} - x) == 1 for every prime l | d, d = deg p.
// p must carry internal coefficients.
static bool ref_irreducible(const rpol_t* p, u64 q, field_ctx_t* fc)
{
  u64 d = p->deg;
  if (d < 1) return false;

  // monic check
  rz_t one = {0};
  rz_init(&one);
  field_set_u64(&one, 1, fc);
  bool ok = field_equal(&p->coeff[d], &one);
  rz_clear(&one);
  if (!ok || d == 1) return ok;

  // square-free precondition
  ok = poly_is_squarefree_test(p, q, fc);
  if (!ok) return false;

  poly_ring_t ring = {0};
  if (poly_ring_init(&ring, p, fc) != RABIN_SUCCESS) return false;

  rpol_t x = {0}, y = {0}, t = {0}, w = {0}, g = {0};
  rpol_init(&x);
  rpol_init(&y);
  rpol_init(&t);
  rpol_init(&w);
  rpol_init(&g);
  rz_t qrz = {0};
  rz_init(&qrz);
  rz_set_u64(&qrz, q);

  rpol_alloc(&x, 1);
  rz_set_u64(&x.coeff[0], 0);
  field_set_u64(&x.coeff[1], 1, fc);
  x.deg = 1;

  // rpol_copy() does not allocate: give y the capacity for ring
  // elements of degree < d first (d >= 2 here; d == 1 returned above)
  rpol_alloc(&y, d - 1);

  // x^{q^d} == x ?
  y.deg = x.deg;
  rpol_copy(&y, &x);
  for (u64 k = 0; k < d; k++) {
    poly_ring_pow(&t, &y, &qrz, &ring);
    y.deg = t.deg;
    rpol_copy(&y, &t);
  }
  ok = poly_ring_equal(&y, &x);

  // for every prime l | d: gcd(p, x^{q^{d/l}} - x) == 1
  u64 dd = d;
  for (u64 l = 2; ok && l * l <= dd; l++) {
    if (dd % l != 0) continue;
    y.deg = x.deg;
    rpol_copy(&y, &x);
    for (u64 k = 0; k < d / l; k++) {
      poly_ring_pow(&t, &y, &qrz, &ring);
      y.deg = t.deg;
      rpol_copy(&y, &t);
    }
    poly_ring_sub(&w, &y, &x, &ring);
    rpol_xgcd(&g, NULL, NULL, p, &w, fc);
    if (g.deg >= 1) ok = false;
    while (dd % l == 0) dd /= l;
  }
  if (ok && dd > 1) {
    y.deg = x.deg;
    rpol_copy(&y, &x);
    for (u64 k = 0; k < d / dd; k++) {
      poly_ring_pow(&t, &y, &qrz, &ring);
      y.deg = t.deg;
      rpol_copy(&y, &t);
    }
    poly_ring_sub(&w, &y, &x, &ring);
    rpol_xgcd(&g, NULL, NULL, p, &w, fc);
    if (g.deg >= 1) ok = false;
  }

  rpol_clear(&g);
  rpol_clear(&w);
  rpol_clear(&t);
  rpol_clear(&y);
  rpol_clear(&x);
  rz_clear(&qrz);
  poly_ring_clear(&ring);
  return ok;
}

// ---- composite verification -----------------------------------------------

// Full verification of an rpol_squarefree() result against the exact
// integer input polynomial f_z (Definition 3.109 + product mod q).
static bool check_squarefree(const rmat_t* C, const rvec_t* E,
                             const zpoly_t* f_z, u64 q, field_ctx_t* fc)
{
  if (C->rows != E->size || C->rows == 0) return false;

  u64 dsum = 0;
  for (u64 k = 0; k < C->rows; k++) {
    u64 m = 0;
    if (!rvec_u64(E, k, &m) || m == 0) return false;
    u64 dk = row_deg(C, k);
    if (dk == 0) return false;  // trivial components must be omitted
    if (!rz_is_eq_i64(RMAT_GET(C, k, dk), 1)) return false;  // monic
    dsum += m * dk;
  }
  if (dsum != f_z->deg) return false;

  // product of c_i^m_i over Z, compared with f modulo q
  zpoly_t prod = zpoly_one();
  for (u64 k = 0; k < C->rows; k++) {
    u64 m = 0;
    rvec_u64(E, k, &m);
    zpoly_t ck = zpoly_from_row(C, k);
    for (u64 e = 0; e < m; e++) {
      zpoly_t tp = zpoly_mul(&prod, &ck);
      zpoly_clear(&prod);
      prod = tp;
    }
    zpoly_clear(&ck);
  }
  bool ok = zpoly_eq_modq(&prod, f_z, q);
  zpoly_clear(&prod);
  if (!ok) return false;

  // components square-free and pairwise coprime
  for (u64 k = 0; k < C->rows && ok; k++) {
    rpol_t pk = {0};
    row_to_rpol(&pk, C, k, fc);
    ok = poly_is_squarefree_test(&pk, q, fc);
    for (u64 j = k + 1; ok && j < C->rows; j++) {
      rpol_t pj = {0}, g = {0};
      row_to_rpol(&pj, C, j, fc);
      rpol_xgcd(&g, NULL, NULL, &pk, &pj, fc);
      ok = (g.deg == 0);
      rpol_clear(&g);
      rpol_clear(&pj);
    }
    rpol_clear(&pk);
  }
  return ok;
}

// Verify an rpol_berlekamp() result: product == f mod q, every row monic
// and irreducible.
static bool check_berlekamp(const rmat_t* F, const zpoly_t* f_z, u64 q,
                            field_ctx_t* fc)
{
  if (F->rows == 0) return false;

  zpoly_t prod = zpoly_one();
  bool ok = true;
  for (u64 k = 0; k < F->rows && ok; k++) {
    if (!rz_is_eq_i64(RMAT_GET(F, k, row_deg(F, k)), 1)) ok = false;
    if (!ok) break;
    rpol_t pk = {0};
    row_to_rpol(&pk, F, k, fc);
    ok = ref_irreducible(&pk, q, fc);
    rpol_clear(&pk);
    if (!ok) break;
    zpoly_t fk = zpoly_from_row(F, k);
    zpoly_t tp = zpoly_mul(&prod, &fk);
    zpoly_clear(&prod);
    prod = tp;
    zpoly_clear(&fk);
  }
  if (ok) ok = zpoly_eq_modq(&prod, f_z, q);
  zpoly_clear(&prod);
  return ok;
}

// ---- tests ----------------------------------------------------------------

TEST(test_squarefree_known)
{
  // q = 3: f = (x+1)^2 (x^2+1)^3.
  {
    u64 q = 3;
    rz_t m = {0};
    rz_init(&m);
    rz_set_u64(&m, q);
    field_ctx_t fc = {0};
    field_ctx_init(&fc, &m);

    // (x+1)^2 = x^2 + 2x + 1; (x^2+1)^3 = x^6 + 3x^4 + 3x^2 + 1
    u64 a[] = {1, 0, 1};  // x^2 + 1
    u64 b[] = {1, 2, 1};  // (x+1)^2
    zpoly_t za = zpoly_from_coeffs(a, 2);
    zpoly_t zb = zpoly_from_coeffs(b, 2);
    zpoly_t za2 = zpoly_mul(&za, &za);
    zpoly_t a3 = zpoly_mul(&za2, &za);
    zpoly_clear(&za2);
    zpoly_t fz = zpoly_mul(&a3, &zb);
    zpoly_clear(&za);
    zpoly_clear(&zb);
    zpoly_clear(&a3);

    // exact integer product as the input (coefficients may exceed q)
    rpol_t f = {0};
    rpol_init(&f);
    rpol_alloc(&f, fz.deg);
    for (u64 j = 0; j <= fz.deg; j++) {
      bn_from_mpz(&f.coeff[j], fz.c[j]);
    }
    f.deg = fz.deg;

    rmat_t C = {0};
    rvec_t E = {0};
    rvec_init_dynamic(&E);
    rabin_err_t e = rpol_squarefree(&C, &E, &f, &fc);
    TEST_ASSERT(e == RABIN_SUCCESS, "q=3 squarefree: success");
    if (e == RABIN_SUCCESS) {
      TEST_ASSERT(check_squarefree(&C, &E, &fz, q, &fc),
                  "q=3 squarefree: structural + product check");
      // expected components (as a set): (x+1, 2) and (x^2+1, 3)
      TEST_ASSERT(C.rows == 2 && E.size == 2, "q=3 squarefree: 2 components");
      bool has_x1_2 = false, has_x2p1_3 = false;
      for (u64 k = 0; k < C.rows; k++) {
        u64 mk = 0;
        rvec_u64(&E, k, &mk);
        if (mk == 2 && row_deg(&C, k) == 1 &&
            rz_is_eq_i64(RMAT_GET(&C, k, 0), 1) &&
            rz_is_eq_i64(RMAT_GET(&C, k, 1), 1))
          has_x1_2 = true;
        if (mk == 3 && row_deg(&C, k) == 2 &&
            rz_is_eq_i64(RMAT_GET(&C, k, 0), 1) &&
            rz_is_eq_i64(RMAT_GET(&C, k, 2), 1) &&
            rz_is_eq_i64(RMAT_GET(&C, k, 1), 0))
          has_x2p1_3 = true;
      }
      TEST_ASSERT(has_x1_2 && has_x2p1_3, "q=3 squarefree: expected set");
    }
    rmat_clear(&C);
    rvec_clear(&E);
    rpol_clear(&f);
    zpoly_clear(&fz);
    field_ctx_clear(&fc);
    rz_clear(&m);
  }

  // q = 2 characteristic-p path: f = (x+1)^4 (x^2+x+1)^2 = x^8+x^6+x^2+1
  // (f' = 0, so the whole factorization goes through the p-th root step).
  {
    u64 q = 2;
    rz_t m = {0};
    rz_init(&m);
    rz_set_u64(&m, q);
    field_ctx_t fc = {0};
    field_ctx_init(&fc, &m);

    // (x+1)^4 = x^4+1; (x^2+x+1)^2 = x^4+x^2+1 (char 2)
    // product = x^8 + x^6 + x^2 + 1
    u64 f8[] = {1, 0, 1, 0, 0, 0, 1, 0, 1};
    zpoly_t fz = zpoly_from_coeffs(f8, 8);

    rpol_t f = {0};
    rpol_set_plain(&f, f8, 8);

    rmat_t C = {0};
    rvec_t E = {0};
    rvec_init_dynamic(&E);
    rabin_err_t e = rpol_squarefree(&C, &E, &f, &fc);
    TEST_ASSERT(e == RABIN_SUCCESS, "q=2 char-p squarefree: success");
    if (e == RABIN_SUCCESS) {
      TEST_ASSERT(check_squarefree(&C, &E, &fz, q, &fc),
                  "q=2 char-p squarefree: structural + product check");
      // expected set: (x^2+x+1, 2) and (x+1, 4)
      TEST_ASSERT(C.rows == 2, "q=2 char-p squarefree: 2 components");
      bool has_q2 = false, has_x1_4 = false;
      for (u64 k = 0; k < C.rows; k++) {
        u64 mk = 0;
        rvec_u64(&E, k, &mk);
        if (mk == 2 && row_deg(&C, k) == 2 &&
            rz_is_eq_i64(RMAT_GET(&C, k, 0), 1) &&
            rz_is_eq_i64(RMAT_GET(&C, k, 1), 1) &&
            rz_is_eq_i64(RMAT_GET(&C, k, 2), 1))
          has_q2 = true;
        if (mk == 4 && row_deg(&C, k) == 1 &&
            rz_is_eq_i64(RMAT_GET(&C, k, 0), 1) &&
            rz_is_eq_i64(RMAT_GET(&C, k, 1), 1))
          has_x1_4 = true;
      }
      TEST_ASSERT(has_q2 && has_x1_4, "q=2 char-p squarefree: expected set");
    }
    rmat_clear(&C);
    rvec_clear(&E);
    rpol_clear(&f);
    zpoly_clear(&fz);
    field_ctx_clear(&fc);
    rz_clear(&m);
  }
}

TEST(test_squarefree_exhaustive_q2)
{
  u64 q = 2;
  rz_t m = {0};
  rz_init(&m);
  rz_set_u64(&m, q);
  field_ctx_t fc = {0};
  field_ctx_init(&fc, &m);

  for (u64 d = 1; d <= 6; d++) {
    u64 total = 1;
    for (u64 i = 0; i < d; i++) total *= q;
    for (u64 code = 0; code < total; code++) {
      u64 coeffs[8];
      u64 c = code;
      for (u64 j = 0; j < d; j++) {
        coeffs[j] = c % q;
        c /= q;
      }
      coeffs[d] = 1;  // monic

      rpol_t f = {0};
      rpol_set_plain(&f, coeffs, d);
      zpoly_t fz = zpoly_from_coeffs(coeffs, d);

      rmat_t C = {0};
      rvec_t E = {0};
      rvec_init_dynamic(&E);
      rabin_err_t e = rpol_squarefree(&C, &E, &f, &fc);
      char msg[128];
      snprintf(msg, sizeof(msg), "q=2 exhaustive d=%lu code=%lu: success", d,
               code);
      TEST_ASSERT(e == RABIN_SUCCESS, msg);
      if (e == RABIN_SUCCESS) {
        snprintf(msg, sizeof(msg), "q=2 exhaustive d=%lu code=%lu: verify", d,
                 code);
        TEST_ASSERT(check_squarefree(&C, &E, &fz, q, &fc), msg);
      }
      rmat_clear(&C);
      rvec_clear(&E);
      rpol_clear(&f);
      zpoly_clear(&fz);
    }
  }

  field_ctx_clear(&fc);
  rz_clear(&m);
}

TEST(test_berlekamp_exhaustive_q2_q3)
{
  const u64 qs[2] = {2, 3};
  const u64 maxdegs[2] = {5, 4};

  for (u64 qi = 0; qi < 2; qi++) {
    u64 q = qs[qi];
    rz_t m = {0};
    rz_init(&m);
    rz_set_u64(&m, q);
    field_ctx_t fc = {0};
    field_ctx_init(&fc, &m);

    for (u64 d = 1; d <= maxdegs[qi]; d++) {
      u64 total = 1;
      for (u64 i = 0; i < d; i++) total *= q;
      for (u64 code = 0; code < total; code++) {
        u64 coeffs[8];
        u64 c = code;
        for (u64 j = 0; j < d; j++) {
          coeffs[j] = c % q;
          c /= q;
        }
        coeffs[d] = 1;  // monic

        rpol_t f = {0};
        rpol_set_plain(&f, coeffs, d);

        // only square-free inputs are valid for Berlekamp (test-side
        // filter on an internal-representation copy)
        rpol_t f_int = {0};
        rpol_set_internal(&f_int, coeffs, d, &fc);
        bool sf = poly_is_squarefree_test(&f_int, q, &fc);
        rpol_clear(&f_int);

        if (sf) {
          zpoly_t fz = zpoly_from_coeffs(coeffs, d);
          rmat_t F = {0};
          rabin_err_t e = rpol_berlekamp(&F, &f, &fc);
          char msg[128];
          snprintf(msg, sizeof(msg), "q=%lu exhaustive d=%lu code=%lu: success",
                   q, d, code);
          TEST_ASSERT(e == RABIN_SUCCESS, msg);
          if (e == RABIN_SUCCESS) {
            snprintf(msg, sizeof(msg),
                     "q=%lu exhaustive d=%lu code=%lu: verify", q, d, code);
            TEST_ASSERT(check_berlekamp(&F, &fz, q, &fc), msg);
          }
          rmat_clear(&F);
          zpoly_clear(&fz);
        }
        rpol_clear(&f);
      }
    }

    field_ctx_clear(&fc);
    rz_clear(&m);
  }
}

TEST(test_berlekamp_constructed)
{
  srand(20261227);
  const u64 qs[3] = {5, 7, 1009};

  for (u64 qi = 0; qi < 3; qi++) {
    u64 q = qs[qi];
    rz_t m = {0};
    rz_init(&m);
    rz_set_u64(&m, q);
    field_ctx_t fc = {0};
    field_ctx_init(&fc, &m);

    for (u64 round = 0; round < 4; round++) {
      // gather 2-3 distinct certified random irreducibles of degree 1..3
      rpol_t irred[4];
      for (u64 i = 0; i < 4; i++) {
        irred[i].coeff = NULL;
        irred[i].size = 0;
        irred[i].deg = 0;
      }
      u64 nr = 0;
      u64 nslots = 2 + (rand() % 2);
      bool all_found = true;
      for (u64 slot = 0; slot < nslots; slot++) {
        bool found = false;
        for (u64 tries = 0; tries < 200 && !found; tries++) {
          u64 d = 1 + (rand() % 3);
          u64 coeffs[6];
          for (u64 j = 0; j < d; j++) coeffs[j] = (u64)rand() % q;
          coeffs[d] = 1;

          rpol_t cand = {0};
          rpol_set_internal(&cand, coeffs, d, &fc);
          if (ref_irreducible(&cand, q, &fc)) {
            // distinctness: compare internal coefficient vectors
            bool dup = false;
            for (u64 k = 0; k < nr && !dup; k++) {
              if (irred[k].deg != d) continue;
              for (u64 j = 0; j <= d; j++) {
                if (rz_cmp(&irred[k].coeff[j], &cand.coeff[j]) != 0) {
                  break;
                }
                if (j == d) dup = true;
              }
            }
            if (!dup) {
              irred[nr] = cand;  // ownership transfer
              nr++;
              found = true;
              continue;
            }
          }
          rpol_clear(&cand);
        }
        if (!found) {
          all_found = false;
          break;
        }
      }
      TEST_ASSERT(all_found, "constructed: irreducibles found");
      if (!all_found) continue;

      // f = product of the distinct irreducibles (exact over Z)
      zpoly_t fz = zpoly_one();
      for (u64 k = 0; k < nr; k++) {
        zpoly_t pk;
        zpoly_init(&pk, irred[k].deg);
        for (u64 j = 0; j <= irred[k].deg; j++) {
          rz_t plain = {0};
          rz_init(&plain);
          field_out(&plain, &irred[k].coeff[j], &fc);
          mpz_from_bn(pk.c[j], &plain);
          rz_clear(&plain);
        }
        zpoly_t tp = zpoly_mul(&fz, &pk);
        zpoly_clear(&fz);
        fz = tp;
        zpoly_clear(&pk);
      }

      rpol_t f = {0};
      rpol_init(&f);
      rpol_alloc(&f, fz.deg);
      for (u64 j = 0; j <= fz.deg; j++) {
        bn_from_mpz(&f.coeff[j], fz.c[j]);
      }
      f.deg = fz.deg;

      rmat_t F = {0};
      rabin_err_t e = rpol_berlekamp(&F, &f, &fc);
      char msg[128];
      snprintf(msg, sizeof(msg), "q=%lu constructed round=%lu: success", q,
               round);
      TEST_ASSERT(e == RABIN_SUCCESS, msg);
      if (e == RABIN_SUCCESS) {
        snprintf(msg, sizeof(msg), "q=%lu constructed round=%lu: verify", q,
                 round);
        TEST_ASSERT(check_berlekamp(&F, &fz, q, &fc), msg);
        TEST_ASSERT(F.rows == nr, "constructed: factor count");
      }
      rmat_clear(&F);
      rpol_clear(&f);
      zpoly_clear(&fz);

      // chain test: repeated factors -> squarefree, then berlekamp each
      // component; the combined factorization must reproduce g.
      zpoly_t gz = zpoly_one();
      for (u64 k = 0; k < nr; k++) {
        zpoly_t pk;
        zpoly_init(&pk, irred[k].deg);
        for (u64 j = 0; j <= irred[k].deg; j++) {
          rz_t plain = {0};
          rz_init(&plain);
          field_out(&plain, &irred[k].coeff[j], &fc);
          mpz_from_bn(pk.c[j], &plain);
          rz_clear(&plain);
        }
        u64 ee = 1 + (rand() % 3);  // multiplicity 1..3
        for (u64 e2 = 0; e2 < ee; e2++) {
          zpoly_t tp = zpoly_mul(&gz, &pk);
          zpoly_clear(&gz);
          gz = tp;
        }
        zpoly_clear(&pk);
      }

      rpol_t g = {0};
      rpol_init(&g);
      rpol_alloc(&g, gz.deg);
      for (u64 j = 0; j <= gz.deg; j++) {
        bn_from_mpz(&g.coeff[j], gz.c[j]);
      }
      g.deg = gz.deg;

      rmat_t C = {0};
      rvec_t E = {0};
      rvec_init_dynamic(&E);
      e = rpol_squarefree(&C, &E, &g, &fc);
      snprintf(msg, sizeof(msg), "q=%lu chain round=%lu: squarefree", q, round);
      TEST_ASSERT(e == RABIN_SUCCESS, msg);
      if (e == RABIN_SUCCESS) {
        snprintf(msg, sizeof(msg), "q=%lu chain round=%lu: verify", q, round);
        TEST_ASSERT(check_squarefree(&C, &E, &gz, q, &fc), msg);

        // berlekamp each component and rebuild the full factorization
        zpoly_t total = zpoly_one();
        for (u64 k = 0; k < C.rows; k++) {
          u64 mk = 0;
          rvec_u64(&E, k, &mk);
          rpol_t ck = {0};
          row_to_rpol_plain(&ck, &C, k);
          rmat_t Fk = {0};
          e = rpol_berlekamp(&Fk, &ck, &fc);
          TEST_ASSERT(e == RABIN_SUCCESS, "chain: component factorable");
          if (e == RABIN_SUCCESS) {
            zpoly_t comp = zpoly_one();
            for (u64 r = 0; r < Fk.rows; r++) {
              rpol_t pk = {0};
              row_to_rpol(&pk, &Fk, r, &fc);
              TEST_ASSERT(ref_irreducible(&pk, q, &fc),
                          "chain: component factor irreducible");
              rpol_clear(&pk);
              zpoly_t fr = zpoly_from_row(&Fk, r);
              zpoly_t tp = zpoly_mul(&comp, &fr);
              zpoly_clear(&comp);
              comp = tp;
              zpoly_clear(&fr);
            }
            for (u64 e2 = 0; e2 < mk; e2++) {
              zpoly_t tp = zpoly_mul(&total, &comp);
              zpoly_clear(&total);
              total = tp;
            }
            zpoly_clear(&comp);
          }
          rmat_clear(&Fk);
          rpol_clear(&ck);
        }
        TEST_ASSERT(zpoly_eq_modq(&total, &gz, q), "chain: product == g");
        zpoly_clear(&total);
      }
      rmat_clear(&C);
      rvec_clear(&E);
      rpol_clear(&g);
      zpoly_clear(&gz);

      for (u64 k = 0; k < nr; k++) {
        rpol_clear(&irred[k]);
      }
    }

    field_ctx_clear(&fc);
    rz_clear(&m);
  }
}

TEST(test_polyfactor_errors)
{
  rz_t m = {0};
  rz_init(&m);
  rz_set_u64(&m, 5);
  field_ctx_t fc = {0};
  field_ctx_init(&fc, &m);

  rmat_t F = {0};
  rvec_t E = {0};
  rvec_init_dynamic(&E);

  u64 lin[] = {1, 1};  // x + 1
  rpol_t f = {0};
  rpol_set_plain(&f, lin, 1);

  // NULL pointers
  TEST_ASSERT(rpol_squarefree(NULL, &E, &f, &fc) == RABIN_ERR_NULL_PTR,
              "squarefree NULL factors");
  TEST_ASSERT(rpol_squarefree(&F, NULL, &f, &fc) == RABIN_ERR_NULL_PTR,
              "squarefree NULL exponents");
  TEST_ASSERT(rpol_squarefree(&F, &E, NULL, &fc) == RABIN_ERR_NULL_PTR,
              "squarefree NULL f");
  TEST_ASSERT(rpol_squarefree(&F, &E, &f, NULL) == RABIN_ERR_NULL_PTR,
              "squarefree NULL fc");
  TEST_ASSERT(rpol_berlekamp(NULL, &f, &fc) == RABIN_ERR_NULL_PTR,
              "berlekamp NULL factors");
  TEST_ASSERT(rpol_berlekamp(&F, NULL, &fc) == RABIN_ERR_NULL_PTR,
              "berlekamp NULL f");
  TEST_ASSERT(rpol_berlekamp(&F, &f, NULL) == RABIN_ERR_NULL_PTR,
              "berlekamp NULL fc");

  // composite modulus
  rz_t m9 = {0};
  rz_init(&m9);
  rz_set_u64(&m9, 9);
  field_ctx_t fc9 = {0};
  field_ctx_init(&fc9, &m9);
  TEST_ASSERT(rpol_squarefree(&F, &E, &f, &fc9) == RABIN_ERR_INVALID_ARG,
              "squarefree composite q");
  TEST_ASSERT(rpol_berlekamp(&F, &f, &fc9) == RABIN_ERR_INVALID_ARG,
              "berlekamp composite q");
  field_ctx_clear(&fc9);
  rz_clear(&m9);

  // modulus >= 2^64
  rz_t m64 = {0};
  rz_init(&m64);
  rz_init_val(&m64, "18446744073709551616");  // 2^64
  field_ctx_t fc64 = {0};
  field_ctx_init(&fc64, &m64);
  TEST_ASSERT(rpol_squarefree(&F, &E, &f, &fc64) == RABIN_ERR_INVALID_ARG,
              "squarefree q >= 2^64");
  TEST_ASSERT(rpol_berlekamp(&F, &f, &fc64) == RABIN_ERR_INVALID_ARG,
              "berlekamp q >= 2^64");
  field_ctx_clear(&fc64);
  rz_clear(&m64);

  // non-monic input (q = 5, leading coefficient 2)
  u64 nonmonic[] = {1, 2};  // 2x + 1
  rpol_t fnm = {0};
  rpol_set_plain(&fnm, nonmonic, 1);
  TEST_ASSERT(rpol_squarefree(&F, &E, &fnm, &fc) == RABIN_ERR_INVALID_ARG,
              "squarefree non-monic");
  TEST_ASSERT(rpol_berlekamp(&F, &fnm, &fc) == RABIN_ERR_INVALID_ARG,
              "berlekamp non-monic");
  rpol_clear(&fnm);

  // degree 0 input
  u64 konst[] = {1};
  rpol_t fk = {0};
  rpol_set_plain(&fk, konst, 0);
  TEST_ASSERT(rpol_squarefree(&F, &E, &fk, &fc) == RABIN_ERR_INVALID_ARG,
              "squarefree degree 0");
  TEST_ASSERT(rpol_berlekamp(&F, &fk, &fc) == RABIN_ERR_INVALID_ARG,
              "berlekamp degree 0");
  rpol_clear(&fk);

  // non-square-free input to berlekamp: (x+1)^2 = x^2 + 2x + 1 over F_5
  u64 sq[] = {1, 2, 1};
  rpol_t fsq = {0};
  rpol_set_plain(&fsq, sq, 2);
  TEST_ASSERT(rpol_berlekamp(&F, &fsq, &fc) == RABIN_ERR_INVALID_ARG,
              "berlekamp non-square-free");
  // ... but squarefree accepts it
  TEST_ASSERT(rpol_squarefree(&F, &E, &fsq, &fc) == RABIN_SUCCESS,
              "squarefree accepts repeated factors");
  rmat_clear(&F);
  rvec_clear(&E);
  rvec_init_dynamic(&E);

  // error paths leave the outputs in a valid empty state
  TEST_ASSERT(rpol_berlekamp(&F, &fsq, &fc) == RABIN_ERR_INVALID_ARG,
              "berlekamp rejects again");
  TEST_ASSERT(F.rows == 0 && F.data == NULL, "failed berlekamp: empty output");
  rpol_clear(&fsq);

  rpol_clear(&f);
  rvec_clear(&E);
  field_ctx_clear(&fc);
  rz_clear(&m);
}

int main(void)
{
  rz_init_constants();

  RUN_TEST(test_squarefree_known);
  RUN_TEST(test_squarefree_exhaustive_q2);
  RUN_TEST(test_berlekamp_exhaustive_q2_q3);
  RUN_TEST(test_berlekamp_constructed);
  RUN_TEST(test_polyfactor_errors);

  rz_clear_constants();
  return TEST_REPORT();
}