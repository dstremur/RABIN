/*
 * treatise_demo.c — produces the certified example output quoted in the
 * ball-arithmetic treatise (latex/ball/). Not part of the library.
 */
#include <inttypes.h>
#include <stdio.h>

#include "rb.h"
#include "rabin_errors.h"

static char buf[20000];

static void dec(const char* label, const rb_t* x)
{
  rb_get_decimal(x, buf, sizeof buf);
  printf("== %s\n   acc = %" PRId64 " bits\n   %s\n\n", label,
         (int64_t)rb_rel_accuracy_bits(x), buf);
}

static void raw(const char* label, const rb_t* x)
{
  rb_to_string(x, 0, buf, sizeof buf);
  printf("== %s\n   %s\n\n", label, buf);
}

/* Grouped Rump evaluation, exactly as tests/test_rump.c:
 *   s = b^2, q = a^2, t1 = b^4
 *   p = s*(11q - t1 - 121s) - 2
 *   p = 4qp + 1335 s^3 + 22 s^4
 *   out = (p*b + 2a) / (4b)                                    */
static void rump(rb_t* out, const rb_t* a, const rb_t* b, u64 prec)
{
  rb_t s, q, t1, t2, p;
  rb_init_multi(&s, &q, &t1, &t2, &p, NULL);

  rb_mul(&s, b, b, prec);    /* s = b^2   */
  rb_mul(&q, a, a, prec);    /* q = a^2   */
  rb_mul(&t1, &s, &s, prec); /* t1 = b^4  */

  rb_set_u64(&p, 11);
  rb_mul(&p, &p, &q, prec);
  rb_sub(&p, &p, &t1, prec);
  rb_set_u64(&t2, 121);
  rb_mul(&t2, &t2, &s, prec);
  rb_sub(&p, &p, &t2, prec);
  rb_mul(&p, &p, &s, prec);
  rb_set_u64(&t2, 2);
  rb_sub(&p, &p, &t2, prec);

  rb_mul(&p, &p, &q, prec);
  rb_set_u64(&q, 4);
  rb_mul(&p, &p, &q, prec);
  rb_mul(&t2, &t1, &s, prec); /* s^3 */
  rb_set_u64(&q, 1335);
  rb_mul(&t2, &t2, &q, prec);
  rb_add(&p, &p, &t2, prec);
  rb_mul(&t2, &t1, &t1, prec); /* s^4 */
  rb_set_u64(&q, 22);
  rb_mul(&t2, &t2, &q, prec);
  rb_add(&p, &p, &t2, prec);

  rb_mul(out, &p, b, prec);
  rb_set_u64(&t2, 2);
  rb_mul(&t2, &t2, a, prec);
  rb_add(out, out, &t2, prec);
  rb_set_u64(&t2, 4);
  rb_mul(&t2, &t2, b, prec);
  rb_div(out, out, &t2, prec);

  rb_clear_multi(&s, &q, &t1, &t2, &p, NULL);
}

int main(void)
{
  rb_t two, one, zero, s2, x, y, z, n, d, f, o, band, lo, hi;
  rb_init_multi(&two, &one, &zero, &s2, &x, &y, &z, &n, &d, &f, &o, &band,
                &lo, &hi, NULL);

  printf("#### 1. sqrt(2) precision ladder\n");
  rb_set_u64(&two, 2);
  rb_set_i64(&one, 1);
  rb_set_i64(&zero, 0);
  static const u64 precs[3] = {64, 256, 1024};
  for (int i = 0; i < 3; i++) {
    rb_sqrt(&x, &two, precs[i]);
    char lab[64];
    snprintf(lab, sizeof lab, "sqrt(2) @ prec=%" PRIu64, precs[i]);
    dec(lab, &x);
  }

  printf("#### 2. Rump's polynomial, a=77617 b=33096\n");
  rb_set_i64(&n, 77617);
  rb_set_i64(&d, 33096);
  /* exact rational oracle: -54767/66192 */
  rb_set_i64(&z, -54767);
  rb_set_i64(&y, 66192);
  rb_div(&o, &z, &y, 4096);
  for (int i = 0; i < 3; i++) {
    rump(&f, &n, &d, precs[i]);
    char lab[80];
    snprintf(lab, sizeof lab, "Rump @ prec=%" PRIu64, precs[i]);
    printf("== %s\n   contains exact -54767/66192: %s\n   ", lab,
           rb_contains(&f, &o) ? "YES" : "NO");
    rb_get_decimal(&f, buf, sizeof buf);
    printf("%s\n\n", buf);
  }

  printf("#### 3. Extreme exponent-gap absorption: 1 + 2^-8192 - 1 @ 53 bits\n");
  rb_div(&x, &one, &two, 64); /* 1/2 */
  for (int i = 0; i < 13; i++) {
    rb_mul(&x, &x, &x, 64); /* 2^-8192 */
  }
  rb_add(&y, &one, &x, 53); /* 1 + tiny, rounded to 53 bits */
  rb_sub(&z, &y, &one, 53); /* subtract 1 */
  printf("contains 0       : %s\n", rb_contains(&z, &zero) ? "YES" : "NO");
  printf("contains 2^-8192 : %s\n\n", rb_contains(&z, &x) ? "YES" : "NO");
  raw("diff ball, raw form", &z);

  printf("#### 4. Constants\n");
  rb_set_pi(&x, 128);
  dec("pi @ 128", &x);
  rb_set_e(&x, 128);
  dec("e @ 128", &x);
  rb_set_ln2(&x, 128);
  dec("ln 2 @ 128", &x);
  rb_set_gamma(&x, 512);
  dec("gamma @ 512 requested (accuracy honestly capped)", &x);

  printf("#### 5. Transcendentals\n");
  rb_exp(&x, &one, 256);
  dec("exp(1) @ 256", &x);
  rb_ln(&y, &two, 256);
  dec("ln(2) @ 256", &y);
  /* cross-check: exp(1) - e_const must be a tiny ball containing 0 */
  rb_set_e(&z, 256);
  rb_sub(&x, &x, &z, 256);
  printf("exp(1) - e: contains 0: %s\n",
         rb_contains(&x, &zero) ? "YES" : "NO");
  raw("exp(1) - e_const, raw form", &x);

  printf("#### 6. AGM(1, sqrt(2)) — bracket at two precisions\n");
  rb_sqrt(&s2, &two, 128);
  rb_agm(&x, &one, &s2, 64);
  raw("AGM(1,sqrt2) @ 64, raw", &x);
  rb_agm(&x, &one, &s2, 256);
  raw("AGM(1,sqrt2) @ 256, raw", &x);
  dec("AGM(1,sqrt2) @ 256", &x);

  printf("#### 7. Honest refusals\n");
  rb_set_i64(&n, -1);
  rb_set_i64(&d, 1);
  rb_set_interval(&band, &n, &d, 64); /* [-1, 1] */
  rabin_err_t e1 = rb_sqrt(&y, &band, 64);
  printf("sqrt([-1,1])        -> %d (expect %d INVALID_ARG)\n", (int)e1,
         (int)RABIN_ERR_INVALID_ARG);
  rabin_err_t e2 = rb_div(&y, &one, &band, 64);
  printf("1/[-1,1]            -> %d (expect %d DIV_BY_ZERO)\n", (int)e2,
         (int)RABIN_ERR_DIV_BY_ZERO);
  /* wide multiplicative band for ln: [2^-10, 2^10] */
  rb_set_u64(&lo, 1);
  rb_div_2exp(&lo, &lo, 10);
  rb_set_u64(&hi, 1024);
  rb_set_interval(&band, &lo, &hi, 64);
  rabin_err_t e3 = rb_ln(&y, &band, 64);
  printf("ln([2^-10,2^10])    -> %d (expect %d INVALID_ARG)\n", (int)e3,
         (int)RABIN_ERR_INVALID_ARG);
  /* and a narrow band that is accepted */
  rb_set_u64(&lo, 100);
  rb_set_u64(&hi, 104);
  rb_set_interval(&band, &lo, &hi, 64);
  rabin_err_t e4 = rb_ln(&y, &band, 64);
  printf("ln([100,104])       -> %d (expect 0 SUCCESS)\n", (int)e4);

  rb_clear_constants();
  rb_clear_multi(&two, &one, &zero, &s2, &x, &y, &z, &n, &d, &f, &o, &band,
                 &lo, &hi, NULL);
  return 0;
}
