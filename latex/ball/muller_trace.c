/* muller_trace.c — trace ball radius growth in Muller's recurrence at 128 bits. */
#include <inttypes.h>
#include <stdio.h>

#include "rb.h"

static char buf[4096];

int main(void)
{
  rb_t x0, x1, x2, c111, c1130, c3000, t1, t2;
  rb_init_multi(&x0, &x1, &x2, &c111, &c1130, &c3000, &t1, &t2, NULL);

  rb_set_i64(&x0, 2);
  rb_set_i64(&x1, -4);
  rb_set_i64(&c111, 111);
  rb_set_i64(&c1130, 1130);
  rb_set_i64(&c3000, 3000);

  for (int n = 1; n <= 30; n++) {
    rabin_err_t err = rb_div(&t1, &c1130, &x1, 128);
    if (err) {
      printf("step %2d: rb_div(1130, x_%d) REFUSED (%d)\n", n + 1, n,
             (int)err);
      rb_to_string(&x1, 0, buf, sizeof buf);
      printf("  x_%d at refusal: %s\n", n, buf);
      break;
    }
    err |= rb_mul(&t2, &x1, &x0, 128);
    err |= rb_div(&t2, &c3000, &t2, 128);
    if (err) {
      printf("step %2d: 3000/(x_%d*x_%d) REFUSED (%d)\n", n + 1, n, n - 1,
             (int)err);
      rb_to_string(&t2, 0, buf, sizeof buf);
      printf("  product ball: %s\n", buf);
      break;
    }
    err |= rb_sub(&x2, &c111, &t1, 128);
    err |= rb_add(&x2, &x2, &t2, 128);
    if (err) {
      printf("step %2d: assemble REFUSED (%d)\n", n + 1, (int)err);
      break;
    }
    rb_to_string(&x2, 0, buf, sizeof buf);
    printf("x_%2d: acc=%4" PRId64 " bits  %s\n", n + 1,
           (int64_t)rb_rel_accuracy_bits(&x2), buf);
    rb_set(&x0, &x1);
    rb_set(&x1, &x2);
  }

  rb_clear_constants();
  rb_clear_multi(&x0, &x1, &x2, &c111, &c1130, &c3000, &t1, &t2, NULL);
  return 0;
}
