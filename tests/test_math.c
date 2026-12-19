#include <stdio.h>
#include <time.h>

#include "../include/rabin.h"

void test_sqrt_mod_p_random(void)
{
  rz_t p, a, x, r, neg_r, check;
  rz_init_multi(&p, &a, &x, &r, &neg_r, &check, NULL);

  for (int i = 0; i < 100; i++) {
    // Generate a random odd prime p
    rz_gen_prime(&p, 320);

    // Generate random x in [1, p-1]
    rz_gen_random_range(&x, &RZ_ONE, &p);

    // Set a = x^2 mod p (guaranteed quadratic residue)
    rz_sqr(&a, &x);
    rz_mod(&a, &a, &p);

    // Compute square roots
    assert(rz_sqrt_mod_p(&r, &neg_r, &p, &a) == RABIN_SUCCESS);

    // Verify r^2 mod p == a
    rz_sqr(&check, &r);
    rz_mod(&check, &check, &p);
    assert(rz_cmp(&check, &a) == 0);

    // Verify neg_r^2 mod p == a
    rz_sqr(&check, &neg_r);
    rz_mod(&check, &check, &p);
    assert(rz_cmp(&check, &a) == 0);

    // Verify roots are distinct
    assert(rz_cmp(&r, &neg_r) != 0);

    printf("Test %d: PASS\n", i + 1);
  }

  rz_clear_multi(&p, &a, &x, &r, &neg_r, &check, NULL);
}

int main() { test_sqrt_mod_p_random(); }