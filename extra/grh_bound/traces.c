/* Write a_p and a bad reduction flag for every prime p with lo <= p < hi.

   usage: traces lo hi "[a1,a2,a3,a4,a6]" output

   The curve should be a minimal model. For each prime the output gets a
   little-endian int32 a_p followed by one byte, 1 if p divides the
   discriminant and 0 otherwise. Requires lo >= 5. */

#include <pari/pari.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
  if (argc != 5) {
    fprintf(stderr, "usage: traces lo hi \"[a1,a2,a3,a4,a6]\" output\n");
    return 2;
  }
  unsigned long lo = strtoul(argv[1], NULL, 10), hi = strtoul(argv[2], NULL, 10);
  if (lo < 5 || hi <= lo) return 2;
  FILE *output = fopen(argv[4], "wb");
  if (!output) return 2;
  setvbuf(output, NULL, _IOFBF, 1048576);
  pari_init(32000000, 1000000);
  GEN E = ellinit(gp_read_str(argv[3]), NULL, DEFAULTPREC);
  /* y^2 = x^3 + A x + B is isomorphic to E away from 2 and 3. */
  GEN A = mulsi(-27, ell_get_c4(E)), B = mulsi(-54, ell_get_c6(E));
  forprime_t T;
  u_forprime_init(&T, lo, hi - 1);
  ulong p;
  while ((p = u_forprime_next(&T))) {
    pari_sp frame = avma;
    ulong a = umodiu(A, p), b = umodiu(B, p);
    uint8_t bad = Fl_elldisc(a, b, p) == 0;
    long ap;
    if (bad) {
      /* ellap may cache stack objects; keep them inside this prime's frame. */
      GEN local = ellinit(gp_read_str(argv[3]), NULL, DEFAULTPREC);
      ap = itos(ellap(local, utoipos(p)));
    } else {
      ap = Fl_elltrace(a, b, p);
    }
    if ((bad && labs(ap) > 1) || (!bad && (long double)ap * ap > 4 * (long double)p)) return 3;
    int32_t trace = (int32_t)ap;
    fwrite(&trace, sizeof(trace), 1, output);
    fwrite(&bad, sizeof(bad), 1, output);
    avma = frame;
  }
  if (fclose(output)) return 2;
  pari_close();
  return 0;
}
