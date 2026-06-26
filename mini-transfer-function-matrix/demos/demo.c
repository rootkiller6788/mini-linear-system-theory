#include <stdio.h>
#include "../include/tfm_core.h"

int main(void) {
    printf("=== Transfer Function Matrix Demo ===
");
    printf("G(s) = C*(sI-A)^{-1}*B + D
");
    printf("MIMO: G_ij(s) = input j -> output i
");
    printf("Poles of G = eigenvalues of A (controllable & observable)
");
    return 0;
}
