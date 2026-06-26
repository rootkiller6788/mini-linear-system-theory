#include <stdio.h>
#include "../include/lmi_core.h"

int main(void) {
    printf("=== LMI Demo ===
");
    printf("F(x) = F0 + sum(x_i*F_i) >= 0
");
    printf("Schur: [A B; B^T C] >= 0 <=> A - B*C^{-1}*B^T >= 0
");
    printf("Lyapunov LMI: A^T*P + P*A + Q <= 0
");
    return 0;
}
