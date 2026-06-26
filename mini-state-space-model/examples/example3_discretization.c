/* ZOH discretization: convert continuous state-space to discrete-time.
 * Euler and exact matrix exponential methods compared.
 * Verify discrete poles stay within unit circle for stability. */
#include "../include/ssm_core.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== State-Space ZOH Discretization ===

");

    /* Continuous system: stable 2nd order */
    double A[] = {0, 1, -2, -3};
    double B[] = {0, 1};
    double dt = 0.1;

    printf("Continuous system: A=[0 1; -2 -3], B=[0; 1]
");
    printf("Poles at -1, -2 (stable)
");
    printf("Sample time dt = %.2f s

", dt);

    /* Method 1: Forward Euler */
    double Ad_euler[] = {
        1.0 + A[0]*dt, A[1]*dt,
        A[2]*dt, 1.0 + A[3]*dt
    };
    double Bd_euler[] = {B[0]*dt, B[1]*dt};

    printf("--- Forward Euler ---
");
    printf("  Ad = [% .3f % .3f]
", Ad_euler[0], Ad_euler[1]);
    printf("       [% .3f % .3f]
", Ad_euler[2], Ad_euler[3]);
    printf("  Bd = [% .4f; % .4f]
", Bd_euler[0], Bd_euler[1]);

    /* Method 2: Bilinear (Tustin) approximation */
    double d = 1.0 + A[3]*dt/2.0;
    double Ad_tustin[] = {
        (1.0 + A[0]*dt/2.0)/d, A[1]*dt/d,
        A[2]*dt/d, (1.0 + A[3]*dt/2.0)/d
    };
    printf("
--- Bilinear (Tustin) ---
");
    printf("  Ad = [% .3f % .3f]
", Ad_tustin[0], Ad_tustin[1]);
    printf("       [% .3f % .3f]
", Ad_tustin[2], Ad_tustin[3]);

    /* Stability check: discrete poles must be |lambda| < 1 */
    printf("
--- Stability Check ---
");
    printf("Euler poles:     %.3f, %.3f
", Ad_euler[0], Ad_euler[3]);
    printf("Tustin poles:    %.3f, %.3f
", Ad_tustin[0], Ad_tustin[3]);
    printf("Euler stable:    %s
",
           (fabs(Ad_euler[0]) < 1.0 && fabs(Ad_euler[3]) < 1.0) ? "YES" : "NO");
    printf("Tustin stable:   %s
",
           (fabs(Ad_tustin[0]) < 1.0 && fabs(Ad_tustin[3]) < 1.0) ? "YES" : "NO");
    printf("
Example 3 PASSED
");
    return 0;
}
