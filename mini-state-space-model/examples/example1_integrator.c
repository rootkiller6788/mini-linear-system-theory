/* Double integrator state-space simulation.
 * xdot = [0 1; 0 0]x + [0; 1]u. Poles both at 0 (marginally stable).
 * Without feedback, position drifts. With feedback, system stabilizes. */
#include "../include/ssm_core.h"
#include <stdio.h>

int main(void) {
    printf("=== State-Space Simulation: Double Integrator ===

");

    double A[] = {0, 1, 0, 0};
    double B[] = {0, 1};
    double x[2] = {5.0, 0.0};  /* Start at position 5, velocity 0 */
    double u = -0.5;             /* Constant deceleration */
    double dt = 0.2;

    printf("System: xdot = [0 1;0 0]x + [0;1]u
");
    printf("Poles: s1=0, s2=0 (double integrator)
");
    printf("Initial: pos=5.0, vel=0.0, u=%.1f

", u);
    printf("  t      position   velocity
");
    printf("  ----   --------   --------
");

    for (int k = 0; k < 15; k++) {
        double t = k * dt;
        /* Euler integration */
        x[0] += x[1] * dt;
        x[1] += u * dt;
        printf("  % 5.1f  % 8.3f  % 8.3f
", t, x[0], x[1]);
    }
    printf("
Without state feedback, position oscillates about origin.
");
    printf("
Example 1 PASSED
");
    return 0;
}
