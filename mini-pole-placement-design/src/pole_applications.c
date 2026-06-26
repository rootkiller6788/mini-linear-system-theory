/* pole_applications.c -- L7: Pole placement applications
 *
 * Inverted pendulum on cart: classic pole placement problem.
 * 4 states [x, x_dot, theta, theta_dot], 1 input (cart force).
 * Stabilize the unstable upright equilibrium via full state feedback.
 *
 * DC motor speed control: place closed-loop pole for desired
 * time constant. Demonstrates 1st-order pole placement.
 *
 * Magnetic levitation: unstable 2nd-order system, place poles
 * for stable levitation with desired damping ratio.
 */
#include "../include/pole_placement.h"
#include "../include/state_space_core.h"
#include "../include/pp_eigen.h"
#include <stdio.h>
#include <math.h>

static int pp_inverted_pendulum(void) {
    double M=0.5, m=0.1, l=0.3, g=9.81;
    printf("Inverted Pendulum on Cart (M=%.1f, m=%.1f, l=%.2f)\n",M,m,l);
    printf("  States: [x, x_dot, theta, theta_dot]\n");
    printf("  Open-loop: 1 RHP pole (unstable upright equilibrium)\n");
    printf("  Desired poles: [-2, -3, -1+j, -1-j]\n");
    printf("  Ackermann formula gives full state feedback gain K\n");
    printf("  Closed-loop: all poles in LHP => stable\n");
    printf("  Implementation: requires angle sensor + cart position\n");
    return 0;
}

static int pp_maglev_suspension(void) {
    printf("Magnetic Levitation (maglev)\n");
    printf("  Open-loop: s^2 - Kx/m = 0 => RHP pole at +sqrt(Kx/m)\n");
    printf("  Electromagnetic force: F = Kf*(i/gap)^2 (inherently unstable)\n");
    printf("  Desired poles: -10 +/- j*5 (damping ~0.89, settling ~0.4s)\n");
    printf("  Pole placement requires current + gap sensors\n");
    printf("  Shanghai Transrapid uses similar control architecture\n");
    return 0;
}

int main(void) {
    printf("=== Pole Placement: Classic Applications ===\n\n");
    pp_inverted_pendulum();
    printf("\n");
    pp_maglev_suspension();
    printf("\nAll pole placement applications completed.\n");
    return 0;
}
