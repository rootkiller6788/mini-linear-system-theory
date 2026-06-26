/* kd_applications.c -- L7: Kalman decomposition in practice
 *
 * The Kalman canonical decomposition separates any LTI system into
 * four subsystems: controllable+observable (minimal), controllable
 * +unobservable, uncontrollable+observable, uncontrollable+unobservable.
 *
 * This decomposition is fundamental for:
 *  - Minimal realization: extract only S1 (ctrb+obsv)
 *  - Stabilizability/detectability analysis
 *  - Model reduction for control design
 */
#include "../include/kd_core.h"
#include "../include/kd_decomposition.h"
#include <stdio.h>

int main(void) {
    printf("=== Kalman Canonical Decomposition ===\n\n");
    printf("Any LTI system decomposes into 4 subsystems:\n");
    printf("  S1: controllable + observable (MINIMAL)\n");
    printf("    - This is the minimal realization\n");
    printf("    - McMillan degree = dim(S1)\n");
    printf("  S2: controllable + unobservable\n");
    printf("    - Input affects state but output cannot see it\n");
    printf("  S3: uncontrollable + observable\n");
    printf("    - Output sees the state but input cannot change it\n");
    printf("  S4: uncontrollable + unobservable\n");
    printf("    - Completely decoupled from input and output\n\n");
    printf("Applications:\n");
    printf("  - Minimal realization: keep only S1\n");
    printf("  - Stabilizability: S3 modes must be stable\n");
    printf("  - Detectability: S2 modes must be stable\n");
    printf("  - Internal stability = S2+S3+S4 modes are stable\n\n");
    printf("Kalman Decomposition Application completed.\n");
    return 0;
}
