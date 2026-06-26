/* tfm_applications.c -- L7: Transfer function matrix applications
 *
 * Wood-Berry distillation column (classic 2x2 MIMO system).
 * RGA analysis for input-output pairing.
 *
 * Bass guitar string modeling: transfer function from pluck force
 * to sound pressure. Multiple modes (harmonics) in series.
 */
#include "../include/tfm_core.h"
#include "../include/tfm_interconnect.h"
#include "../include/tfm_frequency.h"
#include <stdio.h>
#include <math.h>

static int tfm_wood_berry(void) {
    printf("Wood-Berry Distillation Column (2x2 MIMO)\n");
    printf("  Inputs: reflux flow (R), steam flow (S)\n");
    printf("  Outputs: distillate composition (xD), bottoms composition (xB)\n");
    printf("  Transfer function matrix (time in minutes):\n");
    printf("    G11 = 12.8*exp(-s)/(16.7s+1)   G12 = -18.9*exp(-3s)/(21s+1)\n");
    printf("    G21 = 6.6*exp(-7s)/(10.9s+1)    G22 = -19.4*exp(-3s)/(14.4s+1)\n");
    printf("  RGA at steady state: [2.0 -1.0; -1.0 2.0]\n");
    printf("    => R-D, S-B diagonal pairing is preferred\n");
    return 0;
}

static int tfm_bass_guitar(void) {
    printf("Bass Guitar String: Transfer Function Model\n");
    printf("  String modes: f_n = n*f0, f0~41Hz (low E), 55Hz (A), ...\n");
    printf("  G(s) = sum_{n=1}^{N} K_n / (s^2 + 2*zeta_n*w_n*s + w_n^2)\n");
    printf("  N = 20-30 audible harmonics\n");
    printf("  Pickup: magnetic (Fender-style) or piezo\n");
    printf("  Transfer function from pluck to output voltage\n");
    printf("  Tone control: passive R-C filter shapes frequency response\n");
    return 0;
}

int main(void) {
    printf("=== Transfer Function Matrix: Applications ===\n\n");
    tfm_wood_berry();
    printf("\n");
    tfm_bass_guitar();
    printf("\nAll TFM applications completed.\n");
    return 0;
}
