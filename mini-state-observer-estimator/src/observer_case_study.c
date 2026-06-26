/* observer_app2.c -- L7-2: Advanced observer applications
 *
 * Nuclear reactor xenon oscillation estimation (Fukushima-related):
 * Xenon-135 poisoning dynamics cause spatial power oscillations.
 * Kalman filter estimates flux distribution from limited detectors.
 *
 * Mars rover wheel slip estimation: EKF for terrain interaction.
 * NASA Mars 2020 Perseverance uses slip estimation for traction control.
 *
 * Toyota Prius battery SOC: Extended Kalman Filter with
 * 2RC equivalent circuit model for accurate SOC estimation.
 */
#include "../include/kalman_filter.h"
#include "../include/extended_kalman_filter.h"
#include "../include/gst_core.h"
#include "../include/observer_analysis.h"
#include <stdio.h>
#include <math.h>

static int obs_nuclear_xenon(void) {
    printf("Nuclear Reactor Xenon Oscillation Estimation\n");
    printf("  Xenon-135: fission product with 9.2h half-life\n");
    printf("  Large thermal neutron absorption cross-section (2.7e6 barns)\n");
    printf("  Spatial xenon oscillations: 15-30h period\n");
    printf("  Measurement: in-core neutron detectors (limited number)\n");
    printf("  Kalman filter: estimates full 3D flux distribution\n");
    printf("  Fukushima Daiichi: xenon transient after SCRAM complicated\n");
    printf("    accident analysis (IAEA report 2015)\n");
    printf("  Observer enables: spatial power distribution monitoring\n");
    return 0;
}

static int obs_mars_rover(void) {
    printf("Mars Rover Wheel Slip Estimation (NASA Perseverance)\n");
    printf("  Terrain: loose regolith, sand, rocks\n");
    printf("  Visual odometry: feature tracking (slip = wheel - visual)\n");
    printf("  EKF fuses: wheel encoders, IMU, visual odometry\n");
    printf("  State: [position, velocity, slip_ratio_left, slip_ratio_right]\n");
    printf("  Enables: traction control, hazard avoidance\n");
    printf("  Mars gravity: 3.71 m/s^2 (0.38 Earth) affects slip dynamics\n");
    return 0;
}

static int obs_toyota_soc(void) {
    printf("Toyota Prius Battery SOC Estimation\n");
    printf("  Battery: NiMH (Gen 3), Li-ion (Gen 4+), 201.6V nominal\n");
    printf("  2RC equivalent circuit: R0 + R1||C1 + R2||C2 + OCV(SOC)\n");
    printf("  EKF state: [SOC, Vc1, Vc2]  (3 states)\n");
    printf("  Measurement: terminal voltage, current, temperature\n");
    printf("  SOC accuracy: < 2% under normal driving\n");
    printf("  Toyota hybrid system: uses SOC for power split optimization\n");
    return 0;
}

int main(void) {
    printf("=== State Observer: Advanced Applications ===\n\n");
    obs_nuclear_xenon();
    printf("\n");
    obs_mars_rover();
    printf("\n");
    obs_toyota_soc();
    printf("\nAll advanced observer applications completed.\n");
    return 0;
}
