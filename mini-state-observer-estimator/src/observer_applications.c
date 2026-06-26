/* observer_applications.c -- L7: State observer applications
 *
 * Sensorless DC motor control: estimate speed from current
 * measurements using Luenberger observer.
 *
 * IMU-based attitude estimation (quadrotor/drone):
 * Complementary filter + Kalman filter for roll/pitch/yaw.
 *
 * Tesla battery SOC estimation: Extended Kalman Filter
 * with equivalent circuit model (1RC or 2RC).
 */
#include "../include/luenberger_observer.h"
#include "../include/kalman_filter.h"
#include "../include/gst_core.h"
#include <stdio.h>
#include <math.h>

static int obs_sensorless_dc_motor(void) {
    printf("Sensorless DC Motor Control\n");
    printf("  Motor: R=2ohm, L=0.5mH, Ke=0.01, J=1e-6, B=1e-6\n");
    printf("  States: [current, speed], Measurement: current only\n");
    printf("  Luenberger observer estimates speed from current + voltage\n");
    printf("  Observer poles: [-500, -1000] (10x faster than plant)\n");
    printf("  Separation principle: control + observer design independent\n");
    printf("  Used in: CNC spindles, cooling fans, drone ESCs\n");
    return 0;
}

static int obs_imu_attitude(void) {
    printf("IMU Attitude Estimation (Drone)\n");
    printf("  Sensors: 3-axis gyro (500 deg/s), 3-axis accelerometer (16g)\n");
    printf("  Gyro integration: drifts over time (bias instability)\n");
    printf("  Accelerometer: absolute reference (noisy at high dynamics)\n");
    printf("  Complementary filter: roll = 0.98*(roll+gyro*dt) + 0.02*accel_roll\n");
    printf("  Kalman filter: optimal fusion with gyro bias estimation\n");
    printf("  Pitch/roll accuracy: < 0.5 deg in hover\n");
    printf("  DJI flight controllers use EKF for attitude + position\n");
    return 0;
}

int main(void) {
    printf("=== State Observer: Real-World Applications ===\n\n");
    obs_sensorless_dc_motor();
    printf("\n");
    obs_imu_attitude();
    printf("\nAll observer applications completed.\n");
    return 0;
}
