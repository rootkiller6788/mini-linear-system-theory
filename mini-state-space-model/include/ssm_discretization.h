#ifndef SSM_DISCRETIZATION_H
#define SSM_DISCRETIZATION_H

#include "ssm_core.h"

/* ==============================================================
 * ssm_discretization.h - C2D / D2C Conversion
 *
 * Convert continuous-time state-space models to discrete-time:
 *
 * Methods:
 *   1. Zero-Order Hold (ZOH): exact for piecewise constant inputs
 *      Ad = expm(A*Ts),  Bd = integral(expm(A*s)*B, 0..Ts)
 *   2. Forward Euler: Ad = I + A*Ts, Bd = B*Ts
 *   3. Backward Euler: Ad = (I - A*Ts)^{-1}, Bd = Ad*B*Ts
 *   4. Tustin (Bilinear): s = (2/Ts)*(z-1)/(z+1)
 *   5. Matched Pole-Zero: Map poles/zeros via z = exp(s*Ts)
 *
 * References:
 *   Franklin, Powell & Workman (1998) Digital Control
 *   Astrom & Wittenmark (1997) Computer-Controlled Systems
 * ============================================================== */

/* --- Discretization Method --- */
typedef enum {
    SSM_DISC_ZOH = 0,         /* Zero-order hold (exact for step inputs) */
    SSM_DISC_FWD_EULER = 1,   /* Forward Euler (simple) */
    SSM_DISC_BWD_EULER = 2,   /* Backward Euler (implicit) */
    SSM_DISC_TUSTIN = 3,      /* Bilinear/Tustin transform */
    SSM_DISC_MATCHED = 4      /* Matched pole-zero */
} SSM_DiscMethod;

/* --- API: Discretization --- */
SSM_Model* ssm_c2d(const SSM_Model* continuous, double Ts,
                    SSM_DiscMethod method);
SSM_Model* ssm_c2d_zoh(const SSM_Model* continuous, double Ts);
SSM_Model* ssm_c2d_tustin(const SSM_Model* continuous, double Ts);

/* --- API: Continuous from Discrete --- */
SSM_Model* ssm_d2c(const SSM_Model* discrete, SSM_DiscMethod method);

/* --- API: Matrix Exponential (for ZOH) --- */
SSM_Matrix* ssm_matrix_exp(const SSM_Matrix* A, double t);
SSM_Matrix* ssm_matrix_exp_pade(const SSM_Matrix* A, double t, int order);

/* --- API: Pad? Approximation --- */
void ssm_pade_coeffs(int order, double* num, double* den);

/* --- API: Utility --- */
SSM_Matrix* ssm_matrix_inv_2x2(const SSM_Matrix* m);
SSM_Matrix* ssm_matrix_inv_3x3(const SSM_Matrix* m);
bool ssm_matrix_invertible(const SSM_Matrix* m);

#endif
