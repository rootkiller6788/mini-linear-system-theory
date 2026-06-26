#ifndef KD_DECOMPOSITION_H
#define KD_DECOMPOSITION_H
#include "kd_core.h"

/* ============================================================================
 * Kalman Canonical Decomposition
 *
 * Any LTI system can be transformed via similarity transform x = Tz into:
 *
 *   z' = TAT^{-1}z + TBu
 *   y  = CT^{-1}z + Du
 *
 * where the transformed matrices have the canonical block structure:
 *
 *   A_tilde = [Aco   0   A13   0  ]      B_tilde = [Bco ]
 *             [A21  Acob A23  A24 ]               [Bcob]
 *             [0     0   Acbo  0  ]               [0    ]
 *             [0     0   A43  Acbob]               [0    ]
 *
 *   C_tilde = [Cco  0  Ccbo  0  ]
 *
 * Only the CO subsystem (Aco, Bco, Cco) contributes to the I/O transfer function.
 * ============================================================================ */

/* Kalman Decomposition API */
KalmanDecomposition* kd_decompose(KDSystem* sys);
void kd_decomp_free(KalmanDecomposition* kd);
void kd_decomp_print(KalmanDecomposition* kd);

/* Extract subsystems */
KDSystem* kd_extract_co(KalmanDecomposition* kd);

/* Compute the transformation matrix T */
KDMatrix* kd_compute_transform(KDSystem* sys);

/* Verify decomposition: check block structure */
bool kd_verify_decomposition(KalmanDecomposition* kd);
double kd_decomposition_error(KalmanDecomposition* kd);

/* Transfer function equivalence */
bool kd_tf_equivalence(KDSystem* sys1, KDSystem* sys2);
int kd_minimal_order(KDSystem* sys);

/* System properties from decomposition */
KDProperties* kd_system_properties(KDSystem* sys);
void kd_properties_free(KDProperties* kp);
void kd_properties_print(KDProperties* kp);
#endif
