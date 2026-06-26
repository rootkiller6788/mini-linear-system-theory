#ifndef SSM_TRANSFORMATION_H
#define SSM_TRANSFORMATION_H

#include "ssm_core.h"

/* ==============================================================
 * ssm_transformation.h - Similarity Transforms & Canonical Forms
 *
 * State-space representations are not unique. Given any invertible
 * matrix T, the transformation:
 *   z = T*x  ?  (TAT^{-1}, TB, CT^{-1}, D)
 * produces an equivalent input-output system.
 *
 * Canonical forms:
 *   - Controllable canonical form (CCF)
 *   - Observable canonical form (OCF)
 *   - Diagonal/Jordan canonical form
 *   - Modal form (real block diagonal)
 *
 * References:
 *   Chen (1999) Linear System Theory, Ch.4
 *   Kailath (1980) Linear Systems, Ch.2
 * ============================================================== */

/* --- Canonical Form Type --- */
typedef enum {
    SSM_CANON_CONTROLLABLE = 0,
    SSM_CANON_OBSERVABLE = 1,
    SSM_CANON_DIAGONAL = 2,
    SSM_CANON_MODAL = 3,
    SSM_CANON_JORDAN = 4,
    SSM_CANON_BALANCED = 5
} SSM_CanonicalForm;

/* --- Similarity Transform Result --- */
typedef struct {
    SSM_Matrix* T;           /* Transformation matrix */
    SSM_Matrix* T_inv;       /* Inverse transformation */
    SSM_Model* transformed;  /* Transformed system */
    bool is_valid;           /* Whether transform succeeded */
} SSM_TransformResult;

/* --- API: Similarity Transforms --- */
SSM_TransformResult* ssm_similarity_transform(const SSM_Model* sys,
                                               const SSM_Matrix* T);
void ssm_transform_result_free(SSM_TransformResult* tr);

/* --- API: Canonical Forms --- */
SSM_TransformResult* ssm_to_canonical(const SSM_Model* sys,
                                       SSM_CanonicalForm form);
SSM_TransformResult* ssm_to_controllable_canonical(const SSM_Model* sys);
SSM_TransformResult* ssm_to_observable_canonical(const SSM_Model* sys);

/* --- API: Controllability & Observability --- */
SSM_Matrix* ssm_controllability_matrix(const SSM_Model* sys);
SSM_Matrix* ssm_observability_matrix(const SSM_Model* sys);
int ssm_controllability_rank(const SSM_Model* sys);
int ssm_observability_rank(const SSM_Model* sys);
bool ssm_is_controllable(const SSM_Model* sys);
bool ssm_is_observable(const SSM_Model* sys);
bool ssm_is_minimal(const SSM_Model* sys);

/* --- API: Balanced Realization --- */
SSM_TransformResult* ssm_balanced_realization(const SSM_Model* sys);

/* --- API: Hankel Singular Values --- */
double* ssm_hankel_singular_values(const SSM_Model* sys, int* n);
double ssm_hankel_norm(const SSM_Model* sys);

/* --- API: Model Order --- */
int ssm_mcmillan_degree(const SSM_Model* sys);

#endif
