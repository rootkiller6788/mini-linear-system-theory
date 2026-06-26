#ifndef LCO_CANONICAL_H
#define LCO_CANONICAL_H
#include "lco_core.h"

/* Canonical Forms — Controllable, Observable, Jordan
 * Transform system via similarity: A' = T*A*T^{-1}, B' = T*B, C' = C*T^{-1} */

typedef struct {
    LCOMatrix* T;              /* n x n transformation matrix */
    LCOMatrix* A_ctrb;         /* Controllable canonical form of A */
    LCOMatrix* B_ctrb;         /* Controllable canonical form of B */
    LCOMatrix* C_ctrb;         /* C in controllable coordinates */
    LCOMatrix* A_obsv;         /* Observable canonical form of A */
    LCOMatrix* B_obsv;         /* B in observable coordinates */
    LCOMatrix* C_obsv;         /* Observable canonical form of C */
    bool       ctrb_valid;     /* Controllable form valid (system controllable) */
    bool       obsv_valid;     /* Observable form valid (system observable) */
} LCOSimilarity;

LCOSimilarity* lco_canonical_compute(const LCOSystem* sys);
void lco_canonical_free(LCOSimilarity* s);

/* Controllable canonical form (for SISO systems) */
LCOMatrix* lco_canonical_ctrb_form(const LCOSystem* sys);
LCOMatrix* lco_canonical_ctrb_transform(const LCOSystem* sys);

/* Observable canonical form (for SISO systems) */
LCOMatrix* lco_canonical_obsv_form(const LCOSystem* sys);
LCOMatrix* lco_canonical_obsv_transform(const LCOSystem* sys);

/* Controller canonical (phase-variable) form */
LCOMatrix* lco_canonical_controller_form(const LCOSystem* sys);

/* Observer canonical form */
LCOMatrix* lco_canonical_observer_form(const LCOSystem* sys);

/* Modal (diagonal/Jordan) form via eigendecomposition */
LCOMatrix* lco_canonical_modal_transform(const LCOSystem* sys);

/* Similarity transform application */
LCOSystem* lco_canonical_apply_transform(const LCOSystem* sys, const LCOMatrix* T);

/* Transfer function coefficients from controllable canonical */
void lco_canonical_to_transfer_function(const LCOSystem* sys,
                                         double* num, double* den, int* order);

void lco_canonical_print(const LCOSimilarity* s);
#endif
LCOMatrix* lco_canonical_luenberger_ctrb(const LCOSystem* sys);
LCOMatrix* lco_canonical_luenberger_obsv(const LCOSystem* sys);

typedef struct { LCOMatrix* J, *P; int* block_sizes; int n_blocks; } LCOJordanForm;
LCOJordanForm* lco_jordan_form(const LCOSystem* sys);
void lco_jordan_free(LCOJordanForm* jf);

double lco_modal_controllability(const LCOSystem* sys, int mode);
double lco_modal_observability(const LCOSystem* sys, int mode);
int lco_most_controllable_mode(const LCOSystem* sys);
int lco_most_observable_mode(const LCOSystem* sys);
LCOMatrix* lco_brunovsky_indices(const LCOSystem* sys, int* n);
bool lco_is_brunovsky(const LCOSystem* sys);
