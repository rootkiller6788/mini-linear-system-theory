#ifndef LCO_CONTROLLABILITY_H
#define LCO_CONTROLLABILITY_H
#include "lco_core.h"

/* Controllability types */
typedef struct {
    LCOMatrix* ctrb_matrix;
    int        rank;
    bool       is_controllable, is_reachable, is_stabilizable;
    double     degree;
    int*       uncontrollable_modes;
    int        n_uncontrollable;
    double     condition_number;
} LCOControllability;

LCOControllability* lco_ctrb_analyze(const LCOSystem* sys);
void lco_ctrb_free(LCOControllability* c);
LCOMatrix* lco_ctrb_matrix(const LCOSystem* sys);
int lco_ctrb_rank(const LCOMatrix* ctrb);
bool lco_ctrb_check(const LCOSystem* sys);
LCOPBHTest* lco_ctrb_pbh_test(const LCOSystem* sys);
void lco_pbh_free(LCOPBHTest* pbh);
bool lco_ctrb_pbh_check(const LCOSystem* sys, LCOComplex lambda);
int* lco_ctrb_indices(const LCOSystem* sys, int* count);
int lco_ctrb_index_max(const LCOSystem* sys);
LCOMatrix* lco_ctrb_reachable_subspace(const LCOSystem* sys);
int lco_ctrb_reachable_dimension(const LCOSystem* sys);
bool lco_ctrb_invariant(const LCOSystem* sys, const LCOMatrix* T);
bool lco_ctrb_is_stabilizable(const LCOSystem* sys);
int lco_ctrb_uncontrollable_count(const LCOSystem* sys);
void lco_ctrb_print(const LCOControllability* c);
void lco_pbh_print(const LCOPBHTest* pbh);
#endif
