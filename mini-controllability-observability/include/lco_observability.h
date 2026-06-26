#ifndef LCO_OBSERVABILITY_H
#define LCO_OBSERVABILITY_H
#include "lco_core.h"
#include "lco_controllability.h"

typedef struct {
    LCOMatrix* obsv_matrix;
    int        rank;
    bool       is_observable, is_detectable;
    double     degree;
    int*       unobservable_modes;
    int        n_unobservable;
    double     condition_number;
} LCOObservability;

LCOObservability* lco_obsv_analyze(const LCOSystem* sys);
void lco_obsv_free(LCOObservability* o);
LCOMatrix* lco_obsv_matrix(const LCOSystem* sys);
int lco_obsv_rank(const LCOMatrix* obsv);
bool lco_obsv_check(const LCOSystem* sys);
LCOPBHTest* lco_obsv_pbh_test(const LCOSystem* sys);
bool lco_obsv_pbh_check(const LCOSystem* sys, LCOComplex lambda);
int* lco_obsv_indices(const LCOSystem* sys, int* count);
LCOMatrix* lco_obsv_unobservable_subspace(const LCOSystem* sys);
bool lco_obsv_is_detectable(const LCOSystem* sys);
int lco_obsv_unobservable_count(const LCOSystem* sys);
bool lco_duality_check(const LCOSystem* sys);
void lco_obsv_print(const LCOObservability* o);
#endif
