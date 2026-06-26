#ifndef SSM_INTERCONNECTION_H
#define SSM_INTERCONNECTION_H
#include "ssm_core.h"

typedef struct { SSM_Model* sys; bool valid; int n_states; int n_inputs; int n_outputs; } SSM_InterconnectResult;

SSM_Model* ssm_series(const SSM_Model* g1, const SSM_Model* g2);
SSM_Model* ssm_parallel(const SSM_Model* g1, const SSM_Model* g2);
SSM_Model* ssm_feedback(const SSM_Model* g, const SSM_Model* h, bool negative);
SSM_Model* ssm_cascade(int n, SSM_Model** systems);
double ssm_margin(const SSM_Model* sys);
SSM_Matrix* ssm_transfer_function_eval(const SSM_Model* sys, double s);
int ssm_minimal_realization_order(const SSM_Model* sys);
SSM_Model* ssm_augment_states(const SSM_Model* s1, const SSM_Model* s2);
SSM_Matrix* ssm_kronecker_product(const SSM_Matrix* A, const SSM_Matrix* B);
bool ssm_is_interconnection_stable(const SSM_Model* sys);
#endif
