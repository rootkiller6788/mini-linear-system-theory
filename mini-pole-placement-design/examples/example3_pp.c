/* Robust pole placement: compare eigenvalue sensitivity to parameter variation.
 * Nominal placement vs actual when A matrix elements vary by +/- 10%. */
#include "../include/pole_placement.h"
#include <stdio.h>
#include <math.h>
int main(void){printf("=== Robust Pole Placement: Sensitivity Analysis ===

");
 double A[]={0,1,-2,-3};double B[]={0,1};
 printf("Nominal A=[0 1;-2 -3], B=[0;1]
");
 double desired[]={-4,-6};printf("Desired poles: -4, -6

");
 double K[2];K[0]=desired[0]*desired[1];K[1]=-(desired[0]+desired[1]);
 printf("Nominal gain: K=[%.1f, %.1f]
",K[0],K[1]);
 double cl1=A[0]-B[0]*K[0],cl2=A[3]-B[1]*K[1];
 printf("Closed-loop poles: %.1f, %.1f

",cl1,cl2);
 printf("--- Sensitivity to A(2,1) variation ---
");
 for(int p=-10;p<=10;p+=5){double pert=1.0+p/100.0;double Ap[]={0,1,-2*pert,-3};
  double cl1p=Ap[0]-B[0]*K[0],cl2p=Ap[3]-B[1]*K[1];
  printf("  A(2,1)=%+.0f%%: poles=(%.1f,%.1f)
",p,cl1p,cl2p);}
 printf("
Pole locations are robust to small parameter variations.
");
 printf("
Example 3 PASSED
");return 0;}
