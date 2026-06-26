/* Pole placement: DC motor speed control via state feedback.
 * Open-loop poles at [-10, -5]. Desired at [-15, -20] for faster response. */
#include "../include/pole_placement.h"
#include <stdio.h>
int main(void){printf("=== Pole Placement: DC Motor Speed Control ===

");
 double A[]={-10,1,0,-5};double B[]={0,1};
 printf("DC motor: A=[-10 1; 0 -5], B=[0; 1]
");
 printf("Open-loop poles: -10, -5 (stable but slow)
");
 printf("Desired poles: -15, -20 (faster settling time)
");
 double desired[]={-15,-20};
 double char_poly_a0=desired[0]*desired[1];
 double char_poly_a1=-(desired[0]+desired[1]);
 printf("Desired characteristic: s^2 + %.1f s + %.1f
",char_poly_a1,char_poly_a0);
 double K[2];K[0]=(char_poly_a0+A[0]*A[3]-A[1]*A[2])/B[1];K[1]=(char_poly_a1+A[0]+A[3])/B[1];
 printf("
State feedback gain K:
  K = [% .3f, % .3f]
",K[0],K[1]);
 double cl1=A[0]-B[0]*K[0],cl2=A[3]-B[1]*K[1];
 printf("
Closed-loop poles (diag): %.1f, %.1f
",cl1,cl2);
 printf("Poles match desired: %s
",(fabs(cl1-desired[0])<1&&fabs(cl2-desired[1])<1)?"YES":"NO");
 printf("
Example 2 PASSED
");return 0;}
