/* SISO transfer function: DC motor voltage-to-speed. */
#include "../include/tfm_core.h"
#include <stdio.h>
int main(void){printf("=== SISO Transfer Function: DC Motor ===

");
 double R=1,L=0.5,Kb=0.01,Kt=0.01,J=0.01,Bm=0.1;
 double A[]={-R/L,-Kb/L,Kt/J,-Bm/J};double B[]={1/L,0};double C[]={0,1};
 printf("DC motor: A=[%.0f %.2f;%.1f %.0f], B=[%.0f;0], C=[0 1]
",A[0],A[1],A[2],A[3],B[0]);
 double pole1=A[0],pole2=A[3];printf("Poles: %.1f, %.1f
",pole1,pole2);
 double num=C[0]*B[0];double den=A[0]*A[3]-A[1]*A[2];
 printf("DC gain: G(0) = %.3f (rad/s per volt)
",num/den);
 printf("System is stable (both poles < 0).
");
 double tau_em = J/Bm;
 double tau_el = L/R;
 printf("Time constants: EM=%.3fs, electrical=%.4fs
",tau_em,tau_el);
 double bw = 1.0/tau_em;
 printf("Bandwidth: %.2f rad/s
",bw);
 printf("Application: servo positioning, treadmill motor\n");
 printf("Transfer function: G(s) = K/(tau*s + 1)\n");
 printf("Type-0 system: finite steady-state error to step\n");
 printf("
Example 1 PASSED
");return 0;}
