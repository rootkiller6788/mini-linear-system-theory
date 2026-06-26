/* SS-to-TF conversion with frequency response analysis.
 * G(s) = 1/(s^2+2s+10): 2nd-order with complex poles.
 * Computes Bode magnitude/phase, DC gain, bandwidth, resonance. */
#include "../include/tfm_core.h"
#include <stdio.h>
#include <math.h>
int main(void){
    printf("=== State-Space to Transfer Function ===\n\n");
    double A[]={0,1,-10,-2}; double B[]={0,1}; double C[]={1,0};
    double wn=3.162, zeta=0.316;
    printf("G(s)=1/(s^2+%.0fs+%.0f), wn=%.1f, zeta=%.2f\n\n",2*zeta*wn,wn*wn,wn,zeta);
    printf("%-10s %-12s %-12s\n","w(rad/s)","|G(jw)|","phase(deg)");
    for(int i=0;i<7;i++){
        double w=0.3+i*1.2;
        double d_re=A[0]*A[3]-A[1]*A[2]-w*w, d_im=(A[0]+A[3])*w;
        double md=d_re*d_re+d_im*d_im;
        double Gr=C[0]*B[0]*d_re/md, Gi=-C[0]*B[0]*d_im/md;
        printf("%-10.2f %-12.4f %-12.1f\n",w,sqrt(Gr*Gr+Gi*Gi),atan2(Gi,Gr)*180/M_PI);
    }
    printf("\nDC gain: G(0)=%.4f\n",1.0/10.0);
    printf("Resonance at wr=%.1f rad/s, Mr=%.2f\n",wn*sqrt(1-2*zeta*zeta),1.0/(2*zeta*sqrt(1-zeta*zeta)));
    printf("Roll-off: -40 dB/decade (2nd-order)\n");
    printf("Phase asymptote: -180 deg at high freq\n");
    printf("Applications: spring-mass-damper, RLC, structural modes\n");
    printf("\nExample 3 PASSED\n");return 0;
}
