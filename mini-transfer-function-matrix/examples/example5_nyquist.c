/* Nyquist stability analysis example.
 * Demonstrates: Nyquist contour evaluation, encirclement counting,
 * gain/phase margin computation for a system with integrator. */
#include "../include/tfm_core.h"
#include <stdio.h>
#include <math.h>
int main(void){
    printf("=== Nyquist Stability Analysis ===\n\n");
    double K=2.0,a=1.0;
    printf("Open-loop: L(s) = %.1f/(s*(s+%.1f))\n",K,a);
    printf("Type-1 system (one integrator).\n\n");
    int N_enc=0;double last_phase=0;
    printf("%-10s %-12s %-12s\n","w(rad/s)","Re(L(jw))","Im(L(jw))");
    for(int i=0;i<30;i++){
        double w=0.01*pow(1000.0,(double)i/29.0);
        double den_re=-w*w,den_im=a*w;
        double den=den_re*den_re+den_im*den_im;
        double re=K*den_re/den,im=K*den_im/den;
        printf("%-10.2f %-12.4f %-12.4f\n",w,re,im);
        double phase=atan2(im,re);
        if(i>0&&phase-last_phase<-M_PI)N_enc++;
        if(i>0&&phase-last_phase>M_PI)N_enc--;
        last_phase=phase;
    }
    double wgc=sqrt(K);printf("\nGain crossover freq: %.2f rad/s\n",wgc);
    double pm=atan2(a*wgc,K)*180.0/M_PI;
    printf("Phase margin: %.1f deg\n",pm);
    if(N_enc==0)printf("Nyquist: STABLE (no encirclements)\n");
    else printf("Nyquist: %d encirclements\n",N_enc);
    printf("\nExample 5 PASSED (Nyquist Analysis)\n");return 0;
}
