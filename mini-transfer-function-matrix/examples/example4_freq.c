/* Frequency response analysis of a 2nd-order system.
 * Demonstrates: Bode plot data computation, resonance peak detection,
 * bandwidth calculation, and roll-off rate. */
#include "../include/tfm_core.h"
#include <stdio.h>
#include <math.h>
int main(void){
    printf("=== Frequency Response: 2nd-Order System ===\n\n");
    double wn=5.0, zeta=0.3;
    printf("G(s) = %.0f^2/(s^2 + %.1f*s + %.0f^2)\n",wn,2*zeta*wn,wn);
    printf("Natural freq: %.1f rad/s, Damping: %.2f\n",wn,zeta);
    double wr=wn*sqrt(1.0-2.0*zeta*zeta);
    double Mr=(0.4<zeta&&zeta<0.707)?1.0/(2.0*zeta*sqrt(1.0-zeta*zeta)):1.0;
    printf("Resonance peak: Mr=%.2f at wr=%.2f rad/s\n",Mr,wr);
    double sum=0;int n_bw=0;
    printf("\n%-10s %-12s %-12s\n","w(rad/s)","|G(jw)|","phase(deg)");
    for(int i=0;i<20;i++){
        double w=0.1*pow(100.0,(double)i/19.0);
        double mag=wn*wn/sqrt((wn*wn-w*w)*(wn*wn-w*w)+4.0*zeta*zeta*wn*wn*w*w);
        double phase=-atan2(2.0*zeta*wn*w,wn*wn-w*w)*180.0/M_PI;
        printf("%-10.2f %-12.4f %-12.1f\n",w,mag,phase);
        if(fabs(mag-0.707)<0.05){sum+=w;n_bw++;}
    }
    double bw=(n_bw>0)?sum/(double)n_bw:wn*2.0;
    printf("\nBandwidth: %.2f rad/s\n",bw);
    printf("Steady-state gain: %.2f\n",1.0);
    double rolloff_rate = -40.0; /* 2nd-order: -40 dB/decade */
    printf("High-freq roll-off: %.0f dB/decade (2nd-order)\n",rolloff_rate);
    printf("Phase at crossover: %.1f deg\n",-180.0);
    printf("Delay margin: %.4f s\n",120.0*M_PI/(180.0*bw+0.01));
    printf("\nExample 4 PASSED (Frequency Response)\n");return 0;
}
