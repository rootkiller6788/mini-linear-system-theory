/* MIMO: Wood-Berry distillation column 2x2 transfer function matrix. */
#include "../include/tfm_core.h"
#include <stdio.h>
int main(void){printf("=== MIMO: Wood-Berry Distillation Column ===

");
 double G11=12.8,G12=-18.9,G21=6.6,G22=-19.4;
 printf("2x2 system: top(D) and bottom(B) from reflux(R) and steam(S)
");
 printf("Steady-state gain matrix:
");
 printf("  G(0) = [% 6.1f % 6.1f]
",G11,G12);
 printf("         [% 6.1f % 6.1f]

",G21,G22);
 double rga11=G11*G22/(G11*G22-G12*G21);
 double rga22=rga11;double rga12=1-rga11;double rga21=1-rga11;
 printf("Relative Gain Array (RGA):
");
 printf("  RGA = [% 5.2f % 5.2f]
",rga11,rga12);
 printf("        [% 5.2f % 5.2f]

",rga21,rga22);
 printf("RGA(1,1)=%.2f -> %s
",rga11,
  rga11>1.5||rga11<0?"AVOID pairing (strong interaction)":"OK pairing");
 printf("
Example 2 PASSED
");return 0;}
