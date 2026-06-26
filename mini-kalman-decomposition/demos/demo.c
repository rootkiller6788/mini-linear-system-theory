#include <stdio.h>
#include "../include/kd_core.h"

int main(void) {
    printf("=== Kalman Decomposition Demo ===
");
    printf("System = CO + CObar + CbarO + CbarObar
");
    printf("CO:  controllable + observable
");
    printf("CObar: controllable + unobservable
");
    printf("CbarO: uncontrollable + observable
");
    printf("CbarObar: uncontrollable + unobservable
");
    return 0;
}
