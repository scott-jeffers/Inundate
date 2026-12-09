// Prints EPA SWMM 5.2.4's own critical depth, normal depth and area for a circular conduit
// (src/solver/xsect.c, xsect_getYcrit, xsect_getAofS, xsect_getYofA, xsect_getAofY; and
// link.c, link_getYnorm, which caps the flow at the conduit's largest Manning flow), for
// scripts/check_conduit_premises.py.
//
// Build against the EPA SWMM 5.2.4 source (public domain), for example:
//   S=/path/to/Stormwater-Management-Model/src/solver
//   gcc -O2 -I$S -I$S/include -o swmm_flow_depths scripts/swmm_flow_depths.c $S/*.c -lm
// Usage: swmm_flow_depths DIAMETER N SLOPE  (ft, Manning's n, ft/ft)
// reads lines "c Q" (critical depth at flow Q, cfs), "n Q" (normal depth) or "a Y" (area at
// depth Y, ft) and prints one number per line, in ft and ft².
#include <stdio.h>
#include <stdlib.h>
#include "headers.h"

int main(int argc, char** argv)
{
    TXsect x;
    double p[4] = {0.0, 0.0, 0.0, 0.0};
    double n, slope, beta, qMax, v, q;
    char c;
    if (argc != 4) { fprintf(stderr, "usage: swmm_flow_depths DIAMETER N SLOPE\n"); return 2; }
    p[0] = atof(argv[1]);
    n = atof(argv[2]);
    slope = atof(argv[3]);
    if (!xsect_setParams(&x, CIRCULAR, p, 1.0)) { fprintf(stderr, "invalid section\n"); return 1; }
    // conduit.c, conduit_validate: beta = PHI sqrt(slope) / n, qMax = beta sMax.
    beta = PHI * sqrt(slope) / n;
    qMax = beta * x.sMax;
    while (scanf(" %c %lf", &c, &v) == 2)
    {
        if (c == 'c') printf("%.17g\n", xsect_getYcrit(&x, v));
        else if (c == 'n')
        {
            q = v > qMax ? qMax : v;
            printf("%.17g\n", q <= 0.0 ? 0.0 : xsect_getYofA(&x, xsect_getAofS(&x, q / beta)));
        }
        else if (c == 'a') printf("%.17g\n", xsect_getAofY(&x, v));
        else { fprintf(stderr, "unknown request %c\n", c); return 1; }
    }
    return 0;
}
