// Prints EPA SWMM 5.2.4's own cross-section geometry (src/solver/xsect.c) for Inundate's
// shape tests (crates/inundate-geom/tests/swmm_shapes.rs).
//
// Build against the EPA SWMM 5.2.4 source (public domain), for example:
//   S=/path/to/Stormwater-Management-Model/src/solver
//   gcc -O2 -I$S -I$S/include -o swmm_xsect scripts/swmm_xsect_reference.c $S/*.c -lm
// Usage: swmm_xsect TYPE G1 G2 G3 G4 N
// prints yFull, aFull, rFull, wMax, then rows y,A,R,W at N+1 equally spaced depths from 0 to
// full (ft and ft², with the unit conversion factor 1, so the numbers are the file's own).
// TYPE is EPA SWMM's XsectType code (enums.h).
#include <stdio.h>
#include <stdlib.h>
#include "headers.h"

int main(int argc, char** argv)
{
    TXsect x;
    double p[4];
    int type, n, i;
    if (argc != 7) { fprintf(stderr, "usage: swmm_xsect TYPE G1 G2 G3 G4 N\n"); return 2; }
    type = atoi(argv[1]);
    n = atoi(argv[6]);
    for (i = 0; i < 4; i++) p[i] = atof(argv[2 + i]);
    if (!xsect_setParams(&x, type, p, 1.0)) { fprintf(stderr, "invalid section\n"); return 1; }
    printf("%.17g,%.17g,%.17g,%.17g\n", x.yFull, x.aFull, x.rFull, x.wMax);
    for (i = 0; i <= n; i++)
    {
        double y = x.yFull * i / n;
        printf("%.17g,%.17g,%.17g,%.17g\n", y, xsect_getAofY(&x, y), xsect_getRofY(&x, y),
               xsect_getWofY(&x, y));
    }
    return 0;
}
