// __________ swap subrings __________

#include "wiswes.h"
void w_swapsubring(int A,int B) {
   extern ring w_sr[MSR];
   extern int	debug;
   if (debug) fprintf(stderr,"Call: w_swapsubring\n");
   ring temp;
   temp=w_sr[A];
   w_sr[A]=w_sr[B];
   w_sr[B]=temp;
}

// $Id$
