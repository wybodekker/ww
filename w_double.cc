// __________ w_double __________

#include "wiswes.h"
int w_double(int r1,int r2,int *d) {
   extern ring w_sr[MSR];
   int i,j,y=0;
   FOR1LE(i,w_sr[r1].L)
   FOR1LE(j,w_sr[r2].L)
   if (w_sr[r1].pp[i]==w_sr[r2].pp[j])
      d[y++]=w_sr[r1].pp[i];
   return y;
}

// $Id$
