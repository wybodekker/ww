// __________ w_bridgea __________

#include "wiswes.h"
int w_bridgea(int i,int j,int *B,int tel,int *D) {
   extern int w_bad;
   extern int w_rotsubcnt;
   extern int	debug;
   extern ring w_sr[MSR];
   int a;
   if (debug) fprintf(stderr,"Call: w_bridgea\n");
   w_rotsubcnt=0;
   w_bad=FALSE;
   while (!w_bad && !B[w_sr[i].pp[1]])
      w_rotsubring(i);
   if (w_bad)
      return -1;
   w_rotsubcnt=0;
   w_bad=FALSE;
   while (!w_bad && B[w_sr[i].pp[1]])
      w_rotsubring(i);
   if (w_bad)
      return -1;
   w_sr[i].L-=tel-2;
   w_rotsubcnt=0;
   w_bad=FALSE;
   while (!w_bad && w_sr[j].pp[1]!=w_sr[i].pp[w_sr[i].L])
      w_rotsubring(j);
   if (w_bad)
      return -1;
   FOR1LE(a,(w_sr[j].L-tel)) w_sr[i].pp[1+w_sr[i].L++]=w_sr[j].pp[1+a];
   FOR0LT(a,tel) w_sr[j].pp[a+1]=D[a];
   w_sr[j].L=tel;
   w_sr[j].B=1;
   return 1;
}

// $Id$
