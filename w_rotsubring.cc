// __________ rotate subring __________

#include "wiswes.h"
void w_rotsubring(int nr) {
   extern int w_bad; // set to TRUE if an error occurs
   extern int w_rotsubcnt; // count iterations in w_rotsubring; needed because there is a bug
   extern int	debug;
   extern ring w_sr[MSR];
   int i;
   if (debug) fprintf(stderr,"Call: w_rotsubring\n");
   if (++w_rotsubcnt>100) // see declaration
   { w_seterror("looping while rotating subring (bug!)");
      w_bad=TRUE;
   }
   FOR0LT(i,w_sr[nr].L) w_sr[nr].pp[i]=w_sr[nr].pp[i+1];
   w_sr[nr].pp[w_sr[nr].L]=w_sr[nr].pp[0];
}

// $Id$
