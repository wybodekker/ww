// __________ large rings __________
// see declaration of node for meaning of its .nsurr and .unc_charge member

#include "wiswes.h"
#include <math.h>
void w_bigrings(tring *tr,int nr) {
   extern Node w_node[MXnnode];
   extern int w_nplotring;
   extern int	debug;
   int i,j,t,ntr=0,sys[25];
   // max 25 ringen in een systeem
   float rt,x,y;
   if (debug) fprintf(stderr,"Call: w_bigrings\n");
   FOR0LT(i,25) sys[i]=0;
   w_node[1].unc_charge=0;
   FOR1LE(i,w_nplotring) if (tr[i].sys==nr)
      sys[ntr++]=i;
   FOR0LT(i,ntr) w_ringcoord(tr,sys[i]);
   FOR0LT(i,ntr)
   FOR0LE(j,tr[sys[i]].L) w_node[tr[sys[i]].pp[j]].unc_charge=0;
   FOR0LT(i,ntr)
   if (tr[sys[i]].type!=BRIDGE) { // gewone ringen
      FOR0LE(j,tr[sys[i]].L) {
         t=tr[sys[i]].pp[j];
         y=w_node[t].y-tr[sys[i]].y;
         x=w_node[t].x-tr[sys[i]].x;
         rt=atan2(y,x);
         w_node[t].angle=(w_node[t].unc_charge) ? atan2(sin(rt)+sin(w_node[t].angle),cos(rt)+cos(w_node[t].angle)) : rt;
         w_node[t].unc_charge++;
      }
   } else {
      // gebrugde ringen
      for (j=1; j<tr[sys[i]].L; j++) {
         t=tr[sys[i]].pp[j];
         y=w_node[t].y-tr[sys[i]].y;
         x=w_node[t].x-tr[sys[i]].x;
         rt=atan2(y,x);
         w_node[t].unc_charge++;
         w_node[t].nsurr *=-1;
      }
   }
   w_node[1].unc_charge=1;
}

// $Id$
