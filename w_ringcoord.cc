// __________ calculate ring coordinates __________
// see declaration of node for meaning of its .unc_charge member

#include "wiswes.h"
#include <math.h>
void w_ringcoord(tring *tr,int nr) {
   extern Node w_node[MXnnode];
   extern float w_rc;
   extern float w_zijde;
   extern int	debug;
   int i,s,t,L;
   float mx=0.0,my=0.0,hoek,dist,e,f;
   if (debug) fprintf(stderr,"Call: w_ringcoord\n");
   if (tr[nr].type==SPIRO)
      w_rc+=M_PI/4;
   s=tr[nr].pp[0];
   L=tr[nr].L;
   t=tr[nr].pp[L];
   hoek=2*M_PI/(L+1);
   switch(tr[nr].type) {
      case SINGLE:
      case SPIRO:
         w_rc=w_rc+(hoek*(L+1) /6);
         FOR1LE(i,L) {
            t=tr[nr].pp[i];
            s=tr[nr].pp[i-1];
            w_node[t].x=w_node[s].x+cos(w_rc) *w_zijde;
            w_node[t].y=w_node[s].y+sin(w_rc) *w_zijde;
            w_node[t].unc_charge=1;
            w_rc-=hoek;
         }
         break;
      case SYSTEM:
      case BRIDGE:
         s=tr[nr].pp[0];
         t=tr[nr].pp[tr[nr].L];
         mx=tr[tr[nr].con].x;
         my=tr[tr[nr].con].y;
         w_rc=atan2(w_node[s].y-w_node[t].y,w_node[s].x-w_node[t].x);
         dist=hypot(w_node[s].y-w_node[t].y,w_node[s].x-w_node[t].x);
         e=hypot(w_node[s].x+cos(w_rc+hoek)*dist-mx,w_node[s].y+sin(w_rc+hoek)*dist-my);
         f=hypot(w_node[s].x+cos(w_rc-hoek)*dist-mx,w_node[s].y+sin(w_rc-hoek)*dist-my);
         if (e>f)
            hoek*=-1;
         w_rc-=hoek;
         if (tr[nr].type==BRIDGE) {
            dist/=-L;
            w_rc+=hoek;
         }
         FOR1LE(i,L) {
            t=tr[nr].pp[i];
            s=tr[nr].pp[i-1];
            if (!w_node[t].unc_charge) {
               w_node[t].x=w_node[s].x+cos(w_rc) *dist;
               w_node[t].y=w_node[s].y+sin(w_rc) *dist;
               w_node[t].unc_charge=1;
            }
            if (tr[nr].type==SYSTEM)
               w_rc -=hoek;
         }
   }
   mx=0;
   my=0;
   FOR0LE(i,L) {
      t=tr[nr].pp[i];
      mx+=w_node[t].x;
      my+=w_node[t].y;
      w_node[t].angle=0;
   }
   tr[nr].x=mx/(L+1);
   tr[nr].y=my/(L+1);
   // bereken midden cirkel
}

// $Id$
