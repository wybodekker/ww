// __________ w_calc_coords __________
// see declaration of node for meaning of its .nsurr and .unc_charge member

#include <math.h>
#include "wiswes.h"
void w_calc_coords(int ap) {
   extern tring w_TR[MXTR];
   extern Node w_node[MXnnode];
   extern int w_nplotring;
   extern int	debug;
   extern float w_rc;
   extern float w_zijde;
   int i,j,t,k;
   // static int draai=-(int)(M_PI/3);
   float hoek,corr;
   if (debug) fprintf(stderr,"Call: w_calc_coords\n");
   w_rc=M_PI/2;
   w_zijde=BONDLEN;

   // initialisatie variabelen
   FOR0LE(i,ap) w_node[i].angle=w_node[i].x=w_node[i].y=w_node[i].unc_charge=w_node[i].turn=0;

   // punten invullen
   for (i=w_nplotring; i>0; i--)
      FOR0LE(j,w_TR[i].L) w_node[w_TR[i].pp[j]].nsurr=w_TR[i].sys;

   // bereken buiten connecties
   // 19940911 : verwijderd
   FOR1LE(i,ap) {
      if (w_node[i].nsurr>1000) {
         FOR0LE(j,w_node[i].nc) {
            if (w_node[w_node[i].to[j]].nsurr!=w_node[i].nsurr)
               w_node[i].turn++;
         }
      }
   }


   // calculate coordinates
   w_node[1].unc_charge=1;
   w_node[1].x=w_node[1].y=0;
   w_node[1].angle=w_rc;
   if (w_node[1].nsurr)
      w_bigrings(w_TR,w_node[1].nsurr);

   FOR1LE(i,ap) {
      hoek=(2*M_PI/(w_node[i].nc+1));
      k=0;
      corr=(w_node[i].nsurr>0) ? hoek-M_PI : 0;

      // replacing : 0;   by  : (draai=-draai); causes
      // zigzagging CH-chains, but ODCB gets distorted

      if (w_node[i].turn>1 && w_node[i].nsurr>0)
         corr+=M_PI/4;
      FOR0LE(j,w_node[i].nc) if (!w_node[w_node[i].to[j]].unc_charge) {
         t=w_node[i].to[j];
         k++;
         if (w_node[i].nsurr<0 && k==2)
            w_node[i].angle+=M_PI/2;
         w_zijde=(w_node[i].z==H_ATOM || w_node[t].z==H_ATOM) ? BONDLEN/WF : BONDLEN;
         w_rc=w_node[i].angle+(k*hoek)+M_PI-corr;
         w_node[t].x=w_node[i].x+w_zijde*cos(w_rc);
         w_node[t].y=w_node[i].y+w_zijde*sin(w_rc);
         if (w_node[t].nsurr)
            w_bigrings(w_TR,w_node[t].nsurr);
         w_node[t].angle=w_rc;
         w_node[t].unc_charge=1;
      }
   }
}

// $Id$
