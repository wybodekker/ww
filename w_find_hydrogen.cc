// __________ add hydrogens missing at carbon __________
// see declaration of node for meaning of its .nsurr member

#include "wiswes.h"
int w_find_hydrogen(int *np) {
   extern Node w_node[MXnnode];
   extern int	debug;
   int i,j,c,t,d,ap=*np;

   if (debug) fprintf(stderr,"Call: w_find_hydrogen\n");
   list_nodes("w_find_hydrogen: start");
   // start with at least 0 connections
   FOR1LE(i,ap) if (w_node[i].nc<0)
      w_node[i].nc=0;
   FOR1LE(i,ap) if (w_node[i].z==C_ATOM)
      if (!w_node[i].nsurr) {
         c=0;
         FOR0LE(j,w_node[i].nc) c+=w_node[i].order[j];
         w_node[i].nh=4-c;
         // sometimes carbons on Y get a charge that should not be there
         // example: gr dyq1uygg
         // just remove any charge - we don't expect carbonium ions for now
         w_node[i].charge = 0;
      } else {
//           int tekort = 4;
//           FOR0LE(j,w_node[i].nc) {
//               if (w_node[i].order[j]==AROM) tekort-=2;
//               if (w_node[i].order[j]==DOUBLE) tekort-=2;
//               if (w_node[i].order[j]==TRIPLE) tekort-=2;
//               if (w_node[i].order[j]==SINGLE) tekort--;
//           }
//           tekort -= w_node[i].nh;
//           w_node[i].nh += tekort;
           
         c=t=d=0;
         FOR0LE(j,w_node[i].nc) {
            if (w_node[i].order[j]==AROM)
               c++;
            if (w_node[i].order[j]==DOUBLE)
               d++;
            if (w_node[i].order[j]==TRIPLE)
               t++;
         }
         // here we recalculate nh, while it should have been correct in the first place:
         w_node[i].nh = 0;
         if (w_node[i].nc==1 && d<=1 && !t) {
            w_node[i].nh++;
//            w_node[i].nc++;
         }
//       if (!(c+d+t) && w_node[i].nc==2)   {
         if (!(c+d+t))   {
            w_node[i].nh = 3 - w_node[i].nc;
//            w_node[i].nc++;
         }
      }
   list_nodes("w_find_hydrogen: end");
   return ap;
}


// $Id$
