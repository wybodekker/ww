// __________ add hydrogens missing at carbon __________
// see declaration of node for meaning of its .nsurr member

#include "wiswes.h"
int w_find_hydrogen(int *np) {
   extern Node w_node[MXnnode];
   int i,j,c,t,d,ap=*np;

   list_nodes("w_find_hydrogen: start");
   // start with at least 0 connections
   FOR1LE(i,ap) if (w_node[i].nc<0)
      w_node[i].nc=0;
   FOR1LE(i,ap) if (w_node[i].z==C_ATOM)
      if (!w_node[i].nsurr) {
         c=0;
         FOR0LE(j,w_node[i].nc) c+=w_node[i].order[j];
         w_node[i].nh=4-c;
      } else {
         c=t=d=0;
         FOR0LE(j,w_node[i].nc) {
            if (w_node[i].order[j]==AROM)
               c++;
            if (w_node[i].order[j]==DOUBLE)
               d++;
            if (w_node[i].order[j]==TRIPLE)
               t++;
         }
         if (w_node[i].nc==1 && d<=1 && !t) {
            w_node[i].nh++;
            w_node[i].nc++;
         }
         if (!(c+d+t) && w_node[i].nc==2)   {
            w_node[i].nh++;
            w_node[i].nc++;
         }
      }
   list_nodes("w_find_hydrogen: end");
   return ap;
}


// $Id$
