// __________ make new node __________
// see declaration of node for meaning of its .nsurr member

#include "wiswes.h"
int w_mknode(int ATMNR,int target,int *bond,int mcon,int is_Y) {
   extern int w_bad;
   extern int w_nnode;
   extern int	debug;
   extern Node w_node[MXnnode];

   if (debug > 1) fprintf(stderr,"Call: w_mknode(ATMNR=%d target=%d bond=%d mcon=%d is_Y=%d)\n",
                                                 ATMNR,    target,  *bond,   mcon,   is_Y);
   if (target<0)
      return -1; // once error detected, stay on it
   if (ATMNR==1) // proton? no new node, just increment nr of H's of target
   { w_node[target].nh++;
      if (!w_node[target].nsurr) {
         w_node[target].free--;
         if (w_node[target].free<0)
            w_node[target].free=0;
      }
      while (!w_node[target].free && target)
         target--;
      return target;
   }
   w_nnode++;
   if (w_nnode>=MXnnode) {
      w_seterror("Too many nodes in structure");
      return -1;
   }
   w_node[w_nnode].z=ATMNR;
   w_node[w_nnode].free= ////is_Y?mcon-1:
                   mcon;
////   w_node[w_nnode].charge=is_Y;
   // (in the ring-decoding program part the .charge member
   // of the node is used to remember if this was a Y;
   // done so to be able to use the same node structure in both program parts)
   // 20030519 : maar weer weggehaald (met ////). Zie niet waar het bgebruikt wordt...
   if (w_nnode==1)
      w_node[w_nnode].nc=-1;
   else {
      if (*bond!=NONE) // 19941111: deze if eromheen gezet om te voorkomens
         // dat zouten ergens aan gehangen worden
      {
         w_node[w_nnode].to[0]=target;
         w_node[w_nnode].order[0]=*bond;
         w_node[target].nc++;
         if (w_node[target].nc>MXCONN) {
            w_seterror("Too many connections to atom");
            w_bad=TRUE;
         }
         w_node[target].to[w_node[target].nc]=w_nnode;
         w_node[target].order[w_node[target].nc]=*bond;
      }
      if between(*bond,SINGLE,TRIPLE) {
         w_node[w_nnode].free-=*bond;
         if (w_node[w_nnode].free<0)
            w_node[w_nnode].free=0;
         if (!w_node[target].nsurr) {
            w_node[target].free-=*bond;
            if (*bond==DOUBLE)
               if (w_node[target].charge)
                  w_node[target].free++;
            // (in the ring-decoding program part the .charge member
            // of the node is used to remember if this was a Y;
            // done so to be able to use the same node structure in both program parts)
            if (w_node[target].free<0)
               w_node[target].free=0;
         }
      }
   }
   target=w_nnode;
   while (!w_node[target].free && target)
      target--;
   *bond=1;
   return target;
}

// $Id$
