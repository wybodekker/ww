// __________ w_insert __________

#include "wiswes.h"
int w_insert(int plaats,int atoom,int nieuw,int binding,int ap) {
   extern Node w_node[MXnnode];
   extern int	debug;
   int i;
   if (debug) fprintf(stderr,"Call: w_insert\n");
   if (ap<0)
      return -1; // once error detected stay on it
   if (plaats>w_node[atoom].nc)
      plaats=w_node[atoom].nc+1;
   else
      for (i=w_node[atoom].nc+1; i>plaats; i--) {
         w_node[atoom].to[i]=w_node[atoom].to[i-1];
         w_node[atoom].order[i]=w_node[atoom].order[i-1];
      }
   if (++ap>MAXnnode) {
      w_seterror("Too many nodes in structure");
      return -1;
   }
   w_node[atoom].nc++;
   w_node[atoom].to[plaats]=ap;
   w_node[atoom].order[plaats]=binding;
   w_node[ap].z=nieuw;
   w_node[ap].nc=0;
   w_node[ap].to[0]=atoom;
   w_node[ap].order[0]=binding;
   return ap;
}

// $Id$
