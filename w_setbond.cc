// __________ w_setbond __________

#include "wiswes.h"
void w_setbond(int from,int to,int bond) {
   extern Node w_node[MXnnode];
   extern int	debug;
   int i;
   if (debug > 1) fprintf(stderr,"Call: w_setbond\n");
   FOR0LE(i,w_node[from].nc) {
      if (w_node[from].to[i]==to)
         w_node[from].brug[i]=bond;
      else if (bond==DOUBLE)
         w_setbond(from,w_node[from].to[i],SINGLE);
   }
   FOR0LE(i,w_node[to].nc) {
      if (w_node[to].to[i]==from)
         w_node[to].brug[i]=bond;
      else if (bond==DOUBLE)
         w_setbond(to,w_node[to].to[i],SINGLE);
   }
}

// $Id$
