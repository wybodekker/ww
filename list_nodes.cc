// list nodes, but only if debug
#include "wiswes.h"

void list_nodes(char *message) {
   extern int w_nnode,debug;
   extern Node w_node[MXnnode];
   int i,j;
   if (!debug)
      return;
   fprintf(stderr,"%s\n",message);
   fprintf(stderr, " i  z nh +- free nc nsurr   sym unc  to             order          brug\n");
   FOR1LE(i,w_nnode) {
      fprintf(stderr,"%2d %2d %2d %2d %4d %2d %5d %6s %2d",
              i,w_node[i].z,w_node[i].nh,w_node[i].charge,
              w_node[i].free,w_node[i].nc,w_node[i].nsurr,
              w_node[i].sym,w_node[i].unc_charge);
      FOR0LE(j,w_node[i].nc) fprintf(stderr,"%3d",w_node[i].to[j]);
      FOR0LE(j,3-w_node[i].nc) fprintf(stderr,"   ");
      FOR0LE(j,w_node[i].nc) fprintf(stderr,"%3d",w_node[i].order[j]);
      FOR0LE(j,3-w_node[i].nc) fprintf(stderr,"   ");
      FOR0LE(j,w_node[i].nc) fprintf(stderr,"%3d",w_node[i].brug[j]);
      fprintf(stderr,"\n");
   }
   fprintf(stderr,"\n");
}
