// __________ w_mkringnode __________
// see declaration of node for meaning of its .nsurr member

#include "wiswes.h"
void w_mkringnode(int This,int nxt,int bind,int z,int zz,int iring) {
   extern Node w_node[MXnnode];
   extern int	debug;
   int i,fl=0;
   if (debug > 1) fprintf(stderr,"Call: w_mkringnode\n");
   FOR0LE(i,w_node[This].nc) if (w_node[This].to[i]==nxt)
      fl=1;
   if (!fl)
      FOR0LE(i,w_node[nxt].nc) if (w_node[nxt].to[i]==This)
         fl=1;
   if (!fl) {
      w_node[This].to[w_node[This].nc]=nxt;
      w_node[This].order[w_node[This].nc]=bind;
      w_node[This].nc++;
      w_node[nxt].to[w_node[nxt].nc]=This;
      w_node[nxt].order[w_node[nxt].nc]=bind;
      w_node[nxt].nc++;
      w_node[nxt].z=zz;
      w_node[This].z=z;
      if (z==m_ATOM)
         w_node[This].nh++;
      // This was apparently meant to handle spiro, but it doesn't work:
      // w_node[nxt].free=0;
      // w_node[nxt].nsurr=iring;
      i=iring; // prevents warning
   }
}

// $Id$
