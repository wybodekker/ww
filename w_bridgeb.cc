// __________ w_bridgeb __________

#include "wiswes.h"
int w_bridgeb(int i,int j,int *AA,int ap,int tel) {
   extern int w_bad;
   extern Node w_node[MXnnode];
   extern int w_nsubring;
   extern int w_rotsubcnt;
   extern ring w_sr[MSR];
   extern int	debug;
   int brug=-1,ai,aj,s,t,u,w_Pu[MRE];
   if (debug) fprintf(stderr,"Call: w_bridgeb\n");
   FOR0LT(u,MRE) w_Pu[u]=0;
   if (brug<0 && w_sr[i].B && !w_sr[j].B)
      brug=i;
   if (brug<0 && !w_sr[i].B && w_sr[j].B)
      brug=j;
   if (brug<0 && AA[i]>AA[j])
      brug=i;
   if (brug<0 && AA[i]<AA[j])
      brug=j;
   if (brug<0 && (w_sr[i].L>w_sr[j].L))
      brug=j;
   if (brug<0 && (w_sr[i].L<w_sr[j].L))
      brug=i;
   if (brug<0) {
      ai=0;
      FOR1LE(s,w_sr[i].L) ai+=w_node[ap+w_sr[i].pp[j]].nc;
      aj=0;
      FOR1LE(s,w_sr[j].L) aj+=w_node[ap+w_sr[j].pp[j]].nc;
      if (ai>aj)
         brug=j;
      if (ai<aj)
         brug=i;
   }
   if (brug<0) {
      aj=0;

      FOR1LE(s,w_sr[j].L)
      FOR0LT(t,w_nsubring)                           // beslissen op
      if (t!=i && t!=j)
         FOR1LE(u,w_sr[t].L)                       // ketenlengte aangehangen
         if (w_sr[j].pp[s]==w_sr[t].pp[u])
            aj+=w_sr[t].L;         // ringen

      ai=0;
      FOR1LE(s,w_sr[i].L)
      FOR0LT(t,w_nsubring)
      if (t!=i && t!=j)
         FOR1LE(u,w_sr[t].L)
         if (w_sr[i].pp[s]==w_sr[t].pp[u])
            ai+=w_sr[t].L;

      if (ai>aj)
         brug=j;
      if (ai<aj)
         brug=i;
   }
   if (brug<0)
      brug=j;
   s=(brug==i) ? j : i;
   FOR1LE(u,w_sr[s].L) w_Pu[w_sr[s].pp[u]]=1;
   w_rotsubcnt=0;
   w_bad=FALSE;
   while (!w_bad && !(w_Pu[w_sr[brug].pp[1]] && !w_Pu[w_sr[brug].pp[2]]))
      w_rotsubring(brug);
   if (w_bad)
      return -1;
   w_sr[brug].L-=tel-2;
   w_sr[brug].B=1;
   return brug;
}

// $Id$
