// __________ w_doubles __________

#include "wiswes.h"
int w_doubles(int *A,int *F,int ap) {
   extern int w_bad;
   extern Node w_node[MXnnode];
   extern int w_nsubring;
   extern int	debug;
   int i,j,t,brug=0,fl=1,tel,b;
   int w_E[10],w_D[MSR][MSR],AA[MSR];
   if (debug) fprintf(stderr,"Call: w_doubles\n");
   FOR0LT(i,w_nsubring) AA[i]=0;
   FOR0LT(i,w_nsubring) {
      w_D[i][i]=0;
      for (j=i+1; j<w_nsubring; j++) {
         w_D[i][j]=w_D[j][i]=w_double(i,j,w_E);
         if (w_D[i][j]!=2) {
            if (w_D[i][j]>2)
               brug=1;
            AA[i]++;
            AA[j]++;
         } else
            w_D[i][j]=w_D[j][i]=0;
      }
   }
   if (!brug)
      return(0);
   else {
      brug=-1;
      FOR0LT(i,w_nsubring && brug<0)
      for (j=i+1; j<w_nsubring && brug<0; j++)
         if (w_D[i][j]>=2) {
            tel=w_double(i,j,w_E);
            b=0;
            FOR0LT(t,tel) if (A[w_E[t]])
               b++;
            if (tel-b==2) {
               fl=0;
               FOR0LT(t,tel) if (F[w_E[t]]==1)
                  fl=1;
               if (fl)
                  FOR0LT(t,tel)
                  if (F[w_E[t]]==1 && w_node[ap+t].z==x_ATOM)
                     fl=0;
               if (!fl)
                  brug=w_bridgea(i,j,A,tel,w_E);
               if (w_bad)
                  return 1;
            }
            if (brug<0)
               brug=w_bridgeb(i,j,AA,ap,tel);
            if (w_bad)
               return 1;
            break;
         }
   }
   return 1;
}

// $Id$
