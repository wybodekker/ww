// __________ sort rings __________

#include "wiswes.h"
int w_sortrings(int offset) {
   extern int w_nsubring;
   extern int w_bad; // set to TRUE if an error occurs
   extern int w_rotsubcnt; // count iterations in w_rotsubring; needed because there is a bug
   extern int	debug;
   extern ring w_sr[MSR];
   int i,j,vlag,tel=0,fl=0,fl1=0,psr[MRE],nr[MSR];

   if (debug) fprintf(stderr,"Call: w_sortrings\n");
   FOR0LT(i,MRE) psr[i]=0;
   FOR0LT(i,MSR) nr[i]=0;

   // sorteren op ringlengte geeft een mooiere structuur
   FOR0LT(i,w_nsubring)
   FOR0LT(j,(w_nsubring-1))
   if (w_sr[j].L<w_sr[j+1].L)
      w_swapsubring(j,j+1);

   // sorteren op voorkomen van een brug
   FOR0LT(i,w_nsubring)
   FOR0LT(j,(w_nsubring-1))
   if (w_sr[j].B>w_sr[j+1].B)
      w_swapsubring(j,j+1);

   // zoeken naar offsetpunt
   if (offset>0) {
      vlag=1;
      FOR0LT(i,w_nsubring)
      FOR1LE(j,w_sr[i].L)
      if (w_sr[i].pp[j]==offset)
         vlag=0;
      if (vlag) {
         w_seterror("w_seterror in wln-code");
         return 1;
      }
   }
   if (offset>0) {
      i=0;
      while (!fl && i<w_nsubring) {
         FOR1LE(j,w_sr[i].L)
         if (w_sr[i].pp[j]==offset) {
            fl=i;
            break;
         }
         i++;
      }
      w_rotsubcnt=0;
      if (fl<w_nsubring)
         while (!w_bad && w_sr[fl].pp[1]!=offset)
            w_rotsubring(fl);
   } else
      fl=0;

   // sorteren op aantal begin punten
   FOR1LE(i,w_sr[fl].L) psr[w_sr[fl].pp[i]]=1;
   nr[fl]=1;
   fl=fl1=i=0;
   tel=2;
   int itest = 0;
   while (tel<=w_nsubring ) {
      if (++itest>100) {
         w_seterror("looping in w_sortrings - error in wln-code?");
         return 1;
      }
      if (i<w_nsubring && !nr[i]) {
         fl1=0;
         FOR1LE(j,w_sr[i].L) if (psr[w_sr[i].pp[j]])
            fl1++;
         if (fl1>=2) {
            nr[i]=tel++;
            w_rotsubcnt=0;
            w_bad=FALSE;
            while (!w_bad && (!psr[w_sr[i].pp[1]] || !psr[w_sr[i].pp[w_sr[i].L]]))
               w_rotsubring(i);
            if (w_bad)
               return -1;
            w_rotsubcnt=0;
            w_bad=FALSE;
            while (!w_bad && psr[w_sr[i].pp[2]] && psr[w_sr[i].pp[w_sr[i].L]])
               w_rotsubring(i);
            if (w_bad)
               return -1;
            FOR1LE(j,w_sr[i].L) psr[w_sr[i].pp[j]]=1;
            i=-1;
         }
      }
      i++;
      if (i>w_nsubring)
         i=0;
   }
   FOR0LT(i,w_nsubring)
   FOR0LT(j,w_nsubring-1)
   if (nr[j]>nr[j+1]) {
      fl=nr[j];
      nr[j]=nr[j+1];
      nr[j+1]=fl;
      w_swapsubring(j,j+1);
   }
   return 0;
}

// $Id$
