// decode wln
#include	"wiswes.h"
#include	<string.h>
#include	<ctype.h>

Node	*W_Nde,*W_Max,*W_Tgt,*W_Lst;
Node	W_Emp={0,0,0,0,{0,0,0,0,0},{0,0,0,0,0},{0,0,0,0,0},0,30,1,0,0,0,0,0};
char	*W_curr;       	// current character of the WLN string
char	*w_error;	// will point to the error message if an error occurs
char	w_wln[MSTR];
char	*w_wlnid;
char	*w_comment;	// comments behind wln
char    *comment;
char    *name;
float	w_rc,w_zijde;
float	W_xmax;
int	W_bo;
int	W_initial;	// true for the first wln-character of the code or an addend
int	W_size;         // current number of available nodes
int	w_AG;
int	w_AO;
int	w_AV;
int	w_A[MRE];
int	w_B[MXRINGSIZE+2];
int	w_D[MRE];
int	w_EL[AVMAX];
int	w_E[MRE];
int	w_F[MRE];
int	w_GT[AGMAX];
int	w_H1[MRE];
int	w_H[MRE];
int	w_K[MRE];
int	w_L[MRE];
int	w_OF[AOMAX];
int	w_Pu[MRE];
int	w_Q[MRE];
int	w_R[MRE];
int	w_T[MRE];
int	w_V[MRE];
int	w_W[5];
int	w_bad;		// set to TRUE if an error occurs
int	w_nnode;
int	w_nplotring=0;
int	w_nsubring;
int	w_rotsubcnt; 	// count iterations in w_rotsubring; needed because there is a bug
Node	w_Emp={0,0,0,0,{0,0,0,0,0},{0,0,0,0,0},{0,0,0,0,0},0,0,'+','?',0,0,0,0};
Node	w_node[MXnnode];
ring	w_sr[MSR];
tring	w_TR[MXTR]; 	// plotringen
tring	w_empty_ring;
atlist	ATOM[]={
#include "elements.h"
              };

Results decode_wln(char *wid,char *ww) {
   extern int	debug;
   Results r={wid,ww,NULL,NULL,0,NULL};
   Node *N;
   char *p;
   int hasrings=0;
   if (debug) fprintf(stderr,"Call: decode_wln\n");
   if (strlen(ww)>MSTR) {
      r.error="Wln too long; adopt program";
      return(r);
   }
   // the following  should not be needed...
   for (int i=0; i<MSTR-1; i++)
      w_wln[i] = 0;
   // (but try to feed this to ww:
   // 1 T D3 B5J
   // 2 1VO
   // This goes wrong in W_dec_noring because W_curr can pass end of string

   strcpy(w_wln,ww); 				// make a copy: will be altered
   p=w_wln;
   while (*p) {
      *p=toupper(*p);	// make upper case
      p++;
   }
   w_wlnid=wid;
   w_error="";
   W_initial=1;

   switch(*w_wln) {
      case 'D':
      case 'L':
      case 'T':
         hasrings=1;
         break;
      case '/':
         w_seterror("skipping polymer wln");
         r.error=w_error;
         return(r);
      case ' ':
         w_seterror("skipping inorganic wln");
         r.error=w_error;
         return(r);
      case '.':
         w_seterror("skipping inorganic wln");
         r.error=w_error;
         return(r);
      case '&':
         w_seterror("wln starts with &; comment only?");
         r.error=w_error;
         return(r);
   }

   // if not starting with a ring, look for benzene rings that are followed by
   // locants or an &:
   if (!hasrings) {
      p=w_wln;
      while (*p) {
         if ( (*p=='R' && (*(p+1)==' ' || *(p+1)=='&'))     // R_ or R&
            ) {
            hasrings=1;
            break;
         }
         if (*p==' ' && *(p+1)=='&' && (*(p+2)=='T' || *(p+2)=='L') // _&T or _&L
            ) {
            w_seterror("skipping wln with ring in addend");
            r.error=w_error;
            return(r);
         }
         p++;
      }
   }
   r.error=hasrings ? w_dec_ring() : W_dec_noring();
   if (hasrings) {
      int i,j,k;
      for (i=1;i<=w_nnode;i++) {
         // correction of an error, should not be needed :
//         k=w_node[i].nc;
//         while (!w_node[i].to[k])
//            k--;
//         w_node[i].nc=++k;
         // find the element symbol:
         w_node[i].sym=ATOM[w_node[i].z].sym;
         // ring-part counts atoms from 1, so subtract 1:
         FOR0LT(j,k) {
            w_node[i].to[j]--;
            if (w_node[i].order[j]==AROM)
               w_node[i].order[j]=30+w_node[i].brug[j];
         }
      }
   } else {
      for (N=W_Nde;N<=W_Lst;N++)
         N->sym=ATOM[N->z].sym;
   }
   r.comment=w_comment;
   r.n=w_nnode;
   r.nodes=hasrings ? w_node+1 : W_Nde;
   r.wln=w_wln;
   return(r);
}
// $Id$
