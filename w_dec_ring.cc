// decode ring wln
#include "wiswes.h"
#include <string.h>
#include <ctype.h>
char *w_dec_ring() {
   extern int w_bad;
   extern Node w_node[MXnnode];
   extern Node w_Emp;
   extern tring w_TR[MXTR];
   extern tring w_empty_ring;
   extern int w_nnode;
   extern int w_nplotring;
   extern int w_AG;
   extern int w_AV;
   extern int w_AO;
   extern int	debug;
   extern char w_wln[MSTR];
   extern char *w_comment;
   extern char *w_error;

   char *pp;
   int i,j;
   if (debug) fprintf(stderr,"Call: w_dec_ring\n");
   w_bad=FALSE;
   FOR0LT(i,MXnnode) w_node[i]=w_Emp;
   FOR0LT(i,MXTR) w_TR[i]=w_empty_ring;
   w_nnode=w_nplotring=w_AG=w_AV=w_AO=0;

   // strip comment and addends

   w_comment="";
   pp=strstr(w_wln," -A&");             // "above ring" symbols
   if (!pp)
      pp=strstr(w_wln," -a&");    // "above ring" symbols
   if (!pp)
      pp=strstr(w_wln," -B&");    // "below ring" symbols
   if (!pp)
      pp=strstr(w_wln," -b&");    // "below ring" symbols
   //if (!pp) pp=strstr(w_wln," &");
   if (!pp)
      pp=strstr(w_wln," &&");
   if (pp) {
      *pp='\0';
      w_comment=pp+1;
   }

   // strip cis/trans info
   pp=strstr(w_wln," -C");
   if (pp)
      *pp='\0';
   pp=strstr(w_wln," -T");
   if (pp)
      *pp='\0';

   // some initial checks:
   switch (*w_wln) {
      case '/':
         w_seterror("skipping polymer wln");
         return w_error;
      case '&':
         w_seterror("skipping wln consisting of comment only");
         return w_error;
      case ' ':
         w_seterror("skipping empty wln");
         return w_error;
   }
   if (!strchr("0123456789CDEFGILMNOPQRSTVWZ-",*w_wln)) {
      w_seterror("wln starts with wrong character");
      return w_error;
   }

   if (w_decode())
      return w_error;
   if (w_find_hydrogen(&w_nnode)<0)
      return w_error;
   w_calc_coords(w_nnode);

   // alternate single and double bonds in aromatics:
   j=w_set_arom(1);
   if (j)
      j=w_set_arom(2);
   //  //  else
   //  FOR0LE(i,w_nnode)
   //  FOR0LE(j,w_node[i].nc) w_node[i].order[j]=w_node[i].brug[j];

   // end aromatic alternation

   return(w_error);
}
// $Id$
