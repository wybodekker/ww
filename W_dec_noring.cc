// decode non-ring wln
#include "wiswes.h"
char	*W_dec_noring() {
   extern Node	*W_Max;
   extern int	W_bo;
   extern int	W_initial;
   extern char	*W_curr;
   extern int	W_size;
   extern int	w_nnode;
   extern float	W_xmax;
   extern char	*w_comment;
   extern char	*w_error;
   extern char	w_wln[MSTR];
   extern Node	*W_Lst;
   extern Node	*W_Nde;
   extern atlist	ATOM[];
   extern int	debug;

   int i,j,k,n,nh,nsurr,c,aromatic;
   Node *N;      // loop pointer
   char *p;

   if (debug) fprintf(stderr,"Call: W_dec_noring\n");
   W_size=NODEINC;     // initial nr of available nodes; expanded only if necessary
   W_Nde=(Node *)realloc(W_Nde,W_size*sizeof(Node));
   if (!W_Nde) {
      fprintf(stderr,"Memory exhausted\n");
      exit(1);
   }
   W_Max=W_Nde+W_size;

   W_Lst=W_Nde-1;
   W_bo=0; // start with 0: adds extra H to initial CH-chain
   c=0;
   W_xmax=0;

   // isolate any comments  and similar things
   w_comment="";
   p=strstr(w_wln," -A&");           	// "above ring" symbols
   if (!p)
      p=strstr(w_wln," -a&");	// "above ring" symbols
   if (!p)
      p=strstr(w_wln," -B&");	// "below ring" symbols
   if (!p)
      p=strstr(w_wln," -b&");	// "below ring" symbols
   if (!p)
      p=strstr(w_wln," &&");
   if (p) {
      *p='\0';
      w_comment=p+1;
   }

   W_curr=w_wln;

   do {
      switch(*W_curr) {
         case 'D':
         case 'L':
         case 'T':
            w_seterror("unexpected D, L, or T");
            return(w_error);
         case '/':
            w_seterror("unexpected /");
            return(w_error);
         case 'F':                                 // -F or F-
            c=(first && last) ? MINUS : NEUTRAL;
            W_mknode( 9,W_bo,H0,VAL1+c,SUR3,c);
            break;
         case 'G':                                 // -Cl or Cl-
            c=(first && last) ? MINUS : NEUTRAL;
            W_mknode(17,W_bo,H0,VAL1+c,SUR3,c);
            break;
         case 'E':                                 // -Br or Br-
            c=(first && last) ? MINUS : NEUTRAL;
            W_mknode(35,W_bo,H0,VAL1+c,SUR3,c);
            break;
         case 'I':                                 // -I or I-
            c=(first && last) ? MINUS : NEUTRAL;
            W_mknode(53,W_bo,H0,VAL1+c,SUR3,c);
            break;
         case 'B':                                 // boron
            W_mknode(5,W_bo,H0,VAL9,SUR5,NEUTRAL);
            break;
         case 'P':                                 // phosphorus
            i=0;
            while (*next=='H') {
               i++;
               W_curr++;
            }
            W_mknode(15,W_bo,i,VAL9,SUR4,NEUTRAL);
            break;
         case 'S':                                 // sulphur
            if (first)
               if (*next=='C')
                  if (*nnext=='N') // isothiocyanate S=C=N-
                  { W_mknode(16,NONE,H0,VAL2,SUR2,NEUTRAL);
                     W_mknode(6,DOUBLE,H0,VAL4,SUR2,NEUTRAL);
                     W_mknode(7,DOUBLE,H0,VAL3,SUR2,NEUTRAL);
                     W_curr+=2;
                     break;
                  }
            if (*prev=='W')                         // O2S<
            { W_mknode(8,W_bo,H0,VAL2,SUR2,NEUTRAL);
               W_mknode(16,DOUBLE,H0,VAL9,SUR4,NEUTRAL);
               W_mknode(8,DOUBLE,H0,VAL2,SUR0,NEUTRAL);
            } else if (*next=='W') {
               W_mknode(16,W_bo,H0,VAL9,SUR4,NEUTRAL);    // -SO2-
               W_mknode(8,DOUBLE,H0,VAL2,SUR0,NEUTRAL);
               W_mknode(8,DOUBLE,H0,VAL2,SUR0,NEUTRAL);
               W_curr++; // skip the W
            } else
               W_mknode(16,W_bo,*next=='H' ? (++W_curr,1) : 0,VAL9,SUR4,NEUTRAL);
            break;
         case '1':
         case '2':
         case '3':
         case '4':
         case '5':
         case '6':
         case '7':
         case '8':
         case '9':
            n=*W_curr-'0';
            while(isdigit(*next))
               n=n*10+*(++W_curr)-'0';
            for (i=1;i<=n;i++) {
               nh=H3-W_bo;
               nsurr=W_bo==TRIPLE ? SUR2 : SUR3;
               if (i==n)
                  if (last)
                     nh++;
                  else if (*next=='U') {
                     nh--;
                     if (*nnext=='U') {
                        nh--;
                        nsurr=SUR2;
                     }
                  }
               W_mknode(6,W_bo,nh,VAL4,nsurr,NEUTRAL);
            }
            if (*next=='&')
               W_curr++;
            break;
         case 'H':
            W_Lst->nh++;
            W_Lst->free--;
            break;
         case 'C':
            if (first) // this must be initial isocyanide
            { if (*next!='N') {
                  w_seterror("starting with C but not isocyanide?");
                  return(w_error);
               }
               W_mknode(6,NONE,H0,VAL3,SUR2,MINUS);
               W_mknode(7,TRIPLE,H0,VAL4,SUR2,PLUS);
               W_curr++;
               break;
            }
            if (*next=='N')        // -CN non-initial cyanide
            { W_mknode(6,SINGLE,H0,VAL4,SUR2,NEUTRAL);
               W_mknode(7,TRIPLE,H0,VAL3,SUR0,NEUTRAL);
               W_curr++;
            } else if (*next=='O') { // must be metal carbonyl -C#O or ketene =C=O
               i=4-W_bo;              // DOUBLE for ketene, TRIPLE for carbonyl
               W_mknode(6,W_bo,H0,VAL4,SUR2,NEUTRAL);
               W_mknode(8,i,H0,VAL3,SUR2,NEUTRAL);
               W_curr+=2;
            } else {
               W_mknode(6,DOUBLE,H0,VAL4,SUR2,NEUTRAL);   // =C=
               W_bo=DOUBLE;
            }
            break;
         case 'V':                // C=O
            W_mknode(6,W_bo,*next=='H' ? (W_curr++,H1) : H0,VAL4,SUR3,NEUTRAL);
            W_mknode(8,DOUBLE,H0,VAL2,SUR0,NEUTRAL);
            break;
         case 'Q':
            W_mknode(8,W_bo,H1,VAL2,SUR3,NEUTRAL);      // OH
            break;
         case 'X':
            W_mknode(6,SINGLE,H0,VAL4,SUR4,NEUTRAL);  // >X<
            break;
         case 'Y':          // =C< or >CH- or >C= ; if W_bo=1, install as >CH-
            W_mknode(6,W_bo,H2-W_bo,VAL4,SUR3,NEUTRAL);
            // H will be removed if = appears
            break;
         case 'O':
            if (first) {
               if (*next=='C') {
                  switch(*nnext) {
                     case '-':                                 // metal carbonyl
                        W_mknode(8,NONE,H0,VAL3,SUR2,NEUTRAL);
                        W_mknode(6,TRIPLE,H0,VAL4,SUR2,NEUTRAL);
                        W_curr++;
                        break;
                     case 'N':                                 // isocyanate O=C=N-
                        W_mknode(8,NONE,H0,VAL2,SUR2,NEUTRAL);
                        W_mknode(6,DOUBLE,H0,VAL4,SUR2,NEUTRAL);
                        W_mknode(7,DOUBLE,H0,VAL3,SUR2,NEUTRAL);
                        W_curr+=2;
                        break;
                     default:                                  // O=C= ..
                        W_mknode(8,NONE,H0,VAL2,SUR2,NEUTRAL);
                        W_bo=DOUBLE;
                        break;
                  }
                  break;
               } else if (strchr("NP",*next)) {              // O=N- or O=P<
                  W_mknode(8,NONE,H0,VAL2,SUR2,NEUTRAL);
                  W_bo=DOUBLE;
                  break;
               } else if (*next=='S' && *nnext!='W' && *nnext!='O') { // sulfoxyde
                  W_mknode(8,NONE,H0,VAL2,SUR2,NEUTRAL);
                  W_bo=DOUBLE;
                  break;
               } else {
                  W_mknode(8,NONE,H0,VAL1,SUR1,MINUS);
                  break;
               }
            }
            if (*next=='&') {
               W_mknode(8,SINGLE,H0,VAL1,SUR3,MINUS);
               W_curr++;
            } else {
               W_mknode(8,
                        last ? (W_curr++,SINGLE) : SINGLE,
                        H0,
                        VAL2,
                        SUR3,
                        NEUTRAL
                       );
            }

            break;
         case 'K':                         // -N+R3 or =N+R2
            W_mknode(7,W_bo,H0,VAL4,SUR5,PLUS);
            break;
         case 'M':                         // =NH- or >NH-
            W_mknode(7,W_bo,H1,VAL3,SUR3,NEUTRAL);
            break;
         case 'Z':                         // -NH2
            W_mknode(7,W_bo,H2,VAL3,SUR3,NEUTRAL);
            break;
         case 'N':
            if (first) {
               if (*prev=='W') {
                  W_mknode(8,W_bo,H0,VAL2,SUR3,NEUTRAL);  // O2N-
                  W_mknode(7,DOUBLE,H0,VAL5,SUR3,NEUTRAL);
                  W_mknode(8,DOUBLE,H0,VAL2,SUR0,NEUTRAL);
                  break;
               } else if (*next=='C') {      // cyanide N#C-
                  W_mknode(7,NONE,H0,VAL3,SUR2,NEUTRAL);
                  W_mknode(6,TRIPLE,H0,VAL4,SUR2,NEUTRAL);
                  W_curr++;
                  break;
               } else if (*next!='N') {
                  w_seterror("initial N not followed by C or N");
                  return(w_error);
               } else {
                  W_curr++;
                  if (*next!='N')                     // diazonium salt N#(+)N-
                  { W_mknode(7,NONE,H0,VAL3,SUR2,NEUTRAL);
                     W_mknode(7,TRIPLE,H0,VAL4,SUR2,PLUS);
                     break;
                  } else {  // azide or diazo so start with (-)N=(+)N=
                     W_mknode(7,NONE,H0,VAL2,SUR2,MINUS);
                     W_mknode(7,DOUBLE,H0,VAL4,SUR2,PLUS);
                     W_curr++;
                     if (*W_curr=='U')           // diazo (-)N=(+)N=
                     { W_bo=DOUBLE;
                        break;
                     } else if (*W_curr=='N') {  // azide (-)N=(+)N=N-
                        W_mknode(7,DOUBLE,H0,VAL3,SUR2,NEUTRAL);
                        break;
                     } else {
                        w_seterror("initial NN not followed by N or U");
                        return(w_error);
                     }
                  }
               }
            }
            if (*prev=='O')                         // nitroso O=N-
               W_mknode(7,DOUBLE,H0,VAL3,SUR2,NEUTRAL);
            else if (*next=='C') {
               if (*nnext=='N')                      // -N=C=N-
               { W_mknode(7,SINGLE,H0,VAL3,SUR2,NEUTRAL);
                  W_mknode(6,DOUBLE,H0,VAL4,SUR2,NEUTRAL);
                  W_mknode(7,DOUBLE,H0,VAL3,SUR2,NEUTRAL);
                  W_curr+=2;
               } else if (*nnext=='O') {             // isocyanate -N=C=O
                  W_mknode(7,SINGLE,H0,VAL3,SUR2,NEUTRAL);
                  W_mknode(6,DOUBLE,H0,VAL4,SUR2,NEUTRAL);
                  W_mknode(8,DOUBLE,H0,VAL2,SUR2,NEUTRAL);
                  W_curr+=2;
               } else if (*nnext=='S') {             // isothiocyanate -N=C=S
                  W_mknode(7,SINGLE,H0,VAL3,SUR2,NEUTRAL);
                  W_mknode(6,DOUBLE,H0,VAL4,SUR2,NEUTRAL);
                  W_mknode(16,DOUBLE,H0,VAL2,SUR2,NEUTRAL);
                  W_curr+=2;
               } else {                              // must be isocyanide
                  W_mknode(7,SINGLE,H0,VAL5,SUR2,PLUS);
                  W_mknode(6,TRIPLE,H0,VAL4,SUR2,MINUS);
               }
            } else if (*next=='W') {
               W_mknode(7,W_bo,H0,VAL5,SUR3,NEUTRAL);    // -NO2
               W_mknode(8,DOUBLE,H0,VAL2,SUR0,NEUTRAL);
               W_mknode(8,DOUBLE,H0,VAL2,SUR0,NEUTRAL);
               W_curr++;
            } else if (*next=='N') {
               if (*nnext=='N')                      // azide -N=N(+)=N(-)
               { W_mknode(7,SINGLE,H0,VAL3,SUR2,NEUTRAL);
                  W_mknode(7,DOUBLE,H0,VAL4,SUR2,PLUS);
                  W_mknode(7,DOUBLE,H0,VAL2,SUR2,MINUS);
                  W_curr+=2;
               } else if (*prev=='U') {              // diazo =N(+)=N(-)
                  W_mknode(7,DOUBLE,H0,VAL4,SUR2,PLUS);
                  W_mknode(7,DOUBLE,H0,VAL2,SUR2,MINUS);
                  W_curr++;
               } else {                              // diazonium -N(+)#N
                  W_mknode(7,SINGLE,H0,VAL4,SUR2,PLUS);
                  W_mknode(7,TRIPLE,H0,VAL3,SUR2,NEUTRAL);
                  W_curr++;
               }
            } else
               W_mknode(7,W_bo,H0,VAL3,SUR3,NEUTRAL); // -N< or -N=
            break;
         case 'U':                         // double / triple bond
            W_bo=*next=='U' ? (W_curr++,TRIPLE) : DOUBLE;
            break;
         case 'W':                         // O2
            // we'll see it when S or N comes along
            break;
         case ' ':                         // new addend or -C/-T
            if (*next=='&') {		// new addend
               W_curr++;
               W_initial=1;
               W_bo=NONE;
            } else if (*next=='-') {	// -C or -T
               W_curr+=2;
            } else {
               w_seterror("space in chain not followed by &");
               return(w_error);
            }
            break;
         case '&':                         // stopping a chain (not hydrocarbon)
            for (N=W_Lst;N>=W_Nde;N--) {
               if (N->free) {
                  N->free=0;
                  break;
               }
            }
            break;
         case '-':                         // other element, -C, -T, ...
            if (isupper(*(++W_curr))) {
               if (*next=='-')
                  switch(*(W_curr++))     // if multivalent F, G, E, I
               { case 'F':
                        W_mknode( 9,W_bo,H0,VAL9,SUR4,c);
                        break;
                     case 'G':
                        W_mknode(17,W_bo,H0,VAL9,SUR4,c);
                        break;
                     case 'E':
                        W_mknode(35,W_bo,H0,VAL9,SUR4,c);
                        break;
                     case 'I':
                        W_mknode(53,W_bo,H0,VAL9,SUR4,c);
                        break;
                     default:
                        w_seterror("unknown -[A-Z]-");
                        return(w_error);
                  } else if (isupper((int)(*next)) && *nnext=='-') { // other element
                  char el[3];
                  strncpy(el,W_curr,2);
                  el[2]='\0';
                  if (strstr("KAYTWOVAUR",el))
                     el[1]='\0';
                  for (i=1;i<=93;i++)
                     if (!strcasecmp(ATOM[i].sym,el))
                        break;
                  if (i>92) {
                     w_seterror("Unknown element");
                     return(w_error);
                  }
                  W_curr+=2;
                  W_mknode(i,W_bo,H0,VAL9,SUR4,last?ATOM[i].charge:NEUTRAL);
               } else {
                  w_seterror("untreated hyphen");
                  return(w_error);
               }
            }
            break;
         case 'R':
            j=first?5:0;
            k=first?0:1;
            for (aromatic=0,i=0;i<6;i++) {
               W_mknode(6,
                        (!i ? W_bo : i%2 ? DOUBLE : SINGLE)+aromatic,
                        i==j ? H0 : H1,
                        VAL4,
                        SUR3,
                        NEUTRAL
                       );
               aromatic=30;
               if (!i) {
                  W_Lst->nc++;
                  W_Lst->to[k]=W_Lst+5-W_Nde;
                  W_Lst->order[k]=SINGLE+30;
                  W_Lst->free--;
               }
            }
            W_Lst->nc++;
            W_Lst->to[1]=W_Lst-5-W_Nde;
            W_Lst->order[1]=SINGLE+30;
            W_Lst->free--;
            break;
      }
      if (*w_error)
         return(w_error);
   } while(*(++W_curr));
   w_nnode=W_Lst-W_Nde+1; // just for the decode_wln routine
   return("");
}
// $Id$
