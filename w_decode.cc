// __________ w_decode __________
// see declaration of node for meaning of its .nsurr member

#include "wiswes.h"
#include <string.h>
#include <ctype.h>
int w_decode(void) {
   char in[MSTR];
   extern int w_AG;
   extern int w_AO;
   extern atlist ATOM[];
   extern int w_AV;
   extern int w_EL[AVMAX];
   extern int w_GT[AGMAX];
   extern int w_OF[AOMAX];
   extern tring w_TR[MXTR];
   extern int w_bad;
   extern int w_nnode;
   extern int	debug;
   extern Node w_node[MXnnode];
   extern int w_nplotring;
   int i,j,t,c,bond=SINGLE,target=1,of=0,roff=0,spiro=0;
   int length,ss=1;
   char *p,*prv,*This,*nxt;

   if (debug) fprintf(stderr,"Call: w_decode\n");
   length=w_prepare(in);
   if (length<=0)
      return -1; // return if error
   FOR0LT(i,length) {
      if (w_AO>AOMAX) {
         w_seterror("Too many offsets\n");
         return -1;
      }
      if (w_AG>AGMAX) {
         w_seterror("Too many numbers\n");
         return -1;
      }
      if (w_AV>AVMAX) {
         w_seterror("Too many strange numbers\n");
         return -1;
      }
      This=in+i;
      prv=This-1;
      nxt=This+1;
      switch (*This) // @1
   { case '0':
            bond=PIBOND;
            break;
         case 'D':
            bond=CHLT;
            break;
         case 'U':
            bond=DOUBLE;
            break;
         case '#':
            bond=TRIPLE;
            break;
         case '&':
            if (*prv==' ') { // won't come here anyway because
               bond=NONE;     // addends not yet supported for ring systems
            } else {
               j=w_node[target].free>=1000;
               if (j)
                  of=w_node[target].free-1000;
               w_node[target].free=0;
               while (!w_node[target].free && target)
                  target--;
               // if This & stopped a chain connected to a ring, then it was
               // actually meant to stop the ring:

               if (!j && w_node[target].free>=1000) {
                  of=w_node[target].free-1000;
                  w_node[target].free=0;
                  while (!w_node[target].free && target)
                     target--;
               }
            }
            break;
         case 'g':
            c=w_GT[w_AG++];
            while(in[i+1]=='g') {
               c=c*10+w_GT[w_AG++];
               i++;
            }
            FOR1LE(j,c) target=w_mknode(C_ATOM,target,&bond,bond+(w_nnode ? 1 : 0),0);
            break;
         case 'B':
            target=w_mknode(B_ATOM,target,&bond,5,0);
            break;
         case 'C':
            j=w_nnode;
            if (!strncmp(This,"CN",2)) {
               target=w_mknode(C_ATOM,target,&bond,j?4:3,0);
               if (!j)
                  bond=3;
               else
                  bond=strchr("OS",*prv)?2:3;
               target=w_mknode(N_ATOM,target,&bond,4,0);
               i++;
            } else
               if (!strncmp(This,"CC",2)) {
                  target=w_mknode(C_ATOM,target,&bond,4,0);
                  bond=2;
               } else
                  target=w_mknode(C_ATOM,target,&bond,4,0);
            break;
         case '-':
            roff=w_OF[w_AO++];
            i+=2;
            break;
         case 'E':
            target=w_mknode(Br_ATOM,target,&bond,1,0);
            break;
         case 'F':
            target=w_mknode(F_ATOM,target,&bond,1,0);
            break;
         case 'G':
            target=w_mknode(Cl_ATOM,target,&bond,1,0);
            break;
         case 'H':
            target=w_mknode(H_ATOM,target,&bond,1,0);
            break;
         case 'I':
            target=w_mknode(I_ATOM,target,&bond,1,0);
            break;
         case 'W':
            if (w_node[target].z==N_ATOM)
               w_node[target].free+=2;
            bond=2;
            target=w_mknode(O_ATOM,target,&bond,2,0);
            bond=2;
            target=w_mknode(O_ATOM,target,&bond,2,0);
            break;
         case 'K':
            target=w_mknode(k_ATOM,target,&bond,5,0);
            break;
         case 'M':
            target=w_mknode(N_ATOM,target,&bond,3,0);
            target=w_mknode(H_ATOM,target,&bond,1,0);
            break;
         case 'N':
            j=w_nnode;
            if (!strncmp(This,"NCN",3)) {
               target=w_mknode(N_ATOM,target,&bond,3,0);
               bond=DOUBLE;
               target=w_mknode(C_ATOM,target,&bond,4,0);
               bond=DOUBLE;
               target=w_mknode(N_ATOM,target,&bond,3,0);
               i+=2;
            } else
               if (!strncmp(This,"NC",2)) {
                  if (w_nnode)  // -NC (isocyanide)
                  { target=w_mknode(N_ATOM,target,&bond,4,0);
                     bond=3;
                     target=w_mknode(C_ATOM,target,&bond,3,0);
                  } else {    // NC- (initial cyanide)
                     target=w_mknode(N_ATOM,target,&bond,3,0);
                     bond=3;
                     target=w_mknode(C_ATOM,target,&bond,4,0);
                  }
                  i++;
               } else
                  if (!strncmp(This,"NNUg",4))    // initial diazo
                  { target=w_mknode(N_ATOM,target,&bond,3,0);
                     bond=3;
                     target=w_mknode(N_ATOM,target,&bond,5,0);
                     bond=2;
                     i+=2;
                  } else
                     if (!strncmp(This-2,"gUNN",4))    // diazo
                     { target=w_mknode(N_ATOM,target,&bond,5,0);
                        bond=3;
                        target=w_mknode(N_ATOM,target,&bond,3,0);
                        i++;
                     } else
                        if (!strncmp(This,"NN",2))          // diazonium
                           { if (w_nnode)                        // diazonium
                           { target=w_mknode(N_ATOM,target,&bond,5,0);
                              bond=3;
                              target=w_mknode(N_ATOM,target,&bond,3,0);
                           } else {                          // initial diazonium
                              target=w_mknode(N_ATOM,target,&bond,3,0);
                              bond=3;
                              target=w_mknode(N_ATOM,target,&bond,5,0);
                           }
                           bond=NONE;
                           i++;
                        } else
                           target=w_mknode(N_ATOM,target,&bond,3,0);
            break;
         case 'O':
            if (!w_nnode || strchr("& ",*nxt))
               bond=DOUBLE;
            target=w_mknode(O_ATOM,target,&bond,2,0);
            if (w_nnode==1)
               bond=DOUBLE;
            if (*nxt=='&')
               i++;
            break;
         case 'P':
            target=w_mknode(P_ATOM,target,&bond,5,0);
            break;
         case 'Q':
            target=w_mknode(O_ATOM,target,&bond,2,0);
            target=w_mknode(H_ATOM,target,&bond,1,0);
            break;
         case 'R':
            roff=of;
            of=w_nnode+1;         // remember start of ring
            FOR0LT(j,6) {
               target=w_mknode(C_ATOM,target,&bond,3,0);
               bond=AROM;
            }
            bond=SINGLE;
            w_node[target].nc++;
            w_node[target].to[w_node[target].nc]=of;
            w_node[target].order[w_node[target].nc]=AROM;
            w_node[of].nc++;
            w_node[of].to[w_node[of].nc]=target;
            w_node[of].order[w_node[of].nc]=AROM;
            w_node[of].nsurr=-1;
            for (j=of+1; j<=w_nnode; j++) {
               w_node[j].free=0;
               w_node[j].nsurr=1;
            }
            w_node[of].free=roff+1000; // remember start of prvious ring
            target=of;
            w_nplotring++;            // invullen teken ringen
            w_TR[w_nplotring].type=SINGLE;
            w_TR[w_nplotring].L=5;
            w_TR[w_nplotring].sub=AROMATIC;
            t=0;
            for (j=of; j<=w_nnode; j++,t++)
               w_TR[w_nplotring].pp[t]=j;
            // node nos of the ring elements
            w_TR[w_nplotring].con=0;  // superring system This ring is part of
            w_TR[w_nplotring].sys=ss;
            ss++;                 // volgende superring systeem
            break;
         case 't':
         case 'd':
         case 'l':
            w_node[target].free-=bond;
            of=w_nnode+1;
            p=strchr(in+i,'j')+1;
            c=*p;
            *p='\0';
            if (w_mkring(spiro,in+i,target,roff,&bond,ss))
               return -1;
            *p=c;
            i=p-in-1; // skip ring code
            ss++;
            w_node[of].free=1000+roff;
            target=of;
            spiro=0;
            w_node[of].nsurr=2;
            break;
         case 'S':
            if (*nxt=='H') {
               target=w_mknode(S_ATOM,target,&bond,2,0);
               target=w_mknode(H_ATOM,target,&bond,1,0);
               i++;
            } else {
               if (!w_nnode || strchr("& ",*nxt))
                  bond=DOUBLE;
               target=w_mknode(S_ATOM,target,&bond,6,0);
               if (w_nnode==1)
                  bond=DOUBLE;
            }
            break;
         case 'V':
            target=w_mknode(C_ATOM,target,&bond,4,0);
            bond=DOUBLE;
            target=w_mknode(O_ATOM,target,&bond,2,0);
            break;
         case 'X':
            target=w_mknode(C_ATOM,target,&bond,4,0);
            break;
         case 'Y':
            target=w_mknode(C_ATOM,target,&bond,4,1);
            break;
            // 19960103: hier stond voor laatste argument : bond==2?4:3
            // veranderd in 4 zonder meer omdat 1YU1&1 fout liep
            // begrijp niet waarom het eerst ingewikkelder was

         case 'Z':
            target=w_mknode(N_ATOM,target,&bond,3,0);
            target=w_mknode(H_ATOM,target,&bond,1,0);
            target=w_mknode(H_ATOM,target,&bond,1,0);
            break;
         case '*':
            if (*prv=='/'|| *nxt==' ' || *nxt=='/') {
               target=w_mknode(POLY,target,&bond,1,0);
               break;
            } else
               break;
         case 'o':
            target=of+w_OF[w_AO++]-1;
            break;
            //offset
         case 's':
            roff=target;
            target=w_OF[w_AO++];
            of=0;
            spiro=1;
            w_seterror("spiro connections not yet implemented");
            return -1;
         case 'r':
            target=w_OF[w_AO++];
            roff=w_OF[w_AO++];
            i+=2;
            of=0;
            break;
         case 'v':
            j=w_EL[w_AV++];
            target=w_mknode(j,target,&bond,ATOM[j].maxcon,0);
      }
   }
   if (target<0)
      return -1;
   FOR1LE(i,w_nnode) {
      if (w_node[i].z<0)
         w_node[i].z*=-1;
      j=0;
      switch(w_node[i].z) {
         case x_ATOM:
         case y_ATOM:
            j=C_ATOM;
            break;
         case g_ATOM:
            j=Cl_ATOM;
            break;
         case e_ATOM:
            j=Br_ATOM;
            break;
         case i_ATOM:
            j=I_ATOM;
            break;
         case k_ATOM:
         case m_ATOM:
            j=N_ATOM;
            break;
      }
      if (j)
         w_node[i].z=j;
   }
   FOR1LE(i,w_nplotring)
   FOR0LE(j,w_TR[i].L)
   w_node[w_TR[i].pp[j]].nsurr=1;
   return w_bad?-1:0;
}

// $Id$
