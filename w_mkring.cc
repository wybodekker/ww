// __________ make new ring __________

#include "wiswes.h"
int w_mkring(int spiro,char *in,int target,int roff,int *bond,int SS) {
   extern int w_A[MRE];
   extern int w_AG;
   extern int w_AO;
   extern int w_AV;
   extern int w_B[MXRINGSIZE+2];
   extern int w_D[MRE];
   extern int w_E[MRE];
   extern int w_EL[AVMAX];
   extern int w_F[MRE];
   extern int w_GT[AGMAX];
   extern int w_H[MRE];
   extern int w_H1[MRE];
   extern int w_K[MRE];
   extern int w_L[MRE];
   extern int w_OF[AOMAX];
   extern int w_Pu[MRE];
   extern int w_Q[MRE];
   extern int w_R[MRE];
   extern int w_T[MRE];
   extern tring w_TR[MXTR];
   extern int w_V[MRE];
   extern int w_W[5];
   extern int w_bad;
   extern int w_nnode;
   extern Node w_node[MXnnode];
   extern int w_nplotring;
   extern int w_nsubring;
   extern int	debug;
   extern ring w_sr[MSR];
   int i,j,s,spiroATOM=0,vlag,y=0,l=0,lok=1,st,nr,t,re,rl,e,fl,w_rc,aw=0;
   if (debug) fprintf(stderr,"Call: w_mkring\n");
   FOR0LT(i,MXRINGSIZE) w_sr[0].pp[i]=0;
   w_sr[0].L=0;
   w_sr[0].B=0;
   FOR0LT(i,MSR) w_sr[i]=w_sr[0];
   w_nsubring=0;          // initialiseren
   FOR0LT(i,MRE) {
      w_H[i]=w_H1[i]=w_D[i]=w_T[i]=w_K[i]=w_L[i]=w_F[i]=w_A[i]=w_Pu[i]=w_Q[i]=w_V[i]=w_R[i]=0;
      w_E[i]=6;
   }
   FOR0LT(i,(int)strlen(in)) {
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
      switch (in[i]) {
         case 'o':
            lok=w_OF[w_AO++];
            break;
         case 'b':
            w_A[w_OF[w_AO++]]++;
            lok=1;
            break;
         case ' ':
            if (in[i+1]=='g') // fusie punt
            { j=w_GT[w_AG++];
               i+=2;
               while(in[i]=='o') {
                  w_F[w_OF[w_AO++]]++;
                  j--;
                  i++;
               }
               if (j) {
                  w_seterror("Inconsistent nr of fusion points");
                  return 1;
               } else {
                  i++;
                  l=w_OF[w_AO++];
               }
            }
            break;
         case 'g':
            j=w_GT[w_AG++];
            if (j) {
               if (w_nsubring>=MSR) {
                  w_seterror("Too many rings");
                  return 1;
               }
               if (j>MXRINGSIZE) {
                  w_seterror("Ring too large");
                  return 1;
               }
               w_sr[w_nsubring].L=j;
               w_sr[w_nsubring].pp[1]=lok;
               lok=1;
               w_nsubring++;
               break;
            }
         case 'v':
            w_E[lok]=w_EL[w_AV++];
            while (in[i+1]=='H') {
               w_H[lok]++;
               i++;
            }
            if (in[i+1]=='W') {
               w_W[aw++]=lok;
               i++;
            }
            lok++;
            break;
         case '/':
            i++;
            lok=w_OF[w_AO++];
            i++;
            j=w_OF[w_AO++];
            w_Q[j]=lok;
            w_Pu[lok]=j;
            break;
         case '&':
            w_sr[y++].W=AROM;
            break;
         case 'T':
            w_sr[y++].W=SINGLE;
            break;
         case '0':
            w_sr[y++].W=PIBOND;
            break;
         case 'D':
            w_sr[y++].W=CHLT;
            break;
         case 'U':
         case '#':
            j=(in[i]=='#') ? TRIPLE : DOUBLE;
            if (in[i+1]=='-') {
               s=lok;
               i+=2;
               lok=w_OF[w_AO++];
            } else
               s=lok+1;
            if (j==DOUBLE) {
               w_T[lok]=s;
               w_T[s]=lok++;
            } else {
               w_D[lok]=s;
               w_D[s]=lok++;
            }
            break;
         case 'N':
            w_E[lok++]=N_ATOM;
            break;
         case 'K':
            w_E[lok++]=k_ATOM;
            break;
         case 'M':
            w_E[lok++]=m_ATOM;
            break;
         case 'X':
            w_E[lok++]=x_ATOM;
            break;
         case 'Y':
            w_E[lok++]=y_ATOM;
            break;
         case 'O':
            w_E[lok++]=O_ATOM;
            break;
         case 'P':
            w_E[lok]=P_ATOM;
            while (in[i+1]=='H') {
               w_H[lok]++;
               i++;
            }
            if (in[i+1]=='W') {
               w_W[aw++]=lok;
               i++;
            }
            lok++;
            break;
         case 'S':
            w_E[lok]=S_ATOM;
            while (in[i+1]=='H') {
               w_H[lok]++;
               i++;
            }
            if (in[i+1]=='W') {
               w_W[aw++]=lok;
               i++;
            }
            lok++;
            break;
         case 'V':
            w_E[lok++]=v_ATOM;
            break;
         case 'H':
            w_H1[lok]++;
            break;
      }
   }
   FOR0LT(i,w_nsubring) {
      w_sr[i].B=0;
      w_sr[i].pp[0]=0;
      for (j=2; j<=w_sr[i].L; j++)
         w_sr[i].pp[j]=0;
   }
   if (y==0)
      FOR0LT(i,w_nsubring) w_sr[i].W=AROM;
   else if (y!=w_nsubring)
      for (i=y; i<w_nsubring; i++)
         w_sr[i].W=w_sr[y-1].W;
   FOR0LT(i,MRE) if (w_A[i])
      w_L[i]=1;

   // bereken ringelementen
   if (l==0)
      l=MRE;
   FOR0LT(i,MRE) {
      w_K[i]=1;
      w_R[i]=0;
   }
   FOR0LT(i,w_nsubring) {
      FOR0LT(j,MXRINGSIZE) w_B[j]=0;
      y=w_sr[i].pp[1];
      st=2;
      s=nr=t=re=0;
      e=rl=w_sr[i].L;
      if (i>0 && w_F[y] && w_F[y+69] && w_sr[i-1].pp[1]==y+69)
         w_sr[i].pp[2]=69+y--;
      if (w_V[y]>=2 && rl>3 && w_E[y]!=x_ATOM && w_K[y+1]==0) {
         fl=1;
         while (fl) {
            w_sr[i].pp[rl-(s++)]=(++y);
            e--;
            if (w_V[y]<2 || (s>=rl && (w_A[y]!=1 && w_V[y]>0)))
               fl=0;
         }
      }
      if (w_F[y+69] && w_F[y]==0) {
         w_sr[i].pp[rl]=y+69;
         e--;
         if (w_F[y+138]) {
            w_sr[i].pp[rl-1]=y+138;
            e--;
         }
      }
      if (w_A[y+69] && w_F[y]==2) {
         if (w_K[y+69]) {
            w_sr[i].pp[2]=w_sr[i].pp[1]+69;
            w_B[2]=1;
         }
         st=3;
         w_A[y+69]=0;
      }
      if between(y,70,138) {
         y -=69;
         if (i>0 && w_F[y]==0) {
            w_sr[i].pp[2]=w_sr[i-1].pp[w_sr[i-1].L-1];
            w_B[2]=1;
         }
      }
      if (w_A[y]==1 && w_V[y]==1) {
         w_sr[i].pp[2]=w_sr[i].pp[1]++;
         if (w_sr[i].pp[1]==w_sr[i].pp[rl] && w_sr[i].pp[rl])
            w_sr[i].pp[rl]=0;
         st++;
         if (w_A[w_sr[i].pp[1]]==1 && w_V[y]==1) {
            for (s=4; s>=2; s--)
               w_sr[i].pp[s]=w_sr[i].pp[s-1];
            w_sr[i].pp[1]++;
            y++;
            if (w_A[w_sr[i].pp[3]+69]==0)
               st++;
            if (w_A[w_sr[i].pp[1]]==1 && w_V[y]==1) {
               for (s=5; s>=2; s--)
                  w_sr[i].pp[s]=w_sr[i].pp[s-1];
               w_sr[i].pp[1]++;
               y++;
               if (w_A[w_sr[i].pp[4]+69]==0)
                  st++;
            }
         }
      }
      if (between(y,1,69) && w_F[y]==0 && w_A[y+69])
         w_sr[i].pp[rl]=w_sr[i].pp[1]+69;
      j=st;
      fl=1;
      while (fl) {
         y++;
         while (w_K[y]==0 && y<l)
            y++;
         if (w_K[y] && w_sr[i].pp[j]==0) {
            w_sr[i].pp[j]=y;
            w_B[j]=1;
         }
         if (w_F[w_sr[i].pp[j]] && w_F[w_sr[i].pp[j]+69] && w_sr[i].pp[j-1]!=y-69 && w_V[y+69]>1) {
            w_sr[i].pp[j+1]=69+y--;
            w_B[j+1]=1;
         }
         if (w_F[w_sr[i].pp[j]+69] && w_F[w_sr[i].pp[j]]==0) {
            w_sr[i].pp[j+1]=69+y--;
            w_B[j+1]=1;
         }
         if (w_Q[w_sr[i].pp[j]] && j==rl && w_F[w_Q[w_sr[i].pp[j]]]==0 && w_V[w_Q[w_sr[i].pp[j]]]>1)
            w_Q[w_sr[i].pp[j]]=0;
         if (w_Q[w_sr[i].pp[j]] && j<rl) {
            w_sr[i].pp[j+1]=w_Q[w_sr[i].pp[j]];
            w_B[j]=0;
            w_B[j+1]=0;
            w_Q[w_sr[i].pp[j]]=0;
            if (w_R[w_sr[i].pp[j+1]]) {
               nr=w_R[w_sr[i].pp[j+1]];
               re=rl-j;
               t=0;
               FOR1LE(s,w_sr[nr].L) if (w_sr[i].pp[j+1]==w_sr[nr].pp[s])
                  t=s;
               w_rc=0;
               if (w_sr[i].pp[1]==w_sr[nr].pp[t+re])
                  w_rc=1;
               if (w_sr[i].pp[1]==w_sr[nr].pp[t-re])
                  w_rc=-1;
               if (w_rc==0) {
                  if (t>abs(t-w_sr[nr].L))
                     w_rc=1;
                  else
                     w_rc=-1;
               } else
                  for (e=j+2; e<=rl; e++)
                     w_sr[i].pp[e]=w_sr[nr].pp[t+w_rc*(e-j-1)];
            }
         }
         // controle op brugpunten
         if (i>0 && w_sr[i].pp[j]<=69 && w_A[w_sr[i].pp[j]+69] && w_V[w_sr[i].pp[j]+69])
         {
            w_sr[i].pp[j+1]=w_sr[i].pp[j]+69;
            w_B[j+1]=1;
            y--;
            w_sr[i].pp[j+2]=w_sr[i-1].pp[w_sr[i-1].L-1];
            w_B[j+2]=1;
            if (i>0 && w_sr[i].pp[j]<=69 && w_A[w_sr[i].pp[j]+138] && w_V[w_sr[i].pp[j]+138]) {
               w_sr[i].pp[j+2]=w_sr[i].pp[j]+138;
               w_sr[i].pp[j+3]=w_sr[i-1].pp[w_sr[i-1].L-2];
               w_B[3+j++]=1;
            }
         }
         if (i>0 && w_Pu[w_sr[i].pp[j]])
            w_R[w_sr[i].pp[j]]=i;
         if (abs(y-w_sr[i].pp[j-1])==2 && w_sr[i-1].L!=3) {
            w_sr[i].pp[j]=y-1;
            w_B[j+1]=1;
            w_sr[i].pp[j+1]=y--;
         }
         FOR1LE(s,rl)
         if (between(w_sr[i].pp[s],1,69) && w_sr[i].pp[s]>l)
            w_sr[i].pp[s]=w_sr[i].pp[1];
         j++;
         if (j>=rl+1)
            fl=0;
      }
      if (w_sr[i].pp[rl]==w_sr[i].pp[1])
         w_sr[i].pp[rl]=w_sr[i].pp[1]+1;
      // correcties in ringen
      // Als w_Q[a]=b en a gevolgd door b al voorkomt deze op nul zetten
      if (w_Q[w_sr[i].pp[1]]==w_sr[i].pp[w_sr[i].L]) {
         w_Q[w_sr[i].pp[1]]=0;
         w_Pu[w_sr[i].pp[w_sr[i].L]]=0;
      }
      if (w_Q[w_sr[i].pp[w_sr[i].L]]==w_sr[i].pp[1]) {
         w_Q[w_sr[i].pp[w_sr[i].L]]=0;
         w_Pu[w_sr[i].pp[1]]=0;
      }
      FOR1LE(j,rl) {
         if (w_B[j] && j<e)
            w_K[w_sr[i].pp[j]]=0;
         else
            w_K[w_sr[i].pp[j]]=1;
         w_V[w_sr[i].pp[j]]++;
         if (j>1 && j<rl) {
            if (w_Q[w_sr[i].pp[j]]==w_sr[i].pp[j+1]) {
               w_Q[w_sr[i].pp[j]]=0;
               w_Pu[w_sr[i].pp[j+1]]=0;
            }
            if (w_Q[w_sr[i].pp[j]]==w_sr[i].pp[j-1]) {
               w_Q[w_sr[i].pp[j]]=0;
               w_Pu[w_sr[i].pp[j-1]]=0;
            }
         }
      }
   } // end for

   // zoek grootste punt
   l=0;
   FOR0LT(i,MRE) w_V[i]=0;
   FOR0LT(i,w_nsubring)
   FOR1LE(j,w_sr[i].L)
   if (w_sr[i].pp[j]>l && w_sr[i].pp[j]<69)
      l=w_sr[i].pp[j];
   FOR0LT(i,w_nsubring)
   FOR1LE(j,w_sr[i].L)
   if (w_sr[i].pp[j]>=69) {
      if (w_V[w_sr[i].pp[j]])
         w_sr[i].pp[j]=w_V[w_sr[i].pp[j]];
      else {
         l++;
         w_E[l]=w_E[w_sr[i].pp[j]];
         w_V[w_sr[i].pp[j]]=l;
         w_F[l]=w_F[w_sr[i].pp[j]];
         w_L[l]=w_L[w_sr[i].pp[j]];
         w_sr[i].pp[j]=l;
      }
   }

   // maak punten en connecties
   FOR0LT(i,w_nsubring) {
      vlag=0;
      w_sr[i].pp[0]=w_sr[i].pp[w_sr[i].L];
      FOR1LE(j,w_sr[i].L) {
         if (w_T[w_sr[i].pp[j]]>l) {
            w_T[w_sr[i].pp[1]]=w_sr[i].pp[j];
            w_T[w_sr[i].pp[j]]=w_sr[i].pp[1];
         }
         if (w_D[w_sr[i].pp[j]]>l)
            w_D[w_sr[i].pp[1]]=w_sr[i].pp[j];
         w_D[w_sr[i].pp[j]]=w_sr[i].pp[1];
      }
      FOR0LT(j,w_sr[i].L) {
         t=w_E[w_sr[i].pp[j]];
         s=w_E[w_sr[i].pp[j+1]];
         fl=w_sr[i].W;
         if (w_T[w_sr[i].pp[j]]==w_sr[i].pp[j+1] && w_T[w_sr[i].pp[j+1]]==w_sr[i].pp[j])
            fl=2;
         if (w_D[w_sr[i].pp[j]]==w_sr[i].pp[j+1] && w_D[w_sr[i].pp[j+1]]==w_sr[i].pp[j])
            fl=3;
         if (t!=C_ATOM && t!=k_ATOM && t!=N_ATOM)
            fl=1;
         if (s!=C_ATOM && s!=k_ATOM && s!=N_ATOM)
            fl=1;
         if (w_H1[w_sr[i].pp[j]] || w_H1[w_sr[i].pp[j+1]])
            fl=1;
         if (fl!=AROM)
            vlag=1;
         w_mkringnode(w_nnode+w_sr[i].pp[j],w_nnode+w_sr[i].pp[j+1],fl,w_E[w_sr[i].pp[j]],w_E[w_sr[i].pp[j+1]],2);
      }
      if (w_sr[i].W==AROM && vlag)
         w_sr[i].W=SINGLE;
   }

   // maak connectiepunten naar buiten ring
   if (target>0 && !spiro) {
      w_node[target].nc++;
      w_mkringnode(w_nnode+roff,target,*bond,w_node[w_nnode+roff].z,w_node[target].z,2);
      w_node[target].nc--;
   }
   // corrigeer speciale punten zoals meergebonden N
   FOR1LE(i,l)
   if (w_node[w_nnode+i].z==N_ATOM && w_node[w_nnode+i].nc==3) // N-atoom1
      FOR0LT(j,w_node[w_nnode+i].nc) {
      w_node[w_nnode+i].order[j]=SINGLE;
      s=w_node[w_nnode+i].to[j];
      FOR0LT(y,w_node[s].nc) if (w_node[s].to[y]==w_nnode+i)
         w_node[s].order[y]=SINGLE;
   }

   // opsporen dubbele elementen brugringen ed.
   j=1;
   while (!w_bad&&j)
      j=w_doubles(w_L,w_F,w_nnode);

   // offsetcorrectie en sorteren van ringen
   j=w_nnode;
   s=roff;
   if (w_nnode==0)
      s=-1;
   if (w_sortrings(s))
      return -1;
   w_nnode=j;

   // onderlinge connectie van plotringen
   w_TR[w_nplotring+1].con=0;
   lok=w_nplotring+1;
   for (i=1; i<w_nsubring; i++) {
      for (s=t=j=0; j<i; j++) {
         for (s=t=0,y=1; y<=w_sr[j].L; y++) {
            if (w_sr[j].pp[y]==w_sr[i].pp[1])
               s=1;
            if (w_sr[j].pp[y]==w_sr[i].pp[w_sr[i].L])
               t=1;
         }
         if (s && t)
            w_TR[w_nplotring+i+1].con=j+1;
      }
   }
   FOR0LT(i,w_nsubring) {
      w_nplotring++;
      w_TR[w_nplotring].sys=SS;
      w_TR[w_nplotring].type=SYSTEM;
      if (i==0)
         w_TR[w_nplotring].type=SINGLE;
      if (w_sr[i].B)
         w_TR[w_nplotring].type=BRIDGE;
      w_TR[w_nplotring].sub=(w_sr[i].W==SINGLE) ? NON_AROMATIC : AROMATIC;
      w_TR[w_nplotring].L=w_sr[i].L-1;
      FOR1LE(j,w_sr[i].L) w_TR[w_nplotring].pp[j-1]=w_nnode+w_sr[i].pp[j];
   }

   // invullen wiswesser elementen
   spiroATOM=(spiro) ? roff : 0;
   j=0;
   FOR1LE(i,l)
   if (i!=spiroATOM) {
      if (w_node[w_nnode+i].z==v_ATOM)
         w_mkringnode(w_nnode+i,++j+w_nnode+l,2,C_ATOM,O_ATOM,0);
      if (w_H[i])
         FOR1LE(s,w_H[w_nnode+i]) w_node[i].nh++;
      if (w_H1[i])
         w_node[i].nh++;
   }
   FOR0LT(i,aw) {
      w_mkringnode(w_nnode+w_W[i],++j+w_nnode+l,2,w_node[w_nnode+w_W[i]].z,O_ATOM,0);
      w_mkringnode(w_nnode+w_W[i],++j+w_nnode+l,2,w_node[w_nnode+w_W[i]].z,O_ATOM,0);
   }
   // corrigeer punten
   FOR1LE(i,l+j) {
      w_node[w_nnode+i].nc--;
      if (w_node[w_nnode+i].z>0)
         w_node[w_nnode+i].z*=-1;
   }
   // corrigeer aantal punten
   roff+=w_nnode;
   s=w_nnode;
   w_nnode+=(l+j);
   *bond=1;
   // corrigeren voor spiroringen
   if (spiro) {
      FOR0LE(i,w_node[roff].nc) {
         l=1;
         FOR0LE(j,w_node[target].nc) if (w_node[target].to[j]==w_node[roff].to[i])
            l=0;
         if (l) {
            w_node[target].nc++;
            w_node[target].to[w_node[target].nc]=w_node[roff].to[i];
            w_node[target].order[w_node[target].nc]=w_node[roff].order[i];
         }
      }
      FOR0LE(j,w_node[target].nc) if (w_node[target].to[j]>roff)
         w_node[target].to[j]--;
      for (i=roff; i<=w_nnode; i++)
         w_node[i]=w_node[i+1]; // verwijder roff punt
      for (i=s; i<w_nnode; i++) // pas connecties aan
         FOR0LE(j,w_node[i].nc) {
         if (w_node[i].to[j]==roff)
            w_node[i].to[j]=target;
         if (w_node[i].to[j]>roff)
            w_node[i].to[j]--;
      }
      // ook verwijderen uit plotringen
      for (i=lok; i<=w_nplotring; i++)
         FOR0LE(j,w_TR[i].L) {
         if (w_TR[i].pp[j]==roff) {
            w_TR[i].pp[j]=target;
            w_TR[i].type=SPIRO;
         }
         if (w_TR[i].pp[j]>roff)
            w_TR[i].pp[j]--;
      }
      w_nnode--;
   }
   *bond=1;
   return 0;
}

// $Id$
