// __________ w_set_arom __________
// see declaration of node for meaning of its .nsurr member

#include "wiswes.h"

int w_set_arom(int vlag) {
   extern int w_nnode;
   extern int	debug;
   extern Node w_node[MXnnode];
   int i,j,jc=0,fjc=0,aa,ad,ae,set=1,opnieuw,frst;
   
   if (debug) fprintf(stderr,"Call: w_set_arom\n");
   list_nodes("w_set_arom: start");
   FOR1LE(i,w_nnode) {
      FOR0LE(j,w_node[i].nc) w_node[i].brug[j]=w_node[i].order[j];
   }
   while (set
         ) {
      set
         =0;
      opnieuw=0;
      frst=0;
      for (i=2; i<=w_nnode && set==0; i++)
      //     ^was 1, but changed it in a prvious revision without 
      // mentioning it in the commit
            if (w_node[i].nsurr && (w_node[i].z==C_ATOM || w_node[i].z==N_ATOM)) {
               aa=ad=ae=0;
               FOR0LE(j,w_node[i].nc) {
                  if (w_node[i].brug[j]==AROM) {
                     aa++;
                     jc=j;
                     opnieuw=1;
                     if (!frst) {
                        fjc=j;
                        frst=i;
                     }
                  }
                  if (w_node[i].brug[j]==DOUBLE)
                     ad++;
                  if (w_node[i].brug[j]==SINGLE)
                     ae++;
               }
               // this if:
               if (aa==1 && ad==1 && w_node[i].brug[jc]==AROM) {
                  w_setbond(i,w_node[i].to[jc],SINGLE);
                  set
                     =1;
               }
               // is equivalent to what was originally here:
               // if (aa==1 && ad==1) if (w_node[i].brug[jc]==AROM) {
               //    w_setbond(i,w_node[i].to[jc],SINGLE);
               //    set=1;
               // } else if (aa==1 && ad==0) if (w_node[i].brug[jc]==AROM) {
               //    w_setbond(i,w_node[i].to[jc],SINGLE);
               //    set=1;
               // } else if (aa==1 && ae==w_node[i].nc-1) if (w_node[i].brug[jc]==AROM) {
               //    w_setbond(i,w_node[i].to[jc],DOUBLE);
               //    set=1;
               // }
               // But this probably means that something else was meant!!

               if (vlag==2 && frst) {
                  frst=0;
                  vlag=1;
               }
            }                          // end for
      if (opnieuw && !set
            && frst) if (w_node[frst].brug[fjc]==AROM) {
            w_setbond(frst,w_node[frst].to[fjc],DOUBLE);
            set
               =1;
         }
   }                             // while
   vlag=0;
   FOR1LE(i,w_nnode && !vlag)
   if (w_node[i].nsurr && (w_node[i].z==C_ATOM || w_node[i].z==N_ATOM)) {
      ae=0;
      FOR0LE(j,w_node[i].nc) if (w_node[i].brug[j]<=TRIPLE)
         ae+=w_node[i].brug[j];
      if (w_node[i].z==C_ATOM && ae!=4)
         vlag=2;
   }
   list_nodes("w_set_arom: end");
   return vlag;
}


// $Id$
