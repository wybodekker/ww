// make node
#include "wiswes.h"
void W_mknode(int z,             // atomic number
              int order,                       // order of the bond connecting this node to the tree
              int nh,                          // number of hydrogens attached to the node
              int valence,                     // valence of the node (-CH< : 4)
              int nsurr,                       // number if drawn connections (-CH< : 3)
              int charge                       // charge on the attached node
             ) {
   extern Node  *W_Max;
   extern int   W_bo;
   extern int   W_initial;
   extern char  *W_curr;
   extern int   W_size;
   extern float W_xmax;
   extern Node  *W_Lst;
   extern Node  *W_Nde;
   extern Node  *W_Tgt;
   extern Node  W_Emp;
   extern int	debug;
   int found,turn,nc,tcharge;
   float angle;
   int aromatic;

   // dang[nsurr-2][nc-1] is the angle increment of the new bond
   // relative to the angle of the point of attachment
   //       nsurr=    2    3   4    5
   int dang[4][4]={{  0,  60, 90, 108},   // nc=1
                   { 60, -60,-90,  36},   // nc=2
                   { 90, -90,  0, -36},   // nc=3
                   {108,  36,-36,-108}};  // nc=4

   if (debug > 1) fprintf(stderr,"Call: W_mknode(z=%d order=%d nh=%d valence=%d nsurr=%d charge=%d)\n",
                                                 z,    order,  nh,   valence,   nsurr,  charge);
   ++W_Lst;
   if (W_Lst==W_Max) {
      W_size+=NODEINC;
      W_Nde=(Node *)realloc(W_Nde,W_size*sizeof(Node));
      W_Max=W_Nde+W_size;
      W_Lst=W_Nde+W_size-NODEINC;
   }
   aromatic=order-(order%30);    // aromatic bonds are order 31 or 32
   // so aromatic:= 0 or 30
   order-=aromatic;              // convert to 1 or 2
   *W_Lst=W_Emp;
   W_Lst->z=z;
   // don't set it to W_curr as its contents will change
   W_Lst->sym=(*W_curr=='Y') ? (char *)"Y" : (char *)"";
   W_Lst->charge=W_Lst->unc_charge=charge;
   W_Lst->nh=nh;
   W_Lst->nsurr=nsurr;
   W_Lst->free=valence-nh-order;

   if (W_initial) {
      // set initital bond order
      W_bo=SINGLE;
      W_initial=0;
      return;                    // nothing to connect for the first node
   }

   if (!order && !charge) {
      // nothing to connect, just start neutral addend to the right
      W_Lst->x=W_xmax+1;
      W_xmax++;
      W_Lst->y=0;
      return;
   }

   // now find out where this node must be attached to:
   // if order>0 then we look back in the tree for a node with free valencies
   //   ( and we are in trouble if
   //     - we don't find it or
   //     - we find it but it does'nt have enough valencies free
   //   )
   // else ( charge>0 ) we look back in the tree for a node withs
   //                   uncompensated charge
   //   ( the following can happen
   //     - we don't find an opposite charge - we are in trouble
   //     - we find an opposite charge of equal magnitude -
   //       ok, neutralize it and ready
   //     - we find an opposite charge of larger magnitude -
   //       ok, decrement it and ready
   //     - we find an opposite charge of smaller magnitude -
   //       ok, neutralize it
   //       and continue looking for other charges
   //  )

   found=0;                      // flag testing for successful search
   if (order) {
      for (W_Tgt=W_Lst-1;W_Tgt>=W_Nde;W_Tgt--) {
         if (W_Tgt->free) {
            if (W_Tgt->free<order)
               if (*(W_Tgt->sym)=='Y' && order==2) {
                  // if we are connecting a double bond to a Y then there is
                  // no problem, as an H can be removed (see later)
               } else {
                  w_seterror("bond order>free valencies");
                  return;
               }
            found=1;
            break;      // OK - target found
         }
      }
   }                             // since charge is non-zero
   else {
      for (W_Tgt=W_Lst-1;W_Tgt>=W_Nde;W_Tgt--) {
         tcharge=W_Tgt->unc_charge;
         if (tcharge*charge<0) { // if charges are opposite
            // if target hasn't enough charge
            if (abs(charge)>abs(tcharge)) {
               // then lower charge being added
               charge+=tcharge;
               // and neutralize the node
               W_Tgt->unc_charge=0;
            }                    // if the charges are equal
            else if (charge==-tcharge) {
               charge=tcharge=   // then neutralize both charges
                         W_Tgt->unc_charge=0;
               found=1;
               break;   // and don't look for more
            }                    // if the node has excess charge
            else {
               // then lower the charge of the node
               W_Tgt->unc_charge+=charge;
               charge=0;         // neutralize the incoming charge
               found=1;
               break;   // and, again, don't look for more
            }
         }
      }
   }
   if (!found) {
      w_seterror("error in wln code");
      return;
   }

   angle =W_Tgt->angle;
   turn  =W_Tgt->turn;
   nsurr =W_Tgt->nsurr;
   nc    =W_Tgt->nc;
   W_Lst->angle=angle-turn*dang[nc+(W_Tgt-W_Nde?0:1)-1][nsurr-2];
   W_Lst->turn=aromatic?turn:-turn;
   if (charge) {
      if (!charge+W_Tgt->unc_charge)
         W_Tgt->unc_charge=W_Lst->unc_charge=0;
      else
         W_Lst->unc_charge=charge;
   }
   W_Lst->x=W_Tgt->x+cos(W_Lst->angle*M_PI/180);
   W_Lst->y=W_Tgt->y+sin(W_Lst->angle*M_PI/180);
   W_Tgt->to[nc]=W_Lst-W_Nde;
   W_Tgt->order[nc]=order+aromatic;
   W_Tgt->nc++;
   W_Tgt->free-=order;
   if (order==2)
      if ((*W_Tgt->sym)=='Y') {     // Y is special since when we made it we did'nt
         // know whether it would later be connected to
         W_Tgt->nh--;
         W_Tgt->free++;             // a double bond. So we check here
      }
   W_Lst->to[W_Lst->nc]=W_Tgt-W_Nde;
   W_Lst->order[W_Lst->nc]=order+aromatic;
   W_Lst->nc++;
   if (W_Lst->x>W_xmax)
      W_xmax=W_Lst->x;
   W_bo=SINGLE;
}


// $Id$
