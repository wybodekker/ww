// ww - a C++ program for the conversion of WLN codes to connection tables
// Usage: you can run ww with either no or two arguments
// With no arguments you will be asked to enter one WLN code per line
//      In the connection tables produced, the WLN-identifier will then
//      be set to the line number of the WLN
// With two arguments, the first must be an identifier which will be
//      reproduced in the connection table.
//      The second argument must be the WLN code, which will have to be put
//      between quotes if it contains spaces or other OS-interpreted characters.

#include <stdio.h>
#include "decode_wln.h"

void contab(char *id,char *wln) {
// contab prints a connection table for the WLN-code in wln.
// Here is an example: the connection table for benzoic acid. 
// It was produced with the command: ww test qvr
// 
// test
// 9
// QVR
// 
// O  1  0       0       0 1   1  1
// C  0  0   17321  -10000 3   0  1   2  2   3  1
// O  0  0   34641      -0 1   1  2
// C  0  0   17321  -30000 3   1  1   8 31   4 32
// C  1  0   34641  -40000 2   3 32   5 31
// C  1  0   34641  -60000 2   4 31   6 32
// C  1  0   17321  -70000 2   5 32   7 31
// C  1  0      -0  -60000 2   6 31   8 32
// C  1  0      -0  -40000 2   7 32   3 31
// 
// The first line is WLN's id, which is here `test'. 
// 
// line 2 is the number of non-hydrogen atoms.
// line 3 is the wln (wiswesser line notation) without addenda or comments.
//        The latter are currently not treated, although I think that it
//        would not be very complicated to correct that. 
// line 4 lists the addenda. There are none in this case
// 
// The remaining lines have all the same format and there is one for each
// non-hydrogen atom. The fields have the following meanings:
// 
// field 1 is the element's symbol
// field 2 is the number of hydrogens attached to it
// field 3 is its charge. its value is often wrong
// field 4 is the x-coordinate
// field 5 is the y-coordinate
// field 6 is the number of attached non-hydrogen atoms
// field 7 is the number of the first attached atom (counted from 0)
// field 8 is the bond order of that connection. 
//         For aromatic bonds 30 has been added.
// fields 9/10, 11/12 and 13/14 are like 7/8 for the other attached atoms.

  int i,j;
  Results r;
  r=decode_wln(id,wln);
  if (*r.error) {
    fprintf(stderr,"\n\terror:\tin wln %s: %s\n\tWLN:\t%s\n",id,r.error,wln);
    return;
  } else {
    printf("%s\n",r.wlnid);
    printf("%d 20000\n",r.n);
    printf("%s\n",r.wln);
    printf("%s\n",*r.error ? r.error : r.comment);
  }
  for (i=0;i<r.n;i++) {
    printf("%-2s %1d %2d %7.0f %7.0f %1d",
           (r.nodes+i)->sym,
           (r.nodes+i)->nh,
           (r.nodes+i)->charge,
           (r.nodes+i)->x*20000,
           (r.nodes+i)->y*20000,
           (r.nodes+i)->nc );
    for (j=0;j<(r.nodes+i)->nc;j++)
      printf(" %3d %2d", (r.nodes+i)->to[j], (r.nodes+i)->order[j] );
    printf("\n");
  }
}
 
int main(int argc, char **argv) {
  char id[6],wln[256];
  int n=1;
  switch(argc) {
  case 3:
      contab(argv[1],argv[2]);
      exit(0);
  case 1:
    while (n) {
      fprintf(stderr,"------\nEnter wln no. %d: ",n);
      gets(wln);
      if (feof(stdin)) {
        fprintf(stderr,"\n");
        exit(0);
      }
      sprintf(id,"%d",n++);
      contab(id,wln);
    }
    break;
  default:
    fprintf(stderr,
      "Usage: you can run ww with either no or two arguments\n"
      "With no arguments you will be asked to enter one WLN code per line\n"
      "     In the connection tables produced, the WLN-identifier will then\n"
      "     be set to the line number of the WLN\n"
      "With two arguments, the first must be an identifier which will be\n"
      "     reproduced in the connection table.\n"
      "     The second argument must be the WLN code, which will have to be put\n"
      "     between quotes if it contains spaces or other OS-interpreted characters.\n"
    );
  }
  exit(0);
}
// $Id$
