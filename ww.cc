// ww - a C++ program for the conversion of WLN codes to connection tables
// ww reads an ident and a WLN, separated by whitespace, from standard
// input

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "decode_wln.h"
void list_nodes(char *);

void print_help(void) {
   printf("Usage: ww [-m] [-c comment] [-n name]\n");
   printf("           ^^ outputs in molfile format\n");
   printf("Input: ident 'wiswesser line notation'\n");
   printf("Outpt: a connection table\n");
   exit(0);
}

void print_molformat(Results r) {
   extern char *comment;
   int nr_of_bonds = 0;
   // count nr_of_bonds
   for (int i=0; i<r.n; i++) {
      for (int j=0; j < (r.nodes+i)->nc; j++) {
         if ( (r.nodes+i)->to[j] > i )
            nr_of_bonds++;
      }
   }
   struct tm *t;
   time_t now;
   timezone = -1*60*60;
   time(&now);
   t = localtime(&now);
   printf("%s\nWD -ww-   %02d%02d%02d%02d%02d2D2000.00000\n%s\n",
          r.wlnid,
          (t->tm_mon)+1,
          t->tm_mday,
          (t->tm_year)-100,
          t->tm_hour,
          t->tm_min,
          *r.error ? r.error : comment
         );

   printf("%3d%3d                        999 V2000\n",
          r.n,nr_of_bonds);
   for (int i=0; i<r.n; i++) {
      int charge = (r.nodes+i)->charge;
      if (charge == 4 )
         charge = 0;
      printf("%10.4f%10.4f    0.    %3s%3d\n",
             (r.nodes+i)->x*10,
             (r.nodes+i)->y*10,
             (r.nodes+i)->sym,
             charge
            );
   }
   for (int i=0; i<r.n; i++) {
      for (int j=0;j<(r.nodes+i)->nc;j++) {
         int to = (r.nodes+i)->to[j];
         if ( to > i ) {
            int o = (r.nodes+i)->order[j];
            printf("%3d%3d%3d\n", i+1, to+1, o > 30 ? o-30 : o );
         }
      }
   }
   printf("M  END\n");
}

void print_oldformat(Results r) {
   extern char *comment;
   printf("%s\n",r.wlnid);
   printf("%d 20000\n",r.n);
   printf("%s %s\n",r.wln,r.comment);
   printf("%s\n",*r.error ? r.error : comment);

   for (int i=0;i<r.n;i++) {
      printf("%-2s %1d %2d %7.0f %7.0f %1d",
             (r.nodes+i)->sym,
             (r.nodes+i)->nh,
             (r.nodes+i)->charge,
             (r.nodes+i)->x*20000,
             (r.nodes+i)->y*20000,
             (r.nodes+i)->nc );
      for (int j=0;j<(r.nodes+i)->nc;j++) {
         printf(" %3d %2d", (r.nodes+i)->to[j], (r.nodes+i)->order[j] );
      }
      printf("\n");
   }
}

void error(char *id,char *mess, int *vals, char *wln) {
   // print error messages to standard error but also to
   // standard output, so that piped
   // programs reading the connection table can detect the error
   char m[2048]="";
   sprintf(m,"Error in %s: %s WLN: %s\n",id,mess,wln);
   
   printf(m,vals[0],vals[1]);
   //fprintf(stderr,m,vals[0],vals[1]);
}

int contab(char *id, char *wln, int molfile_format ) {
   // contab prints a connection table for the WLN-code in wln.
   // Here is an example: the connection table for benzoic acid.
   // It was produced with the command: echo test qvr |ww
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

   // z, allowed_connections, charge, allowed_connections, charge, ...

   extern int debug;
   int el[][9] = {
                    {  6, 4, 0,-1, 0, 0, 0, 0, 0}, // C
                    {  7, 3, 0, 4, 1, 5, 0,-1, 0}, // N
                    { 15, 3, 0, 4, 1, 5, 0,-1, 0}, // P
                    {  8, 1,-1, 2, 0,-1, 0, 0, 0}, // O
                    { 16, 1,-1, 2, 0, 4, 0, 6, 0}, // S
                    {  9, 0,-1, 1, 0,-1, 0, 0, 0}, // F
                    { 17, 0,-1, 1, 0,-1, 0, 0, 0}, // Cl
                    { 35, 0,-1, 1, 0,-1, 0, 0, 0}, // Br
                    { 53, 0,-1, 1, 0,-1, 0, 0, 0}  // I
                 };
   int i,j,vals[2] = {0,0};
   Results r;
   r=decode_wln(id,wln);
   if (*r.error) {
      error(id,r.error,vals,wln);
      return(1);
   }
   // some final corrections - should be in the code (maybe later)

   // find valence of the atoms from charge and bonds;
   // if not correct, change either the charge or the no of hydrogens
   list_nodes("ww.cc: starting valence check");
   for (i=0;i<r.n;i++) {
      // valences can be the given value plus 0..adds times 2
      // cok is the charge that is allowed
      int charge, c, h, z;
      z = (r.nodes+i)->z;        // atomic number
      h = (r.nodes+i)->nh;       // no of attached H's
      c = (r.nodes+i)->charge;   // charge
      charge = c;                // default is what the decoder found

      int ncon = h;
      for (j=0;j<(r.nodes+i)->nc;j++) {
         if ((r.nodes+i)->to[j] >= r.n) {
            vals[0]=i; vals[1]=j;
            error(id,"Connection from atom %d to non-existing atom %d",vals,wln);
            return(1);
         }
         int o = (r.nodes+i)->order[j];
         ncon += o - (o / 10) * 10;
      }
//      // problem with T6M DHJ:
//      if ( z == 6 && ncon > 4 && h )
//         (r.nodes+i)->nh--;

//      for (int e=0; e<9; e++) {
//         if (el[e][0] == z) {
//            for (int j=1; j<9; j+=2) {
//               if (el[e][j] == ncon) {
//                  charge=el[e][j+1];
//                  break;
//               } else if (el[e][j] == -1) {
//                  charge = 9;
//                  break;
//               }
//            }
//            break;
//         }
//      }
//      if (charge == 9) {
//         error(id,"Illegal no. of connections",wln);
//         if (!debug)
//            return(1);
//         (r.nodes+i)->charge = charge;
//      }
   }
   list_nodes("ww.cc: done valence check");

   // print the connection table
   if (molfile_format) {
      print_molformat(r);
   } else {
      print_oldformat(r);
   }
   return(0);
}

int debug = 0;
int main(int argc, char **argv) {
   extern char *comment,*name;
   int molfile_format = 0;
   char id[20],wln[1024];
   int i;
   comment = name = "";
   i=1;
   while (i<argc) {
      if (argv[i][0]=='-') {
         switch(argv[i++][1]) {
            case 'd':
               debug++;
               continue;
            case 'm':
               molfile_format = 1;
               continue;
            case 'c':
               comment=argv[i];
               i++;
               continue;
            case 'n':
               name=argv[i];
               i++;
               continue;
            case 'h':
               print_help();
               continue;
            default:
               print_help();
         }
      } else {
         fprintf(stderr,"illegal argument\n");
         print_help();
      }
   }
   while(1) {
      // the id and wln are separated by 1 whitespace character
      // (tab or space). Thus the wln my start with another space,
      // which will make it an inorganic formula
      scanf("%[^\t ]%*c%[^\n]%*c",id,wln);
      //     ^id    ^  ^wln  ^newline
      //            |first tab or space 
      if ( feof(stdin) )
         break;
      contab(id,wln,molfile_format);
   }
   exit(0);
}

// $Id$
