// __________ w_prepare __________
// prepare the wln for decoding
// return the length of the converted wln

#include "wiswes.h"
#include <string.h>
#include <ctype.h>
int w_prepare(char *in) {
   extern atlist ATOM[];
   extern int w_EL[AVMAX];
   extern int w_GT[AGMAX];
   extern int w_OF[AOMAX];
   extern int	debug;
   extern char w_wln[MSTR];
   int i,j,t,c;
   int l,length,v=0,g=0,o=0,fusie=0;
   char temp[3],*p;

   if (debug) fprintf(stderr,"Call: w_prepare\n");
   for (i=0;i<MSTR;i++)
      in[i]=0; // for debug purposes only
   length=strlen(strcpy(in,w_wln));

   // replace hyphenated atomic symbols and numbers:

   FOR0LT(i,length) {
      if (in[i]=='-') {
         p=in+i+1;
         l=0;
         l=strchr(p,'-')-p;
         if (l==1 || l==2) {
            strncpy(temp,in+i+1,l);
            temp[l]='\0'; // temp is what was between -'s
         { if (isalpha(*temp)) {
                  temp[l-1]-='A'-'a';
                  if (strstr("Ka|Yt|Wo|Va|Ur",temp))
                     temp[1]='\0';
                  t=0;
                  FOR0LT(j,110) if (!strcasecmp(temp,ATOM[j].sym)) {
                     t=j;
                     break;
                  }
                  w_EL[v++]=t;
                  in[i]='v';
                  strcpy(in+i+1,in+i+2+l);
                  length-=(l+1);
               } else if (isdigit(*temp)) {
                  w_GT[g++]=(in[i+1]-'0')*10+in[i+2]-'0'; // l should be 2 here
                  in[i]='g';
                  strcpy(in+i+1,in+i+4);
                  length-=3;
               }
            }
         }
      } else if (isdigit(in[i])) {
         w_GT[g++]=in[i]-'0';
         in[i]='g';
      }
   }

   // if wln starts with 'W', like WN... or WS... move it to get NW... or SW..
   if (*in=='W') {
      *in=*(in+1);
      *(in+1)='W';
   }

   // replace locants:
   FOR0LT(i,length) {
      if ((fusie || isspace(in[i])) && isalpha(in[i+1])) {
         if (!strncmp(in+i," g",2)) {
            w_seterror("multicyclic point or multiplier: not handled yet");
            return -1;
         }
         int l = in[i+1];
         if (l == 'X' || l  == 'Y' || l == 'Z') {
            w_seterror("uncertainty locants X, Y, Z, not handled yet");
            return -1;
         }
         w_OF[o]=in[i+1]-'A'+1;
         in[i+1]='o';
         l=0;
         while(in[i+l+2]=='&') {
            w_OF[o]+=23;
            l++;
         }
         while(in[i+l+2]=='-' && in[i+l+3]!='&' && !isspace(in[i+l+3])) {
            w_OF[o]+=69;
            l++;
         }
         if (l)
            strcpy(in+i+2,in+i+2+l);
         length-=l;
         o++;
      }
      if (in[i]=='o' && (isspace(in[i+1]) ||
                         in[i+1]=='T' ||
                         in[i+1]=='&')
         )
         in[i]='b';                                  // brug of ringoffset
      if (in[i]=='o' && in[i+1]=='-' && in[i+2]=='&') // spiro punt
      { in[i]='s';
         strcpy(in+i+1,in+i+3);
         length-=2;
      }
      if (in[i]=='o' && in[i+1]=='-' && isspace(in[i+2])) // ring offset punt
      { in[i]='r';
         strcpy(in+i+1,in+i+2);
         length--;
      }
      if (in[i]=='U' && in[i+1]=='U') {
         in[i]='#';
         strcpy(in+i+1,in+i+2);
         length--;
      }
      if (isspace(in[i]) && in[i+1]=='g')
         fusie=1; // fusie punt
      if (isspace(in[i]))
         fusie=0; // spatie is einde fusie punt
   }

   // zoek begin en end van ringstructuren

   if (strchr("DTL",*in))
      for (i=1; i<length; i++) {
         c=i-1;
         if (c==0 || (c && !isspace(in[c-1])) )
            if ( (in[c]=='L'|| in[c]=='D'|| in[c]=='T')
                  &&
                  (isspace(in[i]) || in[i]=='g')
               ) {
               for (j=i; j<(int)strlen(in); j++) {
                  if (isspace(in[j-1]) && in[j]=='g') {
                     j++;
                     while(!isspace(in[-1+j++]))
                        ;
                  }
                  if (!isspace(in[j-1]) && in[j]=='J') {
                     in[c]=in[c]-'A'+'a';
                     in[j]='j';
                     i=j;
                     break;
                  }
               }
            }
      }
   return length;
}
// $Id$
