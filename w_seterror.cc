// __________ w_seterror __________

#include "wiswes.h"
void w_seterror(char *mess) {
   extern int w_bad;
   extern char *w_error;
   w_error=mess;
   w_bad=TRUE;
}

// $Id$
