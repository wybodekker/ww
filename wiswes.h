// program for decoding wiswesser codes 
// written by W.H. Dekker 
//            wybo@dekkerdocumenten.nl
//
// problemen:
// - spiroringen doen het niet meer, gaan wel goed in jac.c 
//   gaat ook nog goed in wiswes5, maar niet meer in wiswes6.c
//   probleem zit waarschijnlijk in het stuk na case 'l' in 
//   loopstring
// - is last wel goed gedefinieerd? Zie W_dec_noring regel 200 bv.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include "decode_wln.h"

#define TRUE 1
#define FALSE 0
#define FOR0LT(i,max)      for (i=0;i<max;i++)
#define FOR0LE(i,max)      for (i=0;i<=max;i++)
#define FOR1LE(i,max)      for (i=1;i<=max;i++)
#define TST(a,amax)        if (a>amax) { w_seterror("Tested variable out of range"); return -1; }
#define between(a,b,c)     (a>=b && a<=c)

#define WF        2          // hydrogen bonds are shorter 
#define BONDLEN   1         // standard length of bond 
#define HSYM      2          // symbolheight 
#define BONDIS    .5         // distance between double/triple bonds 
#define MAXnnode  3000       // max number of points 
#define MXnnode   MAXnnode+1 // one extra element needed 
#define MXTR      20         // max aantal plotringen 
#define MAXISO    25
#define MAXSALT   5
#define MAXCHARGE 5
#define MXRINGSIZE 21        // maximum size of a ring 
#define AVMAX     20         // max aantal vreemde getallen in een wiswesser 
#define AGMAX     200        // max aantal getallen in een wiswesser 
#define AOMAX     200        // max aantal offsets 
#define MSTR      1024
#define MSR       20         // max aantal subringen in een systeem 
#define MRE       200        // max aantal superring elementen 
#define NODEINC   200        // allocate this many extra nodes if needed

#define	NONE	0
#define	SINGLE	1
#define	DOUBLE	2
#define	TRIPLE	3
#define	AROM	4
#define	SALT	5
#define	PIBOND	6
#define	CHLT	7
#define	MR	5
#define	SYSTEM	2
#define	BRIDGE	3
#define	SPIRO	4
#define	AROMATIC	0
#define	NON_AROMATIC	1
#define	CHELAAT	2
#define	H_ATOM	1
#define	C_ATOM	6
#define	N_ATOM	7
#define	POLY	0
#define	B_ATOM	5
#define	O_ATOM	8
#define	F_ATOM	9
#define	P_ATOM	15
#define	S_ATOM	16
#define	Cl_ATOM	17
#define	Br_ATOM	35
#define	I_ATOM	53
#define	g_ATOM	107
#define	e_ATOM	108
#define	i_ATOM	109
#define	y_ATOM	114
#define	x_ATOM	113
#define	k_ATOM	116
#define	m_ATOM	112
#define	v_ATOM	115

// charge 
#define NEUTRAL 0
#define MINUS   -1
#define PLUS    1

// position in wln string
#define prev    (W_curr-1) 
#define next    (W_curr+1) 
#define pprev   (W_curr-2) 
#define nnext   (W_curr+2)
#define last    strchr("& \n",*next) // is dit wel goed??
#define first   (!W_bo) // true if we are at the start of a code or addend 

// nr of hydrogens 
#define H0      0
#define H1      1
#define H2      2
#define H3      3

// valence 
#define VAL1    1
#define VAL2    2
#define VAL3    3
#define VAL4    4
#define VAL5    5
#define VAL9    9 // for infinite 

// nr of surrounding nodes 
#define SUR0    0 // nothing will be attached any more 
#define SUR1    1
#define SUR2    2
#define SUR3    3
#define SUR4    4
#define SUR5    5

// the following struct is a mix to combine the original two Node structs (one 
// for the program part handling ringless codes and one for the program
// handling codes with rings);
// some variables have now two meaning, one for each program part.
// Their names have been sticked to those of the non-ring part and therefore 
// these names are meaningless in the other part.

typedef struct {
  int type;
  int sub;
  int sys;
  int L;
  int pp[MXRINGSIZE+2];
  int con;
  float x;
  float y;
} tring;

typedef struct {
  short L;
  short B;
  short W;
  int pp[MXRINGSIZE+3];
} ring;

typedef struct {
  int   atnr;
  char  sym[3];
  short charge;
  int   maxcon;
} atlist;

int	w_bridgea(int i,int j,int *B,int tel,int *D);
int	w_bridgeb(int i,int j,int *AA,int ap,int tel);
int	w_set_arom(int vlag);
void	w_calc_coords(int ap);
int	w_double(int r1,int r2,int *d);
int	w_doubles(int *A,int *F,int ap);
void	w_seterror(char *mess);
void	w_bigrings(tring *tr,int nr);
int	w_insert(int plaats,int atoom,int nieuw,int binding,int ap);
int	w_prepare(char *in);
int 	w_decode(void);
int	w_mknode(int ATMNR,int ct,int *bond,int mcon,int is_Y);
int	w_mkring(int spiro,char *in,int ct,int roff,int *bond,int SS);
void	w_mkringnode(int ths,int nxt,int bind,int z,int zz, int iring);
void	w_ringcoord(tring *tr,int nr);
void	w_rotsubring(int nr);
void	w_setbond(int from,int to,int bond);
int	w_sortrings(int offset);
void	w_swapsubring(int A,int B);
int	w_find_hydrogen(int *np);
char	*w_dec_ring(void);
char	*W_dec_noring(void);
void	W_mknode(int z, int order, int nh, int valence, int nsurr, int charge);
void	list_nodes(char *message);
// $Id$
