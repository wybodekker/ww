#define MXCONN    5  // max nr of connections; if you change this
                     // change initializations of empty nodes, too 

// In the Node structure, only items marked with //*... are supposed to be
// of interest for the programmer:
typedef struct {
  float x,y;         //*coordinates 
  int nc;            //*final nr of connections 
  int nh;            //*nr of H's to be attached 
  int order[MXCONN]; //*bondorders of the connections 
  int to[MXCONN];    //*nodes to which this node is bound 
  int brug[MXCONN];  // only used in the ring-handling part
  int z;             //*atomic number 
  float angle;       // angle of the attaching bond 
  int turn;          // alternates between 1 and -1, thus alternating angle increment 
                     // has another meaning in the ring-part
  int free;          // free valencies 
  int charge;        //*charge on the atom in the non-ring program part
                     // 1 if this node was coded by Y, else 0 in the ring-part
  int nsurr;         // nr of surrounding groups in the non-ring part
                     // TRUE if ring element, else FALSE in the ring-part
  int unc_charge;    // uncompensated charge on the atom in the non-ring part
	             // use as a flag in the ring-part
  char *sym;         //*while running: flag telling if the WLN-symbol was a Y
                     // (not used in ring-part). When finished: the element symbol for the node
} Node;

typedef struct {
  char *wlnid;
  char *wln;
  char *comment;
  char *error;
  int n;
  Node *nodes;
} Results;

Results	decode_wln(char *wid,char *ww);
// $Id$
