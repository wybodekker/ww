PROG		= ww
LIBDIR		= -L. -L/usr/local/lib -L/usr/lib
LIBS            = -lsimplot -lxview -lolgx -lX11 -lm
INCLUDE		= -I/usr/include -I/usr/local/include -I/usr/lib/gcc/x86_64-linux-gnu/8/include -I/usr/include/x86_64-linux-gnu
DBXFLAGS	= -g
CFLAGS  	= -g -Wall $(DBXFLAGS) -Dlinux $(INCLUDE)
CPPFLAGS  	= -g -Dlinux -Wall $(DBXFLAGS) $(INCLUDE)
LDFLAGS		= $(LIBDIR) $(LIBS)

OBJ = \
w_bridgea.o \
w_bridgeb.o \
w_set_arom.o \
w_calc_coords.o \
w_double.o \
w_doubles.o \
w_seterror.o \
w_bigrings.o \
w_insert.o \
w_prepare.o \
w_decode.o \
w_mknode.o \
w_mkring.o \
w_mkringnode.o \
w_ringcoord.o \
w_rotsubring.o \
w_setbond.o \
w_sortrings.o \
w_swapsubring.o \
w_find_hydrogen.o \
decode_wln.o \
w_dec_ring.o \
W_dec_noring.o \
W_mknode.o \
list_nodes.o \
ww.o

$(PROG): 	depend $(OBJ); cc -o $@ $(OBJ) $(LDFLAGS)
conv:		conv.o;	cc -o $@ conv.o $(LDFLAGS)
clean:		;	rm -f *.o *~ *.bak core $(PROG)
install:	;	strip $(PROG); mv -f $(PROG) $(HOME)/bin
depend:
	makedepend $(INCLUDE) *.cc
