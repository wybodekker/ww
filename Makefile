# $Id$
PROG		= ww
LIBDIR		= -L.
LIBS		= -lwiswes -lm
CFLAGS		= -g -Wall $(DBXFLAGS) 
CPPFLAGS	= -g -Wall $(DBXFLAGS) 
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

$(PROG): libwiswes.a
	cc -o $@ $(PROG).o $(LDFLAGS)
libwiswes.a: $(OBJ)
	ar rv libwiswes.a $?
	ranlib libwiswes.a
depend:
	makedepend *.cc *.h
clean:
	rm -f *~ *.o libwiswes.a
install:	;	strip $(PROG); mv -f $(PROG) $(HOME)/bin

# DO NOT DELETE THIS LINE -- make depend depends on it.

