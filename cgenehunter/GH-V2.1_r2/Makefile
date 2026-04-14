.KEEP_STATE:
.SUFFIXES: .C .c .o .ln .lint .src
#.SUFFIXES:      .C $(SUFFIXES)

#For Linux and DEC Alpha, do this:
SYS= -D_SYS_OSF

#for Solaris (SunOS), do this (uncomment out this):
#SYS= -D_SYS_SOLARIS


#if above doesnt work, you might try this:
#SYS= -D_SYS_$(shell echo `uname | sed -e s/SunOS/SOLARIS/ -e s/Linux/OSF/`)


OUR_LIB= lib.o
CODE= ./
#Comment out below line and set $HOMEBIN to place executable in a different dir
HOMEBIN= ./

LIB= ./ansilib/
SRC= ./src/
SYS_LIBS= -lm

CC = gcc

#for DEC Alpha, or if you dont have gcc, comment out above and uncomment this:
#CC = cc

# (if you have gcc on the Alpha, you can leave CC=gcc)


OUTPUT_OPTION = -o $*.o

.c.o:
	$(CC) -O -fcommon -Wno-incompatible-function-pointer-types -Wno-deprecated-non-prototype -Wno-implicit-int -Wno-implicit-function-declaration -Wno-format -Wno-return-type -Wno-return-mismatch -I$(LIB) $(SYS) -c $< -o $*.o

LDLIBS =
INCLUDES = -I.

GH_OBJ = $(SRC)ghmain.o $(SRC)finalprep.o $(SRC)locprep.o \
	$(SRC)graphpro.o $(SRC)newcombo.o $(SRC)newcmds.o $(SRC)nplscore.o \
	$(SRC)pslib.o $(SRC)gh_help.o $(SRC)draw.o $(SRC)linkhet.o \
	$(SRC)twolocus.o $(SRC)chisqprob.o $(SRC)simped.o $(SRC)pair_prep.o \
	$(SRC)pair_analysis.o $(SRC)varcom.o $(SRC)tdtprep.o

X_OBJ = $(SRC)ghmain.o $(SRC)Xfinalprep.o $(SRC)Xlocprep.o \
	$(SRC)Xgraphpro.o $(SRC)newcombo.o $(SRC)newcmds.o $(SRC)nplscore.o \
	$(SRC)pslib.o $(SRC)gh_help.o $(SRC)draw.o $(SRC)linkhet.o \
	$(SRC)twolocus.o $(SRC)chisqprob.o $(SRC)simped.o

LIB_OBJ = $(LIB)memlib.o $(LIB)mathlib.o $(LIB)iolib.o $(LIB)msglib.o \
	 $(LIB)strlib.o $(LIB)shell.o  $(LIB)table.o   $(LIB)syscode.o \
	 $(LIB)eqn.o

H_FILES = \
 $(LIB)memlib.h	$(LIB)mathlib.h	$(LIB)iolib.h $(LIB)msglib.h $(LIB)strlib.h \
 $(LIB)shell.h  $(LIB)table.h   $(LIB)system.h $(LIB)misclib.h $(LIB)eqn.h \
 $(SRC)npl.h	$(SRC)pslib.h

GH_SRC = $(GH_OBJ:.o=.c)
SRCLIB= $(LIB_OBJ:.o=.c)
SRC_LN=  $(GH_OBJ:.o=.ln)
SRC_LINT=  $(GH_OBJ:.o=.lint)
LIB_LN=  $(LIB_OBJ:.o=.ln)
LIB_LINT=  $(LIB_OBJ:.o=.lint)
HELP_IN=  $(SRC)gh_help.src
HELP_SRC= $(SRC)gh_help.c

all:	gh

gh:	$(SRC)npl.h $(LIB)system.h $(OUR_LIB) $(GH_OBJ) 
	$(CC) $(GH_OBJ) $(OUR_LIB) $(SYS_LIBS) -o $(HOMEBIN)/gh

#gensim: $(LIB)system.h $(OUR_LIB) $(SRC)simmain.o $(SRC)gensim.o $(SRC)poidev.o
#	$(CC) $(SRC)simmain.o $(SRC)gensim.o $(SRC)poidev.o $(OUR_LIB) $(SYS_LIBS) -o $(HOMEBIN)/gensim
#

help:	$(HELP_SRC)

$(LIB)syscode.o:	$(LIB)syscode.c
	$(CC) -fcommon -Wno-incompatible-function-pointer-types -Wno-deprecated-non-prototype -Wno-implicit-int -Wno-implicit-function-declaration -Wno-format -Wno-return-type -Wno-return-mismatch -I$(LIB) $(SYS) $(GNU_OPT) -c $(LIB)syscode.c -o $(LIB)syscode.o

lib.o:	$(LIB_OBJ)
	ld -r $(LIB_OBJ) -o lib.o

clean:
	-rm -f *.o
	make $(EXE)

lint:	$(SRC_LN) $(SRC_LINT) $(LIB_LN) $(LIB_LINT) 
	/bin/lint -q -u $(SRC_LN) $(LIB_LN) $(SYS_LIBS) >Temp.lint
	echo "=====================================" >>Temp.lint

.c.ln:
	/bin/lint -q -u -i -I./ansilib -D_SYS_SUNOS -c $< -o $*.ln >>$*.lint

$(LIB)makehelp:		$(LIB)makehelp.o $(OUR_LIB)
	$(CC) $(LIB)makehelp.o $(OUR_LIB) $(SYS_LIBS) -o $(LIB)makehelp

$(HELP_SRC):		$(HELP_IN) $(LIB)makehelp
	$(LIB)makehelp $(HELP_IN) $(HELP_SRC) gh.help gh.ps

######################################################################
# Variables and script used for creating distribution,
#          otherwise to be ignored
#DIST_MISC= Makefile gh.sun gh.alpha xgh.sun xgh.alpha gh.help gh.ps linkloci.dat linkped.pre
DIST_MISC= Makefile gh.sun gh.alf gh.help gh.ps linkloci.dat linkped.pre INSTALL

OTHER_CODE= $(LIB)makehelp.c $(SRC)gh_help.src
TAR_ME= $(GH_SRC) $(SRC)Xfinalprep.c $(SRC)Xlocprep.c $(SRC)Xgraphpro.c $(SRCLIB) $(H_FILES) $(OTHER_CODE) $(DIST_MISC)
TAR_FILE= gh.tar
dist:
	tar cvf $(TAR_FILE) $(TAR_ME)
	gzip $(TAR_FILE)
######################################################################
