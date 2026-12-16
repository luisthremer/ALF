OBJS=zgeqr2.o zgeqrf.o zlarf.o zlarfb.o zlarfg.o zlarft.o zung2r.o zungqr.o  zlapmr.o

# Build output (issue #304): libqrref.a goes to build/lib/ (not tracked)
LIBDIR := ../../build/lib
LIB := $(LIBDIR)/libqrref.a

# sources may sit in any sub-folder of Libraries/ (found through VPATH); objects stay here
VPATH := $(shell find .. -type d ! -path '*/.*')

all: $(LIB)

$(LIBDIR):
	mkdir -p $@

$(LIB): $(OBJS) | $(LIBDIR)
	ar -r $@ $(OBJS)

%.o: %.f
	$(ALF_FC) -c $(ALF_FLAGS_QRREF) -o $@ $<

clean: 
	rm -f $(OBJS) $(LIB) libqrref.a
