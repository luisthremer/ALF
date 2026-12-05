OBJS=zgeqr2.o zgeqrf.o zlarf.o zlarfb.o zlarfg.o zlarft.o zung2r.o zungqr.o  zlapmr.o

# sources may sit in any sub-folder of Libraries/ (found through VPATH); objects and libqrref.a stay here
VPATH := $(shell find .. -type d ! -path '*/.*')

all: $(OBJS)
	ar -r libqrref.a $(OBJS)

%.o: %.f
	$(ALF_FC) -c $(ALF_FLAGS_QRREF) -o $@ $<

clean: 
	rm -f $(OBJS) libqrref.a
