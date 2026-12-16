# Build output (issue #304): objects go to build/obj/lib/qrref/, libqrref.a to build/lib/ (not tracked)
LIBDIR := ../../build/lib
OBJDIR := ../../build/obj/lib/qrref
LIB := $(LIBDIR)/libqrref.a
OBJS := $(addprefix $(OBJDIR)/,zgeqr2.o zgeqrf.o zlarf.o zlarfb.o zlarfg.o zlarft.o zung2r.o zungqr.o  zlapmr.o)

# sources may sit in any sub-folder of Libraries/ (found through VPATH)
VPATH := $(shell find .. -type d ! -path '*/.*')

# objects and the archive that a build from before build/ left here (never tracked), removed before the first compile
LEGACY_OUT := $(wildcard *.o libqrref.a)

all: $(LIB)

ifneq ($(strip $(LEGACY_OUT)),)
LEGACY := legacy_out
.PHONY: legacy_out
legacy_out:
	find . -maxdepth 1 -type f \( -name '*.o' -o -name libqrref.a \) -exec rm -f {} +
endif

$(LIBDIR) $(OBJDIR):
	mkdir -p $@

$(LIB): $(OBJS) | $(LIBDIR)
	ar -r $@ $(OBJS)

$(OBJDIR)/%.o: %.f | $(OBJDIR) $(LEGACY)
	$(ALF_FC) -c $(ALF_FLAGS_QRREF) -o $@ $<

clean: 
	rm -rf ../../build/obj/lib/qrref
	rm -f $(LIB)
	find . -maxdepth 1 -type f \( -name '*.o' -o -name libqrref.a \) -exec rm -f {} +
