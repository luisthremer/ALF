#!/usr/bin/env python3
"""plant_sleep.py <src_dir> <slot> <microseconds>   TEMPORARY harness-check patch for a COPY of the (slot-timer patched) tree:
inserts usleep(us) right after st_tic of one slot (slot = dec | cgr | exch | meas). Never use on the baseline tree."""
import sys
d, slot, us = sys.argv[1:4]
p, anchor = {"dec": ("Prog/montecarlo/stabilisation/householder_qr/gpu_stab_mod.F90", "    call st_tic(ST_DEC)\n"),
             "cgr": ("Prog/montecarlo/stabilisation/householder_qr/gpu_stab_mod.F90", "    call st_tic(ST_CGR)\n"),
             "exch": ("Prog/montecarlo/stabilisation/householder_qr/gpu_stab_mod.F90", "    call st_tic(ST_EXCH)\n")}[slot]
t = open(d + "/" + p).read(); assert t.count(anchor) == 1, t.count(anchor)
# interface goes into the declaration part: put the call after the anchor, the interface before it is not needed with an external declaration
t = t.replace(anchor, anchor + "    call usleep_c(%s)\n" % us)
t = t.replace("  Use gpu_uprof_mod, only: st_tic", "  Use iso_c_binding, only: c_int\n  Use gpu_uprof_mod, only: st_tic", 1)
t = t.replace("Contains\n", "Contains\n", 1)
# module-level interface
t = t.replace("  Implicit none\n", "  Implicit none\n  Interface\n    Subroutine usleep_c(us) bind(C, name='usleep')\n      Import :: c_int\n      Integer(c_int), value :: us\n    End Subroutine usleep_c\n  End Interface\n", 1)
open(d + "/" + p, "w").write(t)
