"""Build a test-only Random_Wrap that exposes the exact word inputs of host draws.

Individual device walkers draw on the host. Record before midpoint conversion
(which discards 12 bits). B12 and B13 separately read back the resident kernel.
"""
from pathlib import Path
import sys


def instrument(source):
    for line in ('Stream_uniform = Philox_uniform(words)', 'Call Philox_pair(words,value,spare)'):
        if source.count(line) != 1:
            raise ValueError(f'check the draw site for {line}')
        source = source.replace(line, '''Block
          Integer :: trace_unit
          Character(64) :: trace_file
          Logical :: trace_open
          Write(trace_file,'(a,i0,a,i0)') 'draws.',this%parameter_group,'.',this%logical_id
          Inquire(file=trace_file,number=trace_unit,opened=trace_open)
          If (.not.trace_open) Open(newunit=trace_unit,file=trace_file,status='new',action='write')
          Write(trace_unit,'(5(i0,1x))') this%offset,words
       End Block
       ''' + line)
    return source


if __name__ == '__main__':
    Path(sys.argv[2]).write_text(instrument(Path(sys.argv[1]).read_text()))
