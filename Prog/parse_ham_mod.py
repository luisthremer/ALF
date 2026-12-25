"""
Collection of functions for automatically parsing parameters of Hamiltonian.

Includes functions for writing subroutines read_parameters() and
write_parameters_hdf5().
"""
# pylint: disable=invalid-name
# pylint: disable=consider-using-f-string

__author__ = "Jonas Schwab"
__copyright__ = "Copyright 2022, The ALF Project"
__license__ = "GPL"

import glob


def get_ham_names_ham_files(ham_list_file):
    """Return list of Hamiltonian names and files.
    
    Also parses files in directory `ham_list_file` + '.d',
    so usually ${ALF_DIR}/Prog/Hamiltonians.list and files in
    ${ALF_DIR}/Prog/Hamiltonians.list.d
    """
    ham_list_files = [ham_list_file, *glob.glob(ham_list_file + '.d/*')]

    lines = []
    for file in ham_list_files:
        with open(file, 'r', encoding='UTF-8') as f:
            for line in f.read().splitlines():
                if not line.strip()[0] == '#':
                    lines.append(line.strip().split())

    ham_names = []
    ham_files = []
    for line in lines:
        ham_names.append(line[0])
        try:
            ham_files.append(line[1])
        except IndexError:
            ham_files.append(
                'Hamiltonians/Hamiltonian_{}_smod.F90'.format(line[0]))
    return ham_names, ham_files

def parse(filename):
    """Parse Fortran file for parameter lists.

    Each list has to start with a line containing '#PARAMETERS START#' and end
    with a line containing '#PARAMETERS END#'. The name written in the same
    line as '#PARAMETERS START#' is the namelist name.
    """
    parameters = {}
    with open(filename, 'r', encoding='UTF-8') as f:
        lines = f.readlines()

    do_parse = False
    for i, line in enumerate(lines):
        if '#PARAMETERS START#' in line:
            do_parse = True
            name_key = line.split('#PARAMETERS START#')[1].strip()
            if not name_key.isidentifier():
                raise Exception(
                    'In line {} of {}: '.format(i+1, filename) +
                    '"{}" is not a valid namelist name.'.format(name_key)
                    )
            namelist = {}
            parameters[name_key] = namelist
            continue
        if '#PARAMETERS END#' in line:
            do_parse = False
            continue
        if do_parse and '::' in line:
            par = parse_line(line)
            par_name = par.pop('name')
            namelist[par_name] = par
    # A block without parameters has no namelist (Fortran does not allow an empty one)
    return {name: namelist for name, namelist in parameters.items() if namelist}


def parse_line(line):
    """Parse single line in Fortran file for parameter."""
    parameter = {}
    dtype, rest = line.split('::', maxsplit=1)
    dtype = dtype.strip().lower()
    if '!' in rest:
        assignment, comment = rest.strip().split('!', maxsplit=1)
        assignment = assignment.strip()
        parameter['comment'] = comment.strip(' !')
    else:
        assignment = rest.strip()
        parameter['comment'] = ''
    name, value = assignment.split('=')
    # parameter['name'] = name.split('(')[0].strip()
    parameter['name'] = name.strip()
    value = value.strip()
    parameter['defined_in_base'] = dtype.startswith('!')
    if '[' in value:
        parameter['value'] = []
        for val in value.strip('[]').split(','):
            parameter['value'].append(_to_value(dtype, val))
    else:
        parameter['value'] = _to_value(dtype, value)

    return parameter


def _max_len(dictionary):
    return max(len(i) for i in dictionary)


def _dtype_name(parameter):
    if isinstance(parameter, list):
        return _dtype_name(parameter[0])
    if isinstance(parameter, bool):
        return 'logical'
    if isinstance(parameter, float):
        return 'real(dp)'
    # if isinstance(parameter, complex):
    #     return 'complex(dp)'
    if isinstance(parameter, int):
        return 'integer'
    if isinstance(parameter, str):
        return 'Character(len=64)'
    raise Exception('Error in "_dtype_name": unrecognized type')


def _convert_par_to_str(parameter):
    """Converts a given parameter value to a string that can be
    written into a parameter file.
    """
    if isinstance(parameter, list):
        pars = [_convert_par_to_str(p) for p in parameter]
        return '[{}]'.format(', '.join(pars))
    if isinstance(parameter, bool):
        if parameter:
            return '.true.'
        return '.false.'
    if isinstance(parameter, float):
        if 'e' in '{}'.format(parameter):
            return '{}'.format(parameter).replace('e', 'd')
        return '{}d0'.format(parameter)
    # if isinstance(parameter, complex):
    #     return '({}, {})'.format(_convert_par_to_str(parameter.real),
    #                              _convert_par_to_str(parameter.imag))
    if isinstance(parameter, int):
        return '{}'.format(parameter)
    if isinstance(parameter, str):
        return '"{}"'.format(parameter)

    raise Exception('Error in "_convert_par_to_str": unrecognized type')


def create_read_write_par(filename, parameters, ham_name):
    """Write subroutines read_parameters() and write_parameters_hdf5()."""
    INDENT = 9     # Number of indentation spaces
    LINE_MAX = 70  # Maximal line length
    TEMPLATE = """! This file is automatically generated by parse_ham.py
! Please note that all manual changes will be overwritten during compilation!
! Supplies subroutine for automatically reading and writing the parameters of "##HAM_NAME##"

      Subroutine read_parameters()
         use iso_fortran_env, only: error_unit
         use runtime_error_mod, only: Check_finite_parameter, Check_namelist_read
         Use comm_mod, only: comm_rank, comm_size, comm_world_rank, comm_bcast
         Use program_variant_mod, only: Tempering_folder
         Implicit none

         !Local variables
         integer            :: ierr, unit_para
         Character (len=64) :: file_info, file_para
         Character (len=256) :: iomsg
         Integer, parameter :: dp = kind(0.d0)

         ##NAMELIST##

         Integer        :: igroup, irank_g
         irank_g = comm_rank(Group_Comm)
         igroup  = comm_world_rank()/comm_size(Group_Comm)

         ##PARAMETER_DEF##
         If (Irank_g == 0 ) then
            file_para = Tempering_folder(igroup)//"parameters"
            file_info = Tempering_folder(igroup)//"info"

            !Read in parameters
            OPEN(NEWUNIT=unit_para, FILE=file_para, STATUS='old', ACTION='read', IOSTAT=ierr)
            IF (ierr /= 0) THEN
               WRITE(error_unit,*) 'unable to open <parameters>', ierr
               Call Terminate_on_error(ERROR_FILE_NOT_FOUND,__FILE__,__LINE__)
            END IF
            ##READ_VAR##
            close(unit_para)
            ! Stop on NaN or Inf in a real parameter (KNOWN_ISSUES.md, P2.8 input fuzzing)
            ##CHECK_FINITE##

         Endif
         !Broadcast parameters to all MPI tasks (no-op without MPI)
         ##BCAST##

      end subroutine read_parameters


      Subroutine write_parameters_hdf5(filename)
         Use io_adapter_mod, only: io_params_open, io_params_namelist, io_params_attr, io_params_close
         Implicit none

         Character (len=64), intent(in) :: filename

         call io_params_open(filename)

         ##TEST_ATTRS##

         call io_params_close()

      end Subroutine write_parameters_hdf5


      Subroutine model_identity(text, ok)
         Use identity_text_mod, only: Identity_add
         Implicit none

         Character (len=:), allocatable, intent(out) :: text
         Logical, intent(out) :: ok

         text = 'ham=##HAM_NAME##'//new_line('a')
         ##IDENTITY##
         ok = .true.

      end Subroutine model_identity
"""

    f = open(filename, 'w', encoding='UTF-8')
    for line in TEMPLATE.splitlines(keepends=True):
        if '##NAMELIST##' in line:
            for nlist_name, nlist in parameters.items():
                s = '{}NAMELIST /{}/  '.format(INDENT*' ', nlist_name)
                for par_name in nlist:
                    par_name = par_name.split('(')[0]
                    if len(s) < LINE_MAX:
                        s = '{}{}, '.format(s, par_name)
                    else:
                        f.write('{}&\n'.format(s))
                        s = '{}     &     {}, '.format(INDENT*' ', par_name)
                f.write(s[:-2]+'\n')
        elif '##PARAMETER_DEF##' in line:
            for nlist_name, nlist in parameters.items():
                f.write('{}!Parameters {}\n'.format(INDENT*' ', nlist_name))

                names_len = _max_len(nlist)
                # dtypes_str = [_dtype_name(par['value']) for
                #               par_name, par in nlist.items()]
                # dtypes_len = _max_len(dtypes_str)
                pars_str = [_convert_par_to_str(par['value']) for
                            par_name, par in nlist.items()]
                pars_len = _max_len(pars_str)
                # comments = [par[1] for par_name, par in nlist.items()]
                # for i in range(len(nlist)):

                for par_name, par in nlist.items():
                    # s = '{}{} :: {} = {} !'.format(
                    #     INDENT*' ',
                    #     _dtype_name(par['value']).ljust(dtypes_len),
                    #     par_name.ljust(names_len),
                    #     _convert_par_to_str(par['value']).ljust(pars_len)
                    #     )
                    s = '{}{} = {} !'.format(
                        INDENT*' ',
                        par_name.ljust(names_len),
                        _convert_par_to_str(par['value']).ljust(pars_len)
                        )
                    comment = par['comment'].split(' ')
                    comment_indent = min(40, len(s)-2)
                    for word in comment:
                        if len(s) < LINE_MAX:
                            s = '{} {}'.format(s, word)
                        else:
                            f.write('{} \n'.format(s))
                            s = '{} ! {}'.format(comment_indent*' ', word)
                    f.write(s)
                    f.write('\n')
        elif '##READ_VAR##' in line:
            for nlist_name, nlist in parameters.items():
                f.write('{}   REWIND(unit_para)\n'.format(INDENT*' '))
                s = '{}   READ(unit_para, NML={}, IOSTAT=ierr, IOMSG=iomsg)\n'.format(
                    INDENT*' ', nlist_name)
                f.write(s)
                f.write('{}   CALL Check_namelist_read(ierr, iomsg, file_para, "{}", __FILE__, __LINE__)\n'.format(
                    INDENT*' ', nlist_name))

        elif '##CHECK_FINITE##' in line:
            for nlist_name, nlist in parameters.items():
                for par_name, par in nlist.items():
                    if _dtype_name(par['value']) == 'real(dp)':
                        name = par_name.split('(')[0]
                        f.write('{}   CALL Check_finite_parameter([{}], "{}", "{}")\n'.format(
                            INDENT*' ', name, nlist_name, name))
        elif '##BCAST##' in line:
            fstring = '{}call comm_bcast({}, Group_Comm)\n'
            for nlist_name, nlist in parameters.items():
                for par_name, par in nlist.items():
                    f.write(fstring.format(INDENT*' ', par_name.split('(')[0]))
        elif '##IDENTITY##' in line:
            for nlist_name, nlist in parameters.items():
                for par_name in nlist:
                    name = par_name.split('(')[0]
                    f.write('{}call Identity_add(text, "p:{}.{}", &\n{}     & {})\n'.format(
                        INDENT*' ', nlist_name.lower(), name.lower(), INDENT*' ', name))
        elif '##TEST_ATTRS##' in line:
            for nlist_name, nlist in parameters.items():
                f.write('{}call io_params_namelist("{}")\n'.format(INDENT*' ', nlist_name.lower()))
                for par_name, par in nlist.items():
                    s = '{}call io_params_attr("{}", "{}", {})\n'.format(
                        INDENT*' ', nlist_name.lower(), par_name.lower(), par_name
                        )
                    f.write(s)
        else:
            f.write(line.replace('##HAM_NAME##', ham_name))
    f.close()


def _to_value(dtype, value):
    if 'real' in dtype:
        return float(value.replace('d', 'e').replace('D', 'e'))
    # if 'complex' in dtype:
    #     tmp = value.strip('()').split(',')
    #     if not len(tmp) == 2:
    #         raise Exception(
    #             '"{}", "{}" cannot be mapped to complex'.format(dtype, value))
    #     return complex(float(tmp[0]), float(tmp[1]))
    if 'integer' in dtype:
        return int(value)
    if 'character' in dtype:
        return value.strip('"\'')
    if 'logical' in dtype:
        if 't' in value or 'T' in value:
            return True
        if 'f' in value or 'F' in value:
            return False

        raise Exception(
            '"{}" can not be mapped to bool.'.format(value))

    raise Exception('"{}" can not be mapped to a type'.format(dtype))

