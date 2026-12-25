#!/usr/bin/env python3
"""Reject implicit walker selection in free-form Fortran (#360).

Check persistent state and direct subscripts, including USE ONLY renames.
A component in an owner type, an automatic local or an explicit argument
is not itself a selector. This is a source rule, not a Fortran compiler.
Indirect data flow, preprocessing, lifetimes and device leases need review.
"""
from pathlib import Path
import re
import sys

RETIRED = re.compile(r"\b(?:walker_(?:activate|deactivate|select|release|group_enter|group_leave)"
                     r"|group_(?:select|release|fields_mod)|fields_(?:lend|return))\b")
SELECTOR = re.compile(r"(?:current|active|selected)_?(?:walker|mirror|nsigma|lane)(?:_?(?:id|index|ptr))?$")
STATE = set("""
    qmc_walker_t fields field_view_t g_mirror_t legacy_rng_t legacy_draw_t rng_state_t philox_t philox_state_t
    walker_report_t control_stats_t local_update_t lowrank_state_t update_counts_t
    measure_workspace tau_workspace cgr_workspace group_ctx_t walker_group_t device_workspace
    observable_set observable_owner langevin_hmc_type decision_event_t trace_event_t
""".split())
DECL = re.compile(r"^(?:(?:type|class)\s*\(\s*(\w+)\s*\)|"
                  r"(?:integer|logical|real|complex|double\s+precision)\b"
                  r"(?:\s*\((?:[^()]|\([^()]*\))*\)|\*\d+)?)(.*)")
START = re.compile(r"^(?!end\b)(?:(?:module|pure|impure|elemental|recursive|non_recursive)\s+)*"
                   r"(?:(?:logical|integer|real|complex|type|character)\b(?:\s*\((?:[^()]|\([^)]*\))*\))?\s+)?"
                   r"(?:subroutine|function|program)\s+\w+")
# Remove quoted text before comments and semicolon splitting. Doubled
# delimiters are part of the same string, including a literal '!'.
TEXT = re.compile(r"""'[^']*(?:''[^']*)*'|"[^"]*(?:""[^"]*)*"|!.*""")
# Leave subscripts in the input so a call containing w(i) still checks i.
INDEX = re.compile(r"(?<![%\w])(\w+)\s*\((?=((?:[^()]|\([^()]*\))*)\))")
ALIAS = re.compile(r"(?<![%\w])(\w+)\s*(?:\((?:[^()]|\([^()]*\))*\)\s*)?=>\s*(\w+)\b(.*)")


def statements(path):
    pending = ""
    for number, line in enumerate(path.read_text(errors="replace").splitlines(), 1):
        line = line.strip().lower()
        if line.startswith("#"):
            continue
        thread = re.match(r"!\$omp\s+threadprivate\s*\(([^)]*)\)", line)
        if thread:
            yield number, "save :: " + thread[1]
            continue
        line = TEXT.sub("", re.sub(r"^!\$\s+", "", line)).rstrip()
        if not line:
            continue
        if not pending:
            start = number
        pending += line.lstrip("&")
        if pending.endswith("&"):
            pending = pending[:-1]
            continue
        for statement in pending.split(";"):
            if statement.strip():
                yield start, statement.strip()
        pending = ""


def variables(names):
    """Split a declaration without treating dimensions or call arguments as names."""
    depth = start = 0
    for i, char in enumerate(names + ","):
        if char == "," and not depth:
            part = names[start:i].strip()
            name = re.match(r"\w+", part)
            if name:
                yield name[0], "=" in part
            start = i + 1
        depth += (char == "(") - (char == ")")


class Scope:
    def __init__(self, path, parent=None, module=False, header=""):
        self.path, self.parent, self.module = path, parent, module
        self.arguments = set()
        procedure = START.match(header)
        if procedure:
            # A blanket SAVE does not apply to dummy arguments.
            args = re.match(r"\s*\(([^)]*)\)", header[procedure.end():])
            if args:
                self.arguments.update(re.findall(r"\w+", args[1]))
        self.saved = set()
        self.save_all = False
        self.declared = {}
        self.imports = {}
        self.code = []

    def add(self, line, text):
        if re.match(r"^save\b", text):
            names = text[4:].lstrip(" :")
            self.save_all |= not names
            self.saved.update(name for name, _ in variables(names))
            return
        if text.startswith("data "):
            self.saved.update(name for name, _ in variables(text[5:].split("/")[0]))
            return
        if text.startswith("common "):
            self.saved.update(name for name, _ in variables(re.sub(r"/[^/]*/", " ", text[7:])))
            return
        used = re.match(r"use\s*(?:,\s*non_intrinsic\s*)?(?:::)?\s+(\w+)\s*,\s*only\s*:(.*)", text)
        if used:
            for item in used[2].split(","):
                local, _, original = item.partition("=>")
                self.imports[local.strip()] = used[1], (original or local).strip()
            return
        decl = DECL.match(text)
        if decl:
            attrs, sep, names = decl[2].partition("::")
            if not sep:
                names, attrs = attrs, ""
            kind = decl[1]
            scope = self
            while scope and kind:
                if kind in scope.imports:
                    kind = scope.imports[kind][1]
                    break
                scope = scope.parent
            for name, initialized in variables(names):
                self.declared[name] = (line, kind, "parameter" in attrs)
                if initialized or "save" in attrs:
                    self.saved.add(name)
            return
        self.code.append((line, text))

    def persistent(self, name):
        return self.module or (self.save_all and name not in self.arguments) or name in self.saved

    def lookup(self, name, modules):
        """Return the declared type and whether the name has mutable static storage."""
        scope = self
        while scope:
            if name in scope.declared:
                _, kind, const = scope.declared[name]
                return kind, not const and scope.persistent(name)
            if name in scope.imports:
                source, original = scope.imports[name]
                owner = modules.get(source)
                if owner and original in owner.declared:
                    _, kind, const = owner.declared[original]
                    return kind, not const
                break
            scope = scope.parent
        return None, False

    def check(self, modules):
        for name, (line, kind, const) in self.declared.items():
            # A directory for *all* owners, indexed by explicit logical ID.
            # Check its subscripts below, like those of any other owner array.
            if (self.path == "Prog/model/Hamiltonian_main_mod.F90" and self.module
                    and name == "owner_directory" and kind == "observable_owner"):
                continue
            if not const and self.persistent(name) and (kind in STATE or SELECTOR.fullmatch(name)):
                yield f"{self.path}:{line}: persistent walker state or selector {name}"
        for line, text in self.code:
            for array, expr in INDEX.findall(text):
                kind, _ = self.lookup(array, modules)
                if kind not in STATE and array not in ("walkers", "group", "lanes"):
                    continue
                for index in re.findall(r"(?<![%\w])\w+", expr):
                    if self.lookup(index, modules)[1]:
                        yield f"{self.path}:{line}: persistent index {index} selects {array}"
            match = ALIAS.search(text)
            if match:
                target, source, rest = match.groups()
                if self.lookup(target, modules)[1] and (self.lookup(source, modules)[0] in STATE
                        or re.search(r"%\s*(?:sigma|logical_id|rng|updates|report|device)\b", rest)):
                    yield f"{self.path}:{line}: persistent alias {target} to walker state"


def findings(root):
    root = Path(root)
    errors, scopes, modules = [], [], {}
    for folder in ("Prog", "Libraries"):
        for path in sorted((root / folder).rglob("*")):
            if path.suffix.lower() not in (".f90", ".inc") or not path.is_file():
                continue
            relative = path.relative_to(root).as_posix()
            scope = Scope(relative)
            scopes.append(scope)
            component = submodule = False
            for line, text in statements(path):
                old = RETIRED.search(text)
                if old:
                    errors.append(f"{relative}:{line}: retired interface {old[0]}")
                if re.match(r"^end\s*type\b", text):
                    component = False
                elif re.match(r"^type(?!\s+is\b)(?:\s*,[^:]+)?\s*(?:::|\s+\w+)", text) and not re.match(r"type\s*\(", text):
                    component = True
                elif component:
                    continue
                elif re.match(r"^end(?:\s*(?:module|submodule|subroutine|function|program|procedure)\b.*)?$", text):
                    scope = scope.parent or scope
                elif START.match(text) or (submodule and re.match(r"^module\s+procedure\s+\w+$", text)):
                    scope = Scope(relative, scope, header=text)
                    scopes.append(scope)
                elif re.match(r"^(?:module\s+(?!procedure\b)|submodule\s*\()", text):
                    submodule = text.startswith("submodule")
                    scope = Scope(relative, scope, module=True)
                    scopes.append(scope)
                    modules[text.split()[-1]] = scope
                else:
                    scope.add(line, text)
    for scope in scopes:
        errors.extend(scope.check(modules))
    return sorted(set(errors))


if __name__ == "__main__":
    problems = findings(sys.argv[1] if len(sys.argv) > 1 else ".")
    for problem in problems:
        print(problem)
    sys.exit(bool(problems))
