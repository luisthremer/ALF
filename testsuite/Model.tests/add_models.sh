#!/bin/bash
# Adds the test models of testsuite/Model.tests/models to a source tree, before "make":
#   Model.tests/add_models.sh <ALF root>
# Same way as Lowrank.tests/add_test_models.sh: the files are copied to Prog/Hamiltonians and registered through
# Prog/Hamiltonians.list.d; Prog/Hamiltonians.list itself stays unchanged.
set -e
root=${1:?usage: add_models.sh <ALF root>}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$root/Prog/Hamiltonians.list.d"
: > "$root/Prog/Hamiltonians.list.d/model_tests"
for f in "$here"/models/Hamiltonian_*_smod.F90; do
  name=$(basename "$f" _smod.F90); name=${name#Hamiltonian_}
  cp "$f" "$root/Prog/Hamiltonians/"
  echo "$name" >> "$root/Prog/Hamiltonians.list.d/model_tests"
done
