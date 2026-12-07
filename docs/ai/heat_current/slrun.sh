#!/bin/bash
# usage: slrun.sh DIR L1 L2 BETA NT U NBINS NSWEEPS LATTICE(pi|sq) DIAG(0|1) [THREADS=1] [EXTRA FLAGS...]
# L1 x L2 sites = L1 x L2/2 unit cells of two sites (stacked in y). Run directory DIR is created.
SL=${SL:-$HOME/heatcur/SL/build/bin/superlat}
d=$1; L1=$2; L2=$3; beta=$4; nt=$5; U=$6; nb=$7; ns=$8; lat=$9; diag=${10}; thr=${11:-1}; if [ $# -ge 11 ]; then shift 11; else shift $#; fi
mkdir -p $d/RUN
if [ "$lat" = "pi" ]; then tx1=1.0; hx1=-1.0; else tx1=-1.0; hx1=1.0; fi
cat > $d/geometry.txt <<EOG
$L1 $((L2/2))
1.00000000000000000   0.00000000000000000   0.00000000000000000
0.00000000000000000   2.00000000000000000   0.00000000000000000
0.00000000000000000   0.00000000000000000   1.00000000000000000
2
0    0.00000000000000000    0.00000000000000000   0.00000000000000000
1    0.00000000000000000    0.50000000000000000   0.00000000000000000
0
0
EOG
cat > $d/hoppings.txt <<EOG
8
0 0 0 1 0 0 0 -1.0 0.0
1 0 1 1 0 0 1 -1.0 0.0
4 1 0 1 0 1 0 $tx1 0.0
5 1 1 1 0 1 1 $tx1 0.0
6 1 0 0 1 0 0 -1.0 0.0
7 1 1 0 1 0 1 -1.0 0.0
8 1 0 0 0 0 0 -1.0 0.0
9 1 1 0 0 0 1 -1.0 0.0
0
EOG
cat > $d/hubbard.txt <<EOG
6
0	-$U 0.0		 0 0		0 0 0 0 		1.0 0.0		0.0	0 0 0 0		0 0 0 0		1.0 0.0		0.0
1	 $U 0.0		 0 0		0 0 0 0 		1.0 0.0		0.0	0 0 0 1		0 0 0 1		1.0 0.0		0.0
2	-$U 0.0		 0 1		0 0 0 1 		1.0 0.0		0.0	0 0 0 1		0 0 0 1		1.0 0.0		0.0
3	-$U 0.0		 1 0		0 0 1 0 		1.0 0.0		0.0	0 0 1 0		0 0 1 0		1.0 0.0		0.0
4	 $U 0.0		 1 0		0 0 1 0 		1.0 0.0		0.0	0 0 1 1		0 0 1 1		1.0 0.0		0.0
5	-$U 0.0		 1 1		0 0 1 1 		1.0 0.0		0.0	0 0 1 1		0 0 1 1		1.0 0.0		0.0
0
EOG
# switcher_potentials flag_only_local_current hopping_X_sublat1 flag_diagonal_pairs
echo "0 0 $hx1 $diag" > $d/heat_params.txt
cd $d
$SL -QMC_openmp $thr -logs RUN -geometry_input geometry.txt -hoppings_input hoppings.txt -observablesNt $nt -observablesBeta $beta \
    -QMC $nb -QMC_Nsweeps $ns -QMC_Nsweeps_therm 100 -QMC_potentialsD hubbard.txt -QMC_ED_obs heat_params.txt -QMC_schur 3 "$@" > sl.log 2>&1
