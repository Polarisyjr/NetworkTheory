#!/usr/bin/env bash
# scaling: policies all/cut, both modes, 2 seeds, grid k=8..20, reg4 n=64..512
cd "$(dirname "$0")/.."
P=/mnt/raid0/Jirong/icml/dcrsi-venv/bin/python
mkdir -p results/scale
for spec in "grid 8" "grid 12" "grid 16" "grid 20" "reg4 64" "reg4 128" "reg4 256" "reg4 512"; do set -- $spec
 for s in 0 1; do for mode in adaptive oblivious; do for pol in all cut; do
  OMP_NUM_THREADS=1 nohup $P -B lab/run.py --kind $1 --size $2 --seed $s --mode $mode --policy $pol \
    --max_steps 60000 --meas 50 --target 1e-2 --out results/scale/$1$2_s${s}_${mode}_$pol.csv \
    > results/scale/$1$2_s${s}_${mode}_$pol.log 2>&1 &
 done; done; done; done
