#!/usr/bin/env bash
# 3 policies x 2 modes x 4 instances x 3 seeds
cd "$(dirname "$0")/.."
P=/mnt/raid0/Jirong/icml/dcrsi-venv/bin/python
rm -rf results/main; mkdir -p results/main
for spec in "grid 10" "grid 14" "reg4 100" "reg4 200"; do set -- $spec; for s in 0 1 2; do for mode in adaptive oblivious; do for pol in offtree all cut; do
  OMP_NUM_THREADS=1 nohup $P -B lab/run.py --kind $1 --size $2 --seed $s --mode $mode --policy $pol \
    --max_steps 20000 --meas 25 --target 1e-3 --out results/main/$1$2_s${s}_${mode}_$pol.csv \
    > results/main/$1$2_s${s}_${mode}_$pol.log 2>&1 &
done; done; done; done
