#!/bin/bash
PY=<CONDA>/base/envs/rl_cdftrsp/bin/python
cd <HOME>/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage25
L=run/logs; mkdir -p $L
OMP_NUM_THREADS=1 $PY -B -c "import sys; sys.argv=['x']; import s25_qm as Q; Q.plan_hash()"
echo "start $(date '+%F %T')" >> $L/driver.log
( for a in "demo triazine124 1 full" "demo triazine124 -1 full" "demo triazine124 1 isr_value" "isr_forces triazine124"; do OMP_NUM_THREADS=4 $PY -B s25_qm.py $a >> $L/lane_triazine.log 2>&1; done; echo "lane triazine done $(date '+%T')" >> $L/driver.log ) &
( for a in "demo acrylonitrile 1 full" "demo acrylonitrile -1 full" "demo acrylonitrile 1 isr_value" "isr_forces acrylonitrile" "certify_imidazole_cco"; do OMP_NUM_THREADS=4 $PY -B s25_qm.py $a >> $L/lane_acryl.log 2>&1; done; echo "lane acryl done $(date '+%T')" >> $L/driver.log ) &
( for a in "cco cyano_methyl_aminyl -1" "cco butadiene 1" "cco triazine124 1"; do OMP_NUM_THREADS=4 $PY -B s25_qm.py $a >> $L/lane_cco.log 2>&1; done; echo "lane cco done $(date '+%T')" >> $L/driver.log ) &
wait
echo "STAGE25_QM_DONE $(date '+%F %T')" >> $L/driver.log
