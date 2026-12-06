#!/usr/bin/env bash
# Stairway Plot 2 on SFS simulated under the fitted moments growth model (no dip), 3 replicates, to test whether
# the 1,200-3,000-generation dip in the observed fit is a Stairway artefact (G3 review minor 20). Same blueprint
# settings as illex_baker633.blueprint (nseq 1266, L, folded, pct_training 0.67, nrand 316/632/948/1264, mu 3e-9)
# except ninput 20 (was 200) to keep compute moderate. Estimation -P${PAR:-16}.
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
D=/sietch_colab/data_share/illex/popgen_data/analysis/steps/08_demography
O=$D/stairway_null_sim; mkdir -p $O
SW=/home/ssmall/programs/stairway/stairway_plot_v2.1.1/stairway_plot_es
PY=/home/ssmall/miniforge3/envs/pggpu-main/bin/python
PAR=${PAR:-16}
for rep in ${REPS:-1 2 3}; do
  echo "[$(date)] rep $rep: simulate SFS"
  [ -s $O/sfs_rep$rep.txt ] || $PY $HERE/sim_sfs_moments_null.py $rep $O/sfs_rep$rep.txt 8
  bp=$O/null_rep$rep.blueprint
  awk -v sfs="$(cat $O/sfs_rep$rep.txt)" -v pd="$O/rep$rep" -v id="null_rep$rep" '
    /^popid:/{print "popid: " id; next} /^SFS:/{print "SFS: " sfs; next} /^project_dir:/{print "project_dir: " pd; next}
    /^ninput:/{print "ninput: 20"; next} /^plot_title:/{print "plot_title: moments_null_rep" substr(id,9); next}
    /^#/{print "#SFS simulated under the moments 2-epoch growth model (sim_sfs_moments_null.py)"; next} {print}' \
    $D/illex_baker633.blueprint > $bp
  (cd $O && java -cp $SW Stairbuilder $bp > /dev/null)
  grep 'Stairway_fold_training_testing7' $bp.sh > $O/rep$rep.est.txt
  echo "[$(date)] rep $rep: $(wc -l < $O/rep$rep.est.txt) estimations -P$PAR"
  xargs -d '\n' -P "$PAR" -I CMDLINE bash -c CMDLINE < $O/rep$rep.est.txt > $O/rep$rep.est.log 2>&1
  S2=$(grep -n '# Step 2' $bp.sh | head -1 | cut -d: -f1)
  tail -n +$S2 $bp.sh | bash > $O/rep$rep.step2.log 2>&1
  echo "[$(date)] rep $rep done: $(ls $O/rep$rep/*.final.summary 2>/dev/null)"
done
echo "[$(date)] ALL DONE"
