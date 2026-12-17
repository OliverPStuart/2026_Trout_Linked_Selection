#!/bin/bash

# Script to run stairway plot 2 for all populations

cd /workspace/home/ostuart/Software/stairway-plot-v2/stairway_plot_v2.1.1
HOME_DIR=/workspace/home/ostuart/Trout_Linked_Selection

# Make input blueprints
for INPUT in $(ls ${HOME_DIR} | grep global.sfs)
do
bash ${HOME_DIR}/Scripts/make_stairway_blueprint.sh ${HOME_DIR}/${INPUT}
done

# Make stairway input files using blueprints
for INPUT in $(ls | grep _fold.blueprint | grep -v two)
do
java -cp stairway_plot_es Stairbuilder ${INPUT}
done

