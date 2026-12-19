#!/bin/bash
# Regenerates the secondary-studies trees (SelectedEvents + RejectedEvents, with true vertices for MC), the data/MC
# comparison plots, and the event displays for selected events and for events rejected at each selection stage
# (except stage 1, the through-going-track cut: too many events, not interesting to look at).
# Run inside the SL7 container:  source container.sh ; bash run_secondary_displays.sh [--displays-only]
#   --displays-only   skip the classifiers and the comparison plots (reuse files/SecondaryStudies_*.root)
# Logs go to logs/ in this directory.

cd /exp/lariat/app/users/epelaez || exit 1
source setup.sh > /dev/null 2>&1
cd /exp/lariat/app/users/epelaez/analysis_matt || exit 1
mkdir -p logs

if [ "$1" != "--displays-only" ]; then
    echo "[$(date)] classifiers: MC and data in parallel"
    root -l -b -q RecoClassify3Cat.cc > logs/RecoClassify3Cat.log 2>&1 &
    root -l -b -q DataClassify.cc      > logs/DataClassify.log      2>&1 &
    wait
    echo "[$(date)] classifiers done"
    for f in files/SecondaryStudies_MC.root files/SecondaryStudies_Data.root; do
        [ -s "$f" ] || { echo "ERROR: $f was not written, check logs/"; exit 1; }
    done

    # Data / MC comparison plots (secondary KE slices, coarse dE/dx vs r.r., ...)
    echo "[$(date)] SecondaryStudiesPlots"
    root -l -b -q SecondaryStudiesPlots.cc > logs/SecondaryStudiesPlots.log 2>&1
    grep -A 60 "Reco KE of secondaries in selected events" logs/SecondaryStudiesPlots.log | grep -v "Info in" > logs/SelectedKE_stats.txt
    grep -A 200 "sliced by incident pion KE" logs/SecondaryStudiesPlots.log | grep -v "Info in" > logs/SelectedKE_IncidentKE_stats.txt
fi

# Event displays: selected events by category, then rejected events by stage (2..7)
# EventDisplay(Sample, Category, Stage, NEvents, Background, Seed, OutDir, HalfW)
for sample in MC Data; do
    for cat in 0 1 2; do
        echo "[$(date)] displays: $sample selected category $cat"
        root -l -b -q "EventDisplay.cc(\"$sample\", $cat, 0, 50)" > logs/EventDisplay_${sample}_cat${cat}.log 2>&1
    done
    for stage in 2 3 4 5 6 7; do
        echo "[$(date)] displays: $sample rejected at stage $stage"
        root -l -b -q "EventDisplay.cc(\"$sample\", -1, $stage, 50)" > logs/EventDisplay_${sample}_rejected${stage}.log 2>&1
    done
done
echo "[$(date)] all done; displays in figs/SecondaryStudies/Displays/"
