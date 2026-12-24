#!/bin/bash
# Stream the standalone modules into a separate build tree on each host.
set -eu
p=foundations/five_dimensional_model/clock_and_fall/charged_pair
o=build/field-and-observer/research
mkdir -p "$o"
sha256sum "$p/experiment.py" "$p/followup.py" "$p/polygon.py" > "$o/worker.sha256"
base="/Documents/RelativeInfinityProject/$o/$(sha256sum "$o/worker.sha256" | cut -d' ' -f1)"
run_experiment(){
    local host=$1 kind=$2 file=$3 module=$4
    tar -cf - "$p/experiment.py" "$p/followup.py" "$p/polygon.py" "$o/worker.sha256" |
    ssh -o BatchMode=yes "$host" "set -eu
        mkdir -p '$base'
        cd '$base'
        tar -xf -
        sha256sum --check --quiet '$o/worker.sha256'
        nice -n 10 python3 -BS -m foundations.five_dimensional_model.clock_and_fall.charged_pair.$module $kind" > "$o/$file.partial"
    mv "$o/$file.partial" "$o/$file.json"
    echo "$host $kind done"
}
group(){
    local host=$1 first=$2 second=$3 third=$4
    if [ "${mode}" = all ]; then
        run_experiment "$host" "$first" "$host" experiment
    fi
    if [ "${mode}" != polygon ]; then
        run_experiment "$host" "$second" "$second" followup
    fi
    run_experiment "$host" "$third" "$third" polygon
}
mode=${1:-all}
group brain-d1 geometry joint rays &
d1=$!
group brain-d2 response trace limits &
d2=$!
rc=0
wait "$d1" || rc=1
wait "$d2" || rc=1
exit "$rc"
