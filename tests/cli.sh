#!/bin/sh
# Run from the repository root. Tests write to a throwaway directory.
set -eu
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
export BRVB_RESULTS_DIR="$d"
reject() {
    if "$@" >"$d/bad.log" 2>&1; then
        echo "Unexpected success for $*" >&2
        exit 1
    fi
}
reject ./bin/broaden F04 BRVB zz 0 6 0.002
reject ./bin/broaden F06 SBMFT xyz 0.08 6 0.002
reject ./bin/broaden F04 FGRPA mp 0.08 6 0.002
reject ./bin/broaden F09 BRVB zz 0.05 3 0.01 2
reject ./bin/broaden F08 BRVB zz 0.05 3 0.01 8
reject ./bin/broaden F04 BRVB zz NaN 6 0.002
reject ./bin/broaden F08 BRVB mp 0.08 6 0.000001
reject ./bin/measure-ground 9
reject ./bin/1dchain-grpa 1 32 31
reject ./bin/1dchain-grpa 5
reject ./bin/2dsquare-grpa 12 0 32 1
reject ./bin/1dchain-fgrpa 16 0
reject ./bin/1dchain-l30-grpa 2
for chan in mp zz dot; do
    ./bin/broaden F04 BRVB "$chan" 0.08 6 0.02
done
# Test every intensity, not just the first row at q=0 (which vanishes).
paste "$d/F04_BRVB_mp_custom.dat" "$d/F04_BRVB_zz_custom.dat" "$d/F04_BRVB_dot_custom.dat" |
awk '!/^#/ {
    if(NF!=390 || $1!=$131 || $1!=$261) exit 1
    for(i=2;i<=130;i++){
        if(($i-2*$(i+130))^2>1e-18 || (1.5*$i-$(i+260))^2>1e-18) exit 1
        if($i>0.01) nz++
    }
    n++
} END { if(n!=301 || !nz) exit 1 }'
./bin/broaden F13 BRVB zz 0.10 6 0.01
./bin/broaden F09 BRVB zz 0.05 3.141 0.001 8
awk '!/^#/ {if(NF!=38)exit 1; n++} END {if(n!=601)exit 1}' "$d/F13_BRVB_zz_custom.dat"
awk '!/^#/ {if(NF!=8)exit 1; n++} END {if(n!=3142)exit 1}' "$d/F09_BRVB_zz_R8_custom.dat"
reject ./bin/1dchain-opt 0
reject ./bin/1dchain-opt 1 1 12
reject ./bin/1dchain-opt 2 1 64 10 5 wrong
reject ./bin/2dsquare-opt 1 64 50 55 0
reject ./bin/1dchain-l30-opt 1 4
echo 'CLI checks passed.'
