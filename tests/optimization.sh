#!/bin/sh
# Exercise independent starts, continuation and amplitude transfer in isolation.
set -eu
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
export BRVB_RESULTS_DIR="$d"
unset BRVB_AMPLITUDES
for s in 1 2 3 4; do
    BRVB_DATA_DIR="$d/no-archive" ./bin/1dchain-opt "$s" 1 32 32 111 sr c1
done
./bin/1dchain-opt 3 1 64 32 333 lbfgs mf
for s in S12 S1 S32 S2; do
    awk '!/^#/ {if ($1 != 2*n+1 || !($2>0) || (!n && $2!=1))exit 1; n++} END {if(n!=64)exit 1}' "$d/${s}_opt.dat"
done
BRVB_AMPLITUDES="$d/S1_opt.dat" ./bin/1dchain-grpa 2 127 128 16 64
BRVB_AMPLITUDES="$d/S1_opt.dat" ./bin/measure-ground 2 2 16 16
./bin/2dsquare-opt 1 64 16 456 1 mf
awk '!/^#/ {if ($1!=n+1 || !($4>0) || (!n && $4!=1))exit 1; n++} END {if(n!=42)exit 1}' "$d/square_opt.dat"
BRVB_AMPLITUDES="$d/square_opt.dat" ./bin/2dsquare-grpa 12 0 16 4 24
./bin/1dchain-l30-opt 1 8 4 1234 initial
awk '!/^#/ {if ($1!=n+1 || (!n && $2!=1))exit 1; n++} END {if(n!=15)exit 1}' "$d/L30_opt.dat"
BRVB_AMPLITUDES="$d/L30_opt.dat" ./bin/1dchain-l30-grpa
echo 'Optimization and amplitude transfer checks passed.'
