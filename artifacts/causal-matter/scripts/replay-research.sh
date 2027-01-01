#!/usr/bin/env bash
# Independently regenerate deterministic measurements. Run from the crate.
# Pass --exhaustive to rerun the 2^30 histories per group on CPU as well.
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")/.."
mkdir -p out/replay
python3 govern.py
shasum -a 256 -c evidence/SHA256SUMS
shasum -a 256 -c evidence/RESEARCH.sha256

run_example() {
    cargo +1.95.0 run --release --locked --offline --example "$1" -- "${@:2}"
}
compare_table() {
    # Only remove the last column when it is a timing.
    for path in evidence out/replay; do
        awk 'BEGIN{FS=OFS="\t"} NR==1 {timecol=($NF=="us"||$NF=="ms"||$NF=="median_ns")} timecol {NF--} {print}' \
            "$path/$1.tsv" > "out/replay/$(basename "$path")-$1.clean"
    done
    diff -u "out/replay/evidence-$1.clean" "out/replay/replay-$1.clean"
    echo "Matched $1"
}
measure() {
    local name="$1"
    shift
    run_example "$@" >"out/replay/$name.tsv"
    compare_table "$name"
}

measure geometry_cost geometry_cost
measure shape shape
measure memory memory_cost
measure exchange exchange_cost
for table in mesh prices signal switch; do
    measure "residence_$table" residence "$table"
done
measure ninety_two ninety_two
measure receiver receiver
measure receiver_mesh receiver_mesh
measure oldest oldest
measure risk risk
measure resonance resonance
measure branch_witness branch_witness
measure branch_window branch_window
measure branch_population branch_population
measure creator_scale creator_scale
measure creator_packed creator_scale --packed
measure creator_challenge creator_challenge
measure creator_feedback creator_feedback
measure creator_contact creator_feedback scale
measure creator_slice creator_slice
measure creator_slice_huge creator_slice --huge
measure creator_plane_test creator_challenge --planes
measure creator_composed creator_challenge --composed
measure loop_wash loop_wash
measure loop_attack loop_attack
measure loop_film loop_attack --film
measure loop_scale loop_scale
measure loop_implicit loop_implicit
measure loop_green loop_green
measure loop_meter loop_meter
measure loop_length loop_length
measure loop_hard loop_hard
measure loop_quenched loop_implicit --quenched
measure loop_axes loop_axes
measure loop_static_scale loop_green --quenched
measure loop_joined loop_joined
measure loop_joined_scale loop_joined --scale
measure branch_scale branch_scale
measure branch_full branch_trials full
measure branch_staged branch_trials
measure branch_full_hold branch_trials full hold
measure branch_staged_hold branch_trials hold
measure constant constant
measure foresight foresight
measure bundle bundle
measure equal_inventory bundle equal
measure bundle_mesh bundle mesh
measure redistributed bundle redistributed
measure curvature curvature
measure history_spectrum history spectrum
measure history_rolling history rolling
measure exchange_profile exchange_profile
measure exchange_shape shape --exchange
measure weighted exchange_cost weighted
cargo +1.95.0 test --release --locked --offline --test exchange -- \
    --include-ignored --nocapture --test-threads=1 >out/replay/exchange.log 2>&1
sed -E 's/^test [a-z_]+ \.\.\. //' out/replay/exchange.log |
    grep -E '^(corner |exchange )' >out/replay/exchange_histories.txt
diff -u evidence/exchange_histories.txt out/replay/exchange_histories.txt
sed -E 's/^test [a-z_]+ \.\.\. //' out/replay/exchange.log |
    grep -E '^(paired|weighted) ' >out/replay/weighted_histories.txt
diff -u evidence/weighted_histories.txt out/replay/weighted_histories.txt
echo 'Matched exchange histories'
measure precision precision
measure spatial spatial_cost
measure spatial_gate spatial_gate
measure uniform network_cost uniform
measure network network_cost
for law in guided mixed persistent moving; do
    measure "$law" network_cost "$law"
    measure "sparse-$law" network_cost "$law" sparse
done
for testname in competition ensemble; do
    name="$testname"
    if [[ "$name" == ensemble ]]; then name=masks; fi
    cargo +1.95.0 test --release --locked --offline --test masks "$testname" -- \
        --exact --ignored --nocapture --test-threads=1 >"out/replay/$name.log" 2>&1
    sed "s/^test $testname \\.\\.\\. //" "out/replay/$name.log" |
        awk -F'\t' '$1=="seed" || $1~/^[0-9]+$/ {print}' >"out/replay/$name.tsv"
    compare_table "$name"
done
cargo +1.95.0 test --release --locked --offline --test network -- \
    --include-ignored --nocapture --test-threads=1 >out/replay/network.log 2>&1
sed -E 's/^test [a-z_]+ \.\.\. //' out/replay/network.log >out/replay/body
grep -E '^(n=[0-9]+ law=|hidden d=)' out/replay/body >out/replay/histories.txt
grep '^moving n=' out/replay/body >out/replay/moving_histories.txt
grep '^sparse ' out/replay/body >out/replay/sparse_histories.txt
grep '^memory ' out/replay/body >out/replay/memory_histories.txt
for name in histories moving_histories sparse_histories memory_histories; do
    diff -u "evidence/$name.txt" "out/replay/$name.txt"
    echo "Matched $name"
done
for pair in '16 7' '30 10'; do
    read -r n k <<< "$pair"
    run_example openings "$n" "$k" "evidence/openings$n.tsv"
done
if [[ "${1:-}" == --exhaustive ]]; then
    c++ -x c++ -std=c++17 -O3 -ffp-contract=off -pthread scripts/openings.cu -o out/replay/openings
    for pair in '16 7' '30 10'; do
        read -r n k <<< "$pair"
        out/replay/openings "$n" "$k" >"out/replay/openings$n.tsv"
        cmp "evidence/openings$n.tsv" "out/replay/openings$n.tsv"
    done
fi
echo "Research replay passed"
