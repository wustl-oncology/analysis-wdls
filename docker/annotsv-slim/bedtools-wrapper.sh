#!/bin/bash
# Runs bedtools. For "bedtools nuc -fi X" where only X.gz holds the sequence, it unpacks X.gz to a
# temporary directory first, because bedtools 2.28 cannot read a compressed FASTA.
real=/opt/bedtools2/bin/bedtools

fasta=
if [ "${1:-}" = nuc ]; then
    args=("$@")
    for ((i = 1; i < $#; i++)); do
        [ "${args[i]}" = -fi ] && fasta=${args[i + 1]:-} && at=$((i + 1))
    done
fi
[ -n "$fasta" ] && [ -f "$fasta.gz" ] || exec "$real" "$@"

dir=$(mktemp -d) || exit 1
trap 'rm -rf "$dir"' EXIT
gzip -dc "$fasta.gz" > "$dir/genome.fasta" || { echo "bedtools wrapper: could not unpack $fasta.gz" >&2; exit 1; }
cp "$fasta.fai" "$dir/genome.fasta.fai" || exit 1
args[at]=$dir/genome.fasta
"$real" "${args[@]}"
