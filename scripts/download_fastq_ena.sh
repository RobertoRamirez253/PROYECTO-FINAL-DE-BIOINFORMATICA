#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# download_fastq_ena.sh - fetch the FASTQ files listed in config/samples.tsv
#
#   bash scripts/download_fastq_ena.sh            # all samples
#   bash scripts/download_fastq_ena.sh OS_1275    # a single sample
#
# ENA throttles each connection (~60-200 KB/s), so every file is downloaded as
# a few contiguous ranges in parallel.  Because a broken range silently
# corrupts the gzip stream, the final file is always validated with `gzip -t`
# and re-downloaded if necessary.
# ---------------------------------------------------------------------------
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MANIFEST="$ROOT/config/samples.tsv"
DEST="$ROOT/data/raw/fastq"
NCHUNKS="${NCHUNKS:-6}"
mkdir -p "$DEST"

WANT="${1:-}"

get_size() {
  local url=$1 tries=0 size=""
  while [ $tries -lt 5 ]; do
    size=$(curl -4 -sSI --max-time 60 "$url" 2>/dev/null |
           awk 'tolower($1)=="content-length:"{gsub(/\r/,"",$2); print $2}' | tail -1)
    [ -n "$size" ] && { echo "$size"; return 0; }
    tries=$((tries+1)); sleep 4
  done
  return 1
}

fetch_chunk() {
  local url=$1 out=$2 start=$3 end=$4 attempt
  for attempt in 1 2 3 4 5; do
    curl -4 -fsS --retry 8 --retry-delay 5 --retry-all-errors --max-time 10800 \
         -r "${start}-${end}" -o "$out" "$url" && \
      [ -s "$out" ] && [ "$(stat -c%s "$out")" -eq $((end-start+1)) ] && return 0
    sleep 3
  done
  return 1
}

fetch_verified() {
  local key=$1 url=$2 out="$DEST/$1.fastq.gz"
  local attempt size chunk i start end
  for attempt in 1 2 3; do
    if [ -s "$out" ] && gzip -t "$out" 2>/dev/null; then
      echo "[ok]   $(basename "$out") already valid"
      return 0
    fi
    rm -f "$out" "$out".part.*
    size=$(get_size "$url") || { echo "[retry] $key: cannot read size"; sleep 10; continue; }
    chunk=$(( (size + NCHUNKS - 1) / NCHUNKS ))
    echo "[get]  $key ($size bytes, $NCHUNKS chunks, attempt $attempt)"
    for i in $(seq 0 $((NCHUNKS-1))); do
      start=$((i*chunk)); end=$((start+chunk-1))
      [ "$end" -ge "$size" ] && end=$((size-1))
      fetch_chunk "$url" "$out.part.$(printf %02d "$i")" "$start" "$end" &
    done
    wait
    cat "$out".part.* > "$out" && rm -f "$out".part.*
    if gzip -t "$out" 2>/dev/null; then
      echo "[ok]   $(basename "$out") verified ($(stat -c%s "$out") bytes)"
      return 0
    fi
    echo "[fail] $key corrupted, retrying"
  done
  echo "[FAILED] $key"
  return 1
}

status=0
tail -n +2 "$MANIFEST" | while IFS=$'\t' read -r sid cid run fq1 fq2 url1 url2 rest; do
  [ -z "${sid:-}" ] && continue
  if [ -n "$WANT" ] && [ "$sid" != "$WANT" ]; then continue; fi
  [ -s "$DEST/$(basename "$fq1")" ] && gzip -t "$DEST/$(basename "$fq1")" 2>/dev/null || \
      fetch_verified "${run}_1" "$url1" || status=1
  [ -s "$DEST/$(basename "$fq2")" ] && gzip -t "$DEST/$(basename "$fq2")" 2>/dev/null || \
      fetch_verified "${run}_2" "$url2" || status=1
done

ls -la "$DEST"
exit $status
