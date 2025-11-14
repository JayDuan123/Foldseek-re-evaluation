#!/usr/bin/env bash
set -euo pipefail

QDB=""
TDB=""
OUTDIR=""
THREADS=8
FMT_OUT="query,target,evalue,bits,alnLen,qcov,tcov,qstart,qend,tstart,tend"
EXTRA_SEARCH_OPTS=""

usage() {
  cat <<EOF
Usage:
  bash $0 \\
    --qdb     <path/to/query_db_base> \\
    --tdb     <path/to/target_db_base> \\
    --outdir  <outdir> \\
   [--threads N] \\
   [--fmt     "${FMT_OUT}"] \\
   [--search_opts "<extra options for foldseek search>"]

Example:
  bash $0 \\
    --qdb    "/home/yduan54/Jay/out_foldseek/db_query/afdb_qdb" \\
    --tdb    "/home/yduan54/Jay/out_foldseek/db_target/scop40_db" \\
    --outdir "/home/yduan54/Jay/out_foldseek"

EOF
  exit 1
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --qdb) QDB="$2"; shift 2 ;;
    --tdb) TDB="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --fmt) FMT_OUT="$2"; shift 2 ;;
    --search_opts) EXTRA_SEARCH_OPTS="$2"; shift 2 ;;
    -h|--help) usage ;;
    *) echo "[ERR] Unknown arg: $1"; usage ;;
  esac
done

[[ -z "${QDB}" || -z "${TDB}" || -z "${OUTDIR}" ]] && usage

if ! command -v foldseek >/dev/null 2>&1; then
  echo "[ERR] foldseek not found in PATH"; exit 1
fi

mkdir -p "${OUTDIR}/"{logs,tmp,search_out,results,per_query,qc}

echo "[INFO] Running foldseek search ..."
foldseek search \
  "${QDB}" "${TDB}" \
  "${OUTDIR}/search_out/out" \
  "${OUTDIR}/tmp" \
  --threads "${THREADS}" ${EXTRA_SEARCH_OPTS} \
  > "${OUTDIR}/logs/search.log" 2>&1

echo "[OK] search done."

RAW_TSV="${OUTDIR}/results/results_raw.tsv"
echo "[INFO] Converting alignments to TSV -> ${RAW_TSV}"

foldseek convertalis \
  "${QDB}" "${TDB}" \
  "${OUTDIR}/search_out/out" \
  "${RAW_TSV}" \
  --format-output "${FMT_OUT}" \
  > "${OUTDIR}/logs/convertalis.log" 2>&1

if [[ ! -s "${RAW_TSV}" ]]; then
  echo "[ERR] Empty TSV: ${RAW_TSV}"; exit 1
fi
echo "[OK] convertalis done. Raw results at ${RAW_TSV}"

DEDUP_TSV="${OUTDIR}/results/results_dedup.tsv"
echo "[INFO] De-duplicating by (query,target) with min e-value -> ${DEDUP_TSV}"

awk -F'\t' '
BEGIN{OFS="\t"}
NR==1{
  header=$0
  for(i=1;i<=NF;i++){
    gsub(/^ +| +$/,"",$i)
    if($i=="query")  qi=i
    if($i=="target") ti=i
    if($i=="evalue") ei=i
  }
  if(!qi||!ti||!ei){ print "[ERR] Missing required columns: query/target/evalue" > "/dev/stderr"; exit 1 }
  print header
  next
}
{
  key=$qi "\t" $ti
  ev=$ei+0
  if( !(key in best) || ev < best[key] ){
    best[key]=ev
    line[key]=$0
  }
}
END{
  for(k in line) print line[k]
}
' "${RAW_TSV}" \
| sort -t $'\t' -k3,3g > "${DEDUP_TSV}"

RAW_N=$( (wc -l < "${RAW_TSV}") || echo 0 )
DEDUP_N=$( (wc -l < "${DEDUP_TSV}") || echo 0 )
RAW_HITS=$(( RAW_N>0 ? RAW_N-1 : 0 ))
DEDUP_HITS=$(( DEDUP_N>0 ? DEDUP_N-1 : 0 ))

{
  echo "raw_hits=${RAW_HITS}"
  echo "dedup_hits=${DEDUP_HITS}"
} > "${OUTDIR}/qc/length_check.txt"

echo "[OK] De-dup done. raw=${RAW_HITS}, dedup=${DEDUP_HITS}"

echo "[INFO] Splitting by query and ranking within each query ..."
HEADER="$(head -n1 "${DEDUP_TSV}")"
qidx=$(awk -F'\t' -v h="${HEADER}" '
BEGIN{
  n=split(h,a,"\t");
  for(i=1;i<=n;i++){ if(a[i]=="query"){print i; exit} }
}' )
eidx=$(awk -F'\t' -v h="${HEADER}" '
BEGIN{
  n=split(h,a,"\t");
  for(i=1;i<=n;i++){ if(a[i]=="evalue"){print i; exit} }
}' )

if [[ -z "${qidx}" || -z "${eidx}" ]]; then
  echo "[ERR] Cannot locate query/evalue columns in dedup TSV"; exit 1
fi

cut -f "${qidx}" "${DEDUP_TSV}" | tail -n +2 | sort -u > "${OUTDIR}/per_query/.queries.list"

while IFS= read -r Q; do
  awk -F'\t' -v q="${Q}" 'BEGIN{OFS="\t"} NR==1{print; next} $1==q || $0 ~ ("^" q "\t")' "${DEDUP_TSV}" \
    | { read -r header; echo -e "${header}\trank"; sort -t $'\t' -k"${eidx}","${eidx}"g \
    | awk -F'\t' 'BEGIN{OFS="\t";r=0} NR==1{next} {r++; print $0, r}'; } \
    > "${OUTDIR}/per_query/${Q}.tsv"
done < "${OUTDIR}/per_query/.queries.list"

echo "[OK] Per-query ranking files are in ${OUTDIR}/per_query/"

echo "================================================================"
echo "[DONE]"
echo "Raw TSV     : ${RAW_TSV}"
echo "Dedup TSV   : ${DEDUP_TSV}   (globally sorted by e-value)"
echo "Per-query   : ${OUTDIR}/per_query/<QUERY>.tsv  (with rank column)"
echo "QC length   : ${OUTDIR}/qc/length_check.txt"
echo "================================================================"
