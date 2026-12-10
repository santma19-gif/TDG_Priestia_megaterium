#!/usr/bin/env bash
# Análisis completo (1095 candidatas): bases BLAST y búsquedas tBLASTn (solo -seg no, configuración principal acordada).
# Ejecutar desde la raíz del repositorio:
#   bash results/genome_comparison/presence_absence_full/scripts/02_run_tblastn.sh
# Mismos parámetros que el piloto salvo SEG: -db_gencode 11 -evalue 10 -seg no -soft_masking false
# -max_target_seqs 500. Sin filtros de identidad ni cobertura. No sobrescribe.
set -euo pipefail

BIN=/Volumes/TDG_SSD/conda_envs/sintenia/bin
V=results/genome_comparison/presence_absence_full
NBRC_FNA=data/genomes/NBRC_15308/genomic.fna
DSM_FNA=data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/GCA_000025805.1_ASM2580v1_genomic.fna
LOG=$V/reports/commands_and_versions.log
THREADS=8
FMT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp sframe qseq sseq"

for f in $V/databases/NBRC_15308_genome.ndb $V/databases/DSM_319_genome.ndb $LOG $V/alignments/*.tsv; do
  [ -e "$f" ] && { echo "ERROR: $f ya existe; no se sobrescribe." >&2; exit 1; }
done

run() { echo "\$ $*" >> "$LOG"; "$@" 2>&1 | tee -a "$LOG"; }

{
  echo "# Análisis completo presencia/ausencia: comandos y versiones"
  echo "# Fecha: $(date '+%Y-%m-%d %H:%M:%S %Z')"
  echo "# Equipo: $(uname -m) $(sw_vers -productName) $(sw_vers -productVersion)"
  echo "# Repositorio: $(pwd) | rama $(git branch --show-current) | HEAD $(git rev-parse --short HEAD)"
  for t in makeblastdb tblastn blastdbcmd; do echo "# $BIN/$t: $($BIN/$t -version | tr '\n' ' ')"; done
  echo "# $($BIN/python3 -I -c 'import sys,Bio;print(sys.executable, sys.version.split()[0], "Biopython", Bio.__version__)')"
  echo "# md5 entradas: $(md5 -q $NBRC_FNA) $NBRC_FNA | $(md5 -q $DSM_FNA) $DSM_FNA"
  echo "# -outfmt usado (entre comillas en la llamada real): $FMT"
} > "$LOG"

run $BIN/makeblastdb -in $NBRC_FNA -dbtype nucl -parse_seqids -out $V/databases/NBRC_15308_genome \
    -title "NBRC_15308_GCA_006094495.1_cromosoma_y_6_plasmidos"
run $BIN/makeblastdb -in $DSM_FNA -dbtype nucl -parse_seqids -out $V/databases/DSM_319_genome \
    -title "DSM_319_GCA_000025805.1_cromosoma"
run $BIN/blastdbcmd -db $V/databases/NBRC_15308_genome -entry all -outfmt "%a %l"
run $BIN/blastdbcmd -db $V/databases/DSM_319_genome -entry all -outfmt "%a %l"

search() { # $1=consulta.faa  $2=db  $3=salida
  run $BIN/tblastn -query "$1" -db "$2" -db_gencode 11 -evalue 10 -seg no -soft_masking false \
      -max_target_seqs 500 -num_threads $THREADS -outfmt "$FMT" -out "$3"
}

search $V/inputs/queries_NBRC_to_DSM.faa $V/databases/DSM_319_genome $V/alignments/tblastn_NBRC_to_DSM.tsv
search $V/inputs/queries_DSM_to_NBRC.faa $V/databases/NBRC_15308_genome $V/alignments/tblastn_DSM_to_NBRC.tsv
search $V/inputs/perm_NBRC_to_DSM.faa $V/databases/DSM_319_genome $V/alignments/perm_NBRC_to_DSM.tsv
search $V/inputs/perm_DSM_to_NBRC.faa $V/databases/NBRC_15308_genome $V/alignments/perm_DSM_to_NBRC.tsv

echo "# Fin: $(date '+%Y-%m-%d %H:%M:%S %Z')" >> "$LOG"
wc -l $V/alignments/*.tsv | tee -a "$LOG"
