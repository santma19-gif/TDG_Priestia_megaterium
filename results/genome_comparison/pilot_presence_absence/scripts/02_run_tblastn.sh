#!/usr/bin/env bash
# Bases de datos BLAST y búsquedas tBLASTn del piloto de presencia/ausencia genómica.
# Ejecutar desde la raíz del repositorio:
#   bash results/genome_comparison/pilot_presence_absence/scripts/02_run_tblastn.sh
#
# Búsqueda exploratoria: E-value 10 (permisivo a propósito, para conservar HSP débiles y
# poder contrastarlos con los controles barajados). Sin filtros de identidad ni cobertura.
# Dos variantes del filtro de baja complejidad de la consulta: -seg yes (valor por defecto
# de tblastn, "12 2.2 2.5") y -seg no. Código genético 11 (bacteriano) para traducir la base.
# No sobrescribe: aborta si alguna salida ya existe.
set -euo pipefail

BIN=/Volumes/TDG_SSD/conda_envs/sintenia/bin
P=results/genome_comparison/pilot_presence_absence
NBRC_FNA=data/genomes/NBRC_15308/genomic.fna
DSM_FNA=data/genomes/DSM_319/download/ncbi_dataset/data/GCA_000025805.1/GCA_000025805.1_ASM2580v1_genomic.fna
LOG=$P/reports/commands_and_versions.log
THREADS=8
FMT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp sframe qseq sseq"

for f in $P/databases/NBRC_15308_genome.ndb $P/databases/DSM_319_genome.ndb $LOG $P/alignments/*.tsv; do
  [ -e "$f" ] && { echo "ERROR: $f ya existe; no se sobrescribe." >&2; exit 1; }
done

run() { echo "\$ $*" >> "$LOG"; "$@" 2>&1 | tee -a "$LOG"; }

{
  echo "# Piloto presencia/ausencia genómica: comandos y versiones"
  echo "# Fecha: $(date '+%Y-%m-%d %H:%M:%S %Z')"
  echo "# Equipo: $(uname -m) $(sw_vers -productName) $(sw_vers -productVersion)"
  echo "# Repositorio: $(pwd) | rama $(git branch --show-current) | HEAD $(git rev-parse --short HEAD)"
  for t in makeblastdb tblastn blastdbcmd; do echo "# $BIN/$t: $($BIN/$t -version | tr '\n' ' ')"; done
  echo "# $($BIN/python3 -I -c 'import sys,Bio;print(sys.executable, sys.version.split()[0], "Biopython", Bio.__version__)')"
  echo "# md5 entradas: $(md5 -q $NBRC_FNA) $NBRC_FNA | $(md5 -q $DSM_FNA) $DSM_FNA"
} > "$LOG"

run $BIN/makeblastdb -in $NBRC_FNA -dbtype nucl -parse_seqids -out $P/databases/NBRC_15308_genome \
    -title "NBRC_15308_GCA_006094495.1_cromosoma_y_6_plasmidos"
run $BIN/makeblastdb -in $DSM_FNA -dbtype nucl -parse_seqids -out $P/databases/DSM_319_genome \
    -title "DSM_319_GCA_000025805.1_cromosoma"
run $BIN/blastdbcmd -db $P/databases/NBRC_15308_genome -entry all -outfmt "%a %l"
run $BIN/blastdbcmd -db $P/databases/DSM_319_genome -entry all -outfmt "%a %l"

search() { # $1=consulta.faa  $2=db  $3=seg(yes|no)  $4=salida
  run $BIN/tblastn -query "$1" -db "$2" -db_gencode 11 -evalue 10 -seg "$3" -soft_masking false \
      -max_target_seqs 500 -num_threads $THREADS -outfmt "$FMT" -out "$4"
}

for seg in yes no; do
  search $P/inputs/queries_NBRC_to_DSM.faa $P/databases/DSM_319_genome $seg $P/alignments/tblastn_NBRC_to_DSM_seg_$seg.tsv
  search $P/inputs/queries_DSM_to_NBRC.faa $P/databases/NBRC_15308_genome $seg $P/alignments/tblastn_DSM_to_NBRC_seg_$seg.tsv
  search $P/inputs/controls_shuffled_NBRC_to_DSM.faa $P/databases/DSM_319_genome $seg $P/alignments/controls_shuffled_NBRC_to_DSM_seg_$seg.tsv
  search $P/inputs/controls_shuffled_DSM_to_NBRC.faa $P/databases/NBRC_15308_genome $seg $P/alignments/controls_shuffled_DSM_to_NBRC_seg_$seg.tsv
done

echo "# Fin: $(date '+%Y-%m-%d %H:%M:%S %Z')" >> "$LOG"
wc -l $P/alignments/*.tsv | tee -a "$LOG"
