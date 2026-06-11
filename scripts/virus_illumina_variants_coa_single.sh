#!/usr/bin/env bash
# =============================================================================
# virus_illumina_variants_coa_single.sh
# Illumina paired-end virus minority variant calling — SINGLE-SEGMENT virussen
# =============================================================================
#
# BESCHRIJVING
#   Pipeline voor single-segment virussen (SARS-CoV-2, etc.) op Illumina PE data.
#   Shotgun/metagenomics (GEEN amplicon primer-clipping).
#
#   Pipeline: fastp (trim R1/R2) -> bwa-mem2 mem -> samtools sort/index ->
#             VarScan2 mpileup2snp -> bcftools csq annotatie -> TSV tabellen
#
# GEBRUIK
#   bash virus_illumina_variants_coa_single.sh -r <ref.fa> [opties]
#
# VERPLICHT
#   -r FILE   Referentie FASTA
#
# OPTIONEEL
#   -g FILE   GFF3 annotatie
#   -i DIR    Map met paired-end reads (default: RAWREADS)
#   -o DIR    Output map (default: results)
#   -t INT    Aantal threads (default: 8)
#   -d INT    Minimale read depth (default: 10)
#   -f FLOAT  Minimale allele frequentie variant calling (default: 0.05)
#   -m FLOAT  Minimale AF minorities/CoA (default: 0.05)
#   -q FLOAT  VarScan2 p-waarde (default: 0.001)
#   -D INT    Max read depth per positie (default: 50000)
#   -h        Help
#
# READS NAMING
#   Verwacht: <sample>_R1.fastq.gz + <sample>_R2.fastq.gz
#
# OUTPUT (per sample)
#   <sample>.variants.tsv     Alle varianten >= MINAF
#   <sample>.coa.tsv          CoA tabel (geannoteerd)
#   <sample>.minorities.tsv   Minority varianten
#   <sample>.varscan_qc.tsv   AF distributie (2-50%) voor assay ruis
#
# ILLUMINA-SPECIFIEKE INSTELLINGEN (vs ONT)
#   --min-avg-qual 20    (Illumina: hoge base quality; ONT was 5)
#   --strand-filter 1    (Illumina: strand bias filter AAN; ONT was 0)
#   mpileup -Q 20        (Illumina: hoge base quality; ONT was 5)
#
# VEREISTEN
#   Host: lelycompute-02.wur.nl
#   Env : mamba activate coa_illumina
#
# AUTEUR  : WBVR Bioinformatics (harde004)
# VERSIE  : 1.0 (Illumina single-segment)
# DATUM   : 2026-06-10

set -Eeuo pipefail

############################################
# Hostname check
############################################
REQUIRED_HOST="lelycompute-02"
CURRENT_HOST=$(hostname -s)
if [[ "$CURRENT_HOST" != "$REQUIRED_HOST" ]]; then
    echo "ERROR: Dit script moet draaien op ${REQUIRED_HOST}.wur.nl (nu: ${CURRENT_HOST})" >&2
    exit 1
fi

############################################
# Mamba/conda activate
############################################
CONDA_ENV="coa_illumina"
if [[ -z "${CONDA_DEFAULT_ENV:-}" || "${CONDA_DEFAULT_ENV}" != "$CONDA_ENV" ]]; then
    if [[ -f "${HOME}/miniconda3/etc/profile.d/conda.sh" ]]; then
        source "${HOME}/miniconda3/etc/profile.d/conda.sh"
    elif [[ -f "/opt/conda/etc/profile.d/conda.sh" ]]; then
        source "/opt/conda/etc/profile.d/conda.sh"
    else
        echo "ERROR: conda/mamba niet gevonden." >&2; exit 1
    fi
    conda activate "$CONDA_ENV"
fi

############################################
# Usage
############################################
usage(){
    awk 'NR==1{next} /^#!/{next} /^[^#]/{exit} {sub(/^# ?/,""); print}' "$0"
    exit "${1:-0}"
}

REF=""
GFF_IN=""
READS_DIR="RAWREADS"
OUT="results"
THREADS=8
MINREADS=10
MINAF=0.05
MINORITY_AF=0.05
VARSCAN_PVAL=0.001
MAXDEPTH=50000

while getopts ":r:g:i:o:t:d:f:m:q:D:h" opt; do
    case $opt in
        r) REF="$OPTARG" ;;
        g) GFF_IN="$OPTARG" ;;
        i) READS_DIR="$OPTARG" ;;
        o) OUT="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        d) MINREADS="$OPTARG" ;;
        f) MINAF="$OPTARG" ;;
        m) MINORITY_AF="$OPTARG" ;;
        q) VARSCAN_PVAL="$OPTARG" ;;
        D) MAXDEPTH="$OPTARG" ;;
        h) usage 0 ;;
        :) echo "ERROR: Optie -$OPTARG vereist een argument." >&2; usage 1 ;;
        \?) echo "ERROR: Onbekende optie -$OPTARG." >&2; usage 1 ;;
    esac
done

errors=0
[[ -z "$REF" ]]                        && { echo "ERROR: Referentie verplicht (-r)." >&2; errors=1; }
[[ -n "$REF" && ! -f "$REF" ]]         && { echo "ERROR: Referentie niet gevonden: $REF" >&2; errors=1; }
[[ -n "$GFF_IN" && ! -f "$GFF_IN" ]]   && { echo "ERROR: GFF3 niet gevonden: $GFF_IN" >&2; errors=1; }
[[ ! -d "$READS_DIR" ]]                && { echo "ERROR: Reads map niet gevonden: $READS_DIR" >&2; errors=1; }
[[ $errors -gt 0 ]] && usage 1

ts(){ date +"%F %T"; }
say(){ echo "[$(ts)] $*" >&2; }
die(){ echo "[$(ts)] ERROR: $*" >&2; exit 1; }
need(){ command -v "$1" >/dev/null 2>&1 || die "$1 niet gevonden in PATH."; }
elapsed(){ echo $(( $(date +%s) - $1 )); }

for t in fastp bwa-mem2 samtools bcftools varscan tabix bgzip python3 awk sed grep sort; do need "$t"; done

PIPELINE_START=$(date +%s)
mkdir -p "$OUT"/{alignments,variants,tables,logs,temp,trimmed}

RUN_LOG="$OUT/pipeline_run_$(date +%Y%m%d_%H%M%S).log"
{
    echo "=========================================="
    echo " virus_illumina_variants_coa_single.sh v1.0"
    echo " Run: $(ts)"
    echo " Host: $CURRENT_HOST"
    echo "=========================================="
    echo "Referentie  : $REF"
    echo "GFF3        : ${GFF_IN:-niet opgegeven}"
    echo "Reads dir   : $READS_DIR"
    echo "Output      : $OUT"
    echo "Threads     : $THREADS"
    echo "Min DP      : $MINREADS"
    echo "Min AF      : $MINAF"
    echo "Minority AF : $MINORITY_AF"
    echo "VarScan p   : $VARSCAN_PVAL"
    echo "Max depth   : $MAXDEPTH"
    echo ""
    echo "Tool versies:"
    echo "  fastp     : $(fastp --version 2>&1 | head -1)"
    echo "  bwa-mem2  : $(bwa-mem2 version 2>&1 | head -1)"
    echo "  samtools  : $(samtools --version | head -1)"
    echo "  bcftools  : $(bcftools --version | head -1)"
    echo "  varscan   : $(varscan 2>&1 | head -1)"
    echo "=========================================="
} > "$RUN_LOG"

say "================================================================"
say " virus_illumina_variants_coa_single.sh v1.0 — WBVR Bioinformatics"
say "================================================================"
say "  Referentie  : $REF"
say "  Reads dir   : $READS_DIR"
say "  Output      : $OUT"
say "  Threads     : $THREADS"
say "  Min AF      : $MINAF  |  Minority AF: $MINORITY_AF  |  VarScan p: $VARSCAN_PVAL"
[[ -n "$GFF_IN" ]] && say "  GFF3        : $GFF_IN" || say "  GFF3        : niet opgegeven"
say "  Pipeline log: $RUN_LOG"

############################################
# STAP 1: GFF normalisatie (zelfde als ONT)
############################################
CSQ_GFF=""
CSQ_OK=0

# FASTA seqid
REF_ID=$(grep '^>' "$REF" | head -1 | sed 's/^>//; s/ .*//')
say "STEP 1: GFF-verwerking (referentie seqid: $REF_ID)"

if [[ -n "$GFF_IN" ]]; then
    CSQ_GFF="$OUT/temp/input.csqready.gff3"
    GFF_SEQID=$(grep -v '^#' "$GFF_IN" | head -1 | cut -f1)

    if [[ "$GFF_SEQID" != "$REF_ID" ]]; then
        say " - Normaliseren GFF seqid: $GFF_SEQID -> $REF_ID"
        awk -v OFS="\t" -v newid="$REF_ID" '/^#/{print; next} {$1=newid; print}' "$GFF_IN" > "$OUT/temp/normid.gff3"
    else
        cp "$GFF_IN" "$OUT/temp/normid.gff3"
    fi

    if grep -Eq $'\t(mRNA|transcript)\t' "$OUT/temp/normid.gff3"; then
        say " - GFF heeft mRNA features: gebruik as-is"
        cp "$OUT/temp/normid.gff3" "$CSQ_GFF"
    else
        say " - Geen mRNA features: synthetiseren van gene/mRNA/exon uit CDS"
        awk -v OFS="\t" '
            BEGIN{ print "##gff-version 3" }
            /^#/ { next }
            {
                c=$1; f=$3; L=$4; R=$5; st=$7; at=$9;
                if (f=="CDS") {
                    g=at; sub(/.*gene=/,"",g); sub(/;.*/,"",g);
                    if(g==""||g==at){ g=at; sub(/.*ID=/,"",g); sub(/;.*/,"",g) }
                    if(g==""){ g=c"_gene"++gcount }
                    key=c"|"g;
                    if(!(key in seen)){ seen[key]=1; order[++n]=key; chrom[key]=c; strand[key]=st; gname[key]=g; minL[key]=L; maxR[key]=R }
                    if(L<minL[key]) minL[key]=L;
                    if(R>maxR[key]) maxR[key]=R;
                    cidx[key]++; cdsL[key,cidx[key]]=L; cdsR[key,cidx[key]]=R;
                }
            }
            END{
                for(i=1;i<=n;i++){
                    key=order[i]; c=chrom[key]; g=gname[key]; st=strand[key];
                    print c,"synthetic","gene",minL[key],maxR[key],".",st,".","ID="g";Name="g";gene="g
                    mr=g".t1";
                    print c,"synthetic","mRNA",minL[key],maxR[key],".",st,".","ID="mr";Parent="g";Name="mr";biotype=protein_coding"
                    for(j=1;j<=cidx[key];j++){
                        print c,"synthetic","exon",cdsL[key,j],cdsR[key,j],".",st,".","ID="mr".exon"j";Parent="mr
                        print c,"synthetic","CDS",cdsL[key,j],cdsR[key,j],".",st,"0","Parent="mr";gene="g
                    }
                }
            }
        ' "$OUT/temp/normid.gff3" > "$CSQ_GFF"
    fi
    CSQ_OK=1
    say " - CSQ-ready GFF: $CSQ_GFF"
fi

############################################
# Index referentie
############################################
[[ -f "${REF}.fai" ]] || samtools faidx "$REF"
if [[ ! -f "${REF}.bwt.2bit.64" ]]; then
    say "STEP 1b: bwa-mem2 index bouwen..."
    bwa-mem2 index "$REF" >> "$RUN_LOG" 2>&1
fi

############################################
# Samples vinden (R1/R2 paren)
############################################
shopt -s nullglob
R1_FILES=( "$READS_DIR"/*_R1.fastq.gz "$READS_DIR"/*_R1.fq.gz )
TMP=(); for f in "${R1_FILES[@]}"; do [[ -f "$f" ]] && TMP+=("$f"); done; R1_FILES=( "${TMP[@]}" )
[[ ${#R1_FILES[@]} -gt 0 ]] || die "Geen *_R1.fastq.gz gevonden in $READS_DIR"

say ""
say "Gevonden: ${#R1_FILES[@]} sample(s)"

############################################
# Process samples
############################################
for R1 in "${R1_FILES[@]}"; do
    SAMPLE=$(basename "$R1"); SAMPLE=${SAMPLE%_R1.fastq.gz}; SAMPLE=${SAMPLE%_R1.fq.gz}
    R2="${R1/_R1./_R2.}"
    [[ -f "$R2" ]] || { say "WAARSCHUWING: Geen R2 voor $SAMPLE, overslaan"; continue; }

    LOG="$OUT/logs/${SAMPLE}.log"
    SAMPLE_START=$(date +%s)

    say ""
    say "================================================================"
    say "SAMPLE: $SAMPLE"
    say "================================================================"

    # --- STAP 2: fastp trimming ---
    say "STEP 2: [$SAMPLE] fastp adapter/quality trimming"
    T2=$(date +%s)
    TRIM_R1="$OUT/trimmed/${SAMPLE}_R1.trimmed.fastq.gz"
    TRIM_R2="$OUT/trimmed/${SAMPLE}_R2.trimmed.fastq.gz"
    fastp \
        -i "$R1" -I "$R2" \
        -o "$TRIM_R1" -O "$TRIM_R2" \
        --thread "$THREADS" \
        --detect_adapter_for_pe \
        --qualified_quality_phred 20 \
        --length_required 50 \
        --json "$OUT/logs/${SAMPLE}.fastp.json" \
        --html "$OUT/logs/${SAMPLE}.fastp.html" \
        >> "$LOG" 2>&1
    say "  -> trimming klaar ($(elapsed $T2)s)"

    # --- STAP 3: bwa-mem2 alignment ---
    say "STEP 3: [$SAMPLE] bwa-mem2 alignment"
    T3=$(date +%s)
    BAM="$OUT/alignments/${SAMPLE}.sorted.bam"
    bwa-mem2 mem -t "$THREADS" -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
        "$REF" "$TRIM_R1" "$TRIM_R2" 2>> "$LOG" \
        | samtools sort -@ "$THREADS" -o "$BAM" - 2>> "$LOG"
    samtools index -@ "$THREADS" "$BAM" 2>> "$LOG"

    N_TOTAL=$(samtools view -c "$BAM" 2>/dev/null || echo "?")
    N_MAPPED=$(samtools view -c -F 4 "$BAM" 2>/dev/null || echo "?")
    say "  -> Alignment: $N_MAPPED / $N_TOTAL reads gemapt ($(elapsed $T3)s)"

    # --- STAP 4: VarScan2 variant calling ---
    say "STEP 4: [$SAMPLE] VarScan2 minority variant calling"
    T4=$(date +%s)
    RAW_VCF="$OUT/temp/${SAMPLE}.varscan.vcf"
    FINAL_VCF="$OUT/variants/${SAMPLE}.raw.vcf.gz"

    samtools mpileup -Q 20 -B -d "$MAXDEPTH" --min-MQ 20 \
        -f "$REF" "$BAM" 2>> "$LOG" \
        | varscan mpileup2snp \
            --min-coverage "$MINREADS" \
            --min-var-freq "$MINAF" \
            --min-avg-qual 20 \
            --strand-filter 1 \
            --p-value "$VARSCAN_PVAL" \
            --output-vcf 1 \
        > "$RAW_VCF" 2>> "$LOG"

    bgzip -f "$RAW_VCF"
    tabix -f "${RAW_VCF}.gz"
    mv "${RAW_VCF}.gz" "$FINAL_VCF"
    mv "${RAW_VCF}.gz.tbi" "$FINAL_VCF.tbi"

    N_VARS=$(bcftools view -H "$FINAL_VCF" | wc -l)
    say "  -> $N_VARS varianten gevonden >= ${MINAF} ($(elapsed $T4)s)"

    # --- STAP 5: bcftools csq annotatie ---
    CURRENT_VCF="$FINAL_VCF"
    if [[ "$CSQ_OK" -eq 1 ]]; then
        say "STEP 5: [$SAMPLE] bcftools csq annotatie"
        CSQ_VCF_RAW="$OUT/temp/${SAMPLE}.csq_raw.vcf.gz"
        CSQ_VCF="$OUT/variants/${SAMPLE}.csq.vcf.gz"

        if bcftools csq -f "$REF" -g "$CSQ_GFF" -p a -c CSQ -O z -o "$CSQ_VCF_RAW" "$FINAL_VCF" >> "$LOG" 2>&1; then
            tabix -f "$CSQ_VCF_RAW"
            bcftools view "$CSQ_VCF_RAW" > "$OUT/temp/${SAMPLE}.csq_raw.vcf"

            python3 - "$OUT/temp/${SAMPLE}.csq_raw.vcf" "$CSQ_VCF" << 'PYEOF'
import sys, subprocess
in_file, out_file = sys.argv[1], sys.argv[2]
cache, lines = {}, open(in_file).readlines()
for line in lines:
    if not line.startswith("#"):
        fields = line.rstrip("\n").split("\t")
        if len(fields) >= 8 and "CSQ=" in fields[7] and "CSQ=@" not in fields[7]:
            for part in fields[7].split(";"):
                if part.startswith("CSQ="): cache[fields[1]] = part[4:]
proc = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE, stdout=open(out_file,"wb"))
for line in lines:
    if not line.startswith("#"):
        fields = line.rstrip("\n").split("\t")
        if len(fields) >= 8 and "CSQ=@" in fields[7]:
            new_info = []
            for part in fields[7].split(";"):
                if part.startswith("CSQ=@"):
                    ref_pos = part[5:]
                    part = "CSQ=" + cache.get(ref_pos, "@" + ref_pos)
                new_info.append(part)
            fields[7] = ";".join(new_info)
            line = "\t".join(fields) + "\n"
    proc.stdin.write(line.encode())
proc.stdin.close(); proc.wait()
PYEOF
            tabix -f "$CSQ_VCF"
            rm -f "$OUT/temp/${SAMPLE}.csq_raw.vcf" "$CSQ_VCF_RAW" "$CSQ_VCF_RAW.tbi"
            CURRENT_VCF="$CSQ_VCF"
            N_CSQ=$(bcftools view -H -i 'INFO/CSQ!="."' "$CSQ_VCF" 2>/dev/null | wc -l)
            say "  -> CSQ: $N_CSQ varianten geannoteerd"
        else
            say "  -> CSQ FAILED. Annotatie overgeslagen (zie $LOG)."
        fi
    fi

    # --- STAP 6: Tabellen ---
    say "STEP 6: [$SAMPLE] tabellen genereren"

    COA_TSV="$OUT/tables/${SAMPLE}.coa.tsv"
    VAR_TSV="$OUT/tables/${SAMPLE}.variants.tsv"
    QC_TSV="$OUT/tables/${SAMPLE}.varscan_qc.tsv"

    # Variants tabel (alle >= MINAF) + CSQ parsing
    python3 - "$CURRENT_VCF" "$COA_TSV" "$VAR_TSV" "$MINORITY_AF" << 'PYEOF'
import sys, gzip
vcf_file, coa_out, var_out, min_af = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])

def opener(f):
    return gzip.open(f, "rt") if f.endswith(".gz") else open(f)

coa_rows = []
var_rows = []

with opener(vcf_file) as fh:
    for line in fh:
        if line.startswith("#"): continue
        F = line.rstrip("\n").split("\t")
        chrom, pos, _id, ref, alt, qual, filt, info = F[:8]
        fmt = F[8].split(":") if len(F) > 8 else []
        smp = F[9].split(":") if len(F) > 9 else []
        d = dict(zip(fmt, smp))
        freq = d.get("FREQ", "0%")
        freq_val = float(freq.rstrip("%")) if freq.endswith("%") else 0.0
        dp = d.get("DP", "0")

        # CSQ parsing
        gene, aa = "Intergenic", "Untranslated"
        for part in info.split(";"):
            if part.startswith("CSQ="):
                csq = part[4:]
                fields_csq = csq.split("|")
                # bcftools csq format: Consequence|gene|transcript|biotype|strand|amino_acid_change|...
                if len(fields_csq) >= 2 and fields_csq[1]:
                    gene = fields_csq[1]
                if len(fields_csq) >= 6 and fields_csq[5]:
                    aa = fields_csq[5]
                elif len(fields_csq) >= 1 and fields_csq[0]:
                    aa = fields_csq[0]

        vtype = "SNP" if (len(ref) == 1 and len(alt) == 1) else "INDEL"
        variant_id = f"{ref}{pos}{alt}"

        row = [vtype, variant_id, dp, "1", freq, gene, aa]
        var_rows.append(row)
        if freq_val >= min_af * 100:
            coa_rows.append(row)

header = ["Variant Type", "Variant Position and Identified Alternative Base",
          "Coverage", "Length of Variant", "Frequency of Variant",
          "Gene (Region)", "Amino Acid Mutation"]

def write_table(path, rows):
    with open(path, "w") as out:
        out.write("\t".join(header) + "\n")
        import re
        def sortkey(r):
            m = re.search(r"(\d+)", r[1])
            return int(m.group(1)) if m else 0
        for r in sorted(rows, key=sortkey):
            out.write("\t".join(map(str, r)) + "\n")

write_table(coa_out, coa_rows)
write_table(var_out, var_rows)
print(f"  CoA: {len(coa_rows)} | Variants: {len(var_rows)}")
PYEOF

    N_COA=$(tail -n +2 "$COA_TSV" | wc -l)
    say "  - CoA tabel: $N_COA varianten >= $(awk "BEGIN{print $MINORITY_AF*100}")%"

    # QC tabel (2% drempel voor ruis distributie)
    QC_RAW="$OUT/temp/${SAMPLE}.qc.vcf"
    samtools mpileup -Q 20 -B -d "$MAXDEPTH" --min-MQ 20 \
        -f "$REF" "$BAM" 2>> "$LOG" \
        | varscan mpileup2snp \
            --min-coverage "$MINREADS" \
            --min-var-freq 0.02 \
            --min-avg-qual 20 \
            --strand-filter 1 \
            --p-value "$VARSCAN_PVAL" \
            --output-vcf 1 \
        > "$QC_RAW" 2>> "$LOG"

    bcftools query -f '%POS\t[%FREQ]\n' "$QC_RAW" 2>/dev/null \
    | awk '{
        f=substr($2,1,length($2)-1)+0;
        if      (f <  3) b="02-03%"
        else if (f <  5) b="03-05%"
        else if (f < 10) b="05-10%"
        else if (f < 20) b="10-20%"
        else if (f < 50) b="20-50%"
        else             b=">50%"
        c[b]++; tot++
    }
    END{
        print "AF bin\tAantal\tPercentage"
        split("02-03% 03-05% 05-10% 10-20% 20-50% >50%", bins, " ")
        for(i=1;i<=6;i++){ bb=bins[i]; n=(bb in c)?c[bb]:0; printf "%s\t%d\t%.1f%%\n", bb, n, (tot>0?n/tot*100:0) }
        printf "Totaal\t%d\t100.0%%\n", tot
    }' > "$QC_TSV"
    rm -f "$QC_RAW"

    N_QC=$(tail -1 "$QC_TSV" | cut -f2)
    say "  - QC tabel geschreven (totaal $N_QC varianten bij 2% drempel)"

    say "DONE: [$SAMPLE] in $(elapsed $SAMPLE_START)s"
done

TOTAL=$(elapsed $PIPELINE_START)
say ""
say "================================================================"
say "ALL DONE in ${TOTAL}s"
say "Resultaten : $OUT/"
say "Pipeline log: $RUN_LOG"
say "IGV        : $OUT/alignments/*.sorted.bam + $REF"
say "================================================================"