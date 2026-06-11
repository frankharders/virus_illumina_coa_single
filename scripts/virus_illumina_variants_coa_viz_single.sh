#!/usr/bin/env bash
# =============================================================================
# virus_illumina_variants_coa_viz_single.sh
# Visualisatie voor Illumina single-segment virus CoA resultaten
# Genome coverage + per-gen ingezoomde plots + IGV-stijl SNP snippets
# =============================================================================
#
# GEBRUIK
#   bash virus_illumina_variants_coa_viz_single.sh -o <results> -r <ref.fa> [opties]
#
# VERPLICHT
#   -o DIR    Results map (alignments/ + tables/)
#   -r FILE   Referentie FASTA
# OPTIONEEL
#   -g FILE   GFF3 annotatie (voor per-gen plots)
#   -m FLOAT  Min AF voor snippets (default: 0.05)
#   -c INT    Context bp SNP (default: 10)
#   -h        Help
#
# ENV: mamba activate coa_viz
# AUTEUR: WBVR Bioinformatics (harde004) | VERSIE 1.1 (Illumina, per-gen + snel)

set -Eeuo pipefail

REQUIRED_HOST="lelycompute-02"
CURRENT_HOST=$(hostname -s)
if [[ "$CURRENT_HOST" != "$REQUIRED_HOST" ]]; then
    echo "ERROR: Run op ${REQUIRED_HOST} (nu: ${CURRENT_HOST})" >&2; exit 1
fi

CONDA_ENV="coa_viz"
if [[ -z "${CONDA_DEFAULT_ENV:-}" || "${CONDA_DEFAULT_ENV}" != "$CONDA_ENV" ]]; then
    if [[ -f "${HOME}/miniconda3/etc/profile.d/conda.sh" ]]; then
        source "${HOME}/miniconda3/etc/profile.d/conda.sh"
    elif [[ -f "/opt/conda/etc/profile.d/conda.sh" ]]; then
        source "/opt/conda/etc/profile.d/conda.sh"
    fi
    conda activate "$CONDA_ENV"
fi

usage(){ awk 'NR==1{next} /^#!/{next} /^[^#]/{exit} {sub(/^# ?/,""); print}' "$0"; exit "${1:-0}"; }

OUT=""; REF=""; GFF_IN=""; MINORITY_AF=0.05; CONTEXT=10
while getopts ":o:r:g:m:c:h" opt; do
    case $opt in
        o) OUT="$OPTARG" ;; r) REF="$OPTARG" ;; g) GFF_IN="$OPTARG" ;;
        m) MINORITY_AF="$OPTARG" ;; c) CONTEXT="$OPTARG" ;; h) usage 0 ;;
        :) echo "ERROR: -$OPTARG vereist argument." >&2; usage 1 ;;
        \?) echo "ERROR: Onbekende optie -$OPTARG." >&2; usage 1 ;;
    esac
done

errors=0
[[ -z "$OUT" || ! -d "$OUT" ]] && { echo "ERROR: Output map (-o) ongeldig." >&2; errors=1; }
[[ -z "$REF" || ! -f "$REF" ]] && { echo "ERROR: Referentie (-r) ongeldig." >&2; errors=1; }
[[ $errors -gt 0 ]] && usage 1

ts(){ date +"%F %T"; }
say(){ echo "[$(ts)] $*" >&2; }
mkdir -p "$OUT/viz"

say "================================================================"
say " virus_illumina_variants_coa_viz_single.sh v1.1 — WBVR"
say "================================================================"

export VIZ_OUT="$OUT" VIZ_REF="$REF" VIZ_GFF="$GFF_IN"
export VIZ_MINAF="$MINORITY_AF" VIZ_CONTEXT="$CONTEXT"

python3 << 'PYEOF'
import os, glob
import pysam
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from Bio import SeqIO
import re

OUT     = os.environ["VIZ_OUT"]
REF     = os.environ["VIZ_REF"]
GFF     = os.environ.get("VIZ_GFF", "")
MINAF   = float(os.environ["VIZ_MINAF"])
CONTEXT = int(os.environ["VIZ_CONTEXT"])

BASE_COLORS = {"A": "#2ECC40", "T": "#CC2900", "C": "#0055CC", "G": "#CC7700", "N": "#AAAAAA"}
GENE_BG = ["rgba(255,200,100,0.15)", "rgba(100,200,150,0.15)", "rgba(150,150,255,0.15)",
           "rgba(255,150,200,0.15)", "rgba(200,255,150,0.15)", "rgba(150,220,255,0.15)"]

ref_seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(REF, "fasta")}
ref_id = list(ref_seqs.keys())[0]
ref_seq = ref_seqs[ref_id]
ref_len = len(ref_seq)

# Parse genes from GFF
genes = []
if GFF and os.path.exists(GFF):
    with open(GFF) as fh:
        for line in fh:
            if line.startswith("#"): continue
            F = line.rstrip("\n").split("\t")
            if len(F) < 9 or F[2] != "gene": continue
            name = "gene"
            for a in F[8].split(";"):
                if a.startswith("Name="): name = a[5:]; break
                if a.startswith("gene="): name = a[5:]
            name = re.sub(r"^gene-", "", name)
            genes.append({"name": name, "start": int(F[3]), "end": int(F[4])})

print(f"[*] Ref: {ref_id} ({ref_len:,} bp) | Genen: {len(genes)}", flush=True)

bam_files = sorted(glob.glob(f"{OUT}/alignments/*.sorted.bam"))
print(f"[*] Samples: {len(bam_files)}", flush=True)

for bidx, bam_path in enumerate(bam_files, 1):
    sample = os.path.basename(bam_path).replace(".sorted.bam", "")
    print(f"\n[{bidx}/{len(bam_files)}] {sample}", flush=True)
    bam = pysam.AlignmentFile(bam_path, "rb")

    coa_file = f"{OUT}/tables/{sample}.coa.tsv"
    if not os.path.exists(coa_file):
        print("    SKIP: geen CoA tabel", flush=True); continue

    coa = pd.read_csv(coa_file, sep="\t")
    coa.columns = coa.columns.str.strip()
    pos_col  = [c for c in coa.columns if "Position" in c][0]
    freq_col = [c for c in coa.columns if "Frequency" in c][0]
    gene_col = [c for c in coa.columns if "Gene" in c][0]
    aa_col   = [c for c in coa.columns if "Amino" in c or "AA" in c][0]

    coa["pos"] = coa[pos_col].str.extract(r"(\d+)").astype(int)
    coa["freq_val"] = coa[freq_col].str.replace("%", "").astype(float)
    snps = coa[coa["freq_val"] >= MINAF * 100].copy().sort_values("pos")
    print(f"    SNPs >= {MINAF*100:.0f}%: {len(snps)}", flush=True)

    # ---- FAST full-genome coverage via count_coverage (one call) ----
    print("    Coverage berekenen...", flush=True)
    cov_arr = bam.count_coverage(ref_id, 0, ref_len, quality_threshold=0)
    total_cov = np.array(cov_arr[0]) + np.array(cov_arr[1]) + np.array(cov_arr[2]) + np.array(cov_arr[3])
    xs = np.arange(1, ref_len + 1)

    # Downsample for genome plot (speed)
    step = max(1, ref_len // 3000)
    gx = xs[::step]
    gy = total_cov[::step]

    # ---- Build combined figure: genome + per-gene + snippets ----
    n_genes = len(genes)
    n_snps  = len(snps)

    row_heights = [0.7] + [0.4]*n_genes + [0.6]*n_snps
    n_rows = 1 + n_genes + n_snps

    titles = [f"Genome Coverage ({ref_id}, {ref_len:,} bp)"]
    titles += [f"Coverage: {g['name']} ({g['start']}-{g['end']})" for g in genes]
    titles += [f"{row[pos_col]} ({row[freq_col]}) | {row[gene_col]} | {row[aa_col]}"
               for _, row in snps.iterrows()]

    vspc = min(0.012, 0.5 / max(n_rows - 1, 1))
    fig = make_subplots(rows=n_rows, cols=1, row_heights=row_heights,
                        subplot_titles=titles, vertical_spacing=vspc)

    # Row 1: genome coverage with gene bands
    for gi, g in enumerate(genes):
        fig.add_vrect(x0=g["start"], x1=g["end"], fillcolor=GENE_BG[gi % len(GENE_BG)],
                      line_width=0, layer="below", row=1, col=1)
    fig.add_trace(go.Scatter(x=gx, y=gy, fill="tozeroy", fillcolor="rgba(70,130,180,0.3)",
                            line=dict(color="steelblue", width=1), showlegend=False),
                 row=1, col=1)
    for _, srow in snps.iterrows():
        fig.add_vline(x=int(srow["pos"]), line_color="red", line_width=1, line_dash="dot", row=1, col=1)
    fig.update_xaxes(title_text="Positie (bp)", row=1, col=1)
    fig.update_yaxes(title_text="Coverage", row=1, col=1)

    # Per-gene zoomed coverage
    for gi, g in enumerate(genes):
        r = 2 + gi
        gs, ge = g["start"], g["end"]
        gxx = xs[gs-1:ge]
        gyy = total_cov[gs-1:ge]
        # downsample if gene very long
        gstep = max(1, len(gxx) // 2000)
        fig.add_trace(go.Scatter(x=gxx[::gstep], y=gyy[::gstep], fill="tozeroy",
                                fillcolor=GENE_BG[gi % len(GENE_BG)].replace("0.15", "0.4"),
                                line=dict(color="steelblue", width=1), showlegend=False),
                     row=r, col=1)
        gene_snps = snps[(snps["pos"] >= gs) & (snps["pos"] <= ge)]
        for _, srow in gene_snps.iterrows():
            pos = int(srow["pos"])
            fig.add_vline(x=pos, line_color="red", line_width=1, line_dash="dot", row=r, col=1,
                         annotation_text=f"{pos}({srow['freq_val']:.0f}%)", annotation_font_size=8)
        fig.update_xaxes(title_text="Positie (bp)", row=r, col=1)
        fig.update_yaxes(title_text="Cov", row=r, col=1)

    # SNP snippets (IGV-style pileup)
    for si, (_, srow) in enumerate(snps.iterrows()):
        r = 2 + n_genes + si
        pos = int(srow["pos"])
        start = max(1, pos - CONTEXT)
        end = min(ref_len, pos + CONTEXT + 1)

        snippet = {}
        for col in bam.pileup(ref_id, start-1, end, truncate=True, min_base_quality=0):
            p = col.reference_pos + 1
            bases = {"A":0,"T":0,"C":0,"G":0,"N":0}
            for pr in col.pileups:
                if not pr.is_del and not pr.is_refskip:
                    b = pr.alignment.query_sequence[pr.query_position].upper()
                    if b in bases: bases[b]+=1
            snippet[p] = bases

        ppos = sorted(snippet.keys())
        ref_bases = [ref_seq[p-1] if 0<=p-1<ref_len else "N" for p in ppos]

        for base in ["A","T","C","G"]:
            counts = [snippet[p].get(base,0) for p in ppos]
            totals = [sum(snippet[p].values()) for p in ppos]
            pcts = [c/t*100 if t>0 else 0 for c,t in zip(counts,totals)]
            hover = [f"Pos: {p}<br>Ref: {rb}<br>{base}: {c} ({pct:.1f}%)"
                    for p,rb,c,pct in zip(ppos,ref_bases,counts,pcts)]
            fig.add_trace(go.Bar(x=ppos, y=counts, name=base, marker_color=BASE_COLORS[base],
                                text=[base if c>0 else "" for c in counts], textposition="inside",
                                textfont=dict(size=9,color="white"), hovertext=hover, hoverinfo="text",
                                showlegend=(si==0), legendgroup=base), row=r, col=1)
        fig.add_vline(x=pos, line_color="red", line_width=2, row=r, col=1)
        fig.update_xaxes(tickmode="array", tickvals=ppos,
                        ticktext=[f"{p}<br>{ref_seq[p-1] if 0<=p-1<ref_len else 'N'}" for p in ppos],
                        tickfont=dict(size=9, family="monospace"), row=r, col=1)
        fig.update_yaxes(title_text="Reads", row=r, col=1)

    total_height = 500 + n_genes*300 + n_snps*350
    fig.update_layout(height=total_height, barmode="stack", template="plotly_white",
                     title=f"{sample} — Illumina CoA Report",
                     legend=dict(title="Base", orientation="h", yanchor="bottom", y=1.002, xanchor="right", x=1),
                     margin=dict(l=60,r=40,t=100,b=40), autosize=True)

    # Summary stats
    total_reads = bam.count()
    mapped_reads = bam.count(read_callback=lambda x: not x.is_unmapped)
    mean_cov = float(total_cov.mean())

    plot_html = fig.to_html(include_plotlyjs="cdn", div_id="report", config={"responsive": True})

    table_rows = ""
    for _, row in snps.iterrows():
        cov_v = row['Coverage'] if 'Coverage' in row else '-'
        table_rows += f"<tr><td>{row[pos_col]}</td><td>{row[freq_col]}</td><td>{cov_v}</td><td>{row[gene_col]}</td><td>{row[aa_col]}</td></tr>"

    html = f"""<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>{sample}</title>
<style>
*{{margin:0;padding:0;box-sizing:border-box}}
body{{font-family:Arial;background:#f5f5f5;padding:20px}}
.c{{max-width:1500px;margin:0 auto;background:white;padding:20px;border-radius:8px;box-shadow:0 2px 8px rgba(0,0,0,0.1)}}
h1{{color:#333;border-bottom:3px solid steelblue;padding-bottom:10px}}
h2{{border-bottom:2px solid #ddd;padding-bottom:8px;margin:25px 0 15px 0}}
.info{{background:#f0f8ff;border-left:4px solid steelblue;padding:15px;margin:20px 0;border-radius:4px}}
.stat{{display:inline-block;margin-right:25px;font-size:14px}}
.stat strong{{color:steelblue}}
table.snp{{width:100%;border-collapse:collapse;margin-top:10px;font-size:13px}}
table.snp th{{background:steelblue;color:white;padding:10px;text-align:left}}
table.snp td{{padding:8px;border-bottom:1px solid #ddd}}
table.snp tr:hover{{background:#f5f5f5}}
.plot{{width:100%}} .plot>div{{width:100%!important}}
</style></head><body><div class="c">
<h1>🦠 {sample} — Illumina CoA Report</h1>
<div class="info">
<div class="stat"><strong>Referentie:</strong> {ref_id} ({ref_len:,} bp)</div>
<div class="stat"><strong>Reads:</strong> {total_reads:,}</div>
<div class="stat"><strong>Mapped:</strong> {mapped_reads:,} ({mapped_reads/max(total_reads,1)*100:.1f}%)</div>
<div class="stat"><strong>Mean cov:</strong> {mean_cov:.0f}x</div>
<div class="stat"><strong>SNPs (≥{MINAF*100:.0f}%):</strong> {len(snps)}</div>
</div>
<h2>Variant Tabel</h2>
<table class="snp"><tr><th>Positie</th><th>Frequentie</th><th>Coverage</th><th>Gen</th><th>AA wijziging</th></tr>{table_rows}</table>
<h2>Coverage & SNP Snippets</h2>
<div class="plot">{plot_html}</div>
</div></body></html>"""

    out_html = f"{OUT}/viz/{sample}_report.html"
    with open(out_html, "w") as f:
        f.write(html)
    print(f"    ✓ {out_html} ({n_genes} gen-plots, {n_snps} snippets)", flush=True)
    bam.close()

print("\n[✓] Klaar!", flush=True)
PYEOF

say ""
say "Rapporten: $OUT/viz/"