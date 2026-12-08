import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from pyfaidx import Fasta

sys.stderr = open(snakemake.log[0], "w")

partner = list(snakemake.params.partner)

INTARNA_OPTS = ["--outMaxE", str(snakemake.params.out_max_e)]
if snakemake.params.no_seed:
    INTARNA_OPTS.append("--noSeed")

CSV_COLS = "E,E_hybrid,ED1,ED2,hybridDP,start1,end1,start2,end2"
HYB_COLS = [*CSV_COLS.split(","), "n_bp"]

score_cols = ["len_guide", "len_partner", "E", "n_bp", *CSV_COLS.split(",")[1:]]
cols = ["dg_id", "n_reads", "gene_name.A", "gene_name.B", "gene_type.A", "gene_type.B",
        "guide_arm", "guide_name", "guide_id", *score_cols]


def write(df, path, columns):
    df.reindex(columns=columns).to_csv(path, sep="\t", index=False, na_rep="NA")


sno_tab = pd.read_csv(snakemake.input.snorna_list, sep="\t", header=None, dtype=str, comment="#")
sno_list = sno_tab[3 if sno_tab.shape[1] >= 4 else 0].str.strip()
sno_ids = set(sno_list.str.split("-").explode())

dg = pd.read_csv(snakemake.input.dg, sep="\t", dtype={"chromA": str, "chromB": str})

# keep only listed snoRNA - partner DGs
a_sub = dg["gene_id.A"].isin(sno_ids) & dg["gene_type.B"].isin(partner)
b_sub = dg["gene_id.B"].isin(sno_ids) & dg["gene_type.A"].isin(partner)
n_all = len(dg)
sub = dg[a_sub | b_sub].reset_index(drop=True)
guide_A = a_sub[a_sub | b_sub].to_numpy()
print(f"{n_all} DGs; {len(sub)} listed snoRNA - {'/'.join(partner)} DGs to score",
      file=sys.stderr)

# nothing to score
if sub.empty:
    write(sub, snakemake.output.tsv, cols)
    print("no snoRNA - partner DGs; wrote empty table", file=sys.stderr)
    sys.exit(0)

fa = Fasta(snakemake.input.fasta, indexname=snakemake.input.fai, as_raw=True,
           sequence_always_upper=True, rebuild=False)


def arm_seq(chrom, start, end, strand):
    # DuplexDiscovereR coordinates are 1-based, closed: exactly the DG arm
    seq = fa[chrom][int(start) - 1:int(end)]
    if strand == "-":
        seq = seq[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
    return seq.replace("T", "U")


def score(pair):
    t, q = pair
    cmd = ["IntaRNA", "-t", t, "-q", q, "--threads", "1",
           "--outMode", "C", "--outCsvCols", CSV_COLS, *INTARNA_OPTS]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"IntaRNA failed on\n  t={t}\n  q={q}\n{res.stderr}")
    # skip "# INFO : ..." notes
    lines = [l for l in res.stdout.strip().splitlines() if not l.startswith("#")]
    if len(lines) < 2:
        return {"E": float("nan"), "n_bp": 0}
    rec = dict(zip(lines[0].split(";"), lines[1].split(";")))
    # hybridDP is "((((&))))": one "(" per intermolecular base pair
    rec["n_bp"] = rec["hybridDP"].split("&")[0].count("(")
    return rec


def score_all(pairs):
    if pairs.empty:
        return pairs.reset_index(drop=True).reindex(columns=[*pairs.columns, *HYB_COLS])
    with ThreadPoolExecutor(max_workers=snakemake.threads) as pool:
        scores = list(pool.map(score, pairs.iloc[:, :2].itertuples(index=False, name=None)))
    return pd.concat([pairs.reset_index(drop=True), pd.DataFrame(scores)], axis=1)


# ---------------------------------------------------------------------------
# fold the snoRNA - partner DGs
# ---------------------------------------------------------------------------
arm_cols = {"A": ["chromA", "startA", "endA", "strandA"],
            "B": ["chromB", "startB", "endB", "strandB"]}
seq_A = pd.Series([arm_seq(*r) for r in sub[arm_cols["A"]].itertuples(index=False)], dtype=object)
seq_B = pd.Series([arm_seq(*r) for r in sub[arm_cols["B"]].itertuples(index=False)], dtype=object)

# guide = snoRNA arm, partner = the other arm
sub["guide_arm"] = np.where(guide_A, "A", "B")
sub["guide_seq"] = seq_A.where(guide_A, seq_B)
sub["partner_seq"] = seq_B.where(guide_A, seq_A)
sub["guide_name"] = np.where(guide_A, sub["gene_name.A"], sub["gene_name.B"])
sub["guide_id"] = np.where(guide_A, sub["gene_id.A"], sub["gene_id.B"])
sub["partner_id"] = np.where(guide_A, sub["gene_id.B"], sub["gene_id.A"])
sub["len_guide"] = sub["guide_seq"].str.len()
sub["len_partner"] = sub["partner_seq"].str.len()
del seq_A, seq_B

# fold each distinct sequence pair once
uniq = sub[["guide_seq", "partner_seq"]].drop_duplicates()
print(f"{len(uniq)} unique arm pairs to fold "
      f"(longest arm {max(sub['len_guide'].max(), sub['len_partner'].max())} nt)", file=sys.stderr)
scored = score_all(uniq)
sub = sub.merge(scored, on=["guide_seq", "partner_seq"], how="left")
write(sub, snakemake.output.tsv, cols)
print(f"scored {len(sub)} DGs; {sub['E'].notna().sum()} with a hybrid", file=sys.stderr)

print("Done", file=sys.stderr)
