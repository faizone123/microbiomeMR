import pandas as pd
import subprocess
from joblib import Parallel, delayed
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import re

moloc_result_path = "/data/slurm/wanghc/microbiome_QTL/moloc_gut_microbiome/moloc_gut_disease_MR/Sigmoid/Sigmoid.2MR.moloc"

# read tab-delimited file into dataframe
moloc_result = pd.read_csv(moloc_result_path, sep="\t", header=0)
moloc_result_select = moloc_result[(moloc_result['gene'] == 'CDK2AP1') & (moloc_result['outcome'] == 'genus.Allisonella.id.2174')]

gwas_meta_file = "/data/slurm/licy/xQTL_MR/1.Database/GWAS/GWAS_atlas/atlas_sp.list"

# read file: no header in file, so header=None, then assign names
gwas_meta = pd.read_csv(
    gwas_meta_file,
    sep="\t",
    header=None,
    names=["ID", "Ncases", "Nctrl", "N", "Type", "Description"]

)
moloc_result_select = moloc_result_select.reset_index(drop=True)
h = 0   # Python is 0-based index (R is 1-based)

Phe_exp   = moloc_result_select.loc[h, "exposure"]
Phe_out   = moloc_result_select.loc[h, "outcome"]
lead_SNP  = moloc_result_select.loc[h, "best_SNP_abc"]
diseases  = moloc_result_select.loc[h, "diseases_ID"]
pp_abc    = moloc_result_select.loc[h, "pp_abc"]
Diseases  = moloc_result_select.loc[h, "diseases"]

chr = "chr12"

ref_map = pd.read_csv(
    f"/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Colon-microbiome/eQTL-microbiome/00-common_all/{chr}.txt",
    sep="\t",
    header=None,
    names=["chr", "bp", "SNP", "ref_A1", "ref_A2"]
)

frq = pd.read_csv(
    f"/data/slurm/wanghc/b_file/EUR/{chr}.frq",
    sep="\t",
    header=None
)
frq = frq.rename(columns={0: "CHR", 1: "SNP", 2: "A1", 3: "A2", 4: "MAF", 5: "NCHROBS"})
exp_qtl = pd.read_csv(
  f"/data/slurm/wanghc/microbiome_QTL/MR_microbiome_gut/Micorbiome_eQTL/Microbiome_Sigmoid/Sigmoid/{chr}.1.txt.gz",
    sep="\t",
    header=None,
    names=["Phenotype", "rsid", "beta", "pval", "se", "maf", "samplesize", "effect_allele", "other_allele", "SNP"],
    skiprows=1,       # <-- skip the real header line so it doesn’t pollute your data
    low_memory=False
)


exp_qtl[["chr", "bp", "_1", "_2"]] = exp_qtl["rsid"].str.split(":", expand=True)
exp_qtl["bp"] = pd.to_numeric(exp_qtl["bp"], errors="coerce")


exp_qtl = exp_qtl[exp_qtl["Phenotype"] == Phe_exp]


exp_qtl = exp_qtl.merge(frq, on="SNP", how="inner")


exp_qtl["lead_SNP"] = exp_qtl["SNP"].apply(lambda x: "T" if x == lead_SNP else "F")
exp_qtl["type"] = "mol_exp"


exp_qtl = exp_qtl[["Phenotype", "SNP", "bp", "pval", "lead_SNP", "type"]]

out_qtl = pd.read_csv(
    f"/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/gut_microbiome_genus/{Phe_out}/{Phe_out}-{chr}.bp.5.txt.gz",
    sep="\t",
    header=0,
    names=["Phenotype", "chr", "SNP", "bp", "pval"]
)


out_qtl = out_qtl[out_qtl["Phenotype"] == Phe_out]


out_qtl = out_qtl.merge(frq, on="SNP", how="inner")


out_qtl["lead_SNP"] = out_qtl["SNP"].apply(lambda x: "T" if x == lead_SNP else "F")
out_qtl["type"] = "mol_out"


out_qtl = out_qtl[["Phenotype", "SNP", "bp", "pval", "lead_SNP", "type"]]

gwas_dat = pd.read_csv(
    f"/data/slurm/wanghc/microbiome_QTL/moloc_gut_microbiome/diseases/ieu_atlas/{diseases}/{chr}.txt.gz",
    sep="\t",
    header=0,
    names=["SNP", "A1_gwas", "A2_gwas", "BETA", "SE", "MAF", "PVAL"]
)
N_val = gwas_meta.loc[gwas_meta["ID"] == diseases, "N"].values[0]
gwas_dat["N"] = N_val
gwas_dat = gwas_dat.merge(ref_map, on="SNP", how="inner")
gwas_dat = gwas_dat.merge(frq, on="SNP", how="inner")
gwas_dat = gwas_dat[
    ((gwas_dat["A1_gwas"] == gwas_dat["A1"]) & (gwas_dat["A2_gwas"] == gwas_dat["A2"])) |
    ((gwas_dat["A2_gwas"] == gwas_dat["A1"]) & (gwas_dat["A1_gwas"] == gwas_dat["A2"]))
]
gwas_dat["lead_SNP"] = gwas_dat["SNP"].apply(lambda x: "T" if x == lead_SNP else "F")
gwas_dat["type"] = "gwas"
gwas_dat["Phenotype"] = diseases
gwas_dat = gwas_dat[["Phenotype", "SNP", "bp", "PVAL", "lead_SNP", "type"]]
gwas_dat = gwas_dat.rename(columns={"PVAL": "pval"})
com_SNP = set(exp_qtl["SNP"]).intersection(out_qtl["SNP"]).intersection(gwas_dat["SNP"])
com_SNP_nolead = [s for s in com_SNP if s != lead_SNP]


LD_list = pd.DataFrame([{"SNP": lead_SNP, "Rsq": 1.0}])



def compute_ld(snp):
    cmd = [
        "/data/slurm/wanghc/plink",
        "--bfile", "/data/slurm/licy/xQTL_MR/1.Database/Ref_panel/1kg_v3/EUR",
        "--r2", "--ld", lead_SNP, snp
    ]
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        
        for line in result.stdout.splitlines():
            if "R-sq" in line:
                # use regex to extract the number after R-sq
                match = re.search(r"R-sq\s*=\s*([0-9.eE-]+)", line)
                if match:
                    val = float(match.group(1))
                    return {"SNP": snp, "Rsq": val}
        return {"SNP": snp, "Rsq": None}
    except Exception as e:
        print(f"Error with SNP {snp}: {e}")
        return {"SNP": snp, "Rsq": None}



LD_list0 = Parallel(n_jobs=10)(
    delayed(compute_ld)(snp) for snp in com_SNP_nolead
)


LD_list0 = pd.DataFrame(LD_list0)
LD_list = pd.concat([LD_list, LD_list0], ignore_index=True)
exp_qtl["pval"] = pd.to_numeric(exp_qtl["pval"], errors="coerce")

# bind rows and keep only common SNPs
rbind_qtl = pd.concat([
    exp_qtl[exp_qtl["SNP"].isin(com_SNP)],
    out_qtl[out_qtl["SNP"].isin(com_SNP)],
    gwas_dat[gwas_dat["SNP"].isin(com_SNP)]
])

# join with LD list
rbind_qtl = rbind_qtl.merge(LD_list, on="SNP", how="inner")

# enforce factor levels (order for plotting)
rbind_qtl["type"] = pd.Categorical(
    rbind_qtl["type"],
    categories=["gwas", "mol_out", "mol_exp"],
    ordered=True
)

fig, axes = plt.subplots(
    nrows=len(rbind_qtl["type"].cat.categories),
    ncols=1,
    figsize=(12, 7),
    sharex=True
)

for ax, dtype in zip(axes, rbind_qtl["type"].cat.categories):
    df = rbind_qtl[rbind_qtl["type"] == dtype]

    # scatter by LD bins
    ax.scatter(df.loc[(df["lead_SNP"]=="F") & (df["Rsq"]<0.2), "bp"]/1e6,
               -np.log10(df.loc[(df["lead_SNP"]=="F") & (df["Rsq"]<0.2), "pval"]),
               c="#00008B", edgecolors="black", s=50, marker="o", label="Rsq<0.2")
    ax.scatter(df.loc[(df["lead_SNP"]=="F") & (df["Rsq"]>=0.2) & (df["Rsq"]<0.4), "bp"]/1e6,
               -np.log10(df.loc[(df["lead_SNP"]=="F") & (df["Rsq"]>=0.2) & (df["Rsq"]<0.4), "pval"]),
               c="#87CEEB", edgecolors="black", s=50, marker="o", label="0.2≤Rsq<0.4")
    ax.scatter(df.loc[(df["lead_SNP"]=="F") & (df["Rsq"]>=0.4) & (df["Rsq"]<0.6), "bp"]/1e6,
               -np.log10(df.loc[(df["lead_SNP"]=="F") & (df["Rsq"]>=0.4) & (df["Rsq"]<0.6), "pval"]),
               c="#006400", edgecolors="black", s=50, marker="o", label="0.4≤Rsq<0.6")
    ax.scatter(df.loc[(df["lead_SNP"]=="F") & (df["Rsq"]>=0.6) & (df["Rsq"]<0.8), "bp"]/1e6,
               -np.log10(df.loc[(df["lead_SNP"]=="F") & (df["Rsq"]>=0.6) & (df["Rsq"]<0.8), "pval"]),
               c="#FFA500", edgecolors="black", s=50, marker="o", label="0.6≤Rsq<0.8")
    ax.scatter(df.loc[(df["lead_SNP"]=="F") & (df["Rsq"]>=0.8), "bp"]/1e6,
               -np.log10(df.loc[(df["lead_SNP"]=="F") & (df["Rsq"]>=0.8), "pval"]),
               c="#FF0000", edgecolors="black", s=50, marker="o", label="Rsq≥0.8")
    ax.scatter(df.loc[df["lead_SNP"]=="T", "bp"]/1e6,
               -np.log10(df.loc[df["lead_SNP"]=="T", "pval"]),
               c="#A020F0", edgecolors="black", s=80, marker="D", label="Lead SNP")

    # style
    ax.set_ylabel("-log10(pval)")
    ax.set_title(dtype)
    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

axes[-1].set_xlabel("Position (Mb)")
