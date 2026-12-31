"""Cache the source tables and record input hashes and package versions."""

import hashlib
import importlib.metadata as md
import platform
import sys
import zipfile
from pathlib import Path

import pandas as pd

D = Path.home() / "Downloads"


def archive(n):
    return zipfile.ZipFile(D / (n + ".zip"))


z = archive("Processed_K50_dG_datasets")


def read(f, **opts):
    return pd.read_csv(z.open("Processed_K50_dG_datasets/" + f + ".csv"), **opts)


for k in ["Single", "Double", "Triple"]:
    read(k + "_DMS_list").to_pickle(k + ".pkl")
fig = pd.read_csv(
    archive("Data_tables_for_figs").open("Data_tables_for_figs/dG_for_double_mutants_Fig4.csv")
)
fig.to_pickle("fig.pkl")
cols = "name deltaG deltaG_95CI deltaG_95CI_high deltaG_95CI_low aa_seq mut_type WT_name WT_cluster dG_ML ddG_ML pair_name".split()
dat = read("Tsuboyama2023_Dataset2_Dataset3_20230416", usecols=cols, low_memory=False)
dat.to_pickle("dat.pkl")
files = [
    "AlphaFold_model_PDBs.zip",
    "Processed_K50_dG_datasets.zip",
    "Data_tables_for_figs.zip",
    "Pipeline_figure_model.zip",
    "frustratometer-0.3.2-py3-none-any.whl",
    "Tsuboyama_PMC10412457.html",
    "Supplementary_Information.pdf",
]
urls = ["https://zenodo.org/records/7992926/files/" + f + "?download=1" for f in files[:4]] + [
    "https://files.pythonhosted.org/packages/ef/7e/92759b99ac4e23897e360c6df7f695e7a7717457878cf090a5dd94948726/frustratometer-0.3.2-py3-none-any.whl",
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC10412457/",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/10412457/bin/41586_2023_6328_MOESM1_ESM.pdf",
]
rows = []
for name, url in zip(files, urls):
    f = next(p / name for p in [D, Path.home() / "OneDrive/Desktop"] if (p / name).exists())
    with f.open("rb") as fp:
        rows.append(
            [
                name,
                f.stat().st_size,
                hashlib.file_digest(fp, "sha256").hexdigest(),
                url,
                "2026-12-29",
            ]
        )
pd.DataFrame(rows, columns=["file", "bytes", "sha256", "url", "accessed"]).to_csv(
    "sources.csv", index=False
)
Path("requirements.txt").write_text(
    "# "
    + sys.version
    + " "
    + platform.platform()
    + "\n"
    + "\n".join(
        k + "==" + md.version(k)
        for k in [
            "pandas",
            "numpy",
            "scipy",
            "biopython",
            "matplotlib",
            "pypdf",
            "numba",
            "scikit-learn",
        ]
    )
)
print(dat.shape)
