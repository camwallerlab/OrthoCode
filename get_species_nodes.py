#!/usr/bin/python3
import pandas as pd
import sys
from tqdm import tqdm
import itertools
species = sys.argv[1]
out_tsv_file = species + ".Nodes.tsv"
columns=["Orthogroup",species]
og_nodes_df = pd.read_csv("Orthogroups.Nodes.tsv",sep="\t",dtype="str").fillna('')
og_nodes_df = og_nodes_df.set_index("Orthogroup")["anc_node"]
full_og_df = pd.read_csv("Orthogroups.Full.tsv",sep="\t",dtype="str")
full_og_df = full_og_df[columns]
full_og_df.dropna(inplace=True)
tqdm.pandas()
full_og_df[species] = full_og_df[species].progress_apply(lambda x: str(x).split(","))
full_og_df[species] = full_og_df[species].progress_apply(lambda x: x.remove("") if "" in x else x)
species_df = full_og_df.explode(species).rename(columns={species: "accession", "Orthogroup": "Orthogroup"})[["accession", "Orthogroup"]].reset_index(drop=True)
species_df["anc_node"] = species_df["Orthogroup"].map(og_nodes_df).fillna(species_df["Orthogroup"])
species_df.to_csv(out_tsv_file,sep="\t",index=False)