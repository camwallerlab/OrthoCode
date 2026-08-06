#!/usr/bin/python3
import pandas as pd
import numpy as np
from tqdm import tqdm
sp_list_file  = "species_list"
sp_list_fh    = open(sp_list_file, "r") 
sp_list_data  = sp_list_fh.read() 
species_list  = sp_list_data.split("\n") 
species_list  = list(filter(None, species_list))
sp_list_fh.close()
presence_file = "Orthogroups.Presence.tsv"
tqdm.pandas()
presence_df  = pd.read_csv(presence_file,sep="\t").fillna("")
def big_sum(val_list):
    val_list = list(map(str, val_list))
    val_sum = ''.join(val_list)
    return val_sum
presence_df["Matrix"] = presence_df[species_list].progress_apply(lambda x: big_sum(x),axis=1)
presence_df = presence_df.drop(columns=species_list)
presence_df.to_csv("Orthogroups.Encoded.tsv",sep="\t",index=False)