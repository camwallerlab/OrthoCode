#!/usr/bin/python3
import argparse
import pandas as pd
import numpy as np
parser = argparse.ArgumentParser(prog="get_one_to_one.py",
                                 description="A simple script to get one to one homologues from Orthogroups files produced by orthofinder")
parser.add_argument("-t",
                    "--tsv_file",
                    type=argparse.FileType("r"),
                    required=True,
                    help="A tsv file containing orthogroups, one species per column, first column is the orthogroup name")
parser.add_argument("-a",
                    "--species_a",
                    type=str,
                    required=True,
                    help="Name of one of the species to compare")
parser.add_argument("-b",
                    "--species_b",
                    type=str,
                    required=True,
                    help="Name of one of the species to compare")
parser.add_argument("-o",
                    "--out_file",
                    type=argparse.FileType("w"),
                    required=True,
                    help="The name of your output file")
args      = parser.parse_args()
tsv_file  = args.tsv_file
species_a = args.species_a
species_b = args.species_b
out_file  = args.out_file
def expand_list(str_a,str_b):
    xp_list = []
    if(pd.isna(str_a)):
        list_a = [""]
    else:
        list_a = str_a.split(",")
    if(pd.isna(str_b)):
        list_b = [""]
    else:
        list_b = str_b.split(",")
    for accession_a in list_a:
        for accession_b in list_b:
            out_list = [accession_a,accession_b]
            xp_list.append(out_list)
    return xp_list
full_df = pd.read_csv(tsv_file,sep="\t")
sub_df = full_df.copy()
sub_df[[species_a,species_b]]
sub_df[[species_a,species_b]].dropna(how="any",inplace=True)
sub_df = sub_df[(sub_df[species_a].notna()) & (sub_df[species_b].notna())]
sub_df["xp"] = sub_df.apply(lambda x: expand_list(x[species_a],x[species_b]),axis=1)
out_list = sub_df["xp"].sum()
out_df = pd.DataFrame(out_list, columns=[species_a,species_b])
out_df.to_csv(out_file,sep="\t",index=False)