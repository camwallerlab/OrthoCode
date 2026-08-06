#!/usr/bin/python3
import pandas as pd
from ete3 import Tree, TreeStyle, NodeStyle, faces
import sys
import numpy as np
from tqdm import tqdm
import itertools
enc_og_df      = pd.read_csv("Orthogroups.Encoded.tsv",sep="\t",dtype="str").fillna('')
sp_list_fh     = open("species_list", "r")
sp_list_data   = sp_list_fh.read()
species_list   = sp_list_data.split("\n")
species_list   = list(filter(None, species_list))
species_count  = len(species_list)
sp_list_fh.close()
tree = Tree("species_tree.nwk")
tree.ladderize()
counter = 0
for tree_node in tree.traverse():
    counter += 1
    tree_node.add_feature("nid",counter)
nr_matrix_list = list(set(enc_og_df["Matrix"].values.flatten().tolist()))
nr_matrix_list.sort()
matrix_df = pd.DataFrame({"matrix": nr_matrix_list})
def get_anc_node(matrix):
    presence_list = list(matrix)
    sub_sp_list   = []
    for presence,species in zip(presence_list,species_list):
        if(presence == "1"):
            sub_sp_list.append(species)
    sub_sp_count = len(sub_sp_list)
    if (sub_sp_count == 1):
        anc_node = tree.get_leaves_by_name(sub_sp_list[0])[0].nid
    else:
        common_anc   = tree.get_common_ancestor(sub_sp_list)
        anc_node  = common_anc.nid
    return anc_node
tqdm.pandas()
matrix_df["anc_node"] = matrix_df["matrix"].progress_apply(lambda x: get_anc_node(x))
matrix_df = matrix_df.set_index("matrix")["anc_node"]
enc_og_df["anc_node"] = enc_og_df["Matrix"].map(matrix_df).fillna(enc_og_df["Matrix"])
enc_og_df = enc_og_df.drop(columns="Matrix")
enc_og_df.to_csv("Orthogroups.Nodes.tsv",sep="\t",index=False)
svg_file = "species_tree.svg"
def node_layout(sub_node):
    nid        = str(sub_node.nid)
    node_str   = nid
    node_text  = faces.TextFace(node_str,fsize=10)
    faces.add_face_to_node(node_text,sub_node,0,position="branch-bottom")
ts = TreeStyle()
ts.layout_fn = node_layout
ts.force_topology = True
nstyle = NodeStyle()
for tree_node in tree.traverse():
    tree_node.set_style(nstyle)
tree.render(svg_file,tree_style=ts)
