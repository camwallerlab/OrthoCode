#!/usr/bin/python3
import itertools
import numpy   as np
import pandas  as pd
import re
from ete3 import Tree, TreeStyle, NodeStyle, faces
from   tqdm    import tqdm
species_list_fh   = open("species_list", "r") 
species_list_data = species_list_fh.read() 
species_list      = species_list_data.split("\n") 
species_list      = list(filter(None, species_list))
species_list_fh.close()
species_count     = len(species_list)
enc_og_df  = pd.read_csv("Orthogroups.Encoded.tsv",sep="\t",dtype=str)
control_df = pd.read_csv("control_file.tsv",  sep="\t",dtype=str)
name_list  = control_df["name"].values.flatten().tolist()

tree = Tree("species_tree.nwk")
tree.ladderize()
counter = 0
for tree_node in tree.traverse():
    counter += 1
    tree_node.add_feature("nid",counter)

def get_matrix_re(exclude, include, fixed):
    include_node_list  = include.split(",")
    exclude_node_list  = exclude.split(",")
    fixed_node_list    = fixed.split(",")
    include_node_list  = list(filter(None, include_node_list))
    exclude_node_list  = list(filter(None, exclude_node_list))
    fixed_node_list    = list(filter(None, fixed_node_list))
    include_node_list  = list(map(int, include_node_list))
    exclude_node_list  = list(map(int, exclude_node_list))
    fixed_node_list    = list(map(int, fixed_node_list))
    exclude_species_list = []
    exclude_index_list   = []
    include_species_list = []
    include_index_list   = []
    fixed_species_list   = []
    fixed_index_list     = []
    for exclude_node in exclude_node_list:
        for tree_node in tree.traverse():
            nid = tree_node.nid
            if(nid==exclude_node):
                excl_sp_list = tree_node.get_leaf_names()
                exclude_species_list.extend(excl_sp_list)
    for include_node in include_node_list:
        for tree_node in tree.traverse():
            nid = tree_node.nid 
            if(nid==include_node):
                incl_sp_list = tree_node.get_leaf_names()
                include_species_list.extend(incl_sp_list)
    for fixed_node in fixed_node_list:
        for tree_node in tree.traverse():
            nid = tree_node.nid 
            if(nid==fixed_node):
                fix_sp_list = tree_node.get_leaf_names()
                fixed_species_list.extend(fix_sp_list)
    for sp_index,sp_name in enumerate(species_list):
            if sp_name in exclude_species_list:
                exclude_index_list.append(sp_index)
            if sp_name in include_species_list:
                include_index_list.append(sp_index)
            if sp_name in fixed_species_list:
                fixed_index_list.append(sp_index)
    include_index_count = len(include_index_list)
    exclude_index_count = len(exclude_index_list)
    fixed_index_count   = len(fixed_index_list)
    include_base_str = ["."] * include_index_count
    exclude_base_str = ["0"] * exclude_index_count
    fixed_base_str   = ["1"] * fixed_index_count
    re_base_arr  = np.array(["."] * species_count)
    re_base_arr[include_index_list] = include_base_str
    re_base_arr[exclude_index_list] = exclude_base_str
    re_base_arr[fixed_index_list]   = fixed_base_str
    re_base_list = re_base_arr.tolist()
    min_count = fixed_index_count + 1
    matrix_re = "".join(re_base_list)
    matrix_re = "^" + matrix_re + "$"
    return matrix_re, min_count
def big_sum(matrix_str):
    matrix_list = list(matrix_str)
    matrix_list = list(map(int, matrix_list))
    matrix_sum = sum(matrix_list)
    return matrix_sum
out_dict = {}
tqdm.pandas()
for name in name_list:
    name_df   = control_df.copy()
    name_df   = name_df[name_df["name"]==name]
    include   = name_df["include"].values.flatten().tolist()[0]
    exclude   = name_df["exclude"].values.flatten().tolist()[0]
    fixed     = name_df["fixed"].values.flatten().tolist()[0]
    matrix_re, min_count = get_matrix_re(exclude,include,fixed)
    tmp_df = enc_og_df.copy()
    tmp_df = tmp_df[tmp_df["Matrix"].str.match(rf"{matrix_re}")]
    tmp_df["Matrix_Sum"] = tmp_df["Matrix"].progress_apply(lambda x: big_sum(x))
    tmp_df = tmp_df[tmp_df["Matrix_Sum"]>=min_count]
    tmp_df["Orthogroup"].to_csv(name + ".idlist",sep="\t",index=False,header=False)