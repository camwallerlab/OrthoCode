#!/usr/bin/python3
import argparse
import pandas as pd
import numpy  as np
import itertools
from ete3 import Tree
from ete3.treeview.main import TreeStyle , NodeStyle
from ete3.treeview import faces
from tqdm import tqdm
parser = argparse.ArgumentParser(prog="OrthoCode.py",
                                 description="A simple program to determine origin and evolution of gene families",
                                 epilog="""LICENSE:
                                 Distributed under the GNU General Public License (GPLv3). See License.md
                                 https://github.com/vflorelo/OrthoCode""")
parser.add_argument("-g",
                    "--og_tsv_file",
                    type=argparse.FileType("r"),
                    required=True,
                    help="A tsv file with orthogroup assignments, one orthogroup per line, one species per column")
parser.add_argument("-x",
                    "--xcl_tsv_file",
                    type=argparse.FileType("r"),
                    required=False,
                    help="A tsv file with genes not in orthogroups, one gene per line, one species per column")
parser.add_argument("-t",
                    "--sp_tree_file",
                    type=argparse.FileType("r"),
                    required=True,
                    help="A species tree file in Newick format, species names must match those in the orthogroup file")
parser.add_argument("-p",
                    "--prefix",
                    type=str,
                    required=True,
                    help="A string to use as a prefix for output files")

args          = parser.parse_args()
og_tsv_file   = args.og_tsv_file
xcl_tsv_file  = args.xcl_tsv_file
sp_tree_file  = args.sp_tree_file
prefix        = args.prefix

anc_nodes_file = prefix + ".ancestral_nodes.tsv"
tree_svg_file  = prefix + ".tree.svg"

def big_sum(val_list):
    val_list = list(map(str, val_list))
    val_sum = ''.join(val_list)
    return val_sum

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

def node_layout(sub_node):
    nid        = str(sub_node.nid)
    node_str   = nid
    node_text  = faces.TextFace(node_str,fsize=10)
    faces.add_face_to_node(node_text,sub_node,0,position="branch-bottom")

tqdm.pandas()

print("Reading orthogroups file")
full_og_df = pd.read_csv(og_tsv_file, sep="\t",dtype=str).fillna('')

if( xcl_tsv_file != None):
    print("Reading exclusive genes file")
    xcl_df = pd.read_csv(xcl_tsv_file, sep="\t",dtype=str).fillna('')
    full_og_df = pd.concat([full_og_df,xcl_df],ignore_index=True)

og_df = full_og_df.copy()

species_list   = list(og_df.columns[1:])

print("Making presence/absence matrix")
for species in species_list:
    og_df[species] = og_df[species].progress_apply(lambda x: 1 if len(x) > 0 else 0)

print("Encoding orhtogroups")
og_df["Matrix"] = og_df[species_list].progress_apply(lambda x: big_sum(x),axis=1)
matrix_list = og_df["Matrix"].values.tolist()
full_og_df["Matrix"] = matrix_list

print("Reading species tree and assigning node numbers")
tree = Tree(sp_tree_file.name)
tree.ladderize()
counter = 0
for tree_node in tree.traverse():
    counter += 1
    tree_node.add_feature("nid",counter)

print("Saving tree with ancestral nodes to {}".format(tree_svg_file))
ts = TreeStyle()
ts.layout_fn = node_layout
ts.force_topology = True
nstyle = NodeStyle()
for tree_node in tree.traverse():
    tree_node.set_style(nstyle)
tree.render(tree_svg_file,tree_style=ts)

nr_matrix_list = list(set(og_df["Matrix"].values.tolist()))
nr_matrix_list.sort()
matrix_df = pd.DataFrame({"matrix": nr_matrix_list})

print("Calculating ancestral nodes based on presence of genes across species in the phylogeny")
matrix_df["anc_node"] = matrix_df["matrix"].progress_apply(lambda x: get_anc_node(x))
matrix_df = matrix_df.set_index("matrix")["anc_node"]

print("Mapping ancestral nodes to original orthogroups table")
full_og_df["anc_node"] = full_og_df["Matrix"].map(matrix_df).fillna(full_og_df["Matrix"])

del matrix_df

print("Saving final table with assigned ancestral nodes and matrices to {}".format(anc_nodes_file))
full_og_df.to_csv(anc_nodes_file,sep="\t",index=False)

node_df = full_og_df.copy()
node_df = node_df.set_index("Orthogroup")["anc_node"]

del og_df

print("Saving species-specific node assignments")
for species in species_list:
    out_tsv_file = species + ".nodes.tsv"
    sp_cols  = ["Orthogroup",species]
    sp_og_df = full_og_df.copy()
    sp_og_df = sp_og_df[sp_cols]
    sp_og_df[species] = sp_og_df[species].apply(lambda x: x if len(x) > 0 else np.nan)
    sp_og_df = sp_og_df.dropna()
    sp_og_df[species] = sp_og_df[species].progress_apply(lambda x: str(x).split(","))
    sp_og_df[species] = sp_og_df[species].progress_apply(lambda x: x.remove("") if "" in x else x)
    sp_df = sp_og_df.explode(species).rename(columns={species: "accession", "Orthogroup": "Orthogroup"})[["accession", "Orthogroup"]].reset_index(drop=True)
    sp_df["anc_node"] = sp_df["Orthogroup"].map(node_df).fillna(sp_df["Orthogroup"])
    sp_df.to_csv(out_tsv_file,sep="\t",index=False)
