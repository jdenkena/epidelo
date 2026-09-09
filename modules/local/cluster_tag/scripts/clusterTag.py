###### tag reads by cluster
import os
import pandas as pd
import numpy as np
import argparse

def parse_args():
    """
    Commandline parser

    :param argv: Command line arguments
    :type argv: List
    """
    usage = "Tag reads by Methylation Cluster Identity"
    parser = argparse.ArgumentParser(
        description=usage, formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument("--clusterReadNames", type=str,
        help="Full path to and file name of clusterReadName assignent from nPhase")

    parser.add_argument("--phasedDataSimple", type=str,
        help="Full path to and file name of phasedDataSimple assignent from nPhase")

    parser.add_argument("--pathToSam", type=str,
        help="Full path to and file name of sam file")

    parser.add_argument("--pathToSamTagged", type=str,
        help="Full path to and file name of output sam file", default="")

    args = parser.parse_args()

    return args

def split_rvm_cluster(cluster):
    if "_mergedCluster_" in cluster:
        rvm, cluster_local = cluster.split("_mergedCluster_", 1)
        cluster_local = "mergedCluster_" + cluster_local
    elif "_cluster" in cluster:
        rvm, cluster_local = cluster.split("_cluster", 1)
        cluster_local = "cluster" + cluster_local
    else:
        raise ValueError(f"Cannot parse RVM-prefixed cluster name: {cluster}")

    return rvm, cluster_local

def tagByCluster(clusterNamesPath, phasedSimplePath, pathToSam, pathToSamTagged):
    print("Start Clustertagging ...")
    
    ## read table of cluster assignments per read
    clusterNames = pd.read_table(clusterNamesPath, sep="\t", header = None, names = ["cluster", "read"])
    clusterNames = clusterNames.drop_duplicates()

    # extract rvm and local clustername
    clusterNames[["rvm", "cluster_local"]] = clusterNames["cluster"].apply(
        lambda x: pd.Series(split_rvm_cluster(x))
    )   

    # number of distinct clusters assigned to a read within each RVM
    n_clusters = (
        clusterNames
        .groupby(["read", "rvm"])["cluster"]
        .transform("nunique")
    )

    # discard only ambiguous assignments WITHIN an RVM
    clusterNames = clusterNames[n_clusters == 1]

    # read table of phased cluster and their genomic coordinates
    phasedSimple = pd.read_table(phasedSimplePath, sep = "\t", header = None, names = ["cluster", "start", "end", "chr", "idx"])
    
    ## reduce to one region per cluster
    duplicated = set()
    for i in phasedSimple["idx"]:
        if list(phasedSimple["idx"]).count(i) > 1:
            duplicated.add(i)

    duplicated = sorted(duplicated)
    for i in duplicated:
        ci = phasedSimple[phasedSimple["idx"] == i]
        c = ci[ci["start"] == min(ci["start"])]
        c.at[c.index[0],"end"] = max(ci["end"])
        phasedSimple = phasedSimple.drop(phasedSimple[phasedSimple["idx"] == i].index)
        phasedSimple = pd.concat([phasedSimple, c], sort=False, ignore_index = True)

    phasedSimple = phasedSimple.sort_values(by=["chr", "start", "end"], ignore_index = True)
    phasedSimple["super"] = 0
    
    # index count overlapping clusters
    reduced = {"super" :[1], "start": [phasedSimple.loc[0,"start"]], "end": [phasedSimple.loc[0,"end"]], "chr": [phasedSimple.loc[0,"chr"]], "n": 0}
    reduced = pd.DataFrame(reduced)

    for i, row in phasedSimple.iterrows():
        r = reduced.loc[len(reduced)-1]
        if (len(set(range(row["start"], row["end"]+1)) & set(range(r["start"], r["end"]+1))) > 0) & (row["chr"] == r["chr"]):
            #r.at["n"] = r.at["n"] + 1
            reduced.loc[len(reduced)-1,"n"] = reduced.loc[len(reduced)-1,"n"] + 1
            if row["start"] < r["start"]:
                reduced.loc[len(reduced)-1,"start"] = row.loc["start"]
            if row["end"] > r["end"]:
                reduced.loc[len(reduced)-1,"end"] = row.loc["end"]
        else:
            new = pd.DataFrame({"super" :[r["super"]+1], "start": [row.loc["start"]], "end": [row.loc["end"]], "chr": [row.loc["chr"]], "n": 1})
            reduced = pd.concat([reduced, new], sort=False, ignore_index = True)

    for i, row in reduced.iterrows():
        phasedSimple.loc[(phasedSimple["start"] >= row["start"]) & (phasedSimple["end"] <= row["end"]) & (phasedSimple["chr"] == row["chr"]), "super"] = row["super"]

    phasedSimple = phasedSimple.sort_values(by=["super"], ignore_index = True)
    phasedSimple["super_idx"] = 0
    n = 1
    super = 1
    for i in range(0, len(phasedSimple)):
        if phasedSimple.loc[i,"super"] == super:
            phasedSimple.loc[i,"super_idx"] = n
            n += 1
        else:
            n = 1
            phasedSimple.loc[i,"super_idx"] = n
            n += 1
            super += 1

    ## tag reads in samfile
    if pathToSamTagged == "":
        longReads = "/".join(pathToSam.split("/")[:-1]) 
        if longReads == "": 
            longReads = "."
        samTagged = open(longReads + "/" + phasedID + ".sam", "w")
    else: 
        samTagged = open(pathToSamTagged, "w")

    with open(pathToSam, "r") as samfile:
        for linesam in samfile:
            if linesam[0] == "@":
                samTagged.write(linesam)
                continue
            if linesam.split("\t")[0] in clusterNames.values:
                r = linesam.split("\t")[0]

                assignments = clusterNames[clusterNames["read"] == r]
                if len(assignments) == 0:
                    samTagged.write(linesam)
                else:
                    for _, assignment in assignments.iterrows():
                        c = assignment["cluster"]
                        cluster_local = assignment["cluster_local"]

                        # determine MC / CI / PS for this cluster
                        p = phasedSimple[phasedSimple["cluster"] == c]
                        super_idx = p["super_idx"].tolist()[0]
                        super = p["super"].tolist()[0]
                        cluster_id = cluster_local
                        line = linesam.rstrip("\n")
                        line += "\tMC:i:" + str(super_idx)
                        line += "\tCI:i:" + str(cluster_id)
                        line += "\tPS:i:" + str(super) + str(super_idx)
                        line += "\n"
                        samTagged.write(line)    
            else:
                samTagged.write(linesam)

    samTagged.close()

def main():
    """
    Tag reads in sam file by cluster identity

    :param argv: Command line arguments
    :type argv: list
    :return: None
    :rtype: NoneType
    """
    args = parse_args()

    clusterNamesPath = args.clusterReadNames
    phasedSimplePath = args.phasedDataSimple
    pathToSam = args.pathToSam
    pathToSamTagged = args.pathToSamTagged
	
    tagByCluster(clusterNamesPath, phasedSimplePath, pathToSam, pathToSamTagged)
    

if __name__ == "__main__":
	main()