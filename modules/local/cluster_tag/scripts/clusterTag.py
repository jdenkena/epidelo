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

    parser.add_argument("--phasedPath", type=str,
                        help="Path to where results from phasing are located", default = "./")
    parser.add_argument("--phasedID", type=str,
                        help="Prefix to files containing phasing results (\"*_phasedDataSimple.tsv\" and \"*clusterReadNames.tsv\").",
                        default = "")
    parser.add_argument("--sampleName", type=str,
        help="Sample Name parameter from nPhase", default = "sample")

    parser.add_argument("--minOvl", type=float,
        help="Minimal Overlap parameter from nPhase", default = 0.1)

    parser.add_argument("--maxID", type=float,
        help="MaxID parameter from nPhase", default = 0.1)

    parser.add_argument("--minSim", type=float,
        help="minimal Similarity parameter from nPhase", default = 0.01)

    parser.add_argument("--minLen", type=float,
        help="minimal Length parameter from nPhase", default = 0)

    parser.add_argument("--pathToSam", type=str,
        help="Full path to and file name of sam file")

    parser.add_argument("--pathToSamTagged", type=str,
        help="Full path to and file name of output sam file", default="")

    args = parser.parse_args()

    return args


def tagByCluster(phasedPath, phasedID, sampleName, minOvl, maxID, minSim, minLen, pathToSam, pathToSamTagged):
    print("Start Clustertagging ...")
    if phasedID == "":
        phasedID = "_".join([str(sampleName), str(minOvl), str(minSim), str(maxID), str(minLen)])
    
    ## read table of cluster assignments per read
    clusterNamesPath = phasedPath + "/" + phasedID + "_clusterReadNames.tsv"
    clusterNames = pd.read_table(clusterNamesPath, sep="\t", header = None, names = ["cluster", "read"])
    clusterNames = clusterNames.drop_duplicates()
    # remove reads assgined to more than one cluster completely
    clusterNames = clusterNames.drop_duplicates(subset=["read"], keep=False)
    clusters = clusterNames.drop_duplicates(subset=["cluster"])
    clusters = clusters[["cluster"]]

    # read table of phased cluster and their genomic coordinates
    phasedSimplePath = phasedPath + phasedID + "_phasedDataSimple.tsv"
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
                # add haplotag to the read
                c = clusterNames.loc[clusterNames[clusterNames["read"] == r].index, "cluster"].tolist()[0]
                p = phasedSimple[phasedSimple["cluster"] == c]
                super_idx = p["super_idx"].tolist()[0]
                super = p["super"].tolist()[0]
                if "merged" in c:
                    id = c.split("_")[1]
                else:
                    id = c.split("cluster")[1]
                line = linesam[:-1] + "\t" + "MC:i:" + str(super_idx)
                line = line + "\t" + "CI:i:" + str(id)
                line = line + "\t" + "PS:i:" + str(super) + str(super_idx)
                line = line + "\n"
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

    phasedPath = args.phasedPath
    phasedID = args.phasedID
    sampleName = args.sampleName
    minOvl = args.minOvl
    maxID = args.maxID
    minSim = args.minSim
    minLen = args.minLen
    pathToSam = args.pathToSam
    pathToSamTagged = args.pathToSamTagged
	
    tagByCluster(phasedPath, phasedID, sampleName, minOvl, maxID, minSim, minLen, pathToSam, pathToSamTagged)
    

if __name__ == "__main__":
	main()