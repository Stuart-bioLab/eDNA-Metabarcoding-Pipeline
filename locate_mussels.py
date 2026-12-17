# Collect samples. Generate manifest and blank map

import sys
import argparse
import pandas as pd
from pathlib import Path
import re
from collections import defaultdict
import shutil
import numpy as np
import subprocess

def get_args():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-m", "--metadata",
        help="Input metadata",
        default="LIVE_FoxRiver_eDNA_Field_Data_Clean.xlsx"
    )

    parser.add_argument(
        "-e", "--negatives",
        help="extraction and pcr negative map",
        default="all_sample_metadata.xlsx"
    )

    parser.add_argument(
        "-d", "--data",
        help="Path to dir containing sequence read files."
    )

    parser.add_argument(
        "-s", "--study",
        help="Target study to subset reads for."
    )

    parser.add_argument(
        "-f", "--file",
        help="Provide tsv mapping read prefix to filepath."
    )

    parser.add_argument(
        "--mussels",
        action="store_true",
        help="Get mussel samples only. Ignore mussel samples otherwise."
    )
    
    args = parser.parse_args()
    return args

def subset_metadata(metadata, study, outdir):
    """Subset metadata for target study. Return subset DataFrame and sample names for study."""
    meta_df = pd.read_excel(metadata) # read in excel file
    unnamed_cols = meta_df.columns[meta_df.columns.str.startswith("Unnamed")] # find unnamed columns (i don't know why they're here)
    meta_df.drop(unnamed_cols, axis=1, inplace=True) # drop unnamed cols

    if study != "AllSamples": # don't subset if looking at all samples
        meta_subset_df = meta_df[~meta_df[study].isna()] # subset dataframe for samples in target study
    else:
        meta_subset_df = meta_df

    meta_subset_df.to_csv(outdir / f"{study}_subset_metadata.tsv", sep="\t", index=False) # write out maybe i'll want to look at this idk

    sam_ids = list(meta_subset_df["Sample ID"]) # get list of sample names from study
    no_nan_sam_ids = [x for x in sam_ids if x is not np.nan]

    return meta_subset_df, no_nan_sam_ids

def fix_neg_prefix(prefix, mussels):
    if not mussels:
        if "-rep" in prefix: # neg-rep1 --> neg1-rep1; neg-rep11 --> neg2-rep1, e.g.
            rep_number = prefix.split("-rep")[-1]
            neg_number = "neg2" if len(rep_number) > 1 else "neg1"
            rep_number = rep_number[0]
        else: # neg1 --> neg3-rep1, e.g.
            rep_number = prefix[-1]
            neg_number = "neg3"
        prefix = f"{neg_number}-rep{rep_number}"

    else:
        rep_number = prefix.split("neg")[1][0]
        try:
            rep_number = int(rep_number)
        except ValueError:
            pass
        if "fallmussel" in prefix:
            neg_number = "neg1"
        elif "-mussel" in prefix:
            neg_number = "neg2"
            if rep_number == 1:
                rep_number = 2
            elif rep_number == 2:
                rep_number = 3
            elif rep_number == 4:
                rep_number = 4
            else:
                rep_number = 1
        else:
            neg_number = "neg3"
        prefix = f"{neg_number}-mussel-rep{rep_number}"
    
    return prefix

def find_read_files(data, mussels, outdir):
    """Search input dir for fastq files. Write out each read file paired with its prefix."""
    if not mussels:
        exclude_dirs = {"trimmed", "mussel", "$RECYCLE.BIN", "extra", "mitogenome_extra", "trimmed_fastq"} # ignore these directories for now
        read_paths = [ # get all fastq files from all subdirs
            p.resolve()
            for p in sorted(Path(data).rglob("*.fastq.gz")) # recursively extract all fastq files
            if exclude_dirs.isdisjoint(p.parts) # exclude paths that include above directories
            and "mussel" not in p.name
        ]
    
    else:
        exclude_dirs = {"BenMoginot", "RichaPatel"}
        read_paths = [
            p.resolve()
            for p in sorted(Path(data).rglob("*.fastq.gz"))
            if exclude_dirs.isdisjoint(p.parts)
            and "mussel" in p.name
            and "Fox" not in p.name
        ]

    outfile = outdir / "read_filepath_list.tsv"
    with open(outfile, "w") as f:
        f.write(f"read-prefix\tread-filepath\n") # header
        for p in read_paths: # iterate over all fastq files found by rglob
            split_path = p.name.split("_") # split just the name of the read file
            prefix = split_path[1] if split_path[0].startswith("SP") else split_path[0] # get prefix, dropping SP-## if necessary
            if "neg" in prefix:
                prefix = fix_neg_prefix(prefix, mussels)
            f.write(f"{prefix}\t{str(p)}\n") # write prefix and filepath
    
    sys.exit(0)
    
    return outfile

def get_filepaths(study_ids, infile):
    """Create dict that groups all read filepaths with their corresponding fastq prefix."""
    with open(infile, "r") as f:
        f.readline()
        lines = f.readlines()

    filepath_dict = defaultdict(list) # prefix: [read filepaths]
    for l in lines:
        prefix, filepath = l.split("\t")
        prefix = prefix.replace("-mussel", "")
        if prefix in study_ids:
            filepath_dict[prefix].append(filepath.strip())
    
    return filepath_dict

def write_sample_manifest(study_ids, reads_list, study, outdir):
    """Generate manifest file containing read filepaths for all available samples in target study"""
    filepath_dict = get_filepaths(study_ids, reads_list)

    outfile = outdir / f"{study}_manifest.tsv"
    seen_rep_ids = [] # store replicate ids here so we don't enter duplicates into the manifest
    with open(outfile, "w") as f:
        f.write("sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n")
        for v in filepath_dict.values():
            sorted_filepaths = sorted(v)
            for i in range(0, len(sorted_filepaths), 2):
                forward_path = sorted_filepaths[i]
                reverse_path = sorted_filepaths[i+1]
                split_file_name = forward_path.split("/")[-1].split("_")
                replicate_id = split_file_name[1] if split_file_name[0].startswith("SP") else split_file_name[0]
                if replicate_id not in seen_rep_ids:
                    f.write(f"{replicate_id}\t{forward_path}\t{reverse_path}\n")
                    seen_rep_ids.append(replicate_id)
    
    return outfile

def group_by_field_blank(df, study, mussels, outdir):
    """Write out file showing which field blank each sample was collected with."""
    df_groupby_date = df.groupby("Date Collected")["Sample ID"].apply(list) # attribute a list of samples collected to each date
    date_dict = df_groupby_date.to_dict() # convert to a dict where timestamp: [samples collected]

    fblank_date_dict = defaultdict(lambda: {"fblank": "NA", "sams": None})
    for date, sams in date_dict.items():
        fblank_date_dict[date]["sams"] = list(set(sams))
        fblank = next((x for x in sams if "FB" in x), None)
        if fblank:
            fblank_date_dict[date]["fblank"] = fblank
            fblank_date_dict[date]["sams"].remove(fblank)

    outfile = outdir / f"{study}_field_blank_map.tsv"
    with open(outfile, "w") as f:
        f.write(f"sample-id\t{study}-field-blank-id\tdate-collected\n")
        for k, v in fblank_date_dict.items():
            date = f"{k.month}/{k.day}/{k.year}" # reformat date
            fblank = v["fblank"]
            sams = v["sams"]
            if not mussels:
                for sam_id in sams:
                    f.write(f"{sam_id}\t{fblank}\t{date}\n")
            else:
                if not fblank == "NA":
                    fblank += "-mussel"
                for sam_id in sams:
                    sam_id += "-mussel"
                    f.write(f"{sam_id}\t{fblank}\t{date}\n")

    return outfile

def read_replicate_ids(infile):
    """Extract all replicate IDs from sample manifest."""
    replicate_id_list = []
    with open(infile, "r") as f:
        f.readline()
        for line in f.readlines():
            repid = line.split("\t")[0]
            if repid not in replicate_id_list:
                replicate_id_list.append(repid)

    return replicate_id_list

def get_eblanks(ids, meta):
    """Get all extraction blanks listed in input metadata."""
    file_ext = meta.split(".")[-1]
    if file_ext == "xlsx":
        neg_df = pd.read_excel(meta)
    elif file_ext == "csv":
        neg_df = pd.read_csv(meta)
    elif file_ext == "tsv":
        neg_df = pd.read_csv(meta, sep="\t")
    else:
        print("Invalid negative file.")
        sys.exit(1)

    neg_subset = neg_df[neg_df["Sample ID"].isin(ids)]
    eblanks = list(neg_subset["Extraction Negative"].dropna().unique())
    eblanks = [re.sub("-rep.", "", x) for x in eblanks]

    return eblanks

def append_negatives(input_manif, negative_metadata, reads_list, pcrneg_list, study, outdir):
    """Append extraction blanks to manifest so they can be run alongside regular samples."""
    rep_id_list = read_replicate_ids(input_manif)
    eblank_list = get_eblanks(rep_id_list, negative_metadata)

    neg_manif = outdir / f"{study}_manifest_with_negatives.tsv"
    shutil.copy(input_manif, neg_manif)

    neg_filepath_dict = defaultdict(list)
    with open(reads_list, "r") as f: # iterate over all retrieved read files
        f.readline()
        for line in f.readlines():
            sam_id, filepath = line.strip().split("\t") # get prefix and filepath
            if sam_id in eblank_list: # append eblank as-is
                file_name = filepath.split("/")[-1].split("_") # get file name to parse out replicate number
                rep_id = file_name[1] if "SP" in file_name[0] else file_name[0] # get sample id with replicate number
                neg_filepath_dict[rep_id].append(filepath)
            # elif "neg" in sam_id: # standardize pcr negative naming conventions
            #     if "-rep" in rep_id: # neg-rep1 --> neg1-rep1; neg-rep11 --> neg2-rep1, e.g.
            #         rep_number = rep_id.split("-rep")[-1]
            #         neg_id = "neg2" if len(rep_number) > 1 else "neg1"
            #         rep_id = f"{neg_id}-rep{rep_number[0]}"
            #     else: # neg1 --> neg2-rep1, e.g.
            #         neg_id = "neg3"
            #         rep_id = rep_id.replace("neg", f"{neg_id}-rep")
            #     pcrneg_list.append(neg_id) # store negatives to add to dict
            #     neg_filepath_dict[rep_id].append(filepath)
    
    with open(neg_manif, "a") as f:
        for rep_id, v in neg_filepath_dict.items():
            filepaths = "\t".join(v[:2])
            f.write(f"{rep_id}\t{filepaths}\n")
    
    neg_dict = {
        "eblanks": list(set(eblank_list)),
        "pcrnegs": list(set(pcrneg_list))
    }

    return neg_dict, neg_manif

def prune_manifest(input_manif, study, outdir):
    """If any files in a pair are empty, throw the pair out."""
    final_manif = outdir / f"final_{study}_manifest.tsv"
    skipped_manif = outdir / f"{study}_skipped_samples.tsv"

    pruned_samples = []
    skipped_samples = []
    with open(input_manif, "r") as f:
        f.readline()
        for line in f.readlines():
            left_sam, right_sam = line.strip().split("\t")[1:]

            for sample in [left_sam, right_sam]:
                result = subprocess.run( # check integrity of forward and reverse read files
                    ["gzip", "-t", sample],
                    capture_output=True,
                    text=True
                )

                if len(result.stderr) > 0: # if either file returns an error, skip it 
                    skipped_samples.append(line)
                    break # exit loop so file are not appended to final manifest

            else: # if both files are good, include in final manifest
                pruned_samples.append(line)

    with open(final_manif, "w") as f:
        f.write(f"sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n")
        for line in pruned_samples:
            f.write(line)

    with open(skipped_manif, "w") as f:
        f.write(f"sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n")
        for line in skipped_samples:
            f.write(line)

    return

def build_blank_metadata(fb_file, neg_dict, study, outdir):
    """Compine extraction blank and field blank maps into one metadata file."""
    fblank_lines = []
    with open(fb_file, "r") as f:
        f.readline()
        for line in f.readlines():
            fblank_lines.append(line.split("\t")[:2])

    outfile = outdir / f"final_{study}_blank_metadata.tsv"
    with open(outfile, "w") as f:
        f.write("sample-id\tfield-blank-id\textraction-blank\tpcr-negative\n")
        for sam, fb in fblank_lines:
            f.write(f"{sam}\t{fb}\tN\tN\n")
        for eb in neg_dict["eblanks"]:
            f.write(f"{eb}\tNA\tY\tN\n")
        for pn in neg_dict["pcrnegs"]:
            f.write(f"{pn}\tNA\tN\tY\n")

    return

def main():
    args = get_args()
    data = args.data
    reads_list = args.file
    study = args.study
    metadata = args.metadata
    negative_map = args.negatives
    mussels = args.mussels

    studies = ["DamBaseline", "JuneJulyTemporal", "EbonyTemporal", "Filter_5.0v0.45", "FoxSurvey"]

    if study == "d":
        study = "DamBaseline"
    if study == "j":
        study = "JuneJulyTemporal"
    if study == "e":
        study = "EbonyTemporal"
    if study == "f":
        study = "Filter_5.0v0.45"
    if study == "s":
        study = "FoxSurvey"

    if study not in studies:
        print("Possible studies include", end=" ")
        print(", ".join(studies))
        sys.exit(1)

    neg_file_ext = negative_map.split(".")[-1]
    valid_extensions = ["xlsx", "csv", "tsv"]
    if neg_file_ext not in valid_extensions:
        print("Please pass excel, csv, or tsv file to --negatives")
        sys.exit(1)

    parent_dir = Path("sample_mapping_files")
    if mussels:
        outdir = parent_dir / f"{study}_mussels"
    else:
        outdir = parent_dir / study
    outdir.mkdir(exist_ok=True, parents=True)
    meta_study_df, study_ids = subset_metadata(metadata, study, outdir)
    
    if not reads_list:
        if data:
            reads_list = find_read_files(data, mussels, outdir)
        else:
            if not reads_list:
                print("Supply path to data dir.")
                sys.exit(1)
    
    study_manif = write_sample_manifest(study_ids, reads_list, study, outdir)

    fblank_map_file = group_by_field_blank(meta_study_df, study, mussels, outdir)

    neg_dict, neg_manif = append_negatives(study_manif, negative_map, reads_list, study, outdir)

    prune_manifest(neg_manif, study, outdir)

    build_blank_metadata(fblank_map_file, neg_dict, study, outdir)

if __name__ == "__main__":
    main()