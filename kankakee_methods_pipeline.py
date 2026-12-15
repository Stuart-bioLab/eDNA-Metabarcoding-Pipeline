import argparse
import configparser
from pathlib import Path
from datetime import datetime
import logging
import subprocess
from Bio.Seq import Seq
import sys
import shutil
import pandas as pd
from collections import defaultdict
import re

def load_config(config_file):
    """Load configuration file."""
    config = configparser.ConfigParser()
    config.read(config_file) # read in default arguments from config file
    return config

def get_args(config):
    """Read in command line arguments and set config file defaults as values if none are given."""
    parser = argparse.ArgumentParser(
        description="Run eDNA pipeline"
    )

    parser.add_argument(
        "--manifest",
        default=None,
        help="manifest file mapping sample ids to read paths"
    )

    parser.add_argument(
        "--threads",
        default=config["PARAMETERS"]["threads"],
        help="Number of CPU cores to use for applicable functions"
    )

    parser.add_argument( # MIGHT ONLY KEEP THIS FOR DEVELOPMENT
        "--archive",
        default=None,
        help="supply archive file to skip importing step"
    )

    parser.add_argument(
        "--forward_primer",
        default=config["PRIMERS"]["forward"],
        help="forward primer sequence"
    )

    parser.add_argument(
        "--reverse_primer",
        default=config["PRIMERS"]["reverse"],
        help="reverse primer sequence"
    )

    parser.add_argument(
        "--trim_forward",
        default=config["PARAMETERS"]["trim_forward"],
        help="quality info for dada2. where to trim forward reads before denoising"
    )

    parser.add_argument(
        "--trim_reverse",
        default=config["PARAMETERS"]["trim_reverse"],
        help="quality info for dada2. where to trim reverse reads before denoising"
    )

    parser.add_argument(
        "--trunc_forward",
        default=config["PARAMETERS"]["trunc_forward"],
        help="quality info for dada2. where to truncate forward reads before denoising"
    )

    parser.add_argument(
        "--trunc_reverse",
        default=config["PARAMETERS"]["trunc_reverse"],
        help="quality info for dada2. where to truncate reverse reads before denoising"
    )
    
    parser.add_argument(
        "--crabs_database_tax",
        default=config["DATABASES"]["crabs_database_tax"],
        help="refrence database taxa file in QIIME format for vsearch and naive bayes taxonomy assignment steps"
    )
    
    parser.add_argument(
        "--crabs_database_seq",
        default=config["DATABASES"]["crabs_database_seq"],
        help="refrence database seq file in QIIME format for vsearch and naive bayes taxonomy assignment steps"
    )

    parser.add_argument(
        "--blast_database_tax",
        default=config["DATABASES"]["blast_database_tax"],
        help="refrence database tax file in QIIME format for BLAST"
    )

    parser.add_argument(
        "--blast_database_seq",
        default=config["DATABASES"]["blast_database_seq"],
        help="refrence database seq file in QIIME format for BLAST"
    )

    parser.add_argument(
        "--perc_identity",
        default=config["PARAMETERS"]["perc_identity"],
        help="minimum percent identity accepted for blast hits"
    )

    parser.add_argument(
        "--query_cov",
        default=config["PARAMETERS"]["query_cov"],
        help="minimum alignment coverage accepted for blast hits"
    )

    parser.add_argument(
        "--max_accepts",
        default=config["PARAMETERS"]["max_accepts"],
        help="maximum number of hits to keep for blast query"
    )

    parser.add_argument(
        "--blank_metadata",
        default=None,
        help="map pairing samples with respective field and extraction blanks"
    )

    parser.add_argument(
        "--output",
        default=None,
        help="name of output directory"
    )

    parser.add_argument( # subset for just fish taxa
        "--fishes",
        action="store_true"
    )

    parser.add_argument( # FOR DEVELOPMENT
        "--assign_tax",
        default=None
    )

    parser.add_argument( # FOR DEVELOPMENT
        "--post_tax",
        default=None
    )

    return parser.parse_args()

def create_outdir(outdir):
    """Create output directory named with the current time to differentiate runs."""
    if not outdir:
        base = "results"
        run_id = datetime.now().strftime("%Y%m%d_%H%M%S")
        outdir = Path(base) / run_id
        outdir.mkdir(parents=True) # make results dir if it does not exist yet
    else:
        outdir = Path(outdir).resolve()
        if outdir.is_dir():
            print(f"Output directory {outdir} already exists")
            sys.exit(1)
        outdir.mkdir(parents=True)
    return outdir

def setup_logger(log_file):
    """Initialize log file."""
    logger = logging.getLogger(__name__) # initialize logger and name it after this script
    logger.setLevel(logging.INFO) # show everything but debug information

    file_handler = logging.FileHandler(log_file) # send log messages to this file
    file_handler.setLevel(logging.INFO)

    formatter = logging.Formatter(
        "%(asctime)s - %(levelname)s - %(message)s"
    )
    file_handler.setFormatter(formatter) # show time, level, and message in the log

    logger.addHandler(file_handler) # tell logger where to send messages

    return logger

def load_database(logger, tax_arg, seq_arg):
    ref_tax = Path(tax_arg).resolve()
    ref_seq = Path(seq_arg).resolve()
    if not ref_tax.is_file():
        logger.error(f"database file {ref_tax} not found")
        sys.exit(1)
    if not ref_seq.is_file():
        logger.error(f"database file {ref_seq} not found")
        sys.exit(1)
    logger.info("loaded reference db files")
    logger.info(f"tax ref: {ref_tax}")
    logger.info(f"seq ref: {ref_seq}")

    return ref_tax, ref_seq

def load_metadata(logger, meta_arg):
    if not meta_arg:
        print("please supply metadata file using the --blank_metadata option")
        logger.error("no blank metadata file supplied")
        sys.exit(1)
    blank_metadata = Path(meta_arg).resolve()
    if not blank_metadata.is_file():
        logger.error(f"metadata {blank_metadata} not found")
        sys.exit(1)
    logger.info(f"loaded blank metadata: {blank_metadata}")

    return blank_metadata

def import_reads(logger, manifest, archive):
    """Import reads into qiime2 from manifest."""
    logger.info("importing reads")

    try:
        subprocess.run(
            [
                "qiime", "tools", "import",
                "--type", "SampleData[PairedEndSequencesWithQuality]",
                "--input-path", manifest,
                "--input-format", "PairedEndFastqManifestPhred33V2",
                "--output-path", archive
            ],
            capture_output=True,
            text=True,
            check=True
        )
    except subprocess.CalledProcessError as e:
        logger.error("import failed")
        logger.error(e.stderr)
        sys.exit(1)
    
    logger.info("DONE importing reads")
    return

def trim_reads(logger, primers, reads_archive, threads, outdir):
    """Trim primers and reverse complemnt primers."""
    forward_primer, reverse_primer = primers

    rev_comp_forward = str(Seq(forward_primer).reverse_complement())
    rev_comp_reverse = str(Seq(reverse_primer).reverse_complement())

    logger.info(f"loaded primers: {forward_primer}, {reverse_primer}")
    logger.info(f"loaded reverse comp primers: {rev_comp_forward}, {rev_comp_reverse}")

    reverse_trimmed_reads = outdir / "reverse_trimmed_reads.qza"
    trimmed_reads = outdir / "trimmed_reads.qza"

    logger.info("reverse trimming reads")

    try:
        subprocess.run(
            [
                "qiime", "cutadapt", "trim-paired",
                "--i-demultiplexed-sequences", reads_archive,
                "--p-adapter-f", rev_comp_forward,
                "--p-adapter-r", rev_comp_reverse,
                "--p-match-read-wildcards", "TRUE",
                "--p-error-rate", "0.25", 
                "--p-cores", threads,
                "--o-trimmed-sequences", reverse_trimmed_reads,
            ],
            capture_output=True,
            text=True,
            check=True
        )
    
    except subprocess.CalledProcessError as e:
        logger.error("reverse trimming failed")
        logger.error(e.stderr)
        sys.exit(1)
    logger.info("DONE reverse trimming reads")

    logger.info("trimming reads")

    try:
        subprocess.run(
            [
                "qiime", "cutadapt", "trim-paired",
                "--i-demultiplexed-sequences", reverse_trimmed_reads,
                "--p-front-f", forward_primer,
                "--p-front-r", reverse_primer,
                "--p-cores", threads,
                "--p-match-read-wildcards", "TRUE",
                "--p-discard-untrimmed", "TRUE",
                "--p-match-adapter-wildcards", "TRUE",
                "--o-trimmed-sequences", trimmed_reads,
            ],
            capture_output=True,
            text=True,
            check=True
        )

    except subprocess.CalledProcessError as e:
        logger.error("trimming failed")
        logger.error(e.stderr)
        sys.exit(1)
    logger.info("DONE trimming reads")

    return trimmed_reads

def denoise_reads(logger, reads, params, outdir):
    """Run DADA2 to denoise reads and generate feature table."""
    asv_seqs = outdir / "asv_seqs.qza"
    feat_table = outdir / "feat_table.qza"
    denoise_stats = outdir / "denoise_stats"

    logger.info("denoising reads")

    try: 
        subprocess.run(
            [
                "qiime", "dada2", "denoise-paired",
                "--i-demultiplexed-seqs", reads,
                "--p-trim-left-f", params["trim_forward"],
                "--p-trim-left-r", params["trim_reverse"],
                "--p-trunc-len-f", params["trunc_forward"],
                "--p-trunc-len-r", params["trunc_reverse"],
                "--p-n-threads", params["threads"],
                "--o-representative-sequences", asv_seqs,
                "--o-table", feat_table,
                "--o-denoising-stats", denoise_stats,
            ],
            capture_output=True,
            text=True,
            check=True
        )

    except subprocess.CalledProcessError as e:
        logger.error("denoising failed")
        logger.error(e.stderr)
        sys.exit(1)
    logger.info("DONE denoising reads")

    return asv_seqs, feat_table

def run_vsearch(logger, asv_seqs, ref_tax, ref_seq, threads, outdir):
    """Get exact matches with VSEASRCH."""
    out_tax = outdir / "vsearch_tax.qza"
    top_hits = outdir / "vsearch_top_hits.qza"

    logger.info("running vsearch")

    try:
        subprocess.run(
            [
                "qiime", "feature-classifier", "classify-consensus-vsearch",
                "--i-query", asv_seqs,
                "--i-reference-reads", ref_seq,
                "--i-reference-taxonomy", ref_tax,
                "--p-perc-identity", "1.0",
                "--p-min-consensus", "0.94",
                "--p-threads", threads,
                "--o-classification", out_tax,
                "--o-search-results", top_hits
            ],
            capture_output=True,
            text=True,
            check=True
        )

    except subprocess.CalledProcessError as e:
        logger.error("vsearch failed")
        logger.error(e.stderr)
        sys.exit(1)
    logger.info("DONE running vsearch")

    return out_tax

def extract_qza(logger, archive, new_name, outdir):
    """Unzip qiime archive. Allows for further data manipulation. Much faster than the export command."""
    tmpdir = outdir / "tmp"
    tmpdir.mkdir(parents=True)

    logger.info(f"extracting {archive}")
    try:
        subprocess.run(
            ["unzip", "-qd", tmpdir, archive],
            capture_output=True,
            text=True,
            check=True
        )
    except subprocess.CalledProcessError as e:
        logger.error(f"extracting {archive} failed")
        logger.error(e.stderr)
        sys.exit(1)

    path_to_data = list(tmpdir.glob("*/data/*"))[0]
    final_path = outdir / new_name
    try:
        subprocess.run(
            ["mv", path_to_data, final_path],
            capture_output=True,
            text=True,
            check=True
        )
    except subprocess.CalledProcessError as e:
        logger.error(f"moving {archive} failed")
        logger.error(e.stderr)
        sys.exit(1)
    logger.info(f"extracted {archive} to {final_path}")

    shutil.rmtree(tmpdir)
    return final_path

def parse_output(logger, tax_file, outdir, level):
    """Parse output from taxa classification and separate into retained and unassigned tsvs."""
    prefix = tax_file.name.split("_")[0] # get the prefix of the input file to name the output

    new_name = prefix + "_tax.tsv"
    unzipped_tax = extract_qza(logger, tax_file, new_name, outdir) # extract taxonomy tsv from qiime archive

    tax_df = pd.read_csv(unzipped_tax, sep="\t") # read in vsearch output taxonomy.tsv

    logger.info(f"parsing {prefix} taxonomy")

    unassigned = tax_df[
        tax_df["Taxon"] # take the column with taxonomic classification
        .str.split(";", expand=False) # split it into a list of taxonomic levels
        .apply(lambda x: len(x) < level) # if any rows have len < level, they are not classified deep enough
    ]
    
    unassigned_out = outdir / (prefix + "_unassigned_tax.tsv") # this goes into the map_seqs function to figure out which exact seqs were left unassigned so they can be sent to the next step
    unassigned.to_csv(unassigned_out, sep="\t", index=False)

    retained = tax_df.drop( # drop all rows shared with unassigned (retain only family-level classifications)
        tax_df[
            tax_df["Feature ID"]
            .isin(unassigned["Feature ID"])
        ]
        .index
    )
    
    retained_out = outdir / (prefix + "_retained_tax.tsv") # this is used to prep taxonomy file for phyloseq
    retained.to_csv(retained_out, sep="\t", index=False)

    logger.info(f"DONE parsing {prefix} taxonomy")

    return unassigned_out, retained_out

def filter_seqs(logger, asv_seqs, unassigned, outdir):
    """Use unassigned ids to find unassigned sequences. Filter for unassigned sequences and re-import for next step."""
    prefix = unassigned.name.split("_")[0]

    new_name = prefix + "_seq.fasta"
    unzipped_seq = extract_qza(logger, asv_seqs, new_name, outdir)

    logger.info(f"filtering {prefix} seqs")

    asv_map = {}
    with open(unzipped_seq) as f: # map asv sequences to their qiime feature id
        lines = f.readlines()
        for i in range(0, len(lines), 2):
            feat = lines[i][1:].strip()
            seq = lines[i+1].strip()
            asv_map[feat] = seq

    features_index = list(pd.read_csv(unassigned, sep="\t")["Feature ID"]) # get all ids that were unassigned
    
    unassigned_fasta = outdir / (prefix + "_unassigned_seq.fasta") # non-archive version of below which i pass to phyloseq processing part to trim taxa that are still unassigned after bayesian classification
    with open(unassigned_fasta, "w") as f: # write out file with only the sequences corresponding to unassigned features
        for feat in features_index:
            f.write(f">{feat}\n")
            f.write(f"{asv_map[feat]}\n")

    logger.info(f"DONE filtering {prefix} sequences")
    logger.info(f"importing filtered {prefix} seqs")

    asv_out =  outdir / (prefix + "_unassigned_seq.qza") # unassigned seqs that go to the next classifier 

    try:
        subprocess.run( # import filtered sequences
            [
                "qiime", "tools", "import",
                "--input-path", unassigned_fasta,
                "--output-path", asv_out,
                "--type", "FeatureData[Sequence]"
            ],
            capture_output=True,
            text=True,
            check=True
        )
    
    except subprocess.CalledProcessError as e:
        logger.error("importing failed")
        logger.error(e.stderr)
        sys.exit(1)
    logger.info(f"DONE importing filtered {prefix} seqs")

    return asv_out

def run_nb_classifier(logger, asv_seqs, train_tax, train_seq, threads, outdir):
    """Train and run the naive Bayes classifier on sequences vsearch did not have exact matches for."""
    rescript_classifier = outdir / "rescript_classifier"
    rescript_evaluation = outdir / "rescript_evaluation"
    rescript_observed_taxonomy = outdir / "rescript_observed_taxonomy"

    logger.info("training nb classifier")
    try:
        subprocess.run(
            [
                "qiime", "rescript", "evaluate-fit-classifier",
                "--i-sequences", train_seq,
                "--i-taxonomy", train_tax,
                "--p-n-jobs", threads,
                "--o-classifier", rescript_classifier,
                "--o-evaluation", rescript_evaluation,
                "--o-observed-taxonomy", rescript_observed_taxonomy
            ],
            capture_output=True,
            text=True,
            check=True
        )

    except subprocess.CalledProcessError as e:
        logger.error("training failed")
        logger.error(e.stderr)
        sys.exit(1)
    logger.info("DONE training nb classifier")

    nb_model = outdir / "rescript_classifier.qza"
    nb_classification = outdir / "nb_classification.qza"

    logger.info("running nb classifier")
    try:
        subprocess.run(
            [
                "qiime", "feature-classifier", "classify-sklearn",
                "--i-reads", asv_seqs,
                "--i-classifier", nb_model,
                "--p-n-jobs", threads,
                "--o-classification", nb_classification
            ],
            capture_output=True,
            text=True,
            check=True
        )
    
    except subprocess.CalledProcessError as e:
        logger.error("classification failed")
        logger.error(e.stderr)
        sys.exit(1)
    logger.info("DONE running nb classifier")

    return nb_classification

def run_blast(logger, asv_seqs, ref_tax, ref_seq, params, outdir):
    """Run BLAST on any seqs unclassified after VSEARCH and Naive Bayes."""
    out_tax = outdir / "blast_tax.qza"
    top_hits = outdir / "blast_top_hits.qza"

    logger.info("running blast")
    try:
        subprocess.run(
            [
                "qiime", "feature-classifier", "classify-consensus-blast",
                "--i-query", asv_seqs,
                "--i-reference-reads", ref_seq,
                "--i-reference-taxonomy", ref_tax,
                "--p-perc-identity", params["perc_identity"],
                "--p-query-cov", params["query_cov"],
                "--p-maxaccepts", params["max_accepts"],
                "--o-classification", out_tax,
                "--o-search-results", top_hits
            ],
            capture_output=True,
            text=True,
            check=True
        )

    except subprocess.CalledProcessError as e:
        qiime_tmp_dir = e.stderr[-35:-1]
        logger.error(f"blast failed. check {qiime_tmp_dir} for more info.")
    logger.info("DONE running blast")

    return out_tax

def stitch_tax_files(logger, tax_files, fishes, outdir):
    """Assemble all taxa retained across all three classification steps and combine them into one tsv."""
    logger.info("assembling final tax file")

    all_tax_dfs = [] # turn each tsv into a dataframe and store it here
    for file in tax_files:
        try:
            current_tax_df = pd.read_csv(file, sep="\t") # read in current taxonomy file as dataframe
        except ValueError:
            logger.error("one file could not be opened. skipping file.")
            continue
        all_tax_dfs.append(current_tax_df)
    final_tax_df = pd.concat(all_tax_dfs).drop_duplicates() # stitch taxonomy files together and drop duplicates

    if fishes:
        final_tax_df = final_tax_df[ # subset taxa for just fishes
            final_tax_df["Taxon"] # get taxonomic assignments
            .apply( # apply this to all rows in the Taxon col
                lambda x: x.split(";")[2] # pull out the class level
            )
            .apply(
                lambda x: any(pattern in x for pattern in ["Actinopter", "Chondrich"]) # check if the taxon is a fish
            )
        ]
    
    final_tax_tsv = outdir / "final_tax.tsv"
    final_tax_df.to_csv(final_tax_tsv, sep="\t", index=False)

    logger.info(f"DONE assembling tax file")
    return final_tax_tsv

def make_tax_map(logger, tax_file):
    """Read taxonomy file. Store ids with assignments in dict."""
    logger.info("assembling hash for ids and taxonomy")
    with open(tax_file) as f: # read taxonomy file and store each assignment
        f.readline()
        tax_lines = f.readlines()

    tax_hash = {} # map ids to best assignment
    for line in tax_lines:
        otuid, taxon, cons, conf = line.split("\t") # get all elements from the line
        tax_split = taxon.split(";")
        best_assignment = tax_split[-1] # check the level of assignment
        assignment_level = best_assignment[:3] # prefix tells the level of the assignment
        if assignment_level == "s__": # there's different ways the species is presented in the databases
            spec_level = best_assignment[3:].split("_") # get the assignment at the species level
            if len(spec_level) > 1: # if its s__genus_species
                genus, species = spec_level
            else: # otherwise if its g__genus;s__species
                species = spec_level[0]
                genus = tax_split[-2][3:]
            best_assignment = genus + " " + species
        else:
            best_assignment = best_assignment[3:] # get just the name not the level prefix
        tax_hash[otuid] = best_assignment
    
    logger.info("DONE assembling hash")
    return tax_hash

def collapse_unique_hits(logger, feat_tab):
    """Sum reads across duplicates."""
    logger.info("collapsing duplicates and summing counts")
    feat_tab_transpose = feat_tab.T # sets tax assignments to columns
    unique_hits = feat_tab_transpose.columns.unique() # get all hits without duplicates
    unique_cols = {}
    for hit in unique_hits:
        hit_cols = feat_tab_transpose[hit]
        one_hit = len(hit_cols.shape) < 2 # check if there are multiple cols and thus duplicates
        if one_hit:
            unique_cols[hit] = hit_cols # if there's no dupes, just port the data over
        else:
            unique_cols[hit] = hit_cols.sum(axis=1) # sum counts if there's dupes
    
    feat_tab_unique = pd.DataFrame(data=unique_cols).T
    feat_tab_unique.index.rename("Taxon", inplace=True)
    logger.info("DONE getting unique hits")
    return feat_tab_unique

def map_tax_to_feat_table(logger, feat_table, final_tax_tsv, outdir):
    """Map taxonomy assignments to the DADA2 feature table."""
    logger.info("starting tax mapping")
    new_name = "feat_table.biom" # qiime stores dada2 feature table as a biom file
    feat_table_biom = extract_qza(logger, feat_table, new_name, outdir)
    
    logger.info(f"converting {feat_table_biom} to tsv")
    feat_table_tsv = outdir / "feat_table.tsv"
    try:
        subprocess.run( # convert biom file to tsv for parsing
            [
                "biom", "convert",
                "-i", feat_table_biom,
                "-o", feat_table_tsv,
                "--to-tsv"
            ],
            capture_output=True,
            text=True,
            check=True
        )
    except subprocess.CalledProcessError as e:
        logger.error(f"biom convert failed on {feat_table_biom}")
        logger.error(e.stderr)
        sys.exit(1)
    logger.info(f"converted {feat_table_biom} to {feat_table_tsv}")

    feat_tab_df = pd.read_csv(
        feat_table_tsv,
        sep="\t",
        skiprows=1 # skip the commented row of the converted biom file
    ).rename(columns={"#OTU ID": "Taxon"}) # change name of taxon column
    tax_tab_df = pd.read_csv(final_tax_tsv, sep="\t")

    tax_hash = make_tax_map(logger, final_tax_tsv)

    logger.info("replacing ids with best assignment")
    assigned_tax_col = [] # column to replace ids in final df
    for otuid in feat_tab_df["Taxon"]:
        try:
            assigned_tax_col.append(tax_hash[otuid])
        except KeyError:
            assigned_tax_col.append("Unassigned") # if id was not assigned, mark so that it can be removed later
    
    feat_tab_df["Taxon"] = assigned_tax_col # set taxonomy in place of ids
    feat_tab_assigned = feat_tab_df.set_index("Taxon") # set assignment to index
    feat_tab_assigned_out_tsv = outdir / "feat_tab_assigned.tsv"
    feat_tab_assigned.to_csv(feat_tab_assigned_out_tsv, sep="\t") # write out assigned tsv
    logger.info(f"wrote feat table with best assignment to {feat_tab_assigned_out_tsv}")

    try:
        feat_tab_no_ids = feat_tab_assigned.drop("Unassigned", axis=0) # drop rows where the ASV was not assigned
    except KeyError:
        feat_tab_no_ids = feat_tab_assigned # if all ASVs were assigned, don't try to drop anything
    feat_tab_no_ids_out_tsv = outdir / "feat_tab_no_ids.tsv"
    feat_tab_no_ids.to_csv(feat_tab_no_ids_out_tsv, sep="\t")
    logger.info(f"wrote feat table without unassigned ASVS to {feat_tab_no_ids_out_tsv}")

    # feat_tab_unique = collapse_unique_hits(logger, feat_tab_no_ids)
    # feat_tab_unique_out_tsv = outdir / "feat_tab_unique.tsv"
    # feat_tab_unique.to_csv(feat_tab_unique_out_tsv, sep="\t")
    # logger.info(f"wrote feat table with counts summed across taxa to {feat_tab_unique_out_tsv}")

    return feat_tab_no_ids_out_tsv

def parse_blanks(blank_map):
    """Pair field blanks with corresponding samples. Collect list of extraction blanks and list of pcr negatives."""
    eblanks = []
    pcrnegs = []
    fblank_dict = defaultdict(list)
    with open(blank_map) as f:
        f.readline() # ignore header
        for line in f.readlines():
            sam_id, fb, is_eb, is_neg = line.strip().split("\t") # unpack values from metadata
            if is_eb == "Y":
                eblanks.append(sam_id)
            elif is_neg == "Y":
                pcrnegs.append(sam_id)
            else:
                if sam_id not in fblank_dict[fb]:
                    fblank_dict[fb].append(sam_id)

    return eblanks, pcrnegs, fblank_dict

def sum_replicates(feat_tab):
    """Split input dataframe into samples with replicates and singletons. Sum read counts across replicates. Concatenate and return dereplicated dataframe."""
    rep_ids = feat_tab.columns
    replicated_sams = rep_ids[rep_ids.str.contains("rep")] # pull out which samples have replicates

    feat_tab_reps = feat_tab[replicated_sams] # get samples with replicates
    feat_tab_non_reps = feat_tab.drop(replicated_sams, axis=1) # get samples without replicates

    sam_ids = defaultdict(list)
    for rep in feat_tab_reps.columns: # map replicates to sample prefixes
        sam = re.sub("-rep.", "", rep) # get rid of replicate suffix
        sam_ids[sam].append(rep) # store sample id with list of its replicates

    final_tab_cols = {}
    for sam, reps in sam_ids.items():
        summed_reps = feat_tab_reps[reps].sum(axis=1) # sum replicates for current sample
        final_tab_cols[sam] = summed_reps
    
    feat_tab_derep = pd.DataFrame(final_tab_cols)
    final_tab_df = pd.concat([feat_tab_derep, feat_tab_non_reps], axis=1) # join dereped sampled with singletons

    return final_tab_df

def filter_negatives(logger, ftab, ebs, pcrns, outdir):
    """Subtract extraction blank counts from corresponding samples."""
    eblank_counts = ftab[[x for x in ebs if x in ftab.columns]]
    eb_max_counts = eblank_counts.max(axis=1)

    pcrneg_counts = ftab[[x for x in pcrns if x in ftab.columns]]
    pcrn_max_counts = pcrneg_counts.max(axis=1)

    all_negative_counts = pd.concat([eblank_counts, pcrneg_counts], axis=1)
    all_negative_counts.to_csv(outdir / "ftab_negative_samples.tsv", sep="\t")

    pos_counts = ftab[[x for x in ftab.columns if "pos" in x]]
    pos_counts.to_csv(outdir / "ftab_pos_samples.tsv", sep="\t")

    cols_to_drop = list(eblank_counts) + list(pcrneg_counts) + list(pos_counts)

    ftab_drop_negatives = ftab.drop(cols_to_drop, axis=1)

    ftab_minus_negatives = (
        ftab_drop_negatives
        .sub(eb_max_counts, axis=0) # subtract max counts for each taxon detected in extraction blanks
        .sub(pcrn_max_counts, axis=0) # ditto for pcr negatives
        .clip(lower=0) # drop counts less than zero
    )

    ftab_minus_negatives_out = outdir / "ftab_minus_negatives.tsv"
    ftab_minus_negatives.to_csv(ftab_minus_negatives_out, sep="\t")
    logger.info(f"Subtracted eblank reads and wrote out to {ftab_minus_negatives_out}")

    # ftab_minus_eblank = pd.DataFrame()
    # no_eblank_reps = []
    # for k, v in eblank_dict.items():
    #     if k not in ftab: # if there's no eblank for the sample, just add counts to the df as-is
    #         no_eblank_reps += v
    #         subtracted_eblank = ftab[v]
    #     else:
    #         subtracted_eblank = ftab[v].sub(ftab[k], axis=0) # subtract eblank counts from corresponding sample replicates
    #     ftab_minus_eblank = pd.concat([ftab_minus_eblank, subtracted_eblank], axis=1) # add subtracted counts to build new dataframe without ebs and eb counts
    
    # ftab_eb_clipped = ftab_minus_eblank.clip(lower=0) # set values < 0 to 0
    # ftab_eb_clipped_out = outdir / "ftab_minus_eblank.tsv"
    # ftab_eb_clipped.to_csv(ftab_eb_clipped_out, sep="\t")
    # logger.info(f"Subtracted eblank reads and wrote out to {ftab_eb_clipped_out}")

    return ftab_minus_negatives

def filter_fblanks(logger, ftab, fblank_dict, outdir):
    """Subtract field blank counts from corresponding samples."""
    just_fblank_sams = pd.DataFrame()
    for fb in list(fblank_dict.keys()):
        if fb in ftab.columns:
            just_fblank_sams = pd.concat([just_fblank_sams, ftab[fb]], axis=1)

    just_fblank_sams.index.rename("Taxon", inplace=True)
    just_fblank_sams_out = outdir / "ftab_fblank_samples.tsv"
    just_fblank_sams.to_csv(just_fblank_sams_out, sep="\t")
    logger.info(f"Wrote out just field blank samples to {just_fblank_sams_out}")

    ftab_minus_fblanks = pd.DataFrame() # dataframe with dropped field blanks and subtracted sample counts where applicable
    for fb in just_fblank_sams:
        sams = [x for x in fblank_dict[fb] if x in ftab] # make sure samples from dict exist in ftab
        sams_minus_fblank = ftab[sams].sub(ftab[fb], axis=0) # subtract fblank counts from corresponding sams
        ftab_minus_fblanks = pd.concat([ftab_minus_fblanks, sams_minus_fblank], axis=1) # append new sample counts to new dataframe
    remaining_sams = [x for x in ftab if x not in ftab_minus_fblanks and x not in just_fblank_sams] # grab samples that were not processed (had no field blank)
    ftab_minus_fblanks = pd.concat([ftab_minus_fblanks, ftab[remaining_sams]], axis=1) # add unprocessed sams to the new dataframe
        # if k not in ftab:
        #     skip_fblanks = [x for x in v if "FB" not in x] # don't add fblanks to final feat tab
        #     no_fblank_sams += skip_fblanks
        #     subtracted_fblank = ftab[skip_fblanks]
        # else:
        #     subtracted_fblank = ftab[v].sub(ftab[k], axis=0)
        # ftab_minus_fblanks = pd.concat([ftab_minus_fblanks, subtracted_fblank], axis=1)

    ftab_fb_clipped = ftab_minus_fblanks.clip(lower=0) # set values < 0 to 0
    ftab_pos_counts = ftab_fb_clipped[ftab_fb_clipped.sum(axis=1) > 0]
    ftab_pos_out = outdir / "ftab_minus_fblanks.tsv"
    ftab_pos_counts.to_csv(ftab_pos_out, sep="\t")
    logger.info(f"Subtracted fblank reads and wrote out to {ftab_pos_out}")

    return ftab_pos_counts

def decontam(logger, feat_tab, blank_metadata, contams, outdir):#, final_out):
    """Subtract reads from extraction and field blanks."""
    logger.info("Starting decontamination")
    ftab_df = pd.read_csv(feat_tab, sep="\t", index_col="Taxon")
    eblanks, pcrnegs, fblank_dict = parse_blanks(blank_metadata)

    ftab_derep_df = sum_replicates(ftab_df)
    ftab_derep_df_out = outdir / "full_derep_ftab.tsv"
    ftab_derep_df.to_csv(ftab_derep_df_out, sep="\t")
    logger.info(f"Wrote out summed replicates to {ftab_derep_df_out}")

    ftab_minus_negatives = filter_negatives(logger, ftab_derep_df, eblanks, pcrnegs, outdir)

    ftab_minus_fblanks = filter_fblanks(logger, ftab_minus_negatives, fblank_dict, outdir)

    # zero_counts = ftab_minus_fblank[ftab_minus_fblank.sum(axis=1) < 1].index # get taxa that now have zero counts across all samples
    # ftab_drop_zeros = ftab_minus_fblank.drop(zero_counts, axis=0) # drop these taxa
    # ftab_drop_zeros_out = outdir / "ftab_drop_zeros.tsv"
    # ftab_drop_zeros.to_csv(ftab_drop_zeros_out, sep="\t")
    # logger.info(f"Dropped taxa with zero counts and wrote out to {ftab_drop_zeros_out}")

    just_contams = ftab_minus_fblanks[ftab_minus_fblanks.index.isin(contams)]
    just_contams.to_csv(outdir / "feat_tab_contams.tsv", sep="\t")
    just_contams.sum(axis=1).to_csv(outdir / "contam_totals.tsv", sep="\t")

    ftab_drop_contams = ftab_minus_fblanks[~ftab_minus_fblanks.index.isin(contams)] # drop contaminants
    ftab_drop_contams_out = outdir / "ftab_drop_contams.tsv"
    ftab_drop_contams.to_csv(ftab_drop_contams_out, sep="\t")
    logger.info(f"Dropped likley contaminants and wrote out to {ftab_drop_contams_out}")

    # abun_cutoff_vals = [0.001, 0.005, 0.01, 0.05, 0.1]
    # for n in abun_cutoff_vals:
    #     feat_tab_drop_low_abun = filter_by_abundance(ftab_drop_contams, n)
    #     feat_tab_drop_low_abun.to_csv(final_out / f"feat_tab_{n}_counts.tsv", sep="\t")
    # logger.info(f"Filtered for abundance and wrote out")

    logger.info("DONE with decontamination")

    return ftab_drop_contams

def filter_by_abundance(logger, feat_tab, n, outdir):
    """Drop taxa whose read counts account for less than n% of relative abundance."""
    logger.info(f"Filtering by {n} abundance")
    feat_tab_rel_abun = feat_tab.apply(lambda x: x / x.sum()) # divide each col by its sum
    target_features = (feat_tab_rel_abun > n).sum(axis=1) > 0 # get rows that pass the criterion
    pos_hits = feat_tab.loc[target_features] # subset for only sufficiently abundant hits

    pos_hits.to_csv(outdir / f"hits_greater_than_{n}_abun.tsv", sep="\t")
    logger.info("DONE filtering by abundance")

    pos_hits_unique = collapse_unique_hits(logger, pos_hits)
    pos_hits_unique.astype(int).to_csv(outdir / "unique_hits.tsv", sep="\t")

    # sample_totals = feat_tab.sum(axis=0)
    # feat_tab_filt_abun = feat_tab.div(sample_totals, axis=1)
    # taxa_greater_than_n_abun = (feat_tab_filt_abun > n).sum(axis=1) > 0
    # feat_tab_drop_low_abun = feat_tab[taxa_greater_than_n_abun]

    return

def line_count(current_file):
    result = subprocess.run(
        [
            "wc", "-l", current_file
        ],
        capture_output=True,
        text=True
    )

    num_lines = result.stdout.split(" ")[0]

    if not num_lines:
        final_count = "N/A"
    else:
        final_count = str(int(num_lines) - 1)

    return final_count

def generate_sum_stats(outfile, n, outdir):
    dada2_asvs = line_count(outdir / "mapping_files" / "feat_table.tsv")
    vsearch_asvs = line_count(outdir / "vsearch" / "vsearch_retained_tax.tsv")
    bayes_asvs = line_count(outdir / "bayes" / "nb_retained_tax.tsv")
    blast_asvs = line_count(outdir / "blast" / "blast_retained_tax.tsv")
    total_asvs = line_count(outdir / "mapping_files" / "final_tax.tsv")
    after_blanks = line_count(outdir / "decontam" / "ftab_minus_fblanks.tsv")
    after_contams = line_count(outdir / "decontam" / "ftab_drop_contams.tsv")
    after_abun = line_count(outdir / "filter_abun" / f"hits_greater_than_{n}_abun.tsv")
    final_count = line_count(outdir / "filter_abun" / "unique_hits.tsv")

    with open(outfile, "w") as f:
        f.write(f"ASVs found by DADA2.................{dada2_asvs}\n")
        f.write(f"ASVs assigned by vsearch............{vsearch_asvs}\n")
        f.write(f"ASVs assigned by bayes..............{bayes_asvs}\n")
        f.write(f"ASVs assigned by blast..............{blast_asvs}\n")
        f.write(f"Total assigned ASVs.................{total_asvs}\n")
        f.write(f"ASVs after subtracting blanks.......{after_blanks}\n")
        f.write(f"ASVs after dropping contaminants....{after_contams}\n")
        f.write(f"ASVs after abundance filtering......{after_abun}\n")
        f.write(f"Taxa after collapsing ASVs..........{final_count}\n")

def main():
    config = load_config("config.ini")
    args = get_args(config)

    outdir = create_outdir(args.output)
    logger = setup_logger(outdir / "pipeline.log")

    threads = args.threads
    logger.info(f"starting pipeline with {threads} threads")

    crabs_ref_tax, crabs_ref_seq = load_database(logger, args.crabs_database_tax, args.crabs_database_seq)
    blast_ref_tax, blast_ref_seq = load_database(logger, args.blast_database_tax, args.blast_database_seq)

    blank_metadata = load_metadata(logger, args.blank_metadata)

    if not args.post_tax:
        if not args.assign_tax:
            if not args.archive: # only import reads if archive not supplied (this takes a while)
                reads_archive = Path(outdir / "reads.qza").resolve()
                if not args.manifest:
                    print("please supply manifest file using the --manifest option")
                    logger.error("no manifest file supplied")
                    sys.exit(1)
                manifest = Path(args.manifest).resolve() # only load manifest if there's no archive supplied
                if not manifest.is_file():
                    logger.error(f"cannot access manifest {manifest}. file does not exist.")
                    sys.exit(1)
                logger.info(f"loaded manifest: {manifest}")
                import_reads(logger, manifest, reads_archive)
            else:
                logger.info("skipping import and using archive file instead")
                reads_archive = Path(args.archive).resolve() # get archive path
            logger.info(f"loaded archive: {reads_archive}")

            primers = args.forward_primer, args.reverse_primer
            trim_dir = outdir / "trimmed_reads" # store trimmed read file here
            trim_dir.mkdir()
            trimmed_reads = trim_reads(logger, primers, reads_archive, threads, trim_dir)

            dada_params = { # dada2 parameters from command line arguments
                "trim_forward": args.trim_forward,
                "trim_reverse": args.trim_reverse,
                "trunc_forward": args.trunc_forward,
                "trunc_reverse": args.trunc_reverse,
                "threads": threads
            }
            dada_dir = outdir / "dada2" # store deniosing files here
            dada_dir.mkdir()
            asv_seqs, feat_table = denoise_reads(logger, trimmed_reads, dada_params, dada_dir)
        
        else:
            dada_input_dir = Path(args.assign_tax)
            asv_seqs = dada_input_dir / "dada2" / "asv_seqs.qza"
            feat_table = dada_input_dir / "dada2" / "feat_table.qza"

        vsearch_dir = outdir / "vsearch"
        vsearch_dir.mkdir()
        vsearch_out = run_vsearch(logger, asv_seqs, crabs_ref_tax, crabs_ref_seq, threads, vsearch_dir)

        species_level = 7 # looking for exact matches all the way to species level
        vsearch_unassigned_tax, vsearch_retained_tax = parse_output(logger, vsearch_out, vsearch_dir, species_level)
        vsearch_unassigned_seq_archive = filter_seqs(logger, asv_seqs, vsearch_unassigned_tax, vsearch_dir)

        bayes_dir = outdir / "bayes"
        bayes_dir.mkdir()
        bayes_out = run_nb_classifier(logger, vsearch_unassigned_seq_archive, crabs_ref_tax, crabs_ref_seq, threads, bayes_dir)

        family_level = 5 # looking only above family level
        bayes_unassigned_tax, bayes_retained_tax = parse_output(logger, bayes_out, bayes_dir, family_level)
        bayes_unassigned_seq_archive = filter_seqs(logger, asv_seqs, bayes_unassigned_tax, bayes_dir)

        blast_params = { # blast parameters from command line arguments
            "perc_identity": args.perc_identity,
            "query_cov": args.query_cov,
            "max_accepts": args.max_accepts,
            "threads": threads
        }
        blast_dir = outdir / "blast"
        blast_dir.mkdir()
        blast_out = run_blast(logger, bayes_unassigned_seq_archive, blast_ref_tax, blast_ref_seq, blast_params, blast_dir)

        if blast_out.is_file(): # only run these if blast completes successfully
            blast_unassigned_tax, blast_retained_tax = parse_output(logger, blast_out, blast_dir, family_level)
            filter_seqs(logger, asv_seqs, blast_unassigned_tax, blast_dir)
        else:
            blast_retained_tax = None

        tax_files = [
            vsearch_retained_tax,
            bayes_retained_tax,
            blast_retained_tax
        ]

        fishes = True if args.fishes else False # subset for only fishes if True

        mapping_dir = outdir / "mapping_files"
        mapping_dir.mkdir()
        final_tax_tsv = stitch_tax_files(logger, tax_files, fishes, mapping_dir)

    else:
        post_tax_dir = Path(args.post_tax)
        feat_table = post_tax_dir / "dada2" / "feat_table.qza"
        final_tax_tsv = post_tax_dir / "mapping_files" / "final_tax.tsv"
        mapping_dir = outdir / "mapping_files"

    feat_tab_mapped = map_tax_to_feat_table(logger, feat_table, final_tax_tsv, mapping_dir)

    decontam_dir = outdir / "decontam"
    decontam_dir.mkdir()
    # final_out_dir = outdir / "final_output" # store final abundance filtered tables here for intuitive access
    # final_out_dir.mkdir()

    contams = [ # contaminants or misassignments based on a look at all detected taxa
        "Homo sapiens", # human
        "Bos taurus", # cow
        "Gallus gallus", # chicken
        "Sus scrofa", # pig
        "Felis catus", # cat
        "Canis lupus familiaris", # dog
        "Capra hircus" # goat
    ]

    ftab_decontam = decontam(logger, feat_tab_mapped, blank_metadata, contams, decontam_dir)#, final_out_dir)

    filter_dir = outdir / "filter_abun"
    filter_dir.mkdir()

    n = 0.0009
    filter_by_abundance(logger, ftab_decontam, n, filter_dir)

    sum_stats = outdir / "sum_stats.txt"
    generate_sum_stats(sum_stats, n, outdir)
    logger.info(f"Wrote summary stats to {sum_stats}")

    logger.info("pipeline end")

if __name__ == "__main__":
    main()