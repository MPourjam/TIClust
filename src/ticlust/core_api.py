import argparse
from pathlib import Path
from os import cpu_count
from ticlust import __version__

VERSION = __version__


def parse_arguments(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-f",
        "--fasta-file",
        help="Fasta file with taxonomies starting with 'tax='",
        required=True
    )
    parser.add_argument(
        "-z",
        "--zotu-table",
        default="",
        help="zOTUs table file path"
    )
    parser.add_argument(
        "-st",
        "--species-thr",
        default=0.987,
        help="Similarity threshold for species-level clustering"
    )
    parser.add_argument(
        "-gt",
        "--genera-thr",
        default=0.95,
        help="Similarity threshold for genus-level clustering"
    )
    parser.add_argument(
        "-ft",
        "--family-thr",
        default=0.9,
        help="Similarity threshold for family-level clustering"
    )
    parser.add_argument(
        "-t",
        "--threads",
        default=max(1, int((cpu_count() or 1) * 0.75)),
        help="Number of threads to use"
    )
    parser.add_argument(
        "--silva-144",
        action="store_true",
        help="The tax= values are exactly what SINA/SILVA 144 or newer writes "
             "(Domain;Kingdom;Phylum;Class;Order;Family;Genus;Source). TIClust then works "
             "with 8 ranks and also writes '-8Levels' files. Leave it off for SILVA 138 and older."
    )
    parser.add_argument(
        "--assign-to-known",
        action="store_true",
        help="Before making new FOTUs/GOTUs/SOTUs, give zOTUs with an unknown family, genus or "
             "species the name of their best hit among the known taxa of the same lineage, if it "
             "reaches that rank's threshold. Every such change is listed in Map-Assigned-By-TIC.tab."
    )
    parser.add_argument(
        "--bottom-up",
        action="store_true",
        help="Cluster from species up to family (SOTUs first, then GOTUs from one zOTU per SOTU, "
             "then FOTUs from one zOTU per GOTU) instead of from family down to species. Nearly "
             "identical zOTUs are then always compared at species level; the genus and family "
             "thresholds hold between those representative zOTUs, so a single zOTU can be a "
             "little further away."
    )
    parser.add_argument(
        "-v",
        "--version",
        action="version",
        version=f"%(prog)s {VERSION}"
    )
    args = parser.parse_args(argv)
    input_fasta_file = Path(args.fasta_file).resolve()
    zotu_table = str(Path(args.zotu_table).resolve()) if args.zotu_table else None
    args.fasta_file = str(input_fasta_file)
    args.zotu_table = zotu_table  # None if not provided
    args.threads = max(1, int(args.threads))
    args.species_thr = float(args.species_thr)
    args.genera_thr = float(args.genera_thr)
    args.family_thr = float(args.family_thr)

    return args
