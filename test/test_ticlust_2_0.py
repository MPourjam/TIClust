"""
Tests for the TIClust 2.0 changes (see PLAN.md):

- 7 ranks (SILVA <= 138) and 8 ranks (SILVA >= 144, --silva-144), the "domain" rename (A-1, A0-A2)
- tidy output files and the -8Levels files (A3)
- "classify before inventing", --assign-to-known (A4)
- bottom-up clustering, --bottom-up (A5)
- the same and unique IDs on every run, the main zOTU rule, no stray files (B1-B6)
- the same clusters as TIClust 1.0.9 with the default settings (Part C)

The data sets are synthetic: random 250 nt sequences with a known number of substitutions,
so the identity between two sequences is (250 - substitutions) / 250 (e.g. 1 -> 99.6 %).
Every analysis runs on its own copy of the data in a temporary folder.
"""
import collections
import json
import logging
import os
import pathlib as pl
import random
import re
import subprocess
import sys

import pytest

SRC_DIR = pl.Path(__file__).resolve().parent.parent / 'src'
sys.path.insert(0, str(SRC_DIR))
from ticlust import ticlust as stic  # noqa: E402
from ticlust import core_api, cli  # noqa: E402

TEST_DIR = pl.Path(__file__).resolve().parent
NEXT_BASE = {"A": "C", "C": "G", "G": "T", "T": "A"}
LINEAGE_7 = "Bacteria;Firmicutes;Clostridia;Lachnospirales;Lachnospiraceae"


# ----------------------------------------------------------------------------- helpers

def random_seq(rng: random.Random, length: int = 250) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def mutate(seq: str, positions) -> str:
    """Substitutes the base at each position (no gaps), so identity drops by 1/len per position."""
    seq = list(seq)
    for pos in positions:
        seq[pos] = NEXT_BASE[seq[pos]]
    return "".join(seq)


def spread(count: int, start: int = 3, length: int = 250):
    """`count` distinct positions spread over the sequence."""
    step = (length - 2 * start) // count
    return [start + i * step for i in range(count)]


def write_fasta(path: pl.Path, records) -> pl.Path:
    """records: (seq_id, taxonomy or None, sequence). None writes a header without tax=."""
    with open(path, 'w', encoding='utf-8') as fasta:
        for seq_id, tax, seq in records:
            header = f">{seq_id}" if tax is None else f">{seq_id} tax={tax}"
            fasta.write(f"{header}\n{seq}\n")
    return path


def write_table(path: pl.Path, counts: dict) -> pl.Path:
    with open(path, 'w', encoding='utf-8') as table:
        table.write("#ZOTU\tS1\tS2\n")
        for seq_id, (count_1, count_2) in counts.items():
            table.write(f"{seq_id}\t{count_1}\t{count_2}\n")
    return path


def run_tic(folder: pl.Path, records, counts=None, thresholds=None, threads=2, **options):
    folder.mkdir(parents=True, exist_ok=True)
    fasta = write_fasta(folder / "zotus.fasta", records)
    table = write_table(folder / "zotus.tab", counts) if counts else None
    tic = stic.TICAnalysis(fasta, table, **options)
    tic.run(threads=threads, cluster_thresholds_d=thresholds)
    return tic


def lineages(fasta_path: pl.Path) -> dict:
    """{seq_id: [rank, ...]} from tax= headers."""
    result = {}
    with open(fasta_path, encoding='utf-8') as fasta:
        for line in fasta:
            if line.startswith('>'):
                seq_id = re.match(r">([^\s;]+)", line).group(1)
                match = re.search(r"tax=(.*)$", line.rstrip("\n"))
                result[seq_id] = match.group(1).split(';') if match else None
    return result


def table_taxonomy(table_path: pl.Path) -> dict:
    with open(table_path, encoding='utf-8') as table:
        lines = [line.rstrip("\n").split("\t") for line in table if line.strip()]
    tax_ind = [col.lower() for col in lines[0]].index('taxonomy')
    return {row[0]: row[tax_ind] for row in lines[1:]}


def read_rows(path: pl.Path):
    with open(path, encoding='utf-8') as fio:
        return [line.rstrip("\n").split("\t") for line in fio if line.strip()]


def same_cluster(lineage_map: dict, depth: int) -> set:
    """Clusters as a set of frozensets of zOTU IDs, by lineage down to `depth` ranks."""
    clusters = collections.defaultdict(set)
    for seq_id, ranks in lineage_map.items():
        clusters[tuple(ranks[:depth])].add(seq_id)
    return {frozenset(members) for members in clusters.values()}


def cluster_of(lineage_map: dict, seq_id: str, depth: int) -> tuple:
    return tuple(lineage_map[seq_id][:depth])


def output_files(tic) -> dict:
    """{file name: bytes} of every file TIClust left in its work folder."""
    return {path.name: path.read_bytes() for path in sorted(tic.tic_wd.iterdir()) if path.is_file()}


# ----------------------------------------------------------------------------- taxonomy (A-1, A0, A1)

class TestRankSchemes:

    def test_seven_ranks_start_with_domain(self):
        assert stic.Taxonomy.level_tax_map == [
            'domain', 'phylum', 'class', 'order', 'family', 'genus', 'species'
        ]
        assert stic.Taxonomy.complete_taxonomy_length == 7
        assert stic.Taxonomy.hypo_full_tax_list[0] == "NA-Domain"
        tax = stic.Taxonomy("tax=Bacteria;Firmicutes;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;")
        assert tax.domain == "Bacteria"
        assert tax.genus == "Roseburia"
        assert tax.species == "NA-Species"
        assert tax.get_level('domain') == "Bacteria"
        assert tax.last_known_level == 'genus'

    def test_seven_ranks_have_no_kingdom(self):
        tax = stic.Taxonomy("tax=Bacteria;Firmicutes")
        with pytest.raises(AttributeError):
            _ = tax.kingdom
        with pytest.raises(ValueError):
            tax.get_level('kingdom')
        assert not hasattr(stic, 'KingdomCluster')
        assert hasattr(stic, 'DomainCluster')

    def test_eight_ranks_read_silva_144(self):
        tax = stic.Taxonomy8("tax=Bacteria;Bacillati;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia")
        assert stic.Taxonomy8.level_tax_map == [
            'domain', 'kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species'
        ]
        assert stic.Taxonomy8.complete_taxonomy_length == 8
        assert tax.domain == "Bacteria"
        assert tax.kingdom == "Bacillati"
        assert tax.phylum == "Bacillota"
        assert tax.genus == "Roseburia"
        assert tax.species == "NA-Species"
        assert tax.last_known_level == 'genus'
        assert tax.full_tax == (
            "Bacteria;Bacillati;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;NA-Species"
        )
        assert len(tax.full_tax_list) == 8

    def test_eight_ranks_unknown_placeholders(self):
        tax = stic.Taxonomy8("tax=Unclassified;")
        assert tax.tax_str == ""
        assert tax.full_tax == "NA-Domain;NA-Kingdom;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
        assert tax.kingdom == "NA-Kingdom"
        assert str(tax) == ""
        tax = stic.Taxonomy8("tax=Bacteria;Pseudomonadati--other;")
        assert tax.kingdom == "Pseudomonadati--other"
        assert tax.last_known_level == 'kingdom'
        assert tax.phylum == "NA-Phylum"

    def test_kingdom_unknown_but_phylum_known_counts_as_domain_only(self):
        tax = stic.Taxonomy8("tax=Bacteria;;Bacillota;Clostridia")
        assert tax.tax_str == "Bacteria"
        assert tax.last_known_level == 'domain'
        assert tax.full_tax_list[2] == "Bacillota"  # kept in the full path, but not continuous

    def test_unknown_domain_is_na_domain(self):
        for tax_str in ("tax=", "tax=;;;;;;", "tax=Unclassified"):
            tax = stic.Taxonomy(tax_str)
            assert tax.domain == "NA-Domain"
            assert tax.full_tax == "NA-Domain;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
            assert tax.last_known_level == ""
        # known names after a gap stay in the full path, but the lineage stops at the gap
        tax = stic.Taxonomy("tax=uncultured;Firmicutes")
        assert tax.full_tax.startswith("NA-Domain;Firmicutes;")
        assert tax.last_known_level == ""

    def test_old_na_kingdom_placeholder_is_read_as_unknown_domain(self):
        tax = stic.Taxonomy("tax=NA-Kingdom;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species")
        assert tax.tax_str == ""
        assert tax.domain == "NA-Domain"
        assert tax.full_tax == "NA-Domain;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
        assert tax.get_level('domain') == "NA-Domain"

    def test_placeholders_and_invalid_names_are_not_valid_names(self):
        for name in ("", "NA-Phylum", "NA-Domain", "NA-Kingdom", "uncultured", "Incertae Sedis", "metagenome"):
            assert not stic.Taxonomy.is_valid_name(name), name
        for name in ("Bacteria", "Bacillati", "NA_phylum__Bacteria", "Candidatus Saccharibacteria"):
            assert stic.Taxonomy.is_valid_name(name), name

    def test_names_with_spaces_and_trailing_semicolon(self):
        tax = stic.Taxonomy("tax=Bacteria;Firmicutes;Clostridia;Peptostreptococcales;NK4A214 group;")
        assert tax.family == "NK4A214 group"
        assert tax.tax_str == "Bacteria;Firmicutes;Clostridia;Peptostreptococcales;NK4A214 group"

    def test_get_tax_upto_keeps_rank_scheme_and_works_bottom_up(self):
        tax = stic.Taxonomy8("tax=Bacteria;Bacillati;Bacillota;Clostridia")
        upto = tax.get_tax_upto('phylum')
        assert isinstance(upto, stic.Taxonomy8)
        assert upto.tax_str == "Bacteria;Bacillati;Bacillota"
        # top_down=False used to fail because of a leftover "8 ranks" setting
        assert stic.Taxonomy("tax=a;b;c;d;e;f;g").get_tax_upto('domain', top_down=False, ret_type='str') == "a;b;c;d;e;f;g"
        assert tax.get_tax_upto('domain', top_down=False, ret_type='str').startswith("Bacteria;Bacillati;Bacillota;Clostridia")

    def test_case_insensitive_hash_matches_equality(self):
        upper = stic.Taxonomy("tax=Bacteria;Firmicutes;Clostridia")
        lower = stic.Taxonomy("tax=bacteria;firmicutes;clostridia")
        assert upper == lower
        assert hash(upper) == hash(lower)
        assert len({upper, lower}) == 1
        assert {upper: 1}[lower] == 1

    def test_set_level_and_parsing_with_eight_ranks(self, tmp_path):
        tax = stic.Taxonomy8("tax=Bacteria;Bacillati;Bacillota")
        tax.set_level('class', 'NA_class__Bacillota')
        assert tax.tax_str == "Bacteria;Bacillati;Bacillota;NA_class__Bacillota"
        fasta = write_fasta(tmp_path / "eight.fasta", [
            ("Zotu1", "Bacteria;Bacillati;Bacillota;Clostridia", "ACGTACGT"),
        ])
        seq = stic.TaxedFastaFile(fasta, stic.Taxonomy8).get_sequences()[0]
        assert isinstance(seq.header.taxonomy, stic.Taxonomy8)
        assert seq.header.taxonomy.kingdom == "Bacillati"
        assert isinstance(stic.TaxedFastaFile(fasta).get_sequences()[0].header.taxonomy, stic.Taxonomy)

    def test_sequence_cluster_follows_rank_scheme(self):
        seqs = [
            stic.Sequence(f">s{i} tax=Bacteria;Bacillati;Bacillota;Clostridia", "ACGT", stic.Taxonomy8)
            for i in range(2)
        ]
        cluster = stic.SequenceCluster(seqs, homogeneity_level='kingdom')
        assert cluster.tax_levels == stic.Taxonomy8.level_tax_map
        ancestor = cluster.closest_common_ancestor
        assert isinstance(ancestor, stic.Taxonomy8)
        assert ancestor.tax_str == "Bacteria;Bacillati;Bacillota;Clostridia"
        assert stic.SequenceCluster([], force_homogeneity=False).tax_levels == stic.Taxonomy.level_tax_map


class TestHelpers:

    def test_id_sort_key_natural_order(self):
        ids = ["Zotu10", "Zotu2", "Zotu1", "zotu5", "Zotu5", "Zotu100", "abc", "Zotu2a"]
        assert sorted(ids, key=stic.id_sort_key) == [
            "abc", "Zotu1", "Zotu2", "Zotu2a", "Zotu5", "zotu5", "Zotu10", "Zotu100"
        ]

    def test_id_sort_key_is_total_and_mixed_ids_do_not_crash(self):
        ids = ["5abc", "abc5", "S1_Zotu3", "S1_Zotu10", "", "Zotu05", "Zotu5"]
        ordered = sorted(ids, key=stic.id_sort_key)
        assert len(set(stic.id_sort_key(seq_id) for seq_id in ids)) == len(ids)
        assert ordered.index("S1_Zotu3") < ordered.index("S1_Zotu10")

    def test_na_filler_to_placeholder(self):
        assert stic.na_filler_to_placeholder("NA_phylum__Bacteria") == "NA-Phylum"
        assert stic.na_filler_to_placeholder("NA_kingdom__Bacteria") == "NA-Kingdom"
        assert stic.na_filler_to_placeholder("NA_order__Pseudomonadati--other") == "NA-Order"
        for unchanged in ("NA-Phylum", "Bacillota", "", "SOTU12", "NA_phylum"):
            assert stic.na_filler_to_placeholder(unchanged) == unchanged

    def test_default_thread_count_is_at_least_one(self):
        assert stic.DEFAULT_THREADS >= 1


# ----------------------------------------------------------------------------- zOTU table (B3)

class TestMainZotu:

    @pytest.fixture
    def table(self, tmp_path):
        path = write_table(tmp_path / "table.tab", {
            "Zotu2": [5, 5],      # 10 reads
            "Zotu10": [30, 20],   # 50 reads
            "Zotu3": [10, 10],    # 20 reads
            "Zotu11": [15, 5],    # 20 reads (tie with Zotu3)
            "Zotu1": [0, 0],
        })
        return stic.ZOTUTable(path)

    def test_sort_by_abundance_with_id_tie_break(self, table):
        assert table.sort_zotus_by_abundance(["Zotu2", "Zotu10", "Zotu3", "Zotu11"]) == [
            "Zotu10", "Zotu3", "Zotu11", "Zotu2"
        ]
        assert table.sort_zotus_by_abundance(["Zotu2", "Zotu10"], reverse=False) == ["Zotu2", "Zotu10"]
        assert table.sort_zotus_by_abundance()[0] == "Zotu10"

    def test_collapse_picks_most_reads_then_lowest_id(self, table):
        centroid, counts, tax = table.collapse_zotu_groups(["Zotu2", "Zotu10"])
        assert centroid == "Zotu10"
        assert counts == [35, 25]
        assert tax == ""
        assert table.collapse_zotu_groups(["Zotu11", "Zotu3"])[0] == "Zotu3"
        assert table.collapse_zotu_groups(["Zotu1"])[0] == "Zotu1"  # zero reads
        assert table.collapse_zotu_groups([]) == ("", [0, 0], "")

    def test_update_taxonomy_without_any_match_writes_an_empty_table(self, table, tmp_path):
        updated, dest = table.update_taxonomy([], tmp_path / "empty.tab")
        assert updated.shape[0] == 0
        assert read_rows(dest) == [["#ZOTU", "S1", "S2", "Taxonomy"]]

    def test_update_taxonomy_keeps_eight_ranks(self, table, tmp_path):
        eight = "Bacteria;Bacillati;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;SOTU1"
        _, dest = table.update_taxonomy([("Zotu2", eight)], tmp_path / "eight.tab", tax_cls=stic.Taxonomy8)
        assert table_taxonomy(dest) == {"Zotu2": eight}
        _, dest = table.update_taxonomy([("Zotu2", eight)], tmp_path / "seven.tab")
        assert table_taxonomy(dest)["Zotu2"].count(';') == 6


# ----------------------------------------------------------------------------- command line (A0, A4, A5, B5)

class TestCommandLine:

    def test_defaults(self, tmp_path):
        args = core_api.parse_arguments(["-f", str(tmp_path / "x.fasta")])
        assert args.silva_144 is False
        assert args.assign_to_known is False
        assert args.bottom_up is False
        assert args.threads >= 1
        assert args.zotu_table is None

    def test_switches_and_thread_floor(self, tmp_path):
        args = core_api.parse_arguments([
            "-f", str(tmp_path / "x.fasta"), "--silva-144", "--assign-to-known", "--bottom-up", "-t", "0"
        ])
        assert args.silva_144 and args.assign_to_known and args.bottom_up
        assert args.threads == 1

    def test_main_passes_switches_on(self, tmp_path, monkeypatch):
        seen = {}

        class FakeAnalysis:
            def __init__(self, fasta, table, **options):
                seen.update(fasta=fasta, table=table, **options)

            def run(self, threads, cluster_thresholds_d):
                seen.update(threads=threads, thresholds=cluster_thresholds_d)

        monkeypatch.setattr(cli, "TICAnalysis", FakeAnalysis)
        monkeypatch.setattr(sys, "argv", [
            "ticlust", "-f", str(tmp_path / "x.fasta"), "--silva-144", "--bottom-up", "-st", "0.99"
        ])
        cli.main()
        assert seen["silva_144_taxonomy"] is True
        assert seen["bottom_up"] is True
        assert seen["assign_to_known"] is False
        assert seen["thresholds"] == {"species": 0.99, "genus": 0.95, "family": 0.9}

    def test_module_help_lists_the_switches(self):
        env = dict(os.environ, PYTHONPATH=str(SRC_DIR), PYTHONDONTWRITEBYTECODE="1")
        result = subprocess.run(
            [sys.executable, "-m", "ticlust", "--help"], capture_output=True, text=True, env=env, check=True
        )
        for switch in ("--silva-144", "--assign-to-known", "--bottom-up"):
            assert switch in result.stdout


# ----------------------------------------------------------------------------- filling in unknown ranks (A2)

class TestFillUptoOrder:

    def test_seven_ranks_same_names_as_before(self, tmp_path):
        rng = random.Random(1)
        records = [
            ("Zotu1", "Bacteria;", random_seq(rng)),
            ("Zotu2", "Bacteria;Firmicutes;", random_seq(rng)),
            ("Zotu3", "Bacteria;Firmicutes;Clostridia;", random_seq(rng)),
            ("Zotu4", "Bacteria;Firmicutes;Clostridia;Lachnospirales;", random_seq(rng)),
            ("Zotu5", LINEAGE_7 + ";Roseburia;", random_seq(rng)),
            ("Zotu6", "Archaea;Crenarchaeota;", random_seq(rng)),
            ("Zotu7", "Unclassified;", random_seq(rng)),
        ]
        fasta = write_fasta(tmp_path / "zotus.fasta", records)
        tic = stic.TICAnalysis(fasta)
        filled = lineages(tic.fill_upto_order())
        assert set(filled) == {"Zotu1", "Zotu2", "Zotu3", "Zotu4", "Zotu5"}  # all bacteria, nothing else
        assert filled["Zotu1"] == ["Bacteria", "NA_phylum__Bacteria", "NA_class__Bacteria", "NA_order__Bacteria"]
        assert filled["Zotu2"] == ["Bacteria", "Firmicutes", "NA_class__Firmicutes", "NA_order__Firmicutes"]
        assert filled["Zotu3"] == ["Bacteria", "Firmicutes", "Clostridia", "NA_order__Clostridia"]
        assert filled["Zotu4"] == ["Bacteria", "Firmicutes", "Clostridia", "Lachnospirales"]
        assert filled["Zotu5"][-1] == "Roseburia"

    def test_eight_ranks_fill_the_kingdom_too(self, tmp_path):
        rng = random.Random(2)
        records = [
            ("Zotu1", "Bacteria;", random_seq(rng)),
            ("Zotu2", "Bacteria;Bacillati;", random_seq(rng)),
            ("Zotu3", "Bacteria;Pseudomonadati--other;Bacteroidota;", random_seq(rng)),
        ]
        fasta = write_fasta(tmp_path / "zotus.fasta", records)
        tic = stic.TICAnalysis(fasta, silva_144_taxonomy=True)
        filled = lineages(tic.fill_upto_order())
        assert filled["Zotu1"] == [
            "Bacteria", "NA_kingdom__Bacteria", "NA_phylum__Bacteria", "NA_class__Bacteria", "NA_order__Bacteria"
        ]
        assert filled["Zotu2"] == [
            "Bacteria", "Bacillati", "NA_phylum__Bacillati", "NA_class__Bacillati", "NA_order__Bacillati"
        ]
        assert filled["Zotu3"] == [
            "Bacteria", "Pseudomonadati--other", "Bacteroidota", "NA_class__Bacteroidota", "NA_order__Bacteroidota"
        ]
        tic.cleanup(full=True)

    def test_case_variants_are_one_lineage_and_never_duplicated(self, tmp_path):
        rng = random.Random(3)
        base = random_seq(rng)
        records = [
            ("Zotu1", "Bacteria;Firmicutes;Clostridia;", base),
            ("Zotu2", "Bacteria;firmicutes;clostridia;", mutate(base, [9])),
        ]
        tic = run_tic(tmp_path, records)
        result = lineages(tic.tic_output_fasta_path)
        assert sorted(result) == ["Zotu1", "Zotu2"]
        assert result["Zotu1"][3:] == result["Zotu2"][3:]  # same FOTU, GOTU and SOTU


# ----------------------------------------------------------------------------- SILVA 144: 8 ranks (A1-A3)

def silva_144_records():
    rng = random.Random(4)
    roseburia = random_seq(rng)
    return [
        ("Zotu1", "Bacteria;Bacillati;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;metagenome", roseburia),
        ("Zotu2", "Bacteria;Bacillati;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;Roseburia intestinalis",
         mutate(roseburia, [11])),
        ("Zotu3", "Bacteria;", random_seq(rng)),
        ("Zotu4", "Bacteria;Pseudomonadati;", random_seq(rng)),
        ("Zotu5", "Archaea;Methanobacteriati;Methanobacteriota;", random_seq(rng)),
        ("Zotu6", "Unclassified;", random_seq(rng)),
        ("Zotu7", "", random_seq(rng)),
        ("Zotu8", None, random_seq(rng)),
    ]


SILVA_144_COUNTS = {f"Zotu{i}": [i, 1] for i in range(1, 9)}


class TestSilva144Outputs:

    @pytest.fixture
    def tic(self, tmp_path):
        tic = run_tic(tmp_path, silva_144_records(), SILVA_144_COUNTS, silva_144_taxonomy=True)
        yield tic
        tic.cleanup(full=True)

    def test_every_output_has_an_8_level_twin(self, tic):
        for path in (tic.tic_output_fasta_path, tic.sotu_fasta_path, tic.non_bact_fasta_path,
                     tic.sotu_table_path, tic.zotu_table_bact_file, tic.zotu_table_full_tax_file):
            assert path.is_file(), path.name
            assert path.with_name(f"{path.stem}-8Levels{path.suffix}").is_file(), path.name

    def test_rank_counts_and_no_fillers_left(self, tic):
        for path in tic.tic_wd.iterdir():
            text = path.read_text()
            assert "NA_" not in text, path.name
            taxonomies = re.findall(r"tax=(\S.*)$", text, re.M) if path.suffix == '.fasta' else (
                list(table_taxonomy(path).values()) if 'Map-' not in path.name else []
            )
            expected = 7 if "-8Levels" in path.name else 6
            for tax in taxonomies:
                assert tax.count(';') == expected, (path.name, tax)

    def test_eight_and_seven_level_lineages(self, tic):
        eight = lineages(tic.tic_output_fasta_path.with_name("TIC-FullTaxonomy-Sequences-8Levels.fasta"))
        seven = lineages(tic.tic_output_fasta_path)
        assert set(eight) == set(seven) == {"Zotu1", "Zotu2", "Zotu3", "Zotu4"}
        assert eight["Zotu1"][:7] == [
            "Bacteria", "Bacillati", "Bacillota", "Clostridia", "Lachnospirales", "Lachnospiraceae", "Roseburia"
        ]
        assert re.fullmatch(r"SOTU\d+", eight["Zotu1"][7])
        # the 8th SILVA entry is a 'source', never the species, even when it looks like a name
        assert eight["Zotu2"][7] == eight["Zotu1"][7]
        assert eight["Zotu3"][:5] == ["Bacteria", "NA-Kingdom", "NA-Phylum", "NA-Class", "NA-Order"]
        assert eight["Zotu4"][:5] == ["Bacteria", "Pseudomonadati", "NA-Phylum", "NA-Class", "NA-Order"]
        for seq_id in eight:
            assert seven[seq_id] == eight[seq_id][:1] + eight[seq_id][2:]

    def test_full_taxonomy_tables(self, tic):
        eight = table_taxonomy(tic.zotu_table_full_tax_file.with_name(
            tic.zotu_table_full_tax_file.stem + "-8Levels.tab"))
        seven = table_taxonomy(tic.zotu_table_full_tax_file)
        assert set(eight) == {f"Zotu{i}" for i in range(1, 9)}
        for unknown in ("Zotu6", "Zotu7", "Zotu8"):
            assert eight[unknown] == "NA-Domain;NA-Kingdom;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
            assert seven[unknown] == "NA-Domain;NA-Phylum;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
        assert eight["Zotu5"] == "Archaea;Methanobacteriati;Methanobacteriota;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
        assert seven["Zotu5"] == "Archaea;Methanobacteriota;NA-Class;NA-Order;NA-Family;NA-Genus;NA-Species"
        bacteria = table_taxonomy(tic.zotu_table_bact_file)
        assert set(bacteria) == {"Zotu1", "Zotu2", "Zotu3", "Zotu4"}

    def test_non_bacteria_fasta(self, tic):
        eight = lineages(tic.non_bact_fasta_path.with_name("Non-Bacteria-Sequences-8Levels.fasta"))
        seven = lineages(tic.non_bact_fasta_path)
        assert set(seven) == {"Zotu5", "Zotu6", "Zotu7", "Zotu8"}
        assert eight["Zotu5"] == ["Archaea", "Methanobacteriati", "Methanobacteriota", "", "", "", "", ""]
        assert seven["Zotu5"] == ["Archaea", "Methanobacteriota", "", "", "", "", ""]
        assert seven["Zotu6"] is None  # no taxonomy at all stays without tax=

    def test_sotu_table_and_sequences(self, tic):
        rows = read_rows(tic.sotu_table_path)
        assert rows[0][0] == "#SOTU"
        assert [row[0] for row in rows[1:]] == sorted((row[0] for row in rows[1:]), key=stic.id_sort_key)
        eight_rows = read_rows(tic.sotu_table_path.with_name("SOTUs-Table-8Levels.tab"))
        assert all(row[-1].count(';') == 7 for row in eight_rows[1:])
        sotu_seqs = lineages(tic.sotu_fasta_path)
        assert set(sotu_seqs) == {row[0] for row in rows[1:]}

    def test_input_copy_is_outside_the_results_and_removed(self, tic):
        copy = tic.fasta_file.fasta_file_path
        assert tic.tic_wd not in copy.parents
        assert copy.is_file()
        tic.cleanup()
        assert not copy.exists()


class TestKingdomSeparation:
    """TIC only clusters zOTUs with the same lineage; with 8 ranks the Kingdom is part of it."""

    @staticmethod
    def records(strip_kingdom: bool):
        rng = random.Random(5)
        kingdom_only = random_seq(rng)
        same_phylum = random_seq(rng)
        taxonomies = [
            "Bacteria;Bacillati;", "Bacteria;Pseudomonadati;",
            "Bacteria;Bacillati;Foo;", "Bacteria;Pseudomonadati;Foo;",
        ]
        if strip_kingdom:  # what TACTIC hands to TIClust 1.x today
            taxonomies = [re.sub(r";[A-Za-z]+ati;", ";", tax) for tax in taxonomies]
        seqs = [kingdom_only, mutate(kingdom_only, [10]), same_phylum, mutate(same_phylum, [20])]
        return [(f"Zotu{i + 1}", tax, seq) for i, (tax, seq) in enumerate(zip(taxonomies, seqs))]

    def test_eight_ranks_never_mix_kingdoms(self, tmp_path):
        tic = run_tic(tmp_path, self.records(strip_kingdom=False), silva_144_taxonomy=True)
        result = lineages(tic.tic_output_fasta_path.with_name("TIC-FullTaxonomy-Sequences-8Levels.fasta"))
        for first, second in (("Zotu1", "Zotu2"), ("Zotu3", "Zotu4")):
            assert result[first][5] != result[second][5]  # FOTU
            assert result[first][6] != result[second][6]  # GOTU
            assert result[first][7] != result[second][7]  # SOTU
        tic.cleanup(full=True)

    def test_without_the_kingdom_they_are_one_sotu(self, tmp_path):
        tic = run_tic(tmp_path, self.records(strip_kingdom=True))
        result = lineages(tic.tic_output_fasta_path)
        assert result["Zotu1"] == result["Zotu2"]
        assert result["Zotu3"] == result["Zotu4"]

    def test_bottom_up_never_mixes_kingdoms_either(self, tmp_path):
        tic = run_tic(tmp_path, self.records(strip_kingdom=False), silva_144_taxonomy=True, bottom_up=True)
        result = lineages(tic.tic_output_fasta_path.with_name("TIC-FullTaxonomy-Sequences-8Levels.fasta"))
        assert result["Zotu1"][7] != result["Zotu2"][7]
        assert result["Zotu3"][7] != result["Zotu4"][7]
        tic.cleanup(full=True)


class TestInputChecks:

    @staticmethod
    def warnings(caplog):
        return [record.getMessage() for record in caplog.records if record.levelno >= logging.WARNING]

    def test_warns_when_silva_144_input_is_read_with_7_ranks(self, tmp_path, caplog):
        caplog.set_level(logging.WARNING)
        write_fasta(tmp_path / "zotus.fasta", [("Zotu1", "Bacteria;Bacillati;Bacillota;", "ACGT" * 20)])
        stic.TICAnalysis(tmp_path / "zotus.fasta")
        assert any("silva_144_taxonomy=True" in message for message in self.warnings(caplog))

    def test_warns_when_the_switch_finds_no_kingdom(self, tmp_path, caplog):
        caplog.set_level(logging.WARNING)
        write_fasta(tmp_path / "zotus.fasta", [("Zotu1", "Bacteria;Firmicutes;Clostridia;", "ACGT" * 20)])
        stic.TICAnalysis(tmp_path / "zotus.fasta", silva_144_taxonomy=True).cleanup(full=True)
        assert any("no SILVA >= 144 Kingdom" in message for message in self.warnings(caplog))

    def test_no_warning_for_matching_input(self, tmp_path, caplog):
        caplog.set_level(logging.WARNING)
        write_fasta(tmp_path / "a.fasta", [("Zotu1", "Bacteria;Firmicutes;Clostridia;", "ACGT" * 20)])
        stic.TICAnalysis(tmp_path / "a.fasta")
        write_fasta(tmp_path / "b.fasta", [("Zotu1", "Bacteria;Bacillati;Bacillota;", "ACGT" * 20)])
        stic.TICAnalysis(tmp_path / "b.fasta", silva_144_taxonomy=True).cleanup(full=True)
        assert not [m for m in self.warnings(caplog) if "SILVA" in m]

    def test_counts_kingdom_gaps(self, tmp_path, caplog):
        caplog.set_level(logging.WARNING)
        write_fasta(tmp_path / "zotus.fasta", [
            ("Zotu1", "Bacteria;Bacillati;Bacillota;", "ACGT" * 20),
            ("Zotu2", "Bacteria;;Bacillota;Clostridia", "ACGT" * 20),
            ("Zotu3", "Bacteria;uncultured;Bacillota;", "ACGT" * 20),
        ])
        stic.TICAnalysis(tmp_path / "zotus.fasta", silva_144_taxonomy=True).cleanup(full=True)
        assert any(message.startswith("2 sequences have a known phylum but no Kingdom")
                   for message in self.warnings(caplog))

    def test_zotu_table_must_match_the_fasta(self, tmp_path):
        write_fasta(tmp_path / "zotus.fasta", [("Zotu1", "Bacteria;", "ACGT" * 20)])
        write_table(tmp_path / "zotus.tab", {"Zotu2": [1, 1]})
        with pytest.raises(ValueError):
            stic.TICAnalysis(tmp_path / "zotus.fasta", tmp_path / "zotus.tab")


# ----------------------------------------------------------------------------- IDs (B1, B2)

def mixed_records(seed: int = 6):
    """Several groups at every rank, plus non-bacteria, for numbering and determinism checks."""
    rng = random.Random(seed)
    records = []
    base_order, base_family, base_genus, base_domain = (random_seq(rng) for _ in range(4))
    for i in range(6):  # known to order: FOTUs, GOTUs, SOTUs
        records.append((f"Zotu{len(records) + 1}", "Bacteria;Firmicutes;Clostridia;Lachnospirales;",
                        mutate(base_order, spread(3 * i + 1, start=2 + i))))
    for i in range(5):  # known to family: GOTUs, SOTUs
        records.append((f"Zotu{len(records) + 1}", LINEAGE_7 + ";", mutate(base_family, spread(2 * i + 1, start=4 + i))))
    for i in range(4):  # known to genus: SOTUs
        records.append((f"Zotu{len(records) + 1}", LINEAGE_7 + ";Roseburia;", mutate(base_genus, spread(i + 1))))
    for i in range(3):  # known to domain only
        records.append((f"Zotu{len(records) + 1}", "Bacteria;", mutate(base_domain, spread(5 * i + 1))))
    records.append((f"Zotu{len(records) + 1}", "Archaea;Crenarchaeota;", random_seq(rng)))
    records.append((f"Zotu{len(records) + 1}", "Unclassified;", random_seq(rng)))
    rng.shuffle(records)  # file order must not matter for the IDs
    return records


class TestIds:

    def test_numbers_follow_the_lowest_zotu(self, tmp_path):
        tic = run_tic(tmp_path, mixed_records())
        result = lineages(tic.tic_output_fasta_path)
        for depth, prefix in ((5, "FOTU"), (6, "GOTU"), (7, "SOTU")):
            made = collections.defaultdict(list)
            for seq_id, ranks in result.items():
                if re.fullmatch(prefix + r"\d+", ranks[depth - 1]):
                    made[int(ranks[depth - 1][4:])].append(seq_id)
            numbers = sorted(made)
            assert numbers == list(range(1, len(numbers) + 1)), prefix  # 1..n, no gaps, no clashes
            lowest = [min(made[number], key=stic.id_sort_key) for number in numbers]
            assert lowest == sorted(lowest, key=stic.id_sort_key), prefix

    def test_many_sotus_get_unique_running_numbers(self, tmp_path):
        rng = random.Random(7)
        records = [(f"Zotu{i}", LINEAGE_7 + ";Roseburia;", random_seq(rng)) for i in range(1, 121)]
        tic = run_tic(tmp_path, records)
        result = lineages(tic.tic_output_fasta_path)
        assert {result[f"Zotu{i}"][6] for i in range(1, 121)} == {f"SOTU{i}" for i in range(1, 121)}
        assert result["Zotu1"][6] == "SOTU1"
        assert result["Zotu120"][6] == "SOTU120"
        sotus = [row[0] for row in read_rows(tic.sotu_zotu_file_path)[1:]]
        assert sotus == sorted(sotus, key=stic.id_sort_key)
        assert len(set(sotus)) == 120

    def test_existing_lookalike_names_are_kept_and_skipped(self, tmp_path, caplog):
        caplog.set_level(logging.WARNING)
        rng = random.Random(8)
        records = [
            ("Zotu1", LINEAGE_7 + ";GOTU12;", random_seq(rng)),
            ("Zotu2", "Bacteria;Firmicutes;Clostridia;Lachnospirales;Ruminococcaceae;", random_seq(rng)),
        ]
        tic = run_tic(tmp_path, records)
        result = lineages(tic.tic_output_fasta_path)
        assert result["Zotu1"][5] == "GOTU12"
        assert result["Zotu2"][5] == "GOTU13"
        assert any("GOTU" in record.getMessage() and "kept" in record.getMessage() for record in caplog.records)

    def test_named_species_keep_all_their_zotus(self, tmp_path):
        rng = random.Random(9)
        coli = random_seq(rng)
        genus = LINEAGE_7 + ";Escherichia"
        records = [
            ("Zotu1", genus + ";Escherichia coli", coli),
            ("Zotu2", genus + ";Escherichia coli", mutate(coli, [30])),
            ("Zotu3", genus + ";", random_seq(rng)),
            ("Zotu4", genus + ";Escherichia albertii", random_seq(rng)),
        ]
        counts = {"Zotu1": [10, 0], "Zotu2": [0, 5], "Zotu3": [1, 1], "Zotu4": [2, 2]}
        tic = run_tic(tmp_path, records, counts)
        sotu_rows = read_rows(tic.sotu_zotu_file_path)[1:]
        by_sotu = collections.defaultdict(list)
        for sotu, zotu in sotu_rows:
            by_sotu[sotu].append(zotu)
        assert by_sotu["SOTU1"] == ["Zotu3"]               # made by TIClust
        assert by_sotu["SOTU2"] == ["Zotu1", "Zotu2"]      # 'Escherichia coli', both zOTUs kept
        assert by_sotu["SOTU3"] == ["Zotu4"]               # 'Escherichia albertii'
        table = {row[0]: row for row in read_rows(tic.sotu_table_path)[1:]}
        assert table["SOTU2"][1:3] == ["10", "5"]
        assert table["SOTU2"][3].endswith(";Escherichia;Escherichia coli")


# ----------------------------------------------------------------------------- main zOTU (B3)

class TestMainZotuInOutputs:

    def test_map_table_and_sequences_agree(self, tmp_path):
        rng = random.Random(10)
        one, two = random_seq(rng), random_seq(rng)
        records = [
            ("Zotu2", LINEAGE_7 + ";Roseburia;", one),
            ("Zotu10", LINEAGE_7 + ";Roseburia;", mutate(one, [40])),
            ("Zotu3", LINEAGE_7 + ";Blautia;", two),
            ("Zotu11", LINEAGE_7 + ";Blautia;", mutate(two, [50])),
        ]
        counts = {"Zotu2": [5, 5], "Zotu10": [30, 20], "Zotu3": [10, 10], "Zotu11": [15, 5]}
        tic = run_tic(tmp_path, records, counts)
        first = {}
        for sotu, zotu in read_rows(tic.sotu_zotu_file_path)[1:]:
            first.setdefault(sotu, zotu)
        assert sorted(first.values()) == ["Zotu10", "Zotu3"]  # most reads; tie -> lowest ID
        sequences = {seq_id: seq for seq_id, _, seq in records}
        lines = tic.sotu_fasta_path.read_text().splitlines()
        sotu_seqs = {
            re.match(r">([^\s;]+)", header).group(1): seq for header, seq in zip(lines[::2], lines[1::2])
        }
        for sotu, zotu in first.items():
            assert sotu_seqs[sotu] == sequences[zotu]


# ----------------------------------------------------------------------------- same output every run (B1)

RUN_SCRIPT = """
import pathlib, sys
sys.path.insert(0, {src!r})
from ticlust.ticlust import TICAnalysis
folder = pathlib.Path(sys.argv[1])
options = dict(silva_144_taxonomy=sys.argv[2] == '1', assign_to_known=sys.argv[3] == '1', bottom_up=sys.argv[4] == '1')
table = folder / 'zotus.tab'
tic = TICAnalysis(folder / 'zotus.fasta', table if table.exists() else None, **options)
tic.run(threads=3)
"""


@pytest.mark.parametrize("silva_144,assign,bottom_up", [
    (False, False, False), (False, True, True), (True, False, True), (True, True, False),
])
def test_identical_output_with_different_hash_seeds(tmp_path, silva_144, assign, bottom_up):
    records = mixed_records(seed=11)
    if silva_144:
        records = [(seq_id, re.sub(r"^Bacteria;", "Bacteria;Bacillati;", tax) if tax else tax, seq)
                   for seq_id, tax, seq in records]
    counts = {seq_id: [len(seq_id), 3] for seq_id, _, _ in records}
    script = tmp_path / "run.py"
    script.write_text(RUN_SCRIPT.format(src=str(SRC_DIR)))
    outputs = []
    for seed in ("1", "2"):
        folder = tmp_path / f"seed{seed}"
        folder.mkdir()
        write_fasta(folder / "zotus.fasta", records)
        write_table(folder / "zotus.tab", counts)
        env = dict(os.environ, PYTHONHASHSEED=seed, PYTHONDONTWRITEBYTECODE="1")
        subprocess.run(
            [sys.executable, str(script), str(folder), str(int(silva_144)), str(int(assign)), str(int(bottom_up))],
            check=True, env=env, capture_output=True
        )
        outputs.append({path.name: path.read_bytes() for path in sorted((folder / "TIC-WD").iterdir())})
    assert outputs[0].keys() == outputs[1].keys()
    for name in outputs[0]:
        assert outputs[0][name] == outputs[1][name], name


# ----------------------------------------------------------------------------- run options and side effects (B5, B6)

class TestRunBehaviour:

    def test_zero_threads_still_runs(self, tmp_path):
        rng = random.Random(12)
        tic = run_tic(tmp_path, [("Zotu1", LINEAGE_7 + ";", random_seq(rng))], threads=0)
        assert tic.threads == 1
        assert lineages(tic.tic_output_fasta_path)["Zotu1"][6] == "SOTU1"

    def test_no_files_left_in_the_current_folder(self, tmp_path, monkeypatch):
        rng = random.Random(13)
        work = tmp_path / "cwd"
        work.mkdir()
        monkeypatch.chdir(work)
        run_tic(tmp_path / "data", [(f"Zotu{i}", LINEAGE_7 + ";", random_seq(rng)) for i in range(1, 4)])
        assert list(work.iterdir()) == []

    def test_work_folder_holds_only_results(self, tmp_path):
        rng = random.Random(14)
        records = [(f"Zotu{i}", "Bacteria;Firmicutes;", random_seq(rng)) for i in range(1, 5)]
        tic = run_tic(tmp_path, records, {f"Zotu{i}": [i, i] for i in range(1, 5)})
        assert sorted(path.name for path in tic.tic_wd.iterdir()) == sorted([
            "Map-FOTU-GOTU.tab", "Map-GOTU-SOTU.tab", "Map-SOTU-ZOTU.tab", "Non-Bacteria-Sequences.fasta",
            "SOTUs-Seq.fasta", "SOTUs-Table.tab", "TIC-FullTaxonomy-Sequences.fasta",
            "zotus_OnlyBacteria-FullTaxonomy.tab",
        ])

    @pytest.mark.parametrize("thresholds", [
        {"species": 0.9, "genus": 0.95, "family": 0.85},
        {"species": 0.99, "genus": 0.95, "family": 0.97},
    ])
    def test_thresholds_must_not_loosen_at_lower_ranks(self, tmp_path, thresholds):
        write_fasta(tmp_path / "zotus.fasta", [("Zotu1", LINEAGE_7 + ";", "ACGT" * 20)])
        tic = stic.TICAnalysis(tmp_path / "zotus.fasta")
        with pytest.raises(ValueError, match="species >= genus >= family"):
            tic.run(cluster_thresholds_d=thresholds)

    def test_equal_thresholds_are_allowed(self, tmp_path):
        rng = random.Random(15)
        tic = run_tic(tmp_path, [("Zotu1", "Bacteria;", random_seq(rng))],
                      thresholds={"species": 0.97, "genus": 0.97, "family": 0.97})
        assert lineages(tic.tic_output_fasta_path)["Zotu1"][4:] == ["FOTU1", "GOTU1", "SOTU1"]

    def test_short_sequences_are_not_lost(self, tmp_path, caplog):
        caplog.set_level(logging.WARNING)
        rng = random.Random(16)
        records = [
            ("Zotu1", LINEAGE_7 + ";Roseburia;", random_seq(rng)),
            ("Zotu2", LINEAGE_7 + ";Roseburia;", random_seq(rng, 20)),
            ("Zotu3", LINEAGE_7 + ";Blautia;", random_seq(rng, 25)),  # a group with only a short sequence
        ]
        tic = run_tic(tmp_path, records)
        result = lineages(tic.tic_output_fasta_path)
        assert set(result) == {"Zotu1", "Zotu2", "Zotu3"}
        assert len({result[seq_id][6] for seq_id in result}) == 3
        assert any("left out" in record.getMessage() for record in caplog.records)

    def test_only_non_bacteria(self, tmp_path):
        rng = random.Random(17)
        records = [("Zotu1", "Archaea;Crenarchaeota;", random_seq(rng)), ("Zotu2", "Unclassified;", random_seq(rng))]
        tic = run_tic(tmp_path, records, {"Zotu1": [1, 2], "Zotu2": [3, 4]})
        assert tic.tic_output_fasta_path.read_text() == ""
        assert set(lineages(tic.non_bact_fasta_path)) == {"Zotu1", "Zotu2"}
        assert not tic.sotu_table_path.exists()
        assert read_rows(tic.zotu_table_bact_file) == [["#ZOTU", "S1", "S2", "Taxonomy"]]
        assert set(table_taxonomy(tic.zotu_table_full_tax_file)) == {"Zotu1", "Zotu2"}

    def test_everything_known_to_species(self, tmp_path):
        rng = random.Random(18)
        records = [(f"Zotu{i}", LINEAGE_7 + f";Roseburia;Roseburia sp{i}", random_seq(rng)) for i in range(1, 4)]
        tic = run_tic(tmp_path, records, {f"Zotu{i}": [i, 1] for i in range(1, 4)})
        result = lineages(tic.tic_output_fasta_path)
        assert [result[f"Zotu{i}"][6] for i in range(1, 4)] == ["Roseburia sp1", "Roseburia sp2", "Roseburia sp3"]
        assert [row[0] for row in read_rows(tic.sotu_table_path)[1:]] == ["SOTU1", "SOTU2", "SOTU3"]

    def test_headers_with_size_annotations(self, tmp_path):
        rng = random.Random(19)
        (tmp_path / "zotus.fasta").write_text(
            f">Zotu1;size=12;tax={LINEAGE_7};\n{random_seq(rng)}\n>Zotu2;size=3;tax=Bacteria;\n{random_seq(rng)}\n"
        )
        tic = stic.TICAnalysis(tmp_path / "zotus.fasta")
        tic.run(threads=1)
        assert set(lineages(tic.tic_output_fasta_path)) == {"Zotu1", "Zotu2"}

    def test_two_rank_schemes_in_one_program_do_not_interfere(self, tmp_path):
        first = output_files(run_tic(tmp_path / "a", mixed_records()))
        run_tic(tmp_path / "b", silva_144_records(), SILVA_144_COUNTS, silva_144_taxonomy=True).cleanup(full=True)
        again = output_files(run_tic(tmp_path / "c", mixed_records()))
        assert first == again
        assert stic.Taxonomy.level_tax_map[0] == 'domain' and len(stic.Taxonomy.level_tax_map) == 7


# ----------------------------------------------------------------------------- finished files stay readable (A3)

class TestFinishedOutputsAreReadable:
    """
    Output files write unknown ranks as NA-Phylum etc., which TIClust reads as unknown (the lineage
    stops there). TIClust's own table and map steps read names from the full path instead, so they
    give the same results on the finished files.
    """

    def test_full_level_reads_names_after_a_gap(self):
        tax = stic.Taxonomy("tax=Bacteria;NA-Phylum;NA-Class;NA-Order;FOTU1;GOTU2;SOTU3")
        assert tax.last_known_level == 'domain'
        assert tax.get_level('species') == "NA-Species"
        assert [tax.full_level(level) for level in ('domain', 'phylum', 'family', 'genus', 'species')] == [
            "Bacteria", "", "FOTU1", "GOTU2", "SOTU3"
        ]
        assert stic.Taxonomy("tax=Unclassified").full_level('species') == ""
        assert stic.Taxonomy(">seq1 no taxonomy").full_level('species') == ""
        assert stic.Taxonomy8("tax=Bacteria;NA-Kingdom;NA-Phylum;NA-Class;NA-Order;FOTU1;GOTU2;SOTU3").full_level('species') == "SOTU3"

    def test_rerunning_table_and_map_steps_on_finished_files(self, tmp_path):
        records = mixed_records(seed=27)
        counts = {seq_id: [len(seq_id), 2] for seq_id, _, _ in records}
        tic = run_tic(tmp_path, records, counts)
        before = output_files(tic)
        species_fasta = tic.tic_output_fasta_path
        tic.deflate_zotu_table(species_fasta)
        tic.extract_sotu_fasta_file(species_fasta)
        tic.write_fotu_gotu_map_to_file(species_fasta)
        tic.write_gotu_sotu_map_to_file(species_fasta)
        tic.write_sotu_zotu_map_to_file(species_fasta)
        after = output_files(tic)
        for name in ("SOTUs-Table.tab", "SOTUs-Seq.fasta", "Map-FOTU-GOTU.tab", "Map-GOTU-SOTU.tab", "Map-SOTU-ZOTU.tab"):
            assert after[name] == before[name], name

    def test_maps_include_filled_in_lineages(self, tmp_path):
        tic = run_tic(tmp_path, mixed_records(seed=28))
        result = lineages(tic.tic_output_fasta_path)
        assert any(ranks[1] == "NA-Phylum" for ranks in result.values())  # the case this is about
        assert {tuple(row) for row in read_rows(tic.fotu_gotu_file_path)[1:]} == {
            (ranks[4], ranks[5]) for ranks in result.values()
        }
        assert {tuple(row) for row in read_rows(tic.gotu_sotu_file_path)[1:]} == {
            (ranks[5], ranks[6]) for ranks in result.values()
        }
        assert {tuple(row) for row in read_rows(tic.sotu_zotu_file_path)[1:]} == {
            (ranks[6], seq_id) for seq_id, ranks in result.items()
        }


# ----------------------------------------------------------------------------- robustness (found in review)

def assert_one_lineage_per_sotu(tic):
    """Every SOTU ID stands for exactly one lineage, in every file that names SOTUs."""
    result = lineages(tic.tic_output_fasta_path)
    sotu_lineages = collections.defaultdict(set)
    for sotu, zotu in read_rows(tic.sotu_zotu_file_path)[1:]:
        sotu_lineages[sotu].add(";".join(result[zotu]).lower())
    assert all(len(found) == 1 for found in sotu_lineages.values()), sotu_lineages
    genus_of = {sotu: next(iter(found)).split(";")[5] for sotu, found in sotu_lineages.items()}
    for gotu, sotu in read_rows(tic.gotu_sotu_file_path)[1:]:
        assert genus_of[sotu] == gotu.lower(), (gotu, sotu)
    if tic.sotu_table_path.exists():
        assert {row[0] for row in read_rows(tic.sotu_table_path)[1:]} == set(sotu_lineages)
    return result


class TestRobustness:

    def test_names_after_a_gap_above_order_are_dropped(self, tmp_path):
        rng = random.Random(30)
        records = [
            ("Zotu1", "Bacteria;uncultured;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;", random_seq(rng)),
            ("Zotu2", "Bacteria;Firmicutes;;Lachnospirales;Lachnospiraceae;Roseburia;", random_seq(rng)),
        ]
        result = lineages(run_tic(tmp_path, records).tic_output_fasta_path)
        assert set(result) == {"Zotu1", "Zotu2"}  # not lost (1.0.9 dropped them)
        assert result["Zotu1"][:4] == ["Bacteria", "NA-Phylum", "NA-Class", "NA-Order"]
        assert result["Zotu2"][:4] == ["Bacteria", "Firmicutes", "NA-Class", "NA-Order"]
        for ranks in result.values():
            assert "Roseburia" not in ranks and "Lachnospiraceae" not in ranks
            assert re.fullmatch(r"FOTU\d+", ranks[4]) and re.fullmatch(r"SOTU\d+", ranks[6])

    def test_kingdom_gap_is_domain_only_and_not_used_by_assign(self, tmp_path):
        rng = random.Random(31)
        seq = random_seq(rng)
        records = [
            ("Zotu1", "Bacteria;;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia;metagenome", seq),
            ("Zotu2", "Bacteria;", mutate(seq, spread(10))),  # 96 % to Zotu1
        ]
        tic = run_tic(tmp_path, records, silva_144_taxonomy=True, assign_to_known=True)
        result = lineages(tic.tic_output_fasta_path.with_name("TIC-FullTaxonomy-Sequences-8Levels.fasta"))
        assert result["Zotu1"][:5] == ["Bacteria", "NA-Kingdom", "NA-Phylum", "NA-Class", "NA-Order"]
        assert "Roseburia" not in result["Zotu1"] and "Roseburia" not in result["Zotu2"]
        assert read_rows(tic.assigned_file_path) == [["ZOTU", "Rank", "AssignedName", "BestHit", "Identity"]]
        tic.cleanup(full=True)

    def test_running_again_on_its_own_output(self, tmp_path):
        records = mixed_records(seed=32)
        first = run_tic(tmp_path / "first", records)
        rng = random.Random(33)
        again = (tmp_path / "again")
        again.mkdir()
        output = first.tic_output_fasta_path.read_text()
        (again / "zotus.fasta").write_text(output + f">ZotuNew tax=Bacteria;\n{random_seq(rng)}\n")
        tic = stic.TICAnalysis(again / "zotus.fasta")
        tic.run(threads=2)
        result = assert_one_lineage_per_sotu(tic)
        new_sotu = result["ZotuNew"][6]
        assert [seq_id for seq_id, ranks in result.items() if ranks[6] == new_sotu] == ["ZotuNew"]
        assert set(result) == set(lineages(first.tic_output_fasta_path)) | {"ZotuNew"}

    def test_lowercase_copy_of_a_lineage_keeps_all_non_bacteria(self, tmp_path):
        rng = random.Random(34)
        records = [
            ("Zotu1", "archaea;crenarchaeota;", random_seq(rng)),
            ("Zotu2", "Archaea;Crenarchaeota;", random_seq(rng)),
            ("Zotu3", "bacteria;Firmicutes;", random_seq(rng)),  # not 'Bacteria': kept, not clustered
            ("Zotu4", "Bacteria;Firmicutes;", random_seq(rng)),
        ]
        tic = run_tic(tmp_path, records, {f"Zotu{i}": [1, i] for i in range(1, 5)})
        assert set(lineages(tic.non_bact_fasta_path)) == {"Zotu1", "Zotu2", "Zotu3"}
        assert set(lineages(tic.tic_output_fasta_path)) == {"Zotu4"}
        assert set(table_taxonomy(tic.zotu_table_full_tax_file)) == {"Zotu1", "Zotu2", "Zotu3", "Zotu4"}

    def test_named_species_are_separate_per_lineage(self, tmp_path):
        rng = random.Random(35)
        family = LINEAGE_7 + ";"
        records = [
            ("Zotu1", family + "Blautia;Lachnospiraceae bacterium", random_seq(rng)),
            ("Zotu2", family + "Roseburia;Lachnospiraceae bacterium", random_seq(rng)),
            ("Zotu3", family + "Roseburia;lachnospiraceae Bacterium", random_seq(rng)),  # same species, other case
        ]
        tic = run_tic(tmp_path, records, {"Zotu1": [1, 1], "Zotu2": [2, 2], "Zotu3": [3, 3]})
        assert_one_lineage_per_sotu(tic)
        by_sotu = collections.defaultdict(set)
        for sotu, zotu in read_rows(tic.sotu_zotu_file_path)[1:]:
            by_sotu[sotu].add(zotu)
        assert sorted(by_sotu.values(), key=len) == [{"Zotu1"}, {"Zotu2", "Zotu3"}]
        assert {tuple(row) for row in read_rows(tic.gotu_sotu_file_path)[1:]} == {
            ("Blautia", "SOTU1"), ("Roseburia", "SOTU2")
        }

    def test_assign_uses_exact_identity(self, tmp_path):
        rng = random.Random(36)
        query = random_seq(rng, 280)
        family = LINEAGE_7.replace("Lachnospiraceae", "Oscillospiraceae") + ";"
        records = [
            ("Zotu1", family + "Beta;", mutate(query, [100])),          # 279/280 = 99.64 %
            ("Zotu2", family + "Alpha;", mutate(query[:229], [100])),   # 228/229 = 99.56 %
            ("Zotu3", family, query),
        ]
        tic = run_tic(tmp_path, records, assign_to_known=True)
        rows = read_rows(tic.assigned_file_path)[1:]
        assert rows == [["Zotu3", "genus", "Beta", "Zotu1", "99.64"]]  # both print as 99.6 in vsearch

    def test_duplicate_ids_are_rejected(self, tmp_path):
        write_fasta(tmp_path / "zotus.fasta", [
            ("Zotu5", LINEAGE_7 + ";", "ACGT" * 20), ("Zotu5", LINEAGE_7 + ";", "TGCA" * 20),
        ])
        with pytest.raises(ValueError, match="unique"):
            stic.TICAnalysis(tmp_path / "zotus.fasta")

    @pytest.mark.parametrize("bottom_up", [False, True])
    def test_one_lineage_per_sotu_everywhere(self, tmp_path, bottom_up):
        records = mixed_records(seed=37)
        counts = {seq_id: [len(seq_id), 1] for seq_id, _, _ in records}
        assert_one_lineage_per_sotu(run_tic(tmp_path, records, counts, bottom_up=bottom_up, assign_to_known=True))


# ----------------------------------------------------------------------------- assign to known (A4)

class TestAssignToKnown:

    @staticmethod
    def records():
        rng = random.Random(20)
        known, tie, family_known = random_seq(rng), random_seq(rng), random_seq(rng)
        family = "Bacteria;Firmicutes;Clostridia;Lachnospirales;"
        return [
            # genus step: Zotu2 is 99.6 % to a known Roseburia, Zotu3 only 94.8 % (below 95 %)
            ("Zotu1", family + "Lachnospiraceae;Roseburia;", known),
            ("Zotu2", family + "Lachnospiraceae;", mutate(known, [100])),
            ("Zotu3", family + "Lachnospiraceae;", mutate(known, spread(13))),
            # a tie: Zotu6 is 99.6 % to both Beta and Alpha -> Alpha
            ("Zotu4", family + "Oscillospiraceae;Beta;", mutate(tie, [5])),
            ("Zotu5", family + "Oscillospiraceae;Alpha;", mutate(tie, [7])),
            ("Zotu6", family + "Oscillospiraceae;", tie),
            # family step, then genus step: 95.2 % (family >= 90 % and genus >= 95 %) and 92 % (family only)
            ("Zotu7", "Bacteria;Firmicutes;Clostridia;Eubacteriales;Eubacteriaceae;Eubacterium;", family_known),
            ("Zotu8", "Bacteria;Firmicutes;Clostridia;Eubacteriales;", mutate(family_known, spread(12))),
            ("Zotu9", "Bacteria;Firmicutes;Clostridia;Eubacteriales;", mutate(family_known, spread(20, start=4))),
        ]

    def test_switched_off_makes_new_clusters(self, tmp_path):
        tic = run_tic(tmp_path, self.records())
        result = lineages(tic.tic_output_fasta_path)
        assert result["Zotu2"][5].startswith("GOTU")
        assert result["Zotu6"][5].startswith("GOTU")
        assert result["Zotu8"][4].startswith("FOTU")
        assert not tic.assigned_file_path.exists()

    def test_switched_on_uses_known_names(self, tmp_path):
        tic = run_tic(tmp_path, self.records(), assign_to_known=True)
        result = lineages(tic.tic_output_fasta_path)
        assert result["Zotu2"][5] == "Roseburia"
        assert result["Zotu2"][6] == result["Zotu1"][6]  # 99.6 %: the same SOTU as the known zOTU
        assert result["Zotu3"][5].startswith("GOTU")      # 94.8 % < 95 %: a new GOTU
        assert result["Zotu6"][5] == "Alpha"              # tie -> alphabetically first
        assert result["Zotu8"][4:6] == ["Eubacteriaceae", "Eubacterium"]  # family, then genus
        assert result["Zotu8"][6] != result["Zotu7"][6]   # 95.2 % < 98.7 %: its own SOTU
        assert result["Zotu9"][4] == "Eubacteriaceae"
        assert result["Zotu9"][5].startswith("GOTU")      # 92 % < 95 %
        rows = read_rows(tic.assigned_file_path)
        assert rows[0] == ["ZOTU", "Rank", "AssignedName", "BestHit", "Identity"]
        assigned = {(row[0], row[1]): row[2:] for row in rows[1:]}
        assert assigned == {
            ("Zotu2", "genus"): ["Roseburia", "Zotu1", "99.6"],
            ("Zotu6", "genus"): ["Alpha", "Zotu5", "99.6"],
            ("Zotu8", "family"): ["Eubacteriaceae", "Zotu7", "95.2"],
            ("Zotu8", "genus"): ["Eubacterium", "Zotu7", "95.2"],
            ("Zotu9", "family"): ["Eubacteriaceae", "Zotu7", "92.0"],
        }
        assert [row[0] for row in rows[1:]] == sorted((row[0] for row in rows[1:]), key=stic.id_sort_key)

    def test_never_across_kingdoms(self, tmp_path):
        rng = random.Random(21)
        known = random_seq(rng)
        records = [
            ("Zotu1", "Bacteria;Bacillati;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia", known),
            ("Zotu2", "Bacteria;Pseudomonadati;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae", mutate(known, [3])),
        ]
        tic = run_tic(tmp_path, records, silva_144_taxonomy=True, assign_to_known=True)
        assert read_rows(tic.assigned_file_path) == [["ZOTU", "Rank", "AssignedName", "BestHit", "Identity"]]
        assert lineages(tic.tic_output_fasta_path)["Zotu2"][5].startswith("GOTU")
        tic.cleanup(full=True)

    def test_nothing_to_assign_writes_only_the_header(self, tmp_path):
        rng = random.Random(22)
        tic = run_tic(tmp_path, [("Zotu1", "Bacteria;", random_seq(rng))], assign_to_known=True)
        assert read_rows(tic.assigned_file_path) == [["ZOTU", "Rank", "AssignedName", "BestHit", "Identity"]]

    def test_with_bottom_up(self, tmp_path):
        tic = run_tic(tmp_path, self.records(), assign_to_known=True, bottom_up=True)
        result = lineages(tic.tic_output_fasta_path)
        assert result["Zotu2"][5:] == result["Zotu1"][5:]
        assert result["Zotu6"][5] == "Alpha"
        assert result["Zotu8"][4:6] == ["Eubacteriaceae", "Eubacterium"]


# ----------------------------------------------------------------------------- bottom-up (A5)

def split_case_records():
    """
    A family-known group where top-down separates two 99.6 % identical zOTUs (x, y):
    A is 260 nt and 95.2 % to x, 94.8 % to y. Top-down makes GOTU {A, x} and GOTU {y} first,
    so x and y can never share a SOTU. Bottom-up makes SOTU {x, y} first.
    """
    rng = random.Random(42)
    base = random_seq(rng)
    extra = random_seq(rng, 10)
    a_seq = mutate(base, spread(12, start=5, length=250)) + extra
    x_seq = base + extra[0]
    y_seq = mutate(base, [7])
    family = LINEAGE_7 + ";"
    return [("ZotuA", family, a_seq), ("ZotuX", family, x_seq), ("ZotuY", family, y_seq)]


class TestBottomUp:

    def test_top_down_separates_the_pair(self, tmp_path):
        result = lineages(run_tic(tmp_path, split_case_records()).tic_output_fasta_path)
        assert result["ZotuX"][5] == result["ZotuA"][5]
        assert result["ZotuY"][5] != result["ZotuX"][5]
        assert result["ZotuY"][6] != result["ZotuX"][6]

    def test_bottom_up_keeps_the_pair_together(self, tmp_path):
        result = lineages(run_tic(tmp_path, split_case_records(), bottom_up=True).tic_output_fasta_path)
        assert result["ZotuX"][6] == result["ZotuY"][6]                      # same SOTU
        assert result["ZotuA"][5] == result["ZotuX"][5] == result["ZotuY"][5]  # one GOTU
        assert result["ZotuA"][6] != result["ZotuX"][6]

    def test_clusters_are_nested(self, tmp_path):
        result = lineages(run_tic(tmp_path, mixed_records(seed=23), bottom_up=True).tic_output_fasta_path)
        for child, parent in ((6, 5), (5, 4), (6, 4)):
            parents = collections.defaultdict(set)
            for ranks in result.values():
                parents[ranks[child]].add(ranks[parent])
            assert all(len(found) == 1 for found in parents.values())

    def test_known_genus_gives_the_same_sotus_both_ways(self, tmp_path):
        rng = random.Random(24)
        base = random_seq(rng)
        records = [(f"Zotu{i}", LINEAGE_7 + ";Roseburia;", mutate(base, spread(i, start=3 + i))) for i in range(1, 9)]
        top_down = lineages(run_tic(tmp_path / "td", records).tic_output_fasta_path)
        bottom_up = lineages(run_tic(tmp_path / "bu", records, bottom_up=True).tic_output_fasta_path)
        assert top_down == bottom_up

    def test_every_zotu_gets_all_ranks(self, tmp_path):
        records = mixed_records(seed=25)
        result = lineages(run_tic(tmp_path, records, bottom_up=True).tic_output_fasta_path)
        bacteria = {seq_id for seq_id, tax, _ in records if tax.startswith("Bacteria")}
        assert set(result) == bacteria
        assert all(len(ranks) == 7 and all(ranks) for ranks in result.values())

    def test_representative_rule(self, tmp_path):
        rng = random.Random(26)
        seqs = {name: random_seq(rng, length) for name, length in
                (("Zotu1", 250), ("Zotu2", 260), ("Zotu3", 260), ("Zotu10", 240))}
        records = [(name, LINEAGE_7 + ";", seq) for name, seq in seqs.items()]
        fasta = write_fasta(tmp_path / "zotus.fasta", records)
        objects = {seq.header.seq_id.id_str: seq for seq in stic.TaxedFastaFile(fasta).get_sequences()}
        group = list(objects.values())
        no_table = stic.TICAnalysis(fasta)
        assert no_table._representative(group).header.seq_id.id_str == "Zotu2"  # longest; tie -> lowest ID
        table = write_table(tmp_path / "zotus.tab", {"Zotu1": [3, 3], "Zotu2": [1, 1], "Zotu3": [0, 2], "Zotu10": [4, 2]})
        with_table = stic.TICAnalysis(fasta, table)
        assert with_table._representative(group).header.seq_id.id_str == "Zotu1"  # 6 reads, tie with Zotu10

    def test_bottom_up_with_eight_ranks(self, tmp_path):
        records = [(seq_id, tax.replace("Bacteria;", "Bacteria;Bacillati;", 1), seq)
                   for seq_id, tax, seq in split_case_records()]
        tic = run_tic(tmp_path, records, silva_144_taxonomy=True, bottom_up=True)
        result = lineages(tic.tic_output_fasta_path.with_name("TIC-FullTaxonomy-Sequences-8Levels.fasta"))
        assert result["ZotuX"][7] == result["ZotuY"][7]
        assert result["ZotuX"][1] == "Bacillati"
        tic.cleanup(full=True)


# ----------------------------------------------------------------------------- Incertae Sedis inside a lineage

class TestIncertaeSedis:
    """
    'Incertae Sedis' (SILVA's "unplaced") is kept as a name when a known name follows it, so the
    known ranks below it are not lost. As the last known rank it stays unknown and is clustered.
    """

    @pytest.mark.parametrize("tax_str, kept", [
        ("Bacteria;Bacillota;Clostridia;Lachnospirales;Incertae Sedis;Blautia",
         "Bacteria;Bacillota;Clostridia;Lachnospirales;Incertae Sedis;Blautia"),
        ("Bacteria;Bacillota;Clostridia;Incertae sedis;Incertae Sedis;Blautia",  # a chain, any case
         "Bacteria;Bacillota;Clostridia;Incertae sedis;Incertae Sedis;Blautia"),
        ("Bacteria;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Incertae Sedis",  # last rank
         "Bacteria;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae"),
        ("Bacteria;Bacillota;Clostridia;Lachnospirales;Incertae Sedis;Incertae Sedis",
         "Bacteria;Bacillota;Clostridia;Lachnospirales"),
        ("Bacteria;Incertae Sedis;uncultured;Lachnospirales;Lachnospiraceae;Blautia",  # invalid name next
         "Bacteria"),
    ])
    def test_kept_only_before_a_known_name(self, tax_str, kept):
        assert stic.Taxonomy("tax=" + tax_str).tax_str == kept

    def test_unplaced_silva_144_kingdom_is_kept_and_not_a_gap(self, tmp_path, caplog):
        tax = stic.Taxonomy8("tax=Bacteria;Incertae Sedis;Candidatus Sumerlaeota;Sumerlaeia")
        assert tax.tax_str == "Bacteria;Incertae Sedis;Candidatus Sumerlaeota;Sumerlaeia"
        caplog.set_level(logging.WARNING)
        write_fasta(tmp_path / "zotus.fasta", [
            ("Zotu1", "Bacteria;Incertae Sedis;Candidatus Sumerlaeota;", "ACGT" * 20),
            ("Zotu2", "Bacteria;Bacillati;Bacillota;", "ACGT" * 20),
        ])
        stic.TICAnalysis(tmp_path / "zotus.fasta", silva_144_taxonomy=True).cleanup(full=True)
        assert not any("no Kingdom" in record.getMessage() for record in caplog.records)

    def test_known_genus_under_an_unplaced_family_is_kept(self, tmp_path):
        rng = random.Random(40)
        records = [
            ("Zotu1", "Bacteria;Bacillota;Clostridia;Lachnospirales;Incertae Sedis;Blautia;", random_seq(rng)),
            ("Zotu2", "Bacteria;Bacillota;Clostridia;Lachnospirales;Lachnospiraceae;Incertae Sedis;", random_seq(rng)),
        ]
        tic = run_tic(tmp_path, records, {"Zotu1": [10, 2], "Zotu2": [5, 1]})
        result = lineages(tic.tic_output_fasta_path)
        assert result["Zotu1"][:6] == [
            "Bacteria", "Bacillota", "Clostridia", "Lachnospirales", "Incertae Sedis", "Blautia"
        ]
        assert re.fullmatch(r"SOTU\d+", result["Zotu1"][6])
        assert result["Zotu2"][4] == "Lachnospiraceae" and re.fullmatch(r"GOTU\d+", result["Zotu2"][5])
        assert ["Incertae Sedis", "Blautia"] in read_rows(tic.fotu_gotu_file_path)
        assert table_taxonomy(tic.zotu_table_bact_file)["Zotu1"].startswith(
            "Bacteria;Bacillota;Clostridia;Lachnospirales;Incertae Sedis;Blautia;"
        )
        # finished files stay readable: the map step gives the same file when run again on them
        before = output_files(tic)
        tic.write_fotu_gotu_map_to_file(tic.tic_output_fasta_path)
        assert output_files(tic)["Map-FOTU-GOTU.tab"] == before["Map-FOTU-GOTU.tab"]


# ----------------------------------------------------------------------------- Part C: same clusters as 1.0.9

def test_default_settings_give_the_same_clusters_as_1_0_9(tmp_path):
    """
    TACTIC relies on this: with the switches off, TIClust 2.0 puts exactly the same zOTUs together
    as TIClust 1.0.9 (stored in Mixed_kingdoms_1K_V3-V4_groups_1.0.9.json). IDs may differ.
    """
    reference = json.loads((TEST_DIR / "Mixed_kingdoms_1K_V3-V4_groups_1.0.9.json").read_text())
    for name in ("Mixed_kingdoms_1K_V3-V4_sequences.fasta", "Mixed_kingdoms_1K_V3-V4_table.tab"):
        (tmp_path / name).write_bytes((TEST_DIR / name).read_bytes())
    tic = stic.TICAnalysis(tmp_path / "Mixed_kingdoms_1K_V3-V4_sequences.fasta",
                           tmp_path / "Mixed_kingdoms_1K_V3-V4_table.tab")
    tic.run(threads=4)
    result = lineages(tic.tic_output_fasta_path)
    assert len(result) == reference["bacterial_zotus"]
    for name, depth in (("family", 5), ("genus", 6), ("species", 7)):
        assert same_cluster(result, depth) == {frozenset(group) for group in reference[name]}, name
