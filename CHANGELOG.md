# Changelog

All notable changes to TIClust will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Each version ends with **Changes that affect your results**: what can make the FOTUs, GOTUs or SOTUs, their IDs,
the counts or the taxonomy in the output files differ from the previous version, graded by **Effect** (1 Very low
to 5 Very high).

## [Unreleased]

## [2.1.0] - 2026-12-16

Release candidate: 2.1.0rc1. TACTIC 1.1.0 pins exactly this version (`ticlust==2.1.0`).

### Changed
- **`Incertae Sedis` inside a lineage is kept**: SILVA writes `Incertae Sedis` ("unplaced") for a rank whose
  taxon has no formal place, e.g. `Bacteria;Bacillota;Clostridia;Lachnospirales;Incertae Sedis;Blautia`. When a
  known name follows it (directly or after more `Incertae Sedis` ranks), it is now kept as a name, and the known ranks
  below it are no longer lost. As the last known rank (`…;Lachnospiraceae;Incertae Sedis`) it stays unknown, and TIC
  clusters that rank as before. With `--silva-144`, an `Incertae Sedis` Kingdom with a known phylum is kept too and no
  longer counted as "a known phylum but no Kingdom".

### Changes that affect your results
Compared with 2.0.0.

| Change | Effect | Affects | Reproduce the 2.0.0 result? |
|---|---|---|---|
| a. Known ranks below `Incertae Sedis` are kept | 3 Medium for those zOTUs | Input with `Incertae Sedis` followed by a known name | **No, and not wanted**: 2.0.0 lost the known names |

#### a. Known ranks below `Incertae Sedis` are kept
In 2.0.0 the lineage stopped at any `Incertae Sedis`: `…;Lachnospirales;Incertae Sedis;Blautia` became
`…;Lachnospirales;FOTU…;GOTU…;SOTU…`, so the known genus was replaced by a made-up GOTU, and at a higher rank every
known name below it was lost.

**Effect: 3 Medium** for the zOTUs it applies to: they keep their known names, are no longer clustered at the ranks
those names cover, and can join zOTUs of the same named genus. `Incertae Sedis` becomes a group name under its
parent: all zOTUs in the `Incertae Sedis` family of one order form one family, as in SILVA. Other zOTUs are not
affected. In SILVA 144's bacterial references, `Incertae Sedis` is followed by a known name in 8,026 lineages at
family, 1,639 at class and 864 at order (about 2 %), and 2,438 at Kingdom (only read with `--silva-144`).

**Affects:** you, if all of these apply:
- **Interface:** `ticlust` or `TICAnalysis`.
- **Your run:** input taxonomy with `Incertae Sedis` (any case, also inside a longer name) followed by a known name,
  e.g. from SINA with SILVA.
- **Files you used downstream:** all output files with taxonomy, the SOTU table and the maps.

**Reproduce the 2.0.0 result: No, and not wanted.** 2.0.0 discarded known taxonomy.

## [2.0.0] - 2026-12-07

TACTIC pins its TIClust version, so TACTIC results only change when TACTIC moves to 2.0.0 (see
`PLAN.md` in the TACTIC repository).

### a. SILVA 144 and newer: 8 ranks (`--silva-144`)
- **SILVA's Kingdom rank**: since release 144, SILVA puts a Kingdom (e.g. *Bacillati*) between Domain and Phylum and
  adds a "source" entry (e.g. *metagenome*) after the Genus. With `--silva-144` (`TICAnalysis(...,
  silva_144_taxonomy=True)`), TIClust reads this taxonomy as it is, with 8 ranks
  (`Domain;Kingdom;Phylum;Class;Order;Family;Genus;Species`), and ignores the source entry.
- **The Kingdom is part of every lineage**: zOTUs from different Kingdoms are never clustered together. Bacteria known
  only to Domain and Kingdom get one group per Kingdom (`NA_phylum__Bacillati`, …) instead of one group for all.
- **Two versions of every output file with taxonomy**: the normal file with 7 ranks (Kingdom taken out) and a
  `<name>-8Levels.<ext>` file with all 8 ranks.
- **No guessing**: without the switch TIClust works with 7 ranks as before. It warns, but keeps running, if the input
  looks like SILVA 144 (a 2nd rank ending in `-ati`) without the switch, or the other way round, and it reports how
  many sequences have a known Phylum but no Kingdom.

### b. New clustering options (both off by default)
- **Classify before inventing (`--assign-to-known`)**: before new FOTUs, GOTUs or SOTUs are made, a zOTU whose family,
  genus or species is unknown is compared with the zOTUs of the same lineage whose rank is known. If its best hit (by
  exact identity) reaches that rank's threshold, it takes the hit's name (ties: the alphabetically first name). Every
  such change is listed in `Map-Assigned-By-TIC.tab` (zOTU, rank, assigned name, best hit, % identity).
- **Bottom-up clustering (`--bottom-up`)**: SOTUs first, then GOTUs from one representative zOTU per SOTU, then FOTUs
  from one representative per GOTU (most reads; without a zOTU table the longest sequence; ties: lowest zOTU ID).
  Nearly identical zOTUs are then always compared at species level. The genus and family thresholds hold between the
  representatives, so a single zOTU can be up to about 1.3 percentage points further from them.
- **Threshold check**: TIClust stops with an error unless species ≥ genus ≥ family.

### c. IDs and output files
- **Stable, unique IDs**: FOTU, GOTU and SOTU numbers are running numbers per rank, ordered by the lowest zOTU each
  cluster contains (the SOTU that contains Zotu1 is SOTU1; Zotu2 comes before Zotu10). The same input always gives the
  same IDs. Names in the input that look like TIClust's own (e.g. a genus `GOTU12`) are kept, and new numbers start
  after them.
- **Main zOTU first**: the first zOTU of each SOTU in `Map-SOTU-ZOTU.tab` is its main zOTU (most reads; ties: lowest
  ID), the same one the SOTU table and `SOTUs-Seq.fasta` use.
- **One style for unknown ranks**: output files write `NA-Phylum`, `NA-Class`, `NA-Order` (the `NA_phylum__Bacteria`
  names are only used while clustering); an unknown Domain is `NA-Domain`.
- **Tidy files**: every taxonomy has exactly 7 ranks (8 in `-8Levels` files), and records and rows are sorted by ID.
- **Named species**: a species named in the input is one species per lineage and gets a `SOTU<n>` row ID after all
  made-up ones; `Map-GOTU-SOTU.tab` uses the same SOTU IDs as the other files.

### d. Changes for code that uses TIClust (breaking)
- The first rank is called **domain** (it always meant the Domain): `Taxonomy.kingdom` is now `Taxonomy.domain`,
  `KingdomCluster` is now `DomainCluster`, and the threshold key `'kingdom'` is now `'domain'`. Files that still
  contain `NA-Kingdom` for an unknown Domain are read correctly.
- `Taxonomy8` is the 8-rank taxonomy class; `FastaFile`, `TaxedFastaFile`, `Sequence` and `SeqHeader` take an
  optional `tax_cls`.
- In output files TIClust reads `NA-Phylum` etc. as unknown, so `last_known_level` of a filled-in lineage is `domain`.
  The new `Taxonomy.full_level(rank)` reads the name at a rank anyway; TIClust's own table and map steps use it, so
  they give the same results when run again on finished files.
- Removed: `TICAnalysis.concat_nums`, `TICAnalysis.generate_id` and `grow_taxonomy`.
- Repeated sequence IDs in the input are rejected with an error.
- `core_api.parse_arguments(argv=None)` accepts an argument list; `python -m ticlust` runs the same `main()` as `ticlust`.

### e. Fixed
- **Two clusters could share an ID** (e.g. group 1/cluster 101 and group 101/cluster 1 both became `10101`), and two
  SOTUs with one ID were merged into one SOTU table row.
- **IDs changed from run to run** on the same input, as they followed Python's random set order.
- **Named species lost zOTUs**: each species named in the input kept only its last zOTU, and its short hash ID could
  clash with others.
- **Names after a gap above Order**: in e.g. `Bacteria;uncultured;Clostridia;...;Roseburia` the lineage stops at the
  gap. 1.0.9 lost such zOTUs from every output; they are now clustered as known to Domain. This also makes it safe to
  run TIClust again on its own output.
- **Sequences disappeared**: a sequence whose Domain was not one of a fixed list (e.g. `bacteria` in lower case) was
  in no output. Every sequence whose Domain is not exactly `Bacteria` now goes to `Non-Bacteria-Sequences.fasta`.
- **Short sequences**: sequences shorter than 32 nt, which vsearch skips, were lost; each now gets a cluster of its own.
- **Upper/lower case**: taxonomies differing only in case counted as equal but were stored separately.
- **Crash on a 1-CPU machine**: the default thread count was 0; `threads=0` is now treated as 1.
- **Stray files**: `cluster_centroids.fasta` and `sorted_length.fasta` were written into the folder TIClust was started
  from.
- **Crash without bacteria**: writing the bacterial full-taxonomy table crashed when no zOTU was bacterial.

### f. Changes that affect your results
Compared with 1.0.9, with all new switches off.

**Files not affected:** which zOTUs are clustered together in each FOTU, GOTU and SOTU is the same as in 1.0.9 for
input without species names, without names after a gap above Order, without sequences shorter than 32 nt and with
Domains spelled `Bacteria`, `Archaea`, `Eukaryota`, … (checked on the 1000-sequence test data: 200 FOTUs, 334 GOTUs,
544 SOTUs, all identical; this is a test, `test_default_settings_give_the_same_clusters_as_1_0_9`). The counts per SOTU
are then the same, too.

**Files affected:** every file that names FOTUs, GOTUs or SOTUs (new numbers, f.a), every file with filled-in ranks
(names, f.b) and, only for the inputs listed above, the clusters themselves (f.c to f.g).

| Change | Effect | Affects | Reproduce the 1.0.9 result with 2.0.0? |
|---|---|---|---|
| f.a New FOTU, GOTU and SOTU numbers | 1 Very low | Everyone: all files with these IDs | **No, and not needed**: 1.0.9 gave new numbers on every run |
| f.b Unknown ranks written `NA-Phylum` and `NA-Domain` | 2 Low | Bacteria known only to Domain, Phylum or Class; unclassified sequences | **No**: rename them in your own files |
| f.c The main zOTU of a SOTU | 2 Low | `Map-SOTU-ZOTU.tab`; trees built from its first zOTU (e.g. TACTIC's SOTU tree) | **No, and not needed**: 1.0.9's choice was random |
| f.d SOTUs that shared an ID are separate | 3 Medium for those SOTUs | Large data sets (a group with more than 100 clusters) | **No, and not wanted**: 1.0.9 merged unrelated SOTUs |
| f.e zOTUs after a gap above Order are kept | 3 Medium for those zOTUs | Input with a valid name after an invalid or empty rank above Order | **No, and not wanted**: 1.0.9 lost them |
| f.f Named species: all zOTUs kept, one SOTU per lineage | 4 High for those species | Input with species names (not SINA/SILVA, which stops at Genus) | **No, and not wanted**: 1.0.9 lost zOTUs |
| f.g Other Domains and short sequences are kept | 2 Low | Input with other Domain spellings or sequences shorter than 32 nt | **No, and not wanted**: 1.0.9 lost them |

#### f.a New FOTU, GOTU and SOTU numbers
The numbers are now running numbers per rank, ordered by the lowest zOTU in each cluster (c). In 1.0.9 they were
"parent group + `0` + cluster", in an order that changed on every run.

**Effect: 1 Very low.** Only the labels change; which zOTUs form each cluster does not (see "Files not affected").
Measured on the test data with 1.0.7: two runs on the same input gave the same IDs for only 2 of 657 zOTUs.

**Affects:** you, if all of these apply:
- **Interface:** `ticlust` on the command line or `TICAnalysis` in Python.
- **Your run:** any.
- **Files you used downstream:** `TIC-FullTaxonomy-Sequences.fasta`, `SOTUs-Table.tab`, `SOTUs-Seq.fasta`, `Map-*.tab`,
  `*-FullTaxonomy.tab`, if you matched FOTUs, GOTUs or SOTUs by ID with files of another run.

**Reproduce the 1.0.9 result with 2.0.0: No, and not needed.** 1.0.9 itself gave different numbers on every run. Never
merge tables from different runs by these IDs.

#### f.b Unknown ranks written `NA-Phylum` and `NA-Domain`
A rank TIClust filled in is written `NA-Phylum`, `NA-Class` or `NA-Order` instead of `NA_phylum__Bacteria`,
`NA_class__Firmicutes`, …; an unknown Domain is `NA-Domain` instead of `NA-Kingdom`.

**Effect: 2 Low.** Only names change. A summary by class name alone now puts all `NA-Class` into one group, where 1.0.9
had one name per phylum (`NA_class__Firmicutes`, `NA_class__Bacteroidota`); summaries by the whole lineage are not
affected.

**Affects:** you, if all of these apply:
- **Interface:** `ticlust` or `TICAnalysis`.
- **Your run:** input with bacteria known only to Domain, Phylum or Class, or with unclassified sequences.
- **Files you used downstream:** the taxonomy in `TIC-FullTaxonomy-Sequences.fasta`, `SOTUs-Table.tab`,
  `SOTUs-Seq.fasta` and `*-FullTaxonomy.tab`.

**Reproduce the 1.0.9 result with 2.0.0: No.** There is no setting for the old names.

#### f.c The main zOTU of a SOTU
The first zOTU of each SOTU in `Map-SOTU-ZOTU.tab` is now the one with the most reads (ties: lowest ID). In 1.0.9
that order was random, and ties in the SOTU table went to the last zOTU in a random list.

**Effect: 2 Low.** The SOTU counts do not change. A tree built from the first zOTU per SOTU can use a different, but
≥ 98.7 % identical, zOTU: on the test data the first zOTU differed between two 1.0.7 runs for 47 of 543 SOTUs.

**Affects:** you, if all of these apply:
- **Interface:** `ticlust` or `TICAnalysis` with a zOTU table.
- **Your run:** any.
- **Files you used downstream:** `Map-SOTU-ZOTU.tab` and anything built from its first zOTU per SOTU, such as
  TACTIC's SOTU tree; `SOTUs-Seq.fasta` only when two zOTUs of a SOTU have the same number of reads.

**Reproduce the 1.0.9 result with 2.0.0: No, and not needed.** 1.0.9's choice was random.

#### f.d SOTUs that shared an ID are separate
In 1.0.9 two different clusters could get the same ID ("1" + "0" + "101" and "101" + "0" + "1" are both `10101`). Two
SOTUs with one ID became one SOTU table row with their counts added up.

**Effect: 3 Medium** for the SOTUs it applies to: one row becomes two, which changes richness and the counts of both.
It needs a group with more than 100 clusters at one rank, so it only happens in large data sets; the test data has no
such case.

**Affects:** you, if all of these apply:
- **Interface:** `ticlust` or `TICAnalysis` with a zOTU table.
- **Your run:** many zOTUs, with more than 100 groups at one rank and a group with more than 100 clusters.
- **Files you used downstream:** `SOTUs-Table.tab`, `SOTUs-Seq.fasta`, `Map-*.tab`.

**Reproduce the 1.0.9 result with 2.0.0: No, and not wanted.** 1.0.9 merged unrelated SOTUs.

#### f.e zOTUs after a gap above Order are kept
In a lineage like `Bacteria;uncultured;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia`, the lineage stops at the
first unknown rank. 1.0.9 dropped such zOTUs from every output file; 2.0.0 clusters them as known only to Domain (here:
`Bacteria;NA-Phylum;NA-Class;NA-Order;FOTU…;GOTU…;SOTU…`).

**Effect: 3 Medium** for the zOTUs it applies to: their reads are now in the SOTU table and they can join SOTUs. Gaps
at Order or below are not affected. SINA/SILVA taxonomy rarely has a valid name after an invalid rank above Order.

**Affects:** you, if all of these apply:
- **Interface:** `ticlust` or `TICAnalysis`.
- **Your run:** input with a valid name after an empty or invalid (e.g. `uncultured`) rank above Order.
- **Files you used downstream:** all output files.

**Reproduce the 1.0.9 result with 2.0.0: No, and not wanted.** 1.0.9 lost these zOTUs.

#### f.f Named species: all zOTUs kept, one SOTU per lineage
For species already named in the input, 1.0.9 kept only the last zOTU of each species in `Map-SOTU-ZOTU.tab` and the
SOTU table, and gave them short hash IDs that could clash. 2.0.0 keeps all zOTUs, treats the same name under two genera
as two species, and gives each a `SOTU<n>` ID.

**Effect: 4 High** for the species it applies to: their counts in the SOTU table change, often a lot.

**Affects:** you, if all of these apply:
- **Interface:** `ticlust` or `TICAnalysis` with a zOTU table.
- **Your run:** input taxonomy that names species (7th rank). SINA/SILVA taxonomy, as TACTIC uses it, stops at the
  Genus and is not affected.
- **Files you used downstream:** `SOTUs-Table.tab`, `SOTUs-Seq.fasta`, `Map-SOTU-ZOTU.tab`, `Map-GOTU-SOTU.tab`.

**Reproduce the 1.0.9 result with 2.0.0: No, and not wanted.** 1.0.9 lost zOTUs.

#### f.g Other Domains and short sequences are kept
Sequences whose Domain was not `Bacteria`, `Archaea`, `Eukaryota`, `Viruses`, `Viroids` or unknown (e.g. `bacteria` in
lower case) were in no output file; they are now in `Non-Bacteria-Sequences.fasta` and the All-FullTaxonomy table.
Bacterial sequences shorter than 32 nt, which vsearch skips, were lost; each now gets a cluster of its own.

**Effect: 2 Low.** It only concerns unusual input.

**Affects:** you, if all of these apply:
- **Interface:** `ticlust` or `TICAnalysis`.
- **Your run:** input with such Domain spellings or such short sequences.
- **Files you used downstream:** `Non-Bacteria-Sequences.fasta`, `*-All-FullTaxonomy.tab`; for short sequences all
  output files.

**Reproduce the 1.0.9 result with 2.0.0: No, and not wanted.** 1.0.9 lost these sequences.

#### f.h When you switch on the new options
They change results on purpose:
- `--silva-144`: bacteria known only to Domain and Kingdom are clustered per Kingdom, so FOTUs, GOTUs and SOTUs that
  mixed Kingdoms are split (**Effect: 3 Medium** for those zOTUs).
- `--assign-to-known`: zOTUs similar enough to a known taxon take its name instead of joining a new FOTU, GOTU or SOTU,
  which lowers the number of made-up clusters (**Effect: 3 Medium**, not measured on real data yet).
- `--bottom-up`: nearly identical zOTUs are no longer separated by an earlier, looser step. On the test data:
  542 instead of 544 SOTUs, 333 instead of 334 GOTU-level groups, 199 instead of 200 FOTU-level groups, and no pair
  of ≥ 98.7 % identical zOTUs separated by a made-up FOTU or GOTU (6 with top-down) (**Effect: 2 Low**).

## [1.0.9] - 2025-11-06
- edge taxonomy cases like "tax=;;", "tax=tax=Bacteria;;;Firmicutes;;", and "Zotu111 Bacteria;;;Firmicutes;;" are handled safely

## [1.0.8] - 2025-06-13
- `*-All-FullTaxonomy.tab` files will be created only if there are non-bacterial ZOTUs in the input ZOTU table.
- Full-Taxonomy ZOTUs tables file names will have the original ZOTU table name as a prefix.
  

## [1.0.7] - 2025-06-13
- Taxonomies in ZOTU table, if given, will be updated and written to the output directories
  - `ZOTU-Table-All-FullTaxonomy.tab`: A version of given ZOTU table with full taxonomy (7 levels) for all ZOTUs.
  - `ZOTU-Table-OnlyBacteria-FullTaxonomy.tab`: A version of given ZOTU table with full taxonomy (7 levels) for only Bacteria ZOTUs.

## [1.0.6] - 2025-03-05
- TICAnalysis will take a logger object to replace with default logger.
- Logger format changed to logg file and line of log origin

## [1.0.5] - 2025-03-04
Minor bugs in CLI arguments resolved.
On failure `uclust working directory | uclust_wd` gets deleted if existed.

## [1.0.4] - 2025-03-04
- Arguments passed to CLI gets converts to expected type.

  - *threads*: int
  - *species_thr*: float
  - *genus_thr*: float
  - *family_thr*: float

- F/G/SOTU IDs take 0 as a separator between parent and children IDs
- CLI gets `--version/-v` argument.
