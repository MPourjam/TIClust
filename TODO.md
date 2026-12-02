# TODO

What each item is for and why is explained in [PLAN.md](PLAN.md). Line numbers refer to `src/ticlust/ticlust.py` unless another file is named.

## Part A: SILVA 144 support in TIClust

- [x] **A-1: rename "kingdom" to "domain".** In TIClust, "kingdom" has always meant the Domain (*Bacteria*, *Archaea*, …). Rename it everywhere:
  - the rank lists (lines 29-38, 423-432);
  - `Taxonomy.kingdom`, which becomes `Taxonomy.domain` (line 178), and the places that use it;
  - `KingdomCluster`, which becomes `DomainCluster` (line 704);
  - the level names passed to the filter functions;
  - the `'kingdom'` threshold key.
- [x] **A-1: new placeholder for an unknown Domain.** It is written `NA-Domain` instead of `NA-Kingdom`. Files that still contain the old `NA-Kingdom` must still be read correctly.
- [x] **A-1: tests.** Update the 146 "kingdom" mentions in `test/ticlust_test.py` to match.
- [x] **A0: the SILVA 144 switch.** Add `silva_144_taxonomy=False` to `TICAnalysis(...)` and `--silva-144` to the command line (`core_api.py`, `cli.py`). Switched on, it means: "the taxonomy is exactly what SINA/SILVA 144 or newer writes", and TIClust works with 8 ranks. Switched off: 7 ranks, as today (SILVA 138 and older).
- [x] **A0: one `main()`.** Make `__main__.py` just call `cli.main()`, so the new option only has to be added in one place.
- [x] **A0: warnings.** Warn, but keep running, when:
  - the switch is off but the input looks like SILVA 144 (the 2nd rank ends in `-ati`);
  - the switch is on but no such Kingdom is found.
- [x] **A1: one rank list, chosen by the switch.** 7 ranks (`domain, phylum, …, species`) with the switch off; 8 ranks (`domain, kingdom, phylum, …, species`) with it on.
- [x] **A1: no fixed positions any more.** Make everything that assumes fixed positions read them from the active list:
  - the rank lists (lines 29-38, 423-432);
  - the `NA-<Rank>` placeholders (lines 56-69);
  - `complete_taxonomy_length` (line 28), which also fixes the leftover "8";
  - the rank properties (lines 177-203);
  - the cleaning function (lines 148-175);
  - `get_tax_upto` (lines 235-280);
  - the `[:7]` in `get_sotu_zotu_map` (line 1940).
- [x] **A1: keep the list on the analysis.** Hand it to every FASTA reader and taxonomy; no global setting.
- [x] **A1: reading SILVA 144 input.** Keep Domain to Genus (the first 7 entries) and drop anything after the Genus (the Source, such as `metagenome`). The Species place starts empty.
- [x] **A1: unknown Kingdom with a known Phylum.** Treat it as known only to Domain, and report how many zOTUs this affected.
- [x] **A2: one fill-in loop.** Turn the three hand-written blocks in `fill_upto_order` (lines 1665-1713) into one loop over the rank list. Every unknown rank down to Order gets `NA_<rank>__<last known name>`.
  - With 8 ranks, Domain + Kingdom-only bacteria get one group per Kingdom (`NA_phylum__Bacillati`, …).
  - With 7 ranks, the names stay exactly as today.
- [x] **A2: check the core rule.** Grouping by lineage (`grow_taxonomy`, line 1616) now includes the Kingdom, so zOTUs from different Kingdoms never meet in a FOTU, GOTU or SOTU. Add a test that proves it at every level.
- [x] **A3: one unknown-rank style in the output files.** At the very end of `run()`, rewrite `NA_phylum__Bacteria` as `NA-Phylum` (and the same for every rank).
- [x] **A3: a fixed number of ranks.** Exactly 7 ranks (6 semicolons) in the normal files.
- [x] **A3: `-8Levels` files (switch on).**
  - Write each output file with all 8 ranks as `<name>-8Levels.<ext>`, and the normal file with the Kingdom taken out.
  - An unknown Domain gives `NA-Domain;NA-Kingdom;…` (8 ranks) and `NA-Domain;…` (7 ranks).
- [x] **A4: "classify before inventing" switch.** Add `assign_to_known=False` to `TICAnalysis(...)` and `--assign-to-known` to the command line. When it's off, nothing changes.
- [x] **A4: compare before making new clusters (switch on).**
  - In the family, genus and species steps, first compare sequences whose rank is unknown with the sequences of the same parent whose rank is known (vsearch `--usearch_global`, at that rank's threshold).
  - A match takes the name of its best hit; ties go to the alphabetically first name.
  - Only unmatched sequences get new FOTUs, GOTUs or SOTUs.
- [x] **A4: show what was reassigned.** Write `Map-Assigned-By-TIC.tab` with the columns zOTU, rank, assigned name, best hit and % identity.
- [x] **A4: tests.**
  - With the switch on, a family-only sequence 99 % identical to a known genus joins that genus; with it off, it gets a new GOTU.
  - A sequence below the threshold always gets a new GOTU.
  - Every reassignment is listed in the map file.

- [x] **A5: the switch.** Add `bottom_up=False` to `TICAnalysis(...)` and `--bottom-up` to the command line (`core_api.py`, `cli.py`). When it's off, TIClust clusters top-down exactly as today.
- [x] **A5: bottom-up step.** In `run()` (line 1564), after `fill_upto_order`, run either the existing top-down steps or the new bottom-up step. Inside each group (same lineage down to the last known rank, from `filter_tax_set_at_last_known_level`, line 1555):
  - cluster all zOTUs at the species threshold → SOTUs;
  - if the genus is unknown: cluster one representative per SOTU at the genus threshold → GOTUs, and each SOTU joins its representative's GOTU;
  - if the family is unknown: cluster one representative per GOTU at the family threshold → FOTUs, and each GOTU joins its representative's FOTU;
  - write the same full-taxonomy file as `complete_species_level`, so everything after it stays the same.
- [x] **A5: representative rule.** Most reads in the zOTU table; without a table, the longest sequence; ties go to the lowest zOTU number. This is the same rule as B3.
- [x] **A5: threshold check.** Stop with a clear error unless species ≥ genus ≥ family (for both directions).
- [x] **A5: with the other options.** With `--silva-144`, groups include the Kingdom. With `--assign-to-known`, A4 runs first and bottom-up clusters what is still unassigned.
- [x] **A5: README and help text.** Explain that in bottom-up mode the genus and family thresholds hold between representatives. Single zOTUs can be up to about 1.3 points further from their GOTU's or FOTU's representative, but near-identical zOTUs are always compared at species level first.
- [x] **A5: tests.**
  - Every SOTU lies in one GOTU and every GOTU in one FOTU.
  - Two ≥ 99 % identical zOTUs that top-down separates share a SOTU with `--bottom-up`.
  - zOTUs with a known genus get identical SOTUs in both directions.
  - The representative rule, including ties.
  - Different hash seeds give identical files.
  - The threshold check.
  - Combinations with `--silva-144` and `--assign-to-known`.
- [x] **A5: measure.** On `test/Mixed_kingdoms_1K_V3-V4_*`, compare both directions: the pairs of ≥ 98.7 % identical zOTUs that end up in different SOTUs, and the run time.

## Part B: bug fixes in the same release

- [x] **B1: same IDs on every run, by TACTIC's rule.**
  - When clustering is finished, give the FOTUs, GOTUs and SOTUs that TIClust created running numbers per level (1, 2, 3, …), ordered by the lowest zOTU each contains. The SOTU with Zotu1 becomes `SOTU1`; zOTU IDs are compared by their number.
  - Real names stay.
  - If two zOTU IDs have the same number, the whole ID text decides.
  - If the input already has names like `GOTU12`: warn, keep them, and start new numbers after the highest one.
  - Replace IDs only as whole rank fields or cells, never inside other text.
  - README: the IDs are labels within one run; never merge tables from different runs by them.
  - Write the final numbers into every output file and map, all sorted.
  - Today the numbers depend on random set order (lines 962, 1000, 1951, 1561, 1656).
- [x] **B2: no more clashing IDs.** Remove `concat_nums` (line 2118), which gives clashes such as `1`+`101` = `101`+`1` = `10101`. The B1 numbers replace it.
- [x] **B2: species that already have a name.**
  - No more short-hash IDs, which often clash.
  - Fix the bug where each such species kept only its last zOTU (lines 1983-1990).
- [x] **B3: main zOTU first.**
  - Make "sort zOTUs by abundance" actually sort (lines 1206-1216): most reads first, ties by zOTU ID.
  - Have the SOTU table pick its main zOTU the same way (lines 1187-1204).
  - The first zOTU in `Map-SOTU-ZOTU.tab` is then the one TACTIC's tree should use.
- [x] **B4: same hash for equal taxonomies.** Taxonomies that differ only in upper/lower case already count as equal; give them the same hash too (line 316).
- [x] **B5: thread count never 0.** The default number of threads must be at least 1. Today it is 0 on a computer with one CPU, which crashes (line 1566, `core_api.py:44`).
- [x] **B6: no stray files.**
  - Ask vsearch to write one-line FASTA itself (`--fasta_width 0`), and stop calling `onelinefasta` (lines 1359, 1476).
  - Today it leaves `cluster_centroids.fasta` and `sorted_length.fasta` in whatever folder the program was started from.
- [ ] **Release 2.0.0.** Tag the version in git. (CHANGELOG and README are done; pin TACTIC before tagging.)
  - CHANGELOG: list the renamed names as breaking changes.
  - README: explain Domain vs Kingdom, `--silva-144`, the `-8Levels` files and the `NA-` placeholders.

## Part C: what TACTIC relies on

TACTIC's own changes are planned in `../tactic_pipeline/PLAN.md`, not here.

- [x] **C: same clusters with the switch off.**
  - Store the 1.0.9 groups for `test/Mixed_kingdoms_1K_V3-V4_*` (which zOTUs form each FOTU, GOTU and SOTU) as a test file.
  - Add a test that the new version, with the switch off, forms exactly these groups.
- [x] **C: keep what TACTIC calls and reads.**
  - The `TICAnalysis(...)` and `run(...)` arguments.
  - The attributes `tic_wd`, `tic_output_fasta_path`, `sotu_zotu_file_path`, `sotu_table_path`, `sotu_fasta_path`, `non_bact_fasta_path`, `zotu_table_bact_file`, `zotu_table_full_tax_file`.
  - The file `TIC-FullTaxonomy-Sequences.fasta`, with headers `>zOTU tax=<7 ranks>`.

## Checks

- [x] **New TIClust tests**, one each for:
  - the domain rename;
  - the switch and its warnings;
  - 8 ranks: SILVA 144 input read correctly, and no zOTUs from different Kingdoms in one cluster;
  - 7 ranks unchanged: the same placeholder names as today;
  - a 7-rank and an 8-rank analysis in one Python program don't affect each other;
  - the 7 and 8 rank formats, with no `NA_` left;
  - the same IDs on every run (two different hash seeds);
  - unique IDs;
  - the main zOTU listed first.
- [x] **Same clusters as before.** The Part C test passes: with the switch off, every FOTU, GOTU and SOTU contains the same zOTUs as with 1.0.9.
- [ ] **TACTIC's golden test** (`../tactic_pipeline/PLAN.md`, step 5) passes unchanged with the new TIClust, and one TIC run with SILVA 144 works.

## Later (not part of this release)

**Bugs**
- [ ] **vsearch error messages are hidden.** The real error is lost, and the "out of memory" message can never appear (`utils.py:70, 114`).
- [ ] **Updating the zOTU table can crash** (lines 1242-1294) when: (the first two are fixed in 2.0.0)
  - no zOTU matches;
  - a taxonomy cell is empty;
  - the column is called `taxonomy`.
- [x] **Sequences can disappear.** A sequence whose Domain isn't spelled exactly `Bacteria`, `Archaea`, … vanishes from all outputs (lines 1954-1960).
- [ ] **`get_closest_common_ancestor` crashes** when the sequences already differ in the first rank (lines 498-509).
- [ ] **Two `SequenceCluster` functions always crash:** the `sequences` setter and `__hash__` (lines 457-465, 589).
- [ ] **A `Taxonomy` mistake:** `set_level` catches the wrong error type (lines 216-223). (The leftover "8 ranks" setting is fixed by A1.)
- [ ] **Temporary folders** are not cleaned up after a vsearch failure (lines 1333-1335).
- [ ] **Wrong cluster representative.** The "centroid" of a vsearch cluster is taken in file order, not the one vsearch chose (line 1444). Harmless today.
- [ ] **Silent delete.** An existing `TIC-WD` folder is deleted with only a warning (lines 1519-1523).
- [ ] **Logging:**
  - one TIClust instance can replace the logger of all others;
  - log lines can appear twice (lines 1510-1511, `logger.py`).
- [ ] **Downloading vsearch:**
  - fixed old version but newest file names;
  - no time limit;
  - macOS/Windows not recognised (`get_vsearch.py`).
- [ ] **Command line:**
  - wrong numbers give a traceback instead of a clear message;
  - a vsearch already installed on the computer can't be used (`core_api.py`, `config.py`).
- [ ] **Unhelpful error message.** It shows `None` instead of the faulty header (line 334).

**Speed**
- [x] **Read the input FASTA once.** Today it is re-read for every taxonomy group (lines 901-923, 1616). Read it once and group the sequences in memory.
- [ ] **One lookup table for SOTU work.** Today the full-taxonomy file is searched once per SOTU, and that work is done twice (lines 2019, 2107).
- [ ] **Build tables in one go.**
  - The SOTU table is built one row at a time (lines 2043-2045); build it at once.
  - Use a dictionary in the zOTU table update (line 1250).

**Installation and testing**
- [ ] **Linux only.** The package contains a Linux-only vsearch but claims to work everywhere; it fails on macOS and ARM.
- [ ] **Package settings:**
  - the minimum Python version should be 3.9, not 3.6;
  - `setup.py` repeats `pyproject.toml`;
  - `MANIFEST.in` has a wrong path;
  - vsearch is made writable by everyone;
  - the author email has a typo.
- [ ] **Automatic tests:**
  - they only run when a version is tagged, and only in part;
  - the tests write into the `test/` folder.

**Unused code to delete**
- [ ] About 330 unused lines in `utils.py`.
- [ ] `TaxononomyTree` and `TreeNode` (lines 1046-1144).
- [ ] The regex that appears twice (lines 43, 45).
