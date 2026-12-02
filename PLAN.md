# TIClust plan: SILVA 144 support, bug fixes, and staying compatible with TACTIC


## Why

**SILVA 144 added a new rank.** Since release 144, SILVA puts a **Kingdom** (for example *Bacillati*) between the Domain (for example *Bacteria*) and the Phylum. It also adds an 8th "source" entry at the end (for example *metagenome*).

**TIClust only knows the old 7 ranks.** If you give it SILVA 144 taxonomy as it is, every rank slides one place: *Bacillati* is read as the phylum, and the genus ends up in the species place. We checked this.

**TACTIC works around this today.** It removes the Kingdom before running TIClust and puts it back afterwards. That has two weak points:
- The Kingdom cannot help to decide which sequences are clustered together.
- TIClust writes unknown ranks in two styles, `NA_phylum__Bacteria` and `NA-Phylum`. TACTIC only understands the second one, which leaves an empty place in the 8-level files: `Bacteria;;NA_phylum__Bacteria;…`.

**TIClust also has bugs that change results.** We confirmed these by reading the code and with small tests:
- **IDs change between runs.** The SOTU, GOTU and FOTU numbers change from one run to the next, even with the same input.
- **Two SOTUs can share an ID.** For example, group 1 / cluster 101 and group 101 / cluster 1 both become `10101`.
- **The tree may use the wrong zOTU.** TACTIC's SOTU tree takes the first zOTU per SOTU in `Map-SOTU-ZOTU.tab` as the representative. That order is random today, so the tree can use a different zOTU than the SOTU table.

**A naming mistake from the start.** In TIClust, "kingdom" has always meant the **Domain** (*Bacteria*, *Archaea*, …).

### What you decided
- **Domain vs Kingdom:** rename TIClust's "kingdom" to **domain**. From now on, "kingdom" means only SILVA's Kingdom rank.
- **How TIClust learns the input is SILVA 144:** the user says so with a switch (`--silva-144` on the command line, `silva_144_taxonomy=True` in Python). TIClust does not guess.
- **Clustering:** with that switch on, TIClust works with **8 ranks** (Domain, Kingdom, Phylum, …, Species). The Kingdom is then part of every lineage, so zOTUs from different Kingdoms are never clustered together. Bacteria known only to Domain + Kingdom are clustered separately for each Kingdom.
- **SILVA 138 or older:** with the switch off, TIClust keeps working with 7 ranks, exactly as today.
- **Unknown ranks:** TIClust's output files use one style only, `NA-Phylum`, `NA-Class`, ….
- **Clustering direction:** a new option `--bottom-up` clusters from species up to family instead of from family down to species (A5). It is off by default, so results stay as they are unless a user chooses it.
- **Release:** the bug fixes above go into the same release.

### What stays the same for TACTIC
- **Without the switch,** TIClust works as today: same function names TACTIC calls, same file names, 7 ranks in every file, and the same sequences end up together in each SOTU.
- **What changes in TIClust's own files doesn't reach TACTIC users.** TIClust 2.0 writes new FOTU/GOTU/SOTU numbers, `NA-Phylum` instead of `NA_phylum__Bacteria`, and `NA-Domain` instead of `NA-Kingdom`. TACTIC doesn't copy these from TIClust. It sets the numbers and writes the unknown-rank names in its result files itself, by its own fixed rules, so they look the same whichever TIClust version ran (Part C, and `../tactic_pipeline/PLAN.md` steps 1 and 3).
- **Version:** some public Python names are renamed, so the new version is **2.0.0**.

---

## Each issue and the strategy for it
For each issue: what goes wrong, how this plan solves it and why that way, and where the details are.

### SILVA 144 support
1. **Ranks slide one place with SILVA 144 input.**
   - *Strategy:* the user states that the input is SILVA 144 with a switch, and TIClust doesn't guess. With the switch on, TIClust uses an 8-rank list (Domain, Kingdom, Phylum, Class, Order, Family, Genus, Species); with it off, the 7-rank list it uses today. All code that today assumes fixed positions reads the positions from the active list instead.
   - *Why this way:* guessing from the names is unsafe (a name ending in `-ati` is a hint, not proof), so a mismatch only gives a warning. Always using 8 ranks would break older SILVA: an empty Kingdom would cut every lineage back to the Domain, because TIClust keeps a lineage only up to its first unknown rank.
   - *Where:* A0, A1.
2. **The Kingdom plays no part in clustering.**
   - *Strategy:* with 8 ranks the Kingdom is simply part of the lineage. TIC's core rule then holds for it automatically: zOTUs are only clustered together when their lineage above the rank being clustered is the same, so at family level they need the same lineage down to order, Kingdom included.
   - *Why this way:* the rule is guaranteed by the data itself, at every step, with no extra code that could be forgotten somewhere. (An earlier version of this plan removed the Kingdom and split groups by hand at each step; that was less code, but one missed step would have broken the rule.)
   - *Where:* A2.
3. **The Kingdom is missing from the results.**
   - *Strategy:* with the switch on, TIClust's result already has 8 ranks. It is written as the `-8Levels` files, and the usual 7-level files are made from it by taking the Kingdom out.
   - *Why this way:* the Kingdom of every zOTU and SOTU comes straight from its own lineage, with no lookups or guessing. The 7-level files keep their names and format, as TACTIC and tools such as PICRUSt2 expect.
   - *Where:* A3.

### Names and formats
4. **Unknown ranks are written in two styles** (`NA_phylum__Bacteria` and `NA-Phylum`), which causes the empty Kingdom (`;;`) in TACTIC.
   - *Strategy:* the output files are rewritten to one style, `NA-Phylum`, only after all clustering is finished.
   - *Why this way:* inside TIClust, the `NA_phylum__<parent>` names are still needed while clustering. They keep groups with different parents apart, and the `NA-` style would make TIClust treat those ranks as unknown again. So the names may only change at the very end.
   - *Where:* A3.
5. **"Kingdom" in TIClust really means the Domain.**
   - *Strategy:* rename it to "domain" everywhere. An unknown Domain is written `NA-Domain`. Old files with `NA-Kingdom` are still read correctly.
   - *Why this way:* once SILVA's real Kingdom exists, one word must not mean two ranks. Reading the old name too keeps older files usable.
   - *Where:* A-1.
6. **The rename breaks code that uses TIClust's Python names** (`Taxonomy.kingdom`, `KingdomCluster`, the `'kingdom'` threshold key).
   - *Strategy:* release it as version 2.0.0 and list the renamed names in the CHANGELOG.
   - *Why this way:* a new major version tells every user that their code may need a change. TACTIC uses none of these names.
   - *Where:* "Release" in Part B.

### Clustering rules
7. **A sequence with an unknown rank is never compared with the known taxa of its parent,** so it can get a new GOTU even when it is 99 % identical to a known genus.
   - *Strategy:* an optional step first compares such sequences with the known taxa under the same parent, at that rank's threshold. Only sequences that match nothing get new clusters. Every reassignment is listed in a file.
   - *Why this way:* it overrides SINA's cautious decision, so it must be the user's choice (off by default) and its effect must be visible.
   - *Where:* A4.

8. **A looser, earlier step can separate nearly identical zOTUs.** TIClust works top-down: FOTUs at 90 %, then GOTUs at 95 % inside each FOTU, then SOTUs at 98.7 % inside each GOTU. Two zOTUs that are 99.6 % identical can land in different GOTUs, and then they can never share a SOTU.
   - *Measured:* in TIClust's 1000-sequence test data (1.0.7), 6 of the 179 zOTU pairs that are ≥ 98.7 % identical were separated this way.
   - *Strategy:* an option to cluster bottom-up: SOTUs first, then GOTUs from the SOTUs, then FOTUs from the GOTUs. Every zOTU is compared at species level before any looser step can separate it.
   - *Why optional:* it changes all results and weakens what the genus and family thresholds guarantee for single zOTUs, so users must choose it. The default stays top-down.
   - *Where:* A5.

### Bugs that change results
9. **FOTU, GOTU and SOTU numbers change from run to run.**
   - *Strategy:* when clustering is finished, give running numbers per level, ordered by each cluster's lowest zOTU (the SOTU with Zotu1 becomes `SOTU1`). TACTIC uses the same rule.
   - *Why this way:*
     - The numbers depend only on which zOTUs are clustered together and on the zOTU IDs in the input.
     - TIClust's clusters don't change between runs or versions. The zOTU IDs must be stable too, which is the job of the program that makes them: plain usearch numbers zOTUs with equal read counts differently depending on sample order and thread count. TACTIC fixes that (`../tactic_pipeline/PLAN.md`, step 0b).
     - TIClust and TACTIC give identical IDs.
     - The IDs are easy to read: low numbers belong to abundant zOTUs.
   - *Where:* B1.
10. **Two different SOTUs can get the same ID** (`1`+`101` and `101`+`1` both give `10101`), and are then merged into one row.
   - *Strategy:* the running numbers from B1 replace the "group + `0` + cluster" IDs.
   - *Why this way:* running numbers can't clash, so the cause is removed instead of patched. IDs stay digits only, as TACTIC needs. The group a cluster belongs to stays visible in the map files.
   - *Where:* B1, B2.
11. **Named species lose zOTUs and their IDs can clash.**
    - *Strategy:* group by the species name first. Named species don't get hash IDs any more.
    - *Why this way:* a 4-character hash clashes often.
    - *Where:* B2.
12. **The main zOTU of a SOTU is chosen at random** (map order) or differently in different files.
    - *Strategy:* one rule everywhere: the zOTU with the most reads, with ties going to the lowest zOTU number.
    - *Why this way:* reads are the natural choice for "main". The tie-break uses the zOTU ID, so the result is the same in every run as long as the zOTU IDs are. TACTIC makes sure they are (`../tactic_pipeline/PLAN.md`, step 0b).
    - *Where:* B3.
13. **Taxonomies that differ only in upper/lower case** count as equal but are stored separately.
    - *Strategy:* make storage use the same rule as comparison.
    - *Why this way:* otherwise sets and dictionaries can treat one taxonomy as two.
    - *Where:* B4.

### Crashes and side effects
14. **A crash on computers with 1 CPU,** because the thread count becomes 0.
    - *Strategy:* use at least 1 thread.
    - *Where:* B5.
15. **Helper files are left in the folder TIClust was started from.**
    - *Strategy:* let vsearch write one-line FASTA itself and drop the helper that wrote those files.
    - *Why this way:* this removes code instead of adding a work-around.
    - *Where:* B6.

### Compatibility with TACTIC
16. **A TIClust upgrade could change TACTIC users' results.**
    - *Strategy:* split the work. TIClust only promises what TACTIC builds on: the same clusters with the switch off, the same calls and attributes, and the main FASTA file. TACTIC writes everything else itself: IDs, main zOTUs, SOTU table, map files, file names and placeholder style. A stored set of 1.0.9 clusters is the test.
    - *Why this way:* IDs and main zOTUs are random in 1.0.x anyway, so TACTIC can't rely on them. The clusters themselves were identical in 1.0.7 (two runs) and 1.0.9.
    - *Where:* Part C, and `../tactic_pipeline/PLAN.md`.

### Not solved in this release
17. **Other gaps with incomplete taxonomies.** These are: unknown phylum, class and order get one shared placeholder; a known genus under `Incertae Sedis` is dropped; unclassified reads are missing from the SOTU table; Archaea are not clustered.
    - *Strategy:* collected as ideas only. Each of them changes results and needs its own decision, and some need threshold testing.
    - *Where:* "Ideas, not planned".
18. **Other bugs, speed, packaging and dead code** that don't change TACTIC's results.
    - *Strategy:* listed for later releases, so this release stays focused.
    - *Where:* "Later".

---

## Part A: SILVA 144 support in TIClust (`src/ticlust/ticlust.py`)

### A-1. Call the first rank "domain"
- **Rename** "kingdom" to "domain" wherever it means rank 1 (22 places):
  - the rank list (lines 29-38 and 423-432);
  - the `Taxonomy.kingdom` property, which becomes `Taxonomy.domain` (line 178), and the places that use it (lines 307, 1559, 1654, 1676, 1728, 1784, 1835);
  - `KingdomCluster`, which becomes `DomainCluster` (line 704);
  - the level name passed to the filter functions;
  - the `'kingdom'` threshold key, which becomes `'domain'`. TACTIC doesn't pass this key.
- **The placeholder for an unknown first rank** becomes `NA-Domain` instead of `NA-Kingdom`.
- **Old files keep working.** TIClust still recognises `NA-Kingdom` when it reads them.
- **The tests** (146 mentions in `test/ticlust_test.py`) are updated to match.

### A0. A switch for SILVA 144 input
- **Python:** a new option `TICAnalysis(..., silva_144_taxonomy=False)`.
- **Command line:** a new option `--silva-144` (`core_api.py`), passed on in `cli.py`.
- **`__main__.py`** just calls `cli.main()`, so the option only has to be added in one place.
- **Switched on, it means:** "the `tax=` values are exactly what SINA/SILVA 144 or newer writes", that is `Domain;Kingdom;Phylum;Class;Order;Family;Genus;Source` (the Source part may be missing). TIClust then works with 8 ranks (A1).
- **Switched off (the default):** 7 ranks, everything behaves as today. This is the setting for SILVA 138 and older.
- **Warnings only, never stops the run:**
  - the switch is off but the input looks like SILVA 144 (the 2nd rank ends in `-ati`, like *Bacillati*);
  - the switch is on but no such Kingdom is found.

### A1. One rank list, chosen by the switch
- **The two lists:**
  - switch off: `domain, phylum, class, order, family, genus, species` (7 ranks, as today);
  - switch on: `domain, kingdom, phylum, class, order, family, genus, species` (8 ranks).
- **Everything that assumes fixed positions today reads them from the active list instead:**
  - the rank lists (lines 29-38, 423-432);
  - the `NA-<Rank>` placeholders, which are made from the list (lines 61-69) and recognised for every rank in it (lines 56-59);
  - the number of ranks: `complete_taxonomy_length` becomes the length of the list (line 28). This also fixes today's leftover "8" while only 7 ranks exist (lines 253, 285);
  - the rank properties such as `.phylum` (lines 177-203), which look the rank up by name;
  - the cleaning function (lines 148-175) and `get_tax_upto` (lines 235-280);
  - the step that fills in unknown ranks (`fill_upto_order`, A2);
  - the hard-coded `[:7]` in `get_sotu_zotu_map` (line 1940).
- **Where the list lives:** on the analysis. It is handed to every FASTA reader, and from there to every taxonomy it creates. There is no global setting, so a 7-rank and an 8-rank analysis can run one after the other in the same Python program without affecting each other.
- **Reading SILVA 144 input:** the first 7 entries are Domain to Genus. Anything after the Genus (the Source entry, for example `metagenome`) is dropped, as TACTIC does. The Species place starts empty and is filled by TIClust.
- **No unknown Kingdom in the middle:** TIClust keeps a lineage only up to its first unknown rank. SINA cuts lineages from the end, so "Kingdom unknown but Phylum known" shouldn't happen. If it does, the zOTU is treated as known only to Domain, and TIClust says how many zOTUs this affected.
- **Size:** this is the biggest change in Part A. In exchange, the Kingdom needs no special handling anywhere else.

### A2. The Kingdom is part of the lineage (switch on)
**The rule (TIC's core idea):** zOTUs are only clustered together when they share the same lineage above the rank being clustered:
- at family level, the same lineage down to order;
- at genus level, down to family;
- at species level, down to genus.

With 8 ranks, that lineage contains the Kingdom. TIClust already groups by the lineage (`grow_taxonomy`, line 1616), so zOTUs from different Kingdoms can never meet in the same FOTU, GOTU or SOTU. No extra splitting step is needed.

**Filling in unknown ranks** (`fill_upto_order`, lines 1665-1713). Today this is three hand-written blocks: one for zOTUs known to Domain, one for Phylum, one for Class. It becomes one loop over the active rank list: every unknown rank down to Order gets a placeholder named after the last known rank. With 8 ranks:
- known only to Domain: `NA_kingdom__Bacteria`, `NA_phylum__Bacteria`, `NA_class__Bacteria`, `NA_order__Bacteria`;
- known to Domain + Kingdom: `NA_phylum__Bacillati`, `NA_class__Bacillati`, `NA_order__Bacillati`. *Bacillati* and *Pseudomonadati* therefore get separate groups.
With 7 ranks, the loop gives exactly the same names as today.

### A3. Tidy the output files at the very end of `run()`
- **Which files:** the full-taxonomy sequences, the SOTU sequences, the SOTU table, the non-bacteria sequences, and the two full-taxonomy zOTU tables.
- **In every file:**
  1. **One unknown-rank style.** `NA_phylum__Bacteria` becomes `NA-Phylum`. Inside TIClust the old style is still needed while clustering, so this is only done once all clustering is finished.
  2. **A fixed number of ranks:** exactly 7 (6 semicolons) in the normal files.
- **With the switch on:**
  - each file is written twice: `<name>-8Levels.<ext>` with all 8 ranks (exactly 7 semicolons), and the normal file with the Kingdom taken out (7 ranks);
  - the Kingdom of each zOTU and SOTU is the one in its own lineage; no lookups are needed;
  - an unknown Domain gives `NA-Domain;NA-Kingdom;…` in the 8-level files and `NA-Domain;…` in the normal files.
- **With the switch off:** only the normal 7-level files, as today.

### A4. "Classify before inventing" (optional)
**Why.** Today, a sequence whose rank is unknown is never compared with the sequences of the same parent whose rank *is* known. TIClust groups sequences by exact taxonomy match (`grow_taxonomy`). So a sequence known only to family that is 99 % identical to a known genus of that family still gets a new GOTU of its own. That overstates genus and species richness.

- **Switch, off by default:**
  - Python: `TICAnalysis(..., assign_to_known=False)`.
  - Command line: `--assign-to-known`.
  - When it's off, everything works as today.
- **What it does:**
  - **Where:** in the family, genus and species steps (`complete_family_level`, `complete_genus_level`, `complete_species_level`), before new clusters are made for a group whose rank is unknown.
  - **Compare:** the group's sequences are first compared, with vsearch `--usearch_global`, against all sequences of the same parent whose rank is known. That rank's threshold is used (family 0.90, genus 0.95, species 0.987, or the user's own values).
  - **Matched:** a sequence that reaches the threshold takes the name of its best hit. Ties go to the alphabetically first name, so every run gives the same result. It then continues to the next rank like any sequence with that name.
  - **Not matched:** only the sequences that match nothing become new FOTUs, GOTUs or SOTUs, as today.
  - **Kingdom:** with the SILVA 144 switch, the parent lineage includes the Kingdom (A2), so nothing is ever assigned across Kingdoms.
- **Why optional:** it overrides SINA's cautious decision to stop at a higher rank, so users must choose it and be able to see what it did.
- **Marked in the output:** a new file `Map-Assigned-By-TIC.tab` with the columns zOTU, rank, assigned name, best hit and % identity. The taxonomy strings keep their normal format.
- **Tests:**
  - a family-only sequence 99 % identical to a known genus joins that genus when the switch is on, and gets a new GOTU when it is off;
  - a sequence below the threshold always gets a new GOTU;
  - every reassignment is listed in `Map-Assigned-By-TIC.tab`.


### A5. Bottom-up clustering (optional): from species up to family

**Why.** Today TIClust clusters top-down. Within a lineage it first makes FOTUs at 90 %, then GOTUs at 95 % inside each FOTU, then SOTUs at 98.7 % inside each GOTU. Each step only looks inside the groups of the step before. If a loose step puts two nearly identical zOTUs into different groups, the stricter steps never compare them again.

*Measured* on TIClust's 1000-sequence test data (1.0.7 output, 657 bacterial zOTUs): 179 zOTU pairs are at least 98.7 % identical (species level). They ended up like this:

| What happened to the pair | Pairs | Changed by A5? |
|---|---|---|
| Same SOTU | 129 | – |
| Same genus, different SOTU (the 98.7 % step is greedy) | 26 | no, this happens in both directions |
| **Separated by a FOTU or GOTU that TIClust made up** (e.g. Zotu129 / Zotu413, 99.6 % identical, same family, GOTU702 vs GOTU704) | **6** | **yes** |
| One has a known genus or family, the other doesn't | 8 | no, that is A4's job |
| SINA gave them different known names | 4 | no, and correctly so |
| Different lineage down to order | 6 | no, and correctly so |

**The switch, off by default:**
- Python: `TICAnalysis(..., bottom_up=False)`.
- Command line: `--bottom-up` (`core_api.py`, passed on in `cli.py`).
- When it's off, TIClust clusters top-down exactly as today.

**Which zOTUs it affects.** Only zOTUs whose genus is unknown:
- **Genus known:** only SOTUs are made, inside that genus, so both directions give the same result.
- **Family known, genus unknown:** GOTUs and SOTUs are made. The direction matters.
- **Order known, family unknown** (including zOTUs whose order was filled in by `fill_upto_order`): FOTUs, GOTUs and SOTUs are made. The direction matters most.

**How it works.** The groups are the same as today: zOTUs with exactly the same lineage down to their last known rank. With the SILVA 144 switch, that lineage includes the Kingdom (A2), so TIC's lineage rule still holds. Inside each group:
1. **SOTUs:** cluster all zOTUs of the group at the species threshold (98.7 %).
2. **GOTUs**, only if the genus is unknown:
   - choose one representative zOTU per SOTU (rule below);
   - cluster the representatives at the genus threshold (95 %);
   - every SOTU joins the GOTU of its representative, with all its zOTUs.
3. **FOTUs**, only if the family is unknown:
   - choose one representative per GOTU, the same way, from all of its zOTUs;
   - cluster the representatives at the family threshold (90 %);
   - every GOTU joins the FOTU of its representative.

A whole SOTU always goes into one GOTU, and a whole GOTU into one FOTU, so the clusters stay nested, just as top-down.

**The representative rule** (one rule for all levels, the same as B3):
- the zOTU with the most reads in the zOTU table (all samples added up);
- if no zOTU table is given: the longest sequence;
- ties: the lowest zOTU number (compared by the number inside the ID, as in B1).

The rule decides where genus and family boundaries fall, so it must give the same answer in every run.

**What changes in meaning.** This must be in the README and in the help text of `--bottom-up`.
- **Top-down:** every zOTU is within the threshold of its cluster's centroid at every level (≥ 95 % to its GOTU's, ≥ 90 % to its FOTU's).
- **Bottom-up:** that holds for the representatives, not for every zOTU. A zOTU is within 98.7 % of its SOTU's representative, which is within 95 % of the GOTU's representative. So the zOTU itself can be as low as about 93.7 % to the GOTU's representative (5 + 1.3 percentage points apart). The same applies at family level.
- **What bottom-up guarantees instead:** zOTUs that are ≥ 98.7 % identical are always compared at species level before any looser step can separate them.

**Threshold check** (in both directions, raised as a clear error): the thresholds must not get looser at lower ranks, so species ≥ genus ≥ family.

**Together with the other options:**
- **SILVA 144 switch (A0-A2):** the Kingdom is part of each group's lineage, as above. Nothing else changes.
- **"Classify before inventing" (A4):** A4 runs first. It assigns zOTUs to known families, genera and species where it can, which moves them into those groups. Bottom-up clustering then runs on the zOTUs that are still unassigned, inside their (possibly new) groups.
- **Numbering, map files and outputs (B1-B3, A3):** unchanged. They are all made from the final full-taxonomy file, whichever direction produced it.

**Where in the code:**
- `run()` (line 1564): after `fill_upto_order`, either the existing top-down steps run, or the new bottom-up step. Everything after that (maps, SOTU table, outputs) stays the same.
- **The new bottom-up step:**
  - takes the groups from `filter_tax_set_at_last_known_level` (line 1555);
  - clusters each group with the existing vsearch wrapper (`TICUClust.get_sequences_clusters`, line 1426);
  - sets the species, genus and family names with the existing `set_level`;
  - writes the same full-taxonomy file that `complete_species_level` writes today.
- **Top-down stays untouched:** `complete_family_level`, `complete_genus_level` and `complete_species_level` (lines 1715-1877) remain the top-down path, unchanged.

**Speed.** Expected to be faster: the strictest step (98.7 %) is the cheapest for vsearch, and the loose 90 % and 95 % steps only run on representatives, not on all zOTUs. Not measured yet; the check below measures it.

**Compatibility with TACTIC.** The default is off, so Part C (same clusters with the switch off) still holds and TACTIC's results don't change. If TACTIC ever turns it on, that is a deliberate change of results. It then needs its own CHANGELOG entry, and TACTIC's golden test files have to be made again.

**Tests:**
- **Nesting:** every SOTU lies in exactly one GOTU, and every GOTU in exactly one FOTU.
- **The case it is for:** a small fixed set of zOTUs where top-down puts two zOTUs that are ≥ 99 % identical into different GOTUs. With `--bottom-up` they must share a SOTU; without it, the top-down result stays as it is.
- **Genus known:** for zOTUs whose genus is known, both directions give identical SOTUs.
- **Representatives:** chosen by reads, by length without a table, and by zOTU number on a tie.
- **Same result every run:** two runs with different Python hash seeds give identical files.
- **Threshold check:** species < genus (for example) stops with a clear error.
- **Combinations:** `--bottom-up` with `--silva-144` (never across Kingdoms), and with `--assign-to-known` (A4 first, then bottom-up on the rest).
- **Measurement:** on `test/Mixed_kingdoms_1K_V3-V4_*`, report the pair table above and the run time for both directions.

---

## Part B: bug fixes in the same release (`src/ticlust/ticlust.py` unless noted)

**B1. The same IDs on every run, by the same rule as TACTIC.**
- **The rule:** at the end of clustering, all FOTUs, GOTUs and SOTUs that TIClust created get running numbers per level: 1, 2, 3, … They are ordered by the lowest zOTU each one contains, so the SOTU that contains Zotu1 becomes `SOTU1`. zOTU IDs are compared by the number inside them, so `Zotu2` comes before `Zotu10`.
- **Real names** (for example *Roseburia*) stay.
- **Rules that keep the names from clashing:**
  - **Order:** if two zOTU IDs have the same number (`Zotu5`, `zotu5`), the whole ID text decides, so the order is always complete.
  - **Input names:** if the input already contains names like `GOTU12` (for example when TIClust runs again on its own output), TIClust warns, keeps them as real names, and starts its own numbers for that level after the highest existing one. TIClust knows which names it created, so it never renumbers a real name.
  - **Replacing:** IDs are written as whole rank fields and table cells, never by text replacement inside other text.
  - **README:** the IDs are labels within one run. They stay the same only for the same input, and must never be used to merge tables from different runs or data sets.
- **TACTIC uses exactly this rule** (`../tactic_pipeline/PLAN.md`, step 3), so TIClust and TACTIC give identical IDs.
- **Done once, at the end:** the final numbers are given when all groups are known, and written into every output file and map. This replaces numbering while clustering, which depended on Python's random set order. Today the code calls `sorted()` but throws the result away (lines 962, 1000, 1951), or uses unordered sets (lines 1561, 1656).
- **Sorted output:** the map files and the rows and records of all output files are written sorted.

**B2. No two SOTUs with the same ID.**
- **Clashing IDs:** the running numbers from B1 replace `concat_nums` (line 2118). Today "group number + `0` + cluster number" gives clashes, for example `1`+`101` and `101`+`1` both become `10101`. Running numbers can't clash, so this problem disappears instead of being patched.
- **Named species:** species that already have a name in the input no longer get a short hash ID, which with ~300 names clashes about half the time. Their lineage keeps the real name; as their row ID in the SOTU table, SOTU sequences and `Map-SOTU-ZOTU.tab` they get the next free `SOTU<n>` numbers after all made-up ones, ordered by their lowest zOTU. (A real name can't be used as an ID: names contain spaces, which break FASTA headers.)
- **Lost zOTUs:** a bug where each named species kept only its last zOTU is also fixed (lines 1983-1990).
- **Which group a cluster belongs to** is no longer encoded in the ID. It is still in `Map-FOTU-GOTU.tab` and `Map-GOTU-SOTU.tab`.

**B3. The main zOTU is listed first in `Map-SOTU-ZOTU.tab`.**
- **Sort the zOTUs.** "Sort zOTUs by abundance" (lines 1206-1216) actually sorts now: most reads first, and the zOTU ID decides a tie.
- **Same choice for the SOTU table.** The SOTU table picks its main zOTU the same way (lines 1187-1204).
- **Result:** TACTIC's SOTU tree, SOTU table and SOTU sequences all use the same zOTU.

**B4. Upper/lower case.** Two taxonomies that differ only in upper/lower case already count as equal. Now they also get the same hash (line 316), so sets and dictionaries treat them as one.

**B5. Number of threads.** The default can no longer be 0, which crashes on a computer with 1 CPU (line 1566 and `core_api.py:44`).

**B6. No stray files.**
- **The problem:** TIClust writes two helper files (`cluster_centroids.fasta`, `sorted_length.fasta`) into whatever folder the program was started from (`utils.py:441, 471`).
- **The fix:** vsearch is asked to write one-line FASTA itself (`--fasta_width 0`), and the helper that wrote those files is no longer called (lines 1359, 1476).

**Release.** Version 2.0.0, tagged in git. The CHANGELOG lists the renamed names as breaking. The README explains:
- Domain vs Kingdom;
- the `--silva-144` switch;
- the `-8Levels` files;
- the `NA-` placeholders.

---

## Part C: what TACTIC relies on (must not change)
TACTIC's own changes are planned in `../tactic_pipeline/PLAN.md`. TACTIC rebuilds all of its TIC result files from TIClust's clusters: IDs, representative zOTUs, SOTU table, map files, file names and unknown-rank names. So a TIClust upgrade doesn't change TACTIC users' results, **as long as the following stays the same**:
- **Same clusters with the switch off.** With `silva_144_taxonomy=False`, TIClust must put exactly the same zOTUs together at family, genus and species level as 1.0.9.
  - *Checked:* on `test/Mixed_kingdoms_1K_V3-V4_*`, 1.0.7 (twice, with different hash seeds) and 1.0.9 form identical groups: 200 FOTUs, 334 GOTUs and 544 SOTUs.
  - B1 only changes the order in which groups are numbered, not which sequences meet inside a group, so it keeps this.
- **The same calls:**
  - `TICAnalysis(taxed_fasta_file_path=…, zotu_table_file=…, logger_obj=…)`;
  - `run(threads=…, cluster_thresholds_d={"species": …, "genus": …, "family": …})`.
- **The same attributes:** `tic_wd`, `tic_output_fasta_path`, `sotu_zotu_file_path`, `sotu_table_path`, `sotu_fasta_path`, `non_bact_fasta_path`, `zotu_table_bact_file`, `zotu_table_full_tax_file`.
- **The same main output:** `TIC-FullTaxonomy-Sequences.fasta`, with one record per bacterial zOTU, header `>zOTU tax=<7 ranks>`, and the sequence.
- **Free to change,** because TACTIC rewrites them: ID numbers, representative zOTUs, the order of records and rows, the names of the full-taxonomy tables, and the style of unknown-rank names.

---

## How we check it
- **TIClust tests:** `cd TIClust && PYTHONPATH=src pytest test/ticlust_test.py` (uses the vsearch program that comes with TIClust). New tests:
  - **Domain rename:** an empty taxonomy gives `NA-Domain;…`, and old `NA-Kingdom` files still work.
  - **The switch:**
    - with it on, raw SILVA strings (including a `metagenome` source and an `Unclassified;` row) are read into the right 8 ranks;
    - both warnings appear when they should;
    - `--silva-144` reaches TIClust.
  - **Clustering with 8 ranks:**
    - zOTUs from different Kingdoms never share a FOTU, GOTU or SOTU, at any level;
    - bacteria known only to Domain + Kingdom get one group per Kingdom (`NA_phylum__Bacillati`, `NA_phylum__Pseudomonadati`).
  - **The 7-rank path is unchanged:** with the switch off, `fill_upto_order` gives exactly today's placeholder names (and the Part C test below gives the same clusters as 1.0.9).
  - **No interference:** a 7-rank and an 8-rank analysis run one after the other in the same Python program give the same results as when each runs alone.
  - **Output format:**
    - with the switch on, every `-8Levels` file has 8 ranks and every normal file has 7, with no `NA_` left;
    - with it off, no `-8Levels` files are written.
  - **Same IDs on every run:** two runs with different Python hash seeds give identical files, and the SOTU containing Zotu1 is `SOTU1`.
  - **IDs and zOTUs:** IDs are unique, and named species keep all their zOTUs.
  - **Main zOTU:** the first zOTU per SOTU in the map is the SOTU table's main zOTU.
  - **A4 and A5:** the tests listed in those sections.
- **Same clusters as before (Part C):** store the 1.0.9 groups for `test/Mixed_kingdoms_1K_V3-V4_*` (which zOTUs form each FOTU, GOTU and SOTU) as a test file. A test checks that the new version, with the switch off, forms exactly these groups. Only the ID numbers and the `NA-` style may differ.
- **TACTIC:** install the new TIClust in a test environment, run `pytest tactic_pipeline/test`, and do one TIC run with SILVA 144.

## First steps after approval
1. Save this plan as `TIClust/PLAN.md`.
2. Write `TIClust/TODO.md`:
   - one check box per change in Parts A, B and C, each in one or two plain sentences with the file and line;
   - a "Later" section with check boxes for the items below.
3. Only then start on the code. TACTIC's own steps (version pin, rebuilding the TIC files) are in `../tactic_pipeline/PLAN.md`.

---

## Ideas, not planned: other rules for incomplete taxonomies
- **Known names as hard limits, nesting and threshold checks.** Never cluster across different known names, Kingdom included; keep clusters nested; check that thresholds get stricter going down the ranks. Mostly covered by A2.
- **Real clustering for unknown phylum, class and order** instead of one shared placeholder. Yarza et al. 2014 give full-length 16S medians of order 82.0 %, class 78.5 % and phylum 75.0 %. These need testing for the amplicon region used.
- **Keep a known genus under an `Incertae Sedis` family** instead of cutting the lineage there (`get_clean_taxonomy`).
- **Report unclassified reads** instead of dropping them silently from the SOTU table. Give Archaea the same treatment as Bacteria.
- **Optional data check:** in SILVA 144's taxonomy file, list phylum names that appear under more than one Kingdom.

---

## Later (not part of this release)
**Bugs**
- **Errors from vsearch are hidden.** The real error message is lost, and the "out of memory" message can never appear (`utils.py:70, 114`).
- **Updating the zOTU table can crash** (`update_taxonomy`, lines 1242-1294) when:
  - no zOTU matches;
  - a taxonomy cell is empty;
  - the column is called `taxonomy` instead of `Taxonomy`.
- **Sequences can disappear.** A sequence whose Domain isn't spelled exactly `Bacteria`, `Archaea`, … (for example `bacteria`) vanishes from all outputs (lines 1954-1960; the `== 'Bacteria'` checks are case-sensitive).
- **A crash in `get_closest_common_ancestor`** (lines 498-509) when the sequences already differ in the first rank.
- **Two `SequenceCluster` functions always crash:** the `sequences` setter (lines 457-465) and `__hash__` (line 589).
- **A mistake in `Taxonomy`:** `set_level` catches the wrong error type (lines 216-223). (The leftover "8 ranks" setting is fixed by A1.)
- **Temporary folders** are not cleaned up after a vsearch failure (lines 1333-1335).
- **Wrong representative.** The "centroid" of a vsearch cluster is taken in file order, not the one vsearch chose (line 1444). Harmless today.
- **Silent delete.** An existing `TIC-WD` folder is deleted with only a warning (lines 1519-1523).
- **Logging problems.** A TIClust instance can replace the logger of all other instances. A program that uses TIClust can see every log line twice (lines 1510-1511, `logger.py`).
- **Downloading vsearch:**
  - points at a fixed old version while using the newest file names;
  - has no time limit;
  - does not recognise macOS/Windows CPU names;
  - can fail with a confusing error (`get_vsearch.py`).
- **Command line:**
  - wrong numbers give a Python traceback instead of a clear message;
  - a vsearch already installed on the computer can't be used (`core_api.py`, `config.py`).
- **A useless error message.** It shows `None` instead of the faulty header (line 334).

**Speed**
- **The input FASTA is re-read for every group.** It is read and parsed again for every taxonomy group (lines 901-923, used from line 1616 and others). Read it once and group the sequences in memory.
- **Repeated work per SOTU.** The full-taxonomy file is searched once per SOTU (lines 2019, 2107), and the same work is done twice. Use one lookup table.
- **Slow table building.** The SOTU table is built one row at a time (lines 2043-2045), and the zOTU table update compares every zOTU with every entry (line 1250). Both get slow with many zOTUs.

**Installation and testing**
- **Linux only.** The package contains a Linux-only vsearch program but claims to work everywhere. On macOS or ARM it fails.
- **Package settings:**
  - the minimum Python version is wrong (3.6, but 3.9 is needed);
  - `setup.py` repeats `pyproject.toml`;
  - `MANIFEST.in` has a wrong path;
  - the vsearch program is made writable by everyone;
  - the author email has a typo.
- **Testing:**
  - the automatic tests only run when a version is tagged, and only part of them;
  - the tests write into the `test/` folder.

**Unused code to delete**
- About 330 unused lines in `utils.py`.
- `TaxononomyTree` and `TreeNode` (lines 1046-1144).
- A regex that appears twice (lines 43, 45).
