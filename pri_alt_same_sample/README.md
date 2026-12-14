# Same-sample primary vs. alternate haplotype alignments

Pairwise whole-genome alignments between the main (primary) assembly of a VGP sample and
the other haplotype assembly of the same species/specimen: **528 haplotype pairs, both
directions, 1,056 PAF files** (516 distinct main assemblies; a few have two alternates).

## Files here

| file | content |
|---|---|
| `pairs.tsv` | one row per alignment file: accessions, organism, assembly names, query/target, aligner, date, size |
| `sibling_assemblies.tsv` | every sibling assembly examined, with `keep` / `reason` |
| `scripts/` | the scripts that selected the accessions and ran the alignments |

## Where the alignments are

Under `s3://genomeark/working/staging/all_vs_all_alignments/pri_alt/`:

- `cmaes/<QUERY>_vs_<TARGET>.paf.gz` — filtered alignments (use these).
  The two files of the pair `GCF_044704955.1` / `GCA_044704965.1` are not uploaded yet.
- `all_raw/<QUERY>_vs_<TARGET>.paf.gz` — unfiltered FastGA output. This directory also
  holds other main x alternate combinations; take the file names from `pairs.tsv`.

In `<A>_vs_<B>.paf.gz`, **A is the PAF query (column 1) and B is the PAF target (column 6)**.
(Comments in some scripts call the first argument the "target"; the files are as stated here.)
FastGA is not symmetric, so the two directions are separate alignment runs, not mirror images.

## How the pairs were chosen

Main accessions are the 581 VGP assemblies of this project. `scripts/find_alt_haplotypes.py`
collected sibling assemblies from NCBI (specimen-level BioProject, plus a ToLID match across
the species) and kept a sibling when it

1. is not the same record (version bump or GCA/GCF mirror),
2. has the same binomial species name,
3. is an alternate pseudohaplotype, or its name marks a haplotype (`hap`, `alt`, `mat`, `pat`), and
4. does not carry a different ToLID.

"Same sample" therefore rests on these rules; BioSample IDs were not compared. 493 pairs have
a ToLID in both assembly names (and they agree); the other 35 could not be checked this way.
Some alternate pseudohaplotypes are much smaller than their main assembly (partial).

## Step 1: alignment (FastGA)

Each genome was converted and indexed once (`fastga_index.sh`: `FAtoGDB`, `GIXmake`), then
each ordered pair was aligned with default FastGA parameters and `-pafx` (PAF with `=`/`X` CIGAR):

    FastGA -T<threads> -pafx <A> <B> | bgzip > <A>_vs_<B>.paf.gz

Defaults: `-f10 -c85 -s1000 -l100 -i.7`, no soft-mask option.

- 1,025 files: `scripts/fastga_pair.sh` (FastGA as installed by the sweepga build).
- 31 files: `scripts/fastga_shared.sh` (`FastGA-shared`, https://github.com/unavailable-2374/fastga-joint-index,
  reading the same prebuilt indexes).

The `aligner` column of `pairs.tsv` says which. Exact binary revisions were not recorded at
run time; `raw_date` is the modification date of the raw file (2026).

## Step 2: filtering (sweepga 0.1.1)

`scripts/sweepga_samplehap.sh`:

    sweepga -t 8 --scaffold-jump 70k --scaffold-overlap 0.2206 --scaffold-dist 50k \
            --num-mappings 1:1 <raw.paf.gz> | bgzip -l 9

All other options are the defaults of that build (`scripts/sweepga_help.txt`). The binary was
built from a local checkout of https://github.com/pangenome/sweepga with uncommitted changes
(md5 of the binary: `4152cd263c7d15981533ca814e18b613`). Output records carry `ch:Z:` (chain)
and `st:Z:` (`scaffold` or `rescued`) tags.

## Checks

Every filtered file exists and is non-empty, and the first record of each was checked to have
the query and target accessions given by its file name.

The scripts are copies of what was run and contain cluster-specific paths (TACC Stampede3).
