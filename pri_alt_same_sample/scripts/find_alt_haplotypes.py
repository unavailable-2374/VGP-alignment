#!/usr/bin/env python3
"""find_alt_haplotypes.py [accession_list] [output.tsv]

The 581 accessions in genome/1.list are all *main* haplotypes.  For VGP
assemblies the alternate / hap1 / hap2 assemblies are deposited under separate
GCA accessions, grouped under a shared species-level BioProject.

This walks each input accession up to that species-level BioProject, lists every
assembly under it, and classifies the siblings.  Not every sibling is a
haplotype -- the same BioProject also holds older versions of the same record
and unrelated legacy assemblies of the species -- so each row is tagged keep=
yes/no with a reason, and the keep=yes accessions are additionally written to a
plain list ready for download_all_genomes.sh.

Outputs
    alt_haplotypes.tsv    every sibling, with keep/reason columns (for review)
    alt_haplotypes.list   keep=yes accessions only, one per line

Usage
    python3 find_alt_haplotypes.py                     # defaults below
    ./download_all_genomes.sh alt_haplotypes.list 8
"""

import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

API = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome"
# Consortium-wide projects that group hundreds of unrelated species.  If one of
# these is an assembly's immediate parent there is no species-level grouping to
# use, and pulling its members in would drag in every other species in the
# consortium (PRJNA489245 = Bat1K: 57+ bat species under one project).
UMBRELLA = {
    "PRJNA489243",   # Vertebrate Genomes Project
    "PRJNA533106",   # Earth BioGenome Project
    "PRJNA489245",   # Bat1K
    "PRJEB40665",    # Darwin Tree of Life
    "PRJNA813333",
}

LIST_IN = sys.argv[1] if len(sys.argv) > 1 else "genome/1.list"
TSV_OUT = sys.argv[2] if len(sys.argv) > 2 else "alt_haplotypes.tsv"
LIST_OUT = re.sub(r"\.tsv$", "", TSV_OUT) + ".list"

# VGP ToLID, e.g. mEleMax1 / bAlcTor1 / kaCorEumy4 / fAngAng1.
# Deliberately anchored: legacy names like 'phaCin_HiC' or 'ASM4175387v1' must
# NOT match, otherwise they would be mistaken for a ToLID and poison the
# same-specimen check below.
TOLID_RE = re.compile(r"^([a-z]{1,3}(?:[A-Z][a-z]{2,4}){2}\d+)")

# Haplotype markers seen in NCBI assembly_name for VGP submissions.  NCBI is not
# consistent here, and every one of these spellings occurs in the 581:
#   mEleMax1.hap2            bGeoTri1.alt          UKy_Petmar_22M1.alt1.0
#   'mKogBre1 haplotype 2'   'mEleMax1 alternate haplotype'
#   bTaeGut7.mat             mArvNil1.pat.X        aXenPet1.paternal.cur
#   bColLiv1.pat.W.v2        rGopFla2.mat.asm      aEngPut4.maternal
HAP_NAME_RE = re.compile(
    r"(?:[.\s_](?:hap\d+|alt\d*|mat|pat|maternal|paternal)\b)"
    r"|(?:\bhaplotype\s*\d+\b)"
    r"|(?:\b(?:alternate|maternal|paternal|secondary)\s+(?:pseudo)?haplotype\b)",
    re.IGNORECASE,
)


def tolid(name):
    m = TOLID_RE.match(name or "")
    return m.group(1) if m else None


def stem(acc):
    """Numeric part of an accession, shared by GCA/GCF pairs and by versions."""
    return acc.split("_", 1)[1].split(".")[0]


def binomial(organism):
    """Genus + species, dropping any subspecies epithet so that
    'Elephas maximus indicus' and 'Elephas maximus' compare equal."""
    return " ".join((organism or "").split()[:2]).lower()


def classify(main_acc, main_name, main_org, sib_acc, sib_name, sib_type, sib_org):
    """-> (keep: bool, reason: str)"""
    if stem(sib_acc) == stem(main_acc):
        return False, "same record (version bump or GCA/GCF pair)"

    # Primary guard.  Some BioProjects group many species (batch submissions,
    # consortium sub-projects), and unlike the ToLID check below this works even
    # when neither assembly name follows the ToLID convention.
    mo, so = binomial(main_org), binomial(sib_org)
    if mo and so and mo != so:
        return False, "different species"

    is_hap = sib_type == "alternate-pseudohaplotype" or bool(HAP_NAME_RE.search(sib_name or ""))
    if not is_hap:
        return False, "not a haplotype (legacy/unrelated assembly)"

    # Same species, but possibly a different individual: two ToLIDs that differ
    # are two specimens, whose haplotypes are not haplotypes of each other.
    mt, st = tolid(main_name), tolid(sib_name)
    if mt and st and mt != st:
        return False, f"different specimen ({st} vs {mt})"

    return True, "haplotype"


def current_version(acc):
    """Superseded accessions return {} from the datasets API.  The FTP tree still
    lists every version, so fall back to the highest one -- same specimen, hence
    the same set of sibling haplotypes."""
    pfx, rest = acc.split("_", 1)
    num = rest.split(".")[0]
    url = (f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{pfx}/"
           f"{num[0:3]}/{num[3:6]}/{num[6:9]}/")
    try:
        with urllib.request.urlopen(url, timeout=120) as fh:
            html = fh.read().decode("utf-8", "replace")
    except Exception:
        return None
    vers = set(re.findall(rf'href="({re.escape(pfx)}_{num}\.(\d+))_', html))
    if not vers:
        return None
    best = max(vers, key=lambda t: int(t[1]))[0]
    return best if best != acc else None


def get(url, tries=4):
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as fh:
                return json.load(fh)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            if attempt == tries - 1:
                print(f"  ! {exc}", file=sys.stderr)
                return None
            time.sleep(5 * (attempt + 1))
    return None


# A specimen-level BioProject holds one specimen's assemblies -- a handful at
# most.  Anything bigger is a batch or consortium project whose members are
# unrelated to this specimen.
MAX_PROJECT_SIZE = 20


def candidate_projects(report):
    """Every BioProject in the assembly's lineage, minus the known umbrellas.

    The lineage is NOT reliably ordered innermost-first: for GCA_036417435.1
    (mIniGeo1.hap1) it comes back as
        PRJNA925497, PRJNA706923, PRJNA1067659, PRJNA533106, PRJNA489243, ...
    where the specimen-level project holding mIniGeo1.hap2 is PRJNA1067659 at
    index 2, while index 1 is a 274-member grab-bag of unrelated species.  So
    every entry is a candidate and the size cap below does the discriminating.
    """
    out = []
    for lv in report["assembly_info"].get("bioproject_lineage", []):
        for b in lv.get("bioprojects", []):
            acc = b["accession"]
            if acc not in UMBRELLA and acc not in out:
                out.append(acc)
    return out


def taxon_assemblies(taxid, cache):
    """All assemblies recorded for a taxon.

    The BioProject lineage alone is not enough: mKogBre1 haplotype 2
    (GCA_026419985.1) exists but shares no usable project with haplotype 1, so
    the lineage walk never sees it.  A taxon query does.  Only used when the
    main assembly carries a ToLID, because the caller can then demand an exact
    ToLID match -- without that anchor a species-wide sweep would happily return
    a different specimen's haplotypes.
    """
    if taxid in cache:
        return cache[taxid]
    out, token, pages = [], None, 0
    while pages < 10:
        url = f"{API}/taxon/{taxid}/dataset_report?page_size=100"
        if token:
            url += f"&page_token={token}"
        rep = get(url)
        if not rep:
            break
        out.extend(rep.get("reports", []))
        token = rep.get("next_page_token")
        pages += 1
        time.sleep(0.4)
        if not token:
            break
    cache[taxid] = out
    return out


def main():
    if os.path.abspath(LIST_OUT) == os.path.abspath(LIST_IN):
        sys.exit(f"refusing to run: output list {LIST_OUT} would overwrite the "
                 f"input list -- pick a different <output.tsv> basename")

    with open(LIST_IN) as fh:
        wanted = [ln.strip() for ln in fh if ln.strip()]

    # Accessions to treat as "already have it".  Defaults to the input list, but
    # can be pointed at the full 581 when re-running over a subset, so siblings
    # already covered elsewhere are not re-emitted.
    known_file = os.environ.get("KNOWN_LIST")
    if known_file:
        with open(known_file) as fh:
            known = {ln.strip() for ln in fh if ln.strip()}
    else:
        known = set(wanted)
    # a GCA and its paired GCF are the same assembly -- treat both as known
    base = set(known)
    known |= {"GCF_" + a.split("_", 1)[1] for a in base}
    known |= {"GCA_" + a.split("_", 1)[1] for a in base}

    rows = []
    seen_projects = {}
    seen_taxa = {}
    unresolved = []

    for i, acc in enumerate(wanted, 1):
        print(f"[{i}/{len(wanted)}] {acc}", file=sys.stderr)

        rep = get(f"{API}/accession/{acc}/dataset_report")
        if not rep or not rep.get("reports"):
            alt = current_version(acc)
            if alt:
                print(f"  superseded -> resolving via {alt}", file=sys.stderr)
                rep = get(f"{API}/accession/{alt}/dataset_report")
                time.sleep(0.4)
        if not rep or not rep.get("reports"):
            print("  ! no dataset report (suppressed accession, siblings unknown)",
                  file=sys.stderr)
            unresolved.append(acc)
            continue
        main_rep = rep["reports"][0]
        main_name = main_rep["assembly_info"].get("assembly_name", "")
        main_org = main_rep.get("organism", {}).get("organism_name", "")
        projects = candidate_projects(main_rep)
        if not projects:
            print("  ! no bioproject lineage", file=sys.stderr)
            continue

        siblings, from_project = [], {}
        for proj in projects:
            if proj not in seen_projects:
                rep_p = get(f"{API}/bioproject/{proj}/dataset_report?page_size={MAX_PROJECT_SIZE + 1}")
                total = (rep_p or {}).get("total_count", 0)
                if total > MAX_PROJECT_SIZE:
                    # batch / consortium project, not this specimen's
                    seen_projects[proj] = []
                else:
                    seen_projects[proj] = (rep_p or {}).get("reports", [])
                time.sleep(0.4)      # stay under the anonymous 3 req/s cap
            for s in seen_projects[proj]:
                if s["accession"] not in from_project:
                    from_project[s["accession"]] = proj
                    siblings.append(s)

        # Second route: sweep the whole species, anchored on an exact ToLID
        # match.  Catches specimens whose haplotypes were filed under
        # unconnected BioProjects.
        main_tolid = tolid(main_name)
        if main_tolid:
            taxid = main_rep.get("organism", {}).get("tax_id")
            if taxid:
                for s in taxon_assemblies(taxid, seen_taxa):
                    sacc = s["accession"]
                    if sacc in from_project:
                        continue
                    if tolid(s["assembly_info"].get("assembly_name", "")) != main_tolid:
                        continue
                    from_project[sacc] = f"taxon:{taxid}"
                    siblings.append(s)

        for s in siblings:
            sacc = s["accession"]
            if sacc in known:
                continue
            info = s["assembly_info"]
            sname = info.get("assembly_name", "")
            stype = info.get("assembly_type", "")
            sorg = s.get("organism", {}).get("organism_name", "")
            keep, reason = classify(acc, main_name, main_org,
                                    sacc, sname, stype, sorg)
            rows.append([
                acc, main_name, from_project[sacc], sacc, sname, stype,
                info.get("assembly_level", ""), sorg,
                "yes" if keep else "no", reason,
            ])
        time.sleep(0.4)

    # a sibling can be reached from several inputs; keep the first hit only
    dedup, out = set(), []
    for r in rows:
        if r[3] in dedup:
            continue
        dedup.add(r[3])
        out.append(r)

    # RefSeq mirrors: if GCF_x and GCA_x are both kept they are the same
    # assembly, so drop the GCF copy (the .fna.gz would be near-identical and
    # GenBank is what the rest of the 581 mostly uses).
    kept_gca_stems = {stem(r[3]) for r in out if r[8] == "yes" and r[3].startswith("GCA_")}
    for r in out:
        if r[8] == "yes" and r[3].startswith("GCF_") and stem(r[3]) in kept_gca_stems:
            r[8], r[9] = "no", "RefSeq mirror of a kept GenBank accession"

    with open(TSV_OUT, "w") as fh:
        fh.write("main_accession\tmain_assembly_name\tspecies_bioproject\t"
                 "alt_accession\tassembly_name\tassembly_type\tassembly_level\t"
                 "organism\tkeep\treason\n")
        for r in out:
            fh.write("\t".join(r) + "\n")

    kept = [r[3] for r in out if r[8] == "yes"]
    with open(LIST_OUT, "w") as fh:
        for a in kept:
            fh.write(a + "\n")

    print(f"\n{len(out)} siblings found; {len(kept)} classified as haplotypes",
          file=sys.stderr)
    print(f"  full table -> {TSV_OUT}", file=sys.stderr)
    print(f"  download list -> {LIST_OUT}", file=sys.stderr)
    dropped = {}
    for r in out:
        if r[8] == "no":
            dropped[r[9]] = dropped.get(r[9], 0) + 1
    for reason, n in sorted(dropped.items(), key=lambda kv: -kv[1]):
        print(f"  dropped {n:5d}  {reason}", file=sys.stderr)
    if unresolved:
        print(f"\n  {len(unresolved)} input accessions had no BioProject and were "
              f"skipped -- their haplotypes are NOT in the list above:",
              file=sys.stderr)
        for a in unresolved:
            print(f"    {a}", file=sys.stderr)


if __name__ == "__main__":
    main()
