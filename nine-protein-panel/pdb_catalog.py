"""Inventory experimental PDB entries and reported missense substitutions for the nine targets."""

from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import re
from urllib.parse import urlencode
from urllib.request import urlopen


ROOT = Path(__file__).resolve().parent
TARGETS = {
    "BRAF": ("P15056", "V600E V600K V600R V600D K601E K601N L597Q L597V G469A G469V G466V G466E D594G D594N D594V F595L T599I T599R Q257R T241P"),
    "KRAS": ("P01116", "G12A G12C G12D G12R G12S G12V G13C G13D G13V Q61H Q61L Q61R Q61K K117N A146T A146V V14I T58I D153V"),
    "MAP2K1": ("Q02750", "F53C F53L F53S Q56P K57N K57E K57T D67N C121S P124L P124Q P124S G128D G128V Y130C Y130H E203K"),
    "MAP2K2": ("P36507", "F57C F57L F57V Q60P C125S P128Q P128R Y134H Y134C V215E Q218P"),
    "PIK3CA": ("P42336", "R88Q R93W E453K C420R N345K E542K E545K E545A E545G Q546K Q546R E726K M1043L H1047R H1047L H1047Y G1049R"),
    "PTEN": ("P60484", "C124S C124R G129E R130Q R130P R130G R130L R173C R173H H93R Y68H Y68N A126T T131I G132A G132D F241S D252G"),
    "PTPN11": ("Q06124", "D61G D61V D61Y E76A E76D E76K E76Q E139D Y279C N308D N308S A461G A461T T468M T73I A72V T42A Q506P"),
    "RAF1": ("P04049", "R256S S257L S257P P261A P261T V263A V263G L613V L613F D486N D486G T491I L159H S259A"),
    "SOS1": ("Q07889", "E108K T266K M269R M269T M269V D309Y Y337C E433K G434R S548R L550P R552G R552K R552S W729L E846K R1131K"),
}
FIELDS = """rcsb_id struct {title} exptl {method} rcsb_entry_info {resolution_combined}
  polymer_entities {rcsb_id entity_poly {pdbx_seq_one_letter_code_can pdbx_strand_id}
  rcsb_polymer_entity {pdbx_mutation pdbx_description}
  rcsb_polymer_entity_align {reference_database_accession aligned_regions
  {entity_beg_seq_id ref_beg_seq_id length}}}"""


def get(url):
    with urlopen(url, timeout=40) as response:
        return json.load(response)


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf8")


def fetch_entries(ids):
    query = "{entries(entry_ids:" + json.dumps(ids, separators=(",", ":")) + "){" + FIELDS + "}}"
    result = get("https://data.rcsb.org/graphql?" + urlencode({"query": query}))
    if result.get("errors"):
        raise ValueError(result["errors"])
    return result["data"]["entries"]


def search_entries(accession):
    query = {
        "query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": accession}},
        "return_type": "polymer_entity",
        "request_options": {"results_content_type": ["experimental"], "return_all_hits": True},
    }
    result = get("https://search.rcsb.org/rcsbsearch/v2/query?" + urlencode({"json": json.dumps(query)}))
    assert result["total_count"] == len(result["result_set"])
    return result


def scan(gene, accession, candidates, out):
    mapping_file = out / f"{gene}-pdbe.json"
    if not mapping_file.exists():
        mapping = get(f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{accession}")
        dump(mapping_file, mapping)
    else:
        mapping = json.loads(mapping_file.read_text(encoding="utf8"))
    pdbe_ids = {r["pdb_id"].upper() for r in mapping[accession] if r.get("tax_id") == 9606}
    search_file = out / f"{gene}-rcsb-search.json"
    if not search_file.exists():
        dump(search_file, search_entries(accession))
    search = json.loads(search_file.read_text(encoding="utf8"))
    rcsb_ids = {r["identifier"].split("_")[0] for r in search["result_set"]}
    ids = pdbe_ids | rcsb_ids
    records_file = out / f"{gene}-rcsb.json"
    records = json.loads(records_file.read_text(encoding="utf8")) if records_file.exists() else []
    missing = sorted(ids - {r["rcsb_id"] for r in filter(None, records)})
    for i in range(0, len(missing), 45):
        records.extend(fetch_entries(missing[i:i+45]))
    if missing:
        dump(records_file, records)
    hits = []
    seen = set()
    for entry in filter(None, records):
        seen.add(entry["rcsb_id"])
        for entity in entry["polymer_entities"] or []:
            refs = entity.get("rcsb_polymer_entity_align") or []
            regions = [r for ref in refs if ref["reference_database_accession"] in (accession, accession + "-2")
                       for r in ref["aligned_regions"]]
            if not regions:
                continue
            sequence = (entity.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can") or ""
            annotation = (entity.get("rcsb_polymer_entity") or {}).get("pdbx_mutation") or ""
            for variant in candidates:
                position = int(variant[1:-1])
                mapped = set()
                for region in regions:
                    delta = position - region["ref_beg_seq_id"]
                    if 0 <= delta < region["length"]:
                        mapped.add(sequence[region["entity_beg_seq_id"] - 1 + delta])
                annotated = bool(re.search(rf"\b{variant}\b", annotation, re.I))
                if not annotated and mapped != {variant[-1]}:
                    continue
                hits.append({"gene": gene, "variant": variant, "pdb": entry["rcsb_id"],
                             "entity": entity["rcsb_id"], "chains": entity["entity_poly"]["pdbx_strand_id"],
                             "annotated": annotated, "aligned_residue": "/".join(sorted(mapped)),
                             "mutation_annotation": annotation,
                             "method": "; ".join(x["method"] for x in entry["exptl"] or []),
                             "resolution_A": "/".join(map(str, (entry["rcsb_entry_info"] or {}).get("resolution_combined") or [])),
                             "title": entry["struct"]["title"]})
    print(gene, len(seen), "/", len(ids), "entries;", len(hits), "variant-entity candidates", flush=True)
    return {"gene": gene, "uniprot": accession, "pdbe_entries": len(pdbe_ids),
            "rcsb_search_entries": len(rcsb_ids), "inspected_union_entries": len(seen),
            "not_returned": sorted(set(ids)-seen), "screened_variants": candidates}, hits


def main():
    out = ROOT / "pdb-catalog"
    out.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(scan, gene, acc, variants.split(), out)
                   for gene, (acc, variants) in TARGETS.items()]
        results = [future.result() for future in futures]
    dump(out / "coverage.json", [summary for summary, _ in results])
    hits = [hit for _, gene_hits in results for hit in gene_hits]
    with (out / "candidates.csv").open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, list(hits[0]))
        writer.writeheader()
        writer.writerows(hits)


if __name__ == "__main__":
    main()
