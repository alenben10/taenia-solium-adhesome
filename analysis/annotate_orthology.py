"""Phase B5: Descriptive comparative cestode orthology context from WormBase ParaSite.

Streams WormBase ParaSite ``WBPS18.orthologs.tsv`` or ``WBPS18.orthologs.tsv.gz``
exports line-by-line (supporting both the real 6-column WBPS18 schema
``gene_id, ortholog_species_name, ortholog_gene_id, target_identity,
query_identity, ortholog_description`` and legacy Ensembl/Compara schemas with
``ortholog_species``, ``orthology_type``, and ``perc_id``), joins observed
ortholog records to an adhesome gene catalog (or explicit gene ID list),
classifies target ortholog species into explicit taxonomic clades with zero
silent fallback into ``Other_Metazoa``, and assigns a **strictly descriptive**
``Observed_Ortholog_Scope``.

Scientific guard:
    Absence of a WormBase ParaSite Compara ortholog reflects database species
    coverage, genome assembly completeness, annotation boundaries, and homology
    clustering thresholds — it does **not** alone establish lineage specificity,
    taxonomic novelty, or gene-family expansion.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
import statistics
import sys
import warnings
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterator, Sequence, TextIO

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd


ORTHOLOGY_INTERPRETATION_DISCLAIMER = (
    "Descriptive WBPS Compara context only: absence of a recorded ortholog "
    "reflects database species coverage, assembly completeness, annotation "
    "boundaries, and homology-clustering thresholds, and does not alone "
    "establish lineage specificity or gene-family expansion."
)

OBSERVED_SCOPE_ORDER: list[str] = [
    "Broad_Eukaryotic_Observed",
    "Broad_Metazoan_Or_Platyhelminth",
    "Platyhelminth_Observed",
    "Cestode_Observed",
    "Taenia_Observed_Only",
    "Unclassified_Ortholog_Observed",
    "No_WBPS_Ortholog_Recorded",
]

# Taxonomic clade lookup sets (normalized lowercase binomial species names & aliases)
TAENIA_GENUS_SPECIES: set[str] = {
    "taenia_asiatica",
    "taenia_saginata",
    "taenia_multiceps",
    "taenia_pisiformis",
    "taenia_taeniaeformis",
    "taenia_hydatigena",
    "taenia_ovis",
    "taenia_serialis",
    "taenia_crassiceps",
    "taenia_martis",
}

OTHER_CESTODA_SPECIES: set[str] = {
    "echinococcus_granulosus",
    "echinococcus_multilocularis",
    "echinococcus_canadensis",
    "echinococcus_oligarthrus",
    "echinococcus_ortleppi",
    "echinococcus_vogeli",
    "hymenolepis_microstoma",
    "hymenolepis_diminuta",
    "hymenolepis_nana",
    "mesocestoides_corti",
    "dibothriocephalus_latus",
    "diphyllobothrium_latum",
    "spirometra_erinaceieuropaei",
    "spirometra_mansoni",
    "schistocephalus_solidus",
    "hydatigera_taeniaeformis",
    "moniezia_expansa",
    "anoplocephala_perfoliata",
    "versteria_mustelae",
    "dipylidium_caninum",
    "raillietina_cesticillus",
    "sparganum_proliferum",
}

OTHER_CESTODA_GENERA: set[str] = {
    "echinococcus",
    "hymenolepis",
    "mesocestoides",
    "dibothriocephalus",
    "diphyllobothrium",
    "spirometra",
    "schistocephalus",
    "hydatigera",
    "moniezia",
    "anoplocephala",
    "versteria",
    "dipylidium",
    "raillietina",
    "sparganum",
    "rodentolepis",
    "vampirolepis",
    "ligula",
}

TREMATODA_SPECIES: set[str] = {
    "schistosoma_mansoni",
    "schistosoma_haematobium",
    "schistosoma_japonicum",
    "schistosoma_bovis",
    "schistosoma_curassoni",
    "schistosoma_margrebowiei",
    "schistosoma_mattheei",
    "schistosoma_rodhaini",
    "schistosoma_guineensis",
    "schistosoma_intercalatum",
    "schistosoma_spindale",
    "schistosoma_turkestanicum",
    "fasciola_hepatica",
    "fasciola_gigantica",
    "clonorchis_sinensis",
    "opisthorchis_viverrini",
    "opisthorchis_felineus",
    "paragonimus_westermani",
    "paragonimus_heterotremus",
    "paragonimus_miyazakii",
    "trichobilharzia_regenti",
    "trichobilharzia_szidati",
    "echinostoma_caproni",
    "fasciolopsis_buski",
    "heterobilharzia_americana",
    "dicrocoelium_dendriticum",
    "atriophallophorus_winterbourni",
}

TREMATODA_GENERA: set[str] = {
    "schistosoma",
    "fasciola",
    "clonorchis",
    "opisthorchis",
    "paragonimus",
    "trichobilharzia",
    "echinostoma",
    "fasciolopsis",
    "heterobilharzia",
    "dicrocoelium",
    "atriophallophorus",
    "psilotrema",
    "plagiorchis",
    "metorchis",
    "calicophoron",
    "paramphistomum",
}

MONOGENEA_GENERA: set[str] = {
    "gyrodactylus",
    "protopolystoma",
    "polystoma",
    "dactylogyrus",
    "neobenedenia",
    "benedenia",
}

FREE_LIVING_FLATWORM_SPECIES: set[str] = {
    "schmidtea_mediterranea",
    "macrostomum_lignano",
    "dugesia_japonica",
    "girardia_tigrina",
    "prostheceraeus_vittatus",
    "polycelis_nigra",
    "planaria_torva",
}

FREE_LIVING_FLATWORM_GENERA: set[str] = {
    "schmidtea",
    "macrostomum",
    "dugesia",
    "girardia",
    "prostheceraeus",
    "polycelis",
    "planaria",
    "stenostomum",
    "bothromesostoma",
}

FUNGI_OUTGROUP_SPECIES: set[str] = {
    "saccharomyces_cerevisiae",
    "s_cerevisiae",
    "schizosaccharomyces_pombe",
    "s_pombe",
    "candida_albicans",
    "aspergillus_nidulans",
    "aspergillus_fumigatus",
    "neurospora_crassa",
    "cryptococcus_neoformans",
    "yeast",
    "fungi",
}

FUNGI_OUTGROUP_GENERA: set[str] = {
    "saccharomyces",
    "schizosaccharomyces",
    "candida",
    "aspergillus",
    "neurospora",
    "cryptococcus",
    "kluyveromyces",
    "yarrowia",
    "pichia",
    "komagataella",
    "fusarium",
    "magnaporthe",
    "ustilago",
    "puccinia",
    "botrytis",
    "trichoderma",
    "penicillium",
    "coprinopsis",
    "laccaria",
    "rhizopus",
    "mucor",
    "batrachochytrium",
    "spizellomyces",
    "encephalitozoon",
    "nosema",
}

# Explicit WBPS18 metazoan outgroups (species names, abbreviated names, & common names)
OTHER_METAZOA_SPECIES: set[str] = {
    "human",
    "homo_sapiens",
    "h_sapiens",
    "mouse",
    "mus_musculus",
    "m_musculus",
    "rat",
    "rattus_norvegicus",
    "r_norvegicus",
    "zebrafish",
    "danio_rerio",
    "d_rerio",
    "c_intestinalis",
    "ciona_intestinalis",
    "drosophila_melanogaster",
    "d_melanogaster",
    "fruitfly",
    "fruit_fly",
    "caenorhabditis_elegans",
    "c_elegans",
    "nematoda",
    "chicken",
    "gallus_gallus",
    "frog",
    "xenopus_tropicalis",
    "xenopus_laevis",
    "cow",
    "bos_taurus",
    "pig",
    "sus_scrofa",
    "dog",
    "canis_lupus",
    "canis_familiaris",
    "macaque",
    "macaca_mulatta",
    "chimpanzee",
    "pan_troglodytes",
    "anopheles_gambiae",
    "apis_mellifera",
    "tribolium_castaneum",
    "ixodes_scapularis",
    "octopus_bimaculoides",
    "crassostrea_gigas",
    "lingula_anatina",
    "strongylocentrotus_purpuratus",
    "branchiostoma_floridae",
    "nematostella_vectensis",
    "hydra_vulgaris",
    "amphimedon_queenslandica",
    "trichoplax_adhaerens",
    "mnemiopsis_leidyi",
    "capitella_teleta",
    "helobdella_robusta",
    "lottia_gigantea",
    "aplysia_californica",
}

OTHER_METAZOA_GENERA: set[str] = {
    # Chordates & model vertebrates / tunicates / cephalochordates
    "homo",
    "mus",
    "rattus",
    "danio",
    "ciona",
    "xenopus",
    "gallus",
    "bos",
    "sus",
    "canis",
    "macaca",
    "pan",
    "branchiostoma",
    # Arthropods
    "drosophila",
    "anopheles",
    "apis",
    "tribolium",
    "ixodes",
    # Nematodes (WBPS18 comprehensive nematode genera)
    "caenorhabditis",
    "pristionchus",
    "strongyloides",
    "brugia",
    "onchocerca",
    "ascaris",
    "trichuris",
    "trichinella",
    "ancylostoma",
    "haemonchus",
    "necator",
    "nippostrongylus",
    "toxocara",
    "meloidogyne",
    "globodera",
    "bursaphelenchus",
    "panagrellus",
    "panagrolaimus",
    "parapristionchus",
    "loa",
    "wuchereria",
    "dirofilaria",
    "syphacia",
    "enterobius",
    "heligmosomoides",
    "teladorsagia",
    "dictyocaulus",
    "angiostrongylus",
    "oesophagostomum",
    "parascaris",
    "anisakis",
    "acanthocheilonema",
    "litomosoides",
    "dracunculus",
    "soboliphyme",
    "romanomermis",
    "plectus",
    "steinernema",
    "heterorhabditis",
    "oscheius",
    "diploscapter",
    "micoletzkya",
    "parastrongyloides",
    "rhabditophanes",
    "cylicostephanus",
    "subulura",
    "setaria",
    "elaeophora",
    "thelazia",
    "gongylonema",
    "spirocerca",
    "rhabditis",
    "mesorhabditis",
    "halicephalobus",
    "ditylenchus",
    "aphelenchoides",
    "heterodera",
    "rotylenchulus",
    "radopholus",
    "pratylenchus",
    "xiphinema",
    "longidorus",
    "chandlerella",
    "cercopithifilaria",
    "unicinaria",
    "uncinaria",
    "cooperia",
    "ostertagia",
    "nematodirus",
    "trichostrongylus",
    "bunostomum",
    "strongylus",
    "baylisascaris",
    "toxascaris",
    "ascaridia",
    "heterakis",
    "oxyuris",
    "passalurus",
    "procamallanus",
    "gnathostoma",
    "capillaria",
    "calodium",
    "eucoleus",
    "diplolaimelloides",
    "acrobeloides",
    "cebus",
    # Other invertebrate metazoans
    "octopus",
    "crassostrea",
    "lingula",
    "strongylocentrotus",
    "nematostella",
    "hydra",
    "amphimedon",
    "trichoplax",
    "mnemiopsis",
    "capitella",
    "helobdella",
    "lottia",
    "aplysia",
}


_ISOFORM_SUFFIX_RE = re.compile(r"(\.\d+|-T\d+|_T\d+)$")
_WBPS_BIOPROJECT_SUFFIX_RE = re.compile(r"_(prj[a-z]{2}\d+|gca\d+|wbps\d+)$", re.IGNORECASE)


def normalize_gene_id(raw_id: str) -> str:
    """Normalize WBPS18 gene/transcript/protein IDs to base Gene_ID."""
    token = str(raw_id).strip().split()[0]
    for prefix in ("gene:", "transcript:", "protein:"):
        if token.startswith(prefix):
            token = token[len(prefix) :]
    return _ISOFORM_SUFFIX_RE.sub("", token)


def normalize_species_name(raw_species: str) -> str:
    """Normalize WBPS species identifiers (e.g. 'Taenia asiatica (PRJEB532)' -> 'taenia_asiatica',
    'c.intestinalis' -> 'c_intestinalis').
    """
    text = str(raw_species).strip().lower()
    # Remove parenthetical annotations like '(PRJEB532)' or '(Mexico)'
    text = re.sub(r"\([^)]*\)", "", text).strip()
    text = re.sub(r"[\s\-\.]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_")
    text = _WBPS_BIOPROJECT_SUFFIX_RE.sub("", text)
    return text.strip("_")


def classify_species_clade(
    raw_species: str,
    source_species: str = "taenia_solium",
) -> tuple[str, str]:
    """Classify a normalized ortholog species into its explicit descriptive taxonomic clade.

    Returns ``(normalized_species, clade_label)`` where ``clade_label`` is one of:
    ``Self_Species_Paralog``, ``Taenia_Genus``, ``Other_Cestoda``, ``Trematoda``,
    ``Monogenea``, ``Free_Living_Flatworm``, ``Other_Metazoa``, ``Fungi_Outgroup``,
    or ``Unclassified_Species`` (never silently falls back to ``Other_Metazoa``).
    """
    sp = normalize_species_name(raw_species)
    src = normalize_species_name(source_species)
    if not sp:
        return "", "Unclassified_Species"

    parts = sp.split("_")
    genus = parts[0]
    binomial = f"{parts[0]}_{parts[1]}" if len(parts) >= 2 else sp

    if sp == src or binomial == src:
        return binomial, "Self_Species_Paralog"
    if sp in TAENIA_GENUS_SPECIES or binomial in TAENIA_GENUS_SPECIES or genus == "taenia":
        return binomial, "Taenia_Genus"
    if sp in OTHER_CESTODA_SPECIES or binomial in OTHER_CESTODA_SPECIES or genus in OTHER_CESTODA_GENERA:
        return binomial, "Other_Cestoda"
    if sp in TREMATODA_SPECIES or binomial in TREMATODA_SPECIES or genus in TREMATODA_GENERA:
        return binomial, "Trematoda"
    if genus in MONOGENEA_GENERA:
        return binomial, "Monogenea"
    if (
        sp in FREE_LIVING_FLATWORM_SPECIES
        or binomial in FREE_LIVING_FLATWORM_SPECIES
        or genus in FREE_LIVING_FLATWORM_GENERA
    ):
        return binomial, "Free_Living_Flatworm"
    if sp in FUNGI_OUTGROUP_SPECIES or binomial in FUNGI_OUTGROUP_SPECIES or genus in FUNGI_OUTGROUP_GENERA:
        return binomial, "Fungi_Outgroup"
    if sp in OTHER_METAZOA_SPECIES or binomial in OTHER_METAZOA_SPECIES or genus in OTHER_METAZOA_GENERA:
        return binomial, "Other_Metazoa"
    return sp, "Unclassified_Species"


def assign_observed_ortholog_scope(clades_present: set[str]) -> str:
    """Assign strictly descriptive ``Observed_Ortholog_Scope`` from observed clades."""
    if "Fungi_Outgroup" in clades_present:
        return "Broad_Eukaryotic_Observed"
    if "Other_Metazoa" in clades_present:
        return "Broad_Metazoan_Or_Platyhelminth"
    if clades_present & {"Free_Living_Flatworm", "Trematoda", "Monogenea"}:
        return "Platyhelminth_Observed"
    if "Other_Cestoda" in clades_present:
        return "Cestode_Observed"
    if "Taenia_Genus" in clades_present:
        return "Taenia_Observed_Only"
    if "Unclassified_Species" in clades_present:
        return "Unclassified_Ortholog_Observed"
    return "No_WBPS_Ortholog_Recorded"


def _open_text(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _parse_float_or_nan(raw: str) -> float:
    text = raw.strip()
    if not text or text.lower() in {"na", "nan", "none", "."}:
        return float("nan")
    try:
        val = float(text)
        return val if math.isfinite(val) else float("nan")
    except ValueError:
        return float("nan")


def _is_numeric_token(raw: str) -> bool:
    return math.isfinite(_parse_float_or_nan(raw))


def _detect_ortholog_columns(header_fields: list[str]) -> dict[str, int] | None:
    """Auto-detect real 6-column WBPS18 and legacy Ensembl/Compara column indices."""
    norm = [re.sub(r"[^a-z0-9]+", "_", h.strip().lower()).strip("_") for h in header_fields]

    def find_first(candidates: Sequence[str]) -> int | None:
        for cand in candidates:
            if cand in norm:
                return norm.index(cand)
        return None

    gene_idx = find_first(
        [
            "gene_id",
            "wbps_gene_id",
            "gene_stable_id",
            "source_gene_id",
            "query_gene_id",
            "ensembl_gene_id",
        ]
    )
    species_idx = find_first(
        [
            "ortholog_species_name",
            "orthologue_species_name",
            "ortholog_species",
            "orthologue_species",
            "target_species",
            "target_species_name",
            "homolog_species",
            "homologue_species",
            "species",
            "organism",
            "target_genome",
        ]
    )
    orth_gene_idx = find_first(
        [
            "ortholog_gene_id",
            "orthologue_gene_id",
            "target_gene_id",
            "homolog_gene_id",
            "homologue_gene_id",
            "ortholog_gene_stable_id",
            "orthologue_gene_stable_id",
            "ortholog_id",
            "target_id",
        ]
    )
    type_idx = find_first(
        [
            "orthology_type",
            "homology_type",
            "type",
            "ortholog_type",
            "relationship",
        ]
    )
    target_id_idx = find_first(
        [
            "target_identity",
            "target_perc_id",
            "perc_id",
            "percent_id",
            "id_target_gene_identical_to_query_gene",
            "perc_identity",
            "identity",
        ]
    )
    query_id_idx = find_first(
        [
            "query_identity",
            "perc_id_r1",
            "query_perc_id",
            "perc_id_query",
            "id_query_gene_identical_to_target_gene",
        ]
    )
    desc_idx = find_first(
        [
            "ortholog_description",
            "orthologue_description",
            "target_description",
            "description",
        ]
    )

    if gene_idx is None or species_idx is None:
        return None

    mapping: dict[str, int] = {"gene_id": gene_idx, "ortholog_species": species_idx}
    if orth_gene_idx is not None:
        mapping["ortholog_gene_id"] = orth_gene_idx
    if type_idx is not None:
        mapping["orthology_type"] = type_idx
    if target_id_idx is not None:
        mapping["target_identity"] = target_id_idx
    if query_id_idx is not None:
        mapping["query_identity"] = query_id_idx
    if desc_idx is not None:
        mapping["ortholog_description"] = desc_idx
    return mapping


def _inspect_ortholog_schema(orthologs_path: Path) -> tuple[dict[str, int], bool, str]:
    """Inspect header/first data row and return ``(col_map, has_header, delimiter)``."""
    with _open_text(orthologs_path) as fh:
        first_line = ""
        for line in fh:
            stripped = line.strip()
            if stripped and not stripped.startswith("#"):
                first_line = line
                break
        if not first_line:
            return {}, True, "\t"

        delimiter = "\t" if "\t" in first_line else ","
        first_fields = next(csv.reader([first_line], delimiter=delimiter))
        col_map = _detect_ortholog_columns(first_fields)
        if col_map is not None:
            return col_map, True, delimiter

        if len(first_fields) < 3:
            raise ValueError(
                f"Could not detect header columns in {orthologs_path} and row has < 3 fields: {first_fields}"
            )

        # Headerless fallback: distinguish real 6-column WBPS18 layout
        # (gene_id, ortholog_species_name, ortholog_gene_id, target_identity, query_identity, description)
        # from legacy Ensembl layout (gene_id, species, orth_gene, orthology_type, perc_id, perc_id_r1).
        col_map = {
            "gene_id": 0,
            "ortholog_species": 1,
            "ortholog_gene_id": 2,
        }
        if len(first_fields) >= 5 and _is_numeric_token(first_fields[3]) and _is_numeric_token(first_fields[4]):
            col_map["target_identity"] = 3
            col_map["query_identity"] = 4
            if len(first_fields) >= 6:
                col_map["ortholog_description"] = 5
        else:
            if len(first_fields) >= 4:
                col_map["orthology_type"] = 3
            if len(first_fields) >= 5:
                col_map["target_identity"] = 4
            if len(first_fields) >= 6:
                col_map["query_identity"] = 5
        return col_map, False, delimiter


def stream_wbps_orthologs(
    orthologs_path: Path,
) -> Iterator[dict[str, Any]]:
    """Stream normalized ortholog records from WBPS ``orthologs.tsv`` or ``.tsv.gz``."""
    col_map, has_header, delimiter = _inspect_ortholog_schema(orthologs_path)
    if not col_map:
        return

    with _open_text(orthologs_path) as fh:
        # Advance to first non-comment, non-empty line
        first_line = ""
        for line in fh:
            stripped = line.strip()
            if stripped and not stripped.startswith("#"):
                first_line = line
                break
        if not first_line:
            return

        pending_rows: list[list[str]] = []
        if not has_header:
            pending_rows.append(next(csv.reader([first_line], delimiter=delimiter)))

        def _parse_row(fields: list[str]) -> dict[str, Any] | None:
            max_req = max(col_map["gene_id"], col_map["ortholog_species"])
            if len(fields) <= max_req:
                return None
            gene_raw = fields[col_map["gene_id"]].strip()
            sp_raw = fields[col_map["ortholog_species"]].strip()
            if not gene_raw or not sp_raw:
                return None

            orth_gene = (
                fields[col_map["ortholog_gene_id"]].strip()
                if "ortholog_gene_id" in col_map and col_map["ortholog_gene_id"] < len(fields)
                else ""
            )
            orth_type = (
                fields[col_map["orthology_type"]].strip().lower()
                if "orthology_type" in col_map and col_map["orthology_type"] < len(fields)
                else ""
            )
            orth_desc = (
                fields[col_map["ortholog_description"]].strip()
                if "ortholog_description" in col_map and col_map["ortholog_description"] < len(fields)
                else ""
            )

            target_id = (
                _parse_float_or_nan(fields[col_map["target_identity"]])
                if "target_identity" in col_map and col_map["target_identity"] < len(fields)
                else float("nan")
            )
            query_id = (
                _parse_float_or_nan(fields[col_map["query_identity"]])
                if "query_identity" in col_map and col_map["query_identity"] < len(fields)
                else float("nan")
            )
            perc_vals = [v for v in (target_id, query_id) if math.isfinite(v)]

            return {
                "gene_id": normalize_gene_id(gene_raw),
                "ortholog_species_raw": sp_raw,
                "ortholog_gene_id": orth_gene,
                "orthology_type": orth_type,
                "ortholog_description": orth_desc,
                "target_identity": target_id,
                "query_identity": query_id,
                "perc_id": max(perc_vals) if perc_vals else float("nan"),
            }

        for fields in pending_rows:
            rec = _parse_row(fields)
            if rec is not None:
                yield rec

        reader = csv.reader(fh, delimiter=delimiter)
        for fields in reader:
            if not fields or (len(fields) == 1 and not fields[0].strip()):
                continue
            if fields[0].startswith("#"):
                continue
            rec = _parse_row(fields)
            if rec is not None:
                yield rec


def load_target_genes(
    gene_catalog_path: Path | None,
    gene_ids_path: Path | None,
) -> tuple[pd.DataFrame | None, set[str] | None, str | None]:
    """Load target gene catalog CSV/TSV or plain gene ID list."""
    if gene_catalog_path is not None:
        sep = "\t" if gene_catalog_path.suffix.lower() in {".tsv", ".txt"} else ","
        df = pd.read_csv(gene_catalog_path, sep=sep, dtype=str)
        id_col = None
        for cand in ("Gene_ID", "WBPS_Gene_ID", "Protein_ID", "Transcript_ID", "gene_id", "protein_id"):
            if cand in df.columns:
                id_col = cand
                break
        if id_col is None:
            id_col = df.columns[0]
        df = df.copy()
        df["Gene_ID"] = df[id_col].astype(str).map(normalize_gene_id)
        if df["Gene_ID"].duplicated().any():
            agg_cols = {
                c: (
                    lambda s: ";".join(
                        dict.fromkeys(v.strip() for v in s.dropna().astype(str) if v.strip())
                    )
                )
                for c in df.columns
                if c != "Gene_ID"
            }
            df = df.groupby("Gene_ID", as_index=False).agg(agg_cols)
        return df, set(df["Gene_ID"].astype(str)), id_col

    if gene_ids_path is not None:
        genes: list[str] = []
        with gene_ids_path.open("r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                if s.startswith(">"):
                    s = s[1:].strip()
                tok = re.split(r"[\t,\s]+", s)[0]
                if tok.lower() in {"gene_id", "protein_id", "transcript_id"}:
                    continue
                genes.append(normalize_gene_id(tok))
        unique_genes = list(dict.fromkeys(genes))
        df = pd.DataFrame({"Gene_ID": unique_genes})
        return df, set(unique_genes), "Gene_ID"

    return None, None, None


def annotate_orthology(
    orthologs_path: Path,
    output_dir: Path,
    gene_catalog_path: Path | None = None,
    gene_ids_path: Path | None = None,
    min_perc_id: float = 0.0,
    source_species: str = "taenia_solium",
) -> dict[str, Any]:
    """Stream WBPS orthologs, annotate catalog genes, and summarize by Evidence_Tier."""
    catalog_df, target_gene_set, catalog_id_col = load_target_genes(
        gene_catalog_path=gene_catalog_path,
        gene_ids_path=gene_ids_path,
    )
    detected_col_map, _, _ = _inspect_ortholog_schema(orthologs_path)
    orthology_type_available = "orthology_type" in detected_col_map

    stats: dict[str, dict[str, Any]] = defaultdict(
        lambda: {
            "total_rows": 0,
            "all_species": set(),
            "clades": set(),
            "clade_species": defaultdict(set),
            "one2one": 0,
            "one2many": 0,
            "many2many": 0,
            "perc_ids": [],
            "target_ids": [],
            "query_ids": [],
            "self_paralog_rows": 0,
        }
    )

    total_streamed_rows = 0
    retained_rows = 0
    observed_other_metazoa_species: set[str] = set()
    observed_fungi_species: set[str] = set()
    unclassified_species_counts: Counter[str] = Counter()

    for rec in stream_wbps_orthologs(orthologs_path):
        total_streamed_rows += 1
        gid = rec["gene_id"]
        if target_gene_set is not None and gid not in target_gene_set:
            continue

        perc_id = rec["perc_id"]
        if min_perc_id > 0.0 and (math.isnan(perc_id) or perc_id < min_perc_id):
            continue

        norm_sp, clade = classify_species_clade(
            rec["ortholog_species_raw"],
            source_species=source_species,
        )
        entry = stats[gid]
        if clade == "Self_Species_Paralog":
            entry["self_paralog_rows"] += 1
            continue

        retained_rows += 1
        entry["total_rows"] += 1
        if norm_sp:
            entry["all_species"].add(norm_sp)
            entry["clade_species"][clade].add(norm_sp)
            if clade == "Other_Metazoa":
                observed_other_metazoa_species.add(norm_sp)
            elif clade == "Fungi_Outgroup":
                observed_fungi_species.add(norm_sp)
            elif clade == "Unclassified_Species":
                unclassified_species_counts[norm_sp] += 1
        elif clade == "Unclassified_Species":
            unclassified_species_counts[rec["ortholog_species_raw"]] += 1

        entry["clades"].add(clade)

        if orthology_type_available:
            otype = rec["orthology_type"]
            if "one2one" in otype or "1:1" in otype:
                entry["one2one"] += 1
            elif "one2many" in otype or "1:many" in otype:
                entry["one2many"] += 1
            elif "many2many" in otype or "many:many" in otype:
                entry["many2many"] += 1

        if math.isfinite(perc_id):
            entry["perc_ids"].append(perc_id)
        if math.isfinite(rec["target_identity"]):
            entry["target_ids"].append(rec["target_identity"])
        if math.isfinite(rec["query_identity"]):
            entry["query_ids"].append(rec["query_identity"])

    if unclassified_species_counts:
        top_preview = ", ".join(
            f"{sp} ({cnt})" for sp, cnt in unclassified_species_counts.most_common(10)
        )
        warnings.warn(
            f"{len(unclassified_species_counts)} unrecognized ortholog species "
            f"({sum(unclassified_species_counts.values())} rows) were classified as "
            f"'Unclassified_Species' rather than 'Other_Metazoa': {top_preview}",
            UserWarning,
            stacklevel=2,
        )

    if catalog_df is None:
        all_genes = sorted(stats.keys())
        base_df = pd.DataFrame({"Gene_ID": all_genes})
    else:
        base_df = catalog_df.copy()

    rows: list[dict[str, Any]] = []
    for gid in base_df["Gene_ID"].astype(str):
        entry = stats.get(gid)
        if entry is None or entry["total_rows"] == 0:
            rows.append(
                {
                    "Gene_ID": gid,
                    "Observed_Ortholog_Scope": "No_WBPS_Ortholog_Recorded",
                    "Total_WBPS_Ortholog_Rows": 0,
                    "Unique_Ortholog_Species": 0,
                    "Has_Taenia_Genus_Ortholog": False,
                    "N_Taenia_Genus_Species": 0,
                    "Taenia_Genus_Species": "",
                    "Has_Other_Cestoda_Ortholog": False,
                    "N_Other_Cestoda_Species": 0,
                    "Other_Cestoda_Species": "",
                    "Has_Trematoda_Ortholog": False,
                    "N_Trematoda_Species": 0,
                    "Trematoda_Species": "",
                    "Has_Free_Living_Flatworm_Ortholog": False,
                    "N_Free_Living_Flatworm_Species": 0,
                    "Has_Other_Metazoa_Ortholog": False,
                    "N_Other_Metazoa_Species": 0,
                    "Has_Fungi_Outgroup_Ortholog": False,
                    "N_Fungi_Outgroup_Species": 0,
                    "Fungi_Outgroup_Species": "",
                    "Has_Unclassified_Species_Ortholog": False,
                    "N_Unclassified_Species": 0,
                    "Unclassified_Species": "",
                    "One2One_Count": 0 if orthology_type_available else float("nan"),
                    "One2Many_Count": 0 if orthology_type_available else float("nan"),
                    "Many2Many_Count": 0 if orthology_type_available else float("nan"),
                    "Max_Target_Identity": float("nan"),
                    "Max_Query_Identity": float("nan"),
                    "Mean_Target_Identity": float("nan"),
                    "Mean_Query_Identity": float("nan"),
                    "Max_Percent_Identity": float("nan"),
                    "Median_Percent_Identity": float("nan"),
                    "Orthology_Interpretation_Note": ORTHOLOGY_INTERPRETATION_DISCLAIMER,
                }
            )
            continue

        clades = entry["clades"]
        c_sp = entry["clade_species"]
        scope = assign_observed_ortholog_scope(clades)
        pids = entry["perc_ids"]
        tids = entry["target_ids"]
        qids = entry["query_ids"]
        rows.append(
            {
                "Gene_ID": gid,
                "Observed_Ortholog_Scope": scope,
                "Total_WBPS_Ortholog_Rows": int(entry["total_rows"]),
                "Unique_Ortholog_Species": len(entry["all_species"]),
                "Has_Taenia_Genus_Ortholog": "Taenia_Genus" in clades,
                "N_Taenia_Genus_Species": len(c_sp["Taenia_Genus"]),
                "Taenia_Genus_Species": ";".join(sorted(c_sp["Taenia_Genus"])),
                "Has_Other_Cestoda_Ortholog": "Other_Cestoda" in clades,
                "N_Other_Cestoda_Species": len(c_sp["Other_Cestoda"]),
                "Other_Cestoda_Species": ";".join(sorted(c_sp["Other_Cestoda"])),
                "Has_Trematoda_Ortholog": "Trematoda" in clades,
                "N_Trematoda_Species": len(c_sp["Trematoda"]),
                "Trematoda_Species": ";".join(sorted(c_sp["Trematoda"])),
                "Has_Free_Living_Flatworm_Ortholog": "Free_Living_Flatworm" in clades,
                "N_Free_Living_Flatworm_Species": len(c_sp["Free_Living_Flatworm"]),
                "Has_Other_Metazoa_Ortholog": "Other_Metazoa" in clades,
                "N_Other_Metazoa_Species": len(c_sp["Other_Metazoa"]),
                "Has_Fungi_Outgroup_Ortholog": "Fungi_Outgroup" in clades,
                "N_Fungi_Outgroup_Species": len(c_sp["Fungi_Outgroup"]),
                "Fungi_Outgroup_Species": ";".join(sorted(c_sp["Fungi_Outgroup"])),
                "Has_Unclassified_Species_Ortholog": "Unclassified_Species" in clades,
                "N_Unclassified_Species": len(c_sp["Unclassified_Species"]),
                "Unclassified_Species": ";".join(sorted(c_sp["Unclassified_Species"])),
                "One2One_Count": int(entry["one2one"]) if orthology_type_available else float("nan"),
                "One2Many_Count": int(entry["one2many"]) if orthology_type_available else float("nan"),
                "Many2Many_Count": int(entry["many2many"]) if orthology_type_available else float("nan"),
                "Max_Target_Identity": max(tids) if tids else float("nan"),
                "Max_Query_Identity": max(qids) if qids else float("nan"),
                "Mean_Target_Identity": statistics.fmean(tids) if tids else float("nan"),
                "Mean_Query_Identity": statistics.fmean(qids) if qids else float("nan"),
                "Max_Percent_Identity": max(pids) if pids else float("nan"),
                "Median_Percent_Identity": statistics.median(pids) if pids else float("nan"),
                "Orthology_Interpretation_Note": ORTHOLOGY_INTERPRETATION_DISCLAIMER,
            }
        )

    ortho_df = pd.DataFrame(rows)
    if catalog_df is not None:
        # Preserve all catalog columns alongside orthology annotations
        merged_df = base_df.merge(ortho_df, on="Gene_ID", how="left")
    else:
        merged_df = ortho_df

    output_dir.mkdir(parents=True, exist_ok=True)
    context_path = output_dir / "adhesome_orthology_context.csv"
    merged_df.to_csv(context_path, index=False)

    # Tier summary cross-tabulation
    tier_col = "Evidence_Tier" if "Evidence_Tier" in merged_df.columns else None
    summary_work = merged_df.copy()
    if tier_col is None:
        summary_work["Evidence_Tier"] = "All_Genes"
        tier_col = "Evidence_Tier"
    else:
        summary_work[tier_col] = (
            summary_work[tier_col].fillna("Unassigned").replace("", "Unassigned")
        )

    tier_rows: list[dict[str, Any]] = []
    tiers = sorted(summary_work[tier_col].unique().tolist())
    for tier_name in tiers:
        sub = summary_work[summary_work[tier_col] == tier_name]
        n_total = len(sub)
        row: dict[str, Any] = {"Evidence_Tier": tier_name, "Total_Genes": n_total}
        for scope in OBSERVED_SCOPE_ORDER:
            cnt = int((sub["Observed_Ortholog_Scope"] == scope).sum())
            row[f"N_{scope}"] = cnt
            row[f"Pct_{scope}"] = round(100.0 * cnt / n_total, 2) if n_total > 0 else 0.0
        row["Interpretation_Disclaimer"] = ORTHOLOGY_INTERPRETATION_DISCLAIMER
        tier_rows.append(row)

    # Append Overall Total row
    n_all = len(summary_work)
    overall_row: dict[str, Any] = {"Evidence_Tier": "Total", "Total_Genes": n_all}
    for scope in OBSERVED_SCOPE_ORDER:
        cnt = int((summary_work["Observed_Ortholog_Scope"] == scope).sum())
        overall_row[f"N_{scope}"] = cnt
        overall_row[f"Pct_{scope}"] = round(100.0 * cnt / n_all, 2) if n_all > 0 else 0.0
    overall_row["Interpretation_Disclaimer"] = ORTHOLOGY_INTERPRETATION_DISCLAIMER
    tier_rows.append(overall_row)

    summary_df = pd.DataFrame(tier_rows)
    summary_path = output_dir / "orthology_summary_by_tier.csv"
    summary_df.to_csv(summary_path, index=False)

    manifest = {
        "phase": "B5_descriptive_cestode_orthology_context",
        "inputs": {
            "orthologs_path": str(orthologs_path),
            "gene_catalog_path": str(gene_catalog_path) if gene_catalog_path else None,
            "gene_catalog_id_column": catalog_id_col,
            "gene_ids_path": str(gene_ids_path) if gene_ids_path else None,
            "min_perc_id": min_perc_id,
            "source_species": source_species,
        },
        "schema": {
            "detected_columns": sorted(detected_col_map.keys()),
            "orthology_type_available": bool(orthology_type_available),
        },
        "orthology_type_available": bool(orthology_type_available),
        "counts": {
            "total_ortholog_rows_streamed": total_streamed_rows,
            "retained_cross_species_ortholog_rows": retained_rows,
            "total_genes_annotated": int(len(merged_df)),
            "genes_with_any_wbps_ortholog": int(
                (merged_df["Observed_Ortholog_Scope"] != "No_WBPS_Ortholog_Recorded").sum()
            ),
            "scope_counts": {
                scope: int((merged_df["Observed_Ortholog_Scope"] == scope).sum())
                for scope in OBSERVED_SCOPE_ORDER
            },
        },
        "other_metazoa_species_observed": sorted(observed_other_metazoa_species),
        "fungi_outgroup_species_observed": sorted(observed_fungi_species),
        "unclassified_species_counts": dict(
            sorted(unclassified_species_counts.items(), key=lambda kv: (-kv[1], kv[0]))
        ),
        "outputs": {
            "orthology_context": "adhesome_orthology_context.csv",
            "summary_by_tier": "orthology_summary_by_tier.csv",
        },
        "methodological_disclaimer": ORTHOLOGY_INTERPRETATION_DISCLAIMER,
    }
    (output_dir / "orthology_analysis_manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return manifest


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Phase B5: Stream WormBase ParaSite orthologs.tsv(.gz) and annotate "
            "Taenia solium adhesome genes with strictly descriptive comparative "
            "orthology clade presence and Observed_Ortholog_Scope."
        )
    )
    parser.add_argument(
        "--orthologs",
        type=Path,
        required=True,
        help="Path to WormBase ParaSite WBPS18.orthologs.tsv or WBPS18.orthologs.tsv.gz.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Directory for adhesome_orthology_context.csv, orthology_summary_by_tier.csv, and manifest JSON.",
    )
    group = parser.add_mutually_exclusive_group(required=False)
    group.add_argument(
        "--gene-catalog",
        type=Path,
        default=None,
        help=(
            "Optional adhesome gene catalog CSV/TSV (e.g. from analysis/deconvolve_adhesome.py) "
            "containing Gene_ID/Protein_ID and Evidence_Tier."
        ),
    )
    group.add_argument(
        "--gene-ids",
        type=Path,
        default=None,
        help="Optional newline-delimited list (or FASTA headers) of target T. solium Gene_IDs.",
    )
    parser.add_argument(
        "--min-perc-id",
        type=float,
        default=0.0,
        help="Optional minimum percent sequence identity (%%) filter on ortholog rows (default: 0.0%%).",
    )
    parser.add_argument(
        "--source-species",
        type=str,
        default="taenia_solium",
        help="Source species name to exclude self-species paralogs (default: taenia_solium).",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    summary = annotate_orthology(
        orthologs_path=args.orthologs,
        output_dir=args.output_dir,
        gene_catalog_path=args.gene_catalog,
        gene_ids_path=args.gene_ids,
        min_perc_id=args.min_perc_id,
        source_species=args.source_species,
    )
    print(
        f"[annotate_orthology] Streamed {summary['counts']['total_ortholog_rows_streamed']} rows; "
        f"annotated {summary['counts']['total_genes_annotated']} genes "
        f"({summary['counts']['genes_with_any_wbps_ortholog']} with recorded WBPS orthologs) -> {args.output_dir}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
