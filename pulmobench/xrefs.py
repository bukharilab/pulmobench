"""
Identifier cross-reference index for PulmoBench harmonization.

v2 matched entities across graphs on normalized label, which resolves a
concept named identically in two graphs and fails where naming differs without
the concept differing. This module replaces that with identifier
cross-references and ontology synonyms, and records which route produced each
mapping so that label matching is used only as a last resort and is visible
when it is.

The cross-reference source is the Open Targets 26.06 release metadata, which
publishes dbXRefs, synonym sets, ontology ancestors and therapeutic areas for
every disease, DrugBank cross-references for drugs, and approved symbols with
synonyms for targets. Using one release as the reference vocabulary is a
choice with consequences: concepts absent from it cannot be bridged, and that
is reported rather than hidden.

Mapping routes, in the order they are attempted:
    exact_id    the graph's own identifier is the canonical identifier
    xref        a published cross-reference links the two identifier systems
    synonym     an exact ontology synonym matches the graph's label
    label       normalized label match (the v2 method; last resort)
    unmapped    none of the above
"""
import glob
import os
import re

import pyarrow.parquet as pq

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MEASUREMENT = "EFO_0001444"


def norm(s):
    s = (s or "").lower().strip().strip('"')
    s = re.sub(r"[‐-―]", "-", s)
    s = re.sub(r"[^a-z0-9 +\-/]", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def _mondo_id(num):
    """PrimeKG stores MONDO identifiers as bare integers."""
    return f"MONDO_{int(num):07d}"


class DiseaseIndex:
    """Canonical disease vocabulary with cross-references and a measurement
    classifier that can be applied to any graph, not just PulmoKG."""

    def __init__(self):
        rows = pq.read_table(
            sorted(glob.glob(f"{BASE}/Data_26.06/disease/*.parquet")),
            columns=["id", "name", "dbXRefs", "exactSynonyms",
                     "relatedSynonyms", "therapeuticAreas", "ancestors"],
        ).to_pylist()
        self.by_id = {}
        self.by_doid = {}
        self.by_orpha = {}
        self.by_label = {}
        self.by_synonym = {}
        for r in rows:
            xr = r["dbXRefs"] or []
            rec = {
                "id": r["id"], "name": r["name"], "xrefs": set(xr),
                "syns": {norm(s) for s in (r["exactSynonyms"] or [])},
                "measurement": (MEASUREMENT in set(r["therapeuticAreas"] or [])
                                or MEASUREMENT in set(r["ancestors"] or [])),
            }
            self.by_id[r["id"]] = rec
            self.by_label.setdefault(norm(r["name"]), []).append(rec)
            for s in rec["syns"]:
                self.by_synonym.setdefault(s, []).append(rec)
            for x in xr:
                if x.startswith("DOID:"):
                    self.by_doid.setdefault(x, []).append(rec)
                elif x.startswith("Orphanet:"):
                    self.by_orpha.setdefault(x, []).append(rec)

    def resolve(self, mondo=None, efo=None, doid=None, orphanet=None,
                label=None):
        """Return the canonical record and the route that found it."""
        for ident in (mondo, efo):
            if ident and ident in self.by_id:
                return self.by_id[ident], "exact_id"
        if doid and doid in self.by_doid:
            return self.by_doid[doid][0], "xref"
        if orphanet and orphanet in self.by_orpha:
            return self.by_orpha[orphanet][0], "xref"
        if label:
            n = norm(label)
            if n in self.by_label:
                return self.by_label[n][0], "label"
            if n in self.by_synonym:
                return self.by_synonym[n][0], "synonym"
        return None, "unmapped"

    def is_measurement(self, ot_id):
        r = self.by_id.get(ot_id)
        return None if r is None else r["measurement"]

    def classify_mondo(self, mondo_number):
        """Measurement test for a PrimeKG disease node."""
        return self.is_measurement(_mondo_id(mondo_number))

    def classify_doid(self, doid):
        """Measurement test for a Hetionet disease node."""
        recs = self.by_doid.get(doid)
        return None if not recs else recs[0]["measurement"]


class DrugIndex:
    """ChEMBL vocabulary with DrugBank cross-references and synonyms."""

    def __init__(self):
        rows = pq.read_table(
            sorted(glob.glob(f"{BASE}/Data_26.06/drug_molecule/*.parquet")),
            columns=["id", "name", "synonyms", "tradeNames", "crossReferences"],
        ).to_pylist()
        self.by_chembl = {}
        self.by_label = {}
        self.by_synonym = {}
        self.by_drugbank = {}
        for r in rows:
            db = set()
            for x in (r["crossReferences"] or []):
                if str(x.get("source", "")).lower() == "drugbank":
                    db |= set(x.get("ids") or [])
            syn = set()
            for s_ in (list(r["synonyms"] or []) + list(r["tradeNames"] or [])):
                lab = s_.get("label") if isinstance(s_, dict) else s_
                if lab:
                    syn.add(norm(lab))
            rec = {"id": r["id"], "name": r["name"], "drugbank": db,
                   "syns": syn}
            self.by_chembl[r["id"]] = rec
            if r["name"]:
                self.by_label.setdefault(norm(r["name"]), []).append(rec)
            for s in rec["syns"]:
                self.by_synonym.setdefault(s, []).append(rec)
            for d in db:
                self.by_drugbank.setdefault(d, []).append(rec)

    def resolve(self, label):
        n = norm(label)
        if n in self.by_label:
            return self.by_label[n][0], "label"
        if n in self.by_synonym:
            return self.by_synonym[n][0], "synonym"
        return None, "unmapped"


class GeneIndex:
    """Ensembl vocabulary with approved symbols and symbol synonyms."""

    def __init__(self):
        rows = pq.read_table(
            sorted(glob.glob(f"{BASE}/Data_26.06/target/*.parquet")),
            columns=["id", "approvedSymbol", "symbolSynonyms", "dbXrefs"],
        ).to_pylist()
        self.by_ensembl = {}
        self.by_symbol = {}
        self.by_synonym = {}
        for r in rows:
            syn = set()
            for s in (r["symbolSynonyms"] or []):
                lab = s.get("label") if isinstance(s, dict) else s
                if lab:
                    syn.add(norm(lab))
            rec = {"id": r["id"], "symbol": r["approvedSymbol"], "syns": syn}
            self.by_ensembl[r["id"]] = rec
            if r["approvedSymbol"]:
                self.by_symbol.setdefault(norm(r["approvedSymbol"]), []).append(rec)
            for s in syn:
                self.by_synonym.setdefault(s, []).append(rec)

    def resolve(self, symbol):
        n = norm(symbol)
        if n in self.by_symbol:
            return self.by_symbol[n][0], "exact_id"
        if n in self.by_synonym:
            return self.by_synonym[n][0], "synonym"
        return None, "unmapped"
