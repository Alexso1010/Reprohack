#!/usr/bin/env python3
"""Génère config/samples.tsv à partir des métadonnées ENA du BioProject.

Pourquoi ENA et pas le "Run Selector" NCBI ? ENA expose les mêmes runs SRA via
une API TSV simple (stdlib uniquement, pas de dépendance).

Le papier ne donne PAS directement le lien run -> condition. On tente de le
déduire des noms d'échantillons (le papier utilise les codes T111..T113,
C111..C113, T331..T333, C331..C333 dans sa Table 1 :
  T = infecté, C = contrôle, 11 / 33 = jours post-infection).
Si les métadonnées SRA ne contiennent pas ces codes, les colonnes condition /
timepoint restent vides (NA) : il faut alors les remplir A LA MAIN à partir du
Run Selector NCBI, et le documenter dans le rapport.

Usage :
    python3 workflow/scripts/make_samples.py [--out config/samples.tsv]
"""
import argparse
import csv
import io
import re
import sys
import urllib.parse
import urllib.request

FIELDS = [
    "run_accession",
    "sample_accession",
    "sample_alias",
    "sample_title",
    "experiment_title",
    "library_layout",
    "read_count",
]

# Codes de la Table 1 du papier : T/C + jours (11|33) + n° de réplicat (1-3)
CODE_RE = re.compile(r"(?<![A-Za-z0-9])([TC])(11|33)([123])(?![A-Za-z0-9])")


def fetch(accession):
    params = urllib.parse.urlencode(
        {
            "accession": accession,
            "result": "read_run",
            "fields": ",".join(FIELDS),
            "format": "tsv",
        }
    )
    url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?{params}"
    with urllib.request.urlopen(url, timeout=60) as resp:
        return resp.read().decode()


# Nombre de reads bruts par échantillon (Table 1 du papier, colonne "Raw reads").
# Méthode de secours : si ni les codes ni les noms WT/In ne sont dans les
# métadonnées, on apparie le read_count SRA à ces valeurs (appariement exact,
# unique). A VÉRIFIER : c'est une déduction, pas une information du papier.
TABLE1_RAW_READS = {
    "T111": 68999052, "T112": 70544072, "T113": 69212352,
    "C111": 79063632, "C112": 71692682, "C113": 70064012,
    "T331": 68042008, "T332": 71371072, "T333": 67503956,
    "C331": 61545672, "C332": 84972124, "C333": 70485006,
}

# Variante des noms : "In" (infecté) / "WT" (contrôle) + 11 ou 33 (jours)
ALIAS_RE = re.compile(r"\b(acutely|chronically)\s+(uninfected|infected)\b", re.IGNORECASE)
GROUP_RE = re.compile(r"(?<![A-Za-z])(WT|In|IN)[_\- ]?[dD]?(11|33)(?![0-9])")


def guess(row):
    """Renvoie (condition, timepoint, code, méthode) ; "NA" si indéterminé.

    Méthodes, par ordre de confiance :
      1. code de la Table 1 (T111, C113...) dans les noms d'échantillon
      2. motif WT/In + jour (WT_11, In33...) dans les noms
      3. appariement du nombre de reads avec la colonne "Raw reads" de la Table 1
    """
    text = " ".join(
        row.get(k, "") for k in ("sample_alias", "sample_title", "experiment_title")
    )
    # Alias SRA du type "acutely uninfected group 2" / "chronically infected group 1"
    # (acutely = 11 jours post-infection, chronically = 33 jours ; cf. papier)
    m = ALIAS_RE.search(text)
    if m:
        cond = "control" if m.group(2).lower() == "uninfected" else "infected"
        tp = "d11" if m.group(1).lower() == "acutely" else "d33"
        return cond, tp, "NA", "alias_sra"

    m = CODE_RE.search(text)
    if m:
        cond = "infected" if m.group(1) == "T" else "control"
        return cond, "d" + m.group(2), m.group(0), "code_table1"

    m = GROUP_RE.search(text)
    if m:
        cond = "control" if m.group(1) == "WT" else "infected"
        return cond, "d" + m.group(2), "NA", "nom_WT_In"

    try:
        n = int(row.get("read_count", ""))
    except ValueError:
        n = None
    if n is not None:
        hits = [c for c, v in TABLE1_RAW_READS.items() if v == n]
        if len(hits) == 1:
            code = hits[0]
            cond = "infected" if code[0] == "T" else "control"
            return cond, "d" + code[1:3], code, "read_count"
    return "NA", "NA", "NA", "indetermine"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bioproject", default="PRJNA483261")
    ap.add_argument("--out", default="config/samples.tsv")
    args = ap.parse_args()

    try:
        raw = fetch(args.bioproject)
    except Exception as exc:  # réseau, API indisponible...
        sys.exit(
            f"Impossible d'interroger ENA ({exc}).\n"
            "Créez config/samples.tsv à la main (voir README) avec les colonnes :\n"
            "run, sample_alias, layout, condition, timepoint"
        )

    reader = csv.DictReader(io.StringIO(raw), delimiter="\t")
    rows = list(reader)
    if not rows:
        sys.exit(f"Aucun run trouvé pour {args.bioproject}")

    out_rows, n_unknown = [], 0
    for r in rows:
        cond, tp, code, method = guess(r)
        layout = "PE" if r.get("library_layout", "").upper() == "PAIRED" else "SE"
        if cond == "NA":
            n_unknown += 1
        out_rows.append(
            {
                "run": r["run_accession"],
                "sample_alias": r.get("sample_alias", ""),
                "paper_code": code,
                "inferred_by": method,
                "layout": layout,
                "condition": cond,
                "timepoint": tp,
                "read_count": r.get("read_count", ""),
                "sample_title": r.get("sample_title", ""),
            }
        )
    out_rows.sort(key=lambda d: (d["timepoint"], d["condition"], d["run"]))

    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    print(f"{len(out_rows)} runs écrits dans {args.out}")
    if len(out_rows) != 12:
        print(f"ATTENTION : 12 runs attendus (papier), {len(out_rows)} trouvés.")
    if n_unknown:
        print(
            f"ATTENTION : {n_unknown} run(s) sans condition/timepoint déduits.\n"
            "Ouvrez le fichier et complétez condition (control|infected) et\n"
            "timepoint (d11|d33) à la main, en vous appuyant sur le Run Selector NCBI\n"
            "et la Table 1 du papier. Notez la méthode dans le rapport."
        )
        sys.exit(2)
    print("Vérifiez quand même le tableau (3 runs par groupe, 4 groupes).")


if __name__ == "__main__":
    main()