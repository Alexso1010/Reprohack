#!/usr/bin/env python3
"""Télécharge une image Damona depuis Zenodo (par numéro d'enregistrement).

Les images Damona sont hébergées sur Zenodo ; le DOI 10.5281/zenodo.<ID>
donne l'ID de l'enregistrement. Le script interroge l'API Zenodo pour trouver
le fichier image (.img / .sif), le télécharge, vérifie son md5 puis le place à
l'emplacement demandé. Il ne fait rien si le fichier existe déjà.

Usage : python3 containers/fetch_damona.py <ZENODO_ID> <destination.sif>
Exemple : python3 containers/fetch_damona.py 22144681 containers/salmon_1.2.0.sif
"""
import hashlib
import json
import os
import shutil
import sys
import urllib.request


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    record_id, dest = sys.argv[1], sys.argv[2]

    if os.path.exists(dest):
        print(f"[fetch_damona] {dest} existe déjà : rien à faire")
        return

    api = f"https://zenodo.org/api/records/{record_id}"
    with urllib.request.urlopen(api, timeout=60) as resp:
        meta = json.load(resp)

    files = meta.get("files", [])
    candidates = [f for f in files if f.get("key", "").endswith((".img", ".sif"))]
    if not candidates:
        sys.exit(f"Aucun fichier .img/.sif dans l'enregistrement Zenodo {record_id}: "
                 f"{[f.get('key') for f in files]}")
    f = candidates[0]
    url = f.get("links", {}).get("self") or \
        f"https://zenodo.org/records/{record_id}/files/{f['key']}?download=1"
    expected = f.get("checksum", "")  # "md5:xxxxxxxx"

    os.makedirs(os.path.dirname(dest) or ".", exist_ok=True)
    tmp = dest + ".part"
    print(f"[fetch_damona] téléchargement de {f['key']} (Zenodo {record_id})")
    md5 = hashlib.md5()
    with urllib.request.urlopen(url, timeout=120) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            md5.update(chunk)
            out.write(chunk)

    if expected.startswith("md5:") and md5.hexdigest() != expected[4:]:
        os.remove(tmp)
        sys.exit(f"md5 incorrect pour {f['key']} : fichier supprimé, relancez")
    shutil.move(tmp, dest)
    os.chmod(dest, 0o755)
    print(f"[fetch_damona] {dest} prêt")


if __name__ == "__main__":
    main()
