#!/usr/bin/env python3
"""
Extract Panaroo gene_presence_absence CSVs to scoary_analysis/inputs and build binary Scoary
traits tables for:
  - H. influenzae: Hflu_ingroup (n=3,962), Hflu_outgroup_1 (n=253), Hflu_outgroup_2 (n=4)
  - H. influenzae within Division I: Hflu_DivI_encapsulated (n=228 vs. 3,734 rest of Division I)
  - M. catarrhalis: Mcat_seroresistant (n=2,091), Mcat_serosensitive (n=361), Mcat_outgroup (n=10)
"""
import csv
import re
import tarfile
from pathlib import Path

ws = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis")
scratch_in = ws / "scoary_analysis" / "inputs"
scratch_in.mkdir(parents=True, exist_ok=True)

out_dir = ws / "scoary_analysis"
(out_dir / "Hflu").mkdir(parents=True, exist_ok=True)
(out_dir / "Mcat").mkdir(parents=True, exist_ok=True)

def extract_panaroo(tar_path: Path, dest_csv: Path) -> list[str]:
    with tarfile.open(tar_path, "r:gz") as tf:
        member = tf.getmembers()[0]
        src = tf.extractfile(member)
        with dest_csv.open("wb") as dst:
            while True:
                buf = src.read(1024 * 1024)
                if not buf:
                    break
                dst.write(buf)
    with dest_csv.open("r", encoding="utf-8", errors="replace", newline="") as f:
        header = next(csv.reader(f))
    return header

# 1. H. influenzae
hflu_csv = scratch_in / "Hflu_gene_presence_absence.csv"
hflu_header = extract_panaroo(ws / "panaroo_output/Hflu_gene_presence_absence.tar.gz", hflu_csv)
hflu_isolates = hflu_header[3:]
assert hflu_header[:3] == ["Gene", "Non-unique Gene name", "Annotation"], hflu_header[:5]

def read_clean_ids(path: Path) -> set[str]:
    return {
        re.sub(r"_fa$", "", line.strip())
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    }

hflu_in = read_clean_ids(ws / "microreact_analysis/Hflu_ingroup.txt")
hflu_o1 = read_clean_ids(ws / "microreact_analysis/Hflu_outgroup_1.txt")
hflu_o2 = read_clean_ids(ws / "microreact_analysis/Hflu_outgroup_2.txt")

assert len(hflu_in & hflu_o1) == 0 and len(hflu_in & hflu_o2) == 0 and len(hflu_o1 & hflu_o2) == 0
assert set(hflu_isolates) == (hflu_in | hflu_o1 | hflu_o2), "Hflu isolate mismatch!"

hflu_traits = out_dir / "Hflu_population_traits.csv"
with hflu_traits.open("w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["", "Hflu_ingroup", "Hflu_outgroup_1", "Hflu_outgroup_2"])
    for iso in hflu_isolates:
        w.writerow([
            iso,
            1 if iso in hflu_in else 0,
            1 if iso in hflu_o1 else 0,
            1 if iso in hflu_o2 else 0,
        ])

print(f"Hflu ready: {len(hflu_isolates)} isolates (ingroup={len(hflu_in)}, outgroup_1={len(hflu_o1)}, outgroup_2={len(hflu_o2)})")

# 1b. H. influenzae within Division I: Encapsulated clade vs. rest of Division I
hflu_enc = read_clean_ids(ws / "microreact_analysis/Hflu_DivI_encapsulated_clade.txt")
assert hflu_enc.issubset(hflu_in), f"Encapsulated IDs outside Division I: {hflu_enc - hflu_in}"

div1_col_idx = [0, 1, 2] + [i for i, iso in enumerate(hflu_header) if i >= 3 and iso in hflu_in]
div1_isolates = [hflu_header[i] for i in div1_col_idx[3:]]
assert len(div1_isolates) == len(hflu_in)

hflu_div1_csv = scratch_in / "Hflu_DivI_gene_presence_absence.csv"
with hflu_csv.open("r", encoding="utf-8", errors="replace", newline="") as fin, \
     hflu_div1_csv.open("w", encoding="utf-8", newline="") as fout:
    rdr = csv.reader(fin)
    w = csv.writer(fout)
    for row in rdr:
        w.writerow([row[i] for i in div1_col_idx])

hflu_div1_traits = out_dir / "Hflu_DivI_encapsulated_traits.csv"
with hflu_div1_traits.open("w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["", "Hflu_DivI_encapsulated"])
    for iso in div1_isolates:
        w.writerow([iso, 1 if iso in hflu_enc else 0])

print(f"Hflu Division I ready: {len(div1_isolates)} isolates (encapsulated={len(hflu_enc)}, rest_DivI={len(div1_isolates) - len(hflu_enc)})")

# 2. M. catarrhalis
mcat_csv = scratch_in / "Mcat_gene_presence_absence.csv"
mcat_header = extract_panaroo(ws / "panaroo_output/Mcat_gene_presence_absence.tar.gz", mcat_csv)
mcat_isolates = mcat_header[3:]
assert mcat_header[:3] == ["Gene", "Non-unique Gene name", "Annotation"], mcat_header[:5]

mcat_class = {}
with (ws / "microreact_analysis/Mcat_microreact.csv").open("r", encoding="utf-8", newline="") as f:
    for row in csv.DictReader(f):
        cid = re.sub(r"(_fa|\.fa)$", "", row["id"].strip())
        mcat_class[cid] = row["Classification"].strip()

assert set(mcat_isolates) == set(mcat_class.keys()), "Mcat isolate mismatch!"

mcat_sr = {iso for iso, c in mcat_class.items() if c == "Seroresistant"}
mcat_ss = {iso for iso, c in mcat_class.items() if c == "Serosensitive"}
mcat_og = {iso for iso, c in mcat_class.items() if c in ("Atypical 1", "Atypical 2")}
assert len(mcat_sr) + len(mcat_ss) + len(mcat_og) == len(mcat_isolates), "Unexpected Mcat Classification value!"

mcat_traits = out_dir / "Mcat_population_traits.csv"
with mcat_traits.open("w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["", "Mcat_seroresistant", "Mcat_serosensitive", "Mcat_outgroup"])
    for iso in mcat_isolates:
        w.writerow([
            iso,
            1 if iso in mcat_sr else 0,
            1 if iso in mcat_ss else 0,
            1 if iso in mcat_og else 0,
        ])

print(f"Mcat ready: {len(mcat_isolates)} isolates (seroresistant={len(mcat_sr)}, serosensitive={len(mcat_ss)}, outgroup={len(mcat_og)})")
