import os, glob, shutil, random
import pandas as pd

S40_DIR = os.path.expanduser('~/Jay/scop40/pdbstyle-2.08')
S95_DIR = os.path.expanduser('~/Jay/scop95/pdbstyle-2.08')
CLA = os.path.expanduser('~/Jay/dir.cla.scope.2.08-stable.txt')
OUT = os.path.expanduser('~/Jay/selected95')
N = 10
random.seed(0)

def collect_ids(root):
    return {
        os.path.splitext(os.path.basename(f))[0]
        for f in glob.glob(os.path.join(root, '**', '*.ent'), recursive=True)
    }

s40_ids = collect_ids(S40_DIR)
s95_ids = collect_ids(S95_DIR)

cla = pd.read_csv(
    CLA,
    sep='\t',
    header=None,
    comment='#',
    names=[
        'domain',
        'sunid_class',
        'sunid_fold',
        'sunid_superfamily',
        'sunid_family',
        'protein',
        'species',
        'pdb_res',
    ],
)

c40 = cla[cla['domain'].isin(s40_ids)]
c95 = cla[cla['domain'].isin(s95_ids)]

used_folds = set(c40['sunid_fold'])
used_sfs = set(c40['sunid_superfamily'])
used_fams = set(c40['sunid_family'])

cand = c95[
    (~c95['sunid_fold'].isin(used_folds))
    & (~c95['sunid_superfamily'].isin(used_sfs))
    & (~c95['sunid_family'].isin(used_fams))
]

print(f"SCOP40: {len(c40)} domains")
print(f"SCOP95: {len(c95)} domains")
print(f"Novel candidates: {len(cand)}")

picked = cand.sample(min(N, len(cand)), random_state=0)
os.makedirs(OUT, exist_ok=True)

def find_path(root, dom):
    hits = glob.glob(os.path.join(root, '**', dom + '.ent'), recursive=True)
    return hits[0] if hits else None

for dom in picked['domain']:
    p = find_path(S95_DIR, dom)
    if p:
        shutil.copy2(p, os.path.join(OUT, os.path.basename(p)))

picked[['domain', 'sunid_fold', 'sunid_superfamily', 'sunid_family']].to_csv(
    os.path.join(OUT, 'manifest.tsv'),
    sep='\t',
    index=False,
)

print(f"Copied {len(picked)} files to {OUT}")
