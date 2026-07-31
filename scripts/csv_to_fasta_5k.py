import pandas as pd
import os

# ── Load ──────────────────────────────────────────────────────────────────────
df = pd.read_csv('/Users/ogarcia/Downloads/LX_20260626.csv', header=0)

# ── Subset: first 5k rows ─────────────────────────────────────────────────────
df = df.head(5000)

# ── Grab columns by position (0-indexed) ─────────────────────────────────────
id_col  = df.columns[1]   # column 2 → uuid
seq_col = df.columns[3]   # column 4 → sequence

print(f"ID column  : {id_col}")
print(f"Seq column : {seq_col}")

# ── Drop rows with missing ID or sequence ─────────────────────────────────────
df = df.dropna(subset=[id_col, seq_col])
df = df[df[seq_col].str.strip() != '']

# ── Write FASTA ───────────────────────────────────────────────────────────────
out_path = os.path.expanduser('~/minibinders_5k.fasta')

with open(out_path, 'w') as f:
    for _, row in df.iterrows():
        seq_id = str(row[id_col]).strip().replace(' ', '_')
        seq    = str(row[seq_col]).strip().upper()
        f.write(f'>{seq_id}\n{seq}\n')

print(f"Written {len(df)} sequences → {out_path}")