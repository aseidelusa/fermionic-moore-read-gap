from pathlib import Path
import sys,json,hashlib
if not __debug__:raise RuntimeError("Keep assertions enabled.")
p=Path(sys.argv[1])
q=Path(__file__).resolve().parent
head=json.loads((p/'out/head.json').read_text())
pin=json.loads((q/'input.json').read_text())
assert pin==head['inputs'] and head['positive']
def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert sha(p/'out/signed.res')==head['receipt']
assert sha(p/'adjusted.npz')==head['adjusted_npz']
for k in ('ledger13.json','ward.json','witness.json','updates.npz'):assert sha(q/k)==pin[k]
gap=pin['gap_trillionths']
primary=(p/'price.log').read_text().splitlines()
secondary=(p/'second.log').read_text().splitlines()
assert primary[-3:]==['Matrices 70 positive pivots 1191',f'Verified gap, units 1e-12 {gap}','Retained D >=35, units 1e-12 1000000000000']
assert secondary[-1]=='checked 70 sectors 1191 pivots per certificate'
assert any(f'gap {gap} retained 1000000000000' in s for s in secondary)
assert head['ward_arrays']=='0473e5f11a179dff5414f1d3d618fa9ce3fa7f38aa622230bda8538d6d344037'
assert (p/'crossprice.log').read_text().strip().endswith("147002782350 21973974496234")
dual=(p/'duality.log').read_text().splitlines()
assert dual[-1]=='Polished gap in trillionths 21973974496'
print('Verified H_N^2 >= D_{>=35} + 21973974496/1000000000000 H_N')
