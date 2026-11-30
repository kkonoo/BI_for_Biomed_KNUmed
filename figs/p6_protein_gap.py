import os

# W6 copy of the W4 figure "Between mRNA and working protein, three more steps" (h20_protein_gap.py), so the
# two chapters show the same picture. Only the eyebrow, the bottom bar and the output folder change; the layout
# comes from h20, so re-run this after any change there.
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "h20_protein_gap.py"), encoding="utf-8").read()
swaps = [('"Bulk RNA-seq · what it cannot see"', '"Proteomics · why measure protein"'),
         ("; measure protein directly (W6)", "; only a protein measurement can"),
         ('fig.savefig(OUT + "mrna_to_protein.png"); print("ok h20 protein gap")',
          'fig.savefig(OUT_W6 + "mrna_to_protein.png"); print("ok p6 protein gap")')]
for old, new in swaps:
    assert src.count(old) == 1, old
    src = src.replace(old, new)
exec(compile(src, "h20_protein_gap.py (W6 copy)", "exec"),
     {"__name__": "__main__", "OUT_W6": os.path.join(HERE, "..", "assets", "img", "w6") + "/"})
