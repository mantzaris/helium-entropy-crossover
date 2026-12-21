# Three investigations for private author review

Start with [decisions](DECISIONS.md), [verification](VERIFICATION.md), [the five-paper map](OVERLAP.csv) and [the frozen protocol](PROTOCOL.md). BRIEF.md preserves the supplied assignment byte for byte, including its final blank line.

| Question | Findings | Derivations | Manuscript |
|---|---|---|---|
| How do the winning temperatures change with order? | [A](physica_a/REPORT.md) | [Proof](physica_a/DERIVATIONS.md) | [Physica A](../../papers/PhysicaA/README.md) |
| Where should a reference heat-capacity reading be placed? | [B](cryogenics/REPORT.md) | [Bounds](cryogenics/DERIVATIONS.md) | [Cryogenics](../../papers/Cryogenics/README.md) |
| What weights identify a radial dispersion? | [C](normal_density/REPORT.md) | [Theorems](normal_density/DERIVATIONS.md) | [JLTP](../../papers/JLTP/README.md) |

Each directory includes LITERATURE.md with publisher checks and a README for the selected track. Run from the full local checkout. Dependencies are Python 3.12, NumPy, SciPy, SymPy, pandas, Matplotlib, pytest and Poppler. No pilot, publisher connection, GPU or package download is needed. Use an unused destination, with protected files read-only.

~~~sh
sha256sum -c studies/phase9/baseline.sha256
.venv/bin/python -B studies/phase9/run.py all runs/phase9/work/fresh-all
.venv/bin/python -B studies/phase9/run.py all studies/phase9 --test-only
~~~

The baseline includes prior manuscripts and is historical. If author revisions change those digests, compare to the recorded baseline revision and leave edits intact. Derived tables and vector graphics are separate from all restricted source files. The archive alone is sufficient for editing and typesetting, while scientific replay requires authorized inputs in the full research checkout. No publication or public data grant is implied.
