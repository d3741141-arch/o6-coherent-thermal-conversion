# Reproducing the verification

Extract `reproducibility.zip`. Its `SHA256SUMS.txt` verifies the extracted files. Use Python 3 with assertions enabled. The replay for this release used Python 3.12, NumPy 2.3.5 and SymPy 1.14.0. The catalyst-free `core` path uses only the Python standard library.

```sh
python3 -m pip install numpy==2.3.5 sympy==1.14.0
```

## Correlated catalytic conversion

From the extracted directory, run the listed scripts directly. They verify the implicit-gate scalar margins, rotation identities, local contractions and fidelity constants. The full proof is in `catalytic/evidence/stages/P198/P198_MANUSCRIPT.md` and the verification supplement. P200 and P201 give the nonzero-error estimates. Historical files retain their original dates and statuses.

```sh
for path in \
  P196/p196_exact_checks.py \
  P196/audit_local_symbolic.py \
  P197/p197_rational_gate.py \
  P197/p197_symbolic_gate.py \
  P198/p198_parameter_box.py \
  P198/p198_symbolic_gate.py \
  P199/p199_exact_checks.py \
  P200/p200_exact_checks.py \
  P201/p201_exact_checks.py
do
  python3 "catalytic/evidence/stages/$path" || exit 1
done
```

## Catalyst-free conversion

```sh
python3 catalyst_free/verify.py core
python3 catalyst_free/verify.py full
OPENBLAS_NUM_THREADS=1 python3 check_physical_rows.py catalyst_free
```

`core` checks the exact dual, the CGPO primal and dual, and trace-distance inertia. `full` also rebuilds the inherited active row file and both interval channel files from the raw bath rotations and checks byte equality. The last command builds 16 physical devices and independently reconstructs the moment coordinates in floating point. Its role is to detect implementation mismatches. The analytic active-row argument and exact interval arithmetic give the universal lower bound.

Run `pdflatex -halt-on-error` twice on each of the two LaTeX sources in the release directory to rebuild the papers.
