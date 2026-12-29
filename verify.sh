#!/usr/bin/env bash
set -euo pipefail

# Refuse optimized Python execution
if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-}" != "0" ]]; then
  echo "ERROR: Refusing PYTHONOPTIMIZE=${PYTHONOPTIMIZE}" >&2
  exit 2
fi

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "=== [1/6] Proofs T1-T5 + dynamic literature audit ==="
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/prove_theorem_5.py
python3 -B scripts/audit_literature.py

echo "=== [2/6] Zero-warning ISO C++17 cross-check ==="
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck
./cpp/crosscheck data/cpp_crosscheck.json
rm -f cpp/crosscheck
python3 -B scripts/compare_cpp.py

echo "=== [3/6] Adversarial tamper suite ==="
python3 -B tests/test_tamper.py

echo "=== [4/6] Manifest SHA-256 verification ==="
python3 -B scripts/verify_manifest.py

echo "=== [5/6] Docs & leak hygiene check ==="
python3 -B scripts/check_docs.py

echo "=== [6/6] Bytecode / forbidden-file check ==="
PYC_COUNT=$(find . -maxdepth 4 -path ./.git -prune -o \( -name '*.pyc' -o -name '*.pyo' -o -name '*.pdf' -o -name '*.tex' \) -print | wc -l)
echo "PYC_OR_FORBIDDEN_COUNT=${PYC_COUNT}"
if [[ "${PYC_COUNT}" != "0" ]]; then
  echo "ERROR: Found forbidden/bytecode files!" >&2
  exit 1
fi
echo "VERIFY_ALL_PASS"
