"""Comprehensive Layer 3 audit of ALL VarTodd V_gf2p{3..10}.npy files + exact GL(3k, F2)
isomorphism mapping of valid K_gf2p{6..10}.npy onto DeepMind gf_2pow{6..10}_mult_comp1."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys
import urllib.request
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from phase_poly import signature_tensor_from_parity, f2_rank
from prep_wave3_gf import find_gl_isomorphism, generate_tensor_symmetries

# Pinned VarTodd revision and SHA-256 digests for every external V-branch input.
VARTODD_COMMIT = "409788270f9b46fe8deb95fb849d5ee5e4073d51"
VARTODD_BASE_URL = (
    f"https://raw.githubusercontent.com/DanilkaFish/VarTodd/{VARTODD_COMMIT}"
    "/data/init_npy/gf_mult_Vandaele_wo_ancilla"
)
V_FILE_SHA256 = {
    3: "d4923998093f54e25efdb2de5fb96d5c0744ff3bb89a8abce1554068cd9842a9",
    4: "005c53b5b67cee42674e398fb9fbf7fa32e026354cfa569da7e947310119659c",
    5: "ff67398cb21b258962e6a117a33965bd7692cb3bfea46dcfa8b0354a4fbca34e",
    6: "45b8f5a2ceaa11f855964d72ef5799ef7b175af9710a1d2d264853513af01281",
    7: "2dbde5effc397cd9e9d7f22aee594bb45f9383d46aa6b5bac8459c629e635123",
    8: "8442c5809b0f28cb4b1a7214f14abe40a74119b341ecc50ed55e0c8b9e9026c0",
    9: "1b60593e9e3edbe59e60335e93c88707f24b11cb5073f1f7c289cff653780968",
    10: "552adaeab76e48550a02162474e94ef139c624481403df599c3d3eaa3d6b042f",
}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_v_input(k: int, fname: str) -> np.ndarray:
    dest = AUDIT_DIR / f"V_gf2p{k}.npy"
    expected = V_FILE_SHA256[k]
    if not dest.exists():
        url = f"{VARTODD_BASE_URL}/{fname}"
        urllib.request.urlretrieve(url, dest)
    actual = _sha256(dest)
    if actual != expected:
        raise SystemExit(
            f"SHA-256 mismatch for {dest}: expected {expected}, got {actual}. "
            "Refusing to run the audit against an unpinned input."
        )
    return np.load(dest)

AUDIT_DIR = ROOT / "benchmarks" / "vartodd_audit"
AUDIT_DIR.mkdir(parents=True, exist_ok=True)
GF_IN = ROOT / "solver" / "inputs" / "gf_champ"
GF_IN.mkdir(parents=True, exist_ok=True)

v_files = [
    (3, "gf2%5E3_310.npy"),
    (4, "gf2%5E4_410.npy"),
    (5, "gf2%5E5_520.npy"),
    (6, "gf2%5E6_610.npy"),
    (7, "gf2%5E7_710.npy"),
    (8, "gf2%5E8_84320.npy"),
    (9, "gf2%5E9_940.npy"),
    (10, "gf2%5E10_1030.npy"),
]

print("=== COMPREHENSIVE LAYER 3 AUDIT: VarTodd V-branch vs K-branch vs ATQ (k = 3..10) ===")
audit_rows = []
for k, fname in v_files:
    Pv = _load_v_input(k, fname)
    Pv = Pv.astype(np.uint8) if Pv.shape[0] < Pv.shape[1] else Pv.T.astype(np.uint8)
    Sv = signature_tensor_from_parity(Pv)
    T = Sv[0:k, k:2*k, 2*k:3*k]
    tri_ok = True
    # Check if any non-tripartite triple exists
    for u in range(3*k):
        for v in range(u+1, 3*k):
            if u // k == v // k and np.any(Sv[u, v, :]):
                tri_ok = False
                break
    # Count zero divisors across ALL 2^k - 1 nonzero elements!
    min_rk = k
    zero_divs = 0
    for x in range(1, 1 << k):
        M = np.zeros((k, k), dtype=np.uint8)
        for i in range(k):
            if (x >> i) & 1:
                M ^= T[i]
        rk = f2_rank(M)
        if rk < k:
            zero_divs += 1
            if rk < min_rk:
                min_rk = rk
    slice_rks = [f2_rank(Sv[u]) for u in range(3*k)]
    row = {
        "k": k, "v_file": fname.replace("%5E", "^"), "v_init_r": int(Pv.shape[1]),
        "tripartite": tri_ok, "min_slice_rank": min(slice_rks), "expected_slice_rank": 2 * k,
        "min_mult_rank": min_rk, "zero_divisors": zero_divs, "nonzero_elements": (1 << k) - 1,
        "valid_field": (tri_ok and zero_divs == 0),
    }
    audit_rows.append(row)
    print(
        f"  V_gf2p{k:2d} ({row['v_file']:16s}): r0={row['v_init_r']:3d} | tri={str(tri_ok):5s} | "
        f"min_slice={row['min_slice_rank']:2d}/{2*k:2d} | min_mult_rk={min_rk:2d}/{k:2d} | "
        f"zero_divs={zero_divs:4d}/{(1<<k)-1:4d} | VALID={row['valid_field']}"
    )

(AUDIT_DIR / "full_v_audit.json").write_text(json.dumps(audit_rows, indent=2), encoding="utf-8")

# Map valid K_gf2p{6..10} onto DeepMind gf_2pow{6..10}_mult_comp1 via exact GL(3k, F2) isomorphism!
print("\n=== Exact GL(3k, F2) Isomorphism Mapping: valid K_gf2p{6..10} -> DeepMind ATQ ===")
d_gf = np.load(ROOT / "benchmarks/atq/multiplication_finite_fields_no_gadgets.npz", allow_pickle=True)

def save_txt(path: Path, P: np.ndarray) -> None:
    m, r = P.shape
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"{m} {r}\n")
        for col in range(r):
            f.write("".join(str(int(P[row, col])) for row in range(m)) + "\n")

for k in [6, 7, 8, 9, 10]:
    key = f"gf_2pow{k}_mult_comp1"
    P_atq = d_gf[key][0].T.astype(np.uint8)
    S_atq = signature_tensor_from_parity(P_atq)
    Pk = np.load(AUDIT_DIR / f"K_gf2p{k}.npy")
    Pk = Pk.astype(np.uint8) if Pk.shape[0] < Pk.shape[1] else Pk.T.astype(np.uint8)
    Sk = signature_tensor_from_parity(Pk)
    M_iso = find_gl_isomorphism(Sk, S_atq, k)
    Pk_mapped = ((M_iso.astype(np.uint32) @ Pk.astype(np.uint32)) & 1).astype(np.uint8)
    assert np.array_equal(signature_tensor_from_parity(Pk_mapped), S_atq), f"k={k} iso failed!"
    save_txt(GF_IN / f"gf2p{k}_K_mapped.txt", Pk_mapped)
    save_txt(GF_IN / f"gf2p{k}_atq.txt", P_atq)
    # Generate 6 exact Aut-symmetry-transformed K seeds!
    syms = generate_tensor_symmetries(S_atq, k, 6, seed=300 + k)
    for idx, Ms in enumerate(syms):
        Psym = ((Ms.astype(np.uint32) @ Pk_mapped.astype(np.uint32)) & 1).astype(np.uint8)
        assert np.array_equal(signature_tensor_from_parity(Psym), S_atq)
        save_txt(GF_IN / f"gf2p{k}_K_sym{idx}.txt", Psym)
    print(f"  [OK] {key}: exact GL({3*k}, F2) iso verified! K_mapped r={Pk_mapped.shape[1]} (ATQ={P_atq.shape[1]}) + 6 symmetry seeds")
