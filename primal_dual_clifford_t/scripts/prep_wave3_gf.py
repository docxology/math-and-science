"""Exact GL(3k, F2) helpers for the tripartite GF(2^k) multiplication signatures.

The tripartite signature tensor of a GF(2^k) multiplier carries the same field
multiplication structure in every representation.  This module reconstructs that
structure from a signature tensor alone and returns the linear change of basis
between two representations, plus a small set of tensor symmetries.
"""
from __future__ import annotations

import numpy as np


def _solve_gf2(matrix: np.ndarray, rhs: np.ndarray) -> np.ndarray:
    """Solve a full-rank square linear system over GF(2)."""
    size = matrix.shape[0]
    aug = np.concatenate(
        [matrix.astype(np.uint8) & 1, (rhs.astype(np.uint8) & 1).reshape(size, 1)],
        axis=1,
    ).copy()
    row = 0
    pivots = []
    for col in range(size):
        pivot = next((r for r in range(row, size) if aug[r, col]), -1)
        if pivot == -1:
            continue
        aug[[row, pivot]] = aug[[pivot, row]]
        for r in range(size):
            if r != row and aug[r, col]:
                aug[r] ^= aug[row]
        pivots.append((row, col))
        row += 1
    if row < size:
        raise ValueError("singular matrix over GF(2)")
    solution = np.zeros(size, dtype=np.uint8)
    for r, c in pivots:
        solution[c] = aug[r, size]
    return solution


def _invert_gf2(matrix: np.ndarray) -> np.ndarray:
    size = matrix.shape[0]
    inverse = np.zeros((size, size), dtype=np.uint8)
    for j in range(size):
        unit = np.zeros(size, dtype=np.uint8)
        unit[j] = 1
        inverse[:, j] = _solve_gf2(matrix, unit)
    return inverse


def _matmul_gf2(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    return ((left.astype(np.uint32) @ right.astype(np.uint32)) & 1).astype(np.uint8)


def _rank_gf2(matrix: np.ndarray) -> int:
    work = (np.asarray(matrix, dtype=np.uint8) & 1).copy()
    rows, cols = work.shape
    rank = 0
    for col in range(cols):
        pivot = next((r for r in range(rank, rows) if work[r, col]), -1)
        if pivot == -1:
            continue
        work[[rank, pivot]] = work[[pivot, rank]]
        for r in range(rows):
            if r != rank and work[r, col]:
                work[r] ^= work[rank]
        rank += 1
    return rank


def _algebra_representation(tensor: np.ndarray, k: int):
    """Recover the regular representation of the field encoded by ``tensor``.

    The tensor is indexed as T[block1, block2, block3].  Picking a block-1 vector
    omega with nondegenerate B(y, z) = T(omega, y, z) identifies block-2 with the
    dual of block-3 and yields linear multiplication maps M_x on block-2.
    """
    for i in range(k):
        base_form = tensor[i, :, :].copy()
        if _rank_gf2(base_form) == k:
            omega = np.zeros(k, dtype=np.uint8)
            omega[i] = 1
            break
    else:
        raise ValueError("no nondegenerate slice found in signature tensor")

    multiplication_maps = np.zeros((k, k, k), dtype=np.uint8)
    for j in range(k):
        for p in range(k):
            multiplication_maps[j][:, p] = _solve_gf2(base_form.T, tensor[j, p, :])

    v0 = np.zeros(k, dtype=np.uint8)
    v0[0] = 1
    psi = np.stack([multiplication_maps[j] @ v0 for j in range(k)], axis=1).astype(np.uint8)
    return omega, base_form, multiplication_maps, psi, _invert_gf2(psi)


def _apply_map(multiplication_maps: np.ndarray, x: np.ndarray) -> np.ndarray:
    return (
        np.tensordot(x.astype(np.uint32), multiplication_maps.astype(np.uint32), axes=(0, 0))
        & 1
    ).astype(np.uint8)


def _multiply(multiplication_maps, psi, psi_inverse, x, y):
    m_x = _apply_map(multiplication_maps, x)
    return _matmul_gf2(psi_inverse, _matmul_gf2(m_x, _matmul_gf2(psi, y.astype(np.uint8))))


def _find_generator(multiplication_maps, psi, psi_inverse, omega, k):
    for value in range(1, 1 << k):
        candidate = np.array([(value >> bit) & 1 for bit in range(k)], dtype=np.uint8)
        columns = [omega]
        current = omega
        for _ in range(1, k):
            current = _multiply(multiplication_maps, psi, psi_inverse, current, candidate)
            columns.append(current)
        basis = np.stack(columns, axis=1).astype(np.uint8)
        if _rank_gf2(basis) == k:
            return candidate, basis
    raise ValueError("no field generator found")


def _regular_basis(multiplication_maps, generator, k):
    v0 = np.zeros(k, dtype=np.uint8)
    v0[0] = 1
    columns = [v0]
    current = v0
    generator_map = _apply_map(multiplication_maps, generator)
    for _ in range(1, k):
        current = _matmul_gf2(generator_map, current)
        columns.append(current)
    return np.stack(columns, axis=1).astype(np.uint8)


def find_gl_isomorphism(signature_a: np.ndarray, signature_b: np.ndarray, k: int) -> np.ndarray:
    """Return M in GL(3k, F2) with S(M P_a) == S_b for tripartite signature tensors."""
    tensor_a = signature_a[0:k, k : 2 * k, 2 * k : 3 * k]
    tensor_b = signature_b[0:k, k : 2 * k, 2 * k : 3 * k]

    omega_a, base_a, maps_a, psi_a, psi_inv_a = _algebra_representation(tensor_a, k)
    omega_b, base_b, maps_b, psi_b, psi_inv_b = _algebra_representation(tensor_b, k)

    generator_a, generator_basis_a = _find_generator(maps_a, psi_a, psi_inv_a, omega_a, k)
    generator_b, generator_basis_b = _find_generator(maps_b, psi_b, psi_inv_b, omega_b, k)

    map_block1 = _matmul_gf2(generator_basis_b, _invert_gf2(generator_basis_a))

    regular_a = _regular_basis(maps_a, generator_a, k)
    regular_b = _regular_basis(maps_b, generator_b, k)
    map_block2 = _matmul_gf2(regular_b, _invert_gf2(regular_a))

    map_block3 = _matmul_gf2(
        _invert_gf2(base_b),
        _matmul_gf2(_invert_gf2(map_block2).T, base_a),
    )

    block_map = np.zeros((3 * k, 3 * k), dtype=np.uint8)
    block_map[0:k, 0:k] = map_block1
    block_map[k : 2 * k, k : 2 * k] = map_block2
    block_map[2 * k : 3 * k, 2 * k : 3 * k] = map_block3

    # The map above satisfies S_b(M x, M y, M z) = S_a(x, y, z); the parity
    # matrices are row vectors, so apply the inverse-transpose.
    return _invert_gf2(block_map).T


def _field_power(multiplication_maps, psi, psi_inverse, unit, base, exponent):
    result = unit.copy()
    current = base.copy()
    while exponent:
        if exponent & 1:
            result = _multiply(multiplication_maps, psi, psi_inverse, result, current)
        current = _multiply(multiplication_maps, psi, psi_inverse, current, current)
        exponent >>= 1
    return result


def _frobenius_symmetries(signature: np.ndarray, k: int):
    """Return the k Frobenius automorphisms of the GF(2^k) signature tensor."""
    tensor = signature[0:k, k : 2 * k, 2 * k : 3 * k]
    omega, base_form, maps, psi, psi_inv = _algebra_representation(tensor, k)
    generator, generator_basis = _find_generator(maps, psi, psi_inv, omega, k)
    generator_basis_inv = _invert_gf2(generator_basis)

    symmetries = []
    for q in range(k):
        columns = []
        for j in range(k):
            exponent = (j * (1 << q)) % ((1 << k) - 1)
            columns.append(_field_power(maps, psi, psi_inv, omega, generator, exponent))
        map_block1 = _matmul_gf2(np.stack(columns, axis=1).astype(np.uint8), generator_basis_inv)
        map_block2 = _matmul_gf2(psi, _matmul_gf2(map_block1, psi_inv))
        map_block3 = _matmul_gf2(
            _invert_gf2(base_form),
            _matmul_gf2(_invert_gf2(map_block2).T, base_form),
        )
        matrix = np.zeros((3 * k, 3 * k), dtype=np.uint8)
        matrix[0:k, 0:k] = map_block1
        matrix[k : 2 * k, k : 2 * k] = map_block2
        matrix[2 * k : 3 * k, 2 * k : 3 * k] = map_block3
        symmetries.append(_invert_gf2(matrix).T)
    return symmetries


def generate_tensor_symmetries(signature: np.ndarray, k: int, count: int, seed: int = 0):
    """Return ``count`` GL(3k, F2) matrices that preserve the tripartite signature tensor."""
    symmetries = _frobenius_symmetries(signature, k)
    if count <= 0:
        return []
    order = np.random.default_rng(seed).permutation(len(symmetries))
    ordered = [symmetries[int(i)] for i in order]
    if count <= len(ordered):
        return ordered[:count]
    return [ordered[i % len(ordered)] for i in range(count)]
