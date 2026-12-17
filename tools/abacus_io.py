"""Read single-step ABACUS LCAO text output (cell-aware CSR, scalar spin)."""

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

RY = 13.605698


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    print("Reading", path.resolve())
    return path.read_text(encoding="utf8")


@dataclass
class Cell:
    lattice: np.ndarray  # rows in angstrom
    frac: np.ndarray
    labels: list
    basis: dict  # radial multiplicities by l

    def __post_init__(self):
        require(
            self.lattice.shape == (3, 3)
            and np.isfinite(self.lattice).all()
            and abs(np.linalg.det(self.lattice)) > 1e-9,
            "Invalid lattice",
        )
        require(
            self.frac.shape == (len(self.labels), 3) and np.isfinite(self.frac).all(),
            "Invalid coordinates",
        )
        sizes = [
            sum((2 * ell + 1) * z for ell, z in enumerate(self.basis[a]))
            for a in self.labels
        ]
        require(min(sizes) > 0, "Empty orbital basis")
        self.offset = np.cumsum([0] + sizes)
        self.n = int(self.offset[-1])

    def span(self, i):
        return slice(self.offset[i], self.offset[i + 1])

    def same(self, other):
        return (
            self.labels == other.labels
            and self.basis == other.basis
            and np.allclose(self.lattice, other.lattice, atol=1e-9, rtol=0)
            and np.allclose(self.frac, other.frac, atol=1e-9, rtol=0)
        )


def read_csr(path, basis):
    text = read(path)
    require(
        text.count("user_defined_lattice") == 1,
        f"{path}: need one cell-aware CSR frame",
    )
    lines = [s.split("#")[0].strip() for s in text.splitlines()]
    lines = iter(s for s in lines if s)
    next(lines)  # ionic step
    require(int(next(lines)) == 1 and int(next(lines)) == 1, "Only nspin=1 supported")
    n, nr = int(next(lines)), int(next(lines))
    require(next(lines) == "user_defined_lattice", "Missing cell")
    scale = float(next(lines))
    lattice = scale * np.array([next(lines).split() for _ in range(3)], float)
    species = next(lines).split()
    counts = list(map(int, next(lines).split()))
    require(len(species) == len(counts) and min(counts) > 0, "Bad atom counts")
    labels = np.repeat(species, counts).tolist()
    require(next(lines).lower() == "direct", "Expected Direct coordinates")
    cell = Cell(
        lattice, np.array([next(lines).split() for _ in labels], float), labels, basis
    )
    require(n == cell.n and nr > 0, f"{path}: inconsistent basis size or R count")
    tokens = iter(" ".join(lines).split())
    blocks = {}
    for _ in range(nr):
        r = tuple([int(next(tokens)) for _ in range(3)])
        nnz = int(next(tokens))
        require(0 <= nnz <= n * n and r not in blocks, f"{path}: bad block {r}")
        data = np.fromiter(tokens, dtype=float, count=nnz)
        indices = np.fromiter(tokens, dtype=np.int64, count=nnz)
        ptr = np.fromiter(tokens, dtype=np.int64, count=n + 1)
        require(ptr[-1] == nnz and np.isfinite(data).all(), f"{path}: bad CSR values")
        block = csr_matrix((data, indices, ptr), shape=(n, n))
        block.check_format(full_check=True)
        blocks[r] = block
    require(next(tokens, None) is None, f"{path}: trailing data")
    return cell, blocks


def matrix_k(blocks, k):
    first = next(iter(blocks.values()))
    h = np.zeros(first.shape, complex)
    for r, block in blocks.items():
        coo = block.tocoo(copy=False)
        np.add.at(h, (coo.row, coo.col), np.exp(2j * np.pi * np.dot(k, r)) * coo.data)
    return h


def hermitian(h):
    err = np.max(np.abs(h - h.conj().T))
    require(err < 1e-7, f"Non-Hermitian matrix, max residual {err:.3g}")
    return (h + h.conj().T) * 0.5


