"""Solve the HLA genotype from a weighted read-to-allele hit matrix."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import bmat, coo_matrix, csr_matrix, eye


@dataclass(frozen=True)
class Genotype:
    selected: tuple[int, ...]
    explained_reads: float
    objective: float


def solve_genotype(hits, weights, loci, reconstructed, beta: float = 0.009) -> Genotype:
    """Maximize weighted read coverage, with penalties for heterozygosity and reconstructed alleles."""
    hits = csr_matrix(hits, dtype=float)
    reads, alleles = hits.shape
    weights = np.asarray(weights, dtype=float)
    reconstructed = np.asarray(reconstructed, dtype=bool)
    if len(loci) != alleles or reconstructed.shape != (alleles,) or weights.shape != (reads,):
        raise ValueError("HLA evidence dimensions differ")
    if not reads or not alleles or np.any(weights <= 0) or not np.isfinite(weights).all():
        raise ValueError("HLA typing requires positively weighted read evidence and candidate alleles")
    if not 0 <= beta < 1:
        raise ValueError("HLA beta must be between zero (inclusive) and one")

    locus_index = {name: i for i, name in enumerate(dict.fromkeys(loci))}
    n_loci = len(locus_index)
    membership = coo_matrix(
        (np.ones(alleles), ([locus_index[locus] for locus in loci], np.arange(alleles))),
        shape=(n_loci, alleles),
    )
    read_identity = eye(reads, format="csr")
    read_allele_zero = csr_matrix((reads, alleles))
    read_scalar = csr_matrix(np.ones((reads, 1)))
    locus_auxiliary = csr_matrix((n_loci, 2 * reads + 1))

    # Decision columns are selected alleles, explained reads, per-read penalty
    # multipliers, and the total number of heterozygous loci.
    constraints = [
        LinearConstraint(bmat([[membership, locus_auxiliary]]), 1, 2),
        LinearConstraint(bmat([[hits, -read_identity, None, csr_matrix((reads, 1))],
                               [read_allele_zero, -n_loci * read_identity, read_identity, None],
                               [read_allele_zero, csr_matrix((reads, reads)), read_identity, -read_scalar],
                               [read_allele_zero, -n_loci * read_identity, read_identity, -read_scalar]]),
                         np.r_[np.zeros(reads), np.full(2 * reads, -np.inf), np.full(reads, -n_loci)],
                         np.r_[np.full(reads, np.inf), np.zeros(2 * reads), np.full(reads, np.inf)]),
        LinearConstraint(np.r_[-np.ones(alleles), np.zeros(2 * reads), 1].reshape(1, -1), -n_loci, -n_loci),
    ]
    cost = np.r_[reconstructed * 0.01, -weights, beta * weights, 0]
    result = milp(
        cost,
        integrality=np.r_[np.ones(alleles + reads, dtype=int), np.zeros(reads + 1, dtype=int)],
        bounds=Bounds(0, np.r_[np.ones(alleles + reads), np.full(reads + 1, n_loci)]),
        constraints=constraints,
        options={"mip_rel_gap": 0.0},
    )
    if not result.success or result.x is None:
        raise RuntimeError(f"HLA genotype optimization failed: {result.message}")
    selected = tuple(np.flatnonzero(result.x[:alleles] > 0.5).tolist())
    covered = result.x[alleles:alleles + reads] > 0.5
    explained_reads = float(weights[covered].sum())
    objective = (1 - beta * (len(selected) - n_loci)) * explained_reads - 0.01 * reconstructed[list(selected)].sum()
    return Genotype(selected, explained_reads, float(objective))


class OptiType:
    """Use the Python solver with OptiType's existing evidence preparation and reporting."""

    def __init__(self, cov, occ, groups_4digit, allele_table, beta, t_max_allele=2,
                 solver="glpk", threads=1, verbosity=0):
        if t_max_allele != 2:
            raise ValueError("Diploid HLA typing requires at most two alleles per locus")
        loci = {}
        for name, group in groups_4digit.items():
            loci.setdefault(name.split("*", 1)[0], []).extend(group)
        self.loci = {allele: locus for locus, group in loci.items() for allele in group}
        self.alleles = tuple(self.loci)
        self.weights = tuple(occ.values())
        self.beta = beta
        rows = {read: index for index, read in enumerate(occ)}
        columns = {allele: index for index, allele in enumerate(self.alleles)}
        self.hits = coo_matrix(
            (tuple(cov.values()), ([rows[read] for read, _ in cov], [columns[allele] for _, allele in cov])),
            shape=(len(rows), len(columns)),
        )

    def solve(self, count):
        from pandas import DataFrame

        if count != 1:
            raise ValueError("The workflow requests one HLA genotype")
        genotype = solve_genotype(self.hits, self.weights, tuple(self.loci.values()),
                                  ["_" in name for name in self.alleles], self.beta)
        result = {"nof_reads": genotype.explained_reads, "obj": genotype.objective}
        selected = {}
        for index in genotype.selected:
            allele = self.alleles[index]
            selected.setdefault(self.loci[allele], []).append(allele)
        for locus, alleles in selected.items():
            result[f"{locus}1"], result[f"{locus}2"] = alleles[0], alleles[-1]
        return DataFrame([result])


