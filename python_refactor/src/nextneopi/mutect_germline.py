"""Convert Mutect2 germline and somatic likelihood odds into a posterior."""

from math import exp, expm1, log, log1p

from scipy.special import expit, logsumexp


def germline_probability(normal_log_odds: float, tumor_het_log_odds: float, tumor_hom_alt_log_odds: float,
                         population_af: float, log_somatic_prior: float) -> float:
    """Return germline probability. The input odds and somatic prior use natural logs."""
    if not (0 <= population_af <= 1 and log_somatic_prior < 0):
        raise ValueError("Expected a valid allele frequency and a somatic prior below one")
    if population_af in (0, 1):
        return population_af
    log_alt = log(population_af)
    log_ref = log1p(-population_af)
    log_not_somatic = (log1p(-exp(log_somatic_prior)) if log_somatic_prior < -log(2)
                       else log(-expm1(log_somatic_prior)))
    log_germline = logsumexp((log(2) + log_alt + log_ref + tumor_het_log_odds,
                              2 * log_alt + tumor_hom_alt_log_odds))
    log_germline += normal_log_odds + log_not_somatic
    log_somatic = 2 * log_ref + log_somatic_prior
    return float(expit(log_germline - log_somatic))
