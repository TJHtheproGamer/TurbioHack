import os
import csv
import math
import random
import secrets
from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np
import pandas as pd


# ---------------------- Environment and defaults ----------------------
@dataclass
class PlanetEnv:
    """
    Represents the environmental conditions of a planet.

    Attributes:
        name (str): The name of the planet.
        temperature_k (float): The surface temperature in Kelvin.
        ph (float): The pH of the surface liquid.
        uv_flux (float): The incident UV flux in arbitrary relative units.
        ionic_strength (float): The ionic strength of the surface liquid.
        shielding (float): The fraction of UV radiation blocked by the atmosphere or other factors.
    """
    name: str
    temperature_k: float   # stored in Kelvin
    ph: float
    uv_flux: float         # arbitrary relative units
    ionic_strength: float
    shielding: float       # fraction of UV blocked

    def effective_uv(self):
        """Calculates the effective UV flux after shielding."""
        return self.uv_flux * (1 - self.shielding)

# ---------------------- Default environments ----------------------

DEFAULT_ENVS = {
    "EARTH": PlanetEnv("Earth", temperature_k=288.15, ph=7.4,
                       uv_flux=1.0, ionic_strength=0.1, shielding=0.7),
    "MARS": PlanetEnv("Mars", temperature_k=210, ph=6.0,
                      uv_flux=3.0, ionic_strength=0.05, shielding=0.2),
    "TITAN": PlanetEnv("Titan", temperature_k=94, ph=7.5,
                       uv_flux=0.01, ionic_strength=0.02, shielding=0.9)
}

# ---------------------- Helper function ----------------------

def run_simulation(env_name, steps, pop, seq_len):
    """
    A helper function to run a single simulation with the given parameters.
    """
    env = DEFAULT_ENVS.get(env_name.upper(), DEFAULT_ENVS["EARTH"])
    sim = SimplePopulationSim(
        env,
        init_n_rna=pop // 2,
        init_n_dna=pop // 2,
        seq_len=seq_len
    )
    sim.run(steps=steps)
    return sim.to_dataframe()
# ---------------------- Kinetic / rate models ----------------------

def hydrolysis_rate(env: PlanetEnv, polymer: str) -> float:
    """
    Calculates the rate of hydrolysis (degradation) for a polymer.

    This is a simplified model that assumes the rate is influenced by temperature and pH.
    The temperature dependence is modeled using a simplified Arrhenius-like equation.
    The pH dependence is a simple linear factor.
    RNA is assumed to be 10x more susceptible to hydrolysis than DNA.
    """
    temp = env.temperature_k
    temp_factor = math.exp((temp - 273.15) / 40)   # Arrhenius-like, but simplified
    ph_factor = 1 + max(0, env.ph - 7) * 0.5

    if polymer.upper() == "RNA":
        base = 1e-4
        return min(1.0, base * temp_factor * ph_factor * 10)
    else:
        base = 1e-7
        return min(1.0, base * temp_factor * ph_factor)


def uv_degradation_prob(env: PlanetEnv, polymer: str, length: int) -> float:
    """
    Calculates the probability of a polymer being degraded by UV radiation.

    This model assumes the probability depends on the effective UV flux, the polymer's
    sensitivity, and the length of the polymer.
    DNA is assumed to be less sensitive to UV radiation than RNA.
    The probability is capped at 50% to prevent immediate degradation of all polymers.
    """
    uv = env.effective_uv()
    if polymer.upper() == "RNA":
        sensitivity = 1.0
    else:
        sensitivity = 0.3   # DNA less sensitive
    prob = 1 - math.exp(-uv * sensitivity * (length / 50) * 1e-3)
    return max(0, min(0.5, prob))   # cap at 50%


def replication_probability(env: PlanetEnv, polymer: str, monomer_avail_factor: float) -> float:
    """
    Calculates the probability of a polymer replicating.

    This model assumes the probability is influenced by temperature, ionic strength,
    and the availability of monomers.
    The temperature dependence is modeled as a Gaussian function with an optimal
    temperature of ~30°C.
    RNA is assumed to replicate faster than DNA.
    """
    temp_opt = 303.15   # ~30°C
    temp = env.temperature_k
    temp_factor = math.exp(-((temp - temp_opt) ** 2) / (2 * (30.0 ** 2)))
    ionic_factor = min(1.0, env.ionic_strength * 2)

    if polymer.upper() == "RNA":
        base = 1e-2
    else:
        base = 5e-3   # DNA slower to replicate

    return base * temp_factor * ionic_factor * monomer_avail_factor


def per_base_error_rate(env: PlanetEnv, polymer: str) -> float:
    """
    Calculates the per-base error rate during replication.

    This model assumes the error rate is primarily influenced by temperature.
    RNA is assumed to have a higher error rate than DNA.
    """
    temp = env.temperature_k
    temp_factor = 1 + (temp - 273.15) / 200
    if polymer.upper() == "RNA":
        base_err = 5e-3
    else:
        base_err = 1e-3
    return min(0.5, base_err * temp_factor)


# ---------------------- Sequence helpers ----------------------

NUCS_DNA = ['A', 'C', 'G', 'T']
NUCS_RNA = ['A', 'C', 'G', 'U']


def random_seq(length: int, kind: str = 'RNA') -> str:
    """Generates a random nucleotide sequence of a given length and type."""
    letters = NUCS_RNA if kind.upper() == 'RNA' else NUCS_DNA
    return ''.join(secrets.choice(letters) for _ in range(length))


def replicate_sequence(template: str, kind: str, err_prob: float) -> str:
    """
    Replicates a sequence with a given per-base error probability.
    """
    alphabet = NUCS_RNA if kind.upper() == 'RNA' else NUCS_DNA
    new_seq = []
    for base in template:
        if random.random() < err_prob:
            # choose a different nucleotide
            other_choices = [x for x in alphabet if x != base]
            new_seq.append(random.choice(other_choices))
        else:
            new_seq.append(base)
    return ''.join(new_seq)


# ---------------------- Simulation engine ----------------------

class SimplePopulationSim:
    """
    A simple simulation of a population of RNA and DNA polymers.

    The simulation proceeds in discrete time steps, where in each step, the
    polymers can be degraded or replicate.
    """
    def __init__(self, env: PlanetEnv, init_n_rna: int = 100, init_n_dna: int = 100,
                 seq_len: int = 50, monomer_avail: float = 1.0, rng_seed: int = None):
        self.env = env
        if rng_seed is not None:
            random.seed(rng_seed)
            np.random.seed(rng_seed)

        self.population = Counter()
        # initialize with some random strands
        for _ in range(init_n_rna):
            self.population[('RNA', random_seq(seq_len, 'RNA'))] += 1
        for _ in range(init_n_dna):
            self.population[('DNA', random_seq(seq_len, 'DNA'))] += 1

        self.seq_len = seq_len
        self.monomer_avail = monomer_avail
        self.time = 0
        self.history = []

    def step(self):
        """Advance by one tick: degradation + replication"""
        env = self.env
        newpop = Counter()

        # 1. Degradation: Polymers are removed from the population based on
        #    the hydrolysis and UV degradation rates.
        for (kind, seq), count in list(self.population.items()):
            h = hydrolysis_rate(env, kind)
            uv = uv_degradation_prob(env, kind, len(seq))
            survive_prob = max(0.0, 1 - (h + uv))
            survivors = np.random.binomial(count, survive_prob) if count > 0 else 0
            if survivors:
                newpop[(kind, seq)] += survivors

        # 2. Replication: Surviving polymers can replicate, creating new
        #    polymers with potential mutations.
        total_templates = sum(newpop.values())
        # Adjust monomer availability based on the total population size.
        # This creates a simple feedback loop to prevent exponential growth.
        monomer_factor = max(0.01, self.monomer_avail / (1 + total_templates / 200))
        for (kind, seq), count in list(newpop.items()):
            rep_p = replication_probability(env, kind, monomer_factor)
            if count > 0 and rep_p > 0:
                nrep = np.random.binomial(count, rep_p)
            else:
                nrep = 0
            if nrep > 0:
                p_err = per_base_error_rate(env, kind)
                for _ in range(nrep):
                    child = replicate_sequence(seq, kind, p_err)
                    newpop[(kind, child)] += 1   # offspring

        self.population = newpop
        self.time += 1
        self._record()

    def _record(self):
        """Store summary stats after each step"""
        stats = defaultdict(int)
        for (kind, seq), c in self.population.items():
            stats[kind] += c
        stats['time'] = self.time
        stats['unique_types'] = len(self.population)
        stats['total_strands'] = sum(self.population.values())
        self.history.append(stats)

    def run(self, steps=100):
        """Runs the simulation for a given number of steps."""
        self._record()
        for _ in range(steps):
            self.step()

    def to_dataframe(self):
        """Converts the simulation history to a pandas DataFrame."""
        return pd.DataFrame(self.history).fillna(0).astype({
            'RNA': int, 'DNA': int, 'time': int,
            'unique_types': int, 'total_strands': int
        })

    def save_population(self, out_folder='out'):
        """Dumps the current population as a CSV file."""
        os.makedirs(out_folder, exist_ok=True)
        fpath = os.path.join(out_folder, f'population_t{self.time}.csv')
        with open(fpath, 'w', newline='') as fh:
            writer = csv.writer(fh)
            writer.writerow(['kind', 'sequence', 'count'])
            for (kind, seq), c in self.population.items():
                writer.writerow([kind, seq, c])
        return fpath

