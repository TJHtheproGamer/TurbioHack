import pandas as pd
from dna import SimplePopulationSim, DEFAULT_ENVS

def run_simulation(env_name, steps, pop, seq_len):
    env = DEFAULT_ENVS.get(env_name.upper(), DEFAULT_ENVS["EARTH"])
    sim = SimplePopulationSim(
        env,
        init_n_rna=pop // 2,
        init_n_dna=pop // 2,
        seq_len=seq_len
    )
    sim.run(steps=steps)
    return sim.to_dataframe()

