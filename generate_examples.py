import os
import plotly.express as px
from dna import run_simulation, SimplePopulationSim, DEFAULT_ENVS

# --- Parameters ---
env_name = "EARTH"
steps = 200
population = 200
seq_len = 50
output_folder = "examples"

# --- Create output folder ---
os.makedirs(output_folder, exist_ok=True)

# --- Run simulation ---
df = run_simulation(env_name, steps, population, seq_len)

# --- Save simulation history ---
df.to_csv(os.path.join(output_folder, "simulation_history.csv"), index=False)

# --- Save plot ---
fig = px.line(
    df,
    x="time",
    y=["RNA", "DNA", "total_strands"],
    labels={"value": "Counts", "time": "Time step", "variable": "Polymer"},
    title=f"Simulation Results on {env_name}",
    color_discrete_map={"RNA": "red", "DNA": "blue", "total_strands": "gray"},
)
fig.write_html(os.path.join(output_folder, "simulation_plot.html"))

# --- Save final population ---
env = DEFAULT_ENVS.get(env_name.upper(), DEFAULT_ENVS["EARTH"])
sim = SimplePopulationSim(
    env,
    init_n_rna=population // 2,
    init_n_dna=population // 2,
    seq_len=seq_len
)
sim.run(steps=steps)
sim.save_population(out_folder=output_folder)

print(f"Example data generated in the '{output_folder}' folder.")
