from flask import Flask, render_template, request
from dna import run_simulation, DEFAULT_ENVS  
import plotly.express as px
import plotly.io as pio
import plotly.graph_objects as go

app = Flask(__name__)

# ---------------------- Main page ----------------------
@app.route("/")
def index():
    # just dump the available environments into the form
    return render_template("index.html", envs=list(DEFAULT_ENVS.keys()))


# ---------------------- Single environment sim ----------------------
@app.route("/simulate", methods=["POST"])
def simulate():
    # grab form inputs (fall back to defaults if missing)
    env = request.form.get("environment", "EARTH")
    steps = int(request.form.get("steps", 200))
    init_pop = int(request.form.get("population", 200))   # calling it init_pop here for clarity
    seq_len = int(request.form.get("seq_len", 50))

    # Run one simulation
    df = run_simulation(env, steps, init_pop, seq_len)

    fig = px.line(
        df,
        x="time",
        y=["RNA", "DNA", "total_strands"],
        labels={"value": "Counts", "time": "Time step", "variable": "Polymer"},
        title=f"Simulation Results on {env}",
        color_discrete_map={"RNA": "red", "DNA": "blue", "total_strands": "gray"},
    )
    fig_html = pio.to_html(fig, full_html=False)   # embed only the plot

    final_stats = df.iloc[-1].to_dict()
    summary = {
        "RNA": int(final_stats.get("RNA", 0)),
        "DNA": int(final_stats.get("DNA", 0)),
        "Unique": int(final_stats.get("unique_types", 0)),
        "Total": int(final_stats.get("total_strands", 0)),
    }

    return render_template("results.html", env=env, plot_html=fig_html, summary=summary)


# ---------------------- Compare multiple envs ----------------------
@app.route("/compare", methods=["GET", "POST"])
def compare():
    if request.method == "POST":
        chosen_envs = request.form.getlist("environments")
        steps = int(request.form.get("steps", 200))
        pop_size = int(request.form.get("population", 200))
        seq_len = int(request.form.get("seq_len", 50))

        # run one sim per environment
        results = {}
        for env in chosen_envs:
            results[env] = run_simulation(env, steps, pop_size, seq_len)

        fig = go.Figure()
        for env, df in results.items():
            fig.add_trace(go.Scatter(x=df["time"], y=df["RNA"], mode="lines", name=f"{env} RNA"))
            fig.add_trace(go.Scatter(x=df["time"], y=df["DNA"], mode="lines", name=f"{env} DNA"))
            fig.add_trace(go.Scatter(x=df["time"], y=df["total_strands"], mode="lines", name=f"{env} Total"))

        fig.update_layout(
            title="Environment Comparison",
            xaxis_title="Time step",
            yaxis_title="Counts"
        )
        fig_html = pio.to_html(fig, full_html=False)

        # collect final snapshots
        summaries = {}
        for env, df in results.items():
            last = df.iloc[-1].to_dict()
            summaries[env] = {
                "RNA": int(last.get("RNA", 0)),
                "DNA": int(last.get("DNA", 0)),
                "Unique": int(last.get("unique_types", 0)),
                "Total": int(last.get("total_strands", 0)),
            }

        return render_template(
            "compare_results.html",
            plot_html=fig_html,
            summaries=summaries,
            envs=chosen_envs
        )

    # just show environment chooser
    return render_template("compare.html", envs=list(DEFAULT_ENVS.keys()))


# ---------------------- Run the app ----------------------
if __name__ == "__main__":
    app.run(debug=True)

