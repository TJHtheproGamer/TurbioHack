# Astrobiology – The DNA vs RNA World Hypothesis

This project is a web-based simulation tool to explore the behavior of DNA and RNA in a range of environments, based on the "RNA world" vs "DNA world" hypothesis for the origin of life.

## Features

*   **Simulate DNA and RNA Evolution:** Run simulations of RNA and DNA populations in different planetary environments.
*   **Environmental Factors:** The simulation takes into account environmental factors like temperature, pH, and UV radiation.
*   **Compare Environments:** Run simulations in parallel across multiple environments (Earth, Mars, Titan) and compare the results.
*   **Visualize Results:** View the population dynamics of RNA and DNA over time with interactive plots.
*   **Summary Statistics:** Get a summary of the final population counts, including unique strands and total strands.

## How to Run

1.  **Install dependencies:**
    ```bash
    pip install -r requirements.txt
    ```

2.  **Run the Flask application:**
    ```bash
    python app.py
    ```

3.  **Open your browser:**
    Navigate to `http://127.0.0.1:5000` to use the simulation tool.

## Dependencies

*   Flask
*   Plotly
*   NumPy
*   Pandas

## Project Structure

```
├── app.py              # Flask web application
├── dna.py              # Core simulation engine
├── stimulation.py      # Simulation wrapper
├── requirements.txt    # Python dependencies
├── static
│   └── style.css       # CSS stylesheet
└── templates
    ├── compare.html        # Template for comparing environments
    ├── compare_results.html # Template for displaying comparison results
    ├── index.html          # Main page template
    └── results.html        # Template for displaying simulation results
```

## Scientific Context

There are many hypotheses for the origin of life on Earth, but a critical debate persists over whether DNA or RNA came first as the carrier of genetic information.

*   **RNA World**: RNA can both store information and catalyze reactions (ribozymes).
*   **DNA World**: DNA is more stable in harsh environments and has fewer replication errors.
*   **Co-evolution models**: Some scientists argue that DNA and RNA may have emerged in parallel, reducing the burden on either molecule to sustain life independently.

This simulation tool allows for the exploration of these hypotheses by modeling the behavior of DNA and RNA under different planetary conditions.
